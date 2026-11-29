//! Møller (e⁻e⁻) hard-collision physics for discrete δ-ray (knock-on) production.
//!
//! The multigroup electron block models continuous slowing-down with the full
//! NIST collision stopping power, which counts *all* energy transfers up to
//! `E/2`. To produce discrete secondary electrons without double-counting that
//! energy loss, we split collisions at a δ-ray cutoff `T_cut`:
//!
//! * **Soft** transfers (`T < T_cut`) stay continuous → *restricted* stopping
//!   `L(E, T_cut) = S_total − S_hard(E, T_cut)`.
//! * **Hard** transfers (`T ≥ T_cut`) become a discrete Møller channel: cross
//!   section [`moller_xs_per_electron`], energy spectrum `dσ/dT`, and δ-ray
//!   emission angle from free-electron knock-on kinematics.
//!
//! Cross-section closed form follows the Geant4 `G4MollerBhabhaModel` electron
//! case (verified by integrating the differential form in tests). The δ-ray is
//! the lower-energy outgoing electron, so the maximum transfer is `E/2`.

use super::kernels::{ELECTRON_REST_MEV, R_E_SQ_BARN};

/// Avogadro's number [1/mol] for electrons-per-gram conversions.
pub const AVOGADRO: f64 = 6.022_140_76e23;

/// δ-ray production cutoff [MeV]. Transfers below this stay in the continuous
/// (restricted) slowdown; above it become discrete secondary electrons. Chosen
/// below the energy needed to cross practical thin shields (~50 keV from a
/// near-surface origin), so the escape current is insensitive to its exact value
/// while keeping the discrete-secondary count tractable.
pub const DELTA_RAY_CUT_MEV: f64 = 0.05;

/// `2π r_e²` in barn — the Møller cross-section prefactor scale.
fn two_pi_re2_barn() -> f64 {
    2.0 * std::f64::consts::PI * R_E_SQ_BARN
}

/// Lorentz factor and β² for an electron of kinetic energy `e_mev`.
fn gamma_beta2(e_mev: f64) -> (f64, f64) {
    let gamma = 1.0 + e_mev / ELECTRON_REST_MEV;
    let beta2 = (1.0 - 1.0 / (gamma * gamma)).clamp(0.0, 1.0);
    (gamma, beta2)
}

/// Møller differential cross section `dσ/dx` per atomic electron [barn], where
/// `x = T/E` is the fractional kinetic-energy transfer (δ-ray gets `T`).
///
/// `dσ/dx = (2π r_e² mc² / (β² E)) · [1/x² + 1/(1−x)² − g(1/x + 1/(1−x)) + (1−g)]`
/// with `g = (2γ−1)/γ²`. Integrating this from `x_cut` to `1/2` reproduces
/// [`moller_xs_per_electron`].
pub fn moller_dcs_dx(e_mev: f64, x: f64) -> f64 {
    if e_mev <= 0.0 || x <= 0.0 || x >= 1.0 {
        return 0.0;
    }
    let (gamma, beta2) = gamma_beta2(e_mev);
    if beta2 <= 0.0 {
        return 0.0;
    }
    let g = (2.0 * gamma - 1.0) / (gamma * gamma);
    let prefac = two_pi_re2_barn() * ELECTRON_REST_MEV / (beta2 * e_mev);
    let bracket =
        1.0 / (x * x) + 1.0 / ((1.0 - x) * (1.0 - x)) - g * (1.0 / x + 1.0 / (1.0 - x)) + (1.0 - g);
    prefac * bracket
}

/// Total Møller hard-collision cross section per atomic electron [barn] for
/// δ-ray kinetic energy `T ≥ t_cut` (closed form, Geant4 `G4MollerBhabhaModel`).
pub fn moller_xs_per_electron(e_mev: f64, t_cut_mev: f64) -> f64 {
    if e_mev <= 0.0 {
        return 0.0;
    }
    let xmin = (t_cut_mev / e_mev).clamp(0.0, 0.5);
    let xmax = 0.5;
    if xmin >= xmax {
        return 0.0;
    }
    let (gamma, beta2) = gamma_beta2(e_mev);
    if beta2 <= 0.0 {
        return 0.0;
    }
    let g = (2.0 * gamma - 1.0) / (gamma * gamma);
    let prefac = two_pi_re2_barn() * ELECTRON_REST_MEV / (beta2 * e_mev);
    let bracket = (xmax - xmin)
        * (1.0 - g + 1.0 / (xmin * xmax) + 1.0 / ((1.0 - xmin) * (1.0 - xmax)))
        - g * (xmax * (1.0 - xmin) / (xmin * (1.0 - xmax))).ln();
    (prefac * bracket).max(0.0)
}

/// Hard-collision mean energy loss per atomic electron [barn·MeV] =
/// `∫_{T_cut}^{E/2} T · (dσ/dT) dT`, integrated numerically in `x = T/E`.
///
/// Multiplied by electrons-per-gram this is `S_hard` [MeV·cm²/g], the portion of
/// collision stopping that becomes discrete δ-rays.
pub fn moller_hard_energy_loss_per_electron(e_mev: f64, t_cut_mev: f64, nodes: usize) -> f64 {
    if e_mev <= 0.0 {
        return 0.0;
    }
    let xmin = (t_cut_mev / e_mev).clamp(0.0, 0.5);
    let xmax = 0.5;
    if xmin >= xmax {
        return 0.0;
    }
    // Gauss–Legendre over [xmin, xmax] of T·dσ/dT dT = E·x·(dσ/dx) dx.
    let (gl_nodes, gl_weights) = super::legendre::gauss_legendre(nodes.max(16));
    let half = 0.5 * (xmax - xmin);
    let mid = 0.5 * (xmax + xmin);
    let mut acc = 0.0;
    for (n, w) in gl_nodes.iter().zip(gl_weights.iter()) {
        let x = mid + half * n;
        // T·dσ/dT = (x·E)·(dσ/dx · 1/E) = x·(dσ/dx); integrand in x is E·x·dσ/dx... no:
        // ∫ T dσ = ∫ (xE) (dσ/dx)(1/E) (E dx) = E ∫ x (dσ/dx) dx.
        acc += w * x * moller_dcs_dx(e_mev, x);
    }
    (e_mev * half * acc).max(0.0)
}

/// Electrons per gram for an element of atomic number `z` and mass `a` [g/mol].
pub fn electrons_per_gram(z: f64, a: f64) -> f64 {
    if a <= 0.0 {
        return 0.0;
    }
    AVOGADRO * z / a
}

/// δ-ray emission polar cosine for a knock-on of kinetic energy `t_mev` from an
/// incident electron of kinetic energy `e_mev` (free-electron kinematics):
/// `cosθ = sqrt( T(E+2m) / (E(T+2m)) )`.
pub fn delta_ray_cosine(e_mev: f64, t_mev: f64) -> f64 {
    if e_mev <= 0.0 || t_mev <= 0.0 {
        return 1.0;
    }
    let m = ELECTRON_REST_MEV;
    let num = t_mev * (e_mev + 2.0 * m);
    let den = e_mev * (t_mev + 2.0 * m);
    (num / den).clamp(0.0, 1.0).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn xs_vanishes_at_half_energy_cut() {
        // T_cut = E/2 leaves no phase space for a (lower-energy) δ-ray.
        assert!(moller_xs_per_electron(10.0, 5.0) < 1e-12);
    }

    #[test]
    fn xs_decreases_with_higher_cut() {
        let lo = moller_xs_per_electron(10.0, 0.01);
        let hi = moller_xs_per_electron(10.0, 1.0);
        assert!(lo > hi && hi > 0.0, "lo={lo} hi={hi}");
    }

    #[test]
    fn closed_form_matches_numerical_integral() {
        // ∫_{xmin}^{0.5} dσ/dx dx should equal the closed-form cross section.
        let e = 5.0;
        let tcut = 0.05;
        let closed = moller_xs_per_electron(e, tcut);
        let xmin = tcut / e;
        let (nodes, weights) = super::super::legendre::gauss_legendre(256);
        let half = 0.5 * (0.5 - xmin);
        let mid = 0.5 * (0.5 + xmin);
        let mut num = 0.0;
        for (n, w) in nodes.iter().zip(weights.iter()) {
            num += w * moller_dcs_dx(e, mid + half * n);
        }
        num *= half;
        let rel = (closed - num).abs() / closed;
        assert!(rel < 1e-3, "closed={closed} num={num} rel={rel}");
    }

    #[test]
    fn hard_loss_below_total_collision_stopping() {
        // S_hard for Al (Z=13, A=26.98) at 1 MeV, T_cut=20 keV must be a
        // fraction of the NIST total collision stopping (~1.5 MeV cm²/g).
        let ne = electrons_per_gram(13.0, 26.98); // electrons/g
        let barn_to_cm2 = 1.0e-24;
        let s_hard = ne * moller_hard_energy_loss_per_electron(1.0, 0.02, 64) * barn_to_cm2;
        assert!(s_hard > 0.0 && s_hard < 1.5, "S_hard={s_hard} MeV cm^2/g");
    }

    #[test]
    fn delta_cosine_monotonic_and_forward() {
        // Higher-energy δ-rays are emitted more forward; all in [0,1].
        let lo = delta_ray_cosine(10.0, 0.1);
        let hi = delta_ray_cosine(10.0, 4.0);
        assert!((0.0..=1.0).contains(&lo) && (0.0..=1.0).contains(&hi));
        assert!(hi > lo, "lo={lo} hi={hi}");
    }
}
