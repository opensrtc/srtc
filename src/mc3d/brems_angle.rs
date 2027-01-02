//! Bremsstrahlung photon emission angle about the emitting electron.
//!
//! The multigroup e→γ block carries no usable angular moment (sampled, it is
//! isotropic: ⟨μ⟩ ≈ −0.01), and the tracker used to emit every bremsstrahlung
//! photon exactly ALONG its electron. Both are wrong at the energies a trapped-
//! electron environment is made of: a 100 keV electron radiates over tens of
//! degrees. In a shell geometry the electrons near the outer surface are
//! heading inward, so collinear emission beamed their photons at the detector:
//! the photon-carried dose behind 20 mm of polyethylene read 1.73× Geant4's
//! photon kerma, 1.31 / 1.19 / 1.26 behind Al 8 / Fe 10 / W 5 mm (issue #23).
//!
//! The polar angle is Geant4's `G4Generator2BS` (Koch–Motz 2BS, sampled as in
//! EGS4), which its most accurate electromagnetic physics uses and so every
//! Geant4 reference here does. It is evaluated for a photon of 0.3 of the
//! electron's energy on iron: the mean angle moves by 5% or less over the
//! photon's energy and from Al to W. Until 2027-01-01 the older universal
//! `G4ModifiedTsai` was meant, but divided by its constant instead of
//! multiplying, which made the angles almost twice too wide.
//! `SRTC_BREMS_ANGLE=collinear` restores the along-the-electron emission (A/B
//! diagnostic).

use rand::Rng;

const ELECTRON_MASS_MEV: f64 = 0.510_998_95;

/// Whether bremsstrahlung is emitted at an angle (default) rather than
/// collinear (`SRTC_BREMS_ANGLE=collinear`). Read once.
pub fn angles_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("SRTC_BREMS_ANGLE").as_deref() != Ok("collinear"))
}

/// Sample `cos θ` between a bremsstrahlung photon and the electron of kinetic
/// energy `e_kin_mev` that emits it (2BS).
pub fn sample_cos_theta(e_kin_mev: f64, rng: &mut impl Rng) -> f64 {
    // The electron keeps this share of its total energy.
    const KEPT: f64 = 0.7;
    // Screening, 8.116224e-5·(Z(Z+1))^(1/3) for Z = 26.
    const SCREEN: f64 = 7.215e-4;
    // y = (γθ)² at small angles; cos θ = 1 − 2y/y_max.
    let density = |y: f64| {
        let y2 = (1.0 + y) * (1.0 + y);
        let x = 4.0 * y * KEPT / y2;
        4.0 * x - (1.0 + KEPT) * (1.0 + KEPT) - (1.0 + KEPT * KEPT - x) * (SCREEN / y2).ln()
    };
    let gamma = 1.0 + e_kin_mev.max(1.0e-6) / ELECTRON_MASS_MEV;
    let beta = ((gamma - 1.0) * (gamma + 1.0)).sqrt() / gamma;
    let y_max = 2.0 * beta * (1.0 + beta) * gamma * gamma;
    let peak = density(0.0).max(density(y_max));
    loop {
        // 1/(1 + y)² on [0, y_max].
        let q = rng.gen::<f64>();
        let y = q * y_max / (1.0 + y_max * (1.0 - q));
        if rng.gen::<f64>() * peak <= density(y) {
            return (1.0 - 2.0 * y / y_max).clamp(-1.0, 1.0);
        }
    }
}

/// Emission `cos θ` for the tracker: 2BS, or 1 (collinear) when disabled.
pub fn emission_cos_theta(e_kin_mev: f64, rng: &mut impl Rng) -> f64 {
    if angles_on() {
        sample_cos_theta(e_kin_mev, rng)
    } else {
        1.0
    }
}

/// μ-bin transfer of emission about an electron of kinetic energy `e_mev`:
/// `t[i·n + j]` is the fraction of photons from an electron whose direction
/// cosine (to any fixed axis) lies in equal bin `i` of [−1, 1] that leave in
/// bin `j`. Sampled (`per_bin` per row, deterministic in `seed`); rows sum to 1.
pub fn mu_bin_transfer(e_mev: f64, n: usize, per_bin: usize, seed: u64) -> Vec<f64> {
    use rand::SeedableRng;
    let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(seed);
    let mut t = vec![0.0; n * n];
    let w = 1.0 / per_bin as f64;
    for i in 0..n {
        for _ in 0..per_bin {
            let mu_e = -1.0 + 2.0 * (i as f64 + rng.gen::<f64>()) / n as f64;
            let cos_t = sample_cos_theta(e_mev, &mut rng);
            let sin_t = (1.0 - cos_t * cos_t).max(0.0).sqrt();
            let phi = std::f64::consts::TAU * rng.gen::<f64>();
            let mu_g = (mu_e * cos_t + (1.0 - mu_e * mu_e).max(0.0).sqrt() * sin_t * phi.cos())
                .clamp(-1.0, 1.0);
            let j = (((mu_g + 1.0) * 0.5 * n as f64) as usize).min(n - 1);
            t[i * n + j] += w;
        }
    }
    t
}

/// `(⟨P₁(cos θ)⟩, ⟨P₂(cos θ)⟩)` of the emission angle at kinetic energy
/// `e_mev` — the factors an axially symmetric emission kernel multiplies a
/// spherical-harmonic expansion of the electron flux by, order by order
/// (Funk–Hecke). Deterministic sample of `n`.
pub fn legendre_moments(e_mev: f64, n: usize, seed: u64) -> (f64, f64) {
    use rand::SeedableRng;
    let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(seed);
    let (mut p1, mut p2) = (0.0, 0.0);
    for _ in 0..n {
        let c = sample_cos_theta(e_mev, &mut rng);
        p1 += c;
        p2 += 0.5 * (3.0 * c * c - 1.0);
    }
    (p1 / n as f64, p2 / n as f64)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::SeedableRng;

    fn mean_theta(e_mev: f64, rng: &mut rand_chacha::ChaCha8Rng) -> f64 {
        let n = 200_000;
        (0..n)
            .map(|_| sample_cos_theta(e_mev, rng).acos())
            .sum::<f64>()
            / n as f64
    }

    /// Mean angle [degrees] of Geant4 11.4.1's `G4Generator2BS`, its formula run
    /// on its own for a photon of 0.3 of the kinetic energy: between its Al and
    /// W values. The corrected Tsai angles are 52, 29 and 4.5 at 0.1, 1 and
    /// 10 MeV, and with the constant inverted 67, 50 and 8.8.
    #[test]
    fn mean_angle_is_geant4s_2bs() {
        let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(7);
        for (e, al, w) in [
            (0.1, 62.83, 63.90),
            (0.3, 51.31, 51.99),
            (1.0, 32.58, 33.43),
            (3.0, 16.52, 16.98),
            (10.0, 6.11, 6.30),
            (50.0, 1.34, 1.39),
        ] {
            let got = mean_theta(e, &mut rng).to_degrees();
            assert!(
                got > al * 0.98 && got < w * 1.02,
                "{e} MeV: {got}°, Geant4 {al}° (Al) to {w}° (W)"
            );
        }
    }

    /// Turning a direction by θ at a random azimuth multiplies its mean P_l by
    /// ⟨P_l(cos θ)⟩, so each row's mean cosine is ⟨P₁⟩ times its bin's.
    #[test]
    fn mu_transfer_rows_turn_the_mean_cosine_by_p1() {
        let (n, per_bin) = (100, 20_000);
        for e in [0.05, 0.3, 3.0] {
            let t = mu_bin_transfer(e, n, per_bin, 1);
            let (p1, p2) = legendre_moments(e, 1_000_000, 2);
            let mid = |i: usize| -1.0 + 2.0 * (i as f64 + 0.5) / n as f64;
            for i in 0..n {
                let row = &t[i * n..(i + 1) * n];
                let sum: f64 = row.iter().sum();
                assert!((sum - 1.0).abs() < 1e-9, "row {i} sums to {sum}");
                let mean: f64 = (0..n).map(|j| row[j] * mid(j)).sum();
                let sq: f64 = (0..n).map(|j| row[j] * mid(j).powi(2)).sum();
                // 4.5σ of this row's sampling, and 0.001 for reading the
                // outgoing cosine at bin centres.
                let tol = 4.5 * ((sq - mean * mean) / per_bin as f64).sqrt() + 0.001;
                let want = p1 * mid(i);
                assert!(
                    (mean - want).abs() < tol,
                    "{e} MeV bin {i}: {mean} vs {want} ± {tol}"
                );
                let want = (1.0 + p2 * (3.0 * mid(i).powi(2) - 1.0)) / 3.0;
                assert!(
                    (sq - want).abs() < 4.5 * 0.35 / (per_bin as f64).sqrt() + 0.002,
                    "{e} MeV bin {i}: ⟨μ²⟩ {sq} vs {want}"
                );
            }
        }
    }
}
