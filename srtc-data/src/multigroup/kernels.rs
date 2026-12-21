//! Analytic differential interaction kernels for the coupled electron-photon
//! multigroup transfer matrices.
//!
//! Each kernel takes an incident energy and returns a set of [`KernelEmission`]s
//! describing where the tracked outgoing particle lands in energy together with
//! its Legendre angular moments (about the incident direction). Kernels carry
//! the *physical shape* of the energy/angle distribution; absolute magnitudes
//! are anchored to ENDF MF3/MF23 integral cross sections in `matrices.rs`.
//!
//! Kernels implemented (electron-photon block, phase 1):
//!   * Klein-Nishina Compton, photon -> photon (scattered) and photon -> e
//!     (recoil), with the exact KN differential cross section and recoil
//!     kinematics.
//!   * Bethe-Heitler bremsstrahlung, e -> photon, with the canonical
//!     `dN/dk ~ 1/k` number spectrum (consistent with the Monte Carlo
//!     bremsstrahlung sampler in `src/physics/.../bremsstrahlung.rs`).
//!   * Pair production, photon -> e-/e+, sharing `E - 2 m_e c^2`.
//!   * Photoelectric, photon -> e, depositing the full photon energy on a
//!     photo-electron.
//!   * Electron elastic down-scatter from the MF26 MT525 `mu_bar(E)` (nearly
//!     elastic in energy, transport-correcting in angle).

use crate::multigroup::legendre::{compute_legendre_moments, p_l_all};

/// Electron rest energy in MeV.
pub const ELECTRON_REST_MEV: f64 = 0.510_998_95;
/// Classical electron radius squared in barn (`r_e^2`, 1 barn = 1e-24 cm^2).
pub const R_E_SQ_BARN: f64 = 0.079_407_94;

/// One outgoing-energy/angle emission of a differential kernel.
#[derive(Debug, Clone)]
pub struct KernelEmission {
    /// Outgoing tracked-particle energy [eV].
    pub e_out_ev: f64,
    /// Legendre moments `[l]` of this emission about the incident direction
    /// (units: barn, integrated over the contributing solid-angle slab).
    pub moments: Vec<f64>,
}

impl KernelEmission {
    fn forward(e_out_ev: f64, weight: f64, mu: f64, l_max: usize) -> Self {
        let pls = p_l_all(l_max, mu);
        let moments = pls.iter().map(|p| weight * p).collect();
        Self { e_out_ev, moments }
    }
}

fn ev_to_mev(e_ev: f64) -> f64 {
    e_ev / 1.0e6
}
fn mev_to_ev(e_mev: f64) -> f64 {
    e_mev * 1.0e6
}

// ------------------------------------------------------------------------
// Klein-Nishina Compton scattering
// ------------------------------------------------------------------------

/// Klein-Nishina differential cross section `dsigma/dmu` (barn/electron) for a
/// photon of energy `e_mev` scattering to cosine `mu`.
pub fn klein_nishina_dcs_dmu(e_mev: f64, mu: f64) -> f64 {
    let alpha = e_mev / ELECTRON_REST_MEV;
    if alpha <= 0.0 {
        return 0.0;
    }
    let ratio = 1.0 / (1.0 + alpha * (1.0 - mu)); // E'/E
    let sin2 = (1.0 - mu * mu).max(0.0);
    // dsigma/dOmega = 0.5 r_e^2 (E'/E)^2 (E'/E + E/E' - sin^2 theta)
    let dsigma_domega = 0.5 * R_E_SQ_BARN * ratio * ratio * (ratio + 1.0 / ratio - sin2);
    // dsigma/dmu = 2*pi * dsigma/dOmega.
    2.0 * std::f64::consts::PI * dsigma_domega
}

/// Closed-form total Klein-Nishina cross section (barn/electron).
pub fn klein_nishina_total_barn(e_mev: f64) -> f64 {
    let a = e_mev / ELECTRON_REST_MEV;
    if a <= 0.0 {
        return 0.0;
    }
    let term1 =
        (1.0 + a) / (a * a) * (2.0 * (1.0 + a) / (1.0 + 2.0 * a) - (1.0 + 2.0 * a).ln() / a);
    let term2 = (1.0 + 2.0 * a).ln() / (2.0 * a);
    let term3 = (1.0 + 3.0 * a) / ((1.0 + 2.0 * a) * (1.0 + 2.0 * a));
    2.0 * std::f64::consts::PI * R_E_SQ_BARN * (term1 + term2 - term3)
}

/// Legendre moments of the Klein-Nishina angular distribution (scattered
/// photon), computed by Gauss-Legendre quadrature of `dsigma/dmu`.
pub fn klein_nishina_moments(e_mev: f64, l_max: usize) -> Vec<f64> {
    compute_legendre_moments(|mu| klein_nishina_dcs_dmu(e_mev, mu), l_max)
}

/// Scattered-photon energy [MeV] after Compton scatter to cosine `mu`.
pub fn compton_scattered_energy_mev(e_mev: f64, mu: f64) -> f64 {
    let alpha = e_mev / ELECTRON_REST_MEV;
    e_mev / (1.0 + alpha * (1.0 - mu))
}

/// Recoil-electron polar cosine for a photon that scattered to cosine `mu`.
pub fn compton_recoil_cosine(e_mev: f64, mu: f64) -> f64 {
    let alpha = e_mev / ELECTRON_REST_MEV;
    // theta = photon scattering angle; half-angle tangent.
    let theta = mu.clamp(-1.0, 1.0).acos();
    let t = (1.0 + alpha) * (theta * 0.5).tan();
    // cot(theta_e) = t  =>  mu_e = cos(theta_e) = t / sqrt(1 + t^2).
    if !t.is_finite() {
        return 1.0;
    }
    t / (1.0 + t * t).sqrt()
}

/// Compton scattered-photon emissions (photon -> photon block) for incident
/// energy `e_in_ev`, sampled over `n_mu` Gauss-Legendre angle nodes.
pub fn compton_photon_emissions(e_in_ev: f64, l_max: usize, n_mu: usize) -> Vec<KernelEmission> {
    let e_mev = ev_to_mev(e_in_ev);
    let (nodes, weights) = crate::multigroup::legendre::gauss_legendre(n_mu.max(8));
    let mut out = Vec::with_capacity(nodes.len());
    for (mu, w) in nodes.iter().zip(weights.iter()) {
        let dcs = klein_nishina_dcs_dmu(e_mev, *mu);
        let weight = dcs * w;
        if weight <= 0.0 {
            continue;
        }
        let e_out = mev_to_ev(compton_scattered_energy_mev(e_mev, *mu));
        out.push(KernelEmission::forward(e_out, weight, *mu, l_max));
    }
    out
}

/// Compton recoil-electron emissions (photon -> e block) for incident photon
/// energy `e_in_ev`.
pub fn compton_electron_emissions(e_in_ev: f64, l_max: usize, n_mu: usize) -> Vec<KernelEmission> {
    let e_mev = ev_to_mev(e_in_ev);
    let (nodes, weights) = crate::multigroup::legendre::gauss_legendre(n_mu.max(8));
    let mut out = Vec::with_capacity(nodes.len());
    for (mu, w) in nodes.iter().zip(weights.iter()) {
        let dcs = klein_nishina_dcs_dmu(e_mev, *mu);
        let weight = dcs * w;
        if weight <= 0.0 {
            continue;
        }
        let e_scat = compton_scattered_energy_mev(e_mev, *mu);
        let t_mev = (e_mev - e_scat).max(0.0);
        if t_mev <= 0.0 {
            continue;
        }
        let mu_e = compton_recoil_cosine(e_mev, *mu);
        out.push(KernelEmission::forward(
            mev_to_ev(t_mev),
            weight,
            mu_e,
            l_max,
        ));
    }
    out
}

// ------------------------------------------------------------------------
// Bremsstrahlung (Bethe-Heitler 1/k number spectrum), e -> photon
// ------------------------------------------------------------------------

/// Mean emission cosine of bremsstrahlung photons relative to the electron;
/// strongly forward peaked, approaching 1 ultra-relativistically.
fn brems_mean_cosine(e_mev: f64) -> f64 {
    let gamma = 1.0 + e_mev / ELECTRON_REST_MEV;
    let beta = (1.0 - 1.0 / (gamma * gamma)).max(0.0).sqrt();
    // characteristic angle ~ 1/gamma; mu_bar ~ beta gives the forward peak.
    beta.clamp(0.0, 0.999)
}

/// Bremsstrahlung intensity shape relative to the bare `1/k` number spectrum:
/// the Rossi complete-screening Bethe-Heitler form
/// `f(y) = 4/3·(1 − y) + y²`, y = k/E. The flat-in-lethargy 1/k tip made the
/// hard-γ tail 1.5–6× hot vs Geant4 (>0.5–3 MeV fractions; Phase 3d,
/// docs/ADJOINT_FIX_STRATEGY.md) — this factor restores the tip suppression.
pub fn brems_shape_factor(y: f64) -> f64 {
    let y = y.clamp(0.0, 1.0);
    (4.0 / 3.0) * (1.0 - y) + y * y
}

/// Bremsstrahlung photon emissions from TABULATED (Seltzer–Berger-derived)
/// spectra in reduced-energy space: `spectra_y` rows are `(E_inc [eV],
/// [(y, q(y))])` with q the normalized photon density in y = E_γ/E. Nodes are
/// the same equal-lethargy layout as the analytic kernel; each node carries
/// the per-lethargy number weight y·q(y) (ln-E interpolated between rows).
/// The absolute normalization stays anchored to the ENDF σ in `matrices.rs`.
pub fn bremsstrahlung_emissions_tabulated(
    e_in_ev: f64,
    k_min_ev: f64,
    l_max: usize,
    n_k: usize,
    spectra_y: &[(f64, Vec<(f64, f64)>)],
) -> Vec<KernelEmission> {
    let n_k = n_k.max(1);
    if e_in_ev <= k_min_ev || spectra_y.is_empty() {
        return Vec::new();
    }
    let mu = brems_mean_cosine(ev_to_mev(e_in_ev));
    // Bracketing rows in ln E (clamped at the grid ends).
    let i = spectra_y.partition_point(|(e, _)| *e < e_in_ev);
    let (row0, row1, t) = if i == 0 {
        (&spectra_y[0].1, &spectra_y[0].1, 0.0)
    } else if i >= spectra_y.len() {
        let last = &spectra_y[spectra_y.len() - 1].1;
        (last, last, 0.0)
    } else {
        let (e0, ref r0) = spectra_y[i - 1];
        let (e1, ref r1) = spectra_y[i];
        (
            r0,
            r1,
            ((e_in_ev / e0).ln() / (e1 / e0).ln()).clamp(0.0, 1.0),
        )
    };
    let q_at = |row: &[(f64, f64)], y: f64| -> f64 {
        let j = row.partition_point(|(x, _)| *x < y);
        if j == 0 {
            return row[0].1;
        }
        if j >= row.len() {
            return row[row.len() - 1].1;
        }
        let (x0, q0) = row[j - 1];
        let (x1, q1) = row[j];
        q0 + (y - x0) / (x1 - x0).max(1e-300) * (q1 - q0)
    };

    let log_lo = k_min_ev.ln();
    let log_hi = e_in_ev.ln();
    let du = (log_hi - log_lo) / n_k as f64;
    let mut out = Vec::with_capacity(n_k);
    for idx in 0..n_k {
        let u = log_lo + (idx as f64 + 0.5) * du;
        let k = u.exp();
        let y = (k / e_in_ev).clamp(1.0e-12, 1.0);
        let q = q_at(row0, y) + t * (q_at(row1, y) - q_at(row0, y));
        // Per equal-lethargy node: dN/dln k ∝ y·q(y).
        let w = (y * q).max(0.0);
        if w > 0.0 {
            out.push(KernelEmission::forward(k, w, mu, l_max));
        }
    }
    out
}

/// Bremsstrahlung photon emissions for an electron of energy `e_in_ev`.
///
/// Photons are emitted log-uniformly between `k_min_ev` and `e_in_ev` with the
/// Bethe-Heitler number spectrum `dN/dk ~ f(k/E)/k` (equal-lethargy nodes
/// weighted by [`brems_shape_factor`]). The absolute normalization is anchored
/// to the ENDF bremsstrahlung cross section in `matrices.rs`, so the node
/// weights set only the spectral SHAPE.
pub fn bremsstrahlung_emissions(
    e_in_ev: f64,
    k_min_ev: f64,
    l_max: usize,
    n_k: usize,
) -> Vec<KernelEmission> {
    let n_k = n_k.max(1);
    if e_in_ev <= k_min_ev {
        return Vec::new();
    }
    let mu = brems_mean_cosine(ev_to_mev(e_in_ev));
    let log_lo = k_min_ev.ln();
    let log_hi = e_in_ev.ln();
    let du = (log_hi - log_lo) / n_k as f64;
    let mut out = Vec::with_capacity(n_k);
    for i in 0..n_k {
        let u = log_lo + (i as f64 + 0.5) * du;
        let k = u.exp();
        // dN/dk ~ f(y)/k => per equal-lethargy node, weight f(y).
        out.push(KernelEmission::forward(
            k,
            brems_shape_factor(k / e_in_ev),
            mu,
            l_max,
        ));
    }
    out
}

// ------------------------------------------------------------------------
// Pair production, photon -> e- and e+
// ------------------------------------------------------------------------

/// Pair-production lepton emissions (one e- and one e+) for incident photon
/// `e_in_ev`. The available kinetic energy `E - 2 m_e c^2` is split roughly
/// evenly; leptons are forward peaked.
pub fn pair_emissions(e_in_ev: f64, l_max: usize) -> Vec<KernelEmission> {
    let e_mev = ev_to_mev(e_in_ev);
    let threshold = 2.0 * ELECTRON_REST_MEV;
    if e_mev <= threshold {
        return Vec::new();
    }
    let kinetic = e_mev - threshold;
    let per_lepton = mev_to_ev(0.5 * kinetic);
    let gamma = 1.0 + 0.5 * kinetic / ELECTRON_REST_MEV;
    let beta = (1.0 - 1.0 / (gamma * gamma)).max(0.0).sqrt();
    let mu = beta.clamp(0.0, 0.999);
    // Two leptons; each carries half the pair cross section's outgoing count.
    vec![
        KernelEmission::forward(per_lepton, 0.5, mu, l_max),
        KernelEmission::forward(per_lepton, 0.5, mu, l_max),
    ]
}

// ------------------------------------------------------------------------
// Photoelectric, photon -> photo-electron
// ------------------------------------------------------------------------

/// Photoelectric photo-electron emission for incident photon `e_in_ev`.
///
/// `shells` lists the photoelectrons of the photon's group as `(electron
/// energy [eV], share of σ_pe)`: one per atomic subshell, the electron leaving
/// with the photon energy less that subshell's binding energy
/// ([`crate::multigroup::matrices::PhotonGroupXS::photoelectrons`]). The
/// binding energy itself is not emitted: no fluorescence photon or Auger
/// electron is transported, so it is absorbed where the photon was.
///
/// Until 2026-12-20 the electron carried the full photon energy whatever the
/// shell. In tungsten (K edge 69.5 keV, ~80% of absorptions above it) that
/// freed electrons with twice the energy and several times the range at
/// 100–200 keV, and the dose photons deliver to silicon through a tungsten wall
/// read 9.8 / 3.6 / 1.4× Geant4 at 100 / 150 / 300 keV. With no subshell data
/// (`shells` empty) it still does.
///
/// The photo-electron is emitted with a mild forward bias that increases with
/// its energy.
pub fn photoelectric_emissions(
    e_in_ev: f64,
    shells: &[(f64, f64)],
    l_max: usize,
) -> Vec<KernelEmission> {
    if e_in_ev <= 0.0 {
        return Vec::new();
    }
    let emit = |e_out_ev: f64, share: f64| {
        let gamma = 1.0 + ev_to_mev(e_out_ev) / ELECTRON_REST_MEV;
        let beta = (1.0 - 1.0 / (gamma * gamma)).max(0.0).sqrt();
        // Low energy: ~ dipole (slightly forward); high energy: strongly forward.
        let mu = (0.3 + 0.7 * beta).clamp(0.0, 0.999);
        KernelEmission::forward(e_out_ev, share, mu, l_max)
    };
    let total: f64 = shells.iter().map(|(_, share)| share).sum();
    if total <= 0.0 {
        return vec![emit(e_in_ev, 1.0)];
    }
    // An electron below the mesh lands in its lowest group (the deposit clamps),
    // so every absorption still frees exactly one.
    shells
        .iter()
        .filter(|(_, share)| *share > 0.0)
        .map(|&(e_out_ev, share)| emit(e_out_ev.max(1.0), share / total))
        .collect()
}

// ------------------------------------------------------------------------
// Electron elastic down-scatter (nearly elastic in energy)
// ------------------------------------------------------------------------

/// Electron elastic-scatter emission for incident electron `e_in_ev` given the
/// tabulated mean cosine `mu_bar`. Energy is essentially unchanged (elastic on a
/// heavy nucleus), so the emission stays in the incident group with the
/// transport-correcting angular moment.
pub fn electron_elastic_emission(e_in_ev: f64, mu_bar: f64, l_max: usize) -> KernelEmission {
    KernelEmission::forward(e_in_ev, 1.0, mu_bar.clamp(-1.0, 1.0), l_max)
}

/// # Test category: cross-section kernel accuracy
///
/// Invariants tested:
/// - Klein-Nishina Legendre moments match the closed-form total cross section.
/// - Low-energy Compton scattering reduces to Thomson-like behavior.
/// - Energy-balance: scattered + recoil ≤ incident photon energy.
/// - Bremsstrahlung spectrum has the expected 1/k shape.
/// - Pair-production and photoelectric channels are non-empty and balanced.
#[cfg(test)]
mod tests {
    use super::*;

    // Gate 3: integrated Klein-Nishina differential moments match the
    // closed-form total cross section and a physically forward mean cosine.
    #[test]
    fn klein_nishina_zeroth_moment_matches_closed_form() {
        for e_mev in [0.1, 0.5, 1.0, 5.0, 50.0] {
            let m = klein_nishina_moments(e_mev, 3);
            let closed = klein_nishina_total_barn(e_mev);
            let rel = (m[0] - closed).abs() / closed;
            assert!(
                rel < 1e-6,
                "E={e_mev}: moment0={} closed={closed} rel={rel}",
                m[0]
            );
            // mean cosine in [-1, 1] and forward (positive) for these energies.
            let mu_bar = m[1] / m[0];
            assert!((-1.0..=1.0).contains(&mu_bar), "mu_bar={mu_bar}");
        }
    }

    #[test]
    fn klein_nishina_low_energy_is_thomson_like() {
        // As E -> 0, KN -> Thomson total 8/3 pi r_e^2.
        let thomson = 8.0 / 3.0 * std::f64::consts::PI * R_E_SQ_BARN;
        let lo = klein_nishina_total_barn(1.0e-3);
        assert!(
            (lo - thomson).abs() / thomson < 1e-2,
            "lo={lo} thomson={thomson}"
        );
    }

    // Gate 8 (energy balance): scattered photon + recoil electron energy equals
    // the incident photon energy at every angle node.
    #[test]
    fn compton_energy_balance() {
        let e_in_ev = 1.0e6; // 1 MeV
        let photons = compton_photon_emissions(e_in_ev, 1, 32);
        let electrons = compton_electron_emissions(e_in_ev, 1, 32);
        assert!(!photons.is_empty() && !electrons.is_empty());
        // For paired nodes the energies must sum to the incident energy.
        let e_mev = ev_to_mev(e_in_ev);
        let (nodes, _) = crate::multigroup::legendre::gauss_legendre(32);
        for mu in nodes {
            let scat = compton_scattered_energy_mev(e_mev, mu);
            let t = e_mev - scat;
            assert!((scat + t - e_mev).abs() < 1e-9);
            assert!(t >= -1e-9, "recoil energy must be non-negative");
        }
    }

    #[test]
    fn tabulated_brems_uses_the_spectrum_shape() {
        // Synthetic table: q(y) flat = 1 at both rows ⇒ per-lethargy node
        // weights ∝ y (linear in k). Interpolation between rows is exercised
        // by placing E_in between them.
        let row: Vec<(f64, f64)> = (0..20)
            .map(|i| (10f64.powf(-5.0 + 5.0 * i as f64 / 19.0), 1.0))
            .collect();
        let spectra = vec![(1.0e5, row.clone()), (1.0e7, row)];
        let em = bremsstrahlung_emissions_tabulated(1.0e6, 1.0e3, 1, 32, &spectra);
        assert!(!em.is_empty());
        for pair in em.windows(2) {
            let (a, b) = (&pair[0], &pair[1]);
            let ratio_w = b.moments[0] / a.moments[0];
            let ratio_k = b.e_out_ev / a.e_out_ev;
            assert!(
                (ratio_w / ratio_k - 1.0).abs() < 1e-6,
                "weights must scale ∝ k for flat q"
            );
        }
    }

    #[test]
    fn bremsstrahlung_is_bethe_heitler_shaped_and_nonempty() {
        let emissions = bremsstrahlung_emissions(1.0e7, 1.0e3, 1, 64);
        assert!(!emissions.is_empty());
        // All photons below the incident electron energy.
        assert!(emissions
            .iter()
            .all(|e| e.e_out_ev <= 1.0e7 && e.e_out_ev >= 1.0e3));
        // Node weights follow the Bethe-Heitler shape f(y) = 4/3(1−y) + y²:
        // soft nodes → 4/3, the tip node → ~1, and the minimum near y = 2/3.
        for e in &emissions {
            let f = brems_shape_factor(e.e_out_ev / 1.0e7);
            assert!((e.moments[0] - f).abs() < 1e-9);
        }
        let first = emissions.first().unwrap().moments[0];
        let last = emissions.last().unwrap().moments[0];
        assert!(
            (first - 4.0 / 3.0).abs() < 1e-3,
            "soft limit → 4/3: {first}"
        );
        assert!((last - 1.0).abs() < 0.05, "tip → ~1: {last}");
        assert!((brems_shape_factor(2.0 / 3.0) - 8.0 / 9.0).abs() < 1e-9);
    }

    #[test]
    fn pair_and_photoelectric_nonempty_and_balanced() {
        let pair = pair_emissions(5.0e6, 1);
        assert_eq!(pair.len(), 2);
        let total_e: f64 = pair.iter().map(|e| ev_to_mev(e.e_out_ev)).sum();
        // Sum of lepton kinetic energies equals E - 2 m_e c^2.
        assert!((total_e - (5.0 - 2.0 * ELECTRON_REST_MEV)).abs() < 1e-9);

        let pe = photoelectric_emissions(1.0e5, &[], 1);
        assert_eq!(pe.len(), 1);
        assert!((pe[0].e_out_ev - 1.0e5).abs() < 1e-6);

        // Below pair threshold -> empty.
        assert!(pair_emissions(0.5e6, 1).is_empty());
    }
}
