//! Elemental stopping powers and Bragg additivity.
//!
//! **Not used to build libraries any more** — `crate::stopping_db` builds every
//! material's stopping from the database in `data/reference/stopping` (Bragg
//! additivity over its element tables for a user material). Kept as an
//! independent analytic cross-check (`tests/bragg_stopping.rs`).
//!
//! Historical: `em_stopping.h5` carried NIST curves for compendium ids 0–410 only (and even
//! those were Z/A-scaled aluminium outside the seven materials in
//! `data/xs_sample/stopping_power.csv`). A **user-defined** material (id ≥ 411) had
//! no row at all, so `ElectronStoppingLookup::material_points` returned `None` and
//! the multigroup build silently used an empty table — zero ionization slowdown for
//! protons and electrons, in a library that still reported `adjoint_ready`.
//!
//! This module closed that gap (before `stopping_db` replaced it) by computing the stopping power from the material's
//! elemental composition, which is always known (the compendium/user CSV stores
//! per-element weight fractions):
//!
//! ```text
//! S_material(E) = Σ_i w_i · S_element_i(E)          (Bragg additivity)
//! ```
//!
//! Bragg additivity ignores chemical binding — the outer-shell electrons that
//! dominate stopping below ~100 keV/u are perturbed by molecular structure. ICRU 37
//! puts the error at a few percent for the compounds where it has been measured
//! (worst for hydrogen-bearing compounds and low-energy protons); it is the standard
//! approximation and is what NIST itself uses for compounds without measurements.
//!
//! ## Accuracy of the elemental models
//!
//! - **Protons, above the Bragg peak**: Bethe with the Sternheimer density-effect
//!   correction. No shell correction, which is the dominant omission — a few percent
//!   at 1 MeV, growing as the energy falls toward the peak.
//! - **Protons, below the Bragg peak**: Bethe turns over and then goes negative, so
//!   below the peak this switches to the Lindhard–Scharff velocity-proportional form
//!   `S ∝ √E`, anchored at the peak so the curve is continuous. This is the right
//!   *shape* for the low-energy branch but only order-of-magnitude accurate; sub-MeV
//!   protons have sub-micron range and deposit locally, so they matter for the CSDA
//!   slowing-down operator, not for transport across a shield.
//! - **Electrons**: Berger–Seltzer collision stopping (the ICRU 37 formula ESTAR
//!   itself evaluates) plus a complete-screening radiative term. The multigroup
//!   electron block wants ESTAR **totals** — the brems block is production-only and
//!   does not decrement the primary — so both are summed here.
//!
//! Verified against the seven real-data materials in `data/xs_sample` by
//! `tests/bragg_stopping.rs`.

use crate::types::{ElementFraction, StoppingRow};

/// Classical electron radius squared × 2π N_A m_e c², the Bethe coefficient
/// `K = 4π N_A r_e² m_e c²` [MeV cm² / mol].
const BETHE_K: f64 = 0.307075;
/// Electron rest energy [MeV].
const M_E_C2: f64 = 0.510_998_95;
/// Proton rest energy [MeV].
const M_P_C2: f64 = 938.272_088;
/// Fine-structure constant.
const ALPHA: f64 = 7.297_352_569e-3;
/// Avogadro [1/mol].
const N_A: f64 = 6.022_140_76e23;
/// Classical electron radius [cm].
const R_E: f64 = 2.817_940_326e-13;

/// ICRU 37 mean excitation energies I [eV], indexed by Z (index 0 unused).
///
/// These are the values NIST's ESTAR/PSTAR/ASTAR use for the elements; the compound
/// I is not needed here because Bragg additivity mixes the elemental stopping
/// powers, not the excitation energies.
const MEAN_EXCITATION_EV: [f64; 93] = [
    0.0, // Z=0 placeholder
    19.2, 41.8, 40.0, 63.7, 76.0, 78.0, 82.0, 95.0, 115.0, 137.0, // H..Ne
    149.0, 156.0, 166.0, 173.0, 173.0, 180.0, 174.0, 188.0, 190.0, 191.0, // Na..Ca
    216.0, 233.0, 245.0, 257.0, 272.0, 286.0, 297.0, 311.0, 322.0, 330.0, // Sc..Zn
    334.0, 350.0, 347.0, 348.0, 343.0, 352.0, 363.0, 366.0, 379.0, 393.0, // Ga..Zr
    417.0, 424.0, 428.0, 441.0, 449.0, 470.0, 470.0, 469.0, 488.0, 488.0, // Nb..Sn
    487.0, 485.0, 491.0, 482.0, 488.0, 491.0, 501.0, 523.0, 535.0, 546.0, // Sb..Nd
    560.0, 574.0, 580.0, 591.0, 614.0, 628.0, 650.0, 658.0, 674.0, 684.0, // Pm..Yb
    694.0, 705.0, 718.0, 727.0, 736.0, 746.0, 757.0, 790.0, 790.0, 800.0, // Lu..Hg
    810.0, 823.0, 823.0, 830.0, 825.0, 794.0, 827.0, 826.0, 841.0, 847.0, // Tl..Th
    878.0, 890.0, // Pa, U
];

/// Mean excitation energy [eV] for element `z`, extrapolated as the usual
/// `I ≈ 10·Z` eV beyond the tabulated range.
pub fn mean_excitation_ev(z: u32) -> f64 {
    MEAN_EXCITATION_EV
        .get(z as usize)
        .copied()
        .filter(|i| *i > 0.0)
        .unwrap_or(10.0 * z as f64)
}

/// Sternheimer density-effect correction δ for a condensed element, via the
/// plasma-energy form. `electron_density_per_cm3` is `N_A ρ Z / A`.
///
/// Uses the asymptotic `δ → 2 ln(ħω_p/I) + 2 ln(βγ) − 1` above the onset and tapers
/// to zero below it. The correction only bites above ~1 GeV for protons, where it
/// reaches a few percent; the taper avoids a discontinuity at the onset.
fn density_effect(beta_gamma: f64, i_ev: f64, electron_density_per_cm3: f64) -> f64 {
    if beta_gamma <= 0.0 || electron_density_per_cm3 <= 0.0 {
        return 0.0;
    }
    // Plasma energy [eV]: ħω_p = sqrt(4π n_e r_e³) · m_e c² / α, in NIST's units
    // this is 28.816 · sqrt(ρ Z/A) eV; expressed from n_e directly:
    let hbar_omega_p_ev = (4.0 * std::f64::consts::PI * electron_density_per_cm3 * R_E.powi(3))
        .sqrt()
        * M_E_C2
        * 1.0e6
        / ALPHA;
    let asymptotic = 2.0 * (hbar_omega_p_ev / i_ev).ln() + 2.0 * beta_gamma.ln() - 1.0;
    asymptotic.max(0.0)
}

/// Maximum energy transferable to a free electron by a heavy projectile of mass
/// `m_projectile_mev` [MeV].
fn t_max_mev(beta: f64, gamma: f64, m_projectile_mev: f64) -> f64 {
    let ratio = M_E_C2 / m_projectile_mev;
    2.0 * M_E_C2 * beta * beta * gamma * gamma / (1.0 + 2.0 * gamma * ratio + ratio * ratio)
}

/// Bethe electronic mass stopping power [MeV cm²/g] for a charge-`z_proj` projectile
/// of mass `m_projectile_mev` at kinetic energy `energy_mev` in element `z`.
///
/// Returns `None` below the validity floor (where the bracket goes non-positive) so
/// the caller can switch to the low-energy branch.
fn bethe_mass_stopping(
    z: u32,
    a_g_mol: f64,
    density_g_cm3: f64,
    z_proj: f64,
    m_projectile_mev: f64,
    energy_mev: f64,
) -> Option<f64> {
    if energy_mev <= 0.0 || a_g_mol <= 0.0 {
        return None;
    }
    let gamma = 1.0 + energy_mev / m_projectile_mev;
    let beta_sq = 1.0 - 1.0 / (gamma * gamma);
    if beta_sq <= 0.0 {
        return None;
    }
    let beta = beta_sq.sqrt();
    let i_mev = mean_excitation_ev(z) * 1.0e-6;
    let t_max = t_max_mev(beta, gamma, m_projectile_mev);
    let n_e = N_A * density_g_cm3 * z as f64 / a_g_mol;
    let delta = density_effect(beta * gamma, mean_excitation_ev(z), n_e);

    let bracket = 0.5 * (2.0 * M_E_C2 * beta_sq * gamma * gamma * t_max / (i_mev * i_mev)).ln()
        - beta_sq
        - 0.5 * delta;
    if bracket <= 0.0 {
        return None;
    }
    Some(BETHE_K * z_proj * z_proj * (z as f64 / a_g_mol) / beta_sq * bracket)
}

/// Proton (or heavier-ion, via `z_proj`/`m_projectile_mev`) mass stopping power
/// [MeV cm²/g] in element `z`, valid over the whole multigroup mesh.
///
/// Bethe above the Bragg peak; below it, the Lindhard–Scharff velocity-proportional
/// branch `S = S_peak · √(E/E_peak)` anchored at the peak so the curve is continuous
/// and correctly falls to zero at zero energy (Bethe instead turns over and goes
/// negative, which is what makes it unusable as a CSDA operator at low energy).
pub fn ion_mass_stopping(
    z: u32,
    a_g_mol: f64,
    density_g_cm3: f64,
    z_proj: f64,
    m_projectile_mev: f64,
    energy_mev: f64,
) -> f64 {
    if energy_mev <= 0.0 {
        return 0.0;
    }
    let (e_peak, s_peak) = bragg_peak(z, a_g_mol, density_g_cm3, z_proj, m_projectile_mev);
    if e_peak <= 0.0 {
        return 0.0;
    }
    // Branch on the PEAK ENERGY, not on the local slope. A local "is it rising?"
    // probe misfires above minimum ionization, where the relativistic rise makes
    // dS/dE positive again — that sent GeV protons in tungsten down the √E branch
    // and produced stopping powers ~2600x too large.
    if energy_mev >= e_peak {
        if let Some(s) = bethe_mass_stopping(
            z,
            a_g_mol,
            density_g_cm3,
            z_proj,
            m_projectile_mev,
            energy_mev,
        ) {
            return s;
        }
        return s_peak;
    }
    s_peak * (energy_mev / e_peak).sqrt()
}

/// Locate the Bethe maximum (the Bragg peak) by scanning the mesh in log-energy.
/// Scaled by mass so heavier ions are handled on the same energy-per-nucleon basis.
fn bragg_peak(
    z: u32,
    a_g_mol: f64,
    density_g_cm3: f64,
    z_proj: f64,
    m_projectile_mev: f64,
) -> (f64, f64) {
    let scale = m_projectile_mev / M_P_C2;
    let (mut best_e, mut best_s) = (0.0, 0.0);
    // Protons peak near 80 keV; scan 10 keV–10 MeV per nucleon to bracket every element.
    for i in 0..=300 {
        let e = (0.01f64).powf(1.0 - i as f64 / 300.0) * (10.0f64).powf(i as f64 / 300.0) * scale;
        if let Some(s) = bethe_mass_stopping(z, a_g_mol, density_g_cm3, z_proj, m_projectile_mev, e)
        {
            if s > best_s {
                best_s = s;
                best_e = e;
            }
        }
    }
    (best_e, best_s)
}

/// Berger–Seltzer electron **collision** mass stopping power [MeV cm²/g] in element
/// `z` — the ICRU 37 formula ESTAR evaluates.
pub fn electron_collision_mass_stopping(
    z: u32,
    a_g_mol: f64,
    density_g_cm3: f64,
    energy_mev: f64,
) -> f64 {
    if energy_mev <= 0.0 || a_g_mol <= 0.0 {
        return 0.0;
    }
    let tau = energy_mev / M_E_C2; // kinetic energy in units of m_e c²
    let gamma = tau + 1.0;
    let beta_sq = 1.0 - 1.0 / (gamma * gamma);
    if beta_sq <= 0.0 {
        return 0.0;
    }
    let i_over_mc2 = mean_excitation_ev(z) * 1.0e-6 / M_E_C2;
    let n_e = N_A * density_g_cm3 * z as f64 / a_g_mol;
    let delta = density_effect(beta_sq.sqrt() * gamma, mean_excitation_ev(z), n_e);

    // F⁻(τ) for electrons (indistinguishable-particle Møller kinematics).
    let f_minus =
        1.0 - beta_sq + (tau * tau / 8.0 - (2.0 * tau + 1.0) * 2.0f64.ln()) / (gamma * gamma);
    let bracket =
        (tau * tau * (tau + 2.0) / (2.0 * i_over_mc2 * i_over_mc2)).ln() + f_minus - delta;
    if bracket <= 0.0 {
        return 0.0;
    }
    // 0.5·K = 2π r_e² m_e c² N_A, the electron collision coefficient.
    0.5 * BETHE_K * (z as f64 / a_g_mol) / beta_sq * bracket
}

/// Electron **radiative** (bremsstrahlung) mass stopping power [MeV cm²/g], as a
/// ratio to the collision term via Rossi's "800 rule": `S_rad/S_col = (Z+1.2)·E/800`
/// with E in MeV.
///
/// This is the same form `physics::lepton::electron::mechanisms::bremsstrahlung`
/// uses, kept deliberately identical so the multigroup CSD channel and the
/// continuous-transport brems split agree. It replaced a critical-energy
/// (`E_c = 610/(Z+1.24)`) interpolation there because that badly over-estimates the
/// radiative share at E << E_c. A complete-screening cross section was tried here
/// first and lands ~20% low around 20-50 MeV, where screening is not yet complete.
pub fn electron_radiative_mass_stopping(
    z: u32,
    a_g_mol: f64,
    density_g_cm3: f64,
    energy_mev: f64,
) -> f64 {
    if energy_mev <= 0.0 || a_g_mol <= 0.0 || z == 0 {
        return 0.0;
    }
    let r = (z as f64 + 1.2) * energy_mev / 800.0;
    electron_collision_mass_stopping(z, a_g_mol, density_g_cm3, energy_mev) * r
}

/// A material's mass stopping power [MeV cm²/g] by Bragg additivity over its
/// elemental composition. `density_g_cm3` only enters the density-effect correction.
pub fn bragg_mass_stopping(
    particle: &str,
    elements: &[&ElementFraction],
    density_g_cm3: f64,
    energy_mev: f64,
) -> f64 {
    let total_w: f64 = elements.iter().map(|e| e.weight_fraction).sum();
    if total_w <= 0.0 {
        return 0.0;
    }
    let mut sum = 0.0;
    for e in elements {
        let w = e.weight_fraction / total_w;
        if w <= 0.0 || e.z == 0 {
            continue;
        }
        let a = crate::evaluated::element_atomic_mass(e.z);
        let s = match particle {
            "electron" => {
                electron_collision_mass_stopping(e.z, a, density_g_cm3, energy_mev)
                    + electron_radiative_mass_stopping(e.z, a, density_g_cm3, energy_mev)
            }
            "proton" => ion_mass_stopping(e.z, a, density_g_cm3, 1.0, M_P_C2, energy_mev),
            "deuteron" => ion_mass_stopping(e.z, a, density_g_cm3, 1.0, 2.0 * M_P_C2, energy_mev),
            "triton" => ion_mass_stopping(e.z, a, density_g_cm3, 1.0, 3.0 * M_P_C2, energy_mev),
            "he3" => ion_mass_stopping(e.z, a, density_g_cm3, 2.0, 3.0 * M_P_C2, energy_mev),
            "alpha" => ion_mass_stopping(e.z, a, density_g_cm3, 2.0, 4.0 * M_P_C2, energy_mev),
            _ => 0.0,
        };
        sum += w * s;
    }
    sum
}

/// Log-spaced energy grid [MeV] the synthesized curves are tabulated on. Spans the
/// widest multigroup mesh in the repo (1 keV electron floor to a 2 GeV hadron top)
/// with enough points that the log-x/linear-y interpolation in the lookups is smooth
/// across the Bragg peak.
fn synthesis_energy_grid() -> Vec<f64> {
    const N: usize = 240;
    let (lo, hi) = (1.0e-4f64, 3.0e3f64);
    (0..=N)
        .map(|i| lo * (hi / lo).powf(i as f64 / N as f64))
        .collect()
}

/// Synthesize stopping rows for `material_id` from its elemental composition.
///
/// Produces one curve per charged particle the multigroup and transport paths ask
/// for. Returns empty when the material has no element rows (nothing to mix).
pub fn synthesize_stopping_rows(
    material_id: u16,
    elements: &[ElementFraction],
    density_g_cm3: f64,
) -> Vec<StoppingRow> {
    let fractions: Vec<&ElementFraction> = elements
        .iter()
        .filter(|e| e.material_id == material_id)
        .collect();
    if fractions.is_empty() {
        return Vec::new();
    }
    let grid = synthesis_energy_grid();
    let mut rows = Vec::with_capacity(grid.len() * 6);
    for particle in ["proton", "electron", "alpha", "deuteron", "triton", "he3"] {
        for &e in &grid {
            let dedx = bragg_mass_stopping(particle, &fractions, density_g_cm3, e);
            if !dedx.is_finite() || dedx <= 0.0 {
                continue;
            }
            rows.push(StoppingRow {
                material_id,
                particle: particle.to_string(),
                energy_mev: e,
                dedx_mev_cm2_g: dedx,
            });
        }
    }
    rows
}

#[cfg(test)]
mod tests {
    use super::*;

    fn elem(z: u32, w: f64) -> ElementFraction {
        ElementFraction {
            material_id: 0,
            element: format!("Z{z}"),
            z,
            weight_fraction: w,
            atom_fraction: w,
            atom_density_atoms_b_cm: 0.0,
        }
    }

    /// PSTAR aluminium, from `data/xs_sample/stopping_power.csv` (the repo's
    /// ground truth, pinned by tests/estar_stopping_check.rs).
    #[test]
    fn proton_stopping_matches_pstar_aluminium() {
        let al = [elem(13, 1.0)];
        let refs = [(1.0, 172.0), (10.0, 33.76), (100.0, 5.678)];
        for (e, expected) in refs {
            let s = bragg_mass_stopping("proton", &al.iter().collect::<Vec<_>>(), 2.699, e);
            let r = s / expected;
            assert!(
                (0.90..=1.10).contains(&r),
                "proton dE/dx Al @{e} MeV = {s:.4} vs PSTAR {expected} (ratio {r:.3})"
            );
        }
    }

    /// ESTAR aluminium TOTALS (collision + radiative), from
    /// `data/xs_sample/stopping_power.csv`.
    #[test]
    fn electron_stopping_matches_estar_aluminium() {
        let al = [elem(13, 1.0)];
        let refs = [(1.0, 1.486), (10.0, 1.921), (100.0, 5.561)];
        for (e, expected) in refs {
            let s = bragg_mass_stopping("electron", &al.iter().collect::<Vec<_>>(), 2.699, e);
            let r = s / expected;
            assert!(
                (0.80..=1.20).contains(&r),
                "electron dE/dx Al @{e} MeV = {s:.4} vs ESTAR {expected} (ratio {r:.3})"
            );
        }
    }

    /// The low-energy branch must stay positive and monotone rising toward the peak —
    /// the property that makes it usable as a CSDA operator (Bethe alone goes negative).
    #[test]
    fn low_energy_proton_branch_is_positive_and_rising() {
        let al: Vec<&ElementFraction> = vec![];
        let owned = [elem(13, 1.0)];
        let _ = al;
        let f: Vec<&ElementFraction> = owned.iter().collect();
        let mut prev = 0.0;
        for i in 0..40 {
            let e = 1.0e-4 * (10.0f64).powf(i as f64 / 20.0); // 0.1 keV → ~10 keV
            let s = bragg_mass_stopping("proton", &f, 2.699, e);
            assert!(s > 0.0, "proton dE/dx must be positive at {e} MeV, got {s}");
            assert!(s >= prev, "low-energy branch must rise with E ({e} MeV)");
            prev = s;
        }
    }

    /// Bragg additivity is linear in weight fraction by construction.
    #[test]
    fn mixing_is_linear_in_weight_fraction() {
        let pure_h: Vec<ElementFraction> = vec![elem(1, 1.0)];
        let pure_o: Vec<ElementFraction> = vec![elem(8, 1.0)];
        let water = [elem(1, 0.1119), elem(8, 0.8881)];
        let (e, rho) = (10.0, 1.0);
        let s_h = bragg_mass_stopping("proton", &pure_h.iter().collect::<Vec<_>>(), rho, e);
        let s_o = bragg_mass_stopping("proton", &pure_o.iter().collect::<Vec<_>>(), rho, e);
        let s_mix = bragg_mass_stopping("proton", &water.iter().collect::<Vec<_>>(), rho, e);
        let expected = 0.1119 * s_h + 0.8881 * s_o;
        assert!(
            (s_mix / expected - 1.0).abs() < 1.0e-12,
            "mix {s_mix} != {expected}"
        );
    }

    /// Every element must give a usable curve — no NaN, no zero, across the mesh.
    #[test]
    fn all_elements_produce_finite_positive_curves() {
        for z in 1..=92u32 {
            let owned = [elem(z, 1.0)];
            let f: Vec<&ElementFraction> = owned.iter().collect();
            for e in [1.0e-3, 1.0e-1, 1.0, 10.0, 100.0, 1000.0] {
                for p in ["proton", "electron"] {
                    let s = bragg_mass_stopping(p, &f, 5.0, e);
                    assert!(
                        s.is_finite() && s > 0.0,
                        "{p} dE/dx Z={z} @{e} MeV = {s} (must be finite and positive)"
                    );
                }
            }
        }
    }
}
