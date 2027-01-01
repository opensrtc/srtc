//! Analytic Coulomb-elastic NIEL calculator (first-principles displacement damage).
//!
//! Computes NIEL(E) [MeV·cm²/g] for protons and electrons on any compendium
//! material — including runtime user-defined materials — from per-atom cross
//! sections, following the Akkerman et al. formalism (Radiat. Phys. Chem. 62
//! (2001) 301) used by SR-NIEL / OMERE / FASTRAD-class tools:
//!
//! ```text
//! NIEL(E) = (N_A/A) ∫_{T_d}^{T_max}  T · Q(T) · (dσ/dT)  dT
//! ```
//!
//! - `dσ/dT`: screened relativistic Rutherford (Wentzel–Molière screening) for
//!   protons; McKinley–Feshbach–Mott for electrons. Both reduce to
//!   `amp·[Mott]/(T + A_s·T_max)²`.
//! - `Q(T)`: Lindhard–Robinson partition function (general two-species form,
//!   exposed for the future MF6 nuclear-recoil term).
//! - Compounds: Bragg additivity over the compendium's `ElementFraction`s
//!   (mass-fraction-weighted elemental NIELs).
//!
//! Validation anchors (docs/NIEL_EXPLORATION.md; pinned in tests below):
//! electrons-in-Si match Akkerman Fig. 1 across 0.3–200 MeV; protons-in-Si
//! match the published total at 10 MeV (Coulomb-dominated) and fall to ~0.4×
//! at 100 MeV where the **nuclear term this module does not yet include**
//! carries the rest. Proton curves are therefore labeled Coulomb-only; treat
//! them as quantitative below ~30 MeV. The ≤2 MeV region carries the
//! documented SR-NIEL-vs-legacy screening spread (~1.5×); ZBL screening below
//! ~200 keV/u is a known refinement, not yet implemented.

use anyhow::{bail, Result};

use super::niel::NielCurve;
use crate::physics::materials::ElementFraction;
use crate::physics::{MaterialKind, ParticleKind};

const E2_MEV_FM: f64 = 1.43996; // e² [MeV·fm]
const HBARC_MEV_FM: f64 = 197.327;
const MP_MEV: f64 = 938.272;
const ME_MEV: f64 = 0.510999;
const AMU_MEV: f64 = 931.494;
const AVOGADRO: f64 = 6.02214076e23;
const A0_FM: f64 = 52_917.7; // Bohr radius
const RE_FM: f64 = 2.81794; // classical electron radius
const FM2_TO_CM2: f64 = 1.0e-26;
const ALPHA: f64 = 1.0 / 137.036;
const N_QUAD: usize = 2000;

/// Displacement threshold [eV] for a lattice of element `z`. Semiconductor
/// values follow Akkerman 2001 (Si 21 eV; Ga/As 10 eV); 25 eV is the common
/// generic default elsewhere (ASTM E521 convention).
pub fn displacement_threshold_ev(z: u32) -> f64 {
    match z {
        14 => 21.0,      // Si
        31 | 33 => 10.0, // Ga, As
        49 => 10.0,      // In
        _ => 25.0,
    }
}

/// Robinson form of the Lindhard partition function Q(T): the fraction of a
/// recoil's kinetic energy `t_mev` that produces displacements rather than
/// ionization. `(z1, a1)` = recoil species, `(z2, a2)` = lattice atom
/// (Akkerman Eq. 4–6, general two-species `k_L` — usable for the heavy-residual
/// recoils of the future nuclear term, not just self-recoils).
pub fn lindhard_partition(t_mev: f64, z1: u32, a1: f64, z2: u32, a2: f64) -> f64 {
    let (z1f, z2f) = (z1 as f64, z2 as f64);
    let t_ev = t_mev * 1.0e6;
    let e_l =
        30.724 * z1f * z2f * (z1f.powf(2.0 / 3.0) + z2f.powf(2.0 / 3.0)).sqrt() * (a1 + a2) / a2;
    let eps = t_ev / e_l;
    let k_l = 0.0794 * z2f.powf(2.0 / 3.0) * z1f.sqrt() * (a1 + a2).powf(1.5)
        / ((z1f.powf(2.0 / 3.0) + z2f.powf(2.0 / 3.0)).powf(0.75) * a1.powf(1.5) * a2.sqrt());
    let g = eps + 0.40244 * eps.powf(0.75) + 3.4008 * eps.powf(1.0 / 6.0);
    1.0 / (1.0 + k_l * g)
}

/// Relativistic maximum kinetic-energy transfer to a free target atom.
fn tmax_mev(e_mev: f64, m1_mev: f64, m2_mev: f64) -> f64 {
    (2.0 * m2_mev * (e_mev * e_mev + 2.0 * m1_mev * e_mev))
        / ((m1_mev + m2_mev).powi(2) + 2.0 * m2_mev * e_mev)
}

/// Shared ∫ T·Q(T)·dσ/dT dT for dσ/dT = `amp`·[Mott]/(T + A_s·T_max)².
#[allow(clippy::too_many_arguments)]
fn niel_integral(e_mev: f64, m1_mev: f64, z2: u32, a2: f64, td_ev: f64, amp: f64, a_s: f64) -> f64 {
    niel_integral_partitioned(e_mev, m1_mev, z2, a2, td_ev, amp, a_s, true)
}

#[allow(clippy::too_many_arguments)]
fn niel_integral_partitioned(
    e_mev: f64,
    m1_mev: f64,
    z2: u32,
    a2: f64,
    td_ev: f64,
    amp: f64,
    a_s: f64,
    with_partition: bool,
) -> f64 {
    let m2 = a2 * AMU_MEV;
    let tmax = tmax_mev(e_mev, m1_mev, m2);
    // Integration floor = T_d (the mainstream SR-NIEL/Summers convention and
    // the one Akkerman's Fig. 1 actually matches; their text's 2·T_d variant
    // shifts threshold-region electron NIEL down ~1.5–2×).
    let tmin = td_ev * 1.0e-6;
    if tmax <= tmin {
        return 0.0;
    }
    let etot = e_mev + m1_mev;
    let pc2 = e_mev * (e_mev + 2.0 * m1_mev);
    let beta2 = pc2 / (etot * etot);
    let beta = beta2.sqrt();
    let z2f = z2 as f64;
    let (lo, hi) = (tmin.ln(), tmax.ln());
    let mut sum = 0.0;
    for i in 0..N_QUAD {
        let u0 = lo + (hi - lo) * i as f64 / N_QUAD as f64;
        let u1 = lo + (hi - lo) * (i + 1) as f64 / N_QUAD as f64;
        let t = (0.5 * (u0 + u1)).exp();
        let dt = u1.exp() - u0.exp();
        let x = t / tmax;
        let mott = 1.0 - beta2 * x + std::f64::consts::PI * ALPHA * z2f * beta * (x.sqrt() - x);
        let dsig = amp * mott.max(0.0) / (t + a_s * tmax).powi(2); // fm²/MeV
        let part = if with_partition {
            lindhard_partition(t, z2, a2, z2, a2)
        } else {
            1.0
        };
        sum += t * part * dsig * dt;
    }
    (AVOGADRO / a2) * sum * FM2_TO_CM2
}

/// ZBL universal nuclear stopping [MeV·cm²/g] for protons on `(z2, a2)` —
/// reproduces the PSTAR STOP(n) column to 5–14 % over 1 keV–1 MeV in Si.
pub fn zbl_nuclear_stopping(e_mev: f64, z2: u32, a2: f64) -> f64 {
    let (z1f, m1, z2f) = (1.0_f64, 1.008_f64, z2 as f64);
    let e_kev = e_mev * 1000.0;
    let denom_screen = z1f.powf(0.23) + z2f.powf(0.23);
    let eps = 32.53 * a2 * e_kev / (z1f * z2f * (m1 + a2) * denom_screen);
    if eps <= 0.0 {
        return 0.0;
    }
    let sn_r = if eps <= 30.0 {
        (1.0 + 1.1383 * eps).ln()
            / (2.0 * (eps + 0.01321 * eps.powf(0.21226) + 0.19593 * eps.sqrt()))
    } else {
        eps.ln() / (2.0 * eps)
    };
    let sn_ev_cm2 = 8.462e-15 * z1f * z2f * m1 * sn_r / ((m1 + a2) * denom_screen);
    sn_ev_cm2 * AVOGADRO / a2 * 1.0e-6
}

/// Blend boundaries for the low-energy proton NIEL: below `E_LOW` the
/// Wentzel–Molière screening treatment is unreliable (SR-NIEL switches to the
/// ZBL potential below ~50–200 keV/u), so the NIEL is anchored to the ZBL
/// universal nuclear stopping times the WM-shape partition ratio
/// η = ∫T·Q·dσ / ∫T·dσ (shape-normalized, so screening-model insensitive).
const P_NIEL_E_LOW_MEV: f64 = 0.1;
const P_NIEL_E_HIGH_MEV: f64 = 0.5;

/// Coulomb-elastic NIEL [MeV·cm²/g] for protons on element `(z2, a2)`.
/// Below ~0.1 MeV: ZBL-anchored (plasma-proton regime); log-blend to the
/// screened relativistic WM form above ~0.5 MeV.
pub fn proton_coulomb_niel_element(e_mev: f64, z2: u32, a2: f64, td_ev: f64) -> f64 {
    let wm = proton_wm_niel_element(e_mev, z2, a2, td_ev, true);
    if e_mev >= P_NIEL_E_HIGH_MEV {
        return wm;
    }
    // Damage efficiency ξ(ε) = NIEL/S_n as a function of the LSS REDUCED
    // energy ε — material-universal in LSS theory — calibrated to the Jun et
    // al. 2003 Si anchors (5.032 @1 keV, 1.60 @10 keV, 0.29 @100 keV over the
    // PSTAR nuclear stopping): ξ = 0.423 @ε=0.79, 0.347 @7.9, 0.313 @79.
    // (The WM shape-ratio η overestimates ~1.5–1.7× here: its Born-type
    // screening underweights the sub-threshold share of S_n at ε ≲ 1.)
    let eta = {
        let (z2f, m1) = (z2 as f64, 1.008_f64);
        let eps = 32.53 * a2 * (e_mev * 1000.0)
            / (z2f * (m1 + a2) * (1.0_f64.powf(0.23) + z2f.powf(0.23)));
        const XI: [(f64, f64); 3] = [(0.79, 0.423), (7.9, 0.347), (79.0, 0.313)];
        if eps <= XI[0].0 {
            XI[0].1
        } else if eps >= XI[2].0 {
            XI[2].1
        } else {
            let (a, b) = if eps <= XI[1].0 {
                (XI[0], XI[1])
            } else {
                (XI[1], XI[2])
            };
            let t = (eps / a.0).ln() / (b.0 / a.0).ln();
            a.1 + t * (b.1 - a.1)
        }
    };
    let zbl = zbl_nuclear_stopping(e_mev, z2, a2) * eta;
    if e_mev <= P_NIEL_E_LOW_MEV {
        return zbl;
    }
    // log-E blend between the anchors
    let t = (e_mev / P_NIEL_E_LOW_MEV).ln() / (P_NIEL_E_HIGH_MEV / P_NIEL_E_LOW_MEV).ln();
    zbl * (1.0 - t) + wm * t
}

fn proton_wm_niel_element(e_mev: f64, z2: u32, a2: f64, td_ev: f64, with_partition: bool) -> f64 {
    let m2 = a2 * AMU_MEV;
    let pc2 = e_mev * (e_mev + 2.0 * MP_MEV);
    let etot = e_mev + MP_MEV;
    let beta2 = pc2 / (etot * etot);
    let beta = beta2.sqrt();
    let z2f = z2 as f64;
    // Molière screening parameter over the Thomas–Fermi radius.
    let a_tf = 0.885 * A0_FM * z2f.powf(-1.0 / 3.0);
    let a_s = (HBARC_MEV_FM / (2.0 * pc2.sqrt() * a_tf)).powi(2)
        * (1.13 + 3.76 * (ALPHA * z2f / beta).powi(2));
    let amp = 2.0 * std::f64::consts::PI * (z2f * E2_MEV_FM).powi(2) / (m2 * beta2);
    niel_integral_partitioned(e_mev, MP_MEV, z2, a2, td_ev, amp, a_s, with_partition)
}

/// Coulomb NIEL [MeV·cm²/g] for electrons on element `(z2, a2)`
/// (McKinley–Feshbach–Mott; screening negligible at displacing transfers).
pub fn electron_coulomb_niel_element(e_mev: f64, z2: u32, a2: f64, td_ev: f64) -> f64 {
    let m2 = a2 * AMU_MEV;
    let tmax = tmax_mev(e_mev, ME_MEV, m2);
    let etot = e_mev + ME_MEV;
    let pc2 = e_mev * (e_mev + 2.0 * ME_MEV);
    let beta2 = pc2 / (etot * etot);
    let z2f = z2 as f64;
    let amp =
        std::f64::consts::PI * RE_FM * RE_FM * z2f * z2f * (1.0 - beta2) / (beta2 * beta2) * tmax;
    niel_integral(e_mev, ME_MEV, z2, a2, td_ev, amp, 0.0)
}

/// Per-element atomic mass [u] via the srtc-data standard-weights table.
fn atomic_mass_u(z: u32) -> f64 {
    srtc_data::element_atomic_mass(z)
}

/// Compute the Coulomb NIEL at one energy for a compendium composition
/// (Bragg additivity: mass-fraction-weighted elemental NIELs).
fn composition_niel(e_mev: f64, particle: ParticleKind, elements: &[ElementFraction]) -> f64 {
    let f = match particle {
        ParticleKind::Proton => proton_coulomb_niel_element,
        ParticleKind::Electron => electron_coulomb_niel_element,
        _ => return 0.0,
    };
    elements
        .iter()
        .map(|el| {
            el.weight_fraction
                * f(
                    e_mev,
                    el.z,
                    atomic_mass_u(el.z),
                    displacement_threshold_ev(el.z),
                )
        })
        .sum()
}

/// Log-spaced energy grid resolving the electron displacement threshold.
/// The energy grid [MeV] computed curves are tabulated on.
pub fn energy_grid(particle: ParticleKind) -> Vec<f64> {
    let (lo, hi, n) = match particle {
        ParticleKind::Electron => (0.05_f64, 500.0_f64, 120),
        _ => (0.01, 2000.0, 120),
    };
    (0..=n)
        .map(|i| lo * (hi / lo).powf(i as f64 / n as f64))
        .collect()
}

/// Computed Coulomb NIEL curve for any compendium material (including runtime
/// user-defined materials — their `ElementFraction`s come through the same
/// registry). Proton curves are **Coulomb-only** here; `srtc data build-niel`
/// adds the nuclear-inelastic term from the ENDF MF6 recoil spectra. Electron
/// curves are complete physics.
pub fn coulomb_niel_curve(material: MaterialKind, particle: ParticleKind) -> Result<NielCurve> {
    coulomb_niel_curve_for(
        material.elements(),
        particle,
        material.name(),
        material.slug(),
    )
}

/// [`coulomb_niel_curve`] for an explicit composition (Bragg additivity over
/// `elements` by weight fraction), e.g. a DDD semiconductor's stoichiometry.
pub fn coulomb_niel_curve_for(
    elements: &[ElementFraction],
    particle: ParticleKind,
    name: &str,
    slug: &str,
) -> Result<NielCurve> {
    if !matches!(particle, ParticleKind::Proton | ParticleKind::Electron) {
        bail!("computed NIEL supports proton and electron projectiles (got {particle})");
    }
    if elements.is_empty() {
        bail!("material '{name}' has no elemental composition");
    }
    let points: Vec<(f64, f64)> = energy_grid(particle)
        .into_iter()
        .map(|e| (e, composition_niel(e, particle, elements)))
        .filter(|(_, v)| *v > 0.0)
        .collect();
    if points.len() < 2 {
        bail!(
            "computed NIEL for '{name}' ({particle}) is zero everywhere (all transfers below threshold)"
        );
    }
    NielCurve::from_points(
        points,
        format!(
            "computed:{slug}:{particle}{}",
            if particle == ParticleKind::Proton {
                " (Coulomb-only)"
            } else {
                ""
            }
        ),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    const SI_Z: u32 = 14;
    const SI_A: f64 = 28.0855;
    const SI_TD: f64 = 21.0;

    /// Electrons against ECSS-E-HB-10-12A Table 8 (Akkerman et al.): Si from
    /// the elemental formula, GaAs through the compendium and Bragg additivity.
    /// Pinned known gap, cause unknown: this model reads 0.83-0.91 of the table,
    /// as the shipped curves do (`builtin_electron_curves_match_ecss_table`,
    /// same band).
    #[test]
    fn electron_si_and_gaas_match_ecss_table() {
        let gaas: MaterialKind = "gallium_arsenide".parse().unwrap();
        let gaas = coulomb_niel_curve(gaas, ParticleKind::Electron).unwrap();
        for (e, si_ref, gaas_ref) in [(1.0, 3.21e-5, 2.40e-5), (10.0, 1.09e-4, 8.94e-5)] {
            let si = electron_coulomb_niel_element(e, SI_Z, SI_A, SI_TD);
            for (name, v, reference) in [("Si", si, si_ref), ("GaAs", gaas.eval(e), gaas_ref)] {
                let ratio = v / reference;
                assert!(
                    (0.78..=1.0).contains(&ratio),
                    "{name} electron NIEL @{e} MeV = {v:.3e}, {ratio:.3} of ECSS Table 8"
                );
            }
        }
    }

    /// Below the electron displacement threshold: exactly zero.
    #[test]
    fn electron_below_threshold_is_zero() {
        assert_eq!(electron_coulomb_niel_element(0.05, SI_Z, SI_A, SI_TD), 0.0);
    }

    /// Protons in Si at 10 MeV, Coulomb plus nuclear-inelastic, lie between the
    /// two totals of ECSS-E-HB-10-12A Table 9 (Summers 7.89e-3, Akkerman
    /// 9.62e-3). The Coulomb term is 79% of the sum.
    #[test]
    fn proton_si_10mev_total_is_within_the_ecss_pair() {
        let coulomb = proton_coulomb_niel_element(10.0, SI_Z, SI_A, SI_TD);
        let nuclear = crate::damage::niel::proton_nuclear_niel_element(SI_Z, 10.0).unwrap();
        let v = coulomb + nuclear;
        assert!(
            (7.89e-3..=9.62e-3).contains(&v),
            "proton Si NIEL @10 MeV = {coulomb:.3e} + {nuclear:.3e}"
        );
    }

    /// The missing nuclear term shows as a deficit at 100 MeV (Coulomb ~0.4×
    /// of the published total): pin the Coulomb-only value so a regression in
    /// the Coulomb machinery is visible. Measured 8.30e-4 (2026-11-28,
    /// deterministic); pinned ±10% (was 5.0e-4–1.1e-3, −40%/+33%).
    #[test]
    fn proton_si_100mev_coulomb_share() {
        let v = proton_coulomb_niel_element(100.0, SI_Z, SI_A, SI_TD);
        assert!(
            (7.5e-4..=9.1e-4).contains(&v),
            "proton Si Coulomb NIEL @100 MeV = {v:.3e}, expected ~8.3e-4"
        );
    }

    /// A compendium curve is its element's formula on the energy grid, and a
    /// proton curve says that it is Coulomb-only.
    #[test]
    fn computed_curves_from_compendium() {
        let al = coulomb_niel_curve(MaterialKind::Al, ParticleKind::Proton).expect("al curve");
        let want =
            proton_coulomb_niel_element(10.0, 13, atomic_mass_u(13), displacement_threshold_ev(13));
        assert!(
            (al.eval(10.0) / want - 1.0).abs() < 2e-3,
            "{}",
            al.eval(10.0)
        );
        assert!(al.label().contains("Coulomb-only"));
    }

    /// Low-energy proton NIEL (plasma regime) vs the Jun et al. 2003 anchors
    /// (peak 5.032 MeV·cm²/g at 1 keV; 1.60 @10 keV; 2.9e-1 @100 keV).
    /// Measured 2026-11-28 (deterministic): ratios 0.86 / 0.91 / 0.93. The
    /// tolerances were ±70% / ±50% / ±50%; ±25% covers the 14% worst case.
    #[test]
    fn proton_si_kev_regime_matches_jun_anchors() {
        for (e, expect, tol) in [
            (1.0e-3, 5.032, 0.25),
            (1.0e-2, 1.60, 0.25),
            (0.1, 0.29, 0.25),
        ] {
            let v = proton_coulomb_niel_element(e, SI_Z, SI_A, SI_TD);
            let ratio: f64 = v / expect;
            eprintln!("keV-proton NIEL @{e} MeV = {v:.3} vs Jun {expect} (ratio {ratio:.2})");
            assert!(
                (1.0 - tol..=1.0 + tol).contains(&ratio),
                "keV-proton NIEL @{e} MeV = {v:.3} vs Jun {expect} (ratio {ratio:.2})"
            );
        }
    }

    /// ZBL nuclear stopping vs the harvested PSTAR STOP(n) column for Si.
    #[test]
    fn zbl_nuclear_stopping_matches_pstar() {
        for (e, pstar) in [
            (1.0e-3, 11.88),
            (1.0e-2, 4.615),
            (0.1, 0.9262),
            (1.0, 0.1385),
        ] {
            let v = zbl_nuclear_stopping(e, SI_Z, SI_A);
            let r: f64 = v / pstar;
            assert!(
                (0.8..=1.2).contains(&r),
                "ZBL S_n @{e} MeV = {v:.3} vs PSTAR {pstar} ({r:.2})"
            );
        }
    }

    /// The two-species partition reduces to the classic self-recoil form.
    #[test]
    fn partition_self_recoil_sane() {
        // Si recoil at 1 keV: mostly displacing (Q near 1); at 1 MeV mostly
        // ionizing (Q well below 0.5).
        let q_low = lindhard_partition(1.0e-3, SI_Z, SI_A, SI_Z, SI_A);
        let q_high = lindhard_partition(1.0, SI_Z, SI_A, SI_Z, SI_A);
        assert!(q_low > 0.7, "Q(1 keV) = {q_low}");
        assert!(q_high < 0.35, "Q(1 MeV) = {q_high}");
        assert!(q_low > q_high);
        // A 5 MeV alpha in Si, pinned to the same value as the build-time copy
        // in srtc-data/src/niel_nuclear.rs.
        let q_alpha = lindhard_partition(5.0, 2, 4.0, SI_Z, SI_A);
        assert!((q_alpha / 8.025e-4 - 1.0).abs() < 1e-3, "{q_alpha}");
    }
}

/// Residual non-ionizing energy of a charged particle that STOPS in the
/// detector: `D_stop(E) = ∫₀ᴱ NIEL(E′)/S_total(E′) dE′` [MeV] — the damage
/// energy budget a stopper can deposit, no matter how thick the cell. Folding
/// arrival fluence with NIEL(E)·(areal) without this cap overcounts stopping
/// particles by the ratio S·t/E — a ~5× DDD error for AP9 protons on a
/// 100 µm Si cell behind µm-scale shields (docs/NIEL_EXPLORATION.md §7,
/// thin-cell finding 2026-07-17).
pub fn niel_stop_integral(
    tables: &crate::physics::PhysicsTables,
    detector: MaterialKind,
    particle: ParticleKind,
    niel: &NielCurve,
    e_mev: f64,
) -> f64 {
    if e_mev <= 0.0 {
        return 0.0;
    }
    let n = 64;
    let e_lo = 1.0e-3_f64.min(e_mev * 0.5);
    let mut sum = 0.0;
    for i in 0..n {
        let u0 = e_lo.ln() + (e_mev.ln() - e_lo.ln()) * i as f64 / n as f64;
        let u1 = e_lo.ln() + (e_mev.ln() - e_lo.ln()) * (i + 1) as f64 / n as f64;
        let e = (0.5 * (u0 + u1)).exp();
        let de = u1.exp() - u0.exp();
        let s = tables
            .stopping_power(particle, detector, e)
            .unwrap_or(0.0)
            .max(1.0e-6);
        sum += niel.eval(e) / s * de;
    }
    sum
}

/// Non-ionising energy [MeV] a charged particle spends slowing from `e_hi` to
/// `e_lo` in `detector`: `∫ NIEL(E′)/S(E′) dE′` over `[e_lo, e_hi]`, by
/// 48-point midpoint quadrature in ln E. [`niel_stop_integral`] is the
/// `e_lo → 0` case.
pub fn niel_path_integral(
    tables: &crate::physics::PhysicsTables,
    detector: MaterialKind,
    particle: ParticleKind,
    niel: &NielCurve,
    e_lo_mev: f64,
    e_hi_mev: f64,
) -> f64 {
    let lo = e_lo_mev.max(1.0e-3_f64.min(e_hi_mev * 0.5));
    if e_hi_mev <= lo {
        return 0.0;
    }
    let n = 48;
    let (u_lo, u_hi) = (lo.ln(), e_hi_mev.ln());
    let du = (u_hi - u_lo) / n as f64;
    (0..n)
        .map(|i| {
            let e = (u_lo + (i as f64 + 0.5) * du).exp();
            let s = tables
                .stopping_power(particle, detector, e)
                .unwrap_or(0.0)
                .max(1.0e-6);
            niel.eval(e) / s * e * du
        })
        .sum()
}
