//! `Spherical4Pi` geometry: isotropic shell with angular correction ramp.
//!
//! A detector at the centre of a spherical shell collects electrons arriving
//! from all directions.  Multiple-scattered electrons spread laterally, and the
//! central detector subtends a smaller solid angle than the full hemisphere.
//! The correction is blended with a depth-dependent `strength` factor that ramps
//! from zero (thin shields — most electrons still reach the detector) to one
//! (thick shields — full physics penalty applied).
//!
//! Photon transmission is fixed at 0.35 — the approximate forward-cone fraction
//! for bremsstrahlung photons directed toward the inner detector in a 4π shell.
//!
//! The ramp strengths are calibrated against the Geant4 AE9 electron dose behind
//! an aluminium SHELL (`geant4/sphere_dose/reference/shell_ae9/ae9_electron_al.csv`:
//! R of shield outside the Si detector ball, i.e. a detector behind exactly R,
//! which is what this geometry computes). Until 2026-11-28 they were calibrated
//! against the solid-sphere rows, whose detector ball is embedded inside the R
//! sphere and so sits behind only R − r_det (0.4 mm of a "0.5 mm" shield, 0.9 R
//! from 1 mm up); against a true R that calibration read 1.07–1.28 in aluminium.
//! Now: aluminium 0.91–1.08 at 0.5–5 mm; polyethylene, which was not fitted,
//! 0.91–1.10 at 3–10 mm. The ramp is a function of the shield's radiation
//! lengths only and carries no material term, so it does not follow the higher-Z
//! shields: iron reads ~1.5 and copper 1.5–1.7 at 0.3–1 mm, where the 3D forward
//! MC in the same shell geometry reads 0.95–1.02 (`docs/VALIDATION.md`). That
//! over-read is the 1D model's, and is pinned rather than tuned away.
//!
//! Invariants tested in `raytrace_tests`:
//! - Spherical4Pi electron dose < StraightAhead electron dose for same depth.
//! - Strength ramp peaks in the thin-shield region and saturates to 1 at the
//!   `FULL` radiation-length breakpoint.
use std::f64::consts::FRAC_PI_2;

use crate::io::ShieldLayer;
use crate::physics::PhysicsTables;

use super::common::{
    electron_geometry_transmission_full, total_areal_depth, total_radiation_lengths,
};

/// Electron transmission for spherical-4π geometry.
pub fn electron_transmission(
    energy_mev: f64,
    layers: &[ShieldLayer],
    tables: &PhysicsTables,
) -> f64 {
    let rad_lengths = total_radiation_lengths(layers);
    if rad_lengths <= 0.0 {
        return 1.0;
    }
    let full = electron_geometry_transmission_full(tables, energy_mev, layers, FRAC_PI_2);
    let strength = correction_strength(rad_lengths);
    (1.0 - strength * (1.0 - full)).clamp(0.0, 1.0)
}

/// Photon transmission for spherical-4π geometry.
///
/// Approximate forward-cone fraction for isotropic bremsstrahlung in a 4π shell.
pub fn photon_transmission(layers: &[ShieldLayer]) -> f64 {
    if total_areal_depth(layers) <= 0.0 {
        return 1.0;
    }
    0.35
}

/// Blend factor for the spherical correction as a function of shield thickness.
///
/// The correction ramps from a small value for thin shields (where nearly all
/// electrons still reach the central detector regardless of lateral scatter) to
/// 1.0 for thick shields where the multi-scatter penalty saturates.
pub fn correction_strength(rad_lengths: f64) -> f64 {
    if rad_lengths <= 0.0 {
        return 0.0;
    }
    let p = cs_params();
    if rad_lengths >= p.full {
        1.0
    } else if rad_lengths <= p.peak {
        p.peak_strength * (rad_lengths / p.peak).sqrt()
    } else if rad_lengths <= p.mid {
        let blend = (rad_lengths - p.peak) / (p.mid - p.peak);
        p.peak_strength - blend * (p.peak_strength - p.mid_strength)
    } else {
        let blend = (rad_lengths - p.mid) / (p.full - p.mid);
        p.mid_strength + blend * (1.0 - p.mid_strength)
    }
}

/// Breakpoints/strengths of the `correction_strength` ramp. Defaults are the
/// values calibrated against the Geant4 aluminium-shell electron reference
/// (module docs); each is overridable via env for re-tuning without a rebuild
/// (`SRTC_CS_PEAK`, `SRTC_CS_PEAK_STRENGTH`, `SRTC_CS_MID`,
/// `SRTC_CS_MID_STRENGTH`, `SRTC_CS_FULL`).
struct CsParams {
    peak: f64,
    peak_strength: f64,
    mid: f64,
    mid_strength: f64,
    full: f64,
}

fn cs_params() -> &'static CsParams {
    use std::sync::OnceLock;
    static P: OnceLock<CsParams> = OnceLock::new();
    P.get_or_init(|| {
        let ev = |k: &str, d: f64| {
            std::env::var(k)
                .ok()
                .and_then(|v| v.parse::<f64>().ok())
                .unwrap_or(d)
        };
        // Two calibration sets against the high-stats Geant4 AE9 dose-depth
        // reference. With Landau-shaped straggling (default since 2026-07-31)
        // the asymmetry restores the shallow threshold survivors (the interim
        // Gaussian cut read 0.77 at 0.5 mm) and the ramp carries the MS-detour
        // suppression of the soft survivor population the 1D model does not
        // transport.
        //
        // 2026-11-28: (0.45, 0.63) → (0.56, 0.695), refitted against the
        // aluminium SHELL rows (detector behind exactly R) with the breakpoints
        // unchanged — the same two strengths the solid-row calibration fitted,
        // least squares over Al 0.5 / 1 / 2 / 3 / 5 mm weighted by the
        // reference standard error. The old pair read 1.18 / 1.16 / 1.08 / 1.28
        // / 1.02 of those rows (it had absorbed the embedded detector's
        // 0.1–0.5 mm of missing shield). Alternatives tried and rejected: an
        // Everhart backscatter factor, a σ_tr-driven 1D angular walk,
        // Lewis-moment radial detours and a rescaled Gaussian acceptance all
        // leave 15–40% material-dependent residuals or worse
        // (`docs/VALIDATION.md`).
        // The legacy strengths belong to the deterministic straight-path CSDA
        // (SRTC_E_1D_DISPERSION=0) whose dose agreement they were tuned for.
        let dispersion = super::common::electron_dispersion_enabled();
        let (d_peak_strength, d_mid_strength) = if dispersion {
            (0.56, 0.695)
        } else {
            (0.52, 0.30)
        };
        CsParams {
            peak: ev("SRTC_CS_PEAK", 0.006),
            peak_strength: ev("SRTC_CS_PEAK_STRENGTH", d_peak_strength),
            mid: ev("SRTC_CS_MID", 0.03),
            mid_strength: ev("SRTC_CS_MID_STRENGTH", d_mid_strength),
            full: ev("SRTC_CS_FULL", 0.14),
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn correction_strength_zero_for_zero_depth() {
        assert_eq!(correction_strength(0.0), 0.0);
    }

    #[test]
    fn correction_strength_one_for_thick_shield() {
        assert_eq!(correction_strength(0.15), 1.0);
    }

    #[test]
    fn correction_strength_shape_invariants() {
        // Shape differs between the dispersion-on (monotone, near-zero
        // shallow) and legacy (thin-shield hump) calibrations; assert only
        // what holds for both: bounded to [0,1], saturating to 1 at FULL,
        // non-decreasing from MID out.
        for rl in [0.001, 0.012, 0.033, 0.08, 0.15] {
            let s = correction_strength(rl);
            assert!(
                (0.0..=1.0).contains(&s),
                "strength({rl}) = {s} out of [0,1]"
            );
        }
        assert!(correction_strength(0.033) <= correction_strength(0.08));
        assert!(correction_strength(0.08) <= correction_strength(0.14));
        assert_eq!(correction_strength(0.15), 1.0);
    }

    #[test]
    fn photon_transmission_zero_depth_returns_one() {
        assert_eq!(photon_transmission(&[]), 1.0);
    }

    #[test]
    fn photon_transmission_nonzero_depth_returns_point35() {
        use crate::io::ShieldLayer;
        use crate::physics::MaterialKind;
        let layers = vec![ShieldLayer {
            order: 1,
            material: MaterialKind::Al,
            thickness_g_cm2: 1.0,
        }];
        assert!((photon_transmission(&layers) - 0.35).abs() < 1e-14);
    }
}
