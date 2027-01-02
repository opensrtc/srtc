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
//! The strength depends on the shield's radiation lengths X AND its material,
//! through the scattering-to-stopping charge Z_s = Σ w Z(Z+1)/A ÷ Σ w Z/A − 1
//! (the element's Z; 4.75 for polyethylene; a stack's from its layers' sums,
//! `common::stack_scattering_z`). With the electron dispersion model (default):
//!
//! ```text
//! s(X, Z_s) = min(1, √(min(X, X_r)/X_r) · (m + (1 − m)·min(1, X/X_f)))
//! m(Z_s)    = 1 − (1 − m₁₃)·(Z_s/13)^(−p)
//! ```
//!
//! m is the plateau strength the correction reaches once X passes X_r, rising
//! with Z: high-Z shields scatter more per unit of energy lost, so more of the
//! lateral loss the full correction describes is real. Fitted 2027-01-01 (X_r
//! 0.0084, m₁₃ 0.622, p 0.622, X_f 0.174) by least squares on the logarithm of the
//! dose ratio against fifteen point rows made with single scattering
//! (`geant4/sphere_dose/reference/point_ae9/`): PE 3 / 5 mm, Al 0.5-3, Fe 0.3-1, Cu
//! 0.3-1 and W 0.2-0.5 mm read 0.88-1.14. Each wall left out of the fit in turn
//! reads 0.81-1.15, except W 0.5 mm: 0.35. Do not trust it for thicker tungsten.
//! The numbers of 2026-12-01 (0.0096, 0.48, 0.61, 0.155) were fitted to condensed-history
//! rows that read up to 1.3× high; against these rows today's engine reads 1.12-1.41
//! with them (W 0.5 mm 0.82).
//!
//! What it is not. It is a fitted blend of two limits, not a scattering
//! calculation. It is bounded by them, but they can be 100× apart.
//!   - It sees X and Z_s of the whole stack, not the ORDER of the layers, and it
//!     was fitted to single materials (see `tests/layered_shields.rs`).
//!   - One strength serves every arrival energy. The dose agrees, but the electron
//!     spectrum reads high below 0.2 MeV (mostly 1.2-2.7×) and low at 0.5-1.2 MeV
//!     (0.6-0.8).
//!
//! The 3D engines follow the scattering itself and have no such number.
//!
//! Invariants tested in `raytrace_tests`:
//! - Spherical4Pi electron dose < StraightAhead electron dose for same depth.
//! - Strength saturates to 1 at the `FULL` radiation-length breakpoint.
use std::f64::consts::FRAC_PI_2;

use crate::io::ShieldLayer;
use crate::physics::PhysicsTables;

use super::common::{
    electron_geometry_transmission_full, stack_scattering_z, total_areal_depth,
    total_radiation_lengths,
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
    let strength = correction_strength(rad_lengths, stack_scattering_z(layers));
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

/// Blend factor for the spherical correction, from the shield's radiation
/// lengths and its scattering charge `scattering_z` (module docs).
pub fn correction_strength(rad_lengths: f64, scattering_z: f64) -> f64 {
    if rad_lengths <= 0.0 {
        return 0.0;
    }
    if !super::common::electron_dispersion_enabled() {
        return legacy_strength(rad_lengths);
    }
    ramp_strength(rad_lengths, scattering_z)
}

/// The fitted ramp itself (module docs), whatever `SRTC_E_1D_DISPERSION` says.
/// [`correction_strength`] is the 1D engine's entry point; the deterministic
/// raytrace calls this one, because its electron leg has no legacy mode to
/// pair the legacy ramp with.
pub fn ramp_strength(rad_lengths: f64, scattering_z: f64) -> f64 {
    if rad_lengths <= 0.0 {
        return 0.0;
    }
    ramp(rad_lengths, scattering_z, cs_params())
}

/// The ramp as fitted before 2027-01-01. Only the raytrace's far-wall strength
/// (`raytrace::deterministic::standoff_strength`) uses it: that fit to Geant4's
/// cavity rows was made on top of these numbers.
pub(crate) fn ramp_strength_2026(rad_lengths: f64, scattering_z: f64) -> f64 {
    const P: CsParams = CsParams {
        rise: 0.0096,
        m13: 0.48,
        z_pow: 0.61,
        full: 0.155,
    };
    if rad_lengths <= 0.0 {
        return 0.0;
    }
    ramp(rad_lengths, scattering_z, &P)
}

fn ramp(rad_lengths: f64, scattering_z: f64, p: &CsParams) -> f64 {
    if rad_lengths >= p.full {
        return 1.0;
    }
    let z = scattering_z.max(1.0);
    let plateau = (1.0 - (1.0 - p.m13) * (z / 13.0).powf(-p.z_pow)).clamp(0.0, 1.0);
    let rise = (rad_lengths.min(p.rise) / p.rise).sqrt();
    let lin = (rad_lengths / p.full).min(1.0);
    (rise * (plateau + (1.0 - plateau) * lin)).clamp(0.0, 1.0)
}

/// The deterministic straight-path CSDA's ramp (`SRTC_E_1D_DISPERSION=0`),
/// unchanged: X alone, peak 0.006 / mid 0.03 / full 0.14, strengths 0.52 / 0.30.
fn legacy_strength(rad_lengths: f64) -> f64 {
    let (peak, peak_strength, mid, mid_strength, full) = (0.006, 0.52, 0.03, 0.30, 0.14);
    if rad_lengths >= full {
        1.0
    } else if rad_lengths <= peak {
        peak_strength * (rad_lengths / peak).sqrt()
    } else if rad_lengths <= mid {
        let blend = (rad_lengths - peak) / (mid - peak);
        peak_strength - blend * (peak_strength - mid_strength)
    } else {
        let blend = (rad_lengths - mid) / (full - mid);
        mid_strength + blend * (1.0 - mid_strength)
    }
}

/// Parameters of the dispersion-model ramp (module docs), each overridable via
/// env for re-tuning without a rebuild: `SRTC_CS_RISE` (X_r), `SRTC_CS_M13`
/// (m₁₃), `SRTC_CS_ZPOW` (p), `SRTC_CS_FULL` (X_f). `SRTC_CS_M13=0
/// SRTC_CS_FULL=1e9` gives strength ≈ 0 and `SRTC_CS_M13=1 SRTC_CS_RISE=1e-9`
/// strength 1 — the two endpoint doses a refit interpolates between, since the
/// dose is linear in the strength.
struct CsParams {
    rise: f64,
    m13: f64,
    z_pow: f64,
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
        CsParams {
            rise: ev("SRTC_CS_RISE", 0.0084).max(1e-12),
            m13: ev("SRTC_CS_M13", 0.622),
            z_pow: ev("SRTC_CS_ZPOW", 0.622),
            full: ev("SRTC_CS_FULL", 0.174).max(1e-12),
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn correction_strength_zero_for_zero_depth() {
        assert_eq!(correction_strength(0.0, 13.0), 0.0);
    }

    #[test]
    fn correction_strength_one_for_thick_shield() {
        for z in [4.75, 13.0, 74.0] {
            assert_eq!(correction_strength(0.18, z), 1.0);
        }
    }

    #[test]
    fn correction_strength_shape_invariants() {
        // Bounded to [0,1], non-decreasing in X, and (dispersion model)
        // non-decreasing in Z at fixed X; the legacy ramp has no Z term.
        for z in [4.75, 13.0, 26.0, 74.0] {
            let mut last = 0.0;
            for rl in [0.001, 0.005, 0.012, 0.033, 0.08, 0.15] {
                let s = correction_strength(rl, z);
                assert!((0.0..=1.0).contains(&s), "strength({rl}, {z}) = {s}");
                if super::super::common::electron_dispersion_enabled() {
                    assert!(s >= last, "strength not monotone in X at Z {z}");
                }
                last = s;
            }
        }
        if super::super::common::electron_dispersion_enabled() {
            assert!(correction_strength(0.03, 26.0) > correction_strength(0.03, 13.0));
            assert!(correction_strength(0.03, 13.0) > correction_strength(0.03, 4.75));
        }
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
