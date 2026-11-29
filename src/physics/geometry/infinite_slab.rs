//! `InfiniteSlab` geometry: cosine-weighted hemispherical angular average.
//!
//! In an isotropic radiation environment, particles arrive at all angles θ
//! from the shield normal.  A particle at angle θ traverses an effective
//! areal depth of `ρx / cosθ`, so its transmission is lower than at normal
//! incidence.  This geometry integrates:
//!
//! ```text
//!   T_avg = ∫₀^{π/2} T(ρx / cosθ) · 2 cosθ sinθ dθ
//!         = ∫₀¹ T(ρx / μ) · 2μ dμ,  μ = cosθ
//! ```
//!
//! using 8-point Gauss-Legendre quadrature on μ ∈ [0, 1].  For each
//! quadrature node the shield layer thicknesses are scaled by `1/μ` and the
//! existing electron physics (range factor, multiple-scatter detour) is
//! evaluated unchanged.
//!
//! Thin-shield ramp: for shields thinner than ~0.02 radiation lengths the
//! angular correction is blended smoothly from 1.0 to `T_avg` to avoid
//! over-correcting pencil-beam-like configurations near zero depth.
//!
//! Invariants tested in `raytrace_tests`:
//! - Mean path multiplier ≈ 2.0 (theoretical ∫₀¹ (1/μ)·2μ dμ = 2, clamped).
//! - Transmission is strictly ≤ 1 for any non-zero shield depth.
use std::f64::consts::FRAC_PI_2;

use crate::io::ShieldLayer;
use crate::physics::PhysicsTables;

use super::common::{
    electron_geometry_transmission_full, total_radiation_lengths, GL8_NODES, GL8_WEIGHTS,
};

/// Electron transmission for infinite-slab geometry (cosine average + ramp).
pub fn electron_transmission(
    energy_mev: f64,
    layers: &[ShieldLayer],
    tables: &PhysicsTables,
) -> f64 {
    let rad_lengths = total_radiation_lengths(layers);
    if rad_lengths <= 0.0 {
        return 1.0;
    }
    let full = cosine_average_electron_transmission(energy_mev, layers, tables);
    electron_transmission_with_ramp(rad_lengths, full)
}

/// Photon transmission for infinite-slab geometry.
///
/// Bremsstrahlung photons are emitted isotropically; half the solid angle
/// points toward the inner detector.
pub fn photon_transmission(layers: &[ShieldLayer]) -> f64 {
    use super::common::total_areal_depth;
    if total_areal_depth(layers) <= 0.0 {
        return 1.0;
    }
    0.5
}

/// Cosine-weighted hemispherical average of the forward electron transmission.
///
/// T_avg = Σᵢ wᵢ · T(ρx/μᵢ) · 2μᵢ
///
/// Layer thicknesses are scaled by 1/μ at each GL node to simulate the
/// longer oblique path; `electron_geometry_transmission_full` evaluates the
/// physics (scattering, range cutoff) for each scaled set of layers.
pub fn cosine_average_electron_transmission(
    energy_mev: f64,
    layers: &[ShieldLayer],
    tables: &PhysicsTables,
) -> f64 {
    let mut sum = 0.0;
    let mut scaled = Vec::with_capacity(layers.len());
    for (i, &mu) in GL8_NODES.iter().enumerate() {
        let w = GL8_WEIGHTS[i];
        scaled.clear();
        scaled.extend(layers.iter().map(|l| ShieldLayer {
            order: l.order,
            material: l.material,
            thickness_g_cm2: l.thickness_g_cm2 / mu,
        }));
        let t = electron_geometry_transmission_full(tables, energy_mev, &scaled, FRAC_PI_2);
        sum += w * t * 2.0 * mu;
    }
    sum.clamp(0.0, 1.0)
}

/// Path-length multiplier for a particle entering at cosθ = `mu`.
///
/// Returns `1/mu`, clamped to `max_multiplier`.  Used by raytrace tests and
/// future look-up-table generation.
pub fn path_length_multiplier(mu: f64, max_multiplier: f64) -> f64 {
    super::common::sample_path_length_multiplier(mu, max_multiplier)
}

/// Blend the full cosine-averaged transmission with 1.0 for very thin shields.
///
/// For `rad_lengths` below `RAMP_START` the correction is turned off (T = 1),
/// and between `RAMP_START` and `RAMP_END` it is linearly ramped.  This
/// prevents the angular correction from artificially suppressing dose in
/// pencil-beam-like configurations where the shield is thinner than a few
/// percent of a radiation length.
fn electron_transmission_with_ramp(rad_lengths: f64, full: f64) -> f64 {
    const RAMP_START: f64 = 0.02;
    const RAMP_END: f64 = 0.05;
    if rad_lengths <= RAMP_START {
        1.0
    } else if rad_lengths >= RAMP_END {
        full.clamp(0.0, 1.0)
    } else {
        let blend = (rad_lengths - RAMP_START) / (RAMP_END - RAMP_START);
        ((1.0 - blend) + blend * full).clamp(0.0, 1.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ramp_returns_one_below_start() {
        assert_eq!(electron_transmission_with_ramp(0.01, 0.5), 1.0);
    }

    #[test]
    fn ramp_returns_full_above_end() {
        assert_eq!(electron_transmission_with_ramp(0.1, 0.3), 0.3);
    }

    #[test]
    fn ramp_blends_at_midpoint() {
        let mid = (0.02 + 0.05) / 2.0;
        let v = electron_transmission_with_ramp(mid, 0.0);
        // At midpoint blend=0.5 → (1-0.5)*1 + 0.5*0 = 0.5
        assert!((v - 0.5).abs() < 1e-12, "blend at midpoint: {v}");
    }

    #[test]
    fn photon_transmission_zero_depth_returns_one() {
        assert_eq!(photon_transmission(&[]), 1.0);
    }

    #[test]
    fn photon_transmission_nonzero_depth_returns_half() {
        use crate::io::ShieldLayer;
        use crate::physics::MaterialKind;
        let layers = vec![ShieldLayer {
            order: 1,
            material: MaterialKind::Al,
            thickness_g_cm2: 1.0,
        }];
        assert_eq!(photon_transmission(&layers), 0.5);
    }
}
