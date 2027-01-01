//! Ray-trace → 1D dose coupling.
//!
//! From a detector point, shoot `n_directions` rays over 4π (deterministic
//! Fibonacci quadrature), walk each through the CSG geometry to get its slant
//! areal depth [g/cm²], map that depth onto a 1D dose-vs-depth response, and
//! average over solid angle. This is the geometric "sectoring" dose estimate
//! and a strong independent validator for CSDA-dominated (proton) dose.
//!
//! The dose-vs-depth supplier is a caller-provided closure so this module stays
//! physics-clean.
//
// TODO: wire `dose_vs_depth` to the existing 1D `crate::transport::TransportEngine`
// / `crate::physics::PhysicsTables` dose response so the slant depth from each
// ray indexes the real depth-dose curve for the primary spectrum, instead of a
// caller-supplied placeholder.

use geometry::{fibonacci_hemisphere, fibonacci_sphere, DVec3, Geometry};

/// Maximum number of region traversals to record per ray.
const MAX_SEGMENTS: usize = 256;

/// Solid-angle quadrature for the ray-trace dose estimate.
///
/// A **sphere** detector sees the full 4π incident field; an (infinite) **slab**
/// detector only sees the 2π half-space on its source side, so the two geometries
/// must use different quadratures.
#[derive(Debug, Clone, Copy)]
pub enum RaytraceSampling {
    /// Full 4π isotropic field (solid spheres / point detectors).
    Sphere4Pi,
    /// 2π half-space about `axis` (slab detector facing the source).
    Hemisphere2Pi { axis: DVec3 },
}

impl RaytraceSampling {
    fn directions(&self, n: usize) -> Vec<DVec3> {
        match self {
            RaytraceSampling::Sphere4Pi => fibonacci_sphere(n),
            RaytraceSampling::Hemisphere2Pi { axis } => fibonacci_hemisphere(n, *axis),
        }
    }
}

/// Solid-angle-averaged dose at `detector`.
///
/// * `density(material_id) -> g/cm³` supplies per-material densities.
/// * `dose_vs_depth(areal_depth_g_cm2) -> dose` maps a ray's total slant depth
///   to a dose contribution.
///
/// Returns the mean over all `n_directions` rays (the 4π solid-angle average).
/// Returns `0.0` for `n_directions == 0`.
pub fn raytrace_point_dose(
    geometry: &Geometry,
    detector: DVec3,
    n_directions: usize,
    density: &(impl Fn(usize) -> f64 + Sync),
    dose_vs_depth: &impl Fn(f64) -> f64,
) -> f64 {
    raytrace_point_dose_with_sampling(
        geometry,
        detector,
        n_directions,
        RaytraceSampling::Sphere4Pi,
        density,
        dose_vs_depth,
    )
}

/// [`raytrace_point_dose`] with an explicit solid-angle quadrature (4π sphere or
/// 2π hemisphere). Slab detectors should pass [`RaytraceSampling::Hemisphere2Pi`].
pub fn raytrace_point_dose_with_sampling(
    geometry: &Geometry,
    detector: DVec3,
    n_directions: usize,
    sampling: RaytraceSampling,
    density: &(impl Fn(usize) -> f64 + Sync),
    dose_vs_depth: &impl Fn(f64) -> f64,
) -> f64 {
    if n_directions == 0 {
        return 0.0;
    }
    let dirs = sampling.directions(n_directions);
    let paths = geometry.slant_depths_from_point(detector, &dirs, density, MAX_SEGMENTS);
    let sum: f64 = paths
        .iter()
        .map(|p| dose_vs_depth(p.total_areal_density_g_cm2()))
        .sum();
    sum / n_directions as f64
}

/// Like [`raytrace_point_dose`] but maps the per-material slant depth of a
/// single chosen material onto the response — useful when only one shielding
/// material's depth-dose curve is known.
pub fn raytrace_point_dose_for_material(
    geometry: &Geometry,
    detector: DVec3,
    material_id: usize,
    n_directions: usize,
    density: &(impl Fn(usize) -> f64 + Sync),
    dose_vs_depth: &impl Fn(f64) -> f64,
) -> f64 {
    raytrace_point_dose_for_material_with_sampling(
        geometry,
        detector,
        material_id,
        n_directions,
        RaytraceSampling::Sphere4Pi,
        density,
        dose_vs_depth,
    )
}

/// [`raytrace_point_dose_for_material`] with an explicit solid-angle quadrature.
#[allow(clippy::too_many_arguments)]
pub fn raytrace_point_dose_for_material_with_sampling(
    geometry: &Geometry,
    detector: DVec3,
    material_id: usize,
    n_directions: usize,
    sampling: RaytraceSampling,
    density: &(impl Fn(usize) -> f64 + Sync),
    dose_vs_depth: &impl Fn(f64) -> f64,
) -> f64 {
    if n_directions == 0 {
        return 0.0;
    }
    let dirs = sampling.directions(n_directions);
    let paths = geometry.slant_depths_from_point(detector, &dirs, density, MAX_SEGMENTS);
    let sum: f64 = paths
        .iter()
        .map(|p| dose_vs_depth(p.total_areal_density_for_material(material_id)))
        .sum();
    sum / n_directions as f64
}

#[cfg(test)]
mod tests {
    use super::*;
    use geometry::build_test_geometry;

    fn density(material_id: usize) -> f64 {
        match material_id {
            1 => 7.874, // iron
            2 => 1.0,   // water
            _ => 0.0,
        }
    }

    #[test]
    fn spherical_symmetry_average_matches_single_ray() {
        let g = build_test_geometry();
        // From the centre, every ray sees 5 cm iron + 5 cm water.
        let expected_depth = 5.0 * 7.874 + 5.0 * 1.0;

        // A trivial linear dose-vs-depth: dose = depth.
        let linear = |x: f64| x;

        // Verify every ray is identical (spherical symmetry).
        let dirs = fibonacci_sphere(200);
        let paths = g.slant_depths_from_point(DVec3::ZERO, &dirs, &density, MAX_SEGMENTS);
        for p in &paths {
            assert!(
                (p.total_areal_density_g_cm2() - expected_depth).abs() < 1e-6,
                "ray depth {} vs {expected_depth}",
                p.total_areal_density_g_cm2()
            );
        }

        // The solid-angle average of a constant equals that constant.
        let avg = raytrace_point_dose(&g, DVec3::ZERO, 200, &density, &linear);
        assert!(
            (avg - expected_depth).abs() < 1e-6,
            "avg dose {avg} vs {expected_depth}"
        );
    }

    /// From a point 3 cm off the centre of the 10 cm ball (all at 1 g/cm³) the
    /// two hemispheres differ. Along μ the path is √(a + p²μ²) − pμ with
    /// a = R² − p², so its mean over a hemisphere is
    /// R/2 + a/(2p)·asinh(p/√a) ∓ p/2, and over the sphere the first two terms.
    #[test]
    fn hemisphere_2pi_average_sees_its_own_side() {
        let g = build_test_geometry();
        let unit = |id: usize| f64::from(u8::from(id == 1 || id == 2));
        let (big_r, p) = (10.0f64, 3.0f64);
        let a = big_r * big_r - p * p;
        let even = 0.5 * big_r + a / (2.0 * p) * (p / a.sqrt()).asinh();
        let point = DVec3::new(0.0, 0.0, p);
        for (sampling, want) in [
            (
                RaytraceSampling::Hemisphere2Pi { axis: DVec3::Z },
                even - 0.5 * p,
            ),
            (
                RaytraceSampling::Hemisphere2Pi { axis: -DVec3::Z },
                even + 0.5 * p,
            ),
            (RaytraceSampling::Sphere4Pi, even),
        ] {
            let got = raytrace_point_dose_with_sampling(&g, point, 4096, sampling, &unit, &|x| x);
            assert!(
                (got / want - 1.0).abs() < 1e-3,
                "{sampling:?}: {got} vs {want}"
            );
        }
    }

    #[test]
    fn zero_directions_is_zero() {
        let g = build_test_geometry();
        let avg = raytrace_point_dose(&g, DVec3::ZERO, 0, &density, &|x| x);
        assert_eq!(avg, 0.0);
    }

    #[test]
    fn material_specific_depth() {
        let g = build_test_geometry();
        // Only iron slant depth = 5 cm * 7.874.
        let iron_depth = 5.0 * 7.874;
        let avg = raytrace_point_dose_for_material(&g, DVec3::ZERO, 1, 64, &density, &|x| x);
        assert!((avg - iron_depth).abs() < 1e-6, "avg {avg} vs {iron_depth}");
    }
}
