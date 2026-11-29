//! Analytic shield path lengths for ray-trace geometry models.

use glam::DVec3;

use super::grid::RayGrid;

/// Reciprocal of |x|, returning +∞ when |x| ≈ 0 so `min` selects a finite face exit.
#[inline]
pub(crate) fn inv_abs_or_inf(x: f64) -> f64 {
    if x.abs() < f64::MIN_POSITIVE {
        f64::INFINITY
    } else {
        1.0 / x.abs()
    }
}

/// Slant areal thickness τ [g/cm²] through a cube centered at the origin.
///
/// Half-width `half_width_cm` is L/2 along each axis; uniform density `density_g_cm3`.
/// Unit direction from the detector (outward) is
/// n̂ = (sin θ cos φ, sin θ sin φ, cos θ).
///
/// Path to the first face:
/// ```text
/// t(θ, φ) = min( h/|sin θ cos φ|, h/|sin θ sin φ|, h/|cos θ| )
/// τ(θ, φ) = ρ · t
/// ```
///
/// Axes and poles (division by zero) are handled by treating 1/0 as +∞ in the minimum.
pub fn cube_slant_thickness_g_cm2(
    theta: f64,
    phi: f64,
    half_width_cm: f64,
    density_g_cm3: f64,
) -> f64 {
    if half_width_cm <= 0.0 || density_g_cm3 <= 0.0 {
        return 0.0;
    }
    let sin_theta = theta.sin();
    let nx = sin_theta * phi.cos();
    let ny = sin_theta * phi.sin();
    let nz = theta.cos();
    let inv_max = inv_abs_or_inf(nx)
        .min(inv_abs_or_inf(ny))
        .min(inv_abs_or_inf(nz));
    density_g_cm3 * half_width_cm * inv_max
}

/// Same as [`cube_slant_thickness_g_cm2`] for a unit direction vector.
pub fn cube_slant_thickness_from_direction(
    dir: DVec3,
    half_width_cm: f64,
    density_g_cm3: f64,
) -> f64 {
    if half_width_cm <= 0.0 || density_g_cm3 <= 0.0 {
        return 0.0;
    }
    let u = dir.normalize();
    let inv_max = inv_abs_or_inf(u.x)
        .min(inv_abs_or_inf(u.y))
        .min(inv_abs_or_inf(u.z));
    density_g_cm3 * half_width_cm * inv_max
}

/// Discrete (τ, solid-angle weight) pairs on the cosine-polar × uniform-azimuth grid.
pub fn cube_thickness_histogram(
    n_azimuth: usize,
    n_polar: usize,
    half_width_cm: f64,
    density_g_cm3: f64,
) -> Vec<(f64, f64)> {
    RayGrid::new(n_azimuth, n_polar)
        .weighted_directions()
        .into_iter()
        .map(|ray| {
            (
                cube_slant_thickness_from_direction(ray.direction, half_width_cm, density_g_cm3),
                ray.solid_angle_weight,
            )
        })
        .collect()
}

/// Face-normal areal thickness τ₀ = ρ h [g/cm²].
pub fn cube_face_normal_thickness_g_cm2(half_width_cm: f64, density_g_cm3: f64) -> f64 {
    half_width_cm * density_g_cm3
}

/// Corner-ray areal thickness τ_max = ρ h √3 [g/cm²].
pub fn cube_corner_thickness_g_cm2(half_width_cm: f64, density_g_cm3: f64) -> f64 {
    cube_face_normal_thickness_g_cm2(half_width_cm, density_g_cm3) * 3.0_f64.sqrt()
}

/// Solid-angle-weighted mean τ over 4π from a fine reference quadrature.
pub fn cube_mean_thickness_reference(
    half_width_cm: f64,
    density_g_cm3: f64,
    n_azimuth: usize,
    n_polar: usize,
) -> f64 {
    let hist = cube_thickness_histogram(n_azimuth, n_polar, half_width_cm, density_g_cm3);
    let (sum_wt, sum_tau): (f64, f64) = hist
        .iter()
        .fold((0.0, 0.0), |(w, t), (tau, wt)| (w + wt, t + wt * tau));
    if sum_wt <= 0.0 {
        0.0
    } else {
        sum_tau / sum_wt
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    const INV_SQRT_3: f64 = 0.577_350_269_189_625_8;

    const H: f64 = 0.5;
    const RHO: f64 = 2.699;

    #[test]
    fn face_normal_and_corner_limits() {
        let tau_face = cube_slant_thickness_g_cm2(0.0, 0.0, H, RHO);
        let theta_diag = (1.0 / 3.0_f64.sqrt()).acos();
        let tau_corner = cube_slant_thickness_g_cm2(theta_diag, PI / 4.0, H, RHO);
        assert!((tau_face - cube_face_normal_thickness_g_cm2(H, RHO)).abs() < 1e-12);
        assert!((tau_corner - cube_corner_thickness_g_cm2(H, RHO)).abs() < 1e-10);
    }

    #[test]
    fn direction_matches_spherical_formula() {
        let theta: f64 = 1.1;
        let phi: f64 = 0.7;
        let dir = DVec3::new(
            theta.sin() * phi.cos(),
            theta.sin() * phi.sin(),
            theta.cos(),
        );
        let from_sph = cube_slant_thickness_g_cm2(theta, phi, H, RHO);
        let from_dir = cube_slant_thickness_from_direction(dir, H, RHO);
        assert!((from_sph - from_dir).abs() < 1e-12);
    }

    #[test]
    fn axis_limits_use_infinity_in_min() {
        // +z pole: only nz contributes
        let tau_z = cube_slant_thickness_g_cm2(0.0, 0.0, H, RHO);
        assert!((tau_z - H * RHO).abs() < 1e-12);
        // +x axis at equator: phi = 0, theta = pi/2
        let tau_x = cube_slant_thickness_g_cm2(PI / 2.0, 0.0, H, RHO);
        assert!((tau_x - H * RHO).abs() < 1e-12);
        // body diagonal
        let dir = DVec3::new(INV_SQRT_3, INV_SQRT_3, INV_SQRT_3);
        let tau_diag = cube_slant_thickness_from_direction(dir, H, RHO);
        assert!((tau_diag - H * RHO * 3.0_f64.sqrt()).abs() < 1e-10);
    }
}
