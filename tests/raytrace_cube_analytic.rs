//! Verify cube ray-trace slant depths against the analytic τ(θ, φ) formula.

use srtc_rs::io::{GeometryConfig, RaytraceConfig, RaytraceGeometry, ShieldLayer};
use srtc_rs::physics::MaterialKind;
use srtc_rs::raytrace::{
    cube_corner_thickness_g_cm2, cube_face_normal_thickness_g_cm2, cube_slant_thickness_g_cm2,
    cube_thickness_histogram, DoseDepthCurve, RaytraceRunner,
};

const HALF_WIDTH_CM: f64 = 0.5;

fn al_rho() -> f64 {
    MaterialKind::Al.density_g_cm3()
}

fn al_layer(thickness_g_cm2: f64) -> ShieldLayer {
    ShieldLayer {
        order: 1,
        material: MaterialKind::Al,
        thickness_g_cm2,
    }
}

fn cube_geometry() -> GeometryConfig {
    GeometryConfig {
        shield_material: MaterialKind::Al,
        detector_material: MaterialKind::Si,
        detector_thickness_cm: 0.01,
        layers: vec![al_layer(HALF_WIDTH_CM * al_rho())],
        material_densities: Default::default(),
        detector_material_name: "SI".into(),
    }
}

fn cube_rt_cfg(n_azimuth: usize, n_polar: usize) -> RaytraceConfig {
    RaytraceConfig {
        n_azimuth,
        n_polar,
        mode: Default::default(),
        dose_curve: None,
        curve_name: None,
        spectrum_curve: None,
        spectrum_curve_name: None,
        spectrum_particle: None,
        spectrum_reference_depth_g_cm2: None,
        geometry: RaytraceGeometry::Cube,
        detector_position_cm: [0.0, 0.0, 0.0],
        source_extent_cm: 50.0,
        depth_in_mm: false,
        log_log_interpolation: false,
        deterministic: false,
        detector_normal: None,
    }
}

fn run_cube_raytrace(n_azimuth: usize, n_polar: usize) -> srtc_rs::raytrace::RaytraceResult {
    let geom = cube_geometry();
    let cfg = cube_rt_cfg(n_azimuth, n_polar);
    let curve = DoseDepthCurve::linear_identity();
    let runner =
        RaytraceRunner::from_config(&cfg, &geom, &geom.layers, Some(&curve), None, None).unwrap();
    runner.run().unwrap()
}

/// Every ray of the runner, and its solid-angle mean, against h/max|nᵢ| written
/// out here: `cube_thickness_histogram` shares its formula with the runner.
#[test]
fn cube_ray_thickness_matches_analytic_pointwise() {
    let geom = cube_geometry();
    let curve = DoseDepthCurve::linear_identity();
    let cfg = cube_rt_cfg(72, 36);
    let runner =
        RaytraceRunner::from_config(&cfg, &geom, &geom.layers, Some(&curve), None, None).unwrap();
    let rays = runner.grid.weighted_directions();
    assert_eq!(rays.len(), 72 * 36);
    let (mut weight, mut sum) = (0.0, 0.0);
    for ray in &rays {
        let n = ray.direction.abs();
        let expected = HALF_WIDTH_CM * al_rho() / n.x.max(n.y).max(n.z);
        let traced = runner.path_depth_along_ray(ray).unwrap().total_g_cm2;
        assert!(
            (traced / expected - 1.0).abs() < 1e-12,
            "direction {n}: traced {traced} g/cm², chord {expected}"
        );
        // The angle form of the same chord.
        let (theta, phi) = (
            ray.direction.z.acos(),
            ray.direction.y.atan2(ray.direction.x),
        );
        let angles = cube_slant_thickness_g_cm2(theta, phi, HALF_WIDTH_CM, al_rho());
        assert!((angles / expected - 1.0).abs() < 1e-12, "{angles}");
        weight += ray.solid_angle_weight;
        sum += ray.solid_angle_weight * expected;
    }
    let mean = runner.run().unwrap().mean_depth_g_cm2;
    assert!(
        (mean / (sum / weight) - 1.0).abs() < 1e-12,
        "runner mean {mean} g/cm², {} from the chords",
        sum / weight
    );
}

#[test]
fn cube_thickness_histogram_statistics() {
    let n_az = 180;
    let n_pol = 90;
    let hist = cube_thickness_histogram(n_az, n_pol, HALF_WIDTH_CM, al_rho());
    let rt = run_cube_raytrace(n_az, n_pol);

    let tau_face = cube_face_normal_thickness_g_cm2(HALF_WIDTH_CM, al_rho());
    let tau_corner = cube_corner_thickness_g_cm2(HALF_WIDTH_CM, al_rho());

    let (total_wt, weighted_tau): (f64, f64) = hist
        .iter()
        .fold((0.0, 0.0), |(w, t), (tau, wt)| (w + wt, t + wt * tau));
    let mean_hist = weighted_tau / total_wt;
    let min_tau = hist.iter().map(|(t, _)| *t).fold(f64::INFINITY, f64::min);
    let max_tau = hist
        .iter()
        .map(|(t, _)| *t)
        .fold(f64::NEG_INFINITY, f64::max);

    assert!(
        min_tau >= tau_face - 1e-12,
        "min τ {min_tau} should be ≥ face-normal {tau_face}"
    );
    // Grid quantisation on 180×90 (deterministic, measured 2026-11-28): the
    // ray nearest a face normal reads τ_face·(1 + 2.1e-4) and the ray nearest
    // a corner τ_corner·(1 − 9.0e-3). Bounds are ~2.4× / ~1.3× those (were
    // 2/n_pol = 2.2e-2 and 2e-2, i.e. 100× and 2.2× the actual error).
    assert!(
        min_tau <= tau_face * (1.0 + 5e-4),
        "min τ {min_tau} should be near face-normal {tau_face} within grid resolution"
    );
    assert!(
        (max_tau - tau_corner).abs() / tau_corner < 0.012,
        "max τ {max_tau} vs corner {tau_corner}"
    );
    assert!(
        (rt.mean_depth_g_cm2 - mean_hist).abs() < 1e-10,
        "runner mean {:.6} vs histogram {:.6}",
        rt.mean_depth_g_cm2,
        mean_hist
    );
    assert!(
        (rt.min_depth_g_cm2 - min_tau).abs() < 1e-10,
        "runner min {:.6} vs grid min {min_tau}",
        rt.min_depth_g_cm2
    );
    assert!(
        (rt.max_depth_g_cm2 - max_tau).abs() < 1e-10,
        "runner max {:.6} vs grid max {max_tau}",
        rt.max_depth_g_cm2
    );

    // Exact τ = ρh requires |n_i| = 1; midpoint cosine grid never hits axis directions.
    let n_near_face = hist
        .iter()
        .filter(|(tau, _)| (*tau / tau_face - 1.0).abs() < 1e-2)
        .count();
    let frac_near_face = n_near_face as f64 / hist.len() as f64;
    assert!(
        frac_near_face > 0.0,
        "expected some near-face-normal rays on the grid"
    );

    eprintln!(
        "τ stats: mean={mean_hist:.6} min={min_tau:.6} max={max_tau:.6} near_face_frac={frac_near_face:.4}"
    );
}

#[test]
fn cube_analytic_mean_depth_reference() {
    let tau_face = cube_face_normal_thickness_g_cm2(HALF_WIDTH_CM, al_rho());
    let coarse = cube_thickness_histogram(36, 18, HALF_WIDTH_CM, al_rho());
    let fine = cube_thickness_histogram(360, 180, HALF_WIDTH_CM, al_rho());
    let mean = |hist: &[(f64, f64)]| -> f64 {
        let (w, t): (f64, f64) = hist
            .iter()
            .fold((0.0, 0.0), |(w, t), (tau, wt)| (w + wt, t + wt * tau));
        t / w
    };
    let mean_coarse = mean(&coarse);
    let mean_fine = mean(&fine);
    // Deterministic, measured 2026-11-28: 36×18 vs 360×180 differ by 2.37e-3;
    // the fine grid's mean/τ_face is 1.221369 against the exact 1.2213748
    // (direct quadrature of 1/max|n_i|, 4000×8000 midpoint grid) — 5e-6 off.
    // (Were 1e-2 and a one-sided `> 1.05`.)
    assert!(
        (mean_coarse - mean_fine).abs() / mean_fine < 5e-3,
        "mean τ convergence: coarse {mean_coarse:.6} fine {mean_fine:.6}"
    );
    assert!(
        (mean_fine / tau_face - 1.221_374_8).abs() < 3e-5,
        "mean τ / face-normal {:.7} vs exact 1.2213748",
        mean_fine / tau_face
    );
}
