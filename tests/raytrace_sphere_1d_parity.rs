//! Sphere-centre ray-trace vs 1D dose-depth curve parity (spherical symmetry).

use std::path::Path;

use srtc_rs::io::{GeometryConfig, RaytraceConfig, RaytraceGeometry, ShieldLayer};
use srtc_rs::physics::MaterialKind;
use srtc_rs::raytrace::{load_dose_depth_curve, DoseDepthCurve, RaytraceRunner};
use srtc_rs::validation::shield2dose::AL_DENSITY_G_CM3;

const CURVE_PATH: &str = "examples/raytrace/curves/al_si_1d_dose_depth.csv";

fn al_layer(thickness_g_cm2: f64) -> ShieldLayer {
    ShieldLayer {
        order: 1,
        material: MaterialKind::Al,
        thickness_g_cm2,
    }
}

fn test_geometry(depth_g_cm2: f64) -> GeometryConfig {
    GeometryConfig {
        shield_material: MaterialKind::Al,
        detector_material: MaterialKind::Si,
        detector_thickness_cm: 0.01,
        layers: vec![al_layer(depth_g_cm2)],
        material_densities: Default::default(),
        detector_material_name: "SI".into(),
    }
}

fn rt_cfg() -> RaytraceConfig {
    RaytraceConfig {
        n_azimuth: 180,
        n_polar: 90,
        mode: Default::default(),
        dose_curve: None,
        curve_name: None,
        spectrum_curve: None,
        spectrum_curve_name: None,
        spectrum_particle: None,
        spectrum_reference_depth_g_cm2: None,
        geometry: RaytraceGeometry::Sphere,
        detector_position_cm: [0.0, 0.0, 0.0],
        source_extent_cm: 50.0,
        depth_in_mm: false,
        log_log_interpolation: true,
        deterministic: false,
        detector_normal: None,
    }
}

fn load_reference_curve() -> Option<DoseDepthCurve> {
    let path = Path::new(CURVE_PATH);
    if !path.is_file() {
        eprintln!("skip: missing curve {}", path.display());
        return None;
    }
    Some(load_dose_depth_curve(path, false, true).expect("parse curve"))
}

#[test]
fn sphere_raytrace_matches_1d_curve_at_shell_depths() {
    let curve = match load_reference_curve() {
        Some(c) => c,
        None => return,
    };

    let depths_g_cm2 = [0.027, 0.27, 2.7, 13.5, 27.0];
    let rt = rt_cfg();

    for &depth in &depths_g_cm2 {
        let expected = curve.dose_at(depth);
        let geom = test_geometry(depth);
        let runner =
            RaytraceRunner::from_config(&rt, &geom, &geom.layers, Some(&curve), None, None)
                .unwrap();
        let result = runner.run().unwrap();

        let rel = (result.dose - expected).abs() / expected.max(1e-30);
        // Constant chord, so exact up to round-off: measured ≤ 6.9e-13 at all
        // five depths (2026-11-28); was 1e-4.
        assert!(
            rel < 1e-10,
            "depth {depth} g/cm²: raytrace {:.6e} vs 1D curve {:.6e} (rel {rel:.2e})",
            result.dose,
            expected
        );
        assert!(
            (result.mean_depth_g_cm2 - depth).abs() < 1e-9,
            "mean depth {} vs {depth}",
            result.mean_depth_g_cm2
        );
    }
}

#[test]
fn sphere_0p5cm_radius_shell_matches_curve() {
    let curve = match load_reference_curve() {
        Some(c) => c,
        None => return,
    };

    // 0.5 cm radius Al shell → constant chord depth = ρ × 0.5 cm
    let shell_thickness_cm = 0.5;
    let depth_g_cm2 = shell_thickness_cm * AL_DENSITY_G_CM3;
    let expected = curve.dose_at(depth_g_cm2);

    let geom = test_geometry(depth_g_cm2);
    let runner =
        RaytraceRunner::from_config(&rt_cfg(), &geom, &geom.layers, Some(&curve), None, None)
            .unwrap();
    let result = runner.run().unwrap();

    let rel = (result.dose - expected).abs() / expected.max(1e-30);
    // Round-off only: measured 2.3e-13 (2026-11-28); was 1e-4.
    assert!(
        rel < 1e-10,
        "0.5 cm shell: raytrace {:.6e} vs 1D {:.6e} (rel {rel:.2e})",
        result.dose,
        expected
    );
}
