//! Multi-material layer stack ray-trace depth verification.

use std::str::FromStr;

use srtc_rs::io::{GeometryConfig, RaytraceConfig, RaytraceGeometry, ShieldLayer};
use srtc_rs::physics::MaterialKind;
use srtc_rs::raytrace::{DoseDepthCurve, RayGrid, RaytraceRunner};

fn al_layer(thickness_g_cm2: f64) -> ShieldLayer {
    ShieldLayer {
        order: 1,
        material: MaterialKind::Al,
        thickness_g_cm2,
    }
}

fn cu_layer(thickness_g_cm2: f64) -> ShieldLayer {
    ShieldLayer {
        order: 2,
        material: MaterialKind::from_str("copper").unwrap(),
        thickness_g_cm2,
    }
}

fn geom(layers: Vec<ShieldLayer>) -> GeometryConfig {
    GeometryConfig {
        shield_material: MaterialKind::Al,
        detector_material: MaterialKind::Si,
        detector_thickness_cm: 0.01,
        layers,
        material_densities: Default::default(),
        detector_material_name: "SI".into(),
    }
}

fn rt_cfg(geometry: RaytraceGeometry) -> RaytraceConfig {
    RaytraceConfig {
        n_azimuth: 1,
        n_polar: 2,
        mode: Default::default(),
        dose_curve: None,
        curve_name: None,
        spectrum_curve: None,
        spectrum_curve_name: None,
        spectrum_particle: None,
        spectrum_reference_depth_g_cm2: None,
        geometry,
        detector_position_cm: [0.0, 0.0, 0.0],
        source_extent_cm: 50.0,
        depth_in_mm: false,
        log_log_interpolation: false,
        deterministic: false,
        detector_normal: None,
    }
}

#[test]
fn two_layer_al_cu_slab_stack_hand_calculation() {
    let layers = vec![al_layer(0.1), cu_layer(0.2)];
    let geom = geom(layers.clone());
    let cfg = rt_cfg(RaytraceGeometry::LayeredStack);
    let curve = DoseDepthCurve::linear_identity();
    let runner =
        RaytraceRunner::from_config(&cfg, &geom, &layers, Some(&curve), None, None).unwrap();

    let rays = RayGrid::new(1, 2).weighted_directions();
    // polar bin midpoint μ = ±0.5
    for ray in &rays {
        let path = runner.path_depth_along_ray(ray).unwrap();
        assert!(
            (path.total_g_cm2 - 0.6).abs() < 1e-12,
            "total τ = {}",
            path.total_g_cm2
        );
        assert_eq!(path.segments.len(), 2);
        assert!((path.segments[0].thickness_g_cm2 - 0.2).abs() < 1e-12);
        assert!((path.segments[1].thickness_g_cm2 - 0.4).abs() < 1e-12);
        assert_eq!(path.segments[0].material, MaterialKind::Al);
        assert_eq!(
            path.segments[1].material,
            MaterialKind::from_str("copper").unwrap()
        );
    }

    let result = runner.run().unwrap();
    assert!((result.mean_depth_g_cm2 - 0.6).abs() < 1e-12);
}

#[test]
fn sphere_multi_layer_sums_areal_depth() {
    let layers = vec![al_layer(0.1), cu_layer(0.2)];
    let geom = geom(layers.clone());
    let cfg = rt_cfg(RaytraceGeometry::Sphere);
    let curve = DoseDepthCurve::linear_identity();
    let runner =
        RaytraceRunner::from_config(&cfg, &geom, &layers, Some(&curve), None, None).unwrap();
    let result = runner.run().unwrap();
    assert!((result.mean_depth_g_cm2 - 0.3).abs() < 1e-12);
}
