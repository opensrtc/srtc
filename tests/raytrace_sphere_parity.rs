//! Sphere-centre ray-trace parity: constant chord depth vs tabulated curve / 1D reference.

use srtc_rs::io::{
    GeometryConfig, HistorySamplingMode, RaytraceConfig, RaytraceGeometry, ShieldLayer,
    SourceConfig, TransportConfig, TransportGeometry,
};
use srtc_rs::physics::{MaterialKind, ParticleKind};
use srtc_rs::raytrace::{DoseDepthCurve, RayGrid, RaytraceRunner};
use srtc_rs::transport::{RunRequest, TransportEngine};
use srtc_rs::validation::shield2dose::AL_DENSITY_G_CM3;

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

#[test]
fn sphere_center_raytrace_matches_curve_at_depth() {
    let depth = 0.27;
    let expected_dose = 3.14e-2;
    let curve = DoseDepthCurve::from_tabulation(
        vec![0.0, depth, 2.0 * depth],
        vec![1.0e-1, expected_dose, 1.0e-3],
        false,
    )
    .unwrap();

    let rt_cfg = RaytraceConfig {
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
        log_log_interpolation: false,
        deterministic: false,
        detector_normal: None,
    };
    let geom = test_geometry(depth);
    let runner =
        RaytraceRunner::from_config(&rt_cfg, &geom, &geom.layers, Some(&curve), None, None)
            .unwrap();
    let result = runner.run().unwrap();

    // Constant chord on a tabulated node: round-off only, measured 2.3e-15
    // absolute on 3.14e-2 (2026-11-28); was 1e-6 (3e-5 relative).
    assert!(
        (result.dose - expected_dose).abs() < 1e-12,
        "raytrace dose {:.6e} vs curve {:.6e}",
        result.dose,
        expected_dose
    );
    assert!(
        (result.mean_depth_g_cm2 - depth).abs() < 1e-9,
        "mean depth {} vs {depth}",
        result.mean_depth_g_cm2
    );
}

#[test]
fn cosine_grid_solid_angle_weights_sum_to_four_pi() {
    let grid = RayGrid::new(180, 90);
    let sum: f64 = grid
        .weighted_directions()
        .iter()
        .map(|r| r.solid_angle_weight)
        .sum();
    // Summation round-off over 16200 weights: measured 3.5e-12 (2026-11-28).
    assert!((sum - 4.0 * std::f64::consts::PI).abs() < 1e-10);
}

// Not #[ignore]d: it skips by itself without a library, and takes 2 s with one.
// Until 2026-12-12 it looked for `multigroup.h5`, a file name no library has had
// since the coupled format, so even `--ignored` skipped it and reported `ok`.
#[test]
fn sphere_raytrace_agrees_with_spherical4pi_forward_mc() {
    let depth_mm = 1.0;
    let depth_g_cm2 = depth_mm * AL_DENSITY_G_CM3 / 10.0;
    let data_dir = std::path::Path::new("data/processed/jendl-5");
    if !data_dir.join("multigroup_coupled.h5").exists() {
        eprintln!("skipping: missing {}", data_dir.display());
        return;
    }

    let geom = test_geometry(depth_g_cm2);
    let config = srtc_rs::io::SimulationConfig {
        source: SourceConfig {
            particle: ParticleKind::Proton,
            spectrum_csv: "inline".to_string(),
            spectrum_unit: "per_history".to_string(),
            spectrum_form: "differential".to_string(),
            spectrum_interpolation: "log_linear".to_string(),
            inline_spectrum: vec![
                srtc_rs::io::SpectrumPoint {
                    energy_mev: 100.0,
                    value: 1.0,
                },
                srtc_rs::io::SpectrumPoint {
                    energy_mev: 100.1,
                    value: 1.0,
                },
            ],
            spectra: Vec::new(),
        },
        geometry: geom.clone(),
        scoring: srtc_rs::io::ScoringConfig {
            detector_area_cm2: 1.0,
            detector_mass_kg: None,
            ..Default::default()
        },
        physics: srtc_rs::io::PhysicsConfig {
            data_dir: data_dir.to_string_lossy().to_string(),
            provider: "sample".to_string(),
            stopping_mode: "total".to_string(),
            allow_effective_charge_scaling: false,
        },
        transport: TransportConfig {
            min_energy_mev: 0.1,
            geometry: TransportGeometry::Spherical4Pi,
            ..TransportConfig::default()
        },
        energy_groups: Default::default(),
        raytrace: None,
        raytrace_curves: Default::default(),
        raytrace_spectra: Default::default(),
        mcnp_geometry: None,
    };

    let engine = TransportEngine::new(config).expect("transport engine");
    let mc = engine
        .run(RunRequest::new(
            depth_g_cm2,
            2_000,
            HistorySamplingMode::Population,
            42,
        ))
        .expect("forward MC");

    let curve = DoseDepthCurve::from_tabulation(
        vec![0.0, depth_g_cm2],
        vec![mc.dose_rad_day * 10.0, mc.dose_rad_day],
        false,
    )
    .unwrap();

    let rt_cfg = RaytraceConfig {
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
        log_log_interpolation: false,
        deterministic: false,
        detector_normal: None,
    };
    let runner =
        RaytraceRunner::from_config(&rt_cfg, &geom, &geom.layers, Some(&curve), None, None)
            .unwrap();
    let rt = runner.run().unwrap();

    let rel_err = (rt.dose - mc.dose_rad_day).abs() / mc.dose_rad_day.max(1e-30);
    assert!(
        rel_err < 0.01,
        "raytrace {:.6e} vs 1D Spherical4Pi {:.6e} (rel err {rel_err:.4})",
        rt.dose,
        mc.dose_rad_day
    );
}
