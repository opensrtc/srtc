//! Spectrum ray-trace parity: each ray reads the table at its own depth.

use std::path::Path;

use srtc_rs::io::{GeometryConfig, RaytraceConfig, RaytraceGeometry, RaytraceMode, ShieldLayer};
use srtc_rs::physics::{MaterialKind, ParticleKind};
use srtc_rs::raytrace::{
    depth_from_proton_filename, load_proton_spectrum_depth_files, RaytraceSpectrumRunner,
    SpectrumDepthTable,
};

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
        mode: RaytraceMode::Spectrum,
        dose_curve: None,
        curve_name: None,
        spectrum_curve: None,
        spectrum_curve_name: None,
        spectrum_particle: Some(ParticleKind::Proton),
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

/// A table whose bin `b` holds depth × (b + 1), tabulated either side of every
/// depth used, so the result is the solid-angle mean depth × (b + 1). (It was
/// tabulated at the expected depth alone, where any ray depth read the same.)
fn check_depth_linear_spectrum(geometry: RaytraceGeometry, layer: f64, mean: f64, tol: f64) {
    let table = SpectrumDepthTable::linear_depth_test(ParticleKind::Proton, &[0.5, 1.5, 6.0], 4);
    let geom = test_geometry(layer);
    let mut cfg = rt_cfg();
    cfg.geometry = geometry;
    let result = RaytraceSpectrumRunner::from_config(&cfg, &geom, &geom.layers, &table, None, None)
        .unwrap()
        .run()
        .unwrap();
    assert!(
        (result.mean_depth_g_cm2 / mean - 1.0).abs() < tol,
        "mean depth {} g/cm², expected {mean}",
        result.mean_depth_g_cm2
    );
    assert_eq!(result.fluence.len(), 4);
    for (b, got) in result.fluence.iter().enumerate() {
        let expected = mean * (b as f64 + 1.0);
        assert!(
            (got / expected - 1.0).abs() < tol,
            "bin {b}: {got}, expected {expected}"
        );
    }
}

#[test]
fn sphere_spectrum_is_the_table_at_the_shell_depth() {
    check_depth_linear_spectrum(RaytraceGeometry::Sphere, 2.0, 2.0, 1e-10);
}

/// The mean chord from a cube's centre is 1.2213748 half-widths (quadrature of
/// 1/max|nᵢ|); the 180 × 90 grid is 1.1e-4 off it.
#[test]
fn cube_spectrum_is_the_table_at_the_mean_chord() {
    let depth = 0.5 * MaterialKind::Al.density_g_cm3();
    check_depth_linear_spectrum(RaytraceGeometry::Cube, depth, depth * 1.221_374_8, 2e-4);
}

#[test]
fn proton_spectrum_depth_files_load_and_sphere_parity() {
    let dir = Path::new("test_spectrums");
    let mut entries: Vec<(f64, std::path::PathBuf)> = std::fs::read_dir(dir)
        .unwrap()
        .filter_map(|e| e.ok())
        .filter_map(|e| {
            let name = e.file_name().to_string_lossy().into_owned();
            depth_from_proton_filename(&name).map(|d| (d, e.path()))
        })
        .collect();
    assert!(
        entries.len() >= 4,
        "only {} of the committed proton depth CSVs found in test_spectrums/",
        entries.len()
    );
    entries.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    entries.truncate(4);

    let table = load_proton_spectrum_depth_files(&entries).expect("load spectra");

    for &(depth, _) in &entries {
        let geom = test_geometry(depth);
        let runner =
            RaytraceSpectrumRunner::from_config(&rt_cfg(), &geom, &geom.layers, &table, None, None)
                .unwrap();
        let result = runner.run().unwrap();
        let expected = table.spectrum_at(depth);
        assert_eq!(
            result.fluence.len(),
            expected.len(),
            "depth {depth}: bin count"
        );
        // Every bin, not only the peak: a uniform-depth sphere must return the
        // tabulated spectrum at that depth.
        let peak_exp = expected.iter().cloned().fold(0.0_f64, f64::max);
        for (i, (&got, &exp)) in result.fluence.iter().zip(&expected).enumerate() {
            let diff = (got - exp).abs();
            assert!(
                diff <= 1e-6 * exp.abs() + 1e-12 * peak_exp,
                "depth {depth} g/cm², bin {i}: {got:e} vs tabulated {exp:e}"
            );
        }
    }
}
