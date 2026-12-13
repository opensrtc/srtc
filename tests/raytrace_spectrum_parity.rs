//! Spectrum ray-trace parity: uniform shell depth → 1D spectrum at that depth.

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

#[test]
fn uniform_depth_sphere_matches_1d_spectrum_synthetic() {
    let depth = 2.0;
    let table = SpectrumDepthTable::linear_depth_test(ParticleKind::Proton, &[depth], 4);
    let geom = test_geometry(depth);
    let runner =
        RaytraceSpectrumRunner::from_config(&rt_cfg(), &geom, &geom.layers, &table, None, None)
            .unwrap();
    let result = runner.run().unwrap();
    let expected = table.spectrum_at(depth);
    for (got, exp) in result.fluence.iter().zip(expected.iter()) {
        let rel = (got - exp).abs() / exp.max(1e-30);
        assert!(rel < 1e-10, "bin {got} vs {exp} (rel {rel:.2e})");
    }
}

#[test]
fn uniform_depth_cube_single_material_spectrum_parity() {
    let rho = MaterialKind::Al.density_g_cm3();
    let half_width = 0.5;
    let depth = half_width * rho;
    let table = SpectrumDepthTable::linear_depth_test(ParticleKind::Proton, &[depth], 3);
    let geom = test_geometry(depth);
    let mut cfg = rt_cfg();
    cfg.geometry = RaytraceGeometry::Cube;
    cfg.n_azimuth = 1;
    cfg.n_polar = 1;
    let runner =
        RaytraceSpectrumRunner::from_config(&cfg, &geom, &geom.layers, &table, None, None).unwrap();
    let result = runner.run().unwrap();
    let expected = table.spectrum_at(depth);
    for (got, exp) in result.fluence.iter().zip(expected.iter()) {
        assert!(
            (got - exp).abs() < 1e-10,
            "cube face-normal bin {got} vs {exp}"
        );
    }
}

#[test]
fn proton_spectrum_depth_files_load_and_sphere_parity() {
    let dir = Path::new("test_spectrums");
    if !dir.is_dir() {
        eprintln!("skip: missing test_spectrums/");
        return;
    }

    let mut entries: Vec<(f64, std::path::PathBuf)> = std::fs::read_dir(dir)
        .unwrap()
        .filter_map(|e| e.ok())
        .filter_map(|e| {
            let name = e.file_name().to_string_lossy().into_owned();
            depth_from_proton_filename(&name).map(|d| (d, e.path()))
        })
        .collect();
    if entries.len() < 2 {
        eprintln!("skip: need ≥2 proton depth CSVs in test_spectrums/");
        return;
    }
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
