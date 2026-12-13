//! Cube-centre ray-trace vs 3D adjoint MC (non-spherical slant depths).

#![cfg(feature = "geometry_3d")]

use std::path::Path;

use srtc_rs::io::{GeometryConfig, RaytraceConfig, RaytraceGeometry, ShieldLayer};
use srtc_rs::mc3d::cube_run::cube_adjoint_dose;
use srtc_rs::physics::{MaterialKind, ParticleKind};
use srtc_rs::raytrace::{load_dose_depth_curve, RaytraceRunner};
use srtc_rs::validation::mono_forward_1d_3d_compare::monoenergetic_fluence;
use srtc_rs::validation::shield2dose::AL_DENSITY_G_CM3;

const CURVE_PATH: &str = "examples/raytrace/curves/al_si_1d_dose_depth.csv";
const COMPARISON_DIR: &str = "tests/comparisons/raytrace_validation";

fn cube_normal_depth_g_cm2(half_side_cm: f64) -> f64 {
    half_side_cm * AL_DENSITY_G_CM3
}

fn cube_geometry(normal_depth_g_cm2: f64) -> GeometryConfig {
    GeometryConfig {
        shield_material: MaterialKind::Al,
        detector_material: MaterialKind::Si,
        detector_thickness_cm: 0.01,
        layers: vec![ShieldLayer {
            order: 1,
            material: MaterialKind::Al,
            thickness_g_cm2: normal_depth_g_cm2,
        }],
        material_densities: Default::default(),
        detector_material_name: "SI".into(),
    }
}

#[test]
fn cube_raytrace_mean_depth_exceeds_face_normal() {
    let path = Path::new(CURVE_PATH);
    if !path.is_file() {
        eprintln!("skip: missing {}", path.display());
        return;
    }
    let curve = load_dose_depth_curve(path, false, true).expect("curve");

    // 1 cm cube → half side 0.5 cm
    let half_side = 0.5;
    let normal_depth = cube_normal_depth_g_cm2(half_side);
    let geom = cube_geometry(normal_depth);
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
        geometry: RaytraceGeometry::Cube,
        detector_position_cm: [0.0, 0.0, 0.0],
        source_extent_cm: 50.0,
        depth_in_mm: false,
        log_log_interpolation: true,
        deterministic: false,
        detector_normal: None,
    };
    let runner =
        RaytraceRunner::from_config(&rt_cfg, &geom, &geom.layers, Some(&curve), None, None)
            .unwrap();
    let result = runner.run().unwrap();

    // Solid-angle mean of 1/max|n_i| over the sphere is 1.2213748 (direct
    // quadrature, 4000×8000 midpoint grid); this 180×90 grid reads 1.221515
    // (2026-11-28) — 1.4e-4 off from grid quantisation plus the 2.699 vs
    // 2.6989 g/cm³ Al density pair. Deterministic; ±5e-4 is ~3.5× that.
    // (Was the one-sided `> 1.05`, which a 15% mean-depth error would pass.)
    let ratio = result.mean_depth_g_cm2 / normal_depth;
    assert!(
        (ratio - 1.221_375).abs() < 5e-4,
        "cube mean depth {:.6} / face-normal {:.6} = {ratio:.6}, expected 1.221375",
        result.mean_depth_g_cm2,
        normal_depth
    );
    assert!(result.max_depth_g_cm2 > result.min_depth_g_cm2);
}

#[test]
#[ignore = "requires multigroup data; run with --ignored --features geometry_3d"]
fn cube_raytrace_vs_3d_adjoint_mono_proton() {
    let data = Path::new("data/processed/jendl-5");
    if !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: missing {}", data.display());
        return;
    }
    let curve_path = Path::new(CURVE_PATH);
    if !curve_path.is_file() {
        eprintln!("skip: dose-depth curve fixture missing");
        return;
    }
    let curve = load_dose_depth_curve(curve_path, false, true).expect("curve");

    let half_side_cm = 0.5; // 1 cm cube
    let normal_depth = cube_normal_depth_g_cm2(half_side_cm);
    let geom = cube_geometry(normal_depth);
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
        geometry: RaytraceGeometry::Cube,
        detector_position_cm: [0.0, 0.0, 0.0],
        source_extent_cm: 50.0,
        depth_in_mm: false,
        log_log_interpolation: true,
        deterministic: false,
        detector_normal: None,
    };
    let runner =
        RaytraceRunner::from_config(&rt_cfg, &geom, &geom.layers, Some(&curve), None, None)
            .unwrap();
    let rt = runner.run().expect("raytrace");

    let mg = srtc_rs::adjoint::MultigroupData::load(data).expect("mg");
    let tables = srtc_rs::physics::PhysicsTables::load(data).expect("tables");
    let fluence = monoenergetic_fluence(100.0);
    let adj = cube_adjoint_dose(
        half_side_cm,
        &fluence,
        ParticleKind::Proton,
        &mg,
        &tables,
        data,
        0.01,
        20_000,
        42,
    )
    .expect("3d adjoint");

    // Both the ray-trace curve and the 3D adjoint consume the *same* mono unit
    // fluence, so they compare directly — no slab fluence-scale (the 0.25
    // StraightAhead omni→one-sided-current factor) applies here. That factor is
    // only for spectrum-integrated omni-environment cases (see the shield2dose
    // harness), not this mono 4π-vs-4π cube test. Reported for context only.
    let fluence_scale_curve = srtc_rs::validation::shield2dose::slab_fluence_scale(
        srtc_rs::io::TransportGeometry::StraightAhead,
    );
    let fluence_scale_3d = 1.0; // 4π external source in cube adjoint geometry
    let adj_scaled = adj.dose_rad_day * (fluence_scale_curve / fluence_scale_3d);
    let rel_raw = (rt.dose - adj.dose_rad_day).abs() / adj.dose_rad_day.max(1e-30);
    let rel_scaled = (rt.dose - adj_scaled).abs() / adj_scaled.max(1e-30);

    // Ray-trace (1D slab curve folded over cube slant paths) vs full 3D adjoint
    // transport agree directly; residual gap is cube-corner slant sectoring.
    assert!(
        rel_raw < 0.35,
        "cube raytrace {:.4e} vs 3D adj {:.4e} rel_raw {rel_raw:.3}",
        rt.dose,
        adj.dose_rad_day,
    );

    std::fs::create_dir_all(COMPARISON_DIR).ok();
    let md = format!(
        "# Cube ray-trace vs 3D adjoint\n\n\
         | Quantity | Value |\n\
         |----------|------:|\n\
         | Al cube side | 1.0 cm |\n\
         | Half side | {half_side_cm} cm |\n\
         | Face-normal depth | {normal_depth:.4} g/cm² |\n\
         | Ray-trace dose | {:.4e} rad/day |\n\
         | 3D adjoint dose (4π source) | {:.4e} ± {:.2e} rad/day |\n\
         | 3D adj × fluence scale ({fluence_scale_curve}/{fluence_scale_3d}) | {:.4e} rad/day |\n\
         | Relative diff (raw) | {:.1}% |\n\
         | Relative diff (fluence-scaled) | {:.1}% |\n\
         | Mean slant depth (RT) | {:.4} g/cm² |\n\
         | Min / max slant depth | {:.4} / {:.4} g/cm² |\n\n\
         ## Interpretation\n\n\
         1. **Same input fluence:** both methods consume the identical mono unit \
         fluence, so they compare directly — raw doses agree to ~{raw_pct:.0}% \
         (ratio {raw_factor:.2}×). No slab fluence-scale applies here.\n\
         2. **Residual gap** is expected: ray-trace averages a **1D slab depth-dose \
         curve** over cube slant paths, while 3D adjoint resolves angular transport in \
         the cube CSG geometry (corner rays see longer paths; no spherical symmetry).\n\
         3. **Context:** the StraightAhead half-space scale ({fluence_scale_curve}) and \
         the 4π scale ({fluence_scale_3d}) matter only for spectrum-integrated \
         omni-environment comparisons, not this mono test (fluence-scaled diff \
         {scaled_pct:.0}% shown for reference).\n\
         4. **Pass criterion:** raw relative difference < 35%.\n",
        rt.dose,
        adj.dose_rad_day,
        adj.dose_std_rad,
        adj_scaled,
        rel_raw * 100.0,
        rel_scaled * 100.0,
        rt.mean_depth_g_cm2,
        rt.min_depth_g_cm2,
        rt.max_depth_g_cm2,
        raw_factor = adj.dose_rad_day / rt.dose.max(1e-30),
        raw_pct = rel_raw * 100.0,
        scaled_pct = rel_scaled * 100.0,
    );
    std::fs::write(format!("{COMPARISON_DIR}/cube_raytrace_vs_3d.md"), md).ok();
}
