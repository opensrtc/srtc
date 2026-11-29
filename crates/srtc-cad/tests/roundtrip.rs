//! End-to-end Phase-1 validation: synthesize a STEP file via the OCCT shim,
//! import it through the full pipeline, and check the artifact + report.

use srtc_cad::artifact::read_geometry_h5;
use srtc_cad::ffi;
use srtc_cad::importer::{import, ImportOptions};
use srtc_cad::report::Outcome;

fn make_and_import(
    kind: &str,
    opts: &ImportOptions,
) -> (tempfile::TempDir, srtc_cad::report::ImportReport) {
    let dir = tempfile::tempdir().unwrap();
    let step = dir.path().join(format!("{kind}.step"));
    ffi::write_test_step(step.to_str().unwrap(), kind).unwrap();
    let out = dir.path().join("out");
    let report = import(&step, &out, opts).unwrap();
    (dir, report)
}

#[test]
fn box_roundtrip_is_clean_and_exact() {
    let (dir, report) = make_and_import("box", &ImportOptions::default());
    assert_eq!(report.totals.parts, 1);
    let p = &report.parts[0];
    assert_eq!(p.outcome, Outcome::Clean, "{p:?}");
    assert!(p.mesh.watertight);
    assert!(p.brep.valid_initial);
    assert!(!p.brep.healed_applied);

    // 10 x 20 x 30 mm = 6 cm^3 exactly; planar faces mesh exactly.
    assert!(
        (p.mesh.volume_cm3 - 6.0).abs() < 1e-9,
        "box volume {}",
        p.mesh.volume_cm3
    );
    assert!(
        (p.mesh.area_cm2 - 22.0).abs() < 1e-9,
        "box area {}",
        p.mesh.area_cm2
    );
    // bbox 1 x 2 x 3 cm (origin corner).
    assert!(p
        .mesh
        .bbox_max
        .iter()
        .zip([1.0, 2.0, 3.0])
        .all(|(a, b)| (a - b).abs() < 1e-9));

    // Artifact readback.
    let parts = read_geometry_h5(&dir.path().join("out/geometry.h5")).unwrap();
    assert_eq!(parts.len(), 1);
    let (id, _name, mesh) = &parts[0];
    assert_eq!(id, "p0000");
    assert_eq!(mesh.triangles.len(), p.mesh.triangles);
    assert_eq!(mesh.vertices.len(), p.mesh.vertices);
}

#[test]
fn cylinder_volume_tracks_deflection() {
    let opts = ImportOptions {
        lin_defl_mm: 0.05,
        ang_defl_deg: 5.0,
        ..Default::default()
    };
    let (_dir, report) = make_and_import("cylinder", &opts);
    let p = &report.parts[0];
    assert_eq!(p.outcome, Outcome::Clean, "{p:?}");
    assert!(p.mesh.watertight);

    // r = 5 mm, h = 20 mm → V = 500π mm³ = 0.5π cm³. The tessellated volume is
    // inscribed, so it undershoots — by ~(2π/n)²/6 ≈ 0.1% at 5° deflection.
    let analytic = 0.5 * std::f64::consts::PI;
    assert!(p.mesh.volume_cm3 < analytic);
    assert!(
        (analytic - p.mesh.volume_cm3) / analytic < 0.01,
        "cylinder volume {} vs analytic {analytic}",
        p.mesh.volume_cm3
    );
    // The B-rep cross-check should agree tightly with the analytic value.
    let brep = p.brep.volume_cm3.expect("brep volume");
    assert!((brep - analytic).abs() / analytic < 1e-6);
}

#[test]
fn open_box_is_degraded_with_boundary_edges() {
    let (_dir, report) = make_and_import("open-box", &ImportOptions::default());
    let p = &report.parts[0];
    assert_eq!(p.outcome, Outcome::Degraded, "{p:?}");
    assert!(!p.mesh.watertight);
    assert!(p.mesh.boundary_edges > 0);
    assert!(p.mesh.triangles > 0, "degraded parts still carry a mesh");
}

#[test]
fn missing_file_errors_cleanly() {
    let dir = tempfile::tempdir().unwrap();
    let err = import(
        &dir.path().join("nope.step"),
        &dir.path().join("out"),
        &ImportOptions::default(),
    )
    .unwrap_err();
    assert!(err.to_string().contains("nope.step"), "{err:#}");
}
