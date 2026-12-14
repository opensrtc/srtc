//! IGES import: the same OCCT heal → mesh → repair pipeline as STEP, entered
//! through `IGESControl_Reader`. IGES has two ways to say "a box" and CAD
//! systems overwhelmingly write the second:
//!
//! - manifold solids (entity 186), which arrive as a solid;
//! - loose trimmed surfaces (144), which are six unrelated faces until sewn.
//!
//! Both must come out as one watertight part of the exact volume.

use srtc_cad::importer::{import, is_iges, ImportOptions};
use srtc_cad::report::{ImportReport, Outcome};
use std::path::Path;

fn make_and_import(kind: &str, brep: bool, file: &str) -> ImportReport {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join(file);
    srtc_cad::ffi::write_test_iges(path.to_str().unwrap(), kind, brep).unwrap();
    import(&path, &dir.path().join("out"), &ImportOptions::default()).unwrap()
}

fn assert_exact_box(report: &ImportReport) {
    assert_eq!(report.totals.parts, 1, "{:?}", report.parts);
    let p = &report.parts[0];
    assert!(p.mesh.watertight, "{p:?}");
    // 10 x 20 x 30 mm = 6 cm^3, 22 cm^2; planar faces mesh exactly.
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
}

#[test]
fn a_box_written_as_loose_surfaces_is_sewn_into_one_solid() {
    let report = make_and_import("box", false, "box.igs");
    assert_exact_box(&report);
    let p = &report.parts[0];
    // Six faces and no solid on the way in: healing has to have run.
    assert!(p.brep.healed_applied, "{p:?}");
    assert_ne!(p.outcome, Outcome::Degraded, "{p:?}");
}

#[test]
fn a_box_written_as_a_manifold_solid_imports_as_one_part() {
    // The long extension and upper case are the same format.
    let report = make_and_import("box", true, "BOX.IGES");
    assert_exact_box(&report);
}

#[test]
fn a_cylinder_as_loose_surfaces_is_watertight_and_near_its_volume() {
    let report = make_and_import("cylinder", false, "cyl.igs");
    assert_eq!(report.totals.parts, 1, "{:?}", report.parts);
    let p = &report.parts[0];
    assert!(p.mesh.watertight, "{p:?}");
    // r = 5 mm, h = 20 mm: 500 pi mm^3 = 1.5708 cm^3. Faceting is inscribed, so
    // the mesh reads slightly under.
    let exact = 0.5 * std::f64::consts::PI;
    assert!(
        p.mesh.volume_cm3 < exact && p.mesh.volume_cm3 > 0.97 * exact,
        "cylinder volume {} vs {exact}",
        p.mesh.volume_cm3
    );
}

#[test]
fn an_open_shell_is_reported_degraded_not_closed_by_guesswork() {
    // Five faces of a box. Its opening (perimeter 60–100 mm) is far above the
    // hole cap, so it must stay open and be flagged, exactly as for STEP.
    let report = make_and_import("open-box", false, "open.igs");
    assert_eq!(report.totals.parts, 1, "{:?}", report.parts);
    let p = &report.parts[0];
    assert!(!p.mesh.watertight, "{p:?}");
    assert_eq!(p.outcome, Outcome::Degraded, "{p:?}");
}

#[test]
fn separate_bodies_in_one_file_become_separate_parts() {
    // IGES has no part structure, so the importer has to find the bodies: twelve
    // loose faces must come out as two closed parts, not one part of two lumps.
    for brep in [false, true] {
        let report = make_and_import("two-boxes", brep, "two.igs");
        assert_eq!(report.totals.parts, 2, "brep={brep}: {:?}", report.parts);
        let mut volumes: Vec<f64> = report.parts.iter().map(|p| p.mesh.volume_cm3).collect();
        volumes.sort_by(|a, b| a.partial_cmp(b).unwrap());
        assert!(
            (volumes[0] - 0.125).abs() < 1e-9,
            "brep={brep}: {volumes:?}"
        );
        assert!((volumes[1] - 6.0).abs() < 1e-9, "brep={brep}: {volumes:?}");
        assert!(report.parts.iter().all(|p| p.mesh.watertight));
    }
}

#[test]
fn the_format_follows_the_extension() {
    assert!(is_iges(Path::new("a/b/part.igs")));
    assert!(is_iges(Path::new("PART.IGES")));
    assert!(!is_iges(Path::new("part.step")));
    assert!(!is_iges(Path::new("part.stp")));
    assert!(!is_iges(Path::new("igs")));
}

#[test]
fn a_file_that_is_not_iges_is_an_error_with_the_file_named() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("junk.igs");
    std::fs::write(&path, "this is not an IGES file\n").unwrap();
    let err = import(&path, &dir.path().join("out"), &ImportOptions::default()).unwrap_err();
    assert!(format!("{err:#}").contains("junk.igs"), "{err:#}");
}
