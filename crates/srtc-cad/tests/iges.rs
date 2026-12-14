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

/// Subfigures (308 definitions placed by 408 instances) are IGES's assembly
/// structure. `bracket` holds a box and two placements of `pin`, and the file
/// places `bracket` twice, the second turned 90° about z and moved: two parts,
/// six placements, three tree levels.
#[test]
fn subfigures_become_shared_parts_with_a_tree() {
    let report = make_and_import("subfigures", false, "asm.igs");
    let names: Vec<&str> = report.parts.iter().map(|p| p.name.as_str()).collect();
    assert_eq!(names, ["bracket", "pin"], "one part per definition");
    assert!((report.parts[0].mesh.volume_cm3 - 6.0).abs() < 1e-9);
    assert!((report.parts[1].mesh.volume_cm3 - 0.125).abs() < 1e-9);

    let asm = report.assembly.as_ref().expect("an assembly");
    assert_eq!(asm.roots, ["asm"]);
    let placed: Vec<(&str, &str)> = asm
        .instances
        .iter()
        .map(|i| (i.path.as_str(), i.prototype.as_str()))
        .collect();
    assert_eq!(
        placed,
        [
            ("asm/bracket/bracket", "p0000"),
            ("asm/bracket/pin/pin", "p0001"),
            ("asm/bracket/pin/pin", "p0001"),
            ("asm/bracket/bracket", "p0000"),
            ("asm/bracket/pin/pin", "p0001"),
            ("asm/bracket/pin/pin", "p0001"),
        ]
    );

    let close = |got: &[f64; 12], want: [f64; 12]| {
        for (g, w) in got.iter().zip(want) {
            assert!((g - w).abs() < 1e-9, "{got:?} != {want:?}");
        }
    };
    // First bracket where it was drawn; its second pin 20 mm along x, 10 along y.
    close(
        &asm.instances[0].transform_cm,
        [1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.],
    );
    close(
        &asm.instances[2].transform_cm,
        [1., 0., 0., 2., 0., 1., 0., 1., 0., 0., 1., 0.],
    );
    // Second bracket: x' = -y + 100 mm, y' = x, z' = z + 7 mm; the pin's own
    // placement (20, 10, 0) mm goes through that.
    close(
        &asm.instances[3].transform_cm,
        [0., -1., 0., 10., 1., 0., 0., 0., 0., 0., 1., 0.7],
    );
    close(
        &asm.instances[5].transform_cm,
        [0., -1., 0., 9., 1., 0., 0., 2., 0., 0., 1., 0.7],
    );
    // One chain level per path component, composing to the transform.
    let pin = &asm.instances[5];
    let levels: Vec<&str> = pin.chain.iter().map(|l| l.name.as_str()).collect();
    assert_eq!(levels, ["asm", "bracket", "pin", "pin"]);
    close(
        &pin.chain[2].transform_cm,
        [1., 0., 0., 2., 0., 1., 0., 1., 0., 0., 1., 0.],
    );
}

/// The placements are what a deck's `MESH instance=<k>` selects, so the written
/// artifact must hold them.
#[test]
fn the_artifact_carries_the_iges_placements() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("asm.igs");
    srtc_cad::ffi::write_test_iges(path.to_str().unwrap(), "subfigures", false).unwrap();
    let out = dir.path().join("out");
    import(&path, &out, &ImportOptions::default()).unwrap();
    let instances = srtc_cad::artifact::read_instances(&out.join("geometry.h5")).unwrap();
    assert_eq!(instances.len(), 6);
    let protos: Vec<u32> = instances.iter().map(|i| i.prototype).collect();
    assert_eq!(protos, [0, 1, 1, 0, 1, 1]);
    assert_eq!(instances[5].chain.len(), 4);
}

/// A file with no subfigures stays a flat list: no assembly, parts placed as drawn.
#[test]
fn a_file_without_subfigures_has_no_assembly() {
    let report = make_and_import("two-boxes", false, "two.igs");
    assert!(report.assembly.is_none());
    assert_eq!(report.totals.parts, 2);
}
