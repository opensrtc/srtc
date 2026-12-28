//! GDML / STL export validation (STEP import Phase 6) against the as1 fixture.
//!
//! Structural checks only — the authoritative validation is loading the
//! export with the real Geant4 parser via `geant4/gdml_probe/` (run manually;
//! needs a GDML-enabled Geant4 install). That probe confirmed: all 18 as1
//! instances place with rotations exact to 2e-16 and translations exact to
//! print precision, and the plate's Geant4 mass equals volume × density.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use srtc_cad::gdml::{export_gdml, export_stl_bundle, load, GdmlOptions};
use srtc_cad::importer::{import, ImportOptions};

/// Held by every test here, so they run one at a time. An assembly import
/// starts worker processes, and a worker started while another test has an
/// HDF5 file open inherits that file and its lock: the other test then cannot
/// reopen it ("unable to lock file", about 1 run in 70).
fn one_at_a_time() -> std::sync::MutexGuard<'static, ()> {
    static LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
    LOCK.lock().unwrap_or_else(|e| e.into_inner())
}

fn as1_artifact(dir: &Path) -> PathBuf {
    let out = dir.join("as1.geo");
    import(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/step/as1_assembly.stp"),
        &out,
        &ImportOptions::default(),
    )
    .expect("import as1");
    out
}

#[test]
fn as1_gdml_export_is_structurally_sound() {
    let _turn = one_at_a_time();
    let dir = tempfile::tempdir().unwrap();
    let geo = as1_artifact(dir.path());
    let exp = load(&geo).unwrap();
    assert_eq!(exp.parts.len(), 5);
    assert_eq!(exp.instances.len(), 18);

    let out = dir.path().join("as1.gdml");
    let opts = GdmlOptions {
        materials: HashMap::from([("plate".to_string(), "G4_Al".to_string())]),
        default_material: "G4_STAINLESS-STEEL".to_string(),
        ..Default::default()
    };
    let warnings = export_gdml(&exp, &opts, &out).unwrap();
    assert!(
        warnings.is_empty(),
        "clean parts must export warning-free: {warnings:?}"
    );

    let text = std::fs::read_to_string(&out).unwrap();
    // One tessellated solid per prototype, one facet per triangle.
    assert_eq!(text.matches("<tessellated ").count(), 5);
    let total_tris: usize = exp.parts.iter().map(|(_, _, m)| m.triangles.len()).sum();
    assert_eq!(text.matches("<triangular ").count(), total_tris);
    // One physvol per instance inside one world.
    assert_eq!(text.matches("<physvol ").count(), 18);
    assert_eq!(text.matches("<world ref=\"world_log\"/>").count(), 1);
    // Materials: explicit mapping + default.
    assert!(text.contains("<materialref ref=\"G4_Al\"/>"));
    assert!(text.contains("<materialref ref=\"G4_STAINLESS-STEEL\"/>"));
    assert!(text.contains("<materialref ref=\"G4_Galactic\"/>"));
    // Rotated instances carry rotation tags; the identity plate does not need one.
    assert!(text.matches("<rotation ").count() >= 10);
    // Balanced document.
    assert!(text.trim_end().ends_with("</gdml>"));
}

#[test]
fn flat_artifact_exports_one_identity_instance() {
    let _turn = one_at_a_time();
    let dir = tempfile::tempdir().unwrap();
    let step = dir.path().join("box.step");
    srtc_cad::ffi::write_test_step(step.to_str().unwrap(), "box").unwrap();
    let geo = dir.path().join("box.geo");
    import(&step, &geo, &ImportOptions::default()).unwrap();

    let exp = load(&geo).unwrap();
    assert_eq!(
        exp.instances.len(),
        1,
        "flat artifacts synthesize an identity instance"
    );
    let out = dir.path().join("box.gdml");
    export_gdml(&exp, &GdmlOptions::default(), &out).unwrap();
    let text = std::fs::read_to_string(&out).unwrap();
    assert_eq!(text.matches("<physvol ").count(), 1);
    // Identity placement: no rotation element.
    assert_eq!(text.matches("<rotation ").count(), 0);
}

#[test]
fn emit_deck_places_every_instance() {
    let _turn = one_at_a_time();
    use srtc_cad::deck_emit::{emit_deck, parse_material_flag, DeckOptions};

    let dir = tempfile::tempdir().unwrap();
    let geo = as1_artifact(dir.path());
    let exp = load(&geo).unwrap();

    let mut opts = DeckOptions::default();
    // Compendium ids, not atomic numbers: 271 is iron, 182 aluminum. Using Z
    // here (26 / 13) silently selects Methanol and Tissue-Equivalent Gas, and
    // the cell density does not save you — Region carries none, so both
    // raytrace and mc3d resolve density from the material.
    let (k, v) = parse_material_flag("bolt=271:7.874").unwrap();
    opts.materials.insert(k, v);
    let out = dir.path().join("scene.mcnp");
    emit_deck(&exp, &opts, "as1.geo/geometry.h5", &out).unwrap();

    let text = std::fs::read_to_string(&out).unwrap();
    // 18 MESH surface cards with instance selectors 0..17, one per occurrence.
    assert_eq!(
        text.matches(" MESH file=as1.geo/geometry.h5 instance=")
            .count(),
        18
    );
    for k in 0..18 {
        assert!(text.contains(&format!("instance={k} ")), "instance {k}");
    }
    // 18 material cells + vacuum + outside world, with the material override.
    assert_eq!(text.matches("imp=1.0").count(), 19);
    assert_eq!(text.matches("imp=0.0").count(), 1);
    assert_eq!(text.matches("271 -7.874").count(), 6, "six bolts in iron");
    assert!(text.contains("182 -2.6989"), "default aluminum elsewhere");
    // Fitted world sphere.
    assert_eq!(text.matches("\n19 S ").count(), 1);
}

#[test]
fn stl_bundle_sizes_and_headers() {
    let _turn = one_at_a_time();
    let dir = tempfile::tempdir().unwrap();
    let geo = as1_artifact(dir.path());
    let exp = load(&geo).unwrap();
    let out = dir.path().join("stl");
    let files = export_stl_bundle(&exp, &out).unwrap();
    assert_eq!(files.len(), 5);
    for (fname, (_, _, mesh)) in files.iter().zip(&exp.parts) {
        let data = std::fs::read(out.join(fname)).unwrap();
        let n = u32::from_le_bytes(data[80..84].try_into().unwrap()) as usize;
        assert_eq!(n, mesh.triangles.len(), "{fname}");
        assert_eq!(data.len(), 84 + 50 * n, "{fname}");
    }
}

/// A flat artifact (no `/instances`) is written with `part=<id>` selectors, and
/// the deck loads: `instance=<k>` on one is refused by the engine (#111).
#[test]
fn emit_deck_of_a_flat_artifact_loads() {
    let _turn = one_at_a_time();
    use srtc_cad::deck_emit::{emit_deck, DeckOptions};

    let dir = tempfile::tempdir().unwrap();
    let step = dir.path().join("box.step");
    srtc_cad::ffi::write_test_step(step.to_str().unwrap(), "box").unwrap();
    let geo = dir.path().join("box.geo");
    import(&step, &geo, &ImportOptions::default()).unwrap();
    let exp = load(&geo).unwrap();
    assert!(!exp.placed, "a single box has no /instances table");

    let out = dir.path().join("box.mcnp");
    emit_deck(&exp, &DeckOptions::default(), "box.geo/geometry.h5", &out).unwrap();
    let text = std::fs::read_to_string(&out).unwrap();
    assert!(!text.contains("instance="), "{text}");
    assert!(
        text.contains(&format!(
            "1 MESH file=box.geo/geometry.h5 part={} ",
            exp.parts[0].0
        )),
        "{text}"
    );

    let geometry = geometry::parse_geometry_file(&out).expect("the emitted deck loads");
    assert!(
        geometry
            .surfaces
            .iter()
            .any(|s| matches!(s, geometry::Surface::Mesh(_))),
        "the imported part is a surface of the loaded deck"
    );
    assert_eq!(geometry.regions.len(), 3, "the part, the gap, the world");
}

/// An assembly's emitted deck loads too, every instance placed.
#[test]
fn emit_deck_of_an_assembly_loads() {
    let _turn = one_at_a_time();
    use srtc_cad::deck_emit::{emit_deck, DeckOptions};

    let dir = tempfile::tempdir().unwrap();
    let geo = as1_artifact(dir.path());
    let exp = load(&geo).unwrap();
    assert!(exp.placed);
    let out = dir.path().join("scene.mcnp");
    emit_deck(&exp, &DeckOptions::default(), "as1.geo/geometry.h5", &out).unwrap();
    let geometry = geometry::parse_geometry_file(&out).expect("the emitted deck loads");
    assert_eq!(geometry.regions.len(), 20);
}
