//! Assembly-import validation (STEP import Phase 3) against the committed
//! `as1` fixture: product-tree dedup, instance transforms, spool resume.
//!
//! The load-bearing check: the instanced import (5 prototypes × 18 placements)
//! must reconstruct the flat whole-file compound *exactly* — total volume and
//! union AABB to machine precision. Volume alone would miss transform errors
//! (rigid transforms preserve it); the AABB pins translations and rotations.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use srtc_cad::importer::{import, ImportOptions};
use srtc_cad::mesh::IndexedMesh;
use srtc_cad::report::{ImportReport, Outcome};

/// Held by every test here, so they run one at a time. An assembly import
/// starts worker processes, and a worker started while another test has an
/// HDF5 file open inherits that file and its lock: the other test then cannot
/// reopen it ("unable to lock file", about 1 run in 70).
fn one_at_a_time() -> std::sync::MutexGuard<'static, ()> {
    static LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
    LOCK.lock().unwrap_or_else(|e| e.into_inner())
}

fn as1_path() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/step/as1_assembly.stp")
}

struct Loaded {
    report: ImportReport,
    /// Part group id → mesh.
    meshes: HashMap<String, IndexedMesh>,
    /// (prototype index, row-major 3x4 transform, path) per instance.
    instances: Vec<(u32, [f64; 12], String)>,
    part_ids: Vec<String>,
}

fn run_import(flat: bool, out: &Path) -> Loaded {
    let opts = ImportOptions {
        flat,
        ..Default::default()
    };
    let report = import(&as1_path(), out, &opts).expect("import as1");
    let h5 = out.join("geometry.h5");
    let mut part_ids = Vec::new();
    let mut meshes = HashMap::new();
    for (id, _name, mesh) in srtc_cad::artifact::read_geometry_h5(&h5).unwrap() {
        part_ids.push(id.clone());
        meshes.insert(id, mesh);
    }
    let instances = srtc_cad::artifact::read_instances(&h5)
        .unwrap()
        .into_iter()
        .map(|i| (i.prototype, i.transform, i.path))
        .collect();
    Loaded {
        report,
        meshes,
        instances,
        part_ids,
    }
}

fn mesh_volume(mesh: &IndexedMesh) -> f64 {
    let mut v6 = 0.0;
    for t in &mesh.triangles {
        let a = mesh.vertices[t[0] as usize];
        let b = mesh.vertices[t[1] as usize];
        let c = mesh.vertices[t[2] as usize];
        v6 += a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]);
    }
    v6 / 6.0
}

fn apply(t: &[f64; 12], p: [f64; 3]) -> [f64; 3] {
    [
        t[0] * p[0] + t[1] * p[1] + t[2] * p[2] + t[3],
        t[4] * p[0] + t[5] * p[1] + t[6] * p[2] + t[7],
        t[8] * p[0] + t[9] * p[1] + t[10] * p[2] + t[11],
    ]
}

#[test]
fn as1_instanced_import_reconstructs_flat_compound() {
    let _turn = one_at_a_time();
    let dir = tempfile::tempdir().unwrap();
    let asm = run_import(false, &dir.path().join("asm"));
    let flat = run_import(true, &dir.path().join("flat"));

    // Structure: 5 unique prototypes, 18 placements, root "as1".
    assert_eq!(asm.part_ids.len(), 5, "{:?}", asm.part_ids);
    assert_eq!(asm.instances.len(), 18);
    let asm_report = asm.report.assembly.as_ref().expect("assembly section");
    assert_eq!(asm_report.roots, vec!["as1".to_string()]);
    assert_eq!(asm_report.unit_cm, 0.1, "as1 is a millimetre file");
    assert!(asm.report.parts.iter().all(|p| p.outcome == Outcome::Clean));
    let names: Vec<&str> = asm.report.parts.iter().map(|p| p.name.as_str()).collect();
    for expect in ["nut", "bolt", "l-bracket", "rod", "plate"] {
        assert!(names.contains(&expect), "missing {expect} in {names:?}");
    }

    // Instance multiset: 8 nuts, 6 bolts, 2 l-brackets, 1 rod, 1 plate.
    let mut counts: HashMap<&str, usize> = HashMap::new();
    for (proto, _, _) in &asm.instances {
        let name = &asm.report.parts[*proto as usize].name;
        *counts.entry(name).or_default() += 1;
    }
    assert_eq!(counts["nut"], 8, "{counts:?}");
    assert_eq!(counts["bolt"], 6);
    assert_eq!(counts["l-bracket"], 2);
    assert_eq!(counts["rod"], 1);
    assert_eq!(counts["plate"], 1);

    // Flat compound reference.
    assert_eq!(flat.part_ids.len(), 1);
    let flat_mesh = &flat.meshes[&flat.part_ids[0]];
    let flat_vol = mesh_volume(flat_mesh);

    // Total volume (rigid-transform invariant) matches to machine precision.
    let inst_vol: f64 = asm
        .instances
        .iter()
        .map(|(proto, _, _)| mesh_volume(&asm.meshes[&asm.part_ids[*proto as usize]]))
        .sum();
    assert!(
        ((inst_vol - flat_vol) / flat_vol).abs() < 1e-12,
        "instanced {inst_vol} vs flat {flat_vol}"
    );

    // Union AABB of transformed instances == flat AABB: pins the transform
    // direction (F2 ∘ F1⁻¹), two-level composition, and unit scaling.
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for (proto, t, _) in &asm.instances {
        for v in &asm.meshes[&asm.part_ids[*proto as usize]].vertices {
            let p = apply(t, *v);
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
    }
    let (mut flo, mut fhi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for v in &flat_mesh.vertices {
        for k in 0..3 {
            flo[k] = flo[k].min(v[k]);
            fhi[k] = fhi[k].max(v[k]);
        }
    }
    for k in 0..3 {
        assert!(
            (lo[k] - flo[k]).abs() < 1e-9 && (hi[k] - fhi[k]).abs() < 1e-9,
            "AABB mismatch axis {k}: [{}, {}] vs flat [{}, {}]",
            lo[k],
            hi[k],
            flo[k],
            fhi[k]
        );
    }

    // Instance paths reflect the two-level tree.
    assert!(asm
        .instances
        .iter()
        .any(|(_, _, path)| path.starts_with("as1/") && path.matches('/').count() >= 2));
}

#[test]
fn as1_spool_resume_skips_converted_parts() {
    let _turn = one_at_a_time();
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("asm");
    let first = run_import(false, &out);
    assert_eq!(first.report.totals.failed, 0);

    // Mark spool state, re-import, and confirm the workers' outputs were
    // reused rather than regenerated.
    let probe = out.join("spool/p0000/geometry.h5");
    let mtime = std::fs::metadata(&probe).unwrap().modified().unwrap();
    let second = run_import(false, &out);
    assert_eq!(second.report.totals.parts, 5);
    assert_eq!(second.report.totals.failed, 0);
    assert_eq!(
        std::fs::metadata(&probe).unwrap().modified().unwrap(),
        mtime,
        "resume must not reconvert finished parts"
    );
}
