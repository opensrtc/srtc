//! Scania 6x4 truck, all-aluminium: a detector inside every placed part,
//! deterministic curve-mode raytrace against the 3D adjoint, protons.
//!
//! The study itself is `tests/comparisons/scania_truck_all_parts/` (README,
//! `run_study.py`, committed results). The full run takes ~10 h; these tests
//! re-check it in minutes — geometry containment for every detector, and both
//! transport legs on a fixed stratified subset — and skip cleanly when the CAD
//! artifact is absent (the 294 MB STEP file and its import live in the
//! gitignored `test_geometry/`, so hosted CI skips them; the validation ledger
//! runs them where the import exists).
//!
//! Regenerate the import first (see the study README):
//!   srtc-cad import test_geometry/Scania-8x4.stp --out test_geometry/scania_coarse.geo \
//!       --lin-defl-mm 1.0 --ang-defl-deg 30
#![cfg(feature = "geometry_3d")]

use std::collections::HashMap;
use std::path::Path;

use glam::DVec3;

const STUDY: &str = "tests/comparisons/scania_truck_all_parts";
const ARTIFACT: &str = "test_geometry/scania_coarse.geo/geometry.h5";

fn artifact_present() -> bool {
    if Path::new(ARTIFACT).is_file() {
        return true;
    }
    // Not `testsupport::note_skip`: SRTC_REQUIRE_DATA guarantees the physics
    // library, and this is a gitignored 294 MB CAD import that hosted CI never
    // has. Panicking here kept the physics job red on every hosted run.
    eprintln!("skip: Scania import ({ARTIFACT}) unavailable");
    false
}

/// `detectors_all_parts.csv` rows as header -> value maps.
fn read_csv(path: &Path) -> Vec<HashMap<String, String>> {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut lines = text.lines();
    let head: Vec<String> = lines
        .next()
        .unwrap()
        .split(',')
        .map(str::to_string)
        .collect();
    lines
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            // Part paths contain no commas in this assembly; guard anyway.
            let cols: Vec<&str> = l.split(',').collect();
            assert_eq!(cols.len(), head.len(), "unexpected comma in row: {l}");
            head.iter()
                .cloned()
                .zip(cols.iter().map(|c| c.to_string()))
                .collect()
        })
        .collect()
}

/// Every sited detector must sit, by the ENGINE's own containment (the same
/// `which_region` the tracker and the raytrace use), inside the cell of the
/// instance it was sited for. The siting script only estimates containment by
/// ray parity on the tessellation; an overlapping neighbour or a
/// non-watertight part can make it wrong, and a detector scored in the wrong
/// cell would compare the two solvers at the wrong place.
///
/// Checks the committed `resolved_regions.csv` (which `run_study.py` selects
/// from) against the engine; `SCANIA_WRITE_RESOLVED=1` rewrites it instead.
/// Writing unconditionally would race the subset gate, which reads it.
#[test]
fn every_detector_resolves_to_its_own_part() {
    if !artifact_present() {
        return;
    }
    let deck = Path::new(STUDY).join("truck_al_voided.mcnp");
    let geometry =
        geometry::parse_geometry_file(&deck).unwrap_or_else(|e| panic!("{}: {e}", deck.display()));
    let rows = read_csv(&Path::new(STUDY).join("detectors_all_parts.csv"));
    let out_path = Path::new(STUDY).join("resolved_regions.csv");
    let mut out = String::from("detector,cell,resolved_cell,ok\n");

    let mut wrong = Vec::new();
    for r in &rows {
        let p = DVec3::new(
            r["x_cm"].parse().unwrap(),
            r["y_cm"].parse().unwrap(),
            r["z_cm"].parse().unwrap(),
        );
        let cell: usize = r["cell"].parse().unwrap();
        // emit-deck numbers cells 1..=N in instance order, so region index
        // cell-1 is the instance's own cell.
        let resolved = geometry.which_region(p).map(|i| i + 1);
        let ok = resolved == Some(cell);
        out.push_str(&format!(
            "{},{cell},{},{}\n",
            r["detector"],
            resolved.map_or("none".to_string(), |c| c.to_string()),
            u8::from(ok)
        ));
        if !ok {
            wrong.push(format!("{} (cell {cell} -> {resolved:?})", r["detector"]));
        }
    }
    eprintln!(
        "{} of {} detectors resolve to their own part",
        rows.len() - wrong.len(),
        rows.len()
    );
    if std::env::var("SCANIA_WRITE_RESOLVED").as_deref() == Ok("1") {
        std::fs::write(&out_path, &out).unwrap();
        eprintln!("wrote {}", out_path.display());
    } else {
        let committed = std::fs::read_to_string(&out_path).unwrap_or_default();
        assert_eq!(
            committed,
            out,
            "{} no longer matches the engine's containment; rerun with \
             SCANIA_WRITE_RESOLVED=1 and rerun the study",
            out_path.display()
        );
    }
    // Recorded, not asserted to zero, and the study excludes the misses.
    // Measured 2026-11-25: 507 of 557 (0.910). Most misses are CAD overlaps —
    // fittings modelled inside a solid neighbour (17 inside cell 448 alone),
    // where the engine resolves to the lower cell id — plus points swallowed
    // by the voided cab shell (cell 2) or the chassis (cell 1), and two the
    // tessellation parity placed outside every part.
    let frac_ok = 1.0 - wrong.len() as f64 / rows.len() as f64;
    let (lo, _) = srtc_rs::testsupport::record_ratio(
        "fraction of sited detectors inside their own part",
        frac_ok,
        0.88,
        1.0,
    );
    assert!(
        frac_ok >= lo,
        "only {frac_ok:.3} resolve to their own part: {wrong:?}"
    );
}

/// Both legs on a fixed stratified subset (`gate_subset.csv`: one detector per
/// band of raytrace dose, from the published study), at reduced adjoint
/// statistics (seed 1), each raytrace/adjoint ratio held to a band set from
/// this same configuration's measured scatter: mean ± max(4 sd, 5 %) over seeds
/// 1–4 (`make_gate_subset.py --seed-runs`; the CSV records `gate_mean`,
/// `gate_sd`, `n_seeds`). Runs `run_study.py` with this build's `srtc`.
#[test]
fn raytrace_and_adjoint_agree_on_a_stratified_subset() {
    if !artifact_present() {
        return;
    }
    let subset_path = Path::new(STUDY).join("gate_subset.csv");
    if !subset_path.is_file() {
        srtc_rs::testsupport::note_skip("gate_subset.csv absent: run the full study first");
        return;
    }
    let subset = read_csv(&subset_path);
    let ids: Vec<&str> = subset.iter().map(|r| r["detector"].as_str()).collect();
    let out = std::env::temp_dir().join(format!("scania_gate_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&out);
    let status = std::process::Command::new("python3")
        .arg(Path::new(STUDY).join("run_study.py"))
        .args(["--srtc", env!("CARGO_BIN_EXE_srtc")])
        .arg("--out-dir")
        .arg(&out)
        .args(["--only", &ids.join(",")])
        .args(["--histories", "1000", "--curve-histories", "5000"])
        .status()
        .expect("running python3");
    assert!(status.success(), "run_study.py failed");
    let results = read_csv(&out.join("dose_compare.csv"));
    let mut failures = Vec::new();
    for want in &subset {
        let id = &want["detector"];
        let got = results
            .iter()
            .find(|r| &r["detector"] == id)
            .unwrap_or_else(|| panic!("{id} missing from dose_compare.csv"));
        let ratio: f64 = got["raytrace_over_adjoint"].parse().unwrap();
        let (lo, hi): (f64, f64) = (want["lo"].parse().unwrap(), want["hi"].parse().unwrap());
        let (lo, hi) = srtc_rs::testsupport::record_ratio(
            &format!(
                "Scania {id} (min {} g/cm2) raytrace/adjoint",
                want["min_depth_g_cm2"]
            ),
            ratio,
            lo,
            hi,
        );
        if !(lo..=hi).contains(&ratio) {
            failures.push(format!("{id}: {ratio:.3} outside [{lo}, {hi}]"));
        }
    }
    let _ = std::fs::remove_dir_all(&out);
    assert!(
        failures.is_empty(),
        "raytrace/adjoint off band: {failures:?}"
    );
}
