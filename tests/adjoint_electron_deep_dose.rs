//! Trapped-electron dose from the production 3D adjoint (`srtc mc3d`, the route
//! the viewer and Python take) against Geant4, behind shields thick enough that
//! photons carry it.
//!
//! The photon groups score photon kerma, which already holds the energy photons
//! hand to electrons. The electron pass also follows electron → photon →
//! electron, and until issue #114 that was added on top: 2.5 / 2.0 × Geant4
//! behind 5 / 10 mm of iron, with single histories carrying most of a run. The
//! sphere harness never had the fault, so no suite saw it. Those electrons are
//! now reported beside the dose (`adjoint_spectrum_photon_made`) and stay in the
//! electron fluence.
//!
//! Tungsten is pinned LOW: electrons a heavy wall knocks into the detector
//! exceed what a kerma in silicon counts, and a point detector has no silicon
//! for them to be followed back from (issue #24 fixed it for a silicon ball).
#![cfg(feature = "geometry_3d")]

use std::path::{Path, PathBuf};
use std::process::Command;

const AE9: &str = "test_spectrums/350x350x53_export/350x350x53.AE9.output_mean_fluenceIntv.txt";
const HISTORIES: usize = 2_000;

struct Row {
    /// Column file under `reference/shell_ae9`.
    file: &'static str,
    material: u16,
    density: f64,
    mm: f64,
    /// Band on dose / Geant4: the mean of five seeds ± about four times their
    /// spread (2026-12-25).
    band: (f64, f64),
}

const ROWS: [Row; 5] = [
    // Source electrons get through: the split must leave this row alone.
    Row {
        file: "al",
        material: 182,
        density: 2.6989,
        mm: 2.0,
        band: (0.98, 1.06),
    },
    Row {
        file: "al",
        material: 182,
        density: 2.6989,
        mm: 8.0,
        band: (0.98, 1.28),
    },
    Row {
        file: "fe",
        material: 271,
        density: 7.874,
        mm: 5.0,
        band: (0.74, 0.95),
    },
    Row {
        file: "fe",
        material: 271,
        density: 7.874,
        mm: 10.0,
        band: (0.81, 1.03),
    },
    // Known low, see the module notes.
    Row {
        file: "w",
        material: 269,
        density: 19.3,
        mm: 5.0,
        band: (0.48, 0.74),
    },
];

fn root() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR"))
}

fn geant4(row: &Row) -> f64 {
    let path = root().join(format!(
        "geant4/sphere_dose/reference/shell_ae9/ae9_electron_{}.csv",
        row.file
    ));
    std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("{}: {e}", path.display()))
        .lines()
        .filter(|l| l.starts_with("e-,"))
        .map(|l| l.split(',').collect::<Vec<_>>())
        .find(|f| f[1].parse::<f64>().unwrap() == row.mm)
        .unwrap_or_else(|| panic!("no {} mm row in {}", row.mm, path.display()))[2]
        .parse()
        .unwrap()
}

/// `srtc mc3d` on a shell of `row.mm` round a cavity of the Geant4 detector's
/// radius, detector at the centre.
fn tally(lib: &Path, row: &Row) -> serde_json::Value {
    let dir: PathBuf = std::env::temp_dir().join(format!(
        "srtc-deep-electrons-{}-{}-{}",
        std::process::id(),
        row.file,
        row.mm
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let cavity = (row.mm / 10.0).max(0.1) / 10.0;
    let outer = cavity + row.mm / 10.0;
    std::fs::write(
        dir.join("geometry.mcnp"),
        format!(
            "c shell round a cavity\n1 SO {cavity}\n2 SO {outer}\n3 SO {}\n\
             10 0 -1 imp=1.0\n20 {} -{} 1 -2 imp=1.0\n25 0 2 -3 imp=1.0\n30 0 3 imp=0.0\n\
             FC1 TYPE POINT 0 0 0\n",
            1.7 * outer,
            row.material,
            row.density
        ),
    )
    .unwrap();
    std::fs::write(
        dir.join("config.toml"),
        format!(
            "mode = \"adjoint\"\nworkflow = \"pure_adjoint\"\nn_histories = {HISTORIES}\n\
             source_sampling = \"fixed_per_bin\"\noutput_path = \"out.h5\"\n\
             geometry_path = \"geometry.mcnp\"\nxs_path = \"{lib}\"\nsource_path = \"{lib}\"\n\
             [forward_source]\nregion_id = 2\nparticle = \"electron\"\nfluence_file = \"{}\"\n\
             transport_geometry = \"spherical_4pi\"\n\
             [weight]\nregion_importances = [1.0, 1.0, 1.0, 0.0]\n\
             detector_response_material = \"silicon\"\ndetector_areal_g_cm2 = 0.0233\n\
             adjoint_full_species = true\nadjoint_point_detector_id = 1\n\
             weight_diagnostics = false\n",
            root().join(AE9).display(),
            lib = lib.display(),
        ),
    )
    .unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_srtc"))
        .current_dir(&dir)
        .args(["mc3d", "--config", "config.toml", "--seed", "1"])
        .args(["--tally-output", "tally.json"])
        .output()
        .expect("run srtc mc3d");
    assert!(
        out.status.success(),
        "{} {} mm: {}",
        row.file,
        row.mm,
        String::from_utf8_lossy(&out.stderr)
    );
    serde_json::from_str(&std::fs::read_to_string(dir.join("tally.json")).unwrap()).unwrap()
}

fn sum(v: &serde_json::Value) -> f64 {
    let v = v.as_array().expect("per-group array");
    v.iter().map(|x| x.as_f64().unwrap()).sum()
}

#[test]
fn deep_electron_dose_counts_photon_made_electrons_once() {
    let lib = root().join("data/processed/jendl-5");
    if !lib.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("adjoint_electron_deep_dose: no jendl-5 library");
        return;
    }
    let mut failures = Vec::new();
    for row in &ROWS {
        let t = tally(&lib, row);
        let dose = t["detectors"][0]["dose"].as_f64().unwrap();
        let by = |s: &str| t["dose_by_species"][s].as_f64().unwrap();
        let photon_made = sum(&t["adjoint_spectrum_photon_made"]);
        let what = format!("AE9 behind {} {} mm", row.file, row.mm);

        // One dose everywhere it is reported.
        for (name, other) in [
            ("species columns", by("electron") + by("photon")),
            ("per-group spectrum", sum(&t["adjoint_spectrum"])),
        ] {
            assert!(
                (other / dose - 1.0).abs() < 1e-9,
                "{what}: {name} {other} vs dose {dose}"
            );
        }
        // Behind iron and tungsten no source electron gets through: every
        // electron at the detector was made by a photon.
        if row.file != "al" {
            assert!(by("electron") < 1e-3 * dose, "{what}: {}", by("electron"));
            assert!(photon_made > 0.1 * dose, "{what}: lost from the fluence");
        }

        let ratio = dose / geant4(row);
        println!("{what}: dose / Geant4 {ratio:.3}, photon-made electrons {photon_made:.2e}");
        srtc_rs::testsupport::record_comparison(
            &format!("{what}: production 3D adjoint / Geant4"),
            dose,
            geant4(row),
            row.band.0,
            row.band.1,
        );
        if !(row.band.0..=row.band.1).contains(&ratio) {
            failures.push(format!("{what}: {ratio:.3} outside {:?}", row.band));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
