//! Mistakes that used to change a dose without a word, run through the `srtc`
//! binary as a user would: a setting that switched the physics (#168), a zero
//! that was never scored (#171), a density taken from another material (#148),
//! unusable numbers (#152). Misspelled settings (#153) are refused by a unit
//! test in `src/mc3d/config.rs`.
#![cfg(feature = "geometry_3d")]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const SPECTRUM: &str = "energy_mev,value\n10,1e6\n50,1e5\n100,3e4\n400,1e3\n";

fn library() -> Option<PathBuf> {
    let lib = Path::new(env!("CARGO_MANIFEST_DIR")).join("data/processed/jendl-5");
    if lib.join("multigroup_coupled.h5").exists() {
        return Some(lib);
    }
    srtc_rs::testsupport::note_skip("silent_wrong_dose: no jendl-5 library");
    None
}

fn srtc(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_srtc"))
        .current_dir(dir)
        .args(args)
        .output()
        .expect("run srtc")
}

/// Run a command that must fail, and return what it said.
fn refused(dir: &Path, args: &[&str]) -> String {
    let out = srtc(dir, args);
    let said = String::from_utf8_lossy(&out.stderr).into_owned();
    assert!(!out.status.success(), "accepted {args:?}: {said}");
    said
}

/// An `mc3d` config; `head` and `weight` are extra lines of those tables.
fn config(lib: &Path, workflow: &str, head: &str, weight: &str) -> String {
    format!(
        "mode = \"adjoint\"\nworkflow = \"{workflow}\"\n{head}\
         output_path = \"o.h5\"\ngeometry_path = \"g.mcnp\"\n\
         xs_path = \"{lib}\"\nsource_path = \"{lib}\"\n\
         [workflow_params]\nsurface_detector_id = 2\nvolume_detector_id = 3\n\
         surface_source_path = \"boundary.h5\"\nforward_per_adjoint = 2\n\
         [forward_source]\nregion_id = 3\nparticle = \"proton\"\nfluence_file = \"p.csv\"\n\
         [[forward_source.extra]]\nparticle = \"electron\"\nfluence_file = \"e.csv\"\n\
         [weight]\nregion_importances = [1.0, 1.0, 1.0, 1.0, 0.0]\n\
         detector_response_material = \"silicon\"\nweight_diagnostics = false\n{weight}",
        lib = lib.display(),
    )
}

/// A silicon ball inside a 3 mm aluminium shell, with a point detector on each side.
fn write_case(dir: &Path) {
    let write = |name: &str, text: &str| std::fs::write(dir.join(name), text).unwrap();
    write(
        "g.mcnp",
        "1 so 0.5\n2 so 1.0\n3 so 1.3\n4 so 4.0\n\
         10 88 -2.33 -1 imp=1.0\n20 0 1 -2 imp=1.0\n30 182 -2.6989 2 -3 imp=1.0\n\
         40 0 3 -4 imp=1.0\n50 0 4 imp=0.0\n\
         FC1 NAME one TYPE POINT pos=0.7,0,0\nFC2 NAME skin TYPE SURFACE surf_id=1\n\
         FC3 NAME chip TYPE VOLUME region_id=0\nFC4 NAME two TYPE POINT pos=-0.7,0,0\n",
    );
    write("p.csv", SPECTRUM);
    write(
        "e.csv",
        "energy_mev,value\n0.5,5e8\n1,2.4e8\n2,5.7e7\n3,1.4e7\n5,7.9e5\n7,4.5e4\n",
    );
}

/// Recording particle paths is a display option. Without it, a proton + electron
/// surface-coupled run used to put the electrons and photons on the proton
/// block, and lost most of its photons.
#[test]
fn recording_tracks_does_not_change_a_surface_coupled_run() {
    let Some(lib) = library() else { return };
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    write_case(dir);
    std::fs::write(
        dir.join("c.toml"),
        config(&lib, "surface_coupled", "n_histories = 6000\n", ""),
    )
    .unwrap();
    let run = |tally: &str, extra: &[&str]| -> serde_json::Value {
        let mut args = vec!["mc3d", "--config", "c.toml", "--seed", "1"];
        args.extend(["--tally-output", tally]);
        args.extend(extra);
        let out = srtc(dir, &args);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        serde_json::from_str(&std::fs::read_to_string(dir.join(tally)).unwrap()).unwrap()
    };
    let plain = run("plain.json", &[]);
    let tracked = run(
        "tracked.json",
        &["--track-output", "tracks.json", "--max-tracks", "1"],
    );

    let detector = |tally: &serde_json::Value, id: u64| -> serde_json::Value {
        let all = tally["detectors"].as_array().unwrap();
        all.iter().find(|d| d["detector_id"] == id).unwrap().clone()
    };
    let (a, b) = (detector(&plain, 3), detector(&tracked, 3));
    assert_eq!(a["flux"], b["flux"], "the flux depends on track recording");
    assert_eq!(a["dose"], b["dose"], "the dose depends on track recording");

    // Photons against electrons in the chip: 1.0-1.4 on the coupled operator,
    // 0.14 on the proton block.
    let flux: Vec<f64> = serde_json::from_value(a["flux"].clone()).unwrap();
    let n = |k: &str| plain["groups"][k].as_u64().unwrap() as usize;
    let (n_e, n_g) = (n("n_electron"), n("n_photon"));
    let electrons: f64 = flux[..n_e].iter().sum();
    let photons: f64 = flux[n_e..n_e + n_g].iter().sum();
    assert!(
        photons > 0.4 * electrons,
        "photons {photons:.3e} against electrons {electrons:.3e}"
    );

    // The run answers for the chip. Neither point detector was scored, so
    // neither may report a dose, and a 0 is one (#171).
    assert!(a["dose"].as_f64().unwrap() > 0.0);
    for id in [1, 4] {
        assert!(
            detector(&plain, id)["dose"].is_null(),
            "point detector {id} reports a dose"
        );
    }
}

#[test]
fn depths_in_mm_use_the_shield_materials_own_density() {
    let Some(lib) = library() else { return };
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    std::fs::write(dir.join("p.csv"), SPECTRUM).unwrap();
    // The last row's depth [mm] and dose.
    let curve = |material: &str, depth: [&str; 2]| -> (f64, f64) {
        let mut args = vec!["--histories-per-bin", "50", "dose-depth-curve"];
        args.extend(["--spectrum-csv", "p.csv", "--particle", "proton"]);
        args.extend(["--material", material, "--data-dir", lib.to_str().unwrap()]);
        args.extend(depth);
        args.extend(["--seed", "1", "--out", "curve.csv"]);
        let out = srtc(dir, &args);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let text = std::fs::read_to_string(dir.join("curve.csv")).unwrap();
        let row = text
            .lines()
            .rfind(|l| l.starts_with(|c: char| c.is_ascii_digit()))
            .unwrap();
        let mut cells = row.split(',').map(|c| c.trim().parse::<f64>().unwrap());
        (cells.next().unwrap(), cells.next().unwrap())
    };
    // 1 mm of each, and the same thickness spelled as an areal density.
    for (material, areal) in [("tungsten", "1.93"), ("aluminum", "0.26989")] {
        let (_, by_mm) = curve(material, ["--depths-mm", "1"]);
        let (mm, by_areal) = curve(material, ["--depths-g-cm2", areal]);
        assert!(
            (mm - 1.0).abs() < 1e-6,
            "{material}: {areal} g/cm² = {mm} mm"
        );
        assert!(
            (by_mm / by_areal - 1.0).abs() < 1e-4,
            "{material}: 1 mm gives {by_mm:e}, {areal} g/cm² gives {by_areal:e}"
        );
    }
}

/// The library is never opened: each refusal comes first.
#[test]
fn unusable_depths_and_spectra_are_refused_by_name() {
    let Some(lib) = library() else { return };
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let curve = |spectrum: &str, depths: &str, histories: &str| -> String {
        std::fs::write(dir.join("p.csv"), spectrum).unwrap();
        let mut args = vec!["--histories-per-bin", histories, "dose-depth-curve"];
        args.extend(["--spectrum-csv", "p.csv", "--particle", "proton"]);
        args.extend(["--data-dir", lib.to_str().unwrap(), "--out", "curve.csv"]);
        args.push(depths);
        refused(dir, &args)
    };
    let said = curve("e,f\n1,1e6\n10,nan\n100,1e3\n", "--depths-mm=1", "50");
    assert!(said.contains("p.csv line 3"), "{said}");
    let said = curve("e,f\n1,1e6\n10,1e5\n100,-1e3\n", "--depths-mm=1", "50");
    assert!(
        said.contains("p.csv line 4") && said.contains("negative"),
        "{said}"
    );
    let said = curve("e,f\n1,1e6\n", "--depths-mm=1", "50");
    assert!(
        said.contains("p.csv") && said.contains("1 usable point"),
        "{said}"
    );
    let said = curve(SPECTRUM, "--depths-mm=-1", "50");
    assert!(said.contains("0 or more"), "{said}");
    let said = curve(SPECTRUM, "--depths-mm=1", "0");
    assert!(said.contains("histories-per-bin"), "{said}");
}

/// The 3D stack reads its fluence files with its own readers.
#[test]
fn mc3d_refuses_a_bad_fluence_file_and_zero_histories() {
    let Some(lib) = library() else { return };
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    write_case(dir);
    let good = config(&lib, "surface_coupled", "n_histories = 100\n", "");
    std::fs::write(dir.join("c.toml"), good).unwrap();
    let said = refused(dir, &["mc3d", "--config", "c.toml", "--mc-histories", "0"]);
    assert!(said.contains("--mc-histories"), "{said}");
    std::fs::write(dir.join("p.csv"), "e,f\n10,1e6\n50,nan\n100,1e4\n").unwrap();
    let said = refused(dir, &["mc3d", "--config", "c.toml"]);
    assert!(said.contains("p.csv line 3"), "{said}");
}
