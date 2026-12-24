//! Neutrons in the 3D adjoint are off unless asked for (`[weight]
//! adjoint_neutrons`, `--adjoint-neutrons`) or the source is a neutron spectrum.
//!
//! Driven through the `srtc` binary, because what matters is what a run reports:
//! off, no neutron is born, reached or scored, and the result says "not
//! calculated" rather than zero dose. Every other part of the run keeps its
//! random stream, so on and off differ only by the neutrons.
#![cfg(feature = "geometry_3d")]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const AP9: &str = "test_spectrums/350x350x53_export/350x350x53.AP9.output_mean_fluenceIntv.txt";

/// Silicon ball behind 1 cm + 1 cm of iron: thick enough that protons make
/// neutrons at every depth, with a coupling surface inside the shield.
const DECK: &str = "\
c iron sphere round a silicon ball
1 SO 0.5
2 SO 1.5
3 SO 2.5
4 SO 10
10 88 -2.33 -1 imp=1.0
20 271 -7.874 1 -2 imp=1.0
30 271 -7.874 2 -3 imp=1.0
40 0 3 -4 imp=1.0
50 0 4 imp=0.0
FC1 NAME centre TYPE POINT pos=0,0,0
FC2 NAME surface TYPE SURFACE surf_id=2
FC3 NAME ball TYPE VOLUME region_id=0
";

fn library() -> Option<PathBuf> {
    let lib = Path::new(env!("CARGO_MANIFEST_DIR")).join("data/processed/jendl-5");
    if lib.join("multigroup_coupled.h5").is_file() {
        Some(lib)
    } else {
        eprintln!("skip: no physics library at {}", lib.display());
        None
    }
}

struct Case<'a> {
    name: &'a str,
    workflow: &'a str,
    particle: &'a str,
    /// Extra `[weight]` lines.
    weight: &'a str,
    args: &'a [&'a str],
}

/// Run `srtc mc3d`; returns the process output and the tally, if one was written.
fn run(lib: &Path, case: &Case) -> (Output, Option<serde_json::Value>) {
    let dir = std::env::temp_dir().join(format!("srtc-neutron-switch-{}", std::process::id()));
    let dir = dir.join(case.name);
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("geometry.mcnp"), DECK).unwrap();
    let coupled = case.workflow == "surface_coupled";
    let params = if coupled {
        "[workflow_params]\nsurface_detector_id = 2\nvolume_detector_id = 3\n\
         surface_source_path = \"boundary.h5\"\nforward_per_adjoint = 1\n"
    } else {
        ""
    };
    std::fs::write(
        dir.join("config.toml"),
        format!(
            "mode = \"adjoint\"\nworkflow = \"{wf}\"\nn_histories = {n}\n\
             source_sampling = \"fixed_per_bin\"\noutput_path = \"out.h5\"\n\
             geometry_path = \"geometry.mcnp\"\nxs_path = \"{lib}\"\nsource_path = \"{lib}\"\n\
             {params}[forward_source]\nregion_id = 3\nparticle = \"{p}\"\n\
             fluence_file = \"{ap9}\"\n\
             [weight]\nregion_importances = [1.0, 1.0, 1.0, 1.0, 0.0]\n\
             detector_response_material = \"silicon\"\ndetector_areal_g_cm2 = 0.0233\n\
             weight_diagnostics = false\n{weight}\n",
            wf = case.workflow,
            n = if coupled { 20_000 } else { 200 },
            lib = lib.display(),
            p = case.particle,
            ap9 = Path::new(env!("CARGO_MANIFEST_DIR")).join(AP9).display(),
            weight = case.weight,
        ),
    )
    .unwrap();
    let tally = dir.join("tally.json");
    let _ = std::fs::remove_file(&tally);
    let out = Command::new(env!("CARGO_BIN_EXE_srtc"))
        .current_dir(&dir)
        .args([
            "mc3d",
            "--config",
            "config.toml",
            "--seed",
            "1",
            "--jobs",
            "8",
        ])
        .args(["--tally-output", "tally.json"])
        .args(case.args)
        .output()
        .expect("run srtc mc3d");
    let json = std::fs::read_to_string(&tally)
        .ok()
        .map(|t| serde_json::from_str(&t).unwrap());
    (out, json)
}

fn ok(lib: &Path, case: &Case) -> serde_json::Value {
    let (out, json) = run(lib, case);
    assert!(
        out.status.success(),
        "{}: {}",
        case.name,
        String::from_utf8_lossy(&out.stderr)
    );
    json.expect("a tally")
}

fn floats(v: &serde_json::Value) -> Vec<f64> {
    v.as_array()
        .expect("array")
        .iter()
        .map(|x| x.as_f64().unwrap())
        .collect()
}

/// `(first, end)` of the neutron block in the tally's group layout.
fn neutron_block(v: &serde_json::Value) -> std::ops::Range<usize> {
    let n = |k: &str| v["groups"][k].as_u64().unwrap() as usize;
    let lo = n("n_electron") + n("n_photon") + n("n_hadron");
    lo..lo + n("n_neutron")
}

const FULL: &str = "adjoint_full_species = true\nadjoint_point_detector_id = 1";

fn point<'a>(name: &'a str, particle: &'a str, weight: &'a str, args: &'a [&'a str]) -> Case<'a> {
    Case {
        name,
        workflow: "pure_adjoint",
        particle,
        weight,
        args,
    }
}

#[test]
fn a_proton_adjoint_leaves_neutrons_out_and_says_so() {
    let Some(lib) = library() else { return };
    let v = ok(&lib, &point("off", "proton", FULL, &[]));
    assert_eq!(v["adjoint_neutrons"], false);
    assert!(
        v["dose_by_species"]["neutron"].is_null(),
        "not calculated must not read as 0: {}",
        v["dose_by_species"]
    );
    assert!(v["dose_by_species"]["proton"].as_f64().unwrap() > 0.0);
    let block = neutron_block(&v);
    for key in ["adjoint_spectrum", "response"] {
        assert!(
            floats(&v[key])[block.clone()].iter().all(|x| *x == 0.0),
            "{key} has neutron groups"
        );
    }
}

/// The scoring-volume route: neither the reverse leg nor the forward leg back
/// into the volume carries neutrons.
#[test]
fn a_surface_coupled_run_leaves_neutrons_out_of_both_legs() {
    let Some(lib) = library() else { return };
    let v = ok(
        &lib,
        &Case {
            name: "coupled_off",
            workflow: "surface_coupled",
            particle: "proton",
            weight: "",
            args: &[],
        },
    );
    let ball = v["detectors"]
        .as_array()
        .unwrap()
        .iter()
        .find(|d| d["detector_name"] == "ball")
        .unwrap();
    assert!(ball["dose"].as_f64().unwrap() > 0.0);
    let flux = floats(&ball["flux"]);
    let block = neutron_block(&v);
    assert!(flux.iter().sum::<f64>() > 0.0);
    assert!(
        flux[block].iter().all(|x| *x == 0.0),
        "the scoring volume saw neutrons"
    );
}

#[test]
fn a_neutron_source_with_neutrons_off_is_refused() {
    let Some(lib) = library() else { return };
    let weight = format!("{FULL}\nadjoint_neutrons = false");
    let (out, _) = run(&lib, &point("refused", "neutron", &weight, &[]));
    assert!(!out.status.success());
    let err = String::from_utf8_lossy(&out.stderr);
    // A charged-particle library refuses a neutron source before this check.
    assert!(
        err.contains("adjoint_neutrons") || err.contains("charged-particle library"),
        "{err}"
    );
}

/// Needs a library with neutron data (listed in `ci_run_tests.sh`).
#[test]
fn neutrons_can_be_switched_on() {
    let Some(lib) = library() else { return };
    let flag = ok(
        &lib,
        &point("on_flag", "proton", FULL, &["--adjoint-neutrons"]),
    );
    let weight = format!("{FULL}\nadjoint_neutrons = true");
    let config = ok(&lib, &point("on_config", "proton", &weight, &[]));
    assert_eq!(flag["adjoint_neutrons"], true);
    assert_eq!(flag["adjoint_spectrum"], config["adjoint_spectrum"]);
    assert!(flag["dose_by_species"]["neutron"].as_f64().unwrap() > 0.0);

    let source = ok(&lib, &point("n_source", "neutron", FULL, &[]));
    assert_eq!(source["adjoint_neutrons"], true, "a neutron source");
    assert!(source["dose_by_species"]["neutron"].as_f64().unwrap() > 0.0);

    let coupled = ok(
        &lib,
        &Case {
            name: "coupled_on",
            workflow: "surface_coupled",
            particle: "proton",
            weight: "",
            args: &["--adjoint-neutrons"],
        },
    );
    let ball = coupled["detectors"]
        .as_array()
        .unwrap()
        .iter()
        .find(|d| d["detector_name"] == "ball")
        .unwrap();
    let block = neutron_block(&coupled);
    assert!(floats(&ball["flux"])[block].iter().sum::<f64>() > 0.0);
}
