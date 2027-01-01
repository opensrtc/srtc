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
    /// Outer iron radius [cm]; 2.5 is the deck as written.
    outer: f64,
    /// Extra `[weight]` lines.
    weight: &'a str,
    args: &'a [&'a str],
}

/// Run `srtc mc3d`; returns the process output and the tally, if one was written.
fn run(lib: &Path, case: &Case) -> (Output, Option<serde_json::Value>) {
    run_with(lib, case, "")
}

/// [`run`] with extra `[workflow_params]` lines for a coupled run.
fn run_with(lib: &Path, case: &Case, extra: &str) -> (Output, Option<serde_json::Value>) {
    let dir = std::env::temp_dir().join(format!("srtc-neutron-switch-{}", std::process::id()));
    let dir = dir.join(case.name);
    std::fs::create_dir_all(&dir).unwrap();
    let deck = DECK
        .replace("3 SO 2.5", &format!("3 SO {}", case.outer))
        .replace("4 SO 10", "4 SO 20");
    std::fs::write(dir.join("geometry.mcnp"), deck).unwrap();
    let coupled = case.workflow == "surface_coupled";
    let forward = case.workflow == "pure_forward";
    let params = if coupled {
        "[workflow_params]\nsurface_detector_id = 2\nvolume_detector_id = 3\n\
         surface_source_path = \"boundary.h5\"\nforward_per_adjoint = 1\n"
            .to_string()
            + extra
    } else {
        String::new()
    };
    std::fs::write(
        dir.join("config.toml"),
        format!(
            "mode = \"{mode}\"\nworkflow = \"{wf}\"\nn_histories = {n}\n\
             source_sampling = \"fixed_per_bin\"\noutput_path = \"out.h5\"\n\
             geometry_path = \"geometry.mcnp\"\nxs_path = \"{lib}\"\nsource_path = \"{lib}\"\n\
             {params}[forward_source]\nregion_id = 3\nparticle = \"{p}\"\n\
             fluence_file = \"{ap9}\"\n\
             [weight]\nregion_importances = [1.0, 1.0, 1.0, 1.0, 0.0]\n\
             detector_response_material = \"silicon\"\ndetector_areal_g_cm2 = 0.0233\n\
             weight_diagnostics = false\n{weight}\n",
            wf = case.workflow,
            mode = if forward { "forward" } else { "adjoint" },
            n = match (coupled, forward) {
                (true, _) => 20_000,
                // Off / on is 0.93 here; at 2 000 its spread between seeds was 0.08.
                (_, true) => 12_000,
                _ => 200,
            },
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
    ok_with(lib, case, "")
}

fn ok_with(lib: &Path, case: &Case, extra: &str) -> serde_json::Value {
    let (out, json) = run_with(lib, case, extra);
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
        outer: 2.5,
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
    // 1 cm + 1 cm of iron is 15.7 g/cm²: measured, and too thin to warn about.
    let advice = &v["neutron_advice"]["detectors"][0];
    let p10 = advice["p10_g_cm2"].as_f64().unwrap();
    assert!((p10 - 2.0 * 7.874 - 0.5 * 2.33).abs() < 0.05, "{p10}");
    assert_eq!(advice["level"], "none");
    assert!(v["warnings"].is_null());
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
            outer: 2.5,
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

/// A boundary flux collected with neutrons on and reused with them off gives
/// the dose of a run that never had them. It lost its absolute scale: the dose
/// came out divided by the whole inward current.
#[test]
fn a_reused_boundary_flux_without_its_neutrons_keeps_the_scale() {
    let Some(lib) = library() else { return };
    let case = |weight, args| Case {
        name: "coupled_reuse",
        workflow: "surface_coupled",
        particle: "proton",
        outer: 2.5,
        weight,
        args,
    };
    let dose = |v: serde_json::Value| -> f64 {
        let dets = v["detectors"].as_array().unwrap();
        let ball = dets.iter().find(|d| d["detector_name"] == "ball").unwrap();
        ball["dose"].as_f64().unwrap()
    };
    let on = case("adjoint_neutrons = true", &[]);
    let with = dose(ok_with(&lib, &on, "reuse_surface_source = false\n"));
    let without = dose(ok_with(
        &lib,
        &case("", &[]),
        "reuse_surface_source = true\n",
    ));
    assert!(
        (without / with - 1.0).abs() < 0.3,
        "reused without neutrons {without:e}, with them {with:e}"
    );
}

/// Behind 7.5 cm of iron (59 g/cm²) a run without neutrons says what it left
/// out, in the result; an electron environment makes none, so it says nothing.
#[test]
fn a_thick_shield_without_neutrons_warns() {
    let Some(lib) = library() else { return };
    let mut case = point("thick", "proton", FULL, &[]);
    case.outer = 8.0;
    let v = ok(&lib, &case);
    assert_eq!(
        v["neutron_advice"]["detectors"][0]["level"], "recommended",
        "{}",
        v["neutron_advice"]
    );
    let text = v["warnings"][0].as_str().expect("a warning");
    assert!(
        text.contains("not transported") && text.contains("50 g/cm²"),
        "{text}"
    );

    let mut electrons = point("thick_electron", "electron", FULL, &[]);
    electrons.outer = 8.0;
    let v = ok(&lib, &electrons);
    assert!(v["neutron_advice"].is_null());
    // The proton spectrum stands in for electrons here and runs past their
    // 100 MeV limit, which the run does report.
    let said = v["warnings"].to_string();
    assert!(!said.contains("eutron"), "{said}");
    assert!(said.contains("above 100 MeV"), "{said}");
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
            outer: 2.5,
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

/// The forward pass that goes with an adjoint run without neutrons
/// (`[weight] forward_neutrons = false`) scores none.
#[test]
fn a_forward_pass_can_leave_neutrons_out() {
    let Some(lib) = library() else { return };
    let flux = |name: &str, weight: &str| {
        let mut case = point(name, "proton", weight, &[]);
        case.workflow = "pure_forward";
        let v = ok(&lib, &case);
        let ball = v["detectors"]
            .as_array()
            .unwrap()
            .iter()
            .find(|d| d["detector_name"] == "ball")
            .unwrap()
            .clone();
        let f = floats(&ball["flux"]);
        let block = neutron_block(&v);
        let n: f64 = f[block].iter().sum();
        (n, f.iter().sum::<f64>() - n)
    };
    let (n_on, rest_on) = flux("fwd_on", "");
    let (n_off, rest_off) = flux("fwd_off", "forward_neutrons = false");
    assert!(n_on > 0.0 && n_off == 0.0, "{n_on} {n_off}");
    // The rest of the field is the same to within what neutrons add to it.
    let r = rest_off / rest_on;
    assert!((0.8..1.2).contains(&r), "off / on = {r:.3}");
}
