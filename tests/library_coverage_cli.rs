//! No run starts on a material the physics library has not been built for: each
//! command refuses, names the material and says how to build it, and leaves the
//! library as it was. They used to build it on the way, unasked.
#![cfg(feature = "geometry_3d")]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

/// A library that says it holds aluminium and silicon and nothing else. The
/// refusal comes before any table is read, so the tables can be empty.
fn library(dir: &Path) -> PathBuf {
    let lib = dir.join("jendl-5");
    std::fs::create_dir(&lib).unwrap();
    std::fs::write(lib.join("run_materials.txt"), "88,182").unwrap();
    for name in ["hadronic.h5", "materials.h5", "em_stopping.h5"] {
        std::fs::write(lib.join(name), "").unwrap();
    }
    let file = hdf5::File::create(lib.join("multigroup_coupled.h5")).unwrap();
    let root = file.create_group("materials").unwrap();
    for id in ["88", "182"] {
        root.create_group(id).unwrap();
    }
    lib
}

fn srtc(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_srtc"))
        .current_dir(dir)
        .env_remove("SRTC_BUILD_MISSING")
        .env("SRTC_ALLOW_STALE_DATA", "1")
        .args(args)
        .output()
        .expect("run srtc")
}

fn files(dir: &Path) -> Vec<(PathBuf, u64)> {
    let mut found: Vec<_> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap())
        .map(|e| (e.path(), e.metadata().unwrap().len()))
        .collect();
    found.sort();
    found
}

#[test]
fn every_command_refuses_a_material_that_is_not_built() {
    let dir = tempfile::tempdir().unwrap();
    let dir = dir.path();
    let lib = library(dir);
    let write = |name: &str, text: &str| std::fs::write(dir.join(name), text).unwrap();
    write("p.csv", "1.0,1e6\n10.0,1e5\n100.0,1e4\n");
    // 11 is liquid water.
    write(
        "geometry.mcnp",
        "1 11 -0.997 -1 imp=1\n2 0 1 -2 imp=1\n3 0 2 imp=0\n1 SO 1\n2 SO 5\n\
         FC1 TYPE POINT 0 0 0\n",
    );
    write(
        "run.toml",
        "mode = \"adjoint\"\nworkflow = \"pure_adjoint\"\nn_histories = 10\noutput_path = \"out.h5\"\n\
         geometry_path = \"geometry.mcnp\"\nxs_path = \"jendl-5\"\nsource_path = \"jendl-5\"\n\
         [weight]\nweight_diagnostics = false\n",
    );
    let source = "SPECTRUM PARTICLE=PROTON FILE=p.csv\nDETECTOR MATERIAL=SI THICKNESS_CM=0.01\n\
                  PHYSICS DATA_DIR=jendl-5\n";
    write(
        "ray.deck",
        &format!(
            "{source}SHIELD MATERIAL=AL THICKNESS_G_CM2=1.0\nMCNP_GEOMETRY FILE=geometry.mcnp\n\
             RAYTRACE N_AZIMUTH=4 N_POLAR=4 GEOMETRY=MCNP\nTRANSPORT METHOD=RAYTRACE\n"
        ),
    );
    write(
        "run.deck",
        &format!("{source}SHIELD MATERIAL=WATER_LIQUID\n"),
    );
    let before = files(&lib);
    let commands: [(&str, &[&str]); 5] = [
        ("run", &["run", "run.deck"]),
        ("raytrace", &["raytrace", "-i", "ray.deck", "-o", "r.csv"]),
        ("mc3d", &["mc3d", "--config", "run.toml"]),
        (
            "detector-report",
            &[
                "detector-report",
                "--config",
                "run.toml",
                "--source",
                "p:proton:p.csv",
                "--output",
                "report.txt",
            ],
        ),
        (
            "dose-depth-curve",
            &[
                "dose-depth-curve",
                "--spectrum-csv",
                "p.csv",
                "--particle",
                "proton",
                "--material",
                "water_liquid",
                "--data-dir",
                "jendl-5",
                "--out",
                "curve.csv",
            ],
        ),
    ];
    for (name, args) in commands {
        let out = srtc(dir, args);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success(), "{name} ran: {stderr}");
        assert!(
            stderr.contains("Water, Liquid (id 11")
                && stderr.contains("build-material --materials water_liquid")
                && stderr.contains("--build-missing"),
            "{name}: {stderr}"
        );
    }
    assert_eq!(files(&lib), before, "a refused run changed the library");
}

#[test]
fn coverage_is_reported_as_json() {
    let dir = tempfile::tempdir().unwrap();
    library(dir.path());
    let out = srtc(
        dir.path(),
        &[
            "data",
            "coverage",
            "--data-dir",
            "jendl-5",
            "--materials",
            "aluminum,11",
        ],
    );
    assert!(out.status.success());
    let json: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(json["schema"], "srtc.coverage/1");
    let missing = json["missing"].as_array().unwrap();
    assert_eq!(missing.len(), 1);
    assert_eq!(missing[0]["slug"], "water_liquid");
    assert_eq!(missing[0]["reason"], "not_built");
    assert_eq!(
        missing[0]["layers"],
        serde_json::json!(["pointwise", "multigroup"])
    );
    assert!(json["can_build"].is_boolean());
}
