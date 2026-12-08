//! `srtc mc3d` refuses a config whose `xs_path` holds no physics library
//! (issue #34). It used to build a small library at that path and transport on
//! it; the run then reported doses from data nobody had asked for.
#![cfg(feature = "geometry_3d")]

use std::path::Path;
use std::process::Command;

const DECK: &str = "examples/mc3d_adjoint/mc3d_demo.mcnp";

#[test]
fn mc3d_refuses_a_missing_library_and_builds_nothing() {
    let repo = Path::new(env!("CARGO_MANIFEST_DIR"));
    let dir = tempfile::tempdir().expect("temp dir");
    let cfg = dir.path().join("run.toml");
    // A relative xs_path, as the stock configs write it, with the run started
    // somewhere that path does not exist.
    std::fs::write(
        &cfg,
        format!(
            "mode = \"forward\"\nworkflow = \"pure_forward\"\nn_histories = 10\n\
             output_path = \"out.h5\"\ngeometry_path = \"{deck}\"\n\
             xs_path = \"data/processed/jendl-5\"\nsource_path = \"data/processed/jendl-5\"\n\
             [forward_source]\nregion_id = 1\nparticle = \"proton\"\nenergy_mev = 100.0\n\
             [weight]\nweight_diagnostics = false\n",
            deck = repo.join(DECK).display(),
        ),
    )
    .unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_srtc"))
        .current_dir(dir.path())
        .args(["mc3d", "--config"])
        .arg(&cfg)
        .output()
        .expect("run srtc mc3d");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success(),
        "srtc mc3d ran without a library: {stderr}"
    );
    assert!(
        stderr.contains("no physics library at") && stderr.contains("multigroup_coupled.h5"),
        "the refusal should name the path and the missing file: {stderr}"
    );
    assert!(
        stderr.contains("relative"),
        "the refusal should say how a relative xs_path is resolved: {stderr}"
    );
    assert!(
        !dir.path().join("data").exists(),
        "a library was built at the missing path"
    );
}
