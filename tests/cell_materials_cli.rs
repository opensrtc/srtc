//! Every command that transports through a deck refuses one with a cell of an
//! unknown material, names the cell, and warns about void cells (issue #128).
//! An unknown material used to be traced as empty space, exit code 0.
#![cfg(feature = "geometry_3d")]

use std::path::Path;
use std::process::{Command, Output};

/// A board, a hollow in it, and a detector behind it.
fn deck(board: &str, hollow: &str) -> String {
    format!(
        "1 {board} -1 2 imp=1\n2 {hollow} -2 imp=1\n3 0 1 -3 imp=1\n4 0 3 imp=0\n\
         1 RPP -5 5 -5 5 0 1\n2 RPP -1 1 -1 1 0.4 0.6\n3 SO 50\n\
         FC1 TYPE POINT 0 0 -1\n"
    )
}

fn run(dir: &Path, command: &str, deck: &str) -> Output {
    std::fs::write(dir.join("geometry.mcnp"), deck).unwrap();
    std::fs::write(dir.join("p.csv"), "1.0,1e6\n10.0,1e5\n100.0,1e4\n").unwrap();
    std::fs::write(
        dir.join("run.toml"),
        "mode = \"adjoint\"\nworkflow = \"pure_adjoint\"\nn_histories = 10\noutput_path = \"out.h5\"\n\
         geometry_path = \"geometry.mcnp\"\nxs_path = \"no-library\"\nsource_path = \"no-library\"\n\
         [weight]\nweight_diagnostics = false\n",
    )
    .unwrap();
    std::fs::write(
        dir.join("ray.deck"),
        "SPECTRUM PARTICLE=PROTON FILE=p.csv\nDETECTOR MATERIAL=SI THICKNESS_CM=0.01 X=0 Y=0 Z=-1\n\
         SHIELD MATERIAL=AL THICKNESS_G_CM2=1.0\nMCNP_GEOMETRY FILE=geometry.mcnp\n\
         PHYSICS DATA_DIR=no-library\nRAYTRACE N_AZIMUTH=4 N_POLAR=4 GEOMETRY=MCNP\n\
         TRANSPORT METHOD=RAYTRACE\n",
    )
    .unwrap();
    let args: &[&str] = match command {
        "raytrace" => &["raytrace", "-i", "ray.deck", "-o", "ray.csv"],
        "mc3d" => &["mc3d", "--config", "run.toml"],
        _ => &[
            "detector-report",
            "--config",
            "run.toml",
            "--source",
            "p:proton:p.csv",
            "--output",
            "report.txt",
        ],
    };
    Command::new(env!("CARGO_BIN_EXE_srtc"))
        .current_dir(dir)
        .env_remove("SRTC_USER_MATERIALS_DIR")
        .args(args)
        .output()
        .expect("run srtc")
}

const COMMANDS: [&str; 3] = ["raytrace", "mc3d", "detector-report"];

#[test]
fn an_unknown_material_stops_every_command_and_names_its_cell() {
    let dir = tempfile::tempdir().unwrap();
    for command in COMMANDS {
        let out = run(dir.path(), command, &deck("411 -2.5", "182 -2.6989"));
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success(), "{command} ran: {stderr}");
        assert!(
            stderr.contains("cell 1: material 411") && !stderr.contains("cell 2:"),
            "{command}: {stderr}"
        );
    }
}

#[test]
fn a_void_cell_is_warned_about_before_the_run() {
    // There is no library, so each command stops after the check: the warning
    // is out before anything slow.
    let dir = tempfile::tempdir().unwrap();
    for command in COMMANDS {
        let out = run(dir.path(), command, &deck("182 -2.6989", "0"));
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success(), "{command}: there is no library");
        assert!(
            stderr.contains("warning: 1 cell(s) are void") && stderr.contains("cell 2."),
            "{command}: {stderr}"
        );
    }
}

#[test]
fn a_card_that_lost_its_density_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    // `-1` is the board's first surface: read as 1 g/cm³ of aluminium.
    for command in COMMANDS {
        let out = run(dir.path(), command, &deck("182", "182 -2.6989"));
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success(), "{command} ran: {stderr}");
        assert!(
            stderr.contains("cell 1") && stderr.contains("density"),
            "{command}: {stderr}"
        );
    }
}
