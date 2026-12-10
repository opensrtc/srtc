//! The 3D Monte Carlo transports every material at the material's own density.
//! A deck whose cell card asks for another density is refused by `srtc mc3d`
//! with the cell named, not run at the wrong density (#39).
#![cfg(feature = "geometry_3d")]

use std::process::Command;

const DEMO_CONFIG: &str = "examples/mc3d_adjoint/mc3d_demo.toml";
const DEMO_DECK: &str = "examples/mc3d_adjoint/mc3d_demo.mcnp";

/// Run `srtc mc3d` on the demo with its deck rewritten by `edit`; return
/// whether it ran and what it printed on stderr.
fn run_demo(name: &str, edit: impl Fn(&str) -> String) -> (bool, String) {
    let dir = std::env::temp_dir().join(format!("srtc_cell_density_{name}_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let deck = dir.join("deck.mcnp");
    std::fs::write(&deck, edit(&std::fs::read_to_string(DEMO_DECK).unwrap())).unwrap();
    let config = dir.join("run.toml");
    let text = std::fs::read_to_string(DEMO_CONFIG)
        .unwrap()
        .replace(DEMO_DECK, &deck.display().to_string())
        .replace("out/mc3d_demo", &dir.display().to_string());
    std::fs::write(&config, text).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_srtc"))
        .args(["mc3d", "--histories", "20", "--config"])
        .arg(&config)
        .output()
        .expect("run srtc mc3d");
    let _ = std::fs::remove_dir_all(&dir);
    (
        out.status.success(),
        String::from_utf8_lossy(&out.stderr).into_owned(),
    )
}

#[test]
fn a_cell_at_another_density_is_refused_and_named() {
    let (ran, stderr) = run_demo("foam", |deck| {
        assert!(deck.contains("20 11 -0.997 1 -2"), "demo deck changed");
        deck.replace("20 11 -0.997 1 -2", "20 11 -0.5 1 -2")
    });
    assert!(!ran, "a 0.5 g/cm³ cell of a 0.997 g/cm³ material ran");
    assert!(
        stderr.contains("cell 20") && stderr.contains("0.500000 g/cm³"),
        "{stderr}"
    );
    assert!(!stderr.contains("cell 10"), "{stderr}");
}
