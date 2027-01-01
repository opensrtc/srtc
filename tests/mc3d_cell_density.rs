//! The 3D Monte Carlo transports a cell at the density of its cell card (#39).
//!
//! The gate is a scaling law, not a reference: stretch every length of a deck by
//! k and divide every density by k, and each path crosses the same g/cm², so a
//! history deposits the same energy in the same cells.
#![cfg(feature = "geometry_3d")]

use std::process::Command;

/// A 20 mm aluminium ball stretched by `k`, its core scored; every density is
/// multiplied by `density_factor`. Returns the energy deposited in the core
/// [MeV per source particle].
fn deposit(particle: &str, energy_mev: f64, density_factor: f64, k: f64) -> f64 {
    let dir = std::env::temp_dir().join(format!(
        "srtc_cell_density_{particle}_{density_factor}_{k}_{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let rho = 2.6989 * density_factor;
    std::fs::write(
        dir.join("deck.mcnp"),
        format!(
            "1 SO {}\n2 SO {}\n3 SO {}\n\
             10 182 {} -1 imp=1.0\n20 182 {} 1 -2 imp=1.0\n30 0 2 -3 imp=1.0\n40 0 3 imp=0.0\n\
             FC1 TYPE VOLUME region_id=0\n",
            0.5 * k,
            1.0 * k,
            2.0 * k,
            -rho,
            -rho
        ),
    )
    .unwrap();
    let path = |name: &str| dir.join(name).display().to_string();
    std::fs::write(
        dir.join("run.toml"),
        format!(
            r#"mode = "forward"
workflow = "pure_forward"
n_histories = 4000
output_path = "{}"
geometry_path = "{}"
xs_path = "data/processed/jendl-5"
source_path = "data/processed/jendl-5"

[forward_source]
kind = "pencil"
particle = "{particle}"
energy_mev = {energy_mev}
position = [0.0, 0.0, {}]
direction = [0.0, 0.0, 1.0]
"#,
            path("results.h5"),
            path("deck.mcnp"),
            -1.5 * k
        ),
    )
    .unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_srtc"))
        .args(["mc3d", "--seed", "7", "--config", &path("run.toml")])
        .args(["--tally-output", &path("tally.json")])
        .output()
        .expect("run srtc mc3d");
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let tally = std::fs::read_to_string(dir.join("tally.json")).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    let tally: serde_json::Value = serde_json::from_str(&tally).unwrap();
    let detector = &tally["detectors"][0];
    detector["dose"].as_f64().unwrap() * detector["region_mass_g"].as_f64().unwrap()
}

#[test]
fn stretching_a_deck_at_constant_areal_density_keeps_the_deposit() {
    if !std::path::Path::new("data/processed/jendl-5/multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("multigroup library unavailable");
        return;
    }
    for (particle, energy) in [("proton", 60.0), ("electron", 6.0), ("photon", 1.0)] {
        let solid = deposit(particle, energy, 1.0, 1.0);
        let foam = deposit(particle, energy, 0.25, 4.0);
        let ignored = deposit(particle, energy, 1.0, 4.0);
        let ratio = foam / solid;
        println!(
            "{particle}: foam / solid {ratio:.6}, at full density {:.4}",
            ignored / solid
        );
        // Both runs draw the same random numbers, so this is not statistics: the
        // ratio is 1 to 2e-5 at seeds 7 to 10, where the deposit itself scatters
        // by 0.2% (proton), 2% (electron) and 5% (photon).
        assert!((ratio - 1.0).abs() < 1e-3, "{particle}: {ratio}");
        // Without the cell's density the stretched ball is four times as thick.
        assert!((ignored / solid - 1.0).abs() > 0.2, "{particle}");
    }
}
