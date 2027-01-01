//! Neutrons in the proton adjoint behind thick polyethylene, against Geant4.
//!
//! Hydrogen's n → p recoil makes the adjoint proton's other-species transfer
//! large, and the branch that sampled it took weight from the proton: with
//! neutrons on, the dose read BELOW the same run without them (0.94 behind
//! 50 g/cm²) and 0.91 of Geant4. Both faults are held here.
//!
//! Reference: `geant4/sphere_dose/reference/shell_ap9/ap9_proton_pe_deep.csv`, R of
//! polyethylene outside a Si ball of radius R/10, AP9 protons. The adjoint scores
//! at a point with the ball's mean chord, as `reference_deep_proton` does.
#![cfg(feature = "geometry_3d")]

use std::path::Path;
use std::process::Command;

const AP9: &str = "test_spectrums/350x350x53_export/350x350x53.AP9.output_mean_fluenceIntv.txt";
const REFERENCE: &str = "geant4/sphere_dose/reference/shell_ap9/ap9_proton_pe_deep.csv";

fn geant4(mm: f64) -> f64 {
    let text = std::fs::read_to_string(REFERENCE).expect(REFERENCE);
    text.lines()
        .map(|l| l.split(',').collect::<Vec<_>>())
        .find(|f| f[0] == "proton" && f[1].parse::<f64>().is_ok_and(|x| x == mm))
        .unwrap_or_else(|| panic!("no {mm} mm row"))[2]
        .parse()
        .unwrap()
}

/// Total dose of `srtc mc3d` at the centre of the shell [rad/day].
fn dose(lib: &Path, mm: f64, neutrons: bool) -> f64 {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let dir = std::env::temp_dir().join(format!(
        "srtc-neutron-pe-{}-{mm}-{neutrons}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let ball = mm / 100.0;
    // Geant4's polyethylene is 0.94 g/cm³; keep its areal thickness.
    let outer = ball + mm / 10.0 * 0.94 / 0.93;
    std::fs::write(
        dir.join("geometry.mcnp"),
        format!(
            "c shell\n1 SO {ball}\n2 SO {outer}\n3 SO {}\n10 0 -1 imp=1.0\n\
             20 235 -0.93 1 -2 imp=1.0\n25 0 2 -3 imp=1.0\n30 0 3 imp=0.0\nFC1 TYPE POINT 0 0 0\n",
            1.2 * outer
        ),
    )
    .unwrap();
    std::fs::write(
        dir.join("config.toml"),
        format!(
            "mode = \"adjoint\"\nworkflow = \"pure_adjoint\"\nn_histories = 1000\n\
             source_sampling = \"fixed_per_bin\"\noutput_path = \"out.h5\"\n\
             geometry_path = \"geometry.mcnp\"\nxs_path = \"{lib}\"\nsource_path = \"{lib}\"\n\
             [forward_source]\nregion_id = 2\nparticle = \"proton\"\nfluence_file = \"{ap9}\"\n\
             transport_geometry = \"spherical_4pi\"\n[weight]\n\
             region_importances = [1.0, 1.0, 1.0, 0.0]\n\
             detector_response_material = \"silicon\"\ndetector_areal_g_cm2 = {areal}\n\
             adjoint_full_species = true\nadjoint_point_detector_id = 1\n\
             weight_diagnostics = false\nadjoint_neutrons = {neutrons}\n",
            lib = lib.display(),
            ap9 = root.join(AP9).display(),
            areal = 4.0 / 3.0 * ball * 2.33,
        ),
    )
    .unwrap();
    let seed = std::env::var("SRTC_NEUTRON_PE_SEED").unwrap_or_else(|_| "1".into());
    let out = Command::new(env!("CARGO_BIN_EXE_srtc"))
        .current_dir(&dir)
        .args(["mc3d", "--config", "config.toml", "--seed", &seed])
        .args(["--tally-output", "tally.json"])
        .output()
        .expect("run srtc mc3d");
    assert!(
        out.status.success(),
        "{mm} mm: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let text = std::fs::read_to_string(dir.join("tally.json")).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    let v: serde_json::Value = serde_json::from_str(&text).unwrap();
    v["detectors"][0]["dose"].as_f64().unwrap()
}

/// Seeds 1–4, 2026-12-25 (seed-to-seed sd; Geant4 1.6% and 2.2%):
/// - on ÷ Geant4: 200 mm 1.007 (0.004), 500 mm 1.132 (0.006; 1.097 without
///   neutrons, so mostly not theirs — open);
/// - on ÷ off: 1.006 and 1.032. They can only add dose; 1% is left for the
///   noise of the two runs.
#[test]
fn neutrons_behind_thick_polyethylene_match_geant4() {
    let lib = Path::new(env!("CARGO_MANIFEST_DIR")).join("data/processed/jendl-5");
    if !lib.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("adjoint_neutron_polyethylene: no jendl-5 library");
        return;
    }
    let mut failures = Vec::new();
    let mut check = |what: String, value: f64, lo: f64, hi: f64| {
        println!("{what}: {value:.3}");
        let (lo, hi) = srtc_rs::testsupport::record_ratio(&what, value, lo, hi);
        if !(lo..=hi).contains(&value) {
            failures.push(format!("{what}: {value:.3} outside [{lo}, {hi}]"));
        }
    };
    for (mm, lo, hi) in [(200.0, 0.93, 1.09), (500.0, 1.02, 1.25)] {
        let (on, off) = (dose(&lib, mm, true), dose(&lib, mm, false));
        check(
            format!("AP9 protons behind PE {mm} mm, adjoint with neutrons / Geant4"),
            on / geant4(mm),
            lo,
            hi,
        );
        check(
            format!("AP9 protons behind PE {mm} mm, adjoint with neutrons / without"),
            on / off,
            0.985,
            1.08,
        );
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
