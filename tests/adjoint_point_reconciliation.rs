//! Reconciliation: the viewer's pure-adjoint point-detector dose (the `srtc mc3d
//! --config` path, driven exactly as the web viewer drives it) must agree with the
//! validated `spherical_run::spherical_adjoint_dose_g_cm2` for the same proton source,
//! shield, and Si detector. The two used to diverge because the viewer built the full
//! coupled cross sections (`MultigroupXs::new`) while the validated path uses the
//! species block (`MultigroupXs::for_species`); the fix makes `run_mc3d` use the block
//! for a single-species pure-adjoint point run, so the numbers now match.
#![cfg(feature = "geometry_3d")]

use std::path::Path;
use std::process::Command;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::io::SpectrumPoint;
use srtc_rs::mc3d::spherical_run::spherical_adjoint_dose_g_cm2;
use srtc_rs::physics::{ParticleKind, PhysicsTables};

// 0.2 g/cm² Al = 0.0741 cm shell; matches an OLTARIS reference depth.
const DEPTH_G_CM2: f64 = 0.2;
const SHIELD_CM: f64 = DEPTH_G_CM2 / 2.6989;
const DET_THICK_CM: f64 = 0.01; // 0.01 cm Si -> 0.0233 g/cm² areal
const HISTORIES: usize = 6000;

fn fixed_proton_fluence() -> Vec<SpectrumPoint> {
    // A smooth decreasing proton differential fluence (per_day_cm2_mev-like).
    [
        (1.0, 1.0e6),
        (3.0, 4.0e5),
        (10.0, 8.0e4),
        (30.0, 1.2e4),
        (100.0, 1.5e3),
        (300.0, 1.8e2),
        (1000.0, 2.0e1),
    ]
    .iter()
    .map(|&(e, v)| SpectrumPoint {
        energy_mev: e,
        value: v,
    })
    .collect()
}

fn write_irene(dir: &Path, fluence: &[SpectrumPoint]) {
    let energies: Vec<String> = fluence
        .iter()
        .map(|p| format!("{:.6}", p.energy_mev))
        .collect();
    let vals: Vec<String> = fluence.iter().map(|p| format!("{:.6e}", p.value)).collect();
    let csv = format!(
        "# Energy levels (MeV): {}\n# datetime,posx,posy,posz,fluence\n57024.0,0.0,0.0,0.0,{}\n",
        energies.join(" "),
        vals.join(",")
    );
    std::fs::write(dir.join("source.csv"), csv).unwrap();
}

/// Drive the exact viewer pure-adjoint config through the `srtc mc3d` CLI and return the
/// point-detector dose from tally.json.
fn viewer_cli_point_dose(dir: &Path, data_dir: &str) -> f64 {
    let r2 = 0.0001 + SHIELD_CM; // shell outer radius
    let deck = format!(
        "1 SO 0.0001\n2 SO {r2:.6}\n3 SO 30.0\n\
         10 0 -1 imp=1.0\n20 182 -2.6989 1 -2 imp=1.0\n25 0 2 -3 imp=1.0\n30 0 3 imp=0.0\n\
         FC1 TYPE POINT 0 0 0\n"
    );
    std::fs::write(dir.join("geometry.mcnp"), deck).unwrap();
    let cfg = format!(
        "mode = \"adjoint\"\nworkflow = \"pure_adjoint\"\nn_histories = {HISTORIES}\n\
         output_path = \"out.h5\"\ngeometry_path = \"{dir}/geometry.mcnp\"\n\
         xs_path = \"{data_dir}\"\nsource_path = \"{data_dir}\"\n\n\
         [forward_source]\nregion_id = 2\nparticle = \"proton\"\n\
         fluence_file = \"{dir}/source.csv\"\ntransport_geometry = \"spherical_4pi\"\n\
         shield_mm = {mm:.6}\ninner_region = 0\nshield_region = 1\n\n\
         [weight]\ndetector_response_material = \"silicon\"\ndetector_areal_g_cm2 = {areal:.6}\n\
         region_importances = [1.0, 1.0, 1.0, 0.0]\nweight_diagnostics = false\n",
        dir = dir.display(),
        mm = SHIELD_CM * 10.0,
        areal = 2.33 * DET_THICK_CM,
    );
    std::fs::write(dir.join("config.toml"), cfg).unwrap();

    let tally = dir.join("tally.json");
    let status = Command::new(env!("CARGO_BIN_EXE_srtc"))
        .args([
            "mc3d",
            "--config",
            dir.join("config.toml").to_str().unwrap(),
            "--tally-output",
            tally.to_str().unwrap(),
        ])
        .status()
        .expect("run srtc mc3d");
    assert!(status.success(), "srtc mc3d failed");

    let json: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&tally).unwrap()).unwrap();
    json["detectors"][0]["dose"].as_f64().unwrap()
}

#[test]
fn viewer_point_adjoint_matches_validated_spherical() {
    let data_dir = Path::new("data/processed/jendl-5");
    if !data_dir.join("multigroup_coupled.h5").exists() && !data_dir.exists() {
        eprintln!("skipping: {} not present", data_dir.display());
        return;
    }
    let mg = MultigroupData::load(data_dir).expect("load mg");
    let tables = PhysicsTables::load(data_dir).expect("load tables");
    let fluence = fixed_proton_fluence();

    // Validated reference path (uses the species block internally).
    let validated = spherical_adjoint_dose_g_cm2(
        DEPTH_G_CM2,
        &fluence,
        ParticleKind::Proton,
        &mg,
        &tables,
        data_dir,
        DET_THICK_CM,
        HISTORIES,
        7,
    )
    .expect("validated dose")
    .dose_rad_day;

    // Viewer path through the CLI.
    let dir = std::env::temp_dir().join(format!("srtc_recon_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    write_irene(&dir, &fluence);
    let viewer = viewer_cli_point_dose(&dir, data_dir.to_str().unwrap());
    let _ = std::fs::remove_dir_all(&dir);

    let ratio = viewer / validated.max(1e-30);
    eprintln!(
        "reconciliation @0.2 g/cm² Al: validated={validated:.5e}  viewer_cli={viewer:.5e}  viewer/validated={ratio:.3}"
    );

    assert!(
        validated > 0.0 && viewer > 0.0,
        "both doses must be positive"
    );
    // After the XS fix both paths use the proton block, so they agree within MC noise.
    // 4 seeds (2026-11-28): 1.007 ± 0.016 (sd of the ratio). ±7% ≈ 4σ.
    let (lo, hi) = srtc_rs::testsupport::record_comparison(
        "proton dose behind 0.2 g/cm2 Al, srtc mc3d point adjoint vs spherical harness",
        viewer,
        validated,
        0.93,
        1.07,
    );
    assert!(
        (lo..hi).contains(&ratio),
        "viewer pure-adjoint should match the validated spherical dose (ratio {ratio:.3}, \
         limits [{lo}, {hi}])"
    );
}
