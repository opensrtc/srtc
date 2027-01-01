//! E0 FOM harness (docs/EFFICIENCY_CAMPAIGN.md): measures wall time, dose,
//! batch-statistics relative error and FOM = 1/(σ_rel²·T) for the flagship
//! workloads W1–W4, and writes `tests/comparisons/bench_fom/<git-sha>.json`.
//!
//! Not a pass/fail physics test — run explicitly:
//!   SRTC_BENCH=1 cargo test --release --features geometry_3d \
//!       --test bench_fom -- --ignored --nocapture
//!
//! It asserts nothing. A change meant to be mechanical must reproduce the
//! per-workload `dose` lines exactly at fixed seeds; compare them by hand.
#![cfg(feature = "geometry_3d")]

use std::io::Write as _;
use std::path::Path;
use std::time::Instant;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::io::{parse_novice_deck, SpectrumPoint};
use srtc_rs::mc3d::spherical_run::spherical_adjoint_dose_mm;
use srtc_rs::mc3d::ParticleType;
use srtc_rs::physics::PhysicsTables;
use srtc_rs::transport::{RunRequest, TransportEngine};

const DATA: &str = "data/processed/jendl-5";
/// Batches per workload (per-batch seeds 1..=K); σ_rel from batch spread.
const K: u64 = 8;

/// Compact AE9/AP9-like differential spectra (self-contained, committed —
/// benches must not depend on untracked spectrum files).
const AE9_E: &[(f64, f64)] = &[
    (0.04, 4.8e12),
    (0.1, 1.6e12),
    (0.25, 4.0e11),
    (0.5, 1.1e11),
    (1.0, 2.4e10),
    (1.5, 7.5e9),
    (2.0, 2.8e9),
    (3.0, 5.0e8),
    (4.0, 1.1e8),
    (5.0, 2.7e7),
    (6.0, 6.4e6),
    (7.0, 1.5e6),
];
const AP9_P: &[(f64, f64)] = &[
    (0.1, 6.0e9),
    (0.5, 9.0e8),
    (1.0, 3.1e8),
    (5.0, 2.4e7),
    (10.0, 6.5e6),
    (30.0, 8.0e5),
    (60.0, 1.9e5),
    (100.0, 6.0e4),
    (200.0, 1.2e4),
    (400.0, 2.0e3),
];

fn spectrum_points(raw: &[(f64, f64)]) -> Vec<SpectrumPoint> {
    raw.iter()
        .map(|&(energy_mev, value)| SpectrumPoint { energy_mev, value })
        .collect()
}

fn write_spectrum_csv(dir: &Path, name: &str, raw: &[(f64, f64)]) -> std::path::PathBuf {
    let p = dir.join(name);
    let mut f = std::fs::File::create(&p).expect("spectrum csv");
    for (e, v) in raw {
        writeln!(f, "{e},{v}").unwrap();
    }
    p
}

fn forward_engine(particle: &str, spectrum_csv: &Path) -> TransportEngine {
    // Mirror of the `dose-depth-curve` deck (src/main.rs::dose_depth_deck).
    let deck = format!(
        "TITLE BENCH_FOM\n\
         MATERIAL NAME=AL Z=13 A=26.9815385 DENSITY_G_CM3=2.699\n\
         MATERIAL NAME=SI Z=14 A=28.085 DENSITY_G_CM3=2.33\n\
         SPECTRUM PARTICLE={particle} FILE={} UNIT=PER_DAY_CM2_MEV FORM=DIFFERENTIAL INTERP=LOG_LINEAR\n\
         SHIELD MATERIAL=AL\n\
         DETECTOR MATERIAL=SI THICKNESS_CM=0.01 AREA_CM2=1.0\n\
         PHYSICS DATA_DIR={DATA} PROVIDER=SAMPLE STOPPING=TOTAL EFFECTIVE_CHARGE_SCALING=NO\n\
         TRANSPORT EMIN_MEV=0.1 MAX_STEPS=20000 STEP_FRACTION=0.03\n\
         END\n",
        spectrum_csv.display()
    );
    let config = parse_novice_deck(&deck).expect("bench deck parses");
    TransportEngine::new(config).expect("bench engine")
}

struct Fom {
    workload: &'static str,
    mean_dose: f64,
    rel_err: f64,
    wall_s: f64,
    fom: f64,
    batch_doses: Vec<f64>,
}

fn fom_from_batches(workload: &'static str, wall_s: f64, batch_doses: Vec<f64>) -> Fom {
    let n = batch_doses.len() as f64;
    let mean = batch_doses.iter().sum::<f64>() / n;
    let var = batch_doses.iter().map(|d| (d - mean).powi(2)).sum::<f64>() / (n - 1.0);
    let rel_err = (var / n).sqrt() / mean.abs().max(1e-300);
    Fom {
        workload,
        mean_dose: mean,
        rel_err,
        wall_s,
        fom: 1.0 / (rel_err * rel_err * wall_s).max(1e-300),
        batch_doses,
    }
}

#[test]
#[ignore = "benchmark, not a physics test — SRTC_BENCH=1 + --ignored to run"]
fn bench_fom_flagship_workloads() {
    if std::env::var("SRTC_BENCH").ok().as_deref() != Some("1") {
        eprintln!("skip: set SRTC_BENCH=1 to run the FOM benchmark");
        return;
    }
    let data = Path::new(DATA);
    if !data.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("multigroup libraries unavailable");
        return;
    }
    let tmp = tempfile::tempdir().expect("tempdir");
    let ae9 = write_spectrum_csv(tmp.path(), "ae9.csv", AE9_E);
    let ap9 = write_spectrum_csv(tmp.path(), "ap9.csv", AP9_P);
    let mut results: Vec<Fom> = Vec::new();

    // W1 / W2 — 1D forward dose at 5 mm Al (the mid-depth curve point).
    for (label, particle, csv, hist) in [
        ("W1_1d_forward_ae9_electron", "ELECTRON", &ae9, 4000u64),
        ("W2_1d_forward_ap9_proton", "PROTON", &ap9, 4000),
    ] {
        let engine = forward_engine(particle, csv);
        let t0 = Instant::now();
        let mut doses = Vec::new();
        for seed in 1..=K {
            let r = engine
                .run(RunRequest {
                    shield_depth_g_cm2: 0.5 * 2.699, // 5 mm Al
                    history_count: hist,
                    sampling: srtc_rs::io::HistorySamplingMode::FixedPerBin,
                    seed,
                    debug: false,
                })
                .expect("forward run");
            doses.push(r.dose_rad_day);
        }
        results.push(fom_from_batches(label, t0.elapsed().as_secs_f64(), doses));
    }

    // W3 / W4 — 3D adjoint solid sphere (deep electron, mid proton).
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    for (label, particle, raw, mm, hist) in [
        (
            "W3_3d_adjoint_ae9_electron_10mm",
            ParticleType::Electron,
            AE9_E,
            10.0f64,
            300usize,
        ),
        (
            "W4_3d_adjoint_ap9_proton_5mm",
            ParticleType::Proton,
            AP9_P,
            5.0,
            300,
        ),
    ] {
        // Audit knob: scale adjoint histories (e.g. consistency checks at high stats).
        let hist = hist
            * std::env::var("SRTC_BENCH_ADJ_SCALE")
                .ok()
                .and_then(|v| v.parse::<usize>().ok())
                .unwrap_or(1);
        let fluence = spectrum_points(raw);
        let t0 = Instant::now();
        let mut doses = Vec::new();
        for seed in 1..=K {
            let r = spherical_adjoint_dose_mm(
                mm, &fluence, particle, &mg, &tables, data, 0.01, hist, seed,
            )
            .expect("adjoint run");
            doses.push(r.dose_rad_day);
        }
        results.push(fom_from_batches(label, t0.elapsed().as_secs_f64(), doses));
    }

    // Report + JSON artifact.
    eprintln!(
        "\n{:<34} {:>12} {:>9} {:>9} {:>12}",
        "workload", "dose", "rel_err", "wall_s", "FOM"
    );
    for r in &results {
        eprintln!(
            "{:<34} {:>12.5e} {:>9.4} {:>9.2} {:>12.3e}",
            r.workload, r.mean_dose, r.rel_err, r.wall_s, r.fom
        );
    }
    let sha = std::process::Command::new("git")
        .args(["rev-parse", "--short", "HEAD"])
        .output()
        .ok()
        .and_then(|o| String::from_utf8(o.stdout).ok())
        .map(|s| s.trim().to_string())
        .unwrap_or_else(|| "unknown".into());
    let dir = Path::new("tests/comparisons/bench_fom");
    std::fs::create_dir_all(dir).expect("bench dir");
    let mut json = String::from("[\n");
    for (i, r) in results.iter().enumerate() {
        json.push_str(&format!(
            "  {{\"workload\": \"{}\", \"mean_dose\": {:e}, \"rel_err\": {:e}, \"wall_s\": {:.3}, \"fom\": {:e}, \"batch_doses\": {:?}}}{}\n",
            r.workload, r.mean_dose, r.rel_err, r.wall_s, r.fom,
            r.batch_doses,
            if i + 1 == results.len() { "" } else { "," }
        ));
    }
    json.push_str("]\n");
    let out = dir.join(format!("{sha}.json"));
    std::fs::write(&out, json).expect("write bench json");
    eprintln!("\nwrote {}", out.display());
}
