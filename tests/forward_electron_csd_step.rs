//! Issue #26: the forward electron's CSD step against the track-length tally.
//!
//! The CSD step removes `S(E_before)·ρ·step`, and S climbs as an electron
//! slows, so a long step under-removes energy and carries the electron further
//! than its range. The deposit (the energy actually removed) still closes the
//! energy budget, but the track-length flux of the same step is scored at the
//! post-step energy, and folding it with the stopping power read 7–19% above
//! the deposit on the same run (AE9, PE 3 mm / Al 2 mm / Fe 2 mm). Below the
//! CH-MS range (0.1 MeV) nothing limited the step at all.
//!
//! The forward tracker now caps a multigroup electron step BELOW the CH-MS
//! range at a 5% energy loss (`track.rs::ELECTRON_CSD_E_FRAC`; a capped step is
//! CSD-only). Above it the CH-MS angular cap already keeps steps short, and
//! capping them too cost 6–10% of the 0° flux behind 5 cm of Al under a 50 MeV
//! beam (`reference_phits_angular`). Measured 2026-12-17, AE9, two seeds:
//!
//! | fold ÷ deposit | PE 3 mm | Al 2 mm | Fe 2 mm |
//! |---|---|---|---|
//! | no cap (0.1 mm ball) | 1.19 / 1.11 | 1.08 / 1.11 | 1.11 / 1.11 |
//! | 5% at every energy (0.1 mm ball) | 0.96 / 1.00 | 0.99 / 1.04 | 1.01 / 1.07 |
//! | no cap (0.5 mm ball, the gate) | 1.141 / 1.135 | 1.110 / 1.108 | |
//! | 5% below 0.1 MeV (default, 0.5 mm ball) | 1.002 | 1.006 | |
//!
//! Which was right against Geant4: the DEPOSIT. The forward dose in the solid
//! spheres (`probe_solid_vs_geant4`, 4 seeds × 40 000 per bin) moves by about
//! the seed spread:
//!
//! | SRTC ÷ Geant4 | Al 0.5 | Al 1 | Al 2 | Al 3 | PE 3 | PE 5 | Fe 0.5 | Fe 1 |
//! |---|---|---|---|---|---|---|---|---|
//! | no cap | 0.980 | 0.952 | 0.961 | 0.999 | 1.030 | 1.089 | 0.981 | 0.980 |
//! | 5% below 0.1 MeV (default) | 0.973 | 0.956 | 0.921 | 0.993 | 1.027 | 1.091 | 0.983 | 1.010 |
//! | 5% at every energy | 0.973 | 0.956 | 0.921 | 0.995 | 1.019 | 1.080 | 0.983 | 1.010 |
//! | 2% at every energy | 0.970 | 0.942 | 0.945 | 1.018 | 1.000 | 1.057 | 0.980 | 0.980 |
//!
//! So the cap is about the FLUX — the transported spectra, the charging current
//! folded from them and the forward fold of the reciprocity checks.
//! `SRTC_E_CSD_E_FRAC=<f>` sets the fraction at every energy and for the
//! adjoint too (`=0` turns the cap off).
//!
//! Run: `cargo test --release --features geometry_3d --test forward_electron_csd_step`.
#![cfg(feature = "geometry_3d")]

use std::path::Path;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::io::{HistorySamplingMode, SpectrumPoint};
use srtc_rs::mc3d::spherical_forward_run::{
    solid_si_sphere_forward_material_mm, solid_si_sphere_forward_material_mm_with,
};
use srtc_rs::mc3d::ParticleType;
use srtc_rs::physics::{MaterialKind, PhysicsTables};

const DATA_DIR: &str = "data/processed/jendl-5";
const AE9_EXPORT: &str =
    "test_spectrums/350x350x53_export/350x350x53.AE9.output_mean_fluenceIntv.txt";

/// Band on fold ÷ deposit (mean over seeds), in a 0.5 mm ball. 2026-12-17,
/// 2 seeds × 20 000 per bin: capped 1.004 / 1.006 (PE 3 mm / Al 2 mm, the seeds
/// within 0.001 of each other), uncapped (`SRTC_E_CSD_E_FRAC=0`) 1.138 / 1.109.
/// The default, 1 seed × 10 000 per bin on 4 workers (~50 s): 1.008 / 1.007.
const FOLD_BAND: (f64, f64) = (0.97, 1.03);

fn hist(var: &str, default: usize) -> usize {
    std::env::var(var)
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(default)
}

fn load() -> Option<(MultigroupData, PhysicsTables, Vec<SpectrumPoint>)> {
    let data = Path::new(DATA_DIR);
    if !data.join("multigroup_coupled.h5").is_file() || !Path::new(AE9_EXPORT).is_file() {
        srtc_rs::testsupport::note_skip("multigroup data or AE9 export unavailable");
        return None;
    }
    let fluence = srtc_rs::validation::shield2dose::parse_irene_fluence(Path::new(AE9_EXPORT))
        .expect("AE9 fluence");
    Some((
        MultigroupData::load(data).expect("multigroup"),
        PhysicsTables::load(data).expect("tables"),
        fluence,
    ))
}

/// Electron track-length fold `Σ_g φ_g · S_Si(E_g)` over the deposited
/// electron dose, in a Si ball of radius `ball_cm` with `mm` of `mat` outside
/// it, on one forward run.
#[allow(clippy::too_many_arguments)]
fn fold_over_deposit(
    mat: MaterialKind,
    mm: f64,
    ball_cm: f64,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    fluence: &[SpectrumPoint],
    n: usize,
    seed: u64,
) -> f64 {
    let m = mg.material(mat.id()).expect("shield multigroup");
    let n_e = m.group_bounds_e.len().saturating_sub(1);
    let r = solid_si_sphere_forward_material_mm_with(
        mat,
        mm,
        ball_cm,
        fluence,
        ParticleType::Electron,
        mg,
        tables,
        Path::new(DATA_DIR),
        n,
        seed,
        HistorySamplingMode::FixedPerBin,
        false,
    )
    .expect("forward run");
    let fold: f64 = (0..n_e)
        .map(|g| {
            r.flux_by_group[g]
                * tables
                    .stopping_power(
                        ParticleType::Electron,
                        MaterialKind::Si,
                        r.group_energies_mev[g],
                    )
                    .unwrap_or(0.0)
        })
        .sum();
    // The harness states the dose per unit incident fluence (× π·R_out²,
    // `exterior_source_area_factor`) and the flux per source particle.
    let r_out = mm / 10.0 + ball_cm;
    let area = std::f64::consts::PI * r_out * r_out;
    let deposit = r.dose_mev_per_kg_by_group[..n_e].iter().sum::<f64>() / 1000.0 / area;
    fold / deposit
}

/// The gate: on the same forward run, the electron track-length fold matches
/// the deposited dose.
#[test]
fn forward_electron_fold_matches_deposit() {
    let Some((mg, tables, fluence)) = load() else {
        return;
    };
    // The harness's analytic exit correction is aluminium-only; transport every shell.
    std::env::set_var("SRTC_SPHERE_NO_EXIT_CORR", "1");
    if std::env::var("SRTC_SPHERE_FWD_JOBS").is_err() {
        let n = std::thread::available_parallelism().map_or(1, |n| n.get());
        std::env::set_var("SRTC_SPHERE_FWD_JOBS", n.to_string());
    }
    let n = hist("SRTC_CSD_STEP_HIST", 10_000);
    let seeds = hist("SRTC_CSD_STEP_SEEDS", 1) as u64;
    let ball_cm = std::env::var("SRTC_CSD_STEP_BALL_CM")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(0.05);
    let (lo, hi) = FOLD_BAND;
    let mut failures = Vec::new();
    for (mat, mm) in [(MaterialKind::Polyethylene, 3.0), (MaterialKind::Al, 2.0)] {
        let v: Vec<f64> = (0..seeds)
            .map(|k| fold_over_deposit(mat, mm, ball_cm, &mg, &tables, &fluence, n, 1000 + k))
            .collect();
        let mean = v.iter().sum::<f64>() / v.len() as f64;
        eprintln!("{mat:?} {mm} mm: fold/deposit {mean:.3} (seeds {v:.3?}, band {lo}–{hi})");
        srtc_rs::testsupport::record_ratio(
            &format!("3D forward AE9 e-, {mat:?} {mm} mm: track-length fold / deposit"),
            mean,
            lo,
            hi,
        );
        if !(lo..=hi).contains(&mean) {
            failures.push(format!(
                "{mat:?} {mm} mm: fold/deposit {mean:.3} outside {lo}–{hi}"
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

fn geant4_row(path: &str, mm: f64) -> Option<f64> {
    let text = std::fs::read_to_string(path).ok()?;
    text.lines()
        .filter(|l| l.starts_with("e-,"))
        .map(|l| l.split(',').collect::<Vec<_>>())
        .find(|f| f[1].parse::<f64>().is_ok_and(|r| (r - mm).abs() < 1e-6))
        .and_then(|f| f[2].parse().ok())
}

/// The forward dose in the solid spheres against Geant4 under the current cap:
/// the measurement behind the second table above. Prints only.
#[test]
#[ignore = "probe, ~10 min: prints SRTC/Geant4 for the issue #26 table"]
fn probe_solid_vs_geant4() {
    let Some((mg, tables, fluence)) = load() else {
        return;
    };
    std::env::set_var("SRTC_SPHERE_NO_EXIT_CORR", "1");
    let data = Path::new(DATA_DIR);
    let n = hist("SRTC_PROBE_HIST", 40_000);
    let seeds = hist("SRTC_PROBE_SEEDS", 4) as u64;
    const AL: &str = "geant4/sphere_dose/reference/ae9_electron/dose_depth.csv";
    const PE: &str = "geant4/sphere_dose/reference/pe_cu_curves/ae9_electron_pe.csv";
    const FE: &str = "geant4/sphere_dose/reference/fe_w_curves/ae9_electron_fe.csv";
    let rows = [
        (MaterialKind::Al, 0.5, AL),
        (MaterialKind::Al, 1.0, AL),
        (MaterialKind::Al, 2.0, AL),
        (MaterialKind::Al, 3.0, AL),
        (MaterialKind::Polyethylene, 3.0, PE),
        (MaterialKind::Polyethylene, 5.0, PE),
        (MaterialKind::Iron, 0.5, FE),
        (MaterialKind::Iron, 1.0, FE),
    ];
    for (mat, mm, file) in rows {
        let g4 = geant4_row(file, mm).expect("Geant4 row");
        // Solid convention: the ball (max(0.1 mm, R/10)) sits inside R.
        let det_mm = 0.1f64.max(mm / 10.0);
        let v: Vec<f64> = (0..seeds)
            .map(|k| {
                solid_si_sphere_forward_material_mm(
                    mat,
                    mm - det_mm,
                    det_mm / 10.0,
                    &fluence,
                    ParticleType::Electron,
                    &mg,
                    &tables,
                    data,
                    n,
                    1 + k,
                    HistorySamplingMode::FixedPerBin,
                )
                .expect("forward run")
                .dose_rad_day
                    / g4
            })
            .collect();
        let mean = v.iter().sum::<f64>() / v.len() as f64;
        eprintln!("{mat:?} {mm} mm: SRTC/Geant4 {mean:.3} (seeds {v:.3?})");
    }
}
