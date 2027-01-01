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
//! Three things in the forward tracker answer it (`track.rs`):
//!
//! 1. **A step cap below the CH-MS range**: a 5% energy loss
//!    (`ELECTRON_CSD_E_FRAC`; a capped step is CSD-only). Above it the CH-MS
//!    angular cap already keeps steps short, and capping them too cost 6–10% of
//!    the 0° flux behind 5 cm of Al under a 50 MeV beam
//!    (`reference_phits_angular`).
//! 2. **The mid-step stopping power** for the mean loss (`SRTC_E_CSD_MIDPOINT`),
//!    which takes the step's range error from ~2% to ~0.1% at that cap, and
//!    **the tally split**: a step's track length and deposit go to the groups
//!    it slowed through (`csd_step_by_group`), not all to the post-step one.
//! 3. **No CSDA element in a collision's outcome** (`SRTC_E_CSDA_REJECT`, both
//!    modes). Below the CH-MS range the matrix path drew the CSDA neighbour
//!    element at a diluted rate: a whole group jump on top of the continuous
//!    loss. That was the larger error, and what made the result depend on the
//!    cap. 98 keV electrons stopping in a bare Si ball
//!    (`low_energy_track_matches_deposited_energy`), track ÷ CSDA range
//!    against the deposited share of E₀ (0.97; the rest leaves the ball):
//!
//! | track ÷ CSDA at cap | 1% | 5% | 20% | none |
//! |---|---|---|---|---|
//! | before (S at the pre-step energy, CSDA drawn) | 0.849 | 0.896 | — | 1.242 |
//! | mid-step S, CSDA drawn | 0.849 | 0.883 | 0.945 | 1.145 |
//! | mid-step S, CSDA rejected (now) | 0.970 | 0.970 | 0.976 | 1.168 |
//!
//! Measured 2026-12-17/18, AE9, two seeds (first two rows: 0.1 mm ball, cap
//! at every energy):
//!
//! | fold ÷ deposit | PE 3 mm | Al 2 mm | Fe 2 mm |
//! |---|---|---|---|
//! | no cap | 1.19 / 1.11 | 1.08 / 1.11 | 1.11 / 1.11 |
//! | 5% cap alone | 0.96 / 1.00 | 0.99 / 1.04 | 1.01 / 1.07 |
//! | now (0.5 mm ball, the gate) | 1.003 | 1.015 | |
//!
//! Which was right against Geant4: the DEPOSIT. The forward dose in the solid
//! spheres (`probe_solid_vs_geant4`, 4 seeds × 40 000 per bin) moves by about
//! the seed spread:
//!
//! | SRTC ÷ Geant4 | Al 0.5 | Al 1 | Al 2 | Al 3 | PE 3 | PE 5 | Fe 0.5 | Fe 1 |
//! |---|---|---|---|---|---|---|---|---|
//! | no cap | 0.980 | 0.952 | 0.961 | 0.999 | 1.030 | 1.089 | 0.981 | 0.980 |
//! | 5% cap below 0.1 MeV alone | 0.973 | 0.956 | 0.921 | 0.993 | 1.027 | 1.091 | 0.983 | 1.010 |
//! | now | 0.970 | 0.959 | 0.951 | 1.020 | 1.014 | 1.070 | 0.986 | 0.999 |
//!
//! So this is about the FLUX — the transported spectra, the charging current
//! folded from them and the forward fold of the reciprocity checks.
//! `SRTC_E_CSD_E_FRAC=<f>` sets the cap fraction at every energy and for the
//! adjoint too (`=0` turns it off).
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
/// The default, 1 seed × 10 000 per bin: 1.003 / 1.015 with the mid-step
/// stopping power, the tally split and the CSDA element rejected.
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
        let (lo, hi) = srtc_rs::testsupport::record_ratio(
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
    const W: &str = "geant4/sphere_dose/reference/fe_w_curves/ae9_electron_w.csv";
    let rows = [
        (MaterialKind::Al, 0.5, AL),
        (MaterialKind::Al, 1.0, AL),
        (MaterialKind::Al, 2.0, AL),
        (MaterialKind::Al, 3.0, AL),
        (MaterialKind::Polyethylene, 3.0, PE),
        (MaterialKind::Polyethylene, 5.0, PE),
        (MaterialKind::Iron, 0.5, FE),
        (MaterialKind::Iron, 1.0, FE),
        (MaterialKind::Tungsten, 0.5, W),
        (MaterialKind::Tungsten, 1.0, W),
    ];
    // `SRTC_PROBE_MATERIAL=Tungsten` runs that shield's rows only.
    let only = std::env::var("SRTC_PROBE_MATERIAL")
        .ok()
        .map(|n| n.parse::<MaterialKind>().expect("SRTC_PROBE_MATERIAL"));
    for (mat, mm, file) in rows {
        if only.is_some_and(|m| m != mat) {
            continue;
        }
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

/// 98 keV electrons in a bare Si ball: their track length folded with the
/// stopping power equals the energy they deposit there — every MeV lost went
/// through the continuous step, once.
///
/// Until 2026-12-29 this compared the share of the CSDA range with the share
/// of the energy instead, which is the same thing only when every electron
/// stops in the ball. Scattering was coarse below 0.1 MeV and 97% did. It is
/// now condensed history down to 10 keV, a quarter of the energy leaves again
/// (single histories against Geant4: `scripts/single_history_physics.py`), and
/// an electron that leaves has used more of its range than of its energy.
/// `SRTC_PROBE_E0` [MeV] moves the energy.
#[test]
fn low_energy_track_matches_deposited_energy() {
    use srtc_rs::mc3d::spherical_forward_run::solid_si_sphere_forward_mm;
    let data = Path::new(DATA_DIR);
    if !data.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("multigroup data unavailable");
        return;
    }
    std::env::set_var("SRTC_SPHERE_NO_EXIT_CORR", "1");
    let mg = MultigroupData::load(data).expect("multigroup");
    let tables = PhysicsTables::load(data).expect("tables");
    let n_e = mg.material(MaterialKind::Si.id()).expect("Si").n_e();
    let e0: f64 = std::env::var("SRTC_PROBE_E0")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(0.098);
    let (shell_mm, ball_cm) = (0.001, 0.05);
    let fluence = [SpectrumPoint {
        energy_mev: e0,
        value: 1.0,
    }];
    let t0 = std::time::Instant::now();
    let r = solid_si_sphere_forward_mm(
        shell_mm,
        ball_cm,
        &fluence,
        ParticleType::Electron,
        &mg,
        &tables,
        data,
        hist("SRTC_PROBE_HIST", 200_000),
        1,
        true,
        None,
        HistorySamplingMode::FixedPerBin,
    )
    .expect("forward run");
    let volume = 4.0 / 3.0 * std::f64::consts::PI * ball_cm.powi(3);
    let m = mg.material(MaterialKind::Si.id()).expect("Si");
    let folded: f64 = r.flux_by_group[..n_e]
        .iter()
        .zip(m.group_energies())
        .map(|(flux, e_ev)| {
            let s = tables
                .stopping_power(ParticleType::Electron, MaterialKind::Si, e_ev / 1.0e6)
                .unwrap_or(0.0);
            flux * volume * s * 2.33
        })
        .sum();
    // Energy deposited in the ball per source electron: the harness states the
    // dose per unit fluence (× π·R_out²).
    let r_out = shell_mm / 10.0 + ball_cm;
    let deposited = r.dose_mev_per_kg_by_group.iter().sum::<f64>() / 1000.0 * volume * 2.33
        / (std::f64::consts::PI * r_out * r_out);
    eprintln!(
        "RANGE e0 {e0} MeV: track x S {folded:.4e} MeV, deposited {deposited:.4e} MeV = {:.3} of E0 ({:.1}s)",
        deposited / e0,
        t0.elapsed().as_secs_f64()
    );
    let ratio = folded / deposited;
    let (lo, hi) = (0.97, 1.03);
    let (lo, hi) = srtc_rs::testsupport::record_ratio(
        &format!("3D forward e- {e0} MeV in Si: track x stopping power over deposit"),
        ratio,
        lo,
        hi,
    );
    assert!(
        (lo..=hi).contains(&ratio),
        "track x stopping power {folded:.4e} MeV against {deposited:.4e} deposited: ratio {ratio:.3} outside {lo}–{hi}"
    );
}
