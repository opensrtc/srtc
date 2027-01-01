//! A run must be reproducible, and must not depend on how it was scheduled.
//!
//! `src/transport/mod.rs` states the design property outright — *"the per-history
//! seeding is a pure function of the history's flat index, so the result does not
//! depend on the schedule"* — and nothing asserted it. That is the one invariant
//! whose violation is almost invisible: a thread-dependent RNG stream still
//! produces plausible dose, converges, and passes every band in the reference
//! suite, while quietly making results unreproducible and the variance estimate
//! a lie.
//!
//! Two claims, which are not the same claim:
//!
//! 1. **Same seed, same job count → bit-identical.** No tolerance: any difference
//!    at all means some state outside the seed reached the transport.
//! 2. **Same seed, different job count → identical physics.** Here the merge order
//!    of the per-chunk float accumulators genuinely changes, so this is held to a
//!    tight relative tolerance rather than to bit equality. A real stream
//!    divergence is many orders of magnitude larger than float-merge noise, so the
//!    tolerance separates the two cleanly.
//!
//! Everything that runs by default is inside ONE `#[test]`: it drives `SRTC_JOBS`,
//! which is process-global. Run the ignored one with `--ignored`, not
//! `--include-ignored`, or the two race.

#![cfg(feature = "geometry_3d")]

use srtc_rs::io::{HistorySamplingMode, TransportGeometry};
use srtc_rs::physics::ParticleKind;
use srtc_rs::transport::{RunRequest, RunResult, TransportEngine};
use srtc_rs::validation::mono_forward_1d_3d_compare::mono_spherical4pi_config;

const DATA_DIR: &str = "data/processed/jendl-5";

/// Above `PARALLEL_HISTORY_THRESHOLD` (256) so `jobs > 1` really takes the
/// parallel path; small enough that four runs stay quick.
const HISTORIES: u64 = 4_000;
const SEED: u64 = 20_261_123;
const AL_1MM_AREAL: f64 = 0.27;

/// Float-merge-order tolerance. Chunked summation reorders additions; a divergent
/// RNG stream changes the answer by percent, not by 1e-12.
const MERGE_ORDER_REL_TOL: f64 = 1e-9;

fn run_with_jobs(jobs: usize) -> RunResult {
    std::env::set_var("SRTC_JOBS", jobs.to_string());
    let data = std::path::Path::new(DATA_DIR);
    let mut config = mono_spherical4pi_config(ParticleKind::Proton, 100.0, data, 0.01);
    config.transport.geometry = TransportGeometry::StraightAhead;
    let engine = TransportEngine::new(config).expect("TransportEngine::new");
    engine
        .run(RunRequest::new(
            AL_1MM_AREAL,
            HISTORIES,
            HistorySamplingMode::Population,
            SEED,
        ))
        .expect("TransportEngine::run")
}

/// Every scalar a caller would quote, so a divergence cannot hide in a tally the
/// comparison forgot to look at.
fn summary(r: &RunResult) -> Vec<(String, f64)> {
    let mut out = vec![
        ("dose_rad_day".to_string(), r.dose_rad_day),
        ("histories".to_string(), r.histories as f64),
    ];
    if let Some(p) = r.proton_peak_mev {
        out.push(("proton_peak_mev".to_string(), p));
    }
    for row in &r.dose_rows {
        out.push((format!("dose[{:?}]", row.particle), row.dose_rad));
    }
    // The transmitted spectrum, which is far more sensitive to the stream than
    // the integrated dose is.
    for (i, row) in r.spectrum_rows.iter().enumerate() {
        out.push((format!("spectrum[{i}]"), row.weighted_counts));
    }
    out
}

fn compare(label: &str, a: &RunResult, b: &RunResult, rel_tol: f64) {
    let (sa, sb) = (summary(a), summary(b));
    assert_eq!(
        sa.len(),
        sb.len(),
        "{label}: different number of tallies ({} vs {})",
        sa.len(),
        sb.len()
    );
    for ((ka, va), (kb, vb)) in sa.iter().zip(sb.iter()) {
        assert_eq!(ka, kb, "{label}: tally order changed");
        assert!(
            va.is_finite() && vb.is_finite(),
            "{label}: {ka} is not finite ({va} vs {vb})"
        );
        if rel_tol == 0.0 {
            assert_eq!(
                va.to_bits(),
                vb.to_bits(),
                "{label}: {ka} is not bit-identical ({va:.17e} vs {vb:.17e}). \
                 Something outside the seed reached the transport."
            );
        } else {
            let scale = va.abs().max(vb.abs()).max(f64::MIN_POSITIVE);
            let rel = (va - vb).abs() / scale;
            assert!(
                rel <= rel_tol,
                "{label}: {ka} differs by {rel:.3e} (> {rel_tol:.0e}): \
                 {va:.17e} vs {vb:.17e}. Float merge order cannot do this; the \
                 per-history RNG stream depends on the schedule."
            );
        }
    }
}

#[test]
fn a_run_is_reproducible_and_schedule_independent() {
    if !std::path::Path::new(DATA_DIR)
        .join("em_stopping.h5")
        .is_file()
    {
        srtc_rs::testsupport::note_skip(&format!("physics libraries ({DATA_DIR}) unavailable"));
        return;
    }
    let restore = std::env::var("SRTC_JOBS").ok();

    // (1) Same seed, same job count, twice.
    let serial_a = run_with_jobs(1);
    let serial_b = run_with_jobs(1);
    compare("1 job, run twice", &serial_a, &serial_b, 0.0);

    let par_a = run_with_jobs(8);
    let par_b = run_with_jobs(8);
    compare("8 jobs, run twice", &par_a, &par_b, 0.0);

    // (2) Different job counts, both on the parallel path. This is the real
    // schedule-independence claim: `run_one_history` seeds from
    // `seed + flat_index * 1_000_003`, so the chunking must not matter at all.
    let par_3 = run_with_jobs(3);
    compare("8 jobs vs 3 jobs", &par_a, &par_3, MERGE_ORDER_REL_TOL);
    let par_7 = run_with_jobs(7);
    compare("8 jobs vs 7 jobs", &par_a, &par_7, MERGE_ORDER_REL_TOL);

    // Guard against the comparison passing vacuously.
    assert!(
        serial_a.dose_rad_day > 0.0,
        "dose is zero: the comparison above asserted nothing"
    );
    assert!(
        summary(&serial_a).len() > 4,
        "only {} tallies compared; expected a spectrum too",
        summary(&serial_a).len()
    );

    match restore {
        Some(v) => std::env::set_var("SRTC_JOBS", v),
        None => std::env::remove_var("SRTC_JOBS"),
    }
}

/// OPEN: the sequential and parallel paths do not sample the same histories.
///
/// `TransportEngine::run` dispatches on `resolve_jobs(..)` and
/// `PARALLEL_HISTORY_THRESHOLD` (256), and the two arms seed differently:
///
/// - `run_sequential` threads ONE `ChaCha8Rng::seed_from_u64(seed)` through every
///   history in order.
/// - `run_parallel` gives each history its own stream,
///   `seed_from_u64(seed + flat_index * 1_000_003)` (`run_one_history`).
///
/// Both are unbiased, so this is not a physics error — but it means the same deck
/// with the same seed and the same history count answers differently depending on
/// the job count, and `default_jobs()` comes from the machine's own parallelism.
/// Reproducing a published SRTC number therefore needs the core count of the
/// machine that produced it, which is not something anyone records.
///
/// Measured 2026-11-23 at 4000 histories, 100 MeV protons, 1 mm Al:
/// `dose_rad_day` 9.58493912e-8 (1 job) vs 9.50846902e-8 (8 jobs) — 0.8%, far
/// above the 1e-9 float-merge tolerance.
///
/// The fix is for `run_sequential` to seed per history like the parallel arm, so
/// there is one sampling. It is not done here because it changes the measured
/// value of every reference band whose run takes the sequential path, and those
/// bands would all need re-measuring. Un-ignore when that lands.
/// See docs/OPEN_SOURCE_RELEASE_PLAN.md.
#[test]
#[ignore = "OPEN: sequential and parallel paths seed differently; un-ignore when they are unified"]
fn the_sequential_and_parallel_paths_sample_the_same_histories() {
    if !std::path::Path::new(DATA_DIR)
        .join("em_stopping.h5")
        .is_file()
    {
        srtc_rs::testsupport::note_skip(&format!("physics libraries ({DATA_DIR}) unavailable"));
        return;
    }
    let restore = std::env::var("SRTC_JOBS").ok();
    let serial = run_with_jobs(1);
    let parallel = run_with_jobs(8);
    match restore {
        Some(v) => std::env::set_var("SRTC_JOBS", v),
        None => std::env::remove_var("SRTC_JOBS"),
    }
    compare("1 job vs 8 jobs", &serial, &parallel, MERGE_ORDER_REL_TOL);
}
