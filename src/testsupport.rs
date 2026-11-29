//! Test-time policy for missing physics data.
//!
//! Most physics tests need an HDF5 library that is not in the repository, so
//! they check for it and return early when it is absent — which keeps the suite
//! runnable on a fresh clone. In a validation gate that behaviour is a hazard:
//! a test that skips still reports `ok`, so a job whose data step silently did
//! nothing goes green having asserted nothing. A green badge that ran no physics
//! is worse than a red one.
//!
//! `SRTC_REQUIRE_DATA=1` turns every such skip into a panic. CI sets it for the
//! physics tier (`.github/workflows/ci.yml`); a developer running the suite
//! locally leaves it unset and keeps the skips.

/// Whether a missing-data skip should fail instead.
pub fn data_required() -> bool {
    std::env::var("SRTC_REQUIRE_DATA").is_ok_and(|v| v != "0" && !v.is_empty())
}

/// Record that a test is giving up for want of data.
///
/// Prints the reason and returns when skipping is allowed; panics when
/// [`data_required`] is set. Drop it in where an `eprintln!("skip: ...")` stood,
/// leaving the `return`/`continue` that followed it alone:
///
/// ```ignore
/// if !data.join("multigroup_coupled.h5").is_file() {
///     srtc_rs::testsupport::note_skip(&format!("multigroup library ({DATA_DIR}) unavailable"));
///     return;
/// }
/// ```
#[track_caller]
pub fn note_skip(reason: &str) {
    note_skip_when(data_required(), reason);
}

/// [`note_skip`] with the policy passed in rather than read from the environment.
///
/// Exists so the policy itself is testable: mutating `SRTC_REQUIRE_DATA` inside a
/// test would race every other test in the same process.
#[track_caller]
pub fn note_skip_when(required: bool, reason: &str) {
    assert!(
        !required,
        "SRTC_REQUIRE_DATA is set, so this test may not skip: {reason}.\n\
         The gate that sets it guarantees the physics library, so a skip here \
         means the data step failed and the run proves nothing.\n\
         Build a library with: ./scripts/fetch_physics_data.sh"
    );
    eprintln!("skip: {reason}");
}

/// [`note_skip`], for the `if skip_without_data() { return; }` call shape.
///
/// Always returns `true`, so `return skip_without_data(...)` reads as "skip".
#[track_caller]
pub fn skip_without_data(reason: &str) -> bool {
    note_skip(reason);
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_skip_is_allowed_when_data_is_not_required() {
        note_skip_when(false, "no library here");
        // `skip_without_data` reads SRTC_REQUIRE_DATA itself, so it may only be
        // exercised here when the run does not set it (a gate run sets it, and
        // there it must panic — which the next test covers via note_skip_when).
        if !data_required() {
            assert!(skip_without_data("no library here"));
        }
    }

    /// The whole point of the flag: in a gate, a skip must be a failure.
    #[test]
    #[should_panic(expected = "may not skip")]
    fn a_skip_is_a_failure_when_data_is_required() {
        note_skip_when(true, "no library here");
    }

    #[test]
    fn the_reason_reaches_the_panic_message() {
        let err = std::panic::catch_unwind(|| note_skip_when(true, "missing hadronic.h5"))
            .expect_err("must panic");
        let msg = err
            .downcast_ref::<String>()
            .map(String::as_str)
            .unwrap_or_default();
        assert!(msg.contains("missing hadronic.h5"), "message was: {msg}");
    }
}

/// Record one SRTC-against-reference comparison for the validation ledger
/// (`scripts/validation_ledger.py`).
///
/// A no-op unless `SRTC_VALIDATION_RECORD` names a file, which the ledger
/// script sets while it runs a suite; each call then appends one JSON line.
/// Call it beside the band assertion, BEFORE asserting, so a failing ratio is
/// in the record of the run that failed. `case` must identify the comparison
/// on its own (species, material, depth) and must not depend on test order.
///
/// What the ledger stores is the number this run measured, at this suite's
/// default seed and statistics. It is a record of what was checked under one
/// source digest, not a tighter claim than the band.
pub fn record_comparison(case: &str, srtc: f64, reference: f64, lo: f64, hi: f64) {
    write_record(case, Some((srtc, reference)), srtc / reference, lo, hi);
}

/// [`record_comparison`] for a check that only has the ratio in hand.
pub fn record_ratio(case: &str, ratio: f64, lo: f64, hi: f64) {
    write_record(case, None, ratio, lo, hi);
}

fn write_record(case: &str, values: Option<(f64, f64)>, ratio: f64, lo: f64, hi: f64) {
    let Some(path) = std::env::var_os("SRTC_VALIDATION_RECORD") else {
        return;
    };
    // JSON has no NaN/inf; a non-finite number is recorded as null.
    let num = |v: f64| {
        if v.is_finite() {
            format!("{v:e}")
        } else {
            "null".to_string()
        }
    };
    let (srtc, reference) = match values {
        Some((s, r)) => (num(s), num(r)),
        None => ("null".to_string(), "null".to_string()),
    };
    let case = case.replace('\\', "\\\\").replace('"', "\\\"");
    let line = format!(
        "{{\"case\":\"{case}\",\"srtc\":{srtc},\"reference\":{reference},\"ratio\":{},\"lo\":{},\"hi\":{}}}\n",
        num(ratio),
        num(lo),
        num(hi)
    );
    // One `write` of a short line in append mode: tests in a binary run on
    // parallel threads, and this keeps their lines whole.
    use std::io::Write;
    let written = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(&path)
        .and_then(|mut f| f.write_all(line.as_bytes()));
    if let Err(e) = written {
        panic!("SRTC_VALIDATION_RECORD is set but {path:?} cannot be written: {e}");
    }
}
