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
    fn seed_table_rows_are_read_and_bad_ones_refused() {
        let head = "# comment\nlo\thi\tmean\tsd\tseeds\tcase\n";
        let t = parse_seed_table(&format!(
            "{head}0.9\t1.1\t1\t0.02\t8\ta, b\n-\t-\t0\t1\t8\tnoise\n"
        ))
        .unwrap();
        assert_eq!(t["a, b"], Some((0.9, 1.1)));
        assert_eq!(t["noise"], None);
        for bad in [
            "1.1\t0.9\t1\t0\t8\tx",
            "nan\t1\t1\t0\t8\tx",
            "0.9\t1.1\tx",
            "0.9\t-\t1\t0\t8\tx",
            "0.9\t1.1\t1\t0\t8\tx\n0.9\t1.1\t1\t0\t8\tx",
        ] {
            assert!(
                parse_seed_table(&format!("{head}{bad}\n")).is_err(),
                "{bad}"
            );
        }
    }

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
/// Returns the limits to assert: `(lo, hi)` as passed, or the ones measured over
/// several seeds where `tests/validation/seeds/<suite>.tsv` has them (written by
/// `scripts/seed_bands.py`, which states the rule). Assert what this returns, not
/// `lo` and `hi`, which are what the reviewer allowed before any seed was run.
///
/// What the ledger stores is the number this run measured, at this suite's
/// default seed and statistics. It is a record of what was checked under one
/// source digest, not a tighter claim than the band.
#[must_use = "assert the limits this returns"]
pub fn record_comparison(case: &str, srtc: f64, reference: f64, lo: f64, hi: f64) -> (f64, f64) {
    let (lo, hi) = seed_limits(case, lo, hi);
    write_record(case, Some((srtc, reference)), srtc / reference, lo, hi);
    to_assert(lo, hi)
}

/// [`record_comparison`] for a check that only has the ratio in hand.
#[must_use = "assert the limits this returns"]
pub fn record_ratio(case: &str, ratio: f64, lo: f64, hi: f64) -> (f64, f64) {
    let (lo, hi) = seed_limits(case, lo, hi);
    write_record(case, None, ratio, lo, hi);
    to_assert(lo, hi)
}

/// While the limits are being measured (`SRTC_SEED_STUDY=1`) nothing is held to
/// them: a comparison outside its old limits would end the test, and the ones
/// after it would go unmeasured. `seed_bands.py` lists every limit it widens.
fn to_assert(lo: f64, hi: f64) -> (f64, f64) {
    if std::env::var_os("SRTC_SEED_STUDY").is_some() {
        return (f64::NEG_INFINITY, f64::INFINITY);
    }
    (lo, hi)
}

/// The running suite's row for `case` in its seed table, else `(lo, hi)`.
///
/// A suite that has a table must have a row for every comparison: a renamed case
/// would otherwise lose its measured limits without a word. While the limits are
/// being measured (`SRTC_SEED_STUDY=1`) the table is not read.
fn seed_limits(case: &str, lo: f64, hi: f64) -> (f64, f64) {
    use std::collections::HashMap;
    use std::sync::OnceLock;
    type Table = HashMap<String, Option<(f64, f64)>>;
    static TABLE: OnceLock<Option<Table>> = OnceLock::new();
    let table = TABLE.get_or_init(|| {
        if std::env::var_os("SRTC_SEED_STUDY").is_some() {
            return None;
        }
        // Cargo names a test binary `<suite>-<hash>`.
        let exe = std::env::current_exe().ok()?;
        let (suite, _) = exe.file_stem()?.to_str()?.rsplit_once('-')?;
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/validation/seeds")
            .join(format!("{suite}.tsv"));
        let text = std::fs::read_to_string(&path).ok()?;
        Some(parse_seed_table(&text).unwrap_or_else(|e| panic!("{}: {e}", path.display())))
    });
    let Some(table) = table else {
        return (lo, hi);
    };
    match table.get(case) {
        Some(Some(limits)) => *limits,
        Some(None) => (lo, hi),
        None => panic!(
            "no seed statistics for \"{case}\": measure them with scripts/seed_bands.py, \
             naming this suite"
        ),
    }
}

/// Rows are `lo, hi, mean, sd, seeds, case`, tab-separated, after a header line;
/// `-` for both limits keeps the test's own.
fn parse_seed_table(
    text: &str,
) -> Result<std::collections::HashMap<String, Option<(f64, f64)>>, String> {
    let mut table = std::collections::HashMap::new();
    for line in text.lines().filter(|l| !l.starts_with('#')).skip(1) {
        let bad = || format!("bad row: {line}");
        let f: Vec<&str> = line.splitn(6, '\t').collect();
        let [lo, hi, _, _, _, case] = f[..] else {
            return Err(bad());
        };
        let limits = if (lo, hi) == ("-", "-") {
            None
        } else {
            let lo: f64 = lo.parse().map_err(|_| bad())?;
            let hi: f64 = hi.parse().map_err(|_| bad())?;
            if !(lo < hi) {
                return Err(bad());
            }
            Some((lo, hi))
        };
        if table.insert(case.to_string(), limits).is_some() {
            return Err(format!("two rows for: {case}"));
        }
    }
    Ok(table)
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
