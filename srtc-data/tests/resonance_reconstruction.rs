//! MF2 resolved-resonance reconstruction, checked against literature.
//!
//! Inside the resolved resonance region an ENDF evaluation carries its cross
//! section as resonance *parameters* in MF2; MF3 holds only a background, which
//! is small and for some nuclides negative. Reading MF3 alone gave ~zero cross
//! section across the whole RRR — aluminium read 1.4e-4 barn where the truth is
//! order 1 barn, from 1 keV to 90 keV.
//!
//! The sharpest available check is the 2200 m/s (0.0253 eV) capture cross
//! section, which is measured to sub-percent for these nuclides and published
//! in every nuclear data compilation. It is also a check the *sum* must pass:
//! reconstruction alone does not reproduce it, and MF3 alone does not either.
//!
//! | Nuclide | reconstructed | MF3 background | sum | literature |
//! |---|---|---|---|---|
//! | Al-27 | 0.12205 | +0.10895 | 0.23100 | 0.231 barn |
//! | Fe-56 | 2.9746 | -0.37890 | 2.5957 | 2.59 barn |
//!
//! Fe-56's negative background is the point: it is a *correction* to the
//! resonance sum, not a fallback, and treating it as either one alone gives the
//! wrong answer in a different direction.

use std::path::Path;

use srtc_data::endf6::{read_dat_from_zip, XsTable};
use srtc_data::endf_mf2::{augment_with_resonances, parse_mf2};

fn repo() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap()
}

fn nuclide_path(file: &str) -> std::path::PathBuf {
    repo().join("data/reference/endf/jendl-5/n").join(file)
}

fn endf_available(file: &str) -> bool {
    nuclide_path(file).is_file()
}

/// MF3 (total, elastic, capture) tables for one evaluation, each carrying its
/// ENDF interpolation law.
fn mf3_tables(file: &str) -> (XsTable, XsTable, XsTable) {
    let text = read_dat_from_zip(&nuclide_path(file)).expect("reading evaluation");
    let sections = srtc_data::endf6::parse_mf3_sections(&text);
    let get = |mt: u32| {
        sections
            .iter()
            .find(|s| s.mt == mt)
            .map(|s| s.table())
            .unwrap_or_default()
    };
    (get(1), get(2), get(102))
}

/// Thermal capture, reconstructed + background, vs the literature 2200 m/s value.
fn assert_thermal_capture(file: &str, label: &str, literature_barn: f64, tol: f64) {
    if !endf_available(file) {
        eprintln!("{label}: evaluation not on disk; skipping");
        return;
    }
    let text = read_dat_from_zip(&nuclide_path(file)).expect("reading evaluation");
    let ranges = parse_mf2(&text);
    assert!(
        ranges.iter().any(|r| r.is_supported()),
        "{label}: no reconstructable resonance range found — the parser or the \
         formalism support regressed"
    );

    let (t, e, c) = mf3_tables(file);
    let (_, _, capture) =
        augment_with_resonances(&ranges, &t, &e, &c).expect("augmenting with resonances");

    let sigma = capture.at(0.0253);
    let ratio = sigma / literature_barn;
    eprintln!(
        "{label:8} thermal capture: {sigma:.5} barn vs literature {literature_barn:.4} \
         (ratio {ratio:.4})"
    );
    assert!(
        (ratio - 1.0).abs() < tol,
        "{label}: 2200 m/s capture {sigma:.5} barn deviates from the literature \
         {literature_barn:.4} barn by {:.1}% (tolerance {:.0}%). This is the check that the \
         MF2 reconstruction AND the MF3 background are both right — neither alone reproduces it.",
        (ratio - 1.0).abs() * 100.0,
        tol * 100.0
    );
}

/// Aluminium: the nuclide whose resonance region was entirely missing.
#[test]
fn al_27_thermal_capture_matches_literature() {
    assert_thermal_capture("n_013-Al-27_1325.zip", "Al-27", 0.231, 0.05);
}

/// Iron: exercises the Reich-Moore path and a *negative* MF3 background.
#[test]
fn fe_56_thermal_capture_matches_literature() {
    assert_thermal_capture("n_026-Fe-56_2631.zip", "Fe-56", 2.59, 0.05);
}

/// The background is a correction, not a fallback. Using MF3 alone — the old
/// behaviour — must be visibly wrong, otherwise the test above proves nothing.
#[test]
fn mf3_alone_does_not_reproduce_thermal_capture() {
    if !endf_available("n_013-Al-27_1325.zip") {
        eprintln!("evaluation not on disk; skipping");
        return;
    }
    let (_, _, c) = mf3_tables("n_013-Al-27_1325.zip");
    let mf3_only = c.at(0.0253);
    eprintln!("Al-27 MF3-only thermal capture: {mf3_only:.5} barn vs literature 0.231");
    assert!(
        mf3_only < 0.5 * 0.231,
        "MF3 alone gives {mf3_only:.5} barn, which is close to the literature 0.231 — then the \
         resonance reconstruction would not be what fixes it, and this test suite is not \
         measuring what it claims"
    );
}

/// Al-27's resolved region must actually carry cross section now. Before the
/// reconstruction it read ~1.4e-4 barn from 1 keV to 90 keV.
#[test]
fn al_27_resolved_region_is_no_longer_empty() {
    if !endf_available("n_013-Al-27_1325.zip") {
        eprintln!("evaluation not on disk; skipping");
        return;
    }
    let text = read_dat_from_zip(&nuclide_path("n_013-Al-27_1325.zip")).expect("read");
    let ranges = parse_mf2(&text);
    let (t, e, c) = mf3_tables("n_013-Al-27_1325.zip");
    let (total, _, _) = augment_with_resonances(&ranges, &t, &e, &c).expect("augment");

    // Away from resonances Al-27's total is dominated by potential scattering,
    // order 1 barn. Sample points chosen between the known 5.9 and 35 keV
    // resonances so the assertion is about the floor, not a peak.
    for e_ev in [1.0e3, 2.0e3, 1.0e4, 2.0e4] {
        let sigma = total.at(e_ev);
        assert!(
            (0.3..30.0).contains(&sigma),
            "Al-27 total at {e_ev:.0} eV is {sigma:.5} barn; expected order 1 barn. \
             Below 0.3 means the resonance region is empty again."
        );
    }
}

/// Hydrogen has no resonances (LRU = 0) and its MF3 is the real cross section.
/// Reconstruction must decline to touch it — returning zeros here would be the
/// original bug inverted, replacing a good tabulation with nothing.
#[test]
fn hydrogen_has_no_resonances_and_is_left_alone() {
    if !endf_available("n_001-H-1_0125.zip") {
        eprintln!("evaluation not on disk; skipping");
        return;
    }
    let text = read_dat_from_zip(&nuclide_path("n_001-H-1_0125.zip")).expect("read");
    let ranges = parse_mf2(&text);
    assert!(
        !ranges.is_empty(),
        "H-1 should still declare a scattering-radius-only range"
    );
    assert!(
        ranges.iter().all(|r| !r.is_supported()),
        "H-1 has no resonances; is_supported() must be false so MF3 is kept"
    );
    let (t, e, c) = mf3_tables("n_001-H-1_0125.zip");
    assert!(
        augment_with_resonances(&ranges, &t, &e, &c).is_none(),
        "H-1 must fall through to MF3 untouched"
    );
    // Sanity: the MF3 value it falls through to is the well-known ~20 barn.
    let sigma = t.at(0.0253);
    assert!(
        (15.0..25.0).contains(&sigma),
        "H-1 thermal total is {sigma:.3} barn; expected ~20"
    );
}
