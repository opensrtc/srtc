//! The build-time physics reads the evaluation's own energy grid, undecimated.
//!
//! `subsample_tab1` thins a point list to [`STORED_TAB1_POINTS`] by taking
//! every `len/N`-th point, which preserves neither peaks nor integrals. It used
//! to run at *parse* time, so the multigroup collapse and the MF2 resonance
//! reconstruction — neither of which stores points — saw a decimated grid.
//!
//! Measured cost of that on the declared-law group values (2026-07-29):
//!
//! | Channel | worst group | aggregate |
//! |---|---|---|
//! | Fe-56 n capture | 380% (1.16-1.34 keV) | 28.1% |
//! | Fe-56 n total | 132% (1.7-2 GeV) | 9.0% |
//! | Al-27 n elastic | 59% (186-214 keV) | 7.0% |
//! | Si-28 n total | 57% (~1.5 MeV) | 6.2% |
//!
//! Always biased HIGH: coarse sampling smears narrow resonances outward. The
//! guard below is Fe-56 capture in the 1.16-1.34 keV group, the most sensitive
//! quantity found — 0.031 barn on the faithful grid against 0.148 barn at
//! cap 400, a 4.8x gap that no plausible re-evaluation closes.

use std::path::Path;

use srtc_data::endf6::{interp_tab1, parse_mf3_sections, read_dat_from_zip, subsample_tab1};
use srtc_data::endf_mf2::{augment_with_resonances, parse_mf2};
use srtc_data::multigroup::groups::GroupStructure;

/// Matches `mixing.rs`.
const GROUP_SUBNODES: usize = 32;

fn nuclide_path(file: &str) -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .unwrap()
        .join("data/reference/endf/jendl-5/n")
        .join(file)
}

const FE56: &str = "n_026-Fe-56_2631.zip";

/// Parsing keeps every point the evaluator tabulated.
///
/// JENDL-5 Fe-56 declares NP = 19 349 (MT1), 19 004 (MT2), 435 (MT102). The old
/// parse-time cap left exactly 400 of each, so MT1 lost 48x its grid.
///
/// MT1 is the one that mattered most, and not only for the total: the MF2
/// reconstruction builds its energy grid from the **total** table's points
/// (`augment_with_resonances` -> `reconstruction_grid`), so starving MT1
/// coarsened the reconstructed elastic and capture curves too. That is how
/// capture moved 380% in a group while its own table was clipped 435 -> 400.
///
/// Pinned per MT at half the evaluated count — a real library revision has
/// room, a cap does not.
#[test]
fn mf3_parse_is_not_decimated() {
    if !nuclide_path(FE56).is_file() {
        eprintln!("skip: {FE56} not on disk");
        return;
    }
    let text = read_dat_from_zip(&nuclide_path(FE56)).expect("reading evaluation");
    let sections = parse_mf3_sections(&text);
    for (mt, floor) in [(1u32, 9_000usize), (2, 9_000), (102, 420)] {
        let np = sections
            .iter()
            .find(|s| s.mt == mt)
            .map(|s| s.points.len())
            .unwrap_or(0);
        assert!(
            np > floor,
            "Fe-56 MF3 MT{mt} parsed with only {np} points (expected > {floor}) — a \
             storage cap has leaked back into parsing; it was 400 before the \
             2026-07-29 fix"
        );
    }
}

/// The storage thinning itself still works — it is the right tool at the wrong
/// place that caused the defect, and the pointwise libraries still need it.
#[test]
fn subsample_still_thins_for_storage() {
    let dense: Vec<(f64, f64)> = (0..10_000)
        .map(|i| (1.0 + i as f64, (i as f64).sin().abs()))
        .collect();
    let thinned = subsample_tab1(&dense, 400);
    assert_eq!(thinned.len(), 400, "storage thinning must still cap");
    assert!(
        thinned.windows(2).all(|w| w[0].0 < w[1].0),
        "must stay sorted"
    );
}

/// Fe-56 capture around 1.2 keV: faithful grid vs the decimated one.
///
/// Group-averaged with 1/E weighting on the production hadron mesh (100 log
/// groups, 1 keV - 2 GeV), which puts 1.16-1.34 keV in group 98.
#[test]
fn fe56_capture_group_matches_faithful_grid() {
    if !nuclide_path(FE56).is_file() {
        eprintln!("skip: {FE56} not on disk");
        return;
    }
    let text = read_dat_from_zip(&nuclide_path(FE56)).expect("reading evaluation");
    let sections = parse_mf3_sections(&text);
    let get = |mt: u32| {
        sections
            .iter()
            .find(|s| s.mt == mt)
            .map(|s| s.table())
            .unwrap_or_default()
    };
    let (total, elastic, capture) = (get(1), get(2), get(102));
    let ranges = parse_mf2(&text);
    let (_, _, capture) = augment_with_resonances(&ranges, &total, &elastic, &capture)
        .expect("Fe-56 has a reconstructable resolved-resonance range");

    let gs = GroupStructure::make_log_structure(1.0e3, 2.0e9, 100);
    let g = 98;
    let (lo, hi) = gs.group_bounds(g);
    assert!(
        (1.1e3..1.2e3).contains(&lo) && (1.3e3..1.4e3).contains(&hi),
        "group {g} moved to {lo:.4e}..{hi:.4e} eV; re-derive the pin below"
    );

    let sigma = gs.group_average(
        g,
        |e| interp_tab1(&capture.points, &capture.interp, e),
        GROUP_SUBNODES,
    );

    // Faithful grid: 0.0309 barn. Banded at +/-25%, wide enough for a JENDL
    // revision or a change in GROUP_SUBNODES, far below the decimated value.
    assert!(
        (0.023..0.039).contains(&sigma),
        "Fe-56 capture in {lo:.3e}-{hi:.3e} eV is {sigma:.4e} barn, outside \
         0.023-0.039 (faithful grid gives 0.0309)"
    );
    // Negative control: decimation to 400 points gives 0.148 barn here.
    assert!(
        sigma < 0.08,
        "Fe-56 capture is {sigma:.4e} barn — at or above the 0.148 barn the \
         400-point cap produced, so points are being dropped before the collapse"
    );
}
