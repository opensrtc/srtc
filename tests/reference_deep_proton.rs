//! Deep AP9 proton dose through the 3D adjoint, against Geant4.
//!
//! Reference (since 2026-11-28): `geant4/sphere_dose/reference/shell_ap9/
//! ap9_proton_deep.csv` — R of aluminium OUTSIDE a Si ball of radius R/10, i.e.
//! a detector behind exactly R as this point adjoint computes, IRENE AP9,
//! 4e7–5e8 events per depth (2.4–3.0% standard error). The committed
//! `ap9_proton` curve stops at 20 mm; this one runs to 300 mm (81 g/cm²), where
//! CAD-scale lines of sight live. Until 2026-11-28 it was the solid-sphere
//! `ap9_proton_deep/dose_depth.csv` (ball embedded inside the R sphere, 2e7
//! events, ±2.7–17%), compared with the adjoint behind 0.9 R.
//!
//! Until 2026-11-25 the adjoint read 1.13 / 1.54 / 1.81 of this at 100 / 200 /
//! 300 mm (median of 8 seeds) and climbed with depth. Two faults, both fixed:
//!
//! - the multigroup proton block modelled a non-elastic reaction as the proton
//!   surviving one group down, which the continuous-CSD split then discarded,
//!   so primaries were never removed (now: removal + evaluated (p,xp)
//!   secondaries, `srtc-data/src/multigroup/matrices.rs`, with the tracker
//!   applying their energy change and the forward taking them as a nuclear
//!   branch); and
//! - adjoint hadron energy JUMPS (nuclear transfers, p<->n conversions) carried
//!   no energy-measure factor, so a 1 MeV adjoint neutron converting to a
//!   300 MeV adjoint proton was over-weighted ~300x (`adj_hadron_jump_measure`).
//!
//! Measured after both (16000 histories per bin): 100 / 200 mm = 1.05 / 1.13,
//! 300 mm = 1.64 (256000, converged) — the last read as a residual in the
//! p->n->p lineage and pinned.
//!
//! (The second "fault" was not one: an older branch overweighted the neutrons,
//! and the factor cancelled it while starving every secondary below 100 MeV. Both
//! are gone since 2026-12-25; see `adjoint_secondary_hadrons`. 1.04 / 1.06 / 1.16.)
//!
//! It was the detector. The reference ball is 10 / 20 / 30 mm of silicon in
//! radius at 100 / 200 / 300 mm, and the adjoint scored a thin 0.43 mm Si
//! slab. Protons that range out inside a ball that size deposit their energy
//! over its mass; in a thin slab they read at their full stopping power, and
//! the deep spectrum is soft enough for that to be worth 10–80%. With a Si
//! response slab of the ball's mean chord (4/3 of its radius — the rule every
//! other shell row uses) the adjoint reads 0.96 / 0.95 / 1.04 at 100 / 200 /
//! 300 mm against the shell rows, where the thin slab read 1.08 / 1.28 / 1.81.
//! The 1D forward shows the same thing independently: 0.97 / 0.96 / 1.09 with
//! the mean-chord slab, 1.18 / 1.31 / 1.45 with the thin one (two seeds,
//! 3000 histories per bin; its "0.89 / 0.77 / 0.77 deep deficit" against the
//! solid rows was the embedded ball's 10% less shield).
#![cfg(feature = "geometry_3d")]

use std::path::Path;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::mc3d::spherical_run::spherical_adjoint_dose_mm;
use srtc_rs::mc3d::ParticleType;
use srtc_rs::physics::PhysicsTables;
use srtc_rs::validation::shield2dose::parse_irene_fluence;

const DATA_DIR: &str = "data/processed/jendl-5";
const REFERENCE: &str = "geant4/sphere_dose/reference/shell_ap9/ap9_proton_deep.csv";
const AP9: &str = "test_spectrums/350x350x53_export/350x350x53.AP9.output_mean_fluenceIntv.txt";
/// Si response slab of the adjoint detector [cm] for a reference row at `mm`:
/// the mean chord (4/3 of the radius) of the reference's Si ball, radius mm/10 —
/// the rule `dose_depth_materials::shell_detector_mm` uses for every other
/// shell row.
fn detector_thickness_cm(mm: f64) -> f64 {
    4.0 / 3.0 * (mm / 10.0) / 10.0
}

fn geant4_at(shield_mm: f64) -> Option<f64> {
    let text = std::fs::read_to_string(REFERENCE).ok()?;
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .filter_map(|l| {
            let c: Vec<&str> = l.split(',').collect();
            (c.len() >= 3 && c[0] == "proton")
                .then(|| Some((c[1].parse::<f64>().ok()?, c[2].parse::<f64>().ok()?)))
                .flatten()
        })
        .find(|(mm, _)| (mm - shield_mm).abs() < 1e-6)
        .map(|(_, d)| d)
}

/// RNG seed of the adjoint run (`SRTC_REF_SEED`, default 1) — the bands below
/// are pinned over seeds 1–4 with it.
fn ref_seed() -> u64 {
    std::env::var("SRTC_REF_SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1)
}

/// Adjoint dose at a point behind exactly `mm` of aluminium — the shell
/// reference's geometry (R of shield outside the Si ball).
fn adjoint(mm: f64, histories: usize) -> Option<f64> {
    let data = Path::new(DATA_DIR);
    if !data.join("multigroup_coupled.h5").is_file() || !Path::new(AP9).is_file() {
        srtc_rs::testsupport::note_skip("multigroup library or AP9 export unavailable");
        return None;
    }
    let mg = MultigroupData::load(data).expect("multigroup library");
    let tables = PhysicsTables::load(data).expect("pointwise tables");
    let fluence = parse_irene_fluence(Path::new(AP9)).expect("AP9 fluence");
    spherical_adjoint_dose_mm(
        mm,
        &fluence,
        ParticleType::Proton,
        &mg,
        &tables,
        data,
        detector_thickness_cm(mm),
        histories,
        ref_seed(),
    )
    .map(|d| Some(d.dose_rad_day))
    .expect("adjoint run")
}

fn check(mm: f64, histories: usize, lo: f64, hi: f64, label: &str) {
    let Some(g4) = geant4_at(mm) else {
        srtc_rs::testsupport::note_skip(&format!("{REFERENCE} has no {mm} mm row"));
        return;
    };
    let Some(srtc) = adjoint(mm, histories) else {
        return;
    };
    let ratio = srtc / g4;
    eprintln!("AP9 adjoint at {mm} mm: SRTC {srtc:.4e} / Geant4 {g4:.4e} = {ratio:.3}");
    let (lo, hi) = srtc_rs::testsupport::record_comparison(
        &format!("3D adjoint AP9 proton dose, Al sphere {mm} mm{label}, vs Geant4"),
        srtc,
        g4,
        lo,
        hi,
    );
    assert!(
        (lo..=hi).contains(&ratio),
        "AP9 adjoint at {mm} mm: SRTC/Geant4 = {ratio:.3}, outside [{lo}, {hi}]"
    );
}

/// Re-banded 2026-11-28 from 6 seeds each (sd is seed-to-seed; Geant4's own
/// SE is 4.0% / 6.5% at 100 / 200 mm and is a fixed offset, not resampled):
///
/// - 100 mm, 16k histories: 1.103 ± 0.041 → mean ± 4σ.
/// - 200 mm: at 16k one seed in four read 1.49, outside the old 1.40 ceiling;
///   at 64k it was 1.262 ± 0.084, at 256k 1.277 ± 0.059 (the tail keeps σ from
///   falling as 1/√N). 256k adds ~5 s. Mean ± 4σ. Note this is well above the
///   1.13 recorded on 2026-11-25.
///
/// Re-pinned the same day against the shell rows with the mean-chord detector
/// (module docs), seeds 1–4 (`SRTC_REF_SEED`): 100 mm 0.956 (sd 0.051), 200 mm
/// 0.950 (sd 0.024).
///
/// Re-centred 2026-12-31: since the two corrections of 2026-12-25 (module docs)
/// seeds 1–4 read 1.028 (sd 0.016) and 1.035 (0.001). Bands ± 4σ
/// with the larger sds above, which Geant4's 2.4–3.0% sits inside.
#[test]
fn deep_proton_adjoint_matches_geant4_at_100_and_200_mm() {
    check(100.0, 16_000, 0.85, 1.22, "");
    check(200.0, 256_000, 0.92, 1.15, "");
}

/// Was KNOWN HIGH: at 300 mm the p->n->p lineage was taken to add ~0.46 of
/// the Geant4 dose that the forward engine does not. Re-pinned 2026-11-28: at
/// 64k histories 6 seeds read 1.96 ± 0.21 (sd); at 256k (+~10 s) 1.791 ± 0.11.
///
/// Against the shell row (5e8 events, ±3.0%) with the mean-chord detector the
/// same 256k histories read 1.042 (sd 0.061) over seeds 1–4 — the excess was
/// the thin detector against a 30 mm-radius ball, not the lineage (module
/// docs). Now a gate like the shallower depths. 2026-12-31, seeds 1–4: 1.111
/// (sd 0.014); band ± 0.18, 3σ of the earlier spread.
#[test]
fn deep_proton_adjoint_matches_geant4_at_300_mm() {
    check(300.0, 256_000, 0.94, 1.30, "");
}
