//! Reference-curve regression: SRTC **3D multigroup adjoint** in Fe and W solid
//! spheres vs the committed Geant4 forward dose-depth references.
//!
//! ## Why this harness exists
//!
//! The Fe/W Geant4 curves have been committed since 2026-07-15
//! (`docs/REFERENCE_CURVES.md` entry 5) but were only ever compared by hand
//! against the **1D continuous-energy** path (`dose-depth-curve --material
//! FE|W`), which reads `hadronic.h5`. The nuclide-selection defects fixed in
//! `docs/XS_LIBRARY_PLAN.md` Phase 1 lived in `multigroup_coupled.h5` — the
//! library behind the 3D MG forward and 3D adjoint stacks — so no automated
//! test could see them, and none could see the isotopic expansion in Phase 2
//! either.
//!
//! Iron and tungsten are where that matters most. Before Phase 1 the multigroup
//! build resolved **Fe-54** (5.85% abundant) and **W-178** (not naturally
//! occurring) as if they were the natural elements; correcting them to Fe-56
//! and W-184 moved the Fe multigroup cross sections by ~9.7% and W by ~1.8%.
//! Aluminium, which the existing `reference_adjoint_dose.rs` covers, barely
//! moves — proton Al already resolved Al-27 and the `e`/`photo` sublibraries
//! are elemental, so the substitution only ever reached its neutron block.
//!
//! ## Reference
//!
//! `geant4/sphere_dose/reference/shell_ap9/ap9_proton_{fe,w}.csv` and
//! `shell_ae9/ae9_electron_{fe,w}.csv` (since 2026-11-28; before that the
//! solid-sphere `fe_w_curves/`) — Geant4 11.4.1 forward `sphere_dose`
//! (FTFP_BERT_EMZ) with R of shield outside a central Si detector ball, IRENE
//! 350×350 km isotropic boundary source. The same IRENE export drives the SRTC
//! side, so the source is common to both.
//!
//! Two properties of the reference constrain what can be asserted:
//!
//! - **`det_mm` varies with depth** (0.1 mm at 0.5–1 mm shield, up to 1 mm at
//!   10 mm) because a thin central detector scores nothing at depth. The SRTC
//!   run uses the reference's own per-row detector thickness; comparing at a
//!   fixed thickness would be comparing different measurements.
//! - **Zero rows are statistical holes**, not physics. Geant4 forward MC scores
//!   no event in the tiny central detector for several deep electron points
//!   even at 3M events, and the file header says to treat them as upper bounds.
//!   Those rows are skipped rather than banded.
//!
//! Histories default CI-sized; override with `SRTC_REF_FEW_HIST` (protons) and
//! `SRTC_REF_FEW_HIST_E` (electrons).
#![cfg(feature = "geometry_3d")]

use std::path::Path;
use std::sync::Arc;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::io::{SpectrumPoint, TransportGeometry};
use srtc_rs::mc3d::spherical_run::spherical_adjoint_dose_ball_cm;
use srtc_rs::mc3d::ParticleType;
use srtc_rs::physics::{MaterialKind, PhysicsTables};
use srtc_rs::validation::shield2dose::{
    parse_irene_fluence, resolve_case_files, slab_fluence_scale, SHIELD2DOSE_CASES,
};

/// Proton references in the shell convention — R of shield outside the
/// detector ball, i.e. a detector behind exactly R as this harness's point
/// detector is (see the proton block below).
const SHELL_DIR: &str = "geant4/sphere_dose/reference/shell_ap9";
/// AE9 electron references in the same shell convention (2026-11-28).
const SHELL_E_DIR: &str = "geant4/sphere_dose/reference/shell_ae9";
const EXPORT_DIR: &str = "test_spectrums/350x350x53_export";
const DATA_DIR: &str = "data/processed/jendl-5";

/// Proton histories. 100 000 since the thin-detector ball response
/// (2026-12-04), which births most adjoint protons in low-energy groups that
/// rarely reach the source, so a few heavy histories set each seed. Per-run
/// spread over eight seeds: Fe 2–10% at 20 000 (a base seed read 0.91 at 2 mm
/// in both Fe and W, against 0.99–1.01 for the others), 1.2–3.4% at 100 000.
/// (At 2 000 with the capped slab response it was 1.3–2.6%, twelve-seed
/// sweep, 2026-11-28.)
fn ref_hist() -> usize {
    std::env::var("SRTC_REF_FEW_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(100_000)
}

/// Electron histories.
///
/// The electron arm is heavy-tailed and needs far more statistics than the
/// protons. Measured seed-to-seed spread of the ratio:
///
/// |           | 200  | 3 000 | 30 000 |
/// |---|---|---|---|
/// | Fe 0.5 mm | 23%  | 18%   | 2.8%   |
/// | Fe 2 mm   | 210% | 24%   | 24%    |
/// | Fe 10 mm  | 276% | 81%   | 57%    |
/// | W 2 mm    | 176% | 120%  | 40%    |
///
/// The 3 000-history column was originally sampled from **three** seeds, which
/// made W 2 mm look stable at 8%; five seeds put it at 120%, and its mean was
/// biased low (0.069 against 0.088 at 30 000) because a heavy-tailed estimator
/// under-samples its own tail. Bands set from that sample were simply wrong —
/// they passed on the seeds they were fitted to and failed on the next one.
/// Hence 30 000 here, and bands below drawn from a four-seed sweep at that
/// count.
fn ref_hist_electron() -> usize {
    std::env::var("SRTC_REF_FEW_HIST_E")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(30_000)
}

/// Seeds averaged per point. Variance falls as 1/sqrt(N).
///
/// Applied to protons as well as electrons: a single-seed proton point moved
/// 1.090 -> 0.868 (Fe 10 mm) purely from changing the seed, which is far outside
/// the 5% spread a four-sample sweep suggested. Protons run at 200 histories, so
/// averaging is nearly free there.
const SEEDS: u64 = 4;

fn ref_seed() -> u64 {
    std::env::var("SRTC_REF_FEW_SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1)
}

/// One row of a committed Geant4 Fe/W curve.
#[derive(Debug, Clone, Copy)]
struct RefRow {
    shield_mm: f64,
    geant4_rad_day: f64,
    det_mm: f64,
    /// Standard error of the Geant4 dose (`sem_rad_day`), NaN when absent.
    sem_rad_day: f64,
}

/// Relative standard error a compared estimate must stay below — SRTC's seed
/// average and the reference row alike (2026-11-29). A reference row above it
/// (the deep electron rows rest on 7–33 hits) is reported, not banded.
const MAX_RSD: f64 = 0.05;

/// Parse `particle,shield_mm,geant4_rad_day,edep_MeV,n_events,det_mm`, dropping
/// `#` comments, the header, and zero-dose statistical holes.
fn load_reference(dir: &str, file: &str) -> Option<Vec<RefRow>> {
    let text = std::fs::read_to_string(Path::new(dir).join(file)).ok()?;
    let mut rows = Vec::new();
    // `sem_rad_day` sits at a different column in the AE9 and AP9 files.
    let sem_col = text
        .lines()
        .find(|l| l.starts_with("particle,"))
        .and_then(|h| h.split(',').position(|c| c.trim() == "sem_rad_day"));
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') || line.starts_with("particle,") {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        if f.len() < 6 {
            continue;
        }
        let shield_mm: f64 = f[1].parse().ok()?;
        let geant4_rad_day: f64 = f[2].parse().ok()?;
        let det_mm: f64 = f[5].parse().ok()?;
        // Statistical hole: Geant4 scored no event. The file header says to
        // treat these as upper bounds, so they carry no information for a band.
        if geant4_rad_day <= 0.0 {
            continue;
        }
        let sem_rad_day = sem_col
            .and_then(|c| f.get(c))
            .and_then(|v| v.parse().ok())
            .unwrap_or(f64::NAN);
        rows.push(RefRow {
            shield_mm,
            geant4_rad_day,
            det_mm,
            sem_rad_day,
        });
    }
    (!rows.is_empty()).then_some(rows)
}

/// IRENE boundary fluence for `particle_label`, scaled for the 4π sphere.
fn irene_fluence(particle_label: &str) -> Option<Vec<SpectrumPoint>> {
    let case = SHIELD2DOSE_CASES
        .iter()
        .find(|c| c.particle_label == particle_label)?;
    let (fluence_path, _) = resolve_case_files(Path::new(EXPORT_DIR), case).ok()?;
    let fluence = parse_irene_fluence(&fluence_path).ok()?;
    let scale = slab_fluence_scale(TransportGeometry::Spherical4Pi);
    Some(
        fluence
            .iter()
            .map(|p| SpectrumPoint {
                energy_mev: p.energy_mev,
                value: p.value * scale,
            })
            .collect(),
    )
}

/// One guarded depth and the accepted SRTC/Geant4 ratio band.
struct Band {
    shield_mm: f64,
    lo: f64,
    hi: f64,
}

fn prerequisites_available() -> bool {
    if !Path::new(EXPORT_DIR).is_dir() {
        srtc_rs::testsupport::note_skip(&format!("{EXPORT_DIR} unavailable"));
        return false;
    }
    if !Path::new(DATA_DIR).join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("multigroup libraries ({DATA_DIR}) unavailable"));
        return false;
    }
    if !Path::new(SHELL_E_DIR).is_dir() {
        srtc_rs::testsupport::note_skip(&format!("{SHELL_E_DIR} unavailable"));
        return false;
    }
    true
}

/// Run the SRTC 3D adjoint in a solid sphere of `material` at each banded depth
/// and assert the ratio to the Geant4 reference lands inside its band.
fn assert_fe_w_bands(
    material: MaterialKind,
    particle_label: &str,
    particle: ParticleType,
    reference_dir: &str,
    reference_file: &str,
    bands: &[Band],
    histories: usize,
    seeds: u64,
) {
    if !prerequisites_available() {
        return;
    }
    let Some(reference) = load_reference(reference_dir, reference_file) else {
        srtc_rs::testsupport::note_skip(&format!("{reference_file} unavailable or all-holes"));
        return;
    };
    let Some(fluence) = irene_fluence(particle_label) else {
        srtc_rs::testsupport::note_skip(&format!("IRENE {particle_label} fluence unavailable"));
        return;
    };
    let fluence = Arc::new(fluence);

    let data = Path::new(DATA_DIR);
    let mg = MultigroupData::load(data).expect("loading multigroup library");
    let tables = PhysicsTables::load(data).expect("loading physics tables");

    let mut failures = Vec::new();
    for (i, band) in bands.iter().enumerate() {
        let Some(r) = reference
            .iter()
            .find(|r| (r.shield_mm - band.shield_mm).abs() < 0.05)
        else {
            failures.push(format!(
                "{material:?} {particle_label} {} mm: no usable reference row (statistical hole?)",
                band.shield_mm
            ));
            continue;
        };

        // Thin-detector response (zero slab): the ball below is modelled, so a
        // particle that stops in it is already scored down to rest. The 4/3·r
        // mean-chord slab this used until 2026-12-04 capped that stopping a
        // second time and read the protons 4–15% low (see the table below).
        let detector_thickness_cm = 0.0;
        let radius_cm = r.shield_mm / 10.0;
        // The reference's detector ball itself (radius det_mm, R of shield
        // outside it), the adjoint born over the ball: the shell rows are a
        // BALL average, which is not the dose at a point behind R — off-axis
        // chords to the ball cross more than R, and behind high-Z, where the
        // electron dose falls by e every ~0.1–0.25 mm, the point read the Fe
        // rows 1.30–1.34 and W 0.5 mm 2.45 (ELECTRON_ADJOINT_CHMS_LOG.md M17).
        let ball_cm = r.det_mm / 10.0;

        // Average the ratio over independent seeds. The electron estimator is
        // heavy-tailed, so a single seed is not a usable control: averaging
        // shrinks the spread as 1/sqrt(N) instead of widening the band until
        // whatever seeds were tried happen to fit.

        let mut per_seed = Vec::with_capacity(seeds as usize);
        for k in 0..seeds {
            let mc = spherical_adjoint_dose_ball_cm(
                material,
                radius_cm,
                ball_cm,
                &fluence,
                particle,
                &mg,
                &tables,
                data,
                detector_thickness_cm,
                histories,
                ref_seed()
                    .wrapping_mul(1_000)
                    .wrapping_add(i as u64 * 97)
                    .wrapping_add(k),
            )
            .expect("SRTC 3D adjoint sphere run");
            per_seed.push(mc.dose_rad_day);
        }
        let dose = per_seed.iter().sum::<f64>() / seeds as f64;
        let srtc_rsd = if seeds > 1 {
            let var =
                per_seed.iter().map(|d| (d - dose).powi(2)).sum::<f64>() / (seeds as f64 - 1.0);
            (var / seeds as f64).sqrt() / dose
        } else {
            f64::NAN
        };
        let ref_rsd = r.sem_rad_day / r.geant4_rad_day;

        let ratio = dose / r.geant4_rad_day;
        eprintln!(
            "{material:?} {particle_label} {:>5.1} mm (det {:.1} mm, {seeds} seeds): srtc_adj {:.4e} (RSD {:.1}%) vs geant4 {:.4e} (RSD {:.1}%) rad/day (ratio {:.3}, band {:.2}-{:.2})",
            r.shield_mm, r.det_mm, dose, 100.0 * srtc_rsd, r.geant4_rad_day, 100.0 * ref_rsd, ratio, band.lo, band.hi
        );
        // Statistics first: a band on a number this noisy is a band on noise.
        if ref_rsd.is_finite() && ref_rsd >= MAX_RSD {
            eprintln!(
                "  -> reported only: the Geant4 row's RSD {:.1}% is above {:.0}%",
                100.0 * ref_rsd,
                100.0 * MAX_RSD
            );
            continue;
        }
        if !(srtc_rsd < MAX_RSD) {
            failures.push(format!(
                "{material:?} {particle_label} at {} mm: SRTC seed-average RSD {:.1}% is not below {:.0}%",
                r.shield_mm,
                100.0 * srtc_rsd,
                100.0 * MAX_RSD
            ));
        }
        srtc_rs::testsupport::record_comparison(
            &format!(
                "3D adjoint {particle_label} dose, {} sphere {} mm, vs Geant4",
                material.name(),
                r.shield_mm
            ),
            dose,
            r.geant4_rad_day,
            band.lo,
            band.hi,
        );
        if !(band.lo..=band.hi).contains(&ratio) {
            failures.push(format!(
                "{material:?} {particle_label} at {} mm: ratio {:.3} outside [{:.2}, {:.2}]",
                r.shield_mm, ratio, band.lo, band.hi
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "SRTC 3D adjoint drifted from the Geant4 Fe/W reference:\n{}",
        failures.join("\n")
    );
}

// ---------------------------------------------------------------------------
// Protons — the isotope-sensitive arm.
//
// The proton sublibrary is isotopic, and both Fe and W resolved the wrong
// nuclide before Phase 1 (Fe-54, W-180). These bands are the primary gate for
// Phase 2's natural-abundance mixtures.
//
// Against the shell-convention references (`geant4/sphere_dose/reference/
// shell_ap9/`, 4e7 events per depth, 1.5–3% standard error) since 2026-11-28.
// This harness scores a point behind exactly R; the old `fe_w_curves` proton
// rows embedded the detector ball (radius max(0.1, R/10) mm) inside the R
// sphere, so their detector sat behind R − r_det — and they were single
// 2e5-event runs, ±25% per row. Against them this test read Fe 0.777 / 0.678 /
// 0.834 / 1.084 / 0.974 and W 0.814 / 0.621 / 0.570 / 0.787 / 1.494 at 0.5 /
// 1 / 2 / 5 / 10 mm (twelve base seeds): the "high-Z roughness" and the shallow
// deficit shared with the 1D forward were the reference, not the transport.
//
// Re-measured over base seeds 1–4 (SRTC_REF_FEW_SEED, each the 4-seed average
// the test computes). Since 2026-11-29 the adjoint scores the Si BALL of the
// shell rows (radius det_mm, `spherical_adjoint_dose_ball_cm`) rather than a
// point behind R (ELECTRON_ADJOINT_CHMS_LOG.md M17); for protons that moves the
// ratios by 1–4%:
//
//            point (11-28)   ball (11-29)     band
//   Fe  0.5 mm 0.965          0.928 (0.007)    0.87 – 0.985
//   Fe  1.0 mm 0.966          0.934 (0.013)    0.87 – 0.995
//   Fe  2.0 mm 0.983          0.957 (0.022)    0.845 – 1.07
//   Fe  5.0 mm 0.944          0.915 (0.009)    0.86 – 0.97
//   Fe 10.0 mm 0.946          0.909 (0.018)    0.82 – 1.00
//   W   0.5 mm 0.989          0.954 (0.010)    0.895 – 1.01
//   W   1.0 mm 0.969          0.940 (0.014)    0.87 – 1.01
//   W   2.0 mm 0.981          0.947 (0.025)    0.82 – 1.07
//   W   5.0 mm 0.936          0.903 (0.015)    0.83 – 0.98
//   W  10.0 mm 0.897          0.859 (0.020)    0.76 – 0.96
//
// Bands are mean ± max(5σ, 6%) — a σ more than the usual 4 for the adjoint's
// heavy tail (it once failed a ±3σ band of a ten-seed sweep on the eighth seed).
//
// 2026-12-04: the ball's response is the thin-detector one. The 4/3·r Si slab
// it used capped stopping that the modelled ball already accounts for, and
// read every proton row 4–15% low. 100 000 histories (see `ref_hist`). Base
// seeds 1–4, mean (sd):
//
//            capped (11-29)   thin (12-04)     band
//   Fe  0.5 mm 0.928          0.996 (0.011)    0.935 – 1.055
//   Fe  1.0 mm 0.934          0.997 (0.005)    0.935 – 1.06
//   Fe  2.0 mm 0.957          0.998 (0.004)    0.94 – 1.06
//   Fe  5.0 mm 0.915          0.987 (0.017)    0.90 – 1.075
//   Fe 10.0 mm 0.909          0.986 (0.020)    0.88 – 1.09
//   W   0.5 mm 0.954          1.010 (0.014)    0.94 – 1.08
//   W   1.0 mm 0.940          0.999 (0.006)    0.94 – 1.06
//   W   2.0 mm 0.947          0.990 (0.005)    0.93 – 1.05
//   W   5.0 mm 0.903          0.968 (0.014)    0.90 – 1.04
//   W  10.0 mm 0.859          0.919 (0.022)    0.81 – 1.03
// ---------------------------------------------------------------------------

const BANDS_PROTON_FE: [Band; 5] = [
    Band {
        shield_mm: 0.5,
        lo: 0.935,
        hi: 1.055,
    },
    Band {
        shield_mm: 1.0,
        lo: 0.935,
        hi: 1.06,
    },
    Band {
        shield_mm: 2.0,
        lo: 0.94,
        hi: 1.06,
    },
    Band {
        shield_mm: 5.0,
        lo: 0.9,
        hi: 1.075,
    },
    Band {
        shield_mm: 10.0,
        lo: 0.88,
        hi: 1.09,
    },
];

const BANDS_PROTON_W: [Band; 5] = [
    Band {
        shield_mm: 0.5,
        lo: 0.94,
        hi: 1.08,
    },
    Band {
        shield_mm: 1.0,
        lo: 0.94,
        hi: 1.06,
    },
    Band {
        shield_mm: 2.0,
        lo: 0.93,
        hi: 1.05,
    },
    Band {
        shield_mm: 5.0,
        lo: 0.9,
        hi: 1.04,
    },
    Band {
        shield_mm: 10.0,
        lo: 0.81,
        hi: 1.03,
    },
];

#[test]
fn srtc_3d_adjoint_proton_fe_vs_geant4() {
    assert_fe_w_bands(
        MaterialKind::Iron,
        "proton",
        ParticleType::Proton,
        SHELL_DIR,
        "ap9_proton_fe.csv",
        &BANDS_PROTON_FE,
        ref_hist(),
        SEEDS,
    );
}

#[test]
fn srtc_3d_adjoint_proton_w_vs_geant4() {
    assert_fe_w_bands(
        MaterialKind::Tungsten,
        "proton",
        ParticleType::Proton,
        SHELL_DIR,
        "ap9_proton_w.csv",
        &BANDS_PROTON_W,
        ref_hist(),
        SEEDS,
    );
}

// ---------------------------------------------------------------------------
// Electrons — pinned measured state; the deep points are still KNOWN-BAD.
//
// Re-banded 2026-11-24 (ELECTRON_ADJOINT_CHMS_LOG.md M8–M9): the brems
// production block was 2.2–5× ESTAR, the CH-MS scattering width is now
// Molière+Mott instead of Highland, the source spectrum interpolates log-log,
// and the adjoint γ→e conversion is collinear like the forward fork.
//
//            before      now (3 seeds)     band
//   Fe  0.5 mm   0.59     0.64 – 0.65      0.51 – 0.78
//   Fe  1.0 mm   0.39     0.93 – 0.96      0.75 – 1.15
//   Fe  2.0 mm   0.11     0.29 – 0.30      0.20 – 0.42
//   Fe 10.0 mm   0.12     0.011 – 0.013    0.003 – 0.20   (sanity bound)
//   W   0.5 mm   0.06     0.53 – 0.67      0.40 – 0.82
//   W   2.0 mm   0.09     0.38 – 0.61      0.22 – 0.80
//
// The shallow points are no longer a transport gap; what remains is the adjoint
// bremsstrahlung chain. Fe 2 mm and 10 mm are where direct electrons run out
// and the dose is photon-carried, and the adjoint estimator there rides on a
// few dozen high-weight up-scattered photons per run — the 10 mm number is a
// sanity bound, not a measurement. The FORWARD engine does not share this
// deficit (single-particle Fe and W vs Geant4: stopping depth within 5%).
//
// Why this arm is also a control: the `e` and `photo` sublibraries ship genuine
// natural-element (A=0) evaluations, so nuclide selection never touches them.
// If these ratios move when isotopic mixtures change, something has leaked.
// ---------------------------------------------------------------------------

// Re-pinned 2026-11-24 against the REGENERATED Geant4 rows (1.5e8–3e8 events;
// see the header of `fe_w_curves/ae9_electron_*.csv`). The earlier rows were a
// handful of hits each and 2–20× too high past 1 mm, so every "deep collapse"
// figure quoted against them overstated the deficit. Measured now: Fe 0.81 /
// 0.87 / 0.66 / 0.07 at 0.5 / 1 / 2 / 10 mm. The first two are the detector
// convention (point vs Si ball) plus a ~10% electron-leg shortfall; 2 mm is that
// times a missing photon-carried fifth of the dose; 10 mm is all photon-carried
// and the adjoint delivers almost none of it (ELECTRON_ADJOINT_CHMS_LOG.md M11).
//
// Re-measured 2026-11-28 over six base seeds (SRTC_REF_FEW_SEED 1–6, each the
// 4-seed average at 30 000 histories); mean (sd): Fe 0.811 (0.005) / 0.909
// (0.005) / 0.727 (0.009) / 1.42 (0.11) at 0.5 / 1 / 2 / 10 mm, W 0.963 (0.008)
// / 0.544 (0.039) at 0.5 / 2 mm. Bands are mean ± max(5σ, 6%) (the adjoint's
// heavy tail, as for the protons above), except Fe 10 mm at ±4.5σ: its six
// sweeps ran 1.28–1.61, and the old 1.05–1.85 sat only 3.3σ / 3.8σ from the
// mean — too tight, not too wide. The shallow points were 15–40σ wide.
//
// Since 2026-11-28 against the SHELL rows (`reference/shell_ae9/`: R of shield
// outside the Si ball, i.e. a detector behind exactly R as this point adjoint
// computes; the solid rows above put the ball inside the R sphere) with a Si
// response slab of the ball's mean chord. Four base seeds (each the 4-seed
// average at 30 000 histories); mean (sd):
//
//            solid rows   shell rows        band (± max(5σ, 6%))  reference SE
//   Fe  0.5 mm  0.811     1.303 (0.010)     1.225 – 1.38          2.5%
//   Fe  1.0 mm  0.909     1.335 (0.006)     1.255 – 1.415         3.4%
//   Fe  2.0 mm  0.727     1.341 (0.023)     1.225 – 1.455         22% (33 hits)
//   Fe 10.0 mm  1.42      1.317 (0.067)     0.98 – 1.655          29% (23 hits)
//   W   0.5 mm  0.963     2.453 (0.041)     2.25 – 2.66           6.5%
//   W   2.0 mm  0.544     0.515 (0.045)     0.29 – 0.74           47% (7 hits)
//
// The shallow "deficits" were the embedded detector's missing shield (the shell
// dose is 0.61 / 0.67 of the solid row in iron, 0.39 in tungsten at 0.5 mm).
// Against the matching geometry the adjoint reads HIGH, while the 3D FORWARD
// on the same multigroup data, tallied in the shell geometry's Si ball, reads
// 1.00 / 1.02 at Fe 0.5 / 1 mm (`sphere_forward_electron_probe`) — so the excess
// is in the adjoint electron leg, open. Pinned at the measured values.
//
// 2026-11-29 (M17): that "excess" was a POINT compared with a BALL. The shell
// rows tally a Si ball of radius max(0.1, R/10) mm; chords reaching it off-axis
// cross more than R of shield, and behind high Z the electron dose falls so
// steeply that the ball average sits 1.2–1.4× below the centre point. The
// adjoint now scores the same ball (`spherical_adjoint_dose_ball_cm`). Four base
// seeds; mean (sd), band ± max(5σ, 6%):
//
//            point (11-28)   ball (11-29)     band          reference SE
//   Fe  0.5 mm  1.303         0.961 (0.007)    0.90 – 1.02   2.5%
//   Fe  1.0 mm  1.335         1.000 (0.009)    0.94 – 1.06   3.4%
//   Fe  2.0 mm  1.341         0.936 (0.016)    0.86 – 1.01   22%  reported only
//   Fe 10.0 mm  1.317         1.274 (0.076)    0.89 – 1.65   29%  reported only
//   W   0.5 mm  2.453         1.397 (0.008)    1.31 – 1.48   6.5% reported only
//   W   2.0 mm  0.515         0.507 (0.032)    0.35 – 0.67   47%  reported only
//
// Rows whose reference RSD is ≥ 5% are printed, never gated. W 0.5 mm stays
// high (the 3D forward reads ~1.37 there too: shared, open).
//
// 2026-12-03: the shell rows were regenerated with variance reduction
// (`geant4/sphere_dose/scripts/run_shell_ae9_vr.py`; Fe 0.7–3.3%, W 1.6–4.2%
// SE), so every row here is now gated, and the deep (>= 2 mm) electron rows run
// DEEP_ELECTRON_SEED_FACTOR x the seeds to keep the adjoint's own RSD below 5%.
// Four base seeds; mean (sd), band ± max(5σ, 6%):
//
//   Fe  0.5 mm  0.939 (0.007)   0.883 – 0.995
//   Fe  1.0 mm  0.940 (0.006)   0.884 – 0.996
//   Fe  2.0 mm  1.005 (0.005)   0.944 – 1.065
//   Fe 10.0 mm  1.126 (0.026)   0.995 – 1.258
//   W   0.5 mm  1.359 (0.012)   1.277 – 1.441
//   W   2.0 mm  0.421 (0.005)   0.394 – 0.448
//
// W 2 mm is now a real deficit (the old reference, 7 scoring chunks, read 0.079
// rad/day ±47%; the new one 0.093 ±4.2%).
//
// 2026-12-04: the deep (>= 2 mm) electron rows are no longer gated here. They
// ran 8x the seeds (32 x 30 000 histories each) and were ~2/3 of this file's
// ~20 min, which the 15-minute validation budget cannot carry. The photon-
// carried deep electron adjoint stays gated in `reference_adjoint_dose`
// (Al 10 mm, converged); the Fe/W thin rows above keep the high-Z electron
// adjoint. Their last measured values are the table above.
//
// 2026-12-04: thin-detector response in the ball (no 4/3·r slab cap on top of
// the modelled ball, which counted stopping twice). Four base seeds; mean (sd),
// band ± max(5σ, 6%):
//
//               capped (12-03)   thin (12-04)     band
//   Fe  0.5 mm  0.939 (0.007)    1.009 (0.017)    0.92 – 1.10
//   Fe  1.0 mm  0.940 (0.006)    0.999 (0.018)    0.91 – 1.09
//   W   0.5 mm  1.359 (0.012)    1.399 (0.025)    1.27 – 1.53
//
// The 3D forward deposit and the uncapped track-length fold of its own
// flux disagree by 7–19% for electrons — that is the forward's long CSD
// step (S at the pre-step energy) under the stopping-power tally, not the
// adjoint: a 2–5% energy-fraction step cap closes the fold to the deposit
// (0.99–1.03) and moves the ball adjoint by under its noise.
//
// 2026-12-31: partial-wave electron scattering (#142) moved Fe 0.5 / 1 mm up to
// 1.058 / 1.030 / 1.041 and 1.055 / 1.009 / 1.056 over base seeds 1–3, 1.043
// (0.014) and 1.040 (0.027). Bands: the larger of the two sds, mean ± 4σ.
const BANDS_ELECTRON_FE: [Band; 2] = [
    Band {
        shield_mm: 0.5,
        lo: 0.94,
        hi: 1.15,
    },
    Band {
        shield_mm: 1.0,
        lo: 0.93,
        hi: 1.15,
    },
];

// W 2 mm was unpinnable until M12: 0.7× to 18× across runs. That was not
// photon weights, as first written here — it was one electron history in
// 30 000 clipping the 1 µm central void on a sub-tolerance chord and then
// crossing the whole shield labelled as void (`Geometry::region_ahead`). With
// that fixed, three base seeds × 4 read 0.49–0.60 against a reference of
// 0.073 ± 0.025, and 0.5 mm reads 0.93–0.95 (the earlier 1.14–1.31 carried the
// same contamination). 2026-11-28, six base seeds: 0.963 (sd 0.008) and 0.544
// (sd 0.039, 7%) — see the Fe block above for how the bands are drawn.
// Against the shell rows since 2026-11-28: 2.453 (0.041) and 0.515 (0.045) —
// see the Fe block's table.
// Thin-detector response since 2026-12-04: 1.399 (0.025) — see the Fe table.
// Wall electrons in the photon pass since 2026-12-05 (issue #24: the pass
// scores the electrons photons knock out of the tungsten into the ball, which
// a photon-kerma response missed): 1.906 / 1.917 / 1.852 / 1.870 over base
// seeds 1–4, 1.886 (0.030), band ± max(5σ, 6%). The rise is the photon-carried
// part, now counted in full, carrying the shared photon-carried excess of
// issue #23. Fe 0.5 / 1 mm do not move (1.005 / 1.008).
// 2026-12-19 (issue #26): with the CSDA neighbour no longer drawn as a
// collision outcome the row reads 1.73 (RSD 4%; 1.80–1.82 without it), toward
// Geant4. The floor moves down with it; the row stays pinned high.
// 2026-12-20 (issue #27): 1.27 (RSD 2.8%; 1.92 just before, with the adjoint
// photon weight of issue #25 unclamped). Most of the excess was the adjoint
// electron operator, not shared physics: its bremsstrahlung loss fired at a
// twentieth of the forward's rate, it had no straggling, and its climb toll
// skipped the step in the radiative rate at each group boundary
// (`reciprocity_absolute_3d`: W 2 MeV 0.25 mm adjoint ÷ forward 1.34 → 0.98).
// What is left is close to the 3D forward's own 1.18 on the solid row
// (`reference_fe_w_forward_3d`), so the row stays pinned high, at
// ± max(5σ, 12%).
// 2026-12-21 (issue #101): 1.11. The rest of the excess was photon-carried
// and shared with the forward run: the multigroup γ→e row gave a photo-electron
// the photon's full energy, where it leaves with that less the binding energy
// of the subshell (69.5 keV for tungsten's K shell), so the electrons soft
// bremsstrahlung knocks out of the tungsten wall into the ball carried several
// times too much (`photon_wall_electrons_3d`: 3.6× Geant4 at 150 keV, now 1.7;
// 1.38 at 300 keV, now 1.04). Photon-carried share of this row 0.44 → 0.28 of
// Geant4's total; the electron-carried 0.90 did not move. Band ± 12% about the
// new value; what is left is the sub-200 keV photon residual of that test.
// 2026-12-31: 1.049 / 1.089 / 1.107 over base seeds 1–3; the band stands.
const BANDS_ELECTRON_W: [Band; 1] = [Band {
    shield_mm: 0.5,
    lo: 0.98,
    hi: 1.24,
}];

#[test]
fn pinned_srtc_3d_adjoint_electron_fe_vs_geant4() {
    assert_fe_w_bands(
        MaterialKind::Iron,
        "electron",
        ParticleType::Electron,
        SHELL_E_DIR,
        "ae9_electron_fe.csv",
        &BANDS_ELECTRON_FE,
        ref_hist_electron(),
        SEEDS,
    );
}

#[test]
fn pinned_srtc_3d_adjoint_electron_w_vs_geant4() {
    assert_fe_w_bands(
        MaterialKind::Tungsten,
        "electron",
        ParticleType::Electron,
        SHELL_E_DIR,
        "ae9_electron_w.csv",
        &BANDS_ELECTRON_W,
        ref_hist_electron(),
        SEEDS,
    );
}

/// Target: electrons within +/-35% of Geant4 in W. Flips green when the high-Z
/// bremsstrahlung buildup lands (same family as the missing positron
/// annihilation gamma, also first-order in tungsten).
#[test]
#[ignore = "W 0.5 mm reads 1.05 (2026-12-31) and passes; W 2 mm last read 0.42 (2026-12-04) and is too slow to gate"]
fn srtc_3d_adjoint_electron_w_target_vs_geant4() {
    let bands: Vec<Band> = [0.5, 2.0]
        .into_iter()
        .map(|shield_mm| Band {
            shield_mm,
            lo: 0.65,
            hi: 1.35,
        })
        .collect();
    assert_fe_w_bands(
        MaterialKind::Tungsten,
        "electron",
        ParticleType::Electron,
        SHELL_E_DIR,
        "ae9_electron_w.csv",
        &bands,
        ref_hist_electron(),
        SEEDS,
    );
}
