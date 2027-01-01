//! Reference-curve regression: SRTC 3D adjoint MC vs the committed Geant4 adjoint
//! solid-sphere dose reference.
//!
//! The Geant4 adjoint (exampleRMC01) is the trusted e/γ adjoint reference: it is
//! self-consistent with its own forward mode to ~1% and matches Shield2Dose to
//! 0.94–1.11 across depths (`docs/GEANT4_PHYSICS_AND_SELFCONSISTENCY.md`). The SRTC
//! 3D multigroup adjoint has KNOWN deviations (electron over-prediction shallow →
//! collapse deep; proton under-prediction — `docs/SRTC_VS_GEANT4_ADJOINT_RESULTS.md`,
//! `docs/ELECTRON_PHYSICS_HANDOFF.md`). These tests PIN today's ratios so further
//! drift fails immediately, plus tight `#[ignore]`d targets that flip green when the
//! adjoint CSD transpose (root cause C) lands.
//!
//! Reference: `geant4/sphere_dose_adjoint/reference/adjoint_dose_depth.csv`
//! (committed; provenance in the file header + docs/REFERENCE_CURVES.md).
//!
//! Histories default CI-sized; override with `SRTC_REF_ADJ_HIST`.
#![cfg(feature = "geometry_3d")]

use std::collections::HashMap;
use std::path::Path;

use srtc_rs::io::TransportGeometry;
use srtc_rs::validation::adjoint_3d_sweep::sweep_adjoint_3d_irene;

const REFERENCE: &str = "geant4/sphere_dose_adjoint/reference/adjoint_dose_depth.csv";
const EXPORT_DIR: &str = "test_spectrums/350x350x53_export";
const DATA_DIR: &str = "data/processed/jendl-5";

fn ref_hist() -> usize {
    std::env::var("SRTC_REF_ADJ_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(200)
}

fn ref_seed() -> u64 {
    std::env::var("SRTC_REF_ADJ_SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1)
}

/// (species, depth_mm) → geant4_rad from the committed reference.
fn load_reference() -> Option<HashMap<(String, i64), f64>> {
    let text = std::fs::read_to_string(REFERENCE).ok()?;
    let mut out = HashMap::new();
    for line in text.lines() {
        if line.starts_with('#') || line.starts_with("species") || line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        if f.len() < 4 {
            continue;
        }
        let depth: f64 = f[1].parse().ok()?;
        let g4: f64 = f[3].parse().ok()?;
        out.insert((f[0].to_string(), (depth * 10.0).round() as i64), g4);
    }
    Some(out)
}

struct AdjBand {
    species: &'static str,
    depth_mm: f64,
    lo: f64,
    hi: f64,
}

/// Run the SRTC 3D adjoint (Spherical4Pi solid sphere, IRENE spectra — the same
/// sweep the geant4 comparison harness uses) at the banded depths and assert each
/// SRTC/Geant4 ratio inside its band.
fn assert_adjoint_bands(bands: &[AdjBand]) {
    assert_adjoint_bands_with_hist(bands, ref_hist());
}

fn assert_adjoint_bands_with_hist(bands: &[AdjBand], hist: usize) {
    let export = Path::new(EXPORT_DIR);
    let data = Path::new(DATA_DIR);
    if !export.is_dir() {
        srtc_rs::testsupport::note_skip(&format!("{EXPORT_DIR} unavailable"));
        return;
    }
    if !data.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("multigroup libraries ({DATA_DIR}) unavailable"));
        return;
    }
    let Some(reference) = load_reference() else {
        srtc_rs::testsupport::note_skip(&format!("{REFERENCE} unavailable"));
        return;
    };

    let mut depths: Vec<f64> = bands.iter().map(|b| b.depth_mm).collect();
    depths.sort_by(f64::total_cmp);
    depths.dedup();

    let out = tempfile::tempdir().expect("tempdir");
    srtc_rs::mc3d::source::adjoint_fold_split(true); // reset (Phase-3 diagnostic)
    let rows = sweep_adjoint_3d_irene(
        export,
        data,
        data,
        out.path(),
        0.01,
        TransportGeometry::Spherical4Pi,
        hist,
        ref_seed(),
        false,
        &depths,
        4,
    )
    .expect("SRTC 3D adjoint sweep");

    let (dm, cm) = srtc_rs::mc3d::source::adjoint_fold_moments(true);
    // Variance share per lineage ≈ Σx² (mean-of-squares dominates for heavy tails).
    eprintln!(
        "adjoint fold split over sweep: direct {:.3e} (n {} · max {:.2e} · Σx² {:.2e}) · crossed {:.3e} (n {} · max {:.2e} · Σx² {:.2e})",
        dm.sum, dm.n, dm.max, dm.sum_sq, cm.sum, cm.n, cm.max, cm.sum_sq
    );

    let mut failures = Vec::new();
    for band in bands {
        let row = rows
            .iter()
            .find(|r| {
                r.particle_label == band.species && (r.shield_mm - band.depth_mm).abs() < 0.05
            })
            .unwrap_or_else(|| {
                panic!(
                    "missing sweep row for {} {} mm",
                    band.species, band.depth_mm
                )
            });
        let key = (
            band.species.to_string(),
            (band.depth_mm * 10.0).round() as i64,
        );
        let g4 = *reference.get(&key).unwrap_or_else(|| {
            panic!(
                "missing reference row for {} {} mm",
                band.species, band.depth_mm
            )
        });
        let ratio = row.adj_3d_rad / g4;
        eprintln!(
            "{} {:>5.1} mm Al: srtc_adj {:.4e} vs geant4 {:.4e} rad (ratio {:.3}, band {:.3}-{:.3})",
            band.species, band.depth_mm, row.adj_3d_rad, g4, ratio, band.lo, band.hi
        );
        srtc_rs::testsupport::record_comparison(
            &format!(
                "3D adjoint {} dose, Al sphere {} mm, {hist} histories, vs Geant4 adjoint",
                band.species, band.depth_mm
            ),
            row.adj_3d_rad,
            g4,
            band.lo,
            band.hi,
        );
        if !(band.lo..=band.hi).contains(&ratio) {
            failures.push(format!(
                "{} at {} mm: ratio {:.3} outside [{:.3}, {:.3}]",
                band.species, band.depth_mm, ratio, band.lo, band.hi
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "SRTC 3D adjoint drifted from its pinned state vs the Geant4 adjoint reference:\n{}",
        failures.join("\n")
    );
}

// Pinned at measured ratios (2026-07-15, Phase-3d: Bethe–Heitler brems kernel
// shape f(y)=4/3(1−y)+y² in the multigroup build, on top of Phase-3 forced
// e↔γ conversion and Phase-3b measure-aware weight windows):
//   proton:   1mm 0.380 · 10mm 0.667
//   electron: 1mm 0.837 · 10mm 0.73–1.37 across 200-hist seeds, → 1.02 @1500
//   (deep TARGET achieved — live test below with a 1000-history floor).
// History: Phase-3b pins e 0.884 / 0.52–1.92 (heavy tail tamed, ~1.8× hot bias
// = the 1/k brems tip); Phase-2 landing pins p 0.361/0.668, e 0.952/0.003.

#[test]
fn srtc_3d_adjoint_proton_pinned_vs_geant4() {
    // Re-banded 2026-07-17 after the thin-shield fix (adjoint-only proton
    // CSDA operator split + soft-step fall-through + S-ratio measure factor,
    // docs/ADJOINT_FIX_STRATEGY.md Phase 4): 5-seed × 2000-hist spread
    // 1 mm 0.856–0.926, 10 mm 0.904–1.014 (was 0.30 / 0.55).
    // Re-banded 2026-11-28 at the 1000 histories this runs (seeds 1–5):
    // 1 mm 0.878 ± 0.055, 10 mm 0.968 ± 0.078 (sd). Bands are mean ± 4σ; the old
    // 10 mm floor (0.75) sat 2.8σ below the mean. This pin is noise-limited —
    // the 2000-history target below measures the same ratios at half the σ.
    assert_adjoint_bands_with_hist(
        &[
            AdjBand {
                species: "proton",
                depth_mm: 1.0,
                lo: 0.66,
                hi: 1.10,
            },
            AdjBand {
                species: "proton",
                depth_mm: 10.0,
                lo: 0.66,
                hi: 1.28,
            },
        ],
        ref_hist().max(1000),
    );
}

#[test]
fn srtc_3d_adjoint_electron_pinned_vs_geant4() {
    // Re-banded 2026-07-31 (electron S-ratio climb toll DEFAULT ON,
    // `SRTC_E_S_MEASURE`): 5-seed 1000-hist spread 1 mm 0.84–0.88 ·
    // 10 mm 0.22–0.60 (heavy tail at 1000 hist; the 5000-hist converged
    // pin below guards the deep state). The S-ratio removed the shallow
    // over-population that previously offset the forward MG electron
    // deficit, so ratios dropped everywhere; reciprocity shape_ratio
    // @1 mm went 0.40 → 0.90 (the adjoint is now the truer transpose).
    // History: 2026-07-26 P5 pins 1 mm 0.90–1.40 · 10 mm 0.40–1.60.
    assert_adjoint_bands_with_hist(
        &[
            // Re-banded 2026-11-24: the source-spectrum interpolation went
            // log-log (it was manufacturing 12–15% of AE9 fluence), which
            // lowered forward and adjoint alike. 4-seed spread 0.76–0.89.
            // Re-banded 2026-11-28 (seeds 1–5, 1000 histories): 0.788 ± 0.011
            // (sd; 200-history runs scale to the same σ). Band ≈ mean ± 4σ.
            // Re-banded 2027-01-01 (issue #176): partial-wave electron scattering
            // (#142, log M19) removed a deficit near the end of the range and
            // raised this from 0.787 to 0.830 at the same seed. Seeds 1–5, 1000
            // histories: 0.830 / 0.855 / 0.828 / 0.855 / 0.847, 0.843 (sd 0.013).
            // Band ≈ mean ± 4σ.
            AdjBand {
                species: "electron",
                depth_mm: 1.0,
                lo: 0.79,
                hi: 0.90,
            },
            // Re-banded 2026-11-24 (ELECTRON_ADJOINT_CHMS_LOG.md M12): the
            // photon-carried dose now comes from the two-step estimator and
            // the sub-tolerance region clip is fixed. 5-seed spread at 1000
            // histories 1.13–2.24. Above 1 is not established as an SRTC
            // over-read: this reference is the Geant4 ADJOINT, which sits 2.06×
            // below Shield2Dose at 10 mm and is uncertified in Al; against the
            // Geant4 FORWARD reference the same engine reads 0.81–1.09 at
            // 3–8 mm.
            //
            // Re-banded 2026-12-05: the photon pass runs at least 128 000
            // histories (`spherical_run::PHOTON_PASS_MIN_HISTORIES`); at 1 000
            // it under-sampled its own heavy tail and read low. Base seeds
            // 1–4: 1.547 (sd 0.049), was 1.06 in the ledger; band ± 5σ.
            //
            // Re-banded 2026-12-06: bremsstrahlung emitted at the Tsai angle
            // about its electron, not along it (issue #23 — collinear emission
            // beamed the inward skin electrons' photons at the detector). Base
            // seeds 1–4: 1.118 / 1.081 / 1.057 / 1.114, 1.093 (sd 0.029).
            AdjBand {
                species: "electron",
                depth_mm: 10.0,
                lo: 0.95,
                hi: 1.24,
            },
        ],
        ref_hist().max(1000),
    );
}

// ── Physics targets ────────────────────────────────────────────────────────────

/// History: the Phase-2 landing (measure factor + exit-correction removal)
/// measured 0.95 here; the state then drifted hot to ~+20% (the 2026-07-26
/// re-band at 0.85–1.40). The 2026-07-31 S-ratio climb toll resolved that
/// drift as the missing S_arr/S_birth leg (AE9 adjoint electrons are born
/// at 0.05–0.3 MeV where Al stopping is 2–4× the arrival value): 5-seed
/// 200-hist spread now 0.79–0.87, slightly cold — the residual is the
/// forward MG electron deficit (0.80–0.93 of PHITS in-range), no longer
/// masked by adjoint over-population.
///
/// Re-banded 2026-11-28 at the default 200 histories (seeds 1–5): 0.773 ±
/// 0.026 (sd). The old floor (0.70) was 2.8σ below the mean and the ceiling
/// (1.05) 10σ above it; now mean ± 4σ.
///
/// PINNED, not a target: the band is centred on the measured 0.77 deficit and
/// excludes 1. (Renamed 2026-12-06 from `…_shallow_target_vs_geant4`.)
#[test]
fn srtc_3d_adjoint_electron_shallow_pinned_vs_geant4() {
    assert_adjoint_bands(&[AdjBand {
        species: "electron",
        depth_mm: 1.0,
        lo: 0.67,
        hi: 0.88,
    }]);
}

/// Seltzer–Berger brems spectra (ENDF MF26/MT527, 2026-07-16): the deep
/// electron adjoint converged to 0.86 ± 0.09 vs Geant4. Phase-5 discrete
/// brems (DEFAULT ON 2026-07-26) moved the 5-seed 5000-hist spread to
/// 0.67–0.94 (mean 0.79). The 2026-07-31 S-ratio climb toll moved it to
/// 0.40–0.61 (mean 0.47): the deep over-population that partially offset
/// the forward MG deep deficit is gone, so the deficit now shows at full
/// size. Closing it is transport work (end-of-range over-escape, deep
/// spectral hardness — docs/ELECTRON_PHYSICS_HANDOFF.md), not a weight
/// re-tune. This live pin guards the measured state.
#[test]
fn srtc_3d_adjoint_electron_deep_pinned_converged_vs_geant4() {
    assert_adjoint_bands_with_hist(
        &[AdjBand {
            species: "electron",
            depth_mm: 10.0,
            // Re-banded 2026-11-24. The brems production block was 2.2–5×
            // ESTAR (MT527 counts photons the mesh does not carry); with the
            // table corrected the forward deep dose matches Geant4 (0.97–1.05
            // at 8 mm) and the adjoint's own deep deficit is no longer masked:
            // 4-seed spread 0.24–0.66, heavy-tailed. The adjoint brems chain
            // is the open item (ELECTRON_ADJOINT_CHMS_LOG.md M9).
            //
            // Re-banded again the same day (M12): with the two-step
            // photon-carried estimator the 5-seed spread is 1.37–1.69 — between
            // this Geant4-adjoint row (0.066) and Shield2Dose (0.136).
            //
            // Re-banded 2026-12-05 (photon pass ≥ 128 000 histories): base
            // seeds 1–4 read 1.563 (sd 0.069) — the same as the 1 000-history
            // pin above, which it no longer exceeds. Band ± 5σ.
            //
            // Re-banded 2026-12-06 (Tsai emission angle, issue #23): base seeds
            // 1–4 read 1.166 / 1.116 / 1.082 / 1.059, 1.106 (sd 0.046) — inside
            // the 0.80–1.25 physics target below on every seed.
            lo: 0.88,
            hi: 1.34,
        }],
        ref_hist().max(5000),
    );
}

#[test]
#[ignore = "reads 1.06-1.17 (2026-12-06, Tsai emission angle; 1.49-1.65 before), inside this band, but this Geant4-ADJOINT row is itself 2.06x below Shield2Dose and uncertified in Al; needs a forward Geant4 AE9 point at 10 mm Al before the band means anything"]
fn srtc_3d_adjoint_electron_deep_target_vs_geant4() {
    assert_adjoint_bands_with_hist(
        &[AdjBand {
            species: "electron",
            depth_mm: 10.0,
            lo: 0.80,
            hi: 1.25,
        }],
        ref_hist().max(5000),
    );
}

/// ACHIEVED 2026-07-17: the thin-shield proton collapse was the CSD-capped
/// soft step falling through into the collision handler at low energies
/// (pure-CSDA groups → zero survival → certain death for every long climb),
/// compounded by the missing CSDA operator split and stopping-power measure
/// factor in the adjoint. 5-seed spread: 1 mm 0.856–0.926 · 10 mm 0.904–1.014.
///
/// Re-banded 2026-11-28 at 2000 histories (seeds 1–5): 1 mm 0.865 ± 0.027,
/// 10 mm 0.962 ± 0.024 (sd). The 1 mm floor (0.80) was 2.4σ below the mean
/// and both ceilings ~11σ above; bands are mean ± 4σ with σ taken as 0.035
/// (the 1000-history pin above scales to that).
#[test]
fn srtc_3d_adjoint_proton_target_vs_geant4() {
    assert_adjoint_bands_with_hist(
        &[
            AdjBand {
                species: "proton",
                depth_mm: 1.0,
                lo: 0.73,
                hi: 1.00,
            },
            AdjBand {
                species: "proton",
                depth_mm: 10.0,
                lo: 0.82,
                hi: 1.10,
            },
        ],
        ref_hist().max(2000),
    );
}
