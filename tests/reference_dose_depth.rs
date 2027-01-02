//! Reference-curve regression: SRTC 1D forward MC vs Shield2Dose dose-depth.
//!
//! The SRTC 1D continuous-energy forward (`TransportEngine`, `Spherical4Pi`) has
//! historically matched Shield2Dose (IRENE) and Geant4 within ~±20% for protons and
//! electrons (`docs/ELECTRON_PHYSICS_HANDOFF.md` §1). These tests lock that agreement
//! against the committed IRENE 350×350 km export so any physics regression that
//! moves the dose-depth curve outside the accepted band fails CI.
//!
//! Reference: `test_spectrums/350x350x53_export/350x350x53.{AP9,AE9}.output_mean_*`
//! (committed). Bands were set from a fresh `compare-shield2dose` run at
//! 3000 histories/bin (see `docs/REFERENCE_CURVES.md`) with margin for MC noise at
//! the CI history count.
//!
//! ## Which detector Shield2Dose means — and what that makes these ratios
//!
//! The export's own input (`350x350x53.{AE9,AP9}.input.txt`) says
//! `DoseGeometry: Spherical4pi`, `DoseDetector: Silicon`: ShieldDose-2's dose in a
//! small silicon detector at the CENTRE of a solid aluminium sphere of radius R.
//! That is a detector behind exactly R — the shell convention, the same question
//! the 1D `Spherical4Pi` asks — not the Geant4 `sphere_dose` default, whose Si ball
//! (radius max(0.1 mm, R/10)) is embedded inside the R sphere. So 1D vs Shield2Dose
//! is like-with-like in geometry, and neither side models a finite ball.
//!
//! Shield2Dose nevertheless tracks the SOLID Geant4 rows (G4/S2D 0.93–1.01 for
//! protons, 0.98–1.01 for electrons at 0.5–2 mm) and sits above the matching shell
//! rows: AP9 by 9–11% at 1–20 mm (`shell_ap9/ap9_proton_al.csv`), AE9 by 18–49% at
//! 0.5–3 mm (`shell_ae9/ae9_electron_al.csv`), while OLTARIS — the primary
//! reference — agrees with Geant4 to 1–4% for protons. The proton bands below
//! (1D/S2D 0.87–0.92 at 0.5–2 mm) are therefore mostly Shield2Dose reading high,
//! not the 1D reading low: against the shell Geant4 rows the same 1D reads
//! 0.95–0.98 (`dose_depth_materials`). They are kept as a regression pin on the
//! 1D, not as a statement of its accuracy.
//!
//! Histories per spectrum bin default to a CI-sized count; override with
//! `SRTC_REF_HIST` for higher-fidelity local runs.

use std::path::Path;

use srtc_rs::io::TransportGeometry;
use srtc_rs::validation::shield2dose::{build_tasks, run_depth_tasks_parallel, SHIELD2DOSE_CASES};

const EXPORT_DIR: &str = "test_spectrums/350x350x53_export";
const DATA_DIR: &str = "data/processed/jendl-5";
const DETECTOR_THICKNESS_CM: f64 = 0.01;
/// Detector for the 0.1 mm row [cm]: 10 µm of silicon. ShieldDose-2 tabulates
/// the dose in a vanishingly thin detector, and behind 0.1 mm of aluminium the
/// protons that carry it stop within tens of micrometres of silicon.
const THIN_DETECTOR_CM: f64 = 0.001;

fn ref_hist() -> u64 {
    std::env::var("SRTC_REF_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(2_000)
}

/// RNG seed (`SRTC_REF_SEED`, default 1) — the bands are pinned over seeds 1–4.
fn ref_seed() -> u64 {
    std::env::var("SRTC_REF_SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1)
}

/// One guarded depth: Al depth [mm] and the accepted SRTC/Shield2Dose ratio band.
struct DepthBand {
    shield_mm: f64,
    lo: f64,
    hi: f64,
}

/// Run the SRTC 1D forward at the banded depths for `particle_label` and assert
/// each ratio-to-Shield2Dose lands inside its band. Skips (passes) when the
/// committed export or the physics libraries are absent (CI's physics tier
/// guarantees both; see `scripts/ci_run_tests.sh`).
fn assert_dose_depth_bands(particle_label: &str, bands: &[DepthBand]) {
    assert_dose_depth_bands_in(DETECTOR_THICKNESS_CM, particle_label, bands);
}

fn assert_dose_depth_bands_in(detector_cm: f64, particle_label: &str, bands: &[DepthBand]) {
    let export = Path::new(EXPORT_DIR);
    let data = Path::new(DATA_DIR);
    if !export.is_dir() {
        srtc_rs::testsupport::note_skip(&format!("{EXPORT_DIR} unavailable"));
        return;
    }
    if !data.join("em_stopping.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("physics libraries ({DATA_DIR}) unavailable"));
        return;
    }

    let tasks = build_tasks(
        export,
        data,
        detector_cm,
        TransportGeometry::Spherical4Pi,
        ref_hist(),
        ref_seed(),
    )
    .expect("building Shield2Dose comparison tasks");

    // Keep only the requested particle at the banded depths (exact depths come
    // from the export's own depth grid; match within 0.05 mm).
    let selected: Vec<_> = tasks
        .into_iter()
        .filter(|t| {
            t.case().particle_label == particle_label
                && bands
                    .iter()
                    .any(|b| (t.shield_mm() - b.shield_mm).abs() < 0.05)
        })
        .collect();
    assert_eq!(
        selected.len(),
        bands.len(),
        "{particle_label}: expected one export depth per band (check the export's depth grid)"
    );

    let (results, _) =
        run_depth_tasks_parallel(&selected, 4).expect("running 1D forward depth tasks");

    let mut failures = Vec::new();
    for r in &results {
        let band = bands
            .iter()
            .find(|b| (r.shield_mm - b.shield_mm).abs() < 0.05)
            .expect("result depth matches a band");
        let ratio = r.run.dose_rad_day / r.shield2dose_rad;
        eprintln!(
            "{particle_label} {:>6.2} mm Al: srtc {:.4e} vs s2d {:.4e} rad/day (ratio {:.3}, band {:.2}-{:.2})",
            r.shield_mm, r.run.dose_rad_day, r.shield2dose_rad, ratio, band.lo, band.hi
        );
        let (lo, hi) = srtc_rs::testsupport::record_comparison(
            &format!(
                "1D forward {particle_label} dose, Al {} mm, vs Shield2Dose",
                r.shield_mm
            ),
            r.run.dose_rad_day,
            r.shield2dose_rad,
            band.lo,
            band.hi,
        );
        if !(lo..=hi).contains(&ratio) {
            failures.push(format!(
                "{particle_label} at {} mm Al: ratio {:.3} outside [{:.2}, {:.2}]",
                r.shield_mm, ratio, lo, hi
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "SRTC 1D forward drifted from the Shield2Dose reference:\n{}",
        failures.join("\n")
    );
}

// Measured ratios (compare-shield2dose, 3000 hist/bin, seed 1, 2026-07-15):
//   proton:   0.1mm 0.597 · 0.5mm 0.858 · 1mm 0.863 · 2mm 0.926 · 10mm 0.963 · 50mm 0.877
//   electron: 1mm 1.027 · 2mm 1.014 · 3mm 1.066 · 4mm 0.882 · 10mm 0.563 (brem region)
// Bands give ±~0.15 margin around the measured value for MC noise at CI statistics.
//
// Re-measured 2026-11-28 (after the >200 MeV hadron tables, cached range tables
// and multi-layer electron range fix) at the CI count, 2000 hist/bin, seeds 1–4;
// mean (sd of the four):
//   proton:   0.1mm 0.604 (0.005) · 0.5mm 0.872 (0.004) · 1mm 0.873 (0.008)
//             · 2mm 0.918 (0.004) · 10mm 0.971 (0.018)
//   electron: 1mm 1.014 (0.011) · 2mm 0.923 (0.003) · 4mm 1.068 (0.009)
//             · 10mm 0.692 (0.067)
// The ±0.15 bands were 20–40σ wide. Bands are now the measured value
// ± max(4σ, 5%): the proton 0.5–2 mm points sit 8–13% under Shield2Dose (the
// thin-shield proton gap tapering off), so they are pinned there rather than
// centred on 1.
//
// Electrons re-measured 2026-11-28 after the `Spherical4Pi` ramp was recalibrated
// against the Geant4 aluminium SHELL rows (it had been fitted to the embedded-
// detector solid rows; see `src/physics/geometry/spherical_4pi.rs`), seeds 1–4:
//   electron: 1mm 0.865 (0.009) · 2mm 0.785 (0.002) · 4mm 0.900 (0.009)
//             · 10mm 0.617 (0.032)
// down from 1.014 / 0.923 / 1.068 / 0.692. That is the expected move: Shield2Dose
// reads 1.18 / 1.26 of the shell Geant4 rows at 1 / 2 mm (module docs), and the
// 1D now reads 1.02 / 0.99 of those. Bands mean ± max(4σ, 5%).
//
// Electrons re-measured 2026-12-01 after the ramp gained a material term and was
// fitted to the Geant4 POINT rows (detector radius extrapolated to zero,
// `point_ae9/`), seeds 1–4:
//   electron: 1mm 0.971 (0.010) · 2mm 0.953 (0.003) · 4mm 1.212 (0.012)
// Shield2Dose reads 0.93 / 0.89 of the Geant4 point at 1 / 2 mm, where the 1D
// reads 0.98 / 0.92. There is no point row at 4 mm (the nearest, 3 mm, reads
// 1.06), so the 1.21 there is unchecked against Geant4. Bands mean ± max(4σ, 5%).

#[test]
fn srtc_1d_forward_matches_shield2dose_proton() {
    assert!(SHIELD2DOSE_CASES
        .iter()
        .any(|c| c.particle_label == "proton"));
    assert_dose_depth_bands(
        "proton",
        &[
            DepthBand {
                shield_mm: 0.5,
                lo: 0.83,
                hi: 0.92,
            },
            DepthBand {
                shield_mm: 1.0,
                lo: 0.83,
                hi: 0.92,
            },
            DepthBand {
                shield_mm: 2.0,
                lo: 0.87,
                hi: 0.97,
            },
            DepthBand {
                shield_mm: 10.0,
                lo: 0.90,
                hi: 1.05,
            },
        ],
    );
}

#[test]
fn srtc_1d_forward_matches_shield2dose_electron() {
    assert!(SHIELD2DOSE_CASES
        .iter()
        .any(|c| c.particle_label == "electron"));
    assert_dose_depth_bands(
        "electron",
        &[
            // Re-banded 2026-07-31 (1D electron dispersion landing,
            // SRTC_E_1D_DISPERSION: in-transport energy-loss straggling +
            // recalibrated exit ramp): the deep hot tail the 2026-07-17 bands
            // pinned as known-bad (2 mm 1.26, 4 mm 1.96 — the straight-path
            // over-transmission) is gone; measured now 1 mm 0.87, 2 mm 0.98,
            // 4 mm 1.14. Residual shallow ~-13% is the symmetric-Gaussian
            // straggling approximation (Landau most-probable < mean).
            // History: 2026-07-17 ESTAR-replacement bands 0.85-1.20 /
            // 1.00-1.50 / 1.40-2.50.
            // 2026-11-28: 1.014 / 0.923 / 1.068 against the solid-row ramp;
            // 0.865 / 0.785 / 0.900 since the shell recalibration; 0.971 /
            // 0.953 / 1.212 since the point-row fit (2026-12-01, above).
            // 2027-01-01: 0.785 / 0.773 / 1.090 (sd 0.006 / 0.008 / 0.024, eight
            // seeds) since the ramp was refitted to single-scattering point rows.
            // PINNED: Shield2Dose itself reads 18 / 26% above the Geant4 ball rows at 1 / 2 mm.
            DepthBand {
                shield_mm: 1.0,
                lo: 0.745,
                hi: 0.825,
            },
            DepthBand {
                shield_mm: 2.0,
                lo: 0.735,
                hi: 0.815,
            },
            DepthBand {
                shield_mm: 4.0,
                lo: 0.98,
                hi: 1.2,
            },
        ],
    );
}

// ── Known deviations, PINNED at today's values (fail on further drift) ─────────

/// AP9 protons behind 0.1 mm, in a 10 µm detector. Geant4 with that detector's
/// mean chord behind the same shell reads 65.6 rad/day
/// (`thin_cell_ddd/thin_cell_ddd.csv`, r = 7.5 µm), 0.94 of Shield2Dose's 69.9;
/// the band is that ± 8%. The 1D reads 62, 0.89.
///
/// Until 2026-12-31 this ran the 100 µm detector of the other rows and pinned
/// 0.60 as a "1D thin-shield gap". It was the detector: in 100 µm of silicon
/// Geant4 reads 41.6 rad/day and the 1D 42.4.
#[test]
fn srtc_1d_forward_matches_shield2dose_proton_thin_shield() {
    assert_dose_depth_bands_in(
        THIN_DETECTOR_CM,
        "proton",
        &[DepthBand {
            shield_mm: 0.1,
            lo: 0.86,
            hi: 1.02,
        }],
    );
}

/// Electron mid-depth (brem-dominated), low against Shield2Dose. Pinned so
/// further drift fails. Measured 2026-11-28: 0.62 / 0.66 / 0.71 / 0.78 over four
/// seeds (mean 0.692, sd 0.067 — 10% RSD at the CI count, the noisiest point in
/// this file). The old ceiling 0.80 sat 1.6σ above the mean; the band is now
/// ±4σ. Too noisy to pin tighter without more histories (~5× to halve it).
///
/// After the shell recalibration of the `Spherical4Pi` ramp (10 mm Al is 0.11
/// radiation lengths, still inside the ramp) the same four seeds read 0.586 /
/// 0.607 / 0.611 / 0.662 (mean 0.617, sd 0.032); band ±4σ. Shield2Dose's deep
/// electron rows are themselves 1.9–2.3× the Geant4 ones at 8–10 mm
/// (`geant4/sphere_dose/README.md`), so this "deficit" is against Shield2Dose:
/// 0.62 of its 0.136 rad/day is 1.27 of the Geant4 adjoint row's 0.066. There is
/// therefore no target of 1 here. Photon-carried, and the bremsstrahlung
/// photons leave about twice too wide (`mc3d::brems_angle`).
#[test]
fn srtc_1d_forward_electron_middepth_pinned() {
    assert_dose_depth_bands(
        "electron",
        &[DepthBand {
            shield_mm: 10.0,
            lo: 0.49,
            hi: 0.745,
        }],
    );
}
