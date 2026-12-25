//! Reference-curve regression: SRTC 3D forward slab (mono pencil) vs the committed
//! Geant4 slab references — the SRTC column of the SRTC/Geant4/PHITS 3-way.
//!
//! Geometry (identical in all three engines): normal-incidence mono pencil on Al
//! [0, T] with a thin 0.2 mm Si detector behind. Cases: 100 MeV proton (p + n
//! spectra), 5 MeV electron (e + γ). References were generated with
//! `geant4/sphere_dose/scripts/run_slab_sweep.py` (FTFP_BERT_EMZ, 2e5/5e5 events;
//! see the CSV headers + docs/REFERENCE_CURVES.md).
//!
//! Assertions per depth:
//!  - Si edep per source ratio SRTC/G4 within a measured band (proton agrees
//!    0.99–1.05 incl. the Bragg rise; electron carries the known MG deviation and
//!    is PINNED, with tight #[ignore] targets).
//!  - primary-species mean energy in the Si (spectrum shape) ratio within band.
//!
//! `SRTC_REF_SLAB_HIST` overrides histories (default CI-sized).
#![cfg(feature = "geometry_3d")]

use std::path::{Path, PathBuf};

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::physics::{MaterialKind, ParticleKind, PhysicsTables};
use srtc_rs::validation::sphere_spectrum_dump::{slab_species_spectra, SlabSpeciesOptions};

const DATA_DIR: &str = "data/processed/jendl-5";

/// 20 000 until 2026-12-25, when single seeds of the 1 mm electron photon
/// intensity still ran 0.97–1.12.
fn ref_hist() -> usize {
    std::env::var("SRTC_REF_SLAB_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(400_000)
}

fn ref_dir(case: &str) -> PathBuf {
    Path::new("geant4/sphere_dose/reference").join(case)
}

/// (edep_mev_per_src, mean primary energy [MeV]) from a committed G4 slab reference
/// at `shield_mm`. Mean energy is tracklen-weighted over the primary species rows.
fn g4_reference(case: &str, primary: &str, shield_mm: f64) -> Option<(f64, f64)> {
    let dir = ref_dir(case);
    let dose_text = std::fs::read_to_string(dir.join("dose_depth.csv")).ok()?;
    let mut edep = None;
    for line in dose_text.lines().skip(1) {
        let f: Vec<&str> = line.split(',').collect();
        if f.len() > 3 && f[1].parse::<f64>().ok()? == shield_mm {
            edep = f[2].parse::<f64>().ok();
        }
    }
    let ttag = format!("{shield_mm}").replace('.', "p");
    let spec_path = dir.join(format!("spectrum_{ttag}mm.csv"));
    let spec_text = std::fs::read_to_string(&spec_path).ok()?;
    let (mut wsum, mut ewsum) = (0.0, 0.0);
    for line in spec_text.lines().skip(1) {
        let f: Vec<&str> = line.split(',').collect();
        if f.len() >= 5 && f[0] == primary {
            let e: f64 = f[3].parse().ok()?;
            let w: f64 = f[4].parse().ok()?;
            wsum += w;
            ewsum += e * w;
        }
    }
    Some((edep?, if wsum > 0.0 { ewsum / wsum } else { 0.0 }))
}

struct SlabBand {
    shield_mm: f64,
    /// SRTC/G4 Si-edep ratio band.
    edep: (f64, f64),
    /// SRTC/G4 primary mean-energy ratio band.
    emean: (f64, f64),
    /// Optional secondary-species intensity check: (species, lo, hi) on the
    /// SRTC/G4 integrated-tracklen ratio (γ from e⁻, n from p — coupled runner).
    secondary: Option<(&'static str, f64, f64)>,
}

/// Integrated G4 tracklen for `species` at `shield_mm` (same file as `g4_reference`).
fn g4_species_sum(case: &str, species: &str, shield_mm: f64) -> Option<f64> {
    let ttag = format!("{shield_mm}").replace('.', "p");
    let text =
        std::fs::read_to_string(ref_dir(case).join(format!("spectrum_{ttag}mm.csv"))).ok()?;
    let mut sum = 0.0;
    for line in text.lines().skip(1) {
        let f: Vec<&str> = line.split(',').collect();
        if f.len() >= 5 && f[0] == species {
            sum += f[4].parse::<f64>().unwrap_or(0.0);
        }
    }
    Some(sum)
}

fn assert_slab_bands(case: &str, particle: ParticleKind, e0_mev: f64, bands: &[SlabBand]) {
    let data = Path::new(DATA_DIR);
    if !data.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("multigroup libraries ({DATA_DIR}) unavailable"));
        return;
    }
    if !ref_dir(case).join("dose_depth.csv").is_file() {
        srtc_rs::testsupport::note_skip(&format!("Geant4 slab reference {case} unavailable"));
        return;
    }
    let mg = MultigroupData::load(data).expect("multigroup");
    let tables = PhysicsTables::load(data).expect("tables");
    let (primary_label, block) = match particle {
        ParticleKind::Electron => ("e-", "e-"),
        _ => ("proton", "proton"),
    };

    let mut failures = Vec::new();
    for band in bands {
        let (species, srtc_edep) = slab_species_spectra(
            e0_mev,
            band.shield_mm,
            particle,
            ref_hist(),
            &mg,
            &tables,
            MaterialKind::Al,
            &SlabSpeciesOptions {
                n_jobs: 16,
                seed: std::env::var("SRTC_SLAB_SEED")
                    .ok()
                    .and_then(|v| v.parse().ok())
                    .unwrap_or(9000),
                lateral_half_width_cm: None,
            },
        )
        .expect("SRTC slab run");
        let (g4_edep, g4_emean) = g4_reference(case, primary_label, band.shield_mm)
            .unwrap_or_else(|| panic!("missing G4 reference for {case} at {} mm", band.shield_mm));

        let spec = &species
            .iter()
            .find(|(l, _)| *l == block)
            .expect("primary block")
            .1;
        let (mut wsum, mut ewsum) = (0.0, 0.0);
        for (e, w) in spec {
            wsum += w;
            ewsum += e * w;
        }
        let srtc_emean = if wsum > 0.0 { ewsum / wsum } else { 0.0 };

        let edep_ratio = srtc_edep / g4_edep;
        let emean_ratio = if g4_emean > 0.0 {
            srtc_emean / g4_emean
        } else {
            f64::NAN
        };
        eprintln!(
            "{case} {:>5.1} mm: edep {:.4e}/{:.4e} (r {:.3}, band {:.2}-{:.2}) · Ē {:.3}/{:.3} MeV (r {:.3}, band {:.2}-{:.2})",
            band.shield_mm, srtc_edep, g4_edep, edep_ratio, band.edep.0, band.edep.1,
            srtc_emean, g4_emean, emean_ratio, band.emean.0, band.emean.1
        );
        srtc_rs::testsupport::record_comparison(
            &format!(
                "3D forward slab {case}, Si energy deposit behind {} mm Al, vs Geant4",
                band.shield_mm
            ),
            srtc_edep,
            g4_edep,
            band.edep.0,
            band.edep.1,
        );
        srtc_rs::testsupport::record_comparison(
            &format!(
                "3D forward slab {case}, mean energy behind {} mm Al, vs Geant4",
                band.shield_mm
            ),
            srtc_emean,
            g4_emean,
            band.emean.0,
            band.emean.1,
        );
        if !(band.edep.0..=band.edep.1).contains(&edep_ratio) {
            failures.push(format!(
                "{case} {} mm edep ratio {:.3} outside [{:.2},{:.2}]",
                band.shield_mm, edep_ratio, band.edep.0, band.edep.1
            ));
        }
        if !(band.emean.0..=band.emean.1).contains(&emean_ratio) {
            failures.push(format!(
                "{case} {} mm mean-energy ratio {:.3} outside [{:.2},{:.2}]",
                band.shield_mm, emean_ratio, band.emean.0, band.emean.1
            ));
        }
        if let Some((sp, lo, hi)) = band.secondary {
            // SRTC label "e-"/"gamma"/"proton"/"neutron"; tracklen cm → mm (×10).
            let srtc_sum: f64 = species
                .iter()
                .find(|(l, _)| *l == sp)
                .map(|(_, s)| s.iter().map(|(_, w)| w * 10.0).sum())
                .unwrap_or(0.0);
            let g4_sum = g4_species_sum(case, sp, band.shield_mm).unwrap_or(0.0);
            let r = if g4_sum > 0.0 {
                srtc_sum / g4_sum
            } else {
                f64::NAN
            };
            eprintln!(
                "{case} {:>5.1} mm {sp}: intensity SRTC/G4 = {:.3} (band {:.2}-{:.2})",
                band.shield_mm, r, lo, hi
            );
            srtc_rs::testsupport::record_ratio(
                &format!(
                    "3D forward slab {case}, {sp} intensity behind {} mm Al, vs Geant4",
                    band.shield_mm
                ),
                r,
                lo,
                hi,
            );
            if !(lo..=hi).contains(&r) {
                failures.push(format!(
                    "{case} {} mm {sp} intensity ratio {:.3} outside [{:.2},{:.2}]",
                    band.shield_mm, r, lo, hi
                ));
            }
        }
    }
    assert!(
        failures.is_empty(),
        "SRTC 3D forward slab drifted vs the Geant4 slab reference:\n{}",
        failures.join("\n")
    );
}

// Measured (60k-history dumps vs the committed refs, 2026-07-15):
//   p100 edep ratios: 1mm ~1.00 · 5mm 1.00 · 10mm 0.99 · 20mm 1.03 · 30mm 1.05
//   e5   edep ratios: 0.5mm ~— · 1mm 1.66 · 2mm 1.38 · 5mm 0.79 (known MG e⁻ deviation)
//
// Re-measured 2026-11-28 at the CI count (20 000 histories), 12 seeds
// (SRTC_SLAB_SEED 9000–9011); mean (sd):
//   p100  5 mm: edep 1.005 (0.022 — eleven seeds within 1%, one at 1.073: a
//               heavy tail from rare nuclear deposits) · Ē 0.967 (0.001)
//   p100 30 mm: edep 0.969 (0.005) · Ē 0.978 (0.001) · n intensity 1.556 (0.165)
//   e5    1 mm: edep 1.105 (0.002) · Ē 1.092 (0.001) · γ intensity 0.897 (0.034)
//   e5    5 mm: edep 1.084 (0.004) · Ē 1.019 (0.003)
// Bands are the measured value ± max(4σ, ~3%), except the noisy neutron and
// γ intensities, which get ±4σ.

#[test]
fn srtc_3d_slab_proton_100mev_matches_geant4() {
    assert_slab_bands(
        "slab_p100",
        ParticleKind::Proton,
        100.0,
        &[
            // Old bands 0.85–1.20 / 0.80–1.20 / 0.85–1.25 / 0.75–1.25 were
            // 10–200σ wide; neutron 1.0–2.4 sat 3.4σ below its mean.
            SlabBand {
                shield_mm: 5.0,
                edep: (0.90, 1.12),
                emean: (0.94, 1.00),
                secondary: None,
            },
            SlabBand {
                shield_mm: 30.0,
                edep: (0.92, 1.02),
                emean: (0.95, 1.01),
                secondary: Some(("neutron", 0.90, 2.25)),
            },
        ],
    );
}

#[test]
fn srtc_3d_slab_electron_5mev_pinned_vs_geant4() {
    // Pinned measured state (further drift fails).
    assert_slab_bands(
        "slab_e5",
        ParticleKind::Electron,
        5.0,
        &[
            // Re-banded 2026-07-17: the ESTAR stopping replacement (old table ~30%
            // above NIST at 1 MeV) IMPROVED the known-hot 1 mm electron edep from
            // ~1.4-1.5x to ~1.28x — band moved down accordingly.
            // γ re-banded 2026-07-26 (Phase-5 discrete brems DEFAULT ON): the
            // γ intensity ratio moved 0.7 → 1.088 — SRTC's transported photon
            // population now brackets G4 from above rather than sitting ~30%
            // low (units-immune γ:e⁻ probe reads 1.23; strategy doc P5).
            // Re-banded 2026-11-24 (ELECTRON_ADJOINT_CHMS_LOG.md M8–M9: brems
            // table fix, Molière+Mott CH-MS default on). Measured 1 mm edep
            // 1.108 · Ē 1.091 · γ 0.953; 5 mm edep 1.086 · Ē 1.011 — inside the
            // target bands below, which is why that test is no longer ignored.
            // Re-pinned 2026-11-28 on the 12-seed means above (was 0.90–1.30 /
            // 0.80–1.30 / γ 0.80–1.35 / 0.85–1.25 / 0.80–1.30; the γ floor sat
            // 2.9σ below its mean of 0.897).
            // edep re-pinned 2026-11-28 for the CSD-loss electron step dose
            // (`SRTC_E_DOSE_CSD_LOSS`, track.rs): the step dose was S(E_after)·ρ·ℓ
            // against a CSD step that lost S(E_before)·ρ·ℓ, so it over-counted
            // wherever S rises along the step (1.72× E0 for a 0.1 MeV electron
            // stopping in Al). Measured, seeds 1–4 (SRTC_SLAB_SEED): 1 mm
            // 1.040 / 1.030 / 1.018 / 1.019 (mean 1.027, sd 0.010); 5 mm 1.053 /
            // 1.041 / 1.029 / 1.053 (mean 1.044, sd 0.012) — was 1.105 / 1.084,
            // i.e. toward Geant4. Bands mean ± max(4σ, 5%). The per-seed scatter
            // is 5× the old one: the realised CSD loss carries the Landau
            // straggling that S·ℓ averaged away. Ē and γ unchanged (γ 0.88–0.95).
            SlabBand {
                shield_mm: 1.0,
                edep: (0.975, 1.08),
                emean: (1.06, 1.12),
                // γ re-pinned 2026-12-25 at 400 000 histories: 1.003 ± 0.013
                // (four seeds; 1.003 ± 0.005 before the angle fix of #38). The
                // old 0.75–1.05 was centred on a mean from before 2026-12.
                secondary: Some(("gamma", 0.93, 1.08)),
            },
            SlabBand {
                shield_mm: 5.0,
                edep: (0.99, 1.10),
                emean: (0.98, 1.06),
                secondary: None,
            },
        ],
    );
}

/// ACHIEVED 2026-11-24 (was 1.66× @1 mm, 0.79× @5 mm): un-ignored with the
/// brems-table fix and Molière+Mott CH-MS (ELECTRON_ADJOINT_CHMS_LOG.md M8).
#[test]
fn srtc_3d_slab_electron_5mev_target_vs_geant4() {
    assert_slab_bands(
        "slab_e5",
        ParticleKind::Electron,
        5.0,
        &[
            // Agreement bands: Geant4 ± 15% for the deposit and mean energy
            // (measured 1.02–1.11, σ ≤ 0.4%). The γ floor moved 0.80 → 0.75:
            // the intensity is 0.897 ± 0.034 over 12 seeds (2026-11-28), so 0.80
            // was 2.9σ and would flake.
            SlabBand {
                shield_mm: 1.0,
                edep: (0.85, 1.15),
                emean: (0.85, 1.15),
                secondary: Some(("gamma", 0.75, 1.25)),
            },
            SlabBand {
                shield_mm: 5.0,
                edep: (0.85, 1.15),
                emean: (0.85, 1.15),
                secondary: None,
            },
        ],
    );
}
