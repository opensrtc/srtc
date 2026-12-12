//! Reference-curve regression: SRTC 1D forward secondary-neutron production vs the
//! committed OLTARIS Fe solid-sphere centre flux (`li_flux3D.dat`).
//!
//! OLTARIS is the trusted p/n reference. The SRTC 1D forward drives the same AP9
//! boundary proton flux through Fe and tallies the transmitted neutron dΦ/dE; the
//! like-for-like metric is the **fast (>1 MeV) integral** (OLTARIS neutrons peak
//! near 0.06 MeV, below SRTC's 0.1 MeV transport floor, so >0.1 MeV is dominated
//! by the cut and is PINNED rather than targeted).
//!
//! Measured (compare-oltaris-neutron, 2026-07-15): fast ratio 0.74–0.78 at
//! 1–30 mm, 0.71–0.77 at 50–250 mm, 0.99 at 500 mm; >0.1 MeV degrades 0.76→0.16
//! with radius (moderation tail below the floor).
//!
//! Re-measured 2026-11-28, after the Geant4 p/n tables above 200 MeV, at the CI
//! count (1500 hist/bin) over four seeds; mean (sd): Fe 5 mm 0.827 (0.024),
//! Fe 50 mm 0.847 (0.005), W 5 mm 0.929 (0.026), W 20 mm 0.517 (0.008),
//! W 50 mm 0.392 (0.003). The bands below are those values ± max(4σ, 5%).
//! Tungsten re-measured 2026-12-02 with every isotope's proton evaluation:
//! 0.948 (0.019) / 0.553 (0.004) / 0.448 (0.005); iron unchanged within its
//! bands (Fe 5 mm 0.824 (0.023), 50 mm 0.860 (0.008)).
//!
//! `SRTC_REF_OLT_HIST` overrides histories/bin (default CI-sized);
//! `SRTC_REF_SEED=k` (default 1) shifts every seed by 1000·(k−1), for pinning
//! a band over seeds 1–4.
#![cfg(feature = "geometry_3d")]

use std::path::{Path, PathBuf};

use srtc_rs::io::{read_config, HistorySamplingMode};
use srtc_rs::physics::{MaterialKind, ParticleKind};
use srtc_rs::transport::{RunRequest, TransportEngine};
use srtc_rs::validation::oltaris_sphere_compare::{
    parse_taris_boundary_flux, parse_taris_neutron_flux,
};

/// Seed shift for `SRTC_REF_SEED=k`: 1000·(k−1); 0 by default, so seed 1 is
/// the run the bands were always read from.
fn seed_offset() -> u64 {
    std::env::var("SRTC_REF_SEED")
        .ok()
        .and_then(|v| v.parse::<u64>().ok())
        .map_or(0, |k| 1000 * k.saturating_sub(1))
}

const OLTARIS_FE: &str = "test_spectrums/OLTARIS/Fe_solid_spheres";
/// Tungsten spheres from the same OLTARIS export. Committed since the Fe set was
/// added and never compared against — secondary-neutron production is where a
/// high-Z shield differs most from iron, so leaving it ungated left the one case
/// the Fe test cannot speak for.
const OLTARIS_W: &str = "test_spectrums/OLTARIS/W_solid_spheres";
const CONFIG: &str = "examples/fwd_transport/oltaris_al_si.toml";
const DATA_HINT: &str = "data/processed/jendl-5";

fn ref_hist() -> u64 {
    std::env::var("SRTC_REF_OLT_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1_500)
}

/// Trapezoidal integral of (E, dΦ/dE) points above `thr` [MeV].
fn integrate_xy(xy: &[(f64, f64)], thr: f64) -> f64 {
    let pts: Vec<&(f64, f64)> = xy.iter().filter(|(e, _)| *e >= thr).collect();
    pts.windows(2)
        .map(|w| 0.5 * (w[0].1 + w[1].1) * (w[1].0 - w[0].0))
        .sum()
}

fn case_dir(radius_mm: u32) -> PathBuf {
    Path::new(OLTARIS_FE).join(format!("Fe_{radius_mm}mm_all_tables"))
}

/// The tungsten export names its cases with a decimal point written as `p`
/// (`W_1p0mm_all_tables`), and one of them is misspelled `aall` upstream — both
/// are matched by scanning rather than by reconstructing the name.
fn w_case_dir(radius_mm: u32) -> Option<PathBuf> {
    let root = Path::new(OLTARIS_W);
    let wanted = [
        format!("W_{radius_mm}mm_all_tables"),
        format!("W_{radius_mm}p0mm_all_tables"),
    ];
    std::fs::read_dir(root)
        .ok()?
        .flatten()
        .map(|e| e.path())
        .find(|p| {
            p.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| wanted.iter().any(|w| n == w))
        })
}

struct NeutronBand {
    radius_mm: u32,
    /// fast (>1 MeV) SRTC/OLTARIS integral ratio band.
    fast: (f64, f64),
}

fn assert_neutron_bands(bands: &[NeutronBand]) {
    if !Path::new(OLTARIS_FE).is_dir() {
        srtc_rs::testsupport::note_skip(&format!("{OLTARIS_FE} unavailable"));
        return;
    }
    if !Path::new(DATA_HINT).join("hadronic.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("physics libraries ({DATA_HINT}) unavailable"));
        return;
    }
    // Fe pointwise tables build on demand from raw ENDF. Skip only when neither
    // the pre-built marker covers Fe (271) nor the Fe evaluations are present —
    // CI's evaluation store holds iron (scripts/ci_data.sh) so it never skips.
    let marker =
        std::fs::read_to_string(Path::new(DATA_HINT).join("run_materials.txt")).unwrap_or_default();
    let fe_built = marker.split(',').any(|t| t.trim() == "271");
    let fe_endf = Path::new("data/reference/endf/jendl-5/photo/photo_026-Fe-0_2600.zip").is_file();
    if !fe_built && !fe_endf {
        srtc_rs::testsupport::note_skip(
            "Fe pointwise data unavailable (marker lacks 271, no Fe ENDF)",
        );
        return;
    }

    // Same recipe as `compare-oltaris-neutron`: AP9 boundary flux from the first
    // case, Fe shield, inline proton source.
    let bdy = case_dir(bands[0].radius_mm)
        .join("LIGHT_ION_TRANSPORT")
        .join("li_flux.dat");
    let boundary = parse_taris_boundary_flux(&bdy).expect("boundary flux");
    let mut cfg = read_config(Path::new(CONFIG)).expect("config");
    cfg.geometry.shield_material = MaterialKind::Iron;
    cfg.source.particle = ParticleKind::Proton;
    cfg.source.spectrum_csv = "inline".into();
    cfg.source.inline_spectrum = boundary;
    cfg.source.spectra.clear();
    let engine = TransportEngine::new(cfg).expect("engine");
    let density = MaterialKind::Iron.density_g_cm3();

    let mut failures = Vec::new();
    for (i, band) in bands.iter().enumerate() {
        let depth_g_cm2 = (band.radius_mm as f64 / 10.0) * density;
        let result = engine
            .run(RunRequest {
                shield_depth_g_cm2: depth_g_cm2,
                history_count: ref_hist(),
                sampling: HistorySamplingMode::FixedPerBin,
                seed: 1 + i as u64 + seed_offset(),
                debug: false,
            })
            .expect("1D forward run");
        let srtc: Vec<(f64, f64)> = result
            .spectrum_rows
            .iter()
            .filter(|r| r.particle == Some(ParticleKind::Neutron) && !r.hi_secondary)
            .filter(|r| r.bin_low_mev > 0.0 && r.bin_high_mev > r.bin_low_mev)
            .map(|r| {
                (
                    (r.bin_low_mev * r.bin_high_mev).sqrt(),
                    r.weighted_counts / (r.bin_high_mev - r.bin_low_mev),
                )
            })
            .collect();
        let f3 = case_dir(band.radius_mm)
            .join("LIGHT_ION_TRANSPORT")
            .join("li_flux3D.dat");
        let (olt_e, olt_f) = parse_taris_neutron_flux(&f3).expect("oltaris neutron flux");
        let olt: Vec<(f64, f64)> = olt_e.into_iter().zip(olt_f).collect();

        let ratio_fast = integrate_xy(&srtc, 1.0) / integrate_xy(&olt, 1.0).max(1e-30);
        eprintln!(
            "Fe {:>4} mm ({:.2} g/cm2): fast(>1MeV) SRTC/OLTARIS = {:.3} (band {:.2}-{:.2})",
            band.radius_mm, depth_g_cm2, ratio_fast, band.fast.0, band.fast.1
        );
        srtc_rs::testsupport::record_ratio(
            &format!(
                "1D secondary fast-neutron flux (>1 MeV), Fe sphere {} mm, vs OLTARIS",
                band.radius_mm
            ),
            ratio_fast,
            band.fast.0,
            band.fast.1,
        );
        if !(band.fast.0..=band.fast.1).contains(&ratio_fast) {
            failures.push(format!(
                "Fe {} mm: fast-neutron ratio {:.3} outside [{:.2},{:.2}]",
                band.radius_mm, ratio_fast, band.fast.0, band.fast.1
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "SRTC secondary-neutron production drifted vs OLTARIS:\n{}",
        failures.join("\n")
    );
}

/// Fast-neutron (>1 MeV) production through Fe: 0.827 ± 0.024 at 5 mm and
/// 0.847 ± 0.005 at 50 mm (four seeds, 2026-11-28; was ~0.75 at both). Pinned
/// at ± max(4σ, 5%); the old 0.55–1.05 / 0.50–1.00 were 10–50σ wide.
#[test]
fn srtc_1d_fast_neutron_production_matches_oltaris_fe() {
    assert_neutron_bands(&[
        NeutronBand {
            radius_mm: 5,
            fast: (0.73, 0.93),
        },
        NeutronBand {
            radius_mm: 50,
            fast: (0.80, 0.89),
        },
    ]);
}

/// Physics target: fast-neutron agreement to ±25% everywhere (currently ~0.75).
#[test]
#[ignore = "SRTC fast-neutron production ~0.75x OLTARIS at shallow-mid Fe depths; unignore when closed"]
fn srtc_1d_fast_neutron_production_target_oltaris_fe() {
    assert_neutron_bands(&[
        NeutronBand {
            radius_mm: 5,
            fast: (0.75, 1.25),
        },
        NeutronBand {
            radius_mm: 50,
            fast: (0.75, 1.25),
        },
    ]);
}

/// The same fast-neutron production check in **tungsten**, the material the Fe
/// case cannot speak for: secondary-neutron yield per g/cm² is where a high-Z
/// shield departs most from iron, and the OLTARIS W spheres have been committed
/// (and unused) since the Fe set landed.
///
/// Measured 2026-08-29: **0.716** at 9.65 g/cm², **0.363** at 38.60, **0.249** at
/// 96.50. With the Geant4 p/n tables above 200 MeV (2026-11-28) these rose to
/// **0.929 ± 0.026**, **0.517 ± 0.008** and **0.392 ± 0.003** (four seeds), and
/// with every tungsten isotope's proton evaluation (2026-12-02) to **0.948 ±
/// 0.019**, **0.553 ± 0.004** and **0.448 ± 0.005** —
/// the 20 mm point had climbed to within 5% of its old ceiling (0.55). Iron is essentially flat over the same span (0.754 → 0.734), and the
/// comparison is areal-matched — W at 20 mm is 38.60 g/cm² against Fe at 50 mm's
/// 39.37 — so this is **tungsten, not depth**: secondary fast-neutron production
/// in a high-Z shield falls away with thickness where iron holds. Bands are
/// pinned from those measurements; the physics target is the `#[ignore]`d test
/// below.
#[test]
fn srtc_1d_fast_neutron_production_matches_oltaris_tungsten() {
    if !Path::new(OLTARIS_W).is_dir() {
        srtc_rs::testsupport::note_skip(&format!("{OLTARIS_W} unavailable"));
        return;
    }
    if !Path::new(DATA_HINT).join("hadronic.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("physics libraries ({DATA_HINT}) unavailable"));
        return;
    }
    let Some(first) = w_case_dir(5) else {
        srtc_rs::testsupport::note_skip("no 5 mm tungsten OLTARIS case");
        return;
    };
    let boundary =
        match parse_taris_boundary_flux(&first.join("LIGHT_ION_TRANSPORT").join("li_flux.dat")) {
            Ok(b) => b,
            Err(e) => {
                srtc_rs::testsupport::note_skip(&format!(
                    "tungsten boundary flux unreadable ({e})"
                ));
                return;
            }
        };
    let mut cfg = read_config(Path::new(CONFIG)).expect("config");
    cfg.geometry.shield_material = MaterialKind::Tungsten;
    cfg.source.particle = ParticleKind::Proton;
    cfg.source.spectrum_csv = "inline".into();
    cfg.source.inline_spectrum = boundary;
    cfg.source.spectra.clear();
    let Ok(engine) = TransportEngine::new(cfg) else {
        srtc_rs::testsupport::note_skip("tungsten pointwise data unavailable");
        return;
    };
    let density = MaterialKind::Tungsten.density_g_cm3();

    let mut failures = Vec::new();
    // The target test re-runs this with the physics goal instead of the pins.
    let target = std::env::var("SRTC_OLTARIS_W_TARGET").is_ok();
    let bands: [(u32, f64, f64); 3] = if target {
        [(5, 0.75, 1.25), (20, 0.75, 1.25), (50, 0.75, 1.25)]
    } else {
        // Re-pinned 2026-12-02 at ± max(4σ, 5%) over SRTC_REF_SEED 1–4, after
        // the proton data became every tungsten isotope (was W-184 alone):
        // 0.948 (0.019) / 0.553 (0.004) / 0.448 (0.005). Were 0.82–1.04 /
        // 0.48–0.55 / 0.37–0.42 (2026-11-28), 0.55–1.05 / 0.25–0.55 /
        // 0.15–0.45 before that.
        [(5, 0.87, 1.03), (20, 0.525, 0.58), (50, 0.425, 0.47)]
    };
    for (i, (radius_mm, lo, hi)) in bands.iter().enumerate() {
        let Some(dir) = w_case_dir(*radius_mm) else {
            // A missing radius would otherwise drop its band without a word.
            srtc_rs::testsupport::note_skip(&format!(
                "{radius_mm} mm tungsten OLTARIS case missing under {OLTARIS_W}"
            ));
            continue;
        };
        let depth_g_cm2 = (*radius_mm as f64 / 10.0) * density;
        let result = engine
            .run(RunRequest {
                shield_depth_g_cm2: depth_g_cm2,
                history_count: ref_hist(),
                sampling: HistorySamplingMode::FixedPerBin,
                seed: 101 + i as u64 + seed_offset(),
                debug: false,
            })
            .expect("1D forward run");
        let srtc: Vec<(f64, f64)> = result
            .spectrum_rows
            .iter()
            .filter(|r| r.particle == Some(ParticleKind::Neutron) && !r.hi_secondary)
            .filter(|r| r.bin_low_mev > 0.0 && r.bin_high_mev > r.bin_low_mev)
            .map(|r| {
                (
                    (r.bin_low_mev * r.bin_high_mev).sqrt(),
                    r.weighted_counts / (r.bin_high_mev - r.bin_low_mev),
                )
            })
            .collect();
        let Ok((olt_e, olt_f)) =
            parse_taris_neutron_flux(&dir.join("LIGHT_ION_TRANSPORT").join("li_flux3D.dat"))
        else {
            srtc_rs::testsupport::note_skip(&format!(
                "{radius_mm} mm: tungsten neutron flux unreadable"
            ));
            continue;
        };
        let olt: Vec<(f64, f64)> = olt_e.into_iter().zip(olt_f).collect();
        let ratio_fast = integrate_xy(&srtc, 1.0) / integrate_xy(&olt, 1.0).max(1e-30);
        eprintln!(
            "W {radius_mm:>4} mm ({depth_g_cm2:.2} g/cm2): fast(>1MeV) SRTC/OLTARIS = {ratio_fast:.3} (band {lo:.2}-{hi:.2})"
        );
        srtc_rs::testsupport::record_ratio(
            &format!(
                "1D secondary fast-neutron flux (>1 MeV), W sphere {radius_mm} mm, vs OLTARIS"
            ),
            ratio_fast,
            *lo,
            *hi,
        );
        if !(*lo..=*hi).contains(&ratio_fast) {
            failures.push(format!(
                "W {radius_mm} mm: fast-neutron ratio {ratio_fast:.3} outside [{lo:.2},{hi:.2}]"
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "SRTC secondary-neutron production drifted vs OLTARIS (tungsten):\n{}",
        failures.join("\n")
    );
}

/// Physics target for the tungsten arm: the same ±25% agreement the iron test
/// aims at. Currently 0.72 / 0.36 / 0.25 with depth, so this stays ignored until
/// the high-Z secondary-neutron falloff is understood.
#[test]
#[ignore = "SRTC fast-neutron production falls to 0.25x OLTARIS in deep tungsten; unignore when closed"]
fn srtc_1d_fast_neutron_production_target_oltaris_tungsten() {
    if !Path::new(OLTARIS_W).is_dir() {
        srtc_rs::testsupport::note_skip(&format!("{OLTARIS_W} unavailable"));
        return;
    }
    // Same harness, target bands. Kept as a separate test so the pinned one above
    // stays green and this one flips when the physics closes.
    std::env::set_var("SRTC_OLTARIS_W_TARGET", "1");
    srtc_1d_fast_neutron_production_matches_oltaris_tungsten();
}
