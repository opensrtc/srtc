//! Electron forward backscatter / over-diffusion measurement.
//!
//! A mono electron pencil beam normally incident on an Al slab. The physical
//! backscatter coefficient η for ~0.5–2 MeV e⁻ on Al is ~5–10 %; the multigroup
//! within-group elastic scatter is isotropic (`mgxs.rs` `sample_mu_from_transfer`
//! from==to), which over-produces backscatter (~45 % reported). This measures η for
//! the available angular models so the fix can be gated on η → ~5–10 %.
//!   cargo test --release --features geometry_3d --test electron_backscatter -- --nocapture

#![cfg(feature = "geometry_3d")]

use std::path::Path;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::physics::PhysicsTables;
use srtc_rs::validation::electron_range_diag::electron_range_in_al;

/// The tests in this file mutate process env vars (SRTC_E_CHMS, SRTC_E_MSC_*)
/// that transport reads; the default test harness runs them in PARALLEL
/// threads, so without serialization one test's set_var leaks into another's
/// transport (observed: production_electron_backscatter_is_physical failing
/// in batch runs while green solo). Serialize all four through one mutex.
static ENV_LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());

/// REGRESSION (would have caught the diagnostic-artifact defect): the **production**
/// electron forward config — operator-split CSD (`matrix_csd=false`, energy loss every
/// step) — must give near-physical backscatter and let electrons range out. The whole
/// "over-diffusion η≈0.46" thread came from measuring the wrong (`matrix_csd=true`)
/// config, which decouples energy loss from scattering on CH-MS soft-only steps. This
/// asserts the production config directly, so that mistake can't recur silently.
#[test]
fn production_electron_backscatter_is_physical() {
    let _env_guard = ENV_LOCK.lock().unwrap_or_else(|p| p.into_inner());
    let dir_s = std::env::var("SRTC_MG_DIR").unwrap_or_else(|_| "data/processed/jendl-5".into());
    let dir = Path::new(&dir_s);
    if !dir.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: multigroup unavailable at {dir_s}");
        return;
    }
    let mg = MultigroupData::load(dir).expect("mg");
    let tables = PhysicsTables::load(dir).expect("tables");
    // Ensure production angular model: whatever CH-MS the engine defaults to, no override.
    std::env::remove_var("SRTC_E_CHMS");
    std::env::remove_var("SRTC_E_MSC_GS");
    let n = 4000usize;
    // Per-energy η bands. Measured 2026-11-28 (Molière+Mott CH-MS, the
    // production default since 2026-11-24): η = 0.091 at 1 MeV and 0.055 at
    // 2 MeV — in line with the measured Al backscatter (Tabata: ~0.09 / ~0.06),
    // and binomial σ = sqrt(η(1−η)/n) = 0.0045 / 0.0036. The old shared band
    // [0.05, 0.30] was written when production read 0.19–0.21: its floor sat
    // 1.4σ under the 2 MeV value and its ceiling 60σ over both. These are ±~5σ
    // and still exclude the 0.46 matrix-CSD artifact by a wide margin.
    for &(e0, eta_lo, eta_hi) in &[(1.0f64, 0.07, 0.115), (2.0, 0.037, 0.075)] {
        // matrix_csd=false ⇒ operator-split CSD (production): energy loss on every step.
        let s = electron_range_in_al(e0, false, n, 1.0, &mg, &tables).expect("range");
        let eta = s.backscatter as f64 / s.n_histories.max(1) as f64;
        let stop = s.stop_in_al as f64 / s.n_histories.max(1) as f64;
        eprintln!("{e0:.1} MeV: η={eta:.3}, stop%={:.0}%", stop * 100.0);
        // The matrix_csd=true artifact was 0.46 (caught by the ceiling); the
        // floor rules out the "too straight" failure.
        let (eta_lo, eta_hi) = srtc_rs::testsupport::record_ratio(
            &format!("{e0} MeV electrons on Al, backscattered fraction"),
            eta,
            eta_lo,
            eta_hi,
        );
        assert!(
            (eta_lo..=eta_hi).contains(&eta),
            "{e0} MeV production backscatter η={eta} outside [{eta_lo}, {eta_hi}] \
             (was the 0.46 diagnostic-config artifact regression?)"
        );
        // Electrons MUST range out in a 10 mm slab (range ≪ 10 mm): the artifact left
        // stop% ≈ few % (electrons wandering at full energy).
        assert!(
            stop > 0.5,
            "{e0} MeV stop% = {:.0}% too low — electrons not ranging out (energy loss \
             decoupled from scattering?)",
            stop * 100.0
        );
    }
}

#[test]
#[ignore = "diagnostic: prints η, no assertions (gate: production_electron_backscatter_is_physical)"]
fn electron_backscatter_coefficient() {
    let _env_guard = ENV_LOCK.lock().unwrap_or_else(|p| p.into_inner());
    let dir_s = std::env::var("SRTC_MG_DIR").unwrap_or_else(|_| "data/processed/jendl-5".into());
    let dir = Path::new(&dir_s);
    if !dir.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: multigroup unavailable at {dir_s}");
        return;
    }
    let mg = MultigroupData::load(dir).expect("mg");
    let tables = PhysicsTables::load(dir).expect("tables");
    let n = 5000usize;
    let al_cm = 1.0; // thick vs range so backscatter is the only exit at z<0

    // The angular model is selected by env inside the tracker (SRTC_E_CHMS); the
    // caller sets it before each call. matrix_csd=true (correct range) so the
    // electron actually ranges out and backscatter is well-defined.
    let cases = [("isotropic (baseline)", "0"), ("CH-MS soft-deflect", "1")];
    eprintln!("\n# Electron backscatter coefficient η (Al slab, matrix CSD)  [{dir_s}]");
    eprintln!("physical η(Al, ~1 MeV) ≈ 0.05–0.10\n");
    eprintln!(
        "{:>22} | {:>7} | {:>7} {:>7} {:>7}",
        "model", "E_MeV", "η", "stop%", "backsc"
    );
    // matrix_csd=true (default) uses the matrix CSDA (operator-split CSD OFF) → on CH-MS
    // soft-only steps the electron deflects but loses NO energy (decoupled). Set
    // SRTC_BSC_MATRIX_CSD=0 to use operator-split CSD (energy loss EVERY step, coupled) —
    // the production config; tests whether the decoupling inflates η.
    let matrix_csd = std::env::var("SRTC_BSC_MATRIX_CSD")
        .map(|v| v != "0")
        .unwrap_or(true);
    eprintln!("(matrix_csd={matrix_csd}: false = operator-split, energy loss every step)\n");
    for (label, chms) in cases {
        std::env::set_var("SRTC_E_CHMS", chms);
        for &e0 in &[0.5f64, 1.0, 2.0] {
            let s = electron_range_in_al(e0, matrix_csd, n, al_cm, &mg, &tables).unwrap();
            let eta = s.backscatter as f64 / s.n_histories.max(1) as f64;
            let stop = s.stop_in_al as f64 / s.n_histories.max(1) as f64;
            eprintln!(
                "{:>22} | {:>7.2} | {:>7.3} {:>6.1}% {:>7}",
                label,
                e0,
                eta,
                stop * 100.0,
                s.backscatter
            );
        }
    }
    std::env::remove_var("SRTC_E_CHMS");
}

/// Isolate which CH-MS channel over-produces backscatter: sweep the hard-tail rate
/// and the soft-angle transport XS independently (1 MeV e⁻).
#[test]
#[ignore = "diagnostic: prints η per MSC channel, no assertions"]
fn electron_msc_channel_isolation() {
    let _env_guard = ENV_LOCK.lock().unwrap_or_else(|p| p.into_inner());
    let dir_s = std::env::var("SRTC_MG_DIR").unwrap_or_else(|_| "data/processed/jendl-5".into());
    let dir = Path::new(&dir_s);
    if !dir.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: multigroup unavailable");
        return;
    }
    let mg = MultigroupData::load(dir).expect("mg");
    let tables = PhysicsTables::load(dir).expect("tables");
    let n = 5000usize;
    let e0 = 1.0f64;

    std::env::set_var("SRTC_E_CHMS", "1"); // neutralizes matrix scatter; msc carries angle
    eprintln!("\n# CH-MS channel isolation (1 MeV e⁻, Al), η vs (hard,soft) scale");
    eprintln!("{:>6} {:>6} | {:>7} {:>7}", "hard", "soft", "η", "stop%");
    for (h, s) in [
        ("0", "0"),
        ("1", "0"),
        ("0", "1"),
        ("1", "1"),
        ("1", "0.3"),
        ("0.3", "1"),
    ] {
        std::env::set_var("SRTC_E_MSC_HARD_SCALE", h);
        std::env::set_var("SRTC_E_MSC_SOFT_SCALE", s);
        let r = electron_range_in_al(e0, true, n, 1.0, &mg, &tables).unwrap();
        let eta = r.backscatter as f64 / r.n_histories.max(1) as f64;
        let stop = r.stop_in_al as f64 / r.n_histories.max(1) as f64;
        eprintln!("{:>6} {:>6} | {:>7.3} {:>6.1}%", h, s, eta, stop * 100.0);
    }
    for v in [
        "SRTC_E_CHMS",
        "SRTC_E_MSC_HARD_SCALE",
        "SRTC_E_MSC_SOFT_SCALE",
    ] {
        std::env::remove_var(v);
    }
    eprintln!("(hard=0,soft=0 = neutralized matrix + no msc = ~straight. Target η ≈ 0.10–0.15.)");
}

/// Calibration sweep: scale BOTH MS channels together and find the overall strength
/// where η matches the physical Al backscatter (~0.10–0.15), then check that the
/// forward dose-depth is still reasonable at that setting.
#[test]
#[ignore = "diagnostic: prints η and dose vs MSC scale, no assertions"]
fn electron_msc_overall_scale_calibration() {
    let _env_guard = ENV_LOCK.lock().unwrap_or_else(|p| p.into_inner());
    use srtc_rs::validation::electron_range_diag::slab_depth_dose_per_electron;
    let dir_s = std::env::var("SRTC_MG_DIR").unwrap_or_else(|_| "data/processed/jendl-5".into());
    let dir = Path::new(&dir_s);
    if !dir.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: multigroup unavailable");
        return;
    }
    let mg = MultigroupData::load(dir).expect("mg");
    let tables = PhysicsTables::load(dir).expect("tables");
    let e0 = 1.0f64;

    std::env::set_var("SRTC_E_CHMS", "1");
    eprintln!("\n# Overall MS-scale calibration (1 MeV e⁻, Al). Physical η ≈ 0.10–0.15");
    eprintln!(
        "{:>7} | {:>6} | {:>16} {:>16} {:>16}",
        "MSscale", "η", "dose@0.3mm", "dose@0.7mm", "d.7/d.3"
    );
    for s in ["0.05", "0.1", "0.2", "0.4", "1.0"] {
        std::env::set_var("SRTC_E_MSC_HARD_SCALE", s);
        std::env::set_var("SRTC_E_MSC_SOFT_SCALE", s);
        let r = electron_range_in_al(e0, true, 5000, 1.0, &mg, &tables).unwrap();
        let eta = r.backscatter as f64 / r.n_histories.max(1) as f64;
        let d3 = slab_depth_dose_per_electron(e0, 0.03, 0.01, 4000, &mg, &tables).unwrap();
        let d7 = slab_depth_dose_per_electron(e0, 0.07, 0.01, 4000, &mg, &tables).unwrap();
        let ratio = if d3 > 0.0 { d7 / d3 } else { f64::NAN };
        eprintln!(
            "{:>7} | {:>6.3} | {:>16.4e} {:>16.4e} {:>16.3}",
            s, eta, d3, d7, ratio
        );
    }
    for v in [
        "SRTC_E_CHMS",
        "SRTC_E_MSC_HARD_SCALE",
        "SRTC_E_MSC_SOFT_SCALE",
    ] {
        std::env::remove_var(v);
    }
}
