//! The 1D electron step's collision/bremsstrahlung split against NIST ESTAR.
//!
//! `bremsstrahlung::split_continuous_loss` divides each step's continuous loss by
//! `PhysicsTables::electron_radiative_fraction`: the material's own radiative
//! stopping (`em_stopping.h5` `<id>/electron_radiative`, the weight-fraction sum
//! of its elements' Seltzer–Berger tables) over its total. Until 2026-12-02 it
//! was Rossi's "800 rule" `(Z+1.2)·E/800` at the atom-averaged Z: +22% in Al at
//! 1 MeV, −53% in W at 0.1 MeV, and −36% in water at 10 MeV (mean Z 3.3, where
//! bremsstrahlung goes as Σ wᵢ Zᵢ²/Aᵢ).
//!
//! Reference: NIST ESTAR radiative / total for Al, Si, Fe, W
//! (`data/fixtures/estar_electron_stopping.csv`, the same file
//! `estar_stopping_check` reads).

use srtc_rs::physics::{MaterialKind, PhysicsTables};
use std::path::Path;

const ESTAR: &str = "data/fixtures/estar_electron_stopping.csv";

fn data_dir() -> String {
    std::env::var("SRTC_DATA_DIR").unwrap_or_else(|_| "data/processed/jendl-5".into())
}

/// `(material, E [MeV]) -> radiative / total` from the ESTAR fixture.
fn estar_fraction() -> Vec<(String, f64, f64)> {
    let text = std::fs::read_to_string(ESTAR).expect("committed ESTAR reference");
    text.lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with("material") && !l.trim().is_empty())
        .map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            let e: f64 = f[1].parse().unwrap();
            let rad: f64 = f[3].parse().unwrap();
            let total: f64 = f[4].parse().unwrap();
            (f[0].to_string(), e, rad / total)
        })
        .collect()
}

#[test]
fn radiative_fraction_matches_estar() {
    let dir = data_dir();
    if !Path::new(&dir).join("em_stopping.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("physics library ({dir}) unavailable"));
        return;
    }
    let tables = PhysicsTables::load(&dir).expect("physics tables load");
    let material = |name: &str| match name {
        "Al" => MaterialKind::Al,
        "Si" => MaterialKind::Si,
        "Fe" => MaterialKind::Iron,
        "W" => MaterialKind::Tungsten,
        other => panic!("unexpected ESTAR material {other}"),
    };
    // 25 keV – 1 GeV. Below that the radiative share is under 0.5% even in W,
    // and the denominator decides the ratio: tungsten reads 0.94–0.98 of ESTAR at
    // 10–20 keV because Geant4's collision stopping (the library's total) and
    // ESTAR's differ there by their low-energy shell corrections, not because the
    // radiative curve does (measured 2026-12-02; every other point is within 2%).
    const LO: f64 = 0.97;
    const HI: f64 = 1.03;
    let mut worst = (0.0f64, String::new());
    let mut checked = 0;
    for (name, e, reference) in estar_fraction() {
        if !(0.025..=1000.0).contains(&e) {
            continue;
        }
        let got = tables
            .electron_radiative_fraction(material(&name), e)
            .unwrap_or_else(|| panic!("no radiative stopping for {name} in {dir}"));
        let ratio = got / reference;
        checked += 1;
        if (ratio - 1.0).abs() > worst.0 {
            worst = ((ratio - 1.0).abs(), format!("{name} {e} MeV: {ratio:.4}"));
        }
        assert!(
            (LO..=HI).contains(&ratio),
            "{name} at {e} MeV: radiative share {got:.5} vs ESTAR {reference:.5} ({ratio:.4})"
        );
    }
    assert!(checked > 100, "only {checked} ESTAR points checked");
    eprintln!(
        "radiative share vs ESTAR, worst: {} ({checked} points)",
        worst.1
    );
    for name in ["Al", "W"] {
        for e in [0.1, 1.0, 10.0] {
            let (_, _, r) = estar_fraction()
                .into_iter()
                .find(|(n, x, _)| n == name && (x - e).abs() < 1e-9)
                .expect("ESTAR point");
            let got = tables
                .electron_radiative_fraction(material(name), e)
                .unwrap();
            let (lo, hi) = srtc_rs::testsupport::record_ratio(
                &format!("{name} electron radiative share at {e} MeV, vs NIST ESTAR"),
                got / r,
                LO,
                HI,
            );
            assert!((lo..=hi).contains(&(got / r)), "{name} {e} MeV");
        }
    }
}

/// A compound's radiative stopping is the weight-fraction sum of its elements'
/// (what ESTAR does), so water's share must sit well above what any single
/// mean-Z estimate gives: H (Z=1) and O (Z=8) by weight, not Z̄ = 3.3.
#[test]
fn water_radiative_share_is_additive_not_mean_z() {
    let dir = data_dir();
    if !Path::new(&dir).join("em_stopping.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("physics library ({dir}) unavailable"));
        return;
    }
    let tables = PhysicsTables::load(&dir).expect("physics tables load");
    let water = MaterialKind::Water;
    let got = tables
        .electron_radiative_fraction(water, 10.0)
        .expect("water radiative stopping");
    // ESTAR water (liquid) at 10 MeV: collision 1.968, radiative 0.1832
    // MeV cm²/g -> 0.0852. The 800 rule at Z̄ = 3.33 gave 0.0536.
    let reference = 0.1832 / (1.968 + 0.1832);
    let ratio = got / reference;
    let (lo, hi) = srtc_rs::testsupport::record_ratio(
        "water electron radiative share at 10 MeV, vs NIST ESTAR",
        ratio,
        0.97,
        1.03,
    );
    assert!(
        (lo..=hi).contains(&ratio),
        "water radiative share at 10 MeV {got:.5} vs ESTAR {reference:.5} ({ratio:.4})"
    );
}
