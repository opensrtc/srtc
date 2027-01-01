//! Per-species flux and spectral SHAPE behind Geant4's slabs, across Z.
//!
//! `reference_slab_spectra` gates the Si energy deposit and the primary's mean
//! energy behind the aluminium slabs. This adds, for every species Geant4
//! scored, the track-length flux (SRTC ÷ Geant4) and the Kolmogorov distance
//! between the two normalised cumulative spectra — and extends the electron
//! case from aluminium to iron (Z = 26) and tungsten (Z = 74):
//!
//! | case | beam | shield | depths |
//! |---|---|---|---|
//! | `slab_e5` | 5 MeV e⁻ | Al | 0.5, 1, 2, 5 mm |
//! | `slab_e5_fe` | 5 MeV e⁻ | Fe | 1 mm |
//! | `slab_e5_w` | 5 MeV e⁻ | W | 0.5 mm |
//! | `slab_p100` | 100 MeV p | Al | 1, 5, 10, 20, 30 mm |
//!
//! Geometry (both codes): normal-incidence pencil on the shield [0, T], a
//! 0.2 mm Si layer behind it; Geant4 `sphere_dose` `GEOMETRY=box`
//! (FTFP_BERT_EMZ, 2e5–3e6 events; command in each CSV header). Track length
//! per source in both, so the flux ratio is absolute.
//!
//! Bands (`band`): measured 2026-12-06 on library 3aa187c9f73a6b3a at 40 000
//! histories (since 2026-12-25 1M for protons, 200 000 for electrons). Electrons agree across Z (flux within 8%, KS ≤ 0.055) and are
//! gated; the 100 MeV proton beam's secondary neutrons (1.38–1.61×) and photons
//! (0.66–0.82×) are labelled pins.
#![cfg(feature = "geometry_3d")]

use std::collections::HashMap;
use std::path::Path;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::physics::{MaterialKind, ParticleKind, PhysicsTables};
use srtc_rs::validation::sphere_spectrum_dump::{slab_species_spectra, SlabSpeciesOptions};

const DATA_DIR: &str = "data/processed/jendl-5";
const REF: &str = "geant4/sphere_dose/reference";

struct Case {
    dir: &'static str,
    particle: ParticleKind,
    e0: f64,
    material: MaterialKind,
    depths: &'static [f64],
    species: &'static [&'static str],
}

const CASES: &[Case] = &[
    Case {
        dir: "slab_e5",
        particle: ParticleKind::Electron,
        e0: 5.0,
        material: MaterialKind::Al,
        depths: &[0.5, 1.0, 2.0, 5.0],
        species: &["e-", "gamma"],
    },
    Case {
        dir: "slab_e5_fe",
        particle: ParticleKind::Electron,
        e0: 5.0,
        material: MaterialKind::Iron,
        depths: &[1.0],
        species: &["e-", "gamma"],
    },
    Case {
        dir: "slab_e5_w",
        particle: ParticleKind::Electron,
        e0: 5.0,
        material: MaterialKind::Tungsten,
        depths: &[0.5],
        species: &["e-", "gamma"],
    },
    Case {
        dir: "slab_p100",
        particle: ParticleKind::Proton,
        e0: 100.0,
        material: MaterialKind::Al,
        depths: &[1.0, 5.0, 10.0, 20.0, 30.0],
        species: &["proton", "neutron", "gamma"],
    },
];

/// Protons need the histories: at 40 000 their secondary neutrons and photons
/// moved ±15% and their KS ±0.07 from seed to seed (2026-12-25).
fn histories(case: &Case) -> usize {
    std::env::var("SRTC_SLAB_SHAPE_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(if case.particle == ParticleKind::Proton {
            1_000_000
        } else {
            200_000
        })
}

fn seed() -> u64 {
    std::env::var("SRTC_SLAB_SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(9000)
}

fn tag(mm: f64) -> String {
    format!("{mm}").replace('.', "p")
}

/// Geant4 slab spectrum: species → [(e_lo, e_hi, track length mm/src)].
fn g4_spectrum(dir: &str, mm: f64) -> HashMap<String, Vec<(f64, f64, f64)>> {
    let path = format!("{REF}/{dir}/spectrum_{}mm.csv", tag(mm));
    let text = std::fs::read_to_string(&path).unwrap_or_else(|_| panic!("{path}"));
    let mut out: HashMap<String, Vec<(f64, f64, f64)>> = HashMap::new();
    for line in text.lines().filter(|l| !l.starts_with('#')).skip(1) {
        let c: Vec<&str> = line.split(',').collect();
        out.entry(c[0].to_string()).or_default().push((
            c[1].parse().unwrap(),
            c[2].parse().unwrap(),
            c[4].parse().unwrap(),
        ));
    }
    out
}

/// SRTC (group mid energy, track length cm/src) onto Geant4's bins, in mm/src.
/// A group whose midpoint sits just above Geant4's 100 MeV top edge (the
/// transmitted 100 MeV proton line, ~99.5 MeV behind 1 mm) belongs in the top
/// bin, not outside the comparison.
fn on_g4_bins(srtc: &[(f64, f64)], bins: &[(f64, f64, f64)]) -> Vec<f64> {
    let mut out = vec![0.0; bins.len()];
    let top = bins.last().map_or(0.0, |b| b.1);
    for &(e, w) in srtc {
        let j = bins
            .iter()
            .position(|b| e >= b.0 && e < b.1)
            .or_else(|| (e >= top && e < 1.25 * top).then(|| bins.len() - 1));
        if let Some(j) = j {
            out[j] += w * 10.0;
        }
    }
    out
}

/// Kolmogorov distance of the normalised cumulatives on every third bin.
fn ks_distance(a: &[f64], b: &[f64]) -> f64 {
    let merge = |v: &[f64]| -> Vec<f64> { v.chunks(3).map(|c| c.iter().sum()).collect() };
    let (a, b) = (merge(a), merge(b));
    let (ta, tb): (f64, f64) = (a.iter().sum(), b.iter().sum());
    if ta <= 0.0 || tb <= 0.0 {
        return 1.0;
    }
    let (mut ca, mut cb, mut d) = (0.0, 0.0, 0.0f64);
    for (x, y) in a.iter().zip(&b) {
        ca += x / ta;
        cb += y / tb;
        d = d.max((ca - cb).abs());
    }
    d
}

/// (lo, hi, kind) for a row, or None when it is not gated.
fn band(dir: &str, mm: f64, what: &str) -> Option<(f64, f64, &'static str)> {
    let gate = |lo, hi| Some((lo, hi, "gate"));
    let pin = |lo, hi| Some((lo, hi, "PINNED"));
    match (dir, what) {
        // 5 MeV electrons, Al / Fe / W: measured e⁻ flux 0.92–1.04, γ flux
        // 0.96–1.08, every KS ≤ 0.055.
        (d, "e- flux") if d.starts_with("slab_e5") => gate(0.85, 1.12),
        (d, "gamma flux") if d.starts_with("slab_e5") => gate(0.88, 1.15),
        (d, w) if d.starts_with("slab_e5") && w.ends_with(" ks") => gate(0.0, 0.08),
        // 100 MeV protons: the transmitted beam (0.986–0.996). Its KS is not
        // gated — a narrow line straddling two bins reads as a shape error;
        // `reference_slab_spectra` gates its mean energy instead.
        ("slab_p100", "proton flux") => gate(0.95, 1.03),
        // Secondary neutrons read 1.475 / 1.609 / 1.467 / 1.382 of Geant4 at 5 /
        // 10 / 20 / 30 mm (seeds 9000–9002, 2026-12-31, in the reference's 200 mm
        // wide slab; sd 0.01–0.03), pinned ± 10%. The excess is the one
        // `reference_slab_spectra` already pins at 30 mm (OLTARIS reads SRTC's
        // proton-induced neutrons LOW in Fe and W, so the references disagree
        // on the sign). The 1 mm row is a few hundred Geant4 neutrons.
        ("slab_p100", "neutron flux") if mm == 5.0 => pin(1.33, 1.62),
        ("slab_p100", "neutron flux") if mm == 10.0 => pin(1.45, 1.77),
        ("slab_p100", "neutron flux") if mm == 20.0 => pin(1.32, 1.61),
        ("slab_p100", "neutron flux") if mm == 30.0 => pin(1.24, 1.52),
        ("slab_p100", "neutron ks") => gate(0.0, 0.25),
        // Secondary photons, same runs: 0.815 / 0.742 / 0.685 / 0.657, pinned
        // ± 10% from 10 mm on.
        // At 5 mm a few photons crossing the Si at grazing angles carry a long
        // tail even at 1M histories: twelve seeds (2026-12-25) read
        // 0.80 ± 0.04 before the angle fix of #38 and 0.86 ± 0.10 after, with
        // singles to 1.11. The deeper rows scatter by 0.01–0.03.
        ("slab_p100", "gamma flux") if mm == 5.0 => pin(0.65, 1.20),
        ("slab_p100", "gamma flux") if mm == 10.0 => pin(0.665, 0.82),
        ("slab_p100", "gamma flux") if mm == 20.0 => pin(0.615, 0.755),
        ("slab_p100", "gamma flux") if mm == 30.0 => pin(0.59, 0.725),
        ("slab_p100", "gamma ks") if mm >= 5.0 => gate(0.0, 0.25),
        _ => None,
    }
}

fn run_case(dir: &str) {
    let data = Path::new(DATA_DIR);
    if !data.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("multigroup data unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("multigroup");
    let tables = PhysicsTables::load(data).expect("tables");
    let case = CASES.iter().find(|c| c.dir == dir).expect("case");
    let mut failures = Vec::new();
    for &mm in case.depths {
        let (species, _edep) = slab_species_spectra(
            case.e0,
            mm,
            case.particle,
            histories(case),
            &mg,
            &tables,
            case.material,
            &SlabSpeciesOptions {
                n_jobs: 16,
                seed: seed(),
                lateral_half_width_cm: Some(10.0),
            },
        )
        .expect("SRTC slab run");
        let g4 = g4_spectrum(dir, mm);
        for &sp in case.species {
            let bins = g4
                .get(sp)
                .unwrap_or_else(|| panic!("{dir} {mm} mm: no Geant4 {sp}"));
            let srtc = species
                .iter()
                .find(|(l, _)| *l == sp)
                .map(|(_, v)| v.clone())
                .unwrap_or_default();
            let s = on_g4_bins(&srtc, bins);
            let g: Vec<f64> = bins.iter().map(|b| b.2).collect();
            let (ts, tg): (f64, f64) = (s.iter().sum(), g.iter().sum());
            let ks = ks_distance(&s, &g);
            println!(
                "{dir:<11} {mm:>4} mm {sp:<8} flux SRTC {ts:.4e} G4 {tg:.4e} ratio {:.3}  KS {ks:.3}",
                ts / tg
            );
            for (what, value) in [(format!("{sp} flux"), ts / tg), (format!("{sp} ks"), ks)] {
                let Some((lo, hi, kind)) = band(dir, mm, &what) else {
                    continue;
                };
                let (lo, hi) = srtc_rs::testsupport::record_ratio(
                    &format!("Geant4 slab {dir} {mm} mm: {what} [{kind}]"),
                    value,
                    lo,
                    hi,
                );
                if !(lo..=hi).contains(&value) {
                    failures.push(format!(
                        "{mm} mm {what}: {value:.3} outside [{lo}, {hi}] ({kind})"
                    ));
                }
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{dir} vs Geant4:\n  {}",
        failures.join("\n  ")
    );
}

#[test]
fn electron_5_mev_species_behind_aluminium_match_geant4() {
    run_case("slab_e5");
}

#[test]
fn electron_5_mev_species_behind_iron_match_geant4() {
    run_case("slab_e5_fe");
}

#[test]
fn electron_5_mev_species_behind_tungsten_match_geant4() {
    run_case("slab_e5_w");
}

#[test]
fn proton_100_mev_species_behind_aluminium_match_geant4() {
    run_case("slab_p100");
}
