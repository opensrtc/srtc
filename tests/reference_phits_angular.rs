//! Secondary emission angle against PHITS, by particle, energy and target Z.
//!
//! References: `tests/comparisons/angular_phits/<target>_<beam>/` — a pencil
//! beam onto a 5 cm long, 3 cm radius aluminium (Z = 13) or tungsten (Z = 74)
//! cylinder, with void 3 cm detector cubes on a 25 cm arc at 0, 15, 30, 60,
//! 90 and 135° from the beam axis (geometry and decks: `make_decks.py`).
//! PHITS 3.33 tallies the track-length flux of neutrons, protons, photons and
//! electrons in each cube, 60 log bins from 1 keV to 2 GeV; SRTC runs the same
//! geometry through `srtc mc3d` and writes the same per-group flux.
//!
//! Both are per source particle in the same geometry, so the comparison is
//! absolute: SRTC ÷ PHITS flux per species, energy band and angle. The angle
//! pattern of that ratio is the check — a code that emits secondaries with the
//! wrong angular distribution reads high at some angles and low at others even
//! when its yields are right, and the energy bands separate the near-isotropic
//! evaporation component from the forward cascade.
//!
//! Gated beams: 1 GeV protons (secondary neutrons and protons) and 50 MeV
//! electrons (bremsstrahlung photons and transmitted electrons), each on Al and
//! W. The 100 MeV proton decks put too little secondary flux on the arc to
//! gate; `measure_angular_cases` prints them. Known gaps are pinned: #44
//! (reaction products of 1 GeV protons too far forward) and #46 (Al: slow
//! electrons, the bremsstrahlung tip and wide-angle photons low).
//!
//! The 1 GeV cases are also compared with Geant4 in the same geometry
//! (`geant4_1gev.csv`, written by `geant4/angular_target`), at 0.5–2% where
//! PHITS has 4–20%.
#![cfg(feature = "geometry_3d")]

use std::path::{Path, PathBuf};
use std::process::Command;

const DIR: &str = "tests/comparisons/angular_phits";
const DATA_DIR: &str = "data/processed/jendl-5";
const ANGLES: [u32; 6] = [0, 15, 30, 60, 90, 135];

/// (species as PHITS names it, index of its block in SRTC's group layout)
const SPECIES: [(&str, usize); 4] = [
    ("electron", 0),
    ("photon", 1),
    ("proton", 2),
    ("neutron", 3),
];

/// Energy bands, MeV, per species.
fn bands(species: &str) -> &'static [(f64, f64)] {
    match species {
        "neutron" => &[(1.0, 10.0), (10.0, 100.0), (100.0, 2000.0)],
        "proton" => &[(10.0, 100.0), (100.0, 2000.0)],
        "photon" => &[(0.1, 1.0), (1.0, 10.0), (10.0, 100.0)],
        "electron" => &[(0.1, 1.0), (1.0, 100.0)],
        _ => &[],
    }
}

/// PHITS [T-Track] unit=2 file: (e_lo, e_hi, flux per MeV per source, rel err).
fn phits_track(path: &Path) -> Vec<(f64, f64, f64, f64)> {
    let text = std::fs::read_to_string(path).unwrap_or_else(|_| panic!("{}", path.display()));
    let mut out = Vec::new();
    let mut in_data = false;
    for line in text.lines() {
        let s = line.trim();
        if s.starts_with("#  e-lower") {
            in_data = true;
            continue;
        }
        if !in_data || s.starts_with('#') || s.is_empty() {
            if in_data && !out.is_empty() && s.starts_with('#') {
                break;
            }
            continue;
        }
        let p: Vec<f64> = s
            .split_whitespace()
            .filter_map(|x| x.parse().ok())
            .collect();
        if p.len() >= 4 {
            out.push((p[0], p[1], p[2], p[3]));
        }
    }
    out
}

/// PHITS flux and its standard error in [lo, hi) MeV (bins by log centre).
fn phits_band(rows: &[(f64, f64, f64, f64)], lo: f64, hi: f64) -> (f64, f64) {
    let (mut v, mut var) = (0.0, 0.0);
    for &(a, b, f, rel) in rows {
        let mid = (a * b).sqrt();
        if mid >= lo && mid < hi {
            let x = f * (b - a);
            v += x;
            var += (x * rel).powi(2);
        }
    }
    (v, var.sqrt())
}

struct Tally {
    energy: Vec<f64>,
    blocks: [(usize, usize); 4],
    /// detector name → (flux, flux_unc) per coupled group, per source.
    detectors: Vec<(String, Vec<f64>, Vec<f64>)>,
}

impl Tally {
    fn band(&self, angle: u32, block: usize, lo: f64, hi: f64) -> (f64, f64) {
        let name = format!("det_{angle}deg");
        let (_, flux, unc) = self
            .detectors
            .iter()
            .find(|d| d.0 == name)
            .unwrap_or_else(|| panic!("SRTC tally has no {name}"));
        let (a, b) = self.blocks[block];
        let (mut v, mut var) = (0.0, 0.0);
        for g in a..b {
            if self.energy[g] >= lo && self.energy[g] < hi {
                v += flux[g];
                var += unc[g] * unc[g];
            }
        }
        (v, var.sqrt())
    }
}

fn load_tally(path: &Path) -> Tally {
    let t: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(path).expect("tally.json")).expect("json");
    let g = &t["groups"];
    let n = |k: &str| g[k].as_u64().expect(k) as usize;
    let sizes = [
        n("n_electron"),
        n("n_photon"),
        n("n_hadron"),
        n("n_neutron"),
    ];
    let mut blocks = [(0, 0); 4];
    let mut off = 0;
    for (i, s) in sizes.iter().enumerate() {
        blocks[i] = (off, off + s);
        off += s;
    }
    let vec = |v: &serde_json::Value| -> Vec<f64> {
        v.as_array()
            .expect("array")
            .iter()
            .map(|x| x.as_f64().unwrap_or(0.0))
            .collect()
    };
    Tally {
        energy: vec(&g["energy_mev"]),
        blocks,
        detectors: t["detectors"]
            .as_array()
            .expect("detectors")
            .iter()
            .map(|d| {
                (
                    d["detector_name"].as_str().unwrap_or("").to_string(),
                    vec(&d["flux"]),
                    vec(&d["flux_unc"]),
                )
            })
            .collect(),
    }
}

/// The case's own count unless overridden. 1 GeV on Al makes few secondaries and
/// runs fast (14 s a million), so it gets five times the 200 000 of its deck.
fn histories(case: &str) -> Option<String> {
    std::env::var("SRTC_ANGULAR_HIST")
        .ok()
        .or_else(|| (case == "al_p1000").then(|| "1000000".to_string()))
}

/// Run `srtc mc3d` on a case and return its tally.
fn run_srtc(case: &str, out: &Path) -> Tally {
    let dir = PathBuf::from(DIR).join(case);
    let mut toml = std::fs::read_to_string(dir.join("srtc.toml")).expect("srtc.toml");
    toml = toml.replace(
        "geometry_path = \"geom.mcnp\"",
        &format!("geometry_path = \"{}\"", dir.join("geom.mcnp").display()),
    );
    toml = toml.replace(
        "output_path = \"results.h5\"",
        &format!("output_path = \"{}\"", out.join("results.h5").display()),
    );
    if let Some(n) = histories(case) {
        let line = toml
            .lines()
            .find(|l| l.starts_with("n_histories"))
            .expect("n_histories")
            .to_string();
        toml = toml.replace(&line, &format!("n_histories = {n}"));
    }
    let cfg = out.join("srtc.toml");
    std::fs::write(&cfg, toml).expect("write config");
    let tally = out.join("tally.json");
    let status = Command::new(env!("CARGO_BIN_EXE_srtc"))
        .args(["mc3d", "--config"])
        .arg(&cfg)
        .arg("--tally-output")
        .arg(&tally)
        .status()
        .expect("spawn srtc mc3d");
    assert!(status.success(), "srtc mc3d failed for {case}");
    load_tally(&tally)
}

/// SRTC ÷ Geant4 for the nucleons of a 1 GeV case, as [`measure`] keys them
/// with `" g4"` appended.
fn measure_geant4(case: &str, tally: &Tally) -> Vec<(String, f64, f64)> {
    let text = std::fs::read_to_string(Path::new(DIR).join("geant4_1gev.csv")).expect("geant4 csv");
    let mut rows = Vec::new();
    for line in text.lines().filter(|l| l.starts_with(case)) {
        let c: Vec<&str> = line.split(',').collect();
        let v = |i: usize| -> f64 { c[i].parse().expect("number") };
        let block = SPECIES.iter().find(|s| s.0 == c[1]).expect("species").1;
        let (lo, hi, angle, g4, g4_err) = (v(2), v(3), v(4) as u32, v(5), v(6));
        let (s, s_err) = tally.band(angle, block, lo, hi);
        let r = s / g4;
        let err = r * ((g4_err / g4).powi(2) + (s_err / s.max(1e-300)).powi(2)).sqrt();
        println!(
            "{case:<9} {:<8} {lo}-{hi} MeV {angle}°: SRTC / Geant4 {r:.3}±{err:.3}",
            c[1]
        );
        rows.push((format!("{} {lo} {angle} g4", c[1]), r, err));
    }
    rows
}

/// SRTC ÷ PHITS per (species, band, angle), keyed `"<species> <lo> <angle>"`,
/// with the combined one-sigma error. Cells where PHITS's own band error
/// exceeds `max_ref_rel` are left out.
fn measure(case: &str, max_ref_rel: f64) -> Vec<(String, f64, f64)> {
    let out = tempfile::tempdir().expect("tempdir");
    let tally = run_srtc(case, out.path());
    let mut rows = Vec::new();
    for (sp, block) in SPECIES {
        for &(lo, hi) in bands(sp) {
            let mut line = format!("{case:<9} {sp:<8} {lo:>6}-{hi:<6} MeV:");
            for angle in ANGLES {
                let ph = phits_track(
                    &PathBuf::from(DIR)
                        .join(case)
                        .join(format!("trk_{sp}_{angle}deg.out")),
                );
                let (p, p_err) = phits_band(&ph, lo, hi);
                let (s, s_err) = tally.band(angle, block, lo, hi);
                if p <= 0.0 || p_err / p > max_ref_rel {
                    line.push_str("      --     ");
                    continue;
                }
                let r = s / p;
                let rel = ((p_err / p).powi(2) + (s_err / s.max(1e-300)).powi(2)).sqrt();
                line.push_str(&format!(" {r:6.3}±{:<5.3}", r * rel));
                rows.push((format!("{sp} {lo} {angle}"), r, r * rel));
            }
            println!("{line}");
        }
    }
    if case.ends_with("p1000") {
        rows.extend(measure_geant4(case, &tally));
    }
    rows
}

fn prerequisites() -> bool {
    if !Path::new(DATA_DIR).join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("multigroup data unavailable");
        return false;
    }
    true
}

/// One gated cell: (case, species, band lower edge [MeV], angle [°], band on
/// SRTC ÷ PHITS, known-gap issue or "" for agreement).
type Gate = (
    &'static str,
    &'static str,
    f64,
    u32,
    (f64, f64),
    &'static str,
);

/// Measured 2026-12-25 (SRTC 200k histories, seed 1; PHITS 3.33, 200k). The
/// agreement bands are the measured ratio ± ~3σ of the combined statistics,
/// floored at ±7%; the pins bracket today's value the same way, so a fix
/// fails the pin and moves the cell to an agreement band.
///
/// Collisions keeping their stored mean angle and backward scatter (#38, #44)
/// moved most of what was pinned here into agreement: W bremsstrahlung (#45)
/// from 0.2–0.8 to 0.9–1.2, protons off a 1 GeV beam at 15° from nothing to 1.6.
///
/// 2026-12-29: electrons take a sideways shift within a step and a soft/hard
/// scattering boundary set by the step. 50 MeV on Al at 1.6M histories: photons
/// at 0° 1.15 / 1.07 / 0.84 (0.1–1, 1–10, 10–100 MeV; 1.08 / 1.00 / 0.78
/// before). Geant4 on the same target reads 1.05 / 1.05 / 0.95 of PHITS there,
/// so SRTC's tip is 0.89 of it at 10–30 MeV and 0.84 above. W at 400k: 0.75–1.19
/// at every angle, which closed #45. (At
/// the gate's histories the soft 0° cell is ± 0.28: 1.22 there, 0.97 at 400k.)
const GATES: &[Gate] = &[
    // ── Agreement ──────────────────────────────────────────────────────────
    // 50 MeV electrons: forward bremsstrahlung and transmitted electrons.
    // Centred above 1 because PHITS is the low one here: Geant4 itself reads
    // 1.05 of it.
    ("al_e50", "photon", 0.1, 0, (1.03, 1.25), ""),
    ("al_e50", "photon", 0.1, 15, (0.98, 1.30), ""),
    ("al_e50", "photon", 0.1, 30, (0.85, 1.20), ""),
    ("al_e50", "photon", 1.0, 0, (0.98, 1.15), ""),
    ("al_e50", "photon", 1.0, 15, (0.93, 1.15), ""),
    ("al_e50", "photon", 1.0, 30, (0.75, 1.10), ""),
    // 1.16 ± 0.02 at 1.6M histories. Geant4 sides with SRTC: electrons above
    // 1 MeV leaving at 10–20°, 0.238 per beam electron against SRTC's 0.240.
    ("al_e50", "electron", 1.0, 0, (0.96, 1.25), ""),
    ("al_e50", "electron", 1.0, 15, (0.97, 1.23), ""),
    ("al_e50", "electron", 1.0, 30, (0.80, 1.10), ""),
    ("w_e50", "photon", 0.1, 0, (0.43, 1.55), ""),
    ("w_e50", "photon", 0.1, 15, (0.60, 1.55), ""),
    ("w_e50", "photon", 0.1, 135, (0.76, 1.21), ""),
    ("w_e50", "photon", 0.1, 60, (0.28, 1.35), ""),
    ("w_e50", "photon", 1.0, 0, (0.85, 1.24), ""),
    ("w_e50", "photon", 1.0, 15, (0.74, 1.27), ""),
    ("w_e50", "photon", 1.0, 135, (0.65, 1.48), ""),
    // 1 GeV protons on W: evaporation neutrons, near-isotropic; 1 GeV on Al:
    // forward cascade neutrons. PHITS statistics allow only loose bands.
    ("w_p1000", "neutron", 1.0, 0, (0.45, 1.70), ""),
    ("w_p1000", "neutron", 1.0, 15, (0.55, 2.40), ""),
    ("w_p1000", "neutron", 1.0, 30, (0.60, 2.30), ""),
    ("w_p1000", "neutron", 1.0, 60, (0.40, 2.10), ""),
    ("w_p1000", "neutron", 1.0, 90, (0.35, 1.80), ""),
    ("w_p1000", "neutron", 1.0, 135, (0.50, 2.10), ""),
    ("al_p1000", "proton", 100.0, 0, (0.96, 1.11), ""),
    // ── A difference in PHITS's settings, not a gap: multiple scattering in
    // 5 cm of W widens the beam past this cube (#117). Geant4 puts 0.427 of the
    // beam in it, SRTC 0.423, and 0.685 before protons scattered; the PHITS
    // decks leave Coulomb scattering at its default. ───────────────────────
    ("w_p1000", "proton", 100.0, 0, (0.73, 0.85), "#117"),
    // Protons a 1 GeV beam makes. Pinned under #44 until 2026-12-30 (1.6–2.6),
    // when reaction products above 200 MeV took Geant4's mean angles and protons
    // left in the beam's own or next group became collisions. PHITS sees too few
    // of them at 10–100 MeV: those are held to Geant4 below.
    ("al_p1000", "proton", 100.0, 15, (0.88, 1.40), ""),
    ("w_p1000", "proton", 100.0, 15, (0.71, 1.05), ""),
    // ── KNOWN GAP #44: fast neutrons straight ahead of the beam. The library
    // holds one mean angle per group pair, not the shape of the peak. ───────
    ("al_p1000", "neutron", 100.0, 0, (1.06, 1.83), "#44"),
    // ── KNOWN GAP #46: Al, 50 MeV electrons — slow electrons and the
    // bremsstrahlung tip / wide-angle photons low. ─────────────────────────
    ("al_e50", "electron", 0.1, 0, (0.10, 0.88), "#46"),
    ("al_e50", "electron", 0.1, 15, (0.05, 0.69), "#46"),
    ("al_e50", "electron", 0.1, 30, (0.0, 0.39), "#46"),
    ("al_e50", "photon", 10.0, 0, (0.77, 0.91), "#46"),
    ("al_e50", "photon", 0.1, 60, (0.45, 0.80), "#46"),
    ("al_e50", "photon", 0.1, 90, (0.54, 1.02), "#46"),
];

/// The 1 GeV targets again against Geant4 (`geant4_1gev.csv`), which has the
/// statistics PHITS lacks. Measured 2026-12-29 at the gate's histories, bands as
/// above.
const GEANT4_GATES: &[Gate] = &[
    ("al_p1000", "proton", 100.0, 0, (0.95, 1.09), ""),
    ("al_p1000", "proton", 100.0, 15, (0.92, 1.27), ""),
    ("w_p1000", "proton", 100.0, 0, (0.92, 1.07), ""),
    ("w_p1000", "proton", 100.0, 15, (0.84, 1.12), ""),
    ("w_p1000", "proton", 100.0, 30, (0.80, 1.25), ""),
    // 10–100 MeV, where PHITS has too few particles to say anything: 1 ± (10% +
    // ~3σ of SRTC's own statistics). At 1M histories both targets read
    // 0.87–1.18 here (2026-12-31).
    ("al_p1000", "proton", 10.0, 0, (0.52, 1.48), ""),
    ("al_p1000", "proton", 10.0, 15, (0.59, 1.41), ""),
    ("al_p1000", "proton", 10.0, 30, (0.61, 1.39), ""),
    ("al_p1000", "neutron", 10.0, 0, (0.67, 1.33), ""),
    ("al_p1000", "neutron", 10.0, 15, (0.70, 1.30), ""),
    ("al_p1000", "neutron", 10.0, 30, (0.68, 1.32), ""),
    ("al_p1000", "neutron", 10.0, 90, (0.63, 1.37), ""),
    ("w_p1000", "proton", 10.0, 0, (0.50, 1.50), ""),
    ("w_p1000", "proton", 10.0, 15, (0.50, 1.50), ""),
    ("w_p1000", "neutron", 10.0, 0, (0.69, 1.31), ""),
    ("w_p1000", "neutron", 10.0, 15, (0.69, 1.31), ""),
    ("w_p1000", "neutron", 10.0, 30, (0.63, 1.37), ""),
    ("w_p1000", "neutron", 10.0, 60, (0.62, 1.38), ""),
    ("w_p1000", "neutron", 10.0, 90, (0.60, 1.30), ""),
    ("w_p1000", "neutron", 10.0, 135, (0.54, 1.46), ""),
    // 0.63 ± 0.06, the one low cell of that band.
    (
        "al_p1000",
        "neutron",
        10.0,
        60,
        (0.43, 0.83),
        "low, cause unknown",
    ),
    ("al_p1000", "neutron", 100.0, 15, (0.92, 1.40), ""),
    ("al_p1000", "neutron", 100.0, 30, (0.57, 1.13), ""),
    ("w_p1000", "neutron", 100.0, 15, (0.93, 1.32), ""),
    ("w_p1000", "neutron", 100.0, 30, (0.81, 1.29), ""),
    // ── KNOWN GAP #44, as above: 1.41 (Al) and 1.24 (W) at 2M histories, and
    // protons off Al fall short at 30° (0.77 ± 0.08). ──────────────────────
    ("al_p1000", "neutron", 100.0, 0, (1.14, 1.67), "#44"),
    ("w_p1000", "neutron", 100.0, 0, (0.98, 1.35), "#44"),
    ("al_p1000", "proton", 100.0, 30, (0.54, 1.00), "#44"),
];

/// Secondary-emission angle against PHITS and Geant4: every gated cell inside
/// its band.
#[test]
fn secondary_emission_angles_match_phits_or_known_gaps() {
    if !prerequisites() {
        return;
    }
    let mut failures = Vec::new();
    for case in ["al_p1000", "w_p1000", "al_e50", "w_e50"] {
        let rows = measure(case, 0.2);
        let gates = (GATES.iter().map(|g| (g, "PHITS", "")))
            .chain(GEANT4_GATES.iter().map(|g| (g, "Geant4", " g4")))
            .filter(|(g, ..)| g.0 == case);
        for (&(c, sp, lo, angle, (blo, bhi), gap), code, suffix) in gates {
            let key = format!("{sp} {lo} {angle}{suffix}");
            let Some(&(_, r, err)) = rows.iter().find(|row| row.0 == key) else {
                failures.push(format!("{c} {sp} {lo} MeV {angle}°: no {code} cell"));
                continue;
            };
            let tag = if gap.is_empty() {
                String::new()
            } else {
                format!(" [PINNED {gap}]")
            };
            let (blo, bhi) = srtc_rs::testsupport::record_ratio(
                &format!("{c} {sp} band from {lo} MeV at {angle}°: SRTC / {code}{tag}"),
                r,
                blo,
                bhi,
            );
            if !(blo..=bhi).contains(&r) {
                failures.push(format!(
                    "{c} {sp} {lo} MeV {angle}°: {r:.3}±{err:.3} of {code}, outside [{blo}, {bhi}]{tag}"
                ));
            }
        }
    }
    assert!(
        failures.is_empty(),
        "secondary emission angle vs PHITS and Geant4:\n  {}",
        failures.join("\n  ")
    );
}

/// Every case and cell, including 100 MeV protons (too little secondary flux
/// on the arc to gate).
#[test]
#[ignore = "diagnostic: full SRTC ÷ PHITS table for all six cases"]
fn measure_angular_cases() {
    if !prerequisites() {
        return;
    }
    for case in [
        "al_p1000", "w_p1000", "al_p100", "w_p100", "al_e50", "w_e50",
    ] {
        measure(case, 0.2);
    }
}
