//! Cross sections and stopping powers against NIST, across Z and energy.
//!
//! References (`data/fixtures/nist/`, fetched by
//! `scripts/fetch_nist_reference.py`):
//!
//! * XCOM photon partials — incoherent, photoelectric, pair (nuclear +
//!   electron field) and the total without coherent scattering, 10 keV–100 MeV;
//! * ESTAR electron collision / radiative / total stopping and CSDA range;
//! * PSTAR proton and ASTAR alpha total stopping and CSDA range;
//!
//! for H, C, O, Al, Si, Fe, Cu, W, water and polyethylene — every element and
//! compound the CI physics library carries (Z = 1 to 74). Compound photon
//! references follow from the elements by Bragg additivity, exact for photons.
//!
//! Checked at the library level, no transport:
//!
//! * the pointwise tables the 1D forward stack and the 3D dose tallies read
//!   (`PhysicsTables`): photon partials, stopping powers, radiative fraction,
//!   CSDA range;
//! * the multigroup photon block the 3D transport samples (σ_total per group,
//!   which omits coherent scattering by construction) against XCOM's total
//!   without coherent at the group's mid energy.
//!
//! Each row of `BANDS` gates the worst SRTC ÷ NIST ratio over an energy window.
//! Windows stop short of absorption edges (±3% in energy), where a tabulated
//! edge and a group average cannot agree pointwise.
#![cfg(feature = "geometry_3d")]

use std::collections::HashMap;
use std::path::Path;
use std::str::FromStr;

use srtc_rs::physics::{MaterialKind, ParticleKind, PhysicsTables};

const DATA_DIR: &str = "data/processed/jendl-5";
const NIST: &str = "data/fixtures/nist";

/// (label used in the NIST files, SRTC material name)
const MATERIALS: &[(&str, &str)] = &[
    ("H", "Hydrogen"),
    ("C", "graphite"),
    ("O", "Oxygen"),
    ("Al", "Al"),
    ("Si", "Si"),
    ("Fe", "Iron"),
    ("Cu", "copper"),
    ("W", "Tungsten"),
    ("water", "water"),
    ("polyethylene", "polyethylene"),
];

/// Weight fractions of the compounds, for Bragg additivity of the photon data.
fn composition(label: &str) -> Vec<(&'static str, f64)> {
    match label {
        "water" => vec![("H", 0.111_894), ("O", 0.888_106)],
        "polyethylene" => vec![("H", 0.143_711), ("C", 0.856_289)],
        "H" => vec![("H", 1.0)],
        "C" => vec![("C", 1.0)],
        "O" => vec![("O", 1.0)],
        "Al" => vec![("Al", 1.0)],
        "Si" => vec![("Si", 1.0)],
        "Fe" => vec![("Fe", 1.0)],
        "Cu" => vec![("Cu", 1.0)],
        "W" => vec![("W", 1.0)],
        other => panic!("no composition for {other}"),
    }
}

fn material(name: &str) -> MaterialKind {
    MaterialKind::from_str(name).unwrap_or_else(|_| panic!("material {name}"))
}

/// CSV under `data/fixtures/nist` → label → rows of floats (energy first).
fn load(file: &str, skip_cols: usize) -> HashMap<String, Vec<Vec<f64>>> {
    let text = std::fs::read_to_string(Path::new(NIST).join(file)).expect(file);
    let mut out: HashMap<String, Vec<Vec<f64>>> = HashMap::new();
    for line in text.lines().filter(|l| !l.starts_with('#')).skip(1) {
        let c: Vec<&str> = line.split(',').collect();
        let v: Vec<f64> = c[1 + skip_cols..]
            .iter()
            .map(|x| x.parse().unwrap())
            .collect();
        out.entry(c[0].to_string()).or_default().push(v);
    }
    for rows in out.values_mut() {
        rows.sort_by(|a, b| a[0].partial_cmp(&b[0]).unwrap());
    }
    out
}

/// Log-log interpolation of column `col` at `e` (energy in column 0).
fn interp(rows: &[Vec<f64>], col: usize, e: f64) -> Option<f64> {
    let i = rows.iter().position(|r| r[0] >= e)?;
    if (rows[i][0] - e).abs() <= 1e-12 * e {
        return Some(rows[i][col]);
    }
    if i == 0 {
        return None;
    }
    let (a, b) = (&rows[i - 1], &rows[i]);
    if a[0] == b[0] || a[col] <= 0.0 || b[col] <= 0.0 {
        return Some(a[col] + (b[col] - a[col]) * (e - a[0]) / (b[0] - a[0]));
    }
    let t = (e / a[0]).ln() / (b[0] / a[0]).ln();
    Some((a[col].ln() + t * (b[col] / a[col]).ln()).exp())
}

/// XCOM photon partials for a material label at `e` by Bragg additivity:
/// (incoherent, photoelectric, pair, total without coherent).
fn xcom(xc: &HashMap<String, Vec<Vec<f64>>>, label: &str, e: f64) -> Option<[f64; 4]> {
    let mut out = [0.0; 4];
    for (el, w) in composition(label) {
        let rows = &xc[el];
        // columns: 0 E, 1 coherent, 2 incoherent, 3 photo, 4 pair_n, 5 pair_e,
        // 6 total with coherent, 7 total without
        out[0] += w * interp(rows, 2, e)?;
        out[1] += w * interp(rows, 3, e)?;
        out[2] += w * (interp(rows, 4, e).unwrap_or(0.0) + interp(rows, 5, e).unwrap_or(0.0));
        out[3] += w * interp(rows, 7, e)?;
    }
    Some(out)
}

/// True when `e` is within 3% of an absorption edge of any constituent
/// (XCOM lists an edge as two rows at the same energy).
fn near_edge(xc: &HashMap<String, Vec<Vec<f64>>>, label: &str, e: f64) -> bool {
    composition(label).iter().any(|(el, _)| {
        xc[*el]
            .windows(2)
            .any(|w| w[0][0] == w[1][0] && (e / w[0][0] - 1.0).abs() < 0.03)
    })
}

/// Energy windows [lo, hi) MeV used to summarise each comparison.
const WINDOWS: &[(f64, f64)] = &[
    (0.01, 0.1),
    (0.1, 1.0),
    (1.0, 10.0),
    (10.0, 100.0),
    (100.0, 1000.0),
];

/// Worst ratio (furthest from 1) per window: window → (ratio, energy).
type Worst = HashMap<usize, (f64, f64)>;

fn track(worst: &mut Worst, e: f64, ratio: f64) {
    let Some(w) = WINDOWS.iter().position(|&(lo, hi)| e >= lo && e < hi) else {
        return;
    };
    let entry = worst.entry(w).or_insert((1.0, e));
    if (ratio.ln()).abs() > (entry.0.ln()).abs() || !ratio.is_finite() {
        *entry = (ratio, e);
    }
}

fn report(what: &str, label: &str, worst: &Worst, out: &mut Vec<(String, usize, f64, f64)>) {
    let mut line = format!("{what:<22} {label:<13}");
    for (w, _) in WINDOWS.iter().enumerate() {
        match worst.get(&w) {
            Some(&(r, e)) => {
                line.push_str(&format!(" {r:7.3}@{e:<8.3}"));
                out.push((format!("{what} {label}"), w, r, e));
            }
            None => line.push_str("        --       "),
        }
    }
    println!("{line}");
}

fn tables() -> Option<PhysicsTables> {
    if !Path::new(DATA_DIR).join("em_photon.h5").is_file() {
        srtc_rs::testsupport::note_skip("pointwise library unavailable");
        return None;
    }
    Some(PhysicsTables::load(DATA_DIR).expect("tables"))
}

/// Every comparison: (quantity material, window index, worst ratio, its energy).
fn measure_all(t: &PhysicsTables) -> Vec<(String, usize, f64, f64)> {
    let mut out = Vec::new();
    println!(
        "{:<36}{}",
        "",
        WINDOWS
            .iter()
            .map(|(a, b)| format!(" {a:>6}-{b:<9}"))
            .collect::<String>()
    );
    // --- photons, pointwise ---------------------------------------------------
    let xc = load("xcom.csv", 1);
    for &(label, name) in MATERIALS {
        let m = material(name);
        let grid: Vec<f64> = xc[composition(label)[0].0].iter().map(|r| r[0]).collect();
        let mut worst: [Worst; 4] = Default::default();
        for &e in &grid {
            if near_edge(&xc, label, e) {
                continue;
            }
            let (Some(r), Some((pe, co, pp))) =
                (xcom(&xc, label, e), t.photon_partials_cm2_g(m, e))
            else {
                continue;
            };
            let srtc = [co, pe, pp, pe + co + pp];
            for k in 0..4 {
                // A partial below 1% of the total does not move transport.
                if r[k] > 0.01 * r[3] && srtc[k] > 0.0 {
                    track(&mut worst[k], e, srtc[k] / r[k]);
                }
            }
        }
        for (k, what) in [
            "photon incoherent",
            "photon photoelectric",
            "photon pair",
            "photon total",
        ]
        .iter()
        .enumerate()
        {
            report(what, label, &worst[k], &mut out);
        }
    }
    // --- photons, multigroup ----------------------------------------------------
    let mg = srtc_data::read_multigroup_coupled(&Path::new(DATA_DIR).join("multigroup_coupled.h5"))
        .expect("multigroup");
    for &(label, name) in MATERIALS {
        let id = material(name).id();
        let Some(m) = mg.iter().find(|m| m.material_id == id) else {
            println!("multigroup: no {label}");
            continue;
        };
        let mut worst = Worst::new();
        let b = &m.group_bounds_g;
        for g in 0..m.n_g() {
            let (hi, lo) = (b[g] / 1e6, b[g + 1] / 1e6);
            let e = (hi * lo).sqrt();
            if e < 0.01 || near_edge(&xc, label, lo) || near_edge(&xc, label, hi) {
                continue;
            }
            let Some(r) = xcom(&xc, label, e) else {
                continue;
            };
            let sigma = m.sigma_total[m.photon_base() + g];
            track(&mut worst, e, sigma / r[3]);
        }
        report("multigroup photon", label, &worst, &mut out);
    }
    // --- charged particles, pointwise -------------------------------------------
    for (file, particle, what) in [
        ("estar.csv", ParticleKind::Electron, "electron"),
        ("pstar.csv", ParticleKind::Proton, "proton"),
        ("astar.csv", ParticleKind::Alpha, "alpha"),
    ] {
        let star = load(file, 0);
        for &(label, name) in MATERIALS {
            let m = material(name);
            let rows = &star[label];
            let (mut s_w, mut r_w, mut f_w) = (Worst::new(), Worst::new(), Worst::new());
            for r in rows {
                let e = r[0];
                if let Some(s) = t.stopping_power(particle, m, e) {
                    track(&mut s_w, e, s / r[3]);
                }
                if let Some(range) = t.csda_range_g_cm2(particle, m, e) {
                    if r[4] > 0.0 && range > 0.0 {
                        track(&mut r_w, e, range / r[4]);
                    }
                }
                if particle == ParticleKind::Electron {
                    if let Some(f) = t.electron_radiative_fraction(m, e) {
                        let nist = r[2] / r[3];
                        if nist > 0.01 {
                            track(&mut f_w, e, f / nist);
                        }
                    }
                }
            }
            report(&format!("{what} stopping"), label, &s_w, &mut out);
            report(&format!("{what} CSDA range"), label, &r_w, &mut out);
            if particle == ParticleKind::Electron {
                report("electron radiative frac", label, &f_w, &mut out);
            }
        }
    }
    out
}

/// Band for (quantity, material, window), or `None` where it is not gated.
///
/// Measured 2026-12-06 on library 3aa187c9f73a6b3a; worst ratio per window:
/// photon partials 0.990–1.018 (pair 0.963–1.053), multigroup photon
/// 0.959–1.005, electron stopping 0.993–1.019 (W 1.056 at 10 keV), radiative
/// fraction 0.984–1.029, proton and alpha stopping 0.976–1.019 — except
/// graphite protons (below).
fn band(what: &str, label: &str, window: usize) -> Option<(f64, f64, &'static str)> {
    let gate = |lo, hi| Some((lo, hi, "gate"));
    let pin = |lo, hi| Some((lo, hi, "PINNED"));
    let low_e = window <= 1; // below 1 MeV
    match what {
        "photon incoherent" | "photon photoelectric" | "photon total" => gate(0.97, 1.03),
        "photon pair" => gate(0.94, 1.06),
        // The group average against XCOM at the group's mid energy; the
        // lowest hydrogen-rich groups sit 4% low.
        "multigroup photon" => gate(0.95, 1.03),
        "electron stopping" if window == 0 => gate(0.97, 1.07),
        "electron stopping" => gate(0.98, 1.02),
        "electron radiative frac" => gate(0.97, 1.04),
        // Graphite: SRTC's carbon proton stopping departs from PSTAR's
        // graphite (0.74 at 10 keV, 0.92 at 100 keV, 1.037 at 2 MeV). Every
        // other material agrees within 2%. PINNED (#43) until the carbon table's
        // source (Geant4 ICRU 49/90 carbon vs PSTAR graphite I = 78 eV,
        // ρ = 1.7) is reconciled.
        "proton stopping" if label == "C" => match window {
            0 => pin(0.70, 0.80),
            1 => pin(0.88, 0.96),
            2 => pin(1.01, 1.06),
            _ => gate(0.97, 1.03),
        },
        "proton stopping" | "alpha stopping" => gate(0.97, 1.03),
        // Below 1 MeV the ranges differ by convention, not physics: SRTC
        // integrates from its table's 1 keV floor, NIST from zero with the
        // nuclear stopping in — microns of range. Not gated there.
        w if w.ends_with("CSDA range") && low_e => None,
        "proton CSDA range" if label == "C" && window == 2 => pin(1.00, 1.06),
        w if w.ends_with("CSDA range") => gate(0.97, 1.03),
        _ => None,
    }
}

#[test]
fn photon_electron_proton_and_alpha_data_match_nist_across_z() {
    let Some(t) = tables() else {
        return;
    };
    let rows = measure_all(&t);
    let mut failures = Vec::new();
    let mut gated = 0;
    for (key, window, ratio, e) in &rows {
        let (what, label) = key.rsplit_once(' ').expect("key");
        let Some((lo, hi, kind)) = band(what, label, *window) else {
            continue;
        };
        gated += 1;
        let (wlo, whi) = WINDOWS[*window];
        srtc_rs::testsupport::record_ratio(
            &format!("NIST {what} {label} {wlo}-{whi} MeV (worst) [{kind}]"),
            *ratio,
            lo,
            hi,
        );
        if !(lo..=hi).contains(ratio) {
            failures.push(format!(
                "{what} {label} {wlo}-{whi} MeV: worst SRTC/NIST {ratio:.3} at {e} MeV outside [{lo}, {hi}] ({kind})"
            ));
        }
    }
    println!("{gated} of {} comparisons gated", rows.len());
    assert!(
        gated > 300,
        "only {gated} comparisons gated — a reference or table went missing"
    );
    assert!(
        failures.is_empty(),
        "SRTC data vs NIST:\n  {}",
        failures.join("\n  ")
    );
}
