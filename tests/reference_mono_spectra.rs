//! Mono-energetic dose-depth AND per-species spectra against Geant4, for
//! electrons, photons and protons.
//!
//! References: `geant4/sphere_dose/reference/mono_{e1,e2,e5,g0p1,g1,p30}` — a
//! solid Al sphere of radius R with a Si detector ball of radius max(0.1 mm,
//! R/10) at its centre, an inward cosine-law source on a sphere 0.5 mm outside
//! R, FTFP_BERT_EMZ. Each depth carries the Si dose (`dose_depth.csv`) and the
//! track-length flux of every species in 64 log bins, 1 keV–100 MeV
//! (`spectrum_<R>mm.csv`).
//!
//! SRTC runs the 3D forward sphere harness on the same geometry (Al thickness
//! R − r_det outside the same ball, no analytic exit correction) with Geant4's
//! own two-point line spectrum. Three observables per depth:
//!
//! * **dose** — SRTC rad/day ÷ Geant4 rad/day for the same line source;
//! * **species flux** — total track-length flux per unit incident fluence
//!   (φ·πR_s²), SRTC ÷ Geant4, per species;
//! * **spectral shape** — the Kolmogorov distance between the two normalised
//!   cumulative spectra on Geant4's bins: 0 for identical shapes, 1 for
//!   disjoint ones.
//!
//! Which shape metric gates which species: KS for broad spectra (slowing-down
//! electrons, bremsstrahlung, Compton-scattered photons); the flux-weighted
//! mean-energy ratio for narrow ones (the transmitted 30 MeV proton peak, where
//! KS mostly measures how SRTC's coarser groups straddle Geant4's bins) and for
//! electrons. The bremsstrahlung mean energy is not gated: a few hard Geant4
//! photons swing it 0.64–1.45 between neighbouring depths.
//!
//! Bands (`band`) were set from a 2026-12-06 measurement on library
//! 3aa187c9f73a6b3a at the default histories. They are physics bands where
//! SRTC agrees (the last electron depth of each energy included since
//! 2026-12-19), and labelled pins where it does not: protons past their range, where Geant4 sees a straggling tail and SRTC, which has no range
//! straggling, sees nothing.
#![cfg(feature = "geometry_3d")]

use std::collections::HashMap;
use std::path::Path;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::io::{HistorySamplingMode, SpectrumPoint};
use srtc_rs::mc3d::coupled::species_range;
use srtc_rs::mc3d::spherical_forward_run::solid_si_sphere_forward_mm;
use srtc_rs::mc3d::ParticleType;
use srtc_rs::physics::{MaterialKind, PhysicsTables};

const DATA_DIR: &str = "data/processed/jendl-5";
const REF: &str = "geant4/sphere_dose/reference";
/// Geant4's source sphere sits this far outside the Al radius.
const G4_SOURCE_GAP_MM: f64 = 0.5;

struct Case {
    dir: &'static str,
    particle: ParticleType,
    e0: f64,
    width: f64,
    depths: &'static [f64],
    species: &'static [&'static str],
}

const CASES: &[Case] = &[
    Case {
        dir: "mono_e1",
        particle: ParticleType::Electron,
        e0: 1.0,
        width: 2e-5,
        depths: &[0.3, 0.6, 1.0, 1.4, 1.8],
        species: &["e-", "gamma"],
    },
    Case {
        dir: "mono_e2",
        particle: ParticleType::Electron,
        e0: 2.0,
        width: 4e-5,
        depths: &[0.5, 1.0, 2.0, 3.0, 4.0],
        species: &["e-", "gamma"],
    },
    Case {
        dir: "mono_e5",
        particle: ParticleType::Electron,
        e0: 5.0,
        width: 1e-4,
        depths: &[0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 10.0],
        species: &["e-", "gamma"],
    },
    Case {
        dir: "mono_g0p1",
        particle: ParticleType::Photon,
        e0: 0.1,
        width: 1e-5,
        depths: &[2.0, 10.0, 30.0],
        species: &["gamma", "e-"],
    },
    Case {
        dir: "mono_g1",
        particle: ParticleType::Photon,
        e0: 1.0,
        width: 1e-4,
        depths: &[2.0, 10.0, 30.0],
        species: &["gamma", "e-"],
    },
    Case {
        dir: "mono_p30",
        particle: ParticleType::Proton,
        e0: 30.0,
        width: 1e-3,
        depths: &[1.0, 2.0, 3.0, 4.0, 5.0],
        // Geant4's secondaries here are a handful of hits (5 photon bins at
        // 1 mm, no electrons or neutrons at some depths): protons only.
        species: &["proton"],
    },
];

fn histories(case: &Case) -> usize {
    // Photon dose comes from the few photons that interact in a 0.2–3 mm Si
    // ball, so the photon cases need ten times the electron statistics.
    let default = match case.particle {
        ParticleType::Proton => 40_000,
        ParticleType::Photon => 1_000_000,
        _ => 100_000,
    };
    std::env::var("SRTC_MONO_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(default)
}

/// Runs averaged per depth. The 100 keV photon beam at 2 mm scores in a
/// 0.2 mm Si ball that an electron crosses in a few ranges: one seed at 1M
/// histories reads the electron flux anywhere in 0.58–1.24 of Geant4 (eight
/// seeds, 2026-12-18: 0.98 ± 0.08), which gates nothing. Four seeds: ± 0.11.
fn seeds(case: &Case, mm: f64) -> u64 {
    // 30 MeV protons: 40k histories move the flux ±5% from seed to seed (3 mm
    // reads 0.873 at seed 1 and 0.965 over eight, 2026-12-25).
    // 1 MeV electrons: one seed moves the dose ±5% at 1.4 mm, ±7% at 1.8 mm.
    // 2 MeV electrons: the photon flux behind 1 mm reads 1.36 at seed 1 and
    // 1.11 over eight (2026-12-29).
    let default = if matches!(case.dir, "mono_p30" | "mono_e1" | "mono_e2") {
        8
    } else if case.dir == "mono_g0p1" && mm < 5.0 {
        4
    } else {
        1
    };
    std::env::var("SRTC_MONO_SEEDS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(default)
}

fn tag(mm: f64) -> String {
    format!("{mm}").replace('.', "p")
}

/// The Geant4 reference directories a case is compared with. The 1 and 2 MeV
/// electron beams have a second one, `<dir>_ss`, run with every elastic scatter
/// followed (`FTFP_BERT__SS`): the condensed scattering of `FTFP_BERT_EMZ` puts
/// up to 11% more dose in the ball there (issue #142).
fn references(case: &Case) -> Vec<String> {
    let mut dirs = vec![case.dir.to_string()];
    if matches!(case.dir, "mono_e1" | "mono_e2") {
        dirs.push(format!("{}_ss", case.dir));
    }
    dirs
}

/// Geant4 rad/day at `mm` from the case's `dose_depth.csv`.
fn g4_dose(dir: &str, mm: f64) -> f64 {
    let text = std::fs::read_to_string(format!("{REF}/{dir}/dose_depth.csv")).expect("dose_depth");
    let rows = text.lines().filter(|l| !l.starts_with('#')).skip(1);
    for line in rows {
        let c: Vec<&str> = line.split(',').collect();
        if (c[1].parse::<f64>().unwrap() - mm).abs() < 1e-9 {
            return c[2].parse().unwrap();
        }
    }
    panic!("{dir}: no Geant4 dose at {mm} mm");
}

/// Geant4 spectrum at `mm`: species → [(e_lo, e_hi, φ per unit incident fluence)].
fn g4_spectrum(dir: &str, mm: f64) -> HashMap<String, Vec<(f64, f64, f64)>> {
    let path = format!("{REF}/{dir}/spectrum_{}mm.csv", tag(mm));
    let text = std::fs::read_to_string(&path).unwrap_or_else(|_| panic!("{path}"));
    let det_cm = 0.1f64.max(mm / 10.0) / 10.0;
    let vol = 4.0 / 3.0 * std::f64::consts::PI * det_cm.powi(3);
    let area = std::f64::consts::PI * ((mm + G4_SOURCE_GAP_MM) / 10.0).powi(2);
    let mut out: HashMap<String, Vec<(f64, f64, f64)>> = HashMap::new();
    for line in text.lines().skip(1) {
        let c: Vec<&str> = line.split(',').collect();
        let (lo, hi, tl_mm): (f64, f64, f64) = (
            c[1].parse().unwrap(),
            c[2].parse().unwrap(),
            c[4].parse().unwrap(),
        );
        out.entry(c[0].to_string())
            .or_default()
            .push((lo, hi, tl_mm / 10.0 / vol * area));
    }
    out
}

fn species_type(name: &str) -> ParticleType {
    match name {
        "e-" => ParticleType::Electron,
        "gamma" => ParticleType::Photon,
        "proton" => ParticleType::Proton,
        "neutron" => ParticleType::Neutron,
        other => panic!("no SRTC species for {other}"),
    }
}

/// Fraction of the log-energy interval [lo, hi] that lies inside [a, b].
fn log_overlap(lo: f64, hi: f64, a: f64, b: f64) -> f64 {
    let (l, h) = (lo.max(a), hi.min(b));
    if h <= l || lo <= 0.0 {
        return 0.0;
    }
    (h / l).ln() / (hi / lo).ln()
}

/// SRTC flux of `species`, rebinned onto Geant4's bins by log-energy overlap.
fn srtc_on_g4_bins(
    m: &srtc_data::MultigroupMatrices,
    flux: &[f64],
    species: &str,
    scale: f64,
    bins: &[(f64, f64, f64)],
) -> Vec<f64> {
    let sp = species_type(species);
    let (base, end) = species_range(m, sp).expect("species block");
    let bounds = match sp {
        ParticleType::Electron => &m.group_bounds_e,
        ParticleType::Photon => &m.group_bounds_g,
        ParticleType::Neutron => &m.group_bounds_neutron,
        _ => &m.group_bounds_hadron,
    };
    let mut out = vec![0.0; bins.len()];
    for (k, g) in (base..end).enumerate() {
        let (a, b) = (bounds[k] / 1e6, bounds[k + 1] / 1e6);
        let (lo, hi) = (a.min(b), a.max(b));
        let v = flux[g] * scale;
        for (j, &(blo, bhi, _)) in bins.iter().enumerate() {
            out[j] += v * log_overlap(lo, hi, blo, bhi);
        }
    }
    out
}

/// Flux-weighted mean energy on Geant4's bins (log-centre of each bin).
fn mean_energy(v: &[f64], bins: &[(f64, f64, f64)]) -> f64 {
    let (mut num, mut den) = (0.0, 0.0);
    for (x, b) in v.iter().zip(bins) {
        num += x * (b.0 * b.1).sqrt();
        den += x;
    }
    num / den.max(1e-300)
}

/// Kolmogorov distance between two binned spectra's normalised cumulatives,
/// taken on every third Geant4 bin (≈ 0.24 decade): on single bins a line
/// that SRTC's coarser groups spread over two neighbours reads as a shape
/// error when it is only a binning one.
fn ks_distance(a: &[f64], b: &[f64]) -> f64 {
    let merge = |v: &[f64]| -> Vec<f64> { v.chunks(3).map(|c| c.iter().sum()).collect() };
    let (a, b) = (merge(a), merge(b));
    let (a, b) = (a.as_slice(), b.as_slice());
    let (ta, tb): (f64, f64) = (a.iter().sum(), b.iter().sum());
    if ta <= 0.0 || tb <= 0.0 {
        return 1.0;
    }
    let (mut ca, mut cb, mut d) = (0.0, 0.0, 0.0f64);
    for (x, y) in a.iter().zip(b) {
        ca += x / ta;
        cb += y / tb;
        d = d.max((ca - cb).abs());
    }
    d
}

struct Row {
    key: String,
    value: f64,
}

fn measure(case: &Case, mg: &MultigroupData, tables: &PhysicsTables) -> Vec<Row> {
    let data = Path::new(DATA_DIR);
    let al = mg.material(MaterialKind::Al.id()).expect("Al");
    // Unit fluence of the line, launched at exactly e0 (the mono path). The
    // Geant4 rows are for a line of `width` MeV at 1 /MeV, i.e. `width` of
    // fluence, so its dose is divided by the width below.
    let fluence = [SpectrumPoint {
        energy_mev: case.e0,
        value: 1.0,
    }];
    let mut rows = Vec::new();
    for &mm in case.depths {
        let det_mm = 0.1f64.max(mm / 10.0);
        let run = &|seed: u64| {
            solid_si_sphere_forward_mm(
                mm - det_mm,
                det_mm / 10.0,
                &fluence,
                case.particle,
                mg,
                tables,
                data,
                histories(case),
                seed,
                true,
                None,
                HistorySamplingMode::FixedPerBin,
            )
            .expect("forward run")
        };
        // The mean over `seeds` runs (seeds 1..): dose and flux are per source
        // particle, so the mean of equal-history runs is the pooled estimate.
        let n_seeds = seeds(case, mm);
        let mut runs = std::thread::scope(|s| {
            let handles: Vec<_> = (1..=n_seeds)
                .map(|seed| s.spawn(move || run(seed)))
                .collect();
            handles
                .into_iter()
                .map(|h| h.join().expect("forward run"))
                .collect::<Vec<_>>()
        })
        .into_iter();
        let mut r = runs.next().expect("at least one seed");
        for more in runs {
            r.dose_rad_day += more.dose_rad_day;
            r.dose_std_rad = r.dose_std_rad.hypot(more.dose_std_rad);
            for (a, b) in r.flux_by_group.iter_mut().zip(&more.flux_by_group) {
                *a += b;
            }
        }
        let inv = 1.0 / n_seeds as f64;
        r.dose_rad_day *= inv;
        r.dose_std_rad *= inv;
        r.flux_by_group.iter_mut().for_each(|x| *x *= inv);
        for dir in &references(case) {
            let dose = r.dose_rad_day / (g4_dose(dir, mm) / case.width);
            println!(
                "{} {mm:>4} mm  dose SRTC/G4 {dose:.3} ± {:.3}",
                dir,
                dose * r.dose_std_rad / r.dose_rad_day.max(1e-300)
            );
            rows.push(Row {
                key: format!("{} {mm} dose", dir),
                value: dose,
            });
            let g4 = g4_spectrum(dir, mm);
            // SRTC source sphere = Al outer radius = mm; flux per unit incident
            // fluence is φ·πR_s².
            let scale = std::f64::consts::PI * (mm / 10.0).powi(2);
            for &sp in case.species {
                let Some(bins) = g4.get(sp) else {
                    println!("{} {mm:>4} mm  {sp:<7} absent from the Geant4 file", dir);
                    continue;
                };
                let g: Vec<f64> = bins.iter().map(|b| b.2).collect();
                let s = srtc_on_g4_bins(al, &r.flux_by_group, sp, scale, bins);
                let (ts, tg): (f64, f64) = (s.iter().sum(), g.iter().sum());
                let ks = ks_distance(&s, &g);
                let e_ratio = mean_energy(&s, bins) / mean_energy(&g, bins);
                println!(
                "{} {mm:>4} mm  {sp:<7} flux SRTC {ts:.4e} G4 {tg:.4e} ratio {:.3}  KS {ks:.3}  <E> ratio {e_ratio:.3}",
                dir,
                ts / tg
            );
                rows.push(Row {
                    key: format!("{} {mm} {sp} mean_e", dir),
                    value: e_ratio,
                });
                rows.push(Row {
                    key: format!("{} {mm} {sp} flux", dir),
                    value: ts / tg,
                });
                rows.push(Row {
                    key: format!("{} {mm} {sp} ks", dir),
                    value: ks,
                });
            }
        }
    }
    rows
}

fn libraries() -> Option<(MultigroupData, PhysicsTables)> {
    // The analytic exit correction pins the spectrum the detector sees; these
    // are transport comparisons, so every run here transports the full shell.
    // Read per call by the harness; every test in this binary wants it set.
    std::env::set_var("SRTC_SPHERE_NO_EXIT_CORR", "1");
    let data = Path::new(DATA_DIR);
    if !data.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("multigroup data unavailable");
        return None;
    }
    Some((
        MultigroupData::load(data).expect("multigroup"),
        PhysicsTables::load(data).expect("tables"),
    ))
}

/// (lo, hi) for a row key's value, or `None` if the row is not gated. A pin
/// carries `PINNED` in its label.
fn band(dir: &str, mm: f64, what: &str) -> Option<(f64, f64, &'static str)> {
    // Electron depths past ~0.75 of the CSDA range. These were pinned low
    // (0.55–0.95) for the end-of-range deficit of
    // docs/ELECTRON_ADJOINT_CHMS_LOG.md; with the CSD step exact (issue #26,
    // 2026-12-19) four seeds read dose 0.94 / 0.94 and flux 0.91 / 0.92 at
    // 1 MeV 1.8 mm / 2 MeV 4 mm, ± 0.05, so they are gated, a little wider
    // than the shallower depths for that spread.
    let end_of_range = matches!(
        (dir.trim_end_matches("_ss"), mm),
        ("mono_e1", 1.75..) | ("mono_e2", 3.5..)
    );
    let gate = |lo, hi| Some((lo, hi, "gate"));
    let pin = |lo, hi| Some((lo, hi, "PINNED"));
    match (dir, what) {
        // --- electron beams -------------------------------------------------
        // Every elastic scatter followed in Geant4 (issue #142). Read
        // 2026-12-29, after SRTC took its scattering from the same partial-wave
        // cross sections (16 seeds): dose 0.97–1.06, electron flux 0.92–1.06. The
        // `FTFP_BERT_EMZ` rows below keep their wider bands.
        (d, "dose") if d.ends_with("_ss") => {
            if end_of_range {
                gate(0.88, 1.15)
            } else {
                gate(0.92, 1.09)
            }
        }
        (d, "e- flux") if d.ends_with("_ss") => {
            if end_of_range {
                gate(0.88, 1.12)
            } else {
                gate(0.90, 1.09)
            }
        }
        (d, "dose") if d.starts_with("mono_e") => {
            if end_of_range {
                gate(0.75, 1.15)
            } else {
                gate(0.80, 1.15)
            }
        }
        (d, "e- flux") if d.starts_with("mono_e") => {
            if end_of_range {
                gate(0.75, 1.15)
            } else {
                gate(0.75, 1.15)
            }
        }
        (d, "e- ks") if d.starts_with("mono_e") => gate(0.0, 0.12),
        (d, "e- mean_e") if d.starts_with("mono_e") => gate(0.80, 1.10),
        // The 5 MeV rows at 0.5 / 1 / 2 mm hold 40 / 30 / 90 photon crossings in
        // all (1e5 Geant4 events): noise. `reference_slab_species_shape` gates
        // the photons of the same beam at those depths with 3e6 events.
        ("mono_e5", w) if mm < 2.5 && w.starts_with("gamma") => None,
        (d, "gamma flux") if d.starts_with("mono_e") => gate(0.75, 1.30),
        (d, "gamma ks") if d.starts_with("mono_e") => gate(0.0, 0.25),
        // --- photon beams ---------------------------------------------------
        (d, "gamma flux") if d.starts_with("mono_g") => gate(0.95, 1.06),
        (d, "gamma ks") if d.starts_with("mono_g") => gate(0.0, 0.05),
        (d, "gamma mean_e") if d.starts_with("mono_g") => gate(0.97, 1.03),
        // Dose from the few photons that interact in the Si ball: ±4–13% at
        // 1M histories, and Geant4's own row is a few hundred deposits.
        (d, "dose") if d.starts_with("mono_g") => gate(0.65, 1.45),
        // Compton/photo-electrons: rare-event tallies on both sides. Until
        // issue #26 (2026-12-17) SRTC read 1.05–1.33 of Geant4 here, softer
        // (⟨E⟩ 0.65–0.92), because an uncapped step below the CH-MS range
        // overran the electron's range by ~37% (98 keV electrons into a bare
        // 0.2 mm Si ball: track length 9.2e-3 cm against a CSDA range of
        // 7.5e-3; capped 6.7e-3). Eight seeds at 2 mm, 100 keV: uncapped
        // 1.36 ± 0.12, capped 0.98 ± 0.08. The mean energy still reads ~0.8:
        // Geant4 scores each step's length at its PRE-step energy
        // (`sphere_dose.cc`) and SRTC at the post-step one.
        ("mono_g0p1", "e- flux") if mm < 5.0 => gate(0.70, 1.30),
        // Geant4's 1 MeV rows hold 130–210 electron crossings each (±7–9%);
        // SRTC reads 1.05 / 0.82 / 0.93 at 2 / 10 / 30 mm (one seed).
        (d, "e- flux") if d.starts_with("mono_g") => gate(0.70, 1.30),
        // --- 30 MeV protons -------------------------------------------------
        // Past the mean range Geant4 still sees the straggling tail (proton
        // flux 1e-4 per unit fluence at 5 mm); SRTC has no range straggling,
        // so it sees nothing. ABSENT, pinned at zero: it flips red the day
        // straggling lands, which is the point.
        // The dose may hold a recoil or two made by neutrons, which stop in the
        // detector (0.31 ± 0.31 since issue #118; dropped before that).
        ("mono_p30", "dose") if mm >= 4.5 => pin(0.0, 1.0),
        ("mono_p30", "proton flux") if mm >= 4.5 => pin(0.0, 0.0),
        ("mono_p30", "dose") => gate(0.85, 1.12),
        ("mono_p30", "proton flux") => gate(0.88, 1.12),
        ("mono_p30", "proton mean_e") if mm < 4.5 => gate(0.92, 1.04),
        _ => None,
    }
}

fn run_case(dir: &str) {
    let Some((mg, tables)) = libraries() else {
        return;
    };
    let case = CASES.iter().find(|c| c.dir == dir).expect("case");
    let rows = measure(case, &mg, &tables);
    let mut failures = Vec::new();
    let mut gated = 0;
    for row in &rows {
        // key: "<dir> <mm> <what...>"
        let mut parts = row.key.splitn(3, ' ');
        let (d, mm, what) = (
            parts.next().unwrap(),
            parts.next().unwrap().parse::<f64>().unwrap(),
            parts.next().unwrap(),
        );
        let Some((lo, hi, kind)) = band(d, mm, what) else {
            continue;
        };
        gated += 1;
        let (lo, hi) = srtc_rs::testsupport::record_ratio(
            &format!("Geant4 mono sphere {d} {mm} mm: {what} [{kind}]"),
            row.value,
            lo,
            hi,
        );
        if !(lo..=hi).contains(&row.value) {
            failures.push(format!(
                "{}: {:.3} outside [{lo}, {hi}] ({kind})",
                row.key, row.value
            ));
        }
    }
    assert!(
        gated >= case.depths.len() * references(case).len(),
        "{dir}: only {gated} rows gated"
    );
    assert!(
        failures.is_empty(),
        "{dir} vs Geant4:\n  {}",
        failures.join("\n  ")
    );
}

#[test]
fn electron_1_mev_dose_and_spectra_match_geant4() {
    run_case("mono_e1");
}

#[test]
fn electron_2_mev_dose_and_spectra_match_geant4() {
    run_case("mono_e2");
}

#[test]
fn electron_5_mev_dose_and_spectra_match_geant4() {
    run_case("mono_e5");
}

#[test]
fn photon_100_kev_dose_and_spectra_match_geant4() {
    run_case("mono_g0p1");
}

#[test]
fn photon_1_mev_dose_and_spectra_match_geant4() {
    run_case("mono_g1");
}

#[test]
fn proton_30_mev_dose_and_spectrum_match_geant4() {
    run_case("mono_p30");
}
