//! Proton MG forward-vs-adjoint sphere ATTENUATION-SLOPE probe (Phase 2e,
//! docs/ADJOINT_FIX_STRATEGY.md — resolving the proton measure-factor question).
//!
//! Mono 100 MeV proton, solid Si sphere + Al shell, SAME multigroup physics both
//! ways. The absolute source normalizations differ between the forward exterior
//! source and the adjoint fold, so we compare the **depth-attenuation slope**
//! dose(10 mm)/dose(1 mm) — normalization cancels. The measure-factor law
//! predicts the raw adjoint attenuates SLOWER than the forward (over-count grows
//! with climb); `SRTC_P_CSD_MEASURE=1` should pull the slopes together if the law
//! applies to the proton path.
//!
//! Diagnostic (prints; asserts only sanity). Run:
//!   cargo test --release --features geometry_3d --test adjoint_proton_reciprocity_probe -- --nocapture
//!   SRTC_P_CSD_MEASURE=1 cargo test ... (lever on)
#![cfg(feature = "geometry_3d")]

use std::path::Path;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::io::{HistorySamplingMode, SpectrumPoint};
use srtc_rs::mc3d::spherical_forward_run::solid_si_sphere_forward_mm;
use srtc_rs::mc3d::spherical_run::spherical_adjoint_dose_mm;
use srtc_rs::mc3d::{ParticleType, TransportMode};
use srtc_rs::physics::PhysicsTables;

const DATA: &str = "data/processed/jendl-5";

/// Zero-ended mono line at `e0` (differential φ with explicit zero endpoints).
/// A bare 2-point [e0, 1.001·e0] spectrum is NOT mono: the group integration's
/// log-lin interpolation CLAMPS outside the table, turning it into a flat
/// spectrum over the whole block (found 2026-07-17 — E0=16 and E0=20 scans
/// returned bit-identical doses).
fn mono_line(e0: f64) -> Vec<SpectrumPoint> {
    // Width must be resolvable by the 24-node within-group quadrature
    // (groups are ~16% wide → nodes ~0.7% apart): ±2% of E0.
    let w = 2.0e-2 * e0;
    let phi = 1.0 / (2.0 * w);
    vec![
        SpectrumPoint {
            energy_mev: (e0 - w) * (1.0 - 1e-9),
            value: 0.0,
        },
        SpectrumPoint {
            energy_mev: e0 - w,
            value: phi,
        },
        SpectrumPoint {
            energy_mev: e0 + w,
            value: phi,
        },
        SpectrumPoint {
            energy_mev: (e0 + w) * (1.0 + 1e-9),
            value: 0.0,
        },
    ]
}

#[test]
#[ignore = "diagnostic: prints the adjoint/forward slope ratio, asserts only dose > 0"]
fn proton_mg_forward_vs_adjoint_attenuation_slope() {
    let data = Path::new(DATA);
    if !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: multigroup libraries unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    // NOTE (2026-07-17): the original 2-point spectrum here was silently FLAT
    // over the hadron block (interp clamp) — the Phase-2e "mono 100 MeV" slope
    // was really a flat-spectrum slope. Zero-ended line restores mono.
    let mono = mono_line(100.0);
    let hist_f: usize = std::env::var("SRTC_PROBE_HIST_F")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(40_000);
    let hist_a: usize = std::env::var("SRTC_PROBE_HIST_A")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(4_000);

    let mut f = Vec::new();
    let mut a = Vec::new();
    for &mm in &[1.0f64, 10.0] {
        let fwd = solid_si_sphere_forward_mm(
            mm,
            0.05,
            &mono,
            ParticleType::Proton,
            &mg,
            &tables,
            data,
            hist_f,
            11,
            false,
            None,
            HistorySamplingMode::FixedPerBin,
        )
        .expect("forward");
        let adj = spherical_adjoint_dose_mm(
            mm,
            &mono,
            ParticleType::Proton,
            &mg,
            &tables,
            data,
            0.01,
            hist_a,
            11,
        )
        .expect("adjoint");
        eprintln!(
            "{mm:>5.1} mm: fwd {:.4e}  adj {:.4e} rad/day",
            fwd.dose_rad_day, adj.dose_rad_day
        );
        f.push(fwd.dose_rad_day);
        a.push(adj.dose_rad_day);
    }
    let slope_f = f[1] / f[0];
    let slope_a = a[1] / a[0];
    eprintln!(
        "attenuation dose(10mm)/dose(1mm): forward = {slope_f:.4} · adjoint = {slope_a:.4} · adj/fwd slope ratio = {:.3}",
        slope_a / slope_f
    );
    assert!(f.iter().chain(a.iter()).all(|d| d.is_finite() && *d > 0.0));
}

#[test]
#[ignore = "diagnostic: prints the adjoint/forward slope ratio, asserts only forward dose finite"]
fn electron_mg_forward_vs_adjoint_attenuation_slope() {
    // Deep-electron brems-chain probe (Phase 3): mono 5 MeV e⁻ (CSDA range
    // ≈ 10.4 mm Al). At 2 mm the dose is primary-electron-carried; PAST the range
    // (12/20 mm) it is purely brems-carried (e→γ→e). If the adjoint slope
    // collapses relative to the forward past the range, the adjoint
    // bremsstrahlung importance chain is the isolated defect (same MG physics).
    // Caveat: the forward sphere electron estimator has the root-cause-D pinning
    // pathology — treat the forward column as indicative, anchor conclusions to
    // the 1D-CE slab (docs/ADJOINT_FIX_STRATEGY.md Phase 3).
    let data = Path::new(DATA);
    if !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: multigroup libraries unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    // Same clamp caveat as the proton probe: zero-ended 5 MeV line.
    let mono = mono_line(5.0);
    let hist_f: usize = std::env::var("SRTC_PROBE_HIST_F")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(20_000);
    let hist_a: usize = std::env::var("SRTC_PROBE_HIST_A")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(300);
    let mut f = Vec::new();
    let mut a = Vec::new();
    for &mm in &[2.0f64, 12.0, 20.0] {
        let fwd = solid_si_sphere_forward_mm(
            mm,
            0.05,
            &mono,
            ParticleType::Electron,
            &mg,
            &tables,
            data,
            hist_f,
            13,
            false,
            None,
            HistorySamplingMode::FixedPerBin,
        )
        .expect("forward");
        srtc_rs::mc3d::track::adjoint_conversion_counts(true); // reset
        srtc_rs::mc3d::source::adjoint_fold_split(true); // reset
        let adj = spherical_adjoint_dose_mm(
            mm,
            &mono,
            ParticleType::Electron,
            &mg,
            &tables,
            data,
            0.01,
            hist_a,
            13,
        )
        .expect("adjoint");
        let (eg, ge) = srtc_rs::mc3d::track::adjoint_conversion_counts(true);
        let (direct, crossed) = srtc_rs::mc3d::source::adjoint_fold_split(true);
        eprintln!(
            "e- {mm:>4.1} mm: fwd {:.4e}  adj {:.4e} rad/day · adjoint conversions e→γ {eg} · γ→e {ge} · fold split direct {direct:.3e} / crossed {crossed:.3e}",
            fwd.dose_rad_day, adj.dose_rad_day
        );
        f.push(fwd.dose_rad_day);
        a.push(adj.dose_rad_day);
    }
    let (sf, sa) = (f[2] / f[1], a[2] / a[1]);
    eprintln!(
        "e- brems-tail attenuation dose(20mm)/dose(12mm): forward = {sf:.3e} · adjoint = {sa:.3e} · adj/fwd slope ratio = {:.3}",
        sa / sf
    );
    assert!(f.iter().all(|d| d.is_finite()));
}

#[test]
#[ignore] // diagnostic dump (Phase 3): per-group electron collision/conversion rates in Al
fn adjoint_electron_conversion_rate_diagnostic() {
    use srtc_rs::mc3d::mgxs::{CrossSections, MultigroupXs};
    use srtc_rs::physics::{MaterialKind, ParticleKind};

    let data = Path::new(DATA);
    if !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: multigroup libraries unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let xs = MultigroupXs::for_species(&mg, ParticleType::Electron).expect("xs");
    let tables = PhysicsTables::load(data).expect("tables");
    let al = MaterialKind::Al.id() as usize;
    let rho = MaterialKind::Al.density_g_cm3();
    eprintln!(
        "{:>7} {:>5} {:>10} {:>10} {:>10} | fwd {:>10} {:>10} {:>8} | adj {:>10} {:>10} {:>8} {:>12}",
        "E MeV", "g", "sig_t/cm", "sig_csd", "sig_coll",
        "same/cm", "cross/cm", "P_x",
        "same/cm", "cross/cm", "P_x", "conv per cm"
    );
    for &e in &[0.1f64, 0.3, 1.0, 3.0, 5.0] {
        let g = xs.group_of_energy_for(e, ParticleType::Electron);
        let sig_t = xs.sigma_total(g, al);
        let e_g = xs.energy_of_group(g);
        let e_g1 = xs.energy_of_group(g + 1);
        let de = (e_g - e_g1).max(1e-30);
        let s = tables
            .stopping_power(ParticleKind::Electron, MaterialKind::Al, e)
            .unwrap_or(0.0);
        let sig_csd = s * rho / de;
        let sig_coll = (sig_t - sig_csd).max(0.0);
        let (fs, fx) = xs.reactive_macroscopic_cm1(g, al, TransportMode::Forward);
        let (as_, ax) = xs.reactive_macroscopic_cm1(g, al, TransportMode::Adjoint);
        let pf = fx / (fs + fx).max(1e-30);
        let pa = ax / (as_ + ax).max(1e-30);
        eprintln!(
            "{e:>7.3} {g:>5} {sig_t:>10.3e} {sig_csd:>10.3e} {sig_coll:>10.3e} | fwd {fs:>10.3e} {fx:>10.3e} {pf:>8.2e} | adj {as_:>10.3e} {ax:>10.3e} {pa:>8.2e} {:>12.3e}",
            sig_coll * pa
        );
    }
}

#[test]
#[ignore] // Phase-3d diagnostic: is the MG brems hard-γ production hot vs Geant4?
fn mono_e5_photon_tail_vs_geant4() {
    let data = Path::new(DATA);
    if !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: multigroup libraries unavailable");
        return;
    }
    let mm: f64 = std::env::var("SRTC_GTAIL_MM")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(5.0);
    // Shield material (AL default; FE / W need their G4 references + multigroup data).
    let mat_env = std::env::var("SRTC_GTAIL_MAT").unwrap_or_else(|_| "AL".into());
    let (material, ref_dir) = match mat_env.to_ascii_uppercase().as_str() {
        "FE" => (srtc_rs::physics::MaterialKind::Iron, "slab_e5_fe"),
        "W" => (srtc_rs::physics::MaterialKind::Tungsten, "slab_e5_w"),
        _ => (srtc_rs::physics::MaterialKind::Al, "slab_e5"),
    };
    let ref_name = format!(
        "geant4/sphere_dose/reference/{ref_dir}/spectrum_{}mm.csv",
        if (mm - 0.5).abs() < 1e-9 {
            "0p5".to_string()
        } else {
            format!("{}", mm as u32)
        }
    );
    let reference = Path::new(&ref_name);
    if !reference.is_file() {
        eprintln!("skip: G4 slab reference spectrum unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    // SRTC MG forward: γ block of a 5 MeV e⁻ pencil on a 5 mm Al slab.
    let (blocks, _edep) =
        srtc_rs::validation::sphere_spectrum_dump::slab_spectrum_all_species_material(
            5.0,
            mm,
            ParticleType::Electron,
            std::env::var("SRTC_GTAIL_HIST")
                .ok()
                .and_then(|v| v.parse().ok())
                .unwrap_or(200_000),
            &mg,
            &tables,
            material,
        )
        .expect("slab spectra");
    let gamma = &blocks
        .iter()
        .find(|(l, _)| *l == "gamma")
        .expect("gamma block")
        .1;
    let srtc_int = |lo: f64| -> f64 { gamma.iter().filter(|x| x.0 > lo).map(|x| x.1).sum() };
    let txt = std::fs::read_to_string(reference).expect("read reference");
    let g4_int = |lo: f64| -> f64 {
        txt.lines()
            .filter(|l| l.starts_with("gamma,"))
            .filter_map(|l| {
                let c: Vec<&str> = l.split(',').collect();
                let mid: f64 = c[3].parse().ok()?;
                let v: f64 = c[4].parse().ok()?;
                (mid > lo).then_some(v)
            })
            .sum()
    };
    // Absolute normalizations differ — compare the SHAPE: hard fractions of
    // the >0.1 MeV photon population. A hot MG brems tip shows here directly.
    for lo in [0.5f64, 1.0, 2.0, 3.0] {
        let s = srtc_int(lo) / srtc_int(0.1).max(1e-300);
        let g = g4_int(lo) / g4_int(0.1).max(1e-300);
        eprintln!(
            "slab-{mm}mm[{mat_env}] γ fraction >{lo} MeV (of >0.1 MeV): SRTC {s:.4} · G4 {g:.4} · ratio {:.3}",
            s / g.max(1e-300)
        );
    }
    // Units-immune PHOTON-NUMBER provenance probe (Phase 5 follow-up — the
    // σ_brems×⟨k⟩ question): γ:e⁻ population ratio WITHIN each engine (same
    // detector, same estimator, so normalization cancels). A hot σ_brems
    // shows as SRTC γ:e⁻ ≫ G4 γ:e⁻; the ~100× fluence-ratio observation in
    // tests/comparisons/transport_modes_3way/three_way_summary.md shows here
    // if it is physics rather than a sphere-harness units artifact.
    let electron = &blocks.iter().find(|(l, _)| *l == "e-").expect("e- block").1;
    let srtc_e_int = |lo: f64| -> f64 { electron.iter().filter(|x| x.0 > lo).map(|x| x.1).sum() };
    let g4_e_int = |lo: f64| -> f64 {
        txt.lines()
            .filter(|l| l.starts_with("e-,"))
            .filter_map(|l| {
                let c: Vec<&str> = l.split(',').collect();
                let mid: f64 = c[3].parse().ok()?;
                let v: f64 = c[4].parse().ok()?;
                (mid > lo).then_some(v)
            })
            .sum()
    };
    let s_ratio = srtc_int(0.1) / srtc_e_int(0.1).max(1e-300);
    let g_ratio = g4_int(0.1) / g4_e_int(0.1).max(1e-300);
    eprintln!(
        "slab-{mm}mm[{mat_env}] γ:e⁻ population ratio (>0.1 MeV): SRTC {s_ratio:.4} · G4 {g_ratio:.4} · SRTC/G4 {:.3}",
        s_ratio / g_ratio.max(1e-300)
    );
}

#[test]
#[ignore] // diagnostic: what does the electron stopping table contain?
fn electron_stopping_total_or_collision() {
    // RESOLVED 2026-07-26: the runtime table returns NIST ESTAR **total**
    // stopping exactly (see tests/estar_stopping_check.rs and
    // data/fixtures/). The reference values baked into this probe's
    // original eprintln were garbled — they produced the false "~20% above
    // NIST totals" side finding in docs/ADJOINT_FIX_STRATEGY.md Phase 3h.
    // True ESTAR Al values [MeV cm²/g]:
    //   total:     0.5→1.604, 1→1.486, 2→1.518, 4→1.637, 5→1.690
    //   collision: 0.5→1.592, 1→1.465, 2→1.475, 4→1.540, 5→1.564
    let data = Path::new(DATA);
    if !data.join("multigroup_coupled.h5").is_file() {
        return;
    }
    let tables = PhysicsTables::load(data).expect("tables");
    for (e, total) in [
        (0.5f64, 1.604),
        (1.0, 1.486),
        (2.0, 1.518),
        (4.0, 1.637),
        (5.0, 1.690),
    ] {
        let s = tables
            .stopping_power(
                srtc_rs::physics::ParticleKind::Electron,
                srtc_rs::physics::MaterialKind::Al,
                e,
            )
            .unwrap_or(0.0);
        eprintln!("S(e-, Al, {e} MeV) = {s:.4} MeV cm2/g (ESTAR total {total})");
        assert!(
            (s / total - 1.0).abs() < 5.0e-3,
            "runtime electron stopping drifted from ESTAR total at {e} MeV: {s} vs {total}"
        );
    }
}

// ── Proton thin-shield attribution probes (2026-07-17) ─────────────────────────
//
// The adjoint AP9 proton dose sits at ~0.30× Geant4 @1 mm (pin). To attribute:
// (a) is the 3D MG FORWARD sphere already low vs the G4 forward reference at
//     thin shields (→ MG data/transport), or ≈1.0 (→ adjoint-specific)?
// (b) does the mono-30 MeV Bragg-region depth SHAPE match G4 (thin-shield
//     stopping behavior isolated from the spectrum fold)?

fn parse_two_col(path: &Path) -> Vec<SpectrumPoint> {
    std::fs::read_to_string(path)
        .unwrap_or_default()
        .lines()
        .filter_map(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            let (e, v) = (f.first()?.parse().ok()?, f.get(1)?.parse().ok()?);
            (e > 0.0 && v > 0.0).then_some(SpectrumPoint {
                energy_mev: e,
                value: v,
            })
        })
        .collect()
}

/// (shield_mm, det_mm, geant4_rad_day) rows from a forward `dose_depth.csv`.
fn parse_forward_ref(path: &Path) -> Vec<(f64, f64, f64)> {
    std::fs::read_to_string(path)
        .unwrap_or_default()
        .lines()
        .skip(1)
        .filter_map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            Some((
                f.get(1)?.parse().ok()?,
                f.get(5)?.parse().ok()?,
                f.get(2)?.parse().ok()?,
            ))
        })
        .collect()
}

#[test]
#[ignore] // attribution probe (a): absolute MG forward vs G4 forward, AP9 protons
fn proton_ap9_forward_sphere_vs_geant4_forward() {
    let data = Path::new(DATA);
    let refp = Path::new("geant4/sphere_dose/reference/ap9_proton/dose_depth.csv");
    let spec = Path::new("geant4/sphere_dose/spectra/ap9_proton.txt");
    if !data.join("multigroup_coupled.h5").is_file() || !refp.is_file() || !spec.is_file() {
        eprintln!("skip: data or reference unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    let fluence = parse_two_col(spec);
    assert!(fluence.len() > 2, "AP9 spectrum parsed");
    let hist: usize = std::env::var("SRTC_PROBE_HIST_F")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(40_000);
    let seed: u64 = std::env::var("SRTC_PROBE_SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(11);
    for (shield_mm, det_mm, g4) in parse_forward_ref(refp) {
        if shield_mm > 10.5 {
            continue; // thin-shield focus
        }
        // Same CSG twin radii as compare_step_sphere_dose: Al thickness = R − det,
        // central Si radius = det.
        let fwd = solid_si_sphere_forward_mm(
            (shield_mm - det_mm).max(1e-6),
            det_mm * 0.1,
            &fluence,
            ParticleType::Proton,
            &mg,
            &tables,
            data,
            hist,
            seed,
            false,
            None,
            HistorySamplingMode::FixedPerBin,
        )
        .expect("forward");
        eprintln!(
            "AP9 p sphere {shield_mm:>5.1} mm (det {det_mm} mm): srtc_fwd {:.4e}  g4_fwd {g4:.4e} rad/day  ratio {:.3}",
            fwd.dose_rad_day,
            fwd.dose_rad_day / g4
        );
    }
}

#[test]
#[ignore] // attribution probe (b): mono-30 MeV Bragg depth shape, forward + adjoint
fn proton_mono30_bragg_sphere_shape_vs_geant4() {
    let data = Path::new(DATA);
    let refp = Path::new("geant4/sphere_dose/reference/mono_p30/dose_depth.csv");
    if !data.join("multigroup_coupled.h5").is_file() || !refp.is_file() {
        eprintln!("skip: data or reference unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    let mono = mono_line(30.0);
    let hist_f: usize = std::env::var("SRTC_PROBE_HIST_F")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(40_000);
    let hist_a: usize = std::env::var("SRTC_PROBE_HIST_A")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(2_000);
    let seed: u64 = std::env::var("SRTC_PROBE_SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(11);
    let rows = parse_forward_ref(refp);
    let mut printed = Vec::new();
    for &(shield_mm, det_mm, g4) in &rows {
        let fwd = solid_si_sphere_forward_mm(
            (shield_mm - det_mm).max(1e-6),
            det_mm * 0.1,
            &mono,
            ParticleType::Proton,
            &mg,
            &tables,
            data,
            hist_f,
            seed,
            false,
            None,
            HistorySamplingMode::FixedPerBin,
        )
        .expect("forward");
        let adj = spherical_adjoint_dose_mm(
            (shield_mm - det_mm).max(1e-6),
            &mono,
            ParticleType::Proton,
            &mg,
            &tables,
            data,
            det_mm * 0.1, /* det thickness [cm], scales with the reference rows */
            hist_a,
            seed,
        )
        .map(|a| a.dose_rad_day)
        .unwrap_or(f64::NAN);
        printed.push((shield_mm, fwd.dose_rad_day, adj, g4));
    }
    // The mono reference's absolute scale is arbitrary — compare SHAPE
    // normalized to the first depth (1 mm).
    let (f0, a0, g0) = (printed[0].1, printed[0].2, printed[0].3);
    eprintln!("mono-30 MeV proton Bragg shape (normalized to 1 mm):");
    for (mm, f, a, g) in &printed {
        eprintln!(
            "  {mm:>4.1} mm: srtc_fwd {:>8.4}  srtc_adj {:>8.4}  g4 {:>8.4}   (fwd/g4 {:.3} · adj/g4 {:.3})",
            f / f0,
            a / a0,
            g / g0,
            (f / f0) / (g / g0),
            (a / a0) / (g / g0)
        );
    }
}

#[test]
#[ignore] // attribution probe (c): adjoint/forward vs SOURCE ENERGY at fixed 1 mm.
          // If the adjoint proton path were self-consistent, A(E0)/F(E0) would be flat in E0;
          // a droop at low E0 (14-30 MeV, the punch-through band that carries the AP9 1 mm
          // dose) localizes the thin-shield deficit to the low-energy adjoint leg.
fn proton_mono_energy_scan_adjoint_over_forward_1mm() {
    let data = Path::new(DATA);
    if !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: multigroup libraries unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    let hist_f: usize = std::env::var("SRTC_PROBE_HIST_F")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(30_000);
    let hist_a: usize = std::env::var("SRTC_PROBE_HIST_A")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(4_000);
    let seed: u64 = std::env::var("SRTC_PROBE_SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(11);
    let mm: f64 = std::env::var("SRTC_PROBE_MM")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1.0);
    let mut rows = Vec::new();
    for &e0 in &[16.0f64, 20.0, 25.0, 30.0, 50.0, 100.0] {
        let mono = mono_line(e0);
        let fwd = solid_si_sphere_forward_mm(
            mm,
            0.05,
            &mono,
            ParticleType::Proton,
            &mg,
            &tables,
            data,
            hist_f,
            seed,
            false,
            None,
            HistorySamplingMode::FixedPerBin,
        )
        .expect("forward")
        .dose_rad_day;
        let adj = spherical_adjoint_dose_mm(
            mm,
            &mono,
            ParticleType::Proton,
            &mg,
            &tables,
            data,
            0.01,
            hist_a,
            seed,
        )
        .expect("adjoint")
        .dose_rad_day;
        eprintln!(
            "E0 {e0:>6.1} MeV @{mm} mm: fwd {fwd:.4e}  adj {adj:.4e}  A/F {:.4e}",
            adj / fwd
        );
        rows.push((e0, adj / fwd));
    }
    let anchor = rows.last().unwrap().1;
    eprintln!("A/F normalized to 100 MeV:");
    for (e0, af) in &rows {
        eprintln!("  E0 {e0:>6.1}: {:.3}", af / anchor);
    }
}

#[test]
#[ignore] // discriminator: line-vs-broad low-E source. If the adjoint recovers with a
          // broad J but dies on the line, arrivals land NEAR the line group (fold/overshoot);
          // if it stays dead, low-E adjoint protons never reach the source at all.
fn proton_lowe_broad_vs_line_source_1mm() {
    let data = Path::new(DATA);
    if !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: multigroup libraries unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    let hist_f: usize = 20_000;
    let hist_a: usize = 6_000;
    let broad = |lo: f64, hi: f64| -> Vec<SpectrumPoint> {
        vec![
            SpectrumPoint {
                energy_mev: lo * (1.0 - 1e-9),
                value: 0.0,
            },
            SpectrumPoint {
                energy_mev: lo,
                value: 1.0,
            },
            SpectrumPoint {
                energy_mev: hi,
                value: 1.0,
            },
            SpectrumPoint {
                energy_mev: hi * (1.0 + 1e-9),
                value: 0.0,
            },
        ]
    };
    for (label, spec) in [
        ("line 16", mono_line(16.0)),
        ("broad 13-22", broad(13.0, 22.0)),
        ("broad 13-40", broad(13.0, 40.0)),
        ("line 100", mono_line(100.0)),
        ("broad 80-120", broad(80.0, 120.0)),
    ] {
        let fwd = solid_si_sphere_forward_mm(
            1.0,
            0.05,
            &spec,
            ParticleType::Proton,
            &mg,
            &tables,
            data,
            hist_f,
            11,
            false,
            None,
            HistorySamplingMode::FixedPerBin,
        )
        .expect("forward")
        .dose_rad_day;
        let adj = spherical_adjoint_dose_mm(
            1.0,
            &spec,
            ParticleType::Proton,
            &mg,
            &tables,
            data,
            0.01,
            hist_a,
            11,
        )
        .expect("adjoint")
        .dose_rad_day;
        eprintln!(
            "{label:>12}: fwd {fwd:.4e}  adj {adj:.4e}  A/F {:.4e}",
            adj / fwd
        );
    }
}

#[test]
#[ignore] // microscope: single adjoint protons born at 6.5 MeV in the 1 mm shell —
          // where/why do the long climbs die? (waypoint trail per particle)
fn proton_adjoint_single_track_microscope() {
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;
    use srtc_rs::mc3d::config::WeightConfig;
    use srtc_rs::mc3d::detector::DetectorBank;
    use srtc_rs::mc3d::mgxs::MultigroupXs;
    use srtc_rs::mc3d::particle::Particle;
    use srtc_rs::mc3d::slab::build_spherical_shell_geometry;
    use srtc_rs::mc3d::track::{track_particle_3d, TrackOptions};
    use srtc_rs::physics::MaterialKind;

    let data = Path::new(DATA);
    if !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: multigroup libraries unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let xs = MultigroupXs::for_species(&mg, ParticleType::Proton).expect("xs");
    let tables = PhysicsTables::load(data).expect("tables");
    let (geometry, layout) = build_spherical_shell_geometry(MaterialKind::Al, 0.1, 100.0);
    let source = srtc_rs::mc3d::source::SourceSpectrum::from_irene_fluence(
        mg.material(MaterialKind::Al.id()).unwrap(),
        &mono_line(16.0),
        ParticleType::Proton,
        Some(layout.source_region),
        1.0,
    );
    let weight_config = WeightConfig::default();
    let mut detectors = DetectorBank::new();
    let e0: f64 = std::env::var("SRTC_MICRO_E0")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(6.5);
    let opts = TrackOptions {
        record_tracks: true,
        max_track_points: 4096,
        ..Default::default()
    };
    let mut rng = ChaCha8Rng::seed_from_u64(7);
    for i in 0..8 {
        let mut p = Particle::new(
            geometry::DVec3::ZERO,
            {
                // isotropic-ish variety
                let z: f64 = 1.0 - 2.0 * (i as f64) / 8.0;
                let s = (1.0 - z * z).max(0.0).sqrt();
                geometry::DVec3::new(s, 0.0, z).normalize()
            },
            e0,
            ParticleType::Proton,
            TransportMode::Adjoint,
            1.0,
        );
        p.adjoint_detector_id = Some(1);
        let res = track_particle_3d(
            &mut p,
            &geometry,
            &xs,
            Some(&tables),
            &weight_config,
            &mut detectors,
            Some(&source),
            None,
            &opts,
            &mut rng,
        );
        let wp = &res.waypoints;
        let first = wp.first();
        let last = wp.last();
        eprintln!(
            "p{i}: {} waypoints · birth {:?} E {:.2} → last {:?} E {:.2} w {:.3e} r {:.4} cm · score {:.3e}",
            wp.len(),
            first.map(|w| w.event.clone()),
            first.map(|w| w.energy).unwrap_or(0.0),
            last.map(|w| w.event.clone()),
            last.map(|w| w.energy).unwrap_or(0.0),
            last.map(|w| w.weight).unwrap_or(0.0),
            last.map(|w| (w.position[0].powi(2) + w.position[1].powi(2) + w.position[2].powi(2)).sqrt()).unwrap_or(0.0),
            res.score,
        );
        // Energy milestones along the trail
        let mut marks = String::new();
        for w in wp.iter().step_by(wp.len().max(1) / 12 + 1) {
            let r = (w.position[0].powi(2) + w.position[1].powi(2) + w.position[2].powi(2)).sqrt();
            marks.push_str(&format!(
                " ({:.0}um,{:.1}MeV,{:.2e},{:?})",
                r * 1.0e4,
                w.energy,
                w.weight,
                w.event
            ));
        }
        eprintln!("   trail:{marks}");
    }
}

#[test]
#[ignore] // diagnostic: proton MG σ components at low E (operator-split bookkeeping)
fn proton_lowe_sigma_components() {
    use srtc_rs::mc3d::mgxs::{CrossSections, MultigroupXs};
    use srtc_rs::physics::MaterialKind;
    let data = Path::new(DATA);
    if !data.join("multigroup_coupled.h5").is_file() {
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let xs = MultigroupXs::for_species(&mg, ParticleType::Proton).expect("xs");
    let al = MaterialKind::Al.id() as usize;
    eprintln!(
        "{:>8} {:>5} {:>10} {:>10} {:>10} {:>10} {:>10} {:>10}",
        "E MeV", "g", "sig_t", "csda_fwd", "csda_adj", "s_fwd", "s_adj", "adj_ratio"
    );
    for &e in &[
        3.0f64, 5.0, 6.5, 8.0, 10.0, 13.0, 16.0, 20.0, 25.0, 30.0, 50.0, 100.0,
    ] {
        let g = xs.group_of_energy_for(e, ParticleType::Proton);
        let st = xs.sigma_total(g, al);
        let cf = xs.csda_neighbor_element(g, al, TransportMode::Forward);
        let ca = xs.csda_neighbor_element(g, al, TransportMode::Adjoint);
        let sf = xs.sigma_scatter(g, al, TransportMode::Forward);
        let sa = xs.sigma_scatter(g, al, TransportMode::Adjoint);
        eprintln!(
            "{e:>8.1} {g:>5} {st:>10.3e} {cf:>10.3e} {ca:>10.3e} {sf:>10.3e} {sa:>10.3e} {:>10.3}",
            (sa - ca).max(0.0) / (st - cf).max(1e-30)
        );
    }
}

/// Forward ↔ adjoint ABSOLUTE reciprocity on the solid Al sphere, for any source
/// species and energy (docs/ELECTRON_ADJOINT_CHMS_LOG.md, M9). Since the
/// 2026-11-23 harness fix the forward column is a true per-unit-fluence
/// absolute, so `adj/fwd` is a direct reading — no slope-only caveat.
///
/// A PHOTON source isolates the detector-side leg of the adjoint chain (γ→e at
/// the detector + photon transport) with no bremsstrahlung transpose in it; an
/// ELECTRON source past the range adds the brems leg. Run with
/// `SRTC_SPHERE_NO_EXIT_CORR=1` (the analytic exit correction is not transport).
///
///   SRTC_SPHERE_NO_EXIT_CORR=1 SRTC_RECIP_PARTICLE=photon SRTC_RECIP_E0=1 \
///   SRTC_RECIP_DEPTHS=2,12,20 SRTC_PROBE_HIST_F=300000 SRTC_PROBE_HIST_A=20000 \
///   cargo test --release --features geometry_3d --test adjoint_proton_reciprocity_probe \
///     mono_forward_vs_adjoint_absolute -- --ignored --nocapture
#[test]
#[ignore = "diagnostic probe"]
fn mono_forward_vs_adjoint_absolute() {
    let data = Path::new(DATA);
    if !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: multigroup libraries unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    let env_f = |k: &str, d: f64| {
        std::env::var(k)
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(d)
    };
    let particle = match std::env::var("SRTC_RECIP_PARTICLE").as_deref() {
        Ok("photon") | Ok("gamma") => ParticleType::Photon,
        Ok("proton") => ParticleType::Proton,
        _ => ParticleType::Electron,
    };
    let e0 = env_f("SRTC_RECIP_E0", 5.0);
    let depths: Vec<f64> = std::env::var("SRTC_RECIP_DEPTHS")
        .ok()
        .map(|v| v.split(',').filter_map(|s| s.trim().parse().ok()).collect())
        .unwrap_or_else(|| vec![2.0, 12.0, 20.0]);
    let (hist_f, hist_a) = (
        env_f("SRTC_PROBE_HIST_F", 100_000.0) as usize,
        env_f("SRTC_PROBE_HIST_A", 5_000.0) as usize,
    );
    let mono = mono_line(e0);
    eprintln!("# recip {particle:?} {e0} MeV  fwd {hist_f} adj {hist_a}");
    for &mm in &depths {
        let fwd = solid_si_sphere_forward_mm(
            mm,
            0.05,
            &mono,
            particle,
            &mg,
            &tables,
            data,
            hist_f,
            13,
            false,
            None,
            HistorySamplingMode::FixedPerBin,
        )
        .expect("forward");
        srtc_rs::mc3d::source::adjoint_fold_split(true);
        let adj =
            spherical_adjoint_dose_mm(mm, &mono, particle, &mg, &tables, data, 0.01, hist_a, 13)
                .expect("adjoint");
        let (direct, crossed) = srtc_rs::mc3d::source::adjoint_fold_split(true);
        eprintln!(
            "recip {mm:>5.1} mm: fwd {:.4e} ± {:.1e}  adj {:.4e} ± {:.1e}  adj/fwd {:.3}  (fold direct {direct:.2e} crossed {crossed:.2e})",
            fwd.dose_rad_day,
            fwd.dose_std_rad,
            adj.dose_rad_day,
            adj.dose_std_rad,
            adj.dose_rad_day / fwd.dose_rad_day
        );
    }
}
