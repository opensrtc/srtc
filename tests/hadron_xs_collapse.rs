//! The multigroup neutron cross sections are the collapse of the pointwise
//! evaluation the 1D stack reads, group by group, across Z.
//!
//! The neutron block is collapsed with the narrow-resonance weight
//! 1/(E·Σ_t), under which a group's total cross section is the log-harmonic
//! mean of the pointwise total over the group:
//!
//! ```text
//!   σ̄_g = ∫ dE/E  /  ∫ dE / (E σ(E))      (over the group)
//! ```
//!
//! That ties the 3D transport's neutron collision rate to the evaluated data
//! the library was built from, independently of the build code: a group
//! collapsed with the wrong weight, from the wrong nuclide or abundance, or
//! converted to cm²/g with the wrong mass fails here. H to W; gated over
//! 2–150 MeV, pinned over the resonance region (see `RESONANCE_PINS`). (Above 200 MeV the pointwise table holds the nonelastic
//! part only, from Geant4; the thermal group carries a Maxwellian weight and
//! is checked by `neutron_thermal_absorption`.)
#![cfg(feature = "geometry_3d")]

use std::path::Path;
use std::str::FromStr;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::physics::{MaterialKind, ParticleKind, PhysicsTables};

const DATA_DIR: &str = "data/processed/jendl-5";
const AVOGADRO_BARN: f64 = 0.602_214_076;

/// (SRTC material, natural atomic mass)
const ELEMENTS: &[(&str, f64)] = &[
    ("Hydrogen", 1.008),
    ("graphite", 12.011),
    ("Oxygen", 15.999),
    ("Al", 26.982),
    ("Si", 28.085),
    ("Iron", 55.845),
    ("copper", 63.546),
    ("Tungsten", 183.84),
];

/// Log-harmonic mean of the pointwise total over [lo, hi] MeV (400 log nodes).
fn pointwise_group_total(t: &PhysicsTables, k: MaterialKind, lo: f64, hi: f64) -> Option<f64> {
    let nodes = 400;
    let (mut num, mut den) = (0.0, 0.0);
    for i in 0..nodes {
        let e = lo * (hi / lo).powf((i as f64 + 0.5) / nodes as f64);
        let s = t.reaction_sigma_total_barn(ParticleKind::Neutron, k, e);
        if s > 0.0 {
            num += 1.0;
            den += 1.0 / s;
        }
    }
    (den > 0.0).then(|| num / den)
}

/// Per element: (mean MG/pointwise over the groups in [lo, hi) MeV, worst
/// group ratio, its energy), skipping the group that straddles `skip_mev`.
fn compare(
    mg: &MultigroupData,
    t: &PhysicsTables,
    name: &str,
    a: f64,
    lo_mev: f64,
    hi_mev: f64,
    skip_mev: f64,
) -> (f64, f64, f64, Option<f64>) {
    let k = MaterialKind::from_str(name).expect("material");
    let m = mg
        .material(k.id())
        .unwrap_or_else(|| panic!("{name} in the library"));
    let (base, n) = (m.neutron_base(), m.n_n());
    let b = &m.group_bounds_neutron;
    let (mut worst, mut worst_at, mut sum_log, mut groups) = (1.0f64, 0.0, 0.0, 0);
    let mut skipped = None;
    for g in 0..n {
        let (hi, lo) = (b[g] / 1e6, b[g + 1] / 1e6);
        if lo < lo_mev || hi > hi_mev {
            continue;
        }
        let Some(pw) = pointwise_group_total(t, k, lo, hi) else {
            continue;
        };
        let r = m.sigma_total[base + g] * a / AVOGADRO_BARN / pw;
        if lo < skip_mev && skip_mev <= hi {
            skipped = Some(r);
            continue;
        }
        sum_log += r.ln();
        groups += 1;
        if r.ln().abs() > worst.ln().abs() {
            worst = r;
            worst_at = (hi * lo).sqrt();
        }
    }
    ((sum_log / groups as f64).exp(), worst, worst_at, skipped)
}

/// The 20 MeV seam, where the evaluations change tabulation: the group just
/// below it read 1.09–1.32 of the pointwise collapse in every element until
/// 2026-12-29, because a reaction that stops at 20 MeV was joined by a straight
/// line to its value far above (#42). Checked on its own, to 2%.
const SEAM_MEV: f64 = 19.9;

/// Resonance region 1 keV–2 MeV, PINNED (mean MG/pointwise, 2026-12-06).
/// Here the multigroup total sits BELOW the log-harmonic mean of the pointwise
/// table — which a self-shielded collapse of the same σ(E) cannot do — so the
/// two are not built from the same resolved σ(E): the pointwise table holds
/// 468 iron elastic points over 10 keV–1 MeV (deepest window 0.73 b), the
/// group collapse every resonance point. 3D transport also sees σ_t inside the
/// group (`neutron_fine_total`, #31); this test reads the group value only.
const RESONANCE_PINS: &[(&str, f64, f64)] = &[
    ("Hydrogen", 0.98, 1.02),
    ("graphite", 0.98, 1.02),
    ("Oxygen", 0.97, 1.03),
    // measured 0.882 / 0.970 / 0.792 / 0.738 / 0.901
    ("Al", 0.84, 0.92),
    ("Si", 0.93, 1.01),
    ("Iron", 0.75, 0.83),
    ("copper", 0.70, 0.78),
    ("Tungsten", 0.86, 0.94),
];

#[test]
fn neutron_group_totals_are_the_collapse_of_the_pointwise_evaluation() {
    if !Path::new(DATA_DIR).join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("multigroup library unavailable");
        return;
    }
    let mg = MultigroupData::load(Path::new(DATA_DIR)).expect("multigroup");
    let t = PhysicsTables::load(DATA_DIR).expect("pointwise tables");
    let mut failures = Vec::new();
    for &(name, a) in ELEMENTS {
        // Fast region, 2–150 MeV: gated.
        let (mean, worst, at, seam) = compare(&mg, &t, name, a, 2.0, 150.0, SEAM_MEV);
        let seam = seam.unwrap_or(f64::NAN);
        println!(
            "{name:<9} 2–150 MeV: mean MG/pointwise {mean:.4}, worst {worst:.3} at {at:.2} MeV, 20 MeV seam group {seam:.3}"
        );
        let (lo, hi) = srtc_rs::testsupport::record_ratio(
            &format!("{name} neutron group σ_t vs collapsed pointwise total, 2-150 MeV mean"),
            mean,
            0.98,
            1.02,
        );
        if !(lo..=hi).contains(&mean) {
            failures.push(format!("{name} 2–150 MeV: mean {mean:.4}"));
        }
        if (worst - 1.0).abs() > 0.10 {
            failures.push(format!(
                "{name} 2–150 MeV: group at {at:.2} MeV reads {worst:.3}"
            ));
        }
        if !(0.98..=1.02).contains(&seam) {
            failures.push(format!(
                "{name}: 20 MeV seam group {seam:.3} outside [0.98, 1.02]"
            ));
        }
        // Resonance region, 1 keV–2 MeV: pinned.
        let (rmean, rworst, rat, _) = compare(&mg, &t, name, a, 1e-3, 2.0, -1.0);
        let &(_, lo, hi) = RESONANCE_PINS.iter().find(|p| p.0 == name).expect("pin");
        println!(
            "{name:<9} 1 keV–2 MeV: mean MG/pointwise {rmean:.4}, worst {rworst:.3} at {rat:.4} MeV (band {lo}-{hi})"
        );
        if !(lo..=hi).contains(&rmean) {
            failures.push(format!(
                "{name} 1 keV–2 MeV: mean {rmean:.4} outside [{lo}, {hi}]"
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "neutron collapse:\n  {}",
        failures.join("\n  ")
    );
}
