//! Absolute forward ↔ adjoint consistency of the 3D PHOTON transport
//! (issue #25, 2026-12-19).
//!
//! `reciprocity_absolute_3d` checks electrons; nothing checked a photon
//! environment, and the adjoint photon operator was not the transpose of the
//! forward one in two ways:
//!
//! - **The collision weight was clamped at 1.** The adjoint multiplies the
//!   weight by in-scatter ÷ σ_t at each collision. For photons that ratio
//!   exceeds 1 where forward photons pile up: every high-energy photon
//!   backscatters into 0.2–0.26 MeV, so in iron it is 1.25 at 0.27 MeV.
//!   Clamped, the groups one Compton scatter below a 300 keV line read 0.84 of
//!   the forward's own fold with both directions scattering isotropically.
//! - **The adjoint scattered photons isotropically** while the forward uses
//!   the Klein–Nishina moments. With the clamp gone: 0.974 isotropic, 1.006
//!   from the moments.
//!
//! A ±10% photon line through a shield sphere onto a Si ball. Forward: the
//! photon track-length flux in the ball folded with the Si photon kerma.
//! Adjoint: the same kerma as the response, born over the ball
//! (`SRTC_ADJ_WALL_ELECTRONS=0`: the default wall-electron response answers
//! for the ball's DEPOSIT, a different quantity behind a high-Z wall). Before
//! the fix this read 0.922 / 0.963 / 0.941 at 300 keV behind Fe 10 mm / Al
//! 8 mm / W 5 mm, and 0.997 / 1.003 / 0.974 at 1 MeV.
//!
//! The adjoint births are stratified (`SRTC_SPHERE_ADJ_STRAT=1`): births in
//! proportion to the response put almost all of them in keV groups that never
//! reach the line, ±5% for the histories that give ±0.7% here. That is also why
//! the issue's three-seed table read 15–25% low — 8% of it was real.
//!
//! Run: `cargo test --release --features geometry_3d --test photon_reciprocity_3d -- --nocapture`.

#![cfg(feature = "geometry_3d")]

use std::path::Path;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::io::{HistorySamplingMode, SpectrumPoint};
use srtc_rs::mc3d::coupled::species_range;
use srtc_rs::mc3d::spherical_forward_run::solid_si_sphere_forward_material_mm_with;
use srtc_rs::mc3d::spherical_run::{particle_si_response, spherical_adjoint_dose_ball_cm};
use srtc_rs::mc3d::ParticleType;
use srtc_rs::physics::{MaterialKind, PhysicsTables};

const DATA_DIR: &str = "data/processed/jendl-5";
/// MeV/g → rad, the unit both legs report in.
const MEV_PER_G_TO_RAD: f64 = 1.602_176_634e-8;
/// Detector ball radius [cm].
const BALL_CM: f64 = 0.1;

fn hist(var: &str, default: usize) -> usize {
    std::env::var(var)
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(default)
}

fn mean_se(v: &[f64]) -> (f64, f64) {
    let n = v.len() as f64;
    let m = v.iter().sum::<f64>() / n;
    let s = (v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (n * (n - 1.0).max(1.0))).sqrt();
    (m, s)
}

struct Case {
    material: MaterialKind,
    shield_mm: f64,
    e0_mev: f64,
    lo: f64,
    hi: f64,
}

/// Bands are ± 5% on rows measured at 0.994–1.009 ± 0.005 (Fe, Al) and
/// 0.999 ± 0.008 (W, 1 MeV), four seeds. W at 300 keV is left out: 5 mm of
/// tungsten passes too few 300 keV photons for a forward leg this short
/// (1.03 ± 0.03).
const CASES: [Case; 5] = [
    Case {
        material: MaterialKind::Iron,
        shield_mm: 10.0,
        e0_mev: 0.3,
        lo: 0.95,
        hi: 1.05,
    },
    Case {
        material: MaterialKind::Iron,
        shield_mm: 10.0,
        e0_mev: 1.0,
        lo: 0.95,
        hi: 1.05,
    },
    Case {
        material: MaterialKind::Al,
        shield_mm: 8.0,
        e0_mev: 0.3,
        lo: 0.95,
        hi: 1.05,
    },
    Case {
        material: MaterialKind::Al,
        shield_mm: 8.0,
        e0_mev: 1.0,
        lo: 0.95,
        hi: 1.05,
    },
    Case {
        material: MaterialKind::Tungsten,
        shield_mm: 5.0,
        e0_mev: 1.0,
        lo: 0.95,
        hi: 1.05,
    },
];

#[test]
fn photon_forward_adjoint_absolute_reciprocity() {
    let data = Path::new(DATA_DIR);
    if !data.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("multigroup data unavailable");
        return;
    }
    // One test in this binary, so the process environment is its own.
    std::env::set_var("SRTC_ADJ_WALL_ELECTRONS", "0");
    std::env::set_var("SRTC_SPHERE_ADJ_STRAT", "1");
    std::env::set_var("SRTC_ADJ_ADAPTIVE", "0");
    if std::env::var("SRTC_SPHERE_FWD_JOBS").is_err() {
        let jobs = std::thread::available_parallelism().map_or(1, |n| n.get());
        std::env::set_var("SRTC_SPHERE_FWD_JOBS", jobs.to_string());
    }
    let mg = MultigroupData::load(data).expect("multigroup");
    let tables = PhysicsTables::load(data).expect("tables");
    let n_fwd = hist("SRTC_PHOTON_RECIP_FWD", 400_000);
    // Per response group (about 100 groups can reach a 300 keV line).
    let n_adj = hist("SRTC_PHOTON_RECIP_ADJ", 1_267);
    let seeds = hist("SRTC_PHOTON_RECIP_SEEDS", 4) as u64;

    let mut failures = Vec::new();
    for c in &CASES {
        let m = mg.material(c.material.id()).expect("shield multigroup");
        // A thin detector: the ball is modelled, and photon kerma has no cap.
        let resp = particle_si_response(m, &tables, ParticleType::Photon, 0.0);
        let (g0, g1) = species_range(m, ParticleType::Photon).expect("photon block");
        let fluence = vec![
            SpectrumPoint {
                energy_mev: 0.9 * c.e0_mev,
                value: 1.0,
            },
            SpectrumPoint {
                energy_mev: 1.1 * c.e0_mev,
                value: 1.0,
            },
        ];
        // The source sits on the outer surface: R of shield outside the ball.
        let r_out = c.shield_mm / 10.0 + BALL_CM;
        let area = std::f64::consts::PI * r_out * r_out;
        let fwd: Vec<f64> = (0..seeds)
            .map(|k| {
                let r = solid_si_sphere_forward_material_mm_with(
                    c.material,
                    c.shield_mm,
                    BALL_CM,
                    &fluence,
                    ParticleType::Photon,
                    &mg,
                    &tables,
                    data,
                    n_fwd,
                    1000 + k,
                    HistorySamplingMode::FixedPerBin,
                    false,
                )
                .expect("forward run");
                (g0..g1).map(|g| resp[g] * r.flux_by_group[g]).sum::<f64>()
                    * area
                    * MEV_PER_G_TO_RAD
            })
            .collect();
        let adj: Vec<f64> = (0..seeds)
            .map(|k| {
                spherical_adjoint_dose_ball_cm(
                    c.material,
                    c.shield_mm / 10.0,
                    BALL_CM,
                    &fluence,
                    ParticleType::Photon,
                    &mg,
                    &tables,
                    data,
                    0.0,
                    n_adj,
                    2000 + k,
                )
                .expect("adjoint run")
                .dose_rad_day
            })
            .collect();
        let (f, f_se) = mean_se(&fwd);
        let (a, a_se) = mean_se(&adj);
        let ratio = a / f;
        let sigma = ratio * ((a_se / a).powi(2) + (f_se / f).powi(2)).sqrt();
        eprintln!(
            "photon recip {} {} mm {} MeV: forward kerma fold {f:.4e} ± {f_se:.1e}, adjoint {a:.4e} ± {a_se:.1e}, adj/fwd {ratio:.3} ± {sigma:.3} (band {:.2}-{:.2})",
            c.material.name(),
            c.shield_mm,
            c.e0_mev,
            c.lo,
            c.hi
        );
        let (lo, hi) = srtc_rs::testsupport::record_comparison(
            &format!(
                "3D photon adjoint vs forward kerma fold, {} {} mm, {} MeV line",
                c.material.name(),
                c.shield_mm,
                c.e0_mev
            ),
            a,
            f,
            c.lo,
            c.hi,
        );
        if !(lo..=hi).contains(&ratio) {
            failures.push(format!(
                "{} {} mm {} MeV: adj/fwd {ratio:.3} ± {sigma:.3} outside [{:.2}, {:.2}]",
                c.material.name(),
                c.shield_mm,
                c.e0_mev,
                lo,
                hi
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "3D photon forward/adjoint reciprocity broke:\n{}",
        failures.join("\n")
    );
}
