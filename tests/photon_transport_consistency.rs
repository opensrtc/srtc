//! The 3D Monte Carlo must reproduce its OWN photon cross sections.
//!
//! The photon counterpart of `neutron_transport_consistency`: an isotropic
//! photon point source deep inside a sphere far larger than the photon's
//! slowing-down length, so nothing leaks. The volume-integrated photon flux
//! Φ_g [cm per source] then obeys the P0 balance of the operator itself,
//!
//! ```text
//!   ρ σ_t,g Φ_g = S_g + Σ_g' ρ T₀[g'→g] Φ_g' + δ_{g,a} Σ_g' ρ A_g' Φ_g'
//! ```
//!
//! with A the library's annihilation-photon production (2 σ_pair) landing in
//! the 0.511 MeV group a. The tracker's track-length tally must converge to
//! that solution band by band: a sampler that draws the Compton outgoing
//! group, the absorption split or the annihilation yield differently from the
//! operator fails here whatever the photon data are.
//!
//! The electrons the photons make are stopped at birth: their bremsstrahlung
//! belongs to the continuous-slowing-down electron block, which a P0 photon
//! balance does not describe (in tungsten it doubles the 0.1–2 MeV photon
//! flux of a 5.5 MeV source). That leaves the photon block alone, which the
//! tracker must solve exactly.
#![cfg(feature = "geometry_3d")]

use std::path::Path;
use std::str::FromStr;

use geometry::DVec3;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use srtc_rs::adjoint::MultigroupData;
use srtc_rs::mc3d::config::WeightConfig;
use srtc_rs::mc3d::detector::{DetectorBank, VolumetricDetector};
use srtc_rs::mc3d::mgxs::{CrossSections, MultigroupXs};
use srtc_rs::mc3d::particle::Particle;
use srtc_rs::mc3d::track::{track_particle_3d, TrackOptions};
use srtc_rs::mc3d::{ParticleType, TransportMode};
use srtc_rs::physics::MaterialKind;

const DATA_DIR: &str = "data/processed/jendl-5";

fn histories() -> usize {
    std::env::var("SRTC_PHOTON_CONSISTENCY_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(100_000)
}

/// Deterministic infinite-medium photon flux (P0) for a unit source at
/// `e_mev`, and the photon group bounds [MeV].
fn operator_flux(m: &srtc_data::MultigroupMatrices, rho: f64, e_mev: f64) -> (Vec<f64>, Vec<f64>) {
    let (g0, ng) = (m.n_e(), m.n_g());
    let bounds: Vec<f64> = m.group_bounds_g.iter().map(|e| e / 1e6).collect();
    let gs = (0..ng)
        .find(|&g| e_mev <= bounds[g] && e_mev > bounds[g + 1])
        .expect("source on the photon mesh");
    let ga = (0..ng).find(|&g| 0.511 <= bounds[g] && 0.511 > bounds[g + 1]);
    let mut phi = vec![0.0; ng];
    // Pure downscatter apart from annihilation, which lands below the
    // source: two Gauss–Seidel sweeps settle it; iterate to be safe.
    for _ in 0..50 {
        let mut change = 0.0f64;
        let annihilation: f64 = (0..ng)
            .map(|g| rho * m.annihilation_production(g) * phi[g])
            .sum();
        for g in 0..ng {
            let to = g0 + g;
            let mut src = if g == gs { 1.0 } else { 0.0 };
            if Some(g) == ga {
                src += annihilation;
            }
            for gp in 0..ng {
                if gp != g {
                    src += rho * m.forward(0, g0 + gp, to) * phi[gp];
                }
            }
            let removal = rho * (m.sigma_total[to] - m.forward(0, to, to));
            let new = if removal > 0.0 { src / removal } else { 0.0 };
            change = change.max((new - phi[g]).abs() / new.abs().max(1e-300));
            phi[g] = new;
        }
        if change < 1e-12 {
            break;
        }
    }
    (phi, bounds)
}

/// MC volume-integrated photon flux per group [cm per source]: the photon
/// generation only — the source photon, its scattered photons and the
/// annihilation photons — with every electron stopped at birth, so the
/// tracker solves exactly the problem the photon-block balance describes.
fn mc_flux(mg: &MultigroupData, material: MaterialKind, e_mev: f64, n: usize) -> Vec<f64> {
    let id = material.id();
    let radius = 200.0;
    let geom = geometry::parse_geometry(&format!(
        "10 {id} -{} -1 imp=1.0\n20 0 1 -9 imp=1.0\n30 0 9 imp=0.0\nc\n1 so {radius}\n9 so {}\n",
        material.density_g_cm3(),
        radius + 10.0
    ))
    .expect("geometry");
    let xs = MultigroupXs::for_species(mg, ParticleType::Photon).expect("photon operator");
    let n_total = xs.n_groups();
    let n_e = xs.matrices_ref().n_e();
    let mut bank = DetectorBank::new();
    let mut vol = VolumetricDetector::new(1, "medium", 0, n_total);
    vol.region_volume = 1.0; // flux × 1 cm³ = track length
    vol.region_mass = 1.0;
    bank.volumetric_detectors.push(vol);
    let opts = TrackOptions {
        max_collisions: 100_000,
        ..Default::default()
    };
    let wcfg = WeightConfig::default();
    let mut rng = ChaCha8Rng::seed_from_u64(11);
    for _ in 0..n {
        let mu: f64 = 2.0 * rng.gen::<f64>() - 1.0;
        let phi: f64 = std::f64::consts::TAU * rng.gen::<f64>();
        let s = (1.0 - mu * mu).max(0.0).sqrt();
        let dir = DVec3::new(s * phi.cos(), s * phi.sin(), mu);
        let mut stack = vec![Particle::new(
            DVec3::ZERO,
            dir,
            e_mev,
            ParticleType::Photon,
            TransportMode::Forward,
            1.0,
        )];
        while let Some(mut p) = stack.pop() {
            let res = track_particle_3d(
                &mut p, &geom, &xs, None, &wcfg, &mut bank, None, None, &opts, &mut rng,
            );
            stack.extend(
                res.secondaries
                    .into_iter()
                    .filter(|s| s.particle_type == ParticleType::Photon),
            );
        }
    }
    let flux = &bank.volumetric_detectors[0].flux;
    let ng = mg.material(id).expect("material").n_g();
    (0..ng).map(|g| flux[n_e + g] / n as f64).collect()
}

fn check(name: &str, e_mev: f64, bands: &[(f64, f64)], tol: f64) {
    if !Path::new(DATA_DIR).join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("multigroup library unavailable");
        return;
    }
    let material = MaterialKind::from_str(name).expect("material");
    let mg = MultigroupData::load(Path::new(DATA_DIR)).expect("multigroup");
    let rho = MultigroupXs::for_species(&mg, ParticleType::Photon)
        .expect("operator")
        .density_of(material.id() as usize);
    let m = mg.material(material.id()).expect("material in library");
    let (det, bounds) = operator_flux(m, rho, e_mev);
    let mc = mc_flux(&mg, material, e_mev, histories());
    let band = |v: &[f64], lo: f64, hi: f64| -> f64 {
        (0..v.len())
            .filter(|&g| {
                let mid = (bounds[g] * bounds[g + 1]).sqrt();
                mid >= lo && mid < hi
            })
            .map(|g| v[g])
            .sum()
    };
    if std::env::var("SRTC_PHOTON_DUMP").is_ok() {
        for g in 0..det.len() {
            if det[g] > 1e-3 * det.iter().cloned().fold(0.0, f64::max) && bounds[g + 1] > 0.1 {
                println!(
                    "  g{g:3} {:.4}-{:.4} MeV operator {:.4e} MC {:.4e} ratio {:.3}",
                    bounds[g + 1],
                    bounds[g],
                    det[g],
                    mc[g],
                    mc[g] / det[g]
                );
            }
        }
    }
    let mut failures = Vec::new();
    for &(lo, hi) in bands {
        let (d, s) = (band(&det, lo, hi), band(&mc, lo, hi));
        let r = s / d;
        println!(
            "{name} {e_mev} MeV | {lo:>5}-{hi:<5} MeV: operator {d:.4e} MC {s:.4e} ratio {r:.3}"
        );
        let (least, most) = srtc_rs::testsupport::record_ratio(
            &format!("infinite {name}, {e_mev} MeV photons, {lo}-{hi} MeV flux: MC / own operator"),
            r,
            1.0 - tol,
            1.0 + tol,
        );
        if !(least..=most).contains(&r) {
            failures.push(format!("{lo}-{hi} MeV {r:.3}"));
        }
    }
    assert!(
        failures.is_empty(),
        "{name} {e_mev} MeV: MC photon flux departs from its own operator: {}",
        failures.join("; ")
    );
}

// Source energies sit inside a group: 1.0 MeV is a group edge, and an edge
// source lands one group apart in the operator and the tracker.

#[test]
fn iron_photons_match_the_operator() {
    check("Iron", 0.97, &[(0.1, 0.3), (0.3, 0.6), (0.6, 1.0)], 0.03);
}

#[test]
fn water_photons_match_the_operator() {
    check("water", 0.97, &[(0.1, 0.3), (0.3, 0.6), (0.6, 1.0)], 0.03);
}

/// 5.5 MeV in tungsten: pair production dominates, so the annihilation yield
/// carries the 0.3–0.6 MeV band.
#[test]
fn tungsten_pair_photons_match_the_operator() {
    check(
        "Tungsten",
        5.5,
        &[(0.1, 0.3), (0.3, 0.6), (0.6, 2.0), (2.0, 5.5)],
        0.04,
    );
}
