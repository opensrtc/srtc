//! Phase-0 proton range/Bragg diagnostic for the continuous-dE/dx work
//! (`docs/CONTINUOUS_DEDX_SCOPE.md`). Two levels, Geant4 as the reference at each:
//!
//! 1. **Single history** — [`dump_proton_track`] traces one mono-energetic proton
//!    normally into an Al slab and records every waypoint (depth, kinetic energy). This
//!    exposes the multigroup **group-jump** energy loss directly against Geant4's
//!    continuous slowdown: if the E-vs-depth tracks diverge, Geant4 is correct.
//! 2. **Small history** — [`proton_exit_energies`] runs N protons through a given Al
//!    thickness and returns the transmitted kinetic energies (the exit proton spectrum)
//!    plus the stopped fraction, so the spectral shape at each thickness can be compared.
//!
//! Geometry is the shared slab (`build_shield_slab_geometry_with_mode`): vacuum source
//! in front, Al shield `[0, t]`, exit at `z = t`.

use anyhow::Result;

use crate::adjoint::MultigroupData;
use crate::mc3d::config::WeightConfig;
use crate::mc3d::detector::DetectorBank;
use crate::mc3d::mgxs::MultigroupXs;
use crate::mc3d::particle::Particle;
use crate::mc3d::slab::{build_shield_slab_geometry_with_mode, SiDetectorMode};
use crate::mc3d::track::{track_particle_3d, TrackOptions};
use crate::mc3d::{DVec3, ParticleType, TransportMode};
use crate::physics::PhysicsTables;

use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;

/// One recorded step of a forward-proton track.
#[derive(Debug, Clone)]
pub struct ProtonStep {
    pub i: usize,
    /// Depth into the slab [mm] (Al front face = 0).
    pub z_mm: f64,
    /// Cumulative path length [mm].
    pub path_mm: f64,
    pub energy_mev: f64,
    /// Energy change over the segment into this waypoint [MeV].
    pub de_mev: f64,
    pub event: String,
}

fn track_one(
    energy_mev: f64,
    shield_mm: f64,
    xs: &MultigroupXs,
    tables: &PhysicsTables,
    seed: u64,
) -> crate::mc3d::track::TrackResult {
    let shield_cm = shield_mm / 10.0;
    let (geometry, _layout) =
        build_shield_slab_geometry_with_mode(shield_cm, 1e-3, 5.0, SiDetectorMode::Thin);
    let opts = TrackOptions {
        record_tracks: true,
        max_track_points: 16384,
        max_collisions: 200_000,
        // Default ON (matches production); opt out with SRTC_P_CHMS=0 / SRTC_P_CSD=0.
        proton_chms: std::env::var("SRTC_P_CHMS")
            .map(|v| v != "0")
            .unwrap_or(true),
        proton_csd: std::env::var("SRTC_P_CSD")
            .map(|v| v != "0")
            .unwrap_or(true),
        ..TrackOptions::default()
    };
    let wc = WeightConfig::default();
    // Launch just in front of the Al front face (z = 0⁻), normal incidence (+z).
    let start = DVec3::new(0.0, 0.0, -1.0e-4);
    let mut p = Particle::new(
        start,
        DVec3::new(0.0, 0.0, 1.0),
        energy_mev,
        ParticleType::Proton,
        TransportMode::Forward,
        1.0,
    );
    let mut bank = DetectorBank::new();
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    track_particle_3d(
        &mut p,
        &geometry,
        xs,
        Some(tables),
        &wc,
        &mut bank,
        None,
        None,
        &opts,
        &mut rng,
    )
}

/// Single-history track: depth, path, energy at every waypoint.
pub fn dump_proton_track(
    energy_mev: f64,
    shield_mm: f64,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    seed: u64,
) -> Result<Vec<ProtonStep>> {
    let xs = MultigroupXs::for_species(mg, ParticleType::Proton)?;
    let res = track_one(energy_mev, shield_mm, &xs, tables, seed);
    let mut out = Vec::new();
    let (mut path, mut prev_pos, mut prev_e) = (0.0_f64, DVec3::new(0.0, 0.0, -1.0e-4), energy_mev);
    for (i, w) in res.waypoints.iter().enumerate() {
        let pos = DVec3::new(w.position[0], w.position[1], w.position[2]);
        path += (pos - prev_pos).length();
        let event = format!("{:?}", w.event)
            .split_whitespace()
            .next()
            .unwrap_or("?")
            .to_string();
        out.push(ProtonStep {
            i,
            z_mm: pos.z * 10.0,
            path_mm: path * 10.0,
            energy_mev: w.energy,
            de_mev: w.energy - prev_e,
            event,
        });
        prev_pos = pos;
        prev_e = w.energy;
    }
    Ok(out)
}

/// Small-history transmitted spectrum: run `n` protons through `shield_mm` of Al and
/// return their kinetic energies [MeV] where the track first reaches the back face
/// `z = shield_mm`. Protons that stop inside are counted in `stopped` (not in the list).
pub fn proton_exit_energies(
    energy_mev: f64,
    shield_mm: f64,
    n: usize,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    seed0: u64,
) -> Result<(Vec<f64>, usize)> {
    let xs = MultigroupXs::for_species(mg, ParticleType::Proton)?;
    let z_back_cm = shield_mm / 10.0;
    let mut exits = Vec::new();
    let mut stopped = 0usize;
    for k in 0..n {
        let res = track_one(
            energy_mev,
            shield_mm,
            &xs,
            tables,
            seed0.wrapping_add(k as u64),
        );
        // Linear-interpolate the energy at the z = back-face crossing.
        let mut reached = false;
        let (mut pz, mut pe) = (-1.0e-4_f64, energy_mev);
        for w in &res.waypoints {
            let z = w.position[2];
            if z >= z_back_cm {
                let t = if (z - pz).abs() > 1e-12 {
                    ((z_back_cm - pz) / (z - pz)).clamp(0.0, 1.0)
                } else {
                    1.0
                };
                exits.push((pe + t * (w.energy - pe)).max(0.0));
                reached = true;
                break;
            }
            pz = z;
            pe = w.energy;
        }
        if !reached {
            stopped += 1;
        }
    }
    Ok((exits, stopped))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use std::path::Path;

    // CSDA range in Al [g/cm²] from Geant4's PSTAR stopping power, as an anchor.
    // mm Al = range[g/cm²] / 2.699 * 10.
    fn pstar_range_mm_al(e_mev: f64) -> Option<f64> {
        let tbl = [(10.0, 0.1707), (30.0, 1.187), (60.0, 4.061), (100.0, 10.02)];
        tbl.iter()
            .find(|(e, _)| (*e - e_mev).abs() < 1e-6)
            .map(|(_, r)| r / 2.699 * 10.0)
    }

    #[test]
    #[ignore = "diagnostic: prints, asserts nothing; run explicitly with physics libraries present"]
    fn proton_range_phase0() {
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries unavailable");
            return;
        }
        let dd = Path::new("data/processed/jendl-5");
        let mg = MultigroupData::load(dd).expect("mg");
        let tables = PhysicsTables::load(dd).expect("tables");
        let out_dir = std::env::var("SRTC_OUT").unwrap_or_else(|_| ".".into());
        let energies: Vec<f64> = std::env::var("SRTC_E_MEV")
            .ok()
            .map(|s| s.split(',').filter_map(|x| x.trim().parse().ok()).collect())
            .unwrap_or_else(|| vec![30.0, 60.0]);

        for &e0 in &energies {
            // Slab thick enough to stop the proton (1.5× the PSTAR range, or 12 mm).
            let shield_mm = pstar_range_mm_al(e0).map(|r| r * 1.5).unwrap_or(12.0);
            // 1) single-track E-vs-depth
            let steps = dump_proton_track(e0, shield_mm, &mg, &tables, 1).expect("track");
            let tpath = format!("{out_dir}/srtc_proton_track_{e0:.0}MeV.csv");
            let mut f = std::fs::File::create(&tpath).unwrap();
            writeln!(f, "i,z_mm,path_mm,energy_mev,de_mev,event").unwrap();
            for s in &steps {
                writeln!(
                    f,
                    "{},{:.5},{:.5},{:.6},{:.6},{}",
                    s.i, s.z_mm, s.path_mm, s.energy_mev, s.de_mev, s.event
                )
                .unwrap();
            }
            let last_z = steps.last().map(|s| s.z_mm).unwrap_or(0.0);
            eprintln!(
                "E0={e0} MeV  shield={shield_mm:.2} mm  SRTC last-z={last_z:.3} mm  \
                 PSTAR range={:.3} mm  ({} steps) -> {tpath}",
                pstar_range_mm_al(e0).unwrap_or(f64::NAN),
                steps.len()
            );

            // 2) transmitted spectrum at several thicknesses (< range)
            let rng_mm = pstar_range_mm_al(e0).unwrap_or(shield_mm);
            let spath = format!("{out_dir}/srtc_proton_exit_{e0:.0}MeV.csv");
            let mut sf = std::fs::File::create(&spath).unwrap();
            writeln!(sf, "thickness_mm,n,stopped,mean_exit_mev,exit_energies_mev").unwrap();
            for frac in [0.25, 0.5, 0.75, 0.9] {
                let t = rng_mm * frac;
                let (exits, stopped) =
                    proton_exit_energies(e0, t, 2000, &mg, &tables, 1000).expect("exit");
                let mean = if exits.is_empty() {
                    0.0
                } else {
                    exits.iter().sum::<f64>() / exits.len() as f64
                };
                let joined = exits
                    .iter()
                    .map(|e| format!("{e:.4}"))
                    .collect::<Vec<_>>()
                    .join(" ");
                writeln!(sf, "{t:.4},{},{stopped},{mean:.4},{joined}", exits.len()).unwrap();
                eprintln!(
                    "  t={t:.3} mm  transmitted={}  stopped={stopped}  mean_exit={mean:.3} MeV",
                    exits.len()
                );
            }
            eprintln!("  -> {spath}");
        }
    }
}
