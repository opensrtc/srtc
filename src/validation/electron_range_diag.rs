//! Single-electron CSDA-range diagnostic for the 3D multigroup MC.
//!
//! Geometry/normalization-independent check of the electron energy-loss rate:
//! track a pencil beam of mono-energetic electrons into an Al slab and measure
//! the mean in-slab **path length** to stopping. For continuous slowing-down the
//! path length equals the CSDA range regardless of scattering, so this isolates
//! the energy-loss physics from geometry, source normalization, and bremsstrahlung.
//!
//! Findings (2 MeV e⁻ in Al, CSDA range ≈ 3.76 mm):
//! - operator-split CSD travels ~3× the CSDA range before stopping (loses energy
//!   too slowly → over-penetrates → 3D-adjoint over-prediction);
//! - matrix CSD (`SRTC_DISABLE_E_CSD`) gives path ≈ CSDA range (correct);
//! - both modes back-scatter ~45% (vs physical ~5–10%) — a separate over-diffusion
//!   (elastic scatter / transport-correction) bug.
#![cfg(feature = "geometry_3d")]

use anyhow::{Context, Result};
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;

use crate::adjoint::MultigroupData;
use crate::mc3d::config::WeightConfig;
use crate::mc3d::detector::DetectorBank;
use crate::mc3d::mgxs::MultigroupXs;
use crate::mc3d::particle::Particle;
use crate::mc3d::slab::{build_shield_slab_geometry_with_mode, SiDetectorMode};
use crate::mc3d::track::{track_particle_3d, TrackEvent, TrackOptions};
use crate::mc3d::{DVec3, ParticleType, TransportMode};
use crate::physics::{MaterialKind, PhysicsTables};

/// Result of the electron range diagnostic.
#[derive(Debug, Clone)]
pub struct ElectronRangeStats {
    pub e0_mev: f64,
    pub csda_range_mm: f64,
    pub mean_in_al_path_mm: f64,
    /// Mean in-slab path length of electrons that *stop* inside the slab — the
    /// clean CSDA-range comparison (excludes backscattered/transmitted partials).
    pub mean_stopped_path_mm: f64,
    pub stop_in_al: usize,
    pub backscatter: usize,
    pub n_histories: usize,
    pub mean_final_energy_mev: f64,
}

/// Track `n` mono-energetic electrons into an `al_cm`-thick Al slab and return the
/// mean in-slab path length to stopping, the CSDA-range reference, and scatter stats.
/// `matrix_csd = true` routes energy loss through the transfer matrix (else the
/// operator-split continuous CSD).
pub fn electron_range_in_al(
    e0_mev: f64,
    matrix_csd: bool,
    n: usize,
    al_cm: f64,
    mg: &MultigroupData,
    tables: &PhysicsTables,
) -> Result<ElectronRangeStats> {
    let r_g = tables
        .csda_range_g_cm2(ParticleType::Electron, MaterialKind::Al, e0_mev)
        .context("CSDA range unavailable")?;
    let csda_range_mm = r_g / MaterialKind::Al.density_g_cm3() * 10.0;

    let (geometry, _layout) =
        build_shield_slab_geometry_with_mode(al_cm, 1e-3, 5.0, SiDetectorMode::Thin);
    let xs = MultigroupXs::for_species(mg, ParticleType::Electron)?;
    let wc = WeightConfig::default();
    let opts = TrackOptions {
        record_tracks: true,
        max_track_points: 8192,
        disable_electron_csd: matrix_csd,
        electron_chms: crate::mc3d::track::electron_chms_enabled(),
        max_collisions: std::env::var("SRTC_MAX_COLL")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(256),
        ..TrackOptions::default()
    };

    let (mut sum_path, mut stop_in_al, mut back, mut sum_efin) = (0.0f64, 0usize, 0usize, 0.0f64);
    let mut sum_stopped_path = 0.0f64;
    for i in 0..n {
        let mut rng = ChaCha8Rng::seed_from_u64(1000 + i as u64);
        let mut p = Particle::new(
            DVec3::new(0.0, 0.0, 1e-5),
            DVec3::new(0.0, 0.0, 1.0),
            e0_mev,
            ParticleType::Electron,
            TransportMode::Forward,
            1.0,
        );
        let mut bank = DetectorBank::new();
        let res = track_particle_3d(
            &mut p,
            &geometry,
            &xs,
            Some(tables),
            &wc,
            &mut bank,
            None,
            None,
            &opts,
            &mut rng,
        );
        let wp = &res.waypoints;
        if wp.len() < 2 {
            continue;
        }
        let last = wp.last().unwrap();
        let mut path = 0.0;
        for w in wp.windows(2) {
            let (a, b) = (w[0].position, w[1].position);
            if a[2] > 0.0 && a[2] < al_cm && b[2] > 0.0 && b[2] < al_cm {
                path +=
                    ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2) + (b[2] - a[2]).powi(2)).sqrt();
            }
        }
        sum_path += path;
        sum_efin += last.energy;
        let stopped = matches!(last.event, TrackEvent::Death)
            && last.position[2] > 0.0
            && last.position[2] < al_cm;
        if stopped {
            stop_in_al += 1;
            sum_stopped_path += path;
        }
        if last.position[2] <= 0.0 {
            back += 1;
        }
    }
    let nn = n.max(1) as f64;
    Ok(ElectronRangeStats {
        e0_mev,
        csda_range_mm,
        mean_in_al_path_mm: sum_path / nn * 10.0,
        mean_stopped_path_mm: sum_stopped_path / stop_in_al.max(1) as f64 * 10.0,
        stop_in_al,
        backscatter: back,
        n_histories: n,
        mean_final_energy_mev: sum_efin / nn,
    })
}

/// Clean slab depth-dose: mean energy deposited (per incident electron) in a thin
/// Si layer sitting behind `shield_cm` of Al, for a normal-incidence mono beam.
/// A slab removes the sphere harness's tiny-central-target sensitivity and source-
/// angle ambiguity — the planar detector captures all forward flux — so the shape
/// reflects the depth-dose transport alone. `SRTC_E_CHMS` / `SRTC_DISABLE_E_CSD`
/// honored via env.
pub fn slab_depth_dose_per_electron(
    e0_mev: f64,
    shield_cm: f64,
    det_cm: f64,
    n: usize,
    mg: &MultigroupData,
    tables: &PhysicsTables,
) -> Result<f64> {
    use crate::mc3d::detector::VolumetricDetector;
    let (geometry, layout) =
        build_shield_slab_geometry_with_mode(shield_cm, det_cm, 5.0, SiDetectorMode::Transport);
    let xs = MultigroupXs::for_species(mg, ParticleType::Electron)?;
    let wc = WeightConfig::default();
    let opts = TrackOptions {
        disable_electron_csd: std::env::var("SRTC_DISABLE_E_CSD")
            .map(|v| v == "1")
            .unwrap_or(false),
        electron_chms: crate::mc3d::track::electron_chms_enabled(),
        max_collisions: 4000,
        ..TrackOptions::default()
    };
    let mut total = 0.0f64;
    for i in 0..n {
        let mut rng = ChaCha8Rng::seed_from_u64(7000 + i as u64);
        let mut p = Particle::new(
            DVec3::new(0.0, 0.0, -1e-4),
            DVec3::new(0.0, 0.0, 1.0),
            e0_mev,
            ParticleType::Electron,
            TransportMode::Forward,
            1.0,
        );
        let mut bank = DetectorBank::new();
        let mut vol = VolumetricDetector::new(1, "si", layout.detector_region, 1024);
        vol.region_mass = 1.0;
        vol.region_volume = 1.0;
        bank.volumetric_detectors.push(vol);
        track_particle_3d(
            &mut p,
            &geometry,
            &xs,
            Some(tables),
            &wc,
            &mut bank,
            None,
            None,
            &opts,
            &mut rng,
        );
        total += bank.volumetric_detectors[0].dose.iter().sum::<f64>();
    }
    Ok(total / n.max(1) as f64)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    #[test]
    fn electron_range_diagnostic_runs() {
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries unavailable");
            return;
        }
        let dd = Path::new("data/processed/jendl-5");
        let mg = MultigroupData::load(dd).expect("mg");
        let tables = PhysicsTables::load(dd).expect("tables");
        let s = electron_range_in_al(2.0, false, 500, 0.8, &mg, &tables).expect("range");
        eprintln!(
            "op-split: csda={:.2}mm stopped_path={:.2}mm in_al_path={:.2}mm stop={}/{} back={} Efin={:.3}",
            s.csda_range_mm, s.mean_stopped_path_mm, s.mean_in_al_path_mm, s.stop_in_al, s.n_histories, s.backscatter, s.mean_final_energy_mev
        );
        assert!(s.csda_range_mm.is_finite() && s.csda_range_mm > 0.0);
        assert!(
            s.stop_in_al > 100,
            "too few electrons stopped in slab: {}",
            s.stop_in_al
        );
        // Bug A regression: operator-split electrons must stop within ~1 CSDA range
        // of path (not ~3× it). Before the elastic-snap / down-scatter-clamp fix in
        // track.rs this ratio was ~2-3×. Measured 0.99 (4.49 / 4.53 mm, fixed
        // seed, 2026-12-29). It read 0.863 while hard scatters counted towards
        // the collision cap, which ended electrons before they had stopped.
        // Path-length spread over the ~470 stoppers gives σ ≈ 1%.
        let ratio = s.mean_stopped_path_mm / s.csda_range_mm;
        assert!(
            (0.93..=1.05).contains(&ratio),
            "op-split stopped path {:.2} mm vs CSDA {:.2} mm (ratio {:.2}) — electron \
             energy-loss rate regressed (Bug A)",
            s.mean_stopped_path_mm,
            s.csda_range_mm,
            ratio
        );
    }

    /// CH-MS forward depth-dose vs the Geant4 solid-Al-sphere mono-2 MeV reference
    /// (`geant4/sphere_dose/out/mono_e2_g4.csv`), on the CLEAN observable:
    /// **dose per incident electron per kg** (MeV/kg/e⁻). This drops the R_s²
    /// fluence normalization (the confounder in a rad/day comparison) and, being
    /// the intensive dose, is detector-size independent — so the Geant4 per-depth
    /// detector scaling cancels too. SRTC = Σ `dose_mev_per_kg_by_group`; Geant4 =
    /// (edep_MeV / n_events) / det_mass. Run: `SRTC_E_CHMS=1 cargo test --release
    /// --features geometry_3d chms_depth_dose_vs_geant4 -- --nocapture --ignored`.
    #[test]
    #[ignore = "diagnostic: prints, asserts only that the doses are finite; slow multi-depth 3D forward sweep; run explicitly"]
    fn chms_depth_dose_vs_geant4() {
        use crate::io::{HistorySamplingMode, SpectrumPoint};
        use crate::mc3d::spherical_forward_run::solid_si_sphere_forward_mm;
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries unavailable");
            return;
        }
        let dd = Path::new("data/processed/jendl-5");
        let mg = MultigroupData::load(dd).expect("mg");
        let tables = PhysicsTables::load(dd).expect("tables");
        let chms = crate::mc3d::track::electron_chms_enabled();
        // Geant4 mono-2 MeV reference: (shield_mm, edep_MeV, n_events, det_mm[radius]).
        let g4: &[(f64, f64, f64, f64)] = &[
            (0.5, 956.7650, 2.0e6, 0.1),
            (1.0, 495.3270, 2.0e6, 0.1),
            (1.5, 976.7980, 2.0e6, 0.15),
            (2.0, 1617.346, 2.0e6, 0.2),
            (2.5, 2644.702, 2.5e6, 0.25),
            (3.0, 3155.220, 3.0e6, 0.3),
            (3.5, 2331.308, 3.5e6, 0.35),
            (4.0, 828.1220, 4.0e6, 0.4),
            (4.5, 116.1832, 4.5e6, 0.45),
            (5.0, 9.165820, 5.0e6, 0.5),
        ];
        // Geant4 clean dose = (edep/n_events) / det_mass [MeV/kg/e-].
        let si_rho = MaterialKind::Si.density_g_cm3();
        let g4_clean: Vec<f64> = g4
            .iter()
            .map(|&(_, edep, n, det_mm)| {
                let r_cm = det_mm / 10.0;
                let mass_kg = 4.0 / 3.0 * std::f64::consts::PI * r_cm.powi(3) * si_rho / 1000.0;
                (edep / n) / mass_kg
            })
            .collect();

        let mono = [SpectrumPoint {
            energy_mev: 2.0,
            value: 1.0,
        }];
        let mut srtc = Vec::new();
        for &(mm, _, _, det_mm) in g4 {
            let si_r_cm = det_mm / 10.0; // match Geant4 detector radius
            let r = solid_si_sphere_forward_mm(
                mm,
                si_r_cm,
                &mono,
                ParticleType::Electron,
                &mg,
                &tables,
                dd,
                300_000,
                12345,
                true,
                None,
                HistorySamplingMode::Population,
            )
            .expect("forward");
            srtc.push(r.dose_mev_per_kg_by_group.iter().sum::<f64>());
        }
        let (s0, g0) = (srtc[0], g4_clean[0]);
        eprintln!(
            "\nCH-MS={}  mono 2 MeV e- CLEAN depth-dose [MeV/kg/e-] vs Geant4 (norm 0.5 mm)",
            chms
        );
        eprintln!("  depth   SRTC_norm  G4_norm   SRTC/G4");
        for (i, &(mm, _, _, _)) in g4.iter().enumerate() {
            let sn = srtc[i] / s0;
            let gn = g4_clean[i] / g0;
            eprintln!(
                "  {:4.1}mm  {:8.3}  {:8.3}  {:7.2}",
                mm,
                sn,
                gn,
                sn / gn.max(1e-30)
            );
        }
        assert!(srtc.iter().all(|d| d.is_finite() && *d >= 0.0));
    }

    /// Clean slab depth-dose shape (mono 2 MeV e- in Al), normalized to the
    /// shallowest depth. Diagnoses Bug C (the 3D-forward depth-dose front-loading)
    /// in a geometry free of the sphere's tiny-target / source-angle confounders.
    #[test]
    #[ignore = "diagnostic: prints, asserts only that the doses are finite; slow multi-depth slab sweep; run explicitly"]
    fn slab_depth_dose_shape() {
        if !crate::processed_libraries_present() {
            return;
        }
        let dd = Path::new("data/processed/jendl-5");
        let mg = MultigroupData::load(dd).expect("mg");
        let tables = PhysicsTables::load(dd).expect("tables");
        let chms = crate::mc3d::track::electron_chms_enabled();
        let depths_mm = [0.2, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0];
        let dose: Vec<f64> = depths_mm
            .iter()
            .map(|&mm| {
                slab_depth_dose_per_electron(2.0, mm / 10.0, 0.02, 80_000, &mg, &tables)
                    .expect("slab dose")
            })
            .collect();
        let d0 = dose[0];
        eprintln!(
            "\nCH-MS={}  slab depth-dose (2 MeV e-, norm to 0.2 mm)",
            chms
        );
        eprintln!("  depth   dose_norm   (edep/e-)");
        for (i, &mm) in depths_mm.iter().enumerate() {
            eprintln!("  {:4.1}mm  {:9.3}   {:.3e}", mm, dose[i] / d0, dose[i]);
        }
        assert!(dose.iter().all(|d| d.is_finite() && *d >= 0.0));
    }
}
