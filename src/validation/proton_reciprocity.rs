//! Forward ↔ adjoint **proton** dose-depth reciprocity on a matched Al slab.
//!
//! Validates the adjoint-mode proton physics added for issues #2b (forward-peaking
//! CH-MS) and #2 (continuous dE/dx): the reverse CSD *gains* energy (`E += S·ρ·step`)
//! and the CH-MS is mode-symmetric. The 3-D multigroup adjoint operator is the
//! transpose of the forward operator, so for the same source spectrum and Si response
//!
//!   Dose_forward(detector ← source)  ==  Dose_adjoint(source ← response)
//!
//! A flat `shape_ratio = fwd_norm/adj_norm ≈ 1` across depth means the reverse CSD +
//! CH-MS are consistent with the forward; a drift localises an adjoint problem.
//! Both legs read `SRTC_P_CHMS` / `SRTC_P_CSD`, so the test exercises the new physics.

#[cfg(feature = "geometry_3d")]
mod inner {
    use anyhow::{Context, Result};
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;
    use std::path::Path;

    use crate::adjoint::data::MultigroupData as Data;
    use crate::adjoint::MultigroupData;
    use crate::io::{HistorySamplingMode, SpectrumPoint};
    use crate::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
    use crate::mc3d::detector::{DetectorBank, PointDetector, VolumetricDetector};
    use crate::mc3d::mgxs::MultigroupXs;
    use crate::mc3d::slab::{build_shield_slab_geometry_with_mode, SiDetectorMode};
    use crate::mc3d::source::SourceSpectrum;
    use crate::mc3d::workflow::WorkflowRunner;
    use crate::mc3d::{ParticleType, TransportMode};
    use crate::physics::{MaterialKind, PhysicsTables};
    use crate::{J_PER_KG_TO_RAD, MEV_TO_J};

    const G_PER_KG: f64 = 1.0e3;

    /// Forward proton Si dose proxy: fold the per-group hadron flux with the areal Si
    /// response (same functional the adjoint leg seeds with), [MeV·cm²/g per source].
    #[allow(clippy::too_many_arguments)]
    fn forward_proton_si_dose(
        e0_mev: f64,
        shield_mm: f64,
        mg: &MultigroupData,
        tables: &PhysicsTables,
        data_dir: &Path,
        detector_thickness_cm: f64,
        n_histories: usize,
        seed: u64,
    ) -> Result<f64> {
        let al_m = mg
            .material(MaterialKind::Al.id())
            .context("Al mg missing")?;
        let n_groups = al_m.n_total;
        let shield_cm = shield_mm / 10.0;
        let (geometry, layout) = build_shield_slab_geometry_with_mode(
            shield_cm,
            detector_thickness_cm,
            50.0,
            SiDetectorMode::Transport,
        );

        let mut bank = DetectorBank::new();
        let mut vol = VolumetricDetector::new(1, "si", layout.detector_region, n_groups);
        vol.region_volume = 1.0;
        vol.region_mass = 1.0;
        bank.volumetric_detectors.push(vol);

        let mono = [SpectrumPoint {
            energy_mev: e0_mev,
            value: 1.0,
        }];
        let source = SourceSpectrum::from_irene_fluence(
            al_m,
            &mono,
            ParticleType::Proton,
            Some(layout.source_region),
            1.0,
        );

        let config = TransportConfig {
            mesh_tallies: Vec::new(),
            charging: Default::default(),
            displacement_damage: Default::default(),
            seed: None,
            mode: TransportMode::Forward,
            workflow: WorkflowMode::PureForward,
            n_histories,
            geometry_path: data_dir.join("precip_fwd.mcnp"),
            xs_path: data_dir.to_path_buf(),
            source_path: data_dir.to_path_buf(),
            output_path: data_dir.join("precip_fwd.h5"),
            track_output: None,
            forward_source: None,
            source_sampling: HistorySamplingMode::Population,
            weight: WeightConfig::default(),
        };

        let xs = MultigroupXs::for_species(mg, ParticleType::Proton)?;
        let mut runner =
            WorkflowRunner::new(config, geometry, Box::new(xs), Some(tables.clone()), bank);
        runner.source_spectrum = Some(source);
        runner.forward_source_region = Some(layout.source_region);
        runner.particle_type = ParticleType::Proton;

        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        runner.run(&mut rng);

        let det = &runner.detectors.volumetric_detectors[0];
        let detector_areal = MaterialKind::Si.density_g_cm3() * detector_thickness_cm;
        let response = Data::si_detector_response(al_m, tables, detector_areal);
        let (base, nh) = (al_m.hadron_base(), al_m.n_h());
        let mut dose = 0.0;
        for g in 0..nh {
            let gi = base + g;
            dose +=
                det.flux.get(gi).copied().unwrap_or(0.0) * response.get(gi).copied().unwrap_or(0.0);
        }
        Ok(dose / n_histories.max(1) as f64)
    }

    /// Adjoint proton Si dose [rad] at one slab depth (proton response estimator).
    #[allow(clippy::too_many_arguments)]
    fn adjoint_proton_dose(
        e0_mev: f64,
        shield_mm: f64,
        mg: &MultigroupData,
        tables: &PhysicsTables,
        data_dir: &Path,
        detector_thickness_cm: f64,
        n_histories: usize,
        seed: u64,
    ) -> Result<(f64, f64)> {
        let al_m = mg
            .material(MaterialKind::Al.id())
            .context("Al mg missing")?;
        let n_groups = al_m.n_total;
        let detector_areal = MaterialKind::Si.density_g_cm3() * detector_thickness_cm;
        let shield_cm = shield_mm / 10.0;

        let mono = [SpectrumPoint {
            energy_mev: e0_mev,
            value: 1.0,
        }];
        // Si response masked to the hadron block (matches the forward fold).
        let full = Data::si_detector_response(al_m, tables, detector_areal);
        let mut response = vec![0.0; full.len()];
        let (base, nh) = (al_m.hadron_base(), al_m.n_h());
        for g in 0..nh.min(full.len().saturating_sub(base)) {
            response[base + g] = full[base + g];
        }

        let (geometry, layout) = build_shield_slab_geometry_with_mode(
            shield_cm,
            detector_thickness_cm,
            50.0,
            SiDetectorMode::Thin,
        );
        let mut bank = DetectorBank::new();
        bank.point_detectors.push(PointDetector::new(
            1,
            "Si",
            layout.detector_position,
            n_groups,
        ));

        let source = SourceSpectrum::from_irene_fluence(
            al_m,
            &mono,
            ParticleType::Proton,
            Some(layout.source_region),
            1.0,
        );

        let config = TransportConfig {
            mesh_tallies: Vec::new(),
            charging: Default::default(),
            displacement_damage: Default::default(),
            seed: None,
            mode: TransportMode::Adjoint,
            workflow: WorkflowMode::PureAdjoint,
            n_histories,
            geometry_path: data_dir.join("precip_adj.mcnp"),
            xs_path: data_dir.to_path_buf(),
            source_path: data_dir.to_path_buf(),
            output_path: data_dir.join("precip_adj.h5"),
            track_output: None,
            forward_source: None,
            source_sampling: HistorySamplingMode::FixedPerBin,
            weight: WeightConfig {
                detector_response: response,
                weight_diagnostics: false,
                ..WeightConfig::default()
            },
        };

        let xs = MultigroupXs::for_species(mg, ParticleType::Proton)?;
        let stopping = PhysicsTables::load(data_dir).ok();
        let mut runner = WorkflowRunner::new(config, geometry, Box::new(xs), stopping, bank);
        runner.source_spectrum = Some(source);
        runner.particle_type = ParticleType::Proton;
        runner.adjoint_direction_toward = Some(geometry::DVec3::NEG_Z);

        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let result = runner.run(&mut rng);
        let n = n_histories.max(1) as f64;
        let mean = result.weight_diag.adjoint_score_sum / n;
        let var = (result.weight_diag.adjoint_score_sq_sum / n - mean * mean).max(0.0);
        let se = (var / n).sqrt();
        let conv = MEV_TO_J * G_PER_KG * J_PER_KG_TO_RAD;
        Ok((mean * conv, se * conv))
    }

    /// One depth of the proton forward↔adjoint reciprocity sweep.
    #[derive(Debug, Clone)]
    pub struct ProtonReciprocityRow {
        pub shield_mm: f64,
        pub fwd_si: f64,
        pub adj_rad: f64,
        pub fwd_norm: f64,
        pub adj_norm: f64,
        pub shape_ratio: f64,
    }

    /// Forward↔adjoint proton dose-depth reciprocity sweep for a mono proton.
    #[allow(clippy::too_many_arguments)]
    pub fn proton_reciprocity_sweep(
        mg: &MultigroupData,
        tables: &PhysicsTables,
        data_dir: &Path,
        e0_mev: f64,
        depths_mm: &[f64],
        detector_thickness_cm: f64,
        histories: usize,
        seed: u64,
    ) -> Result<Vec<ProtonReciprocityRow>> {
        let mut rows = Vec::new();
        for (i, &shield_mm) in depths_mm.iter().enumerate() {
            let task_seed = seed.wrapping_add(i as u64 * 7919);
            let fwd = forward_proton_si_dose(
                e0_mev,
                shield_mm,
                mg,
                tables,
                data_dir,
                detector_thickness_cm,
                histories,
                task_seed,
            )?;
            let (adj, _se) = adjoint_proton_dose(
                e0_mev,
                shield_mm,
                mg,
                tables,
                data_dir,
                detector_thickness_cm,
                histories,
                task_seed.wrapping_add(0x9E37_79B9),
            )?;
            rows.push(ProtonReciprocityRow {
                shield_mm,
                fwd_si: fwd,
                adj_rad: adj,
                fwd_norm: f64::NAN,
                adj_norm: f64::NAN,
                shape_ratio: f64::NAN,
            });
        }
        if let Some(first) = rows.first().cloned() {
            for r in rows.iter_mut() {
                r.fwd_norm = if first.fwd_si != 0.0 {
                    r.fwd_si / first.fwd_si
                } else {
                    f64::NAN
                };
                r.adj_norm = if first.adj_rad != 0.0 {
                    r.adj_rad / first.adj_rad
                } else {
                    f64::NAN
                };
                r.shape_ratio = if r.adj_norm != 0.0 && r.adj_norm.is_finite() {
                    r.fwd_norm / r.adj_norm
                } else {
                    f64::NAN
                };
            }
        }
        Ok(rows)
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        #[test]
        #[ignore = "diagnostic: prints, asserts nothing; run explicitly with physics libraries + SRTC_P_CHMS/SRTC_P_CSD"]
        fn proton_reciprocity() {
            if !crate::processed_libraries_present() {
                crate::testsupport::note_skip("physics libraries unavailable");
                return;
            }
            let dd = Path::new("data/processed/jendl-5");
            let mg = MultigroupData::load(dd).expect("mg");
            let tables = PhysicsTables::load(dd).expect("tables");
            let e0 = std::env::var("SRTC_E_MEV")
                .ok()
                .and_then(|s| s.parse().ok())
                .unwrap_or(30.0);
            let depths = [0.5_f64, 1.0, 2.0, 3.0];
            let rows = proton_reciprocity_sweep(&mg, &tables, dd, e0, &depths, 0.02, 20_000, 7)
                .expect("sweep");
            eprintln!(
                "\n=== proton forward↔adjoint reciprocity ({e0} MeV, Al slab)  \
                 P_CHMS={} P_CSD={} ===",
                std::env::var("SRTC_P_CHMS").unwrap_or_default(),
                std::env::var("SRTC_P_CSD").unwrap_or_default()
            );
            eprintln!("  shield_mm    fwd_si      adj_rad    fwd_norm  adj_norm  shape_ratio");
            for r in &rows {
                eprintln!(
                    "  {:8.2} {:11.4e} {:11.4e} {:9.3} {:9.3} {:11.3}",
                    r.shield_mm, r.fwd_si, r.adj_rad, r.fwd_norm, r.adj_norm, r.shape_ratio
                );
            }
        }
    }
}

#[cfg(feature = "geometry_3d")]
pub use inner::{proton_reciprocity_sweep, ProtonReciprocityRow};
