//! 3-D CSG adjoint MC dose-depth sweep on matched Al slab / spherical geometry.
//!
//! Runs the coupled multigroup adjoint MC (`MultigroupXs`) for the IRENE AP9/AE9
//! spectra across a set of shield depths and returns structured rows. (The former
//! 1-D deterministic S_N adjoint column was removed when that solver was retired;
//! this is the 3-D-only sweep used by the nuclear-data library comparison.)

#[cfg(feature = "geometry_3d")]
mod inner {
    use anyhow::{Context, Result};
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;
    use rayon::prelude::*;
    use std::path::Path;
    use std::sync::Arc;

    use crate::adjoint::data::MultigroupData as Data;
    use crate::adjoint::MultigroupData;
    use crate::io::{HistorySamplingMode, SpectrumPoint, TransportGeometry};
    use crate::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
    use crate::mc3d::detector::{DetectorBank, PointDetector};
    use crate::mc3d::mgxs::MultigroupXs;
    use crate::mc3d::slab::{build_shield_slab_geometry_with_mode, SiDetectorMode};
    use crate::mc3d::source::SourceSpectrum;
    use crate::mc3d::spherical_run::spherical_adjoint_dose_mm;
    use crate::mc3d::workflow::WorkflowRunner;
    use crate::mc3d::TransportMode;
    use crate::parallel::resolve_jobs;
    use crate::physics::{MaterialKind, ParticleKind, PhysicsTables};
    use crate::validation::shield2dose::{
        parse_irene_fluence, parse_shield2dose, resolve_case_files, scaled_mc3d_histories,
        slab_fluence_scale, SHIELD2DOSE_CASES,
    };
    use crate::{J_PER_KG_TO_RAD, MEV_TO_J};

    const G_PER_KG: f64 = 1.0e3;
    const SUMMARY_DEPTHS_MM: [f64; 5] = [0.1, 1.0, 10.0, 50.0, 100.0];

    fn rel_err_pct(computed: f64, reference: f64) -> f64 {
        if !computed.is_finite() || !reference.is_finite() || reference == 0.0 {
            f64::NAN
        } else {
            100.0 * (computed - reference) / reference
        }
    }

    /// One row of the 3-D adjoint MC dose-depth sweep.
    #[derive(Debug, Clone)]
    pub struct Adjoint3dRow {
        pub particle: ParticleKind,
        pub particle_label: String,
        pub shield_mm: f64,
        pub adj_3d_rad: f64,
        pub adj_3d_primary_rad: f64,
        pub adj_3d_photon_rad: f64,
        pub adj_3d_std_rad: f64,
        pub shield2dose_rad: f64,
        pub rel_3d_vs_s2d_pct: f64,
        pub histories_3d: usize,
    }

    #[derive(Clone)]
    struct Adjoint3dDepthTask {
        particle: ParticleKind,
        particle_label: &'static str,
        shield_mm: f64,
        shield2dose_rad: f64,
        histories_3d: usize,
        task_seed: u64,
        scaled_fluence: Arc<Vec<SpectrumPoint>>,
    }

    /// Run the IRENE AP9/AE9 3-D adjoint slab sweep and return structured rows.
    #[allow(clippy::too_many_arguments)]
    pub fn sweep_adjoint_3d_irene(
        export_dir: &Path,
        data_dir: &Path,
        mg_data_dir: &Path,
        output_stub: &Path,
        detector_thickness_cm: f64,
        transport_geometry: TransportGeometry,
        mc3d_histories: usize,
        seed: u64,
        all_depths: bool,
        depths_mm: &[f64],
        jobs: usize,
    ) -> Result<Vec<Adjoint3dRow>> {
        let fluence_scale = slab_fluence_scale(transport_geometry);
        let mg = Arc::new(MultigroupData::load(mg_data_dir)?);
        let tables = Arc::new(PhysicsTables::load(data_dir)?);

        let mut tasks: Vec<Adjoint3dDepthTask> = Vec::new();

        for case in SHIELD2DOSE_CASES.iter() {
            let (fluence_path, dose_path) = resolve_case_files(export_dir, case)?;
            let fluence = parse_irene_fluence(&fluence_path)?;
            let dose_depths = parse_shield2dose(&dose_path)?;
            let depths = filter_depths(&dose_depths, all_depths, depths_mm);

            let scaled_fluence: Arc<Vec<SpectrumPoint>> = Arc::new(
                fluence
                    .iter()
                    .map(|p| SpectrumPoint {
                        energy_mev: p.energy_mev,
                        value: p.value * fluence_scale,
                    })
                    .collect(),
            );

            for (depth_index, shield_mm) in depths.iter().enumerate() {
                let shield2dose_rad = dose_depths
                    .iter()
                    .find(|(mm, _)| (mm - shield_mm).abs() < 0.05)
                    .map(|(_, r)| *r)
                    .unwrap_or(f64::NAN);
                let task_seed = seed
                    .wrapping_add((case.particle_label.as_bytes()[0] as u64).wrapping_mul(1_000))
                    .wrapping_add(depth_index as u64);
                let histories_3d = scaled_mc3d_histories(case.particle, *shield_mm, mc3d_histories);

                tasks.push(Adjoint3dDepthTask {
                    particle: case.particle,
                    particle_label: case.particle_label,
                    shield_mm: *shield_mm,
                    shield2dose_rad,
                    histories_3d,
                    task_seed,
                    scaled_fluence: Arc::clone(&scaled_fluence),
                });
            }
        }

        let worker_count = resolve_jobs(Some(jobs), tasks.len());
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(worker_count)
            .build()
            .context("building rayon thread pool for adjoint 3D sweep")?;

        let mut rows: Vec<Adjoint3dRow> = pool.install(|| {
            tasks
                .par_iter()
                .map(|task| {
                    run_adjoint_3d_depth_task(
                        task,
                        &mg,
                        &tables,
                        data_dir,
                        detector_thickness_cm,
                        transport_geometry,
                        output_stub,
                    )
                })
                .collect::<Result<Vec<_>>>()
        })?;
        rows.sort_by(|a, b| {
            a.particle_label.cmp(&b.particle_label).then(
                a.shield_mm
                    .partial_cmp(&b.shield_mm)
                    .unwrap_or(std::cmp::Ordering::Equal),
            )
        });

        Ok(rows)
    }

    #[allow(clippy::too_many_arguments)]
    fn run_adjoint_3d_depth_task(
        task: &Adjoint3dDepthTask,
        mg: &MultigroupData,
        tables: &PhysicsTables,
        data_dir: &Path,
        detector_thickness_cm: f64,
        transport_geometry: TransportGeometry,
        output_stub: &Path,
    ) -> Result<Adjoint3dRow> {
        let (adj_3d_rad, adj_3d_primary_rad, adj_3d_photon_rad, adj_3d_std) = if transport_geometry
            == TransportGeometry::Spherical4Pi
        {
            let adj = spherical_adjoint_dose_mm(
                task.shield_mm,
                &task.scaled_fluence,
                task.particle,
                mg,
                tables,
                data_dir,
                detector_thickness_cm,
                task.histories_3d,
                task.task_seed,
            )?;
            (adj.dose_rad_day, adj.dose_rad_day, 0.0, adj.dose_std_rad)
        } else {
            let task_stub = output_stub.join(format!(
                "adjoint3d_{}_{:.4}mm",
                task.particle_label, task.shield_mm
            ));
            std::fs::create_dir_all(&task_stub)
                .with_context(|| format!("creating adjoint 3D task dir {}", task_stub.display()))?;
            run_3d_adjoint_slab(
                task.shield_mm,
                &task.scaled_fluence,
                task.particle,
                mg,
                tables,
                data_dir,
                detector_thickness_cm,
                task.histories_3d,
                task.task_seed,
                &task_stub,
            )?
        };

        Ok(Adjoint3dRow {
            particle: task.particle,
            particle_label: task.particle_label.to_string(),
            shield_mm: task.shield_mm,
            adj_3d_rad,
            adj_3d_primary_rad,
            adj_3d_photon_rad,
            adj_3d_std_rad: adj_3d_std,
            shield2dose_rad: task.shield2dose_rad,
            rel_3d_vs_s2d_pct: rel_err_pct(adj_3d_rad, task.shield2dose_rad),
            histories_3d: task.histories_3d,
        })
    }

    fn filter_depths(all: &[(f64, f64)], use_all: bool, explicit: &[f64]) -> Vec<f64> {
        if !explicit.is_empty() {
            return explicit.to_vec();
        }
        if use_all {
            return all.iter().map(|(mm, _)| *mm).collect();
        }
        all.iter()
            .filter(|(mm, _)| SUMMARY_DEPTHS_MM.iter().any(|d| (d - mm).abs() < 0.05))
            .map(|(mm, _)| *mm)
            .collect()
    }

    /// Mask the Si detector response to one coupled particle block.
    fn particle_si_response(
        m: &srtc_data::MultigroupMatrices,
        tables: &PhysicsTables,
        particle: ParticleKind,
        detector_areal_g_cm2: f64,
    ) -> Vec<f64> {
        let full = Data::si_detector_response(m, tables, detector_areal_g_cm2);
        let mut masked = vec![0.0; full.len()];
        // Keep consistent with `spherical_run::mask_response_for_primary`: a
        // proton primary reaches the neutron block via the (p,xn) coupling, so
        // its response includes the neutron groups — without this the
        // neutron-carried dose is discarded at adjoint birth.
        let blocks: Vec<(usize, usize)> = match particle {
            ParticleKind::Electron => vec![(m.electron_base(), m.n_e())],
            ParticleKind::Photon => vec![(m.photon_base(), m.n_g())],
            ParticleKind::Proton => {
                vec![(m.hadron_base(), m.n_h()), (m.neutron_base(), m.n_n())]
            }
            ParticleKind::Neutron => vec![(m.neutron_base(), m.n_n())],
            _ => return masked,
        };
        for (base, n) in blocks {
            for g in 0..n.min(full.len().saturating_sub(base)) {
                masked[base + g] = full[base + g];
            }
        }
        masked
    }

    /// Run one adjoint MC pass and return `(mean_dose_rad, std_dose_rad)`.
    #[allow(clippy::too_many_arguments)]
    fn run_adjoint_pass(
        shield_cm: f64,
        fluence: &[SpectrumPoint],
        adjoint_species: ParticleKind,
        source_species: ParticleKind,
        response: Vec<f64>,
        n_groups: usize,
        mg: &MultigroupData,
        data_dir: &Path,
        detector_thickness_cm: f64,
        n_histories: usize,
        seed: u64,
        output_stub: &Path,
    ) -> Result<(f64, f64)> {
        let al_m = mg
            .material(MaterialKind::Al.id())
            .context("Al multigroup data missing")?;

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
            fluence,
            source_species,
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
            geometry_path: output_stub.join("stub.mcnp"),
            xs_path: data_dir.to_path_buf(),
            source_path: data_dir.to_path_buf(),
            output_path: output_stub.join("mc3d_stub.h5"),
            track_output: None,
            forward_source: None,
            source_sampling: HistorySamplingMode::FixedPerBin,
            weight: WeightConfig {
                detector_response: response,
                weight_diagnostics: false,
                ..WeightConfig::default()
            },
        };

        let xs = MultigroupXs::for_species(mg, adjoint_species)?;
        let stopping = PhysicsTables::load(data_dir).ok();
        let mut runner = WorkflowRunner::new(config, geometry, Box::new(xs), stopping, bank);
        runner.source_spectrum = Some(source);
        runner.particle_type = adjoint_species;
        runner.adjoint_direction_toward = Some(geometry::DVec3::NEG_Z);

        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let result = runner.run(&mut rng);

        let n = n_histories.max(1) as f64;
        let mean_score = result.weight_diag.adjoint_score_sum / n;
        let var = (result.weight_diag.adjoint_score_sq_sum / n - mean_score * mean_score).max(0.0);
        let score_se = (var / n).sqrt();
        let conv = MEV_TO_J * G_PER_KG * J_PER_KG_TO_RAD;
        Ok((mean_score * conv, score_se * conv))
    }

    /// Returns `(total_dose, primary_dose, photon_dose, se)`.
    /// For protons: photon_dose = 0.  For electrons: photon_dose is the
    /// bremsstrahlung contribution (adjoint photon → adjoint electron path).
    #[allow(clippy::too_many_arguments)]
    fn run_3d_adjoint_slab(
        shield_mm: f64,
        fluence: &[SpectrumPoint],
        particle: ParticleKind,
        mg: &MultigroupData,
        tables: &PhysicsTables,
        data_dir: &Path,
        detector_thickness_cm: f64,
        n_histories: usize,
        seed: u64,
        output_stub: &Path,
    ) -> Result<(f64, f64, f64, f64)> {
        let al_m = mg
            .material(MaterialKind::Al.id())
            .context("Al multigroup data missing")?;
        let n_groups = al_m.n_total;
        let detector_areal_g_cm2 = MaterialKind::Si.density_g_cm3() * detector_thickness_cm;
        let shield_cm = shield_mm / 10.0;

        // Primary pass: electrons/protons stopping in Si (R_e or R_p).
        let r_primary = particle_si_response(al_m, tables, particle, detector_areal_g_cm2);
        let (dose_primary, se_primary) = run_adjoint_pass(
            shield_cm,
            fluence,
            particle,
            particle,
            r_primary,
            n_groups,
            mg,
            data_dir,
            detector_thickness_cm,
            n_histories,
            seed,
            output_stub,
        )?;

        // Bremsstrahlung photon pass (electrons only).
        if particle == ParticleKind::Electron {
            let r_photon =
                particle_si_response(al_m, tables, ParticleKind::Photon, detector_areal_g_cm2);
            let (dose_photon, se_photon) = run_adjoint_pass(
                shield_cm,
                fluence,
                ParticleKind::Photon,
                ParticleKind::Electron,
                r_photon,
                n_groups,
                mg,
                data_dir,
                detector_thickness_cm,
                n_histories,
                seed.wrapping_add(0x6A09_E667), // decorrelated seed
                output_stub,
            )?;
            Ok((
                dose_primary + dose_photon,
                dose_primary,
                dose_photon,
                (se_primary * se_primary + se_photon * se_photon).sqrt(),
            ))
        } else {
            Ok((dose_primary, dose_primary, 0.0, se_primary))
        }
    }
}

#[cfg(feature = "geometry_3d")]
pub use inner::{sweep_adjoint_3d_irene, Adjoint3dRow};
