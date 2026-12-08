//! Adjoint Monte Carlo dose at the centre of a cubic aluminum block.

use anyhow::Result;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use std::path::Path;

use crate::adjoint::MultigroupData;
use crate::io::{HistorySamplingMode, SpectrumPoint};
use crate::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
use crate::mc3d::detector::{DetectorBank, PointDetector};
use crate::mc3d::mgxs::MultigroupXs;
use crate::mc3d::slab::build_al_cube_geometry;
use crate::mc3d::source::SourceSpectrum;
use crate::mc3d::spherical_run::particle_si_response;
use crate::mc3d::workflow::WorkflowRunner;
use crate::mc3d::{ParticleType, TransportMode};
use crate::physics::{MaterialKind, PhysicsTables};
use crate::{J_PER_KG_TO_RAD, MEV_TO_J};

const G_PER_KG: f64 = 1.0e3;

#[derive(Debug, Clone, Copy)]
pub struct CubeAdjointDose {
    pub dose_rad_day: f64,
    pub dose_std_rad: f64,
}

#[derive(Debug, Clone)]
pub struct CubeAdjointResult {
    pub dose_rad_day: f64,
    pub dose_std_rad: f64,
    /// Per-group adjoint flux at the centre point detector (full coupled space).
    pub group_flux: Vec<f64>,
    pub group_flux_unc: Vec<f64>,
}

fn run_adjoint(
    half_side_cm: f64,
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    detector_areal_g_cm2: f64,
    n_histories: usize,
    seed: u64,
) -> Result<CubeAdjointResult> {
    let al_m = mg
        .material(MaterialKind::Al.id())
        .ok_or_else(|| anyhow::anyhow!("Al multigroup data missing"))?;
    let n_groups = al_m.n_total;
    let r_si = particle_si_response(al_m, tables, particle, detector_areal_g_cm2);

    let (geometry, layout) = build_al_cube_geometry(half_side_cm, 100.0);
    let mut bank = DetectorBank::new();
    bank.point_detectors.push(PointDetector::new(
        1,
        "center",
        layout.detector_position,
        n_groups,
    ));

    let source = SourceSpectrum::from_irene_fluence(
        al_m,
        fluence,
        particle,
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
        geometry_path: std::path::PathBuf::from("cube_stub.mcnp"),
        xs_path: data_dir.to_path_buf(),
        source_path: data_dir.to_path_buf(),
        output_path: std::path::PathBuf::from("cube_stub.h5"),
        track_output: None,
        forward_source: None,
        source_sampling: HistorySamplingMode::Population,
        weight: WeightConfig {
            detector_response: r_si,
            weight_diagnostics: false,
            ..WeightConfig::default()
        },
    };

    let xs = MultigroupXs::for_species(mg, particle)?;
    let stopping = PhysicsTables::load(data_dir).ok();
    let mut runner = WorkflowRunner::new(config, geometry, Box::new(xs), stopping, bank);
    runner.source_spectrum = Some(source);
    runner.particle_type = particle;
    runner.adjoint_direction_toward = None;
    // Parallel history workers, as the sphere harness (`SRTC_SPHERE_JOBS`
    // overrides): the cube ran single-threaded, which priced a 5% RSD out of
    // the raytrace-vs-adjoint gate (`tests/raytrace_vs_adjoint_shapes.rs`).
    runner.n_jobs = std::env::var("SRTC_SPHERE_JOBS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or_else(|| {
            std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(1)
        });

    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let result = runner.run(&mut rng);

    let n = n_histories.max(1) as f64;
    let mean_score = result.weight_diag.adjoint_score_sum / n;
    let var = (result.weight_diag.adjoint_score_sq_sum / n - mean_score * mean_score).max(0.0);
    let score_se = (var / n).sqrt();
    let conv = MEV_TO_J * G_PER_KG * J_PER_KG_TO_RAD;

    let det = result
        .detector_results
        .first()
        .ok_or_else(|| anyhow::anyhow!("cube adjoint missing point detector results"))?;

    Ok(CubeAdjointResult {
        dose_rad_day: mean_score * conv,
        dose_std_rad: score_se * conv,
        group_flux: det.flux.clone(),
        group_flux_unc: det.flux_unc.clone(),
    })
}

/// Adjoint MC dose at the centre of an Al cube with `half_side_cm` faces.
pub fn cube_adjoint_dose(
    half_side_cm: f64,
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    detector_thickness_cm: f64,
    n_histories: usize,
    seed: u64,
) -> Result<CubeAdjointDose> {
    let r = cube_adjoint_result(
        half_side_cm,
        fluence,
        particle,
        mg,
        tables,
        data_dir,
        detector_thickness_cm,
        n_histories,
        seed,
    )?;
    Ok(CubeAdjointDose {
        dose_rad_day: r.dose_rad_day,
        dose_std_rad: r.dose_std_rad,
    })
}

/// Adjoint MC dose and per-group flux at the cube-centre detector.
pub fn cube_adjoint_result(
    half_side_cm: f64,
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    detector_thickness_cm: f64,
    n_histories: usize,
    seed: u64,
) -> Result<CubeAdjointResult> {
    let detector_areal = MaterialKind::Si.density_g_cm3() * detector_thickness_cm;
    run_adjoint(
        half_side_cm,
        fluence,
        particle,
        mg,
        tables,
        data_dir,
        detector_areal,
        n_histories,
        seed,
    )
}
