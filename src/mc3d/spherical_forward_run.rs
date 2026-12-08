//! Forward Monte Carlo dose in a central Si sphere surrounded by an Al shell.

use anyhow::Result;
use geometry::{Geometry, TriMesh};
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use std::path::Path;
use std::sync::Arc;

use crate::adjoint::MultigroupData;
use crate::io::HistorySamplingMode;
use crate::io::SpectrumPoint;
use crate::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
use crate::mc3d::detector::{DetectorBank, VolumetricDetector};
use crate::mc3d::forward_source::stratified_history_count;
use crate::mc3d::mgxs::MultigroupXs;
use crate::mc3d::run_options::Mc3dRuntimeOptions;
use crate::mc3d::slab::{
    build_spherical_si_al_geometry, build_spherical_si_al_geometry_meshed,
    build_spherical_si_cluster_geometry, si_sphere_radius_from_slab_thickness,
    sphere_volume_and_mass, thickness_cm_from_g_cm2, thickness_cm_from_mm, SiClusterParams,
    SiSphericalLayout,
};
use crate::mc3d::source::SourceSpectrum;
use crate::mc3d::spherical_correction::SphericalExitCorrection;
use crate::mc3d::workflow::WorkflowRunner;
use crate::mc3d::{ParticleType, TransportMode};
use crate::physics::{MaterialKind, PhysicsTables};
use crate::{J_PER_KG_TO_RAD, MEV_TO_J};

#[derive(Debug, Clone, Copy)]
pub struct SphericalForwardDose {
    pub dose_rad_day: f64,
    pub dose_std_rad: f64,
}

/// Isotropic-boundary-source area factor `π R_s²`.
///
/// A cosine-inward [`crate::mc3d::forward_source::SphericalExteriorSource`] of
/// radius `R_s` produces a **uniform interior fluence `Φ = N/(π R_s²)`** per unit
/// source weight. The volumetric dose estimator sums `weight·edep/mass` over the
/// born particles and divides by `N`, giving a *per-source-particle* dose — so it
/// must be multiplied by `π R_s²` to become an absolute dose per unit incident
/// fluence. Omitting this made the 3D-forward dose scale as `1/R_s²` (i.e. with
/// detector/shield geometry), which is the normalization bug this corrects.
/// Matches the Geant4 `sphere_dose` normalization `dose = edep/mass · Φ · π R_s² / N`.
fn exterior_source_area_factor(exterior_radius_cm: f64) -> f64 {
    std::f64::consts::PI * exterior_radius_cm * exterior_radius_cm
}

/// Per-history mean → per-source estimate, for the sampling mode in use.
///
/// `FixedPerBin` births carry weight `current[g] / hpg`
/// (`run_spherical_exterior_forward`), so the weighted tally SUM over the run is
/// already the per-source estimate `Σ_g current[g]·⟨x⟩_g`. The volumetric
/// helpers below divide by the history count, so the mean must be multiplied
/// back by it. Before this, every absolute this module returned in FixedPerBin
/// mode scaled as 1/N (docs/ELECTRON_ADJOINT_CHMS_LOG.md, M5 fault 1).
/// `Population` births carry `Σ current` and its single /N is already right.
fn stratified_sum_scale(source_sampling: HistorySamplingMode, actual_histories: usize) -> f64 {
    match source_sampling {
        HistorySamplingMode::FixedPerBin => actual_histories.max(1) as f64,
        HistorySamplingMode::Population => 1.0,
    }
}

fn dose_from_volumetric(det: &VolumetricDetector, n_histories: usize) -> (f64, f64) {
    let n = n_histories.max(1) as f64;
    let sum: f64 = det.dose.iter().sum();
    // Per-HISTORY second moment. `det.dose_sq` is Σ of squared individual
    // score contributions — one per flight step — and a history deposits over
    // many correlated steps, so an error built on it came out about half the
    // real sample-to-sample spread (docs/EFFICIENCY_CAMPAIGN.md P2). Under
    // FixedPerBin this ignores the stratification, which can only overstate.
    let sum_sq: f64 = det.history_dose.total_sum_sq;
    let mean_mev_per_kg = sum / n;
    let var = (sum_sq / n - mean_mev_per_kg * mean_mev_per_kg).max(0.0);
    let se_mev_per_kg = (var / n).sqrt();
    let conv = MEV_TO_J * J_PER_KG_TO_RAD;
    (mean_mev_per_kg * conv, se_mev_per_kg * conv)
}

#[derive(Debug, Clone)]
pub struct SphericalSolidForwardResult {
    pub dose_rad_day: f64,
    pub dose_std_rad: f64,
    /// Track-length flux estimator per multigroup bin (per history).
    pub flux_by_group: Vec<f64>,
    /// Deposited energy per group [MeV/kg per history].
    pub dose_mev_per_kg_by_group: Vec<f64>,
    pub group_energies_mev: Vec<f64>,
    pub si_mass_kg: f64,
}

fn tally_from_volumetric(
    det: &VolumetricDetector,
    n_histories: usize,
    group_energies_mev: Vec<f64>,
) -> SphericalSolidForwardResult {
    let n = n_histories.max(1) as f64;
    let (dose_rad_day, dose_std_rad) = dose_from_volumetric(det, n_histories);
    SphericalSolidForwardResult {
        dose_rad_day,
        dose_std_rad,
        flux_by_group: det.flux.iter().map(|v| v / n).collect(),
        dose_mev_per_kg_by_group: det.dose.iter().map(|v| v / n).collect(),
        group_energies_mev,
        si_mass_kg: det.region_mass,
    }
}

/// 3D forward: **solid Si sphere** + Al shell + [`SphericalExteriorSource`] at the
/// Al outer surface (inward isotropic hemisphere, 4π space fluence on a sphere).
pub fn solid_si_sphere_forward_mm(
    shield_mm: f64,
    si_radius_cm: f64,
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    n_histories: usize,
    seed: u64,
    per_history_source: bool,
    runtime: Option<&Mc3dRuntimeOptions>,
    source_sampling: HistorySamplingMode,
) -> Result<SphericalSolidForwardResult> {
    let al_thickness_cm = thickness_cm_from_mm(shield_mm);
    let (geometry, layout) = build_spherical_si_al_geometry(si_radius_cm, al_thickness_cm, 100.0);
    solid_sphere_forward_core(
        geometry,
        layout,
        al_thickness_cm,
        fluence,
        particle,
        mg,
        tables,
        data_dir,
        n_histories,
        seed,
        per_history_source,
        runtime,
        source_sampling,
        true,
    )
}

/// [`solid_si_sphere_forward_mm`] with the shell made of `shield_material`
/// instead of aluminium — the forward twin of
/// `spherical_run::spherical_adjoint_dose_material_cm`, so a Fe or W sphere can
/// be read forward and adjoint against one Geant4 reference. The analytic
/// exit correction is aluminium-specific, so it is applied only to an
/// aluminium shell (and there `SRTC_SPHERE_NO_EXIT_CORR=1` still drops it).
#[allow(clippy::too_many_arguments)]
pub fn solid_si_sphere_forward_material_mm(
    shield_material: MaterialKind,
    shield_mm: f64,
    si_radius_cm: f64,
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    n_histories: usize,
    seed: u64,
    source_sampling: HistorySamplingMode,
) -> Result<SphericalSolidForwardResult> {
    solid_si_sphere_forward_material_mm_with(
        shield_material,
        shield_mm,
        si_radius_cm,
        fluence,
        particle,
        mg,
        tables,
        data_dir,
        n_histories,
        seed,
        source_sampling,
        shield_material == MaterialKind::Al,
    )
}

/// [`solid_si_sphere_forward_material_mm`] with the aluminium exit correction
/// requested explicitly: `false` transports every shield, aluminium included,
/// with no analytic correction — what a forward ↔ adjoint reciprocity check
/// needs, since the adjoint carries none.
#[allow(clippy::too_many_arguments)]
pub fn solid_si_sphere_forward_material_mm_with(
    shield_material: MaterialKind,
    shield_mm: f64,
    si_radius_cm: f64,
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    n_histories: usize,
    seed: u64,
    source_sampling: HistorySamplingMode,
    exit_correction: bool,
) -> Result<SphericalSolidForwardResult> {
    let thickness_cm = thickness_cm_from_mm(shield_mm);
    let (mut geometry, layout) = build_spherical_si_al_geometry(si_radius_cm, thickness_cm, 100.0);
    let shell = geometry
        .regions
        .iter_mut()
        .find(|r| r.name == "al_shell")
        .ok_or_else(|| anyhow::anyhow!("sphere geometry has no shell region"))?;
    shell.material_id = shield_material.id() as usize;
    // Diagnostic (`SRTC_FWD_DET_IN_SHIELD=1`): fill the central detector ball
    // with the shield material too — the geometry the point adjoint scores in
    // (a point inside the shield), for a like-for-like reciprocity check.
    if std::env::var("SRTC_FWD_DET_IN_SHIELD").as_deref() == Ok("1") {
        if let Some(det) = geometry.regions.iter_mut().find(|r| r.name == "si_sphere") {
            det.material_id = shield_material.id() as usize;
        }
    }
    solid_sphere_forward_core(
        geometry,
        layout,
        thickness_cm,
        fluence,
        particle,
        mg,
        tables,
        data_dir,
        n_histories,
        seed,
        false,
        None,
        source_sampling,
        exit_correction && shield_material == MaterialKind::Al,
    )
}

/// Forward dose in a solid Al sphere whose **outer boundary is a STEP-imported
/// mesh**, with a central analytic Si detector — the mesh twin of
/// [`solid_si_sphere_forward_mm`]. `shield_mm` is the Al sphere radius R and
/// `det_mm` the Si detector radius (both mm), matching the Geant4 solid-sphere
/// reference (`dose_depth.csv` columns `shield_mm`, `det_mm`). `al_mesh` is the
/// imported solid Al sphere of radius R (cm).
#[allow(clippy::too_many_arguments)]
pub fn meshed_al_sphere_forward_mm(
    shield_mm: f64,
    det_mm: f64,
    al_mesh: Arc<TriMesh>,
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    n_histories: usize,
    seed: u64,
    per_history_source: bool,
    runtime: Option<&Mc3dRuntimeOptions>,
    source_sampling: HistorySamplingMode,
) -> Result<SphericalSolidForwardResult> {
    let si_radius_cm = det_mm * 0.1; // mm → cm
    let al_outer_radius_cm = shield_mm * 0.1;
    let al_thickness_cm = (al_outer_radius_cm - si_radius_cm).max(1e-6);
    let (geometry, layout) =
        build_spherical_si_al_geometry_meshed(si_radius_cm, al_mesh, al_outer_radius_cm, 100.0);
    solid_sphere_forward_core(
        geometry,
        layout,
        al_thickness_cm,
        fluence,
        particle,
        mg,
        tables,
        data_dir,
        n_histories,
        seed,
        per_history_source,
        runtime,
        source_sampling,
        true,
    )
}

/// Shared forward-dose core for the solid-Al-sphere geometry (CSG or meshed).
/// Takes the pre-built `(geometry, layout)` and the radial Al thickness (for the
/// analytic shell exit correction); everything else is geometry-agnostic.
#[allow(clippy::too_many_arguments)]
fn solid_sphere_forward_core(
    geometry: Geometry,
    layout: SiSphericalLayout,
    al_thickness_cm: f64,
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    _data_dir: &Path,
    n_histories: usize,
    seed: u64,
    per_history_source: bool,
    runtime: Option<&Mc3dRuntimeOptions>,
    source_sampling: HistorySamplingMode,
    aluminium_shell: bool,
) -> Result<SphericalSolidForwardResult> {
    let al_m = mg
        .material(MaterialKind::Al.id())
        .ok_or_else(|| anyhow::anyhow!("Al multigroup data missing"))?;
    let n_groups = al_m.n_total;
    let group_energies_mev: Vec<f64> = al_m
        .group_energies()
        .iter()
        .map(|e_ev| e_ev / 1.0e6)
        .collect();

    let si_radius_cm = layout.si_radius_cm;
    let (si_volume_cm3, si_mass_kg) =
        sphere_volume_and_mass(si_radius_cm, MaterialKind::Si.density_g_cm3());

    let mut bank = DetectorBank::new();
    let mut vol = VolumetricDetector::new(1, "si_sphere", layout.detector_region, n_groups);
    vol.region_volume = si_volume_cm3;
    vol.region_mass = si_mass_kg;
    bank.volumetric_detectors.push(vol);

    let source = if per_history_source {
        let energy_mev = fluence
            .first()
            .map(|p| p.energy_mev)
            .unwrap_or(1.0)
            .max(1e-6);
        SourceSpectrum::mono_per_history(al_m, energy_mev, particle, Some(layout.source_region))
    } else {
        SourceSpectrum::from_irene_fluence(al_m, fluence, particle, Some(layout.source_region), 1.0)
    };

    let config = TransportConfig {
        mesh_tallies: Vec::new(),
        charging: Default::default(),
        displacement_damage: Default::default(),
        seed: None,
        mode: TransportMode::Forward,
        workflow: WorkflowMode::PureForward,
        n_histories,
        geometry_path: std::path::PathBuf::from("solid_sphere_fwd.mcnp"),
        xs_path: std::path::PathBuf::from("data"),
        source_path: std::path::PathBuf::from("data"),
        output_path: std::path::PathBuf::from("solid_sphere_fwd.h5"),
        track_output: None,
        forward_source: None,
        source_sampling,
        weight: WeightConfig {
            weight_diagnostics: false,
            ..WeightConfig::default()
        },
    };

    let xs = MultigroupXs::for_species(mg, particle)?;
    let group_range = xs.primary_group_range();
    let actual_histories = match source_sampling {
        HistorySamplingMode::FixedPerBin if !per_history_source => {
            stratified_history_count(&source.current, group_range, n_histories)
        }
        _ => n_histories,
    };
    // E1: the caller already loaded the tables — clone instead of re-reading HDF5.
    let stopping = Some(tables.clone());
    let mut runner = WorkflowRunner::new(config, geometry, Box::new(xs), stopping, bank);
    if let Some(opts) = runtime {
        opts.apply_to_runner(&mut runner);
    }
    runner.source_spectrum = Some(source);
    runner.forward_exterior_radius = Some(layout.al_outer_radius_cm);
    // Opt-in (`SRTC_SPHERE_FWD_JOBS=n`): the harness stays sequential by
    // default so every fixed-seed baseline taken through it keeps its sample.
    runner.n_jobs = forward_harness_jobs();
    runner.particle_type = particle;
    runner.source_group_range = Some(group_range);
    let shield_mm_val = al_thickness_cm * 10.0;
    // The analytic Al-shell exit correction attenuates WEIGHT (dose) but does NOT degrade
    // ENERGY — so the transported flux-by-group spectrum is pinned at the source energy
    // (unphysical for spectral comparison; see `docs/SPECTRUM_COMPARISON.md`). Diagnostic
    // toggle to disable it and MC-transport the Al shell for a physical spectrum.
    // The correction is fitted to aluminium: never apply it to another shield
    // (it did, silently, unless the caller set the env toggle).
    let no_exit_corr = !aluminium_shell
        || std::env::var("SRTC_SPHERE_NO_EXIT_CORR")
            .map(|v| v == "1")
            .unwrap_or(false);
    runner.exit_correction = if no_exit_corr {
        None
    } else {
        Some(SphericalExitCorrection::al_shell_mm(
            shield_mm_val,
            layout.detector_region,
            layout.shield_region,
            tables.clone(),
        ))
    };

    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let _result = runner.run(&mut rng);

    let det = runner
        .detectors
        .volumetric_detectors
        .first()
        .ok_or_else(|| anyhow::anyhow!("volumetric detector missing after forward run"))?;
    let mut result = tally_from_volumetric(det, actual_histories, group_energies_mev);
    // Undo the stratified double normalization (see `stratified_sum_scale`).
    let sum_scale = stratified_sum_scale(source_sampling, actual_histories);
    for v in &mut result.flux_by_group {
        *v *= sum_scale;
    }
    // Isotropic exterior source: convert per-source-particle dose → absolute dose
    // per unit incident fluence (see `exterior_source_area_factor`). R_s is the
    // birth-sphere radius set as `runner.forward_exterior_radius` above.
    let area = exterior_source_area_factor(layout.al_outer_radius_cm);
    result.dose_rad_day *= area * sum_scale;
    result.dose_std_rad *= area * sum_scale;
    for v in &mut result.dose_mev_per_kg_by_group {
        *v *= area * sum_scale;
    }
    Ok(result)
}

/// Slab-equivalent solid Si sphere radius for Shield2Dose detector thickness [cm].
pub fn default_si_sphere_radius_cm(detector_thickness_cm: f64) -> f64 {
    si_sphere_radius_from_slab_thickness(detector_thickness_cm, 1.0)
}

fn run_forward(
    si_radius_cm: f64,
    al_thickness_cm: f64,
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    _data_dir: &Path,
    n_histories: usize,
    seed: u64,
    runtime: Option<&Mc3dRuntimeOptions>,
    source_sampling: HistorySamplingMode,
) -> Result<SphericalForwardDose> {
    let al_m = mg
        .material(MaterialKind::Al.id())
        .ok_or_else(|| anyhow::anyhow!("Al multigroup data missing"))?;
    let n_groups = al_m.n_total;

    let cluster = SiClusterParams {
        sphere_radius_cm: si_radius_cm.max(5.0e-4),
        ..SiClusterParams::default()
    };
    let (geometry, layout) = build_spherical_si_cluster_geometry(&cluster, al_thickness_cm, 1.0);
    let si_volume_cm3 = layout.total_si_volume_cm3;
    let si_mass_kg = si_volume_cm3 * MaterialKind::Si.density_g_cm3() / 1.0e3;

    let mut bank = DetectorBank::new();
    let mut vol = VolumetricDetector::new(1, "si_sphere", layout.detector_region, n_groups);
    vol.region_volume = si_volume_cm3;
    vol.region_mass = si_mass_kg;
    bank.volumetric_detectors.push(vol);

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
        mode: TransportMode::Forward,
        workflow: WorkflowMode::PureForward,
        n_histories,
        geometry_path: std::path::PathBuf::from("spherical_fwd_stub.mcnp"),
        xs_path: std::path::PathBuf::from("data"),
        source_path: std::path::PathBuf::from("data"),
        output_path: std::path::PathBuf::from("spherical_fwd_stub.h5"),
        track_output: None,
        forward_source: None,
        source_sampling,
        weight: WeightConfig {
            weight_diagnostics: false,
            ..WeightConfig::default()
        },
    };

    let xs = MultigroupXs::for_species(mg, particle)?;
    let group_range = xs.primary_group_range();
    let actual_histories = match source_sampling {
        HistorySamplingMode::FixedPerBin => {
            stratified_history_count(&source.current, group_range, n_histories)
        }
        HistorySamplingMode::Population => n_histories,
    };
    // E1: the caller already loaded the tables — clone instead of re-reading HDF5.
    let stopping = Some(tables.clone());
    let mut runner = WorkflowRunner::new(config, geometry, Box::new(xs), stopping, bank);
    if let Some(opts) = runtime {
        opts.apply_to_runner(&mut runner);
    }
    runner.source_spectrum = Some(source);
    runner.forward_exterior_radius = Some(layout.exterior_source_radius_cm);
    // Opt-in (`SRTC_SPHERE_FWD_JOBS=n`): the harness stays sequential by
    // default so every fixed-seed baseline taken through it keeps its sample.
    runner.n_jobs = forward_harness_jobs();
    runner.particle_type = particle;
    runner.source_group_range = Some(group_range);
    let shield_mm = al_thickness_cm * 10.0;
    runner.exit_correction = Some(SphericalExitCorrection::al_shell_mm(
        shield_mm,
        layout.detector_region,
        layout.shield_region,
        tables.clone(),
    ));

    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let _result = runner.run(&mut rng);

    let det = runner
        .detectors
        .volumetric_detectors
        .first()
        .ok_or_else(|| anyhow::anyhow!("volumetric detector missing after forward run"))?;
    let (dose_rad_day, dose_std_rad) = dose_from_volumetric(det, actual_histories);
    let _ = tables;
    // Absolute-fluence normalization for the isotropic exterior source (R_s set as
    // `runner.forward_exterior_radius` above) — see `exterior_source_area_factor`.
    let area = exterior_source_area_factor(layout.exterior_source_radius_cm)
        * stratified_sum_scale(source_sampling, actual_histories);
    Ok(SphericalForwardDose {
        dose_rad_day: dose_rad_day * area,
        dose_std_rad: dose_std_rad * area,
    })
}

/// 3D forward dose for a Si sphere + Al shell with areal depth [g/cm²].
pub fn spherical_forward_dose_g_cm2(
    depth_g_cm2: f64,
    si_radius_cm: f64,
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    n_histories: usize,
    seed: u64,
    runtime: Option<&Mc3dRuntimeOptions>,
    source_sampling: HistorySamplingMode,
) -> Result<SphericalForwardDose> {
    run_forward(
        si_radius_cm,
        thickness_cm_from_g_cm2(depth_g_cm2),
        fluence,
        particle,
        mg,
        tables,
        data_dir,
        n_histories,
        seed,
        runtime,
        source_sampling,
    )
}

/// 3D forward dose for Shield2Dose Al depth [mm].
pub fn spherical_forward_dose_mm(
    shield_mm: f64,
    si_radius_cm: f64,
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    n_histories: usize,
    seed: u64,
    runtime: Option<&Mc3dRuntimeOptions>,
    source_sampling: HistorySamplingMode,
) -> Result<SphericalForwardDose> {
    run_forward(
        si_radius_cm,
        thickness_cm_from_mm(shield_mm),
        fluence,
        particle,
        mg,
        tables,
        data_dir,
        n_histories,
        seed,
        runtime,
        source_sampling,
    )
}

/// Worker count for the forward sphere harnesses: `SRTC_SPHERE_FWD_JOBS`, else 1.
fn forward_harness_jobs() -> usize {
    std::env::var("SRTC_SPHERE_FWD_JOBS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1)
        .max(1)
}

/// Electron flux against depth below the surface of a solid `material` sphere
/// under the isotropic environment `fluence`, resolved in the cosine between
/// the flight direction and the inward radial:
/// `flux[depth bin][μ bin · n_total + coupled group]`, per cm² per unit of the
/// fluence's own normalisation (the same absolute scale as
/// [`SphericalSolidForwardResult::dose_rad_day`]).
///
/// This is step one of the two-step photon-carried dose
/// (`spherical_run::brems_skin_adjoint_dose`): the bremsstrahlung emission
/// density is this flux times the e→γ production block. It is the cheap half —
/// electrons stop within millimetres of the surface, so a forward run sees
/// every one of them.
#[allow(clippy::too_many_arguments)]
pub fn shell_flux_forward(
    material: MaterialKind,
    thickness_cm: f64,
    depth_edges_cm: &[f64],
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    n_histories: usize,
    seed: u64,
    mu_bins: usize,
) -> Result<(f64, Vec<Vec<f64>>)> {
    use crate::mc3d::slab::build_spherical_depth_shells_geometry;
    let m = mg
        .material(material.id())
        .ok_or_else(|| anyhow::anyhow!("{material:?} multigroup data missing"))?;
    let n_groups = m.n_total;
    let (geometry, shell_regions, source_region, r_outer) =
        build_spherical_depth_shells_geometry(material, thickness_cm, depth_edges_cm, 100.0);

    let mut bank = DetectorBank::new();
    for (i, &region) in shell_regions.iter().enumerate() {
        let (lo, hi) = (r_outer - depth_edges_cm[i + 1], r_outer - depth_edges_cm[i]);
        let mut vol = VolumetricDetector::new(i + 1, format!("shell_{i}"), region, n_groups)
            .with_radial_mu_bins(mu_bins);
        vol.region_volume = 4.0 / 3.0 * std::f64::consts::PI * (hi.powi(3) - lo.powi(3));
        vol.region_mass = vol.region_volume * material.density_g_cm3() * 1.0e-3;
        bank.volumetric_detectors.push(vol);
    }

    let source = SourceSpectrum::from_irene_fluence(m, fluence, particle, Some(source_region), 1.0);
    let config = TransportConfig {
        mesh_tallies: Vec::new(),
        charging: Default::default(),
        displacement_damage: Default::default(),
        seed: None,
        mode: TransportMode::Forward,
        workflow: WorkflowMode::PureForward,
        n_histories,
        geometry_path: std::path::PathBuf::from("depth_shells_fwd.mcnp"),
        xs_path: std::path::PathBuf::from("data"),
        source_path: std::path::PathBuf::from("data"),
        output_path: std::path::PathBuf::from("depth_shells_fwd.h5"),
        track_output: None,
        forward_source: None,
        source_sampling: HistorySamplingMode::FixedPerBin,
        weight: WeightConfig {
            weight_diagnostics: false,
            ..WeightConfig::default()
        },
    };
    let xs = MultigroupXs::for_species(mg, particle)?;
    let group_range = xs.primary_group_range();
    let mut runner =
        WorkflowRunner::new(config, geometry, Box::new(xs), Some(tables.clone()), bank);
    runner.source_spectrum = Some(source);
    runner.forward_exterior_radius = Some(r_outer);
    runner.n_jobs = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1);
    runner.particle_type = particle;
    runner.source_group_range = Some(group_range);
    runner.exit_correction = None;
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let _ = runner.run(&mut rng);

    // FixedPerBin births carry current[g]/hpg, so the weighted tally SUM is
    // already per source; × πR² turns per-source into per unit fluence.
    let area = exterior_source_area_factor(r_outer);
    let flux = runner
        .detectors
        .volumetric_detectors
        .iter()
        .map(|d| d.radial_mu_flux.iter().map(|v| v * area).collect())
        .collect();
    Ok((r_outer, flux))
}
