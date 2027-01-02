//! Adjoint Monte Carlo dose at the centre of a spherical shell.

use anyhow::Result;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use std::path::Path;

use crate::adjoint::data::MultigroupData as Data;
use crate::adjoint::MultigroupData;
use crate::io::{HistorySamplingMode, SpectrumPoint};
use crate::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
use crate::mc3d::detector::{DetectorBank, PointDetector};
use crate::mc3d::mgxs::MultigroupXs;
use crate::mc3d::slab::{
    build_spherical_shell_geometry_with_core, thickness_cm_from_g_cm2, thickness_cm_from_mm,
};
use crate::mc3d::source::SourceSpectrum;
use crate::mc3d::spherical_correction::SphericalExitCorrection;
use crate::mc3d::workflow::WorkflowRunner;
use crate::mc3d::{ParticleType, TransportMode};
use crate::physics::{MaterialKind, PhysicsTables};
use crate::{J_PER_KG_TO_RAD, MEV_TO_J};

const G_PER_KG: f64 = 1.0e3;

#[derive(Debug, Clone, Copy)]
pub struct SphericalAdjointDose {
    pub dose_rad_day: f64,
    pub dose_std_rad: f64,
}

/// Displacement-damage (NIEL) detector response over the coupled group space:
/// R(E) = NIEL(E) [MeV·cm²/g] for the electron and hadron blocks from the given
/// curves, zero for photons and neutrons (photon displacement via secondary
/// electrons is second-order; neutron NIEL is a planned damage function).
/// Feeding this response into the adjoint run yields DISPLACEMENT-DAMAGE dose
/// [MeV/g/day with the per-day source normalization] directly — the Reverse-MC
/// + NIEL-table method commercial tools use, with the same estimator and
/// transport as the validated ionizing-dose adjoint.
pub fn niel_detector_response(
    m: &srtc_data::MultigroupMatrices,
    tables: &PhysicsTables,
    proton_niel: &crate::damage::NielCurve,
    electron_niel: &crate::damage::NielCurve,
    detector_areal_g_cm2: f64,
) -> Vec<f64> {
    let niel = crate::damage::MaterialNiel {
        material_label: "silicon".into(),
        proton: proton_niel.clone(),
        electron: electron_niel.clone(),
        neutron: None,
    };
    crate::damage::niel_group_response(m, tables, MaterialKind::Si, &niel, detector_areal_g_cm2)
}

/// Mask a full-space response to the coupled blocks a given primary's cascade
/// reaches (same masking as [`particle_si_response`]).
pub fn mask_response_for_primary(
    m: &srtc_data::MultigroupMatrices,
    full: &[f64],
    particle: ParticleType,
) -> Vec<f64> {
    let mut masked = vec![0.0; full.len()];
    let blocks: Vec<(usize, usize)> = match particle {
        ParticleType::Electron => vec![(m.electron_base(), m.n_e())],
        ParticleType::Photon => vec![(m.photon_base(), m.n_g())],
        ParticleType::Proton => {
            vec![(m.hadron_base(), m.n_h()), (m.neutron_base(), m.n_n())]
        }
        ParticleType::Neutron => vec![(m.neutron_base(), m.n_n())],
        // A light ion reaches every hadron block: its reactions emit p, n, α,
        // ³He, d and t.
        ParticleType::Alpha | ParticleType::He3 | ParticleType::Deuteron | ParticleType::Triton => {
            vec![
                (m.hadron_base(), m.n_h()),
                (m.neutron_base(), m.n_n()),
                (m.alpha_base(), m.n_alpha()),
                (m.he3_base(), m.n_he3()),
                (m.deuteron_base(), m.n_deuteron()),
                (m.triton_base(), m.n_triton()),
            ]
        }
        _ => return masked,
    };
    for (base, n) in blocks {
        for g in 0..n.min(full.len().saturating_sub(base)) {
            masked[base + g] = full[base + g];
        }
    }
    masked
}

/// Mask the Si detector response to the coupled particle blocks a given primary's
/// cascade can deposit dose in. A proton primary reaches the neutron block via the
/// p→n (spallation) coupling, so its response credits neutron dose as well —
/// without this the neutron-carried dose is discarded at adjoint birth.
pub fn particle_si_response(
    m: &srtc_data::MultigroupMatrices,
    tables: &PhysicsTables,
    particle: ParticleType,
    detector_areal_g_cm2: f64,
) -> Vec<f64> {
    particle_response(m, tables, MaterialKind::Si, particle, detector_areal_g_cm2)
}

/// Species-masked thin-detector dose response for ANY compendium/user
/// material (see [`Data::detector_response`]).
pub fn particle_response(
    m: &srtc_data::MultigroupMatrices,
    tables: &PhysicsTables,
    detector_material: MaterialKind,
    particle: ParticleType,
    detector_areal_g_cm2: f64,
) -> Vec<f64> {
    let full = Data::detector_response(m, tables, detector_material, detector_areal_g_cm2);
    let mut masked = vec![0.0; full.len()];
    let blocks: Vec<(usize, usize)> = match particle {
        ParticleType::Electron => vec![(m.electron_base(), m.n_e())],
        ParticleType::Photon => vec![(m.photon_base(), m.n_g())],
        ParticleType::Proton => {
            vec![(m.hadron_base(), m.n_h()), (m.neutron_base(), m.n_n())]
        }
        ParticleType::Neutron => vec![(m.neutron_base(), m.n_n())],
        // A light ion reaches every hadron block: its reactions emit p, n, α,
        // ³He, d and t.
        ParticleType::Alpha | ParticleType::He3 | ParticleType::Deuteron | ParticleType::Triton => {
            vec![
                (m.hadron_base(), m.n_h()),
                (m.neutron_base(), m.n_n()),
                (m.alpha_base(), m.n_alpha()),
                (m.he3_base(), m.n_he3()),
                (m.deuteron_base(), m.n_deuteron()),
                (m.triton_base(), m.n_triton()),
            ]
        }
        _ => return masked,
    };
    for (base, n) in blocks {
        for g in 0..n.min(full.len().saturating_sub(base)) {
            masked[base + g] = full[base + g];
        }
    }
    masked
}

/// [`particle_response`] with the detector material's light-ion local nuclear
/// kerma added ([`Data::detector_response_in`]) before masking — the response
/// a light-ion source's adjoint folds.
pub fn particle_response_with_local_kerma(
    mg: &MultigroupData,
    m: &srtc_data::MultigroupMatrices,
    tables: &PhysicsTables,
    detector_material: MaterialKind,
    particle: ParticleType,
    detector_areal_g_cm2: f64,
) -> Vec<f64> {
    let full = Data::detector_response_in(mg, m, tables, detector_material, detector_areal_g_cm2);
    mask_response_for_primary(m, &full, particle)
}

/// Light-ion dose in a spherical-shell harness geometry by the 1D-curve
/// sector path ([`crate::mc3d::light_ion_curve`]) — what every 3D adjoint
/// route does for an α / ³He / d / t source instead of transporting it. A
/// Si-response point at the detector position (`ball = None`) or the mean over
/// points sampled in the detector core region. Units as the adjoint's (rad per
/// the spectrum's time unit); `dose_std_rad` is 0 (the 1D curve's own MC noise
/// is not propagated).
#[allow(clippy::too_many_arguments)]
fn light_ion_curve_dose(
    geometry: &geometry::Geometry,
    layout: &crate::mc3d::slab::SphericalLayout,
    ball: bool,
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    data_dir: &Path,
    detector_areal_g_cm2: f64,
    seed: u64,
) -> Result<SphericalAdjointDose> {
    use crate::mc3d::light_ion_curve as lic;
    let settings = lic::CurveSettings::from_env();
    let source = lic::LightIonSource {
        particle,
        fluence: fluence.to_vec(),
    };
    let curve = lic::compute_curve(
        &source,
        data_dir,
        MaterialKind::Si,
        detector_areal_g_cm2,
        &settings,
        seed,
    )?;
    let density = |id: usize| -> f64 {
        u16::try_from(id)
            .ok()
            .and_then(|id| MaterialKind::from_id(id).ok())
            .map(|m| m.density_g_cm3())
            .unwrap_or(0.0)
    };
    let site = if ball {
        lic::DetectorSite::Region(layout.void_region)
    } else {
        lic::DetectorSite::Point(layout.detector_position)
    };
    let d = lic::detector_dose(geometry, 1, site, &[curve], &density, &settings, seed);
    Ok(SphericalAdjointDose {
        dose_rad_day: d.total(),
        dose_std_rad: 0.0,
    })
}

fn run_adjoint_material(
    shield_material: MaterialKind,
    thickness_cm: f64,
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    detector_areal_g_cm2: f64,
    n_histories: usize,
    seed: u64,
    ball_cm: Option<f64>,
) -> Result<SphericalAdjointDose> {
    let shield_m = mg
        .material(shield_material.id())
        .ok_or_else(|| anyhow::anyhow!("{:?} multigroup data missing", shield_material))?;

    // Light-ion source: no 3D adjoint transport — the 1D curve read over the
    // shell's ray fan (`light_ion_curve`), unless `SRTC_ADJ_LIGHT_IONS_3D=1`.
    if crate::mc3d::light_ion_curve::uses_curve_in_adjoint(particle) {
        let core = ball_cm.map(|r| (MaterialKind::Si, r));
        let (geometry, layout) =
            build_spherical_shell_geometry_with_core(shield_material, thickness_cm, core, 100.0);
        let _ = n_histories;
        return light_ion_curve_dose(
            &geometry,
            &layout,
            ball_cm.is_some(),
            fluence,
            particle,
            data_dir,
            detector_areal_g_cm2,
            seed,
        );
    }

    // Every channel that can deliver dose from this environment, not just the
    // one where the depositing species matches the source species. For an
    // electron source the second pass is (Photon, Electron) — bremsstrahlung
    // made in the shield — which is most of the dose past ~1 g/cm² of Al.
    //
    // Env-gated rather than default-on: the photon pass is not converged (at
    // 10 mm it moves 4.2× for 4× the histories), so making it the default would
    // trade a known deficit for an unstable number. `SRTC_SPHERE_MULTIPASS=1`
    // measures it; see docs/ELECTRON_ADJOINT_CAMPAIGN_STATUS.md.
    // Electron environment, default since 2026-11-24: the electron-carried
    // dose from an electrons-only electron-response pass, plus the
    // photon-carried dose from the two-step estimator
    // ([`brems_skin_adjoint_dose`]). Before this the harness ran the
    // electron-response pass alone on the coupled operator, whose only route to
    // the photon-carried dose was dose from photon-produced electrons through
    // two analog conversions — a few percent of it, on n_eff ≈ 1.
    // `SRTC_ADJ_BREMS_SKIN=0` restores that.
    if particle == ParticleType::Electron
        && std::env::var("SRTC_ADJ_BREMS_SKIN").as_deref() != Ok("0")
        && std::env::var("SRTC_SPHERE_MULTIPASS").as_deref() != Ok("1")
    {
        let r = particle_si_response(
            shield_m,
            tables,
            ParticleType::Electron,
            detector_areal_g_cm2,
        );
        let electron = run_adjoint_species_pass_with(
            shield_material,
            thickness_cm,
            fluence,
            ParticleType::Electron,
            ParticleType::Electron,
            mg,
            tables,
            data_dir,
            r,
            n_histories,
            seed,
            None,
            Some(crate::mc3d::coupled::CoupledMask::ElectronsOnly),
            ball_cm,
        )?;
        let n_forward: usize = std::env::var("SRTC_ADJ_SKIN_FWD")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(SKIN_FORWARD_HISTORIES);
        let n_photon: usize = std::env::var("SRTC_ADJ_PHOTON_HIST")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or_else(|| n_histories.max(PHOTON_PASS_MIN_HISTORIES));
        let photon = brems_skin_adjoint_dose_in(
            shield_material,
            thickness_cm,
            fluence,
            mg,
            tables,
            data_dir,
            detector_areal_g_cm2,
            n_forward,
            n_photon,
            seed,
            ball_cm,
        )?;
        if std::env::var("SRTC_ADJ_TAIL").as_deref() == Ok("1") {
            eprintln!(
                "[adj-parts] shield={:.1}mm electron-carried {:.4e} ± {:.1e} · photon-carried {:.4e} ± {:.1e} rad/day",
                thickness_cm * 10.0,
                electron.dose_rad_day,
                electron.dose_std_rad,
                photon.dose_rad_day,
                photon.dose_std_rad
            );
        }
        return Ok(SphericalAdjointDose {
            dose_rad_day: electron.dose_rad_day + photon.dose_rad_day,
            dose_std_rad: electron.dose_std_rad.hypot(photon.dose_std_rad),
        });
    }

    if std::env::var("SRTC_SPHERE_MULTIPASS")
        .map(|v| v == "1")
        .unwrap_or(false)
    {
        let mut dose = 0.0;
        let mut var = 0.0;
        for (resp_sp, src_sp) in crate::mc3d::adjoint_species::adjoint_passes_for(particle) {
            let r = particle_si_response(shield_m, tables, resp_sp, detector_areal_g_cm2);
            // A response that is identically zero cannot score; skip the pass
            // rather than spend histories proving it.
            if r.iter().all(|v| *v == 0.0) {
                continue;
            }
            let d = run_adjoint_species_pass_with(
                shield_material,
                thickness_cm,
                fluence,
                resp_sp,
                src_sp,
                mg,
                tables,
                data_dir,
                r,
                n_histories,
                seed,
                None,
                None,
                ball_cm,
            )?;
            dose += d.dose_rad_day;
            // Independent passes: variances add.
            var += d.dose_std_rad * d.dose_std_rad;
        }
        return Ok(SphericalAdjointDose {
            dose_rad_day: dose,
            dose_std_rad: var.sqrt(),
        });
    }

    let mut pass_mask = None;
    let r_si = if crate::mc3d::coupled::is_light_ion(particle) {
        // Light ions: the forward tracker deposits the slow-remnant energy of
        // their reactions locally, so the response carries its transpose.
        particle_response_with_local_kerma(
            mg,
            shield_m,
            tables,
            MaterialKind::Si,
            particle,
            detector_areal_g_cm2,
        )
    } else if particle == ParticleType::Photon {
        // The response and its operator go together: the wall-electron
        // response is born in ELECTRON groups and reaches a photon source only
        // through the transposed γ→e block, on the lepton operator. Passing the
        // response without its mask left those births on the default operator
        // (issue #25: a photon line read 0.02–0.2 of its forward fold).
        let (r, mask) = photon_pass_response(
            shield_m,
            tables,
            detector_areal_g_cm2,
            false,
            ball_cm.is_some_and(|b| b > 0.0),
        );
        pass_mask = mask;
        r
    } else {
        particle_si_response(shield_m, tables, particle, detector_areal_g_cm2)
    };
    // Same species both ends (as `run_adjoint_with_response`).
    run_adjoint_species_pass_with(
        shield_material,
        thickness_cm,
        fluence,
        particle,
        particle,
        mg,
        tables,
        data_dir,
        r_si,
        n_histories,
        seed,
        None,
        pass_mask,
        ball_cm,
    )
}

/// Adjoint run through concentric multi-material spherical shells (layers
/// listed inner → outer), Si-response point detector at the centre. Same
/// transport/normalisation contract as [`run_adjoint_with_response`]. An
/// electron source takes two passes, one per species that deposits: electrons,
/// and the photons they make in the shells (as the single-material harness).
#[allow(clippy::too_many_arguments)]
pub fn run_adjoint_multilayer(
    layers: &[(MaterialKind, f64)],
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    detector_areal_g_cm2: f64,
    n_histories: usize,
    seed: u64,
) -> Result<SphericalAdjointDose> {
    let pass = |response_species: ParticleType, seed: u64| {
        run_adjoint_multilayer_pass(
            layers,
            fluence,
            response_species,
            particle,
            mg,
            tables,
            detector_areal_g_cm2,
            n_histories,
            seed,
        )
    };
    let mut dose = pass(particle, seed)?;
    if particle == ParticleType::Electron {
        let photons = pass(ParticleType::Photon, seed.wrapping_add(1))?;
        dose.dose_rad_day += photons.dose_rad_day;
        dose.dose_std_rad = dose.dose_std_rad.hypot(photons.dose_std_rad);
    }
    Ok(dose)
}

/// One pass of [`run_adjoint_multilayer`]: `particle` deposits in the detector,
/// `source_species` comes from the environment.
#[allow(clippy::too_many_arguments)]
fn run_adjoint_multilayer_pass(
    layers: &[(MaterialKind, f64)],
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    source_species: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    detector_areal_g_cm2: f64,
    n_histories: usize,
    seed: u64,
) -> Result<SphericalAdjointDose> {
    let (inner_material, _) = layers
        .first()
        .ok_or_else(|| anyhow::anyhow!("multilayer adjoint needs at least one layer"))?;
    // Group structure comes from the shared coupled grid; use the inner shell's
    // matrices (any material's would do) to build the masked Si response.
    let inner_m = mg
        .material(inner_material.id())
        .ok_or_else(|| anyhow::anyhow!("{:?} multigroup data missing", inner_material))?;
    for (material, _) in layers {
        if mg.material(material.id()).is_none() {
            anyhow::bail!("{material:?} multigroup data missing");
        }
    }
    // No 3D adjoint light-ion transport; this harness has no data directory to
    // build the 1D curve from, so it refuses rather than return a zero.
    if crate::mc3d::light_ion_curve::uses_curve_in_adjoint(particle) {
        anyhow::bail!(
            "{particle} source: the 3D adjoint does not transport light ions (their dose \
             is a 1D curve + sector fold, `mc3d::light_ion_curve`); use \
             `spherical_adjoint_dose_*` or `srtc mc3d` instead of the multilayer harness"
        );
    }
    let r_si = particle_si_response(inner_m, tables, particle, detector_areal_g_cm2);
    let n_groups = inner_m.n_total;

    let (geometry, layout) = crate::mc3d::slab::build_spherical_multilayer_geometry(layers, 100.0);
    let mut bank = DetectorBank::new();
    bank.point_detectors.push(PointDetector::new(
        1,
        "center",
        layout.detector_position,
        n_groups,
    ));
    let source = SourceSpectrum::from_irene_fluence(
        inner_m,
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
        geometry_path: std::path::PathBuf::from("spherical_stub.mcnp"),
        xs_path: std::path::PathBuf::from("data"),
        source_path: std::path::PathBuf::from("data"),
        output_path: std::path::PathBuf::from("spherical_stub.h5"),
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
    let mut runner =
        WorkflowRunner::new(config, geometry, Box::new(xs), Some(tables.clone()), bank);
    runner.n_jobs = std::env::var("SRTC_SPHERE_JOBS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or_else(|| {
            std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(1)
        });
    runner.source_spectrum = Some(source);
    runner.particle_type = particle;
    runner.adjoint_direction_toward = None;
    runner.exit_correction = None;

    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let result = runner.run(&mut rng);

    let n = n_histories.max(1) as f64;
    let mean_score = result.weight_diag.adjoint_score_sum / n;
    let var = (result.weight_diag.adjoint_score_sq_sum / n - mean_score * mean_score).max(0.0);
    let score_se = (var / n).sqrt();
    let conv = MEV_TO_J * G_PER_KG * J_PER_KG_TO_RAD;
    Ok(SphericalAdjointDose {
        dose_rad_day: mean_score * conv,
        dose_std_rad: score_se * conv,
    })
}

/// Adjoint sphere run with an ARBITRARY detector response over the coupled
/// group space (e.g. [`niel_detector_response`] for displacement-damage dose).
/// The response must already be masked to the primary's reachable blocks
/// ([`mask_response_for_primary`]) — `run_adjoint_material` does this for the
/// Si ionizing response.
#[allow(clippy::too_many_arguments)]
pub fn run_adjoint_with_response(
    shield_material: MaterialKind,
    thickness_cm: f64,
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    r_si: Vec<f64>,
    n_histories: usize,
    seed: u64,
) -> Result<SphericalAdjointDose> {
    // Same species both ends: the response scores the species the source emits.
    run_adjoint_species_pass(
        shield_material,
        thickness_cm,
        fluence,
        particle,
        particle,
        mg,
        tables,
        data_dir,
        r_si,
        n_histories,
        seed,
    )
}

/// One adjoint pass with the **response species and the source species named
/// separately**, which is what a cross-species channel needs.
///
/// The sphere harness could not express this before: `run_adjoint_with_response`
/// used one `particle` for the birth response, the transport primary AND the
/// source block, so the only channel it could score was (X deposits) ← (X in the
/// environment). For an electron environment that is the primary-ionisation
/// channel alone.
///
/// The channel it leaves out is bremsstrahlung, and it is the one that matters
/// deep: past ~1 g/cm² of Al an AE9 electron's CSDA range is spent, and the dose
/// reaching a central detector is carried by photons made in the shield. Scoring
/// that requires **photon** births at the detector (a photon response) reverse-
/// walking to an **electron** source block — `(Photon, Electron)`, exactly the
/// pass [`crate::mc3d::adjoint_species::adjoint_passes_for`] lists second for an
/// electron source and the sphere never ran.
///
/// The cross sections were never the obstacle: `CoupledMask::from_primary` gives
/// electrons and photons the `Leptons` mask, so γ↔e transfer is already in the
/// operator. Only the birth response was masked.
#[allow(clippy::too_many_arguments)]
pub fn run_adjoint_species_pass(
    shield_material: MaterialKind,
    thickness_cm: f64,
    fluence: &[SpectrumPoint],
    response_species: ParticleType,
    source_species: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    r_si: Vec<f64>,
    n_histories: usize,
    seed: u64,
) -> Result<SphericalAdjointDose> {
    run_adjoint_species_pass_with(
        shield_material,
        thickness_cm,
        fluence,
        response_species,
        source_species,
        mg,
        tables,
        data_dir,
        r_si,
        n_histories,
        seed,
        None,
        None,
        None,
    )
}

/// [`run_adjoint_species_pass`], optionally against a volumetric photon source
/// instead of the environment's surface fluence: with `skin` set the surface
/// current is zeroed, the operator is photon-only (no analog conversion), and
/// every flight segment scores `w · ∫q ds`.
#[allow(clippy::too_many_arguments)]
fn run_adjoint_species_pass_with(
    shield_material: MaterialKind,
    thickness_cm: f64,
    fluence: &[SpectrumPoint],
    response_species: ParticleType,
    source_species: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    _data_dir: &Path,
    r_si: Vec<f64>,
    n_histories: usize,
    seed: u64,
    skin: Option<std::sync::Arc<crate::mc3d::source::PhotonVolumeSource>>,
    mask: Option<crate::mc3d::coupled::CoupledMask>,
    ball_cm: Option<f64>,
) -> Result<SphericalAdjointDose> {
    let particle = response_species;
    let shield_m = mg
        .material(shield_material.id())
        .ok_or_else(|| anyhow::anyhow!("{:?} multigroup data missing", shield_material))?;
    let n_groups = shield_m.n_total;

    // `ball_cm`: a Si detector ball of that radius at the centre with the full
    // thickness of shield outside it, the adjoint born uniformly over the ball
    // (the Geant4 shell-convention geometry); None: a point behind exactly R.
    let core = ball_cm.map(|r| (MaterialKind::Si, r));
    let (geometry, layout) =
        build_spherical_shell_geometry_with_core(shield_material, thickness_cm, core, 100.0);
    let mut bank = DetectorBank::new();
    bank.point_detectors.push(PointDetector::new(
        1,
        "center",
        layout.detector_position,
        n_groups,
    ));
    let volume_detector_id = ball_cm.map(|r| {
        let mut vol = crate::mc3d::detector::VolumetricDetector::new(
            2,
            "detector_core",
            layout.void_region,
            n_groups,
        );
        vol.region_volume = 4.0 / 3.0 * std::f64::consts::PI * r.powi(3);
        vol.region_mass = vol.region_volume * MaterialKind::Si.density_g_cm3() * 1.0e-3;
        bank.volumetric_detectors.push(vol);
        2
    });

    // The source block is the ENVIRONMENT's species; the response above is the
    // species that deposits. They differ for a cross-species channel.
    let source = SourceSpectrum::from_irene_fluence(
        shield_m,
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
        geometry_path: std::path::PathBuf::from("spherical_stub.mcnp"),
        xs_path: std::path::PathBuf::from("data"),
        source_path: std::path::PathBuf::from("data"),
        output_path: std::path::PathBuf::from("spherical_stub.h5"),
        track_output: None,
        forward_source: None,
        // `SRTC_SPHERE_ADJ_STRAT=1`: equal births per response group instead
        // of births in proportion to the response. Under a narrow source line
        // almost every response-weighted photon birth falls in keV groups
        // that never reach the line: the same histories gave ±5% against
        // ±0.7% stratified (issue #25).
        source_sampling: if std::env::var("SRTC_SPHERE_ADJ_STRAT").as_deref() == Ok("1") {
            HistorySamplingMode::FixedPerBin
        } else {
            HistorySamplingMode::Population
        },
        weight: WeightConfig {
            detector_response: r_si,
            weight_diagnostics: false,
            adjoint_volume_detector_id: volume_detector_id,
            ..WeightConfig::default()
        },
    };

    let mut source = source;
    let xs = match &skin {
        Some(skin) => {
            for j in source.current.iter_mut() {
                *j = 0.0;
            }
            source.photon_volume_source = Some(skin.clone());
            MultigroupXs::for_species_masked(
                mg,
                particle,
                mask.unwrap_or(crate::mc3d::coupled::CoupledMask::PhotonsOnly),
            )?
        }
        None => match mask {
            Some(mask) => MultigroupXs::for_species_masked(mg, particle, mask)?,
            None => MultigroupXs::for_species(mg, particle)?,
        },
    }
    // The adjoint light-ion operator is off: light-ion sources take the 1D
    // curve path. Only the diagnostic `SRTC_ADJ_LIGHT_IONS_3D=1` turns it on
    // for a pass that involves a light ion (an adjoint proton reaches an alpha
    // source through the transposed α→p production).
    .with_light_ions(
        crate::mc3d::light_ion_curve::adjoint_transports_light_ions()
            && (crate::mc3d::coupled::is_light_ion(particle)
                || crate::mc3d::coupled::is_light_ion(source_species)),
    );
    // E1: the caller already loaded the tables — clone instead of re-reading HDF5.
    let stopping = Some(tables.clone());
    let mut runner = WorkflowRunner::new(config, geometry, Box::new(xs), stopping, bank);
    // Parallel history workers (E3: also enables the adaptive allocator).
    // Default = available cores; SRTC_SPHERE_JOBS overrides.
    runner.n_jobs = std::env::var("SRTC_SPHERE_JOBS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or_else(|| {
            std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(1)
        });
    // The wall-electron photon pass (electron response, lepton operator): its
    // score rides on the few birth groups whose adjoint electrons convert, so
    // allocate births from a pilot. Measured at W 5 mm under a 1/k photon
    // spectrum: per-run spread 2.6% -> 0.5% at 0.7x the CPU.
    runner.adaptive_population = response_species == ParticleType::Photon
        && wall_electrons_on()
        && ball_cm.is_some_and(|b| b > 0.0);
    runner.source_spectrum = Some(source);
    runner.particle_type = particle;
    // Full 4π: isotropic adjoint launch from the central point (no direction bias).
    runner.adjoint_direction_toward = None;
    let shield_mm = thickness_cm * 10.0;
    // Audit toggle: the semi-analytic Spherical4Pi transmission weight is a
    // stand-in for the geometric/scatter attenuation. With CH-MS doing that
    // attenuation in the MC directly, it may double-count. `SRTC_NO_EXIT_CORR`
    // drops it to measure its contribution to the adjoint over-prediction.
    // Phase-2 landing (docs/ADJOINT_FIX_STRATEGY.md): the semi-analytic exit
    // correction is REMOVED from the adjoint by default — Phase 0 showed it was a
    // partially-compensating band-aid on the CSD-transpose defect (suppressing
    // 1.8× shallow / 5× deep for electrons), which the measure factor now fixes
    // at the root. SRTC_ADJ_EXIT_CORR=1 restores it (diagnostic). Protons are
    // unaffected either way (hadron transmission = 1).
    if std::env::var("SRTC_ADJ_EXIT_CORR")
        .map(|v| v == "1")
        .unwrap_or(false)
    {
        runner.exit_correction = Some(SphericalExitCorrection::shell_mm(
            shield_material,
            shield_mm,
            layout.void_region,
            layout.shield_region,
            tables.clone(),
        ));
    } else {
        runner.exit_correction = None;
    }

    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let result = runner.run(&mut rng);

    let n = n_histories.max(1) as f64;
    let mean_score = result.weight_diag.adjoint_score_sum / n;
    let var = (result.weight_diag.adjoint_score_sq_sum / n - mean_score * mean_score).max(0.0);
    let score_se = (var / n).sqrt();

    // Diagnostic: `SRTC_ADJ_SPECTRUM_OUT=<file>` writes the adjoint score by BIRTH
    // coupled group (fraction of the total), to set against the forward
    // flux × response fold group by group.
    if let (Ok(path), true) = (std::env::var("SRTC_ADJ_SPECTRUM_OUT"), skin.is_none()) {
        let tot: f64 = result.adjoint_spectrum.iter().sum();
        let ge = shield_m.group_energies();
        let mut csv = String::from("group,e_mev,fraction\n");
        for (g, v) in result.adjoint_spectrum.iter().enumerate() {
            let e = ge.get(g).copied().unwrap_or(0.0) / 1.0e6;
            csv.push_str(&format!(
                "{g},{e:.6e},{:.6e}\n",
                if tot != 0.0 { v / tot } else { 0.0 }
            ));
        }
        let _ = std::fs::write(path, csv);
    }

    // `SRTC_ADJ_TAIL=1`: how much of this estimate rests on how few histories.
    //
    // Kish's effective sample size, n_eff = (Sum s)^2 / Sum s^2, equals n when
    // every history contributes equally and collapses toward 1 when a handful of
    // scores carry the mean. A pass whose dose moves 4x when the history count
    // moves 4x is not noisy in the ordinary sense -- it is being decided by its
    // tail -- and this says so in one number instead of by re-running a sweep.
    //
    // The reference has the same disease, far worse: Geant4's own adjoint,
    // checked against its own forward on this geometry, self-certifies at
    // 1-5 mm (adj/fwd 0.99-1.02) and returns 2.8e69 at 10 mm. Deep-shield
    // adjoint weight divergence is a property of the method here, not a local
    // defect -- which is also why no 10 mm comparison against it means anything.
    if std::env::var("SRTC_ADJ_TAIL")
        .map(|v| v == "1")
        .unwrap_or(false)
    {
        let sum = result.weight_diag.adjoint_score_sum;
        let sq = result.weight_diag.adjoint_score_sq_sum;
        let n_eff = if sq > 0.0 { sum * sum / sq } else { 0.0 };
        eprintln!(
            "[adj-tail] resp={:?} src={:?} shield={:.1}mm n={:.0} n_eff={:.1} ({:.4}% of n) mean={:.4e} rel_se={:.1}%",
            response_species,
            source_species,
            thickness_cm * 10.0,
            n,
            n_eff,
            100.0 * n_eff / n,
            mean_score,
            if mean_score > 0.0 { 100.0 * score_se / mean_score } else { f64::NAN },
        );
    }
    let conv = MEV_TO_J * G_PER_KG * J_PER_KG_TO_RAD;
    Ok(SphericalAdjointDose {
        dose_rad_day: mean_score * conv,
        dose_std_rad: score_se * conv,
    })
}

fn run_adjoint(
    thickness_cm: f64,
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    detector_areal_g_cm2: f64,
    n_histories: usize,
    seed: u64,
) -> Result<SphericalAdjointDose> {
    run_adjoint_material(
        MaterialKind::Al,
        thickness_cm,
        fluence,
        particle,
        mg,
        tables,
        data_dir,
        detector_areal_g_cm2,
        n_histories,
        seed,
        None,
    )
}

/// 3D adjoint dose for a spherical Al shell with areal depth [g/cm²].
pub fn spherical_adjoint_dose_g_cm2(
    depth_g_cm2: f64,
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    detector_thickness_cm: f64,
    n_histories: usize,
    seed: u64,
) -> Result<SphericalAdjointDose> {
    run_adjoint(
        thickness_cm_from_g_cm2(depth_g_cm2),
        fluence,
        particle,
        mg,
        tables,
        data_dir,
        MaterialKind::Si.density_g_cm3() * detector_thickness_cm,
        n_histories,
        seed,
    )
}

/// 3D adjoint dose for Shield2Dose Al depth [mm].
pub fn spherical_adjoint_dose_mm(
    shield_mm: f64,
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    detector_thickness_cm: f64,
    n_histories: usize,
    seed: u64,
) -> Result<SphericalAdjointDose> {
    run_adjoint(
        thickness_cm_from_mm(shield_mm),
        fluence,
        particle,
        mg,
        tables,
        data_dir,
        MaterialKind::Si.density_g_cm3() * detector_thickness_cm,
        n_histories,
        seed,
    )
}

/// 3D adjoint dose for a solid sphere of any material, given radius in cm.
///
/// Used for OLTARIS solid-sphere validation (Fe, W). The Si detector is at
/// the sphere centre; the particle enters from 4π outside the sphere.
pub fn spherical_adjoint_dose_material_cm(
    shield_material: MaterialKind,
    radius_cm: f64,
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    detector_thickness_cm: f64,
    n_histories: usize,
    seed: u64,
) -> Result<SphericalAdjointDose> {
    run_adjoint_material(
        shield_material,
        radius_cm,
        fluence,
        particle,
        mg,
        tables,
        data_dir,
        MaterialKind::Si.density_g_cm3() * detector_thickness_cm,
        n_histories,
        seed,
        None,
    )
}

/// [`spherical_adjoint_dose_material_cm`] in the Geant4 shell-convention
/// geometry: a Si detector BALL of radius `ball_radius_cm` at the centre with
/// `radius_cm` of shield outside it, the adjoint born uniformly over the ball,
/// so the answer is the ball-averaged dose that reference tallies.
///
/// Use this, not the point function, against the `shell_*` Geant4 rows. The
/// point function answers the dose at the centre behind exactly R (the
/// Shield2Dose / OLTARIS quantity); the ball reads lower wherever the dose
/// falls steeply with depth, because off-axis chords to the ball cross more
/// than R of shield (ELECTRON_ADJOINT_CHMS_LOG.md M17). `detector_thickness_cm`
/// still sets the thin-detector response's areal density.
#[allow(clippy::too_many_arguments)]
pub fn spherical_adjoint_dose_ball_cm(
    shield_material: MaterialKind,
    radius_cm: f64,
    ball_radius_cm: f64,
    fluence: &[SpectrumPoint],
    particle: ParticleType,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    detector_thickness_cm: f64,
    n_histories: usize,
    seed: u64,
) -> Result<SphericalAdjointDose> {
    run_adjoint_material(
        shield_material,
        radius_cm,
        fluence,
        particle,
        mg,
        tables,
        data_dir,
        MaterialKind::Si.density_g_cm3() * detector_thickness_cm,
        n_histories,
        seed,
        Some(ball_radius_cm),
    )
}

/// The electron-carried leg of an electron environment alone — the
/// electrons-only adjoint pass [`spherical_adjoint_dose_material_cm`] runs
/// before adding the photon-carried two-step estimate — at a point behind R
/// (`ball_cm = None`) or averaged over a central Si ball of that radius.
///
/// For checks that need it separately: the forward ↔ adjoint reciprocity gate
/// (`tests/reciprocity_absolute_3d.rs`) folds the forward ELECTRON flux with
/// the same response, and the point-vs-ball geometry factor compares this leg
/// in the two geometries.
#[allow(clippy::too_many_arguments)]
pub fn spherical_adjoint_electron_leg(
    shield_material: MaterialKind,
    radius_cm: f64,
    ball_cm: Option<f64>,
    fluence: &[SpectrumPoint],
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    detector_thickness_cm: f64,
    n_histories: usize,
    seed: u64,
) -> Result<SphericalAdjointDose> {
    let shield_m = mg
        .material(shield_material.id())
        .ok_or_else(|| anyhow::anyhow!("{shield_material:?} multigroup data missing"))?;
    let r = particle_si_response(
        shield_m,
        tables,
        ParticleType::Electron,
        MaterialKind::Si.density_g_cm3() * detector_thickness_cm,
    );
    run_adjoint_species_pass_with(
        shield_material,
        radius_cm,
        fluence,
        ParticleType::Electron,
        ParticleType::Electron,
        mg,
        tables,
        data_dir,
        r,
        n_histories,
        seed,
        None,
        Some(crate::mc3d::coupled::CoupledMask::ElectronsOnly),
        ball_cm,
    )
}

/// Photon-carried dose behind a `shield_material` sphere under an electron
/// environment, by the two-step estimator: a forward electron run tabulates the
/// bremsstrahlung emission density against depth below the surface, and a
/// photon-only adjoint pass from the detector scores it along every flight
/// segment ([`crate::mc3d::source::SkinPhotonSource`]).
///
/// Add it to the electron-response pass for the total dose. It replaces the
/// analog `(Photon, Electron)` pass, whose answer rested on about one history
/// in 5000 (docs/ELECTRON_ADJOINT_CHMS_LOG.md M12).
#[allow(clippy::too_many_arguments)]
pub fn brems_skin_adjoint_dose(
    shield_material: MaterialKind,
    radius_cm: f64,
    fluence: &[SpectrumPoint],
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    detector_areal_g_cm2: f64,
    n_forward_per_bin: usize,
    n_adjoint: usize,
    seed: u64,
) -> Result<SphericalAdjointDose> {
    brems_skin_adjoint_dose_in(
        shield_material,
        radius_cm,
        fluence,
        mg,
        tables,
        data_dir,
        detector_areal_g_cm2,
        n_forward_per_bin,
        n_adjoint,
        seed,
        None,
    )
}

/// Whether a photon pass scores the electrons photons set moving rather than
/// the photon kerma in the Si. Default on since 2026-12-05;
/// `SRTC_ADJ_WALL_ELECTRONS=0` restores the kerma response (A/B diagnostic).
fn wall_electrons_on() -> bool {
    std::env::var("SRTC_ADJ_WALL_ELECTRONS").as_deref() != Ok("0")
}

/// Detector response and coupled mask for an adjoint pass that carries
/// PHOTON-delivered dose.
///
/// Photon kerma (`particle_si_response(.., Photon, ..)`) assumes charged-
/// particle equilibrium: every electron a photon frees in the Si deposits
/// there, and none enter from outside. Behind a high-Z wall that is far off —
/// photo-electrons knocked out of tungsten into the ball carried 78% of a
/// forward run's dose at 300 keV (issue #24). With wall electrons on, the
/// response is the ELECTRON one (what the forward tracker deposits: a forward
/// photon collision that frees electrons deposits nothing locally) on a
/// lepton operator, so an adjoint electron born in the Si can turn into an
/// adjoint photon through the transposed γ→e block wherever the forward
/// electron came from, the wall included.
///
/// `skin`: the pass scores a bremsstrahlung skin source, so bremsstrahlung
/// itself is masked (`LeptonsNoBrems`); otherwise the full lepton operator.
///
/// `ball`: only with a Si detector BALL. The electron response works because
/// an adjoint electron born in real Si can convert there; a point detector
/// sits in a void (`ball_cm = None`), where the photons' own interactions in
/// the detector would vanish (Al 10 mm point row: 1.55 → 0.43 of Geant4).
/// The thin-detector convention keeps the kerma response.
fn photon_pass_response(
    m: &srtc_data::MultigroupMatrices,
    tables: &PhysicsTables,
    detector_areal_g_cm2: f64,
    skin: bool,
    ball: bool,
) -> (Vec<f64>, Option<crate::mc3d::coupled::CoupledMask>) {
    use crate::mc3d::coupled::CoupledMask;
    if ball && wall_electrons_on() {
        let r = particle_si_response(m, tables, ParticleType::Electron, detector_areal_g_cm2);
        let mask = if skin {
            CoupledMask::LeptonsNoBrems
        } else {
            CoupledMask::Leptons
        };
        (r, Some(mask))
    } else {
        let r = particle_si_response(m, tables, ParticleType::Photon, detector_areal_g_cm2);
        (
            r,
            if skin {
                Some(CoupledMask::PhotonsOnly)
            } else {
                None
            },
        )
    }
}

/// Forward electron histories per source bin for the photon-carried leg's
/// emission table (`SRTC_ADJ_SKIN_FWD` overrides). Was 2 000 until 2026-12-05,
/// which was ~all of an electron row's runtime and none of its noise: at PE
/// 20 mm, twelve seeds read the photon leg 0.1999 at 2 000 and 0.2000 at 500
/// (32 000 adjoint histories), and 0.1709 vs 0.1707 at 20 000 vs 2 000 with
/// 2 000 adjoint histories — the same spread, at a tenth of the time.
const SKIN_FORWARD_HISTORIES: usize = 500;

/// Floor on the adjoint PHOTON pass's histories (`SRTC_ADJ_PHOTON_HIST`
/// overrides). That pass is cheap — photons cross the shield in a few
/// collisions — and it is where a deep electron row's variance lives, heavy-
/// tailed enough that a short run reads LOW: at PE 20 mm (twelve seeds) the
/// photon leg was 0.171 at 2 000 histories, 0.207 at 8 000, 0.200 at 32 000
/// and 0.1925 ± 0.0019 at 128 000 (per-run spread 34% → 3%). It used to run
/// at the electron pass's count (2 000 in the suites).
const PHOTON_PASS_MIN_HISTORIES: usize = 128_000;

/// [`brems_skin_adjoint_dose`], optionally with a Si detector ball of radius
/// `ball_cm` inside the shield (see [`spherical_adjoint_dose_ball_cm`]). The
/// emission table is still tabulated in the coreless shell; it is indexed by
/// depth below the OUTER surface.
#[allow(clippy::too_many_arguments)]
fn brems_skin_adjoint_dose_in(
    shield_material: MaterialKind,
    radius_cm: f64,
    fluence: &[SpectrumPoint],
    mg: &MultigroupData,
    tables: &PhysicsTables,
    data_dir: &Path,
    detector_areal_g_cm2: f64,
    n_forward_per_bin: usize,
    n_adjoint: usize,
    seed: u64,
    ball_cm: Option<f64>,
) -> Result<SphericalAdjointDose> {
    let m = mg
        .material(shield_material.id())
        .ok_or_else(|| anyhow::anyhow!("{shield_material:?} multigroup data missing"))?;
    let rho = shield_material.density_g_cm3();
    // Depth bins in areal density, fine where the electron flux changes fast;
    // the last one runs to the centre so photon-produced electrons deeper in
    // still contribute their (small) bremsstrahlung.
    const EDGES_G_CM2: [f64; 17] = [
        0.0, 0.01, 0.02, 0.04, 0.07, 0.1, 0.15, 0.2, 0.3, 0.4, 0.55, 0.7, 0.9, 1.2, 1.6, 2.2, 3.0,
    ];
    let mut edges: Vec<f64> = EDGES_G_CM2
        .iter()
        .map(|g| g / rho)
        .filter(|d| *d < radius_cm * 0.98)
        .collect();
    edges.push(radius_cm);

    // Electrons in the skin are heading inward and bremsstrahlung leaves along
    // the electron, so the emission is far from isotropic where it matters:
    // tabulated isotropic, this estimator read 0.34–0.53 of the forward.
    const MU_BINS: usize = 10;
    let (r_outer, flux) = crate::mc3d::spherical_forward_run::shell_flux_forward(
        shield_material,
        radius_cm,
        &edges,
        fluence,
        ParticleType::Electron,
        mg,
        tables,
        n_forward_per_bin,
        seed,
        MU_BINS,
    )?;

    // 4π × per-steradian emission density, photon collinear with its electron:
    //   q[bin][μ][k] = ρ · Σ_E φ(bin, μ, E) · σ(E → k) · (2 / Δμ),  Δμ = 2 / MU_BINS.
    let n_total = m.n_total;
    let (e0, ne, g0, ng) = (m.electron_base(), m.n_e(), m.photon_base(), m.n_g());
    let per_bin = MU_BINS as f64;
    // Emission angle about the electron (`brems_angle`): the 2BS kernel folded
    // over the μ bins, as the forward tracker emits; collinear under
    // `SRTC_BREMS_ANGLE=collinear`. Collinear emission beamed the inward skin
    // electrons' photons at the detector (issue #23).
    let kernel: Option<Vec<Vec<f64>>> = crate::mc3d::brems_angle::angles_on().then(|| {
        let gse = MultigroupData::electron_structure(m);
        (0..ne)
            .map(|g| {
                crate::mc3d::brems_angle::mu_bin_transfer(
                    gse.midpoint_energy(g) / 1.0e6,
                    MU_BINS,
                    4_000,
                    0x7_5A1 + g as u64,
                )
            })
            .collect()
    });
    let density: Vec<Vec<f64>> = flux
        .iter()
        .map(|phi| {
            let mut q = vec![0.0; MU_BINS * n_total];
            for mb in 0..MU_BINS {
                for ge in e0..e0 + ne {
                    let f = phi[mb * n_total + ge];
                    if f <= 0.0 {
                        continue;
                    }
                    match &kernel {
                        None => {
                            for k in g0..g0 + ng {
                                q[mb * n_total + k] += f * m.forward(0, ge, k) * rho * per_bin;
                            }
                        }
                        Some(t) => {
                            let row = &t[ge - e0][mb * MU_BINS..(mb + 1) * MU_BINS];
                            for (mg_out, &w) in row.iter().enumerate() {
                                if w <= 0.0 {
                                    continue;
                                }
                                for k in g0..g0 + ng {
                                    q[mg_out * n_total + k] +=
                                        f * w * m.forward(0, ge, k) * rho * per_bin;
                                }
                            }
                        }
                    }
                }
            }
            q
        })
        .collect();
    // With a detector ball the adjoint geometry's outer surface sits at
    // ball + R (the coreless table's at ~R): index depth from the real surface.
    let r_outer = match ball_cm {
        Some(b) if b > 0.0 => b + radius_cm.max(1e-6),
        _ => r_outer,
    };
    let skin = crate::mc3d::source::SkinPhotonSource {
        center: glam::DVec3::ZERO,
        outer_radius_cm: r_outer,
        material_id: shield_material.id() as usize,
        depth_edges_cm: edges,
        mu_bins: MU_BINS,
        density,
        n_groups: n_total,
    };
    let skin = std::sync::Arc::new(crate::mc3d::source::PhotonVolumeSource::Skin(skin));

    let (response, mask) = photon_pass_response(
        m,
        tables,
        detector_areal_g_cm2,
        true,
        ball_cm.is_some_and(|b| b > 0.0),
    );
    run_adjoint_species_pass_with(
        shield_material,
        radius_cm,
        fluence,
        ParticleType::Photon,
        ParticleType::Electron,
        mg,
        tables,
        data_dir,
        response,
        n_adjoint,
        seed.wrapping_add(7_919),
        Some(skin),
        mask,
        ball_cm,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mc3d::adjoint_species::adjoint_passes_for;

    /// The two passes an electron environment needs must seed **disjoint**
    /// births, which is exactly why running only one of them loses a channel.
    ///
    /// `particle_si_response` masks the thin-detector response to the depositing
    /// species' own block. So the `(Electron, Electron)` pass can only ever be
    /// born in electron groups and the `(Photon, Electron)` pass only in photon
    /// groups — an adjoint history born by one can never score the other's
    /// dose. The sphere harness ran the first alone, which is why bremsstrahlung
    /// (photons made in the shield, depositing in the Si) was absent from a deep
    /// electron dose regardless of how many histories it was given.
    #[test]
    fn the_two_electron_passes_seed_disjoint_species_blocks() {
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries unavailable");
            return;
        }
        let dd = Path::new("data/processed/jendl-5");
        let Ok(mg) = MultigroupData::load(dd) else {
            crate::testsupport::note_skip("library (data/processed/jendl-5) unavailable");
            return;
        };
        let Ok(tables) = PhysicsTables::load(dd) else {
            crate::testsupport::note_skip("library (data/processed/jendl-5) unavailable");
            return;
        };
        let m = mg.material(MaterialKind::Al.id()).expect("Al");
        let areal = MaterialKind::Si.density_g_cm3() * 0.01;

        let r_e = particle_si_response(m, &tables, ParticleType::Electron, areal);
        let r_g = particle_si_response(m, &tables, ParticleType::Photon, areal);

        let (e_lo, e_hi) = (m.electron_base(), m.electron_base() + m.n_e());
        let (g_lo, g_hi) = (m.photon_base(), m.photon_base() + m.n_g());

        assert!(
            r_e[e_lo..e_hi].iter().any(|v| *v > 0.0),
            "the electron pass must be able to be born"
        );
        assert!(
            r_g[g_lo..g_hi].iter().any(|v| *v > 0.0),
            "the photon pass must be able to be born — this is the brems channel"
        );
        // Disjoint: neither response reaches into the other's block.
        assert!(
            r_e[g_lo..g_hi].iter().all(|v| *v == 0.0),
            "the electron response must not seed photon births"
        );
        assert!(
            r_g[e_lo..e_hi].iter().all(|v| *v == 0.0),
            "the photon response must not seed electron births"
        );
        // And the pass table must actually ask for both.
        let passes = adjoint_passes_for(ParticleType::Electron);
        assert!(
            passes.contains(&(ParticleType::Photon, ParticleType::Electron)),
            "an electron source needs the (Photon, Electron) brems pass: {passes:?}"
        );
    }

    /// The γ→e conversion the `(Photon, Electron)` pass depends on, and its
    /// attribution to bremsstrahlung.
    ///
    /// An adjoint photon must be able to become an electron, or a photon born at
    /// the detector can never reach an electron source and the pass scores
    /// nothing however many histories it is given. The channel is the transpose
    /// of forward brems: `t_adjoint[γ][e] == t_forward[e][γ]`.
    ///
    /// The attribution half of this test failed on first writing, and the
    /// failure was a real bug rather than a physics surprise:
    /// `zero_electron_brems` zeroed `[e][γ]` in BOTH matrices, which is forward
    /// brems but — because `t_adjoint` is stored transposed — the unrelated γ→e
    /// (Compton/pair) block in the adjoint. So "brems off" left the reverse-brems
    /// return path completely live, and the conversion count did not move.
    #[test]
    fn an_adjoint_photon_converts_to_an_electron_through_brems() {
        use crate::mc3d::mgxs::{zero_electron_brems, CrossSections, MultigroupXs};
        use crate::mc3d::TransportMode;
        use rand::SeedableRng;
        use rand_chacha::ChaCha8Rng;

        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries unavailable");
            return;
        }
        let dd = Path::new("data/processed/jendl-5");
        let Ok(mg) = MultigroupData::load(dd) else {
            crate::testsupport::note_skip("library (data/processed/jendl-5) unavailable");
            return;
        };
        let m = mg.material(MaterialKind::Al.id()).expect("Al");
        let al_id = MaterialKind::Al.id() as usize;
        let (g_lo, n_g) = (m.photon_base(), m.n_g());
        let (e_lo, e_hi) = (m.electron_base(), m.electron_base() + m.n_e());
        assert!(
            g_lo >= e_hi || g_lo + n_g <= e_lo,
            "electron and photon blocks overlap"
        );

        let count = |xs: &MultigroupXs| -> usize {
            let mut rng = ChaCha8Rng::seed_from_u64(20260830);
            let mut n = 0usize;
            for i in 0..n_g {
                for _ in 0..200 {
                    let s = xs.sample_collision(g_lo + i, al_id, TransportMode::Adjoint, &mut rng);
                    if (e_lo..e_hi).contains(&s.out_group) {
                        n += 1;
                    }
                }
            }
            n
        };

        let with_brems = MultigroupXs::for_species(&mg, ParticleType::Electron).expect("xs");
        let n_with = count(&with_brems);
        assert!(
            n_with > 0,
            "no adjoint photon ever converted to an electron: a photon born at \
             the detector cannot reach an electron source, so the (Photon, \
             Electron) pass would score nothing at any history count"
        );

        let mut stripped = mg.clone();
        for mat in stripped.materials.iter_mut() {
            *mat = std::sync::Arc::new(zero_electron_brems(mat));
        }
        let without = MultigroupXs::for_species(&stripped, ParticleType::Electron).expect("xs");
        let n_without = count(&without);
        assert_eq!(
            n_without, 0,
            "adjoint photon→electron conversions left with bremsstrahlung off \
             ({n_with} with it on) — either the channel is not \
             the transpose of forward brems, or zero_electron_brems is once again \
             zeroing the untransposed index in t_adjoint"
        );
    }
}
