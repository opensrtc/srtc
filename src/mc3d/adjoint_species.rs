//! Shared per-species pure-adjoint point-detector scoring.
//!
//! Coupled adjoint transport of the non-photon blocks is incomplete (issue #23), so a
//! single full-coupled adjoint pass scores zero for a proton/electron source. The
//! validated path instead runs one pass per **(response species at the detector,
//! source species at the environment)** with a single-species transport operator
//! (`MultigroupXs::for_species`) and a response masked to that block, then sums the
//! per-group adjoint score. This is the engine behind both the `detector-report`
//! batch and the viewer's `full_species` adjoint dose.

use anyhow::Result;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;

use crate::io::SpectrumPoint;
use crate::mc3d::config::{TransportConfig, WorkflowMode};
use crate::mc3d::detector::{DetectorBank, PointDetector, SurfaceDetector, VolumetricDetector};
use crate::mc3d::mgxs::{CrossSections, MultigroupXs};
use crate::mc3d::source::SourceSpectrum;
use crate::mc3d::workflow::WorkflowRunner;
use crate::mc3d::{ParticleType, TransportMode};
use crate::physics::PhysicsTables;

/// Response/source species pairs for a given environment source species: the primary,
/// plus the secondary-importance channels —
/// - electron source: the bremsstrahlung photon channel (an adjoint photon born at the
///   detector couples back to an electron at the source);
/// - proton source: the **neutron channel** (an adjoint neutron born at the detector
///   with the neutron kerma response up-converts to a proton through the transposed
///   (p,xn) block and folds at the source — the neutron-carried share of proton dose,
///   dominant in Fe/W);
/// - neutron source: the direct pass plus the secondary-proton channel (transposed
///   n→p, populated once the Phase-B return channel is built), the capture-γ
///   channel (transposed n→γ 7 MeV line) and the electrons those photons make;
/// - photon source: the direct pass plus the electrons photons make.
/// - light-ion (α / ³He / d / t) source: **no adjoint passes**. The 3D adjoint
///   does not transport light ions; their dose comes from a 1D dose-depth curve
///   folded over a 4π ray fan ([`crate::mc3d::light_ion_curve`]), which the
///   caller adds. Only the diagnostic `SRTC_ADJ_LIGHT_IONS_3D=1` restores the
///   old passes (the direct pass plus the secondary proton, neutron and
///   other-light-ion channels of the transposed ion-table production).
pub fn adjoint_passes_for(source_particle: ParticleType) -> Vec<(ParticleType, ParticleType)> {
    const LIGHT: [ParticleType; 4] = [
        ParticleType::Alpha,
        ParticleType::He3,
        ParticleType::Deuteron,
        ParticleType::Triton,
    ];
    match source_particle {
        ParticleType::Electron => vec![
            (ParticleType::Electron, ParticleType::Electron),
            (ParticleType::Photon, ParticleType::Electron),
        ],
        ParticleType::Proton => vec![
            (ParticleType::Proton, ParticleType::Proton),
            (ParticleType::Neutron, ParticleType::Proton),
        ],
        ParticleType::Neutron => vec![
            (ParticleType::Neutron, ParticleType::Neutron),
            (ParticleType::Proton, ParticleType::Neutron),
            (ParticleType::Photon, ParticleType::Neutron),
            (ParticleType::Electron, ParticleType::Neutron),
        ],
        src if crate::mc3d::light_ion_curve::uses_curve_in_adjoint(src) => Vec::new(),
        src if crate::mc3d::coupled::is_light_ion(src) => {
            let mut v = vec![
                (src, src),
                (ParticleType::Proton, src),
                (ParticleType::Neutron, src),
            ];
            v.extend(LIGHT.iter().filter(|&&p| p != src).map(|&p| (p, src)));
            v
        }
        // Dose from photons is what they deposit inside the detector plus the
        // electrons they set moving around it (`finite_detector`).
        ParticleType::Photon => vec![
            (ParticleType::Photon, ParticleType::Photon),
            (ParticleType::Electron, ParticleType::Photon),
        ],
        other => vec![(other, other)],
    }
}

/// Whether the opt-in two-step bremsstrahlung estimator is asked for.
fn brems_mesh_requested() -> bool {
    std::env::var("SRTC_ADJ_BREMS_MESH").as_deref() == Ok("1")
}

/// The dose response a point adjoint is born with (all coupled groups): see
/// [`finite_detector`](crate::mc3d::finite_detector). The two-step
/// bremsstrahlung estimator never turns a photon into an arriving electron, so
/// with it the photon groups keep the kerma.
pub fn point_adjoint_response(
    m: &srtc_data::MultigroupMatrices,
    tables: &PhysicsTables,
    material: crate::physics::MaterialKind,
    detector_areal_g_cm2: f64,
) -> Vec<f64> {
    if brems_mesh_requested() {
        crate::adjoint::MultigroupData::detector_response(m, tables, material, detector_areal_g_cm2)
    } else {
        crate::mc3d::finite_detector::point_detector_response(
            m,
            tables,
            material,
            detector_areal_g_cm2,
        )
    }
}

/// Whether an adjoint run transports neutrons: `setting`
/// (`[weight] adjoint_neutrons`) if given, else only when a source is one.
///
/// Off by default because neutrons cost a sizeable share of a run and carry
/// little of the dose behind ordinary shielding; behind tens of g/cm² they
/// matter and have to be asked for. A neutron source with neutrons switched
/// off would score nothing, so that is an error.
pub fn resolve_adjoint_neutrons(
    setting: Option<bool>,
    sources: impl IntoIterator<Item = ParticleType>,
) -> Result<bool> {
    let neutron_source = sources.into_iter().any(|p| p == ParticleType::Neutron);
    anyhow::ensure!(
        !(neutron_source && setting == Some(false)),
        "this adjoint run has a neutron source but adjoint_neutrons = false; remove the \
         setting or set it to true"
    );
    Ok(setting.unwrap_or(neutron_source))
}

/// Refuse neutrons on a charged-particle library: it has no neutron data, so
/// they would cross every material and score nothing.
pub fn require_neutron_data(neutrons: bool, xs_path: &std::path::Path) -> Result<()> {
    anyhow::ensure!(
        !(neutrons && srtc_data::library_omits_neutrons(xs_path)),
        "this run transports neutrons, but {} is a charged-particle library (built without \
         neutron data). Build the full library: ./scripts/fetch_physics_data.sh --neutrons",
        xs_path.display()
    );
    Ok(())
}

/// Zero the neutron groups of a coupled-group detector response, so an adjoint
/// run without neutrons births none and no result claims to have scored them.
pub fn strip_neutron_groups(m: &srtc_data::MultigroupMatrices, response: &mut [f64]) {
    let hi = m.neutron_end().min(response.len());
    let lo = m.neutron_base().min(hi);
    response[lo..hi].fill(0.0);
}

/// Species-block bounds `[lo, hi)` in the coupled group layout; `(0, 0)` for a
/// species with no block of its own here (z > 2 ions, and a light ion on a
/// library without its block).
pub fn species_block(m: &srtc_data::MultigroupMatrices, p: ParticleType) -> (usize, usize) {
    match p {
        ParticleType::HeavyIon { .. } | ParticleType::Rustino => (0, 0),
        _ => crate::mc3d::coupled::species_range(m, p).unwrap_or((0, 0)),
    }
}

/// Per-group mean adjoint score (length `n_total`) at one point detector, summed over
/// the per-species passes for `source_particle`. Multiply a species block by the
/// MeV/g→rad conversion to get that species' dose.
///
/// `si_full` is the full coupled Si (or other material) dose response; it is masked to
/// each pass's response block. `detector_id = None` births at the first point detector.
#[allow(clippy::too_many_arguments)]
pub fn adjoint_point_species_spectrum(
    base_config: &TransportConfig,
    geometry: &geometry::Geometry,
    mg: &crate::adjoint::MultigroupData,
    tables: Option<&PhysicsTables>,
    al_m: &srtc_data::MultigroupMatrices,
    fluence: &[SpectrumPoint],
    source_particle: ParticleType,
    source_region: usize,
    si_full: &[f64],
    detector_id: Option<usize>,
    seed_base: u64,
    n_jobs: usize,
) -> Result<Vec<f64>> {
    adjoint_point_species_moments(
        base_config,
        geometry,
        mg,
        tables,
        al_m,
        fluence,
        source_particle,
        source_region,
        si_full,
        detector_id,
        seed_base,
        n_jobs,
    )
    .map(|s| s.mean)
}

/// The per-birth-group adjoint score of a point detector and its variance.
///
/// `mean[g]` is the contribution of detector group `g` (species × energy at
/// the detector) to the response the run was born with: `R(g) · φ(g)`, φ the
/// detector fluence in that group per unit source normalisation. Dividing out
/// `R(g)` therefore leaves the detector fluence itself, and ANY other response
/// folds over the same histories ([`AdjointPointSpectrum::refold`]) — ionising
/// dose and displacement-damage dose for several materials from one run, the
/// way reverse Monte Carlo codes report them.
#[derive(Debug, Clone)]
pub struct AdjointPointSpectrum {
    /// Mean score per birth group (what `adjoint_point_species_spectrum` returns).
    pub mean: Vec<f64>,
    /// Variance of `mean[g]`; groups are independent.
    pub var: Vec<f64>,
}

impl AdjointPointSpectrum {
    /// Total of the born response and its standard error.
    pub fn total(&self) -> (f64, f64) {
        (
            self.mean.iter().sum(),
            self.var.iter().sum::<f64>().max(0.0).sqrt(),
        )
    }

    /// Fold a different detector response over the same histories: the run was
    /// born with `born` (per group), the answer is wanted for `wanted`. Returns
    /// (value, standard error, per-group contributions).
    ///
    /// Errors when `wanted` is non-zero in a group the run never birthed
    /// (`born[g] == 0`): that group's fluence was not sampled, so the fold
    /// would silently drop it.
    pub fn refold(&self, born: &[f64], wanted: &[f64]) -> Result<(f64, f64, Vec<f64>)> {
        anyhow::ensure!(
            born.len() == self.mean.len() && wanted.len() == self.mean.len(),
            "response length {} / {} does not match the {}-group spectrum",
            born.len(),
            wanted.len(),
            self.mean.len()
        );
        let mut per_group = vec![0.0; self.mean.len()];
        let (mut value, mut var) = (0.0, 0.0);
        for g in 0..self.mean.len() {
            if wanted[g] <= 0.0 {
                continue;
            }
            anyhow::ensure!(
                born[g] > 0.0,
                "group {g} carries the wanted response but was not born in the adjoint run"
            );
            let c = wanted[g] / born[g];
            per_group[g] = c * self.mean[g];
            value += per_group[g];
            var += c * c * self.var[g];
        }
        Ok((value, var.max(0.0).sqrt(), per_group))
    }
}

/// [`adjoint_point_species_spectrum`] with the variance of every group.
#[allow(clippy::too_many_arguments)]
pub fn adjoint_point_species_moments(
    base_config: &TransportConfig,
    geometry: &geometry::Geometry,
    mg: &crate::adjoint::MultigroupData,
    tables: Option<&PhysicsTables>,
    al_m: &srtc_data::MultigroupMatrices,
    fluence: &[SpectrumPoint],
    source_particle: ParticleType,
    source_region: usize,
    si_full: &[f64],
    detector_id: Option<usize>,
    seed_base: u64,
    n_jobs: usize,
) -> Result<AdjointPointSpectrum> {
    let neutrons =
        resolve_adjoint_neutrons(base_config.weight.adjoint_neutrons, [source_particle])?;
    let mut combined = vec![0.0; si_full.len()];
    let mut combined_var = vec![0.0; si_full.len()];
    // Two-step photon-carried dose (opt-in while it is being validated outside
    // the sphere harness): `SRTC_ADJ_BREMS_MESH=1`. On any failure to set it
    // up the analog chain runs instead, and says so.
    let emission = if source_particle == ParticleType::Electron && brems_mesh_requested() {
        match brems_emission_mesh(
            base_config,
            geometry,
            mg,
            tables,
            al_m,
            fluence,
            source_region,
            seed_base.wrapping_add(7_919),
            n_jobs,
        ) {
            Ok(mesh) => Some(std::sync::Arc::new(
                crate::mc3d::source::PhotonVolumeSource::Mesh(mesh),
            )),
            Err(e) => {
                eprintln!(
                    "[adjoint] two-step bremsstrahlung estimator unavailable ({e:#}); \
                     using the analog photon chain, which under-predicts the \
                     photon-carried dose behind thick shields"
                );
                None
            }
        }
    } else {
        None
    };
    for (pass_idx, (resp_sp, src_sp)) in adjoint_passes_for(source_particle).iter().enumerate() {
        // Skipped inside the loop, not filtered before it, so every other pass
        // keeps the random stream its position gives it.
        if *resp_sp == ParticleType::Neutron && !neutrons {
            continue;
        }
        let (lo, hi) = species_block(al_m, *resp_sp);
        if lo >= hi {
            continue;
        }
        // Response masked to the response-species block only.
        let mut response = vec![0.0; si_full.len()];
        let hi_c = hi.min(si_full.len());
        response[lo..hi_c].copy_from_slice(&si_full[lo..hi_c]);

        // Inherit the caller's source-sampling mode (Population by default; the viewer
        // sets FixedPerBin). Forcing a mode here would blow up the history count.
        let mut config = base_config.clone();
        config.mode = TransportMode::Adjoint;
        config.workflow = WorkflowMode::PureAdjoint;
        config.weight.adjoint_point_detector_id = detector_id;
        config.weight.adjoint_full_species = false;
        config.weight.detector_response = response;

        // With the emission mesh: the electron pass carries electrons only
        // (dose from photon-produced electrons belongs to the photon pass), and
        // the photon pass never converts — it scores the mesh instead.
        let xs: Box<dyn CrossSections> = Box::new(
            match (&emission, resp_sp) {
                (Some(_), ParticleType::Electron) => MultigroupXs::for_species_masked(
                    mg,
                    *resp_sp,
                    crate::mc3d::coupled::CoupledMask::ElectronsOnly,
                )?,
                (Some(_), ParticleType::Photon) => MultigroupXs::for_species_masked(
                    mg,
                    *resp_sp,
                    crate::mc3d::coupled::CoupledMask::PhotonsOnly,
                )?,
                // An electron made by a photon a neutron made: every block.
                (None, ParticleType::Electron) if *src_sp == ParticleType::Neutron => {
                    MultigroupXs::for_species_masked(
                        mg,
                        *resp_sp,
                        crate::mc3d::coupled::CoupledMask::All,
                    )?
                }
                _ => MultigroupXs::for_species(mg, *resp_sp)?,
            }
            // The light-ion blocks take part in the adjoint only under the
            // diagnostic `SRTC_ADJ_LIGHT_IONS_3D=1` and a pass that involves a
            // light ion; otherwise a light-ion source has no passes at all
            // (`adjoint_passes_for`) and its dose comes from the 1D curve.
            .with_light_ions(
                crate::mc3d::light_ion_curve::adjoint_transports_light_ions()
                    && (crate::mc3d::coupled::is_light_ion(*resp_sp)
                        || crate::mc3d::coupled::is_light_ion(*src_sp)),
            )
            .with_neutrons(neutrons),
        );
        let n_groups = xs.n_groups();

        // Only the detector this pass is born from goes in the bank. The bank is
        // snapshotted and differenced on EVERY history (n_groups per detector),
        // so carrying every detector in the deck made a pass's cost grow with
        // the deck: 180 CPU-s per detector in an 8-detector CAD deck, 818 in a
        // 100-detector one, for identical physics. Nothing reads the other
        // detectors' tallies here — the caller takes `adjoint_spectrum` only.
        let active_point = detector_id.or_else(|| {
            geometry.detectors.iter().find_map(|d| {
                matches!(d.kind, geometry::DetectorKind::Point { .. }).then_some(d.id)
            })
        });
        let mut bank = DetectorBank::new();
        for d in geometry
            .detectors
            .iter()
            .filter(|d| Some(d.id) == active_point)
        {
            match d.kind {
                geometry::DetectorKind::Point { position } => bank
                    .point_detectors
                    .push(PointDetector::new(d.id, d.name.clone(), position, n_groups)),
                geometry::DetectorKind::Surface { surface_id } => bank.surface_detectors.push(
                    SurfaceDetector::new(d.id, d.name.clone(), surface_id, n_groups),
                ),
                geometry::DetectorKind::Volume { region_id } => {
                    let mut det =
                        VolumetricDetector::new(d.id, d.name.clone(), region_id, n_groups);
                    det.configure_spatial(geometry, 4, 4, 4);
                    bank.volumetric_detectors.push(det);
                }
            }
        }

        let mut runner =
            WorkflowRunner::new(config.clone(), geometry.clone(), xs, tables.cloned(), bank);
        runner.n_jobs = n_jobs.max(1);
        let mut source =
            SourceSpectrum::from_irene_fluence(al_m, fluence, *src_sp, Some(source_region), 1.0);
        if let (Some(mesh), ParticleType::Photon) = (&emission, resp_sp) {
            source.current.iter_mut().for_each(|j| *j = 0.0);
            source.photon_volume_source = Some(mesh.clone());
        }
        runner.source_spectrum = Some(source);
        runner.forward_source_region = Some(source_region);
        runner.particle_type = *resp_sp;

        let mut rng = ChaCha8Rng::seed_from_u64(seed_base.wrapping_add(pass_idx as u64));
        let result = runner.run(&mut rng);
        let n = config.n_histories.max(1) as f64;
        for (g, s) in result.adjoint_spectrum.iter().enumerate() {
            if let Some(slot) = combined.get_mut(g) {
                *slot += s / n;
            }
        }
        // Passes are independent runs: their variances add.
        for (g, v) in result.adjoint_spectrum_var.iter().enumerate() {
            if let Some(slot) = combined_var.get_mut(g) {
                *slot += v;
            }
        }
    }
    Ok(AdjointPointSpectrum {
        mean: combined,
        var: combined_var,
    })
}

/// The sphere just enclosing every material region: centre of their combined
/// bounds, radius the bounds' half-diagonal plus a hair. Also returns the
/// bounds and the material ids found.
///
/// This is where an exterior environment is launched from — by the two-step
/// bremsstrahlung estimator and by a forward `[forward_source]` region source
/// (`exterior_environment_sphere`). A CAD assembly is rarely built around the
/// origin, hence the centre.
#[allow(clippy::type_complexity)]
pub fn material_bounding_sphere(
    geometry: &geometry::Geometry,
) -> Result<(glam::DVec3, f64, [f64; 3], [f64; 3], Vec<u16>)> {
    use crate::mc3d::mgxs::VOID_MATERIAL;
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    let mut materials: Vec<u16> = Vec::new();
    for r in &geometry.regions {
        if r.is_void || r.is_world || r.material_id == VOID_MATERIAL {
            continue;
        }
        let b = geometry
            .region_aabb(r.id)
            .filter(|b| b.min.iter().chain(b.max.iter()).all(|v| v.is_finite()))
            .ok_or_else(|| anyhow::anyhow!("region '{}' has no finite bounds", r.name))?;
        for a in 0..3 {
            lo[a] = lo[a].min(b.min[a]);
            hi[a] = hi[a].max(b.max[a]);
        }
        if !materials.contains(&(r.material_id as u16)) {
            materials.push(r.material_id as u16);
        }
    }
    anyhow::ensure!(!materials.is_empty(), "geometry has no material regions");
    let center = glam::DVec3::new(
        0.5 * (lo[0] + hi[0]),
        0.5 * (lo[1] + hi[1]),
        0.5 * (lo[2] + hi[2]),
    );
    let radius = 0.5
        * ((hi[0] - lo[0]).powi(2) + (hi[1] - lo[1]).powi(2) + (hi[2] - lo[2]).powi(2)).sqrt()
        * 1.001
        + 1.0e-3;
    Ok((center, radius, lo, hi, materials))
}

/// The exterior sphere a forward environment source is launched from, checked
/// to lie in transportable void: just enclosing every material region, every
/// probe point on it in a void, non-world cell of positive importance.
///
/// A forward `[forward_source]` region source used to birth uniformly through
/// the named void cell's volume. That made "per source particle" depend on how
/// big a void the deck happened to have, sampled only a fixed +-50 cm box about
/// the origin, and — in a CAD assembly, whose one void cell also fills the gaps
/// between parts — launched part of the environment from inside the shielding:
/// two nested Al shells sharing one void cell read the same dose behind a 5 mm
/// outer shell as behind a 100 mm one to within a factor 2 (it should be ~9).
pub fn exterior_environment_sphere(
    geometry: &geometry::Geometry,
    importance: impl Fn(usize) -> f64,
) -> Result<(glam::DVec3, f64)> {
    let (center, radius, ..) = material_bounding_sphere(geometry)?;
    let golden = std::f64::consts::PI * (3.0 - 5.0f64.sqrt());
    let n = 64;
    for i in 0..n {
        // Fibonacci points: an even spread over the sphere.
        let z = 1.0 - 2.0 * (i as f64 + 0.5) / n as f64;
        let r = (1.0 - z * z).sqrt();
        let phi = golden * i as f64;
        let d = glam::DVec3::new(r * phi.cos(), r * phi.sin(), z);
        let p = center + d * (radius * (1.0 + 1.0e-6));
        let ok = geometry
            .which_region(p)
            .and_then(|id| geometry.regions.get(id).map(|reg| (id, reg)))
            .map(|(id, reg)| reg.is_void && !reg.is_world && importance(id) > 0.0)
            .unwrap_or(false);
        anyhow::ensure!(
            ok,
            "the sphere enclosing every material region (R = {radius:.3} cm about \
             {center:.3}) leaves the transportable void at {p:.3} — the world must \
             extend past it"
        );
    }
    Ok((center, radius))
}

/// Forward half of the two-step photon-carried dose: run the environment's
/// electrons through `geometry` and return the bremsstrahlung emission mesh
/// ([`crate::mc3d::brems_mesh`]) per unit fluence.
///
/// The electrons are launched from a sphere just outside every material
/// region, centred on their combined bounds, which must lie in
/// `source_region` — the same isotropic environment the adjoint folds against there. Cheap relative to a
/// forward dose run because electrons stop within millimetres and nothing has
/// to reach the detector.
///
/// `SRTC_ADJ_SKIN_FWD` sets the histories per source bin (default 2000) and
/// `SRTC_ADJ_BREMS_MESH_BINS` the voxel count along the longest axis (default 48).
#[allow(clippy::too_many_arguments)]
pub fn brems_emission_mesh(
    base_config: &TransportConfig,
    geometry: &geometry::Geometry,
    mg: &crate::adjoint::MultigroupData,
    tables: Option<&PhysicsTables>,
    al_m: &srtc_data::MultigroupMatrices,
    fluence: &[SpectrumPoint],
    source_region: usize,
    seed: u64,
    n_jobs: usize,
) -> Result<crate::mc3d::brems_mesh::BremsEmissionMesh> {
    use crate::io::HistorySamplingMode;
    use crate::mc3d::brems_mesh::{
        energy_bin, BremsEmissionMesh, ElectronMomentMesh, Grid, N_E_BINS,
    };
    use crate::physics::MaterialKind;

    let (center, radius, lo, hi, materials) = material_bounding_sphere(geometry)?;
    for d in [
        glam::DVec3::X,
        -glam::DVec3::X,
        glam::DVec3::Y,
        -glam::DVec3::Y,
        glam::DVec3::Z,
        -glam::DVec3::Z,
    ] {
        anyhow::ensure!(
            geometry.which_region(center + d * radius) == Some(source_region),
            "the bounding sphere (R = {radius:.3} cm about {center:.3}) is not inside the source region"
        );
    }

    let longest = (0..3).map(|a| hi[a] - lo[a]).fold(0.0f64, f64::max);
    let n_long: usize = std::env::var("SRTC_ADJ_BREMS_MESH_BINS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(48)
        .max(1);
    let mut bins = [1usize; 3];
    let mut spacing = [0.0f64; 3];
    for a in 0..3 {
        let size = (hi[a] - lo[a]).max(1.0e-6);
        bins[a] = ((size / longest * n_long as f64).ceil() as usize).max(1);
        spacing[a] = size / bins[a] as f64;
    }
    let grid = Grid {
        origin: lo,
        spacing,
        bins,
    };

    let xs = MultigroupXs::for_species(mg, ParticleType::Electron)?;
    let group_range = xs.primary_group_range();
    let n_groups = xs.n_groups();

    // ρ·σ(e → γ) per coarse electron bin: the mean over the fine groups in it.
    let mut production = std::collections::HashMap::new();
    for &mat in &materials {
        let (Some(m), Ok(kind)) = (mg.material(mat), MaterialKind::from_id(mat)) else {
            continue;
        };
        let rho = kind.density_g_cm3();
        let (e0, ne, g0, ng) = (m.electron_base(), m.n_e(), m.photon_base(), m.n_g());
        let mut prod = vec![0.0f64; N_E_BINS * n_groups];
        let mut count = [0usize; N_E_BINS];
        for ge in e0..e0 + ne {
            let Some(bin) = energy_bin(xs.energy_of_group(ge)) else {
                continue;
            };
            count[bin] += 1;
            for k in g0..g0 + ng {
                prod[bin * n_groups + k] += m.forward(0, ge, k) * rho;
            }
        }
        for bin in 0..N_E_BINS {
            if count[bin] > 1 {
                for v in &mut prod[bin * n_groups..(bin + 1) * n_groups] {
                    *v /= count[bin] as f64;
                }
            }
        }
        production.insert(
            mat,
            prod.into_iter().map(|v| v as f32).collect::<Vec<f32>>(),
        );
    }
    anyhow::ensure!(
        !production.is_empty(),
        "no multigroup data for the geometry's materials"
    );

    let mut config = base_config.clone();
    config.mode = TransportMode::Forward;
    config.workflow = WorkflowMode::PureForward;
    config.n_histories = std::env::var("SRTC_ADJ_SKIN_FWD")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(2000);
    config.source_sampling = HistorySamplingMode::FixedPerBin;
    config.forward_source = None;
    config.track_output = None;
    config.mesh_tallies = Vec::new();
    config.weight = crate::mc3d::config::WeightConfig {
        weight_diagnostics: false,
        ..Default::default()
    };

    let mut bank = DetectorBank::new();
    bank.electron_moment_mesh = Some(ElectronMomentMesh::new(grid));
    let mut runner = WorkflowRunner::new(
        config,
        geometry.clone(),
        Box::new(xs),
        tables.cloned(),
        bank,
    );
    runner.source_spectrum = Some(SourceSpectrum::from_irene_fluence(
        al_m,
        fluence,
        ParticleType::Electron,
        Some(source_region),
        1.0,
    ));
    runner.forward_exterior_radius = Some(radius);
    runner.forward_exterior_center = center;
    runner.n_jobs = n_jobs.max(1);
    runner.particle_type = ParticleType::Electron;
    runner.source_group_range = Some(group_range);
    runner.exit_correction = None;
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let _ = runner.run(&mut rng);

    let tally = runner
        .detectors
        .electron_moment_mesh
        .take()
        .ok_or_else(|| anyhow::anyhow!("forward run returned no moment tally"))?;
    anyhow::ensure!(
        !tally.cells.is_empty(),
        "no electron entered a material region in the forward run"
    );
    // FixedPerBin births carry current[g]/hpg, so the tally sum is per source;
    // × πR² makes it per unit fluence, ÷ voxel volume makes it a flux.
    let scale = std::f64::consts::PI * radius * radius / grid.voxel_volume();
    Ok(BremsEmissionMesh::from_tally(
        &tally, scale, production, n_groups,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn neutrons_are_off_unless_asked_for_or_the_source() {
        const PROTON: ParticleType = ParticleType::Proton;
        const ELECTRON: ParticleType = ParticleType::Electron;
        const NEUTRON: ParticleType = ParticleType::Neutron;
        let r = |setting, sources: &[ParticleType]| {
            resolve_adjoint_neutrons(setting, sources.iter().copied())
        };
        assert!(!r(None, &[PROTON, ELECTRON]).unwrap());
        assert!(!r(Some(false), &[PROTON]).unwrap());
        assert!(r(Some(true), &[PROTON]).unwrap());
        assert!(r(None, &[PROTON, NEUTRON]).unwrap());
        assert!(r(Some(true), &[NEUTRON]).unwrap());
        let err = r(Some(false), &[PROTON, NEUTRON]).unwrap_err().to_string();
        assert!(err.contains("adjoint_neutrons"), "{err}");
    }
}
