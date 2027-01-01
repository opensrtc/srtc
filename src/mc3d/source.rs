//! Adjoint sources and source-spectrum scoring (Part 4.4).
//!
//! An [`AdjointSource`] births adjoint pseudo-particles at a detector (point,
//! surface, or volume). [`adjoint_score_at_source`] / [`adjoint_fold`] are the
//! adjoint estimator: an arriving pseudo-particle's weight contracted with the
//! environment spectrum [`SourceSpectrum::current`] of its own species. Where
//! the fold fires (first entry into a material source region, or escape from
//! the geometry for a void source region) is decided in
//! `track::track_particle_3d`.

use geometry::{nudge_off_surface, DVec3, Geometry, SurfacePoint, SurfaceSampler};
use rand::Rng;
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering as AtomicOrdering};

/// Diagnostic accumulators splitting the folded adjoint score by lineage:
/// direct (same-species all the way) vs crossed-species (e.g. the adjoint
/// e→γ→e bremsstrahlung importance chain). Per lineage we track sum, sum of
/// squares, max and count so the variance share of each channel is measurable
/// (Phase 3b, heavy-tail control). f64 bits in atomics; see
/// [`adjoint_fold_split`] / [`adjoint_fold_moments`].
static ADJ_FOLD_DIRECT_BITS: AtomicU64 = AtomicU64::new(0);
static ADJ_FOLD_CROSSED_BITS: AtomicU64 = AtomicU64::new(0);
static ADJ_FOLD_DIRECT_SQ_BITS: AtomicU64 = AtomicU64::new(0);
static ADJ_FOLD_CROSSED_SQ_BITS: AtomicU64 = AtomicU64::new(0);
static ADJ_FOLD_DIRECT_MAX_BITS: AtomicU64 = AtomicU64::new(0);
static ADJ_FOLD_CROSSED_MAX_BITS: AtomicU64 = AtomicU64::new(0);
static ADJ_FOLD_DIRECT_N: AtomicU64 = AtomicU64::new(0);
static ADJ_FOLD_CROSSED_N: AtomicU64 = AtomicU64::new(0);

fn atomic_f64_add(cell: &AtomicU64, x: f64) {
    let _ = cell.fetch_update(AtomicOrdering::Relaxed, AtomicOrdering::Relaxed, |bits| {
        Some((f64::from_bits(bits) + x).to_bits())
    });
}

fn atomic_f64_max(cell: &AtomicU64, x: f64) {
    let _ = cell.fetch_update(AtomicOrdering::Relaxed, AtomicOrdering::Relaxed, |bits| {
        let cur = f64::from_bits(bits);
        if x > cur {
            Some(x.to_bits())
        } else {
            None
        }
    });
}

/// (direct, crossed-species) folded adjoint score since last reset.
pub fn adjoint_fold_split(reset: bool) -> (f64, f64) {
    let (d, c) = adjoint_fold_moments(reset);
    (d.sum, c.sum)
}

#[derive(Debug, Clone, Copy, Default)]
pub struct FoldMoments {
    pub sum: f64,
    pub sum_sq: f64,
    pub max: f64,
    pub n: u64,
}

/// Per-lineage (direct, crossed) fold moments since last reset.
pub fn adjoint_fold_moments(reset: bool) -> (FoldMoments, FoldMoments) {
    let readf = |cell: &AtomicU64| {
        if reset {
            f64::from_bits(cell.swap(0, AtomicOrdering::Relaxed))
        } else {
            f64::from_bits(cell.load(AtomicOrdering::Relaxed))
        }
    };
    let readn = |cell: &AtomicU64| {
        if reset {
            cell.swap(0, AtomicOrdering::Relaxed)
        } else {
            cell.load(AtomicOrdering::Relaxed)
        }
    };
    (
        FoldMoments {
            sum: readf(&ADJ_FOLD_DIRECT_BITS),
            sum_sq: readf(&ADJ_FOLD_DIRECT_SQ_BITS),
            max: readf(&ADJ_FOLD_DIRECT_MAX_BITS),
            n: readn(&ADJ_FOLD_DIRECT_N),
        },
        FoldMoments {
            sum: readf(&ADJ_FOLD_CROSSED_BITS),
            sum_sq: readf(&ADJ_FOLD_CROSSED_SQ_BITS),
            max: readf(&ADJ_FOLD_CROSSED_MAX_BITS),
            n: readn(&ADJ_FOLD_CROSSED_N),
        },
    )
}

use super::config::WeightConfig;
use super::mgxs::CrossSections;
use super::particle::Particle;
use super::weight::adjoint_initial_weight;
use super::{ParticleType, TransportMode};

/// Multigroup block layout for species-aware source lookup.
#[derive(Debug, Clone, Copy)]
pub struct SourceGroupLayout {
    pub electron_base: usize,
    pub n_e: usize,
    pub photon_base: usize,
    pub n_g: usize,
    pub hadron_base: usize,
    pub n_h: usize,
    pub neutron_base: usize,
    pub n_n: usize,
    /// Helium blocks (multigroup schema 2); `n_alpha = n_he3 = 0` without.
    pub alpha_base: usize,
    pub n_alpha: usize,
    pub he3_base: usize,
    pub n_he3: usize,
    /// Deuteron / triton blocks (multigroup schema 3); empty without.
    pub deuteron_base: usize,
    pub n_deuteron: usize,
    pub triton_base: usize,
    pub n_triton: usize,
}

impl SourceGroupLayout {
    pub fn from_matrices(m: &srtc_data::MultigroupMatrices) -> Self {
        Self {
            electron_base: m.electron_base(),
            n_e: m.n_e(),
            photon_base: m.photon_base(),
            n_g: m.n_g(),
            hadron_base: m.hadron_base(),
            n_h: m.n_h(),
            neutron_base: m.neutron_base(),
            n_n: m.n_n(),
            alpha_base: m.alpha_base(),
            n_alpha: m.n_alpha(),
            he3_base: m.he3_base(),
            n_he3: m.n_he3(),
            deuteron_base: m.deuteron_base(),
            n_deuteron: m.n_deuteron(),
            triton_base: m.triton_base(),
            n_triton: m.n_triton(),
        }
    }

    /// The particle's own block. Empty (`lo == hi`) for a light ion on a
    /// library without its block, and for every z > 2 ion: such a particle
    /// matches NO source group, rather than the proton block's.
    pub fn range(&self, particle: ParticleType) -> (usize, usize) {
        use crate::physics::ParticleKind;
        match particle {
            ParticleKind::Electron => (self.electron_base, self.electron_base + self.n_e),
            ParticleKind::Photon => (self.photon_base, self.photon_base + self.n_g),
            // Neutron sources land in the neutron block when the library has
            // one; legacy (n_n = 0) libraries keep the historical hadron-block
            // fallback.
            ParticleKind::Neutron if self.n_n > 0 => {
                (self.neutron_base, self.neutron_base + self.n_n)
            }
            ParticleKind::Alpha => (self.alpha_base, self.alpha_base + self.n_alpha),
            ParticleKind::He3 => (self.he3_base, self.he3_base + self.n_he3),
            ParticleKind::Deuteron => (self.deuteron_base, self.deuteron_base + self.n_deuteron),
            ParticleKind::Triton => (self.triton_base, self.triton_base + self.n_triton),
            ParticleKind::HeavyIon { .. } => (self.he3_base, self.he3_base),
            ParticleKind::Proton | ParticleKind::Neutron | ParticleKind::Rustino => {
                (self.hadron_base, self.hadron_base + self.n_h)
            }
        }
    }
}

/// Where an adjoint source is anchored.
#[derive(Debug, Clone)]
pub enum AdjointSource {
    AtPointDetector {
        detector_id: usize,
        position: DVec3,
    },
    AtSurfaceDetector {
        detector_id: usize,
        surface_id: usize,
    },
    AtVolumetricDetector {
        detector_id: usize,
        region_id: usize,
    },
}

impl AdjointSource {
    /// The detector id this source is anchored to.
    pub fn detector_id(&self) -> usize {
        match self {
            AdjointSource::AtPointDetector { detector_id, .. }
            | AdjointSource::AtSurfaceDetector { detector_id, .. }
            | AdjointSource::AtVolumetricDetector { detector_id, .. } => *detector_id,
        }
    }

    /// Sample an adjoint pseudo-particle of energy `energy_group` from this
    /// source, setting its adjoint detector id and birth weight.
    ///
    /// When `direction_toward` is set, the launch direction is sampled uniformly
    /// over the hemisphere pointing toward that vector (slab adjoint sources).
    pub fn sample_particle(
        &self,
        energy_group: usize,
        weight_config: &WeightConfig,
        geometry: &Geometry,
        xs: &dyn CrossSections,
        particle_type: ParticleType,
        direction_toward: Option<DVec3>,
        rng: &mut impl Rng,
    ) -> Particle {
        self.sample_particle_inner(
            energy_group,
            weight_config,
            geometry,
            Some(xs),
            particle_type,
            direction_toward,
            rng,
        )
    }

    /// Birth on a surface with the launch direction confined to a polar-angle
    /// bin about the local **outward** normal.
    ///
    /// Used to measure the boundary flux one angle bin at a time. The direction
    /// convention is the reciprocity one and worth stating, because getting it
    /// backwards is invisible in an angle-integrated tally: an adjoint particle
    /// travels *opposite* to the forward particle whose importance it carries,
    /// so births launched at polar cosine `mu` about the OUTWARD normal measure
    /// the forward flux arriving at cosine `mu` about the INWARD normal. (The
    /// physical check: an adjoint history has to travel toward the source to
    /// score at all, and the forward flux it reports is the one coming from
    /// there.)
    ///
    /// Returns `None` for anything but a surface source, or an unbounded surface.
    #[allow(clippy::too_many_arguments)]
    pub fn sample_particle_in_angle_bin(
        &self,
        energy_group: usize,
        weight_config: &WeightConfig,
        geometry: &Geometry,
        xs: &dyn CrossSections,
        particle_type: ParticleType,
        mu_lo: f64,
        mu_hi: f64,
        rng: &mut impl Rng,
    ) -> Option<Particle> {
        let AdjointSource::AtSurfaceDetector { surface_id, .. } = self else {
            return None;
        };
        let sampler = geometry
            .surfaces
            .get(*surface_id)
            .and_then(SurfaceSampler::new)?;
        let point = sampler.sample([rng.gen(), rng.gen(), rng.gen()]);

        // Uniform in solid angle within the bin: mu uniform in [lo, hi), azimuth
        // uniform. Sampling mu uniformly is what makes the bin's estimate the
        // solid-angle average of the angular flux over it.
        let mu = mu_lo + (mu_hi - mu_lo) * rng.gen::<f64>();
        let phi = rng.gen::<f64>() * std::f64::consts::TAU;
        let direction = super::mgxs::rotate_direction(point.normal, mu, phi);

        let position = nudge_off_surface(point, direction.dot(point.normal) < 0.0);
        let energy = xs.energy_of_group(energy_group);
        let weight = weight_config.adjoint_source_weight.unwrap_or(1.0);
        let mut p = Particle::new(
            position,
            direction,
            energy,
            particle_type,
            TransportMode::Adjoint,
            weight,
        );
        p.adjoint_detector_id = Some(self.detector_id());
        p.weight_min = weight_config.roulette_threshold(weight);
        p.weight_max = weight_config.split_threshold(weight);
        Some(p)
    }

    fn sample_particle_inner(
        &self,
        energy_group: usize,
        weight_config: &WeightConfig,
        geometry: &Geometry,
        xs: Option<&dyn CrossSections>,
        particle_type: ParticleType,
        direction_toward: Option<DVec3>,
        rng: &mut impl Rng,
    ) -> Particle {
        let (position, surface_normal) = self.sample_position(geometry, rng);
        let direction = match direction_toward {
            Some(toward) if toward.length_squared() > super::EPSILON => {
                sample_isotropic_hemisphere(toward.normalize(), rng)
            }
            _ => sample_isotropic(rng),
        };
        // Born on a surface: step off it, onto the side the particle is about to
        // travel into. A point with `f == 0` belongs to no region, so leaving it
        // there kills the history at birth (`track::born_outside_geometry`).
        let position = match surface_normal {
            Some(n) => nudge_off_surface(
                SurfacePoint {
                    position,
                    normal: n,
                },
                direction.dot(n) < 0.0,
            ),
            None => position,
        };

        // Kinetic energy of the adjoint pseudo-particle. Sampling CONTINUOUSLY
        // (log-uniform) within the birth group instead of pinning at the
        // representative energy removes an aliasing loss for steep-dE/dx
        // species: with midpoint births the continuous reverse-CSD climb maps
        // the discrete birth ladder onto a discrete arrival ladder whose
        // spacing compresses by S(E_arr)/S(E_birth) — at low proton energies
        // most arrival groups become unreachable and the source fold scores
        // zero — HYPOTHESIS REFUTED for the thin-shield proton collapse (the
        // real causes were elsewhere; see docs/ADJOINT_FIX_STRATEGY.md).
        // `SRTC_ADJ_BIRTH_INGROUP=1` enables (diagnostic, default OFF).
        let energy = xs
            .map(|x| {
                let e_mid = x.energy_of_group(energy_group);
                if !adj_birth_ingroup() {
                    return e_mid;
                }
                sample_energy_in_group(x, energy_group, e_mid, rng)
            })
            .unwrap_or(energy_group as f64);

        // Adjoint birth weight: detector response at this energy, normalised.
        let response = weight_config
            .detector_response
            .get(energy_group)
            .copied()
            .unwrap_or(1.0);
        let weight = weight_config
            .adjoint_source_weight
            .unwrap_or_else(|| adjoint_initial_weight(response, 1.0, 1.0));

        let mut p = Particle::new(
            position,
            direction,
            energy,
            particle_type,
            TransportMode::Adjoint,
            weight,
        );
        p.adjoint_detector_id = Some(self.detector_id());
        p.weight_min = weight_config.roulette_threshold(weight);
        p.weight_max = weight_config.split_threshold(weight);
        p
    }

    /// Birth point, plus the outward normal when the birth was on a surface (so
    /// the caller can step the particle clear of it).
    fn sample_position(&self, geometry: &Geometry, rng: &mut impl Rng) -> (DVec3, Option<DVec3>) {
        match self {
            AdjointSource::AtPointDetector { position, .. } => (*position, None),
            AdjointSource::AtSurfaceDetector { surface_id, .. } => {
                // Uniform by area over the whole surface — the adjoint analogue
                // of a surface source, and what makes "reverse-transport from
                // this part's boundary" mean the boundary rather than one point
                // on it.
                match geometry
                    .surfaces
                    .get(*surface_id)
                    .and_then(SurfaceSampler::new)
                {
                    Some(sampler) => {
                        let p = sampler.sample([rng.gen(), rng.gen(), rng.gen()]);
                        (p.position, Some(p.normal))
                    }
                    // Unbounded surface (a plane, an infinite cylinder): there
                    // is no uniform distribution over it. Falling back to the
                    // origin is wrong but visible — the run reports every
                    // history born at one point — where silently biasing the
                    // sample toward some arbitrary bounded patch would not be.
                    None => (DVec3::ZERO, None),
                }
            }
            AdjointSource::AtVolumetricDetector { region_id, .. } => {
                (sample_in_region(geometry, *region_id, rng), None)
            }
        }
    }
}

/// Rejection-sample a point uniformly inside `region_id`.
///
/// Uniform *by volume*, which is what a volume-averaged tally needs: the adjoint
/// source density has to match the density the forward tally averages over, or
/// the two-step coupling estimates a differently-weighted quantity than the
/// direct calculation it must agree with.
///
/// Falls back to the region AABB centre when the region is too thin for the
/// budget to find it. That is a real bias, so it is worth knowing the shape of
/// it: `MAX_TRIES` misses only when the region fills less than roughly 1/256 of
/// its own bounding box, which for a convex part is a very oblique sliver.
fn sample_in_region(geometry: &Geometry, region_id: usize, rng: &mut impl Rng) -> DVec3 {
    const MAX_TRIES: usize = 256;
    let Some(aabb) = geometry.region_aabb(region_id) else {
        return DVec3::ZERO;
    };
    let min = DVec3::new(aabb.min[0], aabb.min[1], aabb.min[2]);
    let max = DVec3::new(aabb.max[0], aabb.max[1], aabb.max[2]);
    let span = max - min;
    if !span.is_finite() || span.min_element() < 0.0 {
        return DVec3::ZERO;
    }
    for _ in 0..MAX_TRIES {
        let p = min
            + DVec3::new(
                span.x * rng.gen::<f64>(),
                span.y * rng.gen::<f64>(),
                span.z * rng.gen::<f64>(),
            );
        if geometry.which_region(p) == Some(region_id) {
            return p;
        }
    }
    (min + max) * 0.5
}

/// Sample a unit vector isotropically over the sphere.
fn sample_isotropic(rng: &mut impl Rng) -> DVec3 {
    let z = 2.0 * rng.gen::<f64>() - 1.0;
    let phi = rng.gen::<f64>() * std::f64::consts::TAU;
    let r = (1.0 - z * z).max(0.0).sqrt();
    DVec3::new(r * phi.cos(), r * phi.sin(), z)
}

/// Sample a unit vector uniformly over the hemisphere `{ d | d·n̂ > 0 }`.
fn sample_isotropic_hemisphere(normal: DVec3, rng: &mut impl Rng) -> DVec3 {
    loop {
        let d = sample_isotropic(rng);
        if d.dot(normal) > 0.0 {
            return d.normalize();
        }
    }
}

/// A volumetric photon source in the outer skin of a sphere, for the adjoint
/// photon pass: the bremsstrahlung emission density `q(depth, photon group)`
/// produced by the environment's electrons, tabulated against depth below the
/// outer surface.
///
/// Why it exists. The photon-carried dose deep in a shield is
/// `∫ q(x, k) ψ†(x, k) dV dk`: the photon source times the adjoint photon flux.
/// The analog route samples that integral by converting an adjoint photon to
/// an adjoint electron and walking it to the surface, which only scores when
/// the conversion lands within an electron range of the outside — a millimetre
/// skin on a path many centimetres long. Measured, one history in 5000 decided
/// the answer (docs/ELECTRON_ADJOINT_CHMS_LOG.md M12). Scoring `w · ℓ · q` on
/// every flight segment instead is the same integral with every photon that
/// crosses the skin contributing.
///
/// `q` comes from a forward electron run (electron flux by depth × the e→γ
/// production block), which is cheap precisely because electrons do not go deep.
#[derive(Debug, Clone)]
pub struct SkinPhotonSource {
    pub center: DVec3,
    pub outer_radius_cm: f64,
    /// Material the table was built for; segments in any other material score 0.
    pub material_id: usize,
    /// Depth-below-surface bin edges [cm], ascending from 0.
    pub depth_edges_cm: Vec<f64>,
    /// Equal bins in `μ = −Ω·r̂` on [−1, 1], the cosine between the EMITTED
    /// photon's direction and the inward radial.
    pub mu_bins: usize,
    /// `density[depth bin][μ bin · n_groups + coupled group]`: photons emitted
    /// per cm³ **as if the μ bin's intensity filled all 4π** — i.e. 4π × the
    /// per-steradian emission density — per unit of the environment fluence the
    /// electron flux was normalised to. An isotropic source has the same value
    /// in every μ bin, equal to its total emission density.
    pub density: Vec<Vec<f64>>,
    pub n_groups: usize,
}

impl SkinPhotonSource {
    /// `∫ q ds` along a straight ADJOINT flight segment, by the midpoint rule
    /// on sub-steps no longer than half the thinnest depth bin. The adjoint
    /// photon retraces a forward photon backwards, so the emission direction
    /// looked up is `−dir`.
    pub fn track_integral(&self, start: DVec3, dir: DVec3, len: f64, group: usize) -> f64 {
        if len <= 0.0 || self.depth_edges_cm.len() < 2 || self.mu_bins == 0 {
            return 0.0;
        }
        let max_depth = self.depth_edges_cm[self.depth_edges_cm.len() - 1];
        let thinnest = self
            .depth_edges_cm
            .windows(2)
            .map(|w| w[1] - w[0])
            .fold(f64::INFINITY, f64::min)
            .max(1.0e-6);
        let n = ((len / (0.5 * thinnest)).ceil() as usize).clamp(1, 512);
        let h = len / n as f64;
        let mut sum = 0.0;
        for i in 0..n {
            let x = start + dir * ((i as f64 + 0.5) * h);
            let rel = x - self.center;
            let r = rel.length();
            let depth = self.outer_radius_cm - r;
            if !(0.0..max_depth).contains(&depth) || r <= 0.0 {
                continue;
            }
            let bin = self
                .depth_edges_cm
                .partition_point(|&e| e <= depth)
                .saturating_sub(1)
                .min(self.density.len().saturating_sub(1));
            // Forward photon direction is −dir; μ = −(−dir)·r̂ = dir·r̂.
            let mu = (dir.dot(rel) / r).clamp(-1.0, 1.0);
            let mb = (((mu + 1.0) * 0.5 * self.mu_bins as f64) as usize).min(self.mu_bins - 1);
            sum += self.density[bin]
                .get(mb * self.n_groups + group)
                .copied()
                .unwrap_or(0.0);
        }
        sum * h
    }
}

/// A bremsstrahlung emission density an adjoint photon scores against along
/// its flight segments, in place of an analog γ†→e† conversion.
#[derive(Debug, Clone)]
pub enum PhotonVolumeSource {
    /// Depth × radial-cosine table in a sphere (the validation harness).
    Skin(SkinPhotonSource),
    /// Cartesian mesh in an arbitrary geometry.
    Mesh(super::brems_mesh::BremsEmissionMesh),
}

impl PhotonVolumeSource {
    pub fn track_integral(
        &self,
        start: DVec3,
        dir: DVec3,
        len: f64,
        group: usize,
        material_id: usize,
    ) -> f64 {
        match self {
            // The skin table is per unit path IN its material.
            Self::Skin(s) if s.material_id == material_id => {
                s.track_integral(start, dir, len, group)
            }
            Self::Skin(_) => 0.0,
            // The mesh is a whole-voxel average (material and void alike), so
            // it is integrated over every segment whatever it runs through.
            Self::Mesh(m) => m.track_integral(start, dir, len, group),
        }
    }
}

/// A forward source term defined over energy groups and (optionally) a region.
///
/// This is the definition used by the adjoint estimator: `J(E, position)` is
/// `current[group]` inside `region_id` (or everywhere when `region_id` is
/// `None`). For the verification benchmarks this is a simple analytic/uniform
/// source; the real environment (IRENE/BON2020) spectrum would populate
/// `current` and the group structure from `source_spectrum.h5` (see
/// PHYSICS_TRANSITION.md).
#[derive(Debug, Clone, Default)]
pub struct SourceSpectrum {
    pub energy_groups: usize,
    /// Per-group environment spectrum `J_g`, integrated over the group.
    ///
    /// Despite the name this is an omnidirectional SCALAR fluence/flux, not a
    /// surface current: from an IRENE file it is #/cm²/day per group (see
    /// [`Self::from_irene_fluence`]); a synthetic spectrum may be in any unit,
    /// which then carries through to the adjoint score. The surface-coupled
    /// stage 1 relies on the scalar-flux reading (its `/4π` conversion).
    pub current: Vec<f64>,
    /// Representative group energies [MeV], used to map a particle energy to a
    /// group; empty falls back to integer group indexing.
    pub group_energies: Vec<f64>,
    /// Region the source occupies; `None` means the whole geometry.
    pub region_id: Option<usize>,
    /// Primary species represented by this spectrum (IRENE mono-species sources).
    pub source_particle: Option<ParticleType>,
    /// Block layout for species-aware adjoint scoring.
    pub layout: Option<SourceGroupLayout>,
    /// Volumetric photon source scored along adjoint photon flight segments
    /// (see [`PhotonVolumeSource`]); `None` for every ordinary run.
    pub photon_volume_source: Option<std::sync::Arc<PhotonVolumeSource>>,
}

impl SourceSpectrum {
    pub fn new(energy_groups: usize) -> Self {
        Self {
            energy_groups,
            current: vec![0.0; energy_groups],
            group_energies: Vec::new(),
            region_id: None,
            source_particle: None,
            layout: None,
            photon_volume_source: None,
        }
    }

    fn with_species_metadata(
        mut self,
        m: &srtc_data::MultigroupMatrices,
        particle: ParticleType,
    ) -> Self {
        self.source_particle = Some(particle);
        self.layout = Some(SourceGroupLayout::from_matrices(m));
        self
    }

    /// Uniform single-group source of strength `j` in `region_id`.
    pub fn uniform_single_group(j: f64, energy_mev: f64, region_id: Option<usize>) -> Self {
        Self {
            energy_groups: 1,
            current: vec![j],
            group_energies: vec![energy_mev],
            region_id,
            source_particle: None,
            layout: None,
            photon_volume_source: None,
        }
    }

    /// One primary per history at `energy_mev`: unit strength in the birth group.
    ///
    /// Matches 1-D Shield2Dose `per_history` mono spectra (`current[g] = 1` at the
    /// group containing `energy_mev`, zero elsewhere in the primary block).
    pub fn mono_per_history(
        m: &srtc_data::MultigroupMatrices,
        energy_mev: f64,
        particle: ParticleType,
        region_id: Option<usize>,
    ) -> Self {
        use crate::adjoint::MultigroupData as Data;

        let mut current = vec![0.0; m.n_total];
        // The particle's own block: neutrons their neutron block (this used to
        // put a mono neutron in the PROTON block), helium its helium block —
        // refused, never the proton block, on a library without one.
        let (gs, base, n) = Data::species_block(m, particle).unwrap_or_else(|e| panic!("{e:#}"));
        let e_ev = energy_mev.max(1e-12) * 1.0e6;
        let g = gs
            .group_index(e_ev)
            .unwrap_or_else(|| nearest_group_by_midpoint(&gs, e_ev, n));
        current[base + g] = 1.0;

        let mut group_energies: Vec<f64> =
            m.group_energies().iter().map(|e_ev| e_ev / 1.0e6).collect();
        // Launch at the energy asked for, not the group's representative one.
        // A 5 MeV electron is otherwise born at 4.870 MeV (group
        // [4.732, 5.012]), which is ~3% of range — invisible mid-range, a
        // 30% dose deficit at the end of it.
        if let Some(e) = group_energies.get_mut(base + g) {
            *e = energy_mev;
        }
        Self {
            energy_groups: current.len(),
            current,
            group_energies,
            region_id,
            source_particle: None,
            layout: None,
            photon_volume_source: None,
        }
        .with_species_metadata(m, particle)
    }

    /// Tabulate a differential power-law fluence φ(E) = `amplitude` · E^(−`spectral_index`)
    /// [#/cm²/MeV] on log-spaced energy nodes (for transport / validation).
    pub fn power_law_fluence(
        e_min_mev: f64,
        e_max_mev: f64,
        n_points: usize,
        spectral_index: f64,
        amplitude: f64,
    ) -> Vec<crate::io::SpectrumPoint> {
        let n = n_points.max(2);
        let e0 = e_min_mev.max(1e-9);
        let e1 = e_max_mev.max(e0 * (1.0 + 1e-6));
        let log0 = e0.ln();
        let log1 = e1.ln();
        (0..n)
            .map(|i| {
                let t = i as f64 / (n - 1) as f64;
                let energy_mev = (log0 + t * (log1 - log0)).exp();
                crate::io::SpectrumPoint {
                    energy_mev,
                    value: amplitude * energy_mev.powf(-spectral_index),
                }
            })
            .collect()
    }

    /// Multigroup source from a power-law differential fluence integrated over groups.
    ///
    /// Uses the same group integration as [`Self::from_irene_fluence`]; `current[g]`
    /// is the bin integral of φ(E) over group `g`.
    pub fn from_power_law(
        m: &srtc_data::MultigroupMatrices,
        e_min_mev: f64,
        e_max_mev: f64,
        n_tabulation_points: usize,
        spectral_index: f64,
        amplitude: f64,
        particle: ParticleType,
        region_id: Option<usize>,
        fluence_scale: f64,
    ) -> Self {
        let fluence = Self::power_law_fluence(
            e_min_mev,
            e_max_mev,
            n_tabulation_points,
            spectral_index,
            amplitude,
        );
        Self::from_irene_fluence(m, &fluence, particle, region_id, fluence_scale)
    }

    /// Uniform multigroup source: unit strength in every group of the primary block.
    pub fn uniform_groups(
        m: &srtc_data::MultigroupMatrices,
        particle: ParticleType,
        region_id: Option<usize>,
    ) -> Self {
        let mut current = vec![0.0; m.n_total];
        let (_, base, n) = crate::adjoint::MultigroupData::species_block(m, particle)
            .unwrap_or_else(|e| panic!("{e:#}"));
        for g in 0..n {
            current[base + g] = 1.0;
        }
        let group_energies: Vec<f64> = m.group_energies().iter().map(|e_ev| e_ev / 1.0e6).collect();
        Self {
            energy_groups: current.len(),
            current,
            group_energies,
            region_id,
            source_particle: None,
            layout: None,
            photon_volume_source: None,
        }
        .with_species_metadata(m, particle)
    }

    /// Build a multigroup source from an IRENE differential fluence.
    ///
    /// `current[g]` holds the integrated group fluence [#/cm²/day] for the
    /// requested particle species; other coupled blocks are zero.
    pub fn from_irene_fluence(
        m: &srtc_data::MultigroupMatrices,
        fluence: &[crate::io::SpectrumPoint],
        particle: ParticleType,
        region_id: Option<usize>,
        fluence_scale: f64,
    ) -> Self {
        use crate::adjoint::data::MultigroupData as Data;
        let mut current = Data::group_source(m, fluence, particle);
        if fluence_scale != 1.0 {
            for v in &mut current {
                *v *= fluence_scale;
            }
        }
        let group_energies: Vec<f64> = m.group_energies().iter().map(|e_ev| e_ev / 1.0e6).collect();
        Self {
            energy_groups: current.len(),
            current,
            group_energies,
            region_id,
            source_particle: None,
            layout: None,
            photon_volume_source: None,
        }
        .with_species_metadata(m, particle)
    }

    /// Add another species' environment into this source.
    ///
    /// Coupled multigroup source vectors are indexed by the coupled group, and
    /// the species blocks (electron | photon | proton | neutron) are disjoint —
    /// so environments merge by elementwise addition and cannot contaminate one
    /// another. That is what lets one run carry a proton AND an electron
    /// environment rather than needing a run per species and summing outside.
    ///
    /// `source_particle` is cleared: with several species present there is no
    /// single one to filter arrivals against. The block filtering that guard
    /// provided is still there, and stricter — `group_of_for_particle` maps an
    /// arrival into its OWN block via `layout`, so a photon reaching the source
    /// reads the photon block (zero, if no photon environment was loaded) rather
    /// than nearest-matching an electron group with large J.
    pub fn add_species(
        &mut self,
        m: &srtc_data::MultigroupMatrices,
        fluence: &[crate::io::SpectrumPoint],
        particle: ParticleType,
        fluence_scale: f64,
    ) {
        use crate::adjoint::data::MultigroupData as Data;
        let add = Data::group_source(m, fluence, particle);
        if self.current.len() < add.len() {
            self.current.resize(add.len(), 0.0);
        }
        for (slot, v) in self.current.iter_mut().zip(add.iter()) {
            *slot += v * fluence_scale;
        }
        self.energy_groups = self.current.len();
        if self.layout.is_none() {
            self.layout = Some(SourceGroupLayout::from_matrices(m));
        }
        self.source_particle = None;
    }

    /// Map kinetic energy to a group index within the particle's coupled block.
    pub fn group_of_for_particle(&self, e_mev: f64, particle: ParticleType) -> usize {
        if let Some(layout) = self.layout {
            let (lo, hi) = layout.range(particle);
            if lo < hi && hi <= self.group_energies.len() {
                return lo + nearest_group_in_slice(&self.group_energies[lo..hi], e_mev);
            }
            // No block for this species in the library (helium on schema 1):
            // an out-of-range index, so it folds against nothing instead of
            // nearest-matching another species' group.
            if lo == hi {
                return usize::MAX;
            }
        }
        self.group_of(e_mev)
    }

    /// Write multigroup source currents for reuse (IRENE/BON2020 pipeline export).
    pub fn write_hdf5(&self, path: impl AsRef<Path>) -> hdf5::Result<()> {
        let file = hdf5::File::create(path)?;
        file.new_dataset_builder()
            .with_data(&self.current)
            .create("current")?;
        if !self.group_energies.is_empty() {
            file.new_dataset_builder()
                .with_data(&self.group_energies)
                .create("group_energies")?;
        }
        file.new_dataset_builder()
            .with_data(&[self.energy_groups as u64])
            .create("energy_groups")?;
        let region_id = self.region_id.map(|r| r as i64).unwrap_or(-1);
        file.new_dataset_builder()
            .with_data(&[region_id])
            .create("region_id")?;
        Ok(())
    }

    /// Load a multigroup environment source written by [`Self::write_hdf5`].
    pub fn from_hdf5(path: impl AsRef<Path>) -> hdf5::Result<Self> {
        let file = hdf5::File::open(path)?;
        let current = file.dataset("current")?.read_raw::<f64>()?;
        let group_energies = file
            .dataset("group_energies")
            .ok()
            .and_then(|d| d.read_raw::<f64>().ok())
            .unwrap_or_default();
        let energy_groups = file
            .dataset("energy_groups")
            .ok()
            .and_then(|d| d.read_raw::<u64>().ok())
            .and_then(|v| v.first().copied())
            .map(|n| n as usize)
            .unwrap_or(current.len());
        let region_id = file
            .dataset("region_id")
            .ok()
            .and_then(|d| d.read_raw::<i64>().ok())
            .and_then(|v| v.first().copied())
            .filter(|&r| r >= 0)
            .map(|r| r as usize);
        Ok(Self {
            energy_groups,
            current,
            group_energies,
            region_id,
            source_particle: None,
            layout: None,
            photon_volume_source: None,
        })
    }

    /// Apply a scalar scale to all group currents.
    pub fn scale_current(&mut self, scale: f64) {
        if scale != 1.0 {
            for v in &mut self.current {
                *v *= scale;
            }
        }
    }

    /// Total source strength `Σ_g J(g)` used for adjoint birth-weight normalization.
    pub fn total_strength(&self) -> f64 {
        self.current.iter().sum::<f64>().max(0.0)
    }

    fn group_of(&self, e_mev: f64) -> usize {
        if self.group_energies.is_empty() {
            return 0;
        }
        let mut best = 0;
        let mut best_d = f64::INFINITY;
        for (i, &e) in self.group_energies.iter().enumerate() {
            let d = (e - e_mev).abs();
            if d < best_d {
                best_d = d;
                best = i;
            }
        }
        best
    }
}

fn nearest_group_in_slice(group_energies: &[f64], e_mev: f64) -> usize {
    if group_energies.is_empty() {
        return 0;
    }
    let mut best = 0;
    let mut best_d = f64::INFINITY;
    for (i, &e) in group_energies.iter().enumerate() {
        let d = (e - e_mev).abs();
        if d < best_d {
            best_d = d;
            best = i;
        }
    }
    best
}

fn nearest_group_by_midpoint(
    gs: &srtc_data::multigroup::groups::GroupStructure,
    e_ev: f64,
    n: usize,
) -> usize {
    let mut best = 0usize;
    let mut best_d = f64::INFINITY;
    for g in 0..n {
        let mid = gs.midpoint_energy(g);
        let d = (mid - e_ev).abs();
        if d < best_d {
            best_d = d;
            best = g;
        }
    }
    best
}

/// Diagnostic: append every scoring proton's (birth E, arrival E, weight,
/// score, crossed) to the file named by `SRTC_ADJ_FOLD_TRACE`.
fn fold_trace_path() -> Option<&'static str> {
    static P: std::sync::OnceLock<Option<String>> = std::sync::OnceLock::new();
    P.get_or_init(|| std::env::var("SRTC_ADJ_FOLD_TRACE").ok())
        .as_deref()
}

fn proton_continuous_fold() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("SRTC_ADJ_P_CONT_FOLD").as_deref() == Ok("1"))
}

/// `density(E) / density_g` for a source tabulated as group integrals on a
/// log-uniform mesh, where a group's mean density is `current[g] / E_g` up to a
/// constant that cancels here. The density is interpolated log-log between
/// group `g` and the neighbour on `energy`'s side; 1 when there is no usable
/// neighbour (block edge, or a neighbour the spectrum does not reach).
pub(crate) fn within_group_density_ratio(
    source_data: &SourceSpectrum,
    g: usize,
    energy: f64,
) -> f64 {
    let (cur, eg_all) = (&source_data.current, &source_data.group_energies);
    let (Some(&jg), Some(&eg)) = (cur.get(g), eg_all.get(g)) else {
        return 1.0;
    };
    if jg <= 0.0 || eg <= 0.0 || energy <= 0.0 || energy == eg {
        return 1.0;
    }
    // Group energies fall with index inside a block, so the higher-energy
    // neighbour is g-1; a neighbour on the wrong side belongs to another block.
    let n = if energy > eg {
        g.checked_sub(1)
    } else {
        Some(g + 1)
    };
    let Some(n) = n else { return 1.0 };
    let (Some(&jn), Some(&en)) = (cur.get(n), eg_all.get(n)) else {
        return 1.0;
    };
    let same_side = (energy > eg && en > eg) || (energy < eg && en < eg);
    if !same_side || jn <= 0.0 || en <= 0.0 {
        return 1.0;
    }
    let (dg, dn) = (jg / eg, jn / en);
    let t = (energy / eg).ln() / (en / eg).ln();
    (dn / dg).powf(t).clamp(0.01, 100.0)
}

/// Adjoint score at the physical source: contract the arriving adjoint weight
/// `W†` with the environment spectrum, `Score = W† · J_g`.
///
/// The particle's energy (and species) selects the source group; its position
/// must lie in the source region when the source is region-localised, else the
/// score is 0. For the reciprocity/Workflow-B benchmarks the source term is a
/// defined analytic spectrum; forward and adjoint use the same definition,
/// which is what makes the adjoint estimate consistent.
pub fn adjoint_score_at_source(
    particle: &Particle,
    source_data: &SourceSpectrum,
    geometry: &Geometry,
) -> f64 {
    if let Some(region) = source_data.region_id {
        if geometry.which_region(particle.position) != Some(region) {
            return 0.0;
        }
    }
    adjoint_fold(particle, source_data)
}

/// The fold itself, with no position test: `W† · J(E)` for a particle the
/// caller has already established is at the source. Used directly where the
/// particle is ON the geometry's outer boundary as it escapes, a point
/// `which_region` may assign to either side.
pub fn adjoint_fold(particle: &Particle, source_data: &SourceSpectrum) -> f64 {
    // Brems / coupled secondaries must not contract with the wrong species block.
    // Without this, a photon reaching the source can nearest-match an electron
    // group with large J(E) and inflate the adjoint score (depth-independent plateau).
    if let Some(src_particle) = source_data.source_particle {
        if particle.particle_type != src_particle {
            return 0.0;
        }
    }
    let g = source_data.group_of_for_particle(particle.energy, particle.particle_type);
    let mut j = source_data.current.get(g).copied().unwrap_or(0.0);
    // Continuous-energy fold for protons: a continuous-CSD proton arrives at a
    // point energy, but `current[g]` is the group INTEGRAL — contracting it as-is
    // treats the source as flat across a group 1.39x wide in energy. Behind a
    // thick shield the arrival response turns on sharply inside one group (the
    // range edge) while the AP9 spectrum falls by several x across it, so the
    // flat fold over-weights the high-response, low-flux end: deep AP9 dose read
    // 1.13 / 1.54 / 1.81 of Geant4 at 100 / 200 / 300 mm Al while the forward
    // engine, which samples source energies continuously, read 1.16 / 0.92 /
    // 0.96. Rescale by the source DENSITY at the arrival energy relative to the
    // group's mean density. Opt-in (SRTC_ADJ_P_CONT_FOLD=1): it moved deep AP9 by
    // only ~7%; the deep excess is the proton nuclear-removal model (see
    // docs/VALIDATION.md), not the fold.
    if particle.particle_type == ParticleType::Proton && proton_continuous_fold() {
        j *= within_group_density_ratio(source_data, g, particle.energy);
    }
    let mut score = particle.weight * j;
    // Phase-2b experiment (docs/ADJOINT_FIX_STRATEGY.md): GROUP-QUANTIZED energy-
    // measure factor. The fold contracts a group-INTEGRAL at a point arrival; the
    // hybrid lattice/continuous transport needs the birth/arrival group-width
    // ratio (= mid-energy ratio on the ilog mesh), applied ONCE here — unlike the
    // per-step E-ratio, this is exactly 1 for same-group (short proton) climbs.
    if std::env::var("SRTC_ADJ_GROUP_MEASURE")
        .map(|v| v == "1")
        .unwrap_or(false)
    {
        let gb =
            source_data.group_of_for_particle(particle.birth_energy_mev, particle.particle_type);
        let eb = source_data.group_energies.get(gb).copied().unwrap_or(0.0);
        let ea = source_data.group_energies.get(g).copied().unwrap_or(0.0);
        if eb > 0.0 && ea > 0.0 {
            score *= (eb / ea).clamp(1.0e-6, 10.0);
        }
    }
    if score > 0.0 && particle.particle_type == ParticleType::Proton {
        if let Some(path) = fold_trace_path() {
            use std::io::Write;
            static LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
            let _g = LOCK.lock();
            if let Ok(mut f) = std::fs::OpenOptions::new()
                .create(true)
                .append(true)
                .open(path)
            {
                let _ = writeln!(
                    f,
                    "{:.6e},{:.6e},{:.6e},{:.6e},{}",
                    particle.birth_energy_mev,
                    particle.energy,
                    particle.weight,
                    score,
                    u8::from(particle.crossed_species)
                );
            }
        }
    }
    if score > 0.0 {
        if particle.crossed_species {
            atomic_f64_add(&ADJ_FOLD_CROSSED_BITS, score);
            atomic_f64_add(&ADJ_FOLD_CROSSED_SQ_BITS, score * score);
            atomic_f64_max(&ADJ_FOLD_CROSSED_MAX_BITS, score);
            ADJ_FOLD_CROSSED_N.fetch_add(1, AtomicOrdering::Relaxed);
        } else {
            atomic_f64_add(&ADJ_FOLD_DIRECT_BITS, score);
            atomic_f64_add(&ADJ_FOLD_DIRECT_SQ_BITS, score * score);
            atomic_f64_max(&ADJ_FOLD_DIRECT_MAX_BITS, score);
            ADJ_FOLD_DIRECT_N.fetch_add(1, AtomicOrdering::Relaxed);
        }
    }
    score
}

#[cfg(test)]
mod tests {
    /// `track_integral` must be `q × (path length inside the tabulated depth
    /// range)` for a uniform isotropic source, and must read the μ bin of the
    /// FORWARD photon (−dir) when the source is directional.
    #[test]
    fn skin_source_track_integral_matches_closed_forms() {
        let n_groups = 3;
        let mu_bins = 4;
        let uniform = |v: f64| vec![v; mu_bins * n_groups];
        let skin = SkinPhotonSource {
            center: DVec3::ZERO,
            outer_radius_cm: 2.0,
            material_id: 7,
            depth_edges_cm: vec![0.0, 0.1, 0.3, 0.5],
            mu_bins,
            density: vec![uniform(5.0), uniform(5.0), uniform(5.0)],
            n_groups,
        };
        // Radial flight from the centre to beyond the surface: only the outer
        // 0.5 cm is tabulated.
        let got = skin.track_integral(DVec3::ZERO, DVec3::X, 3.0, 1);
        // Closed-form path integral, deterministic: exact to round-off.
        assert!((got - 5.0 * 0.5).abs() < 1e-9, "radial: {got}");
        // A chord wholly deeper than the table scores nothing.
        let deep = skin.track_integral(DVec3::new(-1.0, 0.2, 0.0), DVec3::X, 2.0, 1);
        assert_eq!(deep, 0.0);

        // Directional: only photons heading INWARD (μ in the top bin) are
        // emitted. An adjoint photon flying outward along +x retraces exactly
        // those; one flying inward retraces outward-going photons and sees none.
        let mut inward_only = vec![0.0; mu_bins * n_groups];
        inward_only[(mu_bins - 1) * n_groups + 1] = 8.0;
        let dir_skin = SkinPhotonSource {
            density: vec![inward_only.clone(), inward_only.clone(), inward_only],
            ..skin.clone()
        };
        let out = dir_skin.track_integral(DVec3::new(1.6, 0.0, 0.0), DVec3::X, 0.3, 1);
        assert!((out - 8.0 * 0.3).abs() < 1e-9, "outward adjoint: {out}");
        let inw = dir_skin.track_integral(DVec3::new(1.9, 0.0, 0.0), -DVec3::X, 0.3, 1);
        assert_eq!(
            inw, 0.0,
            "inward adjoint must see no inward-emitted photons"
        );
    }

    use super::*;
    use crate::mc3d::config::WeightConfig;
    use geometry::build_test_geometry;
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    /// Every birth on a surface must land in a region. Sitting exactly on the
    /// surface does not: `f == 0` satisfies neither sense, so the history is
    /// killed before its first step and the run reports zero with no error.
    #[test]
    fn surface_births_are_claimed_by_a_region() {
        let geom = build_test_geometry();
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        // Surface 2 (r = 10) separates the water shell from the outer shell, so
        // a birth is legitimate on either side — only ON it is homeless.
        let src = AdjointSource::AtSurfaceDetector {
            detector_id: 1,
            surface_id: 2,
        };
        let cfg = WeightConfig::default();
        for _ in 0..500 {
            let p = src.sample_particle_inner(
                0,
                &cfg,
                &geom,
                None,
                ParticleType::Photon,
                None,
                &mut rng,
            );
            assert!(
                geom.which_region(p.position).is_some(),
                "birth at {:?} (|r| = {:.12}) is in no region",
                p.position,
                p.position.length(),
            );
            // Nudged onto the side it is travelling into, not the other one.
            let outward = p.position.normalize();
            let radial = p.direction.dot(outward);
            let r = p.position.length();
            assert!(
                (radial < 0.0 && r < 10.0) || (radial > 0.0 && r > 10.0),
                "born at r = {r:.12} heading radial {radial:.3} — nudged the wrong way",
            );
        }
    }

    /// Uniform BY VOLUME, not merely inside. The forward tally averages over the
    /// region, so an adjoint source that favours the middle estimates a
    /// differently-weighted quantity than the direct calculation it has to match.
    #[test]
    fn volume_births_fill_the_region_uniformly() {
        let geom = build_test_geometry();
        let mut rng = ChaCha8Rng::seed_from_u64(11);
        // Region 0 is the r < 5 ball.
        let src = AdjointSource::AtVolumetricDetector {
            detector_id: 1,
            region_id: 0,
        };
        let cfg = WeightConfig::default();
        let n = 4000;
        let mut inside = 0;
        let mut inner_half = 0;
        for _ in 0..n {
            let p = src.sample_particle_inner(
                0,
                &cfg,
                &geom,
                None,
                ParticleType::Photon,
                None,
                &mut rng,
            );
            if geom.which_region(p.position) == Some(0) {
                inside += 1;
            }
            if p.position.length() < 5.0 / 2.0_f64.cbrt() {
                inner_half += 1;
            }
        }
        assert_eq!(inside, n, "some births fell outside the region they name");
        // Half the ball's volume is inside r = R/2^(1/3); uniform sampling puts
        // half the points there. Births pinned at the centre would put all of them.
        let frac = inner_half as f64 / n as f64;
        assert!(
            (frac - 0.5).abs() < 0.03,
            "inner-half occupancy {frac:.3}, expected ≈0.5 — births are not volume-uniform",
        );
    }

    #[test]
    fn adjoint_source_sets_detector_and_mode() {
        let geom = build_test_geometry();
        let mut rng = ChaCha8Rng::seed_from_u64(1);
        let src = AdjointSource::AtPointDetector {
            detector_id: 1,
            position: DVec3::ZERO,
        };
        let cfg = WeightConfig::default();
        // Use the inner routine to avoid constructing physics tables in a unit
        // test (the public `sample_particle` only forwards to it today).
        let p =
            src.sample_particle_inner(0, &cfg, &geom, None, ParticleType::Photon, None, &mut rng);
        assert_eq!(p.adjoint_detector_id, Some(1));
        assert_eq!(p.mode, TransportMode::Adjoint);
        assert!((p.direction.length() - 1.0).abs() < 1e-9);
    }

    #[test]
    fn power_law_fluence_is_monotone_decreasing() {
        let pts = SourceSpectrum::power_law_fluence(1.0, 1000.0, 10, 2.0, 1.0);
        for w in pts.windows(2) {
            assert!(w[1].energy_mev > w[0].energy_mev);
            assert!(w[1].value < w[0].value);
        }
    }

    #[test]
    fn hdf5_roundtrip_preserves_spectrum() {
        let spec = SourceSpectrum {
            energy_groups: 2,
            current: vec![1.0, 3.0],
            group_energies: vec![1.0, 10.0],
            region_id: Some(2),
            source_particle: None,
            layout: None,
            photon_volume_source: None,
        };
        let dir = std::env::temp_dir().join(format!("srtc_source_{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("tempdir");
        let path = dir.join("source_spectrum.h5");
        spec.write_hdf5(&path).expect("write");
        let loaded = SourceSpectrum::from_hdf5(&path).expect("read");
        assert_eq!(loaded.current, spec.current);
        assert_eq!(loaded.group_energies, spec.group_energies);
        assert_eq!(loaded.region_id, spec.region_id);
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn adjoint_photon_does_not_score_electron_source() {
        let geom = build_test_geometry();
        let mut current = vec![0.0; 4];
        current[0] = 100.0;
        let source = SourceSpectrum {
            energy_groups: 4,
            current,
            group_energies: vec![1.0, 2.0, 1.0, 2.0],
            region_id: None,
            source_particle: Some(ParticleType::Electron),
            layout: Some(SourceGroupLayout {
                electron_base: 0,
                n_e: 2,
                photon_base: 2,
                n_g: 2,
                hadron_base: 4,
                n_h: 0,
                neutron_base: 4,
                n_n: 0,
                alpha_base: 4,
                n_alpha: 0,
                he3_base: 4,
                n_he3: 0,
                deuteron_base: 4,
                n_deuteron: 0,
                triton_base: 4,
                n_triton: 0,
            }),
            photon_volume_source: None,
        };
        let photon = Particle::new(
            DVec3::ZERO,
            DVec3::Z,
            1.0,
            ParticleType::Photon,
            TransportMode::Adjoint,
            1.0,
        );
        assert_eq!(adjoint_score_at_source(&photon, &source, &geom), 0.0);
        // The same place and energy as an electron: weight × current.
        let electron = Particle {
            particle_type: ParticleType::Electron,
            weight: 0.25,
            ..photon
        };
        assert_eq!(adjoint_score_at_source(&electron, &source, &geom), 25.0);
    }

    /// A source in the vacuum gap (region 2) scores weight × the current of the
    /// particle's group there, and nothing elsewhere.
    #[test]
    fn source_score_is_weight_times_current_in_the_source_region() {
        let geom = build_test_geometry();
        let source = SourceSpectrum {
            current: vec![3.0, 7.0],
            group_energies: vec![10.0, 1.0],
            region_id: Some(2),
            ..SourceSpectrum::new(2)
        };
        let at = |r: f64, energy: f64| {
            Particle::new(
                DVec3::new(0.0, 0.0, r),
                DVec3::Z,
                energy,
                ParticleType::Photon,
                TransportMode::Adjoint,
                0.5,
            )
        };
        assert_eq!(adjoint_score_at_source(&at(15.0, 1.0), &source, &geom), 3.5);
        assert_eq!(
            adjoint_score_at_source(&at(15.0, 10.0), &source, &geom),
            1.5
        );
        assert_eq!(adjoint_score_at_source(&at(0.0, 1.0), &source, &geom), 0.0);
    }
}

/// `SRTC_ADJ_BIRTH_INGROUP=1` (default OFF): continuous log-uniform birth
/// energy within the adjoint birth group. Kept as a diagnostic — the
/// midpoint-birth "aliasing" hypothesis for the thin-shield proton collapse
/// was REFUTED (the real causes were the soft-step fall-through and the
/// missing CSDA operator split; see `docs/ADJOINT_FIX_STRATEGY.md`), and
/// default-ON shifts the electron birth stream for no measured benefit.
fn adj_birth_ingroup() -> bool {
    static FLAG: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *FLAG.get_or_init(|| {
        std::env::var("SRTC_ADJ_BIRTH_INGROUP")
            .map(|v| v == "1")
            .unwrap_or(false)
    })
}

/// Log-uniform sample within group `g`'s energy bounds, estimated from the
/// neighbouring representative energies (geometric-mean edges). Falls back to
/// the representative energy at block boundaries where the neighbour ratio is
/// not a sane intra-block group width.
fn sample_energy_in_group(
    xs: &dyn crate::mc3d::mgxs::CrossSections,
    g: usize,
    e_mid: f64,
    rng: &mut impl Rng,
) -> f64 {
    let sane = |r: f64| (1.0001..4.0).contains(&r);
    let e_prev = if g > 0 {
        xs.energy_of_group(g - 1)
    } else {
        0.0
    };
    let e_next = if g + 1 < xs.n_groups() {
        xs.energy_of_group(g + 1)
    } else {
        0.0
    };
    // Energies descend with g within a block.
    let r_hi = if e_prev > 0.0 { e_prev / e_mid } else { 0.0 };
    let r_lo = if e_next > 0.0 { e_mid / e_next } else { 0.0 };
    let half_hi = if sane(r_hi) {
        r_hi.sqrt()
    } else if sane(r_lo) {
        r_lo.sqrt()
    } else {
        return e_mid;
    };
    let half_lo = if sane(r_lo) { r_lo.sqrt() } else { half_hi };
    let e_hi = e_mid * half_hi;
    let e_lo = e_mid / half_lo;
    let u: f64 = rng.gen();
    e_lo * (e_hi / e_lo).powf(u)
}
