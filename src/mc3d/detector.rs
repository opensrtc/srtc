//! Detectors: scoring tallies layered on the geometry-crate detector
//! descriptors (Part 2).
//!
//! Three detector kinds — point (next-event / adjoint source), surface
//! (current + angular, exportable as a surface source), and volumetric
//! (track-length flux, dose, LET, spatial) — plus a [`DetectorBank`] holding
//! all of them and routing scoring events.
//!
//! The geometric structure (ray casting, surface-normal binning, track-length
//! estimators, HDF5 I/O) is real. Physics pieces (differential cross sections,
//! macroscopic Σt, stopping power → dose/LET) use [`CrossSections`] and
//! [`PhysicsTables`] (see `PHYSICS_TRANSITION.md` W4).

use std::path::Path;
use std::str::FromStr;

use geometry::{DVec3, Geometry, Surface, SurfaceSampler};
use rand::Rng;

use super::mgxs::CrossSections;
use super::particle::Particle;
use super::ParticleType;
use crate::variance::{HistoryBatchStats, HistoryTouched};

/// Discriminator for a detector's geometric kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DetectorType {
    Point,
    Surface,
    Volumetric,
}

/// Which sides of a surface a [`SurfaceDetector`] scores.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SurfaceSide {
    /// Score only particles crossing inward (`dir·n < 0`).
    Inward,
    /// Score only particles crossing outward (`dir·n > 0`).
    Outward,
    /// Score both sides.
    Both,
}

/// A scoring event delivered to [`Detector::score`].
#[derive(Debug, Clone)]
pub enum DetectorEvent {
    /// A boundary crossing of the detector surface.
    SurfaceCrossing {
        surface_normal: DVec3,
        crossing_dir: DVec3,
    },
    /// Energy deposited along a track segment inside a region.
    VolumeDeposition {
        track_length: f64,
        energy_loss: f64,
        /// Linear energy transfer [MeV·cm²/mg] for the LET tally (already
        /// converted from mass stopping power by the caller).
        let_mev_cm2_mg: f64,
    },
    /// An adjoint pseudo-particle arrived (scored at an adjoint source point).
    AdjointArrival { source_weight: f64 },
}

/// Number of cosine-theta angular bins on a surface detector.
pub const N_ANGLE_BINS: usize = 10;
/// Number of logarithmic LET bins (0.01 .. 1000 MeV·cm²/mg).
pub const N_LET_BINS: usize = 100;
const LET_MIN: f64 = 0.01;
const LET_MAX: f64 = 1000.0;

/// Scoring trait implemented by every runtime detector.
pub trait Detector: Send + Sync {
    fn id(&self) -> usize;
    fn name(&self) -> &str;
    /// Score `event` and return the contribution added to this detector.
    fn score(
        &mut self,
        particle: &Particle,
        geometry: &Geometry,
        xs: &dyn CrossSections,
        event: &DetectorEvent,
    ) -> f64;
    /// True if this detector is an adjoint *scorer* (a surface detector). Point
    /// and volumetric detectors are not (a point detector is an adjoint
    /// *source*, not a scorer).
    fn is_adjoint_scorer(&self) -> bool;
    fn write_hdf5(&self, group: &hdf5::Group) -> hdf5::Result<()>;
    fn reset(&mut self);
}

// ---------------------------------------------------------------------------
// Shared helpers
// ---------------------------------------------------------------------------

/// Map kinetic energy [MeV] to a multigroup index using the active XS tables.
fn energy_group(particle: &Particle, xs: &dyn CrossSections, n_groups: usize) -> usize {
    if n_groups == 0 {
        return 0;
    }
    if let Some(mg) = xs.as_multigroup() {
        mg.group_of_energy_for(particle.energy, particle.particle_type)
            .min(n_groups - 1)
    } else {
        xs.group_of_energy(particle.energy).min(n_groups - 1)
    }
}

/// Index of the LET log-bin for `let_value` [MeV·cm²/mg].
fn let_bin(let_value: f64) -> Option<usize> {
    if !(let_value > 0.0) {
        return None;
    }
    if !(LET_MIN..=LET_MAX).contains(&let_value) {
        return None;
    }
    let log_min = LET_MIN.ln();
    let log_max = LET_MAX.ln();
    let frac = (let_value.ln() - log_min) / (log_max - log_min);
    Some(((frac * N_LET_BINS as f64) as usize).min(N_LET_BINS - 1))
}

/// Sample a uniform-by-area point on `surface`, returning `(point, outward_normal)`.
///
/// Closed surfaces (spheres, RPP/BOX, RCC, MESH) go through
/// [`geometry::SurfaceSampler`]. An unbounded surface has no uniform
/// distribution to sample, so it falls back to the origin / `+z` — the caller
/// is expected to have rejected it already (see [`SurfaceSource::sample`]).
fn sample_surface_point(surface: &Surface, rng: &mut impl Rng) -> (DVec3, DVec3) {
    match SurfaceSampler::new(surface) {
        Some(sampler) => {
            let p = sampler.sample([rng.gen(), rng.gen(), rng.gen()]);
            (p.position, p.normal)
        }
        None => (DVec3::ZERO, DVec3::Z),
    }
}

fn write_f64(group: &hdf5::Group, name: &str, value: f64) -> hdf5::Result<()> {
    group
        .new_dataset_builder()
        .with_data(&[value])
        .create(name)?;
    Ok(())
}

fn write_u64(group: &hdf5::Group, name: &str, value: u64) -> hdf5::Result<()> {
    group
        .new_dataset_builder()
        .with_data(&[value])
        .create(name)?;
    Ok(())
}

fn write_vec(group: &hdf5::Group, name: &str, data: &[f64]) -> hdf5::Result<()> {
    group.new_dataset_builder().with_data(data).create(name)?;
    Ok(())
}

// ---------------------------------------------------------------------------
// PointDetector
// ---------------------------------------------------------------------------

/// A point detector — an adjoint *source* and the home of the MCNP next-event
/// estimator.
#[derive(Debug, Clone)]
pub struct PointDetector {
    pub id: usize,
    pub name: String,
    pub position: DVec3,
    /// Exclusion radius for the 1/r² singularity (default `1e-3` cm).
    pub radius: f64,
    pub fluence: Vec<f64>,
    pub fluence_sq: Vec<f64>,
    pub dose: Vec<f64>,
    pub n_scores: u64,
    pub response_function: Vec<f64>,
    pub energy_groups: usize,
    pub(crate) history_fluence: HistoryBatchStats,
    /// Groups the current history has scored in: `fluence` before it.
    touched: HistoryTouched<f64>,
}

impl PointDetector {
    pub fn new(id: usize, name: impl Into<String>, position: DVec3, energy_groups: usize) -> Self {
        Self {
            id,
            name: name.into(),
            position,
            radius: 1e-3,
            fluence: vec![0.0; energy_groups],
            fluence_sq: vec![0.0; energy_groups],
            dose: vec![0.0; energy_groups],
            n_scores: 0,
            response_function: vec![1.0; energy_groups],
            energy_groups,
            history_fluence: HistoryBatchStats::new(energy_groups),
            touched: HistoryTouched::new(energy_groups),
        }
    }

    pub fn begin_history(&mut self) {
        self.touched.begin();
    }

    pub fn finish_history(&mut self) -> f64 {
        let fluence = &self.fluence;
        let touched = self.touched.sorted().iter();
        self.history_fluence
            .record(touched.map(|&(i, before)| (i as usize, fluence[i as usize] - before)))
    }

    /// MCNP point-detector next-event estimator: the expected contribution of
    /// `particle` to the flux at this detector point.
    ///
    /// `contribution = weight · p(Ω→detector) · exp(-τ) / r² · R(E)` where:
    /// * `p(Ω→detector) = 1/4π` is the isotropic angular PDF (consistent with
    ///   the `l = 0` / transport-corrected-P0 scattering used everywhere here);
    /// * `τ = Σ_t · ℓ` is the real optical depth along the line of sight,
    ///   integrated segment-by-segment by ray-casting through the geometry with
    ///   `Σ_t(group, material)` as the per-region "density";
    /// * `R(E)` is the per-group detector response.
    ///
    /// For an isotropic source/collision in vacuum (`τ = 0`, `R = 1`) this
    /// reduces to the analytic `weight/(4π r²)`.
    pub fn next_event_estimate(
        &self,
        particle: &Particle,
        geometry: &Geometry,
        xs: &dyn CrossSections,
    ) -> f64 {
        let to_det = self.position - particle.position;
        let dist = to_det.length();
        let r = dist.max(self.radius);
        let dir = if dist < super::EPSILON {
            DVec3::Z
        } else {
            to_det / dist
        };

        // Geometric factor: inverse-square.
        let geometric = 1.0 / (r * r);

        // Isotropic angular PDF toward the detector (l=0 scattering).
        let scatter_pdf = 1.0 / (4.0 * std::f64::consts::PI);

        // Real optical depth along the line of sight, clipped at the detector
        // distance: ray-cast and treat Σ_t(group, material) as the per-region
        // "density" so each segment contributes Σ_t·length, summed only up to r.
        let group = energy_group(particle, xs, self.energy_groups);
        let sigma_t = |material_id: usize| xs.sigma_total(group, material_id);
        let path = geometry.trace_ray(particle.position, dir, &sigma_t, 256);
        let mut optical_depth = 0.0;
        let mut travelled = 0.0;
        for seg in &path.segments {
            if travelled >= dist {
                break;
            }
            let remaining = dist - travelled;
            let frac = if seg.geometric_length > super::EPSILON {
                (remaining / seg.geometric_length).min(1.0)
            } else {
                0.0
            };
            optical_depth += seg.areal_density_g_cm2 * frac;
            travelled += seg.geometric_length;
        }
        let attenuation = (-optical_depth).exp();

        let resp_group = energy_group(particle, xs, self.energy_groups);
        let response = self
            .response_function
            .get(resp_group)
            .copied()
            .unwrap_or(1.0);

        particle.weight * scatter_pdf * geometric * attenuation * response
    }
}

impl Detector for PointDetector {
    fn id(&self) -> usize {
        self.id
    }
    fn name(&self) -> &str {
        &self.name
    }

    fn score(
        &mut self,
        particle: &Particle,
        geometry: &Geometry,
        xs: &dyn CrossSections,
        event: &DetectorEvent,
    ) -> f64 {
        let contribution = match event {
            DetectorEvent::AdjointArrival { source_weight } => *source_weight,
            _ => self.next_event_estimate(particle, geometry, xs),
        };
        let group = energy_group(particle, xs, self.energy_groups);
        if let Some(slot) = self.fluence.get_mut(group) {
            self.touched.note(group, *slot);
            *slot += contribution;
            self.fluence_sq[group] += contribution * contribution;
        }
        self.n_scores += 1;
        contribution
    }

    fn is_adjoint_scorer(&self) -> bool {
        // A point detector is an adjoint *source*, not a scorer.
        false
    }

    fn write_hdf5(&self, group: &hdf5::Group) -> hdf5::Result<()> {
        write_u64(group, "id", self.id as u64)?;
        write_f64(group, "radius", self.radius)?;
        write_vec(
            group,
            "position",
            &[self.position.x, self.position.y, self.position.z],
        )?;
        write_vec(group, "fluence", &self.fluence)?;
        write_vec(group, "fluence_sq", &self.fluence_sq)?;
        write_vec(group, "dose", &self.dose)?;
        write_u64(group, "n_scores", self.n_scores)?;
        Ok(())
    }

    fn reset(&mut self) {
        self.fluence.iter_mut().for_each(|v| *v = 0.0);
        self.fluence_sq.iter_mut().for_each(|v| *v = 0.0);
        self.dose.iter_mut().for_each(|v| *v = 0.0);
        self.n_scores = 0;
        self.history_fluence.reset(self.energy_groups);
    }
}

// ---------------------------------------------------------------------------
// SurfaceDetector + SurfaceSource
// ---------------------------------------------------------------------------

/// A surface-crossing detector: tallies current (inward/outward) and angular
/// distribution, and can export itself as a [`SurfaceSource`]. Acts as an
/// adjoint scorer.
#[derive(Debug, Clone)]
pub struct SurfaceDetector {
    pub id: usize,
    pub name: String,
    pub surface_id: usize,
    pub n_sides: SurfaceSide,
    /// `current_tally[side][group]`, side 0 = inward, 1 = outward.
    pub current_tally: [Vec<f64>; 2],
    pub current_sq: [Vec<f64>; 2],
    /// `angular_tally[angle_bin][group]`.
    pub angular_tally: [Vec<f64>; N_ANGLE_BINS],
    pub angular_sq: [Vec<f64>; N_ANGLE_BINS],
    pub n_scores: u64,
    pub surface_area: f64,
    pub response_function: Vec<f64>,
    pub energy_groups: usize,
    /// When set, only score crossings for this particle species.
    pub species_filter: Option<ParticleType>,
    /// Particle type seen (used when exporting a surface source).
    pub particle_type: ParticleType,
    /// Per-history outward+inward combined current for variance estimation.
    pub(crate) history_current: HistoryBatchStats,
    /// Groups the current history has crossed in: `current_tally` before it.
    touched: HistoryTouched<[f64; 2]>,
}

impl SurfaceDetector {
    pub fn new(
        id: usize,
        name: impl Into<String>,
        surface_id: usize,
        energy_groups: usize,
    ) -> Self {
        let g = || vec![0.0; energy_groups];
        Self {
            id,
            name: name.into(),
            surface_id,
            n_sides: SurfaceSide::Both,
            current_tally: [g(), g()],
            current_sq: [g(), g()],
            angular_tally: std::array::from_fn(|_| g()),
            angular_sq: std::array::from_fn(|_| g()),
            n_scores: 0,
            surface_area: 1.0,
            response_function: vec![1.0; energy_groups],
            energy_groups,
            species_filter: None,
            particle_type: ParticleType::Photon,
            history_current: HistoryBatchStats::new(energy_groups),
            touched: HistoryTouched::new(energy_groups),
        }
    }

    pub fn begin_history(&mut self) {
        self.touched.begin();
    }

    /// Finalize history batch stats; returns integrated outward current this history.
    pub fn finish_history(&mut self) -> f64 {
        let now = &self.current_tally;
        let touched = self.touched.sorted().iter();
        // `[side][group]` now, less the same before the history.
        let side = |s: usize, &(i, before): &(u32, [f64; 2])| now[s][i as usize] - before[s];
        self.history_current.record(
            touched
                .clone()
                .map(|t| (t.0 as usize, side(0, t) + side(1, t))),
        );
        touched.map(|t| side(1, t)).sum()
    }

    /// Export the accumulated angular spectrum as a normalised surface source.
    pub fn export_as_surface_source(&self) -> SurfaceSource {
        let mut spectrum: Vec<Vec<f64>> = self.angular_tally.to_vec();
        let total: f64 = spectrum.iter().flat_map(|r| r.iter()).sum();
        if total > 0.0 {
            for row in &mut spectrum {
                for v in row.iter_mut() {
                    *v /= total;
                }
            }
        }
        SurfaceSource {
            surface_id: self.surface_id,
            energy_groups: self.energy_groups,
            angle_bins: N_ANGLE_BINS,
            spectrum,
            total_weight: total,
            particle_type: self.particle_type,
            emit_inward: false,
            stats: None,
        }
    }
}

impl Detector for SurfaceDetector {
    fn id(&self) -> usize {
        self.id
    }
    fn name(&self) -> &str {
        &self.name
    }

    fn score(
        &mut self,
        particle: &Particle,
        _geometry: &Geometry,
        xs: &dyn CrossSections,
        event: &DetectorEvent,
    ) -> f64 {
        let DetectorEvent::SurfaceCrossing {
            surface_normal,
            crossing_dir,
        } = event
        else {
            return 0.0;
        };
        if self
            .species_filter
            .is_some_and(|t| t != particle.particle_type)
        {
            return 0.0;
        }
        let n = crate::mc3d::particle::normalize_or_z(*surface_normal);
        let d = crate::mc3d::particle::normalize_or_z(*crossing_dir);
        let cos = d.dot(n);
        let side = if cos < 0.0 { 0 } else { 1 }; // 0 = inward, 1 = outward

        match (self.n_sides, side) {
            (SurfaceSide::Inward, 1) | (SurfaceSide::Outward, 0) => return 0.0,
            _ => {}
        }

        let group = energy_group(particle, xs, self.energy_groups);
        let angle_bin = ((cos.abs() * N_ANGLE_BINS as f64) as usize).min(N_ANGLE_BINS - 1);

        let contribution = particle.weight;
        if group < self.energy_groups {
            let before = [self.current_tally[0][group], self.current_tally[1][group]];
            self.touched.note(group, before);
            self.current_tally[side][group] += contribution;
            self.current_sq[side][group] += contribution * contribution;
        }
        if let Some(slot) = self.angular_tally[angle_bin].get_mut(group) {
            *slot += contribution;
            self.angular_sq[angle_bin][group] += contribution * contribution;
        }
        self.particle_type = particle.particle_type;
        self.n_scores += 1;
        contribution
    }

    fn is_adjoint_scorer(&self) -> bool {
        true
    }

    fn write_hdf5(&self, group: &hdf5::Group) -> hdf5::Result<()> {
        write_u64(group, "id", self.id as u64)?;
        write_u64(group, "surface_id", self.surface_id as u64)?;
        write_f64(group, "surface_area", self.surface_area)?;
        write_u64(group, "n_scores", self.n_scores)?;
        write_vec(group, "current_inward", &self.current_tally[0])?;
        write_vec(group, "current_outward", &self.current_tally[1])?;
        for (i, row) in self.angular_tally.iter().enumerate() {
            write_vec(group, &format!("angular_{i:02}"), row)?;
        }
        Ok(())
    }

    fn reset(&mut self) {
        for s in 0..2 {
            self.current_tally[s].iter_mut().for_each(|v| *v = 0.0);
            self.current_sq[s].iter_mut().for_each(|v| *v = 0.0);
        }
        for b in 0..N_ANGLE_BINS {
            self.angular_tally[b].iter_mut().for_each(|v| *v = 0.0);
            self.angular_sq[b].iter_mut().for_each(|v| *v = 0.0);
        }
        self.n_scores = 0;
        self.history_current.reset(self.energy_groups);
    }
}
#[derive(Debug, Clone)]
pub struct SampledSourceParticle {
    pub position: DVec3,
    pub direction: DVec3,
    pub energy_group: usize,
    pub angle_bin: usize,
    pub weight: f64,
    pub particle_type: ParticleType,
}

/// A surface source: a normalised angle×energy spectrum exported from a surface
/// detector, persistable to HDF5 and resamplable for a forward pass.
#[derive(Debug, Clone)]
pub struct SurfaceSource {
    pub surface_id: usize,
    pub energy_groups: usize,
    pub angle_bins: usize,
    /// `spectrum[angle][group]`, normalised so the whole array sums to 1.
    pub spectrum: Vec<Vec<f64>>,
    pub total_weight: f64,
    pub particle_type: ParticleType,
    /// Emit along `-normal` (into the body the surface bounds) rather than
    /// `+normal`.
    ///
    /// A surface source restarted as an *exit* spectrum fires outward, which is
    /// the historical behaviour and stays the default. A **coupling** surface —
    /// re-emitting a boundary flux into the part it encloses — has to fire
    /// inward, or every history leaves immediately and the volume tally is zero.
    pub emit_inward: bool,
    /// How well the currents are known. `None`: not recorded (an exit spectrum,
    /// or a file written before 2027-01-01).
    pub stats: Option<SurfaceSourceStats>,
}

/// Statistics of the run that measured a [`SurfaceSource`].
#[derive(Debug, Clone, PartialEq)]
pub struct SurfaceSourceStats {
    /// Variance of each `spectrum[angle][group]` entry's current over its
    /// square, flattened like [`SurfaceSource::cell_index`]. The entries are
    /// independent: every history was born in one of them and scored only there.
    pub rel_var: Vec<f64>,
    /// Histories run, and the (group × angle) cells they were spread over.
    pub histories: u64,
    pub cells: u64,
}

impl SurfaceSource {
    /// Position of an (angle, group) entry in [`SurfaceSourceStats::rel_var`].
    pub fn cell_index(&self, angle: usize, group: usize) -> usize {
        angle * self.energy_groups + group
    }

    /// Leave `groups` out. `spectrum` holds shares of `total_weight` and is
    /// sampled as summing to 1, so the rest is scaled back up to that and
    /// `total_weight` down by the same factor.
    pub fn drop_groups(&mut self, groups: &[usize]) {
        let sum = |s: &[Vec<f64>]| s.iter().flatten().sum::<f64>();
        let before = sum(&self.spectrum);
        for row in &mut self.spectrum {
            for &g in groups {
                if let Some(v) = row.get_mut(g) {
                    *v = 0.0;
                }
            }
        }
        let kept = sum(&self.spectrum);
        if before <= 0.0 || kept <= 0.0 {
            self.total_weight = 0.0;
            return;
        }
        self.total_weight *= kept / before;
        for v in self.spectrum.iter_mut().flatten() {
            *v /= kept;
        }
    }

    /// Relative standard error of `total_weight`, when it was recorded.
    pub fn total_rel_err(&self) -> Option<f64> {
        let stats = self.stats.as_ref()?;
        let entries = self.spectrum.iter().flatten();
        let total: f64 = entries.clone().sum();
        let var: f64 = entries.zip(&stats.rel_var).map(|(p, r)| p * p * r).sum();
        Some(if total > 0.0 { var.sqrt() / total } else { 0.0 })
    }

    /// Sample an `(angle_bin, energy_group)` from the joint spectrum and build a
    /// source particle on `surface`.
    ///
    /// For spherical surfaces this samples a uniform point on the sphere and
    /// re-emits at the recorded polar cosine relative to the **outward** normal
    /// (the natural orientation for a centred source, used by the Workflow-B
    /// surface-source restart). Non-spherical surfaces fall back to a point at
    /// the origin oriented about `+z`.
    pub fn sample(
        &self,
        surface: &Surface,
        _geometry: &Geometry,
        rng: &mut impl Rng,
    ) -> SampledSourceParticle {
        // Sample the joint (angle, group) distribution.
        let xi: f64 = rng.gen();
        let mut cumulative = 0.0;
        let mut chosen = (0usize, 0usize);
        'outer: for (a, row) in self.spectrum.iter().enumerate() {
            for (g, &p) in row.iter().enumerate() {
                cumulative += p;
                if xi <= cumulative {
                    chosen = (a, g);
                    break 'outer;
                }
            }
        }
        let (angle_bin, energy_group) = chosen;

        // Polar cosine relative to the emission normal, azimuth uniform.
        //
        // Sampled WITHIN the bin, not pinned at its midpoint. The bin holds the
        // current carried by a band of directions; emitting all of it along one
        // ray is a coarse discretization that bites hardest exactly where it
        // matters — a small volume deep inside a large surface is reachable only
        // from a narrow cone, so whether the midpoint happens to fall inside that
        // cone decides the answer. `mu = sqrt(lo^2 + u(hi^2 - lo^2))` is the
        // inverse CDF for p(mu) proportional to mu across the bin, i.e. an
        // angular flux taken as flat within the bin and projected onto the
        // surface — the same assumption the bin weights were built under.
        let lo = angle_bin as f64 / self.angle_bins as f64;
        let hi = (angle_bin + 1) as f64 / self.angle_bins as f64;
        let mu = (lo * lo + rng.gen::<f64>() * (hi * hi - lo * lo))
            .sqrt()
            .clamp(1e-9, 1.0);
        let phi = rng.gen::<f64>() * std::f64::consts::TAU;

        let (point, outward) = sample_surface_point(surface, rng);
        let axis = if self.emit_inward { -outward } else { outward };
        let direction = super::mgxs::rotate_direction(axis, mu, phi);

        // Birth strictly off the surface, on the side we are firing into. A
        // point with f == 0 satisfies neither sense, so no region claims it and
        // `track_particle_3d` kills it before its first step — which is what
        // made this whole path score zero.
        let position = geometry::nudge_off_surface(
            geometry::SurfacePoint {
                position: point,
                normal: outward,
            },
            self.emit_inward,
        );

        SampledSourceParticle {
            position,
            direction,
            energy_group,
            angle_bin,
            weight: self.total_weight,
            particle_type: self.particle_type,
        }
    }

    /// Energy group carrying the most weight (summed over angle).
    pub fn peak_energy(&self) -> usize {
        let mut best = (0usize, f64::NEG_INFINITY);
        for g in 0..self.energy_groups {
            let s: f64 = self
                .spectrum
                .iter()
                .map(|row| row.get(g).copied().unwrap_or(0.0))
                .sum();
            if s > best.1 {
                best = (g, s);
            }
        }
        best.0
    }

    /// Persist this surface source to an HDF5 file.
    pub fn write_hdf5(&self, path: impl AsRef<Path>) -> hdf5::Result<()> {
        let file = hdf5::File::create(path)?;
        write_u64(&file, "surface_id", self.surface_id as u64)?;
        write_u64(&file, "energy_groups", self.energy_groups as u64)?;
        write_u64(&file, "angle_bins", self.angle_bins as u64)?;
        write_f64(&file, "total_weight", self.total_weight)?;
        write_u64(&file, "emit_inward", u64::from(self.emit_inward))?;
        // Store the particle type as its string name (round-trips via FromStr).
        let pt = self.particle_type.to_string();
        let pt_unicode = hdf5::types::VarLenUnicode::from_str(&pt)
            .map_err(|e| hdf5::Error::from(e.to_string().as_str()))?;
        file.new_dataset_builder()
            .with_data(&[pt_unicode])
            .create("particle_type")?;
        // Flatten the spectrum row-major [angle][group].
        let flat: Vec<f64> = self
            .spectrum
            .iter()
            .flat_map(|r| r.iter().copied())
            .collect();
        write_vec(&file, "spectrum", &flat)?;
        if let Some(stats) = &self.stats {
            write_vec(&file, "rel_var", &stats.rel_var)?;
            write_u64(&file, "histories", stats.histories)?;
            write_u64(&file, "cells", stats.cells)?;
        }
        Ok(())
    }

    /// Load a surface source from an HDF5 file written by [`Self::write_hdf5`].
    pub fn from_hdf5(path: impl AsRef<Path>) -> hdf5::Result<Self> {
        let file = hdf5::File::open(path)?;
        let surface_id = file.dataset("surface_id")?.read_raw::<u64>()?[0] as usize;
        let energy_groups = file.dataset("energy_groups")?.read_raw::<u64>()?[0] as usize;
        let angle_bins = file.dataset("angle_bins")?.read_raw::<u64>()?[0] as usize;
        let total_weight = file.dataset("total_weight")?.read_raw::<f64>()?[0];
        // Absent in files written before coupling surfaces existed; those were
        // all exit spectra, so the outward default reads them unchanged.
        let emit_inward = file
            .dataset("emit_inward")
            .and_then(|d| d.read_raw::<u64>())
            .map(|v| v.first().copied().unwrap_or(0) != 0)
            .unwrap_or(false);
        let pt_raw = file
            .dataset("particle_type")?
            .read_raw::<hdf5::types::VarLenUnicode>()?;
        let particle_type = pt_raw
            .first()
            .and_then(|s| ParticleType::from_str(s.as_str()).ok())
            .unwrap_or(ParticleType::Photon);
        let flat = file.dataset("spectrum")?.read_raw::<f64>()?;
        let mut spectrum = vec![vec![0.0; energy_groups]; angle_bins];
        for a in 0..angle_bins {
            for g in 0..energy_groups {
                let idx = a * energy_groups + g;
                if idx < flat.len() {
                    spectrum[a][g] = flat[idx];
                }
            }
        }
        // Absent in files written before the error was kept.
        let count = |name: &str| -> Option<u64> {
            let v = file.dataset(name).ok()?.read_raw::<u64>().ok()?;
            v.first().copied()
        };
        let rel_var = file.dataset("rel_var").and_then(|d| d.read_raw::<f64>());
        let stats = match (rel_var.ok(), count("histories"), count("cells")) {
            (Some(rel_var), Some(histories), Some(cells))
                if rel_var.len() == angle_bins * energy_groups =>
            {
                Some(SurfaceSourceStats {
                    rel_var,
                    histories,
                    cells,
                })
            }
            _ => None,
        };
        Ok(Self {
            surface_id,
            energy_groups,
            angle_bins,
            spectrum,
            total_weight,
            particle_type,
            emit_inward,
            stats,
        })
    }
}

// ---------------------------------------------------------------------------
// VolumetricDetector
// ---------------------------------------------------------------------------

/// A volumetric (track-length) detector scoring flux, dose, LET, and a coarse
/// spatial map inside a region.
#[derive(Debug, Clone)]
pub struct VolumetricDetector {
    pub id: usize,
    pub name: String,
    pub region_id: usize,
    pub flux: Vec<f64>,
    pub flux_sq: Vec<f64>,
    pub dose: Vec<f64>,
    pub dose_sq: Vec<f64>,
    pub let_tally: Vec<f64>,
    pub let_sq: Vec<f64>,
    pub nx: usize,
    pub ny: usize,
    pub nz: usize,
    pub spatial_tally: Vec<f64>,
    pub n_scores: u64,
    pub region_volume: f64,
    pub region_mass: f64,
    /// Relative standard error of the Monte-Carlo `region_volume` estimate.
    /// Flux and dose are divided by that volume/mass, so they inherit it; it is
    /// carried here so the reported tally uncertainty can include it rather
    /// than quietly presenting a normalization guess as exact.
    pub region_volume_rel_err: f64,
    pub energy_groups: usize,
    pub let_bins: usize,
    /// Optional region AABB for spatial binning (`[xmin, xmax, ymin, ymax, zmin, zmax]`).
    pub region_bounds: Option<[f64; 6]>,
    pub(crate) history_flux: HistoryBatchStats,
    pub(crate) history_dose: HistoryBatchStats,
    /// Groups the current history has scored in: `[flux, dose]` before it.
    touched: HistoryTouched<[f64; 2]>,
    /// Optional flux tally resolved in the cosine between the flight direction
    /// and the INWARD radial about the origin (`μ = −Ω·r̂`, +1 = heading for the
    /// centre): `radial_mu_flux[bin · energy_groups + group]`, `radial_mu_bins`
    /// equal bins on [−1, 1]. Zero bins (the default) disables it. Used to
    /// build an angle-resolved bremsstrahlung source in a spherical shield
    /// (`spherical_run::brems_skin_adjoint_dose`).
    pub radial_mu_bins: usize,
    pub radial_mu_flux: Vec<f64>,
}

impl VolumetricDetector {
    pub fn new(id: usize, name: impl Into<String>, region_id: usize, energy_groups: usize) -> Self {
        let (nx, ny, nz) = (1usize, 1usize, 1usize);
        Self {
            id,
            name: name.into(),
            region_id,
            flux: vec![0.0; energy_groups],
            flux_sq: vec![0.0; energy_groups],
            dose: vec![0.0; energy_groups],
            dose_sq: vec![0.0; energy_groups],
            let_tally: vec![0.0; N_LET_BINS],
            let_sq: vec![0.0; N_LET_BINS],
            nx,
            ny,
            nz,
            spatial_tally: vec![0.0; nx * ny * nz],
            n_scores: 0,
            region_volume: 1.0,
            region_mass: 1.0,
            region_volume_rel_err: 0.0,
            energy_groups,
            let_bins: N_LET_BINS,
            region_bounds: None,
            history_flux: HistoryBatchStats::new(energy_groups),
            history_dose: HistoryBatchStats::new(energy_groups),
            touched: HistoryTouched::new(energy_groups),
            radial_mu_bins: 0,
            radial_mu_flux: Vec::new(),
        }
    }

    /// Turn on the radial-angle flux tally with `bins` equal μ bins.
    pub fn with_radial_mu_bins(mut self, bins: usize) -> Self {
        self.radial_mu_bins = bins;
        self.radial_mu_flux = vec![0.0; bins * self.energy_groups];
        self
    }

    pub fn begin_history(&mut self) {
        self.touched.begin();
    }

    pub fn finish_history(&mut self) -> f64 {
        let (flux, dose) = (&self.flux, &self.dose);
        let touched = self.touched.sorted().iter();
        self.history_flux.record(
            touched
                .clone()
                .map(|&(i, before)| (i as usize, flux[i as usize] - before[0])),
        );
        self.history_dose
            .record(touched.map(|&(i, before)| (i as usize, dose[i as usize] - before[1])))
    }

    /// Configure a `nx×ny×nz` spatial tally from geometry-derived region bounds.
    pub fn configure_spatial(&mut self, geometry: &Geometry, nx: usize, ny: usize, nz: usize) {
        self.nx = nx.max(1);
        self.ny = ny.max(1);
        self.nz = nz.max(1);
        self.spatial_tally = vec![0.0; self.nx * self.ny * self.nz];
        if let Some(aabb) = geometry.region_aabb(self.region_id) {
            self.region_bounds = Some([
                aabb.min[0],
                aabb.max[0],
                aabb.min[1],
                aabb.max[1],
                aabb.min[2],
                aabb.max[2],
            ]);
        }
    }

    fn spatial_voxel_index(&self, position: DVec3) -> usize {
        if self.spatial_tally.is_empty() {
            return 0;
        }
        let Some(bounds) = self.region_bounds else {
            return 0;
        };
        let aabb = geometry::Aabb {
            min: [bounds[0], bounds[2], bounds[4]],
            max: [bounds[1], bounds[3], bounds[5]],
        };
        if !aabb.contains(position) {
            return 0;
        }
        aabb.voxel_index(self.nx, self.ny, self.nz, position)
    }
}

impl Detector for VolumetricDetector {
    fn id(&self) -> usize {
        self.id
    }
    fn name(&self) -> &str {
        &self.name
    }

    fn score(
        &mut self,
        particle: &Particle,
        _geometry: &Geometry,
        xs: &dyn CrossSections,
        event: &DetectorEvent,
    ) -> f64 {
        let DetectorEvent::VolumeDeposition {
            track_length,
            energy_loss,
            let_mev_cm2_mg,
        } = event
        else {
            return 0.0;
        };
        let group = energy_group(particle, xs, self.energy_groups);

        if group < self.energy_groups {
            self.touched
                .note(group, [self.flux[group], self.dose[group]]);
        }

        // Track-length flux estimator: weight * length / volume.
        let flux_contrib = particle.weight * track_length / self.region_volume.max(super::EPSILON);
        if let Some(slot) = self.flux.get_mut(group) {
            *slot += flux_contrib;
            self.flux_sq[group] += flux_contrib * flux_contrib;
        }
        if self.radial_mu_bins > 0 && group < self.energy_groups {
            let r = particle.position.length();
            if r > 0.0 {
                let mu = (-particle.direction.dot(particle.position) / r).clamp(-1.0, 1.0);
                let bin = (((mu + 1.0) * 0.5 * self.radial_mu_bins as f64) as usize)
                    .min(self.radial_mu_bins - 1);
                self.radial_mu_flux[bin * self.energy_groups + group] += flux_contrib;
            }
        }

        // Dose: energy deposited per unit mass. `energy_loss` is computed by the
        // tracking loop from the real stopping power S(E) of the particle in the
        // region material; here we convert to dose by dividing by region mass.
        let dose_contrib = particle.weight * energy_loss / self.region_mass.max(super::EPSILON);
        if let Some(slot) = self.dose.get_mut(group) {
            *slot += dose_contrib;
            self.dose_sq[group] += dose_contrib * dose_contrib;
        }

        // LET binning: the caller supplies the linear energy transfer already in
        // MeV·cm²/mg (mass stopping power / 1000).
        if *let_mev_cm2_mg > 0.0 {
            if let Some(b) = let_bin(*let_mev_cm2_mg) {
                self.let_tally[b] += particle.weight;
                self.let_sq[b] += particle.weight * particle.weight;
            }
        }

        // Spatial map: deposit into the voxel containing the track point.
        if !self.spatial_tally.is_empty() {
            let idx = self.spatial_voxel_index(particle.position);
            if let Some(slot) = self.spatial_tally.get_mut(idx) {
                *slot += particle.weight * track_length;
            }
        }

        self.n_scores += 1;
        flux_contrib
    }

    fn is_adjoint_scorer(&self) -> bool {
        false
    }

    fn write_hdf5(&self, group: &hdf5::Group) -> hdf5::Result<()> {
        write_u64(group, "id", self.id as u64)?;
        write_u64(group, "region_id", self.region_id as u64)?;
        write_f64(group, "region_volume", self.region_volume)?;
        write_f64(group, "region_mass", self.region_mass)?;
        write_u64(group, "n_scores", self.n_scores)?;
        write_u64(group, "nx", self.nx as u64)?;
        write_u64(group, "ny", self.ny as u64)?;
        write_u64(group, "nz", self.nz as u64)?;
        if let Some(b) = self.region_bounds {
            write_vec(group, "region_bounds", &b)?;
        }
        write_vec(group, "flux", &self.flux)?;
        write_vec(group, "flux_sq", &self.flux_sq)?;
        write_vec(group, "dose", &self.dose)?;
        write_vec(group, "dose_sq", &self.dose_sq)?;
        write_vec(group, "let_tally", &self.let_tally)?;
        write_vec(group, "spatial_tally", &self.spatial_tally)?;
        Ok(())
    }

    fn reset(&mut self) {
        for v in self
            .flux
            .iter_mut()
            .chain(self.flux_sq.iter_mut())
            .chain(self.dose.iter_mut())
            .chain(self.dose_sq.iter_mut())
            .chain(self.let_tally.iter_mut())
            .chain(self.let_sq.iter_mut())
            .chain(self.spatial_tally.iter_mut())
            .chain(self.radial_mu_flux.iter_mut())
        {
            *v = 0.0;
        }
        self.n_scores = 0;
        self.history_flux.reset(self.energy_groups);
        self.history_dose.reset(self.energy_groups);
    }
}

/// Owns all runtime detectors and routes scoring events to the right ones.
#[derive(Debug, Clone, Default)]
pub struct DetectorBank {
    pub point_detectors: Vec<PointDetector>,
    pub surface_detectors: Vec<SurfaceDetector>,
    pub volumetric_detectors: Vec<VolumetricDetector>,
    /// Cartesian mesh tallies. They ride on the bank rather than the runner so
    /// they reach the same tracking-loop hook every flight segment passes
    /// through, instead of needing a second threading of state.
    pub mesh_tallies: Vec<super::mesh_tally::MeshTally>,
    /// Forward electron angular-moment tally for the two-step photon-carried
    /// adjoint dose ([`super::brems_mesh`]); `None` for every ordinary run.
    pub electron_moment_mesh: Option<super::brems_mesh::ElectronMomentMesh>,
}

impl DetectorBank {
    pub fn new() -> Self {
        Self::default()
    }

    /// Clear every detector's tallies **and per-history counters**.
    ///
    /// The per-history counters are the point: results are reported as a mean
    /// over `history_flux.n_histories`, which counts every history routed
    /// through the tracking loop. A run made of two passes — collect, then
    /// restart — therefore divides the second pass's tally by both passes'
    /// history counts unless the bank is cleared between them, quietly scaling
    /// the answer by `n2 / (n1 + n2)`. See `WorkflowRunner::run_surface_coupled`.
    pub fn reset_all(&mut self) {
        for d in &mut self.point_detectors {
            d.reset();
        }
        for d in &mut self.surface_detectors {
            d.reset();
        }
        for d in &mut self.volumetric_detectors {
            d.reset();
        }
    }

    /// Deposit one straight flight segment into every mesh tally.
    ///
    /// Called for EVERY segment, not just those in a region carrying a
    /// volumetric detector — a mesh is independent of the CSG geometry.
    #[allow(clippy::too_many_arguments)]
    pub fn score_mesh_segment(
        &mut self,
        particle: &Particle,
        start: geometry::DVec3,
        direction: geometry::DVec3,
        length: f64,
        energy_loss: f64,
    ) {
        if self.mesh_tallies.is_empty() {
            return;
        }
        for m in &mut self.mesh_tallies {
            m.score_segment(
                particle.particle_type,
                start,
                direction,
                length,
                particle.weight,
                energy_loss,
            );
        }
    }

    /// Deposit `energy` [MeV] at a POINT into every mesh tally (a local
    /// deposit with no flight segment, e.g. a light-ion reaction's slow
    /// remnants). No flux contribution.
    pub fn score_mesh_point(&mut self, particle: &Particle, at: geometry::DVec3, energy: f64) {
        for m in &mut self.mesh_tallies {
            m.score_point(particle.particle_type, at, particle.weight, energy);
        }
    }

    fn history_stats_mut(&mut self) -> impl Iterator<Item = &mut HistoryBatchStats> {
        let points = self.point_detectors.iter_mut();
        let surfaces = self.surface_detectors.iter_mut();
        let volumes = self.volumetric_detectors.iter_mut();
        points
            .map(|d| &mut d.history_fluence)
            .chain(surfaces.map(|d| &mut d.history_current))
            .chain(volumes.flat_map(|d| [&mut d.history_flux, &mut d.history_dose]))
    }

    /// Include the error of a measured source in every detector's error; see
    /// [`HistoryBatchStats::track_source`]. Cleared by [`Self::reset_all`].
    pub fn track_source(&mut self, rel_var: &std::sync::Arc<[f64]>) {
        for h in self.history_stats_mut() {
            h.track_source(rel_var.clone());
        }
    }

    /// Source cell of the history about to run.
    pub fn set_source_cell(&mut self, cell: usize) {
        for h in self.history_stats_mut() {
            h.set_source_cell(cell);
        }
    }

    /// Snapshot tallies at the start of a primary history (for per-history variance).
    pub fn begin_history(&mut self) {
        for d in &mut self.point_detectors {
            d.begin_history();
        }
        for d in &mut self.surface_detectors {
            d.begin_history();
        }
        for d in &mut self.volumetric_detectors {
            d.begin_history();
        }
    }

    /// Commit per-history deltas; returns `(detector_id, integrated score)` for diagnostics.
    pub fn finish_history(&mut self) -> Vec<(usize, f64)> {
        let mut scores = Vec::new();
        for d in &mut self.point_detectors {
            scores.push((d.id, d.finish_history()));
        }
        for d in &mut self.surface_detectors {
            scores.push((d.id, d.finish_history()));
        }
        for d in &mut self.volumetric_detectors {
            scores.push((d.id, d.finish_history()));
        }
        for m in &mut self.mesh_tallies {
            m.finish_history();
        }
        scores
    }

    /// An empty bank with this one's detectors: same geometry, responses and
    /// mesh layout, every tally and per-history counter zero. What a parallel
    /// forward worker scores into before [`Self::merge_tallies`].
    pub fn zeroed_clone(&self) -> Self {
        let mut bank = self.clone();
        bank.reset_all();
        for m in &mut bank.mesh_tallies {
            for v in m
                .flux
                .iter_mut()
                .chain(m.flux_sq.iter_mut())
                .chain(m.dose.iter_mut())
                .chain(m.dose_sq.iter_mut())
            {
                *v = 0.0;
            }
            m.histories = 0;
        }
        if let Some(m) = &mut bank.electron_moment_mesh {
            m.clear();
        }
        bank
    }

    /// Add another bank's tallies into this one — every raw accumulator, not
    /// only the per-history statistics [`Self::merge_history_stats`] carries.
    /// The adjoint reads its answer from those statistics alone; a forward run
    /// also reports the group spectra, angular, LET, spatial and mesh tallies,
    /// so a forward worker has to hand all of them back. `other` must have the
    /// same detectors in the same order (a [`Self::zeroed_clone`] of this bank).
    pub fn merge_tallies(&mut self, other: &Self) {
        fn add(a: &mut [f64], b: &[f64]) {
            debug_assert_eq!(a.len(), b.len());
            for (x, y) in a.iter_mut().zip(b) {
                *x += y;
            }
        }
        for (m, o) in self
            .point_detectors
            .iter_mut()
            .zip(other.point_detectors.iter())
        {
            add(&mut m.fluence, &o.fluence);
            add(&mut m.fluence_sq, &o.fluence_sq);
            add(&mut m.dose, &o.dose);
            m.n_scores += o.n_scores;
            m.history_fluence.merge(&o.history_fluence);
        }
        for (m, o) in self
            .surface_detectors
            .iter_mut()
            .zip(other.surface_detectors.iter())
        {
            for s in 0..2 {
                add(&mut m.current_tally[s], &o.current_tally[s]);
                add(&mut m.current_sq[s], &o.current_sq[s]);
            }
            for b in 0..N_ANGLE_BINS {
                add(&mut m.angular_tally[b], &o.angular_tally[b]);
                add(&mut m.angular_sq[b], &o.angular_sq[b]);
            }
            m.n_scores += o.n_scores;
            m.history_current.merge(&o.history_current);
        }
        for (m, o) in self
            .volumetric_detectors
            .iter_mut()
            .zip(other.volumetric_detectors.iter())
        {
            add(&mut m.flux, &o.flux);
            add(&mut m.flux_sq, &o.flux_sq);
            add(&mut m.dose, &o.dose);
            add(&mut m.dose_sq, &o.dose_sq);
            add(&mut m.let_tally, &o.let_tally);
            add(&mut m.let_sq, &o.let_sq);
            add(&mut m.spatial_tally, &o.spatial_tally);
            add(&mut m.radial_mu_flux, &o.radial_mu_flux);
            m.n_scores += o.n_scores;
            m.history_flux.merge(&o.history_flux);
            m.history_dose.merge(&o.history_dose);
        }
        for (m, o) in self.mesh_tallies.iter_mut().zip(other.mesh_tallies.iter()) {
            add(&mut m.flux, &o.flux);
            add(&mut m.flux_sq, &o.flux_sq);
            add(&mut m.dose, &o.dose);
            add(&mut m.dose_sq, &o.dose_sq);
        }
        if let (Some(m), Some(o)) = (&mut self.electron_moment_mesh, &other.electron_moment_mesh) {
            m.merge(o);
        }
    }

    /// Merge history-batch stats when combining parallel worker banks.
    pub fn merge_history_stats(&mut self, other: &Self) {
        for (m, o) in self
            .point_detectors
            .iter_mut()
            .zip(other.point_detectors.iter())
        {
            m.history_fluence.merge(&o.history_fluence);
        }
        for (m, o) in self
            .surface_detectors
            .iter_mut()
            .zip(other.surface_detectors.iter())
        {
            m.history_current.merge(&o.history_current);
        }
        for (m, o) in self
            .volumetric_detectors
            .iter_mut()
            .zip(other.volumetric_detectors.iter())
        {
            m.history_flux.merge(&o.history_flux);
            m.history_dose.merge(&o.history_dose);
        }
    }

    /// Score a boundary crossing: route to surface detectors on `surface_id`.
    pub fn score_boundary(
        &mut self,
        particle: &Particle,
        geometry: &Geometry,
        xs: &dyn CrossSections,
        surface_id: usize,
        surface_normal: DVec3,
        crossing_dir: DVec3,
    ) -> f64 {
        let event = DetectorEvent::SurfaceCrossing {
            surface_normal,
            crossing_dir,
        };
        let mut total = 0.0;
        for d in &mut self.surface_detectors {
            if d.surface_id == surface_id {
                total += d.score(particle, geometry, xs, &event);
            }
        }
        total
    }

    /// Score a track-length deposition in `region_id`.
    pub fn score_volume(
        &mut self,
        particle: &Particle,
        geometry: &Geometry,
        xs: &dyn CrossSections,
        region_id: usize,
        track_length: f64,
        energy_loss: f64,
        let_mev_cm2_mg: f64,
    ) -> f64 {
        let event = DetectorEvent::VolumeDeposition {
            track_length,
            energy_loss,
            let_mev_cm2_mg,
        };
        let mut total = 0.0;
        for d in &mut self.volumetric_detectors {
            if d.region_id == region_id {
                total += d.score(particle, geometry, xs, &event);
            }
        }
        total
    }

    /// Add a next-event estimate to every point detector.
    pub fn score_next_event(
        &mut self,
        particle: &Particle,
        geometry: &Geometry,
        xs: &dyn CrossSections,
    ) -> f64 {
        let mut total = 0.0;
        for d in &mut self.point_detectors {
            let contrib = d.next_event_estimate(particle, geometry, xs);
            let group = energy_group(particle, xs, d.energy_groups);
            if let Some(slot) = d.fluence.get_mut(group) {
                d.touched.note(group, *slot);
                *slot += contrib;
                d.fluence_sq[group] += contrib * contrib;
            }
            d.n_scores += 1;
            total += contrib;
        }
        total
    }

    /// Export every surface detector as a surface source.
    pub fn collect_surface_sources(&self) -> Vec<SurfaceSource> {
        self.surface_detectors
            .iter()
            .map(|d| d.export_as_surface_source())
            .collect()
    }

    /// Write every detector into its own HDF5 group within one file.
    pub fn write_all_hdf5(&self, path: impl AsRef<Path>) -> hdf5::Result<()> {
        let file = hdf5::File::create(path)?;
        for d in &self.point_detectors {
            let g = file.create_group(&format!("point_{}", d.id))?;
            d.write_hdf5(&g)?;
        }
        for d in &self.surface_detectors {
            let g = file.create_group(&format!("surface_{}", d.id))?;
            d.write_hdf5(&g)?;
        }
        for d in &self.volumetric_detectors {
            let g = file.create_group(&format!("volume_{}", d.id))?;
            d.write_hdf5(&g)?;
        }
        Ok(())
    }

    /// Print a one-line summary per detector.
    pub fn print_summary(&self) {
        println!("=== Detector bank ===");
        for d in &self.point_detectors {
            println!(
                "point  {:>3} {:<16} fluence_sum={:.4e} (N={})",
                d.id,
                d.name,
                d.fluence.iter().sum::<f64>(),
                d.n_scores
            );
        }
        for d in &self.surface_detectors {
            let total: f64 = d.current_tally.iter().flat_map(|r| r.iter()).sum();
            println!(
                "surf   {:>3} {:<16} current_sum={:.4e} (N={})",
                d.id, d.name, total, d.n_scores
            );
        }
        for d in &self.volumetric_detectors {
            println!(
                "vol    {:>3} {:<16} flux_sum={:.4e} (N={})",
                d.id,
                d.name,
                d.flux.iter().sum::<f64>(),
                d.n_scores
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mc3d::mgxs::{CollisionKind, CollisionSample};

    fn lambertian_source(surface_id: usize, emit_inward: bool) -> SurfaceSource {
        let mut spectrum = vec![vec![0.0; 1]; N_ANGLE_BINS];
        for (a, row) in spectrum.iter_mut().enumerate() {
            let lo = a as f64 / N_ANGLE_BINS as f64;
            let hi = (a + 1) as f64 / N_ANGLE_BINS as f64;
            row[0] = hi * hi - lo * lo;
        }
        let total: f64 = spectrum.iter().flatten().sum();
        for row in &mut spectrum {
            for v in row.iter_mut() {
                *v /= total;
            }
        }
        SurfaceSource {
            surface_id,
            energy_groups: 1,
            angle_bins: N_ANGLE_BINS,
            spectrum,
            total_weight: 1.0,
            particle_type: ParticleType::Photon,
            emit_inward,
            stats: None,
        }
    }

    /// Leaving one of two groups out of a current of 80 (30 and 50) leaves 30,
    /// all of it born in the group that is left.
    #[test]
    fn dropping_groups_keeps_the_absolute_current_of_the_rest() {
        use rand::SeedableRng;
        let mut src = SurfaceSource {
            energy_groups: 2,
            spectrum: vec![vec![0.0, 0.0], vec![0.375, 0.625]],
            total_weight: 80.0,
            ..lambertian_source(1, true)
        };
        src.drop_groups(&[1]);
        assert!((src.total_weight - 30.0).abs() < 1e-12);
        let geom = geometry::Geometry::new(vec![Surface::Pz(f64::INFINITY)], vec![], vec![]);
        let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(3);
        for _ in 0..200 {
            let p = src.sample(&Surface::So(5.0), &geom, &mut rng);
            assert_eq!((p.angle_bin, p.energy_group), (1, 0));
        }
        src.drop_groups(&[0]);
        assert_eq!(src.total_weight, 0.0);
    }

    /// A coupling source has to fire INTO the body its surface bounds. Firing
    /// outward means every history leaves immediately and the volume tally is
    /// zero — with no error anywhere to say why.
    #[test]
    fn emit_inward_fires_into_the_body() {
        use rand::SeedableRng;
        let surface = Surface::So(5.0);
        let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(3);
        let geom = geometry::Geometry::new(vec![Surface::Pz(f64::INFINITY)], vec![], vec![]);
        for (emit_inward, want_sign) in [(true, -1.0), (false, 1.0)] {
            let src = lambertian_source(1, emit_inward);
            for _ in 0..200 {
                let p = src.sample(&surface, &geom, &mut rng);
                let outward = p.position.normalize();
                let radial = p.direction.dot(outward);
                assert!(
                    radial * want_sign > 0.0,
                    "emit_inward={emit_inward}: direction has radial component {radial:.4}"
                );
            }
        }
    }

    /// Births must land strictly off the surface, on the side they travel into.
    /// A point at `f == 0` satisfies neither region sense and is killed before
    /// its first step.
    #[test]
    fn surface_source_births_land_clear_of_the_surface() {
        use rand::SeedableRng;
        let surface = Surface::So(5.0);
        let src = lambertian_source(1, true);
        let geom = geometry::Geometry::new(vec![Surface::Pz(f64::INFINITY)], vec![], vec![]);
        let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(4);
        for _ in 0..300 {
            let p = src.sample(&surface, &geom, &mut rng);
            assert!(
                surface.evaluate(p.position) < 0.0,
                "inward birth at |r| = {:.12} is not inside the surface",
                p.position.length()
            );
        }
    }

    /// The emission cosine is sampled WITHIN its bin, not pinned at the
    /// midpoint. Midpoints put every ray of a bin at one angle, which decides
    /// the answer when the target is reachable only from a narrow cone — the
    /// analytic vacuum gate read 10% low on midpoints alone.
    #[test]
    fn emission_cosine_spans_its_bin() {
        use rand::SeedableRng;
        let surface = Surface::So(5.0);
        // Only the top bin carries weight, so every sample must come from it.
        let mut src = lambertian_source(1, true);
        for (a, row) in src.spectrum.iter_mut().enumerate() {
            row[0] = if a == N_ANGLE_BINS - 1 { 1.0 } else { 0.0 };
        }
        let geom = geometry::Geometry::new(vec![Surface::Pz(f64::INFINITY)], vec![], vec![]);
        let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(5);
        let (lo, hi) = ((N_ANGLE_BINS - 1) as f64 / N_ANGLE_BINS as f64, 1.0);
        let (mut min_mu, mut max_mu) = (f64::INFINITY, f64::NEG_INFINITY);
        for _ in 0..2_000 {
            let p = src.sample(&surface, &geom, &mut rng);
            let inward = -p.position.normalize();
            let mu = p.direction.dot(inward);
            assert!(
                mu >= lo - 1e-9 && mu <= hi + 1e-9,
                "cosine {mu:.6} escaped its bin [{lo}, {hi}]"
            );
            min_mu = min_mu.min(mu);
            max_mu = max_mu.max(mu);
        }
        let mid = 0.5 * (lo + hi);
        assert!(
            max_mu - min_mu > 0.5 * (hi - lo),
            "cosines span only [{min_mu:.4}, {max_mu:.4}] of bin [{lo}, {hi}] — \
             emission looks pinned near the midpoint {mid}"
        );
    }

    /// `emit_inward` has to survive the HDF5 round-trip, and read as OUTWARD
    /// when absent — files written before coupling surfaces existed were all
    /// exit spectra.
    #[test]
    fn emit_inward_round_trips_and_defaults_outward() {
        let dir = tempfile::tempdir().expect("tempdir");
        for emit_inward in [true, false] {
            let path = dir.path().join(format!("s_{emit_inward}.h5"));
            let src = lambertian_source(2, emit_inward);
            src.write_hdf5(&path).expect("write");
            let back = SurfaceSource::from_hdf5(&path).expect("read");
            assert_eq!(back.emit_inward, emit_inward);
            assert_eq!(back.surface_id, 2);

            let file = hdf5::File::open_rw(&path).expect("reopen");
            file.unlink("emit_inward").expect("remove emit_inward");
            drop(file);
            let old = SurfaceSource::from_hdf5(&path).expect("read an old file");
            assert!(!old.emit_inward, "a file without emit_inward is outward");
        }
    }

    #[test]
    fn let_binning_spans_range() {
        assert_eq!(let_bin(0.005), None);
        assert_eq!(let_bin(2000.0), None);
        // 100 log bins over the five decades 0.01–1000, twenty a decade.
        assert_eq!(let_bin(0.01), Some(0));
        assert_eq!(let_bin(0.02), Some(6)); // 20·log10(2) = 6.02
        assert_eq!(let_bin(500.0), Some(93)); // 20·log10(5e4) = 93.98
        assert_eq!(let_bin(1000.0), Some(99));
    }

    #[test]
    fn energy_group_uses_xs_mapping() {
        struct MockXs {
            groups: usize,
        }
        impl CrossSections for MockXs {
            fn n_groups(&self) -> usize {
                self.groups
            }
            fn sigma_total(&self, _: usize, _: usize) -> f64 {
                1.0
            }
            fn sigma_scatter(&self, _: usize, _: usize, _: super::super::TransportMode) -> f64 {
                1.0
            }
            fn sample_collision(
                &self,
                group: usize,
                _: usize,
                _: super::super::TransportMode,
                _: &mut dyn rand::RngCore,
            ) -> CollisionSample {
                CollisionSample {
                    kind: CollisionKind::SameBlockScatter,
                    out_group: group,
                    mu: 0.0,
                }
            }
            fn group_of_energy(&self, e_mev: f64) -> usize {
                if e_mev < 2.0 {
                    0
                } else if e_mev < 5.0 {
                    1
                } else {
                    2
                }
            }
            fn energy_of_group(&self, group: usize) -> f64 {
                group as f64
            }
        }
        let xs = MockXs { groups: 5 };
        let mk = |e: f64| {
            super::super::particle::Particle::new(
                glam::DVec3::ZERO,
                glam::DVec3::Z,
                e,
                super::super::ParticleType::Photon,
                super::super::TransportMode::Forward,
                1.0,
            )
        };
        assert_eq!(energy_group(&mk(1.0), &xs, 5), 0);
        assert_eq!(energy_group(&mk(3.0), &xs, 5), 1);
        assert_eq!(energy_group(&mk(9.0), &xs, 3), 2);
    }

    #[test]
    fn volumetric_spatial_bins_use_bounds() {
        use geometry::{Geometry, Region, RegionNode, Sense, Surface};
        let surfaces = vec![Surface::Rpp {
            xmin: 0.0,
            xmax: 10.0,
            ymin: 0.0,
            ymax: 10.0,
            zmin: 0.0,
            zmax: 10.0,
        }];
        let regions = vec![Region {
            id: 0,
            name: "box".into(),
            material_id: 1,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: RegionNode::Halfspace {
                surface_id: 0,
                sense: Sense::Negative,
            },
        }];
        let geometry = Geometry::new(surfaces, regions, Vec::new());
        let mut det = VolumetricDetector::new(1, "box", 0, 3);
        det.configure_spatial(&geometry, 2, 3, 4);
        det.region_volume = 1000.0;
        det.region_mass = 1.0;
        let p = Particle::new(
            DVec3::new(8.0, 2.0, 6.0),
            DVec3::Z,
            1.0,
            ParticleType::Proton,
            super::super::TransportMode::Forward,
            1.0,
        );
        let event = DetectorEvent::VolumeDeposition {
            track_length: 1.0,
            energy_loss: 0.1,
            let_mev_cm2_mg: 0.0,
        };
        struct MockXs {
            groups: usize,
        }
        impl CrossSections for MockXs {
            fn n_groups(&self) -> usize {
                self.groups
            }
            fn sigma_total(&self, _: usize, _: usize) -> f64 {
                1.0
            }
            fn sigma_scatter(&self, _: usize, _: usize, _: super::super::TransportMode) -> f64 {
                1.0
            }
            fn sample_collision(
                &self,
                group: usize,
                _: usize,
                _: super::super::TransportMode,
                _: &mut dyn rand::RngCore,
            ) -> CollisionSample {
                CollisionSample {
                    kind: CollisionKind::SameBlockScatter,
                    out_group: group,
                    mu: 0.0,
                }
            }
            fn group_of_energy(&self, _: f64) -> usize {
                0
            }
            fn energy_of_group(&self, group: usize) -> f64 {
                group as f64
            }
        }
        let xs = MockXs { groups: 3 };
        det.score(&p, &geometry, &xs, &event);
        // Bin (1, 0, 2) of 2 × 3 × 4, x fastest: 1 + 2·(0 + 3·2) = 13, holding
        // weight × track length.
        let mut want = vec![0.0; 24];
        want[13] = 1.0;
        assert_eq!(det.spatial_tally, want);
    }

    #[test]
    fn surface_source_export_normalises() {
        let mut d = SurfaceDetector::new(2, "FC2", 2, 3);
        // Deposit some weight in a couple of angle bins.
        d.angular_tally[0][0] = 1.0;
        d.angular_tally[5][2] = 3.0;
        let src = d.export_as_surface_source();
        let sum: f64 = src.spectrum.iter().flat_map(|r| r.iter()).sum();
        assert!((sum - 1.0).abs() < 1e-12);
        assert!((src.total_weight - 4.0).abs() < 1e-12);
    }
}
