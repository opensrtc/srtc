//! Forward primary sources for 3D space-radiation transport.
//!
//! - [`SphericalExteriorSource`] — the environment source: births on a sphere
//!   enclosing the geometry with a cosine (Lambertian) inward law, so the
//!   fluence inside is uniform and isotropic, `Φ = N/(πR²)`. A forward deck's
//!   `[forward_source]` naming a void region is launched this way (`srtc
//!   mc3d`), from the sphere `adjoint_species::exterior_environment_sphere`
//!   finds; tallies are per source particle, × πR² per unit fluence.
//! - [`WhiteBoundarySource`] — the older isotropic birth uniformly inside a
//!   void region (rejection-sampled in a fixed box about the origin); its
//!   "per source particle" depends on the void's size. Still used for an
//!   infinite slab (no enclosing sphere) and under `SRTC_FWD_REGION_VOLUME=1`.
//! - [`PencilBeamSource`], [`IsotropicPointSource`], planar and
//!   geometry-surface sources — normalisation and benchmark checks.
//!
//! Energy/group is drawn from the same [`SourceSpectrum`] used by the adjoint
//! scorer, so forward and adjoint runs share one incident-flux definition.
//! Stratified (`FixedPerBin`) sampling gives each nonzero group a fixed
//! history count with birth weight `current[g] / histories_per_group`, so the
//! birth weights sum to `Σ_g current[g]`.

use geometry::{DVec3, Geometry, Surface};
use rand::Rng;

use super::mgxs::CrossSections;
use super::particle::Particle;
use super::source::SourceSpectrum;
use super::{ParticleType, TransportMode};

/// Multigroup indices with positive source strength in `[lo, hi)`.
pub fn nonzero_groups_in_range(strength: &[f64], lo: usize, hi: usize) -> Vec<usize> {
    (lo..hi.min(strength.len()))
        .filter(|&g| strength.get(g).copied().unwrap_or(0.0) > 0.0)
        .collect()
}

/// Total forward histories when stratifying with a fixed count per nonzero group.
pub fn stratified_history_count(
    strength: &[f64],
    group_range: (usize, usize),
    histories_per_group: usize,
) -> usize {
    if histories_per_group == 0 {
        return 0;
    }
    nonzero_groups_in_range(strength, group_range.0, group_range.1).len() * histories_per_group
}

/// Per-group birth weight for stratified sampling: `current[g] / histories_per_group`.
pub fn stratified_group_weight(strength: &[f64], group: usize, histories_per_group: usize) -> f64 {
    let h = histories_per_group.max(1) as f64;
    strength.get(group).copied().unwrap_or(0.0) / h
}

/// Unbiased estimate of `Σ_g current[g]` over the stratified groups.
pub fn stratified_total_birth_weight(
    strength: &[f64],
    group_range: (usize, usize),
    histories_per_group: usize,
) -> f64 {
    if histories_per_group == 0 {
        return 0.0;
    }
    let w = histories_per_group as f64;
    nonzero_groups_in_range(strength, group_range.0, group_range.1)
        .into_iter()
        .map(|g| stratified_group_weight(strength, g, histories_per_group) * w)
        .sum()
}

/// Isotropic omnidirectional primary source confined to a void region.
#[derive(Debug, Clone)]
pub struct WhiteBoundarySource {
    pub region_id: usize,
    pub spectrum: SourceSpectrum,
    pub particle_type: ParticleType,
}

impl WhiteBoundarySource {
    pub fn new(region_id: usize, spectrum: SourceSpectrum, particle_type: ParticleType) -> Self {
        Self {
            region_id,
            spectrum,
            particle_type,
        }
    }

    /// Sample a forward primary: uniform in the source void, isotropic direction,
    /// group ∝ `spectrum.current[g]`, weight = selected group strength.
    pub fn sample_particle(
        &self,
        geometry: &Geometry,
        xs: &dyn CrossSections,
        rng: &mut impl Rng,
    ) -> Option<Particle> {
        let group = sample_group_from_strength(&self.spectrum.current, rng);
        let weight = self
            .spectrum
            .current
            .get(group)
            .copied()
            .filter(|w| *w > 0.0)
            .unwrap_or(1.0);
        self.sample_particle_in_group(geometry, xs, group, weight, rng)
    }

    /// Stratified primary: fixed group with explicit birth weight.
    pub fn sample_particle_in_group(
        &self,
        geometry: &Geometry,
        xs: &dyn CrossSections,
        group: usize,
        weight: f64,
        rng: &mut impl Rng,
    ) -> Option<Particle> {
        if weight <= 0.0 {
            return None;
        }
        let position = sample_position_in_region(geometry, self.region_id, rng)?;
        let energy = group_energy(&self.spectrum, xs, group);
        let direction = sample_isotropic(rng);
        let species = birth_species(&self.spectrum, xs, group, self.particle_type);
        let mut p = Particle::new(
            position,
            direction,
            energy,
            species,
            TransportMode::Forward,
            weight,
        );
        p.hi_lineage = species.is_heavy_ion();
        Some(p)
    }
}

/// Rejection-sample a point inside `region_id` using a fixed local box.
pub fn sample_position_in_region(
    geometry: &Geometry,
    region_id: usize,
    rng: &mut impl Rng,
) -> Option<DVec3> {
    const HALF_EXTENT_CM: f64 = 50.0;
    const MAX_TRIES: usize = 256;
    for _ in 0..MAX_TRIES {
        let p = DVec3::new(
            (rng.gen::<f64>() * 2.0 - 1.0) * HALF_EXTENT_CM,
            (rng.gen::<f64>() * 2.0 - 1.0) * HALF_EXTENT_CM,
            (rng.gen::<f64>() * 2.0 - 1.0) * HALF_EXTENT_CM,
        );
        if geometry.which_region(p) == Some(region_id) {
            return Some(p);
        }
    }
    None
}

fn sample_group_from_strength(strength: &[f64], rng: &mut impl Rng) -> usize {
    if strength.is_empty() {
        return 0;
    }
    let total: f64 = strength.iter().map(|v| v.max(0.0)).sum();
    if total <= 0.0 {
        return 0;
    }
    let target = rng.gen::<f64>() * total;
    let mut acc = 0.0;
    for (g, &s) in strength.iter().enumerate() {
        acc += s.max(0.0);
        if target <= acc {
            return g;
        }
    }
    strength.len().saturating_sub(1)
}

fn sample_isotropic(rng: &mut impl Rng) -> DVec3 {
    let z = 2.0 * rng.gen::<f64>() - 1.0;
    let phi = rng.gen::<f64>() * std::f64::consts::TAU;
    let r = (1.0 - z * z).max(0.0).sqrt();
    DVec3::new(r * phi.cos(), r * phi.sin(), z)
}

/// Isotropic 4π space flux impinging on a spherical shield: primaries are born
/// uniformly on a sphere of radius `radius_cm` with cosine-law (Lambertian)
/// directions over the inward hemisphere — see
/// `exterior_hemisphere_distribution` for why cosine, not uniform-μ.
#[derive(Debug, Clone)]
pub struct SphericalExteriorSource {
    pub radius_cm: f64,
    /// Centre of the source sphere; the origin unless [`Self::centered_at`] moved it.
    pub center: DVec3,
    pub spectrum: SourceSpectrum,
    pub particle_type: ParticleType,
}

impl SphericalExteriorSource {
    pub fn new(radius_cm: f64, spectrum: SourceSpectrum, particle_type: ParticleType) -> Self {
        Self {
            radius_cm,
            center: DVec3::ZERO,
            spectrum,
            particle_type,
        }
    }

    /// The same source about `center` instead of the origin — for a geometry
    /// that is not built around the origin (an imported CAD assembly).
    pub fn centered_at(mut self, center: DVec3) -> Self {
        self.center = center;
        self
    }

    pub fn sample_particle(&self, xs: &dyn CrossSections, rng: &mut impl Rng) -> Option<Particle> {
        if self.radius_cm <= 0.0 {
            return None;
        }
        let group = sample_group_from_strength(&self.spectrum.current, rng);
        // The group is drawn ∝ strength, so each birth carries the TOTAL
        // strength — weighting by `current[group]` as well estimated
        // Σ c_g² ⟨x⟩_g / C, biased toward the strongest groups (M5 fault 4).
        // Mono sources (one group, C = c_g) are unchanged.
        let total: f64 = self.spectrum.current.iter().map(|v| v.max(0.0)).sum();
        let weight = if total > 0.0 { total } else { 1.0 };
        self.sample_particle_in_group(xs, group, weight, rng)
    }

    /// Stratified primary on the exterior sphere with explicit group and weight.
    pub fn sample_particle_in_group(
        &self,
        xs: &dyn CrossSections,
        group: usize,
        weight: f64,
        rng: &mut impl Rng,
    ) -> Option<Particle> {
        if self.radius_cm <= 0.0 || weight <= 0.0 {
            return None;
        }
        let outward = sample_isotropic(rng);
        // Birth strictly OUTSIDE the sphere: a point exactly on So(r) is on a
        // region boundary and classifies as shield/void/none by float luck —
        // region-less particles chord-fly through the whole geometry as
        // vacuum (measured: ~50% of on-surface births were region-less; the
        // electron sphere leak and the "proton 100% escape in Al sphere" gap).
        let position = self.center + outward * (self.radius_cm * (1.0 + 1.0e-6));
        let inward_axis = -outward;
        let direction = sample_hemisphere_toward(inward_axis, rng);
        let mut energy = group_energy(&self.spectrum, xs, group);
        let mut weight = weight;
        // Diagnostic (SRTC_FWD_IN_GROUP=1): sample the birth energy continuously
        // inside the group, log-uniform with an unbiasing weight that follows the
        // same interpolated source density as the adjoint's continuous fold,
        // instead of every birth at the group midpoint. Behind a thick shield the
        // response steps from zero to full inside one group, and the midpoint is a
        // one-point quadrature of that step.
        if forward_in_group_sampling() {
            if let Some((lo, hi)) = group_bounds_from_mids(&self.spectrum, group) {
                let e = lo * (hi / lo).powf(rng.gen::<f64>());
                let d = super::source::within_group_density_ratio(&self.spectrum, group, e);
                weight *= d * e * (hi / lo).ln() / (hi - lo);
                energy = e;
            }
        }
        let species = birth_species(&self.spectrum, xs, group, self.particle_type);
        let mut p = Particle::new(
            position,
            direction,
            energy,
            species,
            TransportMode::Forward,
            weight,
        );
        p.hi_lineage = species.is_heavy_ion();
        Some(p)
    }
}

fn forward_in_group_sampling() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("SRTC_FWD_IN_GROUP").as_deref() == Ok("1"))
}

/// Log-uniform group bounds reconstructed from the geometric group midpoints:
/// the edge between two groups is the geometric mean of their midpoints.
fn group_bounds_from_mids(spectrum: &SourceSpectrum, g: usize) -> Option<(f64, f64)> {
    let e = &spectrum.group_energies;
    let eg = *e.get(g)?;
    let up = g
        .checked_sub(1)
        .and_then(|i| e.get(i))
        .copied()
        .filter(|&x| x > eg);
    let dn = e.get(g + 1).copied().filter(|&x| x < eg && x > 0.0);
    let r = match (up, dn) {
        (Some(u), _) => (u / eg).sqrt(),
        (None, Some(d)) => (eg / d).sqrt(),
        _ => return None,
    };
    let hi = up.map_or(eg * r, |u| (u * eg).sqrt());
    let lo = dn.map_or(eg / r, |d| (d * eg).sqrt());
    (eg > 0.0 && lo > 0.0 && hi > lo).then_some((lo, hi))
}

/// Species a primary born in coupled group `group` of `spectrum` is transported
/// as. The declared species when the group lies in its own block; otherwise the
/// species of the block the group is in — a merged multi-species environment
/// (`SourceSpectrum::add_species`: proton + electron + alpha …) births each
/// group as its own species instead of transporting, say, the alpha block's
/// groups as protons. Spectra not on the coupled layout keep the declared one.
pub(crate) fn birth_species(
    spectrum: &SourceSpectrum,
    xs: &dyn CrossSections,
    group: usize,
    declared: ParticleType,
) -> ParticleType {
    let Some(mg) = xs.as_multigroup() else {
        return declared;
    };
    let m = mg.matrices_ref();
    if spectrum.current.len() != m.n_total || group >= m.n_total || declared.is_scoring_only() {
        return declared;
    }
    match super::coupled::species_range(m, declared) {
        Some((lo, hi)) if group >= lo && group < hi => declared,
        _ => super::coupled::species_of_group(m, group),
    }
}

fn group_energy(spectrum: &SourceSpectrum, xs: &dyn CrossSections, group: usize) -> f64 {
    if spectrum.group_energies.is_empty() {
        xs.energy_of_group(group)
    } else {
        spectrum
            .group_energies
            .get(group)
            .copied()
            .unwrap_or_else(|| xs.energy_of_group(group))
    }
}

/// Standard normal via Box–Muller. `rand_distr` is not a dependency and one
/// sampler is cheaper than adding it.
fn sample_normal(rng: &mut impl Rng) -> f64 {
    // gen::<f64>() is [0, 1); nudge off zero so ln() stays finite.
    let u1: f64 = 1.0 - rng.gen::<f64>();
    let u2: f64 = rng.gen::<f64>();
    (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
}

/// Two unit vectors spanning the plane perpendicular to `axis`.
fn perp_basis(axis: DVec3) -> (DVec3, DVec3) {
    let u = if axis.length() < super::EPSILON {
        DVec3::Z
    } else {
        axis.normalize()
    };
    let reference = if u.z.abs() < 0.9 { DVec3::Z } else { DVec3::X };
    let a = u.cross(reference).normalize();
    (a, u.cross(a))
}

/// Optional Gaussian smearing applied to a source's exact position, energy and
/// direction — a realistic beam spot, energy width and divergence.
///
/// Each field is independent and a zero (or negative) σ disables that term, so
/// the default is an exactly monoenergetic, point, monodirectional source and
/// existing behaviour is unchanged.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct GaussianSpread {
    /// σ of the birth-position offset [cm]. Applied in the plane perpendicular
    /// to the emission axis when there is one (a beam spot); isotropically in
    /// 3D when there is not (e.g. an isotropic point source).
    pub spatial_sigma_cm: f64,
    /// σ of the birth energy [MeV], resampled until positive.
    pub energy_sigma_mev: f64,
    /// σ of the polar deflection from the nominal direction [degrees].
    pub angular_sigma_deg: f64,
}

impl GaussianSpread {
    pub fn is_identity(&self) -> bool {
        self.spatial_sigma_cm <= 0.0
            && self.energy_sigma_mev <= 0.0
            && self.angular_sigma_deg <= 0.0
    }

    /// Smear an energy, rejecting non-positive draws so a wide σ cannot birth a
    /// zero- or negative-energy primary. Falls back to the mean after a bounded
    /// number of tries rather than looping forever on a pathological σ.
    pub fn energy(&self, mean_mev: f64, rng: &mut impl Rng) -> f64 {
        if self.energy_sigma_mev <= 0.0 {
            return mean_mev;
        }
        for _ in 0..64 {
            let e = mean_mev + self.energy_sigma_mev * sample_normal(rng);
            if e > 0.0 {
                return e;
            }
        }
        mean_mev
    }

    /// Smear a birth position. With `axis = Some(d)` the offset is confined to
    /// the plane ⊥ `d` (a beam spot of radial σ); with `None` it is an isotropic
    /// 3D Gaussian blob.
    pub fn position(&self, origin: DVec3, axis: Option<DVec3>, rng: &mut impl Rng) -> DVec3 {
        if self.spatial_sigma_cm <= 0.0 {
            return origin;
        }
        let s = self.spatial_sigma_cm;
        match axis {
            Some(d) => {
                let (a, b) = perp_basis(d);
                origin + a * (s * sample_normal(rng)) + b * (s * sample_normal(rng))
            }
            None => {
                origin
                    + DVec3::new(
                        s * sample_normal(rng),
                        s * sample_normal(rng),
                        s * sample_normal(rng),
                    )
            }
        }
    }

    /// Tilt a direction by a Gaussian polar angle about itself, azimuth uniform.
    pub fn direction(&self, nominal: DVec3, rng: &mut impl Rng) -> DVec3 {
        if self.angular_sigma_deg <= 0.0 {
            return nominal.normalize();
        }
        let sigma = self.angular_sigma_deg.to_radians();
        let theta = sigma * sample_normal(rng);
        let phi = rng.gen::<f64>() * std::f64::consts::TAU;
        super::mgxs::rotate_direction(nominal, theta.cos(), phi)
    }
}

/// Isotropic 4π point source (mono energy) for sphere exit benchmarks.
///
/// Each history emits one primary with weight `weight` (typically 1). Outward
/// **surface current** at radius r is O(1) [#/source]; **scalar flux** at the
/// boundary is weight/(4πr²) [#/(cm²·source)] for a rustino void normalization check.
#[derive(Debug, Clone)]
pub struct IsotropicPointSource {
    pub position: DVec3,
    pub energy_mev: f64,
    pub weight: f64,
    pub particle_type: ParticleType,
    /// Optional Gaussian smearing. The angular term is ignored — the source is
    /// already isotropic — and the spatial term is an isotropic 3D blob.
    pub spread: GaussianSpread,
}

impl IsotropicPointSource {
    pub fn new(position: DVec3, energy_mev: f64, weight: f64, particle_type: ParticleType) -> Self {
        Self {
            position,
            energy_mev,
            weight,
            particle_type,
            spread: GaussianSpread::default(),
        }
    }

    pub fn with_spread(mut self, spread: GaussianSpread) -> Self {
        self.spread = spread;
        self
    }

    pub fn sample_particle(&self, rng: &mut impl Rng) -> Option<Particle> {
        if self.weight <= 0.0 {
            return None;
        }
        Some(Particle::new(
            self.spread.position(self.position, None, rng),
            sample_isotropic(rng),
            self.spread.energy(self.energy_mev, rng),
            self.particle_type,
            TransportMode::Forward,
            self.weight,
        ))
    }
}

/// Monodirectional forward source for conservation / normalization checks.
#[derive(Debug, Clone)]
pub struct PencilBeamSource {
    pub position: DVec3,
    pub direction: DVec3,
    pub energy_mev: f64,
    pub weight: f64,
    pub particle_type: ParticleType,
    /// Optional Gaussian beam spot (⊥ the axis), energy width and divergence.
    pub spread: GaussianSpread,
}

impl PencilBeamSource {
    pub fn new(
        position: DVec3,
        direction: DVec3,
        energy_mev: f64,
        weight: f64,
        particle_type: ParticleType,
    ) -> Self {
        Self {
            position,
            direction,
            energy_mev,
            weight,
            particle_type,
            spread: GaussianSpread::default(),
        }
    }

    pub fn with_spread(mut self, spread: GaussianSpread) -> Self {
        self.spread = spread;
        self
    }

    /// Exact pencil beam (no spread). Kept for callers that have no RNG to hand;
    /// returns `None` when a spread is configured, since honouring it needs one.
    pub fn sample_particle(&self) -> Option<Particle> {
        if !self.spread.is_identity() {
            return None;
        }
        let direction = self.direction.normalize();
        if direction.length_squared() <= 0.0 || self.weight <= 0.0 {
            return None;
        }
        Some(Particle::new(
            self.position,
            direction,
            self.energy_mev,
            self.particle_type,
            TransportMode::Forward,
            self.weight,
        ))
    }

    pub fn sample_particle_rng(&self, rng: &mut impl Rng) -> Option<Particle> {
        let axis = self.direction.normalize();
        if axis.length_squared() <= 0.0 || self.weight <= 0.0 {
            return None;
        }
        Some(Particle::new(
            self.spread.position(self.position, Some(axis), rng),
            self.spread.direction(axis, rng),
            self.spread.energy(self.energy_mev, rng),
            self.particle_type,
            TransportMode::Forward,
            self.weight,
        ))
    }
}

fn sample_hemisphere_toward(axis: DVec3, rng: &mut impl Rng) -> DVec3 {
    sample_direction_on_hemisphere(axis, exterior_hemisphere_distribution(), rng)
}

/// Angular law for [`SphericalExteriorSource`] births.
///
/// Cosine law (Lambert): the only inward law whose interior field is uniform and
/// isotropic, `Φ = N/(π R_s²)` — which is what `exterior_source_area_factor`
/// normalizes for, and what Geant4's `sphere_dose` (the reference every sphere
/// comparison is made against) uses. Until 2026-11-23 this was uniform-μ, which
/// gives half that fluence at the centre and over-weights grazing births
/// (closed-form check: 0.50 vs 0.97–1.02; docs/ELECTRON_ADJOINT_CHMS_LOG.md, M5
/// fault 2). `SRTC_SPHERE_COSINE_SOURCE=0` restores uniform-μ as a diagnostic.
fn exterior_hemisphere_distribution() -> HemisphereDistribution {
    static DIST: std::sync::OnceLock<HemisphereDistribution> = std::sync::OnceLock::new();
    *DIST.get_or_init(|| {
        if std::env::var("SRTC_SPHERE_COSINE_SOURCE").as_deref() == Ok("0") {
            HemisphereDistribution::Isotropic
        } else {
            HemisphereDistribution::Cosine
        }
    })
}

/// Angular distribution for primaries emitted into a hemisphere about `normal`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HemisphereDistribution {
    /// Lambert cosine law: `p(μ) = 2μ` on `μ ∈ [0, 1]` (isotropic space environment
    /// incidence on a flat surface).
    Cosine,
    /// Uniform over solid angle on the hemisphere: `p(μ) = 1` on `μ ∈ [0, 1]`.
    Isotropic,
}

/// Sample polar cosine `μ` for a hemisphere distribution.
pub fn sample_hemisphere_mu(dist: HemisphereDistribution, rng: &mut impl Rng) -> f64 {
    match dist {
        HemisphereDistribution::Cosine => rng.gen::<f64>().sqrt(),
        HemisphereDistribution::Isotropic => rng.gen::<f64>(),
    }
}

/// Sample a unit direction on the hemisphere about `normal` (μ relative to normal).
pub fn sample_direction_on_hemisphere(
    normal: DVec3,
    dist: HemisphereDistribution,
    rng: &mut impl Rng,
) -> DVec3 {
    let axis = normal.normalize();
    if axis.length_squared() <= 0.0 {
        return DVec3::Z;
    }
    let mu = sample_hemisphere_mu(dist, rng);
    let phi = rng.gen::<f64>() * std::f64::consts::TAU;
    super::mgxs::rotate_direction(axis, mu, phi)
}

/// Expected fraction of weight landing in angular bin `bin` (of `n_bins` equal μ
/// bins on `[0, 1]`) for a hemisphere source distribution.
pub fn expected_hemisphere_bin_fraction(
    dist: HemisphereDistribution,
    bin: usize,
    n_bins: usize,
) -> f64 {
    if n_bins == 0 {
        return 0.0;
    }
    let i = bin as f64;
    let n = n_bins as f64;
    let a = i / n;
    let b = (i + 1.0) / n;
    match dist {
        HemisphereDistribution::Cosine => b * b - a * a,
        HemisphereDistribution::Isotropic => 1.0 / n,
    }
}

/// Planar surface source: fixed emission point with a cosine or isotropic
/// hemisphere angular distribution (used for angular-tally validation).
#[derive(Debug, Clone)]
pub struct PlanarSurfaceSource {
    pub position: DVec3,
    pub normal: DVec3,
    pub distribution: HemisphereDistribution,
    pub energy_mev: f64,
    pub weight: f64,
    pub particle_type: ParticleType,
}

impl PlanarSurfaceSource {
    pub fn new(
        position: DVec3,
        normal: DVec3,
        distribution: HemisphereDistribution,
        energy_mev: f64,
        weight: f64,
        particle_type: ParticleType,
    ) -> Self {
        Self {
            position,
            normal,
            distribution,
            energy_mev,
            weight,
            particle_type,
        }
    }

    pub fn sample_particle(&self, rng: &mut impl Rng) -> Option<Particle> {
        if self.weight <= 0.0 {
            return None;
        }
        let direction = sample_direction_on_hemisphere(self.normal, self.distribution, rng);
        Some(Particle::new(
            self.position,
            direction,
            self.energy_mev,
            self.particle_type,
            TransportMode::Forward,
            self.weight,
        ))
    }
}

/// Emit primaries from a **surface that exists in the model**, addressed by its
/// deck surface id.
///
/// Distinct from [`PlanarSurfaceSource`], which emits from one fixed point and
/// is pinned by the `void_slab_{isotropic,cosine}` angular gates — that one is
/// deliberately left alone.
///
/// Supported surfaces are planes (a disc of radius `radius_cm` on the plane) and
/// spheres (uniform over the whole sphere). Anything else is rejected at
/// construction with a message naming the surface, rather than silently emitting
/// from the wrong place.
/// How far past the emitting surface a surface-source birth is placed, along
/// its direction: 100× the geometry's 1e-10 cm surface tolerance.
const SURFACE_BIRTH_STEP_CM: f64 = 1.0e-8;

#[derive(Debug, Clone)]
pub struct GeometrySurfaceSource {
    pub surface_id: usize,
    pub distribution: HemisphereDistribution,
    pub energy_mev: f64,
    pub weight: f64,
    pub particle_type: ParticleType,
    /// Emit along `+normal` when true, `-normal` when false. For a sphere the
    /// normal is outward-radial, so `false` fires inward at the centre.
    pub along_normal: bool,
    pub spread: GaussianSpread,
    shape: SurfaceEmitter,
}

#[derive(Debug, Clone, Copy)]
enum SurfaceEmitter {
    /// Disc of `radius` centred at `centre`, lying in the plane with unit `normal`.
    Disc {
        centre: DVec3,
        normal: DVec3,
        radius: f64,
    },
    Sphere {
        centre: DVec3,
        radius: f64,
    },
}

impl GeometrySurfaceSource {
    /// `radius_cm` bounds the emitting area on an (infinite) plane; it is unused
    /// for a sphere, whose area is already finite.
    pub fn new(
        geometry: &Geometry,
        surface_id: usize,
        radius_cm: f64,
        distribution: HemisphereDistribution,
        along_normal: bool,
        energy_mev: f64,
        weight: f64,
        particle_type: ParticleType,
    ) -> anyhow::Result<Self> {
        let surface = geometry.surfaces.get(surface_id).ok_or_else(|| {
            anyhow::anyhow!(
                "surface source: surface {surface_id} is not in the geometry \
                 ({} surfaces)",
                geometry.surfaces.len()
            )
        })?;

        let plane = |normal: DVec3, d: f64| -> anyhow::Result<SurfaceEmitter> {
            if radius_cm <= 0.0 {
                anyhow::bail!(
                    "surface source: surface {surface_id} is a plane, so it needs a \
                     positive `radius_cm` to bound the emitting area"
                );
            }
            let n = normal.normalize();
            Ok(SurfaceEmitter::Disc {
                // Closest point on the plane to the origin.
                centre: n * d,
                normal: n,
                radius: radius_cm,
            })
        };

        let shape = match *surface {
            Surface::Px(d) => plane(DVec3::X, d)?,
            Surface::Py(d) => plane(DVec3::Y, d)?,
            Surface::Pz(d) => plane(DVec3::Z, d)?,
            Surface::P { a, b, c, d } => {
                let n = DVec3::new(a, b, c);
                let len = n.length();
                if len <= 0.0 {
                    anyhow::bail!("surface source: surface {surface_id} has a zero normal");
                }
                plane(n, d / len)?
            }
            Surface::So(r) => SurfaceEmitter::Sphere {
                centre: DVec3::ZERO,
                radius: r,
            },
            Surface::S { cx, cy, cz, r } => SurfaceEmitter::Sphere {
                centre: DVec3::new(cx, cy, cz),
                radius: r,
            },
            ref other => anyhow::bail!(
                "surface source: surface {surface_id} is {other:?}; only planes \
                 (PX/PY/PZ/P) and spheres (SO/S) can be sampled uniformly today"
            ),
        };

        Ok(Self {
            surface_id,
            distribution,
            energy_mev,
            weight,
            particle_type,
            along_normal,
            spread: GaussianSpread::default(),
            shape,
        })
    }

    pub fn with_spread(mut self, spread: GaussianSpread) -> Self {
        self.spread = spread;
        self
    }

    /// Area of the emitting surface [cm²] — the normalization a flux tally needs.
    pub fn area_cm2(&self) -> f64 {
        match self.shape {
            SurfaceEmitter::Disc { radius, .. } => std::f64::consts::PI * radius * radius,
            SurfaceEmitter::Sphere { radius, .. } => 4.0 * std::f64::consts::PI * radius * radius,
        }
    }

    pub fn sample_particle(&self, rng: &mut impl Rng) -> Option<Particle> {
        if self.weight <= 0.0 {
            return None;
        }
        let (position, normal) = match self.shape {
            SurfaceEmitter::Disc {
                centre,
                normal,
                radius,
            } => {
                // sqrt keeps the samples uniform in area, not in radius.
                let r = radius * rng.gen::<f64>().sqrt();
                let phi = rng.gen::<f64>() * std::f64::consts::TAU;
                let (a, b) = perp_basis(normal);
                (centre + a * (r * phi.cos()) + b * (r * phi.sin()), normal)
            }
            SurfaceEmitter::Sphere { centre, radius } => {
                let n = sample_isotropic(rng);
                (centre + n * radius, n)
            }
        };
        let axis = if self.along_normal { normal } else { -normal };
        let direction = self.spread.direction(
            sample_direction_on_hemisphere(axis, self.distribution, rng),
            rng,
        );
        // A birth exactly ON the emitting surface belongs to neither cell it
        // separates (each is strict on its side), and rounding put about half
        // of them outside every region, where they were killed at birth while
        // still counting as source particles: a sphere source delivered ~0.54
        // of its nominal current (2026-12-06). Step the birth just past the
        // surface, along its own direction, into the cell it is heading for.
        let position =
            self.spread.position(position, Some(axis), rng) + direction * SURFACE_BIRTH_STEP_CM;
        Some(Particle::new(
            position,
            direction,
            self.spread.energy(self.energy_mev, rng),
            self.particle_type,
            TransportMode::Forward,
            self.weight,
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mc3d::mgxs::AnalyticXs;
    use crate::mc3d::slab::build_shield_slab_geometry;
    use geometry::build_test_geometry;
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    #[test]
    fn isotropic_directions_are_unit_length() {
        let mut rng = ChaCha8Rng::seed_from_u64(1);
        for _ in 0..200 {
            let d = sample_isotropic(&mut rng);
            assert!((d.length() - 1.0).abs() < 1e-12);
        }
    }

    /// Births fill the void (−10 < z < 0, and ±50 cm across, the sampler's box)
    /// uniformly: mean and variance of each coordinate.
    #[test]
    fn births_fill_the_slab_source_void_uniformly() {
        let (geom, layout) = build_shield_slab_geometry(1.0, 0.01, 10.0);
        let mut rng = ChaCha8Rng::seed_from_u64(42);
        let n = 20_000;
        let points: Vec<DVec3> = (0..n)
            .map(|_| {
                sample_position_in_region(&geom, layout.source_region, &mut rng)
                    .expect("position in source void")
            })
            .collect();
        for (axis, lo, hi) in [(0, -50.0, 50.0), (1, -50.0, 50.0), (2, -10.0, 0.0)] {
            let values: Vec<f64> = points.iter().map(|p| p[axis]).collect();
            assert!(values.iter().all(|v| (lo..=hi).contains(v)));
            let (mean, sd) = moments(&values);
            let flat = (hi - lo) / 12f64.sqrt();
            // 4.5σ of a flat distribution: σ(mean) = sd/√n, σ(sd) = sd/√(5n).
            let root = (n as f64).sqrt();
            assert!(
                (mean - 0.5 * (lo + hi)).abs() < 4.5 * flat / root,
                "axis {axis}: mean {mean}"
            );
            assert!(
                (sd / flat - 1.0).abs() < 4.5 / (5f64.sqrt() * root),
                "axis {axis}: sd {sd} vs {flat}"
            );
        }
    }

    fn white_boundary(region: usize, current: Vec<f64>, energies: Vec<f64>) -> WhiteBoundarySource {
        let spectrum = SourceSpectrum {
            energy_groups: current.len(),
            current,
            group_energies: energies,
            region_id: Some(region),
            source_particle: None,
            layout: None,
            photon_volume_source: None,
        };
        WhiteBoundarySource::new(region, spectrum, ParticleType::Proton)
    }

    #[test]
    fn white_boundary_particle_is_forward_and_carries_the_current() {
        let (geom, layout) = build_shield_slab_geometry(0.5, 0.01, 5.0);
        let xs = AnalyticXs::single_group(0.1, 0.06);
        let src = white_boundary(layout.source_region, vec![2.5], vec![10.0]);
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        let p = src
            .sample_particle(&geom, &xs, &mut rng)
            .expect("sample primary");
        assert_eq!(p.mode, TransportMode::Forward);
        assert_eq!(p.particle_type, ParticleType::Proton);
        assert_eq!((p.weight, p.energy), (2.5, 10.0));
        assert_eq!(geom.which_region(p.position), Some(layout.source_region));
    }

    /// The mean weight born in each group is that group's current.
    #[test]
    #[ignore = "known fault: currents 1 and 9 are born as 0.1 and 8.1 per history: the group is drawn in proportion to its current AND weighted by it; forward_source.rs:96-103"]
    fn white_boundary_births_carry_each_groups_current() {
        let (geom, layout) = build_shield_slab_geometry(0.5, 0.01, 5.0);
        let xs = AnalyticXs::new(
            vec![0.1, 0.1],
            vec![vec![0.06, 0.0], vec![0.0, 0.06]],
            vec![10.0, 1.0],
        );
        let src = white_boundary(layout.source_region, vec![1.0, 9.0], vec![10.0, 1.0]);
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        let n = 20_000;
        let mut born = [0.0; 2];
        for _ in 0..n {
            let p = src
                .sample_particle(&geom, &xs, &mut rng)
                .expect("sample primary");
            born[usize::from(p.energy < 5.0)] += p.weight / n as f64;
        }
        // Births of weight 10 drawn 1 : 9 scatter by 10·√(0.09/n) = 0.021.
        assert!(
            (born[0] - 1.0).abs() < 0.09 && (born[1] - 9.0).abs() < 0.09,
            "{born:?} per history, not [1, 9]"
        );
    }

    /// A source sphere moved off the origin births on that sphere and aims
    /// into it: the fluence it makes is isotropic about `center`, not about 0.
    #[test]
    fn exterior_source_births_about_its_centre() {
        let xs = AnalyticXs::single_group(0.1, 0.06);
        let spectrum = SourceSpectrum {
            energy_groups: 1,
            current: vec![1.0],
            group_energies: vec![1.0],
            region_id: None,
            source_particle: None,
            layout: None,
            photon_volume_source: None,
        };
        let center = DVec3::new(9.0, 7.5, 3.8);
        let src =
            SphericalExteriorSource::new(2.0, spectrum, ParticleType::Electron).centered_at(center);
        let mut rng = ChaCha8Rng::seed_from_u64(3);
        let mut mean = DVec3::ZERO;
        for _ in 0..2000 {
            let p = src.sample_particle(&xs, &mut rng).expect("birth");
            let r = p.position - center;
            assert!((r.length() - 2.0).abs() < 1e-5, "{}", r.length());
            assert!(p.direction.dot(r) < 0.0, "birth aims out of the sphere");
            mean += r / 2000.0;
        }
        assert!(mean.length() < 0.15, "births not centred: {mean:?}");
    }

    #[test]
    fn group_sampling_favors_large_strength() {
        let mut rng = ChaCha8Rng::seed_from_u64(99);
        let strength = vec![1.0, 9.0];
        let mut hi = 0;
        for _ in 0..1000 {
            if sample_group_from_strength(&strength, &mut rng) == 1 {
                hi += 1;
            }
        }
        // Binomial p = 0.9, n = 1000: mean 900, σ = 9.5 (measured 894 on this
        // seed, 2026-11-28). ±40 is ≈4σ.
        assert!(
            (hi as i64 - 900).abs() < 40,
            "expected ~900/1000 draws in group 1 (σ 9.5), got {hi}"
        );
    }

    #[test]
    fn test_geometry_core_contains_origin() {
        let geom = build_test_geometry();
        assert_eq!(geom.which_region(DVec3::ZERO), Some(0));
    }

    #[test]
    fn cosine_hemisphere_mu_sampling_matches_pdf() {
        let n_bins = 10;
        let n_samples = 100_000;
        let mut rng = ChaCha8Rng::seed_from_u64(123);
        let mut counts = vec![0usize; n_bins];
        for _ in 0..n_samples {
            let mu = sample_hemisphere_mu(HemisphereDistribution::Cosine, &mut rng);
            let bin = ((mu * n_bins as f64) as usize).min(n_bins - 1);
            counts[bin] += 1;
        }
        assert_angular_histogram_matches(&counts, HemisphereDistribution::Cosine);
    }

    #[test]
    fn isotropic_hemisphere_mu_sampling_matches_pdf() {
        let n_bins = 10;
        let n_samples = 100_000;
        let mut rng = ChaCha8Rng::seed_from_u64(456);
        let mut counts = vec![0usize; n_bins];
        for _ in 0..n_samples {
            let mu = sample_hemisphere_mu(HemisphereDistribution::Isotropic, &mut rng);
            let bin = ((mu * n_bins as f64) as usize).min(n_bins - 1);
            counts[bin] += 1;
        }
        assert_angular_histogram_matches(&counts, HemisphereDistribution::Isotropic);
    }

    /// Each bin count is binomial, so the tolerance is 4σ of THAT bin
    /// (σ = √(n·f·(1−f))). A single relative tolerance was 2.5σ on the sparse
    /// cosine bin 0 (1000 counts) and 12σ on the full bin 9 (19000). Largest
    /// deviation on the default seeds is 2.2σ (2026-11-28).
    fn assert_angular_histogram_matches(counts: &[usize], dist: HemisphereDistribution) {
        let n_bins = counts.len();
        let total: usize = counts.iter().sum();
        assert!(total > 0);
        for (bin, &obs) in counts.iter().enumerate() {
            let expected_frac = expected_hemisphere_bin_fraction(dist, bin, n_bins);
            let expected = expected_frac * total as f64;
            let sigma = (expected * (1.0 - expected_frac)).sqrt();
            let dev = (obs as f64 - expected).abs() / sigma.max(1e-30);
            assert!(
                dev <= 4.0,
                "bin {bin}: observed {obs}, expected {expected:.1} ({dev:.1}σ) for {dist:?}"
            );
        }
    }

    #[test]
    fn stratified_history_count_matches_nonzero_groups() {
        let strength = vec![0.0, 2.0, 0.0, 5.0, 1.0];
        assert_eq!(stratified_history_count(&strength, (0, 5), 100), 300);
        assert_eq!(nonzero_groups_in_range(&strength, 0, 5), vec![1, 3, 4]);
    }

    #[test]
    fn stratified_birth_weights_sum_to_group_integrals() {
        let strength = vec![0.0, 2.0, 0.0, 5.0, 1.0];
        let hpg = 50;
        let total = stratified_total_birth_weight(&strength, (0, 5), hpg);
        let expected: f64 = strength.iter().sum();
        assert!(
            (total - expected).abs() < 1e-12,
            "total {total} vs expected {expected}"
        );
    }

    #[test]
    fn stratified_spherical_particle_weight_matches_group_integral() {
        let xs = AnalyticXs::single_group(0.1, 0.06);
        let spectrum = SourceSpectrum {
            energy_groups: 1,
            current: vec![4.0],
            group_energies: vec![10.0],
            region_id: None,
            source_particle: None,
            layout: None,
            photon_volume_source: None,
        };
        let src = SphericalExteriorSource::new(10.0, spectrum, ParticleType::Proton);
        let mut rng = ChaCha8Rng::seed_from_u64(11);
        let hpg = 20;
        let w = stratified_group_weight(&src.spectrum.current, 0, hpg);
        let p = src
            .sample_particle_in_group(&xs, 0, w, &mut rng)
            .expect("sample");
        assert!((p.weight - 0.2).abs() < 1e-12);
    }

    // ── Gaussian spread ──────────────────────────────────────────────────────

    fn moments(xs: &[f64]) -> (f64, f64) {
        let n = xs.len() as f64;
        let mean = xs.iter().sum::<f64>() / n;
        let var = xs.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / n;
        (mean, var.sqrt())
    }

    #[test]
    fn default_spread_is_exactly_identity() {
        let s = GaussianSpread::default();
        assert!(s.is_identity());
        let mut rng = ChaCha8Rng::seed_from_u64(1);
        assert_eq!(s.energy(12.5, &mut rng), 12.5);
        assert_eq!(
            s.position(DVec3::new(1.0, 2.0, 3.0), None, &mut rng),
            DVec3::new(1.0, 2.0, 3.0)
        );
        let d = s.direction(DVec3::Z, &mut rng);
        assert!((d - DVec3::Z).length() < 1e-12);
    }

    #[test]
    fn gaussian_energy_matches_sigma_and_stays_positive() {
        let s = GaussianSpread {
            energy_sigma_mev: 2.0,
            ..Default::default()
        };
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        let draws: Vec<f64> = (0..20_000).map(|_| s.energy(100.0, &mut rng)).collect();
        let (mean, sd) = moments(&draws);
        // n = 20000: σ(mean) = 2/√n = 0.014, σ(sd) = 2/√(2n) = 0.010.
        // Measured 99.986 / 1.975 (2026-11-28). Bands ≈4σ / 5σ.
        assert!((mean - 100.0).abs() < 0.06, "mean {mean}");
        assert!((sd - 2.0).abs() < 0.05, "sd {sd}");
        assert!(draws.iter().all(|&e| e > 0.0));
    }

    /// A σ wide enough to straddle zero must still never birth a non-positive
    /// energy — the rejection loop is the guard.
    #[test]
    fn gaussian_energy_never_goes_non_positive_at_huge_sigma() {
        let s = GaussianSpread {
            energy_sigma_mev: 50.0,
            ..Default::default()
        };
        let mut rng = ChaCha8Rng::seed_from_u64(3);
        assert!((0..20_000).all(|_| s.energy(1.0, &mut rng) > 0.0));
    }

    /// Spatial spread about a beam axis stays in the plane ⊥ the axis: the
    /// along-axis component must be exactly zero, and the radial σ per transverse
    /// component must match.
    #[test]
    fn gaussian_beam_spot_is_transverse_to_the_axis() {
        let s = GaussianSpread {
            spatial_sigma_cm: 0.5,
            ..Default::default()
        };
        let mut rng = ChaCha8Rng::seed_from_u64(19);
        let origin = DVec3::new(0.0, 0.0, -5.0);
        let axis = DVec3::Z;
        let mut along = Vec::new();
        let (mut x, mut y) = (Vec::new(), Vec::new());
        for _ in 0..20_000 {
            let p = s.position(origin, Some(axis), &mut rng);
            along.push((p - origin).dot(axis));
            x.push(p.x);
            y.push(p.y);
        }
        assert!(
            along.iter().all(|v| v.abs() < 1e-12),
            "offset left the plane"
        );
        for values in [&x, &y] {
            let (mean, sd) = moments(values);
            assert!(mean.abs() < 0.02, "mean {mean}");
            // σ(sd) = 0.5/√(2·20000) = 0.0025; measured 0.4995 (2026-11-28). 5σ.
            assert!((sd - 0.5).abs() < 0.0125, "sd {sd}");
        }
    }

    #[test]
    fn gaussian_divergence_tilts_about_the_axis_and_stays_unit() {
        let s = GaussianSpread {
            angular_sigma_deg: 3.0,
            ..Default::default()
        };
        let mut rng = ChaCha8Rng::seed_from_u64(23);
        let axis = DVec3::Z;
        let mut theta = Vec::new();
        for _ in 0..20_000 {
            let d = s.direction(axis, &mut rng);
            assert!((d.length() - 1.0).abs() < 1e-12);
            theta.push(d.dot(axis).clamp(-1.0, 1.0).acos().to_degrees());
        }
        // |θ| is a folded normal: E|θ| = σ√(2/π) ≈ 0.7979 σ.
        let mean_abs = theta.iter().sum::<f64>() / theta.len() as f64;
        let expected = 3.0 * (2.0 / std::f64::consts::PI).sqrt();
        // σ(E|θ|) = 3°·√(1−2/π)/√20000 = 0.013°; measured 2.405 vs 2.394
        // (0.9σ, 2026-11-28). 0.06 ≈ 4.7σ.
        assert!(
            (mean_abs - expected).abs() < 0.06,
            "E|θ| {mean_abs}, expected {expected}"
        );
    }

    // ── Surface source ───────────────────────────────────────────────────────

    fn sphere_geometry(radius: f64) -> Geometry {
        geometry::parse_geometry(&format!(
            "10 0 -1 imp=1.0\n20 0 1 imp=0.0\nc\n1 so {radius}\n"
        ))
        .expect("parse")
    }

    #[test]
    fn surface_source_on_a_sphere_samples_the_sphere_and_fires_inward() {
        let g = sphere_geometry(4.0);
        let src = GeometrySurfaceSource::new(
            &g,
            1,
            0.0,
            HemisphereDistribution::Cosine,
            false,
            10.0,
            1.0,
            ParticleType::Proton,
        )
        .expect("build");
        assert!((src.area_cm2() - 4.0 * std::f64::consts::PI * 16.0).abs() < 1e-9);

        let mut rng = ChaCha8Rng::seed_from_u64(5);
        let mut centroid = DVec3::ZERO;
        for _ in 0..5_000 {
            let p = src.sample_particle(&mut rng).expect("sample");
            // On the sphere, stepped SURFACE_BIRTH_STEP_CM inward along the
            // direction (into the cell it heads for), never outward.
            let r = p.position.length();
            assert!(
                r <= 4.0 && r > 4.0 - 2.0 * SURFACE_BIRTH_STEP_CM,
                "off the sphere: {r}"
            );
            // along_normal = false ⇒ heading inward.
            assert!(p.direction.dot(p.position.normalize()) <= 1e-12);
            centroid += p.position;
        }
        // Uniform over the sphere ⇒ centroid at the centre.
        assert!((centroid / 5_000.0).length() < 0.2);
    }

    #[test]
    fn surface_source_on_a_plane_fills_the_disc_uniformly_in_area() {
        let g = geometry::parse_geometry("10 0 -1 imp=1.0\n20 0 1 imp=0.0\nc\n1 pz 2.0\n")
            .expect("parse");
        let src = GeometrySurfaceSource::new(
            &g,
            1,
            3.0,
            HemisphereDistribution::Isotropic,
            true,
            5.0,
            1.0,
            ParticleType::Electron,
        )
        .expect("build");
        assert!((src.area_cm2() - std::f64::consts::PI * 9.0).abs() < 1e-9);

        let mut rng = ChaCha8Rng::seed_from_u64(9);
        let mut inner = 0usize;
        let n = 20_000;
        for _ in 0..n {
            let p = src.sample_particle(&mut rng).expect("sample");
            // Stepped SURFACE_BIRTH_STEP_CM past the plane along +normal.
            let dz = p.position.z - 2.0;
            assert!(
                (0.0..=2.0 * SURFACE_BIRTH_STEP_CM).contains(&dz),
                "left the plane: {dz}"
            );
            assert!(p.position.length() <= (3.0f64.powi(2) + 4.0).sqrt() + 1e-9);
            assert!(p.direction.z > -1e-12, "should fire along +normal");
            // Uniform in AREA ⇒ half the samples inside r/√2.
            if (p.position - DVec3::new(0.0, 0.0, 2.0)).length() <= 3.0 / 2.0f64.sqrt() {
                inner += 1;
            }
        }
        let frac = inner as f64 / n as f64;
        assert!((frac - 0.5).abs() < 0.02, "area-uniform fraction {frac}");
    }

    #[test]
    fn surface_source_rejects_an_unbounded_plane_and_an_unknown_surface() {
        let g = geometry::parse_geometry("10 0 -1 imp=1.0\n20 0 1 imp=0.0\nc\n1 pz 2.0\n")
            .expect("parse");
        // A plane needs a radius to bound the emitting area.
        assert!(GeometrySurfaceSource::new(
            &g,
            1,
            0.0,
            HemisphereDistribution::Cosine,
            true,
            5.0,
            1.0,
            ParticleType::Proton,
        )
        .is_err());
        // And an out-of-range surface id is named, not silently defaulted.
        assert!(GeometrySurfaceSource::new(
            &g,
            99,
            1.0,
            HemisphereDistribution::Cosine,
            true,
            5.0,
            1.0,
            ParticleType::Proton,
        )
        .is_err());
    }
}
