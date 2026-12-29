//! The 3D Monte Carlo particle (Part 4.1).
//!
//! This is a *separate* type from the 1D [`crate::transport::Particle`]; it is
//! module-scoped so the names do not clash. It carries full phase-space state
//! plus the weight-window bookkeeping needed for forward/adjoint variance
//! reduction.

use geometry::DVec3;
use serde::{Deserialize, Serialize};

use super::ParticleType;

/// Direction of transport for a history.
///
/// In **Forward** mode particles stream from a physical source toward
/// detectors. In **Adjoint** mode the "importance" / pseudo-particles stream
/// from a detector (the adjoint source) back toward the physical source; the
/// conceptual direction of importance weighting is reversed (see
/// [`super::weight::geometry_importance_adjustment`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum TransportMode {
    Forward,
    Adjoint,
}

/// A 3D Monte Carlo particle / pseudo-particle.
#[derive(Debug, Clone)]
pub struct Particle {
    /// Position [cm].
    pub position: DVec3,
    /// Unit direction of flight.
    pub direction: DVec3,
    /// Kinetic energy [MeV].
    pub energy: f64,
    pub particle_type: ParticleType,
    pub mode: TransportMode,
    /// Current statistical weight.
    pub weight: f64,
    /// Weight at birth (for diagnostics / normalisation).
    pub weight_birth: f64,
    /// Kinetic energy at birth [MeV] — used by the adjoint group-measure factor
    /// (docs/ADJOINT_FIX_STRATEGY.md Phase 2b).
    pub birth_energy_mev: f64,
    /// Accumulated multiplicative weight correction (e.g. implicit capture).
    pub weight_correction: f64,
    /// Lower weight-window bound at the current location.
    pub weight_min: f64,
    /// Upper weight-window bound at the current location.
    pub weight_max: f64,
    /// For adjoint histories: which detector this pseudo-particle was born at.
    pub adjoint_detector_id: Option<usize>,
    /// For surface-source resampling: `(angle_bin, energy_bin)` the particle was
    /// drawn from.
    pub surface_source_bin: Option<(usize, usize)>,
    /// Descendant of a heavy-ion primary history (routes to debug tally bank).
    pub hi_lineage: bool,
    /// This history (or an ancestor) crossed species blocks — e.g. an adjoint
    /// e→γ→e bremsstrahlung importance chain. Diagnostic lineage marker for the
    /// per-channel adjoint score split (docs/ADJOINT_FIX_STRATEGY.md Phase 3).
    pub crossed_species: bool,
    /// Display-only species for debug track recording. Adjoint pseudo-particles are
    /// transported with a single block's cross-sections but are *born* into a specific
    /// coupled block (e / γ / proton); this labels the recorded track by that birth
    /// block for visualization, without affecting transport or scoring. `None` ⇒ use
    /// `particle_type`.
    pub track_species: Option<ParticleType>,
    /// Neutrons: where inside its energy group the particle sits, as a lethargy
    /// fraction from the lower edge in [0, 1). It picks σ_t out of the group's
    /// resonance structure (`MultigroupXs::neutron_fine_ratio`) and holds from
    /// one collision to the next. `None` = not drawn yet.
    pub group_position: Option<f64>,
}

impl Particle {
    /// Construct a particle at birth, initialising the weight bookkeeping from a
    /// single starting weight.
    pub fn new(
        position: DVec3,
        direction: DVec3,
        energy: f64,
        particle_type: ParticleType,
        mode: TransportMode,
        weight: f64,
    ) -> Self {
        let direction = normalize_or_z(direction);
        Self {
            position,
            direction,
            energy,
            particle_type,
            mode,
            weight,
            weight_birth: weight,
            birth_energy_mev: energy,
            weight_correction: 1.0,
            weight_min: 0.0,
            weight_max: f64::INFINITY,
            adjoint_detector_id: None,
            surface_source_bin: None,
            hi_lineage: false,
            crossed_species: false,
            track_species: None,
            group_position: None,
        }
    }

    /// True once the particle weight has dropped to (or below) zero — treated as
    /// dead by the tracking loop.
    pub fn is_dead(&self) -> bool {
        self.weight <= 0.0 || !self.weight.is_finite()
    }

    /// Apply a multiplicative weight factor, accumulating into
    /// [`Self::weight_correction`].
    pub fn apply_weight_factor(&mut self, factor: f64) {
        self.weight *= factor;
        self.weight_correction *= factor;
    }
}

/// Normalise a direction, falling back to +z for a (near) zero vector so we
/// never produce a NaN direction. Never panics.
pub fn normalize_or_z(dir: DVec3) -> DVec3 {
    let len = dir.length();
    if len < super::EPSILON {
        DVec3::Z
    } else {
        dir / len
    }
}
