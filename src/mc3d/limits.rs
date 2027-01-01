//! Memory and stack bounds for 3D Monte Carlo transport.
//!
//! Coupled lepton/hadron cascades can enqueue many secondaries. By default only
//! sub-threshold particles are dropped (see [`MIN_TRACKABLE_SECONDARY_ENERGY_MEV`]).
//! Optional explicit stack/per-track caps remain available via CLI for safety.

use super::particle::Particle;

/// Minimum secondary energy tracked in coupled cascades [MeV] (1 keV).
pub const MIN_TRACKABLE_SECONDARY_ENERGY_MEV: f64 = 1e-3;

/// Maximum pending secondaries per primary history (workflow LIFO stack).
pub const DEFAULT_MAX_SECONDARY_STACK: usize = UNLIMITED_COUPLED_SECONDARIES;

/// Maximum secondaries emitted from a single [`super::track::track_particle_3d`] call.
pub const DEFAULT_MAX_SECONDARIES_PER_TRACK: usize = UNLIMITED_COUPLED_SECONDARIES;

/// Practical "no cap" for brems/EGS electron forward benchmarks (still finite for safety).
pub const UNLIMITED_COUPLED_SECONDARIES: usize = 1 << 20;

/// Whether a secondary history should be tracked (energy at or above 1 keV cut).
/// Neutrons are exempt: their mesh reaches thermal (1e-5 eV) since 2026-12,
/// and a neutron below 1 keV is still slowing down toward capture. Under the
/// 1 keV floor the weight-window daughters and the (n,xn) products of a
/// slowing-down field were dropped: the infinite-iron neutron flux read 0.83
/// of the operator's own solution between 0.1 eV and 1 keV, 0.11 thermal.
pub fn secondary_is_trackable(p: &Particle) -> bool {
    p.particle_type == crate::mc3d::ParticleType::Neutron
        || p.energy >= MIN_TRACKABLE_SECONDARY_ENERGY_MEV
}

/// [`secondary_energy_is_trackable`] for a known species (neutrons exempt).
pub fn secondary_species_energy_is_trackable(
    species: crate::mc3d::ParticleType,
    energy_mev: f64,
) -> bool {
    species == crate::mc3d::ParticleType::Neutron || secondary_energy_is_trackable(energy_mev)
}

/// Whether a secondary at the given energy should be enqueued for tracking.
pub fn secondary_energy_is_trackable(energy_mev: f64) -> bool {
    energy_mev >= MIN_TRACKABLE_SECONDARY_ENERGY_MEV
}

/// True when an explicit (non-unlimited) secondary count cap is in effect.
pub fn secondary_cap_enabled(max: usize) -> bool {
    max < UNLIMITED_COUPLED_SECONDARIES
}

/// True when `current` has reached an enabled explicit cap.
pub fn secondary_cap_reached(current: usize, max: usize) -> bool {
    secondary_cap_enabled(max) && current >= max
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mc3d::particle::{Particle, TransportMode};
    use geometry::DVec3;

    #[test]
    fn secondary_energy_threshold() {
        assert!(secondary_energy_is_trackable(
            MIN_TRACKABLE_SECONDARY_ENERGY_MEV
        ));
        assert!(!secondary_energy_is_trackable(
            MIN_TRACKABLE_SECONDARY_ENERGY_MEV * 0.5
        ));
    }

    #[test]
    fn secondary_particle_threshold() {
        let above = Particle::new(
            DVec3::ZERO,
            DVec3::Z,
            MIN_TRACKABLE_SECONDARY_ENERGY_MEV,
            crate::mc3d::ParticleType::Photon,
            TransportMode::Forward,
            1.0,
        );
        let below = Particle::new(
            DVec3::ZERO,
            DVec3::Z,
            MIN_TRACKABLE_SECONDARY_ENERGY_MEV * 0.1,
            crate::mc3d::ParticleType::Electron,
            TransportMode::Forward,
            1.0,
        );
        assert!(secondary_is_trackable(&above));
        assert!(!secondary_is_trackable(&below));
        // Neutrons slow down to thermal and are exempt.
        let thermal = Particle {
            particle_type: crate::mc3d::ParticleType::Neutron,
            energy: 2.53e-8,
            ..below
        };
        assert!(secondary_is_trackable(&thermal));
        for (species, kept) in [
            (crate::mc3d::ParticleType::Neutron, true),
            (crate::mc3d::ParticleType::Proton, false),
        ] {
            assert_eq!(secondary_species_energy_is_trackable(species, 1e-4), kept);
        }
    }

    #[test]
    fn unlimited_cap_never_reached() {
        assert!(!secondary_cap_reached(
            1_000_000,
            UNLIMITED_COUPLED_SECONDARIES
        ));
        assert!(secondary_cap_reached(64, 64));
        assert!(!secondary_cap_reached(63, 64));
    }
}
