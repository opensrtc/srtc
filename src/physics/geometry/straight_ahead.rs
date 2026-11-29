//! `StraightAhead` geometry: particles travel at normal incidence only.
//!
//! This is the simplest 1-D model. No angular correction is applied: every
//! particle that makes it through the shield material (without being range-
//! cut) contributes to the detector with weight 1. The geometry corresponds
//! to a pencil beam or a perfectly collimated field.
//!
//! Invariants tested in `raytrace_tests`:
//! - All path-length multipliers are exactly 1.0×.
//! - Electron and photon transmission are both 1.0 (no angular penalty).
use crate::io::ShieldLayer;
use crate::physics::PhysicsTables;

/// Electron transmission for straight-ahead geometry.
///
/// No angular correction: every electron that arrives at the shield exit
/// is counted with its full simulation weight.
pub fn electron_transmission(
    _energy_mev: f64,
    _layers: &[ShieldLayer],
    _tables: &PhysicsTables,
) -> f64 {
    1.0
}

/// Photon transmission for straight-ahead geometry.
///
/// No angular correction: bremsstrahlung secondaries are assumed to be
/// directed along the beam axis.
pub fn photon_transmission(_layers: &[ShieldLayer]) -> f64 {
    1.0
}

/// Path-length multiplier for a single particle in straight-ahead geometry.
///
/// Always returns 1.0 — every particle travels the nominal normal-incidence
/// path through the shield.
pub fn path_length_multiplier() -> f64 {
    1.0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn photon_transmission_is_one() {
        // StraightAhead: no angular correction — photon transmission is always 1.
        assert_eq!(photon_transmission(&[]), 1.0);
    }

    #[test]
    fn path_length_multiplier_is_one() {
        // StraightAhead: all particles travel at normal incidence — multiplier = 1.
        assert_eq!(path_length_multiplier(), 1.0);
    }
}
