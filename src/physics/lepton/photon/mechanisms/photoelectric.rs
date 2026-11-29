use rand::Rng;

use crate::physics::secondaries::Secondary;

/// Photoelectric absorption ends the photon and emits nothing: the
/// photoelectron and any fluorescence/Auger energy are treated as deposited on
/// the spot (in shield material that energy is simply lost; in the detector it
/// is scored via [`expected_edep_mev`]).
pub fn interact<R: Rng>(
    _energy_mev: f64,
    _weight: f64,
    _min_energy_mev: f64,
    _rng: &mut R,
    out: &mut Vec<Secondary>,
) {
    out.clear();
}

/// Expected local deposit per photoelectric event [MeV]: all of it.
pub fn expected_edep_mev(energy_mev: f64) -> f64 {
    energy_mev
}
