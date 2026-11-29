use rand::Rng;

use crate::physics::cuts::ParticleCuts;
use crate::physics::lepton::photon::mechanisms::{compton, pair_production, photoelectric};
use crate::physics::lepton::photon::PhotonProcess;
use crate::physics::secondaries::Secondary;
use crate::physics::tables::PhysicsTables;
use crate::physics::types::MaterialKind;

pub fn sample_transport<R: Rng>(
    tables: &PhysicsTables,
    material: MaterialKind,
    energy_mev: f64,
    weight: f64,
    cuts: ParticleCuts,
    rng: &mut R,
    out: &mut Vec<Secondary>,
) {
    out.clear();
    if energy_mev <= cuts.photon_energy_cut_mev {
        return;
    }
    let Some(process) = tables.sample_photon_process(material, energy_mev, rng) else {
        return;
    };
    match process {
        PhotonProcess::Photoelectric => {
            photoelectric::interact(energy_mev, weight, cuts.photon_energy_cut_mev, rng, out);
        }
        PhotonProcess::Compton => {
            compton::interact(energy_mev, weight, cuts, rng, out);
        }
        PhotonProcess::PairProduction => {
            pair_production::interact(energy_mev, weight, cuts, rng, out);
        }
    }
}

pub fn expected_detector_edep_mev(
    tables: &PhysicsTables,
    material: MaterialKind,
    energy_mev: f64,
) -> f64 {
    tables.photon_expected_edep_mev(material, energy_mev)
}
