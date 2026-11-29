use crate::physics::lepton::photon::mechanisms::{compton, pair_production, photoelectric};

pub fn expected_edep_mev(photoelectric: f64, compton: f64, pair: f64, energy_mev: f64) -> f64 {
    let total = photoelectric + compton + pair;
    if total <= 0.0 {
        return 0.0;
    }
    (photoelectric * photoelectric::expected_edep_mev(energy_mev)
        + compton * compton::expected_edep_mev(energy_mev)
        + pair * pair_production::expected_edep_mev(energy_mev))
        / total
}
