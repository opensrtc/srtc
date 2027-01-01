//! Geometric (Bradt–Peters-like) total reaction cross section for the analytic
//! fallback.
//!
//! σ = π [1.1 fm · (A_P^(1/3) + A_T^(1/3)) + δ(E)]², with δ a small ad-hoc
//! "transparency" offset in fm. Despite the variant names this is NOT the
//! published Tripathi (NASA TP-3621) or Kox formula — it has neither their
//! Coulomb-barrier factor (1 − B/E_cm) nor their energy-dependent δ_E — and its
//! constants are not traced to a source. Treat it as an order-of-magnitude
//! placeholder; production ion σ comes from the Geant4 `_g4ion` tables.

use super::{Ion, TotalReactionModel};

/// Total reaction cross section [barn] for `projectile` on `target` at
/// `energy_mev_per_n` [MeV/nucleon]. The 0.01 converts fm² to barn.
pub fn total_reaction_cross_section_barn(
    projectile: Ion,
    target: Ion,
    energy_mev_per_n: f64,
    model: TotalReactionModel,
) -> f64 {
    let rp = projectile.radius_parameter();
    let rt = target.radius_parameter();
    let transparency = match model {
        TotalReactionModel::Tripathi => tripathi_transparency(projectile, target, energy_mev_per_n),
        TotalReactionModel::Kox => kox_transparency(energy_mev_per_n),
    };
    let radius_fm = (1.1 * (rp + rt) + transparency).max(0.1);
    let sigma_fm2 = std::f64::consts::PI * radius_fm * radius_fm;
    sigma_fm2 * 0.01
}

fn tripathi_transparency(projectile: Ion, target: Ion, energy_mev_per_n: f64) -> f64 {
    let coulomb = (projectile.z as f64 * target.z as f64) / (projectile.a as f64 + target.a as f64);
    let energy_term = 1.0 / (1.0 + (energy_mev_per_n / 200.0).sqrt());
    -0.15 + 0.02 * coulomb * energy_term
}

fn kox_transparency(energy_mev_per_n: f64) -> f64 {
    -0.25 + 0.75 / (1.0 + energy_mev_per_n / 50.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::physics::hadronic::heavy_ion::Ion;

    /// C-12 on Al-27 by hand at 100 MeV/n: 1.1·(12^⅓ + 27^⅓) = 5.818 fm, plus
    /// δ = −0.15 + 0.02·(78/39)/(1 + √½) = −0.127 (Tripathi) or
    /// −0.25 + 0.75/3 = 0 (Kox). Geant4's `_g4ion` table has 1.40 b here, so
    /// this fallback is about 30% low.
    #[test]
    fn carbon_on_aluminium_is_the_geometric_formula() {
        let c12 = Ion { z: 6, a: 12 };
        let al27 = Ion { z: 13, a: 27 };
        for (model, want) in [
            (TotalReactionModel::Tripathi, 1.0177),
            (TotalReactionModel::Kox, 1.0635),
        ] {
            let sigma = total_reaction_cross_section_barn(c12, al27, 100.0, model);
            assert!((sigma / want - 1.0).abs() < 1e-3, "{model:?}: {sigma} b");
        }
    }
}
