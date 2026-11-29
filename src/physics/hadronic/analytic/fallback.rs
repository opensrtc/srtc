//! Last-resort analytic reaction model, for a projectile/material pair the
//! tables cannot answer.
//!
//! Since the Geant4 `_g4ion` tables (d, t, ³He, α and Z = 3–28) and `_g4he`
//! tables (p, n above 200 MeV) were added, this is reached only when the
//! tabulated total σ is zero — chiefly ions heavier than Z = 28, and any
//! energy above a channel's top. It is NOT the main ion model. Both the σ
//! (`heavy_ion::cross_section`) and the products (`heavy_ion::fragmentation`)
//! are uncalibrated placeholders: a fixed-fraction abrasion fragment plus α
//! and p, every A ≤ 4 projectile absorbed with no fast secondaries, and
//! evaporation neutrons/photons at fixed energies.
//!
//! Neutrons (z = 0) get `None`/no products here: above their tables they have
//! no reaction at all.

use rand::Rng;

use crate::physics::hadronic::heavy_ion::{
    approximate_fragment_yields, evaporation_light_secondaries, total_reaction_cross_section_barn,
    TotalReactionModel,
};
use crate::physics::types::{MaterialKind, ParticleKind};

/// Total reaction cross section [barn] from the heavy-ion parameterisation,
/// with the material treated as one nucleus of its effective Z and mean A.
/// `None` for neutral projectiles (no fallback); `Some(0.0)` for scoring-only
/// particles. `energy_mev` is the projectile's total kinetic energy.
pub fn analytic_sigma_barn(
    projectile: ParticleKind,
    target: MaterialKind,
    energy_mev: f64,
) -> Option<f64> {
    if projectile.is_scoring_only() {
        return Some(0.0);
    }
    let ion = projectile.to_ion();
    if ion.z == 0 {
        return None;
    }
    let target_ion = material_effective_ion(target);
    let energy_per_n = energy_mev / ion.a as f64;
    Some(total_reaction_cross_section_barn(
        ion,
        target_ion,
        energy_per_n,
        TotalReactionModel::Tripathi,
    ))
}

/// Products of one analytic reaction as `(kind, energy [MeV], weight)`.
///
/// Deterministic despite the `rng` argument: fixed fragment and evaporation
/// yields are emitted as fractional weights (`weight × yield`), not sampled.
/// Products are floored at `min_energy_mev` rather than dropped.
pub fn sample_analytic_reaction<R: Rng>(
    projectile: ParticleKind,
    energy_mev: f64,
    weight: f64,
    min_energy_mev: f64,
    rng: &mut R,
    out: &mut Vec<(ParticleKind, f64, f64)>,
) {
    let _ = rng;
    out.clear();
    if projectile.is_scoring_only() {
        return;
    }
    let ion = projectile.to_ion();
    if ion.z == 0 {
        return;
    }
    let energy_per_n = energy_mev / ion.a as f64;
    for frag in approximate_fragment_yields(ion, energy_per_n) {
        let kind = ParticleKind::from_ion(frag.ion);
        out.push((
            kind,
            (energy_mev * frag.energy_fraction).max(min_energy_mev),
            weight * frag.yield_per_reaction,
        ));
    }
    for light in evaporation_light_secondaries(ion, energy_per_n) {
        if light.yield_per_reaction <= 0.0 {
            continue;
        }
        out.push((
            light.kind,
            light.energy_mev.max(min_energy_mev),
            weight * light.yield_per_reaction,
        ));
    }
}

fn material_effective_ion(material: MaterialKind) -> crate::physics::hadronic::heavy_ion::Ion {
    crate::physics::hadronic::heavy_ion::Ion {
        z: material.effective_z().round().clamp(1.0, 118.0) as u8,
        a: material.atomic_mass_g_mol().round().clamp(1.0, 300.0) as u16,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    #[test]
    fn carbon12_fragmentation_produces_charged_and_neutron_secondaries() {
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        let mut products = Vec::new();
        sample_analytic_reaction(
            ParticleKind::HeavyIon { z: 6, a: 12 },
            500.0,
            1.0,
            0.1,
            &mut rng,
            &mut products,
        );
        assert!(!products.is_empty());
        assert!(products.iter().any(|(kind, _, _)| kind.is_charged()));
        assert!(products
            .iter()
            .any(|(kind, _, w)| *kind == ParticleKind::Neutron && *w > 0.0));
    }
}
