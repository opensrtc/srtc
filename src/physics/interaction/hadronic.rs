//! Nuclear-reaction mean free path and collision sampling, shared by the 1D
//! engine, the 3D tracker's pointwise tallies and the deterministic raytrace
//! (which averages `sample_reaction` with a fixed seed).
//!
//! Order of precedence: the tabulated channels (evaluated, `_g4he`, `_g4ion`,
//! with same-Z isotope mapping) whenever their total σ is non-zero, else the
//! analytic fallback (`hadronic::analytic::fallback`) for charged projectiles.

use rand::Rng;

use crate::physics::hadronic::analytic::fallback;
use crate::physics::hadronic::tabulated::products::spawn_products;
use crate::physics::secondaries::Secondary;
use crate::physics::tables::PhysicsTables;
use crate::physics::types::{MaterialKind, ParticleKind};

const AVOGADRO: f64 = 6.022_140_76e23;

/// Macroscopic interaction cross section [cm²/g] at `energy_mev` (total
/// kinetic energy): `σ [barn] · 10⁻²⁴ · N_A / A_mat`, with `A_mat` the
/// material's mean atomic mass [g/mol]. Photons use the total photon
/// attenuation instead. For neutrons it includes elastic channels.
pub fn macroscopic_sigma_cm2_g(
    tables: &PhysicsTables,
    projectile: ParticleKind,
    target: MaterialKind,
    energy_mev: f64,
) -> f64 {
    if projectile.is_scoring_only() {
        return 0.0;
    }
    if projectile == ParticleKind::Photon {
        return tables.photon_total_cm2_g(target, energy_mev).unwrap_or(0.0);
    }
    let sigma_barn = tables.reaction_sigma_total_barn(projectile, target, energy_mev);
    let sigma_barn = if sigma_barn > 0.0 {
        sigma_barn
    } else {
        fallback::analytic_sigma_barn(projectile, target, energy_mev).unwrap_or(0.0)
    };
    sigma_barn * 1.0e-24 * AVOGADRO / target.atomic_mass_g_mol()
}

/// Sample one reaction and write its secondaries into `out` (cleared first).
/// The projectile itself is not re-emitted unless the channel lists it as a
/// product; the caller ends the parent track.
pub fn sample_reaction<R: Rng>(
    tables: &PhysicsTables,
    projectile: ParticleKind,
    target: MaterialKind,
    energy_mev: f64,
    weight: f64,
    min_energy_mev: f64,
    rng: &mut R,
    out: &mut Vec<Secondary>,
) {
    out.clear();
    if projectile.is_scoring_only() {
        return;
    }
    // An isotope without its own table reads its same-Z neighbour's at equal
    // energy per nucleon; products are then generated at that (kind, energy),
    // which puts fragments at the right velocity.
    let (table_projectile, table_energy) =
        tables.resolve_reaction_projectile(projectile, target, energy_mev);
    if let Some((products, yields, emission)) =
        tables.sample_reaction(table_projectile, target, table_energy, rng)
    {
        let mut spawned = Vec::new();
        spawn_products(
            table_projectile,
            products,
            yields,
            emission,
            table_energy,
            weight,
            min_energy_mev,
            rng,
            &mut spawned,
        );
        out.extend(spawned.into_iter().map(|(kind, energy, w)| Secondary {
            kind,
            energy_mev: energy,
            weight: w,
            deposited_mev: 0.0,
        }));
        return;
    }
    let mut analytic = Vec::new();
    fallback::sample_analytic_reaction(
        projectile,
        energy_mev,
        weight,
        min_energy_mev,
        rng,
        &mut analytic,
    );
    out.extend(analytic.into_iter().map(|(kind, energy, w)| Secondary {
        kind,
        energy_mev: energy,
        weight: w,
        deposited_mev: 0.0,
    }));
}
