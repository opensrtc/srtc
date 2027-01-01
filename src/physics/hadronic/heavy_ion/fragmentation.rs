//! Placeholder fragmentation for the analytic fallback (no tables).
//!
//! Every constant here is a hand-chosen round number, not fitted to data: one
//! leading fragment that loses 8–20% of A, plus fixed 0.15 α and 0.10 p per
//! reaction, and a few evaporation neutrons/photons at fixed energies. The
//! Geant4 `_g4ion` tables replaced this for d, t, ³He, α and Z = 3–28.

use super::Ion;
use crate::physics::ParticleKind;

#[derive(Debug, Clone)]
pub struct Fragment {
    pub ion: Ion,
    pub yield_per_reaction: f64,
    pub energy_fraction: f64,
}

/// Light secondaries emitted alongside abrasion fragments (evaporation / de-excitation).
#[derive(Debug, Clone, Copy)]
pub struct LightSecondary {
    pub kind: ParticleKind,
    pub yield_per_reaction: f64,
    pub energy_mev: f64,
}

/// Fragments per reaction for a projectile at `energy_mev_per_n` [MeV/n].
/// `energy_fraction` is the share of the projectile's TOTAL kinetic energy
/// (A_frag/A_proj, i.e. the fragment keeps the projectile's velocity).
/// Yields are expected counts, applied as weights by the caller.
pub fn approximate_fragment_yields(projectile: Ion, energy_mev_per_n: f64) -> Vec<Fragment> {
    if projectile.a <= 4 {
        // Light projectiles (p, n, d, t, α) are absorbed by the target nucleus.
        // The primary disappears; evaporation products come from evaporation_light_secondaries.
        return vec![];
    }
    let abrasion = (0.08 + 0.12 * (energy_mev_per_n / 1000.0).min(1.0)).min(0.2);
    let leading_a = ((projectile.a as f64) * (1.0 - abrasion)).round().max(1.0) as u16;
    let leading_z = ((projectile.z as f64) * leading_a as f64 / projectile.a as f64)
        .round()
        .clamp(1.0, leading_a as f64) as u8;
    vec![
        Fragment {
            ion: Ion {
                z: leading_z,
                a: leading_a,
            },
            yield_per_reaction: 0.75,
            energy_fraction: leading_a as f64 / projectile.a as f64,
        },
        Fragment {
            ion: Ion { z: 2, a: 4 },
            yield_per_reaction: 0.15,
            energy_fraction: 4.0 / projectile.a as f64,
        },
        Fragment {
            ion: Ion { z: 1, a: 1 },
            yield_per_reaction: 0.10,
            energy_fraction: 1.0 / projectile.a as f64,
        },
    ]
}

/// Low-multiplicity evaporation neutrons and de-excitation photons from heavy-ion breakup.
///
/// Yields scale with projectile mass and energy; energies are fixed evaporation-like
/// values (not projectile energy fractions) until MF6 / EPAX tables are wired in.
pub fn evaporation_light_secondaries(
    projectile: Ion,
    energy_mev_per_n: f64,
) -> Vec<LightSecondary> {
    if projectile.a <= 4 {
        // Absorbed light projectile: target evaporates 1–2 neutrons at a few MeV.
        let neutron_yield = 0.5 + (energy_mev_per_n / 400.0).min(1.0);
        let neutron_energy = 2.0 + 4.0 * (energy_mev_per_n / 500.0).min(1.0);
        return vec![LightSecondary {
            kind: ParticleKind::Neutron,
            yield_per_reaction: neutron_yield,
            energy_mev: neutron_energy,
        }];
    }
    let excitation = (0.15 + 0.35 * (energy_mev_per_n / 500.0).min(1.0)).min(0.45);
    let mass_factor = ((projectile.a as f64) / 12.0).sqrt().min(3.0);
    let neutron_yield = (excitation * mass_factor * 0.6).min(1.5);
    let photon_yield = excitation * 0.08;
    let neutron_energy = (2.0 + 4.0 * (energy_mev_per_n / 1000.0).min(1.0)).min(12.0);
    vec![
        LightSecondary {
            kind: ParticleKind::Neutron,
            yield_per_reaction: neutron_yield,
            energy_mev: neutron_energy,
        },
        LightSecondary {
            kind: ParticleKind::Photon,
            yield_per_reaction: photon_yield,
            energy_mev: 1.5,
        },
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fragmentation_yields_are_bounded() {
        let fragments = approximate_fragment_yields(Ion { z: 6, a: 12 }, 500.0);
        let sum: f64 = fragments.iter().map(|f| f.yield_per_reaction).sum();
        assert!((sum - 1.0).abs() < 1e-9, "yields sum to {sum}");
        assert!(fragments
            .iter()
            .all(|f| f.energy_fraction > 0.0 && f.energy_fraction <= 1.0));
    }

    #[test]
    fn heavy_ions_emit_evaporation_neutrons() {
        let secondaries = evaporation_light_secondaries(Ion { z: 26, a: 56 }, 800.0);
        assert!(secondaries
            .iter()
            .any(|s| s.kind == ParticleKind::Neutron && s.yield_per_reaction > 0.0));
    }

    #[test]
    fn alpha_absorbed_emits_neutrons() {
        let secondaries = evaporation_light_secondaries(Ion { z: 2, a: 4 }, 500.0);
        assert!(secondaries
            .iter()
            .any(|s| s.kind == ParticleKind::Neutron && s.yield_per_reaction > 0.0));
    }

    #[test]
    fn proton_absorbed_emits_neutrons() {
        let secondaries = evaporation_light_secondaries(Ion { z: 1, a: 1 }, 200.0);
        assert!(secondaries
            .iter()
            .any(|s| s.kind == ParticleKind::Neutron && s.yield_per_reaction > 0.0));
        let fragments = approximate_fragment_yields(Ion { z: 1, a: 1 }, 200.0);
        assert!(
            fragments.is_empty(),
            "proton should be absorbed, not fragmented"
        );
    }
}
