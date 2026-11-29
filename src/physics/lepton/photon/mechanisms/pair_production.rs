use rand::Rng;

use crate::physics::cuts::ParticleCuts;
use crate::physics::secondaries::Secondary;
use crate::physics::types::ParticleKind;

/// Pair-production threshold 2·m_e c² [MeV].
pub const THRESHOLD_MEV: f64 = 1.022;

/// Annihilation photon energy m_e c² [MeV].
pub const ANNIHILATION_PHOTON_MEV: f64 = 0.511;

/// Pair production: the kinetic energy `E − 2m_ec²` split equally between two
/// particles, both transported as electrons (no separate positron), plus the
/// two 0.511 MeV annihilation photons of the positron.
///
/// The annihilation photons are emitted at the pair's vertex, i.e. the positron
/// is taken to annihilate at rest where it was born. Its true path is its CSDA
/// range (≈0.5 g/cm² at 1 MeV in Al), short against the 0.511 MeV photon mean
/// free path (≈11 g/cm²), so placing them at the vertex moves them by a small
/// fraction of the distance that matters for their transport. Annihilation in
/// flight (~few % for MeV positrons) is neglected. Until 2026-11-28 these
/// photons were not emitted at all and 1.022 MeV per pair left the problem.
///
/// The electron shares are dropped when each is below the electron cut; the
/// photons when 0.511 MeV is below the photon cut. Deterministic: `rng` is
/// unused.
pub fn interact<R: Rng>(
    energy_mev: f64,
    weight: f64,
    cuts: ParticleCuts,
    rng: &mut R,
    out: &mut Vec<Secondary>,
) {
    let _ = rng;
    out.clear();
    if energy_mev <= THRESHOLD_MEV {
        return;
    }
    let kinetic = energy_mev - THRESHOLD_MEV;
    let electron_energy = 0.5 * kinetic;
    if electron_energy > cuts.electron_energy_cut_mev {
        for _ in 0..2 {
            out.push(Secondary {
                kind: ParticleKind::Electron,
                energy_mev: electron_energy,
                weight,
                deposited_mev: 0.0,
            });
        }
    }
    if ANNIHILATION_PHOTON_MEV > cuts.photon_energy_cut_mev {
        for _ in 0..2 {
            out.push(Secondary {
                kind: ParticleKind::Photon,
                energy_mev: ANNIHILATION_PHOTON_MEV,
                weight,
                deposited_mev: 0.0,
            });
        }
    }
}

/// Expected local deposit per pair event [MeV]: the pair's kinetic energy.
/// The annihilation photons are excluded — a kerma-style local deposit, since
/// a 0.511 MeV photon's mean free path is far longer than a thin detector.
pub fn expected_edep_mev(energy_mev: f64) -> f64 {
    (energy_mev - THRESHOLD_MEV).max(0.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::TransportConfig;

    /// Energy is conserved: two electrons share E − 1.022 and two 0.511 MeV
    /// photons carry the rest.
    #[test]
    fn pair_conserves_energy_with_annihilation_photons() {
        let cuts = ParticleCuts::from_transport(&TransportConfig::default());
        let mut rng = <rand::rngs::StdRng as rand::SeedableRng>::seed_from_u64(1);
        let mut out = Vec::new();
        interact(5.0, 1.0, cuts, &mut rng, &mut out);
        let photons: Vec<_> = out
            .iter()
            .filter(|s| s.kind == ParticleKind::Photon)
            .collect();
        assert_eq!(photons.len(), 2);
        assert!(photons.iter().all(|p| (p.energy_mev - 0.511).abs() < 1e-12));
        let total: f64 = out.iter().map(|s| s.energy_mev).sum();
        assert!((total - 5.0).abs() < 1e-9, "sum {total}");
    }
}
