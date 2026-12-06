//! Coupled multigroup species blocks (electron / photon / proton / neutron /
//! alpha / ³He / deuteron / triton).
//!
//! The neutron block is appended after the proton (hadron) block, the two
//! helium blocks (⁴He, ³He; multigroup schema 2) after the neutron block, and
//! the deuteron and triton blocks (schema 3) after ³He. Libraries built before
//! the neutron block have `n_n() == 0`, and older schemas lack the later
//! blocks, so those branches never fire there and every block query reduces
//! exactly to the older layout. A light ion on a library without its block has
//! NO block ([`species_range`] returns `None`) — it is refused, never
//! transported in the proton block. So is every z > 2 ion: the 3D stack has no
//! heavy-ion transport at all.
//!
//! The S_N adjoint solver treats same-block transfers as scattering and
//! cross-block transfers as production sources. The 3D Monte Carlo path mirrors
//! that split so implicit capture and collision sampling stay consistent.

use srtc_data::MultigroupMatrices;

use super::ParticleType;

/// Which particle blocks participate in a transport run.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CoupledMask {
    /// Electron + photon groups (lepton cascade).
    Leptons,
    /// Hadron groups only (no cross-block photon coupling).
    Hadrons,
    /// Hadron groups plus photon groups (nuclear γ and adjoint return paths).
    HadronsWithPhotons,
    /// Neutron groups plus photon groups (neutron cascade + capture γ). Refined in
    /// Phase 2 when the n→p return path is added; inert while `n_n() == 0`.
    NeutronsWithPhotons,
    /// Photon groups only: an adjoint photon that never converts. Used with a
    /// volumetric photon source ([`super::source::SkinPhotonSource`]), where the
    /// electron→photon step is carried by the source term instead of by an
    /// analog conversion.
    PhotonsOnly,
    /// Electron groups only: the electron-response pass when the photon-carried
    /// dose is taken by the photon-kerma pass instead. Without this the electron
    /// pass also follows electron→photon→electron (dose from photon-produced
    /// electrons), which is the same dose counted a second way.
    ElectronsOnly,
    /// Electron + photon groups with every lepton coupling EXCEPT
    /// bremsstrahlung: forward, an electron never emits a photon; adjoint, an
    /// adjoint photon never becomes an adjoint electron (that transposed step is
    /// bremsstrahlung). Photon → electron (photo-electric, Compton recoil, pair)
    /// stays live in both modes.
    ///
    /// The photon pass of an electron environment uses it with a volumetric
    /// photon source ([`super::source::SkinPhotonSource`]) and an ELECTRON
    /// response in the detector: adjoint electrons born in the Si convert to
    /// adjoint photons through the transposed γ→e block, so electrons a photon
    /// knocks out of the shield wall into the detector are scored, which a
    /// photon-kerma response (charged-particle equilibrium) cannot see. The
    /// bremsstrahlung step is the skin source's, so leaving it live would count
    /// the photons that photon-produced electrons radiate a second time.
    LeptonsNoBrems,
    /// Full coupled space.
    All,
}

impl CoupledMask {
    pub fn from_primary(particle: ParticleType) -> Self {
        match particle {
            ParticleType::Electron | ParticleType::Photon => Self::Leptons,
            // Neutrons couple to the full hadron sector: forward n→p secondary
            // protons (Phase-B return channel) and — decisively for the adjoint —
            // the transposed (p,xn) block, which lets an adjoint neutron born at
            // the detector up-convert to a proton and fold at the source. The
            // narrower NeutronsWithPhotons mask blocked those proton targets.
            ParticleType::Neutron => Self::HadronsWithPhotons,
            ParticleType::Proton
            | ParticleType::Alpha
            | ParticleType::Deuteron
            | ParticleType::Triton
            | ParticleType::He3
            | ParticleType::HeavyIon { .. } => Self::HadronsWithPhotons,
            ParticleType::Rustino => Self::Hadrons,
        }
    }

    pub fn allows_group(&self, m: &MultigroupMatrices, g: usize) -> bool {
        if g >= m.n_total {
            return false;
        }
        let is_photon = g >= m.n_e() && g < m.n_e() + m.n_g();
        match self {
            Self::All => true,
            Self::PhotonsOnly => is_photon,
            Self::ElectronsOnly => g < m.n_e(),
            Self::Leptons | Self::LeptonsNoBrems => g < m.n_e() + m.n_g(),
            // Proton/hadron block (and, once populated, the neutron block behind it —
            // the p→n cascade lands there): everything at or beyond the hadron base.
            Self::Hadrons => g >= m.n_e() + m.n_g(),
            Self::HadronsWithPhotons => g >= m.n_e() + m.n_g() || is_photon,
            // Neutron block + photons. While n_n() == 0 the neutron block is empty,
            // so this reduces to the photon groups only.
            Self::NeutronsWithPhotons => {
                (g >= m.neutron_base() && g < m.neutron_end()) || is_photon
            }
        }
    }
}

/// Inclusive `[lo, hi)` index range for the particle block containing `g`.
pub fn block_range(m: &MultigroupMatrices, g: usize) -> (usize, usize) {
    if g < m.n_e() {
        (0, m.n_e())
    } else if g < m.n_e() + m.n_g() {
        (m.n_e(), m.n_e() + m.n_g())
    } else if g < m.neutron_base() {
        // Proton block. When n_n() == 0 and there is no helium,
        // neutron_base() == n_total, so this spans the whole hadron region
        // exactly as before.
        (m.n_e() + m.n_g(), m.neutron_base())
    } else if g < m.neutron_end() {
        (m.neutron_base(), m.neutron_end())
    } else if g < m.he3_base() {
        (m.alpha_base(), m.he3_base())
    } else if g < m.he3_end() {
        (m.he3_base(), m.he3_end())
    } else if g < m.triton_base() {
        (m.deuteron_base(), m.triton_base())
    } else {
        (m.triton_base(), m.triton_end().max(m.n_total))
    }
}

/// Particle species for a combined-space group index.
pub fn species_of_group(m: &MultigroupMatrices, g: usize) -> ParticleType {
    if g < m.n_e() {
        ParticleType::Electron
    } else if g < m.n_e() + m.n_g() {
        ParticleType::Photon
    } else if g < m.neutron_base() {
        ParticleType::Proton
    } else if g < m.neutron_end() {
        ParticleType::Neutron
    } else if g < m.he3_base() {
        ParticleType::Alpha
    } else if g < m.he3_end() {
        ParticleType::He3
    } else if g < m.triton_base() {
        ParticleType::Deuteron
    } else {
        ParticleType::Triton
    }
}

/// The coupled block `[lo, hi)` a species is TRANSPORTED in, or `None` when
/// the library has no block for it — helium on a schema-1 library, a deuteron
/// or triton on a schema-1/2 library, any other z ≤ 2 isotope, and every
/// z > 2 ion (the 3D stack has no heavy-ion transport). Callers must refuse on
/// `None` (see [`require_species_range`]); nothing may fall back to the proton
/// block for an ion.
///
/// Only the rustino (a zero-cross-section scoring particle that shares the
/// proton block's group indices) and a neutron on a pre-neutron-block library
/// ride the proton block.
pub fn species_range(m: &MultigroupMatrices, p: ParticleType) -> Option<(usize, usize)> {
    let hadron = (m.hadron_base(), m.neutron_base());
    match p {
        ParticleType::Electron => Some((0, m.n_e())),
        ParticleType::Photon => Some((m.n_e(), m.n_e() + m.n_g())),
        ParticleType::Neutron if m.n_n() > 0 => Some((m.neutron_base(), m.neutron_end())),
        ParticleType::Neutron => Some(hadron),
        ParticleType::Alpha => (m.n_alpha() > 0).then(|| (m.alpha_base(), m.he3_base())),
        ParticleType::He3 => (m.n_he3() > 0).then(|| (m.he3_base(), m.he3_end())),
        ParticleType::Deuteron => {
            (m.n_deuteron() > 0).then(|| (m.deuteron_base(), m.triton_base()))
        }
        ParticleType::Triton => (m.n_triton() > 0).then(|| (m.triton_base(), m.triton_end())),
        ParticleType::HeavyIon { .. } => None,
        ParticleType::Proton | ParticleType::Rustino => Some(hadron),
    }
}

/// [`species_range`], or the error a run that needs it must stop with.
pub fn require_species_range(
    m: &MultigroupMatrices,
    p: ParticleType,
) -> anyhow::Result<(usize, usize)> {
    species_range(m, p).ok_or_else(|| match p {
        ParticleType::Alpha | ParticleType::He3 => anyhow::anyhow!(
            "{p} source: the multigroup library has no helium block (multigroup schema {}; \
             helium needs schema 2 or later, this binary writes {}). Rebuild it with `srtc data \
             build-multigroup --out <lib> --materials <...>` — helium is never transported as \
             protons",
            m.schema_version.max(1),
            srtc_data::types::MULTIGROUP_SCHEMA_VERSION
        ),
        ParticleType::Deuteron | ParticleType::Triton => anyhow::anyhow!(
            "{p} source: the multigroup library has no {p} block (multigroup schema {}; \
             deuterons and tritons need schema 3). Rebuild it with `srtc data build-multigroup \
             --out <lib> --materials <...>` — a {p} is never transported as a proton",
            m.schema_version.max(1)
        ),
        ParticleType::HeavyIon { z, .. } if z > 2 => anyhow::anyhow!(
            "{p} source: the 3D multigroup stack has no heavy-ion (z > 2) transport — only \
             e, γ, p, n, ³He, ⁴He, d and t have blocks, and an ion is never transported as a \
             proton. Use the 1D engine for heavy ions (`srtc run` with the ion as the source, \
             or `dose-depth-curve --hi-environment` for a GCR environment)"
        ),
        _ => anyhow::anyhow!(
            "{p}: no multigroup block for this species (only p, n, ³He, ⁴He, d and t have hadron \
             blocks)"
        ),
    })
}

/// True for the two species with a helium block (α, ³He).
pub fn is_helium(p: ParticleType) -> bool {
    matches!(p, ParticleType::Alpha | ParticleType::He3)
}

/// True for the four species with a light-ion block (α, ³He, d, t). A run
/// with any of them as a source switches the light-ion blocks on in the
/// adjoint (`MultigroupXs::with_light_ions`).
pub fn is_light_ion(p: ParticleType) -> bool {
    matches!(
        p,
        ParticleType::Alpha | ParticleType::He3 | ParticleType::Deuteron | ParticleType::Triton
    )
}

/// True for the charged hadrons the multigroup engine slows down continuously
/// (operator-split CSD on their own stopping table): protons and the four
/// light ions.
pub fn is_csd_hadron(p: ParticleType) -> bool {
    matches!(p, ParticleType::Proton) || is_light_ion(p)
}

/// True when `from` and `to` lie in the same particle block.
pub fn same_block(m: &MultigroupMatrices, from: usize, to: usize) -> bool {
    let (lo, hi) = block_range(m, from);
    to >= lo && to < hi
}

#[cfg(test)]
mod tests {
    use super::*;

    fn toy() -> MultigroupMatrices {
        MultigroupMatrices {
            n_total: 6,
            group_bounds_e: vec![1e9, 1e8, 1e7, 1e6],
            group_bounds_g: vec![1e6, 1e5, 1e4],
            group_bounds_hadron: vec![1e9, 1e8],
            ..Default::default()
        }
    }

    #[test]
    fn block_ranges_partition_groups() {
        let m = toy();
        assert_eq!(block_range(&m, 0), (0, 3));
        assert_eq!(block_range(&m, 4), (3, 5));
        assert_eq!(block_range(&m, 5), (5, 6));
    }

    #[test]
    fn lepton_mask_allows_e_and_g_only() {
        let m = toy();
        let mask = CoupledMask::Leptons;
        assert!(mask.allows_group(&m, 0));
        assert!(mask.allows_group(&m, 4));
        assert!(!mask.allows_group(&m, 5));
    }

    #[test]
    fn hadrons_with_photons_allows_gamma_not_electron() {
        let m = toy();
        let mask = CoupledMask::HadronsWithPhotons;
        assert!(!mask.allows_group(&m, 0));
        assert!(mask.allows_group(&m, 4));
        assert!(mask.allows_group(&m, 5));
        assert_eq!(CoupledMask::from_primary(ParticleType::Proton), mask);
    }

    #[test]
    fn species_of_group_labels_each_block() {
        // toy(): groups 0..2 = electron, 3..4 = photon, 5 = hadron/proton block.
        let m = toy();
        assert_eq!(species_of_group(&m, 0), ParticleType::Electron);
        assert_eq!(species_of_group(&m, 2), ParticleType::Electron);
        assert_eq!(species_of_group(&m, 3), ParticleType::Photon);
        assert_eq!(species_of_group(&m, 4), ParticleType::Photon);
        assert_eq!(species_of_group(&m, 5), ParticleType::Proton);
    }

    /// e:3, γ:2, proton:1, neutron:1 → n_total = 7; neutron_base == 6.
    fn toy_with_neutron() -> MultigroupMatrices {
        MultigroupMatrices {
            n_total: 7,
            group_bounds_e: vec![1e9, 1e8, 1e7, 1e6],
            group_bounds_g: vec![1e6, 1e5, 1e4],
            group_bounds_hadron: vec![1e9, 1e8],
            group_bounds_neutron: vec![1e7, 1e6],
            ..Default::default()
        }
    }

    #[test]
    fn neutron_block_partitions_and_labels() {
        let m = toy_with_neutron();
        assert_eq!(m.n_n(), 1);
        assert_eq!(m.neutron_base(), 6);
        assert_eq!(block_range(&m, 5), (5, 6), "proton block");
        assert_eq!(block_range(&m, 6), (6, 7), "neutron block");
        assert_eq!(species_of_group(&m, 5), ParticleType::Proton);
        assert_eq!(species_of_group(&m, 6), ParticleType::Neutron);
        // Every group belongs to exactly one block; blocks tile [0, n_total).
        let mut covered = vec![false; m.n_total];
        for g in 0..m.n_total {
            let (lo, hi) = block_range(&m, g);
            assert!(lo <= g && g < hi);
            for slot in covered.iter_mut().take(hi).skip(lo) {
                *slot = true;
            }
        }
        assert!(covered.iter().all(|&c| c), "blocks must cover all groups");
    }

    #[test]
    fn neutron_primary_mask_couples_full_hadron_sector() {
        // Neutron primaries use the full hadron-sector mask so the transposed
        // (p,xn) block (adjoint neutron → proton) and the forward n→p return
        // channel are reachable. The narrower NeutronsWithPhotons variant
        // remains available for diagnostics.
        let m = toy_with_neutron();
        assert_eq!(
            CoupledMask::from_primary(ParticleType::Neutron),
            CoupledMask::HadronsWithPhotons
        );
        let mask = CoupledMask::from_primary(ParticleType::Neutron);
        assert!(mask.allows_group(&m, 6), "neutron group");
        assert!(mask.allows_group(&m, 4), "photon group");
        assert!(
            mask.allows_group(&m, 5),
            "proton block now allowed (n→p / transposed p→n)"
        );
        assert!(!mask.allows_group(&m, 0), "electron excluded");

        // The narrow mask still behaves as documented.
        let narrow = CoupledMask::NeutronsWithPhotons;
        assert!(narrow.allows_group(&m, 6) && narrow.allows_group(&m, 4));
        assert!(!narrow.allows_group(&m, 5) && !narrow.allows_group(&m, 0));
    }

    /// e:3, γ:2, p:1, n:1, α:1, ³He:1 → n_total = 9.
    fn toy_with_helium() -> MultigroupMatrices {
        MultigroupMatrices {
            n_total: 9,
            group_bounds_alpha: vec![4e9, 4e8],
            group_bounds_he3: vec![3e9, 3e8],
            ..toy_with_neutron()
        }
    }

    #[test]
    fn helium_blocks_partition_and_label() {
        let m = toy_with_helium();
        assert_eq!(
            block_range(&m, 6),
            (6, 7),
            "neutron block ends before helium"
        );
        assert_eq!(block_range(&m, 7), (7, 8), "alpha block");
        assert_eq!(block_range(&m, 8), (8, 9), "³He block");
        assert_eq!(species_of_group(&m, 6), ParticleType::Neutron);
        assert_eq!(species_of_group(&m, 7), ParticleType::Alpha);
        assert_eq!(species_of_group(&m, 8), ParticleType::He3);
        assert_eq!(species_range(&m, ParticleType::Alpha), Some((7, 8)));
        assert_eq!(species_range(&m, ParticleType::He3), Some((8, 9)));
        assert_eq!(species_range(&m, ParticleType::Neutron), Some((6, 7)));
        assert_eq!(species_range(&m, ParticleType::Proton), Some((5, 6)));
        // The narrow neutron mask must not leak into the helium blocks.
        let narrow = CoupledMask::NeutronsWithPhotons;
        assert!(narrow.allows_group(&m, 6) && !narrow.allows_group(&m, 7));
        // An alpha primary couples to every hadron block.
        let mask = CoupledMask::from_primary(ParticleType::Alpha);
        for g in 5..9 {
            assert!(mask.allows_group(&m, g), "group {g}");
        }
    }

    /// e:3, γ:2, p:1, n:1, α:1, ³He:1, d:1, t:1 → n_total = 11.
    fn toy_schema3() -> MultigroupMatrices {
        MultigroupMatrices {
            n_total: 11,
            group_bounds_deuteron: vec![2e9, 2e8],
            group_bounds_triton: vec![3e9, 3e8],
            ..toy_with_helium()
        }
    }

    #[test]
    fn deuteron_triton_blocks_partition_and_label() {
        let m = toy_schema3();
        assert_eq!(block_range(&m, 8), (8, 9), "³He block ends before d");
        assert_eq!(block_range(&m, 9), (9, 10), "deuteron block");
        assert_eq!(block_range(&m, 10), (10, 11), "triton block");
        assert_eq!(species_of_group(&m, 8), ParticleType::He3);
        assert_eq!(species_of_group(&m, 9), ParticleType::Deuteron);
        assert_eq!(species_of_group(&m, 10), ParticleType::Triton);
        assert_eq!(species_range(&m, ParticleType::Deuteron), Some((9, 10)));
        assert_eq!(species_range(&m, ParticleType::Triton), Some((10, 11)));
        assert_eq!(species_range(&m, ParticleType::He3), Some((8, 9)));
        let mut covered = vec![false; m.n_total];
        for g in 0..m.n_total {
            let (lo, hi) = block_range(&m, g);
            assert!(lo <= g && g < hi);
            covered[lo..hi].iter_mut().for_each(|c| *c = true);
        }
        assert!(covered.iter().all(|&c| c));
        assert!(is_csd_hadron(ParticleType::Deuteron) && is_light_ion(ParticleType::Triton));
    }

    /// d / t on a schema-2 library, and every z > 2 ion on any library, are
    /// REFUSED — never placed in the proton block.
    #[test]
    fn deuteron_triton_on_old_library_and_heavy_ions_are_refused() {
        let old = toy_with_helium();
        for p in [ParticleType::Deuteron, ParticleType::Triton] {
            assert_eq!(species_range(&old, p), None);
            let err = require_species_range(&old, p).unwrap_err().to_string();
            assert!(err.contains("schema 3"), "{err}");
            assert!(err.contains("never transported as a proton"), "{err}");
        }
        let new = toy_schema3();
        for p in [
            ParticleType::HeavyIon { z: 6, a: 12 },
            ParticleType::HeavyIon { z: 26, a: 56 },
        ] {
            assert_eq!(species_range(&new, p), None);
            let err = require_species_range(&new, p).unwrap_err().to_string();
            assert!(err.contains("no heavy-ion"), "{err}");
            assert!(err.contains("1D engine"), "{err}");
        }
        assert_eq!(species_range(&new, ParticleType::Proton), Some((5, 6)));
    }

    /// A schema-1 library has no helium block, and helium is REFUSED there —
    /// not transported in the proton block.
    #[test]
    fn helium_on_a_library_without_helium_blocks_is_refused() {
        let m = toy_with_neutron();
        assert_eq!(species_range(&m, ParticleType::Alpha), None);
        assert_eq!(species_range(&m, ParticleType::He3), None);
        let err = require_species_range(&m, ParticleType::Alpha)
            .unwrap_err()
            .to_string();
        assert!(err.contains("no helium block"), "{err}");
        assert!(err.contains("build-multigroup"), "{err}");
    }

    #[test]
    fn no_neutron_block_reduces_to_three_blocks() {
        // Behavior-preserving guarantee: n_n() == 0 ⇒ neutron_base() == n_total and
        // the hadron block / species labels are identical to the pre-neutron layout.
        let m = toy();
        assert_eq!(m.n_n(), 0);
        assert_eq!(m.neutron_base(), m.n_total);
        assert_eq!(block_range(&m, 5), (5, 6));
        assert_eq!(species_of_group(&m, 5), ParticleType::Proton);
    }
}
