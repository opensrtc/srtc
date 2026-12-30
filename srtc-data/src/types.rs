//! Row types of the pointwise physics libraries (what `hdf5::write` stores and
//! `hdf5::read` returns) and the multigroup matrix container. Units are in the
//! field names: energies in MeV (total kinetic energy of the particle, also for
//! ions), mass quantities per gram, microscopic σ in barn per atom.

use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CompendiumMaterial {
    pub id: u16,
    pub name: String,
    pub slug: String,
    pub density_g_cm3: f64,
    pub atomic_mass_g_mol: f64,
    pub effective_z: f64,
    pub aliases: String,
}

/// One element of a material's composition. `weight_fraction` mixes mass
/// quantities (cm²/g); `atom_fraction` mixes per-atom σ and per-collision
/// averages.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ElementFraction {
    pub material_id: u16,
    pub element: String,
    pub z: u32,
    pub weight_fraction: f64,
    pub atom_fraction: f64,
    pub atom_density_atoms_b_cm: f64,
}

/// Total mass stopping power [MeV cm²/g] of `particle` ("proton", "alpha",
/// "electron") at kinetic energy `energy_mev`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StoppingRow {
    pub material_id: u16,
    pub particle: String,
    pub energy_mev: f64,
    pub dedx_mev_cm2_g: f64,
}

/// Electron elastic multiple-scattering transport data per material.
///
/// `transport_cm2_g` is the macroscopic elastic transport cross section per
/// unit mass, `Sigma_tr/rho = sum_i (w_i N_A / A_i) * sigma_el,i * (1 - mu_bar_i)`.
/// Multiplying by an areal density [g/cm^2] yields the number of transport mean
/// free paths, which sets the projected multiple-scattering angle used to
/// collapse the 3D electron walk onto the 1D depth axis.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ElectronScatterRow {
    pub material_id: u16,
    pub energy_mev: f64,
    pub transport_cm2_g: f64,
    pub mu_bar: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PhotonRow {
    pub material_id: u16,
    pub energy_mev: f64,
    pub photoelectric_cm2_g: f64,
    pub compton_cm2_g: f64,
    pub pair_cm2_g: f64,
    pub total_cm2_g: f64,
}

/// One point of a reaction channel's cross section: `sigma_barn` is barn per
/// atom of the material (atom-fraction mixture), at projectile kinetic energy
/// `energy_mev`. Channel names are `<projectile>_<label>_<reaction>`, e.g.
/// `proton_Al_misc`, `proton_Al_g4he`, `ion_6_12_Al_g4ion`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ReactionRow {
    pub projectile: String,
    pub target_id: u16,
    pub energy_mev: f64,
    pub channel: String,
    pub sigma_barn: f64,
}

/// A product of `channel`: nominal `multiplicity` per reaction and the
/// fraction of the projectile's kinetic energy it carries. Where an `Mf6LawRow`
/// yield curve and `Mf6SpectrumRow` spectra exist for the same (channel,
/// product), the runtime uses those instead of these nominal numbers.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProductRow {
    pub channel: String,
    pub product: String,
    pub multiplicity: f64,
    pub energy_fraction: f64,
}

/// One point of a product's energy-dependent yield curve: `value` products per
/// reaction at projectile kinetic energy `energy_mev`. `law` records the
/// source law (7 for the evaluated and Geant4-table rows).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Mf6LawRow {
    pub channel: String,
    pub product: String,
    pub law: u8,
    pub energy_mev: f64,
    pub value: f64,
}

/// One point of an angle-integrated MF6 LAW=7 emission spectrum: the secondary
/// emission density at `secondary_mev` for a product born from `channel` at
/// incident energy `incident_mev`. `density` is per MeV for evaluated and
/// `_g4he` channels; for `_g4ion` channels `secondary_mev` holds the velocity
/// ratio x = (E'/A')/(E/A) and `density` is dN/dx (see `crate::ion_frag`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Mf6SpectrumRow {
    pub channel: String,
    pub product: String,
    pub incident_mev: f64,
    pub secondary_mev: f64,
    pub density: f64,
}

/// Contents of `fragmentation.h5`. Placeholder only — see
/// `synthesize::build_fragmentation_models`; no transport code reads it.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct FragmentationModel {
    pub name: String,
    pub projectile_z: Vec<u8>,
    pub projectile_a: Vec<u16>,
    pub target_z: Vec<u8>,
    pub target_a: Vec<u16>,
    pub energy_per_nucleon_mev: Vec<f64>,
    pub fragment_yield: Vec<f64>,
    pub energy_fraction: Vec<f64>,
    pub fragment_z: Vec<u8>,
    pub fragment_a: Vec<u16>,
}

/// Schema version of `multigroup_coupled.h5` this code writes (root attribute
/// `schema_version`). A file without the attribute is version 1.
///
/// * 1 — electron | photon | proton | neutron blocks.
/// * 2 — adds the helium blocks, ⁴He then ³He, after the neutron block
///   (`group_bounds_alpha`, `group_bounds_he3`). A version-1 library still
///   loads (`n_alpha() == n_he3() == 0`), and helium sources are refused
///   against it rather than transported as protons.
/// * 3 — adds the deuteron and triton blocks after ³He (`group_bounds_deuteron`,
///   `group_bounds_triton`), the per-group local nuclear deposit
///   `nuclear_local_mev` of the light-ion blocks, and proton → α / ³He / d / t
///   production columns. A version-1 or -2 library still loads, with
///   `n_deuteron() == n_triton() == 0` and no local deposit; d / t sources are
///   refused against it, never transported as protons.
pub const MULTIGROUP_SCHEMA_VERSION: u32 = 3;

/// Coupled multigroup forward + adjoint transfer matrices for one material.
///
/// The combined coupled group space concatenates electron, photon, hadron
/// (proton), neutron, alpha (⁴He), ³He, deuteron and triton groups (see
/// `multigroup::matrices`). Transfer matrices are stored flattened in row-major
/// `[l][from][to]` order with
/// `n_total = n_e + n_g + n_h + n_n + n_alpha + n_he3 + n_deuteron + n_triton` columns
/// per moment so the struct stays free of an `ndarray` dependency and remains
/// `serde`-friendly. Group boundaries are stored high -> low (group 0 is the
/// fast group), with `len = n_groups + 1` per particle, always in the
/// particle's TOTAL kinetic energy [eV] (light ions too: their meshes are the
/// proton mesh read per nucleon, i.e. A × the proton bounds).
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct MultigroupMatrices {
    pub material_id: u16,
    pub l_max: usize,
    pub n_total: usize,
    pub group_bounds_e: Vec<f64>,
    pub group_bounds_g: Vec<f64>,
    pub group_bounds_hadron: Vec<f64>,
    /// Neutron-block group boundaries, appended **after** the hadron/proton block.
    /// Empty until the neutron block is populated (Phase 1b); absent in legacy
    /// libraries → `n_n() == 0` and the combined layout is byte-identical.
    #[serde(default)]
    pub group_bounds_neutron: Vec<f64>,
    /// Alpha (⁴He) block boundaries [eV, total kinetic energy], after the
    /// neutron block. Empty in schema-1 libraries.
    #[serde(default)]
    pub group_bounds_alpha: Vec<f64>,
    /// ³He block boundaries [eV, total kinetic energy], after the alpha block.
    /// Empty in schema-1 libraries.
    #[serde(default)]
    pub group_bounds_he3: Vec<f64>,
    /// Deuteron block boundaries [eV, total kinetic energy], after ³He. Empty in
    /// schema-1/2 libraries.
    #[serde(default)]
    pub group_bounds_deuteron: Vec<f64>,
    /// Triton block boundaries [eV, total kinetic energy], after the deuteron
    /// block. Empty in schema-1/2 libraries.
    #[serde(default)]
    pub group_bounds_triton: Vec<f64>,
    /// `multigroup_coupled.h5` schema the matrices were read from (1 when the
    /// file predates the attribute). See [`MULTIGROUP_SCHEMA_VERSION`].
    #[serde(default)]
    pub schema_version: u32,
    /// Flattened forward transfer `t_forward[l][from][to]`.
    pub t_forward: Vec<f64>,
    /// Flattened adjoint transfer (per-moment transpose of `t_forward`).
    pub t_adjoint: Vec<f64>,
    /// Per-group total cross section over the combined coupled space.
    pub sigma_total: Vec<f64>,
    /// Per-group transport-corrected cross section.
    pub sigma_transport: Vec<f64>,
    /// Positron-annihilation photon production [cm²/g], one entry per PHOTON
    /// group (local index, length `n_g`): `2·Σ_pair(g)` — two 0.511 MeV photons,
    /// isotropic, at the vertex of every pair (or triplet) event.
    ///
    /// Deliberately NOT part of `t_forward`/`t_adjoint`: the tracker draws a
    /// photon's outgoing group from the same-block row after weighting the
    /// primary by `σ_s/σ_t` (Compton only), so photons placed in that row would
    /// be sampled at Compton's weight. The tracker banks these as their own
    /// expected-value secondaries instead (`MultigroupXs::annihilation_*`), and
    /// the like-particle scatter budget stays scatter-only. Library format 2;
    /// empty for a format-1 (pre-2026-11-28) library, which then emits none.
    #[serde(default)]
    pub annihilation_gamma: Vec<f64>,
    /// Energy [MeV] a nuclear reaction of an incident particle in each coupled
    /// group deposits AT THE REACTION SITE (length `n_total`, schema 3): the
    /// kinetic energy of the z > 2 fragments and slow target remnants the light-
    /// ion blocks (α, ³He, d, t) have no block for — Geant4 ion tables'
    /// `slow_remnant_energy_mev`. Zero outside those blocks. Empty for a
    /// schema-1/2 library, which deposits none (the energy left the problem).
    #[serde(default)]
    pub nuclear_local_mev: Vec<f64>,
    /// Protons that nuclear reactions leave close to the incident energy
    /// [cm²/g]: four numbers per HADRON group, the production into the group
    /// itself and its first moment (times the mean cosine), then the same two
    /// for the next group down. Both are part of `t_forward`, where they share
    /// an element with elastic scattering and with continuous slowing down,
    /// which the tracker applies along the path and not at collisions; this
    /// tells it how much of each element is a reaction. Empty for a library
    /// built before 2026-12-30, whose tracker leaves those reactions out.
    #[serde(default)]
    pub proton_near: Vec<f64>,
    /// Atomic binding energy photoelectric absorption leaves at the absorption
    /// site [MeV·cm²/g], one entry per PHOTON group (local index, length
    /// `n_g`): `Σ_pe(g) · ⟨E_binding⟩`, the mean taken over the subshells that
    /// absorb in the group. The photo-electron in `t_forward` carries the
    /// photon energy less that binding energy, and the fluorescence photons
    /// (`fluorescence_gamma`) take their share of it away; Auger electrons are
    /// not transported, so the forward tracker deposits this where the
    /// photon collided. Empty for a library built before 2026-12-20, whose
    /// photo-electrons carry the full photon energy.
    #[serde(default)]
    pub photoelectric_binding: Vec<f64>,
    /// Fluorescence photons after photoelectric absorption, as flattened
    /// triplets `(absorbing photon group, outgoing photon group, production
    /// [cm²/g])` in local group indices, ordered by absorbing group. Isotropic,
    /// at the absorption site; the energy they carry is already out of
    /// `photoelectric_binding`. Separate from `t_forward` like
    /// `annihilation_gamma`. Empty for a library built before 2026-12-29, which
    /// deposits the whole binding energy on the spot.
    #[serde(default)]
    pub fluorescence_gamma: Vec<f64>,
    /// σ_t inside each neutron group relative to the group's own value:
    /// `n_n × NEUTRON_FINE_BINS`, equal lethargy bins from the group's lower
    /// edge up. The mean of `1/r` over a group is 1, so an infinite medium keeps
    /// its self-shielded flux; what the ratios add is streaming through the
    /// windows between resonances (issue #31). Empty for a library built before
    /// 2026-12-29 or without neutrons: flights then use the group value.
    #[serde(default)]
    pub neutron_fine_total: Vec<f64>,
}

/// Lethargy bins per neutron group in `neutron_fine_total`. At 50 groups a
/// decade one bin is 0.07% of the energy (17 eV in iron's 24 keV window).
pub const NEUTRON_FINE_BINS: usize = 64;

/// Current `multigroup_coupled.h5` format: 2 adds the per-material
/// `annihilation_gamma` dataset (positron annihilation photon production); 3
/// stops storing `adjoint/T_coupled`, which the reader derives as the transpose
/// of `forward/T_coupled` (see `hdf5::multigroup`).
pub const MULTIGROUP_FORMAT_VERSION: u32 = 3;

impl MultigroupMatrices {
    /// True when this material carries the annihilation-photon production term
    /// (format ≥ 2). A library built before it has photon groups but no term.
    pub fn has_annihilation(&self) -> bool {
        self.n_g() == 0 || self.annihilation_gamma.len() == self.n_g()
    }

    /// Annihilation-photon production [cm²/g] for local photon group `g`
    /// (0 for a legacy library or out of range).
    pub fn annihilation_production(&self, g: usize) -> f64 {
        self.annihilation_gamma.get(g).copied().unwrap_or(0.0)
    }

    pub fn n_e(&self) -> usize {
        self.group_bounds_e.len().saturating_sub(1)
    }
    pub fn n_g(&self) -> usize {
        self.group_bounds_g.len().saturating_sub(1)
    }
    pub fn n_h(&self) -> usize {
        self.group_bounds_hadron.len().saturating_sub(1)
    }
    /// Number of neutron groups (0 for legacy libraries without a neutron block).
    pub fn n_n(&self) -> usize {
        self.group_bounds_neutron.len().saturating_sub(1)
    }
    /// Number of alpha (⁴He) groups (0 for schema-1 libraries).
    pub fn n_alpha(&self) -> usize {
        self.group_bounds_alpha.len().saturating_sub(1)
    }
    /// Number of ³He groups (0 for schema-1 libraries).
    pub fn n_he3(&self) -> usize {
        self.group_bounds_he3.len().saturating_sub(1)
    }
    /// True when the library carries the helium blocks (schema ≥ 2).
    pub fn has_helium(&self) -> bool {
        self.n_alpha() > 0 && self.n_he3() > 0
    }
    /// Number of deuteron groups (0 for schema-1/2 libraries).
    pub fn n_deuteron(&self) -> usize {
        self.group_bounds_deuteron.len().saturating_sub(1)
    }
    /// Number of triton groups (0 for schema-1/2 libraries).
    pub fn n_triton(&self) -> usize {
        self.group_bounds_triton.len().saturating_sub(1)
    }
    /// True when the library carries the deuteron and triton blocks (schema ≥ 3).
    pub fn has_hydrogen_ions(&self) -> bool {
        self.n_deuteron() > 0 && self.n_triton() > 0
    }
    /// Local nuclear deposit [MeV per reaction] of coupled group `g` (0 for a
    /// schema-1/2 library or outside the light-ion blocks).
    pub fn nuclear_local(&self, g: usize) -> f64 {
        self.nuclear_local_mev.get(g).copied().unwrap_or(0.0)
    }
    /// `proton_near` of coupled group `g`: production and first moment into
    /// `g` itself, then into `g + 1`. Zero outside the proton block.
    pub fn proton_near(&self, g: usize) -> [f64; 4] {
        g.checked_sub(self.hadron_base())
            .and_then(|k| self.proton_near.get(4 * k..4 * k + 4))
            .map_or([0.0; 4], |v| [v[0], v[1], v[2], v[3]])
    }
    /// Binding energy photoelectric absorption leaves on the spot [MeV·cm²/g]
    /// for local photon group `g` (0 for an older library or out of range).
    pub fn photoelectric_binding(&self, g: usize) -> f64 {
        self.photoelectric_binding.get(g).copied().unwrap_or(0.0)
    }

    #[inline]
    fn flat_index(&self, l: usize, from: usize, to: usize) -> usize {
        (l * self.n_total + from) * self.n_total + to
    }

    #[inline]
    pub fn forward(&self, l: usize, from: usize, to: usize) -> f64 {
        self.t_forward[self.flat_index(l, from, to)]
    }

    #[inline]
    pub fn adjoint(&self, l: usize, from: usize, to: usize) -> f64 {
        self.t_adjoint[self.flat_index(l, from, to)]
    }

    /// Index of the first electron group in the combined space.
    pub fn electron_base(&self) -> usize {
        0
    }
    /// Index of the first photon group in the combined space.
    pub fn photon_base(&self) -> usize {
        self.n_e()
    }
    /// Index of the first hadron (proton) group in the combined space.
    pub fn hadron_base(&self) -> usize {
        self.n_e() + self.n_g()
    }
    /// Index of the first neutron group in the combined space. Equals `n_total`
    /// when there is no neutron block (`n_n() == 0`).
    pub fn neutron_base(&self) -> usize {
        self.n_e() + self.n_g() + self.n_h()
    }
    /// One past the last neutron group — equals `n_total` in a schema-1
    /// library. Use this, not `n_total`, as the end of the neutron block.
    pub fn neutron_end(&self) -> usize {
        self.neutron_base() + self.n_n()
    }
    /// Index of the first alpha group (equals `neutron_end()`; with no helium
    /// blocks the alpha block is empty there).
    pub fn alpha_base(&self) -> usize {
        self.neutron_end()
    }
    /// Index of the first ³He group.
    pub fn he3_base(&self) -> usize {
        self.alpha_base() + self.n_alpha()
    }
    /// One past the last ³He group.
    pub fn he3_end(&self) -> usize {
        self.he3_base() + self.n_he3()
    }
    /// Index of the first deuteron group (equals `he3_end()`; empty block there
    /// in a schema-1/2 library).
    pub fn deuteron_base(&self) -> usize {
        self.he3_end()
    }
    /// Index of the first triton group.
    pub fn triton_base(&self) -> usize {
        self.deuteron_base() + self.n_deuteron()
    }
    /// One past the last triton group (= `n_total` in a schema-3 library).
    pub fn triton_end(&self) -> usize {
        self.triton_base() + self.n_triton()
    }

    /// Representative (geometric-midpoint) energy in eV for every group in the
    /// combined coupled space, ordered electrons, photons, hadrons, neutrons,
    /// alphas, ³He, deuterons, tritons (each in its particle's total kinetic
    /// energy).
    ///
    /// Because every physical transfer (Compton, bremsstrahlung, slowing-down,
    /// pair, photoelectric) moves strictly to lower energy, ordering groups by
    /// this energy yields a triangular coupled operator: descending energy for
    /// the forward problem, ascending for the adjoint.
    pub fn group_energies(&self) -> Vec<f64> {
        let mid = |bounds: &[f64], i: usize| (bounds[i] * bounds[i + 1]).sqrt();
        let mut e = Vec::with_capacity(self.n_total);
        for i in 0..self.n_e() {
            e.push(mid(&self.group_bounds_e, i));
        }
        for i in 0..self.n_g() {
            e.push(mid(&self.group_bounds_g, i));
        }
        for i in 0..self.n_h() {
            e.push(mid(&self.group_bounds_hadron, i));
        }
        for i in 0..self.n_n() {
            e.push(mid(&self.group_bounds_neutron, i));
        }
        for i in 0..self.n_alpha() {
            e.push(mid(&self.group_bounds_alpha, i));
        }
        for i in 0..self.n_he3() {
            e.push(mid(&self.group_bounds_he3, i));
        }
        for i in 0..self.n_deuteron() {
            e.push(mid(&self.group_bounds_deuteron, i));
        }
        for i in 0..self.n_triton() {
            e.push(mid(&self.group_bounds_triton, i));
        }
        e
    }
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct PhysicsBundle {
    pub materials: Vec<CompendiumMaterial>,
    pub elements: Vec<ElementFraction>,
    pub stopping: Vec<StoppingRow>,
    pub photons: Vec<PhotonRow>,
    pub electron_scatter: Vec<ElectronScatterRow>,
    pub reactions: Vec<ReactionRow>,
    pub products: Vec<ProductRow>,
    pub mf6: Vec<Mf6LawRow>,
    #[serde(default)]
    pub mf6_spectra: Vec<Mf6SpectrumRow>,
    pub fragmentation: Vec<FragmentationModel>,
}
