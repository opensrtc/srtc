//! Coupled multigroup transfer-matrix assembly, transport correction, adjoint
//! construction, and self-consistency verification.
//!
//! The combined coupled group space concatenates, in order:
//!   1. electron groups   `[0, n_e)`
//!   2. photon groups     `[n_e, n_e + n_g)`
//!   3. hadron groups     `[n_e + n_g, n_e + n_g + n_h)`
//!   4. neutron groups    `[.., + n_n)`
//!   5. alpha (⁴He)       `[.., + n_a)`
//!   6. ³He               `[.., + n_h3)`
//!   7. deuteron          `[.., + n_d)`
//!   8. triton            `[.., + n_t)`
//!
//! The light-ion blocks (helium: schema 2; deuteron, triton: schema 3) carry
//! their own continuous slowing down (the ASTAR alpha curve for helium, ³He at
//! equal velocity; the PSTAR proton curve at equal E/A for d and t) and
//! nuclear removal with production into the p / n / α / ³He / d / t / γ
//! blocks from the Geant4 ion tables (`data/reference/ion_frag`) — see
//! [`IonBlock`] and `multigroup::helium`. Schema 3 also adds proton → α / ³He /
//! d / t production (JENDL-5 proton MF6 MT5 below 200 MeV, the Geant4
//! `hadron_he` tables above) and the light ions' local nuclear deposit.
//!
//! Forward transfer is stored as `t_forward[l][from][to] = Sigma_{s,l}(from->to)`
//! so that the in-scatter source for an outgoing group `to` is
//! `sum_{from} t_forward[l][from][to] * phi_l[from]`.
//!
//! The adjoint is the per-moment transpose of the forward matrix, which also
//! swaps the off-diagonal electron<->photon coupling blocks (brems vs.
//! Compton/pair/photoelectric), as required.

use ndarray::Array3;

use crate::multigroup::groups::GroupStructure;
use crate::multigroup::kernels::{self, KernelEmission};

/// Per-moment group-to-group transfer matrix.
#[derive(Debug, Clone)]
pub struct TransferMatrix {
    pub l_max: usize,
    pub n_groups: usize,
    /// `data[[l, from, to]]`.
    pub data: Array3<f64>,
}

impl TransferMatrix {
    pub fn zeros(l_max: usize, n_groups: usize) -> Self {
        Self {
            l_max,
            n_groups,
            data: Array3::zeros((l_max + 1, n_groups, n_groups)),
        }
    }

    #[inline]
    pub fn add(&mut self, l: usize, from: usize, to: usize, value: f64) {
        self.data[[l, from, to]] += value;
    }

    #[inline]
    pub fn get(&self, l: usize, from: usize, to: usize) -> f64 {
        self.data[[l, from, to]]
    }

    /// Sum over outgoing groups of moment `l` for a given `from` group.
    pub fn out_sum(&self, l: usize, from: usize) -> f64 {
        (0..self.n_groups).map(|to| self.data[[l, from, to]]).sum()
    }

    /// Per-moment transpose: `out[l][a][b] = self[l][b][a]`.
    pub fn transpose(&self) -> TransferMatrix {
        let mut out = TransferMatrix::zeros(self.l_max, self.n_groups);
        for l in 0..=self.l_max {
            for a in 0..self.n_groups {
                for b in 0..self.n_groups {
                    out.data[[l, a, b]] = self.data[[l, b, a]];
                }
            }
        }
        out
    }
}

/// Index layout of the combined coupled group space.
#[derive(Debug, Clone, Copy)]
pub struct CoupledLayout {
    pub n_e: usize,
    pub n_g: usize,
    pub n_h: usize,
    /// Neutron groups, appended after the hadron/proton block. 0 until Phase 1b.
    pub n_n: usize,
    /// Alpha (⁴He) groups, after the neutron block. 0 without helium blocks.
    pub n_a: usize,
    /// ³He groups, after the alpha block. 0 without helium blocks.
    pub n_h3: usize,
    /// Deuteron groups, after ³He. 0 without the schema-3 blocks.
    pub n_d: usize,
    /// Triton groups, after the deuteron block. 0 without the schema-3 blocks.
    pub n_t: usize,
}

impl CoupledLayout {
    pub fn total(&self) -> usize {
        self.n_e + self.n_g + self.n_h + self.n_n + self.n_a + self.n_h3 + self.n_d + self.n_t
    }
    pub fn deuteron(&self, g: usize) -> usize {
        self.he3(self.n_h3) + g
    }
    pub fn triton(&self, g: usize) -> usize {
        self.deuteron(self.n_d) + g
    }
    pub fn alpha(&self, g: usize) -> usize {
        self.n_e + self.n_g + self.n_h + self.n_n + g
    }
    pub fn he3(&self, g: usize) -> usize {
        self.n_e + self.n_g + self.n_h + self.n_n + self.n_a + g
    }
    pub fn electron(&self, g: usize) -> usize {
        g
    }
    pub fn photon(&self, g: usize) -> usize {
        self.n_e + g
    }
    pub fn hadron(&self, g: usize) -> usize {
        self.n_e + self.n_g + g
    }
    pub fn neutron(&self, g: usize) -> usize {
        self.n_e + self.n_g + self.n_h + g
    }
}

/// Group-collapsed electron interaction cross sections (macroscopic, cm^2/g).
#[derive(Debug, Clone)]
pub struct ElectronGroupXS {
    pub elastic: Vec<f64>,
    pub mu_bar: Vec<f64>,
    pub bremsstrahlung: Vec<f64>,
    /// Continuous slowing-down "catastrophic" downscatter to the next group.
    pub slowdown: Vec<f64>,
    /// σ-weight-mixed bremsstrahlung photon spectra in REDUCED energy space:
    /// per incident electron energy [eV], `(y = E_γ/E, q(y))` with q the
    /// normalized density in y — from the evaluation's MF26 MT527
    /// (Seltzer–Berger-derived) tables. Empty ⇒ the analytic
    /// `brems_shape_factor` fallback is used.
    pub brems_spectra_y: Vec<(f64, Vec<(f64, f64)>)>,
}

/// Group-collapsed photon interaction cross sections (macroscopic, cm^2/g).
#[derive(Debug, Clone)]
pub struct PhotonGroupXS {
    pub compton: Vec<f64>,
    pub pair: Vec<f64>,
    pub photoelectric: Vec<f64>,
    /// Per photon group, the photoelectrons a photoelectric absorption frees:
    /// `(electron energy [eV], share of the group's photoelectric σ)`, one entry
    /// per atomic subshell that absorbs in the group, the electron energy being
    /// the absorption-weighted mean of `E − E_binding` over the group. An empty
    /// list (no subshell data) means one electron at the full photon energy.
    pub photoelectrons: Vec<Vec<(f64, f64)>>,
    /// Per photon group, the mean binding energy [eV] of the subshells that
    /// absorb in it — what a photoelectric absorption leaves behind. Empty, or
    /// zero, where there is no subshell data.
    pub photoelectric_binding_ev: Vec<f64>,
    /// Per photon group, the fluorescence photons its photoelectric
    /// absorptions lead to: `(outgoing photon group, production [cm²/g])`.
    /// Empty where there is no subshell data.
    pub fluorescence: Vec<Vec<(usize, f64)>>,
}

/// Group-collapsed coarse hadron cross sections (macroscopic, cm^2/g).
///
/// Phase-1 hadrons are treated as a single coarse species (isotropic + P1).
#[derive(Debug, Clone, Default)]
pub struct HadronGroupXS {
    pub elastic: Vec<f64>,
    pub mu_bar: Vec<f64>,
    pub inelastic: Vec<f64>,
    /// CSDA ionization downscatter [cm²/g] = S(E)/ΔE per group.
    /// Dominates nuclear XS by ~100× at proton energies < 100 MeV.
    pub csda: Vec<f64>,
    /// Radiative capture (n,γ) [cm²/g] (ENDF MT102). Absorption: removes the
    /// neutron and emits the capture-γ cascade. Empty ⇒ no capture channel.
    pub capture: Vec<f64>,
    /// Neutrons: σ_t inside each group relative to its group value
    /// ([`crate::types::MultigroupMatrices::neutron_fine_total`]). Empty for the
    /// charged projectiles.
    pub fine_total: Vec<f64>,
}

/// Fully-assembled coupled forward + adjoint matrices for one material.
#[derive(Debug, Clone)]
pub struct CoupledMatrices {
    pub material_id: u16,
    pub l_max: usize,
    pub layout: CoupledLayout,
    pub group_bounds_e: Vec<f64>,
    pub group_bounds_g: Vec<f64>,
    pub group_bounds_hadron: Vec<f64>,
    /// Neutron-block boundaries, appended after the hadron/proton block. Empty
    /// until the neutron block is populated (Phase 1b).
    pub group_bounds_neutron: Vec<f64>,
    /// Alpha / ³He block boundaries [eV, total kinetic energy]; empty without
    /// helium blocks.
    pub group_bounds_alpha: Vec<f64>,
    pub group_bounds_he3: Vec<f64>,
    /// Deuteron / triton block boundaries; empty without the schema-3 blocks.
    pub group_bounds_deuteron: Vec<f64>,
    pub group_bounds_triton: Vec<f64>,
    /// Local nuclear deposit [MeV per reaction] per coupled group (see
    /// [`crate::types::MultigroupMatrices::nuclear_local_mev`]).
    pub nuclear_local_mev: Vec<f64>,
    /// Protons that reactions leave in the incident group and the next one
    /// ([`crate::types::MultigroupMatrices::proton_near`]).
    pub proton_near: Vec<f64>,
    pub t_forward: TransferMatrix,
    pub t_adjoint: TransferMatrix,
    pub sigma_total: Vec<f64>,
    pub sigma_transport: Vec<f64>,
    /// Like-particle scattering cross section per group (bounds the same-block
    /// l=0 out-scatter; cross-particle production is excluded).
    pub sigma_scatter: Vec<f64>,
    /// Positron-annihilation photon production `2·Σ_pair` [cm²/g] per photon
    /// group (local index). Kept out of `t_forward`: see
    /// [`crate::types::MultigroupMatrices::annihilation_gamma`].
    pub annihilation_gamma: Vec<f64>,
    /// Binding energy photoelectric absorption leaves at the site [MeV·cm²/g],
    /// one entry per photon group
    /// ([`crate::types::MultigroupMatrices::photoelectric_binding`]).
    pub photoelectric_binding: Vec<f64>,
    /// Fluorescence production ([`crate::types::MultigroupMatrices::fluorescence_gamma`]).
    pub fluorescence_gamma: Vec<f64>,
    /// Resonance structure inside the neutron groups
    /// ([`crate::types::MultigroupMatrices::neutron_fine_total`]).
    pub neutron_fine_total: Vec<f64>,
}

impl CoupledMatrices {
    /// Flatten into the serializable [`crate::types::MultigroupMatrices`].
    pub fn to_multigroup(&self) -> crate::types::MultigroupMatrices {
        let n = self.layout.total();
        let flatten = |t: &TransferMatrix| -> Vec<f64> {
            let mut out = vec![0.0; (self.l_max + 1) * n * n];
            for l in 0..=self.l_max {
                for from in 0..n {
                    for to in 0..n {
                        out[(l * n + from) * n + to] = t.get(l, from, to);
                    }
                }
            }
            out
        };
        crate::types::MultigroupMatrices {
            material_id: self.material_id,
            l_max: self.l_max,
            n_total: n,
            group_bounds_e: self.group_bounds_e.clone(),
            group_bounds_g: self.group_bounds_g.clone(),
            group_bounds_hadron: self.group_bounds_hadron.clone(),
            group_bounds_neutron: self.group_bounds_neutron.clone(),
            group_bounds_alpha: self.group_bounds_alpha.clone(),
            group_bounds_he3: self.group_bounds_he3.clone(),
            group_bounds_deuteron: self.group_bounds_deuteron.clone(),
            group_bounds_triton: self.group_bounds_triton.clone(),
            schema_version: crate::types::MULTIGROUP_SCHEMA_VERSION,
            t_forward: flatten(&self.t_forward),
            t_adjoint: flatten(&self.t_adjoint),
            sigma_total: self.sigma_total.clone(),
            sigma_transport: self.sigma_transport.clone(),
            annihilation_gamma: self.annihilation_gamma.clone(),
            nuclear_local_mev: self.nuclear_local_mev.clone(),
            proton_near: self.proton_near.clone(),
            photoelectric_binding: self.photoelectric_binding.clone(),
            fluorescence_gamma: self.fluorescence_gamma.clone(),
            neutron_fine_total: self.neutron_fine_total.clone(),
        }
    }
}

/// Number of angle nodes used when integrating differential kernels.
const KERNEL_MU_NODES: usize = 32;
/// Number of photon-energy nodes for the bremsstrahlung spectrum. 96 log
/// nodes over 1 keV–10 MeV gives ~24 nodes/decade, so the dose-carrying
/// >1 MeV hard tail is resolved by ~20 nodes (24 nodes left it with ~4 —
/// visible as a soft bias in the exit-γ >1 MeV fraction).
const BREMS_K_NODES: usize = 96;

/// Rebuild-bisection diagnostics (shallow-electron drift re-attribution,
/// docs/ADJOINT_FIX_STRATEGY.md): env overrides read at build-tool runtime.
/// `SRTC_BUILD_BREMS_K_NODES=<n>` reverts the Phase-3f node count;
/// `SRTC_BUILD_BREMS_FY=1` forces the analytic f(y) kernel (ignoring the
/// Phase-3e tabulated SB spectra). Production builds leave both unset.
fn brems_k_nodes() -> usize {
    static N: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *N.get_or_init(|| {
        std::env::var("SRTC_BUILD_BREMS_K_NODES")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(BREMS_K_NODES)
    })
}

fn force_fy_kernel() -> bool {
    static F: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *F.get_or_init(|| {
        std::env::var("SRTC_BUILD_BREMS_FY")
            .map(|v| v == "1")
            .unwrap_or(false)
    })
}

/// Assemble the coupled forward matrix, transport correction, and adjoint.
/// Neutron block inputs for [`build_coupled`]: the neutron group mesh, its
/// cross sections (elastic + inelastic, `csda` must be empty/zero — neutrons are
/// neutral), and the material-effective log-decrement ξ that sets the elastic
/// downscatter rate. Pass `None` for the pre-neutron-block (`n_n = 0`) layout.
pub struct NeutronBlock<'a> {
    pub gs_n: &'a GroupStructure,
    pub n_xs: &'a HadronGroupXS,
    pub xi: f64,
    /// Neutron→proton (n,p)/(n,xp) RETURN production tables (Phase-2
    /// completion): cross-block source from the neutron block into the hadron
    /// block. `None` leaves the return path absent (pre-2026-07 libraries).
    pub np: Option<&'a crate::multigroup::mixing::PnProduction>,
    /// Proton→neutron (p,xn) production tables. `None` leaves the neutron block
    /// unsourced (Phase 1b); `Some` adds the cross-block source (Phase 2).
    pub pn: Option<&'a crate::multigroup::mixing::PnProduction>,
    /// Proton→proton (p,xp) secondary production. With it, a proton non-elastic
    /// reaction REMOVES the incident proton and emits these; `None` keeps the
    /// legacy one-group downscatter (the incident proton survives), which only
    /// the unit-test fixtures still build.
    pub pp: Option<&'a crate::multigroup::mixing::PnProduction>,
    /// Neutron→photon prompt de-excitation γ production (MF6 MT5 ZAP=0). This is
    /// the NONELASTIC γ cascade, distinct from — and additive to — the (n,γ)
    /// radiative-capture line handled from MT102 below. `None` leaves only the
    /// capture line, which is what pre-2026-08 libraries had.
    pub ng: Option<&'a crate::multigroup::mixing::HadronPhotonProduction>,
    /// Neutron→neutron (n,xn) multiplicity ν and emission spectrum (MF6 MT5
    /// ZAP=1). `None` keeps the legacy behaviour: exactly one neutron out per
    /// nonelastic reaction, into the next group down.
    pub nn: Option<&'a crate::multigroup::mixing::HadronPhotonProduction>,
    /// Elastic, non-elastic and n→p secondaries collapsed from the evaluated
    /// reaction channels (`crate::multigroup::neutron_channels`). For every
    /// group it covers these REPLACE the ξ elastic split, the one-group-down
    /// non-elastic shape, the ν ≥ 1 floor and the `np` table; `None` (the
    /// unit-test fixtures) keeps the legacy shapes.
    pub channels: Option<&'a crate::multigroup::neutron_channels::NeutronChannelShapes>,
}

/// One light-ion species' block inputs for [`build_coupled`] (built by
/// `multigroup::helium::ion_block_data`).
///
/// The mesh is in the ion's TOTAL kinetic energy (the proton mesh read per
/// nucleon). `xs.inelastic` is the nuclear (inelastic) removal and `xs.csda`
/// the CSDA neighbour element `S/ΔE`; `xs.elastic` is empty (the ion tables
/// carry no nuclear elastic; Coulomb multiple scattering is applied by the
/// tracker as a continuous Highland deflection, not through the matrix). Each
/// `to_*` table gives, per incident group, the product multiplicity per
/// inelastic reaction and its emission over the target block's groups — the
/// [`crate::multigroup::mixing::PnProduction`] shape the proton block uses. A
/// reaction REMOVES the incident ion; a surviving projectile is one of its
/// own-species products. `local_mev[g]` is the energy per reaction of the
/// fragments with no block (z > 2 and slow target remnants), deposited at the
/// reaction site by the forward tracker.
pub struct IonBlock<'a> {
    pub gs: &'a GroupStructure,
    pub xs: &'a HadronGroupXS,
    pub to_proton: Option<&'a crate::multigroup::mixing::PnProduction>,
    pub to_neutron: Option<&'a crate::multigroup::mixing::PnProduction>,
    pub to_alpha: Option<&'a crate::multigroup::mixing::PnProduction>,
    pub to_he3: Option<&'a crate::multigroup::mixing::PnProduction>,
    pub to_deuteron: Option<&'a crate::multigroup::mixing::PnProduction>,
    pub to_triton: Option<&'a crate::multigroup::mixing::PnProduction>,
    pub to_photon: Option<&'a crate::multigroup::mixing::HadronPhotonProduction>,
    pub local_mev: Option<&'a [f64]>,
}

/// Proton → light-ion production (schema 3): per PROTON group, the α / ³He /
/// d / t multiplicity per non-elastic reaction and its emission over the
/// ion's block. Cross-block production: the proton non-elastic removal is
/// already in `sigma_total`, so these add columns and nothing else.
pub struct ProtonIonProduction<'a> {
    pub to_alpha: Option<&'a crate::multigroup::mixing::PnProduction>,
    pub to_he3: Option<&'a crate::multigroup::mixing::PnProduction>,
    pub to_deuteron: Option<&'a crate::multigroup::mixing::PnProduction>,
    pub to_triton: Option<&'a crate::multigroup::mixing::PnProduction>,
}

/// The light-ion blocks, ⁴He, ³He, then (schema 3) d and t. `None` in
/// [`build_coupled`] gives the schema-1 layout (no light-ion groups);
/// `deuteron = triton = None` the schema-2 one.
pub struct HeliumBlocks<'a> {
    pub alpha: IonBlock<'a>,
    pub he3: IonBlock<'a>,
    pub deuteron: Option<IonBlock<'a>>,
    pub triton: Option<IonBlock<'a>>,
    pub from_proton: Option<ProtonIonProduction<'a>>,
    /// Neutron → light-ion production, per NEUTRON group and per neutron
    /// non-elastic reaction (`multigroup::helium::neutron_light_ion_production`).
    /// `None` (libraries before 2026-12-28) leaves a neutron's d / t / ³He / α
    /// out of the operator.
    pub from_neutron: Option<ProtonIonProduction<'a>>,
}

/// Deposit one production-table row: `from` → every group of the target block
/// at `base`, magnitude `sigma × y(g_in)`, spread by the emission row, each
/// transfer carrying the row's mean emission cosine. Returns the l=0 total.
#[allow(clippy::too_many_arguments)]
fn deposit_production_row(
    t: &mut TransferMatrix,
    gs_out: &GroupStructure,
    base: usize,
    prod: &crate::multigroup::mixing::PnProduction,
    g_in: usize,
    from: usize,
    sigma: f64,
    l_max: usize,
) -> f64 {
    let y = prod.yield_by_group.get(g_in).copied().unwrap_or(0.0);
    let production = sigma * y;
    if production <= 0.0 || g_in >= prod.emission.len() {
        return 0.0;
    }
    let mut deposited = 0.0;
    for go in 0..gs_out.n_groups() {
        let w = prod.emission[g_in].get(go).copied().unwrap_or(0.0);
        if w <= 0.0 {
            continue;
        }
        let mu = prod
            .mu_bar
            .get(g_in)
            .and_then(|r| r.get(go))
            .copied()
            .unwrap_or(0.0);
        let emission = kernels::electron_elastic_emission(gs_out.midpoint_energy(go), mu, l_max);
        let scale = production * w / emission.moments[0].max(1e-30);
        add_emission_scaled(t, from, base + go, &emission, scale);
        deposited += production * w;
    }
    deposited
}

/// Deposit one hadron group's prompt de-excitation γ production into the photon
/// block: `production = σ_nonelastic × y_γ`, distributed over photon groups by
/// the evaluated emission shape.
///
/// Like Compton recoil, bremsstrahlung and (p,xn), this is a cross-block
/// PRODUCTION: the removal is already counted in `sigma_total` via the
/// nonelastic branch, and it is deliberately NOT added to the same-block scatter
/// budget. The per-moment transpose gives the adjoint γ→hadron importance path
/// for free.
#[allow(clippy::too_many_arguments)]
fn deposit_hadron_photon(
    t: &mut TransferMatrix,
    gs_g: &GroupStructure,
    photon_base: usize,
    n_g: usize,
    pg: &crate::multigroup::mixing::HadronPhotonProduction,
    g_in: usize,
    from: usize,
    sigma_nonelastic: f64,
    l_max: usize,
) {
    if sigma_nonelastic <= 0.0 || g_in >= pg.emission.len() {
        return;
    }
    let y = pg.yield_by_group.get(g_in).copied().unwrap_or(0.0);
    let production = sigma_nonelastic * y;
    if production <= 0.0 {
        return;
    }
    let emissions: Vec<kernels::KernelEmission> = (0..n_g)
        .filter_map(|gg| {
            let w = pg.emission[g_in].get(gg).copied().unwrap_or(0.0);
            (w > 0.0).then(|| {
                let mut moments = vec![0.0; l_max + 1];
                moments[0] = w;
                kernels::KernelEmission {
                    e_out_ev: gs_g.midpoint_energy(gg),
                    moments,
                }
            })
        })
        .collect();
    if emissions.is_empty() {
        return;
    }
    deposit_block_cross(t, gs_g, photon_base, &emissions, production, from);
}

#[allow(clippy::too_many_arguments)]
pub fn build_coupled(
    material_id: u16,
    gs_e: &GroupStructure,
    gs_g: &GroupStructure,
    gs_h: &GroupStructure,
    e_xs: &ElectronGroupXS,
    g_xs: &PhotonGroupXS,
    h_xs: &HadronGroupXS,
    // `pg`: proton→photon prompt de-excitation γ production (MF6 MT5 ZAP=0).
    // `None` leaves `T[p→γ]` identically zero — the pre-2026-08 behaviour, under
    // which a proton source produced no photons at all.
    pg: Option<&crate::multigroup::mixing::HadronPhotonProduction>,
    neutron: Option<NeutronBlock<'_>>,
    helium: Option<HeliumBlocks<'_>>,
    l_max: usize,
) -> CoupledMatrices {
    let n_n = neutron.as_ref().map(|nb| nb.gs_n.n_groups()).unwrap_or(0);
    let (n_a, n_h3) = helium
        .as_ref()
        .map(|h| (h.alpha.gs.n_groups(), h.he3.gs.n_groups()))
        .unwrap_or((0, 0));
    let (n_d, n_t) = helium
        .as_ref()
        .map(|h| {
            (
                h.deuteron.as_ref().map_or(0, |b| b.gs.n_groups()),
                h.triton.as_ref().map_or(0, |b| b.gs.n_groups()),
            )
        })
        .unwrap_or((0, 0));
    let group_bounds_neutron = neutron
        .as_ref()
        .map(|nb| nb.gs_n.bounds_ev.clone())
        .unwrap_or_default();
    let layout = CoupledLayout {
        n_e: gs_e.n_groups(),
        n_g: gs_g.n_groups(),
        n_h: gs_h.n_groups(),
        n_n,
        n_a,
        n_h3,
        n_d,
        n_t,
    };
    let n = layout.total();
    let mut t = TransferMatrix::zeros(l_max, n);
    let mut sigma_total = vec![0.0; n];
    let mut sigma_scatter = vec![0.0; n];
    let mut annihilation_gamma = vec![0.0; layout.n_g];
    let mut photoelectric_binding = vec![0.0; layout.n_g];
    let mut fluorescence_gamma: Vec<f64> = Vec::new();
    let mut proton_near = vec![0.0; 4 * layout.n_h];
    let neutron_fine_total = neutron
        .as_ref()
        .map(|nb| nb.n_xs.fine_total.clone())
        .unwrap_or_default();

    let k_min_ev = gs_g.bounds_ev[gs_g.n_groups()].max(1.0); // lowest photon bound

    // ---- Electron source groups ----
    for ge in 0..layout.n_e {
        let e_in = gs_e.midpoint_energy(ge);
        let from = layout.electron(ge);

        // Elastic: within-group, transport-correcting angular moment. Counts
        // toward total and like-particle scattering.
        if e_xs.elastic[ge] > 0.0 {
            let emission = kernels::electron_elastic_emission(e_in, e_xs.mu_bar[ge], l_max);
            deposit_block(
                &mut t,
                gs_e,
                layout.electron(0),
                &[emission],
                e_xs.elastic[ge],
                from,
            );
            sigma_total[from] += e_xs.elastic[ge];
            sigma_scatter[from] += e_xs.elastic[ge];
        }

        // Slowing-down: catastrophic downscatter into the next-lower electron
        // group (absorption if already the lowest group).
        if e_xs.slowdown[ge] > 0.0 {
            sigma_total[from] += e_xs.slowdown[ge];
            if ge + 1 < layout.n_e {
                let to = layout.electron(ge + 1);
                // Forward-directed (energy loss preserves direction).
                let emission =
                    kernels::electron_elastic_emission(gs_e.midpoint_energy(ge + 1), 0.95, l_max);
                let scale = e_xs.slowdown[ge] / emission.moments[0].max(1e-30);
                add_emission_scaled(&mut t, from, to, &emission, scale);
                sigma_scatter[from] += e_xs.slowdown[ge];
            }
        }

        // Bremsstrahlung: e -> photon (off-diagonal coupling production block).
        // Prefer the evaluation's tabulated (Seltzer–Berger-derived) spectra;
        // the analytic Bethe–Heitler f(y) shape is the fallback.
        if e_xs.bremsstrahlung[ge] > 0.0 && e_in > k_min_ev {
            // Average the spectrum over the source group (3 log sub-points)
            // instead of the midpoint alone: the y = k/E tip region shifts
            // across the group, and midpoint-only evaluation biased the
            // hard-tail fractions of wide groups.
            let sub = [
                gs_e.bounds_ev[ge + 1].max(k_min_ev * 1.001),
                e_in,
                gs_e.bounds_ev[ge],
            ];
            let mut emissions: Vec<kernels::KernelEmission> = Vec::new();
            let mut n_used = 0.0;
            for &e_sub in &sub {
                if e_sub <= k_min_ev {
                    continue;
                }
                let em = if e_xs.brems_spectra_y.is_empty() || force_fy_kernel() {
                    kernels::bremsstrahlung_emissions(e_sub, k_min_ev, l_max, brems_k_nodes())
                } else {
                    kernels::bremsstrahlung_emissions_tabulated(
                        e_sub,
                        k_min_ev,
                        l_max,
                        brems_k_nodes(),
                        &e_xs.brems_spectra_y,
                    )
                };
                emissions.extend(em);
                n_used += 1.0;
            }
            let _ = n_used; // relative weights only — deposit renormalizes to σ
            deposit_block_cross(
                &mut t,
                gs_g,
                layout.photon(0),
                &emissions,
                e_xs.bremsstrahlung[ge],
                from,
            );
            sigma_total[from] += e_xs.bremsstrahlung[ge];
        }
    }

    // ---- Photon source groups ----
    for gg in 0..layout.n_g {
        let e_in = gs_g.midpoint_energy(gg);
        let from = layout.photon(gg);

        // Compton scattered photon (photon -> photon): like-particle scatter.
        if g_xs.compton[gg] > 0.0 {
            let emissions = kernels::compton_photon_emissions(e_in, l_max, KERNEL_MU_NODES);
            deposit_block(
                &mut t,
                gs_g,
                layout.photon(0),
                &emissions,
                g_xs.compton[gg],
                from,
            );
            // Compton recoil electron (photon -> electron): production.
            let e_emissions = kernels::compton_electron_emissions(e_in, l_max, KERNEL_MU_NODES);
            deposit_block_cross(
                &mut t,
                gs_e,
                layout.electron(0),
                &e_emissions,
                g_xs.compton[gg],
                from,
            );
            sigma_total[from] += g_xs.compton[gg];
            sigma_scatter[from] += g_xs.compton[gg];
        }

        // Pair production: photon -> e-/e+ (two leptons).
        if g_xs.pair[gg] > 0.0 {
            let emissions = kernels::pair_emissions(e_in, l_max);
            if !emissions.is_empty() {
                // Two outgoing leptons => anchor to 2 * Sigma_pair.
                deposit_block_cross(
                    &mut t,
                    gs_e,
                    layout.electron(0),
                    &emissions,
                    2.0 * g_xs.pair[gg],
                    from,
                );
            }
            sigma_total[from] += g_xs.pair[gg];
            // The positron's two 0.511 MeV annihilation photons (at rest, at
            // the vertex, isotropic) — the 1D stack's `pair_production.rs`.
            // Stored as a separate production vector, NOT in the photon→photon
            // row: the tracker samples that row at the Compton survival weight
            // σ_s/σ_t, which would have biased these photons, and it would also
            // have spent the like-particle scatter budget (gate 5) on a
            // production. Every pair event makes them, so they follow σ_pair
            // even in the threshold-straddling group whose midpoint is below
            // 1.022 MeV (where the lepton kernel above is empty).
            annihilation_gamma[gg] = 2.0 * g_xs.pair[gg];
        }

        // Photoelectric: photon -> photo-electron.
        if g_xs.photoelectric[gg] > 0.0 {
            let shells = g_xs
                .photoelectrons
                .get(gg)
                .map(Vec::as_slice)
                .unwrap_or(&[]);
            let emissions = kernels::photoelectric_emissions(e_in, shells, l_max);
            deposit_block_cross(
                &mut t,
                gs_e,
                layout.electron(0),
                &emissions,
                g_xs.photoelectric[gg],
                from,
            );
            sigma_total[from] += g_xs.photoelectric[gg];
            // What the photo-electrons above do not carry stays at the site.
            let binding_ev = g_xs
                .photoelectric_binding_ev
                .get(gg)
                .copied()
                .unwrap_or(0.0);
            let mut binding = g_xs.photoelectric[gg] * binding_ev.clamp(0.0, e_in) * 1.0e-6;
            // ... less what the fluorescence photons take away. They are kept
            // out of the photon → photon row for the reason the annihilation
            // photons are (above).
            for &(to, production) in g_xs.fluorescence.get(gg).map_or(&[][..], Vec::as_slice) {
                fluorescence_gamma.extend([gg as f64, to as f64, production]);
                binding -= production * gs_g.midpoint_energy(to) * 1.0e-6;
            }
            photoelectric_binding[gg] = binding.max(0.0);
        }
    }

    // ---- Hadron source groups (coarse, isotropic + P1) ----
    for gh in 0..layout.n_h {
        let from = layout.hadron(gh);
        // Elastic: within-group isotropic with a P1 mean cosine.
        if h_xs.elastic[gh] > 0.0 {
            let mu = h_xs.mu_bar.get(gh).copied().unwrap_or(0.0);
            let emission = kernels::electron_elastic_emission(gs_h.midpoint_energy(gh), mu, l_max);
            deposit_block(
                &mut t,
                gs_h,
                layout.hadron(0),
                &[emission],
                h_xs.elastic[gh],
                from,
            );
            sigma_total[from] += h_xs.elastic[gh];
            sigma_scatter[from] += h_xs.elastic[gh];
        }
        // Non-elastic. With (p,xp) tables the reaction removes the incident
        // proton (sigma_total) and emits the evaluated secondary protons,
        // forward-peaked per the MF6 cosine — what Geant4 and the 1D stack do.
        // The legacy form below kept the primary alive one group down, which
        // erased nuclear attenuation: AP9 dose behind 54 g/cm² Al read 1.7x
        // Geant4 through the adjoint, 2.5-4x at 81.
        let pp = neutron.as_ref().and_then(|nb| nb.pp);
        if let Some(pp) = pp.filter(|_| h_xs.inelastic[gh] > 0.0) {
            sigma_total[from] += h_xs.inelastic[gh];
            let yp = pp.yield_by_group.get(gh).copied().unwrap_or(0.0);
            let production = h_xs.inelastic[gh] * yp;
            if production > 0.0 && gh < pp.emission.len() {
                for gp in 0..layout.n_h {
                    let w = pp.emission[gh].get(gp).copied().unwrap_or(0.0);
                    if w <= 0.0 {
                        continue;
                    }
                    let mu = pp
                        .mu_bar
                        .get(gh)
                        .and_then(|r| r.get(gp))
                        .copied()
                        .unwrap_or(0.0);
                    let emission =
                        kernels::electron_elastic_emission(gs_h.midpoint_energy(gp), mu, l_max);
                    let scale = production * w / emission.moments[0].max(1e-30);
                    add_emission_scaled(&mut t, from, layout.hadron(gp), &emission, scale);
                    if gp == gh || gp == gh + 1 {
                        let at = 4 * gh + 2 * (gp - gh);
                        proton_near[at] += production * w;
                        proton_near[at + 1] += production * w * mu;
                    }
                }
            }
        } else if h_xs.inelastic[gh] > 0.0 {
            // Legacy (no (p,xp) tables): downscatter one group, isotropic.
            sigma_total[from] += h_xs.inelastic[gh];
            if gh + 1 < layout.n_h {
                let to = layout.hadron(gh + 1);
                let emission =
                    kernels::electron_elastic_emission(gs_h.midpoint_energy(gh + 1), 0.0, l_max);
                let scale = h_xs.inelastic[gh] / emission.moments[0].max(1e-30);
                add_emission_scaled(&mut t, from, to, &emission, scale);
                sigma_scatter[from] += h_xs.inelastic[gh];
            }
        }
        // CSDA ionization: strongly forward-peaked downscatter for charged hadrons (protons).
        // S(E)/ΔE dominates nuclear reactions by ~100× at < 100 MeV; without this,
        // the nuclear mean free path is ~30 g/cm² and protons escape any practical shield.
        if !h_xs.csda.is_empty() && h_xs.csda[gh] > 0.0 {
            sigma_total[from] += h_xs.csda[gh];
            if gh + 1 < layout.n_h {
                let to = layout.hadron(gh + 1);
                let emission =
                    kernels::electron_elastic_emission(gs_h.midpoint_energy(gh + 1), 0.95, l_max);
                let scale = h_xs.csda[gh] / emission.moments[0].max(1e-30);
                add_emission_scaled(&mut t, from, to, &emission, scale);
                sigma_scatter[from] += h_xs.csda[gh];
            }
        }
        // Proton → α / ³He / d / t production (schema 3): the light ions a
        // proton non-elastic reaction leaves, from the evaluated MF6 MT5 products
        // (ZAP 2004 / 2003 / 1002 / 1003) below 200 MeV and the Geant4
        // `hadron_he` tables above. Cross-block production like (p,xn): the
        // removal is already in sigma_total, so nothing else changes.
        if let (Some(he), true) = (helium.as_ref(), h_xs.inelastic[gh] > 0.0) {
            if let Some(fp) = he.from_proton.as_ref() {
                let targets = [
                    (fp.to_alpha, Some(he.alpha.gs), layout.alpha(0)),
                    (fp.to_he3, Some(he.he3.gs), layout.he3(0)),
                    (
                        fp.to_deuteron,
                        he.deuteron.as_ref().map(|b| b.gs),
                        layout.deuteron(0),
                    ),
                    (
                        fp.to_triton,
                        he.triton.as_ref().map(|b| b.gs),
                        layout.triton(0),
                    ),
                ];
                for (prod, gs_out, base) in targets {
                    if let (Some(prod), Some(gs_out)) = (prod, gs_out) {
                        deposit_production_row(
                            &mut t,
                            gs_out,
                            base,
                            prod,
                            gh,
                            from,
                            h_xs.inelastic[gh],
                            l_max,
                        );
                    }
                }
            }
        }
        // Proton → neutron (p,xn) production: cross-block source into the neutron
        // block, magnitude = nonelastic × neutron multiplicity y_n, distributed per
        // the MF6 emission spectrum. The nonelastic removal is already in
        // sigma_total (above); like Compton recoil / bremsstrahlung this is a
        // cross-block production and is NOT part of the same-block scatter budget.
        if let Some(nb) = neutron.as_ref() {
            if let Some(pn) = nb.pn {
                let yn = pn.yield_by_group.get(gh).copied().unwrap_or(0.0);
                let production = h_xs.inelastic[gh] * yn;
                if production > 0.0 && gh < pn.emission.len() {
                    let emissions: Vec<kernels::KernelEmission> = (0..layout.n_n)
                        .filter_map(|gn| {
                            let w = pn.emission[gh].get(gn).copied().unwrap_or(0.0);
                            (w > 0.0).then(|| {
                                // Emission anisotropy from the MF6 LAW=7 cosine
                                // grid, per (proton group, neutron group) — so a
                                // cascade neutron comes out forward and an
                                // evaporation neutron does not. This used to set
                                // `moments[0] = w` and leave l≥1 at zero, i.e.
                                // perfectly isotropic for every secondary at
                                // every energy.
                                let mu = pn
                                    .mu_bar
                                    .get(gh)
                                    .and_then(|r| r.get(gn))
                                    .copied()
                                    .unwrap_or(0.0);
                                let mut emission = kernels::electron_elastic_emission(
                                    nb.gs_n.midpoint_energy(gn),
                                    mu,
                                    l_max,
                                );
                                // Rescale to this pair's emission weight while
                                // keeping the moment RATIOS (the angular shape).
                                let m0 = emission.moments[0];
                                if m0 > 0.0 {
                                    let k = w / m0;
                                    for m in emission.moments.iter_mut() {
                                        *m *= k;
                                    }
                                }
                                emission
                            })
                        })
                        .collect();
                    deposit_block_cross(
                        &mut t,
                        nb.gs_n,
                        layout.neutron(0),
                        &emissions,
                        production,
                        from,
                    );
                }
            }
        }
        // Proton → photon: the prompt nuclear de-excitation / spallation γ
        // cascade. Sourced from the SAME nonelastic σ as (p,xn) above, so a
        // reaction that emits both is represented once per product.
        if let Some(pg) = pg {
            deposit_hadron_photon(
                &mut t,
                gs_g,
                layout.photon(0),
                layout.n_g,
                pg,
                gh,
                from,
                h_xs.inelastic[gh],
                l_max,
            );
        }
    }

    // ---- Neutron source groups (neutral: NO CSDA; slow only by elastic downscatter) ----
    if let Some(nb) = neutron.as_ref() {
        let gs_n = nb.gs_n;
        let n_xs = nb.n_xs;
        for gn in 0..layout.n_n {
            let from = layout.neutron(gn);
            let channels = nb
                .channels
                .filter(|c| c.covered.get(gn).copied().unwrap_or(false));
            if let Some(ch) = channels {
                evaluated_neutron_group(
                    &mut t,
                    &mut sigma_total,
                    &mut sigma_scatter,
                    gs_n,
                    gs_h,
                    layout.neutron(0),
                    layout.hadron(0),
                    gs_g,
                    layout.photon(0),
                    from,
                    gn,
                    n_xs,
                    ch,
                    nb.nn,
                    l_max,
                );
            }
            // Elastic: a neutron loses ~ξ lethargy units per collision. Split the
            // elastic cross section into within-group angular scatter and an
            // energy-loss downscatter to the next group; the crossing fraction is
            // ≈ ξ / Δu_group (large for light nuclei, small for heavy).
            if channels.is_none() && n_xs.elastic[gn] > 0.0 {
                let du = {
                    let hi = gs_n.bounds_ev[gn];
                    let lo = gs_n.bounds_ev[gn + 1].max(1e-30);
                    (hi / lo).ln().max(1e-6)
                };
                let f_down = (nb.xi / du).clamp(0.0, 1.0);
                let within = n_xs.elastic[gn] * (1.0 - f_down);
                let down = n_xs.elastic[gn] * f_down;
                if within > 0.0 {
                    let mu = n_xs.mu_bar.get(gn).copied().unwrap_or(0.0);
                    let emission =
                        kernels::electron_elastic_emission(gs_n.midpoint_energy(gn), mu, l_max);
                    deposit_block(&mut t, gs_n, layout.neutron(0), &[emission], within, from);
                    sigma_total[from] += within;
                    sigma_scatter[from] += within;
                }
                if down > 0.0 {
                    sigma_total[from] += down;
                    sigma_scatter[from] += down;
                    if gn + 1 < layout.n_n {
                        let to = layout.neutron(gn + 1);
                        // Elastic downscatter carries the SAME angular
                        // distribution as the within-group part — it is the same
                        // reaction, split by whether the recoil crossed a group
                        // edge. It was deposited with μ = 0 (isotropic moments),
                        // so the runtime Legendre sampler had nothing to sample
                        // and every energy-losing elastic scatter came out
                        // isotropic no matter what the evaluation said.
                        let mu = n_xs.mu_bar.get(gn).copied().unwrap_or(0.0);
                        let emission = kernels::electron_elastic_emission(
                            gs_n.midpoint_energy(gn + 1),
                            mu,
                            l_max,
                        );
                        let scale = down / emission.moments[0].max(1e-30);
                        add_emission_scaled(&mut t, from, to, &emission, scale);
                    }
                }
            }
            // Split the non-elastic (total − elastic) into radiative capture (n,γ,
            // MT102 — absorption) and the rest ((n,n')/(n,xn) — downscatter).
            let capture = n_xs.capture.get(gn).copied().unwrap_or(0.0);
            let downscatter = (n_xs.inelastic[gn] - capture).max(0.0);

            // (n,n')/(n,xn): removal, then ν neutrons out.
            //
            // ν comes from MF6 MT5 ZAP=1 where the evaluation has it (2.41 per
            // reaction for Al-27 at 200 MeV), floored at 1 so the sub-threshold
            // region — where MT5 is empty and the discrete MT51…91 levels carry
            // the reaction — keeps the single scattered neutron it always had.
            // With ν pinned at 1 the block lost every extra (n,2n)/(n,3n)
            // neutron, which is a >2× production deficit above ~14 MeV.
            if channels.is_none() && downscatter > 0.0 {
                sigma_total[from] += downscatter;
                let nu = nb
                    .nn
                    .and_then(|t| t.yield_by_group.get(gn).copied())
                    .unwrap_or(0.0)
                    .max(1.0);
                let production = downscatter * nu;
                // Evaluated emission spectrum when MF6 covers this group, else
                // the legacy one-group downscatter shape.
                let evaluated: Vec<kernels::KernelEmission> = nb
                    .nn
                    .and_then(|t| t.emission.get(gn).map(|row| (t, row)))
                    .map(|(t, row)| {
                        (0..layout.n_n)
                            .filter_map(|go| {
                                let w = row.get(go).copied().unwrap_or(0.0);
                                (w > 0.0).then(|| {
                                    // (n,xn) is MF6 LAW=7, so it carries a real
                                    // cosine grid: a knockout neutron comes out
                                    // forward and an evaporation neutron does not.
                                    let mu = t
                                        .mu_bar
                                        .get(gn)
                                        .and_then(|r| r.get(go))
                                        .copied()
                                        .unwrap_or(0.0);
                                    let mut emission = kernels::electron_elastic_emission(
                                        gs_n.midpoint_energy(go),
                                        mu,
                                        l_max,
                                    );
                                    let m0 = emission.moments[0];
                                    if m0 > 0.0 {
                                        let k = w / m0;
                                        for m in emission.moments.iter_mut() {
                                            *m *= k;
                                        }
                                    }
                                    emission
                                })
                            })
                            .collect()
                    })
                    .unwrap_or_default();
                if !evaluated.is_empty() {
                    deposit_block_cross(
                        &mut t,
                        gs_n,
                        layout.neutron(0),
                        &evaluated,
                        production,
                        from,
                    );
                    // Same-block production: raise the scatter budget to the
                    // multiplied rate, or the build-time budget gate (which
                    // bounds same-block out-scatter by sigma_scatter) reads a
                    // multiplying medium as a defect.
                    sigma_scatter[from] += production;
                } else if gn + 1 < layout.n_n {
                    let to = layout.neutron(gn + 1);
                    let emission = kernels::electron_elastic_emission(
                        gs_n.midpoint_energy(gn + 1),
                        0.0,
                        l_max,
                    );
                    let scale = production / emission.moments[0].max(1e-30);
                    add_emission_scaled(&mut t, from, to, &emission, scale);
                    sigma_scatter[from] += production;
                }
            }

            // Neutron → α / ³He / d / t production: the light ions a neutron
            // non-elastic reaction leaves (evaluated MF6 MT5 from 20 MeV, the
            // Geant4 `hadron_he` tables above the evaluation). Cross-block
            // production, like n → p: the removal is already in sigma_total.
            // Without it those ions' energy stays where the neutron collided
            // (issue #32).
            if let (Some(he), true) = (helium.as_ref(), n_xs.inelastic[gn] > 0.0) {
                if let Some(fnp) = he.from_neutron.as_ref() {
                    let targets = [
                        (fnp.to_alpha, Some(he.alpha.gs), layout.alpha(0)),
                        (fnp.to_he3, Some(he.he3.gs), layout.he3(0)),
                        (
                            fnp.to_deuteron,
                            he.deuteron.as_ref().map(|b| b.gs),
                            layout.deuteron(0),
                        ),
                        (
                            fnp.to_triton,
                            he.triton.as_ref().map(|b| b.gs),
                            layout.triton(0),
                        ),
                    ];
                    for (prod, gs_out, base) in targets {
                        if let (Some(prod), Some(gs_out)) = (prod, gs_out) {
                            deposit_production_row(
                                &mut t,
                                gs_out,
                                base,
                                prod,
                                gn,
                                from,
                                n_xs.inelastic[gn],
                                l_max,
                            );
                        }
                    }
                }
            }

            // Neutron → proton (n,p)/(n,xp) RETURN production (Phase-2
            // completion): cross-block source into the hadron block, magnitude
            // = nonelastic × proton multiplicity y_p, distributed per the MF6
            // MT5 spectrum (≥20 MeV) or the MT103 kinematic first cut. Like
            // the p→n block this is production only — the removal is already
            // in sigma_total via the (n,n')/(n,xn)+capture split above, and it
            // is NOT part of the same-block scatter budget. The per-moment
            // transpose gives the adjoint p→n importance path.
            if let Some(np) = nb.np.filter(|_| channels.is_none()) {
                let yp = np.yield_by_group.get(gn).copied().unwrap_or(0.0);
                let production = n_xs.inelastic[gn] * yp;
                if production > 0.0 && gn < np.emission.len() {
                    let emissions: Vec<kernels::KernelEmission> = (0..layout.n_h)
                        .filter_map(|gp| {
                            let w = np.emission[gn].get(gp).copied().unwrap_or(0.0);
                            (w > 0.0).then(|| {
                                // Zero cosine (isotropic) below 200 MeV.
                                let mu = np.mu_bar[gn].get(gp).copied().unwrap_or(0.0);
                                let mut emission = kernels::electron_elastic_emission(
                                    gs_h.midpoint_energy(gp),
                                    mu,
                                    l_max,
                                );
                                let k = w / emission.moments[0].max(1e-30);
                                for m in emission.moments.iter_mut() {
                                    *m *= k;
                                }
                                emission
                            })
                        })
                        .collect();
                    if !emissions.is_empty() {
                        deposit_block_cross(
                            &mut t,
                            gs_h,
                            layout.hadron(0),
                            &emissions,
                            production,
                            from,
                        );
                    }
                }
            }

            // Radiative capture (n,γ): the neutron is absorbed (added to sigma_total,
            // NOT to the same-block scatter budget) and the capture-γ cascade (total
            // ≈ the neutron separation energy) is emitted into the photon block as a
            // cross-block production. The per-moment transpose gives the adjoint γ→n.
            // With evaluated photon shapes the capture cascade is deposited by
            // `evaluated_neutron_group`; the 7 MeV line stays for libraries
            // (and groups) without them.
            let evaluated_capture_gamma =
                channels.is_some_and(|c| c.photon_capture.rows[gn].iter().sum::<f64>() > 0.0);
            if capture > 0.0 {
                sigma_total[from] += capture;
            }
            if capture > 0.0 && !evaluated_capture_gamma {
                const CAPTURE_GAMMA_MEV: f64 = 7.0;
                let mut moments = vec![0.0; l_max + 1];
                moments[0] = 1.0;
                let gamma = kernels::KernelEmission {
                    e_out_ev: CAPTURE_GAMMA_MEV * 1.0e6,
                    moments,
                };
                deposit_block_cross(&mut t, gs_g, layout.photon(0), &[gamma], capture, from);
            }

            // Neutron → photon: the prompt (n,n'γ)/(n,xγ) de-excitation cascade,
            // from MF6 MT5 ZAP=0. Additive to — not a replacement for — the
            // capture line above: capture is MT102 (the neutron dies), this is
            // the γ that accompanies a nonelastic scatter (the neutron lives on,
            // already downscattered by the branch above). At MeV energies this
            // is the dominant neutron γ source, and it was entirely absent.
            if let Some(ng) = nb.ng.filter(|_| channels.is_none()) {
                deposit_hadron_photon(
                    &mut t,
                    gs_g,
                    layout.photon(0),
                    layout.n_g,
                    ng,
                    gn,
                    from,
                    downscatter,
                    l_max,
                );
            }
        }
    }

    // ---- Light-ion source groups (⁴He, ³He, then d, t) ----
    //
    // Charged: the CSDA neighbour element (carried continuously at run time,
    // like the proton one) plus nuclear removal. An inelastic reaction removes
    // the ion and emits its products into the p / n / α / ³He / d / t / γ
    // blocks; the same-species product (a surviving or re-formed projectile) is
    // same-block production and raises the scatter budget, as (n,xn) does. The
    // z > 2 / slow-remnant energy goes to `nuclear_local_mev` (local deposit).
    let mut nuclear_local_mev = vec![0.0; n];
    if let Some(he) = helium.as_ref() {
        let mut blocks: Vec<(usize, &IonBlock<'_>, usize)> = vec![
            (0usize, &he.alpha, layout.alpha(0)),
            (1usize, &he.he3, layout.he3(0)),
        ];
        if let Some(d) = he.deuteron.as_ref() {
            blocks.push((2, d, layout.deuteron(0)));
        }
        if let Some(tr) = he.triton.as_ref() {
            blocks.push((3, tr, layout.triton(0)));
        }
        for (species, block, base) in blocks {
            let gs_i = block.gs;
            let xs_i = block.xs;
            for gi in 0..gs_i.n_groups() {
                let from = base + gi;
                let sig_in = xs_i.inelastic.get(gi).copied().unwrap_or(0.0);
                if sig_in > 0.0 {
                    sigma_total[from] += sig_in;
                    if let Some(local) = block.local_mev {
                        nuclear_local_mev[from] = local.get(gi).copied().unwrap_or(0.0).max(0.0);
                    }
                    if let Some(pp) = block.to_proton {
                        deposit_production_row(
                            &mut t,
                            gs_h,
                            layout.hadron(0),
                            pp,
                            gi,
                            from,
                            sig_in,
                            l_max,
                        );
                    }
                    if let (Some(pn), Some(nb)) = (block.to_neutron, neutron.as_ref()) {
                        deposit_production_row(
                            &mut t,
                            nb.gs_n,
                            layout.neutron(0),
                            pn,
                            gi,
                            from,
                            sig_in,
                            l_max,
                        );
                    }
                    // Light-ion products, each into its own block (same species →
                    // like-particle scatter budget).
                    let ion_targets = [
                        (0usize, block.to_alpha, Some(he.alpha.gs), layout.alpha(0)),
                        (1usize, block.to_he3, Some(he.he3.gs), layout.he3(0)),
                        (
                            2usize,
                            block.to_deuteron,
                            he.deuteron.as_ref().map(|b| b.gs),
                            layout.deuteron(0),
                        ),
                        (
                            3usize,
                            block.to_triton,
                            he.triton.as_ref().map(|b| b.gs),
                            layout.triton(0),
                        ),
                    ];
                    for (target, prod, gs_out, out_base) in ion_targets {
                        if let (Some(prod), Some(gs_out)) = (prod, gs_out) {
                            let d = deposit_production_row(
                                &mut t, gs_out, out_base, prod, gi, from, sig_in, l_max,
                            );
                            if species == target {
                                sigma_scatter[from] += d;
                            }
                        }
                    }
                    if let Some(pg) = block.to_photon {
                        deposit_hadron_photon(
                            &mut t,
                            gs_g,
                            layout.photon(0),
                            layout.n_g,
                            pg,
                            gi,
                            from,
                            sig_in,
                            l_max,
                        );
                    }
                }
                let csda = xs_i.csda.get(gi).copied().unwrap_or(0.0);
                if csda > 0.0 {
                    sigma_total[from] += csda;
                    if gi + 1 < gs_i.n_groups() {
                        let emission = kernels::electron_elastic_emission(
                            gs_i.midpoint_energy(gi + 1),
                            0.95,
                            l_max,
                        );
                        let scale = csda / emission.moments[0].max(1e-30);
                        add_emission_scaled(&mut t, from, from + 1, &emission, scale);
                        sigma_scatter[from] += csda;
                    }
                }
            }
        }
    }

    // Transport correction: Sigma_tr = Sigma_t - (WITHIN-GROUP l=1 self-scatter).
    //
    // Only the diagonal (g->g) l=1 moment is subtracted. The transport
    // correction exists to absorb the forward peak of *within-group* elastic
    // scattering (the particle stays in its group but is deflected); reducing
    // both the removal and the within-group self-scatter source by the same
    // diagonal l=1 moment is the standard, internally-consistent inscatter
    // transport-corrected-P0 treatment.
    //
    // Off-diagonal transfers must NOT be transport-corrected: they remove the
    // particle from its group entirely. This is true both for cross-particle
    // production (bremsstrahlung, Compton recoil electrons, pair leptons,
    // photo-electrons) and, crucially, for same-particle *energy-loss*
    // down-scatter (electron continuous slowing-down, Compton photon
    // degradation, hadron inelastic). The slowing-down kernel is built strongly
    // forward-peaked (mu_bar ~ 0.95), so subtracting its l=1 moment from
    // Sigma_tr (the previous same-block row-sum behavior) gutted the removal
    // cross section (Sigma_tr ~ 1 cm^2/g) while leaving the full l=0
    // down-scatter source intact. That made the coupled electron cascade
    // amplify the flux by ~2.5x per group (down-scatter / removal >> 1),
    // blowing the solve up by ~10^60 over the electron group set, and likewise
    // drove the forward-peaked high-energy Compton photon Sigma_tr toward zero.
    let within_group_l1 = |g: usize| -> f64 { t.get(1, g, g) };
    let mut sigma_transport = vec![0.0; n];
    for g in 0..n {
        // A reaction that leaves a proton in its group is not elastic: it is
        // sampled at its own angle (`proton_near`), not folded away.
        let reactions = g
            .checked_sub(layout.hadron(0))
            .and_then(|k| proton_near.get(4 * k + 1))
            .copied()
            .unwrap_or(0.0);
        let p1 = if l_max >= 1 {
            within_group_l1(g) - reactions
        } else {
            0.0
        };
        sigma_transport[g] = (sigma_total[g] - p1).max(0.0);
    }

    let t_adjoint = t.transpose();

    CoupledMatrices {
        material_id,
        l_max,
        layout,
        group_bounds_e: gs_e.bounds_ev.clone(),
        group_bounds_g: gs_g.bounds_ev.clone(),
        group_bounds_hadron: gs_h.bounds_ev.clone(),
        group_bounds_neutron,
        group_bounds_alpha: helium
            .as_ref()
            .map(|h| h.alpha.gs.bounds_ev.clone())
            .unwrap_or_default(),
        group_bounds_he3: helium
            .as_ref()
            .map(|h| h.he3.gs.bounds_ev.clone())
            .unwrap_or_default(),
        group_bounds_deuteron: helium
            .as_ref()
            .and_then(|h| h.deuteron.as_ref())
            .map(|b| b.gs.bounds_ev.clone())
            .unwrap_or_default(),
        group_bounds_triton: helium
            .as_ref()
            .and_then(|h| h.triton.as_ref())
            .map(|b| b.gs.bounds_ev.clone())
            .unwrap_or_default(),
        // Schema-3 layouts carry the vector (zero outside the ion blocks);
        // a layout without d / t blocks keeps it empty, like older libraries.
        nuclear_local_mev: if n_d > 0 {
            nuclear_local_mev
        } else {
            Vec::new()
        },
        proton_near,
        t_forward: t,
        t_adjoint,
        sigma_total,
        sigma_transport,
        sigma_scatter,
        annihilation_gamma,
        photoelectric_binding,
        fluorescence_gamma,
        neutron_fine_total,
    }
}

/// Deposit kernel emissions whose outgoing groups live in the SAME particle
/// block as the source, anchoring the l=0 outgoing total to `target_xs`.
/// One neutron group's elastic, non-elastic (non-capture) and n→p
/// secondaries from the evaluated channel shapes
/// ([`crate::multigroup::neutron_channels`]). Magnitudes are the group cross
/// sections the operator removes with; the shapes say where the secondaries
/// go. Elastic carries the evaluated MF4 lab mean cosine of the group, MT5
/// neutrons the LAW=7 cosine grid (`nn.mu_bar`), every other channel is
/// isotropic (its MF6 spectra are angle-integrated).
#[allow(clippy::too_many_arguments)]
fn evaluated_neutron_group(
    t: &mut TransferMatrix,
    sigma_total: &mut [f64],
    sigma_scatter: &mut [f64],
    gs_n: &GroupStructure,
    gs_h: &GroupStructure,
    n_base: usize,
    h_base: usize,
    gs_g: &GroupStructure,
    g_base: usize,
    from: usize,
    gn: usize,
    n_xs: &HadronGroupXS,
    ch: &crate::multigroup::neutron_channels::NeutronChannelShapes,
    nn: Option<&crate::multigroup::mixing::HadronPhotonProduction>,
    l_max: usize,
) {
    let emissions = |gs: &GroupStructure, parts: &[(&[f64], &dyn Fn(usize) -> f64)]| {
        let mut out = Vec::new();
        for (row, mu_of) in parts {
            for (go, &w) in row.iter().enumerate() {
                if w <= 0.0 {
                    continue;
                }
                let mut e =
                    kernels::electron_elastic_emission(gs.midpoint_energy(go), mu_of(go), l_max);
                let m0 = e.moments[0];
                if m0 > 0.0 {
                    for m in e.moments.iter_mut() {
                        *m *= w / m0;
                    }
                    out.push(e);
                }
            }
        }
        out
    };
    let zero = |_: usize| 0.0;

    let elastic = n_xs.elastic[gn];
    if elastic > 0.0 {
        sigma_total[from] += elastic;
        let row = &ch.elastic.rows[gn];
        let kept: f64 = row.iter().sum();
        let mu = n_xs.mu_bar.get(gn).copied().unwrap_or(0.0);
        let mu_el = move |_: usize| mu;
        let em = emissions(gs_n, &[(row.as_slice(), &mu_el)]);
        if kept > 0.0 && !em.is_empty() {
            deposit_block(t, gs_n, n_base, &em, elastic * kept, from);
            sigma_scatter[from] += elastic * kept;
        }
    }

    let capture = n_xs.capture.get(gn).copied().unwrap_or(0.0);
    let nonelastic = (n_xs.inelastic[gn] - capture).max(0.0);
    if nonelastic > 0.0 {
        sigma_total[from] += nonelastic;
        let mu_misc = |go: usize| {
            nn.and_then(|t| t.mu_bar.get(gn))
                .and_then(|r| r.get(go))
                .copied()
                .unwrap_or(0.0)
        };
        let misc = &ch.misc_neutron.rows[gn];
        let other = &ch.other_neutron.rows[gn];
        let nu: f64 = misc.iter().sum::<f64>() + other.iter().sum::<f64>();
        let em = emissions(
            gs_n,
            &[(misc.as_slice(), &mu_misc), (other.as_slice(), &zero)],
        );
        if nu > 0.0 && !em.is_empty() {
            deposit_block_cross(t, gs_n, n_base, &em, nonelastic * nu, from);
            // Same-block production: the multiplied rate is the scatter budget.
            sigma_scatter[from] += nonelastic * nu;
        }
        let prot = &ch.proton.rows[gn];
        let yp: f64 = prot.iter().sum();
        let em_p = emissions(gs_h, &[(prot.as_slice(), &zero)]);
        if yp > 0.0 && !em_p.is_empty() {
            // Cross-block production only: the removal is in sigma_total above.
            deposit_block_cross(t, gs_h, h_base, &em_p, nonelastic * yp, from);
        }
        // Prompt photons of the non-elastic channels (isotropic).
        let gam = &ch.photon_nonelastic.rows[gn];
        let yg: f64 = gam.iter().sum();
        let em_g = emissions(gs_g, &[(gam.as_slice(), &zero)]);
        if yg > 0.0 && !em_g.is_empty() {
            deposit_block_cross(t, gs_g, g_base, &em_g, nonelastic * yg, from);
        }
    }
    // Capture cascade: the evaluated MT102 photon spectrum per capture. (The
    // removal is added by the caller with the legacy line it replaces.)
    if capture > 0.0 {
        let gam = &ch.photon_capture.rows[gn];
        let yg: f64 = gam.iter().sum();
        let em_g = emissions(gs_g, &[(gam.as_slice(), &zero)]);
        if yg > 0.0 && !em_g.is_empty() {
            deposit_block_cross(t, gs_g, g_base, &em_g, capture * yg, from);
        }
    }
}

fn deposit_block(
    t: &mut TransferMatrix,
    gs_out: &GroupStructure,
    out_base: usize,
    emissions: &[KernelEmission],
    target_xs: f64,
    from: usize,
) {
    deposit_emissions(t, gs_out, out_base, emissions, target_xs, from);
}

/// Deposit kernel emissions whose outgoing groups live in a DIFFERENT particle
/// block (cross-coupling), anchoring the l=0 outgoing total to `target_xs`.
fn deposit_block_cross(
    t: &mut TransferMatrix,
    gs_out: &GroupStructure,
    out_base: usize,
    emissions: &[KernelEmission],
    target_xs: f64,
    from: usize,
) {
    deposit_emissions(t, gs_out, out_base, emissions, target_xs, from);
}

fn deposit_emissions(
    t: &mut TransferMatrix,
    gs_out: &GroupStructure,
    out_base: usize,
    emissions: &[KernelEmission],
    target_xs: f64,
    from: usize,
) {
    if target_xs <= 0.0 || emissions.is_empty() {
        return;
    }
    let raw_l0: f64 = emissions.iter().map(|e| e.moments[0]).sum();
    if raw_l0 <= 0.0 {
        return;
    }
    let scale = target_xs / raw_l0;
    for emission in emissions {
        // Clamp out-of-range emissions to the nearest valid group.
        let to_local = match gs_out.group_index(emission.e_out_ev) {
            Some(g) => g,
            None => {
                if emission.e_out_ev >= gs_out.bounds_ev[0] {
                    0
                } else {
                    gs_out.n_groups() - 1
                }
            }
        };
        let to = out_base + to_local;
        for (l, m) in emission.moments.iter().enumerate() {
            t.add(l, from, to, m * scale);
        }
    }
}

fn add_emission_scaled(
    t: &mut TransferMatrix,
    from: usize,
    to: usize,
    emission: &KernelEmission,
    scale: f64,
) {
    for (l, m) in emission.moments.iter().enumerate() {
        t.add(l, from, to, m * scale);
    }
}

/// Result of [`verify_transfer_matrix`].
#[derive(Debug, Clone)]
pub struct VerificationReport {
    pub scatter_budget_ok: bool,
    pub mu_bar_in_range: bool,
    pub adjoint_is_transpose: bool,
    pub reciprocity_sum_rule_ok: bool,
    /// Gate 9: the annihilation-photon production is a pair-channel PRODUCTION
    /// — present, non-negative, zero for photon groups wholly below the 1.022
    /// MeV threshold, and bounded by the photon's non-scatter removal
    /// (`A/2 ≤ σ_t − σ_s`), which is where its pair σ lives.
    pub annihilation_ok: bool,
    pub max_budget_excess: f64,
    pub worst_mu_bar: f64,
}

impl VerificationReport {
    pub fn all_ok(&self) -> bool {
        self.scatter_budget_ok
            && self.mu_bar_in_range
            && self.adjoint_is_transpose
            && self.reciprocity_sum_rule_ok
            && self.annihilation_ok
    }
}

/// `[lo, hi)` global index range of the same particle block as `from`.
fn block_range(layout: &CoupledLayout, from: usize) -> (usize, usize) {
    if from < layout.n_e {
        (0, layout.n_e)
    } else if from < layout.n_e + layout.n_g {
        (layout.n_e, layout.n_e + layout.n_g)
    } else if from < layout.alpha(0) {
        // Proton and neutron share one budget block here (p↔n transfers have
        // always been checked together).
        (layout.n_e + layout.n_g, layout.alpha(0))
    } else if from < layout.he3(0) {
        (layout.alpha(0), layout.he3(0))
    } else if from < layout.deuteron(0) {
        (layout.he3(0), layout.deuteron(0))
    } else if from < layout.triton(0) {
        (layout.deuteron(0), layout.triton(0))
    } else {
        (layout.triton(0), layout.total())
    }
}

/// Sum over outgoing groups in the SAME particle block of moment `l`.
fn same_block_out_sum(m: &CoupledMatrices, l: usize, from: usize) -> f64 {
    let (lo, hi) = block_range(&m.layout, from);
    (lo..hi).map(|to| m.t_forward.get(l, from, to)).sum()
}

/// Gate 9 of [`verify_transfer_matrix`].
fn annihilation_gate(m: &CoupledMatrices) -> bool {
    let n_g = m.layout.n_g;
    if m.annihilation_gamma.len() != n_g {
        return false;
    }
    let threshold_ev = 2.0 * kernels::ELECTRON_REST_MEV * 1.0e6;
    (0..n_g).all(|g| {
        let a = m.annihilation_gamma[g];
        let from = m.layout.photon(g);
        let upper_ev = m.group_bounds_g[g];
        let removal = m.sigma_total[from] - m.sigma_scatter[from];
        a.is_finite()
            && a >= 0.0
            && (upper_ev > threshold_ev || a == 0.0)
            && 0.5 * a <= removal + 1e-9 * (1.0 + m.sigma_total[from])
    })
}

/// Verify the assembled matrices against the required physical sum rules.
///
/// The scatter budget and mean-cosine checks are evaluated on the
/// *like-particle* (same-block) scattering only; cross-particle production
/// (recoil electrons, bremsstrahlung photons, pair leptons) is a source term
/// and is intentionally excluded from the scattering budget.
pub fn verify_transfer_matrix(m: &CoupledMatrices) -> VerificationReport {
    let n = m.t_forward.n_groups;
    let tol = 1e-9;
    let scatter_total = &m.sigma_scatter;

    // Gate 5: scatter budget sum_{g' in block} T[0,g->g'] <= Sigma_s(g).
    let mut max_budget_excess = 0.0_f64;
    for g in 0..n {
        let out0 = same_block_out_sum(m, 0, g);
        let excess = out0 - scatter_total[g];
        if excess > max_budget_excess {
            max_budget_excess = excess;
        }
    }
    let scatter_budget_ok =
        max_budget_excess <= 1e-6 * (1.0 + scatter_total.iter().cloned().fold(0.0, f64::max));

    // Gate 4: mu_bar = P1/P0 in [-1, 1] per source group (same-block scatter).
    let mut mu_bar_in_range = true;
    let mut worst_mu_bar = 0.0_f64;
    if m.l_max >= 1 {
        for g in 0..n {
            let p0 = same_block_out_sum(m, 0, g);
            if p0 > tol {
                let mu = same_block_out_sum(m, 1, g) / p0;
                if mu.abs() > worst_mu_bar.abs() {
                    worst_mu_bar = mu;
                }
                if !(-1.0 - 1e-6..=1.0 + 1e-6).contains(&mu) {
                    mu_bar_in_range = false;
                }
            }
        }
    }

    // Gate 6: adjoint is the per-moment transpose.
    let mut adjoint_is_transpose = true;
    'outer: for l in 0..=m.l_max {
        for a in 0..n {
            for b in 0..n {
                if (m.t_adjoint.get(l, a, b) - m.t_forward.get(l, b, a)).abs() > tol {
                    adjoint_is_transpose = false;
                    break 'outer;
                }
            }
        }
    }

    // Gate 7: reciprocity sum rule — forward row sums equal adjoint column sums.
    let mut reciprocity_sum_rule_ok = true;
    'recip: for l in 0..=m.l_max {
        for g in 0..n {
            let fwd_row: f64 = (0..n).map(|to| m.t_forward.get(l, g, to)).sum();
            let adj_col: f64 = (0..n).map(|from| m.t_adjoint.get(l, from, g)).sum();
            if (fwd_row - adj_col).abs() > tol {
                reciprocity_sum_rule_ok = false;
                break 'recip;
            }
        }
    }

    // Gate 9: annihilation production accounted as a pair-channel production,
    // outside the scatter budget of gate 5 (which therefore stays scatter-only).
    let annihilation_ok = annihilation_gate(m);

    VerificationReport {
        scatter_budget_ok,
        mu_bar_in_range,
        adjoint_is_transpose,
        reciprocity_sum_rule_ok,
        annihilation_ok,
        max_budget_excess,
        worst_mu_bar,
    }
}

/// # Test category: multigroup matrix generation and adjoint symmetry
///
/// Invariants tested:
/// - Adjoint matrix equals the transpose of the forward matrix (swaps blocks).
/// - Verification report passes all checks on a freshly generated set.
/// - Transport correction Σ_tr is clipped below the total cross section.
/// - Coupled electron-photon blocks are non-empty.
#[cfg(test)]
mod tests {
    use super::*;

    fn tiny_structures() -> (GroupStructure, GroupStructure, GroupStructure) {
        (
            GroupStructure::make_log_structure(1.0e3, 1.0e8, 20),
            GroupStructure::make_log_structure(1.0e3, 1.0e8, 20),
            GroupStructure::make_log_structure(1.0e3, 2.0e9, 10),
        )
    }

    fn synthetic_xs() -> (ElectronGroupXS, PhotonGroupXS, HadronGroupXS) {
        let ne = 20;
        let ng = 20;
        let nh = 10;
        let e_xs = ElectronGroupXS {
            elastic: vec![0.5; ne],
            mu_bar: vec![0.8; ne],
            bremsstrahlung: vec![0.05; ne],
            slowdown: vec![0.2; ne],

            brems_spectra_y: Vec::new(),
        };
        let g_xs = PhotonGroupXS {
            compton: vec![0.1; ng],
            // Pair only above its 1.022 MeV threshold: on the 1 keV–100 MeV
            // 20-group mesh that is groups 0..8 (upper bounds 100 MeV … 1.78
            // MeV). A pair σ below threshold is unphysical, and gate 9 now says so.
            pair: (0..ng).map(|g| if g < 8 { 0.02 } else { 0.0 }).collect(),
            photoelectric: vec![0.03; ng],
            photoelectrons: Vec::new(),
            photoelectric_binding_ev: Vec::new(),
            fluorescence: Vec::new(),
        };
        let h_xs = HadronGroupXS {
            elastic: vec![0.3; nh],
            mu_bar: vec![0.1; nh],
            inelastic: vec![0.05; nh],
            csda: vec![0.0; nh],
            capture: vec![0.0; nh],
            fine_total: Vec::new(),
        };
        (e_xs, g_xs, h_xs)
    }

    /// Synthetic hadron→photon production: every hadron group emits 0.5 γ per
    /// nonelastic reaction, spread evenly over the photon mesh. Exercises the
    /// p→γ / n→γ cross-block deposit (and its transpose) in the verification
    /// gates, which is what caught nothing before the channel existed.
    fn synthetic_hadron_photon(
        n_h: usize,
        n_g: usize,
    ) -> crate::multigroup::mixing::HadronPhotonProduction {
        crate::multigroup::mixing::HadronPhotonProduction {
            yield_by_group: vec![0.5; n_h],
            emission: vec![vec![1.0 / n_g as f64; n_g]; n_h],
            // Forward-peaked, so the gates also exercise a non-zero l=1 on a
            // cross-block production rather than only the isotropic case.
            mu_bar: vec![vec![0.6; n_g]; n_h],
        }
    }

    fn build_test() -> CoupledMatrices {
        let (gse, gsg, gsh) = tiny_structures();
        let (e_xs, g_xs, h_xs) = synthetic_xs();
        let hp = synthetic_hadron_photon(gsh.n_groups(), gsg.n_groups());
        // Neutron block on the same mesh: neutron nuclear XS with no stopping, so
        // the verification gate exercises the full e/γ/proton/neutron operator.
        let n_xs = HadronGroupXS {
            elastic: h_xs.elastic.clone(),
            mu_bar: h_xs.mu_bar.clone(),
            inelastic: h_xs.inelastic.clone(),
            csda: vec![0.0; gsh.n_groups()],
            // Part of the non-elastic is capture (absorption + capture-γ), exercising
            // the n→γ cross-block path in the verification gate.
            capture: vec![0.02; gsh.n_groups()],
            fine_total: Vec::new(),
        };
        build_coupled(
            182,
            &gse,
            &gsg,
            &gsh,
            &e_xs,
            &g_xs,
            &h_xs,
            Some(&hp),
            Some(NeutronBlock {
                gs_n: &gsh,
                n_xs: &n_xs,
                xi: 0.1,
                np: None,
                pn: None,
                pp: None,
                ng: Some(&hp),
                nn: None,
                channels: None,
            }),
            None,
            3,
        )
    }

    /// Synthetic helium blocks on the 10-group hadron mesh: removal + CSDA,
    /// α→(p, n, α, ³He, γ) production. The verification gates must still pass
    /// (same-species helium production counted in the scatter budget, helium→p
    /// as cross-block production), and the transpose must carry p→α importance.
    #[test]
    fn helium_blocks_assemble_verify_and_transpose() {
        use crate::multigroup::mixing::PnProduction;
        let (gse, gsg, gsh) = tiny_structures();
        let (e_xs, g_xs, h_xs) = synthetic_xs();
        let nh = gsh.n_groups();
        let gsa = GroupStructure {
            bounds_ev: gsh.bounds_ev.iter().map(|b| 4.0 * b).collect(),
        };
        let gs3 = GroupStructure {
            bounds_ev: gsh.bounds_ev.iter().map(|b| 3.0 * b).collect(),
        };
        let ion_xs = HadronGroupXS {
            elastic: vec![0.0; nh],
            mu_bar: vec![0.0; nh],
            inelastic: vec![0.02; nh],
            csda: vec![3.0; nh],
            capture: vec![0.0; nh],
            fine_total: Vec::new(),
        };
        let prod = |n_out: usize, y: f64| PnProduction {
            yield_by_group: vec![y; nh],
            emission: vec![vec![1.0 / n_out as f64; n_out]; nh],
            mu_bar: vec![vec![0.5; n_out]; nh],
        };
        let (to_p, to_n, to_a, to_h) = (prod(nh, 2.0), prod(nh, 3.0), prod(nh, 0.6), prod(nh, 0.1));
        let (to_d, to_t) = (prod(nh, 0.3), prod(nh, 0.05));
        let gsd = GroupStructure {
            bounds_ev: gsh.bounds_ev.iter().map(|b| 2.0 * b).collect(),
        };
        let local = vec![4.5; nh];
        let hp = synthetic_hadron_photon(nh, gsg.n_groups());
        let block = |gs| IonBlock {
            gs,
            xs: &ion_xs,
            to_proton: Some(&to_p),
            to_neutron: Some(&to_n),
            to_alpha: Some(&to_a),
            to_he3: Some(&to_h),
            to_deuteron: Some(&to_d),
            to_triton: Some(&to_t),
            to_photon: Some(&hp),
            local_mev: Some(&local),
        };
        let (p_a, p_d) = (prod(nh, 0.25), prod(nh, 0.1));
        let n_xs = HadronGroupXS {
            capture: vec![0.0; nh],
            fine_total: Vec::new(),
            ..h_xs.clone()
        };
        let m = build_coupled(
            182,
            &gse,
            &gsg,
            &gsh,
            &e_xs,
            &g_xs,
            &h_xs,
            Some(&hp),
            Some(NeutronBlock {
                gs_n: &gsh,
                n_xs: &n_xs,
                xi: 0.1,
                np: None,
                pn: None,
                pp: None,
                ng: None,
                nn: None,
                channels: None,
            }),
            Some(HeliumBlocks {
                alpha: block(&gsa),
                he3: block(&gs3),
                deuteron: Some(block(&gsd)),
                triton: Some(block(&gs3)),
                from_proton: Some(ProtonIonProduction {
                    to_alpha: Some(&p_a),
                    to_he3: None,
                    to_deuteron: Some(&p_d),
                    to_triton: None,
                }),
                from_neutron: None,
            }),
            3,
        );
        let l = m.layout;
        assert_eq!((l.n_a, l.n_h3, l.n_d, l.n_t), (nh, nh, nh, nh));
        assert_eq!(l.total(), 20 + 20 + 3 * nh + 3 * nh);
        assert_eq!(l.triton(nh), l.total());
        let report = verify_transfer_matrix(&m);
        assert!(report.all_ok(), "{report:?}");
        // Removal = inelastic + CSDA on every light-ion group, and the local
        // deposit is recorded for each (zero elsewhere).
        for g in 0..nh {
            for from in [l.alpha(g), l.he3(g), l.deuteron(g), l.triton(g)] {
                assert!((m.sigma_total[from] - 3.02).abs() < 1e-12);
                assert_eq!(m.nuclear_local_mev[from], 4.5);
            }
            assert_eq!(m.nuclear_local_mev[l.hadron(g)], 0.0);
        }
        // α → p production = σ·y_p, and the adjoint carries it back p → α.
        let a0 = l.alpha(0);
        let to_protons: f64 = (0..nh).map(|g| m.t_forward.get(0, a0, l.hadron(g))).sum();
        assert!((to_protons - 0.02 * 2.0).abs() < 1e-12, "{to_protons}");
        let back: f64 = (0..nh).map(|g| m.t_adjoint.get(0, l.hadron(g), a0)).sum();
        assert!((back - to_protons).abs() < 1e-15);
        // CSDA neighbour element inside the alpha block, none across into ³He.
        assert!(m.t_forward.get(0, a0, a0 + 1) > 3.0 - 1e-9);
        assert_eq!(m.t_forward.get(0, l.alpha(nh - 1), l.he3(0)), {
            // only the α→³He production lands there
            0.02 * 0.1 / nh as f64
        });
        // α → d production into the deuteron block, d → d raises the budget.
        let to_d_sum: f64 = (0..nh).map(|g| m.t_forward.get(0, a0, l.deuteron(g))).sum();
        assert!((to_d_sum - 0.02 * 0.3).abs() < 1e-12, "{to_d_sum}");
        // p → α and p → d: σ_in(p)·y, nothing into ³He / t (no table given).
        let p0 = l.hadron(0);
        let p_to_a: f64 = (0..nh).map(|g| m.t_forward.get(0, p0, l.alpha(g))).sum();
        let p_to_d: f64 = (0..nh).map(|g| m.t_forward.get(0, p0, l.deuteron(g))).sum();
        let p_to_h3: f64 = (0..nh).map(|g| m.t_forward.get(0, p0, l.he3(g))).sum();
        assert!(
            (p_to_a - h_xs.inelastic[0] * 0.25).abs() < 1e-12,
            "{p_to_a}"
        );
        assert!((p_to_d - h_xs.inelastic[0] * 0.1).abs() < 1e-12, "{p_to_d}");
        assert_eq!(p_to_h3, 0.0);
    }

    /// Without d / t blocks the layout is the schema-2 one: same group count
    /// as before, no local-deposit vector.
    #[test]
    fn helium_only_layout_is_schema_2() {
        let (gse, gsg, gsh) = tiny_structures();
        let (e_xs, g_xs, h_xs) = synthetic_xs();
        let nh = gsh.n_groups();
        let gsa = GroupStructure {
            bounds_ev: gsh.bounds_ev.iter().map(|b| 4.0 * b).collect(),
        };
        let ion_xs = HadronGroupXS {
            elastic: vec![0.0; nh],
            mu_bar: vec![0.0; nh],
            inelastic: vec![0.02; nh],
            csda: vec![3.0; nh],
            capture: vec![0.0; nh],
            fine_total: Vec::new(),
        };
        let block = |gs| IonBlock {
            gs,
            xs: &ion_xs,
            to_proton: None,
            to_neutron: None,
            to_alpha: None,
            to_he3: None,
            to_deuteron: None,
            to_triton: None,
            to_photon: None,
            local_mev: None,
        };
        let m = build_coupled(
            182,
            &gse,
            &gsg,
            &gsh,
            &e_xs,
            &g_xs,
            &h_xs,
            None,
            None,
            Some(HeliumBlocks {
                alpha: block(&gsa),
                he3: block(&gsa),
                deuteron: None,
                triton: None,
                from_proton: None,
                from_neutron: None,
            }),
            1,
        );
        assert_eq!((m.layout.n_d, m.layout.n_t), (0, 0));
        assert_eq!(m.layout.total(), 40 + 3 * nh);
        assert!(m.nuclear_local_mev.is_empty());
    }

    /// The hadron blocks must actually source the photon block. Before the
    /// MF6 MT5 ZAP=0 channel existed, `T[p→γ]` was identically zero — and no
    /// gate in this file noticed, because none of them looked.
    #[test]
    fn hadron_blocks_source_photons_and_transpose_back() {
        let m = build_test();
        let layout = m.layout;
        let p_from = layout.hadron(0);
        let n_from = layout.neutron(0);
        let p_to_gamma: f64 = (0..layout.n_g)
            .map(|g| m.t_forward.get(0, p_from, layout.photon(g)))
            .sum();
        let n_to_gamma: f64 = (0..layout.n_g)
            .map(|g| m.t_forward.get(0, n_from, layout.photon(g)))
            .sum();
        assert!(p_to_gamma > 0.0, "proton block must produce photons");
        assert!(n_to_gamma > 0.0, "neutron block must produce photons");
        // The adjoint operator is the transpose, so γ→p importance must exist.
        let gamma_to_p: f64 = (0..layout.n_g)
            .map(|g| m.t_adjoint.get(0, layout.photon(g), p_from))
            .sum();
        assert!(
            (gamma_to_p - p_to_gamma).abs() <= 1e-12 * p_to_gamma.max(1.0),
            "adjoint γ→p {gamma_to_p} must equal forward p→γ {p_to_gamma}"
        );
    }

    // Gate 6: adjoint == transpose; off-diagonal e<->g blocks swap.
    #[test]
    fn adjoint_is_transpose_and_swaps_blocks() {
        let m = build_test();
        let layout = m.layout;
        // Forward has electron->photon (brems) entries.
        let e_from = layout.electron(0);
        let some_photon = layout.photon(10);
        let fwd_eg: f64 = (0..layout.n_g)
            .map(|gg| m.t_forward.get(0, e_from, layout.photon(gg)))
            .sum();
        assert!(fwd_eg > 0.0, "expected forward e->g brems coupling");
        // After transpose, that coupling appears as photon->electron (adjoint).
        let adj_ge = m.t_adjoint.get(0, some_photon, e_from);
        assert_eq!(adj_ge, m.t_forward.get(0, e_from, some_photon));
    }

    // Gates 4,5,6,7 via the verifier.
    #[test]
    fn verification_report_passes_all_checks() {
        let m = build_test();
        let report = verify_transfer_matrix(&m);
        assert!(
            report.scatter_budget_ok,
            "budget excess {}",
            report.max_budget_excess
        );
        assert!(
            report.mu_bar_in_range,
            "worst mu_bar {}",
            report.worst_mu_bar
        );
        assert!(report.adjoint_is_transpose);
        assert!(report.reciprocity_sum_rule_ok);
    }

    /// Positron annihilation: two 0.511 MeV photons per pair event, stored as
    /// the production vector `2·Σ_pair` per photon group — present wherever the
    /// pair channel is, absent wholly below the 1.022 MeV threshold, and NOT in
    /// the photon→photon row (whose out-sum stays Compton's, so gate 5 keeps
    /// meaning "like-particle scatter").
    #[test]
    fn annihilation_production_is_two_sigma_pair_outside_the_scatter_row() {
        let (gse, gsg, gsh) = tiny_structures();
        let (e_xs, mut g_xs, h_xs) = synthetic_xs();
        // Physical pair: zero for groups wholly below threshold.
        let threshold_ev = 2.0 * kernels::ELECTRON_REST_MEV * 1.0e6;
        for g in 0..gsg.n_groups() {
            if gsg.bounds_ev[g] <= threshold_ev {
                g_xs.pair[g] = 0.0;
            }
        }
        let m = build_coupled(
            182, &gse, &gsg, &gsh, &e_xs, &g_xs, &h_xs, None, None, None, 3,
        );
        assert_eq!(m.annihilation_gamma.len(), m.layout.n_g);
        let mut n_above = 0;
        for g in 0..m.layout.n_g {
            assert!(
                (m.annihilation_gamma[g] - 2.0 * g_xs.pair[g]).abs() < 1e-15,
                "group {g}: A = {} vs 2·σ_pair = {}",
                m.annihilation_gamma[g],
                2.0 * g_xs.pair[g]
            );
            if gsg.bounds_ev[g] <= threshold_ev {
                assert_eq!(m.annihilation_gamma[g], 0.0, "below threshold: group {g}");
            } else {
                n_above += 1;
                assert!(m.annihilation_gamma[g] > 0.0);
            }
            // The photon→photon row carries Compton only.
            let from = m.layout.photon(g);
            let same: f64 = (0..m.layout.n_g)
                .map(|to| m.t_forward.get(0, from, m.layout.photon(to)))
                .sum();
            assert!(
                (same - g_xs.compton[g]).abs() <= 1e-12 * g_xs.compton[g].max(1.0),
                "group {g}: photon→photon out-sum {same} must be σ_Compton {}",
                g_xs.compton[g]
            );
        }
        assert!(n_above > 0, "the test mesh must reach above 1.022 MeV");
        // The 0.511 MeV photon group exists on this mesh and is below threshold
        // itself, so an annihilation photon can never re-pair.
        let ga = gsg
            .group_index(kernels::ELECTRON_REST_MEV * 1.0e6)
            .expect("0.511 MeV group");
        assert_eq!(m.annihilation_gamma[ga], 0.0);
        let report = verify_transfer_matrix(&m);
        assert!(report.all_ok(), "{report:?}");
    }

    /// Gate 9 must reject a production that is not a pair production: below
    /// threshold, negative, larger than the photon's non-scatter removal, or
    /// missing.
    #[test]
    fn annihilation_gate_rejects_unphysical_production() {
        let base = build_test();
        assert!(verify_transfer_matrix(&base).annihilation_ok);
        let n_g = base.layout.n_g;
        let mut low = base.clone();
        low.annihilation_gamma[n_g - 1] = 1e-3; // the 1 keV group
        assert!(!verify_transfer_matrix(&low).annihilation_ok);
        let mut neg = base.clone();
        neg.annihilation_gamma[0] = -1e-3;
        assert!(!verify_transfer_matrix(&neg).annihilation_ok);
        let mut big = base.clone();
        big.annihilation_gamma[0] = 4.0 * base.sigma_total[base.layout.photon(0)];
        assert!(!verify_transfer_matrix(&big).annihilation_ok);
        let mut missing = base.clone();
        missing.annihilation_gamma.clear();
        assert!(!verify_transfer_matrix(&missing).annihilation_ok);
    }

    // Gate 4: transport correction <= total and non-negative.
    #[test]
    fn transport_correction_is_clipped_and_below_total() {
        let m = build_test();
        for g in 0..m.t_forward.n_groups {
            assert!(m.sigma_transport[g] >= 0.0);
            assert!(m.sigma_transport[g] <= m.sigma_total[g] + 1e-9);
        }
    }

    // Regression: the electron slowing-down cascade must stay sub-critical.
    //
    // The transport correction subtracts only the WITHIN-GROUP (diagonal) l=1
    // moment. If it instead subtracts the whole same-block l=1 row (the previous
    // bug), the forward-peaked slowing-down l=1 (mu_bar ~ 0.95) guts
    // Sigma_tr while leaving the full l=0 down-scatter source, so the
    // down-scatter/removal gain exceeds 1 and the coupled electron solve blows up
    // (~2.5x per group, ~10^60 over the electron set). For the synthetic XS
    // (elastic 0.5 @ mu 0.8, slowdown 0.2) the diagonal-only correction gives
    // Sigma_tr ~ 0.35 and down-scatter 0.2 (ratio 0.57 < 1); the block-sum bug
    // gives Sigma_tr ~ 0.16 (ratio 1.25 > 1).
    #[test]
    fn electron_slowing_down_cascade_is_subcritical() {
        let m = build_test();
        let layout = m.layout;
        for ge in 0..(layout.n_e - 1) {
            let from = layout.electron(ge);
            let next = layout.electron(ge + 1);
            // l=0 same-block down-scatter into the next-lower electron group.
            let down = m.t_forward.get(0, from, next);
            let next_removal = m.sigma_transport[next];
            assert!(
                down < next_removal,
                "electron group {ge}: slowing-down down-scatter {down} >= next-group \
                 transport removal {next_removal} (super-critical cascade => blow-up)"
            );
        }
    }

    // Gate 8: coupled blocks populated (e->g brems and g->e Compton/pair/PE).
    #[test]
    fn coupled_blocks_are_non_empty() {
        let m = build_test();
        let layout = m.layout;
        let mut eg = 0.0;
        let mut ge = 0.0;
        for ge_i in 0..layout.n_e {
            for gg in 0..layout.n_g {
                eg += m.t_forward.get(0, layout.electron(ge_i), layout.photon(gg));
                ge += m.t_forward.get(0, layout.photon(gg), layout.electron(ge_i));
            }
        }
        assert!(eg > 0.0, "e->g block must be populated");
        assert!(ge > 0.0, "g->e block must be populated");
    }
}
