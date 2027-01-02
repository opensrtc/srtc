//! Deterministic per-ray spectrum propagation.
//!
//! The raytrace's transport (both the dose and `MODE=SPECTRUM`, and the
//! heavy-ion depth sweep): propagate the external differential spectrum along
//! each ray's material segments using precomputed per-material lookup tables
//! (CSDA range algebra, nuclear-removal optical depth, secondary-production
//! kernels), then fold the transmitted per-species spectra with a thin-slab
//! detector response. A dose-depth curve, if loaded, is only a cross-check.
//!
//! The physics deliberately mirrors the 1D forward Monte Carlo
//! (`transport::TransportEngine`, StraightAhead geometry) mechanism by
//! mechanism, replacing sampling with expectation values over the *same*
//! samplers and tables:
//!
//! * charged CSDA with total stopping power (`em_stopping.h5`, from the
//!   PSTAR/ESTAR-equivalent database in `data/reference/stopping`),
//!   folded into range tables so segment traversal is exact range algebra;
//! * proton nuclear removal by the same reaction cross sections the MC uses
//!   for its mean free path, with reaction products re-injected from a
//!   fixed-seed expectation of `interaction::hadronic::sample_reaction`;
//! * electron radiative/collision split (the material's own radiative / total stopping, `PhysicsTables::electron_radiative_fraction`, as the MC's `split_continuous_loss`)
//!   feeding the analytic `dN/dk = ΔE_rad/(k·(k_max−k_min))` photon spectrum the
//!   MC sampler reproduces, plus the MC's fixed-fraction δ-ray source;
//! * heavy ions (any source species other than p/e/γ/n, alphas included):
//!   range from the material's ASTAR alpha curve for helium and z²·S_p(E/A)
//!   for z > 2, and removal by the same total reaction σ the MC
//!   uses (the Geant4 `_g4ion` tables, analytic fallback for Z > 28), but the
//!   removed weight is discarded — no fragments or light ions are re-injected;
//! * photon transport with the MC's process mix: free flight against the total
//!   cross section, then photoelectric absorbs, Compton re-injects the
//!   isotropic-scatter downgraded photon + recoil electron (the MC sampler's
//!   uniform cosθ, not Klein–Nishina), pair production injects two electrons;
//! * thin-slab detector response [MeV·cm²/g]: charged `min(S·ρt, E)/ρt`,
//!   photon `μ·⟨edep⟩` (Klein–Nishina expected deposit), neutron the
//!   material's kerma factor (`PhysicsTables::neutron_kerma`), as the 1D
//!   detector and the 3D adjoint's response use.
//!
//! Known v1 approximations (see docs/RAYTRACE_DETERMINISTIC.md): straight-ahead
//! transport; neutrons attenuate by their total σ (elastic included) without
//! re-injection; proton reaction products other than p/e/γ/n (d, t, ³He, α,
//! heavier recoils) are dropped; ion reaction products are dropped entirely.
//! The 1D MC transports all of these, so GCR light-fragment dose is missing
//! here.

use std::collections::HashMap;

use anyhow::{bail, Context, Result};
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;

use crate::io::TransportGeometry;
use crate::physics::cuts::ParticleCuts;
use crate::physics::interaction::hadronic;
use crate::physics::lepton::photon::mechanisms::{compton, pair_production};
use crate::physics::{MaterialKind, ParticleKind, PhysicsTables};

use super::let_spectrum::{self, LetGrid};
use super::path::MaterialSegment;

/// 1 MeV/g deposited = 1.602e-8 rad.
pub const RAD_PER_MEV_G: f64 = 1.602_176_634e-8;

const ELECTRON_REST_MEV: f64 = 0.511;
/// Fine energy grid resolution (states, output spectra, response fold).
const FINE_BINS: usize = 256;
/// Coarse resolution of the nuclear secondary-production kernel.
const COARSE_BINS: usize = 48;
/// Fixed-seed samples per (material, energy) kernel entry.
const KERNEL_SAMPLES: usize = 512;
/// Default characteristics tracing a primary source spectrum.
pub const DEFAULT_CHARACTERISTICS: usize = 512;
/// Substeps across the whole ray path (allocated to segments by areal share).
const SUBSTEP_TARGET: usize = 128;
/// The 1D `Spherical4Pi` photon cone factor (`spherical_4pi::photon_transmission`).
const SPHERICAL_PHOTON_TRANSMISSION: f64 = 0.35;
/// Binned states the march carries: the four [`Species`], then the electrons
/// photons make in the shield, kept apart under the spherical exit correction
/// because they belong in the electron SPECTRUM but not in the dose (the photon
/// response is the kerma, which already is their dose). Empty when straight
/// ahead, where they ride in the electron state as they always did.
const N_STATES: usize = 5;
const PHOTON_ELECTRONS: usize = 4;
const SUBSTEPS_PER_SEGMENT_MIN: usize = 2;
const SUBSTEPS_PER_SEGMENT_MAX: usize = 64;
/// The MC's continuous-step energy fraction; sets the δ-ray emission cadence.
const MC_STEP_FRACTION: f64 = 0.03;
/// The MC's per-step δ-ray share of collision loss (`transport::transport_history`).
const DELTA_RAY_FRACTION: f64 = 0.025;
/// Integration refinement between fine-grid edges for range/optical-depth tables.
const EDGE_SUBSAMPLES: usize = 4;

/// Species with a marched spectrum state. Reaction products of other kinds
/// (deuterons, tritons, He) are dropped — short-ranged, small dose share.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Species {
    Proton,
    Electron,
    Photon,
    Neutron,
}

pub const SPECIES: [Species; 4] = [
    Species::Proton,
    Species::Electron,
    Species::Photon,
    Species::Neutron,
];

impl Species {
    pub fn kind(self) -> ParticleKind {
        match self {
            Species::Proton => ParticleKind::Proton,
            Species::Electron => ParticleKind::Electron,
            Species::Photon => ParticleKind::Photon,
            Species::Neutron => ParticleKind::Neutron,
        }
    }

    fn from_kind(kind: ParticleKind) -> Option<Self> {
        match kind {
            ParticleKind::Proton => Some(Species::Proton),
            ParticleKind::Electron => Some(Species::Electron),
            ParticleKind::Photon => Some(Species::Photon),
            ParticleKind::Neutron => Some(Species::Neutron),
            _ => None,
        }
    }

    pub fn index(self) -> usize {
        match self {
            Species::Proton => 0,
            Species::Electron => 1,
            Species::Photon => 2,
            Species::Neutron => 3,
        }
    }
}

/// Log-spaced energy grid [MeV].
#[derive(Debug, Clone)]
pub struct EnergyGrid {
    edges: Vec<f64>,
    /// `ln` of the first and last edge, and `ln(high/low)` of every bin: read
    /// for every bin of every path step, so worked out once.
    log_min: f64,
    log_max: f64,
    ln_ratio: Vec<f64>,
}

impl EnergyGrid {
    fn new(e_min: f64, e_max: f64, n_bins: usize) -> Self {
        let log_min = e_min.ln();
        let log_max = e_max.ln();
        let edges = (0..=n_bins)
            .map(|i| (log_min + (log_max - log_min) * i as f64 / n_bins as f64).exp())
            .collect::<Vec<f64>>();
        Self {
            log_min: edges[0].ln(),
            log_max: edges[n_bins].ln(),
            ln_ratio: edges.windows(2).map(|w| (w[1] / w[0]).ln()).collect(),
            edges,
        }
    }

    pub fn n_bins(&self) -> usize {
        self.edges.len() - 1
    }

    pub fn edges(&self) -> &[f64] {
        &self.edges
    }

    pub fn low(&self, i: usize) -> f64 {
        self.edges[i]
    }

    pub fn high(&self, i: usize) -> f64 {
        self.edges[i + 1]
    }

    pub fn mid(&self, i: usize) -> f64 {
        (self.edges[i] * self.edges[i + 1]).sqrt()
    }

    fn e_min(&self) -> f64 {
        self.edges[0]
    }

    fn e_max(&self) -> f64 {
        *self.edges.last().unwrap()
    }

    /// Bin containing `e`, clamped at the top (None below the floor).
    fn bin_of(&self, e: f64) -> Option<usize> {
        if e < self.e_min() {
            return None;
        }
        if e >= self.e_max() {
            return Some(self.n_bins() - 1);
        }
        let t = (e.ln() - self.log_min) / (self.log_max - self.log_min);
        Some(((t * self.n_bins() as f64) as usize).min(self.n_bins() - 1))
    }
}

/// Log-log interpolation on a sorted positive curve, clamped at the ends.
fn interp_loglog(x: &[f64], y: &[f64], at: f64) -> f64 {
    debug_assert_eq!(x.len(), y.len());
    if x.is_empty() {
        return 0.0;
    }
    if at <= x[0] {
        return y[0];
    }
    if at >= x[x.len() - 1] {
        return y[y.len() - 1];
    }
    let i = match x.binary_search_by(|p| p.total_cmp(&at)) {
        Ok(i) => return y[i],
        Err(i) => i - 1,
    };
    let (x0, x1, y0, y1) = (x[i], x[i + 1], y[i], y[i + 1]);
    if y0 <= 0.0 || y1 <= 0.0 {
        let t = (at - x0) / (x1 - x0);
        return y0 + (y1 - y0) * t;
    }
    let t = (at / x0).ln() / (x1 / x0).ln();
    (y0.ln() + (y1 / y0).ln() * t).exp()
}

/// Linear-in-y, log-in-x interpolation (for cumulative tables that start at 0).
fn interp_lin_logx(x: &[f64], y: &[f64], at: f64) -> f64 {
    if at <= x[0] {
        return y[0];
    }
    if at >= x[x.len() - 1] {
        return y[y.len() - 1];
    }
    let i = match x.binary_search_by(|p| p.total_cmp(&at)) {
        Ok(i) => return y[i],
        Err(i) => i - 1,
    };
    let t = (at / x[i]).ln() / (x[i + 1] / x[i]).ln();
    y[i] + (y[i + 1] - y[i]) * t
}

/// CSDA range + removal optical depth tables for one charged species in one material.
#[derive(Debug, Clone)]
struct ChargedTables {
    /// R(E) at each fine-grid edge [g/cm²]; strictly increasing.
    range_at_edge: Vec<f64>,
    /// Removal optical depth along slowing-down, λ(E) = ∫ Σ_rem/S dE (protons;
    /// all zeros for electrons).
    lambda_at_edge: Vec<f64>,
    /// Effective tracking floor: the energy cut, and for electrons the MC's
    /// range cut (`ParticleCuts::is_electron_cut`) converted back to energy.
    e_floor: f64,
    r_floor: f64,
}

impl ChargedTables {
    fn range_at(&self, edges: &[f64], e: f64) -> f64 {
        interp_loglog(edges, &self.range_at_edge, e)
    }

    fn lambda_at(&self, edges: &[f64], e: f64) -> f64 {
        if self.lambda_at_edge[self.lambda_at_edge.len() - 1] <= 0.0 {
            return 0.0;
        }
        interp_lin_logx(edges, &self.lambda_at_edge, e)
    }

    /// Energy after traversing `d_tau` of this material, or None if it stops
    /// (falls below the tracking floor).
    fn advance(&self, edges: &[f64], e: f64, d_tau: f64) -> Option<f64> {
        if e <= self.e_floor {
            return None;
        }
        let r = self.range_at(edges, e) - d_tau;
        if r <= self.r_floor {
            return None;
        }
        Some(self.e_of_r(edges, r).max(self.e_floor))
    }

    /// Inverse range: E(R) via binary search on the monotone range table.
    fn e_of_r(&self, edges: &[f64], r: f64) -> f64 {
        let ranges = &self.range_at_edge;
        if r <= ranges[0] {
            return edges[0];
        }
        if r >= ranges[ranges.len() - 1] {
            return edges[edges.len() - 1];
        }
        let i = match ranges.binary_search_by(|p| p.total_cmp(&r)) {
            Ok(i) => return edges[i],
            Err(i) => i - 1,
        };
        let (r0, r1) = (ranges[i], ranges[i + 1]);
        let t = (r / r0).ln() / (r1 / r0).ln();
        (edges[i].ln() + (edges[i + 1] / edges[i]).ln() * t).exp()
    }
}

/// Expected secondary spectra per nuclear reaction, per coarse incident bin.
/// Built as a fixed-seed average over the MC's own reaction sampler so channel
/// probabilities, MF6 yields and emission spectra match the 1D engine exactly.
#[derive(Debug, Clone, Default)]
struct ProductKernel {
    /// `[coarse_incident][species][coarse_secondary]` → weight per reaction.
    rows: Vec<[Vec<f64>; 4]>,
}

/// Every table the march needs for one material, built from that material's
/// own data (`PhysicsTables::require_material` refuses a material the library
/// lacks; nothing is borrowed from another material).
///
/// **Cached once per engine.** [`DeterministicEngine::build`] builds one
/// `MaterialTables` per distinct material in the scene and keeps them in
/// `DeterministicEngine::materials`; every ray, every layer and every depth of a
/// sweep that crosses that material reads the same tables. Nothing here depends
/// on a segment's thickness — the thickness enters only through the range
/// algebra in [`ChargedTables::advance`] and the per-substep [`ChargedStep`].
#[derive(Debug, Clone)]
struct MaterialTables {
    proton: ChargedTables,
    electron: ChargedTables,
    /// One entry per ion species carried by the sources, in the engine's
    /// `ion_kinds` order. Built only for ions actually present: a GCR
    /// environment is ~28 species and most scenes have several materials, so
    /// building the cross product unconditionally would dominate setup.
    ///
    /// `lambda_at_edge` here is the total-reaction optical depth from
    /// `macroscopic_sigma_cm2_g`, which reads the ion's Geant4 `_g4ion` table
    /// (same-Z isotope mapping) and falls back to `analytic_sigma_barn` only
    /// for an ion with no table — so ion attenuation needs no separate code
    /// path from the proton one.
    ions: Vec<ChargedTables>,
    /// Photon total cross section at fine-bin midpoints [cm²/g] (the MC's
    /// free-flight `photon_total_cm2_g`).
    photon_mu: Vec<f64>,
    /// Process shares among the sampled partials (photoelectric implicit:
    /// `1 − compton − pair`); pair zeroed below threshold like the MC sampler.
    photon_compton_frac: Vec<f64>,
    photon_pair_frac: Vec<f64>,
    /// Neutron removal cross section at fine-bin midpoints [cm²/g].
    neutron_sigma: Vec<f64>,
    /// Radiative share of the electron's continuous loss at fine-bin midpoints
    /// (`PhysicsTables::electron_radiative_fraction`: the material's own
    /// radiative over total stopping), what the MC's `split_continuous_loss` uses.
    electron_radiative_frac: Vec<f64>,
    /// Electron elastic transport cross section at fine-bin midpoints [cm²/g],
    /// or None where the library has none (Highland alone is used then). Only
    /// the spherical exit correction reads it.
    electron_transport: Vec<Option<f64>>,
    proton_products: ProductKernel,
}

/// Compton redistribution rows (material independent): for an incident photon
/// in fine bin `j`, the scattered-photon and recoil-electron fine-bin shares.
#[derive(Debug, Clone, Default)]
struct ComptonKernel {
    photon_rows: Vec<Vec<(usize, f64)>>,
    electron_rows: Vec<Vec<(usize, f64)>>,
}

/// One source spectrum resolved into characteristics: energy `e[i]` carrying
/// the bin-integrated external fluence `w[i]` [particles/cm²/day].
#[derive(Debug, Clone)]
pub struct SourceCharacteristics {
    pub particle: ParticleKind,
    pub energy_mev: Vec<f64>,
    pub weight: Vec<f64>,
}

impl SourceCharacteristics {
    /// Resolve a deck `Spectrum` into `n` log-spaced characteristics spanning
    /// the tabulated energy range, weighted by the differential spectrum.
    pub fn from_spectrum(
        spectrum: &crate::io::Spectrum,
        particle: ParticleKind,
        n: usize,
    ) -> Result<Self> {
        let points = &spectrum.points;
        if points.len() < 2 {
            bail!("{particle:?} spectrum needs at least two points for deterministic transport");
        }
        let e_lo = points[0].0;
        let e_hi = points[points.len() - 1].0;
        if e_lo <= 0.0 || e_hi <= e_lo {
            bail!("{particle:?} spectrum has an invalid energy range [{e_lo}, {e_hi}] MeV");
        }
        let mut energy = Vec::with_capacity(n);
        let mut weight = Vec::with_capacity(n);
        let log_lo = e_lo.ln();
        let log_hi = e_hi.ln();
        for i in 0..n {
            let a = (log_lo + (log_hi - log_lo) * i as f64 / n as f64).exp();
            let b = (log_lo + (log_hi - log_lo) * (i + 1) as f64 / n as f64).exp();
            // 4-point log-trapezoid of the differential flux over [a, b].
            let mut integral = 0.0;
            let m = 4;
            let mut prev_e = a;
            let mut prev_f = spectrum.interpolate_flux(prev_e);
            for k in 1..=m {
                let e = (a.ln() + (b / a).ln() * k as f64 / m as f64).exp();
                let f = spectrum.interpolate_flux(e);
                integral += 0.5 * (prev_f + f) * (e - prev_e);
                prev_e = e;
                prev_f = f;
            }
            if integral > 0.0 {
                energy.push((a * b).sqrt());
                weight.push(integral);
            }
        }
        if energy.is_empty() {
            bail!("{particle:?} spectrum integrates to zero");
        }
        Ok(Self {
            particle,
            energy_mev: energy,
            weight,
        })
    }

    /// Drop characteristics at or below `cut_mev` (total kinetic energy).
    ///
    /// Used for the heavy-ion tracking cut: an ion born below it has a residual
    /// range too short to matter and would only distort the LET spectrum.
    pub fn retain_above(&mut self, cut_mev: f64) {
        let kept: Vec<(f64, f64)> = self
            .energy_mev
            .iter()
            .zip(&self.weight)
            .filter(|(&e, _)| e > cut_mev)
            .map(|(&e, &w)| (e, w))
            .collect();
        self.energy_mev = kept.iter().map(|(e, _)| *e).collect();
        self.weight = kept.iter().map(|(_, w)| *w).collect();
    }
}

/// One heavy-ion characteristic in flight.
///
/// Ions carry the index of the source characteristic they started as, which
/// nothing in the march needs but [`DeterministicEngine::ion_transmission`]
/// does. It survives the whole traversal for a reason worth stating: with no
/// fragment production an ion only slows and depletes, so one characteristic in
/// is exactly one characteristic out. That is what makes the heavy-ion operator
/// a transmission table -- an exit energy and a surviving weight per entry --
/// rather than the energy-to-energy matrix the proton side needs.
#[derive(Debug, Clone, Copy)]
struct IonChar {
    /// Index into `ion_kinds` / `mat.ions`.
    ion: usize,
    /// Index of the source characteristic this started as.
    source: usize,
    energy_mev: f64,
    weight: f64,
}

/// What a depth did to each heavy-ion source characteristic.
///
/// One row per (ion, source characteristic) that survived. `exit_energy_mev` is
/// where the characteristic ended up and `survival` is the fraction of its
/// weight still there, so the transmitted flux for any source strength is
/// `source_flux * survival` at `exit_energy_mev` -- no re-transport, and no
/// output binning baked in.
#[derive(Debug, Clone)]
pub struct IonTransmissionRow {
    pub ion: usize,
    pub source: usize,
    pub entry_energy_mev: f64,
    pub exit_energy_mev: f64,
    pub survival: f64,
    /// Silicon LET at the exit energy [keV/um].
    pub exit_let_si_kev_um: f64,
}

/// What arrives at the detector along one path, before the detector response
/// is applied ([`DeterministicEngine::propagate_field`]).
pub struct ArrivingField {
    states: [Vec<f64>; N_STATES],
    chars: Vec<(Species, f64, f64)>,
    ion_chars: Vec<IonChar>,
}

/// Per-species transmitted spectra and dose at the detector for one ray.
#[derive(Debug, Clone)]
pub struct RayResult {
    /// Bin-integrated fluence [particles/cm²/day] per species on the fine grid.
    ///
    /// Under the spherical exit correction the electron spectrum includes the
    /// electrons photons make in the shield, which `dose_by_species` does not
    /// count as electron dose (they are the photon dose, through its kerma
    /// response) — so folding this spectrum with an electron dose response
    /// gives more than the electron dose reported beside it.
    pub spectra: [Vec<f64>; 4],
    /// Per-ion transmitted fluence on the same fine grid, in the engine's
    /// `ion_kinds` order (empty when no ion sources were given).
    pub ion_spectra: Vec<Vec<f64>>,
    pub dose_rad_day: f64,
    pub dose_by_species: [f64; 4],
    /// Per-ion dose [rad/day], same order as `ion_spectra`.
    pub dose_by_ion: Vec<f64>,
    /// Bin-integrated flux by silicon LET, on [`LetGrid`]. Charged species only
    /// (protons and ions) — photons and neutrons carry no LET.
    pub let_diff: Vec<f64>,
}

impl RayResult {
    pub fn zero(n_bins: usize, n_ions: usize, n_let_bins: usize) -> Self {
        Self {
            spectra: std::array::from_fn(|_| vec![0.0; n_bins]),
            ion_spectra: vec![vec![0.0; n_bins]; n_ions],
            dose_rad_day: 0.0,
            dose_by_species: [0.0; 4],
            dose_by_ion: vec![0.0; n_ions],
            let_diff: vec![0.0; n_let_bins],
        }
    }

    /// Total ion dose [rad/day] across every ion species.
    pub fn dose_ion(&self) -> f64 {
        self.dose_by_ion.iter().sum()
    }

    pub fn scale(&mut self, factor: f64) {
        for spectrum in self.spectra.iter_mut().chain(self.ion_spectra.iter_mut()) {
            for v in spectrum.iter_mut() {
                *v *= factor;
            }
        }
        self.dose_rad_day *= factor;
        for v in self
            .dose_by_species
            .iter_mut()
            .chain(self.dose_by_ion.iter_mut())
            .chain(self.let_diff.iter_mut())
        {
            *v *= factor;
        }
    }

    pub fn add_scaled(&mut self, other: &RayResult, scale: f64) {
        for (mine, theirs) in self
            .spectra
            .iter_mut()
            .chain(self.ion_spectra.iter_mut())
            .zip(other.spectra.iter().chain(other.ion_spectra.iter()))
        {
            for (m, t) in mine.iter_mut().zip(theirs.iter()) {
                *m += t * scale;
            }
        }
        self.dose_rad_day += other.dose_rad_day * scale;
        for (m, t) in self
            .dose_by_species
            .iter_mut()
            .chain(self.dose_by_ion.iter_mut())
            .chain(self.let_diff.iter_mut())
            .zip(
                other
                    .dose_by_species
                    .iter()
                    .chain(other.dose_by_ion.iter())
                    .chain(other.let_diff.iter()),
            )
        {
            *m += t * scale;
        }
    }
}

/// Deterministic transport engine: precomputed tables + resolved sources.
pub struct DeterministicEngine {
    grid: EnergyGrid,
    coarse: EnergyGrid,
    /// First and last fine bin under each coarse bin.
    coarse_span: Vec<(usize, usize)>,
    cuts: ParticleCuts,
    materials: HashMap<MaterialKind, MaterialTables>,
    compton: ComptonKernel,
    /// Detector response per species at fine-bin midpoints [MeV·cm²/g].
    response: [Vec<f64>; 4],
    /// Ion species carried by the sources, in a fixed order shared by
    /// `MaterialTables::ions`, `RayResult::ion_spectra` and `ion_response`.
    ion_kinds: Vec<ParticleKind>,
    /// Detector response per ion at fine-bin midpoints [MeV·cm²/g].
    ion_response: Vec<Vec<f64>>,
    /// Detector areal thickness the responses were built for [g/cm²].
    detector_areal_g_cm2: f64,
    /// Detector stopping power at fine-bin midpoints [MeV·cm²/g] for the
    /// charged species (`None` for photons and neutrons), and per ion: what a
    /// response at another thickness is rebuilt from.
    stopping: [Option<Vec<f64>>; 4],
    ion_stopping: Vec<Vec<f64>>,
    /// Silicon LET [keV/µm] at fine-bin midpoints: `[0]` protons, then one row
    /// per ion in `ion_kinds` order. Precomputed so the fold never needs the
    /// stopping tables (which the engine deliberately does not retain).
    let_si_proton: Vec<f64>,
    let_si_ion: Vec<Vec<f64>>,
    let_grid: LetGrid,
    /// Per-ion total-energy cut [MeV] (`ion_min_energy_mev_per_nucleon × A`),
    /// in `ion_kinds` order. Below it an ion is neither transported nor tallied.
    ion_cut_mev: Vec<f64>,
    /// Fine-bin midpoints (cached for the response fold).
    mids: Vec<f64>,
    sources: Vec<SourceCharacteristics>,
    /// Exit geometry for electrons and photons; see [`Self::with_exit_geometry`].
    exit_geometry: TransportGeometry,
}

/// Correction strength for material that stands off from the detector.
///
/// `solid` is the ramp strength, fitted to solid balls: there an electron scattered
/// near the detector is still on its way out, because the ball curves away from
/// it. Behind a gap the wall is nearly flat on the scale of its own thickness, a
/// scattered electron has further to go and more are lost. The strength then goes
/// from `solid` to the far-wall strength as [`hollow_weight`] goes to 1.
///
/// The far-wall strength covers `0.60 + 0.34 s` of what separates s from 1, with s
/// = `fitted_on`, the solid ramp of its day: fitted 2026-12-22 to twenty Geant4
/// rows behind a cavity (`geant4/sphere_dose/reference/cavity_ae9`: PE, Al, Fe, Cu
/// and W, gaps of 0.3 to 29 mm), which read 0.88-1.19; with the solid strength they
/// read 1.16-4.28. The solid ramp was refitted on 2027-01-01 to single-scattering
/// rows. The cavity rows are still condensed history (`FTFP_BERT_EMZ`), so this
/// limit was left where it was.
fn standoff_strength(solid: f64, fitted_on: f64, standoff: f64) -> f64 {
    let share = (0.60 + 0.34 * fitted_on).clamp(0.0, 1.0);
    let far = fitted_on + (1.0 - fitted_on) * share;
    solid + (far - solid) * hollow_weight(standoff)
}

/// How far a standoff (`path::standoff`) is towards the far-wall limit, 0 to 1.
pub(super) fn hollow_weight(standoff: f64) -> f64 {
    const RATE: f64 = 1.5;
    (1.0 - (-RATE * standoff.clamp(0.0, 1.0)).exp()) / (1.0 - (-RATE).exp())
}

impl DeterministicEngine {
    /// Apply the 1D engine's geometry exit correction for `geometry`.
    ///
    /// The march carries electrons straight ahead: no scattering, no detour.
    /// For a detector inside a shield that over-transmits them, 1.1–11× against
    /// Geant4 under AE9 (issue #79). `Spherical4Pi` applies what the 1D
    /// `Spherical4Pi` engine applies at the detector
    /// (`physics::geometry::spherical_4pi`):
    ///
    /// * a source electron arriving with energy E is weighted by the electron
    ///   transmission of the whole path at E;
    /// * an electron made inside the shield is weighted, where it is made, by
    ///   the transmission of the path still ahead of it at its birth energy
    ///   (the 1D engine uses the exit energy there; the binned state this
    ///   engine keeps secondaries in does not remember where each was born);
    /// * photons reaching the detector are weighted by the flat 0.35 cone factor.
    ///
    /// Protons, neutrons and ions are untouched. `StraightAhead` (the default
    /// [`Self::build`] gives) applies nothing, which is what the parity tests
    /// against the straight-ahead 1D Monte Carlo need. `InfiniteSlab` is
    /// treated as `StraightAhead`: a ray has no slab to be oblique to.
    pub fn with_exit_geometry(mut self, geometry: TransportGeometry) -> Self {
        self.exit_geometry = geometry;
        self
    }

    fn spherical_exit(&self) -> bool {
        self.exit_geometry == TransportGeometry::Spherical4Pi
    }

    /// Exit weight of an electron born in fine bin `g` with `ahead` still to
    /// cross: [`Self::electron_exit_transmission`] at the energy it reaches the
    /// detector with (CSDA through `ahead`), as the 1D engine weights a
    /// secondary. One that stops on the way is dropped by the march itself.
    fn born_electron_transmission(
        &self,
        g: usize,
        ahead: &[(MaterialKind, f64)],
        standoff: f64,
    ) -> f64 {
        let edges = self.grid.edges();
        let mut e = Some(self.mids[g]);
        for &(m, t) in ahead {
            let tb = &self.materials[&m].electron;
            e = e.and_then(|e| {
                let r = tb.range_at(edges, e) - t;
                (r > tb.r_floor).then(|| tb.e_of_r(edges, r))
            });
        }
        e.map_or(1.0, |e| self.electron_exit_transmission(e, ahead, standoff))
    }

    /// Electron transmission through `ahead` (in travel order) at `energy_mev`:
    /// `spherical_4pi::electron_transmission`, on this engine's own tables, with
    /// the strength raised for material that stands off from the detector
    /// ([`standoff_strength`]).
    fn electron_exit_transmission(
        &self,
        energy_mev: f64,
        ahead: &[(MaterialKind, f64)],
        standoff: f64,
    ) -> f64 {
        use crate::physics::geometry::common::{
            gaussian_angle_acceptance, highland_theta0_rad, radiation_length_g_cm2,
            ELECTRON_DETOUR_MAX,
        };
        let (mut rad_lengths, mut za, mut zz1a, mut tau_tr) = (0.0, 0.0, 0.0, Some(0.0));
        let bin = self.grid.bin_of(energy_mev);
        for &(m, t) in ahead {
            rad_lengths += t / radiation_length_g_cm2(m);
            let c = m.electron_constants();
            za += t * c.z_over_a;
            zz1a += t * c.zz1_over_a;
            let sigma = bin.and_then(|b| self.materials[&m].electron_transport[b]);
            tau_tr = match (tau_tr, sigma) {
                (Some(acc), Some(s)) => Some(acc + s * t),
                _ => None,
            };
        }
        if rad_lengths <= 0.0 {
            return 1.0;
        }
        let scattering_z = if za > 0.0 { zz1a / za - 1.0 } else { 0.0 };
        let highland = highland_theta0_rad(energy_mev, rad_lengths);
        let theta0 = match tau_tr {
            Some(tau) if tau > 0.0 => tau.sqrt().min(highland),
            _ => highland,
        };
        let angular = gaussian_angle_acceptance(theta0, std::f64::consts::FRAC_PI_2);
        let detour = (1.0 + theta0 * theta0).sqrt().min(ELECTRON_DETOUR_MAX);
        // Per-layer range march, each layer in its own material
        // (`common::electron_stack_range_fraction`).
        let edges = self.grid.edges();
        let total: f64 = ahead.iter().map(|(_, t)| t * detour).sum();
        let (mut e, mut covered, mut range_factor) = (energy_mev, 0.0, 1.0);
        for &(m, t) in ahead {
            let path = t * detour;
            let tables = &self.materials[&m].electron;
            let range = tables.range_at(edges, e);
            if range <= path {
                range_factor = ((covered + range) / total).clamp(0.0, 1.0);
                break;
            }
            covered += path;
            e = tables.e_of_r(edges, range - path);
        }
        let full = (angular * range_factor).clamp(0.0, 1.0);
        use crate::physics::geometry::spherical_4pi::{ramp_strength, ramp_strength_2026};
        let strength = standoff_strength(
            ramp_strength(rad_lengths, scattering_z),
            ramp_strength_2026(rad_lengths, scattering_z),
            standoff,
        );
        (1.0 - strength * (1.0 - full)).clamp(0.0, 1.0)
    }

    /// Build the per-material tables for `materials` (the shield materials of
    /// the whole scene) and fold the sources onto the energy grid. `detector`
    /// and `detector_areal_g_cm2` fix the thin-slab response; `cuts` should come
    /// from the same transport config the reference MC uses.
    ///
    /// This is the expensive step and it runs once: duplicate materials are
    /// dropped, each distinct material gets one [`MaterialTables`] (CSDA range
    /// and removal optical depth per charged species, photon and neutron
    /// cross sections per bin, the proton secondary-product kernel), and every
    /// later `propagate_*` / `march` call reuses them. A segment in a material
    /// not passed here is refused rather than built on the fly. The proton
    /// product kernel is sampled with a seed fixed by (material, bin), so two
    /// engines built from the same inputs are identical.
    pub fn build(
        tables: &PhysicsTables,
        materials: &[MaterialKind],
        detector: MaterialKind,
        detector_areal_g_cm2: f64,
        cuts: ParticleCuts,
        sources: Vec<SourceCharacteristics>,
    ) -> Result<Self> {
        if sources.is_empty() {
            bail!("deterministic raytrace needs at least one source spectrum");
        }
        // Per-material tables are built from each material's own data only.
        for &m in materials {
            tables.require_material(m, true)?;
        }
        tables.require_material(detector, false)?;
        let e_top = sources
            .iter()
            .flat_map(|s| s.energy_mev.iter().copied())
            .fold(0.0_f64, f64::max);
        if e_top <= 0.0 {
            bail!("source spectra carry no positive energies");
        }
        let e_min = 1.0e-3_f64.min(cuts.electron_energy_cut_mev.max(1.0e-6));
        let grid = EnergyGrid::new(e_min, e_top * 1.2, FINE_BINS);
        let coarse = EnergyGrid::new(e_min, e_top * 1.2, COARSE_BINS);
        let coarse_span = (0..coarse.n_bins())
            .map(|cb| {
                let lo = grid.bin_of(coarse.low(cb)).unwrap_or(0);
                let hi = grid
                    .bin_of(coarse.high(cb) * (1.0 - 1e-12))
                    .unwrap_or(lo)
                    .max(lo);
                (lo, hi)
            })
            .collect();

        // Ion species present in the sources, deduplicated and order-fixed.
        let mut ion_kinds: Vec<ParticleKind> = Vec::new();
        for source in &sources {
            if Species::from_kind(source.particle).is_none()
                && !ion_kinds.contains(&source.particle)
            {
                ion_kinds.push(source.particle);
            }
        }
        let ion_cut_mev: Vec<f64> = ion_kinds
            .iter()
            .map(|&kind| cuts.ion_threshold_mev(kind))
            .collect();

        // Drop source characteristics born below their species' cut. An ion that
        // starts below it would be removed on the first substep anyway; dropping
        // it here means the work is never done and the weight is not silently
        // carried as a stopped-at-the-floor bin.
        let sources: Vec<SourceCharacteristics> = sources
            .into_iter()
            .map(|mut source| {
                let cut = cuts.ion_threshold_mev(source.particle);
                if cut > 0.0 {
                    source.retain_above(cut);
                }
                source
            })
            .filter(|source| !source.energy_mev.is_empty())
            .collect();
        if sources.is_empty() {
            bail!(
                "every source characteristic is below the heavy-ion tracking cut \
                 ({:.3} MeV/nucleon) — lower TRANSPORT ION_EMIN_MEV_PER_NUCLEON or \
                 supply a spectrum reaching above it",
                cuts.ion_min_energy_mev_per_nucleon
            );
        }

        let mut mat_tables = HashMap::new();
        let mut unique: Vec<MaterialKind> = Vec::new();
        for m in materials {
            if !unique.contains(m) {
                unique.push(*m);
            }
        }
        for m in unique {
            mat_tables.insert(
                m,
                build_material_tables(tables, m, &grid, &coarse, &cuts, &ion_kinds)
                    .with_context(|| format!("building deterministic tables for {m:?}"))?,
            );
        }

        let compton = build_compton_kernel(&grid, &cuts);
        let response = build_detector_response(tables, detector, detector_areal_g_cm2, &grid);
        let stopping_of = |kind: ParticleKind| -> Vec<f64> {
            (0..grid.n_bins())
                .map(|g| {
                    tables
                        .stopping_power(kind, detector, grid.mid(g))
                        .unwrap_or(0.0)
                })
                .collect()
        };
        let mut stopping: [Option<Vec<f64>>; 4] = std::array::from_fn(|_| None);
        for sp in [Species::Proton, Species::Electron] {
            stopping[sp.index()] = Some(stopping_of(sp.kind()));
        }
        let ion_stopping: Vec<Vec<f64>> = ion_kinds.iter().map(|&kind| stopping_of(kind)).collect();
        let mids: Vec<f64> = (0..grid.n_bins()).map(|g| grid.mid(g)).collect();
        let ion_response = ion_kinds
            .iter()
            .map(|&kind| {
                build_charged_detector_response(tables, kind, detector, detector_areal_g_cm2, &grid)
            })
            .collect();
        // LET is evaluated in silicon regardless of the detector material — see
        // `let_spectrum`. Tabulated here at bin midpoints, interpolated at fold.
        let let_si = |kind: ParticleKind| -> Vec<f64> {
            mids.iter()
                .map(|&e| let_spectrum::let_si_kev_um(tables, kind, e).unwrap_or(0.0))
                .collect()
        };
        let let_si_proton = let_si(ParticleKind::Proton);
        let let_si_ion = ion_kinds.iter().map(|&kind| let_si(kind)).collect();

        Ok(Self {
            grid,
            coarse,
            coarse_span,
            cuts,
            materials: mat_tables,
            compton,
            response,
            detector_areal_g_cm2,
            stopping,
            ion_stopping,
            ion_kinds,
            ion_response,
            let_si_proton,
            let_si_ion,
            let_grid: LetGrid::default(),
            ion_cut_mev,
            mids,
            sources,
            exit_geometry: TransportGeometry::StraightAhead,
        })
    }

    pub fn grid(&self) -> &EnergyGrid {
        &self.grid
    }

    /// Ion species carried by the sources, in the order used by
    /// [`RayResult::ion_spectra`] and [`RayResult::dose_by_ion`].
    pub fn ion_kinds(&self) -> &[ParticleKind] {
        &self.ion_kinds
    }

    pub fn let_grid(&self) -> &LetGrid {
        &self.let_grid
    }

    /// A zeroed result shaped for this engine (ion count and LET bins included).
    pub fn zero_result(&self) -> RayResult {
        RayResult::zero(
            self.grid.n_bins(),
            self.ion_kinds.len(),
            self.let_grid.n_bins(),
        )
    }

    /// Propagate all sources through `segments` (ordered detector → outward, as
    /// `RayPathDepth.segments` are) and fold the detector dose.
    pub fn propagate_segments(&self, segments: &[MaterialSegment]) -> Result<RayResult> {
        let (states, chars, ion_chars) = self.march(segments, 0.0)?;
        Ok(self.fold(&states, &chars, &ion_chars))
    }

    /// [`Self::propagate_segments`], also returning what arrives at the
    /// detector, so the dose can be folded again for a different detector
    /// chord ([`Self::dose_at_chord_scale`]) without marching the path twice.
    /// `standoff` is the path's (`RayPathDepth::standoff`);
    /// [`Self::propagate_segments`] takes the material to start at the detector.
    pub fn propagate_field(
        &self,
        segments: &[MaterialSegment],
        standoff: f64,
    ) -> Result<(RayResult, ArrivingField)> {
        let (states, chars, ion_chars) = self.march(segments, standoff)?;
        let result = self.fold(&states, &chars, &ion_chars);
        Ok((
            result,
            ArrivingField {
                states,
                chars,
                ion_chars,
            },
        ))
    }

    /// Dose [rad/day] of `field` in a detector `scale` times as thick along
    /// the ray as the one the engine was built for: `(by species, by ion)`.
    ///
    /// This is the flat-detector fold. A ray at angle theta to the normal of a
    /// layer of areal thickness a crosses a / |cos theta| of it, and per unit
    /// fluence along the ray the layer's dose is `min(S a / |cos|, E) |cos| / a`
    /// -- the thin-slab response at the slanted thickness. `scale = 1` is
    /// [`Self::propagate_segments`]' dose. Photon and neutron responses are
    /// kerma and do not depend on the thickness.
    pub fn dose_at_chord_scale(&self, field: &ArrivingField, scale: f64) -> ([f64; 4], Vec<f64>) {
        let areal = (self.detector_areal_g_cm2 * scale).max(1e-30);
        let slab = |stopping: &[f64]| -> Vec<f64> {
            stopping
                .iter()
                .zip(&self.mids)
                .map(|(&s, &e)| (s * areal).min(e) / areal)
                .collect()
        };
        let mut by_species = [0.0f64; 4];
        for sp in SPECIES {
            let i = sp.index();
            let scaled;
            let response: &[f64] = match &self.stopping[i] {
                Some(stopping) => {
                    scaled = slab(stopping);
                    &scaled
                }
                None => &self.response[i],
            };
            let mut dose: f64 = field.states[i]
                .iter()
                .zip(response)
                .map(|(&phi, &r)| phi.max(0.0) * r)
                .sum();
            for &(csp, e, w) in &field.chars {
                if csp == sp && w > 0.0 {
                    dose += w * interp_loglog(&self.mids, response, e);
                }
            }
            by_species[i] = dose * RAD_PER_MEV_G;
        }
        let mut by_ion = vec![0.0f64; self.ion_stopping.len()];
        let ion_responses: Vec<Vec<f64>> = self.ion_stopping.iter().map(|s| slab(s)).collect();
        for &IonChar {
            ion: idx,
            energy_mev: e,
            weight: w,
            ..
        } in &field.ion_chars
        {
            if w > 0.0 && e > self.ion_cut_mev[idx] {
                by_ion[idx] +=
                    w * interp_loglog(&self.mids, &ion_responses[idx], e) * RAD_PER_MEV_G;
            }
        }
        (by_species, by_ion)
    }

    /// What each heavy-ion source characteristic looks like after `segments`.
    ///
    /// The same march `propagate_segments` runs, read out before it is folded
    /// into a histogram. This is the heavy-ion half of the response kernel: it
    /// says where every source characteristic ended up and how much of it
    /// survived, so an arbitrary source spectrum can be transmitted afterwards
    /// by scaling, with no transport and no loss of output resolution.
    ///
    /// Rows below the per-nucleon tally cut are dropped, exactly as [`Self::fold`]
    /// drops them -- a stopped-in-place ion has a very high LET and no range, so
    /// leaving it in would pile weight into the top of every LET spectrum built
    /// from this table.
    pub fn ion_transmission(
        &self,
        segments: &[MaterialSegment],
    ) -> Result<Vec<IonTransmissionRow>> {
        let entry = self.source_ion_chars()?;
        let (_, _, ion_chars) = self.march(segments, 0.0)?;

        Ok(ion_chars
            .into_iter()
            .filter(|c| c.weight > 0.0 && c.energy_mev > self.ion_cut_mev[c.ion])
            .map(|c| {
                let start = &entry[c.source];
                IonTransmissionRow {
                    ion: c.ion,
                    source: c.source,
                    entry_energy_mev: start.energy_mev,
                    exit_energy_mev: c.energy_mev,
                    // the march scales a characteristic's weight by its survival
                    // at every substep and never adds to it, so the ratio to the
                    // weight it started with is the transmission through the
                    // whole path
                    survival: if start.weight > 0.0 {
                        c.weight / start.weight
                    } else {
                        0.0
                    },
                    exit_let_si_kev_um: interp_loglog(
                        &self.mids,
                        &self.let_si_ion[c.ion],
                        c.energy_mev,
                    ),
                }
            })
            .collect())
    }

    /// The heavy-ion characteristics a march starts from, in a fixed order.
    ///
    /// One definition, used both by the march and by [`Self::ion_transmission`],
    /// so the `source` index on a transmitted row means the same thing as the
    /// position in this list. Ordering across sources is the order they were
    /// built in, which is `DeterministicEngine::build`'s caller's order.
    fn source_ion_chars(&self) -> Result<Vec<IonChar>> {
        let mut out = Vec::new();
        for source in &self.sources {
            if Species::from_kind(source.particle).is_some() {
                continue; // protons, electrons and the neutral species
            }
            let ion = self
                .ion_kinds
                .iter()
                .position(|k| *k == source.particle)
                .ok_or_else(|| {
                    anyhow::anyhow!(
                        "deterministic raytrace does not support {:?} sources",
                        source.particle
                    )
                })?;
            for (&e, &w) in source.energy_mev.iter().zip(&source.weight) {
                let index = out.len();
                out.push(IonChar {
                    ion,
                    source: index,
                    energy_mev: e,
                    weight: w,
                });
            }
        }
        Ok(out)
    }

    fn march(
        &self,
        segments: &[MaterialSegment],
        standoff: f64,
    ) -> Result<([Vec<f64>; N_STATES], Vec<(Species, f64, f64)>, Vec<IonChar>)> {
        // Source-first order: the particle traverses the outermost segment first.
        let path: Vec<(MaterialKind, f64)> = segments
            .iter()
            .rev()
            .filter(|s| s.thickness_g_cm2 > 0.0)
            .map(|s| (s.material, s.thickness_g_cm2))
            .collect();
        for (m, _) in &path {
            if !self.materials.contains_key(m) {
                bail!("no deterministic tables for material {m:?} (missing from build set)");
            }
        }

        let n = self.grid.n_bins();
        let mut states: [Vec<f64>; N_STATES] = std::array::from_fn(|_| vec![0.0; n]);
        let mut chars: Vec<(Species, f64, f64)> = Vec::new();
        // Ions ride their own characteristic track: `(ion index, E, weight)`.
        // With no fragment production they only slow and deplete, so unlike
        // protons they never need a binned state to receive secondaries into.
        let mut ion_chars: Vec<IonChar> = self.source_ion_chars()?;
        for source in &self.sources {
            match Species::from_kind(source.particle) {
                Some(sp @ (Species::Proton | Species::Electron)) => {
                    for (&e, &w) in source.energy_mev.iter().zip(&source.weight) {
                        chars.push((sp, e, w));
                    }
                }
                Some(sp) => {
                    // Neutral sources start binned.
                    for (&e, &w) in source.energy_mev.iter().zip(&source.weight) {
                        if let Some(b) = self.grid.bin_of(e) {
                            states[sp.index()][b] += w;
                        }
                    }
                }
                // ions were built above, by source_ion_chars
                None => {}
            }
        }

        let tau_total: f64 = path.iter().map(|(_, t)| t).sum();
        if tau_total > 0.0 {
            let live_weight = |chars: &[(Species, f64, f64)],
                               ion_chars: &[IonChar],
                               states: &[Vec<f64>; N_STATES]| {
                chars.iter().map(|(_, _, w)| w).sum::<f64>()
                    + ion_chars.iter().map(|c| c.weight).sum::<f64>()
                    + states.iter().flatten().sum::<f64>()
            };
            let initial_weight = live_weight(&chars, &ion_chars, &states);
            for (index, &(material, tau)) in path.iter().enumerate() {
                let n_sub = (((SUBSTEP_TARGET as f64) * tau / tau_total).round() as usize)
                    .clamp(SUBSTEPS_PER_SEGMENT_MIN, SUBSTEPS_PER_SEGMENT_MAX);
                self.march_segment(
                    material,
                    tau,
                    n_sub,
                    &path[index + 1..],
                    standoff,
                    &mut states,
                    &mut chars,
                    &mut ion_chars,
                )?;
                // Deep CAD chords absorb everything long before the path ends;
                // stop marching once the surviving weight is negligible.
                if live_weight(&chars, &ion_chars, &states) <= initial_weight * 1e-12 {
                    for state in states.iter_mut() {
                        state.iter_mut().for_each(|v| *v = 0.0);
                    }
                    chars.clear();
                    ion_chars.clear();
                    break;
                }
            }
        }

        if self.spherical_exit() && tau_total > 0.0 {
            // Source electrons: the whole path, at the energy they arrive with.
            for (sp, e, w) in chars.iter_mut() {
                if *sp == Species::Electron {
                    *w *= self.electron_exit_transmission(*e, &path, standoff);
                }
            }
            for phi in states[Species::Photon.index()].iter_mut() {
                *phi *= SPHERICAL_PHOTON_TRANSMISSION;
            }
        }

        Ok((states, chars, ion_chars))
    }

    /// Result with no shielding at all (direct exposure).
    pub fn direct(&self) -> Result<RayResult> {
        self.propagate_segments(&[])
    }

    fn march_segment(
        &self,
        material: MaterialKind,
        tau: f64,
        n_sub: usize,
        behind: &[(MaterialKind, f64)],
        standoff: f64,
        states: &mut [Vec<f64>; N_STATES],
        chars: &mut Vec<(Species, f64, f64)>,
        ion_chars: &mut Vec<IonChar>,
    ) -> Result<()> {
        let mat = &self.materials[&material];
        let d_tau = tau / n_sub as f64;
        let n = self.grid.n_bins();
        let edges = self.grid.edges();

        // Per-bin advection for this segment's substep Δτ: edge mapping,
        // mid-energy survival, partial stopping at the tracking floor. Built per
        // segment, not cached: it is keyed on Δτ (every distinct path has its
        // own), it reads only the cached per-material range tables, and it
        // costs about one substep of the march it serves.
        let proton_op = build_charged_step(&self.grid, &mat.proton, d_tau);
        let electron_op = build_charged_step(&self.grid, &mat.electron, d_tau);
        let proton_born = build_born_step(&self.grid, &mat.proton, d_tau);
        let electron_born = build_born_step(&self.grid, &mat.electron, d_tau);

        // Path still ahead of an electron born in this segment, for the
        // spherical exit correction: the rest of this segment, then `behind`.
        let mut ahead: Vec<(MaterialKind, f64)> = Vec::with_capacity(behind.len() + 1);
        ahead.push((material, tau));
        ahead.extend_from_slice(behind);

        for sub in 0..n_sub {
            // Dead-state early exit (thick segments absorb everything mid-way).
            let alive = !chars.is_empty()
                || !ion_chars.is_empty()
                || states.iter().any(|s| s.iter().any(|v| *v > 0.0));
            if !alive {
                break;
            }
            let mut inj: [Vec<f64>; 4] = std::array::from_fn(|_| vec![0.0; n]);

            // -- production from binned charged states (before they advance) --
            self.charged_productions(
                Species::Proton,
                material,
                &states[Species::Proton.index()],
                mat,
                &proton_op,
                &mut inj,
            );
            self.charged_productions(
                Species::Electron,
                material,
                &states[Species::Electron.index()],
                mat,
                &electron_op,
                &mut inj,
            );

            // -- primaries: exact characteristic advance + production --
            for (sp, e, w) in chars.iter_mut() {
                if *w <= 0.0 {
                    continue;
                }
                let tables = match sp {
                    Species::Proton => &mat.proton,
                    Species::Electron => &mat.electron,
                    _ => unreachable!("only charged species are characteristics"),
                };
                let e_in = *e;
                let e_out = tables.advance(edges, e_in, d_tau);
                let e_end = e_out.unwrap_or(tables.e_floor);
                match sp {
                    Species::Proton => {
                        let survival =
                            (tables.lambda_at(edges, e_end) - tables.lambda_at(edges, e_in)).exp();
                        let reacted = *w * (1.0 - survival.min(1.0));
                        if reacted > 0.0 {
                            self.inject_reaction_products(mat, e_in, reacted, &mut inj);
                        }
                        self.inject_delta_rays(e_in, e_end, *w, &mut inj);
                        *w *= survival.min(1.0);
                    }
                    Species::Electron => {
                        self.inject_bremsstrahlung(
                            material,
                            e_in,
                            e_end,
                            *w,
                            &mut inj[Species::Photon.index()],
                        );
                    }
                    _ => unreachable!(),
                }
                match e_out {
                    Some(e_new) => *e = e_new,
                    None => *w = 0.0,
                }
            }
            chars.retain(|(_, _, w)| *w > 0.0);

            // -- ion primaries: slow down and deplete --
            //
            // Same range algebra as the proton characteristics, and the same
            // exp(-Δλ) removal — but the removed weight is DISCARDED rather
            // than redistributed: this engine has no ion product kernel (the
            // 1D MC does sample `_g4ion` products). Surviving heavy-ion flux is
            // therefore correct to the accuracy of the total reaction cross
            // section, while the fragments and light ions those reactions
            // would produce are simply absent.
            for c in ion_chars.iter_mut() {
                if c.weight <= 0.0 {
                    continue;
                }
                let tables = &mat.ions[c.ion];
                let e_in = c.energy_mev;
                let e_out = tables.advance(edges, e_in, d_tau);
                let e_end = e_out.unwrap_or(tables.e_floor);
                let survival =
                    (tables.lambda_at(edges, e_end) - tables.lambda_at(edges, e_in)).exp();
                c.weight *= survival.min(1.0);
                match e_out {
                    Some(e_new) => c.energy_mev = e_new,
                    None => c.weight = 0.0,
                }
            }
            ion_chars.retain(|c| c.weight > 0.0);

            // -- photon interactions --
            // Electrons photons make here. Under the spherical exit correction
            // they are kept out of the electron state, so out of the dose: the
            // photon response is the kerma, which under charged-particle
            // equilibrium already is the dose they deliver, and carrying both
            // counts it twice (W 1 mm: 1.6e-4 rad/day against Geant4's 6.5e-5,
            // 7.4e-5 without). They are still real flux at the detector, so
            // they go to their own state for the electron spectrum.
            let mut made = vec![0.0; n];
            self.photon_substep(
                mat,
                d_tau,
                &mut states[Species::Photon.index()],
                &mut inj[Species::Photon.index()],
                &mut made,
            );
            if !self.spherical_exit() {
                for (e, m) in inj[Species::Electron.index()].iter_mut().zip(&mut made) {
                    *e += std::mem::take(m);
                }
            }

            // -- neutron removal --
            let born = &mut inj[Species::Neutron.index()];
            for (g, phi) in states[Species::Neutron.index()].iter_mut().enumerate() {
                let x = mat.neutron_sigma[g] * d_tau;
                *phi *= (-x).exp();
                born[g] *= mean_survival(x);
            }

            // -- advect binned charged states --
            apply_charged_step(&proton_op, &mut states[Species::Proton.index()]);
            apply_charged_step(&electron_op, &mut states[Species::Electron.index()]);

            // -- spherical exit correction on electrons born here --
            if self.spherical_exit() {
                ahead[0].1 = (tau - (sub as f64 + 1.0) * d_tau).max(0.0);
                let born = inj[Species::Electron.index()].iter_mut().zip(&mut made);
                for (g, (w, made)) in born.enumerate() {
                    if *w > 0.0 || *made > 0.0 {
                        let exit = self.born_electron_transmission(g, &ahead, standoff);
                        *w *= exit;
                        // The photons that made these had not yet taken their
                        // cone factor (it is applied at the detector), so
                        // these do here.
                        *made *= SPHERICAL_PHOTON_TRANSMISSION * exit;
                    }
                }
                apply_charged_step(&electron_op, &mut states[PHOTON_ELECTRONS]);
                add_born(&electron_born, &made, &mut states[PHOTON_ELECTRONS]);
            }

            // -- add this substep's productions --
            for (sp, born) in SPECIES.into_iter().zip(&inj) {
                let state = &mut states[sp.index()];
                match sp {
                    Species::Proton => add_born(&proton_born, born, state),
                    Species::Electron => add_born(&electron_born, born, state),
                    Species::Photon | Species::Neutron => {
                        for (s, b) in state.iter_mut().zip(born) {
                            *s += b;
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// Brems + δ-ray + nuclear production from a binned charged state.
    fn charged_productions(
        &self,
        species: Species,
        material: MaterialKind,
        state: &[f64],
        mat: &MaterialTables,
        op: &ChargedStep,
        inj: &mut [Vec<f64>; 4],
    ) {
        for (g, &phi) in state.iter().enumerate() {
            if phi <= 0.0 {
                continue;
            }
            let e_in = self.grid.mid(g);
            let e_end = op.e_out_mid[g];
            match species {
                Species::Proton => {
                    let reacted = phi * (1.0 - op.survival[g]);
                    if reacted > 0.0 {
                        self.inject_reaction_products(mat, e_in, reacted, inj);
                    }
                    self.inject_delta_rays(e_in, e_end, phi, inj);
                }
                Species::Electron => {
                    self.inject_bremsstrahlung(
                        material,
                        e_in,
                        e_end,
                        phi,
                        &mut inj[Species::Photon.index()],
                    );
                }
                _ => {}
            }
        }
    }

    /// Expected reaction products for `reacted` weight of protons at `e_in`,
    /// spread from the coarse kernel bins onto the fine grid.
    fn inject_reaction_products(
        &self,
        mat: &MaterialTables,
        e_in: f64,
        reacted: f64,
        inj: &mut [Vec<f64>; 4],
    ) {
        let Some(row_idx) = self.coarse.bin_of(e_in) else {
            return;
        };
        let Some(row) = mat.proton_products.rows.get(row_idx) else {
            return;
        };
        for sp in SPECIES {
            let spectrum = &row[sp.index()];
            for (cb, &per_reaction) in spectrum.iter().enumerate() {
                if per_reaction <= 0.0 {
                    continue;
                }
                let weight = reacted * per_reaction;
                // Spread evenly (log measure) across the fine bins of this coarse bin.
                let (lo, hi) = self.coarse_span[cb];
                let share = weight / (hi - lo + 1) as f64;
                for fine in &mut inj[sp.index()][lo..=hi] {
                    *fine += share;
                }
            }
        }
    }

    /// The MC emits one δ-ray per 3%-loss step: weight 0.025·w at
    /// 0.025·ΔE_col_step. Expectation over the substep's ΔE at mean energy ē.
    fn inject_delta_rays(&self, e_in: f64, e_end: f64, weight: f64, inj: &mut [Vec<f64>; 4]) {
        let d_e = (e_in - e_end).max(0.0);
        if d_e <= 0.0 {
            return;
        }
        let e_bar = (e_in * e_end.max(1e-12)).sqrt();
        let delta_e = (DELTA_RAY_FRACTION * MC_STEP_FRACTION * e_bar).min(0.05 * e_bar);
        if delta_e < self.cuts.electron_energy_cut_mev {
            return;
        }
        let Some(bin) = self.grid.bin_of(delta_e) else {
            return;
        };
        let steps = d_e / (MC_STEP_FRACTION * e_bar);
        inj[Species::Electron.index()][bin] += weight * DELTA_RAY_FRACTION * steps;
    }

    /// Radiative share of the substep's energy loss emitted as the MC's
    /// energy-conserving `1/k` photon spectrum over `[k_min, E_post]`. Large
    /// energy drops (stopping electrons) subdivide internally so the spectral
    /// endpoint tracks the falling electron energy.
    fn inject_bremsstrahlung(
        &self,
        material: MaterialKind,
        e_in: f64,
        e_end: f64,
        weight: f64,
        photons: &mut [f64],
    ) {
        if weight <= 0.0 || e_in <= e_end {
            return;
        }
        let e_end = e_end.max(self.grid.e_min());
        let n_sub = ((e_in / e_end).ln() / 0.3_f64).ceil().clamp(1.0, 6.0) as usize;
        let k_floor = self.cuts.photon_energy_cut_mev.max(1.0e-4);
        for j in 0..n_sub {
            let hi = (e_in.ln() + (e_end / e_in).ln() * j as f64 / n_sub as f64).exp();
            let lo = (e_in.ln() + (e_end / e_in).ln() * (j + 1) as f64 / n_sub as f64).exp();
            let e_bar = (hi * lo).sqrt();
            let frac = self
                .grid
                .bin_of(e_bar)
                .map(|b| self.materials[&material].electron_radiative_frac[b])
                .unwrap_or(0.0);
            let radiative = (hi - lo) * frac;
            if radiative <= 0.0 {
                continue;
            }
            // MC endpoint is the post-step electron energy.
            let k_max = lo;
            if k_max <= k_floor {
                continue;
            }
            let band = k_max - k_floor;
            let budget = weight * radiative;
            for g in 0..self.grid.n_bins() {
                let a = self.grid.low(g).max(k_floor);
                let b = self.grid.high(g).min(k_max);
                if b <= a {
                    continue;
                }
                // ∫ dN over the bin: budget/band · ln(b/a).
                let ln_ratio = if a == self.grid.low(g) && b == self.grid.high(g) {
                    self.grid.ln_ratio[g]
                } else {
                    (b / a).ln()
                };
                photons[g] += budget * ln_ratio / band;
            }
        }
    }

    /// One photon substep: free flight against the total cross section, for the
    /// photons entering it and then for those `born` in it, which cross only
    /// part of it. Electrons made are added to `electrons`.
    fn photon_substep(
        &self,
        mat: &MaterialTables,
        d_tau: f64,
        photons: &mut [f64],
        born: &mut [f64],
        electrons: &mut [f64],
    ) {
        for (g, phi) in photons.iter_mut().enumerate() {
            if *phi > 0.0 && mat.photon_mu[g] > 0.0 {
                let interacted = *phi * (1.0 - (-mat.photon_mu[g] * d_tau).exp());
                *phi -= interacted;
                self.photon_products(mat, g, interacted, born, electrons);
            }
        }
        // Downwards: products never have more energy than the photon.
        for g in (0..born.len()).rev() {
            if born[g] > 0.0 && mat.photon_mu[g] > 0.0 {
                let interacted = born[g] * (1.0 - mean_survival(mat.photon_mu[g] * d_tau));
                born[g] -= interacted;
                self.photon_products(mat, g, interacted, born, electrons);
            }
        }
    }

    /// Products of `interacted` weight of photons in fine bin `g`, split among
    /// the partials: Compton gives the downgraded photon and the recoil electron
    /// (Klein–Nishina), pair production two electrons and two 0.511 MeV photons.
    /// The photoelectric share is absorbed (the MC spawns nothing either).
    fn photon_products(
        &self,
        mat: &MaterialTables,
        g: usize,
        interacted: f64,
        photons: &mut [f64],
        electrons: &mut [f64],
    ) {
        let compton = interacted * mat.photon_compton_frac[g];
        if compton > 0.0 {
            for &(t, frac) in &self.compton.photon_rows[g] {
                photons[t] += compton * frac;
            }
            for &(t, frac) in &self.compton.electron_rows[g] {
                electrons[t] += compton * frac;
            }
        }
        let pair = interacted * mat.photon_pair_frac[g];
        if pair > 0.0 {
            let kinetic = (self.grid.mid(g) - pair_production::THRESHOLD_MEV).max(0.0);
            let e_electron = 0.5 * kinetic;
            if e_electron > self.cuts.electron_energy_cut_mev {
                if let Some(b) = self.grid.bin_of(e_electron) {
                    electrons[b] += 2.0 * pair;
                }
            }
            // The positron's two 0.511 MeV annihilation photons, emitted at
            // the vertex like the MC's `pair_production::interact`.
            let e_ann = pair_production::ANNIHILATION_PHOTON_MEV;
            if e_ann > self.cuts.photon_energy_cut_mev {
                if let Some(b) = self.grid.bin_of(e_ann) {
                    photons[b] += 2.0 * pair;
                }
            }
        }
    }

    /// Fold arriving states + surviving characteristics into spectra and dose.
    fn fold(
        &self,
        states: &[Vec<f64>; N_STATES],
        chars: &[(Species, f64, f64)],
        ion_chars: &[IonChar],
    ) -> RayResult {
        let mut result = self.zero_result();

        // Photon-made electrons (spherical exit only): in the electron
        // spectrum, not in the dose — the photon response already is it.
        for (g, &phi) in states[PHOTON_ELECTRONS].iter().enumerate() {
            if phi > 0.0 {
                result.spectra[Species::Electron.index()][g] += phi;
            }
        }

        for sp in SPECIES {
            let i = sp.index();
            let mut dose = 0.0;
            for (g, &phi) in states[i].iter().enumerate() {
                if phi <= 0.0 {
                    continue;
                }
                result.spectra[i][g] += phi;
                dose += phi * self.response[i][g];
                if sp == Species::Proton {
                    self.bin_let(&mut result.let_diff, self.let_si_proton[g], phi);
                }
            }
            result.dose_by_species[i] += dose * RAD_PER_MEV_G;
        }
        for &(sp, e, w) in chars {
            if w <= 0.0 {
                continue;
            }
            let i = sp.index();
            if let Some(b) = self.grid.bin_of(e) {
                result.spectra[i][b] += w;
            }
            let resp = interp_loglog(&self.mids, &self.response[i], e);
            result.dose_by_species[i] += w * resp * RAD_PER_MEV_G;
            if sp == Species::Proton {
                let l = interp_loglog(&self.mids, &self.let_si_proton, e);
                self.bin_let(&mut result.let_diff, l, w);
            }
        }
        for &IonChar {
            ion: idx,
            energy_mev: e,
            weight: w,
            ..
        } in ion_chars
        {
            if w <= 0.0 {
                continue;
            }
            // Below the per-nucleon cut the ion is not scored at all — not in the
            // transmitted spectrum, not in dose, and above all not in the LET
            // histogram, where a stopped-in-place ion would otherwise pile into
            // the highest bins (LET rises as an ion slows) and inflate exactly
            // the part of the spectrum SEE rates are most sensitive to.
            if e <= self.ion_cut_mev[idx] {
                continue;
            }
            if let Some(b) = self.grid.bin_of(e) {
                result.ion_spectra[idx][b] += w;
            }
            let resp = interp_loglog(&self.mids, &self.ion_response[idx], e);
            result.dose_by_ion[idx] += w * resp * RAD_PER_MEV_G;
            let l = interp_loglog(&self.mids, &self.let_si_ion[idx], e);
            self.bin_let(&mut result.let_diff, l, w);
        }
        result.dose_rad_day =
            result.dose_by_species.iter().sum::<f64>() + result.dose_by_ion.iter().sum::<f64>();
        result
    }

    /// Accumulate `weight` into the LET histogram at a precomputed LET value.
    fn bin_let(&self, hist: &mut [f64], let_kev_um: f64, weight: f64) {
        if weight <= 0.0 {
            return;
        }
        if let Some(bin) = self.let_grid.bin_of(let_kev_um) {
            hist[bin] += weight;
        }
    }
}

/// Per-bin charged advection operator for one (material, Δτ): where each fine
/// energy bin lands after a substep of Δτ, by the material's cached range
/// table ([`ChargedTables::advance`]), and how much survives nuclear removal.
/// Derived per segment from the per-material [`ChargedTables`]; see
/// `march_segment` for why it is not cached.
struct ChargedStep {
    /// Post-substep mid energy per source bin (floor when the bin stops).
    e_out_mid: Vec<f64>,
    /// Removal survival per source bin (1.0 for electrons).
    survival: Vec<f64>,
    /// Conservative remap: per source bin, (target bin, fraction) shares.
    /// Fractions sum to < 1 for bins partially stopping at the floor.
    remap: Vec<Vec<(usize, f64)>>,
}

fn build_charged_step(grid: &EnergyGrid, tables: &ChargedTables, d_tau: f64) -> ChargedStep {
    let n = grid.n_bins();
    let edges = grid.edges();
    let mut e_out_mid = vec![0.0; n];
    let mut survival = vec![1.0; n];
    let mut remap: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];

    // Map every grid edge once; bin g spans mapped interval [out[g], out[g+1]].
    let edge_out: Vec<Option<f64>> = edges
        .iter()
        .map(|&e| tables.advance(edges, e, d_tau))
        .collect();
    // Particles below e_stop do not survive the substep.
    let e_stop = tables.e_of_r(edges, tables.r_floor + d_tau);

    for g in 0..n {
        let mid = grid.mid(g);
        let e_end = tables.advance(edges, mid, d_tau).unwrap_or(tables.e_floor);
        e_out_mid[g] = e_end;
        let lam_in = tables.lambda_at(edges, mid);
        let lam_out = tables.lambda_at(edges, e_end);
        survival[g] = (lam_out - lam_in).exp().min(1.0);

        let Some(hi) = edge_out[g + 1] else {
            continue; // whole bin stops within this substep
        };
        let (lo, survive_frac) = match edge_out[g] {
            Some(lo) => (lo, 1.0),
            None => {
                // Bin straddles the stopping energy: only the part above e_stop
                // survives (log-measure share), mapped down to the floor.
                let src_lo = grid.low(g);
                let src_hi = grid.high(g);
                let stop = e_stop.clamp(src_lo, src_hi);
                let frac = (src_hi / stop).ln() / (src_hi / src_lo).ln();
                (tables.e_floor, frac.clamp(0.0, 1.0))
            }
        };
        if hi <= lo || survive_frac <= 0.0 {
            continue;
        }
        let span = (hi / lo).ln();
        if span <= 1e-15 {
            if let Some(t) = grid.bin_of(lo) {
                remap[g].push((t, survive_frac));
            }
            continue;
        }
        let t_lo = grid.bin_of(lo).unwrap_or(0);
        let t_hi = grid.bin_of(hi * (1.0 - 1e-12)).unwrap_or(t_lo).max(t_lo);
        for t in t_lo..=t_hi {
            let a = grid.low(t).max(lo);
            let b = grid.high(t).min(hi);
            if b > a {
                remap[g].push((t, survive_frac * (b / a).ln() / span));
            }
        }
    }

    ChargedStep {
        e_out_mid,
        survival,
        remap,
    }
}

/// Mean of `exp(-x·u)` over u in [0, 1]: the share of particles born evenly
/// across a substep of optical depth `x` that reach its end.
fn mean_survival(x: f64) -> f64 {
    if x < 1e-8 {
        1.0
    } else {
        -(-x).exp_m1() / x
    }
}

/// Where charged particles born evenly across a substep are at its end, as
/// (target bin, fraction) per birth bin. Born at range R they have crossed
/// between 0 and `d_tau`, so they arrive spread evenly in range over
/// [R − d_tau, R]; what falls below the tracking floor has stopped.
///
/// Placing them at the end of the substep at their birth energy instead counted
/// 20 keV electrons (range ~1e-3 g/cm²) from the whole of it, and read a slab's
/// photon-carried dose up to 10% above that of the same slab cut in two.
fn build_born_step(
    grid: &EnergyGrid,
    tables: &ChargedTables,
    d_tau: f64,
) -> Vec<Vec<(usize, f64)>> {
    let edges = grid.edges();
    let range = &tables.range_at_edge;
    let lambda: Vec<f64> = (0..grid.n_bins())
        .map(|g| tables.lambda_at(edges, grid.mid(g)))
        .collect();
    (0..grid.n_bins())
        .map(|g| {
            let born = tables.range_at(edges, grid.mid(g));
            let stop = (born - d_tau).max(tables.r_floor);
            let mut shares = Vec::new();
            for t in (0..=g).rev() {
                let top = range[t + 1].min(born);
                if top <= stop {
                    break;
                }
                let survival = (lambda[t] - lambda[g]).exp().min(1.0);
                shares.push((t, (top - range[t].max(stop)) / d_tau * survival));
            }
            shares
        })
        .collect()
}

fn add_born(arrivals: &[Vec<(usize, f64)>], born: &[f64], state: &mut [f64]) {
    for (shares, &w) in arrivals.iter().zip(born) {
        if w > 0.0 {
            for &(t, share) in shares {
                state[t] += w * share;
            }
        }
    }
}

fn apply_charged_step(op: &ChargedStep, state: &mut [f64]) {
    let mut next = vec![0.0; state.len()];
    for (g, &phi) in state.iter().enumerate() {
        if phi <= 0.0 {
            continue;
        }
        let survived = phi * op.survival[g];
        for &(t, frac) in &op.remap[g] {
            next[t] += survived * frac;
        }
    }
    state.copy_from_slice(&next);
}

/// Build one material's [`MaterialTables`] from its own stopping, reaction and
/// photon data: proton and electron [`ChargedTables`] (electrons without
/// removal), one `ChargedTables` per ion species in `ion_kinds`, photon and
/// neutron cross sections at the fine-bin midpoints, and the proton secondary
/// [`ProductKernel`] on the coarse grid. Called once per distinct material by
/// [`DeterministicEngine::build`].
fn build_material_tables(
    tables: &PhysicsTables,
    material: MaterialKind,
    grid: &EnergyGrid,
    coarse: &EnergyGrid,
    cuts: &ParticleCuts,
    ion_kinds: &[ParticleKind],
) -> Result<MaterialTables> {
    let proton = build_charged_tables(
        tables,
        ParticleKind::Proton,
        material,
        grid,
        cuts.min_energy_mev.max(grid.e_min()),
        true,
    )?;
    let electron_floor = electron_floor_energy(tables, material, grid, cuts);
    let electron = build_charged_tables(
        tables,
        ParticleKind::Electron,
        material,
        grid,
        electron_floor,
        false,
    )?;

    let n = grid.n_bins();
    let mut photon_mu = vec![0.0; n];
    let mut photon_compton_frac = vec![0.0; n];
    let mut photon_pair_frac = vec![0.0; n];
    let mut neutron_sigma = vec![0.0; n];
    let mut electron_radiative_frac = vec![0.0; n];
    let mut electron_transport = vec![None; n];
    for g in 0..n {
        let e = grid.mid(g);
        electron_transport[g] = tables.electron_transport_cm2_g(material, e);
        electron_radiative_frac[g] = tables
            .electron_radiative_fraction(material, e)
            .with_context(|| {
                format!("no electron radiative stopping for {material:?} in the physics library")
            })?;
        photon_mu[g] = tables.photon_total_cm2_g(material, e).unwrap_or(0.0);
        if let Some((pe, compton, pair)) = tables.photon_partials_cm2_g(material, e) {
            let pair = if e >= pair_production::THRESHOLD_MEV {
                pair
            } else {
                0.0
            };
            let partial_sum = pe + compton + pair;
            if partial_sum > 0.0 {
                photon_compton_frac[g] = compton / partial_sum;
                photon_pair_frac[g] = pair / partial_sum;
            }
        }
        neutron_sigma[g] =
            hadronic::macroscopic_sigma_cm2_g(tables, ParticleKind::Neutron, material, e);
    }

    let proton_products = build_product_kernel(tables, material, coarse, cuts);

    // Ion range + total-reaction removal, through the same builder the proton
    // track uses: `stopping_power` gives ASTAR for helium and z²·S_p(E/A)
    // for z > 2, and
    // `macroscopic_sigma_cm2_g` gives the ion's tabulated (`_g4ion`, else
    // analytic) total reaction cross section, so no ion-specific physics code
    // is needed here.
    let ions = ion_kinds
        .iter()
        .map(|&kind| {
            // The floor is what actually STOPS an ion in this engine: `advance`
            // returns None below it, so the ion leaves the state instead of being
            // ground down through bins it can never escape. Using the ion's own
            // per-nucleon cut (`cut × A`) rather than the generic hadron
            // `min_energy_mev` is what makes `TRANSPORT ION_EMIN_MEV_PER_NUCLEON`
            // a transport cutoff and not just a tally cut.
            build_charged_tables(
                tables,
                kind,
                material,
                grid,
                cuts.tracking_threshold_mev(kind).max(grid.e_min()),
                true,
            )
            .with_context(|| format!("building {kind:?} tables for {material:?}"))
        })
        .collect::<Result<Vec<_>>>()?;

    Ok(MaterialTables {
        proton,
        electron,
        ions,
        photon_mu,
        photon_compton_frac,
        photon_pair_frac,
        neutron_sigma,
        electron_radiative_frac,
        electron_transport,
        proton_products,
    })
}

/// Energy floor where the MC would cut the electron: the larger of the energy
/// cut and the energy whose CSDA range equals the range cut.
fn electron_floor_energy(
    tables: &PhysicsTables,
    material: MaterialKind,
    grid: &EnergyGrid,
    cuts: &ParticleCuts,
) -> f64 {
    let mut floor = cuts.electron_energy_cut_mev.max(grid.e_min());
    let range_cut_g_cm2 = cuts.electron_range_cut_um * 1.0e-4 * material.density_g_cm3();
    if range_cut_g_cm2 <= 0.0 {
        return floor;
    }
    for &e in grid.edges() {
        let r = tables
            .csda_range_g_cm2(ParticleKind::Electron, material, e)
            .unwrap_or(0.0);
        if r > range_cut_g_cm2 {
            floor = floor.max(e);
            break;
        }
    }
    floor
}

/// CSDA range `R(E) = ∫ dE/S` and, when `with_removal`, removal optical depth
/// `λ(E) = ∫ Σ_rem/S dE` of `particle` in `material`, cumulative from the
/// tracking floor `e_floor` to every edge of `grid` (trapezoids with
/// `EDGE_SUBSAMPLES` sub-samples per interval). The stopping power is the
/// material's own; helium reads its ASTAR alpha curve, and z > 2 ions the
/// Bethe z²·S_p(E/A) scaling, inside `PhysicsTables::stopping_power`.
fn build_charged_tables(
    tables: &PhysicsTables,
    particle: ParticleKind,
    material: MaterialKind,
    grid: &EnergyGrid,
    e_floor: f64,
    with_removal: bool,
) -> Result<ChargedTables> {
    let edges = grid.edges();
    let n_edges = edges.len();
    let mut range_at_edge = vec![0.0; n_edges];
    let mut lambda_at_edge = vec![0.0; n_edges];

    let stopping = |e: f64| -> Result<f64> {
        tables
            .stopping_power(particle, material, e)
            .filter(|s| *s > 0.0)
            .with_context(|| format!("no {particle:?} stopping power for {material:?} at {e} MeV"))
    };
    let sigma_rem = |e: f64| -> f64 {
        if with_removal {
            hadronic::macroscopic_sigma_cm2_g(tables, particle, material, e)
        } else {
            0.0
        }
    };

    // Cumulative ∫ dE/S and ∫ σ_rem/S dE, sub-sampled trapezoids per interval.
    let mut prev_e = edges[0];
    let mut prev_inv_s = 1.0 / stopping(prev_e)?;
    let mut prev_sig_inv_s = sigma_rem(prev_e) * prev_inv_s;
    // Seed the floor edge with the range accumulated below it (E/S at the
    // floor is a first-order estimate) so ranges stay strictly positive.
    range_at_edge[0] = 0.5 * prev_e * prev_inv_s;
    for i in 1..n_edges {
        let (a, b) = (edges[i - 1], edges[i]);
        let mut acc_r = 0.0;
        let mut acc_l = 0.0;
        for k in 1..=EDGE_SUBSAMPLES {
            let e = (a.ln() + (b / a).ln() * k as f64 / EDGE_SUBSAMPLES as f64).exp();
            let inv_s = 1.0 / stopping(e)?;
            let sig_inv_s = sigma_rem(e) * inv_s;
            acc_r += 0.5 * (prev_inv_s + inv_s) * (e - prev_e);
            acc_l += 0.5 * (prev_sig_inv_s + sig_inv_s) * (e - prev_e);
            prev_e = e;
            prev_inv_s = inv_s;
            prev_sig_inv_s = sig_inv_s;
        }
        range_at_edge[i] = range_at_edge[i - 1] + acc_r;
        lambda_at_edge[i] = lambda_at_edge[i - 1] + acc_l;
    }

    let e_floor = e_floor.max(edges[0]);
    let r_floor = interp_loglog(edges, &range_at_edge, e_floor);
    Ok(ChargedTables {
        range_at_edge,
        lambda_at_edge,
        e_floor,
        r_floor,
    })
}

/// Fixed-seed expectation of the MC reaction sampler: per coarse incident bin,
/// average product spectra per reaction, binned on the coarse grid.
fn build_product_kernel(
    tables: &PhysicsTables,
    material: MaterialKind,
    coarse: &EnergyGrid,
    cuts: &ParticleCuts,
) -> ProductKernel {
    let n = coarse.n_bins();
    let mut rows = Vec::with_capacity(n);
    let mut out = Vec::new();
    for j in 0..n {
        let e = coarse.mid(j);
        let mut row: [Vec<f64>; 4] = std::array::from_fn(|_| vec![0.0; n]);
        // Seed by (material, bin) so tables are reproducible run to run.
        let seed = 0x5eed_0000_u64 ^ ((material.id() as u64) << 32) ^ (j as u64);
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        for _ in 0..KERNEL_SAMPLES {
            hadronic::sample_reaction(
                tables,
                ParticleKind::Proton,
                material,
                e,
                1.0,
                cuts.min_energy_mev,
                &mut rng,
                &mut out,
            );
            for s in &out {
                let Some(sp) = Species::from_kind(s.kind) else {
                    continue; // light ions dropped (documented v1 approximation)
                };
                let Some(b) = coarse.bin_of(s.energy_mev) else {
                    continue;
                };
                row[sp.index()][b] += s.weight / KERNEL_SAMPLES as f64;
            }
        }
        rows.push(row);
    }
    ProductKernel { rows }
}

/// Analytic Compton redistribution on the fine grid (material independent).
/// Isotropic-in-cosθ scattering as the MC samples: E' = E/(1+α(1−cosθ)) with
/// cosθ ~ U(−1,1) gives pdf(E') = E/(2α·E'²) on [E/(1+2α), E], and the recoil
/// electron carries T = E − E'.
fn build_compton_kernel(grid: &EnergyGrid, cuts: &ParticleCuts) -> ComptonKernel {
    // Klein–Nishina in ε = E'/E, integrated exactly per fine bin
    // (`compton::klein_nishina_epsilon_probability`) — the same distribution the
    // MC sampler draws from. Until 2026-11-28 this mirrored the MC's isotropic
    // cosθ (pdf(E') ∝ 1/E'²), which handed the recoil electron ~1.3× too much
    // energy at 1 MeV.
    let n = grid.n_bins();
    let mut photon_rows = vec![Vec::new(); n];
    let mut electron_rows = vec![Vec::new(); n];
    for g in 0..n {
        let e = grid.mid(g);
        let alpha = e / ELECTRON_REST_MEV;
        if alpha <= 0.0 {
            continue;
        }
        // Scattered photon E' = εE over fine bins. The MC drops scattered
        // photons below the cut; the floor enforces that.
        for t in 0..n {
            let a = grid.low(t).max(cuts.photon_energy_cut_mev);
            let b = grid.high(t).min(e);
            if b <= a {
                continue;
            }
            let frac = compton::klein_nishina_epsilon_probability(alpha, a / e, b / e);
            if frac > 1e-12 {
                photon_rows[g].push((t, frac));
            }
        }
        // Recoil electron T = E(1 − ε): T ∈ [a, b] ⇔ ε ∈ [1 − b/E, 1 − a/E].
        for t in 0..n {
            let a = grid.low(t).max(cuts.electron_energy_cut_mev);
            let b = grid.high(t).min(e);
            if b <= a {
                continue;
            }
            let frac = compton::klein_nishina_epsilon_probability(alpha, 1.0 - b / e, 1.0 - a / e);
            if frac > 1e-12 {
                electron_rows[g].push((t, frac));
            }
        }
    }
    ComptonKernel {
        photon_rows,
        electron_rows,
    }
}

/// Thin-slab detector response per species at fine-bin midpoints [MeV·cm²/g]:
/// the deterministic mirror of `physics::interaction::detector::score_particle`
/// (same recipe as `adjoint::Data::detector_response`).
fn build_detector_response(
    tables: &PhysicsTables,
    detector: MaterialKind,
    areal_g_cm2: f64,
    grid: &EnergyGrid,
) -> [Vec<f64>; 4] {
    let n = grid.n_bins();
    let areal = areal_g_cm2.max(1e-30);
    let mut response: [Vec<f64>; 4] = std::array::from_fn(|_| vec![0.0; n]);
    for g in 0..n {
        let e = grid.mid(g);
        for sp in [Species::Proton, Species::Electron] {
            let dedx = tables.stopping_power(sp.kind(), detector, e).unwrap_or(0.0);
            response[sp.index()][g] = (dedx * areal).min(e) / areal;
        }
        let mu = tables.photon_total_cm2_g(detector, e).unwrap_or(0.0);
        response[Species::Photon.index()][g] = mu * tables.photon_expected_edep_mev(detector, e);
        // Neutron: the detector material's kerma factor (thin slab), the same
        // response the 1D detector and the 3D adjoint use.
        response[Species::Neutron.index()][g] = tables.neutron_kerma(detector, e).unwrap_or(0.0);
    }
    response
}

/// Thin-slab response for one charged particle [MeV·cm²/g] — the same
/// `min(S·ρt, E)/ρt` recipe `build_detector_response` uses for protons, applied
/// to an arbitrary ion. An ion that stops inside the slab deposits its full
/// energy; one that crosses deposits `S·ρt`.
fn build_charged_detector_response(
    tables: &PhysicsTables,
    particle: ParticleKind,
    detector: MaterialKind,
    areal_g_cm2: f64,
    grid: &EnergyGrid,
) -> Vec<f64> {
    let areal = areal_g_cm2.max(1e-30);
    (0..grid.n_bins())
        .map(|g| {
            let e = grid.mid(g);
            let dedx = tables.stopping_power(particle, detector, e).unwrap_or(0.0);
            (dedx * areal).min(e) / areal
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::Spectrum;

    /// A source spectrum spread over several characteristics of two ion species,
    /// so the transmission table has something to disagree with the fold about.
    fn ion_sources() -> Vec<SourceCharacteristics> {
        vec![
            SourceCharacteristics {
                particle: ParticleKind::HeavyIon { z: 26, a: 56 },
                energy_mev: vec![5.6e3, 2.8e4, 1.12e5],
                weight: vec![3.0, 2.0, 1.0],
            },
            SourceCharacteristics {
                particle: ParticleKind::HeavyIon { z: 8, a: 16 },
                energy_mev: vec![1.6e3, 8.0e3, 3.2e4],
                weight: vec![5.0, 4.0, 2.0],
            },
        ]
    }

    #[test]
    fn ion_transmission_reproduces_the_folded_let_spectrum() {
        // The heavy-ion operator is a transmission table only because an ion
        // neither splits nor fragments here. This is the assertion that says so:
        // rebinning the table by hand must give back the histogram the engine
        // folded, to round-off -- the march is deterministic, so there is no
        // statistical slack to hide behind.
        let Some(tables) = load_tables() else { return };
        let engine = engine(&tables, &[MaterialKind::Al], ion_sources());
        let path = [seg(MaterialKind::Al, 5.0)];

        let folded = engine.propagate_segments(&path).unwrap();
        let rows = engine.ion_transmission(&path).unwrap();
        let entry = engine.source_ion_chars().unwrap();

        let mut rebuilt = vec![0.0f64; engine.let_grid().n_bins()];
        for row in &rows {
            let weight = entry[row.source].weight * row.survival;
            if let Some(bin) = engine.let_grid().bin_of(row.exit_let_si_kev_um) {
                rebuilt[bin] += weight;
            }
        }

        // the fold's histogram also carries proton characteristics; this source
        // set has none, so the two are directly comparable
        for (bin, (a, b)) in folded.let_diff.iter().zip(&rebuilt).enumerate() {
            assert!(
                (a - b).abs() <= 1e-9 * a.abs().max(1.0),
                "LET bin {bin}: folded {a:e}, rebuilt from the table {b:e}"
            );
        }
        assert!(
            rebuilt.iter().sum::<f64>() > 0.0,
            "the table transmitted nothing"
        );
    }

    #[test]
    fn ion_transmission_is_linear_in_the_source_weight() {
        // What makes the table a response kernel rather than one answer: the
        // survival must not depend on how much flux was riding on it. Doubling
        // every source weight must leave every survival untouched.
        let Some(tables) = load_tables() else { return };
        let path = [seg(MaterialKind::Al, 3.0)];

        let plain = engine(&tables, &[MaterialKind::Al], ion_sources());
        let mut doubled_sources = ion_sources();
        for source in &mut doubled_sources {
            for w in &mut source.weight {
                *w *= 2.0;
            }
        }
        let doubled = engine(&tables, &[MaterialKind::Al], doubled_sources);

        let a = plain.ion_transmission(&path).unwrap();
        let b = doubled.ion_transmission(&path).unwrap();
        assert_eq!(a.len(), b.len());
        for (x, y) in a.iter().zip(&b) {
            assert_eq!(x.source, y.source);
            assert!(
                (x.survival - y.survival).abs() <= 1e-12,
                "survival moved with the source weight: {} vs {}",
                x.survival,
                y.survival
            );
            assert!((x.exit_energy_mev - y.exit_energy_mev).abs() <= 1e-9);
        }
    }

    #[test]
    fn more_shielding_transmits_less_and_slows_more() {
        let Some(tables) = load_tables() else { return };
        let engine = engine(&tables, &[MaterialKind::Al], ion_sources());

        let thin = engine
            .ion_transmission(&[seg(MaterialKind::Al, 1.0)])
            .unwrap();
        let thick = engine
            .ion_transmission(&[seg(MaterialKind::Al, 10.0)])
            .unwrap();

        // Fe-56 at 100 MeV/n ranges 0.8 g/cm² and O-16 at 100 MeV/n 2.5: the
        // first stops in both shields, the second only in the thick one.
        assert_eq!((thin.len(), thick.len()), (5, 4));
        for row in &thick {
            let shallow = thin
                .iter()
                .find(|r| r.source == row.source)
                .unwrap_or_else(|| panic!("source {} crossed only the thick shield", row.source));
            assert!(
                row.survival < shallow.survival,
                "source {} survived more at 10 g/cm2 than at 1",
                row.source
            );
            assert!(
                row.exit_energy_mev < shallow.exit_energy_mev,
                "source {} left the thicker shield faster",
                row.source
            );
        }
    }

    #[test]
    fn an_unshielded_path_transmits_everything_at_its_entry_energy() {
        let Some(tables) = load_tables() else { return };
        let engine = engine(&tables, &[MaterialKind::Al], ion_sources());
        let rows = engine.ion_transmission(&[]).unwrap();

        assert_eq!(rows.len(), 6, "every characteristic should survive vacuum");
        for row in &rows {
            assert!((row.survival - 1.0).abs() <= 1e-12, "{}", row.survival);
            assert!((row.exit_energy_mev - row.entry_energy_mev).abs() <= 1e-9);
        }
    }

    fn load_tables() -> Option<PhysicsTables> {
        if !std::path::Path::new("data/processed/em_stopping.h5").exists() {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return None;
        }
        Some(PhysicsTables::load("data/processed").expect("physics tables load"))
    }

    fn default_cuts() -> ParticleCuts {
        ParticleCuts::from_transport(&crate::io::TransportConfig::default())
    }

    fn mono_source(particle: ParticleKind, e_mev: f64) -> SourceCharacteristics {
        SourceCharacteristics {
            particle,
            energy_mev: vec![e_mev],
            weight: vec![1.0],
        }
    }

    fn engine(
        tables: &PhysicsTables,
        materials: &[MaterialKind],
        sources: Vec<SourceCharacteristics>,
    ) -> DeterministicEngine {
        DeterministicEngine::build(
            tables,
            materials,
            MaterialKind::Si,
            MaterialKind::Si.density_g_cm3() * 0.01,
            default_cuts(),
            sources,
        )
        .unwrap()
    }

    fn seg(material: MaterialKind, tau: f64) -> MaterialSegment {
        MaterialSegment {
            material,
            thickness_g_cm2: tau,
        }
    }

    #[test]
    fn zero_path_is_direct_fold_of_source() {
        let Some(tables) = load_tables() else { return };
        let eng = engine(
            &tables,
            &[MaterialKind::Al],
            vec![mono_source(ParticleKind::Proton, 50.0)],
        );
        let r = eng.direct().unwrap();
        let total: f64 = r.spectra[Species::Proton.index()].iter().sum();
        assert!(
            (total - 1.0).abs() < 1e-12,
            "fluence conserved, got {total}"
        );
        let resp = tables
            .stopping_power(ParticleKind::Proton, MaterialKind::Si, 50.0)
            .unwrap();
        let expect = resp * RAD_PER_MEV_G;
        // Deterministic: measured 4.4e-4 (2026-11-28; the engine grid is a pure
        // function of the source, so this does not move unless the code does).
        // Was 0.02.
        assert!(
            (r.dose_rad_day / expect - 1.0).abs() < 2e-3,
            "direct dose {} vs {}",
            r.dose_rad_day,
            expect
        );
    }

    #[test]
    fn proton_energy_degrades_like_csda_range_algebra() {
        let Some(tables) = load_tables() else { return };
        let eng = engine(
            &tables,
            &[MaterialKind::Al],
            vec![mono_source(ParticleKind::Proton, 100.0)],
        );
        let tau = 2.0;
        let r = eng
            .propagate_segments(&[seg(MaterialKind::Al, tau)])
            .unwrap();
        // Expected exit energy by bisection on the master range table.
        let r100 = tables
            .csda_range_g_cm2(ParticleKind::Proton, MaterialKind::Al, 100.0)
            .unwrap();
        let target = r100 - tau;
        let (mut lo, mut hi) = (1.0, 100.0);
        for _ in 0..60 {
            let m = 0.5 * (lo + hi);
            let rm = tables
                .csda_range_g_cm2(ParticleKind::Proton, MaterialKind::Al, m)
                .unwrap();
            if rm < target {
                lo = m;
            } else {
                hi = m;
            }
        }
        let expected_exit = 0.5 * (lo + hi);
        // Mean exit energy of the transmitted primaries (secondary protons sit
        // well below; restrict to the upper half of the spectrum).
        let s = &r.spectra[Species::Proton.index()];
        let mut total = 0.0;
        let mut mean_e = 0.0;
        for (g, &w) in s.iter().enumerate() {
            let e = eng.grid().mid(g);
            if e > 50.0 {
                total += w;
                mean_e += w * e;
            }
        }
        // Measured 2026-11-28 (deterministic): survival 0.983 (nuclear removal
        // only — was bounded `> 0.5`), exit energy +0.97% over CSDA (was 3%).
        assert!(total > 0.95, "primary should survive 2 g/cm², got {total}");
        let mean_e = mean_e / total;
        assert!(
            (mean_e / expected_exit - 1.0).abs() < 0.02,
            "exit energy {mean_e:.2} vs CSDA {expected_exit:.2}"
        );
    }

    #[test]
    fn splitting_a_segment_changes_nothing() {
        let Some(tables) = load_tables() else { return };
        let eng = engine(
            &tables,
            &[MaterialKind::Al],
            vec![mono_source(ParticleKind::Proton, 80.0)],
        );
        let whole = eng
            .propagate_segments(&[seg(MaterialKind::Al, 3.0)])
            .unwrap();
        let split = eng
            .propagate_segments(&[seg(MaterialKind::Al, 1.5), seg(MaterialKind::Al, 1.5)])
            .unwrap();
        // Segment-split discretisation error, measured 6.3e-4 (2026-11-28;
        // deterministic). Was 0.01.
        assert!(
            (whole.dose_rad_day / split.dose_rad_day - 1.0).abs() < 2e-3,
            "whole {} vs split {}",
            whole.dose_rad_day,
            split.dose_rad_day
        );
    }

    /// Dose of a slab of `tau` over that of the same slab cut 0.4 / 0.6, less 1.
    fn split_change(
        tables: &PhysicsTables,
        m: MaterialKind,
        particle: ParticleKind,
        e_mev: f64,
        tau: f64,
    ) -> f64 {
        let eng = engine(tables, &[m], vec![mono_source(particle, e_mev)]);
        let whole = eng.propagate_segments(&[seg(m, tau)]).unwrap();
        let split = eng
            .propagate_segments(&[seg(m, 0.4 * tau), seg(m, 0.6 * tau)])
            .unwrap();
        let change = whole.dose_rad_day / split.dose_rad_day - 1.0;
        eprintln!("{m:?} {particle} {e_mev} MeV τ={tau}: whole/split - 1 = {change:.2e}");
        change
    }

    /// The same invariance as above, off aluminium and off protons.
    #[test]
    fn splitting_a_segment_changes_nothing_for_tungsten_protons_or_aluminium_electrons() {
        let Some(tables) = load_tables() else { return };
        let w = MaterialKind::from_id(269).expect("tungsten id");
        // Measured 2026-12-31: 9.8e-4 and 3.6e-4 (seed library 6.2e-4, 2.4e-5).
        for (m, particle, e, tau) in [
            (w, ParticleKind::Proton, 120.0, 6.0),
            (MaterialKind::Al, ParticleKind::Electron, 3.0, 0.8),
        ] {
            let change = split_change(&tables, m, particle, e, tau);
            assert!(
                change.abs() < 2e-3,
                "{m:?} {particle} τ={tau}: {change:.2e}"
            );
        }
    }

    #[test]
    fn splitting_a_segment_changes_nothing_for_tungsten_electrons() {
        let Some(tables) = load_tables() else { return };
        let w = MaterialKind::from_id(269).expect("tungsten id");
        let change = split_change(&tables, w, ParticleKind::Electron, 3.0, 1.2);
        assert!(change.abs() < 2e-3, "{change:.2e}");
    }

    /// Past the source electrons' range the dose is photons and the electrons
    /// they make. Cutting the slab halves its substeps, and products placed at
    /// the end of the substep they are born in read 10% (Al) and 6% (W) high.
    #[test]
    fn splitting_a_segment_changes_nothing_past_the_electron_range() {
        let Some(tables) = load_tables() else { return };
        let w = MaterialKind::from_id(269).expect("tungsten id");
        // Measured 2027-01-01: 4e-4 and -6.5e-3. Tungsten still moves with the
        // substep and, less, with the energy bins (1.2% from 64 substeps to 256).
        for (m, tau, limit) in [(MaterialKind::Al, 3.0, 2e-3), (w, 4.0, 0.01)] {
            let change = split_change(&tables, m, ParticleKind::Electron, 3.0, tau);
            assert!(change.abs() < limit, "{m:?} τ={tau}: {change:.2e}");
        }
    }

    /// Soft photons made in the last substep are most of the photon dose behind
    /// a thin slab, so it shows best how they are attenuated on their way out:
    /// not at all read 29% (W) and 15% (Al) above the cut slab.
    #[test]
    fn splitting_a_thin_slab_leaves_its_photon_dose_unchanged() {
        let Some(tables) = load_tables() else { return };
        let w = MaterialKind::from_id(269).expect("tungsten id");
        for (m, tau) in [(w, 0.4), (MaterialKind::Al, 0.3)] {
            let eng = engine(
                &tables,
                &[m],
                vec![mono_source(ParticleKind::Electron, 3.0)],
            );
            let photon = |pieces: usize| {
                let path = vec![seg(m, tau / pieces as f64); pieces];
                eng.propagate_segments(&path).unwrap().dose_by_species[Species::Photon.index()]
            };
            let change = photon(1) / photon(2) - 1.0;
            assert!(change.abs() < 5e-3, "{m:?} τ={tau}: {change:.2e}");
        }
    }

    #[test]
    fn proton_range_algebra_holds_across_a_material_boundary() {
        // The last segment is entered first, so the proton crosses 10 g/cm² of
        // W and then 5 g/cm² of Al, each on its own range table. (The order is
        // worth only 0.4% here; `multilayer_ordering_matters` pins it.)
        let Some(tables) = load_tables() else { return };
        let w = MaterialKind::from_id(269).expect("tungsten id");
        let p = ParticleKind::Proton;
        let eng = engine(&tables, &[MaterialKind::Al, w], vec![mono_source(p, 150.0)]);
        let r = eng
            .propagate_segments(&[seg(MaterialKind::Al, 5.0), seg(w, 10.0)])
            .unwrap();
        let after = |m, e, tau| tables.energy_after_g_cm2(p, m, e, tau).unwrap();
        let expected = after(MaterialKind::Al, after(w, 150.0, 10.0), 5.0);
        let one_material = [MaterialKind::Al, w].map(|m| after(m, 150.0, 15.0));
        for wrong in one_material {
            assert!(
                (expected / wrong - 1.0).abs() > 0.06,
                "test cannot tell the materials apart: {expected:.2} vs {wrong:.2}"
            );
        }
        let s = &r.spectra[Species::Proton.index()];
        let (mut total, mut mean_e) = (0.0, 0.0);
        for (g, &wt) in s.iter().enumerate() {
            let e = eng.grid().mid(g);
            if e > 0.6 * expected {
                total += wt;
                mean_e += wt * e;
            }
        }
        let mean_e = mean_e / total;
        eprintln!("exit {mean_e:.2} MeV vs CSDA {expected:.2}, one material {one_material:.2?}");
        // One bin of the energy grid is 3% wide.
        assert!(
            (mean_e / expected - 1.0).abs() < 0.03,
            "exit {mean_e:.2} MeV vs per-material CSDA {expected:.2}"
        );
    }

    #[test]
    fn two_engines_built_from_the_same_inputs_are_identical() {
        // The per-material tables (including the sampled proton product kernel)
        // are a pure function of the inputs, so a rebuilt engine reproduces a
        // multi-material result exactly.
        let Some(tables) = load_tables() else { return };
        let w = MaterialKind::from_id(269).expect("tungsten id");
        let src = || vec![mono_source(ParticleKind::Proton, 200.0)];
        let path = [
            seg(MaterialKind::Al, 4.0),
            seg(w, 8.0),
            seg(MaterialKind::Al, 2.0),
        ];
        let a = engine(&tables, &[MaterialKind::Al, w], src())
            .propagate_segments(&path)
            .unwrap();
        let b = engine(&tables, &[w, MaterialKind::Al, w], src())
            .propagate_segments(&path)
            .unwrap();
        assert_eq!(a.dose_rad_day.to_bits(), b.dose_rad_day.to_bits());
        for (x, y) in a.spectra.iter().zip(&b.spectra) {
            assert!(x.iter().zip(y).all(|(u, v)| u.to_bits() == v.to_bits()));
        }
    }

    #[test]
    fn photon_state_attenuates_exponentially() {
        let Some(tables) = load_tables() else { return };
        let e_gamma = 1.25;
        let eng = engine(
            &tables,
            &[MaterialKind::Al],
            vec![mono_source(ParticleKind::Photon, e_gamma)],
        );
        let tau = 0.5;
        let r = eng
            .propagate_segments(&[seg(MaterialKind::Al, tau)])
            .unwrap();
        let source_bin = eng.grid().bin_of(e_gamma).unwrap();
        let phi = r.spectra[Species::Photon.index()][source_bin];
        let mu = tables
            .photon_total_cm2_g(MaterialKind::Al, eng.grid().mid(source_bin))
            .unwrap();
        let expect = (-mu * tau).exp();
        // Compton re-entry into the source bin is small at this optical depth:
        // measured 4.3e-4 (2026-11-28, deterministic, Klein–Nishina kernel — it
        // was 8.3e-5 with the old isotropic kernel; KN is forward-peaked, so
        // more scatters stay near ε = 1, in the source bin). Bound 1.5×.
        assert!(
            (phi / expect - 1.0).abs() < 6.5e-4,
            "transmitted {phi:.4} vs exp(-μτ) {expect:.4}"
        );
    }

    #[test]
    fn spherical_exit_leaves_protons_and_bare_paths_alone() {
        let Some(tables) = load_tables() else { return };
        let path = [seg(MaterialKind::Al, 1.0)];
        // Protons: same result with or without it (photon share aside, which a
        // 100 MeV proton's secondaries make negligible but not zero).
        let straight = engine(
            &tables,
            &[MaterialKind::Al],
            vec![mono_source(ParticleKind::Proton, 100.0)],
        );
        let spherical = engine(
            &tables,
            &[MaterialKind::Al],
            vec![mono_source(ParticleKind::Proton, 100.0)],
        )
        .with_exit_geometry(TransportGeometry::Spherical4Pi);
        let a = straight.propagate_segments(&path).unwrap();
        let b = spherical.propagate_segments(&path).unwrap();
        assert_eq!(a.dose_by_species[0], b.dose_by_species[0], "proton dose");
        assert_eq!(a.dose_by_species[3], b.dose_by_species[3], "neutron dose");
        // No shield: nothing to correct, for any species.
        let e_straight = engine(
            &tables,
            &[MaterialKind::Al],
            vec![mono_source(ParticleKind::Electron, 2.0)],
        );
        let e_spherical = engine(
            &tables,
            &[MaterialKind::Al],
            vec![mono_source(ParticleKind::Electron, 2.0)],
        )
        .with_exit_geometry(TransportGeometry::Spherical4Pi);
        assert_eq!(
            e_straight.direct().unwrap().dose_rad_day,
            e_spherical.direct().unwrap().dose_rad_day
        );
    }

    #[test]
    fn spherical_exit_lowers_electron_dose_more_in_heavier_shields() {
        let Some(tables) = load_tables() else { return };
        let w = MaterialKind::from_id(269).expect("tungsten id");
        let reduction = |material: MaterialKind| {
            let build = || {
                engine(
                    &tables,
                    &[material],
                    vec![mono_source(ParticleKind::Electron, 2.0)],
                )
            };
            // The same 0.3 g/cm² of each.
            let path = [seg(material, 0.3)];
            let straight = build().propagate_segments(&path).unwrap();
            let spherical = build()
                .with_exit_geometry(TransportGeometry::Spherical4Pi)
                .propagate_segments(&path)
                .unwrap();
            spherical.dose_by_species[1] / straight.dose_by_species[1]
        };
        let (al, tungsten) = (reduction(MaterialKind::Al), reduction(w));
        assert!(al < 1.0 && al > 0.0, "Al electron reduction {al}");
        assert!(
            tungsten < al,
            "tungsten scatters more per g/cm²: W {tungsten} should be below Al {al}"
        );
    }

    #[test]
    fn spherical_exit_keeps_photon_made_electrons_in_the_spectrum_only() {
        let Some(tables) = load_tables() else { return };
        let iron = MaterialKind::from_id(271).expect("iron id");
        // 2 MeV electrons stop in 1 cm of iron: everything at the detector is
        // bremsstrahlung and the electrons it makes on the way.
        let eng = engine(
            &tables,
            &[iron],
            vec![mono_source(ParticleKind::Electron, 2.0)],
        )
        .with_exit_geometry(TransportGeometry::Spherical4Pi);
        let r = eng
            .propagate_segments(&[seg(iron, iron.density_g_cm3())])
            .unwrap();
        let e = Species::Electron.index();
        let electron_flux: f64 = r.spectra[e].iter().sum();
        assert!(
            electron_flux > 0.0,
            "no photon-made electrons in the spectrum"
        );
        // ...and none of their dose is counted as electron dose: the photon
        // kerma response already is it.
        let folded: f64 = r.spectra[e]
            .iter()
            .zip(&eng.response[e])
            .map(|(phi, resp)| phi * resp)
            .sum::<f64>()
            * RAD_PER_MEV_G;
        assert!(
            r.dose_by_species[e] < 1e-3 * folded,
            "electron dose {} should exclude the photon-made electrons ({} folded)",
            r.dose_by_species[e],
            folded
        );
        assert!(r.dose_by_species[Species::Photon.index()] > 0.0);
    }

    #[test]
    fn multilayer_ordering_matters() {
        let Some(tables) = load_tables() else { return };
        let w = MaterialKind::from_id(269).expect("tungsten id");
        let eng = engine(
            &tables,
            &[MaterialKind::Al, w],
            vec![mono_source(ParticleKind::Electron, 5.0)],
        );
        let rho_al = MaterialKind::Al.density_g_cm3();
        let rho_w = w.density_g_cm3();
        // Thick enough that 5 MeV electrons stop inside the stack in either
        // order — the detector dose is then bremsstrahlung photons, whose
        // remaining attenuation path depends on the layer order.
        // Segments are detector-outward: the LAST segment is entered first.
        let w_outer = eng
            .propagate_segments(&[seg(MaterialKind::Al, 0.2 * rho_al), seg(w, 0.2 * rho_w)])
            .unwrap();
        let w_inner = eng
            .propagate_segments(&[seg(w, 0.2 * rho_w), seg(MaterialKind::Al, 0.2 * rho_al)])
            .unwrap();
        let ratio = w_outer.dose_rad_day / w_inner.dose_rad_day.max(1e-300);
        eprintln!("W-outer / W-inner = {ratio:.3}");
        // Electrons stopping in tungsten make more bremsstrahlung than in
        // aluminium, so the order has a sign: segments taken the wrong way
        // round read the reciprocal. Measured 2026-12-31: 1.144 on the full and
        // the published library, 1.263 on the seed one (1.251 on 2026-11-28).
        assert!(
            ratio > 1.1,
            "tungsten outside should give more dose than inside, ratio {ratio}"
        );
    }

    #[test]
    fn source_characteristics_conserve_spectrum_integral() {
        let spectrum = Spectrum::from_points(vec![(1.0, 1.0e5), (10.0, 1.0e4), (100.0, 1.0e2)]);
        let chars =
            SourceCharacteristics::from_spectrum(&spectrum, ParticleKind::Proton, 256).unwrap();
        let total: f64 = chars.weight.iter().sum();
        let expect = spectrum.integral();
        // Quadrature error, measured 5.3e-6 (2026-11-28). Was 0.01.
        assert!(
            (total / expect - 1.0).abs() < 2e-5,
            "characteristics {total:.4e} vs spectrum integral {expect:.4e}"
        );
    }

    const FE56: ParticleKind = ParticleKind::HeavyIon { z: 26, a: 56 };

    /// Ion stopping is `S_ion(E) = z²·S_p(E/A)`, which integrates to the textbook
    /// `R_ion(E) = (A/z²)·R_p(E/A)`. The engine builds a real per-ion table rather
    /// than applying that shortcut, so this checks the table against the closed
    /// form.
    ///
    /// This test first asserted `A²/z²`, which is what the implementation then
    /// did — 56× too long for iron. Deriving the "analytic" comparison from the
    /// code's own scaling is what let that pass, so the absolute anchor below
    /// (iron ranging ~30 g/cm² of aluminium at 1 GeV/n, a number from the
    /// heavy-ion literature) matters more than the relative check.
    #[test]
    fn ion_range_table_matches_analytic_scaling() {
        let Some(tables) = load_tables() else { return };
        let eng = engine(&tables, &[MaterialKind::Al], vec![mono_source(FE56, 5.6e4)]);
        let mat = &eng.materials[&MaterialKind::Al];
        let edges = eng.grid.edges();
        let ion = &mat.ions[0];

        let (z, a) = (26.0_f64, 56.0_f64);
        for e_per_n in [10.0, 100.0, 1000.0] {
            let e_total = e_per_n * a;
            let got = ion.range_at(edges, e_total);
            let expect = (a / (z * z))
                * tables
                    .csda_range_g_cm2(ParticleKind::Proton, MaterialKind::Al, e_per_n)
                    .unwrap();
            // Table integration error, measured ≤ 1.6e-4 at 10/100/1000 MeV/n
            // (2026-11-28, deterministic). Was 0.05.
            assert!(
                (got / expect - 1.0).abs() < 5e-4,
                "Fe-56 range at {e_per_n} MeV/n: table {got:.4e} vs analytic {expect:.4e} g/cm²"
            );
        }

        // Absolute anchor: ~30 g/cm² of Al at 1 GeV/n (~11 cm).
        let r_1gev = ion.range_at(edges, 1000.0 * a);
        assert!(
            (20.0..45.0).contains(&r_1gev),
            "Fe-56 at 1 GeV/n should range ~30 g/cm² in Al, table says {r_1gev:.1}"
        );
    }

    /// Ions deplete by their total reaction cross section (Fe-56: the Geant4
    /// `_g4ion` table). Nothing else
    /// in the engine removes them, so surviving weight is a direct read of the
    /// attenuation path.
    #[test]
    fn ion_attenuates_with_depth() {
        let Some(tables) = load_tables() else { return };
        // 1 GeV/n Fe-56 — relativistic, so range is long and the weight loss
        // is attenuation rather than stopping.
        let eng = engine(&tables, &[MaterialKind::Al], vec![mono_source(FE56, 5.6e4)]);
        let survivals: Vec<f64> = [1.0, 5.0, 20.0]
            .iter()
            .map(|&tau| {
                let r = eng
                    .propagate_segments(&[seg(MaterialKind::Al, tau)])
                    .unwrap();
                r.ion_spectra[0].iter().sum::<f64>()
            })
            .collect();

        assert!(
            survivals[1] < survivals[0] && survivals[2] < survivals[1],
            "survival must fall monotonically with depth: {survivals:?}"
        );

        // Σ_R integrated along the slowing ion: 1000 MeV/n falls to 546 behind
        // 20 g/cm², and the Geant4 Σ_R with it, so exp(-Σ_R(1000)·τ) is 1.5%
        // low there. E(x) from the proton curve at equal E/A, whose range
        // scales by A/z².
        let (z, a) = (26.0_f64, 56.0_f64);
        let sigma_at = |x: f64| {
            let e_per_n = tables
                .energy_after_g_cm2(
                    ParticleKind::Proton,
                    MaterialKind::Al,
                    1000.0,
                    x * z * z / a,
                )
                .unwrap();
            hadronic::macroscopic_sigma_cm2_g(&tables, FE56, MaterialKind::Al, e_per_n * a)
        };
        for (tau, got) in [1.0, 5.0, 20.0].iter().zip(&survivals) {
            let n = 200;
            let dx = tau / n as f64;
            let depth: f64 = (0..n).map(|i| sigma_at((i as f64 + 0.5) * dx) * dx).sum();
            let expect = (-depth).exp();
            eprintln!("Fe-56 survival at {tau} g/cm²: {got:.5}, path integral {expect:.5}");
            // The engine interpolates its depth table between energy bins.
            assert!(
                (got / expect - 1.0).abs() < 5e-3,
                "Fe survival at {tau} g/cm² Al is {got:.4}, expected {expect:.4}"
            );
        }
    }

    /// The heavy-ion tracking cut is a TRANSPORT cut, not a tally filter: an ion
    /// born below `ion_min_energy_mev_per_nucleon` never enters the state at all.
    ///
    /// Fe-56 at 1 MeV/u has a residual range of ~4×10⁻⁴ g/cm² — it cannot leave
    /// the paint on a spacecraft, let alone reach a detector — but its LET is
    /// ~10⁴ keV/µm, so counting it would put weight at the very top of the LET
    /// spectrum, exactly where SEE rate integrals are most sensitive.
    #[test]
    fn ions_below_the_per_nucleon_cut_are_not_transported() {
        let Some(tables) = load_tables() else { return };
        let mut cuts = default_cuts();
        cuts.ion_min_energy_mev_per_nucleon = 10.0;

        // 1 MeV/u: below the cut. Building an engine from it alone must fail
        // rather than silently return a zero answer.
        let err = match DeterministicEngine::build(
            &tables,
            &[MaterialKind::Al],
            MaterialKind::Si,
            MaterialKind::Si.density_g_cm3() * 0.01,
            cuts,
            vec![mono_source(FE56, 56.0)],
        ) {
            Ok(_) => panic!("a 1 MeV/u-only Fe source must not build an engine"),
            Err(e) => e.to_string(),
        };
        assert!(err.contains("below the heavy-ion tracking cut"), "{err}");

        // Mixed source: only the 100 MeV/u characteristic survives, so the
        // unshielded LET histogram holds exactly one particle, not two.
        let eng = DeterministicEngine::build(
            &tables,
            &[MaterialKind::Al],
            MaterialKind::Si,
            MaterialKind::Si.density_g_cm3() * 0.01,
            cuts,
            vec![SourceCharacteristics {
                particle: FE56,
                energy_mev: vec![56.0, 5.6e3],
                weight: vec![1.0, 1.0],
            }],
        )
        .unwrap();
        let r = eng.direct().unwrap();
        let total: f64 = r.let_diff.iter().sum();
        assert!(
            (total - 1.0).abs() < 1e-9,
            "LET histogram holds {total} particles; the 1 MeV/u ion must be cut"
        );
    }

    /// Raising the cut truncates the TOP of the LET spectrum, because high LET
    /// means low energy — that is the whole reason the cut exists. A GCR-like
    /// Fe-56 spectrum spanning 1 → 1000 MeV/u, folded unshielded so the result
    /// depends only on the cut and not on how much range the shield eats.
    #[test]
    fn a_higher_cut_truncates_the_top_of_the_let_spectrum() {
        let Some(tables) = load_tables() else { return };
        let a = 56.0;
        let top_let = |cut: f64| -> f64 {
            let mut cuts = default_cuts();
            cuts.ion_min_energy_mev_per_nucleon = cut;
            let eng = DeterministicEngine::build(
                &tables,
                &[MaterialKind::Al],
                MaterialKind::Si,
                MaterialKind::Si.density_g_cm3() * 0.01,
                cuts,
                vec![SourceCharacteristics {
                    particle: FE56,
                    // 1, 10, 100, 1000 MeV/u
                    energy_mev: vec![a, 10.0 * a, 100.0 * a, 1000.0 * a],
                    weight: vec![1.0; 4],
                }],
            )
            .unwrap();
            let r = eng.direct().unwrap();
            let grid = eng.let_grid();
            (0..grid.n_bins())
                .filter(|&b| r.let_diff[b] > 0.0)
                .map(|b| grid.mid(b))
                .fold(0.0_f64, f64::max)
        };
        // Cut below every characteristic → the 1 MeV/u ion sets the top.
        let loose = top_let(0.5);
        // Default cut → the 1 MeV/u ion is gone, 10 MeV/u sets the top.
        let default_cut = top_let(10.0);
        // Above all but the fastest → only the 1000 MeV/u ion survives.
        let tight = top_let(500.0);
        assert!(loose > 0.0, "the loose cut should leave some LET signal");
        assert!(
            default_cut < loose,
            "the default 10 MeV/u cut left the top LET bin at {default_cut} (loose: {loose})"
        );
        assert!(
            tight < default_cut,
            "a 500 MeV/u cut left the top LET bin at {tight} (default: {default_cut})"
        );
    }

    /// The removed weight is discarded, not redistributed: with no fragment
    /// model, ion weight can only ever decrease.
    #[test]
    fn ion_weight_is_never_created() {
        let Some(tables) = load_tables() else { return };
        let eng = engine(&tables, &[MaterialKind::Al], vec![mono_source(FE56, 5.6e4)]);
        let direct: f64 = eng.direct().unwrap().ion_spectra[0].iter().sum();
        let shielded: f64 = eng
            .propagate_segments(&[seg(MaterialKind::Al, 3.0)])
            .unwrap()
            .ion_spectra[0]
            .iter()
            .sum();
        assert!(
            direct <= 1.0 + 1e-12,
            "direct ion weight {direct} exceeds source"
        );
        assert!(
            shielded <= direct,
            "shielded {shielded} above unshielded {direct}"
        );
    }

    /// At equal energy **per nucleon** the LET ratio between an ion and a proton
    /// is exactly `z²` — mass stopping power carries no `1/A`. That makes this an
    /// exact assertion rather than an order-of-magnitude one, and it pins the LET
    /// conversion, the ion stopping scale and the histogram binning together.
    ///
    /// Asserted `z²/A` until 2026-07-29, matching the implementation's own error.
    #[test]
    fn ion_let_exceeds_proton_by_z_squared() {
        let Some(tables) = load_tables() else { return };
        let eng = engine(
            &tables,
            &[MaterialKind::Al],
            vec![
                mono_source(FE56, 5.6e3),
                mono_source(ParticleKind::Proton, 100.0),
            ],
        );
        let r = eng.direct().unwrap();
        let grid = eng.let_grid();

        let occupied: Vec<usize> = (0..grid.n_bins())
            .filter(|&b| r.let_diff[b] > 0.0)
            .collect();
        assert_eq!(
            occupied.len(),
            2,
            "expected one LET bin for the proton and one for Fe, got {occupied:?}"
        );
        // Both sources sit at 100 MeV/n, so the LET ratio is z² = 676.
        // Bin quantisation is 24 bins/decade (~10% per bin); the underlying
        // values agree to round-off (let_spectrum's z² test). Measured 7.8e-3
        // (2026-11-28); half a bin (5%) catches any whole-bin shift, which
        // the old 0.12 let through.
        let (lo, hi) = (grid.mid(occupied[0]), grid.mid(occupied[1]));
        let expect = (26.0_f64).powi(2);
        assert!(
            (hi / lo / expect - 1.0).abs() < 0.05,
            "Fe/proton LET ratio {:.2} (from {hi:.2} and {lo:.2} keV/µm) should be z² = {expect:.0}",
            hi / lo
        );
        // Total LET-binned flux equals the transported charged flux.
        let total: f64 = r.let_diff.iter().sum();
        assert!(
            (total - 2.0).abs() < 1e-9,
            "LET histogram holds {total} particles, expected 2"
        );
    }

    /// A 100 MeV/n iron ion is stopped by 1 g/cm² of aluminium.
    ///
    /// Its range is (A/z²)·R_p(100 MeV) ≈ 0.82 g/cm², so it must not reach the
    /// detector. With the old z²/A stopping this ion had a ~46 g/cm² range and
    /// crossed the shield with most of its energy — the single most visible
    /// symptom of that bug in transport terms.
    #[test]
    fn iron_at_100_mev_per_nucleon_is_stopped_by_1_g_cm2_of_al() {
        let Some(tables) = load_tables() else { return };
        let eng = engine(&tables, &[MaterialKind::Al], vec![mono_source(FE56, 5.6e3)]);
        let r = eng
            .propagate_segments(&[seg(MaterialKind::Al, 1.0)])
            .unwrap();
        let survived: f64 = r.ion_spectra[0].iter().sum();
        assert!(
            survived <= 0.0,
            "100 MeV/n Fe should stop inside 1 g/cm² Al (range ~0.82), {survived:.3e} survived"
        );
        // Half that thickness leaves it alive, so the test is about ranging out
        // rather than about everything being absorbed unconditionally.
        let thin = eng
            .propagate_segments(&[seg(MaterialKind::Al, 0.4)])
            .unwrap();
        assert!(
            thin.ion_spectra[0].iter().sum::<f64>() > 0.0,
            "0.4 g/cm² Al should not stop a 100 MeV/n Fe ion"
        );
    }

    /// Ion dose reaches the detector and enters the total, and the per-ion
    /// breakdown sums to the reported ion dose.
    #[test]
    fn ion_dose_reaches_the_detector() {
        let Some(tables) = load_tables() else { return };
        // 1 GeV/n Fe: range ~30 g/cm² of Al, so it crosses a 1 g/cm² wall and
        // this test measures scoring rather than ranging out.
        let eng = engine(
            &tables,
            &[MaterialKind::Al],
            vec![
                mono_source(FE56, 5.6e4),
                mono_source(ParticleKind::Proton, 1000.0),
            ],
        );
        let r = eng
            .propagate_segments(&[seg(MaterialKind::Al, 1.0)])
            .unwrap();
        assert!(r.dose_ion() > 0.0, "no ion dose scored");
        assert_eq!(r.dose_by_ion.len(), 1);
        let total = r.dose_by_species.iter().sum::<f64>() + r.dose_ion();
        assert!(
            (r.dose_rad_day - total).abs() < 1e-12 * total.max(1.0),
            "dose_rad_day {} must equal species + ion dose {}",
            r.dose_rad_day,
            total
        );
        // Fe deposits Z²/A ≈ 12× a proton's stopping power per nucleon, so at
        // equal energy per nucleon it dominates the dose.
        assert!(
            r.dose_ion() > r.dose_by_species[Species::Proton.index()],
            "Fe dose {:.3e} should exceed proton dose {:.3e}",
            r.dose_ion(),
            r.dose_by_species[Species::Proton.index()]
        );
    }
}
