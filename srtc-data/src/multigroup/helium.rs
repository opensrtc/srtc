//! Light-ion (⁴He, ³He, d, t) multigroup blocks: mesh, continuous slowing
//! down, nuclear removal and production, all from database tables; and the
//! proton → light-ion production the proton block feeds them with.
//!
//! * **Mesh.** Each light-ion block is the proton (hadron) mesh read per
//!   nucleon: ⁴He bounds are 4× the proton bounds, ³He and t 3×, d 2×, stored
//!   in the ion's TOTAL kinetic energy like every other block. So a proton
//!   and every light ion in the same group index move at (nearly) the same
//!   velocity, and a product with velocity ratio x ≈ 1 lands in the same
//!   group index it left.
//! * **Stopping.** Helium: the material's own ASTAR alpha curve
//!   (`data/reference/stopping`, the rows `stopping_db` returns as
//!   `"alpha"`); ³He reads it at the same velocity, `S_He3(E) =
//!   S_α(E·m_α/m_He3)`. Deuteron and triton: the material's own PSTAR proton
//!   curve at equal energy per nucleon, `S_d(E) = S_p(E/2)`, `S_t(E) =
//!   S_p(E/3)` (z = 1, so no z² factor) — exactly the 1D stack's rule
//!   (`PhysicsTables::stopping_power` → `ion_stopping_from_proton`, E/A with
//!   A the mass number). No curve is borrowed from another material, and the
//!   analytic Bethe model in `bragg` is not used.
//! * **Nuclear.** The Geant4 ion tables (`data/reference/ion_frag`, read by
//!   [`crate::ion_frag::IonFrag`] — the same rows the 1D library carries as
//!   `alpha_*_g4ion`, `he3_*_g4ion`, `deuteron_*_g4ion`, `triton_*_g4ion`):
//!   inelastic σ per atom, and per reaction the multiplicity and
//!   velocity-ratio spectrum of n, p, d, t, ³He, ⁴He and γ, 10 MeV/n –
//!   10 GeV/n. Below the first generator point (10 MeV/n) the block has NO
//!   nuclear reaction: the tables say nothing there, and holding the 10 MeV/n
//!   σ flat down to 1 keV/n (what the 1D runtime does, under its own 10 MeV/n
//!   ion transport cut) put reactions far below the Coulomb barrier whose
//!   transposed production columns gave a low-energy adjoint proton
//!   cross-block rates ~10³ × its own collision rate — the alpha adjoint lost
//!   all but ~5 of 16 000 histories to that tail (n_eff, `SRTC_ADJ_TAIL`). A
//!   10 MeV/n alpha (deuteron) has ~0.5% (~1%) reaction probability over its
//!   remaining range in Al, which is what this leaves out.
//!   Every light product has a block and is emitted into it. The tables make
//!   no projectile-like fragment heavier than ⁴He for these four projectiles
//!   (`frags.csv` has no rows for them); what they do make beyond the light
//!   products is the per-reaction `slow_remnant_energy_mev` — kinetic energy
//!   of the slow (x ≤ 0.5) z ≥ 3 target remnants — which becomes
//!   [`IonBlockData::local_mev`] and is deposited at the reaction site
//!   (pions, `pion_energy_mev`, are not: they are neither slow nor
//!   transported, and leave the problem as in the 1D engine).
//! * **Neutron → light ions** ([`neutron_light_ion_production`]): the same
//!   build for a neutron projectile, on the neutron mesh, from the neutron
//!   MF6 MT5 products (20 MeV up in JENDL-5) and the `hadron_he` neutron rows.
//!   Not below 20 MeV: (n,α), (n,d), (n,t) there are their own MTs.
//! * **Proton → light ions** ([`proton_light_ion_production`]): JENDL-5 proton
//!   MF6 MT5 products ZAP 2004 / 2003 / 1002 / 1003 (LAW 7, with emission
//!   cosines) up to the evaluation top (200 MeV), the Geant4 `hadron_he`
//!   yields and dN/dE' above it — never an invented spectrum.
//! * **Angles.** The ion tables carry no angular data. A product faster than
//!   half the projectile's velocity (x ≥ 0.5: a projectile fragment) is given
//!   mean cosine [`FRAGMENT_MU_BAR`], slower ones (evaporation, target
//!   fragments) and photons are isotropic. This is a kinematic approximation,
//!   not database data, and it is the only one here (proton → light-ion
//!   products take the evaluation's LAW 7 cosines; above 200 MeV the cosine
//!   of the evaluation's top incident row).

use crate::ion_frag::IonFrag;
use crate::multigroup::groups::GroupStructure;
use crate::multigroup::matrices::HadronGroupXS;
use crate::multigroup::mixing::{HadronPhotonProduction, PnProduction};
use crate::multigroup::stopping_lookup::electron_slowdown_groups;
use crate::types::ElementFraction;

/// ⁴He nuclear rest mass [MeV] (CODATA 2018) — same value as the main crate's
/// `physics::tables::ALPHA_MASS_MEV`.
pub const ALPHA_MASS_MEV: f64 = 3_727.379_406_6;
/// ³He nuclear (helion) rest mass [MeV] (CODATA 2018).
pub const HELION_MASS_MEV: f64 = 2_808.391_607_43;
/// Deuteron rest mass [MeV] (CODATA 2018).
pub const DEUTERON_MASS_MEV: f64 = 1_875.612_942_57;
/// Triton rest mass [MeV] (CODATA 2018).
pub const TRITON_MASS_MEV: f64 = 2_808.921_132_98;

/// Mean emission cosine given to projectile fragments (x ≥ 0.5). See the
/// module docs: the ion tables have no angular data.
pub const FRAGMENT_MU_BAR: f64 = 0.9;

const GROUP_SUBNODES: usize = 32;
const AVOGADRO: f64 = 6.022_140_76e23;

/// The four light-ion species with a multigroup block (helium: schema 2,
/// deuteron and triton: schema 3). Named `Helium` for history; it covers the
/// hydrogen ions too.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Helium {
    Alpha,
    He3,
    Deuteron,
    Triton,
}

impl Helium {
    /// Projectile / product spelling in `data/reference/ion_frag`.
    pub fn tag(self) -> &'static str {
        match self {
            Helium::Alpha => "alpha",
            Helium::He3 => "he3",
            Helium::Deuteron => "deuteron",
            Helium::Triton => "triton",
        }
    }
    pub fn mass_number(self) -> f64 {
        match self {
            Helium::Alpha => 4.0,
            Helium::He3 | Helium::Triton => 3.0,
            Helium::Deuteron => 2.0,
        }
    }
    pub fn mass_mev(self) -> f64 {
        match self {
            Helium::Alpha => ALPHA_MASS_MEV,
            Helium::He3 => HELION_MASS_MEV,
            Helium::Deuteron => DEUTERON_MASS_MEV,
            Helium::Triton => TRITON_MASS_MEV,
        }
    }
    /// ENDF ZA of the species as an MF6 product.
    pub fn zap(self) -> i64 {
        match self {
            Helium::Alpha => 2004,
            Helium::He3 => 2003,
            Helium::Deuteron => 1002,
            Helium::Triton => 1003,
        }
    }
    /// True for the z = 2 species (stopping from the ASTAR alpha curve).
    pub fn is_helium(self) -> bool {
        matches!(self, Helium::Alpha | Helium::He3)
    }
}

/// The light-ion block mesh: the proton mesh `gs_h` read per nucleon, stored
/// in the ion's total kinetic energy.
pub fn helium_mesh(gs_h: &GroupStructure, species: Helium) -> GroupStructure {
    let a = species.mass_number();
    GroupStructure {
        bounds_ev: gs_h.bounds_ev.iter().map(|b| b * a).collect(),
    }
}

/// Stopping curve [MeV, MeV cm²/g] of `species` from the material's ALPHA
/// curve: the alpha itself unchanged, ³He at equal velocity
/// (`E_He3 = E_α · m_He3/m_α`, same S).
pub fn helium_stopping_points(alpha_points: &[(f64, f64)], species: Helium) -> Vec<(f64, f64)> {
    let k = species.mass_mev() / ALPHA_MASS_MEV;
    alpha_points.iter().map(|&(e, s)| (e * k, s)).collect()
}

/// Stopping curve [MeV, MeV cm²/g] of any light-ion `species`: helium from the
/// material's ASTAR alpha curve ([`helium_stopping_points`]); deuteron and
/// triton from its PSTAR proton curve at equal energy per nucleon,
/// `S_ion(E) = S_p(E/A)` (z = 1) — the 1D engine's `ion_stopping_from_proton`.
pub fn light_ion_stopping_points(
    alpha_points: &[(f64, f64)],
    proton_points: &[(f64, f64)],
    species: Helium,
) -> Vec<(f64, f64)> {
    if species.is_helium() {
        helium_stopping_points(alpha_points, species)
    } else {
        let a = species.mass_number();
        proton_points.iter().map(|&(e, s)| (e * a, s)).collect()
    }
}

/// Everything [`crate::multigroup::matrices::IonBlock`] borrows, owned.
#[derive(Debug, Clone)]
pub struct IonBlockData {
    pub gs: GroupStructure,
    pub xs: HadronGroupXS,
    pub to_proton: PnProduction,
    pub to_neutron: PnProduction,
    pub to_alpha: PnProduction,
    pub to_he3: PnProduction,
    pub to_deuteron: PnProduction,
    pub to_triton: PnProduction,
    pub to_photon: HadronPhotonProduction,
    /// Per group, MeV per inelastic reaction left in slow z ≥ 3 remnants
    /// (`slow_remnant_energy_mev`), deposited locally by the forward tracker.
    pub local_mev: Vec<f64>,
}

/// [`interp_int3`] for a cross section: ZERO below the first tabulated
/// energy (no data, no reaction — see the module docs), held above the last.
fn interp_int3_sigma(curve: &[(f64, f64)], e: f64) -> f64 {
    match curve.first() {
        Some(&(e0, _)) if e >= e0 => interp_int3(curve, e),
        _ => 0.0,
    }
}

/// Linear in y, logarithmic in E (ENDF INT=3), clamped at both ends — the
/// rule `ion_frag` and the 1D runtime use for these tables.
fn interp_int3(curve: &[(f64, f64)], e: f64) -> f64 {
    if curve.is_empty() {
        return 0.0;
    }
    if e <= curve[0].0 {
        return curve[0].1;
    }
    for w in curve.windows(2) {
        let ((e0, y0), (e1, y1)) = (w[0], w[1]);
        if e <= e1 {
            return y0 + (y1 - y0) * (e / e0).ln() / (e1 / e0).ln();
        }
    }
    curve[curve.len() - 1].1
}

/// Half-width of one `spectra.csv` x bin in log10 (12 bins per decade).
const X_BIN_HALF_LOG10: f64 = 1.0 / 24.0;

/// One product's per-reaction emission onto a target block.
///
/// `spectra`: incident total energy [MeV] → list of (x bin midpoint, dN/dx).
/// `a_out`: product mass number (0 for photons, whose x is E'/(E/A)).
#[allow(clippy::too_many_arguments)]
fn production_table(
    gs_in: &GroupStructure,
    a_proj: f64,
    yields: &[(f64, f64)],
    spectra: &[(f64, Vec<(f64, f64)>)],
    gs_out: &GroupStructure,
    a_out: f64,
) -> PnProduction {
    let n_in = gs_in.n_groups();
    let n_out = gs_out.n_groups();
    let mut out = PnProduction {
        yield_by_group: vec![0.0; n_in],
        emission: vec![vec![0.0; n_out]; n_in],
        mu_bar: vec![vec![0.0; n_out]; n_in],
    };
    if yields.is_empty() || spectra.is_empty() {
        return out;
    }
    let e_top = gs_out.bounds_ev[0] / 1.0e6;
    let e_bot = gs_out.bounds_ev[n_out] / 1.0e6;
    for g in 0..n_in {
        let y = gs_in.group_average(g, |e_ev| interp_int3(yields, e_ev / 1.0e6), GROUP_SUBNODES);
        if y <= 0.0 {
            continue;
        }
        let e_in = gs_in.midpoint_energy(g) / 1.0e6;
        let eps = e_in / a_proj; // projectile energy per nucleon [MeV/n]
                                 // Nearest tabulated incident energy (in log): the shape in x changes
                                 // slowly with energy, which is why ion_frag stores spectra only at the
                                 // generator points.
        let (_, rows) = spectra
            .iter()
            .min_by(|a, b| (a.0 / e_in).ln().abs().total_cmp(&(b.0 / e_in).ln().abs()))
            .expect("non-empty");
        let mut row = vec![0.0; n_out];
        let mut total = 0.0;
        for &(x_mid, dndx) in rows {
            if dndx <= 0.0 {
                continue;
            }
            let x_lo = x_mid * 10f64.powf(-X_BIN_HALF_LOG10);
            let x_hi = x_mid * 10f64.powf(X_BIN_HALF_LOG10);
            let p = dndx * (x_hi - x_lo);
            total += p;
            let scale = if a_out > 0.0 { eps * a_out } else { eps };
            let (lo, hi) = (x_lo * scale, x_hi * scale);
            if hi <= e_bot {
                continue; // below the block: under the transport floor
            }
            if lo >= e_top {
                row[0] += p; // above the block: the top group, as deposit_emissions clamps
                continue;
            }
            // Uniform in x ⇒ uniform in E' across the bin: split by overlap.
            let width = hi - lo;
            for (go, slot) in row.iter_mut().enumerate() {
                let (glo, ghi) = gs_out.group_bounds(go);
                let (glo, ghi) = (glo / 1.0e6, ghi / 1.0e6);
                let ov = hi.min(ghi) - lo.max(glo);
                if ov > 0.0 {
                    *slot += p * ov / width;
                }
            }
            if hi > e_top {
                row[0] += p * (hi - e_top) / width;
            }
        }
        let kept: f64 = row.iter().sum();
        if total <= 0.0 || kept <= 0.0 {
            continue;
        }
        // The yield counts only what lands in the block; the emission row is
        // normalised over those.
        out.yield_by_group[g] = y * kept / total;
        for (go, w) in row.iter().enumerate() {
            out.emission[g][go] = w / kept;
            if a_out > 0.0 {
                let x_out = gs_out.midpoint_energy(go) / 1.0e6 / (a_out * eps);
                if x_out >= 0.5 {
                    out.mu_bar[g][go] = FRAGMENT_MU_BAR;
                }
            }
        }
    }
    out
}

/// Build one light-ion species' block inputs for `material_id`.
///
/// `gs_h` / `gs_n` / `gs_g` are the proton / neutron / photon meshes,
/// `alpha_points` / `proton_points` the material's ASTAR alpha and PSTAR
/// proton stopping curves [MeV, MeV cm²/g] (see [`light_ion_stopping_points`]).
#[allow(clippy::too_many_arguments)]
pub fn ion_block_data(
    db: &IonFrag,
    species: Helium,
    material_id: u16,
    fractions: &[&ElementFraction],
    gs_h: &GroupStructure,
    gs_n: &GroupStructure,
    gs_g: &GroupStructure,
    alpha_points: &[(f64, f64)],
    proton_points: &[(f64, f64)],
) -> IonBlockData {
    let gs = helium_mesh(gs_h, species);
    let n = gs.n_groups();
    let a_proj = species.mass_number();
    let rows = db.material_rows(species.tag(), material_id, "mg", fractions);

    // σ: barn per atom of the material (atom-fraction sum) → cm²/g with the
    // atom-fraction mean molar mass, the same N_A/A pairing as mixing.rs.
    let mean_a: f64 = {
        let (fa, f): (f64, f64) =
            fractions
                .iter()
                .filter(|f| f.atom_fraction > 0.0)
                .fold((0.0, 0.0), |(fa, f), e| {
                    (
                        fa + e.atom_fraction * crate::evaluated::element_atomic_mass(e.z),
                        f + e.atom_fraction,
                    )
                });
        if f > 0.0 {
            fa / f
        } else {
            0.0
        }
    };
    let mut sigma: Vec<(f64, f64)> = rows
        .reactions
        .iter()
        .map(|r| (r.energy_mev, r.sigma_barn))
        .collect();
    sigma.sort_by(|a, b| a.0.total_cmp(&b.0));
    let conv = if mean_a > 0.0 {
        1.0e-24 * AVOGADRO / mean_a
    } else {
        0.0
    };
    let inelastic: Vec<f64> = (0..n)
        .map(|g| {
            conv * gs.group_average(g, |e| interp_int3_sigma(&sigma, e / 1.0e6), GROUP_SUBNODES)
        })
        .collect();

    let stopping = light_ion_stopping_points(alpha_points, proton_points, species);
    let csda = electron_slowdown_groups(&gs, &stopping);

    let xs = HadronGroupXS {
        elastic: vec![0.0; n],
        mu_bar: vec![0.0; n],
        inelastic,
        csda,
        capture: vec![0.0; n],
        fine_total: Vec::new(),
    };

    let product = |name: &str, gs_out: &GroupStructure, a_out: f64| -> PnProduction {
        let mut yields: Vec<(f64, f64)> = rows
            .yields
            .iter()
            .filter(|y| y.product == name)
            .map(|y| (y.energy_mev, y.value))
            .collect();
        yields.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut spectra: Vec<(f64, Vec<(f64, f64)>)> = Vec::new();
        for s in rows.spectra.iter().filter(|s| s.product == name) {
            match spectra
                .iter_mut()
                .find(|(e, _)| (*e / s.incident_mev - 1.0).abs() < 1e-9)
            {
                Some((_, v)) => v.push((s.secondary_mev, s.density)),
                None => spectra.push((s.incident_mev, vec![(s.secondary_mev, s.density)])),
            }
        }
        production_table(&gs, a_proj, &yields, &spectra, gs_out, a_out)
    };
    let gs_alpha = helium_mesh(gs_h, Helium::Alpha);
    let gs_he3 = helium_mesh(gs_h, Helium::He3);
    let to_proton = product("proton", gs_h, 1.0);
    let to_neutron = product("neutron", gs_n, 1.0);
    let to_alpha = product("alpha", &gs_alpha, 4.0);
    let to_he3 = product("he3", &gs_he3, 3.0);
    let gs_d = helium_mesh(gs_h, Helium::Deuteron);
    let gs_t = helium_mesh(gs_h, Helium::Triton);
    let to_deuteron = product("deuteron", &gs_d, 2.0);
    let to_triton = product("triton", &gs_t, 3.0);
    // Slow-remnant energy per reaction, group-averaged (held flat below the
    // first generator point like the per-reaction yields; there is no
    // reaction there, so neither the forward deposit nor the adjoint kerma
    // σ·E_local sees it).
    let remnant = db.material_remnant_energy(species.tag(), fractions);
    let local_mev: Vec<f64> = (0..n)
        .map(|g| {
            gs.group_average(g, |e| interp_int3(&remnant, e / 1.0e6), GROUP_SUBNODES)
                .max(0.0)
        })
        .collect();
    let g = product("photon", gs_g, 0.0);
    let to_photon = HadronPhotonProduction {
        yield_by_group: g.yield_by_group,
        emission: g.emission,
        mu_bar: g.mu_bar,
    };
    IonBlockData {
        gs,
        xs,
        to_proton,
        to_neutron,
        to_alpha,
        to_he3,
        to_deuteron,
        to_triton,
        to_photon,
        local_mev,
    }
}

/// Proton → light-ion production on the proton mesh `gs_h` (incident) and the
/// species' own block mesh (emitted): per proton group, the multiplicity per
/// non-elastic reaction, its emission over the ion groups and the mean
/// emission cosine.
///
/// * Up to the evaluation top (200 MeV in JENDL-5): the proton MF6 MT5 product
///   `species.zap()` (LAW 7) of each nuclide, weighted by its share of the
///   non-elastic rate (`mixing::NonelasticShares`) — yield
///   `y(E)`, the nearest incident row's secondary-energy spectrum (trapezoid
///   areas binned by segment midpoint, as the (p,xp) build does) and its
///   Legendre P1/P0 cosine per emitted group. A nuclide whose evaluation has
///   no such product contributes nothing.
/// * Above it: the Geant4 `hadron_he` rows of the material (per-reaction
///   multiplicity and dN/dE' on 10 bins/decade, `hadron_he::material_rows`,
///   the pointwise library's `_g4he` channel), the cosine carried from the
///   evaluation's top incident row per emitted group (the same directed
///   extrapolation the (p,xn) extension makes; zero, i.e. isotropic, where
///   the evaluation has none). `he = None` clamps at the evaluation top
///   instead (unit tests only).
///
/// Products below the ion mesh floor are dropped (under the transport floor);
/// the yield counts only what lands in the block.
pub fn proton_light_ion_production(
    catalog: &crate::endf_catalog::EndfCatalog,
    he: Option<&crate::hadron_he::HadronHe>,
    material_id: u16,
    fractions: &[&ElementFraction],
    gs_h: &GroupStructure,
    species: Helium,
) -> anyhow::Result<PnProduction> {
    nucleon_light_ion_production(
        catalog,
        he,
        material_id,
        fractions,
        gs_h,
        gs_h,
        species,
        Nucleon::Proton,
    )
}

/// The projectile of a nucleon → light-ion production table.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Nucleon {
    Proton,
    Neutron,
}

impl Nucleon {
    /// The sublibrary folder of the evaluated store.
    fn folder(self) -> &'static str {
        match self {
            Nucleon::Proton => "p",
            Nucleon::Neutron => "n",
        }
    }
    /// The projectile name of the Geant4 `hadron_he` tables.
    fn name(self) -> &'static str {
        match self {
            Nucleon::Proton => "proton",
            Nucleon::Neutron => "neutron",
        }
    }
}

/// Neutron → light-ion production: [`proton_light_ion_production`] for a
/// neutron projectile, per group of the NEUTRON mesh `gs_n`, per non-elastic
/// reaction (total − elastic, capture included). The evaluated part is the
/// neutron MF6 MT5 products, which JENDL-5 carries from 20 MeV up; below a
/// nuclide's first MT5 incident energy it contributes nothing, so the
/// low-energy (n,α) / (n,d) / (n,t) channels (MT107 / 104 / 105, B-10 and
/// Li-6 at thermal energies among them) are NOT produced here. Above the
/// evaluation top the Geant4 `hadron_he` neutron rows take over.
pub fn neutron_light_ion_production(
    catalog: &crate::endf_catalog::EndfCatalog,
    he: Option<&crate::hadron_he::HadronHe>,
    material_id: u16,
    fractions: &[&ElementFraction],
    gs_n: &GroupStructure,
    gs_h: &GroupStructure,
    species: Helium,
) -> anyhow::Result<PnProduction> {
    nucleon_light_ion_production(
        catalog,
        he,
        material_id,
        fractions,
        gs_n,
        gs_h,
        species,
        Nucleon::Neutron,
    )
}

/// `gs_in` is the projectile's mesh; `gs_h` the proton mesh the ion blocks
/// are read from.
#[allow(clippy::too_many_arguments)]
fn nucleon_light_ion_production(
    catalog: &crate::endf_catalog::EndfCatalog,
    he: Option<&crate::hadron_he::HadronHe>,
    material_id: u16,
    fractions: &[&ElementFraction],
    gs_in: &GroupStructure,
    gs_h: &GroupStructure,
    species: Helium,
    projectile: Nucleon,
) -> anyhow::Result<PnProduction> {
    use crate::endf6::read_dat_from_zip;
    use crate::endf_mf6::{parse_mf6_spectra, parse_mf6_yields, IncidentSpectrum};
    let gs_out = helium_mesh(gs_h, species);
    let n_in = gs_in.n_groups();
    let n_out = gs_out.n_groups();
    let zap = species.zap();
    // Per-reaction weighting; see `mixing::NonelasticShares`.
    let rates = crate::multigroup::mixing::NonelasticShares::build(
        catalog,
        fractions,
        gs_in,
        projectile.folder(),
    )?;
    let top_ev = crate::hadron_he::EVALUATED_TOP_MEV * 1.0e6;
    let mut yield_by_group = vec![0.0; n_in];
    let mut emis = vec![vec![0.0; n_out]; n_in];
    let mut mu_num = vec![vec![0.0; n_out]; n_in];
    let mut mu_den = vec![vec![0.0; n_out]; n_in];
    // Per emitted group, the evaluation's top-row cosine (atom-fraction
    // weighted over nuclides) for the region above it.
    let mut mu_top_num = vec![0.0; n_out];
    let mut mu_top_den = vec![0.0; n_out];
    let bin_of = |e_ev: f64| -> Option<usize> {
        match gs_out.group_index(e_ev) {
            Some(g) => Some(g),
            None if e_ev >= gs_out.bounds_ev[0] => Some(0),
            None => None,
        }
    };
    // Emission row on the block (unnormalised), the spectrum's full area, and
    // per emitted group Σ m0·μ, Σ m0 of one incident spectrum.
    type Row = (Vec<f64>, f64, Vec<(f64, f64)>);
    let row_of = |inc: &IncidentSpectrum| -> Row {
        let mut row = vec![0.0; n_out];
        let mut total = 0.0;
        for seg in inc.secondary.windows(2) {
            let ((e0, d0), (e1, d1)) = (seg[0], seg[1]);
            let area = 0.5 * (d0 + d1) * (e1 - e0);
            if area > 0.0 {
                total += area;
                if let Some(g) = bin_of(0.5 * (e0 + e1)) {
                    row[g] += area;
                }
            }
        }
        let mut mu = vec![(0.0, 0.0); n_out];
        for (e_out, m) in &inc.secondary_moments {
            if m.len() >= 2 && m[0] > 0.0 {
                if let Some(g) = bin_of(*e_out) {
                    mu[g].0 += m[0] * (m[1] / m[0]).clamp(-1.0, 1.0);
                    mu[g].1 += m[0];
                }
            }
        }
        (row, total, mu)
    };

    for element in fractions {
        if element.atom_fraction <= 0.0 {
            continue;
        }
        let Ok(shares) = catalog.resolve_element(projectile.folder(), element.z) else {
            continue;
        };
        for share in shares {
            let f = element.atom_fraction * share.atom_share;
            let text = read_dat_from_zip(&share.path)?;
            let yields = parse_mf6_yields(&text, 5);
            let Some(py) = yields.iter().find(|p| p.zap == zap) else {
                continue;
            };
            let spectra = parse_mf6_spectra(&text, 5, &[zap]);
            let Some(ps) = spectra.iter().find(|p| p.zap == zap) else {
                continue;
            };
            let e_cap = ps
                .incident
                .last()
                .map(|i| i.incident_ev)
                .unwrap_or(top_ev)
                .min(top_ev);
            if let Some(top_inc) = ps.incident.last() {
                let (_, _, mu) = row_of(top_inc);
                for g in 0..n_out {
                    if mu[g].1 > 0.0 {
                        mu_top_num[g] += f * mu[g].0 / mu[g].1;
                        mu_top_den[g] += f;
                    }
                }
            }
            // The products are tabulated from the channel's first incident
            // energy; a neutron's MT5 starts at 20 MeV, and nothing is made
            // below it.
            let e_first = ps.incident.first().map(|i| i.incident_ev).unwrap_or(0.0);
            for gp in 0..n_in {
                let e_p = gs_in.midpoint_energy(gp);
                if he.is_some() && e_p > top_ev {
                    continue; // the Geant4 region, below
                }
                if projectile == Nucleon::Neutron && e_p < e_first {
                    continue;
                }
                let y = py.yield_at(e_p.min(e_cap));
                if y <= 0.0 {
                    continue;
                }
                let target = e_p.min(e_cap);
                let Some(inc) = ps.incident.iter().min_by(|a, b| {
                    (a.incident_ev - target)
                        .abs()
                        .total_cmp(&(b.incident_ev - target).abs())
                }) else {
                    continue;
                };
                let (row, total, mu) = row_of(inc);
                let kept: f64 = row.iter().sum();
                if total <= 0.0 || kept <= 0.0 {
                    continue;
                }
                let w = rates.share(element.z, share.a, gp) * y * kept / total;
                yield_by_group[gp] += w;
                for g in 0..n_out {
                    let dep = w * row[g] / kept;
                    emis[gp][g] += dep;
                    if mu[g].1 > 0.0 && dep > 0.0 {
                        mu_num[gp][g] += dep * mu[g].0 / mu[g].1;
                        mu_den[gp][g] += dep;
                    }
                }
            }
        }
    }

    // Above the evaluation: the Geant4 tables.
    if let Some(he) = he {
        let rows = he.material_rows(projectile.name(), material_id, "mg", fractions);
        let tag = species.tag();
        let mut ys: Vec<(f64, f64)> = rows
            .yields
            .iter()
            .filter(|y| y.product == tag)
            .map(|y| (y.energy_mev, y.value))
            .collect();
        ys.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut spectra: Vec<(f64, Vec<(f64, f64)>)> = Vec::new();
        for s in rows.spectra.iter().filter(|s| s.product == tag) {
            match spectra
                .iter_mut()
                .find(|(e, _)| (*e / s.incident_mev - 1.0).abs() < 1e-9)
            {
                Some((_, v)) => v.push((s.secondary_mev, s.density)),
                None => spectra.push((s.incident_mev, vec![(s.secondary_mev, s.density)])),
            }
        }
        // 10 bins per decade from 0.1 MeV: bin b spans 0.1·10^(b/10) ×
        // [1, 10^0.1]; a row's `secondary_mev` is that bin's geometric midpoint
        // (clamped to E for the bin containing E), so recover the bin from it.
        let edge = |b: i32| 0.1 * 10f64.powf(b as f64 / 10.0);
        for gp in 0..n_in {
            let e_p_ev = gs_in.midpoint_energy(gp);
            if e_p_ev <= top_ev || ys.is_empty() || spectra.is_empty() {
                continue;
            }
            let e_p = e_p_ev / 1.0e6;
            let y = interp_int3(&ys, e_p);
            if y <= 0.0 {
                continue;
            }
            let (_, bins) = spectra
                .iter()
                .min_by(|a, b| (a.0 / e_p).ln().abs().total_cmp(&(b.0 / e_p).ln().abs()))
                .expect("non-empty");
            let mut row = vec![0.0; n_out];
            let mut total = 0.0;
            for &(mid, dens) in bins {
                if dens <= 0.0 || mid <= 0.0 {
                    continue;
                }
                let b = (10.0 * (mid / 0.1).log10()).floor() as i32;
                let (lo_mev, hi_mev) = (edge(b), edge(b + 1));
                // Energy conservation: nothing above the incident proton.
                let hi_mev = hi_mev.min(e_p).max(lo_mev);
                let p = dens * (edge(b + 1) - lo_mev);
                total += p;
                let (lo, hi) = (lo_mev * 1.0e6, hi_mev * 1.0e6);
                if hi <= lo {
                    if let Some(g) = bin_of(lo) {
                        row[g] += p;
                    }
                    continue;
                }
                for (g, slot) in row.iter_mut().enumerate() {
                    let (glo, ghi) = gs_out.group_bounds(g);
                    let ov = hi.min(ghi) - lo.max(glo);
                    if ov > 0.0 {
                        *slot += p * ov / (hi - lo);
                    }
                }
            }
            let kept: f64 = row.iter().sum();
            if total <= 0.0 || kept <= 0.0 {
                continue;
            }
            yield_by_group[gp] = y * kept / total;
            for g in 0..n_out {
                emis[gp][g] = yield_by_group[gp] * row[g] / kept;
                if mu_top_den[g] > 0.0 && emis[gp][g] > 0.0 {
                    mu_num[gp][g] = emis[gp][g] * mu_top_num[g] / mu_top_den[g];
                    mu_den[gp][g] = emis[gp][g];
                }
            }
        }
    }

    let mut out = PnProduction {
        yield_by_group: yield_by_group.clone(),
        emission: vec![vec![0.0; n_out]; n_in],
        mu_bar: vec![vec![0.0; n_out]; n_in],
    };
    for gp in 0..n_in {
        if yield_by_group[gp] > 0.0 {
            for g in 0..n_out {
                out.emission[gp][g] = emis[gp][g] / yield_by_group[gp];
                if mu_den[gp][g] > 0.0 {
                    out.mu_bar[gp][g] = (mu_num[gp][g] / mu_den[gp][g]).clamp(-1.0, 1.0);
                }
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn repo() -> std::path::PathBuf {
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("..")
    }

    fn al() -> ElementFraction {
        ElementFraction {
            material_id: 182,
            element: "Al".into(),
            z: 13,
            weight_fraction: 1.0,
            atom_fraction: 1.0,
            atom_density_atoms_b_cm: 0.06,
        }
    }

    #[test]
    fn helium_mesh_is_the_proton_mesh_per_nucleon() {
        let gs_h = GroupStructure::make_log_structure(1.0e3, 2.0e9, 100);
        let a = helium_mesh(&gs_h, Helium::Alpha);
        let h = helium_mesh(&gs_h, Helium::He3);
        for g in 0..=100 {
            assert!((a.bounds_ev[g] / gs_h.bounds_ev[g] - 4.0).abs() < 1e-12);
            assert!((h.bounds_ev[g] / gs_h.bounds_ev[g] - 3.0).abs() < 1e-12);
        }
    }

    #[test]
    fn he3_stopping_is_the_alpha_curve_at_equal_velocity() {
        let pts = vec![(1.0, 100.0), (10.0, 50.0)];
        let h = helium_stopping_points(&pts, Helium::He3);
        assert!((h[0].0 - HELION_MASS_MEV / ALPHA_MASS_MEV).abs() < 1e-12);
        assert_eq!(h[0].1, 100.0);
        assert_eq!(helium_stopping_points(&pts, Helium::Alpha), pts);
    }

    /// Alpha on aluminium from the real tables: σ_inel ≈ 1 b (~0.02 cm²/g)
    /// above 100 MeV/n; every reaction removes the alpha and makes neutrons,
    /// protons and photons; the emitted alpha keeps x ≤ ~1 (it cannot come
    /// out of the block above the incident group by much).
    #[test]
    fn alpha_on_aluminium_block_is_physical() {
        let Ok(db) = IonFrag::load(&repo()) else {
            return;
        };
        let a = al();
        let gs_h = GroupStructure::make_log_structure(1.0e3, 2.0e9, 100);
        let gs_g = GroupStructure::make_log_structure(1.0e3, 1.0e8, 200);
        let alpha_pts = vec![(0.004, 300.0), (10.0, 300.0), (1000.0, 10.0), (8.0e3, 6.0)];
        let b = ion_block_data(
            &db,
            Helium::Alpha,
            182,
            &[&a],
            &gs_h,
            &gs_h,
            &gs_g,
            &alpha_pts,
            &[],
        );
        // Group at ~400 MeV/n: σ ≈ 0.9-1.3 b on Al → 0.02-0.03 cm²/g.
        let g = b.gs.group_index(1.6e9).unwrap();
        let s = b.xs.inelastic[g];
        eprintln!(
            "alpha+Al @{:.0} MeV: σ {s:.4} cm²/g, yields n {:.2} p {:.2} α {:.2} ³He {:.2} γ {:.2}",
            b.gs.midpoint_energy(g) / 1e6,
            b.to_neutron.yield_by_group[g],
            b.to_proton.yield_by_group[g],
            b.to_alpha.yield_by_group[g],
            b.to_he3.yield_by_group[g],
            b.to_photon.yield_by_group[g]
        );
        assert!((0.015..0.035).contains(&s), "σ_inel {s} cm²/g");
        assert!(b.to_neutron.yield_by_group[g] > 0.5, "n yield");
        assert!(b.to_proton.yield_by_group[g] > 0.3, "p yield");
        assert!(b.to_photon.yield_by_group[g] > 0.0, "γ yield");
        let ya = b.to_alpha.yield_by_group[g];
        assert!((0.0..1.5).contains(&ya), "α yield {ya}");
        for row in [&b.to_alpha.emission[g], &b.to_neutron.emission[g]] {
            let s: f64 = row.iter().sum();
            assert!((s - 1.0).abs() < 1e-9 || s == 0.0, "emission norm {s}");
        }
        // The re-emitted alpha's mean energy is below the incident one.
        let mean_e: f64 = (0..100)
            .map(|go| b.to_alpha.emission[g][go] * b.gs.midpoint_energy(go))
            .sum();
        assert!(mean_e < 1.05 * b.gs.midpoint_energy(g), "α out {mean_e:e}");
        // CSDA element positive everywhere stopping is.
        assert!(b.xs.csda.iter().all(|&c| c > 0.0));
        // No reaction below the tables' first point (10 MeV/n = 40 MeV α):
        // every group wholly under it has σ = 0; just above, σ > 0.
        for gl in 0..b.gs.n_groups() {
            let (_, hi) = b.gs.group_bounds(gl);
            if hi <= 40.0e6 {
                assert_eq!(b.xs.inelastic[gl], 0.0, "σ below 10 MeV/n, group {gl}");
            }
        }
        assert!(b.xs.inelastic[b.gs.group_index(60.0e6).unwrap()] > 0.0);
        // d / t products now have blocks; the slow-remnant energy is recorded.
        assert!(b.to_deuteron.yield_by_group[g] > 0.2, "d yield");
        assert!(b.to_triton.yield_by_group[g] > 0.01, "t yield");
        let loc = b.local_mev[g];
        assert!((2.0..20.0).contains(&loc), "local deposit {loc} MeV");
    }

    /// Deuteron / triton stopping is the PROTON curve at equal E/A (z = 1).
    #[test]
    fn deuteron_triton_stopping_is_the_proton_curve_at_equal_energy_per_nucleon() {
        let alpha = vec![(1.0, 999.0)];
        let proton = vec![(1.0, 100.0), (10.0, 40.0)];
        let d = light_ion_stopping_points(&alpha, &proton, Helium::Deuteron);
        let t = light_ion_stopping_points(&alpha, &proton, Helium::Triton);
        assert_eq!(d, vec![(2.0, 100.0), (20.0, 40.0)]);
        assert_eq!(t, vec![(3.0, 100.0), (30.0, 40.0)]);
        assert_eq!(
            light_ion_stopping_points(&alpha, &proton, Helium::Alpha),
            alpha
        );
    }

    /// Deuteron on aluminium: σ_inel and products from the ion tables; the
    /// deuteron block's mesh is 2× the proton mesh.
    #[test]
    fn deuteron_on_aluminium_block_is_physical() {
        let Ok(db) = IonFrag::load(&repo()) else {
            return;
        };
        let a = al();
        let gs_h = GroupStructure::make_log_structure(1.0e3, 2.0e9, 100);
        let gs_g = GroupStructure::make_log_structure(1.0e3, 1.0e8, 200);
        let p_pts = vec![(0.001, 200.0), (1.0, 170.0), (100.0, 5.7), (2000.0, 1.7)];
        let b = ion_block_data(
            &db,
            Helium::Deuteron,
            182,
            &[&a],
            &gs_h,
            &gs_h,
            &gs_g,
            &[],
            &p_pts,
        );
        assert!((b.gs.bounds_ev[0] / gs_h.bounds_ev[0] - 2.0).abs() < 1e-12);
        let g = b.gs.group_index(400.0e6).unwrap();
        let s = b.xs.inelastic[g];
        // σ(d + Al) ≈ 0.8-1.0 b around 200 MeV/n → ~0.018-0.024 cm²/g.
        assert!((0.012..0.03).contains(&s), "σ_inel {s}");
        assert!(b.to_proton.yield_by_group[g] > 0.5);
        assert!(b.to_deuteron.yield_by_group[g] > 0.1);
        assert!(b.xs.csda.iter().all(|&c| c > 0.0));
    }

    /// Proton → alpha production from JENDL-5 Al-27 (MF6 MT5 ZAP 2004):
    /// ~0.2-0.45 α per non-elastic reaction from 10 to 200 MeV (the
    /// evaluation, see the module docs), Geant4 tables above.
    #[test]
    fn proton_to_alpha_on_aluminium_follows_the_evaluation() {
        let repo = repo();
        if !repo.join("data/reference/endf").is_dir() {
            return;
        }
        let catalog = crate::endf_catalog::EndfCatalog::from_repo(&repo);
        let he = crate::hadron_he::HadronHe::load(&repo).ok();
        let a = al();
        let gs_h = GroupStructure::make_log_structure(1.0e3, 2.0e9, 100);
        let Ok(pa) =
            proton_light_ion_production(&catalog, he.as_ref(), 182, &[&a], &gs_h, Helium::Alpha)
        else {
            return;
        };
        let at = |e_mev: f64| pa.yield_by_group[gs_h.group_index(e_mev * 1e6).unwrap()];
        eprintln!(
            "p+Al -> alpha yield @20 {:.3} @100 {:.3} @180 {:.3} @500 {:.3}",
            at(20.0),
            at(100.0),
            at(180.0),
            at(500.0)
        );
        if at(100.0) == 0.0 {
            return; // no proton sublibrary in this checkout
        }
        assert!((0.15..0.35).contains(&at(20.0)), "{}", at(20.0));
        assert!((0.3..0.55).contains(&at(100.0)), "{}", at(100.0));
        assert!(at(500.0) > 0.1, "Geant4 region {}", at(500.0));
        let g = gs_h.group_index(100.0e6).unwrap();
        let norm: f64 = pa.emission[g].iter().sum();
        assert!((norm - 1.0).abs() < 1e-9, "{norm}");
        // Emitted alphas stay below the incident energy (total kinetic).
        let gs_a = helium_mesh(&gs_h, Helium::Alpha);
        let mean: f64 = (0..100)
            .map(|go| pa.emission[g][go] * gs_a.midpoint_energy(go))
            .sum();
        assert!(mean < 100.0e6, "mean α energy {mean:e}");
    }
    /// Neutron → light ions on iron from JENDL-5 (MF6 MT5): nothing below the
    /// 20 MeV where the neutron MT5 starts, and at 96 MeV per-reaction yields
    /// of the measured size. With iron's ~0.9 b non-elastic there, 0.10–0.22
    /// α and d and 0.01–0.05 t per reaction are 90–200 mb and 10–45 mb; the
    /// library gives α 134, d 136, t 25, ³He 22 mb (2026-12-28).
    #[test]
    fn neutron_to_light_ions_on_iron_follows_the_evaluation() {
        let repo = repo();
        if !repo.join("data/reference/endf/jendl-5/n").is_dir() {
            return;
        }
        let catalog = crate::endf_catalog::EndfCatalog::from_repo(&repo);
        let he = crate::hadron_he::HadronHe::load(&repo).ok();
        let fe = ElementFraction {
            material_id: 271,
            element: "Fe".into(),
            z: 26,
            weight_fraction: 1.0,
            atom_fraction: 1.0,
            atom_density_atoms_b_cm: 0.085,
        };
        let gs_h = GroupStructure::make_log_structure(1.0e3, 2.0e9, 100);
        let gs_n = GroupStructure {
            bounds_ev: crate::multigroup::energy_spec::default_neutron_bounds_mev()
                .iter()
                .map(|e| e * 1.0e6)
                .collect(),
        };
        let table = |sp: Helium| {
            neutron_light_ion_production(&catalog, he.as_ref(), 271, &[&fe], &gs_n, &gs_h, sp)
                .expect("n → light-ion table")
        };
        let (alpha, d, t) = (
            table(Helium::Alpha),
            table(Helium::Deuteron),
            table(Helium::Triton),
        );
        let at =
            |p: &PnProduction, e_mev: f64| p.yield_by_group[gs_n.group_index(e_mev * 1e6).unwrap()];
        eprintln!(
            "n+Fe @96 MeV per reaction: α {:.3} d {:.3} t {:.3}; α @500 MeV {:.3}",
            at(&alpha, 96.0),
            at(&d, 96.0),
            at(&t, 96.0),
            at(&alpha, 500.0)
        );
        for p in [&alpha, &d, &t] {
            for e in [1.0e-8, 1.0e-3, 1.0, 14.0, 19.0] {
                assert_eq!(at(p, e), 0.0, "production at {e} MeV, below the MT5 range");
            }
        }
        assert!(
            (0.10..0.22).contains(&at(&alpha, 96.0)),
            "{}",
            at(&alpha, 96.0)
        );
        assert!((0.10..0.22).contains(&at(&d, 96.0)), "{}", at(&d, 96.0));
        assert!((0.01..0.05).contains(&at(&t, 96.0)), "{}", at(&t, 96.0));
        assert!(
            at(&alpha, 500.0) > 0.05,
            "Geant4 region {}",
            at(&alpha, 500.0)
        );
        // An emission row is a distribution, and stays below the neutron.
        let g = gs_n.group_index(96.0e6).unwrap();
        let norm: f64 = d.emission[g].iter().sum();
        assert!((norm - 1.0).abs() < 1e-9, "{norm}");
        let gs_d = helium_mesh(&gs_h, Helium::Deuteron);
        let mean: f64 = (0..gs_d.n_groups())
            .map(|go| d.emission[g][go] * gs_d.midpoint_energy(go))
            .sum();
        assert!(mean < 96.0e6, "mean d energy {mean:e}");
    }
}
