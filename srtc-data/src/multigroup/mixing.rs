//! Macroscopic mixing of ENDF per-element cross sections into group-collapsed
//! coupled-block inputs, reusing the same atom-/weight-fraction conventions as
//! `evaluated.rs`.
//!
//! All macroscopic cross sections mix by **weight fraction**: the mass form
//! `Sigma/rho = sum_i w_i sigma_i N_A / A_i` is what pairs with the per-nuclide
//! `N_A / A` inside `barn_to_cm2_g`. Only per-collision averages (`mu_bar`,
//! reaction yields) mix by atom fraction, since those weight by how often a
//! collision happens on each nuclide rather than by mass.
//!
//! The photon and hadron blocks previously mixed by atom fraction, which is
//! exact for a pure element (a = w = 1) and wrong for every compound —
//! water's photon cross section read 1.47x NIST. Pinned by
//! `tests/nist_photon_attenuation.rs`.
//!
//! Micro cross sections are converted barn -> cm^2/g with `barn_to_cm2_g` and
//! then flux-weighted (1/E) into the requested group structure.
//!
//! Above the top of the evaluations (200 MeV for JENDL-5) every production
//! table comes from the Geant4 tables in `data/reference/hadron_he`, the same
//! source the 1D library uses there (`crate::multigroup::g4_region`).

use anyhow::Result;

use crate::electron_endf::parse_electron_endf;
use crate::endf6::{
    barn_to_cm2_g, parse_mf23_photon_sections, parse_mf3_sections, read_dat_from_zip,
    PhotoSubshell, XsTable,
};
use crate::endf_catalog::{element_symbol, EndfCatalog};
use crate::endf_mf2::{augment_with_resonances, parse_mf2, ResonanceRange};
use crate::multigroup::groups::GroupStructure;
use crate::multigroup::matrices::{ElectronGroupXS, HadronGroupXS, PhotonGroupXS};
use crate::multigroup::stopping_lookup::{electron_slowdown_groups, ElectronStoppingLookup};
use crate::types::ElementFraction;

const GROUP_SUBNODES: usize = 32;

/// Interpolation marker reproducing the historical `interp_loglin`: y linear in
/// ln E over the whole range (ENDF INT=3). Used only where the file's real law
/// is not available to us.
const LIN_LOG: [(f64, u32); 1] = [(f64::INFINITY, 3)];

/// Nonelastic cross section, `total − elastic` (never below capture),
/// evaluated on the **union of the tables' own energy grids**.
///
/// No neutron evaluation in JENDL-5 carries MT3 (only MT1, MT2, MT4, MT102), so
/// nonelastic has to be derived. Doing it here rather than after the group
/// collapse matters twice over: ENDF only guarantees MT1 = MT2 + reactions at
/// the tabulated energies (and MT1/MT2 may declare different interpolation laws
/// over different regions), and a post-collapse subtraction puts the clamp at
/// group level, which is non-linear and breaks Bragg additivity for compounds.
///
/// The result is a plain lin-lin table on a grid dense enough to carry both
/// inputs' structure, so it mixes linearly like every other channel.
fn nonelastic_from(total: &XsTable, elastic: &XsTable, capture: &XsTable) -> XsTable {
    if total.is_empty() {
        return XsTable::default();
    }
    let mut grid: Vec<f64> = total.points.iter().map(|(e, _)| *e).collect();
    grid.extend(elastic.points.iter().map(|(e, _)| *e));
    grid.extend(capture.points.iter().map(|(e, _)| *e));
    grid.sort_by(f64::total_cmp);
    grid.dedup_by(|a, b| a == b);
    // Capture is part of nonelastic and has its own table, with its own
    // interpolation law. What is left over, total − elastic − capture, is
    // taken at the tabulated points and joined by straight lines; capture is
    // added back by its own law. Joining total − elastic itself by straight
    // lines drew chords across the 1/v capture curve wherever the total's
    // grid is sparse: hydrogen has no point between 0.0253 and 0.1 eV, and
    // its thermal group lost 9% more neutrons than it captured (#41).
    let capture_at = |e: f64| -> f64 {
        if capture.is_empty() {
            0.0
        } else {
            capture.at(e).max(0.0)
        }
    };
    let rest: Vec<(f64, f64)> = grid
        .iter()
        .map(|&e| (e, (total.at(e) - elastic.at(e) - capture_at(e)).max(0.0)))
        .collect();
    let mut points = Vec::with_capacity(rest.len());
    for (k, &(e, r)) in rest.iter().enumerate() {
        points.push((e, r + capture_at(e)));
        let Some(&(e1, r1)) = rest.get(k + 1) else {
            break;
        };
        if !(e > 0.0 && e1 > e) {
            continue;
        }
        // Where capture bends between two points, add points along its curve.
        let (c0, c1) = (capture_at(e), capture_at(e1));
        let mid = (e * e1).sqrt();
        let f = (mid - e) / (e1 - e);
        let chord = c0 + f * (c1 - c0);
        let curve = capture_at(mid);
        let scale = (r + f * (r1 - r) + curve).abs();
        if (chord - curve).abs() <= 1.0e-3 * scale {
            continue;
        }
        const EXTRA: usize = 15;
        for i in 1..=EXTRA {
            let x = e * (e1 / e).powf(i as f64 / (EXTRA + 1) as f64);
            let fx = (x - e) / (e1 - e);
            points.push((x, r + fx * (r1 - r) + capture_at(x)));
        }
    }
    XsTable::lin_lin(points)
}

/// Warn once per nuclide when a resolved-resonance range exists but its
/// formalism is not reconstructable (LRF=7 R-matrix limited, or an
/// energy-dependent scattering radius). Those nuclides keep the MF3 background
/// alone, which understates the cross section across their resonance region —
/// the pre-existing behaviour, now at least visible.
fn report_unreconstructed(z: u32, a: u32, ranges: &[ResonanceRange]) {
    use std::collections::HashSet;
    use std::sync::Mutex;
    static SEEN: Mutex<Option<HashSet<(u32, u32)>>> = Mutex::new(None);
    let mut guard = SEEN.lock().unwrap_or_else(|e| e.into_inner());
    let seen = guard.get_or_insert_with(HashSet::new);
    if !seen.insert((z, a)) {
        return;
    }
    let formalisms: Vec<String> = ranges
        .iter()
        .filter(|r| r.lru == 1 && !r.is_supported())
        .map(|r| format!("LRF={} ({:.3e}-{:.3e} eV)", r.lrf, r.el, r.eh))
        .collect();
    eprintln!(
        "srtc-data: {}-{a} has a resolved-resonance range we cannot reconstruct [{}]; \
         its cross section there falls back to the MF3 background and will be understated",
        element_symbol(z),
        formalisms.join(", ")
    );
}

/// Group-collapsed photon cross sections for a material.
pub fn photon_group_xs(
    catalog: &EndfCatalog,
    fractions: &[&ElementFraction],
    gs: &GroupStructure,
) -> Result<PhotonGroupXS> {
    let mut compton_tab: Vec<XsTable> = Vec::new();
    let mut pair_tab: Vec<XsTable> = Vec::new();
    let mut pe_tab: Vec<XsTable> = Vec::new();
    let mut shells: Vec<(PhotoSubshell, f64, f64)> = Vec::new();
    // The element of each entry of `shells`.
    let mut shell_z: Vec<u32> = Vec::new();
    let mut weight_fracs: Vec<f64> = Vec::new();
    let mut masses: Vec<f64> = Vec::new();

    for element in fractions {
        for share in catalog.resolve_element("photo", element.z)? {
            let text = read_dat_from_zip(&share.path)?;
            let sections = parse_mf23_photon_sections(&text);
            compton_tab.push(sections.compton_barn);
            pair_tab.push(sections.pair_barn);
            pe_tab.push(sections.photoelectric_barn);
            let weight = element.weight_fraction * share.weight_share;
            shells.extend(
                sections
                    .subshells
                    .into_iter()
                    .map(|s| (s, weight, share.mass)),
            );
            shell_z.resize(shells.len(), element.z);
            weight_fracs.push(weight);
            masses.push(share.mass);
        }
    }

    let mix = |tabs: &[XsTable]| -> Vec<f64> {
        collapse_macroscopic_weight(gs, tabs, &weight_fracs, &masses)
    };

    Ok(PhotonGroupXS {
        compton: mix(&compton_tab),
        pair: mix(&pair_tab),
        photoelectric: mix(&pe_tab),
        photoelectric_binding_ev: photoelectric_binding_groups(gs, &shells),
        photoelectrons: photoelectron_groups(gs, &shells),
        fluorescence: fluorescence_groups(gs, &shells, &shell_z),
    })
}

/// The photoelectrons each photon group frees, by atomic subshell: `(mean
/// electron energy [eV], share of the group's photoelectric absorptions)`.
///
/// `shells` are every element's subshells with that element's weight fraction
/// and atomic mass, so a share is the subshell's macroscopic cross section over
/// the sum of all of them, both group-averaged like the cross sections
/// themselves. The electron energy is the mean of `E − E_binding` over the
/// group weighted by that subshell's absorption, which stays right in the group
/// an edge falls inside (the subshell only absorbs above its edge there).
/// Subshells that do not absorb in a group are left out; a group no subshell
/// reaches (or an evaluation without subshell sections) gets an empty list.
fn photoelectron_groups(
    gs: &GroupStructure,
    shells: &[(PhotoSubshell, f64, f64)],
) -> Vec<Vec<(f64, f64)>> {
    (0..gs.n_groups())
        .map(|g| {
            let rates: Vec<(f64, f64)> = shells
                .iter()
                .filter_map(|(shell, weight, mass)| {
                    let sigma = |e_ev: f64| weight * barn_to_cm2_g(shell.at(e_ev), *mass);
                    let rate = gs.group_average(g, sigma, GROUP_SUBNODES);
                    if rate <= 0.0 {
                        return None;
                    }
                    let energy = gs.group_average(
                        g,
                        |e_ev| sigma(e_ev) * (e_ev - shell.binding_ev).max(0.0),
                        GROUP_SUBNODES,
                    ) / rate;
                    Some((energy, rate))
                })
                .collect();
            let total: f64 = rates.iter().map(|(_, rate)| rate).sum();
            rates
                .into_iter()
                .map(|(energy, rate)| (energy, rate / total))
                .collect()
        })
        .collect()
}

/// Fluorescence photons per photon group: `(outgoing photon group, production
/// [cm²/g])`, i.e. `Σ_shells Σ_i(g) · photons per vacancy`
/// ([`crate::multigroup::fluorescence`]). `shell_z` is each shell's element.
fn fluorescence_groups(
    gs: &GroupStructure,
    shells: &[(PhotoSubshell, f64, f64)],
    shell_z: &[u32],
) -> Vec<Vec<(usize, f64)>> {
    (0..gs.n_groups())
        .map(|g| {
            let mut out: std::collections::BTreeMap<usize, f64> = Default::default();
            for ((shell, weight, mass), &z) in shells.iter().zip(shell_z) {
                let lines = crate::multigroup::fluorescence::lines(z, shell.mt);
                if lines.is_empty() {
                    continue;
                }
                let rate = gs.group_average(
                    g,
                    |e_ev| weight * barn_to_cm2_g(shell.at(e_ev), *mass),
                    GROUP_SUBNODES,
                );
                if rate <= 0.0 {
                    continue;
                }
                for &(e_ev, photons) in lines {
                    // Never above the absorbing group (an edge inside it).
                    if let Some(to) = gs.group_index(e_ev).filter(|&to| to >= g) {
                        *out.entry(to).or_default() += rate * photons;
                    }
                }
            }
            out.into_iter().collect()
        })
        .collect()
}

/// The mean binding energy [eV] a photoelectric absorption leaves behind in
/// each photon group: `Σ_i σ_i E_i / Σ_i σ_i` over the subshells, with the same
/// group averages as [`photoelectron_groups`]. Zero where no subshell absorbs.
fn photoelectric_binding_groups(
    gs: &GroupStructure,
    shells: &[(PhotoSubshell, f64, f64)],
) -> Vec<f64> {
    (0..gs.n_groups())
        .map(|g| {
            let (mut rate, mut energy) = (0.0, 0.0);
            for (shell, weight, mass) in shells {
                let r = gs.group_average(
                    g,
                    |e_ev| weight * barn_to_cm2_g(shell.at(e_ev), *mass),
                    GROUP_SUBNODES,
                );
                rate += r;
                energy += r * shell.binding_ev;
            }
            if rate > 0.0 {
                energy / rate
            } else {
                0.0
            }
        })
        .collect()
}

/// Group-collapsed electron cross sections for a material.
///
/// Elastic + bremsstrahlung mix by weight fraction (transport convention from
/// `evaluated.rs`); `mu_bar` mixes by atom fraction. Continuous slowing-down
/// downscatter uses **total** (collision + radiative) electron stopping from
/// the stopping database (`crate::stopping_db`: Geant4's ESTAR implementation,
/// passed in as `stopping`; checked against ESTAR in `stopping_db`'s tests),
/// collapsed onto the electron group mesh with 1/E weighting like the
/// integral cross sections. Total is intentional: the brems block below is
/// production-only, so radiative loss must ride the CSD channel.
///
/// `k_min_ev` is the lowest photon energy the coupled mesh carries. The MT527
/// bremsstrahlung cross section counts EVERY photon the evaluation emits, and
/// its MF26 spectra run down to ~0.1 eV: in aluminium only 20–46 % of those
/// photons are above 1 keV (they carry >91 % of the energy). The production
/// block spreads its σ over `[k_min, E]`, so σ must be the cross section for
/// `k > k_min` — the full MT527 scaled by the spectrum's number fraction above
/// `k_min` ([`brems_number_fraction_above`]). Depositing the full σ there
/// instead made the matrix radiate 2.4–4.6× the ESTAR radiative stopping power
/// (docs/ELECTRON_ADJOINT_CHMS_LOG.md, M7–M8). Sub-`k_min` photons stay in the
/// continuous (total-stopping) channel, as before.
pub fn electron_group_xs(
    catalog: &EndfCatalog,
    fractions: &[&ElementFraction],
    gs: &GroupStructure,
    material_id: u16,
    stopping: &ElectronStoppingLookup,
    k_min_ev: f64,
) -> Result<ElectronGroupXS> {
    let mut elastic_tab: Vec<XsTable> = Vec::new();
    let mut brems_tab: Vec<XsTable> = Vec::new();
    let mut spectra_tab: Vec<Vec<(f64, Vec<(f64, f64)>)>> = Vec::new();
    let mut mubar_tab: Vec<XsTable> = Vec::new();
    let mut weight_fracs: Vec<f64> = Vec::new();
    let mut atom_fracs: Vec<f64> = Vec::new();
    let mut masses: Vec<f64> = Vec::new();

    for element in fractions {
        for share in catalog.resolve_element("e", element.z)? {
            let text = read_dat_from_zip(&share.path)?;
            let parsed = parse_electron_endf(&text);
            // `electron_endf` does not extract the TAB1 interpolation law, so
            // these tables carry an explicit lin-log marker that reproduces the
            // historical `interp_loglin` behaviour exactly. Changing them to
            // lin-lin here would silently move the electron block, which the
            // Fe/W control arm depends on. Reading the real law out of the
            // electron sublibrary is the remaining piece.
            elastic_tab.push(XsTable::new(parsed.elastic_barn, LIN_LOG.to_vec()));
            let brems_above: Vec<(f64, f64)> = parsed
                .bremsstrahlung_barn
                .iter()
                .map(|&(e, barn)| {
                    (
                        e,
                        barn * brems_number_fraction_above(&parsed.brems_spectra, e, k_min_ev),
                    )
                })
                .collect();
            brems_tab.push(XsTable::new(brems_above, LIN_LOG.to_vec()));
            spectra_tab.push(parsed.brems_spectra.clone());
            mubar_tab.push(XsTable::new(parsed.mu_bar, LIN_LOG.to_vec()));
            weight_fracs.push(element.weight_fraction * share.weight_share);
            atom_fracs.push(element.atom_fraction * share.atom_share);
            masses.push(share.mass);
        }
    }

    let elastic = collapse_macroscopic_weight(gs, &elastic_tab, &weight_fracs, &masses);
    let bremsstrahlung = collapse_macroscopic_weight(gs, &brems_tab, &weight_fracs, &masses);
    let mu_bar = collapse_mu_bar(gs, &mubar_tab, &elastic_tab, &atom_fracs);

    let stopping_points = stopping.material_points(material_id).unwrap_or(&[]);
    let slowdown = electron_slowdown_groups(gs, stopping_points);

    let brems_spectra_y = mix_brems_spectra_y(&spectra_tab, &brems_tab, &weight_fracs, &masses);

    Ok(ElectronGroupXS {
        elastic,
        mu_bar,
        bremsstrahlung,
        slowdown,
        brems_spectra_y,
    })
}

/// Fraction of the bremsstrahlung photons emitted by an electron of energy
/// `e_ev` that have `k > k_min_ev`, from the evaluation's MF26 MT527 spectra
/// `rows = [(E_inc, [(k, p(k))])]` (lin-lin in k, any normalization).
///
/// The file tabulates only a handful of incident energies, so the fraction is
/// evaluated at the SAME reduced energy `y = k_min/E` on the two bracketing rows
/// and interpolated in ln E (unit-base), not at the same absolute k. Returns 1
/// when no spectra are tabulated (the analytic-kernel fallback keeps the full
/// σ, as it always has) and 0 when the electron cannot emit above `k_min`.
pub fn brems_number_fraction_above(
    rows: &[(f64, Vec<(f64, f64)>)],
    e_ev: f64,
    k_min_ev: f64,
) -> f64 {
    if rows.is_empty() {
        return 1.0;
    }
    if e_ev <= k_min_ev {
        return 0.0;
    }
    let y = k_min_ev / e_ev;
    // Number fraction of one row above reduced energy y.
    let row_frac = |row: &(f64, Vec<(f64, f64)>)| -> f64 {
        let (e_r, pairs) = row;
        let k_cut = y * e_r;
        let (mut total, mut above) = (0.0f64, 0.0f64);
        for w in pairs.windows(2) {
            let ((k0, p0), (k1, p1)) = (w[0], w[1]);
            if k1 <= k0 {
                continue;
            }
            total += 0.5 * (p0 + p1) * (k1 - k0);
            if k1 > k_cut {
                let ka = k0.max(k_cut);
                let pa = p0 + (p1 - p0) * (ka - k0) / (k1 - k0);
                above += 0.5 * (pa + p1) * (k1 - ka);
            }
        }
        if total > 0.0 {
            (above / total).clamp(0.0, 1.0)
        } else {
            1.0
        }
    };
    let i = rows.partition_point(|(er, _)| *er < e_ev);
    if i == 0 {
        return row_frac(&rows[0]);
    }
    if i >= rows.len() {
        return row_frac(&rows[rows.len() - 1]);
    }
    let (e0, e1) = (rows[i - 1].0, rows[i].0);
    let t = ((e_ev / e0).ln() / (e1 / e0).ln()).clamp(0.0, 1.0);
    (1.0 - t) * row_frac(&rows[i - 1]) + t * row_frac(&rows[i])
}

/// Mix per-element brems photon spectra in reduced-energy space `y = E_γ/E`.
///
/// Element grids differ (e.g. W), so each element's rows are first converted to
/// y-densities `q_r(y) = p_r(y·E_r)·E_r`, resampled onto a fixed log-y grid,
/// interpolated in ln E onto a common incident grid (union of element grids),
/// then combined with weights ∝ (weight_fraction/mass)·σ_brems,i(E) — the
/// element's share of the macroscopic brems production at that energy.
fn mix_brems_spectra_y(
    spectra_tab: &[Vec<(f64, Vec<(f64, f64)>)>],
    brems_tab: &[XsTable],
    weight_fracs: &[f64],
    masses: &[f64],
) -> Vec<(f64, Vec<(f64, f64)>)> {
    const NY: usize = 48;
    let y_grid: Vec<f64> = (0..NY)
        .map(|i| 10f64.powf(-5.0 + 5.0 * (i as f64 + 0.5) / NY as f64))
        .collect();

    // Common incident grid: union of all element grids (deduped, sorted).
    let mut e_grid: Vec<f64> = spectra_tab
        .iter()
        .flat_map(|rows| rows.iter().map(|(e, _)| *e))
        .collect();
    e_grid.sort_by(f64::total_cmp);
    e_grid.dedup_by(|a, b| (*a / *b - 1.0).abs() < 1e-6);
    if e_grid.is_empty() {
        return Vec::new();
    }

    // Element row → q(y) on the fixed y grid (linear interp in y of p(E_γ)·E).
    let row_q = |row: &(f64, Vec<(f64, f64)>)| -> Vec<f64> {
        let (e_r, pairs) = row;
        y_grid
            .iter()
            .map(|&y| {
                let eg = y * e_r;
                // linear interp of p at eg (pairs sorted in E_γ)
                match pairs.binary_search_by(|(x, _)| x.total_cmp(&eg)) {
                    Ok(i) => pairs[i].1 * e_r,
                    Err(0) => 0.0,
                    Err(i) if i >= pairs.len() => 0.0,
                    Err(i) => {
                        let (x0, p0) = pairs[i - 1];
                        let (x1, p1) = pairs[i];
                        let t = (eg - x0) / (x1 - x0).max(1e-300);
                        (p0 + t * (p1 - p0)) * e_r
                    }
                }
            })
            .collect()
    };
    // Element q(y|E): ln-E interpolation between bracketing rows.
    let elem_q = |rows: &Vec<(f64, Vec<(f64, f64)>)>, e: f64| -> Option<Vec<f64>> {
        if rows.is_empty() {
            return None;
        }
        let i = rows.partition_point(|(er, _)| *er < e);
        if i == 0 {
            return Some(row_q(&rows[0]));
        }
        if i >= rows.len() {
            return Some(row_q(&rows[rows.len() - 1]));
        }
        let (e0, _) = rows[i - 1];
        let (e1, _) = rows[i];
        let t = ((e / e0).ln() / (e1 / e0).ln()).clamp(0.0, 1.0);
        let q0 = row_q(&rows[i - 1]);
        let q1 = row_q(&rows[i]);
        Some(
            q0.iter()
                .zip(q1.iter())
                .map(|(a, b)| a + t * (b - a))
                .collect(),
        )
    };
    // σ(E) per element, **linearly** interpolated.
    //
    // Deliberately not `tab.at(e)`. These σ values are only relative weights
    // for blending per-element brems spectra, and the electron sublibrary's
    // true interpolation law is not extracted (see `LIN_LOG`). Switching this
    // to the lin-log marker moved the tungsten electron arm of
    // `reference_fe_w_dose_depth` from 0.074 to 0.048 — a real change to a
    // validated result, driven by a guess about the law rather than by
    // knowledge of it. Keep the historical lin-lin blend until the electron
    // parser reads the law.
    let sigma_at = |tab: &XsTable, e: f64| -> f64 {
        let pts = &tab.points;
        if pts.is_empty() {
            return 0.0;
        }
        let i = pts.partition_point(|(x, _)| *x < e);
        if i == 0 {
            return pts[0].1;
        }
        if i >= pts.len() {
            return pts[pts.len() - 1].1;
        }
        let (x0, s0) = pts[i - 1];
        let (x1, s1) = pts[i];
        s0 + (e - x0) / (x1 - x0).max(1e-300) * (s1 - s0)
    };

    let mut out = Vec::with_capacity(e_grid.len());
    for &e in &e_grid {
        let mut q_mix = vec![0.0f64; NY];
        let mut w_sum = 0.0;
        for (((rows, tab), &wf), &m) in spectra_tab
            .iter()
            .zip(brems_tab.iter())
            .zip(weight_fracs.iter())
            .zip(masses.iter())
        {
            let Some(q) = elem_q(rows, e) else { continue };
            let w = (wf / m.max(1e-300)) * sigma_at(tab, e).max(0.0);
            if w <= 0.0 {
                continue;
            }
            for (acc, qi) in q_mix.iter_mut().zip(q.iter()) {
                *acc += w * qi;
            }
            w_sum += w;
        }
        if w_sum > 0.0 {
            let pairs: Vec<(f64, f64)> = y_grid
                .iter()
                .zip(q_mix.iter())
                .map(|(&y, &q)| (y, q / w_sum))
                .collect();
            out.push((e, pairs));
        }
    }
    out
}

/// Group-collapsed neutron cross sections on an arbitrary log-spaced hadron mesh.
pub fn neutron_group_xs(
    catalog: &EndfCatalog,
    fractions: &[&ElementFraction],
    gs: &GroupStructure,
) -> Result<HadronGroupXS> {
    hadron_group_xs_inner(catalog, fractions, gs, "n", None)
}

/// [`neutron_group_xs`] self-shielded by ANOTHER mixture's total cross section:
/// the group weight is `1/(E·Σ_t)` of `shield_by` instead of `fractions`.
/// Collapsing every part of a compound with the compound's own weight makes
/// the parts add up to the compound exactly (weight fractions), which is how
/// `tests/hadron_mixing_additivity.rs` pins the mixing convention now that
/// each material is shielded by itself.
pub fn neutron_group_xs_shielded_by(
    catalog: &EndfCatalog,
    fractions: &[&ElementFraction],
    shield_by: &[&ElementFraction],
    gs: &GroupStructure,
) -> Result<HadronGroupXS> {
    hadron_group_xs_inner(catalog, fractions, gs, "n", Some(shield_by))
}

/// Group-collapsed proton cross sections on an arbitrary group mesh.
pub fn proton_group_xs(
    catalog: &EndfCatalog,
    fractions: &[&ElementFraction],
    gs: &GroupStructure,
) -> Result<HadronGroupXS> {
    charged_hadron_group_xs(catalog, fractions, gs, "p")
}

/// Proton→neutron multigroup production: per proton group, the (p,xn) neutron
/// multiplicity `y_n(E_p)` and the normalized emission distribution over neutron
/// groups (both meshes are the shared hadron mesh). Feeds the cross-block p→n
/// source in [`crate::multigroup::matrices::build_coupled`].
#[derive(Debug, Clone)]
pub struct PnProduction {
    /// Multiplicity per non-elastic reaction of the mixture, per proton group
    /// (each nuclide weighted by its share of the reaction rate,
    /// [`NonelasticShares`]; was per atom until 2026-12).
    pub yield_by_group: Vec<f64>,
    /// `emission[g_p][g_n]`, normalized so Σ_gn == 1 per proton group with yield.
    pub emission: Vec<Vec<f64>>,
    /// `mu_bar[g_p][g_n]` — the lab-frame mean emission cosine for that
    /// (incident, emitted) pair, from the MF6 LAW=7 cosine grid.
    ///
    /// This is the double-differential content. Without it every secondary was
    /// deposited isotropically, and measured against PHITS for 1 GeV protons on
    /// lead that put as many >100 MeV cascade neutrons at 135° as at 0°, where
    /// PHITS has none past 60°. JENDL-5 Al-27 gives ⟨μ⟩ = 0.84 for a 184 MeV
    /// neutron off a 190 MeV proton, falling to 0.12 for the soft evaporation
    /// tail — exactly the forward-cascade / isotropic-evaporation split.
    pub mu_bar: Vec<Vec<f64>>,
}

/// Build the proton→neutron production tables from the proton MF6 MT5 evaluation
/// (neutron yield `y(E)` + LAW=7 emission spectra) collapsed onto `gs`.
pub fn proton_neutron_production(
    catalog: &EndfCatalog,
    fractions: &[&ElementFraction],
    gs: &GroupStructure,
    gs_n: &GroupStructure,
    g4: Option<&crate::hadron_he::MaterialRows>,
) -> Result<PnProduction> {
    proton_secondary_production(catalog, fractions, gs, gs_n, 1, g4)
}

/// Proton→proton (p,xp) secondary production, the same way: MF6 MT5 ZAP=1001
/// yield and LAW=7 spectra, extended above the evaluation cap like (p,xn).
///
/// This is what a proton non-elastic reaction actually leaves behind. The
/// hadron block used to model the reaction as the incident proton SURVIVING,
/// downscattered by one group (~28% energy loss): nuclear attenuation of the
/// primaries effectively vanished, and the 3D adjoint over-read AP9 dose behind
/// thick aluminium by 1.1x at 27 g/cm², 1.7x at 54 and 2.5-4x at 81 against
/// Geant4. Now the reaction removes the primary and emits these.
///
pub fn proton_proton_production(
    catalog: &EndfCatalog,
    fractions: &[&ElementFraction],
    gs: &GroupStructure,
    g4: Option<&crate::hadron_he::MaterialRows>,
) -> Result<PnProduction> {
    proton_secondary_production(catalog, fractions, gs, gs, 1001, g4)
}

/// Shared builder: secondary `zap` (1 = neutron, 1001 = proton) from the proton
/// MF6 MT5 evaluation up to the evaluated top, and from the Geant4 tables
/// (`g4_region`) above it.
///
/// Until 2026-12 the (p,xn) spectrum was blended 40% toward a 2 MeV
/// Maxwellian (calibrated against PHITS), and above the evaluation cap the
/// yield grew linearly with energy to A/4 with 15% of the extra neutrons
/// spread log-uniformly as a hard cascade: models standing in for data the
/// Geant4 tables carry.
/// Add one linear segment of an emission density, `(e0, d0)`–`(e1, d1)` [eV,
/// per eV], to `base` (one slot per group of `gs`), integrated EXACTLY over
/// each group it overlaps. Mass above the mesh goes to the top group; mass
/// below it to the bottom group when `keep_below`, else it is dropped.
///
/// Until 2026-12 every segment's whole area went to the group holding its
/// midpoint. JENDL-5's high-energy MF6 spectra have widely spaced points (a
/// 100 MeV proton's (p,xn) spectrum has segments tens of MeV wide), so the
/// emitted neutrons piled into whichever groups the midpoints hit — on the
/// proton mesh 1.23× PHITS at 10–30 MeV behind 1 cm of Al, on the neutron
/// mesh 0.70 at 30–60 MeV.
fn add_segment_exact(
    base: &mut [f64],
    gs: &GroupStructure,
    (e0, d0): (f64, f64),
    (e1, d1): (f64, f64),
    keep_below: bool,
) {
    if e1 <= e0 || base.is_empty() {
        return;
    }
    let n = gs.n_groups();
    let slope = (d1 - d0) / (e1 - e0);
    let dens = |e: f64| d0 + slope * (e - e0);
    let area = |a: f64, b: f64| {
        if b > a {
            0.5 * (b - a) * (dens(a) + dens(b))
        } else {
            0.0
        }
    };
    let top = gs.bounds_ev[0];
    let bottom = gs.bounds_ev[n];
    if e1 > top {
        base[0] += area(e0.max(top), e1).max(0.0);
    }
    if e0 < bottom && keep_below {
        base[n - 1] += area(e0, e1.min(bottom)).max(0.0);
    }
    let (lo, hi) = (e0.max(bottom), e1.min(top));
    if hi <= lo {
        return;
    }
    let g_hi = gs.group_index(hi).unwrap_or(0);
    let g_lo = gs.group_index(lo).unwrap_or(n - 1);
    for g in g_hi..=g_lo.min(n - 1) {
        let (glo, ghi) = gs.group_bounds(g);
        base[g] += area(lo.max(glo), hi.min(ghi)).max(0.0);
    }
}

fn proton_secondary_production(
    catalog: &EndfCatalog,
    fractions: &[&ElementFraction],
    gs: &GroupStructure,
    gs_out: &GroupStructure,
    zap: i64,
    g4: Option<&crate::hadron_he::MaterialRows>,
) -> Result<PnProduction> {
    use crate::endf_mf6::{parse_mf6_spectra, parse_mf6_yields};
    use crate::multigroup::g4_region;
    let n = gs.n_groups();
    let n_out = gs_out.n_groups();
    // Per-reaction weighting; see `NonelasticShares`.
    let rates = NonelasticShares::build(catalog, fractions, gs, "p")?;
    let mut yield_by_group = vec![0.0; n];
    let mut emis_num = vec![vec![0.0; n_out]; n];
    let mut emis_weight = vec![0.0; n];
    // Emission-weighted Σ(w·μ) and Σw per (g_p, g_n), so the mixture's mean
    // cosine is weighted by how much emission each nuclide actually contributes.
    let mut mu_num = vec![vec![0.0; n_out]; n];
    let mut mu_den = vec![vec![0.0; n_out]; n];

    for element in fractions {
        if element.atom_fraction <= 0.0 {
            continue;
        }
        let Ok(shares) = catalog.resolve_element("p", element.z) else {
            continue;
        };
        for share in shares {
            let text = read_dat_from_zip(&share.path)?;
            let yields = parse_mf6_yields(&text, 5);
            let Some(ny) = yields.iter().find(|p| p.zap == zap) else {
                continue;
            };
            let spectra = parse_mf6_spectra(&text, 5, &[zap]);
            let Some(ps) = spectra.iter().find(|p| p.zap == zap) else {
                continue;
            };
            // An evaluation that stops below the Geant4 region's start is held
            // at its last incident energy in between.
            let e_cap_ev = ps
                .incident
                .last()
                .map(|i| i.incident_ev)
                .unwrap_or(g4_region::TOP_EV);

            for gp in 0..n {
                if g4.is_some() && g4_region::above_top(gs, gp) {
                    continue;
                }
                let e_p_ev = gs.midpoint_energy(gp).min(e_cap_ev);
                let y = ny.yield_at(e_p_ev);
                if y <= 0.0 {
                    continue;
                }
                let w = rates.share(element.z, share.a, gp) * y;
                if w <= 0.0 {
                    continue;
                }
                let Some(inc) = ps.incident.iter().min_by(|a, b| {
                    (a.incident_ev - e_p_ev)
                        .abs()
                        .total_cmp(&(b.incident_ev - e_p_ev).abs())
                }) else {
                    continue;
                };
                let mut base = vec![0.0; n_out];
                for seg in inc.secondary.windows(2) {
                    let (e0, d0) = seg[0];
                    let (e1, d1) = seg[1];
                    let area = 0.5 * (d0 + d1) * (e1 - e0);
                    if area <= 0.0 {
                        continue;
                    }
                    add_segment_exact(&mut base, gs_out, (e0, d0), (e1, d1), true);
                }
                let base_sum: f64 = base.iter().sum();
                if base_sum <= 0.0 {
                    continue;
                }
                for b in &mut base {
                    *b /= base_sum;
                }
                yield_by_group[gp] += w;
                emis_weight[gp] += w;
                for gn in 0..n_out {
                    emis_num[gp][gn] += w * base[gn];
                }

                // Mean emission cosine per emitted group, from the LAW=7 moments.
                let mut mu_by_group = vec![0.0f64; n_out];
                let mut mu_wt = vec![0.0f64; n_out];
                for (e_out, moments) in &inc.secondary_moments {
                    if moments.len() < 2 || moments[0] <= 0.0 {
                        continue;
                    }
                    let mu = (moments[1] / moments[0]).clamp(-1.0, 1.0);
                    let gn = match gs_out.group_index(*e_out) {
                        Some(g) => g,
                        None if *e_out >= gs_out.bounds_ev[0] => 0,
                        None => continue,
                    };
                    mu_by_group[gn] += moments[0] * mu;
                    mu_wt[gn] += moments[0];
                }
                for gn in 0..n_out {
                    let dep = w * base[gn];
                    if dep > 0.0 && mu_wt[gn] > 0.0 {
                        mu_num[gp][gn] += dep * mu_by_group[gn] / mu_wt[gn];
                        mu_den[gp][gn] += dep;
                    }
                }
            }
        }
    }

    let mut emission = vec![vec![0.0; n_out]; n];
    for gp in 0..n {
        if emis_weight[gp] > 0.0 {
            for gn in 0..n_out {
                emission[gp][gn] = emis_num[gp][gn] / emis_weight[gp];
            }
        }
    }
    let mut mu_bar = vec![vec![0.0; n_out]; n];
    for gp in 0..n {
        for gn in 0..n_out {
            if mu_den[gp][gn] > 0.0 {
                mu_bar[gp][gn] = (mu_num[gp][gn] / mu_den[gp][gn]).clamp(-1.0, 1.0);
            }
        }
    }
    if let Some(rows) = g4 {
        let tag = if zap == 1 { "neutron" } else { "proton" };
        for (gp, slot) in g4_region::production(rows, tag, gs, gs_out)
            .into_iter()
            .enumerate()
        {
            if let Some(p) = slot {
                yield_by_group[gp] = p.multiplicity;
                emission[gp] = p.emission;
                mu_bar[gp] = p.mu_bar;
            }
        }
    }
    Ok(PnProduction {
        yield_by_group,
        emission,
        mu_bar,
    })
}

/// Hadron→photon multigroup production: per hadron (or neutron) group, the
/// prompt photon multiplicity per nonelastic reaction and the normalized
/// emission distribution over PHOTON groups.
///
/// This is the nuclear de-excitation / spallation γ cascade — the channel that
/// makes a proton or neutron beam glow. It was structurally absent: the hadron
/// loop in `build_coupled` emitted only p→n, so `T[p→γ]` was identically zero in
/// every material of every library and a proton source produced literally no
/// photons. PHITS, for the same 100 MeV proton on Al/Si, reports 0.18 γ per
/// source proton.
///
/// The data is in the SAME MF6 MT5 section the (p,xn) build already reads —
/// product ZAP=0, LAW=1 (continuum energy-angle). JENDL-5 proton Al-27 carries a
/// yield of 1.295 γ per nonelastic reaction at 200 MeV; the neutron Al-27
/// evaluation carries 1.316. Nothing new had to be fetched, only extracted.
#[derive(Debug, Clone)]
pub struct HadronPhotonProduction {
    /// Photon multiplicity per nonelastic reaction, per hadron group
    /// (each nuclide weighted by its share of the non-elastic rate,
    /// [`NonelasticShares`]).
    pub yield_by_group: Vec<f64>,
    /// `emission[g_hadron][g_photon]`, normalized so Σ_gγ == 1 per hadron group
    /// that has any yield.
    pub emission: Vec<Vec<f64>>,
    /// `mu_bar[g_in][g_out]` — mean emission cosine from the MF6 LAW=7 cosine
    /// grid. Stays zero (isotropic) for LAW=1 products, whose angular content
    /// lives in LANG-dependent parameters this reader does not yet extract —
    /// that covers p→γ and n→γ, which therefore remain isotropic. The (n,xn)
    /// multiplicity product is LAW=7 and does pick it up.
    pub mu_bar: Vec<Vec<f64>>,
}

impl HadronPhotonProduction {
    /// All-zero tables on the given meshes — the "no evaluation data" result,
    /// which leaves the channel exactly as absent as it was before.
    pub fn empty(n_h: usize, n_g: usize) -> Self {
        Self {
            yield_by_group: vec![0.0; n_h],
            emission: vec![vec![0.0; n_g]; n_h],
            mu_bar: vec![vec![0.0; n_g]; n_h],
        }
    }

    /// True when any group actually produces photons.
    pub fn is_active(&self) -> bool {
        self.yield_by_group.iter().any(|&y| y > 0.0)
    }
}

/// Build the hadron→photon production tables from the MF6 MT5 ZAP=0 product of
/// `projectile_folder` ("p" for the proton block, "n" for the neutron block),
/// collapsed onto the hadron mesh `gs_h` (incident) and photon mesh `gs_g`
/// (emitted).
///
/// Mirrors [`proton_neutron_production`] deliberately: same yield-vs-energy
/// lookup, same nearest-incident-spectrum emission fold, same per-reaction
/// weighting ([`NonelasticShares`]). Above the evaluated top the Geant4
/// tables' γ yield and spectrum (`g4_region`); until 2026-12 the yield was
/// clamped at its 200 MeV value.
pub fn hadron_photon_production(
    catalog: &EndfCatalog,
    fractions: &[&ElementFraction],
    gs_h: &GroupStructure,
    gs_g: &GroupStructure,
    projectile_folder: &str,
    g4: Option<&crate::hadron_he::MaterialRows>,
) -> Result<HadronPhotonProduction> {
    mf6_mt5_production(catalog, fractions, gs_h, gs_g, projectile_folder, 0, g4)
}

/// Neutron→neutron multiplicity for the (n,xn) channel, from the neutron
/// sublibrary's MF6 MT5 ZAP=1 product.
///
/// The neutron block previously emitted **exactly one** neutron per nonelastic
/// reaction, into the next group down. JENDL-5 gives ν = 2.41 per reaction for
/// Al-27 at 200 MeV (and MF6 MT16 states ν = 2 exactly for (n,2n)), so neutron
/// production above the (n,2n) threshold was short by more than a factor of two
/// and the emitted spectrum was a single group rather than the evaluated one.
///
/// Returned on the shared hadron/neutron mesh (`yield_by_group[g_in]`,
/// `emission[g_in][g_out]`).
pub fn neutron_multiplicity_production(
    catalog: &EndfCatalog,
    fractions: &[&ElementFraction],
    gs_n: &GroupStructure,
    g4: Option<&crate::hadron_he::MaterialRows>,
) -> Result<HadronPhotonProduction> {
    mf6_mt5_production(catalog, fractions, gs_n, gs_n, "n", 1, g4)
}

/// Shared MF6 MT5 product extractor: per incident group, the `zap` product's
/// multiplicity per nonelastic reaction and its normalized emission spectrum on
/// `gs_out`.
fn mf6_mt5_production(
    catalog: &EndfCatalog,
    fractions: &[&ElementFraction],
    gs_h: &GroupStructure,
    gs_g: &GroupStructure,
    projectile_folder: &str,
    zap: i64,
    g4: Option<&crate::hadron_he::MaterialRows>,
) -> Result<HadronPhotonProduction> {
    use crate::endf_mf6::{parse_mf6_spectra, parse_mf6_yields};
    use crate::multigroup::g4_region;
    let n_h = gs_h.n_groups();
    let n_g = gs_g.n_groups();
    // Per-reaction weighting; see `NonelasticShares`.
    let rates = NonelasticShares::build(catalog, fractions, gs_h, projectile_folder)?;
    let mut yield_by_group = vec![0.0; n_h];
    let mut emis_num = vec![vec![0.0; n_g]; n_h];
    let mut emis_weight = vec![0.0; n_h];
    let mut mu_num = vec![vec![0.0; n_g]; n_h];
    let mut mu_den = vec![vec![0.0; n_g]; n_h];

    for element in fractions {
        if element.atom_fraction <= 0.0 {
            continue;
        }
        let Ok(shares) = catalog.resolve_element(projectile_folder, element.z) else {
            continue;
        };
        for share in shares {
            let text = read_dat_from_zip(&share.path)?;
            let yields = parse_mf6_yields(&text, 5);
            let Some(gy) = yields.iter().find(|p| p.zap == zap) else {
                continue;
            };
            let spectra = parse_mf6_spectra(&text, 5, &[zap]);
            let gspec = spectra.iter().find(|p| p.zap == zap);

            let e_cap_ev = gspec
                .and_then(|ps| ps.incident.last().map(|i| i.incident_ev))
                .or_else(|| gy.yield_pairs.last().map(|p| p.0))
                .unwrap_or(2.0e8);

            for gh in 0..n_h {
                if g4.is_some() && g4_region::above_top(gs_h, gh) {
                    continue;
                }
                let e_in_ev = gs_h.midpoint_energy(gh);
                // Clamp at the evaluation cap (see the doc comment).
                let y_g = gy.yield_at(e_in_ev.min(e_cap_ev));
                if y_g <= 0.0 {
                    continue;
                }
                let w = rates.share(element.z, share.a, gh) * y_g;
                yield_by_group[gh] += w;
                emis_weight[gh] += w;

                let Some(ps) = gspec else { continue };
                let inc_target = e_in_ev.min(e_cap_ev);
                let Some(inc) = ps.incident.iter().min_by(|a, b| {
                    (a.incident_ev - inc_target)
                        .abs()
                        .total_cmp(&(b.incident_ev - inc_target).abs())
                }) else {
                    continue;
                };
                // Trapezoid-integrate the LAW=1 f0 density into photon groups.
                let mut base = vec![0.0; n_g];
                for seg in inc.secondary.windows(2) {
                    let (e0, d0) = seg[0];
                    let (e1, d1) = seg[1];
                    let area = 0.5 * (d0 + d1) * (e1 - e0);
                    if area <= 0.0 {
                        continue;
                    }
                    // Photons below the photon mesh floor are dropped, not piled
                    // into the bottom group: they are the soft X-ray tail, they
                    // carry negligible energy, and the transport has no group to
                    // put them in. Above the ceiling they clamp to the top group.
                    // (`gs_g` is the output mesh: photons, or neutrons for (n,xn),
                    // whose sub-mesh tail is negligible the same way.)
                    add_segment_exact(&mut base, gs_g, (e0, d0), (e1, d1), false);
                }
                // LAW=1 discrete lines (their b0 is on the continuum's own
                // normalisation); a negative E′ is a primary line, |E′| plus
                // the incident share — the inverse of the AWR is negligible
                // at the MT5 energies this reads.
                for &(e_line, w) in &inc.discrete {
                    let e_gamma = if e_line < 0.0 {
                        -e_line + inc.incident_ev
                    } else {
                        e_line
                    };
                    if w > 0.0 {
                        if let Some(g) = gs_g.group_index(e_gamma) {
                            base[g] += w;
                        }
                    }
                }
                let base_sum: f64 = base.iter().sum();
                if base_sum <= 0.0 {
                    continue;
                }
                for gg in 0..n_g {
                    emis_num[gh][gg] += w * base[gg] / base_sum;
                }
                // LAW=7 products carry a cosine grid; fold it in per emitted
                // group. LAW=1 products have no moments, so this leaves them at
                // zero — isotropic, exactly as before.
                for (e_out, moments) in &inc.secondary_moments {
                    if moments.len() < 2 || moments[0] <= 0.0 {
                        continue;
                    }
                    let gg = match gs_g.group_index(*e_out) {
                        Some(g) => g,
                        None if *e_out >= gs_g.bounds_ev[0] => 0,
                        None => continue,
                    };
                    let mu = (moments[1] / moments[0]).clamp(-1.0, 1.0);
                    let wt = w * moments[0];
                    mu_num[gh][gg] += wt * mu;
                    mu_den[gh][gg] += wt;
                }
            }
        }
    }

    let mut emission = vec![vec![0.0; n_g]; n_h];
    for gh in 0..n_h {
        if emis_weight[gh] > 0.0 {
            for gg in 0..n_g {
                emission[gh][gg] = emis_num[gh][gg] / emis_weight[gh];
            }
        }
    }
    let mut mu_bar = vec![vec![0.0; n_g]; n_h];
    for gh in 0..n_h {
        for gg in 0..n_g {
            if mu_den[gh][gg] > 0.0 {
                mu_bar[gh][gg] = (mu_num[gh][gg] / mu_den[gh][gg]).clamp(-1.0, 1.0);
            }
        }
    }
    // Above the evaluated top: the Geant4 tables (`g4_region`); the yields
    // used to be clamped at the cap.
    if let Some(rows) = g4 {
        let tag = if zap == 0 { "photon" } else { "neutron" };
        for (gh, slot) in g4_region::production(rows, tag, gs_h, gs_g)
            .into_iter()
            .enumerate()
        {
            if let Some(p) = slot {
                yield_by_group[gh] = p.multiplicity;
                emission[gh] = p.emission;
                mu_bar[gh] = p.mu_bar;
            }
        }
    }
    Ok(HadronPhotonProduction {
        yield_by_group,
        emission,
        mu_bar,
    })
}

/// Neutron→proton multigroup production — the Phase-2 RETURN channel: per
/// NEUTRON group, the proton multiplicity per nonelastic collision and the
/// normalized emission distribution over PROTON groups (shared hadron mesh).
/// Two data sources from the neutron sublibrary:
/// - **≥ MT5 range (~20 MeV in JENDL-5)**: MF6 MT5 ZAP=1001 proton yield +
///   LAW=7 emission spectra — the exact mirror of the (p,xn) build. Above the
///   evaluated top, the Geant4 tables' proton yield and spectrum
///   (`g4_region`).
/// - **Below the MT5 range**: MF3 MT103 (n,p) σ converted to a per-nonelastic
///   yield with the per-element nonelastic (MT3, else MT1−MT2), emitted at
///   the kinematic first cut `E_p ≈ E_n − E_threshold` (threshold read from
///   the first nonzero σ point — e.g. Al-27 ≈ 1.9 MeV, Fe-56 ≈ 2.9 MeV).
/// Feeds the cross-block n→p source in
/// [`crate::multigroup::matrices::build_coupled`].
pub fn neutron_proton_production(
    catalog: &EndfCatalog,
    fractions: &[&ElementFraction],
    gs: &GroupStructure,
    gs_p: &GroupStructure,
    g4: Option<&crate::hadron_he::MaterialRows>,
) -> Result<PnProduction> {
    use crate::endf6::parse_mf3_sections;
    use crate::endf_mf6::{parse_mf6_spectra, parse_mf6_yields};
    use crate::multigroup::g4_region;
    let n = gs.n_groups();
    let n_p = gs_p.n_groups();
    // Per-reaction weighting; see `NonelasticShares`.
    let rates = NonelasticShares::build(catalog, fractions, gs, "n")?;
    let mut yield_by_group = vec![0.0; n];
    let mut emis_num = vec![vec![0.0; n_p]; n];
    let mut emis_weight = vec![0.0; n];

    let interp = |pts: &[(f64, f64)], e: f64| -> f64 {
        if pts.is_empty() || e < pts[0].0 || e > pts[pts.len() - 1].0 {
            return 0.0;
        }
        for w in pts.windows(2) {
            if e <= w[1].0 {
                let (e0, y0) = w[0];
                let (e1, y1) = w[1];
                if e1 == e0 {
                    return y0;
                }
                return y0 + (y1 - y0) * (e - e0) / (e1 - e0);
            }
        }
        pts[pts.len() - 1].1
    };

    for element in fractions {
        if element.atom_fraction <= 0.0 {
            continue;
        }
        let Ok(shares) = catalog.resolve_element("n", element.z) else {
            continue;
        };
        for share in shares {
            let text = read_dat_from_zip(&share.path)?;

            // High-energy (n,xp): MF6 MT5 proton product.
            let yields = parse_mf6_yields(&text, 5);
            let py = yields.iter().find(|p| p.zap == 1001);
            let spectra = parse_mf6_spectra(&text, 5, &[1001]);
            let pspec = spectra.iter().find(|p| p.zap == 1001);
            let e_cap_ev = pspec
                .and_then(|ps| ps.incident.last().map(|i| i.incident_ev))
                .or_else(|| py.and_then(|y| y.yield_pairs.last().map(|p| p.0)))
                .unwrap_or(2.0e8);

            // Low-energy (n,p): MF3 MT103 with per-element nonelastic normalization.
            let mf3 = parse_mf3_sections(&text);
            let s103 = mf3.iter().find(|s| s.mt == 103).map(|s| s.points.clone());
            let nonel: Option<Vec<(f64, f64)>> = mf3
                .iter()
                .find(|s| s.mt == 3)
                .map(|s| s.points.clone())
                .or_else(|| {
                    let tot = mf3.iter().find(|s| s.mt == 1)?;
                    let el = mf3.iter().find(|s| s.mt == 2)?;
                    Some(
                        tot.points
                            .iter()
                            .map(|&(e, t)| (e, (t - interp(&el.points, e)).max(0.0)))
                            .collect(),
                    )
                });
            let e_thresh_ev = s103
                .as_ref()
                .and_then(|pts| pts.iter().find(|p| p.1 > 0.0).map(|p| p.0))
                .unwrap_or(f64::INFINITY);

            for gn in 0..n {
                if g4.is_some() && g4_region::above_top(gs, gn) {
                    continue;
                }
                let e_n_ev = gs.midpoint_energy(gn);

                // MF6 MT5 share (clamped at the evaluation cap).
                let y5 = py.map(|y| y.yield_at(e_n_ev.min(e_cap_ev))).unwrap_or(0.0);

                // MT103 share, only where MT5 has no coverage (below its first
                // nonzero yield the table reads 0, so the two regimes partition).
                let y103 = match (&s103, &nonel) {
                    (Some(pts), Some(ne)) if y5 <= 0.0 => {
                        let s = interp(pts, e_n_ev);
                        let sn = interp(ne, e_n_ev);
                        if s > 0.0 && sn > 0.0 {
                            (s / sn).clamp(0.0, 1.0)
                        } else {
                            0.0
                        }
                    }
                    _ => 0.0,
                };
                let y_p = y5 + y103;
                if y_p <= 0.0 {
                    continue;
                }
                let w = rates.share(element.z, share.a, gn) * y_p;
                yield_by_group[gn] += w;
                emis_weight[gn] += w;

                // Emission shape: MT5 spectra when in range; kinematic single-group
                // first cut for the MT103 regime.
                let mut shape = vec![0.0; n_p];
                let mut have_shape = false;
                if y5 > 0.0 {
                    if let Some(ps) = pspec {
                        let inc_target = e_n_ev.min(e_cap_ev);
                        if let Some(inc) = ps.incident.iter().min_by(|a, b| {
                            (a.incident_ev - inc_target)
                                .abs()
                                .total_cmp(&(b.incident_ev - inc_target).abs())
                        }) {
                            for seg in inc.secondary.windows(2) {
                                let (e0, d0) = seg[0];
                                let (e1, d1) = seg[1];
                                let area = 0.5 * (d0 + d1) * (e1 - e0);
                                if area <= 0.0 {
                                    continue;
                                }
                                add_segment_exact(&mut shape, gs_p, (e0, d0), (e1, d1), true);
                            }
                            have_shape = shape.iter().any(|&v| v > 0.0);
                        }
                    }
                }
                if !have_shape {
                    // Kinematic first cut: E_p ≈ E_n − E_threshold (never above E_n).
                    let e_p_ev = (e_n_ev - e_thresh_ev).max(0.0).min(e_n_ev);
                    if e_p_ev <= 0.0 {
                        // At/below threshold group midpoint: drop this group's share.
                        yield_by_group[gn] -= w;
                        emis_weight[gn] -= w;
                        continue;
                    }
                    let gp = match gs_p.group_index(e_p_ev) {
                        Some(g) => g,
                        None if e_p_ev >= gs_p.bounds_ev[0] => 0,
                        None => n_p - 1,
                    };
                    shape[gp] = 1.0;
                }
                let shape_sum: f64 = shape.iter().sum();
                if shape_sum > 0.0 {
                    for gp in 0..n_p {
                        emis_num[gn][gp] += w * shape[gp] / shape_sum;
                    }
                }
            }
        }
    }

    let mut emission = vec![vec![0.0; n_p]; n];
    for gn in 0..n {
        if emis_weight[gn] > 0.0 {
            for gp in 0..n_p {
                emission[gn][gp] = emis_num[gn][gp] / emis_weight[gn];
            }
        }
    }
    // The n→p return channel keeps isotropic emission below the evaluated top:
    // under the MT5 range it is built from an MF3 MT103 kinematic first cut that
    // has no angular information, so a mean cosine would be half real and half
    // invented. Wiring it needs the LAW=7 treatment on the ≥20 MeV part.
    let mut mu_bar = vec![vec![0.0; n_p]; n];
    // Above the evaluated top: the Geant4 tables (`g4_region`), angles included.
    if let Some(rows) = g4 {
        for (gn, slot) in g4_region::production(rows, "proton", gs, gs_p)
            .into_iter()
            .enumerate()
        {
            if let Some(p) = slot {
                yield_by_group[gn] = p.multiplicity;
                emission[gn] = p.emission;
                mu_bar[gn] = p.mu_bar;
            }
        }
    }
    Ok(PnProduction {
        yield_by_group,
        emission,
        mu_bar,
    })
}

/// Material-effective mean logarithmic energy decrement ξ for neutron elastic
/// slowing-down (atom-fraction weighted). Per elastic collision a neutron loses
/// ~ξ lethargy units — large for light nuclei, small for heavy. Exact form
/// `ξ = 1 + (A-1)²/(2A)·ln((A-1)/(A+1))` (≈ 2/(A+2/3)); A=1 → ξ=1.
pub fn neutron_log_decrement(fractions: &[&ElementFraction]) -> f64 {
    let mut num = 0.0;
    let mut den = 0.0;
    for element in fractions {
        if element.atom_fraction <= 0.0 {
            continue;
        }
        let a = element_atomic_mass(element.z).max(1.0);
        let xi = if a <= 1.0 {
            1.0
        } else {
            1.0 + (a - 1.0).powi(2) / (2.0 * a) * ((a - 1.0) / (a + 1.0)).ln()
        };
        num += element.atom_fraction * xi;
        den += element.atom_fraction;
    }
    if den > 0.0 {
        num / den
    } else {
        0.03
    }
}

/// Legacy alias for the hadron block (neutron-backed).
pub fn hadron_group_xs(
    catalog: &EndfCatalog,
    fractions: &[&ElementFraction],
    gs: &GroupStructure,
) -> Result<HadronGroupXS> {
    neutron_group_xs(catalog, fractions, gs)
}

fn charged_hadron_group_xs(
    catalog: &EndfCatalog,
    fractions: &[&ElementFraction],
    gs: &GroupStructure,
    projectile_folder: &str,
) -> Result<HadronGroupXS> {
    hadron_group_xs_inner(catalog, fractions, gs, projectile_folder, None)
}

/// A mixture's per-nuclide hadron tables: elastic, non-elastic, capture, the
/// elastic MF4 moments, and each nuclide's weight fraction and mass.
#[allow(clippy::type_complexity)]
fn hadron_tables(
    catalog: &EndfCatalog,
    fractions: &[&ElementFraction],
    projectile_folder: &str,
) -> Result<(
    Vec<XsTable>,
    Vec<XsTable>,
    Vec<XsTable>,
    Vec<crate::endf_mf4::AngularMoments>,
    Vec<f64>,
    Vec<f64>,
)> {
    let mut elastic_tab: Vec<XsTable> = Vec::new();
    let mut total_tab: Vec<XsTable> = Vec::new();
    let mut nonelastic_tab: Vec<XsTable> = Vec::new();
    let mut capture_tab: Vec<XsTable> = Vec::new();
    let mut weight_fracs: Vec<f64> = Vec::new();
    let mut masses: Vec<f64> = Vec::new();
    // Per-nuclide elastic angular distribution (MF4 MT2), for the real mean
    // cosine. Parallel to `elastic_tab` / `weight_fracs` / `masses`.
    let mut angular: Vec<crate::endf_mf4::AngularMoments> = Vec::new();

    for element in fractions {
        let shares = match catalog.resolve_element(projectile_folder, element.z) {
            Ok(shares) => shares,
            Err(err) => {
                // Defect 6: this used to `continue` silently. With TENDL-2025
                // closing the cascade every compendium element resolves
                // (tests/xs_provenance.rs); a partial store such as the CI
                // mirror can still miss one, and then it is said out loud.
                eprintln!(
                    "srtc-data: no {projectile_folder} evaluation for {} (Z={}) — its \
                     contribution is missing from this material's hadron block ({err:#})",
                    element_symbol(element.z),
                    element.z
                );
                continue;
            }
        };
        for share in shares {
            let text = read_dat_from_zip(&share.path)?;
            let NuclideTables {
                total,
                elastic,
                nonelastic: derived_nonelastic,
                capture,
            } = nuclide_hadron_tables(&text, projectile_folder, element.z, share.a);

            // Elastic angular distribution: JENDL-5 ships MF4 MT2 for every
            // neutron evaluation. Absent (or LI=1) parses to an empty curve,
            // which correctly means "isotropic in CM", not "unknown".
            angular.push(crate::endf_mf4::parse_mf4_moments(&text, 2));

            elastic_tab.push(elastic);
            total_tab.push(total);
            nonelastic_tab.push(derived_nonelastic);
            capture_tab.push(capture);
            weight_fracs.push(element.weight_fraction * share.weight_share);
            masses.push(share.mass);
        }
    }

    let _ = &total_tab;
    Ok((
        elastic_tab,
        nonelastic_tab,
        capture_tab,
        angular,
        weight_fracs,
        masses,
    ))
}

fn hadron_group_xs_inner(
    catalog: &EndfCatalog,
    fractions: &[&ElementFraction],
    gs: &GroupStructure,
    projectile_folder: &str,
    shield_by: Option<&[&ElementFraction]>,
) -> Result<HadronGroupXS> {
    let (elastic_tab, nonelastic_tab, capture_tab, angular, weight_fracs, masses) =
        hadron_tables(catalog, fractions, projectile_folder)?;
    let n = gs.n_groups();
    if elastic_tab.is_empty() {
        return Ok(HadronGroupXS {
            elastic: vec![0.0; n],
            mu_bar: vec![0.0; n],
            inelastic: vec![0.0; n],
            csda: vec![0.0; n],
            capture: vec![0.0; n],
            fine_total: Vec::new(),
        });
    }

    let (elastic, inelastic, capture, fine_total) = if projectile_folder == "n" {
        let shield = match shield_by {
            Some(f) => {
                let (e, ne, _, _, w, m) = hadron_tables(catalog, f, projectile_folder)?;
                Some((e, ne, w, m))
            }
            None => None,
        };
        collapse_neutron_self_shielded(
            gs,
            &elastic_tab,
            &nonelastic_tab,
            &capture_tab,
            &weight_fracs,
            &masses,
            shield
                .as_ref()
                .map(|(e, ne, w, m)| (e.as_slice(), ne.as_slice(), w.as_slice(), m.as_slice())),
        )
    } else {
        (
            collapse_macroscopic_weight(gs, &elastic_tab, &weight_fracs, &masses),
            collapse_macroscopic_weight(gs, &nonelastic_tab, &weight_fracs, &masses),
            collapse_macroscopic_weight(gs, &capture_tab, &weight_fracs, &masses),
            Vec::new(),
        )
    };
    let mu_bar = collapse_elastic_mu_lab(gs, &elastic_tab, &angular, &weight_fracs, &masses);

    Ok(HadronGroupXS {
        elastic,
        mu_bar,
        inelastic,
        csda: vec![0.0; n], // filled in from NIST PSTAR stopping by generate.rs
        capture,
        fine_total,
    })
}

/// One nuclide's hadron tables as the group collapse reads them: total,
/// elastic and capture (MF2 resonances added back for neutrons), and the
/// non-elastic cross section derived per nuclide.
pub(crate) struct NuclideTables {
    pub total: XsTable,
    pub elastic: XsTable,
    pub nonelastic: XsTable,
    pub capture: XsTable,
}

pub(crate) fn nuclide_hadron_tables(
    text: &str,
    projectile_folder: &str,
    z: u32,
    a: u32,
) -> NuclideTables {
    let sections = parse_mf3_sections(text);
    let mut elastic = XsTable::default();
    let mut total = XsTable::default();
    let mut nonelastic = XsTable::default();
    let mut capture = XsTable::default();
    for s in &sections {
        match s.mt {
            2 => elastic = s.table(),    // elastic
            1 => total = s.table(),      // total
            5 => nonelastic = s.table(), // lumped nonelastic
            102 => capture = s.table(),  // radiative capture (n,γ)
            _ => {}
        }
    }
    // Inside the resolved resonance region the evaluation carries its
    // cross section as MF2 resonance *parameters*, and MF3 holds only a
    // background — small, and for some nuclides negative. Reading MF3
    // alone produced ~zero cross section throughout the RRR (aluminium
    // read ~0 from 1 to 90 keV). Reconstruct and add the background.
    // Neutron-only: MF2 does not exist in the proton sublibrary.
    if projectile_folder == "n" {
        let ranges = parse_mf2(text);
        if let Some((t, e, c)) = augment_with_resonances(&ranges, &total, &elastic, &capture) {
            total = t;
            elastic = e;
            capture = c;
        } else if ranges.iter().any(|r| r.lru == 1 && !r.is_supported()) {
            report_unreconstructed(z, a, &ranges);
        }
    }

    // Nonelastic is DERIVED (no evaluation here carries MT3), so build
    // it per nuclide at the tabulated points rather than by subtracting
    // group averages afterwards. Two reasons:
    //
    // - ENDF guarantees MT1 = MT2 + reactions only AT the tabulated
    //   energies, and MT1/MT2 can declare different interpolation laws
    //   over different regions (Fe-56 switches law at 850 keV for MT1
    //   and 7.1 MeV for MT2). Subtracting them at interpolated points
    //   mixes two inconsistent curves.
    // - Subtracting after the collapse put the max(.,0) clamp at group
    //   level, which is non-linear and broke Bragg additivity for
    //   compounds. Building the table per nuclide makes the mixture
    //   linear by construction.
    //
    // Proton evaluations usually lack MT1 (the Coulomb total diverges)
    // and lump reactions into MT5, which is used as-is.
    let derived_nonelastic = if total.is_empty() {
        nonelastic
    } else {
        nonelastic_from(&total, &elastic, &capture)
    };
    NuclideTables {
        total,
        elastic,
        nonelastic: derived_nonelastic,
        capture,
    }
}

/// Each nuclide's share of the mixture's non-elastic reaction RATE per group,
/// `n_i σ_i[g] / Σ_j n_j σ_j[g]` (σ group-averaged with the 1/E weight the
/// collapse uses), keyed by `(Z, A)`.
///
/// Every MF6 production table (p→n, p→p, p→γ, n→γ, n→n, n→p, p→light ion) is
/// multiplied in `matrices.rs` by the mixture's non-elastic σ, so the yield it
/// carries must be the multiplicity PER REACTION of the mixture,
/// `Σ n_i σ_i y_i / Σ n_i σ_i`. The builders used to sum `n_i y_i`, the
/// multiplicity per ATOM, which a constituent with no non-elastic channel
/// dilutes: in water, hydrogen (2/3 of the atoms, no p+H non-elastic below the
/// pion threshold) cut oxygen's p→n production to a third. Weighting each
/// nuclide by this share makes σ × yield exactly `Σ n_i σ_i y_i`.
pub(crate) struct NonelasticShares {
    by_nuclide: std::collections::HashMap<(u32, u32), Vec<f64>>,
}

impl NonelasticShares {
    pub(crate) fn build(
        catalog: &EndfCatalog,
        fractions: &[&ElementFraction],
        gs: &GroupStructure,
        projectile_folder: &str,
    ) -> Result<Self> {
        let n = gs.n_groups();
        let mut parts: Vec<((u32, u32), Vec<f64>)> = Vec::new();
        for element in fractions {
            if element.atom_fraction <= 0.0 {
                continue;
            }
            let Ok(shares) = catalog.resolve_element(projectile_folder, element.z) else {
                continue;
            };
            for share in shares {
                let text = read_dat_from_zip(&share.path)?;
                let tabs = nuclide_hadron_tables(&text, projectile_folder, element.z, share.a);
                let atoms = element.atom_fraction * share.atom_share;
                let rate: Vec<f64> = (0..n)
                    .map(|g| {
                        if tabs.nonelastic.is_empty() {
                            return 0.0;
                        }
                        atoms
                            * gs.group_average(
                                g,
                                |e| tabs.nonelastic.at(e).max(0.0),
                                GROUP_SUBNODES,
                            )
                    })
                    .collect();
                parts.push(((element.z, share.a), rate));
            }
        }
        let total: Vec<f64> = (0..n)
            .map(|g| parts.iter().map(|(_, r)| r[g]).sum())
            .collect();
        let by_nuclide = parts
            .into_iter()
            .map(|(key, rate)| {
                let share = rate
                    .iter()
                    .zip(&total)
                    .map(|(r, t)| if *t > 0.0 { r / t } else { 0.0 })
                    .collect();
                (key, share)
            })
            .collect();
        Ok(Self { by_nuclide })
    }

    /// The nuclide's share in group `g` (0 for a nuclide or group with no
    /// non-elastic cross section).
    pub(crate) fn share(&self, z: u32, a: u32, g: usize) -> f64 {
        self.by_nuclide
            .get(&(z, a))
            .and_then(|v| v.get(g))
            .copied()
            .unwrap_or(0.0)
    }
}

/// Mix per-element barn tables by weight fraction, convert to cm^2/g, and
/// flux-weight (1/E) into the group structure.
///
/// The mass-macroscopic cross section of a mixture is
///
/// ```text
/// Sigma/rho [cm^2/g] = sum_i (N_i/rho) sigma_i = sum_i w_i sigma_i N_A / A_i
/// ```
///
/// with **w_i the weight fraction** — that is what pairs with the per-element
/// `N_A / A_i` inside `barn_to_cm2_g`. This function used to be fed atom
/// fractions instead, which is exact for a pure element (a = w = 1) but wrong
/// for every compound: it over-weights light constituents by `A_bar / A_i`.
/// Water's photon cross section measured 1.47x NIST as a result, while Al, Si,
/// Fe and W — the entire historical validation set — were correct to 2-6%,
/// which is why it went unnoticed.
///
/// Pinned by `tests/nist_photon_attenuation.rs`.
/// Neutron elastic / non-elastic / capture collapsed with the material's own
/// narrow-resonance flux, `φ(E) ∝ 1/(E·Σ_t(E))`, integrated exactly over the
/// evaluation's own energy points (plus 64 log nodes per group for the smooth
/// parts).
///
/// The generic collapse samples σ at 32 points per group with a 1/E weight.
/// In a resolved resonance region a group spans dozens of resonances: the
/// samples alias onto peaks and valleys, and a 1/E weight ignores that the
/// flux dips where σ_t peaks. Iron's 27 keV group read 27.8 b (a sample on
/// the 27.7 keV Fe-56 resonance) and the 24 keV window was closed, so
/// neutrons slowing down in iron were held up in the keV range: behind 10 cm
/// of iron the 1–100 keV flux read 2.3× PHITS (2026-12-06). The
/// self-shielded weight is exact for a thick homogeneous zone of the material
/// (what a multigroup library per material can represent); a thin layer of
/// a resonant material in a mixed geometry is less shielded than this.
fn collapse_neutron_self_shielded(
    gs: &GroupStructure,
    elastic: &[XsTable],
    nonelastic: &[XsTable],
    capture: &[XsTable],
    weight_fracs: &[f64],
    masses: &[f64],
    shield: Option<(&[XsTable], &[XsTable], &[f64], &[f64])>,
) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    let mix_with = |tabs: &[XsTable], wf: &[f64], ms: &[f64], e_ev: f64| -> f64 {
        tabs.iter()
            .zip(wf)
            .zip(ms)
            .filter(|((t, _), _)| !t.is_empty())
            .map(|((t, &frac), &mass)| frac * barn_to_cm2_g(t.at(e_ev), mass))
            .sum()
    };
    let mix = |tabs: &[XsTable], e_ev: f64| -> f64 { mix_with(tabs, weight_fracs, masses, e_ev) };
    // Σ_t of the mixture that sets the weight: this material, or `shield`.
    let sigma_t_weight = |e_ev: f64| -> f64 {
        match shield {
            Some((el, ne, wf, ms)) => mix_with(el, wf, ms, e_ev) + mix_with(ne, wf, ms, e_ev),
            None => mix(elastic, e_ev) + mix(nonelastic, e_ev),
        }
    };
    let n = gs.n_groups();
    let (mut out_el, mut out_ne, mut out_cap) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
    let bins = crate::types::NEUTRON_FINE_BINS;
    let mut fine = vec![1.0; n * bins];
    // A group lying entirely below 0.1 eV holds the THERMALISED population,
    // whose flux is a Maxwellian at room temperature, not the slowing-down
    // 1/(E·Σ_t): weighting 1/v capture by the latter over 1e-5 – 0.1 eV would
    // put most of the weight at the bottom of the group and overstate capture.
    const KT_EV: f64 = 0.0253;
    let weight_of = |e: f64, st: f64, thermal: bool| -> f64 {
        if thermal {
            e * (-e / KT_EV).exp()
        } else if st > 0.0 {
            1.0 / (e * st)
        } else {
            1.0 / e
        }
    };
    for g in 0..n {
        let (lo, hi) = gs.group_bounds(g);
        let thermal = hi <= 0.1 * 1.000_001;
        let mut grid: Vec<f64> = elastic
            .iter()
            .chain(nonelastic)
            .chain(capture)
            .chain(
                shield
                    .iter()
                    .flat_map(|(el, ne, _, _)| el.iter().chain(ne.iter())),
            )
            .flat_map(|t| t.points.iter().map(|p| p.0))
            .filter(|&e| e > lo && e < hi)
            .collect();
        let nodes = 64;
        for i in 0..=nodes {
            grid.push(lo * (hi / lo).powf(i as f64 / nodes as f64));
        }
        // Bin edges of the fine structure are grid points too.
        for i in 1..bins {
            grid.push(lo * (hi / lo).powf(i as f64 / bins as f64));
        }
        grid.sort_by(|a, b| a.total_cmp(b));
        grid.dedup_by(|a, b| (*a - *b).abs() <= 1e-12 * b.abs());
        if !thermal {
            fine[g * bins..(g + 1) * bins].copy_from_slice(&fine_ratios(
                &grid,
                |e| mix(elastic, e) + mix(nonelastic, e),
                bins,
            ));
        }
        let vals: Vec<(f64, f64, f64, f64)> = grid
            .iter()
            .map(|&e| {
                let (el, ne, cap) = (mix(elastic, e), mix(nonelastic, e), mix(capture, e));
                let w = weight_of(e, sigma_t_weight(e), thermal);
                (e, el * w, ne * w, cap * w)
            })
            .collect();
        let weights: Vec<f64> = grid
            .iter()
            .map(|&e| weight_of(e, sigma_t_weight(e), thermal))
            .collect();
        let (mut a_el, mut a_ne, mut a_cap, mut a_w) = (0.0, 0.0, 0.0, 0.0);
        for k in 1..vals.len() {
            let de = vals[k].0 - vals[k - 1].0;
            a_el += 0.5 * de * (vals[k].1 + vals[k - 1].1);
            a_ne += 0.5 * de * (vals[k].2 + vals[k - 1].2);
            a_cap += 0.5 * de * (vals[k].3 + vals[k - 1].3);
            a_w += 0.5 * de * (weights[k] + weights[k - 1]);
        }
        if a_w > 0.0 {
            out_el[g] = a_el / a_w;
            out_ne[g] = a_ne / a_w;
            out_cap[g] = a_cap / a_w;
        }
    }
    (out_el, out_ne, out_cap, fine)
}

/// σ_t in `bins` equal-lethargy bins of one group, each the mean over
/// `∫dE/(E·Σ_t)`, relative to the same mean over the whole group. `grid` runs
/// from the group's lower to its upper edge and holds the bin edges.
fn fine_ratios(grid: &[f64], sigma_t: impl Fn(f64) -> f64, bins: usize) -> Vec<f64> {
    let (lo, hi) = (grid[0], grid[grid.len() - 1]);
    let width = (hi / lo).ln() / bins as f64;
    let mut inverse = vec![0.0; bins];
    let mut last = (grid[0], sigma_t(grid[0]));
    for &e in &grid[1..] {
        let s = sigma_t(e);
        let mid = (last.0 * e).sqrt();
        let bin = (((mid / lo).ln() / width) as usize).min(bins - 1);
        if s > 0.0 && last.1 > 0.0 {
            inverse[bin] += 0.5 * (e / last.0).ln() * (1.0 / s + 1.0 / last.1);
        }
        last = (e, s);
    }
    let mean = inverse.iter().sum::<f64>() / bins as f64;
    if mean <= 0.0 || inverse.iter().any(|&i| i <= 0.0) {
        return vec![1.0; bins];
    }
    inverse.iter().map(|i| mean / i).collect()
}

fn collapse_macroscopic_weight(
    gs: &GroupStructure,
    tabs: &[XsTable],
    weight_fracs: &[f64],
    masses: &[f64],
) -> Vec<f64> {
    let n = gs.n_groups();
    let sigma_fn = |e_ev: f64| -> f64 {
        let mut acc = 0.0;
        for ((tab, &frac), &mass) in tabs.iter().zip(weight_fracs).zip(masses) {
            if tab.is_empty() {
                continue;
            }
            let barn = tab.at(e_ev);
            acc += frac * barn_to_cm2_g(barn, mass);
        }
        acc
    };
    (0..n)
        .map(|g| gs.group_average(g, sigma_fn, GROUP_SUBNODES))
        .collect()
}

/// Elastic-scattering **lab-frame** mean cosine collapsed onto the group mesh.
///
/// Replaces a hard-coded `0.1` that stood in for every material, every group and
/// both hadron species. `mu_bar` sets the transport correction
/// `Σ_tr = Σ_t − within-group l=1`, i.e. the effective mean free path, and the
/// isotropic-CM lab value `2/(3A)` alone spans 0.67 (H) to 0.0036 (W) — no single
/// constant can stand in for that.
///
/// Weighted by each nuclide's elastic cross section (times its number density),
/// because that is the rate at which it actually contributes elastic deflections
/// — an atom-fraction weight would let a high-abundance, low-σ nuclide dominate
/// the average over the one doing the scattering.
fn collapse_elastic_mu_lab(
    gs: &GroupStructure,
    elastic: &[XsTable],
    angular: &[crate::endf_mf4::AngularMoments],
    weight_fracs: &[f64],
    masses: &[f64],
) -> Vec<f64> {
    use crate::endf_mf4::mu_lab_from_cm;
    let n = gs.n_groups();
    let mu_fn = |e_ev: f64| -> f64 {
        let mut num = 0.0;
        let mut den = 0.0;
        for i in 0..elastic.len() {
            let tab = &elastic[i];
            if tab.is_empty() {
                continue;
            }
            let mass = masses.get(i).copied().unwrap_or(1.0).max(1.0);
            // Macroscopic elastic weight [cm²/g] — the deflection rate.
            let w = weight_fracs.get(i).copied().unwrap_or(0.0) * barn_to_cm2_g(tab.at(e_ev), mass);
            if w <= 0.0 {
                continue;
            }
            let mu = match angular.get(i) {
                // An evaluation given in the lab frame is already what we want.
                Some(a) if a.lab_frame => a.mu_at(e_ev),
                Some(a) => mu_lab_from_cm(a.mu_at(e_ev), mass),
                // No MF4 at all ⇒ isotropic CM, whose lab value is 2/(3A) — NOT
                // zero, and not 0.1 either.
                None => mu_lab_from_cm(0.0, mass),
            };
            num += w * mu;
            den += w;
        }
        if den > 0.0 {
            num / den
        } else {
            0.0
        }
    };
    (0..n)
        .map(|g| gs.group_average(g, mu_fn, GROUP_SUBNODES).clamp(-1.0, 1.0))
        .collect()
}

/// Elastic mean cosine of a mixture collapsed onto the group structure:
/// `⟨Σ n_i σ_el,i μ̄_i⟩ / ⟨Σ n_i σ_el,i⟩` over the group (1/E weight), each
/// element weighted by how often an elastic collision lands on it. Until
/// 2026-12 the weight was the atom fraction alone, so in water hydrogen
/// (2/3 of the atoms, a small share of the elastic collisions, σ_el ∝ ~Z²)
/// set most of the mixture's μ̄; the hadron path already weighted by σ_el
/// (`collapse_elastic_mu_lab`).
fn collapse_mu_bar(
    gs: &GroupStructure,
    tabs: &[XsTable],
    elastic: &[XsTable],
    atom_fracs: &[f64],
) -> Vec<f64> {
    let n = gs.n_groups();
    let parts = || {
        tabs.iter()
            .zip(elastic)
            .zip(atom_fracs)
            .filter(|((t, el), _)| !t.is_empty() && !el.is_empty())
    };
    let num_fn = |e_ev: f64| -> f64 {
        parts()
            .map(|((t, el), &a)| a * el.at(e_ev).max(0.0) * t.at(e_ev))
            .sum()
    };
    let den_fn = |e_ev: f64| -> f64 { parts().map(|((_, el), &a)| a * el.at(e_ev).max(0.0)).sum() };
    (0..n)
        .map(|g| {
            let den = gs.group_average(g, den_fn, GROUP_SUBNODES);
            if den > 0.0 {
                (gs.group_average(g, num_fn, GROUP_SUBNODES) / den).clamp(-1.0, 1.0)
            } else {
                0.0
            }
        })
        .collect()
}

/// Standard atomic weights [g/mol].
///
/// This used to be a nine-element table with a `2·Z` fallback, which fed
/// `barn_to_cm2_g` and so biased every macroscopic multigroup cross section for
/// the other 58 compendium elements — by up to 23% for the actinides. The nine
/// tabled elements were almost exactly the historically validated material set,
/// which is why the error never surfaced. Now delegates to the single CIAAW
/// table shared with the pointwise path.
pub use crate::evaluated::element_atomic_mass;

/// # Test category: unit conversions and cross-section mixing
///
/// Invariants tested:
/// - Unit round-trips: barn→cm²/g and eV→MeV convert without loss.
/// - Weight-fraction mixing is linear (Bragg additivity).
/// - Atom-fraction mixing is linear.
/// - Interpolation hits endpoints and midpoints correctly.
#[cfg(test)]
mod tests {
    use super::*;

    /// Within-group ratios of σ_t: a neutron's mean flight over the group is
    /// the group's own (the mean of 1/r is 1), a flat σ_t gives 1 everywhere,
    /// and a window reads as thin as it is.
    #[test]
    fn fine_ratios_keep_the_group_mean_flight() {
        let bins = 8;
        let grid: Vec<f64> = (0..=800)
            .map(|i| 1.0e4 * 2f64.powf(i as f64 / 800.0))
            .collect();
        for r in fine_ratios(&grid, |_| 3.0, bins) {
            assert!((r - 1.0).abs() < 1e-9, "flat: {r}");
        }
        // The fifth of eight bins is a window, ten times thinner.
        let edge = |i: i32| 1.0e4 * 2f64.powf(i as f64 / 8.0);
        let window = |e: f64| {
            if e > edge(4) && e < edge(5) {
                0.1
            } else {
                1.0
            }
        };
        let r = fine_ratios(&grid, window, bins);
        let mean = r.iter().map(|x| 1.0 / x).sum::<f64>() / bins as f64;
        assert!((mean - 1.0).abs() < 1e-9, "mean of 1/r: {mean}");
        let depth = r[1] / r[4];
        assert!((9.0..=10.0).contains(&depth), "window depth {depth}");
    }

    /// One linear segment spread exactly over the groups it overlaps: the
    /// pieces sum to the segment's area, each piece is that group's share of
    /// the trapezoid, and the mesh edges follow the stated rules.
    #[test]
    fn segment_binning_is_exact() {
        // Mesh 100 → 10 → 1 → 0.1 eV (descending), 3 groups.
        let gs = GroupStructure {
            bounds_ev: vec![100.0, 10.0, 1.0, 0.1],
        };
        // Flat density 2 per eV from 0.5 to 50 eV: area 99.
        let mut b = vec![0.0; 3];
        add_segment_exact(&mut b, &gs, (0.5, 2.0), (50.0, 2.0), true);
        assert!((b[0] - 80.0).abs() < 1e-12, "{b:?}"); // 10–50
        assert!((b[1] - 18.0).abs() < 1e-12, "{b:?}"); // 1–10
        assert!((b[2] - 1.0).abs() < 1e-12, "{b:?}"); // 0.5–1
                                                      // Linear ramp 0 → 10 over 0 → 10 eV crossing the 1 eV edge, below
                                                      // the mesh dropped: groups get 49.5 (1–10) and 0.5 − 0.005 (0.1–1).
        let mut b = vec![0.0; 3];
        add_segment_exact(&mut b, &gs, (0.0, 0.0), (10.0, 10.0), false);
        assert!(
            (b[1] - 49.5).abs() < 1e-12 && (b[2] - 0.495).abs() < 1e-12,
            "{b:?}"
        );
        // Above the mesh clamps into the top group; below it, kept, into the
        // bottom one: nothing is lost.
        let mut b = vec![0.0; 3];
        add_segment_exact(&mut b, &gs, (0.01, 1.0), (200.0, 1.0), true);
        let total: f64 = b.iter().sum();
        assert!((total - (200.0 - 0.01)).abs() < 1e-9, "{b:?}");
    }

    // Gate 2: unit and mixing round-trips.
    #[test]
    fn unit_round_trips_barn_cm2g_and_ev_mev() {
        use crate::endf6::{barn_to_cm2_g, energy_ev_to_mev};
        // eV <-> MeV.
        let e_ev = 2.5e6;
        let e_mev = energy_ev_to_mev(e_ev);
        assert!((e_mev - 2.5).abs() < 1e-12);
        assert!((e_mev * 1.0e6 - e_ev).abs() < 1e-6);

        // barn <-> cm^2/g for aluminium: cm2/g = barn * 1e-24 * N_A / A.
        let a = element_atomic_mass(13);
        let sigma_barn = 3.0;
        let cm2g = barn_to_cm2_g(sigma_barn, a);
        // Invert and recover the barn value.
        const AVOGADRO: f64 = 6.022_140_76e23;
        let recovered_barn = cm2g * a / (1.0e-24 * AVOGADRO);
        assert!((recovered_barn - sigma_barn).abs() / sigma_barn < 1e-9);
    }

    /// A photoelectron leaves with the photon energy less the binding energy of
    /// the subshell that absorbed it, and a subshell absorbs nothing below its
    /// edge — even though its table, read raw, holds its first value there.
    #[test]
    fn photoelectrons_leave_with_the_photon_energy_less_the_binding_energy() {
        // One element, two shells: "K" at 70 keV taking 4 barn, "L" at 10 keV
        // taking 1 barn, both flat above their edges.
        let shell = |binding_ev: f64, barn: f64| PhotoSubshell {
            mt: 534,
            binding_ev,
            barn: XsTable::lin_lin(vec![(binding_ev, barn), (1.0e8, barn)]),
        };
        let shells = [
            (shell(7.0e4, 4.0), 1.0, 184.0),
            (shell(1.0e4, 1.0), 1.0, 184.0),
        ];
        let gs = GroupStructure::make_log_structure(1.0e3, 1.0e8, 100);
        let groups = photoelectron_groups(&gs, &shells);
        assert_eq!(groups.len(), gs.n_groups());

        for (g, list) in groups.iter().enumerate() {
            let (lo, hi) = (gs.bounds_ev[g + 1], gs.bounds_ev[g]);
            let mid = gs.midpoint_energy(g);
            let total: f64 = list.iter().map(|(_, share)| share).sum();
            if hi <= 1.0e4 {
                assert!(list.is_empty(), "group {g} below every edge: {list:?}");
                continue;
            }
            assert!(
                (total - 1.0).abs() < 1e-12,
                "group {g} shares sum to {total}"
            );
            for &(energy, _) in list {
                assert!(
                    energy > 0.0 && energy < hi,
                    "group {g}: electron at {energy} eV"
                );
            }
            if lo >= 7.0e4 {
                // Clear of both edges: K takes 4/5 and its electron is 70 keV
                // down, L takes 1/5 and its electron 10 keV down.
                assert_eq!(list.len(), 2);
                assert!((list[0].1 - 0.8).abs() < 1e-9, "K share {}", list[0].1);
                assert!((list[0].0 - (mid - 7.0e4)).abs() < 0.02 * mid, "K electron");
                assert!((list[1].0 - (mid - 1.0e4)).abs() < 0.02 * mid, "L electron");
            } else if hi <= 7.0e4 && lo >= 1.0e4 {
                // Between the edges only L absorbs.
                assert_eq!(list.len(), 1, "group {g}: K absorbing below its edge");
                assert!((list[0].0 - (mid - 1.0e4)).abs() < 0.02 * mid, "L electron");
            }
        }
    }

    /// The evaluated tungsten file carries its subshells: the K edge at
    /// 69.5 keV, K taking about four fifths of the absorptions above it, and the
    /// subshells adding up to the total photoionization (MT522).
    #[test]
    fn tungsten_subshells_are_read_from_the_evaluation_if_present() {
        let zip =
            std::path::PathBuf::from("../data/reference/endf/jendl-5/photo/photo_074-W-0_7400.zip");
        if !zip.exists() {
            return;
        }
        let text = read_dat_from_zip(&zip).expect("tungsten photo-atomic file");
        let sections = parse_mf23_photon_sections(&text);
        let k = sections
            .subshells
            .iter()
            .max_by(|a, b| a.binding_ev.total_cmp(&b.binding_ev))
            .expect("subshell sections");
        assert!(
            (k.binding_ev - 69_529.0).abs() < 50.0,
            "K edge {}",
            k.binding_ev
        );
        assert_eq!(k.at(6.9e4), 0.0, "K shell absorbing below its edge");
        for e_ev in [2.0e4, 1.0e5, 3.0e5, 1.0e6] {
            let sum: f64 = sections.subshells.iter().map(|s| s.at(e_ev)).sum();
            let total = sections.photoelectric_barn.at(e_ev);
            assert!(
                (sum / total - 1.0).abs() < 0.01,
                "subshells sum to {sum} barn at {e_ev} eV, MT522 is {total}"
            );
        }
        let share = k.at(1.0e5) / sections.photoelectric_barn.at(1.0e5);
        assert!((0.75..0.90).contains(&share), "K share at 100 keV: {share}");
    }

    #[test]
    fn weight_fraction_mixing_is_linear() {
        // Two synthetic elements with flat barn tables mix linearly by weight
        // fraction after the barn -> cm^2/g conversion (gate 2: weight-fraction).
        let gs = GroupStructure::make_log_structure(1.0e3, 1.0e8, 5);
        let tab_a = vec![(1.0e3, 2.0), (1.0e8, 2.0)]; // 2 barn flat
        let tab_b = vec![(1.0e3, 4.0), (1.0e8, 4.0)]; // 4 barn flat
        let weight_fracs = [0.3_f64, 0.7];
        let masses = [27.0_f64, 28.0];
        let mixed = collapse_macroscopic_weight(
            &gs,
            &[
                XsTable::lin_lin(tab_a.clone()),
                XsTable::lin_lin(tab_b.clone()),
            ],
            &weight_fracs,
            &masses,
        );
        use crate::endf6::barn_to_cm2_g;
        let expected = 0.3 * barn_to_cm2_g(2.0, 27.0) + 0.7 * barn_to_cm2_g(4.0, 28.0);
        for v in mixed {
            assert!(
                (v - expected).abs() / expected < 1e-6,
                "mixed={v} expected={expected}"
            );
        }
    }

    /// A macroscopic mass cross section must be built from **weight** fractions,
    /// because `barn_to_cm2_g` already carries the per-nuclide `N_A / A`.
    ///
    /// Worked in physical units so the failure mode is legible: water at 1 MeV,
    /// where hydrogen is 2/3 of the atoms but only 11% of the mass. Feeding
    /// atom fractions — which is what the photon and hadron blocks used to do —
    /// over-weights hydrogen by `A_bar / A_H` ~ 6 and lands ~1.5x high, matching
    /// the 1.47x measured against NIST before the fix.
    #[test]
    fn macroscopic_mixing_uses_weight_fractions_not_atom_fractions() {
        use crate::endf6::barn_to_cm2_g;

        // Water at 1 MeV: sigma chosen so barn_to_cm2_g reproduces the NIST
        // elemental mu/rho (H 0.1263, O 0.06372 cm^2/g).
        const A_H: f64 = 1.008;
        const A_O: f64 = 15.999;
        let sigma_h_barn = 0.1263 * A_H / (1.0e-24 * 6.022_140_76e23);
        let sigma_o_barn = 0.06372 * A_O / (1.0e-24 * 6.022_140_76e23);

        let w_h = 2.0 * A_H / (2.0 * A_H + A_O);
        let w_o = 1.0 - w_h;
        let a_h = 2.0 / 3.0;
        let a_o = 1.0 / 3.0;

        let gs = GroupStructure::make_log_structure(1.0e3, 1.0e8, 5);
        let tabs = [
            XsTable::lin_lin(vec![(1.0e3, sigma_h_barn), (1.0e8, sigma_h_barn)]),
            XsTable::lin_lin(vec![(1.0e3, sigma_o_barn), (1.0e8, sigma_o_barn)]),
        ];
        let masses = [A_H, A_O];

        let by_weight = collapse_macroscopic_weight(&gs, &tabs, &[w_h, w_o], &masses);
        for v in &by_weight {
            assert!(
                (v - 0.0707).abs() / 0.0707 < 0.01,
                "weight-fraction mixing should reproduce NIST water mu/rho 0.0707, got {v}"
            );
        }

        // The old convention, kept here only to document how far off it was.
        let by_atom = collapse_macroscopic_weight(&gs, &tabs, &[a_h, a_o], &masses);
        assert!(
            by_atom[0] / by_weight[0] > 1.4,
            "atom-fraction mixing should read ~1.5x high for water; got {:.3}x",
            by_atom[0] / by_weight[0]
        );

        // Linearity of the (correct) form.
        let expected =
            w_h * barn_to_cm2_g(sigma_h_barn, A_H) + w_o * barn_to_cm2_g(sigma_o_barn, A_O);
        for v in by_weight {
            assert!((v - expected).abs() / expected < 1e-6);
        }
    }

    /// Why a pure element cannot reveal the defect, stated as a property of the
    /// *fractions* rather than of the mixing function.
    ///
    /// For a single-constituent material the atom and weight fraction vectors
    /// are both `[1.0]`, so the two conventions are fed identical inputs and
    /// no discrepancy is possible. For a compound they diverge — sharply, when
    /// the constituent masses differ. Al, Si, Fe and W are the entire historical
    /// validation set, which is exactly why the photon and hadron blocks could
    /// mix by the wrong convention undetected.
    #[test]
    fn pure_element_fractions_coincide_but_compound_fractions_do_not() {
        // Atom -> weight fraction for a composition given as (A, atom_fraction).
        let weight_fractions = |comp: &[(f64, f64)]| -> Vec<f64> {
            let a_bar: f64 = comp.iter().map(|(a, f)| a * f).sum();
            comp.iter().map(|(a, f)| f * a / a_bar).collect()
        };

        // Pure element: the two vectors are identical, so no test built only on
        // Al/Si/Fe/W can distinguish the conventions.
        let pure = [(26.982, 1.0)];
        let w_pure = weight_fractions(&pure);
        assert!((w_pure[0] - pure[0].1).abs() < 1e-12);

        // Water: hydrogen is 2/3 of the atoms but ~11% of the mass. Feeding atom
        // fractions to the mass-macroscopic sum over-weights it by A_bar/A_H ~ 6.
        let water = [(1.008, 2.0 / 3.0), (15.999, 1.0 / 3.0)];
        let w_water = weight_fractions(&water);
        assert!(
            (w_water[0] - 0.1119).abs() < 1e-3,
            "expected w_H ~ 0.112, got {}",
            w_water[0]
        );
        let over_weight = water[0].1 / w_water[0];
        assert!(
            over_weight > 5.0,
            "atom-fraction mixing should over-weight hydrogen ~6x in water; got {over_weight:.2}x"
        );
    }
}
