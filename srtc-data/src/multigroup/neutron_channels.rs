//! Neutron-block secondaries from the evaluated reaction channels.
//!
//! The pointwise library already turns every JENDL-5 neutron channel into what
//! it emits (`crate::evaluated::hadronic_projectile_rows`): elastic and the
//! discrete inelastic levels MT51–90 as two-body E′/E ratio spectra with the
//! MF4 angles, and every single-MT channel with MF6 product data — MT16 (n,2n),
//! MT22 (n,nα), MT28 (n,np), MT91 (continuum inelastic), MT5 above 20 MeV —
//! as a multiplicity and an emission spectrum per product. This module
//! collapses those SAME rows onto the group mesh, so the 3D operator and the
//! 1D engine share one definition of a neutron reaction's secondaries.
//!
//! Until 2026-12 the multigroup neutron block did not read them below the MT5
//! range (20 MeV in JENDL-5). Every non-elastic reaction there moved the
//! neutron exactly one group down (≈13% energy loss: E′/E 0.915 at 11.6 MeV in
//! iron, where (n,n′) and (n,2n) put most neutrons at 1–3 MeV), (n,2n) emitted
//! one neutron, (n,p) came from an MT103 "kinematic first cut", and elastic
//! slowing-down crossed one group edge at the mean rate ξ/Δu. Against PHITS
//! (100 MeV neutrons through 10 cm of iron) the scattered neutron flux read
//! 0.34–0.72 by energy band and 0.01 below 100 keV.
//!
//! What this produces is a SHAPE per incident group: per reaction, how many
//! neutrons (or protons) leave in each outgoing group. The magnitudes stay the
//! group cross sections the operator removes with (`HadronGroupXS`), so the
//! particle balance is the one `sigma_total` already carries.

use crate::types::{Mf6LawRow, Mf6SpectrumRow, ProductRow, ReactionRow};

use super::groups::GroupStructure;

/// Incident energies sampled per group, uniform in lethargy (a 1/E weight).
const POINTS_PER_GROUP: usize = 24;

/// Per incident group, the outgoing distribution of one secondary species,
/// per reaction of the channels it covers: `rows[g][g_out]` sums to the mean
/// multiplicity (ν for neutrons from the non-elastic channels, 1 for elastic).
#[derive(Debug, Clone, Default)]
pub struct EmissionShape {
    pub rows: Vec<Vec<f64>>,
}

impl EmissionShape {
    fn new(n_in: usize, n_out: usize) -> Self {
        Self {
            rows: vec![vec![0.0; n_out]; n_in],
        }
    }
    /// Mean multiplicity per reaction in incident group `g`.
    pub fn multiplicity(&self, g: usize) -> f64 {
        self.rows.get(g).map(|r| r.iter().sum()).unwrap_or(0.0)
    }
}

/// The collapsed neutron-block secondaries of one material.
#[derive(Debug, Clone, Default)]
pub struct NeutronChannelShapes {
    /// Incident groups this covers (midpoint at or below the evaluated top).
    pub covered: Vec<bool>,
    /// Elastic: outgoing neutron groups per elastic scatter (rows sum to 1).
    pub elastic: EmissionShape,
    /// Non-elastic, non-capture, MT5 (`_misc`) part: neutrons per reaction of
    /// the whole non-elastic-non-capture rate (weighted by MT5's share).
    pub misc_neutron: EmissionShape,
    /// Non-elastic, non-capture, every other channel: neutrons per reaction.
    pub other_neutron: EmissionShape,
    /// Protons per non-elastic-non-capture reaction (all channels).
    pub proton: EmissionShape,
    /// Photons per non-elastic-non-capture reaction over the photon mesh:
    /// the (n,n′γ) level cascades, the continuum, (n,2n)γ, MT5, … from each
    /// channel's MF6 ZAP=0 ([`photon_channels`]). Empty without photon data.
    pub photon_nonelastic: EmissionShape,
    /// Photons per radiative capture (MF6 MT102 ZAP=0).
    pub photon_capture: EmissionShape,
}

/// One neutron reaction channel's prompt photons, mixed over the material's
/// nuclides: on a log grid of incident energies, photons per reaction of the
/// CHANNEL in each photon group (`(E_MeV, per_group)`).
#[derive(Debug, Clone)]
pub struct PhotonChannel {
    pub channel: String,
    pub grid: Vec<(f64, Vec<f64>)>,
}

impl PhotonChannel {
    fn at(&self, e_mev: f64) -> Option<Vec<f64>> {
        let g = &self.grid;
        if g.is_empty() || e_mev < g[0].0 * 0.999 {
            return None;
        }
        let k = g.partition_point(|(e, _)| *e <= e_mev);
        if k >= g.len() {
            return Some(g[g.len() - 1].1.clone());
        }
        if k == 0 {
            return Some(g[0].1.clone());
        }
        let (e0, e1) = (g[k - 1].0, g[k].0);
        let f = ((e_mev / e0).ln() / (e1 / e0).ln()).clamp(0.0, 1.0);
        Some(
            g[k - 1]
                .1
                .iter()
                .zip(&g[k].1)
                .map(|(a, b)| (1.0 - f) * a + f * b)
                .collect(),
        )
    }
}

/// The summary MT whose cross section carries a level-resolved partial's
/// reactions when the file has both (`evaluated::redundant_mf3_section`).
fn photon_channel_mt(mt: u32, present: &std::collections::BTreeSet<u32>) -> u32 {
    let summary = match mt {
        600..=649 => 103,
        650..=699 => 104,
        700..=749 => 105,
        750..=799 => 106,
        800..=849 => 107,
        _ => return mt,
    };
    if present.contains(&summary) {
        summary
    } else {
        mt
    }
}

/// Prompt photons of every neutron channel of a material, from each
/// nuclide's MF6 ZAP=0 (JENDL-5 carries them per MT: MT51–90 level cascades,
/// MT91, MT16, MT22, MT28, MT102, MT5, the (n,p) levels …), σ-weighted over
/// the nuclides behind the channel. LAW=1 discrete lines stay lines; the
/// continuum is integrated over the photon groups. Until 2026-12 the
/// multigroup operator read MT5's alone (≥ 20 MeV in JENDL-5) and put every
/// capture's cascade in one 7 MeV line: below 20 MeV a neutron made almost
/// no photons (0.0006 b·γ at 11.6 MeV in iron), and the photon field behind
/// 10 cm of iron read 0.16 of PHITS.
pub fn photon_channels(
    catalog: &crate::endf_catalog::EndfCatalog,
    fractions: &[&crate::types::ElementFraction],
    label: &str,
    gs_g: &GroupStructure,
) -> anyhow::Result<Vec<PhotonChannel>> {
    use crate::endf6::{energy_ev_to_mev, parse_mf3_sections, read_dat_from_zip};
    use crate::endf_mf6::{parse_mf6_spectra, parse_mf6_yields};
    use std::collections::{BTreeMap, BTreeSet};

    struct Part {
        atoms: f64,
        sigma: Vec<(f64, f64)>,
        yield_curve: Vec<(f64, f64)>,
        /// (incident MeV, per-group photon share, unit total)
        tables: Vec<(f64, Vec<f64>)>,
    }
    let n_g = gs_g.n_groups();
    let edges_g: Vec<f64> = gs_g.bounds_ev.iter().map(|e| e / 1.0e6).collect();
    let folder = crate::endf_catalog::projectile_folder("neutron")
        .ok_or_else(|| anyhow::anyhow!("neutron folder"))?;
    let mut by_channel: BTreeMap<String, (Vec<Part>, Vec<(f64, Vec<(f64, f64)>)>)> =
        BTreeMap::new();
    for element in fractions {
        if element.atom_fraction <= 0.0 {
            continue;
        }
        let Ok(shares) = catalog.resolve_element(folder, element.z) else {
            continue;
        };
        for share in shares {
            let text = read_dat_from_zip(&share.path)?;
            let atoms = element.atom_fraction * share.atom_share;
            let awr = share.mass / 1.008_664_915_88;
            let sections = parse_mf3_sections(&text);
            let present: BTreeSet<u32> = sections.iter().map(|s| s.mt).collect();
            for section in &sections {
                let mt = section.mt;
                if matches!(mt, 1 | 2 | 3 | 4 | 101 | 203..=207) {
                    continue;
                }
                let channel =
                    crate::tendl::mt_to_channel("neutron", label, photon_channel_mt(mt, &present));
                let sigma: Vec<(f64, f64)> = section
                    .points
                    .iter()
                    .map(|&(e, s)| (energy_ev_to_mev(e), s))
                    .filter(|&(e, _)| e > 0.0)
                    .collect();
                let entry = by_channel
                    .entry(channel)
                    .or_insert_with(|| (Vec::new(), Vec::new()));
                // Every nuclide-MT behind the channel weights its σ, whether or
                // not it has photon data (one without emits none).
                entry.1.push((atoms, sigma.clone()));
                let Some(y) = parse_mf6_yields(&text, mt).into_iter().find(|y| y.zap == 0) else {
                    continue;
                };
                let spectra = parse_mf6_spectra(&text, mt, &[0]);
                let Some(ps) = spectra.into_iter().find(|p| p.zap == 0) else {
                    continue;
                };
                let tables: Vec<(f64, Vec<f64>)> = ps
                    .incident
                    .iter()
                    .filter_map(|inc| {
                        let mut v = vec![0.0; n_g];
                        let mut total = 0.0;
                        for &(e_ev, w) in &inc.discrete {
                            if w <= 0.0 {
                                continue;
                            }
                            total += w;
                            // ENDF-6 flags a PRIMARY photon (its energy moves
                            // with the incident neutron's) by a negative E′:
                            // Eγ = |E′| + A/(A+1)·E. Fe-56 capture is mostly
                            // primaries; read as given they fell off the mesh
                            // and the cascade carried 2.8 MeV instead of 7.6.
                            let e_gamma = if e_ev < 0.0 {
                                -e_ev + awr / (awr + 1.0) * inc.incident_ev
                            } else {
                                e_ev
                            };
                            if let Some(g) = gs_g.group_index(e_gamma) {
                                v[g] += w;
                            }
                        }
                        let cont: Vec<(f64, f64)> = inc
                            .secondary
                            .iter()
                            .map(|&(e, d)| (e / 1.0e6, d * 1.0e6))
                            .collect();
                        let area: f64 = cont
                            .windows(2)
                            .map(|w| 0.5 * (w[0].1 + w[1].1) * (w[1].0 - w[0].0))
                            .sum();
                        if area > 0.0 && area.is_finite() {
                            total += area;
                            for (a, b) in v.iter_mut().zip(bin_density(&cont, 1.0, &edges_g)) {
                                *a += b * area;
                            }
                        }
                        (total > 0.0).then(|| {
                            (
                                inc.incident_ev / 1.0e6,
                                v.into_iter().map(|x| x / total).collect(),
                            )
                        })
                    })
                    .collect();
                if tables.is_empty() {
                    continue;
                }
                entry.0.push(Part {
                    atoms,
                    sigma,
                    yield_curve: y
                        .yield_pairs
                        .iter()
                        .map(|&(e, v)| (energy_ev_to_mev(e), v))
                        .filter(|&(e, _)| e > 0.0)
                        .collect(),
                    tables,
                });
            }
        }
    }
    let mut out = Vec::new();
    for (channel, (parts, all_sigma)) in by_channel {
        if parts.is_empty() {
            continue;
        }
        // Log grid, 40 per decade, from the lowest σ point to the highest.
        let lo = all_sigma
            .iter()
            .filter_map(|(_, s)| s.iter().find(|p| p.1 > 0.0).map(|p| p.0))
            .fold(f64::INFINITY, f64::min)
            .max(1.0e-3);
        let hi = all_sigma
            .iter()
            .filter_map(|(_, s)| s.last().map(|p| p.0))
            .fold(0.0_f64, f64::max);
        if !(hi > lo) {
            continue;
        }
        let n = ((hi / lo).log10() * 40.0).ceil().max(1.0) as usize;
        let mut grid = Vec::with_capacity(n + 1);
        for i in 0..=n {
            let e = lo * (hi / lo).powf(i as f64 / n as f64);
            let den: f64 = all_sigma
                .iter()
                .map(|(a, s)| a * interp_in_range(s, e))
                .sum();
            if den <= 0.0 {
                continue;
            }
            let mut v = vec![0.0; n_g];
            for p in &parts {
                let w = p.atoms
                    * interp_in_range(&p.sigma, e)
                    * interp_clamped(&p.yield_curve, e).max(0.0);
                if w <= 0.0 {
                    continue;
                }
                // Nearest tabulated incident energy: γ lines do not move with E.
                let t = p
                    .tables
                    .iter()
                    .min_by(|a, b| {
                        (a.0.ln() - e.ln())
                            .abs()
                            .total_cmp(&(b.0.ln() - e.ln()).abs())
                    })
                    .expect("non-empty");
                for (x, f) in v.iter_mut().zip(&t.1) {
                    *x += w * f;
                }
            }
            grid.push((e, v.into_iter().map(|x| x / den).collect()));
        }
        out.push(PhotonChannel { channel, grid });
    }
    Ok(out)
}

/// Unit-area piecewise-linear density integrated over each `[lo, hi)` bin of
/// `edges_desc` (descending, as `GroupStructure::bounds_ev`, here in MeV).
/// Mass outside the mesh is dropped (it has no group).
fn bin_density(points: &[(f64, f64)], scale: f64, edges_desc: &[f64]) -> Vec<f64> {
    let n = edges_desc.len().saturating_sub(1);
    let mut out = vec![0.0; n];
    if points.len() < 2 || n == 0 {
        return out;
    }
    let area: f64 = points
        .windows(2)
        .map(|w| 0.5 * (w[0].1 + w[1].1) * (w[1].0 - w[0].0))
        .sum();
    if !(area > 0.0 && area.is_finite()) {
        return out;
    }
    // Integral of the density from points[0].0 to x (exact for linear pieces).
    for w in points.windows(2) {
        let (x0, y0) = (w[0].0 * scale, w[0].1 / scale);
        let (x1, y1) = (w[1].0 * scale, w[1].1 / scale);
        if x1 <= x0 {
            continue;
        }
        let slope = (y1 - y0) / (x1 - x0);
        let integral = |a: f64, b: f64| -> f64 {
            // ∫_a^b y0 + slope (x − x0) dx
            let fa = y0 * (a - x0) + 0.5 * slope * (a - x0) * (a - x0);
            let fb = y0 * (b - x0) + 0.5 * slope * (b - x0) * (b - x0);
            fb - fa
        };
        for g in 0..n {
            let hi = edges_desc[g];
            let lo = edges_desc[g + 1];
            let a = lo.max(x0);
            let b = hi.min(x1);
            if b > a {
                out[g] += integral(a, b).max(0.0) / area;
            }
        }
    }
    out
}

/// A channel's emission spectra for one product: per tabulated incident
/// energy, the density table; `ratio` when `secondary_mev` is E′/E.
struct ProductSpectra {
    ratio: bool,
    tables: Vec<(f64, Vec<(f64, f64)>)>,
}

impl ProductSpectra {
    fn from_rows(rows: &[&Mf6SpectrumRow], ratio: bool) -> Option<Self> {
        let mut tables: Vec<(f64, Vec<(f64, f64)>)> = Vec::new();
        for r in rows {
            match tables
                .iter_mut()
                .find(|(e, _)| (*e - r.incident_mev).abs() < 1e-12)
            {
                Some((_, pts)) => pts.push((r.secondary_mev, r.density)),
                None => tables.push((r.incident_mev, vec![(r.secondary_mev, r.density)])),
            }
        }
        for (_, pts) in tables.iter_mut() {
            pts.sort_by(|a, b| a.0.total_cmp(&b.0));
        }
        tables.sort_by(|a, b| a.0.total_cmp(&b.0));
        (!tables.is_empty()).then_some(Self { ratio, tables })
    }

    /// Outgoing-group fractions at incident `e_mev` (unit area over all E′,
    /// mass off the mesh dropped). Absolute spectra: corresponding-point
    /// interpolation between the bracketing tables (below). Ratio spectra:
    /// the nearest table (they vary slowly in E′/E) scaled to `e_mev`.
    fn fractions(&self, e_mev: f64, edges_desc: &[f64]) -> Vec<f64> {
        let t = &self.tables;
        if self.ratio {
            let i = t
                .iter()
                .enumerate()
                .min_by(|a, b| {
                    (a.1 .0.ln() - e_mev.ln())
                        .abs()
                        .total_cmp(&(b.1 .0.ln() - e_mev.ln()).abs())
                })
                .map(|(i, _)| i)
                .unwrap_or(0);
            return bin_density(&t[i].1, e_mev, edges_desc);
        }
        // Corresponding-point interpolation: each bracketing table's E′ axis
        // is scaled to the incident energy (E′ ∝ E), then the two are mixed
        // linearly in log E. Clamping to the nearest table in ABSOLUTE E′
        // instead upscattered: below a channel's first tabulated energy it
        // emitted that table's (higher) E′ — mean E′/E read 1.7 at 17 keV in
        // iron.
        let k = t.partition_point(|(e, _)| *e <= e_mev);
        let scaled = |i: usize| bin_density(&t[i].1, e_mev / t[i].0.max(1e-30), edges_desc);
        if k == 0 {
            return scaled(0);
        }
        if k >= t.len() {
            return scaled(t.len() - 1);
        }
        let (e0, e1) = (t[k - 1].0, t[k].0);
        let f = if e1 > e0 && e0 > 0.0 {
            ((e_mev / e0).ln() / (e1 / e0).ln()).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let a = scaled(k - 1);
        let b = scaled(k);
        a.iter()
            .zip(b)
            .map(|(x, y)| (1.0 - f) * x + f * y)
            .collect()
    }
}

/// Linear interpolation, clamped at both ends (the runtime's `interp_curve`).
fn interp_clamped(curve: &[(f64, f64)], x: f64) -> f64 {
    match (curve.first(), curve.last()) {
        (None, _) | (_, None) => 0.0,
        (Some(f), _) if x <= f.0 => f.1,
        (_, Some(l)) if x >= l.0 => l.1,
        _ => {
            let k = curve.partition_point(|p| p.0 <= x);
            let (x0, y0) = curve[k - 1];
            let (x1, y1) = curve[k];
            if x1 > x0 {
                y0 + (y1 - y0) * (x - x0) / (x1 - x0)
            } else {
                y0
            }
        }
    }
}

/// σ(E), zero outside the tabulated range (below threshold, past the top).
fn interp_in_range(curve: &[(f64, f64)], x: f64) -> f64 {
    match (curve.first(), curve.last()) {
        (Some(f), Some(l)) if x >= f.0 && x <= l.0 => interp_clamped(curve, x),
        _ => 0.0,
    }
}

struct ProductData {
    kind: Species,
    /// Absolute multiplicity y(E) when the channel carries one.
    yield_curve: Option<Vec<(f64, f64)>>,
    /// Weight-split share when it does not (the runtime's `split_norm`).
    share: f64,
    spectra: Option<ProductSpectra>,
    energy_fraction: f64,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Species {
    Neutron,
    Proton,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    Elastic,
    Capture,
    Misc,
    Other,
}

struct Channel {
    name: String,
    kind: Kind,
    sigma: Vec<(f64, f64)>,
    products: Vec<ProductData>,
}

fn channel_kind(name: &str) -> Kind {
    if name.ends_with("_elastic") {
        Kind::Elastic
    } else if name.ends_with("_capture") {
        Kind::Capture
    } else if name.ends_with("_misc") {
        Kind::Misc
    } else {
        Kind::Other
    }
}

/// Collapse a material's neutron rows (all of `hadronic_projectile_rows` for
/// `"neutron"`, plus the nominal products of the channels without evaluated
/// ones) onto `gs_n` (neutrons) and `gs_p` (protons). Groups above the
/// evaluated top are left uncovered: the Geant4-table path builds those.
pub fn collapse(
    reactions: &[ReactionRow],
    products: &[ProductRow],
    yields: &[Mf6LawRow],
    spectra: &[Mf6SpectrumRow],
    gs_n: &GroupStructure,
    gs_p: &GroupStructure,
    photons: &[PhotonChannel],
    n_gamma: usize,
) -> NeutronChannelShapes {
    let n_n = gs_n.n_groups();
    let n_p = gs_p.n_groups();
    let edges_n: Vec<f64> = gs_n.bounds_ev.iter().map(|e| e / 1.0e6).collect();
    let edges_p: Vec<f64> = gs_p.bounds_ev.iter().map(|e| e / 1.0e6).collect();
    // The neutron mesh with one more bin from its floor down to zero, to
    // measure what an elastic scatter sends below the mesh.
    let edges_n_to_zero: Vec<f64> = edges_n.iter().copied().chain([0.0]).collect();

    // Channels (skip the Geant4-table ones: above the evaluated top only).
    let mut names: Vec<String> = reactions
        .iter()
        .filter(|r| r.projectile == "neutron" && !r.channel.ends_with("_g4he"))
        .map(|r| r.channel.clone())
        .collect();
    names.sort();
    names.dedup();
    let channels: Vec<Channel> = names
        .iter()
        .map(|name| {
            let mut sigma: Vec<(f64, f64)> = reactions
                .iter()
                .filter(|r| &r.channel == name)
                .map(|r| (r.energy_mev, r.sigma_barn))
                .collect();
            sigma.sort_by(|a, b| a.0.total_cmp(&b.0));
            let kind = channel_kind(name);
            let rows: Vec<&ProductRow> = products.iter().filter(|p| &p.channel == name).collect();
            let yield_of = |product: &str| -> Option<Vec<(f64, f64)>> {
                let mut c: Vec<(f64, f64)> = yields
                    .iter()
                    .filter(|y| &y.channel == name && y.product == product)
                    .map(|y| (y.energy_mev, y.value))
                    .collect();
                c.sort_by(|a, b| a.0.total_cmp(&b.0));
                (!c.is_empty()).then_some(c)
            };
            let split_norm: f64 = rows
                .iter()
                .filter(|p| yield_of(&p.product).is_none())
                .map(|p| p.multiplicity.max(0.0))
                .sum();
            let ratio = name.ends_with("_elastic") || name.ends_with("_inelastic");
            let products = rows
                .iter()
                .filter_map(|p| {
                    let species = match p.product.as_str() {
                        "neutron" => Species::Neutron,
                        "proton" => Species::Proton,
                        _ => return None,
                    };
                    let srows: Vec<&Mf6SpectrumRow> = spectra
                        .iter()
                        .filter(|s| &s.channel == name && s.product == p.product)
                        .collect();
                    let yield_curve = yield_of(&p.product);
                    let share = if yield_curve.is_none() && split_norm > 0.0 {
                        p.multiplicity.max(0.0) / split_norm
                    } else {
                        0.0
                    };
                    Some(ProductData {
                        kind: species,
                        yield_curve,
                        share,
                        spectra: ProductSpectra::from_rows(&srows, ratio),
                        energy_fraction: p.energy_fraction,
                    })
                })
                .collect();
            Channel {
                name: name.clone(),
                kind,
                sigma,
                products,
            }
        })
        .collect();

    let mut out = NeutronChannelShapes {
        covered: vec![false; n_n],
        elastic: EmissionShape::new(n_n, n_n),
        misc_neutron: EmissionShape::new(n_n, n_n),
        other_neutron: EmissionShape::new(n_n, n_n),
        proton: EmissionShape::new(n_n, n_p),
        photon_nonelastic: EmissionShape::new(n_n, n_gamma),
        photon_capture: EmissionShape::new(n_n, n_gamma),
    };
    let photon_of = |name: &str| photons.iter().find(|p| p.channel == name);

    for g in 0..n_n {
        if super::g4_region::above_top(gs_n, g) {
            continue;
        }
        out.covered[g] = true;
        let hi = gs_n.bounds_ev[g] / 1.0e6;
        let lo = (gs_n.bounds_ev[g + 1] / 1.0e6).max(1e-12);
        let mut el_rate = 0.0;
        let mut ne_rate = 0.0; // non-elastic, non-capture
        let mut el = vec![0.0; n_n];
        let mut misc_n = vec![0.0; n_n];
        let mut other_n = vec![0.0; n_n];
        let mut prot = vec![0.0; n_p];
        let mut cap_rate = 0.0;
        let mut gam_ne = vec![0.0; n_gamma];
        let mut gam_cap = vec![0.0; n_gamma];
        for k in 0..POINTS_PER_GROUP {
            let u = (k as f64 + 0.5) / POINTS_PER_GROUP as f64;
            let e = lo * (hi / lo).powf(u);
            for ch in &channels {
                let s = interp_in_range(&ch.sigma, e);
                if s <= 0.0 {
                    continue;
                }
                if let Some(pc) = photon_of(&ch.name).and_then(|pc| pc.at(e)) {
                    let dest = if ch.kind == Kind::Capture {
                        &mut gam_cap
                    } else {
                        &mut gam_ne
                    };
                    for (d, f) in dest.iter_mut().zip(pc) {
                        *d += s * f;
                    }
                }
                match ch.kind {
                    Kind::Capture => {
                        cap_rate += s;
                        continue;
                    }
                    Kind::Elastic => el_rate += s,
                    Kind::Misc | Kind::Other => ne_rate += s,
                }
                for p in &ch.products {
                    let mult = match &p.yield_curve {
                        Some(c) => interp_clamped(c, e).max(0.0),
                        None => p.share,
                    };
                    if mult <= 0.0 {
                        continue;
                    }
                    let (edges, dest): (&[f64], &mut Vec<f64>) = match (p.kind, ch.kind) {
                        (Species::Proton, _) => (&edges_p, &mut prot),
                        (Species::Neutron, Kind::Elastic) => (&edges_n, &mut el),
                        (Species::Neutron, Kind::Misc) => (&edges_n, &mut misc_n),
                        (Species::Neutron, _) => (&edges_n, &mut other_n),
                    };
                    let w = s * mult;
                    // An elastic scatter keeps its neutron. One scattered
                    // below the mesh floor is a thermal neutron still (in a
                    // real medium it is scattered back up), so it stays in
                    // the lowest group. Dropping it made hydrogen's thermal
                    // group lose 12% of its collisions, 9× its capture (#41).
                    if let (Species::Neutron, Kind::Elastic, Some(sp), true) =
                        (p.kind, ch.kind, &p.spectra, n_n > 0)
                    {
                        let f = sp.fractions(e, &edges_n_to_zero);
                        for (d, v) in el.iter_mut().zip(&f) {
                            *d += w * v;
                        }
                        el[n_n - 1] += w * f[n_n];
                        continue;
                    }
                    match &p.spectra {
                        Some(sp) => {
                            for (d, f) in dest.iter_mut().zip(sp.fractions(e, edges)) {
                                *d += w * f;
                            }
                        }
                        None => {
                            // No evaluated spectrum: the runtime's nominal
                            // energy fraction, as a line.
                            let ep = e * p.energy_fraction;
                            if let Some(go) =
                                (0..edges.len() - 1).find(|&i| ep <= edges[i] && ep > edges[i + 1])
                            {
                                dest[go] += w;
                            }
                        }
                    }
                }
            }
        }
        // One neutron in, one out: the row is normalised to its own sum, not to
        // the rate. The thinned ratio spectra integrate to 1 within a few 1e-4,
        // which lost as many thermal neutrons in carbon and oxygen as they
        // capture (1.4x and 1.6x the capture rate).
        let el_sum: f64 = el.iter().sum();
        if el_rate > 0.0 && el_sum > 0.0 {
            out.elastic.rows[g] = el.iter().map(|v| v / el_sum).collect();
        }
        if ne_rate > 0.0 {
            out.misc_neutron.rows[g] = misc_n.iter().map(|v| v / ne_rate).collect();
            out.other_neutron.rows[g] = other_n.iter().map(|v| v / ne_rate).collect();
            out.proton.rows[g] = prot.iter().map(|v| v / ne_rate).collect();
            out.photon_nonelastic.rows[g] = gam_ne.iter().map(|v| v / ne_rate).collect();
        }
        if cap_rate > 0.0 {
            out.photon_capture.rows[g] = gam_cap.iter().map(|v| v / cap_rate).collect();
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bin_density_conserves_area_inside_the_mesh() {
        // Triangle on [0, 2] MeV peaking at 1; mesh 3 → 1 → 0.5 → 0.1 MeV.
        let pts = [(0.0, 0.0), (1.0, 1.0), (2.0, 0.0)];
        let edges = [3.0, 1.0, 0.5, 0.1];
        let f = bin_density(&pts, 1.0, &edges);
        assert!((f[0] - 0.5).abs() < 1e-12, "{f:?}");
        assert!((f[1] - 0.375).abs() < 1e-12, "{f:?}");
        assert!((f[2] - (0.125 - 0.005)).abs() < 1e-12, "{f:?}");
    }

    #[test]
    fn ratio_scaling_maps_x_to_energy() {
        // Uniform E′/E on [0.5, 1] at E = 2 MeV: E′ uniform on [1, 2].
        let pts = [(0.5, 2.0), (1.0, 2.0)];
        let edges = [2.0, 1.5, 1.0];
        let f = bin_density(&pts, 2.0, &edges);
        assert!(
            (f[0] - 0.5).abs() < 1e-12 && (f[1] - 0.5).abs() < 1e-12,
            "{f:?}"
        );
    }

    // ----------------------------------------------------------------------
    // Natural iron against the physics the evaluation must reproduce. These
    // need the raw JENDL-5 neutron store (`data/reference/endf/jendl-5/n`)
    // and are skipped, loudly, without it.

    fn repo() -> &'static std::path::Path {
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .expect("workspace root")
    }

    /// The production photon mesh: 200 log groups, 1 keV – 2 GeV.
    fn photon_mesh() -> GroupStructure {
        GroupStructure::make_log_structure(1.0e3, 2.0e9, 200)
    }

    /// The production neutron mesh (thermal – 2 GeV).
    fn mesh() -> GroupStructure {
        GroupStructure {
            bounds_ev: crate::multigroup::energy_spec::default_neutron_bounds_mev()
                .iter()
                .map(|e| e * 1.0e6)
                .collect(),
        }
    }

    /// The production proton mesh: 100 log groups, 1 keV – 2 GeV.
    fn proton_mesh() -> GroupStructure {
        GroupStructure::make_log_structure(1.0e3, 2.0e9, 100)
    }

    fn iron_shapes() -> Option<(GroupStructure, NeutronChannelShapes)> {
        element_shapes(271, "Iron", "Fe", 26, 55.845, 7.874)
    }

    /// The collapsed neutron channels of one element, from the JENDL-5 store.
    fn element_shapes(
        id: usize,
        name: &str,
        symbol: &str,
        z: usize,
        atomic_mass: f64,
        density: f64,
    ) -> Option<(GroupStructure, NeutronChannelShapes)> {
        use crate::endf_catalog::{EndfCatalog, LibrarySelection};
        if !repo().join("data/reference/endf/jendl-5/n").is_dir() {
            eprintln!("no JENDL-5 neutron store on disk; skipping");
            return None;
        }
        let catalog = EndfCatalog::for_selection(repo(), LibrarySelection::Jendl5);
        let material = crate::types::CompendiumMaterial {
            id: id as _,
            name: name.into(),
            slug: name.to_lowercase(),
            density_g_cm3: density,
            atomic_mass_g_mol: atomic_mass,
            effective_z: z as f64,
            aliases: String::new(),
        };
        let fe = crate::types::ElementFraction {
            material_id: id as _,
            element: symbol.to_string(),
            z: z as _,
            weight_fraction: 1.0,
            atom_fraction: 1.0,
            atom_density_atoms_b_cm: 0.0,
        };
        let label = symbol.to_lowercase();
        let he = crate::hadron_he::HadronHe::load(repo()).expect("hadron_he tables");
        let r = crate::evaluated::hadronic_projectile_rows(
            &catalog,
            &material,
            &[&fe],
            &label,
            "neutron",
            &he,
        )
        .expect("neutron rows");
        let mut reactions = r.evaluated_reactions;
        reactions.extend(r.high_energy_reactions);
        let mut products = r.products;
        products.extend(
            crate::synthesize::default_products_for_channels(&reactions)
                .into_iter()
                .filter(|row| !r.evaluated_channels.contains(&row.channel)),
        );
        let gs = mesh();
        let gs_g = photon_mesh();
        let photons = photon_channels(&catalog, &[&fe], &label, &gs_g).expect("photon channels");
        let gs_p = proton_mesh();
        let shapes = collapse(
            &reactions,
            &products,
            &r.yields,
            &r.spectra,
            &gs,
            &gs_p,
            &photons,
            gs_g.n_groups(),
        );
        Some((gs, shapes))
    }

    fn mean_out_mev(gs: &GroupStructure, row: &[f64]) -> f64 {
        let n: f64 = row.iter().sum();
        row.iter()
            .enumerate()
            .map(|(g, w)| w * gs.midpoint_energy(g) / 1.0e6)
            .sum::<f64>()
            / n.max(1e-300)
    }

    fn group_at(gs: &GroupStructure, e_mev: f64) -> usize {
        gs.group_index(e_mev * 1.0e6).expect("on the mesh")
    }

    /// No reaction of a neutron below 20 MeV on iron emits neutrons that are,
    /// on average, faster than it was: every channel there is endothermic or
    /// elastic for neutrons. (The first version of this collapse clamped a
    /// channel's lowest tabulated spectrum in absolute E′ and read mean E′/E
    /// 1.7 at 17 keV.) Upper edge of the incident group, so a same-group
    /// elastic scatter cannot trip it.
    #[test]
    fn iron_neutrons_never_upscatter_on_average() {
        let Some((gs, sh)) = iron_shapes() else {
            return;
        };
        for g in 0..gs.n_groups() {
            let e_mid = gs.midpoint_energy(g) / 1.0e6;
            if !sh.covered[g] || !(2.0e-3..=20.0).contains(&e_mid) {
                continue;
            }
            let top = gs.bounds_ev[g] / 1.0e6;
            for (what, row) in [
                ("elastic", &sh.elastic.rows[g]),
                ("non-elastic", &sh.other_neutron.rows[g]),
            ] {
                if row.iter().sum::<f64>() <= 0.0 {
                    continue;
                }
                let m = mean_out_mev(&gs, row);
                assert!(
                    m <= top * 1.001,
                    "{what} at {e_mid:.4} MeV: mean E' {m:.4} MeV above the group top {top:.4}"
                );
            }
        }
    }

    /// Elastic scattering on iron keeps the neutron (one out per scatter) and
    /// loses at most 1 − α = 6.9% of its energy (A = 55.4); the mean loss for
    /// isotropic CM scattering is half that, less when the evaluation is
    /// forward-peaked. Group-averaged, E′/E must sit in [0.90, 1.0].
    #[test]
    fn iron_elastic_is_two_body() {
        let Some((gs, sh)) = iron_shapes() else {
            return;
        };
        for e in [0.01, 0.1, 1.0, 5.0, 14.0] {
            let g = group_at(&gs, e);
            let row = &sh.elastic.rows[g];
            let n: f64 = row.iter().sum();
            assert!(
                (n - 1.0).abs() < 0.01,
                "elastic at {e} MeV keeps {n} neutrons"
            );
            let ratio = mean_out_mev(&gs, row) / (gs.midpoint_energy(g) / 1.0e6);
            assert!(
                (0.90..=1.0).contains(&ratio),
                "elastic mean E'/E {ratio:.3} at {e} MeV"
            );
        }
    }

    /// An elastic scatter keeps its neutron in every group, the thermal one
    /// included. Hydrogen sends E′ anywhere in [0, E], so a tenth of its
    /// thermal-group scatters land below the 1e-5 eV mesh floor; they used to
    /// be dropped, which read as 9× hydrogen's thermal capture (#41).
    #[test]
    fn hydrogen_elastic_keeps_its_neutron_at_thermal_energies() {
        let Some((gs, sh)) = element_shapes(353, "Hydrogen", "H", 1, 1.007975, 8.3748e-5) else {
            return;
        };
        let thermal = gs.n_groups() - 1;
        for g in [
            thermal,
            thermal - 1,
            group_at(&gs, 1.0e-6),
            group_at(&gs, 1.0),
        ] {
            let row = &sh.elastic.rows[g];
            let n: f64 = row.iter().sum();
            assert!(
                (n - 1.0).abs() < 1.0e-6,
                "hydrogen elastic in group {g} keeps {n} neutrons"
            );
        }
        // Every thermal-group scatter stays in the thermal group.
        let stay = sh.elastic.rows[thermal][thermal];
        assert!((stay - 1.0).abs() < 1.0e-6, "thermal in-group share {stay}");
    }

    /// 14 MeV neutrons on iron: the non-elastic channels are (n,n′) to the
    /// discrete levels and the continuum, (n,2n), (n,p), (n,np), (n,α).
    /// What leaves is an evaporation-dominated spectrum — the mean emitted
    /// neutron energy is a few MeV (JENDL-5 / ENDF-B iron at 14 MeV: ≈ 2–4
    /// MeV), not a 13% step down — and (n,2n) at ≈0.4 b of ≈1.4 b non-elastic
    /// lifts ν above 1 while (n,p)/(n,α) take some reactions to zero
    /// neutrons. Until 2026-12 the multigroup operator emitted ONE neutron one
    /// group down (mean E′ 12 MeV) for every one of these reactions.
    #[test]
    fn iron_14_mev_nonelastic_emits_an_evaporation_spectrum() {
        let Some((gs, sh)) = iron_shapes() else {
            return;
        };
        let g = group_at(&gs, 14.0);
        let row: Vec<f64> = sh.other_neutron.rows[g]
            .iter()
            .zip(&sh.misc_neutron.rows[g])
            .map(|(a, b)| a + b)
            .collect();
        let nu: f64 = row.iter().sum();
        let mean = mean_out_mev(&gs, &row);
        assert!(
            (1.05..=1.6).contains(&nu),
            "neutrons per non-elastic reaction {nu:.3}"
        );
        assert!(
            (1.5..=4.5).contains(&mean),
            "mean emitted neutron energy {mean:.2} MeV"
        );
        let protons = sh.proton.multiplicity(g);
        assert!(
            (0.02..=0.5).contains(&protons),
            "protons per non-elastic reaction {protons:.3}"
        );
    }

    /// Prompt photons of 14 MeV neutrons on iron: the level cascades of
    /// (n,n′), (n,2n), (n,p) … nearly all pass through Fe-56's first excited
    /// state, so the 0.847 MeV line is the strongest single feature, and a
    /// non-elastic reaction emits a couple of photons (ENDF/B and JENDL-5
    /// iron: γ production ≈ 2.5–3 b at 14 MeV over ≈ 1.4 b non-elastic). Until
    /// 2026-12 the operator emitted none below 20 MeV, and the MF6 parser read
    /// a lone LAW=1 discrete line as a zero-area continuum point.
    #[test]
    fn iron_14_mev_photons_carry_the_847_kev_line() {
        let Some((gs, sh)) = iron_shapes() else {
            return;
        };
        let gs_g = photon_mesh();
        let row = &sh.photon_nonelastic.rows[group_at(&gs, 14.0)];
        let n: f64 = row.iter().sum();
        assert!(
            (1.0..=4.0).contains(&n),
            "photons per non-elastic reaction {n:.3}"
        );
        let g_line = gs_g.group_index(0.8468e6).expect("on the photon mesh");
        let line = row[g_line];
        let strongest = (0..row.len())
            .max_by(|&a, &b| row[a].total_cmp(&row[b]))
            .unwrap();
        assert!(line >= 0.2, "0.847 MeV line {line:.3} photons per reaction");
        assert_eq!(
            strongest, g_line,
            "the 0.847 MeV line is not the strongest photon group"
        );
    }

    /// A capture's cascade carries the neutron separation energy plus the
    /// neutron's own (Fe-56 7.65 MeV, Fe-54 9.30, Fe-57 10.04; natural iron
    /// ≈ 7.8 at thermal, weighted by capture). The operator used one 7 MeV
    /// photon per capture.
    #[test]
    fn iron_capture_cascade_carries_the_separation_energy() {
        let Some((gs, sh)) = iron_shapes() else {
            return;
        };
        let gs_g = photon_mesh();
        for e in [0.01, 0.1] {
            let row = &sh.photon_capture.rows[group_at(&gs, e)];
            let n: f64 = row.iter().sum();
            let energy: f64 = row
                .iter()
                .enumerate()
                .map(|(g, w)| w * gs_g.midpoint_energy(g) / 1.0e6)
                .sum();
            assert!(
                (1.5..=6.0).contains(&n),
                "photons per capture {n:.2} at {e} MeV"
            );
            assert!(
                (6.5..=10.5).contains(&energy),
                "cascade energy {energy:.2} MeV per capture at {e} MeV"
            );
        }
    }

    /// Iron's resolved resonance range, self-shielded: with the material's
    /// own narrow-resonance flux 1/(E·Σ_t) a group average is close to the
    /// harmonic mean of σ_t over the group, so the deep Fe-56 window at
    /// 24 keV (σ_t ≈ 0.5 b) makes its groups transparent, while on the fine
    /// neutron mesh the 27.7 keV resonance is resolved by its own groups. The
    /// 32-point 1/E collapse on the proton mesh read 27.8 b for one group
    /// spanning both, and the 1–100 keV flux behind 10 cm of iron 2.3× PHITS.
    #[test]
    fn iron_resonance_groups_are_self_shielded() {
        use crate::endf_catalog::{EndfCatalog, LibrarySelection};
        if !repo().join("data/reference/endf/jendl-5/n").is_dir() {
            eprintln!("no JENDL-5 neutron store on disk; skipping");
            return;
        }
        let catalog = EndfCatalog::for_selection(repo(), LibrarySelection::Jendl5);
        let fe = crate::types::ElementFraction {
            material_id: 271,
            element: "Fe".to_string(),
            z: 26,
            weight_fraction: 1.0,
            atom_fraction: 1.0,
            atom_density_atoms_b_cm: 0.0,
        };
        let gs = mesh();
        let xs =
            crate::multigroup::mixing::neutron_group_xs(&catalog, &[&fe], &gs).expect("iron xs");
        let to_barn = 55.845 / 0.602_214_076;
        let st = |g: usize| (xs.elastic[g] + xs.inelastic[g]) * to_barn;
        // The window's minimum, between the 22.8 and 27.7 keV resonances.
        for e in [0.0235, 0.0245] {
            let g = group_at(&gs, e);
            assert!(st(g) < 3.0, "window group at {e} MeV: σ_t {:.2} b", st(g));
        }
        let peak = group_at(&gs, 0.0277);
        assert!(
            st(peak) > 20.0,
            "27.7 keV resonance group σ_t {:.2} b (not resolved?)",
            st(peak)
        );
    }
}
