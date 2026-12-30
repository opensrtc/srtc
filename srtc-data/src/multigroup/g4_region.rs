//! The multigroup hadron blocks above the evaluated top (200 MeV in JENDL-5),
//! from the Geant4 tables (`crate::hadron_he`), the same source the 1D library
//! uses there.
//!
//! Until 2026-12 the multigroup build had its own treatment above the cap:
//! every MF3 cross section held flat at its 200 MeV value, the (p,xn) yield
//! grown linearly with energy up to A/4 (a PHITS-calibrated law), 15% of the
//! extra neutrons spread log-uniformly as a "hard cascade", and the γ / n→n /
//! n→p yields clamped at the cap. Light ions already read these tables. Now
//! every production table and the non-elastic cross section above the top come
//! from them: σ_inel per element, and per inelastic reaction the multiplicity
//! and dN/dE′ of each product, mixed per reaction by `HadronHe::material_rows`.
//!
//! Each product leaves at the mean cosine Geant4 gives products of its energy
//! (`cosines.csv`). Until 2026-12-30 the tables had none and every product kept
//! the angle the evaluation's top (200 MeV) row gave its energy: a 100 MeV
//! proton from a 1 GeV one left nearly straight ahead, where the mean cosine is
//! 0.46 (issue #44).

use crate::hadron_he::{MaterialRows, EVALUATED_TOP_MEV};
use crate::multigroup::GroupStructure;

/// Top of the evaluated data [eV]: groups whose midpoint lies above it are the
/// Geant4 region.
pub const TOP_EV: f64 = EVALUATED_TOP_MEV * 1.0e6;

/// True for an incident group in the Geant4 region.
pub fn above_top(gs: &GroupStructure, g: usize) -> bool {
    gs.midpoint_energy(g) > TOP_EV
}

/// Inelastic cross section [barn per atom of the mixture] at `e_mev`, from the
/// material rows (log-E interpolation), 0 outside them.
pub fn sigma_barn(rows: &MaterialRows, e_mev: f64) -> f64 {
    let mut pts: Vec<(f64, f64)> = rows
        .reactions
        .iter()
        .filter(|r| r.energy_mev > EVALUATED_TOP_MEV)
        .map(|r| (r.energy_mev, r.sigma_barn))
        .collect();
    pts.sort_by(|a, b| a.0.total_cmp(&b.0));
    interp_log_e(&pts, e_mev)
}

fn interp_log_e(pts: &[(f64, f64)], e: f64) -> f64 {
    match pts {
        [] => 0.0,
        _ if e <= pts[0].0 => pts[0].1,
        _ if e >= pts[pts.len() - 1].0 => pts[pts.len() - 1].1,
        _ => {
            let i = pts.partition_point(|p| p.0 < e);
            let ((x0, y0), (x1, y1)) = (pts[i - 1], pts[i]);
            y0 + (y1 - y0) * (e / x0).ln() / (x1 / x0).ln()
        }
    }
}

/// What one incident group makes of one product, per inelastic reaction.
#[derive(Debug, Clone)]
pub struct Production {
    pub multiplicity: f64,
    /// Emission over the output groups, normalized to 1.
    pub emission: Vec<f64>,
    /// Mean cosine to the incident particle, per output group.
    pub mu_bar: Vec<f64>,
}

/// Per incident group of `gs_in` in the Geant4 region, the product `tag`'s
/// production over `gs_out`, or `None` (below the top, or no such product).
///
/// The spectra are dN/dE′ on 10 bins per decade from 0.1 MeV, each row's
/// `secondary_mev` the bin's geometric midpoint; a bin is spread over the
/// output groups it overlaps, capped at the incident energy. Emission below
/// the output mesh's floor is dropped, and the multiplicity reduced to what is
/// kept, as the light-ion builder always did.
pub fn production(
    rows: &MaterialRows,
    tag: &str,
    gs_in: &GroupStructure,
    gs_out: &GroupStructure,
) -> Vec<Option<Production>> {
    let n_in = gs_in.n_groups();
    let n_out = gs_out.n_groups();
    let mut ys: Vec<(f64, f64)> = rows
        .yields
        .iter()
        .filter(|y| y.product == tag)
        .map(|y| (y.energy_mev, y.value))
        .collect();
    ys.sort_by(|a, b| a.0.total_cmp(&b.0));
    // (incident energy, [(secondary energy, density, mean cosine)])
    let mut spectra: Vec<(f64, Vec<(f64, f64, f64)>)> = Vec::new();
    let with_cosine = rows.spectra.iter().zip(&rows.cosines);
    for (s, &mu) in with_cosine.filter(|(s, _)| s.product == tag) {
        match spectra
            .iter_mut()
            .find(|(e, _)| (*e / s.incident_mev - 1.0).abs() < 1e-9)
        {
            Some((_, v)) => v.push((s.secondary_mev, s.density, mu)),
            None => spectra.push((s.incident_mev, vec![(s.secondary_mev, s.density, mu)])),
        }
    }
    let mut out: Vec<Option<Production>> = vec![None; n_in];
    if ys.is_empty() || spectra.is_empty() {
        return out;
    }
    let edge = |b: i32| 0.1 * 10f64.powf(b as f64 / 10.0);
    for (g, slot) in out.iter_mut().enumerate() {
        if !above_top(gs_in, g) {
            continue;
        }
        let e_in = gs_in.midpoint_energy(g) / 1.0e6;
        let y = interp_log_e(&ys, e_in);
        if y <= 0.0 {
            continue;
        }
        let (_, bins) = spectra
            .iter()
            .min_by(|a, b| (a.0 / e_in).ln().abs().total_cmp(&(b.0 / e_in).ln().abs()))
            .expect("non-empty");
        let mut row = vec![0.0; n_out];
        let mut current = vec![0.0; n_out];
        let mut total = 0.0;
        for &(mid, dens, mu) in bins {
            if dens <= 0.0 || mid <= 0.0 {
                continue;
            }
            let b = (10.0 * (mid / 0.1).log10()).floor() as i32;
            let lo_mev = edge(b);
            let hi_mev = edge(b + 1).min(e_in).max(lo_mev);
            let p = dens * (edge(b + 1) - lo_mev);
            total += p;
            let (lo, hi) = (lo_mev * 1.0e6, hi_mev * 1.0e6);
            if hi <= lo {
                if let Some(go) = gs_out.group_index(lo) {
                    row[go] += p;
                    current[go] += p * mu;
                }
                continue;
            }
            for go in 0..n_out {
                let (glo, ghi) = gs_out.group_bounds(go);
                let ov = hi.min(ghi) - lo.max(glo);
                if ov > 0.0 {
                    row[go] += p * ov / (hi - lo);
                    current[go] += p * mu * ov / (hi - lo);
                }
            }
        }
        let kept: f64 = row.iter().sum();
        if total <= 0.0 || kept <= 0.0 {
            continue;
        }
        let mu_bar = row
            .iter()
            .zip(&current)
            .map(|(r, c)| {
                if *r > 0.0 {
                    (c / r).clamp(-1.0, 1.0)
                } else {
                    0.0
                }
            })
            .collect();
        for r in &mut row {
            *r /= kept;
        }
        *slot = Some(Production {
            multiplicity: y * kept / total,
            emission: row,
            mu_bar,
        });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::{Mf6LawRow, Mf6SpectrumRow};

    /// Two spectrum bins that share an output group: its cosine is their
    /// number-weighted mean, and the group above keeps its own.
    #[test]
    fn output_group_cosine_is_the_number_weighted_mean() {
        let edge = |b: i32| 0.1 * 10f64.powf(b as f64 / 10.0);
        let row = |b: i32, number: f64| Mf6SpectrumRow {
            channel: "c".into(),
            product: "proton".into(),
            incident_mev: 1000.0,
            secondary_mev: (edge(b) * edge(b + 1)).sqrt(),
            density: number / (edge(b + 1) - edge(b)),
        };
        let rows = MaterialRows {
            yields: vec![Mf6LawRow {
                channel: "c".into(),
                product: "proton".into(),
                law: 7,
                energy_mev: 1000.0,
                value: 4.0,
            }],
            spectra: vec![row(20, 3.0), row(21, 1.0), row(30, 4.0)],
            cosines: vec![0.1, 0.5, 0.9],
            ..Default::default()
        };
        let ev = |b: i32| edge(b) * 1.0e6;
        let gs_in = GroupStructure {
            bounds_ev: vec![1.1e9, 0.9e9],
        };
        let gs_out = GroupStructure {
            bounds_ev: vec![ev(31), ev(30), ev(22), ev(20)],
        };
        let p = production(&rows, "proton", &gs_in, &gs_out)[0]
            .clone()
            .unwrap();
        assert!((p.multiplicity - 4.0).abs() < 1e-9);
        for (got, want) in p.emission.iter().zip([0.5, 0.0, 0.5]) {
            assert!((got - want).abs() < 1e-9, "{:?}", p.emission);
        }
        for (got, want) in p.mu_bar.iter().zip([0.9, 0.0, 0.2]) {
            assert!((got - want).abs() < 1e-9, "{:?}", p.mu_bar);
        }
    }
}
