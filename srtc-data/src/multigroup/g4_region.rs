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
//! The tables carry no angles. Above the top a product keeps the mean cosine
//! the evaluation's highest incident group gives for that emitted group, and
//! an emitted group above everything the evaluation emitted keeps the cosine
//! of the hardest emission it does give ([`extend_mu_above_top`]).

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

/// Per incident group of `gs_in` in the Geant4 region, the product `tag`'s
/// multiplicity per inelastic reaction and its emission over `gs_out`
/// (normalized to 1), or `None` (below the top, or no such product).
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
) -> Vec<Option<(f64, Vec<f64>)>> {
    let n_in = gs_in.n_groups();
    let n_out = gs_out.n_groups();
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
    let mut out = vec![None; n_in];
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
        let mut total = 0.0;
        for &(mid, dens) in bins {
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
                }
                continue;
            }
            for (go, r) in row.iter_mut().enumerate() {
                let (glo, ghi) = gs_out.group_bounds(go);
                let ov = hi.min(ghi) - lo.max(glo);
                if ov > 0.0 {
                    *r += p * ov / (hi - lo);
                }
            }
        }
        let kept: f64 = row.iter().sum();
        if total <= 0.0 || kept <= 0.0 {
            continue;
        }
        for r in &mut row {
            *r /= kept;
        }
        *slot = Some((y * kept / total, row));
    }
    out
}

/// Fill the mean emission cosine of every Geant4-region incident group from
/// the evaluation: each emitted group keeps the cosine the highest evaluated
/// incident group gives it, and an emitted group with none there takes the
/// cosine of the hardest emitted group that has one (the knock-out end, which
/// does not turn isotropic as the projectile energy rises).
pub fn extend_mu_above_top(mu_bar: &mut [Vec<f64>], gs_in: &GroupStructure) {
    let Some(top) = (0..gs_in.n_groups()).find(|&g| !above_top(gs_in, g)) else {
        return;
    };
    // Groups run high → low in energy, so `top` is the highest evaluated one
    // and the first non-zero entry of its row is the hardest emission.
    let top_row = mu_bar[top].clone();
    let hardest = top_row.iter().copied().find(|m| *m != 0.0).unwrap_or(0.0);
    let first_with = top_row.iter().position(|m| *m != 0.0);
    for (g, row) in mu_bar.iter_mut().enumerate() {
        if !above_top(gs_in, g) {
            continue;
        }
        for (go, m) in row.iter_mut().enumerate() {
            *m = if top_row[go] != 0.0 {
                top_row[go]
            } else if first_with.is_some_and(|f| go < f) {
                hardest
            } else {
                0.0
            };
        }
    }
}
