//! Stopping-power lookup for the multigroup CSD (slowing-down) operators, fed
//! from `crate::stopping_db` rows (Geant4's ICRU 49 / PSTAR / ASTAR / ESTAR
//! curves): electron, proton, and alpha (the helium blocks).

use std::collections::HashMap;

use crate::multigroup::groups::GroupStructure;
use crate::types::StoppingRow;

const GROUP_SUBNODES: usize = 32;

/// Per-material electron **total** (collision + radiative) stopping curves
/// [MeV, MeV cm²/g] — ESTAR totals from the stopping database (checked against
/// published ESTAR in `stopping_db::tests`).
/// Total is intentional: the multigroup brems block is production-only (the
/// primary is not decremented at a fork), so the CSD channel must carry the
/// radiative share of the mean energy-loss rate.
#[derive(Debug, Clone, Default)]
pub struct ElectronStoppingLookup {
    by_material: HashMap<u16, Vec<(f64, f64)>>,
}

/// Per-material proton TOTAL (electronic + nuclear) stopping curves
/// [MeV, MeV cm²/g] from the database, for CSDA downscatter.
#[derive(Debug, Clone, Default)]
pub struct HadronStoppingLookup {
    by_material: HashMap<u16, Vec<(f64, f64)>>,
}

impl HadronStoppingLookup {
    /// Proton curves.
    pub fn from_stopping_rows(rows: &[StoppingRow]) -> Self {
        Self::for_particle(rows, "proton")
    }

    /// Curves of one database particle: `"proton"`, or `"alpha"` (ASTAR,
    /// against the alpha's total kinetic energy) for the helium blocks.
    pub fn for_particle(rows: &[StoppingRow], particle: &str) -> Self {
        let mut by_material: HashMap<u16, Vec<(f64, f64)>> = HashMap::new();
        for row in rows {
            if row.particle != particle {
                continue;
            }
            by_material
                .entry(row.material_id)
                .or_default()
                .push((row.energy_mev, row.dedx_mev_cm2_g));
        }
        for points in by_material.values_mut() {
            points.sort_by(|a, b| a.0.total_cmp(&b.0));
        }
        Self { by_material }
    }

    pub fn material_points(&self, material_id: u16) -> Option<&[(f64, f64)]> {
        self.by_material.get(&material_id).map(|v| v.as_slice())
    }
}

impl ElectronStoppingLookup {
    pub fn from_stopping_rows(rows: &[StoppingRow]) -> Self {
        let mut by_material: HashMap<u16, Vec<(f64, f64)>> = HashMap::new();
        for row in rows {
            if row.particle != "electron" {
                continue;
            }
            by_material
                .entry(row.material_id)
                .or_default()
                .push((row.energy_mev, row.dedx_mev_cm2_g));
        }
        for points in by_material.values_mut() {
            points.sort_by(|a, b| a.0.total_cmp(&b.0));
        }
        Self { by_material }
    }

    pub fn material_points(&self, material_id: u16) -> Option<&[(f64, f64)]> {
        self.by_material.get(&material_id).map(|v| v.as_slice())
    }

    /// Interpolate total electron stopping power [MeV cm²/g] at kinetic energy [MeV].
    pub fn dedx_mev_cm2_g(&self, material_id: u16, energy_mev: f64) -> Option<f64> {
        let points = self.by_material.get(&material_id)?;
        Some(interp_loglin_mev(points, energy_mev))
    }
}

/// Collapse NIST stopping onto the electron group mesh with the same 1/E
/// (lethargy) weighting used for cross-section group averages, then convert to
/// per-group catastrophic slowdown cross section Sigma_down = <S>/dE_group.
pub fn electron_slowdown_groups(gs: &GroupStructure, points: &[(f64, f64)]) -> Vec<f64> {
    let n = gs.n_groups();
    if points.is_empty() {
        return vec![0.0; n];
    }
    let s_fn = |e_ev: f64| interp_loglin_mev(points, e_ev / 1.0e6);
    (0..n)
        .map(|g| {
            let s_avg = gs.group_average(g, s_fn, GROUP_SUBNODES);
            let (lo, hi) = gs.group_bounds(g);
            let de_mev = (lo - hi).abs() / 1.0e6;
            if de_mev > 0.0 {
                (s_avg / de_mev).max(0.0)
            } else {
                0.0
            }
        })
        .collect()
}

fn interp_loglin_mev(points: &[(f64, f64)], energy_mev: f64) -> f64 {
    if points.is_empty() {
        return 0.0;
    }
    if energy_mev <= points[0].0 {
        return points[0].1;
    }
    let last = points.len() - 1;
    if energy_mev >= points[last].0 {
        return points[last].1;
    }
    for window in points.windows(2) {
        let (x0, y0) = window[0];
        let (x1, y1) = window[1];
        if x0 <= energy_mev && energy_mev <= x1 {
            if x0 <= 0.0 || x1 <= 0.0 {
                let frac = (energy_mev - x0) / (x1 - x0);
                return y0 + frac * (y1 - y0);
            }
            let frac = (energy_mev.ln() - x0.ln()) / (x1.ln() - x0.ln());
            return y0 + frac * (y1 - y0);
        }
    }
    points[last].1
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::synthesize::load_xs_sample;
    use std::path::PathBuf;

    #[test]
    fn electron_slowdown_matches_nist_group_collapse_for_al() {
        let repo = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..");
        let (rows, _, _, _) = load_xs_sample(&repo).expect("xs_sample stopping");
        let lookup = ElectronStoppingLookup::from_stopping_rows(&rows);
        let al_id = 182_u16;
        let points = lookup
            .material_points(al_id)
            .expect("Al electron stopping in xs_sample");
        let gs = GroupStructure::make_log_structure(1.0e3, 1.0e8, 200);
        let slowdown = electron_slowdown_groups(&gs, points);

        assert!(slowdown.iter().all(|&s| s >= 0.0));
        assert!(
            slowdown.iter().any(|&s| s > 0.0),
            "Al slowdown groups should be positive"
        );

        for g in [0_usize, 10, 50, 199] {
            let s_fn = |e_ev: f64| interp_loglin_mev(points, e_ev / 1.0e6);
            let expected_s = gs.group_average(g, s_fn, GROUP_SUBNODES);
            let (lo, hi) = gs.group_bounds(g);
            let de_mev = (lo - hi).abs() / 1.0e6;
            let expected = (expected_s / de_mev).max(0.0);
            assert!(
                (slowdown[g] - expected).abs() / expected.max(1.0e-12) < 1.0e-9,
                "group {g}: slowdown={} expected={expected}",
                slowdown[g]
            );
        }
    }
}
