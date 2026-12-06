//! Multigroup energy structure utilities.
//!
//! Groups follow the standard reactor/transport convention where group index 0
//! is the *highest* energy band and the last group is the lowest. `bounds_ev`
//! therefore stores `n + 1` boundaries in **descending** order
//! (`bounds_ev[0] = e_max`, `bounds_ev[n] = e_min`).
//!
//! Group `g` spans the energy interval `[bounds_ev[g + 1], bounds_ev[g]]`
//! (low, high). Within-group averaging uses a `1/E` (flat-lethargy) weighting
//! function by default, which is the canonical broad-spectrum weight for
//! collapsing point-wise cross sections onto a coarse group grid.

/// Hadron (neutron/proton) multigroup energy mesh selection.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum HadronGroupStructure {
    /// Log-spaced groups between `e_min_ev` and `e_max_ev`.
    LogUniform {
        n_groups: usize,
        e_min_ev: f64,
        e_max_ev: f64,
    },
}

impl HadronGroupStructure {
    pub fn to_group_structure(self) -> GroupStructure {
        match self {
            Self::LogUniform {
                n_groups,
                e_min_ev,
                e_max_ev,
            } => GroupStructure::make_log_structure(e_min_ev, e_max_ev, n_groups),
        }
    }

    pub fn n_groups(self) -> usize {
        match self {
            Self::LogUniform { n_groups, .. } => n_groups,
        }
    }
}

/// Logarithmically spaced multigroup energy structure.
#[derive(Debug, Clone, PartialEq)]
pub struct GroupStructure {
    /// `n + 1` group boundaries in eV, descending (high energy first).
    pub bounds_ev: Vec<f64>,
}

impl GroupStructure {
    /// Build a linearly spaced structure of `n` groups spanning `[e_min, e_max]` eV.
    pub fn make_linear_structure(e_min_ev: f64, e_max_ev: f64, n: usize) -> Self {
        assert!(n >= 1, "need at least one group");
        assert!(
            e_min_ev > 0.0 && e_max_ev > e_min_ev,
            "require 0 < e_min < e_max (got {e_min_ev}, {e_max_ev})"
        );
        let mut bounds_ev = Vec::with_capacity(n + 1);
        for i in 0..=n {
            let t = i as f64 / n as f64;
            bounds_ev.push(e_max_ev + t * (e_min_ev - e_max_ev));
        }
        Self { bounds_ev }
    }

    /// Build a log-spaced structure of `n` groups spanning `[e_min, e_max]` eV.
    ///
    /// Boundaries are stored high -> low so that group 0 is the fast group.
    /// Spacing is uniform in natural logarithm (equal lethargy width).
    pub fn make_log_structure(e_min_ev: f64, e_max_ev: f64, n: usize) -> Self {
        assert!(n >= 1, "need at least one group");
        assert!(
            e_min_ev > 0.0 && e_max_ev > e_min_ev,
            "require 0 < e_min < e_max (got {e_min_ev}, {e_max_ev})"
        );
        let log_min = e_min_ev.ln();
        let log_max = e_max_ev.ln();
        let mut bounds_ev = Vec::with_capacity(n + 1);
        for i in 0..=n {
            // i = 0 -> e_max (high), i = n -> e_min (low).
            let t = i as f64 / n as f64;
            let log_e = log_max + t * (log_min - log_max);
            bounds_ev.push(log_e.exp());
        }
        Self { bounds_ev }
    }

    /// Build from pre-sorted descending boundaries [eV].
    pub fn from_descending_bounds_ev(bounds_ev: Vec<f64>) -> Self {
        assert!(bounds_ev.len() >= 2, "need at least two boundaries");
        for w in bounds_ev.windows(2) {
            assert!(w[0] > w[1], "boundaries must descend");
        }
        Self { bounds_ev }
    }

    /// Number of groups (`bounds_ev.len() - 1`).
    pub fn n_groups(&self) -> usize {
        self.bounds_ev.len().saturating_sub(1)
    }

    /// All boundaries [eV], descending — the same layout stored in
    /// `multigroup_coupled.h5` as `group_bounds_*`, so a generated mesh can be
    /// compared against an installed library's.
    pub fn bounds_ev(&self) -> &[f64] {
        &self.bounds_ev
    }

    /// `(low, high)` energy bounds [eV] of group `g`.
    pub fn group_bounds(&self, g: usize) -> (f64, f64) {
        (self.bounds_ev[g + 1], self.bounds_ev[g])
    }

    /// Log-midpoint energy [eV] of group `g`.
    pub fn midpoint_energy(&self, g: usize) -> f64 {
        let (lo, hi) = self.group_bounds(g);
        (lo * hi).sqrt()
    }

    /// Lethargy width `ln(E_high / E_low)` of group `g`.
    pub fn lethargy_width(&self, g: usize) -> f64 {
        let (lo, hi) = self.group_bounds(g);
        (hi / lo).ln()
    }

    /// Index of the group that contains energy `e_ev`, or `None` if out of
    /// range. Group 0 is the highest-energy band.
    pub fn group_index(&self, e_ev: f64) -> Option<usize> {
        let n = self.n_groups();
        if n == 0 {
            return None;
        }
        let e_max = self.bounds_ev[0];
        let e_min = self.bounds_ev[n];
        if e_ev > e_max || e_ev < e_min {
            return None;
        }
        // Search the bounds themselves: group g covers (bounds[g+1], bounds[g]]
        // (its top edge inclusive), so g is the number of lower edges at or
        // above `e_ev`. Until 2026-12 this was the log-UNIFORM formula
        // floor(n·ln(E_max/E)/ln(E_max/E_min)), which is wrong on any other
        // mesh — the piecewise neutron mesh put a 14 MeV neutron in the 9.6 MeV
        // group.
        let g = self.bounds_ev[1..=n].partition_point(|&b| b >= e_ev);
        Some(g.min(n - 1))
    }

    /// Within-group quadrature nodes and `1/E` (flat-lethargy) weights for
    /// group `g`. Weights sum to the group lethargy width and use a midpoint
    /// rule in lethargy (equal weights at log-spaced nodes).
    pub fn within_group_nodes(&self, g: usize, n_sub: usize) -> Vec<(f64, f64)> {
        let n_sub = n_sub.max(1);
        let (lo, hi) = self.group_bounds(g);
        let log_lo = lo.ln();
        let log_hi = hi.ln();
        let du = (log_hi - log_lo) / n_sub as f64;
        let mut nodes = Vec::with_capacity(n_sub);
        for i in 0..n_sub {
            let u = log_lo + (i as f64 + 0.5) * du;
            nodes.push((u.exp(), du));
        }
        nodes
    }

    /// Flux-weighted group average of `sigma(E)` using a `1/E` weighting
    /// spectrum: `Sigma_g = ∫ sigma/E dE / ∫ 1/E dE`.
    pub fn group_average<F>(&self, g: usize, sigma: F, n_sub: usize) -> f64
    where
        F: Fn(f64) -> f64,
    {
        let nodes = self.within_group_nodes(g, n_sub);
        let mut num = 0.0;
        let mut den = 0.0;
        for (e, w) in nodes {
            num += sigma(e) * w;
            den += w;
        }
        if den > 0.0 {
            num / den
        } else {
            0.0
        }
    }

    /// Flux-weighted group average using an arbitrary weighting spectrum
    /// `flux(E)` (per unit energy): `∫ sigma*flux dE / ∫ flux dE`.
    pub fn group_average_weighted<S, P>(&self, g: usize, sigma: S, flux: P, n_sub: usize) -> f64
    where
        S: Fn(f64) -> f64,
        P: Fn(f64) -> f64,
    {
        // Integrate in lethargy: dE = E du, so the dE Jacobian is E.
        let nodes = self.within_group_nodes(g, n_sub);
        let mut num = 0.0;
        let mut den = 0.0;
        for (e, du) in nodes {
            let weight = flux(e) * e * du; // flux(E) dE
            num += sigma(e) * weight;
            den += weight;
        }
        if den > 0.0 {
            num / den
        } else {
            0.0
        }
    }
}

/// # Test category: group structure and group-averaging
///
/// Invariants tested:
/// - Group bounds descend and span the expected energy range.
/// - Group-index lookup round-trips bin midpoints exactly.
/// - Flux-weighted group averages match analytic integrals for power-law spectra.
/// - Lethargy widths are uniform for a logarithmic group structure.
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn log_structure_has_expected_group_count() {
        let gs = GroupStructure::make_log_structure(1.0e3, 1.0e8, 200);
        assert_eq!(gs.n_groups(), 200);
        assert_eq!(gs.bounds_ev.len(), 201);
        assert!((gs.bounds_ev[0] - 1.0e8).abs() / 1.0e8 < 1e-12);
        assert!((gs.bounds_ev[200] - 1.0e3).abs() / 1.0e3 < 1e-12);
        for w in gs.bounds_ev.windows(2) {
            assert!(w[0] > w[1], "bounds must descend");
        }
    }

    #[test]
    fn group_index_round_trips_midpoints() {
        let gs = GroupStructure::make_log_structure(1.0e3, 1.0e8, 50);
        for g in 0..gs.n_groups() {
            let e = gs.midpoint_energy(g);
            assert_eq!(gs.group_index(e), Some(g), "midpoint of group {g}");
        }
        assert_eq!(gs.group_index(1.0e9), None);
        assert_eq!(gs.group_index(1.0), None);
    }

    #[test]
    fn group_index_endpoints() {
        let gs = GroupStructure::make_log_structure(1.0e3, 1.0e8, 10);
        assert_eq!(gs.group_index(1.0e8), Some(0));
        assert_eq!(gs.group_index(1.0e3), Some(9));
    }

    // Gate 1: flux-weighted group sigma reproduces the analytic integral of
    // sigma dE per group under the 1/E weighting spectrum.
    #[test]
    fn group_average_matches_analytic_integral() {
        let gs = GroupStructure::make_log_structure(1.0e3, 1.0e8, 30);
        for g in 0..gs.n_groups() {
            let (lo, hi) = gs.group_bounds(g);
            // sigma(E) = E. Under 1/E weighting:
            //   <sigma> = ∫ E*(1/E) dE / ∫ (1/E) dE = (hi - lo) / ln(hi/lo).
            let analytic = (hi - lo) / (hi / lo).ln();
            let numeric = gs.group_average(g, |e| e, 4096);
            let rel = (numeric - analytic).abs() / analytic;
            assert!(
                rel < 1e-4,
                "group {g}: numeric={numeric} analytic={analytic} rel={rel}"
            );
        }
    }

    #[test]
    fn group_average_of_constant_is_exact() {
        let gs = GroupStructure::make_log_structure(1.0e3, 1.0e8, 12);
        for g in 0..gs.n_groups() {
            // Arbitrary constant integrand: the group average of a constant is
            // that constant, whatever it is.
            let avg = gs.group_average(g, |_| 7.25, 8);
            assert!((avg - 7.25).abs() < 1e-12);
        }
    }

    #[test]
    fn lethargy_widths_are_uniform_for_log_structure() {
        let gs = GroupStructure::make_log_structure(1.0e3, 1.0e8, 20);
        let w0 = gs.lethargy_width(0);
        for g in 1..gs.n_groups() {
            assert!((gs.lethargy_width(g) - w0).abs() < 1e-9);
        }
    }
}
