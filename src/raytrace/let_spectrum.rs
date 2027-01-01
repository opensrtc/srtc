//! LET (linear energy transfer) spectra in silicon.
//!
//! LET is what heavy-ion work is actually for: single-event-effect rates are
//! predicted by folding a device cross-section curve σ(LET) against the
//! integral LET spectrum, and both are quoted **in silicon** regardless of what
//! the surrounding structure is made of. So this module always evaluates
//! stopping in [`MaterialKind::Si`], never in the detector material — see
//! `docs/RAYTRACE_DETERMINISTIC.md`.
//!
//! ## What "LET" means here
//!
//! Unrestricted LET: the total electronic stopping power, with every δ-ray
//! counted as deposited at the track. Restricted LET (LET_Δ), which excludes
//! δ-rays energetic enough to leave a small sensitive volume, is **not**
//! modelled — so these numbers are an upper bound for thin volumes, and the
//! gap widens with ion energy as δ-rays get longer-ranged.
//!
//! Unit chain, worth writing down because it is the classic place to lose a
//! factor of 10:
//!
//! ```text
//! S [MeV·cm²/g] × ρ [g/cm³]          = MeV/cm
//!                × 1000 keV/MeV      = keV/cm
//!                ÷ 10⁴ µm/cm         = keV/µm
//! ```
//!
//! so `LET[keV/µm] = S × ρ_Si × 0.1`. Sanity anchors: a 1 MeV proton in Si is
//! ~40 keV/µm, and GCR Fe-56 at 1 GeV/n is ~5 keV/µm.

use crate::physics::{MaterialKind, ParticleKind, PhysicsTables};

/// keV/µm per (MeV·cm²/g × g/cm³). See the unit chain above.
const KEV_UM_PER_MEV_CM: f64 = 0.1;

/// Unrestricted LET in silicon as **mass** stopping power [MeV·cm²/mg] — the unit
/// SEE work is quoted in, because a device cross-section curve σ(LET) is published
/// against it.
///
/// This is just `S / 1000`: MeV·cm²/g → MeV·cm²/mg. No density enters, which is the
/// whole appeal of the unit — "in silicon" names the material whose stopping power
/// this is, not a g/cm³ conversion someone has to agree with.
pub fn let_si_mev_cm2_mg(
    tables: &PhysicsTables,
    particle: ParticleKind,
    energy_mev: f64,
) -> Option<f64> {
    let_si_kev_um(tables, particle, energy_mev).map(|l| l / kev_um_per_mev_cm2_mg())
}

/// keV/µm per MeV·cm²/mg in silicon — 233.0 at the compendium's ρ_Si = 2.33 g/cm³.
///
/// Anything converting an already-computed keV/µm value (the LET grid, the curve
/// CSV's `# LET` section, the viewer) must use THIS, not a literal, or a compendium
/// density edit would silently skew one side of the conversion. `let_spectrum.rs`
/// owns the factor because it owns the keV/µm definition it inverts.
pub fn kev_um_per_mev_cm2_mg() -> f64 {
    MaterialKind::Si.density_g_cm3() * 1000.0 * KEV_UM_PER_MEV_CM
}

/// Unrestricted LET in silicon [keV/µm], or `None` when silicon stopping is
/// unavailable for this particle.
pub fn let_si_kev_um(
    tables: &PhysicsTables,
    particle: ParticleKind,
    energy_mev: f64,
) -> Option<f64> {
    if energy_mev <= 0.0 {
        return None;
    }
    let stopping = tables.stopping_power(particle, MaterialKind::Si, energy_mev)?;
    if !(stopping > 0.0) {
        return None;
    }
    Some(stopping * MaterialKind::Si.density_g_cm3() * KEV_UM_PER_MEV_CM)
}

/// Log-spaced LET bins [keV/µm].
///
/// The default span covers everything the transport can produce: a minimum-
/// ionizing proton sits near 0.05 keV/µm at the bottom, and the heaviest ion at
/// its Bragg peak (U in Si, ~100 MeV·cm²/mg) reaches ~2.3×10⁴ keV/µm at the top.
#[derive(Debug, Clone)]
pub struct LetGrid {
    edges: Vec<f64>,
}

/// Default LET span [keV/µm].
pub const LET_MIN_KEV_UM: f64 = 1.0e-2;
pub const LET_MAX_KEV_UM: f64 = 1.0e5;
/// Bins per decade — 24 resolves the narrow high-LET structure that SEE rate
/// integrals are sensitive to without making the CSV unwieldy.
pub const LET_BINS_PER_DECADE: usize = 24;

impl Default for LetGrid {
    fn default() -> Self {
        Self::new(LET_MIN_KEV_UM, LET_MAX_KEV_UM, LET_BINS_PER_DECADE)
    }
}

impl LetGrid {
    pub fn new(min_kev_um: f64, max_kev_um: f64, bins_per_decade: usize) -> Self {
        let decades = (max_kev_um / min_kev_um).log10();
        let n = ((decades * bins_per_decade as f64).round() as usize).max(1);
        let log_min = min_kev_um.ln();
        let log_max = max_kev_um.ln();
        let edges = (0..=n)
            .map(|i| (log_min + (log_max - log_min) * i as f64 / n as f64).exp())
            .collect();
        Self { edges }
    }

    pub fn n_bins(&self) -> usize {
        self.edges.len() - 1
    }

    pub fn edges(&self) -> &[f64] {
        &self.edges
    }

    pub fn low(&self, bin: usize) -> f64 {
        self.edges[bin]
    }

    pub fn high(&self, bin: usize) -> f64 {
        self.edges[bin + 1]
    }

    /// Geometric bin centre [keV/µm].
    pub fn mid(&self, bin: usize) -> f64 {
        (self.edges[bin] * self.edges[bin + 1]).sqrt()
    }

    /// Bin holding `let_kev_um`. Values outside the span clamp into the end
    /// bins rather than being dropped: silently losing the highest-LET
    /// particles would bias exactly the quantity these spectra exist to report.
    pub fn bin_of(&self, let_kev_um: f64) -> Option<usize> {
        if !(let_kev_um > 0.0) {
            return None;
        }
        let n = self.n_bins();
        if let_kev_um <= self.edges[0] {
            return Some(0);
        }
        if let_kev_um >= self.edges[n] {
            return Some(n - 1);
        }
        let t = (let_kev_um / self.edges[0]).ln() / (self.edges[n] / self.edges[0]).ln();
        Some(((t * n as f64) as usize).min(n - 1))
    }

    /// Add `weight` [particles/cm²/day] at this particle/energy into `hist`.
    ///
    /// Returns false when the particle has no silicon stopping power (photons,
    /// neutrons — they carry no LET and are simply not part of a LET spectrum).
    pub fn accumulate(
        &self,
        hist: &mut [f64],
        tables: &PhysicsTables,
        particle: ParticleKind,
        energy_mev: f64,
        weight: f64,
    ) -> bool {
        if weight <= 0.0 {
            return false;
        }
        let Some(l) = let_si_kev_um(tables, particle, energy_mev) else {
            return false;
        };
        let Some(bin) = self.bin_of(l) else {
            return false;
        };
        hist[bin] += weight;
        true
    }

    /// Integral flux at or above each bin's lower edge, from a bin-integrated
    /// differential histogram. `out[i] = Σ_{j ≥ i} hist[j]` — the form SEE rate
    /// calculations consume.
    pub fn integral_above(&self, hist: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; hist.len()];
        let mut running = 0.0;
        for i in (0..hist.len()).rev() {
            running += hist[i];
            out[i] = running;
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tables() -> Option<PhysicsTables> {
        let dir = std::path::Path::new("data/processed/jendl-5");
        if !dir.join("em_stopping.h5").is_file() {
            crate::testsupport::note_skip("physics tables unavailable");
            return None;
        }
        Some(PhysicsTables::load(dir.to_str().unwrap()).expect("physics tables load"))
    }

    /// The web viewer displays LET in MeV·cm²/mg by converting the keV/µm values
    /// it is served, using this factor as a constant. If the compendium's silicon
    /// density ever changes, this fails here rather than quietly mislabelling
    /// every LET axis in the GUI by the ratio.
    #[test]
    fn mev_cm2_mg_factor_matches_the_compendium_silicon_density() {
        assert!(
            (kev_um_per_mev_cm2_mg() - 233.0).abs() < 1e-9,
            "keV/µm per MeV·cm²/mg is {} — update web/src/heavyIonSpectra.ts \
             (LET_KEV_UM_PER_MEV_CM2_MG) to match",
            kev_um_per_mev_cm2_mg()
        );
    }

    #[test]
    fn grid_spans_and_clamps() {
        let grid = LetGrid::default();
        assert_eq!(grid.bin_of(1.0e-9), Some(0), "sub-range clamps into bin 0");
        assert_eq!(
            grid.bin_of(1.0e9),
            Some(grid.n_bins() - 1),
            "super-range clamps into the top bin — high LET must never be dropped"
        );
        assert_eq!(grid.bin_of(0.0), None);
        // Round trip: a value in a bin maps back to that bin.
        for b in [0usize, 37, 100] {
            let b = b.min(grid.n_bins() - 1);
            assert_eq!(grid.bin_of(grid.mid(b)), Some(b));
        }
    }

    #[test]
    fn integral_is_the_reverse_cumulative_sum() {
        let grid = LetGrid::new(1.0, 1000.0, 1);
        let hist = vec![1.0, 2.0, 3.0];
        assert_eq!(grid.integral_above(&hist), vec![6.0, 5.0, 3.0]);
    }

    /// Anchors taken from the published literature, not from our own formulas.
    ///
    /// This test previously banded Fe-56 at 1 GeV/n around 5 keV/µm, which was
    /// 56× low: both the assertion and the implementation divided ion stopping by
    /// A (see `ion_stopping_from_proton`). Deriving an "expected" value from the
    /// code's own scaling is exactly how that survived, so every anchor here is
    /// now an externally published number.
    #[test]
    fn let_matches_published_anchors() {
        let Some(tables) = tables() else { return };

        // 1 MeV proton in Si ≈ 40 keV/µm (PSTAR ~172 MeV·cm²/g × ρ_Si × 0.1).
        // Measured 40.88 (2026-11-28). PSTAR is a ~2% table, so ±~6% around
        // 40.1 (was 30–55).
        let p1 = let_si_kev_um(&tables, ParticleKind::Proton, 1.0).expect("proton LET");
        assert!(
            (37.5..42.5).contains(&p1),
            "1 MeV proton LET in Si is {p1:.2} keV/µm, expected ~40"
        );

        // Am-241 alpha, 5.5 MeV (1.4 MeV/n): ~140 keV/µm in silicon. A standard
        // calibration line for SEE test setups, and independent of anything here.
        // Measured 135.2 (2026-11-28, ASTAR alpha curve: 580.4 MeV cm²/g against
        // NIST ASTAR's 580.2; 133.6 when helium was 4·S_p(E/4)), 3% under the
        // rounded ~140 anchor; ±~10% of the anchor (was 110–170).
        let a = let_si_kev_um(&tables, ParticleKind::Alpha, 5.5).expect("alpha LET");
        assert!(
            (125.0..155.0).contains(&a),
            "5.5 MeV alpha LET in Si is {a:.1} keV/µm, expected ~140"
        );

        // GCR Fe-56 at 1 GeV/n: ~1.1 MeV·cm²/mg, i.e. ~260 keV/µm — the number
        // quoted in every heavy-ion SEE table. Measured here: 1.218 / 284.
        let fe = ParticleKind::HeavyIon { z: 26, a: 56 };
        // Still 284.4 on 2026-11-28; the ~260 anchor is itself a rounded
        // table value, so 240–310 (was 200–340) spans anchor and measurement
        // with ~10% to spare on each side.
        let fe1 = let_si_kev_um(&tables, fe, 1000.0 * 56.0).expect("Fe LET");
        assert!(
            (240.0..310.0).contains(&fe1),
            "Fe-56 at 1 GeV/n LET in Si is {fe1:.1} keV/µm, expected ~260"
        );

        // At equal energy per nucleon, mass stopping scales as z² with no A
        // dependence — so alpha is 4× a proton and Fe-56 is 676×. This is the
        // invariant whose violation produced the 56× error.
        let epn = 100.0;
        let p = let_si_kev_um(&tables, ParticleKind::Proton, epn).unwrap();
        for (kind, z) in [
            (ParticleKind::Alpha, 2.0),
            (ParticleKind::HeavyIon { z: 8, a: 16 }, 8.0),
            (fe, 26.0),
        ] {
            let a_mass = kind.to_ion().a as f64;
            let got = let_si_kev_um(&tables, kind, epn * a_mass).unwrap();
            assert!(
                (got / (p * z * z) - 1.0).abs() < 0.02,
                "{kind} LET {got:.2} should be z²={} × proton {p:.3} at equal E/A",
                z * z
            );
        }

        // LET rises steeply as the ion slows.
        let fe_slow = let_si_kev_um(&tables, fe, 10.0 * 56.0).expect("Fe LET slow");
        assert!(
            fe_slow > 10.0 * fe1,
            "Fe at 10 MeV/n ({fe_slow:.1}) should be far above 1 GeV/n ({fe1:.1})"
        );
    }
}
