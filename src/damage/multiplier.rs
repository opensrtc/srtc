//! Energy-dependent response multipliers, in the spirit of PHITS `[Multiplier]`.
//!
//! A [`Multiplier`] folds a transported per-particle fluence spectrum with an
//! energy → response table to produce a derived quantity:
//!
//! - **`ddd:<material>`** — NIEL [MeV·cm²/g]; fluence·NIEL = displacement-damage dose.
//! - **`bio_dose`** — fluence-to-dose-equivalent conversion coefficient [pSv·cm²]
//!   (coarse ICRP-116-style); fluence·coeff = effective dose equivalent.
//! - **`FILE=…` / `PAIRS=…`** — any user-supplied energy→factor table.
//!
//! The response table reuses [`NielCurve`] (log–log interpolation, zero below the
//! first point, clamped above the last), so every multiplier shares one evaluator.

use anyhow::{bail, Context, Result};
use std::path::Path;

use crate::physics::ParticleKind;
use crate::transport::ParticleSpectrumRow;

use super::niel::{Material, MaterialNiel, NielCurve};

/// Printed once when a coarse built-in bio-dose table is used, so results are never
/// mistaken for validated ICRP-116 fluence-to-dose coefficients.
pub const BIO_DOSE_REFERENCE_WARNING: &str =
    "warning: using COARSE built-in fluence-to-dose-equivalent coefficients (not the \
validated ICRP-116 tables). Supply a MULTIPLIER FILE=… with real coefficients for \
quantitative dose-equivalent work.";

/// How a multiplier's response table is sourced.
#[derive(Debug, Clone)]
pub enum ResponseSource {
    /// Built-in displacement-damage NIEL for a semiconductor.
    Ddd(Material),
    /// Built-in coarse fluence-to-dose-equivalent coefficients (bio dose).
    BioDose,
    /// User-supplied `energy_MeV,response` CSV.
    File(String),
    /// Inline `energy:response` pairs from the deck.
    Inline(Vec<(f64, f64)>),
}

/// One named, particle-specific energy→response multiplier.
#[derive(Debug, Clone)]
pub struct Multiplier {
    pub name: String,
    pub particle: ParticleKind,
    pub curve: NielCurve,
    /// True if the curve is a coarse built-in reference (bio-dose or NIEL).
    pub coarse_reference: bool,
}

/// Deck-level specification of a multiplier, resolved to a [`Multiplier`] at run time.
#[derive(Debug, Clone)]
pub struct MultiplierSpec {
    pub name: String,
    pub particle: ParticleKind,
    pub source: ResponseSource,
}

impl MultiplierSpec {
    /// Resolve to a concrete [`Multiplier`] (loads files / builds built-in curves).
    pub fn resolve(&self) -> Result<Multiplier> {
        let (curve, coarse) = match &self.source {
            ResponseSource::Ddd(mat) => {
                let mn = MaterialNiel::builtin(*mat)?;
                let curve = mn.curve_for(self.particle).cloned().with_context(|| {
                    format!("no built-in NIEL for {} in {}", self.particle, mat.name())
                })?;
                let coarse = curve.is_builtin_reference();
                (curve, coarse)
            }
            ResponseSource::BioDose => (bio_dose_curve(self.particle)?, true),
            ResponseSource::File(path) => (NielCurve::from_csv(Path::new(path))?, false),
            ResponseSource::Inline(pairs) => (
                NielCurve::from_points(pairs.clone(), format!("inline:{}", self.name))?,
                false,
            ),
        };
        Ok(Multiplier {
            name: self.name.clone(),
            particle: self.particle,
            curve,
            coarse_reference: coarse,
        })
    }
}

/// Result of folding one multiplier over a spectrum: the summed `Σ fluence·response`
/// for the multiplier's particle.
#[derive(Debug, Clone)]
pub struct MultiplierResult {
    pub name: String,
    pub particle: ParticleKind,
    pub value: f64,
    pub coarse_reference: bool,
}

/// Fold `rows` (transported per-particle fluence) with `m` → `Σ fluence(E)·response(E)`,
/// using each bin's geometric-mean energy. Only rows for `m.particle` contribute;
/// summed (`None`) and heavy-ion-secondary debug rows are skipped (matching the DDD
/// fold), so nothing is double-counted.
pub fn fold_multiplier(rows: &[ParticleSpectrumRow], m: &Multiplier) -> MultiplierResult {
    let mut value = 0.0_f64;
    for row in rows {
        if row.hi_secondary || row.weighted_counts <= 0.0 {
            continue;
        }
        if row.particle != Some(m.particle) {
            continue;
        }
        let e_mid = (row.bin_low_mev.max(0.0) * row.bin_high_mev.max(0.0)).sqrt();
        value += row.weighted_counts * m.curve.eval(e_mid);
    }
    MultiplierResult {
        name: m.name.clone(),
        particle: m.particle,
        value,
        coarse_reference: m.coarse_reference,
    }
}

/// Coarse fluence-to-dose-equivalent conversion coefficients [pSv·cm²] as a function
/// of energy, sampled into a [`NielCurve`]. Isotropic-geometry, ICRP-116-shaped but
/// **not** the validated tables — the neutron curve peaks ~1 MeV, protons rise with
/// energy, leptons/photons are milder. Coarse reference only.
pub fn bio_dose_curve(particle: ParticleKind) -> Result<NielCurve> {
    // (energy_MeV, coefficient_pSv_cm2). Coarse anchors following ICRP-116 shapes.
    let pts: Vec<(f64, f64)> = match particle {
        ParticleKind::Neutron => vec![
            (1.0e-8, 3.3),
            (1.0e-6, 4.9),
            (1.0e-3, 12.0),
            (0.1, 90.0),
            (1.0, 350.0),
            (10.0, 380.0),
            (100.0, 400.0),
            (1000.0, 610.0),
        ],
        ParticleKind::Proton => vec![
            (1.0, 2.1),
            (10.0, 5.6),
            (50.0, 130.0),
            (100.0, 260.0),
            (500.0, 420.0),
            (1000.0, 470.0),
        ],
        ParticleKind::Electron => vec![
            (0.1, 3.0),
            (1.0, 8.5),
            (10.0, 210.0),
            (100.0, 700.0),
            (1000.0, 1000.0),
        ],
        ParticleKind::Photon => vec![
            (0.01, 3.0),
            (0.1, 30.0),
            (1.0, 250.0),
            (10.0, 600.0),
            (100.0, 1400.0),
        ],
        other => bail!("no built-in bio-dose coefficients for {other}"),
    };
    let mut c = NielCurve::from_points(pts, format!("builtin:bio_dose:{particle}"))?;
    c.mark_builtin_reference();
    Ok(c)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(p: ParticleKind, lo: f64, hi: f64, w: f64) -> ParticleSpectrumRow {
        ParticleSpectrumRow {
            particle: Some(p),
            bin_low_mev: lo,
            bin_high_mev: hi,
            weighted_counts: w,
            hi_secondary: false,
        }
    }

    #[test]
    fn bio_dose_neutron_curve_rises_through_its_anchors() {
        // The steep rise is between 1 keV and 1 MeV; the curve has no peak.
        let c = bio_dose_curve(ParticleKind::Neutron).unwrap();
        for (e, want) in [(1.0e-3, 12.0), (1.0, 350.0), (100.0, 400.0)] {
            assert!(
                (c.eval(e) / want - 1.0).abs() < 1e-9,
                "{e} MeV: {}",
                c.eval(e)
            );
        }
        assert!(c.points().windows(2).all(|w| w[1].1 > w[0].1));
    }

    #[test]
    fn fold_selects_particle_and_skips_summed_rows() {
        let spec = MultiplierSpec {
            name: "H_n".into(),
            particle: ParticleKind::Neutron,
            source: ResponseSource::BioDose,
        };
        let m = spec.resolve().unwrap();
        let rows = vec![
            row(ParticleKind::Neutron, 0.5, 2.0, 1.0e6), // e_mid=1.0
            row(ParticleKind::Proton, 0.5, 2.0, 1.0e6),  // wrong particle -> skipped
            ParticleSpectrumRow {
                particle: None,
                ..row(ParticleKind::Neutron, 0.5, 2.0, 1.0e6)
            }, // summed -> skipped
        ];
        let r = fold_multiplier(&rows, &m);
        let expected = 1.0e6 * m.curve.eval(1.0);
        assert!((r.value - expected).abs() / expected < 1e-9);
        assert!(r.coarse_reference);
    }

    #[test]
    fn inline_and_ddd_sources_resolve() {
        let inline = MultiplierSpec {
            name: "custom".into(),
            particle: ParticleKind::Proton,
            source: ResponseSource::Inline(vec![(1.0, 2.0), (100.0, 5.0)]),
        }
        .resolve()
        .unwrap();
        assert!(!inline.coarse_reference);
        assert!(inline.curve.eval(10.0) > 0.0);

        let ddd = MultiplierSpec {
            name: "ddd_si".into(),
            particle: ParticleKind::Proton,
            source: ResponseSource::Ddd(Material::Si),
        }
        .resolve()
        .unwrap();
        assert!(ddd.coarse_reference); // built-in Si NIEL is a coarse reference
        assert!(ddd.curve.eval(10.0) > 0.0);
    }
}
