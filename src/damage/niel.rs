//! NIEL curves, material registry, compound combiner, and the DDD fold.

use anyhow::{bail, Context, Result};
use std::path::Path;
use std::str::FromStr;

use crate::physics::ParticleKind;
use crate::transport::ParticleSpectrumRow;

/// Printed once when a built-in (unvalidated) NIEL curve is used without a CSV
/// override, so results are never mistaken for validated SR-NIEL/OMERE data.
pub const BUILTIN_REFERENCE_WARNING: &str =
    "warning: using built-in COARSE REFERENCE NIEL data (not validated against \
SR-NIEL/OMERE). Pass --niel-csv / ddd_niel_csv with an SR-NIEL export for \
quantitative displacement-damage results. See data/niel/README.md.";

/// Semiconductor materials with a built-in NIEL table. Si/GaAs/Ge/GaN carry shipped
/// coarse-reference curves; SiC/SiO2 are derived from the Si curve by a documented
/// Bragg-additivity mass-fraction scale (coarse proxy pending real SR-NIEL data).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Material {
    Si,
    GaAs,
    Ge,
    GaN,
    SiC,
    SiO2,
}

impl Material {
    pub const ALL: [Material; 6] = [
        Material::Si,
        Material::GaAs,
        Material::Ge,
        Material::GaN,
        Material::SiC,
        Material::SiO2,
    ];

    /// Canonical lowercase name used in filenames and CLI.
    pub fn name(self) -> &'static str {
        match self {
            Material::Si => "si",
            Material::GaAs => "gaas",
            Material::Ge => "ge",
            Material::GaN => "gan",
            Material::SiC => "sic",
            Material::SiO2 => "sio2",
        }
    }

    /// Nominal mass density [g/cm³] (crystalline, room temperature).
    pub fn density_g_cm3(self) -> f64 {
        match self {
            Material::Si => 2.329,
            Material::GaAs => 5.317,
            Material::Ge => 5.323,
            Material::GaN => 6.15,
            Material::SiC => 3.21,
            Material::SiO2 => 2.20,
        }
    }

    /// For SiC/SiO2, the (base material, mass-fraction scale) used to derive a coarse
    /// NIEL curve from a shipped curve. `None` for materials with their own tables.
    fn derived_from(self) -> Option<(Material, f64)> {
        match self {
            // SiC: Si mass fraction 28.09/40.10 ≈ 0.70; C contributes a modest lattice
            // NIEL, so a ~0.85 overall scale of the Si curve is a coarse first proxy.
            Material::SiC => Some((Material::Si, 0.85)),
            // SiO2 (fused silica): Si mass fraction 28.09/60.08 ≈ 0.47; O dilutes the
            // displacement response → ~0.65 scale of the Si curve (coarse proxy).
            Material::SiO2 => Some((Material::Si, 0.65)),
            _ => None,
        }
    }
}

impl FromStr for Material {
    type Err = anyhow::Error;

    fn from_str(s: &str) -> Result<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "si" | "silicon" => Ok(Material::Si),
            "gaas" | "gallium_arsenide" | "gallium-arsenide" => Ok(Material::GaAs),
            "ge" | "germanium" => Ok(Material::Ge),
            "gan" | "gallium_nitride" | "gallium-nitride" => Ok(Material::GaN),
            "sic" | "silicon_carbide" | "silicon-carbide" => Ok(Material::SiC),
            "sio2" | "silica" | "silicon_dioxide" | "silicon-dioxide" | "quartz" => {
                Ok(Material::SiO2)
            }
            other => bail!(
                "unknown DDD material '{other}'; expected one of: si, gaas, ge, gan, sic, sio2"
            ),
        }
    }
}

// Built-in reference tables, embedded at compile time (no runtime/build fetch).
const SI_PROTON: &str = include_str!("../../data/niel/si_proton.csv");
const SI_ELECTRON: &str = include_str!("../../data/niel/si_electron.csv");
const GAAS_PROTON: &str = include_str!("../../data/niel/gaas_proton.csv");
const GAAS_ELECTRON: &str = include_str!("../../data/niel/gaas_electron.csv");
const GE_PROTON: &str = include_str!("../../data/niel/ge_proton.csv");
const GE_ELECTRON: &str = include_str!("../../data/niel/ge_electron.csv");
const GAN_PROTON: &str = include_str!("../../data/niel/gan_proton.csv");
const GAN_ELECTRON: &str = include_str!("../../data/niel/gan_electron.csv");

/// An energy-dependent NIEL curve [MeV·cm²/g] evaluated by log–log interpolation.
///
/// NIEL spans several decades in both energy and value, so log–log is the correct
/// interpolation. Below the first tabulated energy the curve returns 0 (below the
/// displacement threshold there is no damage); above the last energy it clamps to
/// the last value (the high-energy nuclear plateau).
#[derive(Debug, Clone)]
pub struct NielCurve {
    /// (energy_MeV, niel_MeV_cm2_per_g), sorted ascending by energy, energies > 0.
    points: Vec<(f64, f64)>,
    label: String,
    builtin_reference: bool,
}

impl NielCurve {
    pub fn from_points(mut points: Vec<(f64, f64)>, label: impl Into<String>) -> Result<Self> {
        points.retain(|(e, n)| *e > 0.0 && n.is_finite() && *n >= 0.0);
        points.sort_by(|a, b| a.0.total_cmp(&b.0));
        points.dedup_by(|a, b| a.0 == b.0);
        if points.len() < 2 {
            bail!("NIEL curve needs at least two positive-energy points");
        }
        Ok(Self {
            points,
            label: label.into(),
            builtin_reference: false,
        })
    }

    /// Parse a NIEL CSV (`energy_MeV,niel_MeV_cm2_per_g`, `#` comments allowed).
    pub fn from_csv(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path)
            .with_context(|| format!("reading NIEL CSV {}", path.display()))?;
        Self::parse_csv(&text, path.display().to_string())
    }

    fn parse_csv(text: &str, label: String) -> Result<Self> {
        let mut points = Vec::new();
        for line in text.lines() {
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let mut fields = line.split(',');
            let e = fields.next().unwrap_or("").trim();
            let n = fields.next().unwrap_or("").trim();
            // Skip the header row (non-numeric first field).
            let (Ok(e), Ok(n)) = (e.parse::<f64>(), n.parse::<f64>()) else {
                continue;
            };
            points.push((e, n));
        }
        Self::from_points(points, label)
    }

    /// Built-in reference curve for `(material, particle)`.
    ///
    /// Only proton and electron curves are shipped; other particles return an error.
    pub fn builtin(material: Material, particle: ParticleKind) -> Result<Self> {
        // Materials without their own shipped table (SiC/SiO2) derive a coarse curve
        // by scaling a base material's curve (Bragg-additivity mass-fraction proxy).
        if let Some((base, scale)) = material.derived_from() {
            let mut curve = Self::builtin(base, particle)?;
            curve.scale_values(scale);
            curve.label = format!(
                "builtin:{}:{particle}(from {})",
                material.name(),
                base.name()
            );
            curve.builtin_reference = true;
            return Ok(curve);
        }
        let text = match (material, particle) {
            (Material::Si, ParticleKind::Proton) => SI_PROTON,
            (Material::Si, ParticleKind::Electron) => SI_ELECTRON,
            (Material::GaAs, ParticleKind::Proton) => GAAS_PROTON,
            (Material::GaAs, ParticleKind::Electron) => GAAS_ELECTRON,
            (Material::Ge, ParticleKind::Proton) => GE_PROTON,
            (Material::Ge, ParticleKind::Electron) => GE_ELECTRON,
            (Material::GaN, ParticleKind::Proton) => GAN_PROTON,
            (Material::GaN, ParticleKind::Electron) => GAN_ELECTRON,
            (_, other) => bail!(
                "no built-in NIEL for {other} in {}; only proton and electron are shipped",
                material.name()
            ),
        };
        let mut curve = Self::parse_csv(text, format!("builtin:{}:{particle}", material.name()))?;
        curve.builtin_reference = true;
        Ok(curve)
    }

    /// True for the shipped coarse reference tables (not user-supplied / validated).
    pub fn is_builtin_reference(&self) -> bool {
        self.builtin_reference
    }

    /// The tabulated `(energy_MeV, NIEL)` points (ascending energy).
    pub fn points(&self) -> &[(f64, f64)] {
        &self.points
    }

    /// Mark this curve as a coarse built-in reference (triggers the unvalidated-data
    /// warning). Used by derived/synthesized curves (SiC/SiO2, bio-dose).
    pub fn mark_builtin_reference(&mut self) {
        self.builtin_reference = true;
    }

    /// Multiply every response value by `factor` (coarse compound/scale proxy).
    pub fn scale_values(&mut self, factor: f64) {
        for (_, v) in &mut self.points {
            *v *= factor;
        }
    }

    pub fn label(&self) -> &str {
        &self.label
    }

    /// NIEL [MeV·cm²/g] at `energy_mev` via log–log interpolation. Returns 0 below
    /// the first point (below threshold) and clamps to the last point above range.
    pub fn eval(&self, energy_mev: f64) -> f64 {
        if !(energy_mev > 0.0) {
            return 0.0;
        }
        let first = self.points[0];
        let last = self.points[self.points.len() - 1];
        if energy_mev <= first.0 {
            // Below the tabulated (threshold) region: no displacement damage.
            return if energy_mev == first.0 { first.1 } else { 0.0 };
        }
        if energy_mev >= last.0 {
            return last.1;
        }
        // Find the bracketing interval (curves are short; linear scan is fine).
        let idx = self
            .points
            .partition_point(|(e, _)| *e <= energy_mev)
            .max(1);
        let (e0, n0) = self.points[idx - 1];
        let (e1, n1) = self.points[idx];
        if n0 <= 0.0 || n1 <= 0.0 {
            // Fall back to linear-in-energy where a zero prevents log interpolation.
            let f = (energy_mev - e0) / (e1 - e0);
            return n0 + f * (n1 - n0);
        }
        // log–log linear interpolation.
        let t = (energy_mev / e0).ln() / (e1 / e0).ln();
        (n0.ln() + t * (n1.ln() - n0.ln())).exp()
    }
}

/// Combine elemental NIEL curves into a compound curve by mass fraction (Bragg
/// additivity) — the composite formula used by FASTRAD/OMERE:
///
/// ```text
/// NIEL_compound(E) = Σ_i  w_i · NIEL_i(E)
/// ```
///
/// `parts` is a slice of `(elemental_curve, mass_fraction)`. Mass fractions are
/// renormalized to sum to 1. The result is evaluated on the union of all input
/// energy grids.
pub fn combine_by_mass_fraction(
    parts: &[(NielCurve, f64)],
    label: impl Into<String>,
) -> Result<NielCurve> {
    if parts.is_empty() {
        bail!("combine_by_mass_fraction: no constituents");
    }
    let total_w: f64 = parts.iter().map(|(_, w)| w.max(0.0)).sum();
    if total_w <= 0.0 {
        bail!("combine_by_mass_fraction: mass fractions must be positive");
    }
    let mut energies: Vec<f64> = parts
        .iter()
        .flat_map(|(c, _)| c.points.iter().map(|(e, _)| *e))
        .collect();
    energies.sort_by(f64::total_cmp);
    energies.dedup_by(|a, b| a == b);

    let points = energies
        .into_iter()
        .map(|e| {
            let niel: f64 = parts
                .iter()
                .map(|(c, w)| (w.max(0.0) / total_w) * c.eval(e))
                .sum();
            (e, niel)
        })
        .collect();
    NielCurve::from_points(points, label)
}

/// NIEL curves for one material's proton and electron channels.
#[derive(Debug, Clone)]
pub struct MaterialNiel {
    /// Human-readable material name (curated enum name or compendium name).
    pub material_label: String,
    pub proton: NielCurve,
    pub electron: NielCurve,
}

impl MaterialNiel {
    /// Built-in reference curves for `material`.
    pub fn builtin(material: Material) -> Result<Self> {
        Ok(Self {
            material_label: material.name().to_string(),
            proton: NielCurve::builtin(material, ParticleKind::Proton)?,
            electron: NielCurve::builtin(material, ParticleKind::Electron)?,
        })
    }

    /// First-principles Coulomb NIEL curves for ANY compendium material
    /// (including runtime user-defined materials), via the analytic calculator
    /// (`super::niel_calc`). Electron curves are complete physics; proton
    /// curves are Coulomb-only (quantitative ≲30 MeV — the JENDL-MF6 nuclear
    /// term is a planned addition, docs/NIEL_EXPLORATION.md §6).
    pub fn computed(material: crate::physics::MaterialKind) -> Result<Self> {
        Ok(Self {
            material_label: material.name().to_string(),
            proton: super::niel_calc::coulomb_niel_curve(material, ParticleKind::Proton)?,
            electron: super::niel_calc::coulomb_niel_curve(material, ParticleKind::Electron)?,
        })
    }

    pub fn curve_for(&self, particle: ParticleKind) -> Option<&NielCurve> {
        match particle {
            ParticleKind::Proton => Some(&self.proton),
            ParticleKind::Electron => Some(&self.electron),
            _ => None,
        }
    }

    /// True if either channel is a shipped coarse reference table.
    pub fn uses_builtin_reference(&self) -> bool {
        self.proton.is_builtin_reference() || self.electron.is_builtin_reference()
    }
}

/// Displacement-damage dose result. Units follow the transported spectrum's
/// fluence normalization: with SRTC's per-day source normalization the totals are
/// **MeV/g/day**.
#[derive(Debug, Clone)]
pub struct DddResult {
    pub material_label: String,
    /// (particle, DDD) for each contributing particle (proton, electron).
    pub per_particle: Vec<(ParticleKind, f64)>,
    /// Total DDD over all contributing particles.
    pub total: f64,
    /// True if any built-in (unvalidated) NIEL curve was used.
    pub used_builtin_reference: bool,
}

impl DddResult {
    pub fn particle_ddd(&self, particle: ParticleKind) -> f64 {
        self.per_particle
            .iter()
            .find(|(p, _)| *p == particle)
            .map(|(_, d)| *d)
            .unwrap_or(0.0)
    }
}

/// Fold a transported per-particle spectrum with `niel` to get displacement-damage
/// dose. Each bin contributes `fluence(E) · NIEL(E_geom_mean)`; `weighted_counts`
/// already carries the source fluence normalization (it sums to the external
/// spectrum integral, same convention as the dose tally), so no extra area/history
/// factor is applied. Per-particle rows (`particle == Some(_)`) are used;
/// heavy-ion-secondary debug rows and the summed (`None`) rows are skipped.
pub fn displacement_damage_dose(rows: &[ParticleSpectrumRow], niel: &MaterialNiel) -> DddResult {
    displacement_damage_dose_capped(rows, niel, None)
}

/// Like [`displacement_damage_dose`], but with the STOP CAP for a finite
/// detector: when `stop_cap = Some((tables, detector_material, areal_g_cm2))`,
/// each bin's per-mass damage is `min(NIEL(E), D_stop(E)/areal)` — a particle
/// whose range ends inside the cell deposits its residual non-ionizing energy,
/// not `NIEL·areal`. Without the cap, soft spectra behind µm-scale shields
/// overcount stopping protons ~5× (the thin-solar-cell finding; see
/// `niel_calc::niel_stop_integral`).
pub fn displacement_damage_dose_capped(
    rows: &[ParticleSpectrumRow],
    niel: &MaterialNiel,
    stop_cap: Option<(
        &crate::physics::PhysicsTables,
        crate::physics::MaterialKind,
        f64,
    )>,
) -> DddResult {
    let mut proton = 0.0_f64;
    let mut electron = 0.0_f64;
    for row in rows {
        if row.hi_secondary {
            continue;
        }
        let Some(particle) = row.particle else {
            continue;
        };
        let Some(curve) = niel.curve_for(particle) else {
            continue;
        };
        if row.weighted_counts <= 0.0 {
            continue;
        }
        // Geometric-mean bin energy (log bins).
        let e_mid = (row.bin_low_mev.max(0.0) * row.bin_high_mev.max(0.0)).sqrt();
        let mut niel_eff = curve.eval(e_mid);
        if let Some((tables, det_mat, areal)) = stop_cap {
            if areal > 0.0 {
                let d_stop =
                    super::niel_calc::niel_stop_integral(tables, det_mat, particle, curve, e_mid);
                niel_eff = niel_eff.min(d_stop / areal);
            }
        }
        let contribution = row.weighted_counts * niel_eff;
        match particle {
            ParticleKind::Proton => proton += contribution,
            ParticleKind::Electron => electron += contribution,
            _ => {}
        }
    }

    let per_particle = vec![
        (ParticleKind::Proton, proton),
        (ParticleKind::Electron, electron),
    ];
    DddResult {
        material_label: niel.material_label.clone(),
        total: proton + electron,
        per_particle,
        used_builtin_reference: niel.uses_builtin_reference(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(particle: ParticleKind, low: f64, high: f64, w: f64) -> ParticleSpectrumRow {
        ParticleSpectrumRow {
            particle: Some(particle),
            bin_low_mev: low,
            bin_high_mev: high,
            weighted_counts: w,
            hi_secondary: false,
        }
    }

    #[test]
    fn material_parses_aliases() {
        assert_eq!("Si".parse::<Material>().unwrap(), Material::Si);
        assert_eq!("gaas".parse::<Material>().unwrap(), Material::GaAs);
        assert_eq!("Germanium".parse::<Material>().unwrap(), Material::Ge);
        assert!("unobtanium".parse::<Material>().is_err());
    }

    #[test]
    fn builtin_curves_load_for_all_materials() {
        for m in Material::ALL {
            let mn = MaterialNiel::builtin(m).unwrap();
            assert!(mn.uses_builtin_reference());
            assert!(mn.proton.eval(10.0) > 0.0);
            assert!(mn.electron.eval(10.0) > 0.0);
        }
    }

    #[test]
    fn eval_is_zero_below_threshold_and_clamps_above() {
        let c = NielCurve::builtin(Material::Si, ParticleKind::Electron).unwrap();
        // Below the ~0.26 MeV electron threshold: no damage.
        assert_eq!(c.eval(0.05), 0.0);
        // Above the last tabulated point: clamps to the last value.
        let last = c.eval(1.0e6);
        assert!(last > 0.0);
        assert_eq!(last, c.eval(500.0));
    }

    #[test]
    fn eval_reproduces_tabulated_point() {
        let c = NielCurve::builtin(Material::Si, ParticleKind::Proton).unwrap();
        // 10 MeV proton in Si is tabulated at 6.6e-3.
        assert!((c.eval(10.0) - 6.6e-3).abs() < 1e-9);
    }

    #[test]
    fn log_log_interpolation_is_monotone_between_points() {
        let c = NielCurve::from_points(vec![(1.0, 1.0e-2), (10.0, 1.0e-3)], "t").unwrap();
        let a = c.eval(2.0);
        let b = c.eval(5.0);
        assert!(a > b, "curve should decrease: {a} !> {b}");
        // Geometric midpoint of a power law: value at sqrt(10) ~ sqrt(1e-2 * 1e-3).
        let mid = c.eval((10.0_f64).sqrt());
        assert!((mid - (1.0e-2_f64 * 1.0e-3).sqrt()).abs() < 1e-6);
    }

    #[test]
    fn ddd_folds_fluence_times_niel() {
        let niel = MaterialNiel::builtin(Material::Si).unwrap();
        // One proton bin centered at 10 MeV (geo-mean sqrt(5*20)=10) with fluence 1e8.
        let rows = vec![row(ParticleKind::Proton, 5.0, 20.0, 1.0e8)];
        let ddd = displacement_damage_dose(&rows, &niel);
        let expected = 1.0e8 * niel.proton.eval(10.0);
        assert!((ddd.total - expected).abs() / expected < 1e-9);
        assert_eq!(ddd.particle_ddd(ParticleKind::Proton), ddd.total);
    }

    #[test]
    fn ddd_skips_summed_and_hi_secondary_rows() {
        let niel = MaterialNiel::builtin(Material::Si).unwrap();
        let mut rows = vec![row(ParticleKind::Proton, 5.0, 20.0, 1.0e8)];
        // Summed row (particle == None) must not double-count.
        rows.push(ParticleSpectrumRow {
            particle: None,
            bin_low_mev: 5.0,
            bin_high_mev: 20.0,
            weighted_counts: 1.0e8,
            hi_secondary: false,
        });
        // HI-secondary debug row must be skipped.
        rows.push(ParticleSpectrumRow {
            hi_secondary: true,
            ..row(ParticleKind::Proton, 5.0, 20.0, 1.0e8)
        });
        let ddd = displacement_damage_dose(&rows, &niel);
        let expected = 1.0e8 * niel.proton.eval(10.0);
        assert!((ddd.total - expected).abs() / expected < 1e-9);
    }

    #[test]
    fn mass_fraction_combiner_is_weighted_average() {
        let a = NielCurve::from_points(vec![(1.0, 2.0), (10.0, 2.0)], "a").unwrap();
        let b = NielCurve::from_points(vec![(1.0, 4.0), (10.0, 4.0)], "b").unwrap();
        // 50/50 mass fraction of flat curves -> flat 3.0.
        let mix = combine_by_mass_fraction(&[(a, 0.5), (b, 0.5)], "mix").unwrap();
        assert!((mix.eval(3.0) - 3.0).abs() < 1e-9);
    }
}
