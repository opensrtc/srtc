//! NIEL curves, material registry, compound combiner, and the DDD fold.

use anyhow::{bail, Context, Result};
use std::path::Path;
use std::str::FromStr;

use crate::physics::ParticleKind;
use crate::transport::ParticleSpectrumRow;

/// Printed once when a built-in (unvalidated) NIEL curve is used without a CSV
/// override, so results are never mistaken for validated SR-NIEL/OMERE data.
pub const BUILTIN_REFERENCE_WARNING: &str =
    "warning: using built-in COMPUTED NIEL data (Si and GaAs within ~20% of the \
Summers / Akkerman tables in ECSS-E-HB-10-12A; Ge, GaN, SiC and SiO2 unchecked \
against published tables). Pass --niel-csv / ddd_niel_csv with an SR-NIEL export \
for quantitative displacement-damage results. See data/niel/README.md.";

/// Semiconductor materials with a built-in NIEL table. The Si proton curve is
/// anchored to Jun et al. (2003); every other table is computed from the
/// material's own constituents by `srtc data build-niel` (Coulomb term from
/// `niel_calc`, nuclear-inelastic term from each nuclide's ENDF MF6 recoil
/// spectra). Until 2026-12 the GaAs/Ge/GaN proton and Ge/GaN electron tables,
/// and SiC/SiO2 at run time, were the Si curve times a composition factor.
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

    /// Stoichiometric composition as `(Z, atoms per formula unit)`.
    pub fn stoichiometry(self) -> &'static [(u32, f64)] {
        match self {
            Material::Si => &[(14, 1.0)],
            Material::GaAs => &[(31, 1.0), (33, 1.0)],
            Material::Ge => &[(32, 1.0)],
            Material::GaN => &[(31, 1.0), (7, 1.0)],
            Material::SiC => &[(14, 1.0), (6, 1.0)],
            Material::SiO2 => &[(14, 1.0), (8, 2.0)],
        }
    }

    /// Element fractions (weight and atom) from [`Self::stoichiometry`] and the
    /// standard atomic weights — what the NIEL calculator's Bragg sum needs.
    pub fn elements(self) -> Vec<crate::physics::materials::ElementFraction> {
        let st = self.stoichiometry();
        let atoms: f64 = st.iter().map(|(_, n)| n).sum();
        let mass: f64 = st
            .iter()
            .map(|(z, n)| n * srtc_data::element_atomic_mass(*z))
            .sum();
        st.iter()
            .map(|&(z, n)| crate::physics::materials::ElementFraction {
                element: srtc_data::endf_catalog::element_symbol(z).to_string(),
                z,
                weight_fraction: n * srtc_data::element_atomic_mass(z) / mass,
                atom_fraction: n / atoms,
                atom_density_atoms_b_cm: 0.0,
            })
            .collect()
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
const SIC_PROTON: &str = include_str!("../../data/niel/sic_proton.csv");
const SIC_ELECTRON: &str = include_str!("../../data/niel/sic_electron.csv");
const SIO2_PROTON: &str = include_str!("../../data/niel/sio2_proton.csv");
const SIO2_ELECTRON: &str = include_str!("../../data/niel/sio2_electron.csv");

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
        let text = match (material, particle) {
            (Material::Si, ParticleKind::Proton) => SI_PROTON,
            (Material::Si, ParticleKind::Electron) => SI_ELECTRON,
            (Material::GaAs, ParticleKind::Proton) => GAAS_PROTON,
            (Material::GaAs, ParticleKind::Electron) => GAAS_ELECTRON,
            (Material::Ge, ParticleKind::Proton) => GE_PROTON,
            (Material::Ge, ParticleKind::Electron) => GE_ELECTRON,
            (Material::GaN, ParticleKind::Proton) => GAN_PROTON,
            (Material::GaN, ParticleKind::Electron) => GAN_ELECTRON,
            (Material::SiC, ParticleKind::Proton) => SIC_PROTON,
            (Material::SiC, ParticleKind::Electron) => SIC_ELECTRON,
            (Material::SiO2, ParticleKind::Proton) => SIO2_PROTON,
            (Material::SiO2, ParticleKind::Electron) => SIO2_ELECTRON,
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

/// NIEL curves for one material's proton, electron and neutron channels.
#[derive(Debug, Clone)]
pub struct MaterialNiel {
    /// Human-readable material name (curated enum name or compendium name).
    pub material_label: String,
    pub proton: NielCurve,
    pub electron: NielCurve,
    /// `None`: neutron damage is not calculated for this material.
    pub neutron: Option<NielCurve>,
}

impl MaterialNiel {
    /// Built-in reference curves for `material`.
    pub fn builtin(material: Material) -> Result<Self> {
        Ok(Self {
            material_label: material.name().to_string(),
            proton: NielCurve::builtin(material, ParticleKind::Proton)?,
            electron: NielCurve::builtin(material, ParticleKind::Electron)?,
            neutron: Some(neutron_niel_curve(&material.elements(), material.name())?),
        })
    }

    /// First-principles NIEL curves for ANY compendium material (including
    /// runtime user-defined materials): the Coulomb term from the analytic
    /// calculator (`super::niel_calc`) and, for protons, the nuclear-inelastic
    /// term from the shipped per-element table ([`add_proton_nuclear_term`]) —
    /// no raw ENDF store needed. An element the table does not cover
    /// contributes its Coulomb term only, and the curve's label says which.
    pub fn computed(material: crate::physics::MaterialKind) -> Result<Self> {
        let coulomb = super::niel_calc::coulomb_niel_curve(material, ParticleKind::Proton)?;
        let (proton, _) = add_proton_nuclear_term(&coulomb, material.elements())?;
        Ok(Self {
            material_label: material.name().to_string(),
            proton,
            electron: super::niel_calc::coulomb_niel_curve(material, ParticleKind::Electron)?,
            neutron: Some(neutron_niel_curve(material.elements(), material.name())?),
        })
    }

    pub fn curve_for(&self, particle: ParticleKind) -> Option<&NielCurve> {
        match particle {
            ParticleKind::Proton => Some(&self.proton),
            ParticleKind::Electron => Some(&self.electron),
            ParticleKind::Neutron => self.neutron.as_ref(),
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
    /// (particle, DDD) for each contributing particle (proton, electron, neutron).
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

/// Like [`displacement_damage_dose`], but for a finite cell: when
/// `stop_cap = Some((tables, detector_material, areal_g_cm2))`, each bin's
/// per-mass damage is the cell response ([`super::response::cell_niel_response`])
/// — the non-ionising energy a particle spends slowing through the cell, per
/// unit areal thickness. A particle that stops in the cell deposits what it has
/// left, not `NIEL·areal`; without this, soft spectra behind µm-scale shields
/// overcount stopping protons ~5× (the thin-solar-cell finding).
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
    let mut neutron = 0.0_f64;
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
        let (lo, hi) = (row.bin_low_mev.max(0.0), row.bin_high_mev.max(0.0));
        let niel_eff = match stop_cap {
            // Averaged over the bin in ln E: an electron bin can straddle the
            // displacement threshold, where the midpoint is all or nothing.
            // Not neutrons: they cross any such cell unslowed.
            Some((tables, det_mat, areal))
                if areal > 0.0 && lo > 0.0 && particle != ParticleKind::Neutron =>
            {
                const N: usize = 4;
                (0..N)
                    .map(|i| {
                        let e = lo * (hi / lo).powf((i as f64 + 0.5) / N as f64);
                        super::response::cell_niel_response(
                            tables, det_mat, particle, curve, areal, e,
                        )
                    })
                    .sum::<f64>()
                    / N as f64
            }
            _ => curve.eval((lo * hi).sqrt()),
        };
        let contribution = row.weighted_counts * niel_eff;
        match particle {
            ParticleKind::Proton => proton += contribution,
            ParticleKind::Electron => electron += contribution,
            ParticleKind::Neutron => neutron += contribution,
            _ => {}
        }
    }

    let per_particle = vec![
        (ParticleKind::Proton, proton),
        (ParticleKind::Electron, electron),
        (ParticleKind::Neutron, neutron),
    ];
    DddResult {
        material_label: niel.material_label.clone(),
        total: proton + electron + neutron,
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

    /// The shipped proton curves against the two published evaluations in
    /// ECSS-E-HB-10-12A (17 Dec 2010), Table 9 (Si) and Table 10 (GaAs):
    /// `(E MeV, Akkerman et al., Summers et al.)` [MeV·cm²/g]. Each computed
    /// value must lie within the pair's envelope widened by 20% (the two
    /// evaluations themselves differ by up to 40% above 50 MeV). Measured
    /// 2026-12-02: computed/Summers 0.81-1.14 (Si), 0.87-1.19 (GaAs); the
    /// closest edge is GaAs at 200 MeV, 0.84 of Akkerman and 0.87 of Summers.
    /// The Jun-anchored Si curve shipped until then read 0.61-0.84 of Summers.
    #[test]
    fn builtin_proton_curves_match_ecss_tables() {
        const SI: &[(f64, Option<f64>, f64)] = &[
            (1.0, None, 0.0638),
            (2.0, None, 0.0329),
            (3.0, Some(0.0273), 0.0224),
            (5.0, Some(0.0167), 0.0138),
            (10.0, Some(0.00962), 0.00789),
            (20.0, Some(0.0068), 0.00536),
            (30.0, Some(0.00563), 0.00478),
            (50.0, Some(0.00349), 0.00388),
            (100.0, Some(0.00188), 0.0026),
            (200.0, Some(0.00151), 0.00194),
        ];
        const GAAS: &[(f64, Option<f64>, f64)] = &[
            (1.0, None, 0.054),
            (3.0, None, 0.0199),
            (5.0, Some(0.0108), 0.0125),
            (10.0, Some(0.00628), 0.00659),
            (20.0, Some(0.00438), 0.0047),
            (30.0, Some(0.0043), 0.0040),
            (50.0, Some(0.00416), 0.0037),
            (100.0, Some(0.0037), 0.0035),
            (200.0, Some(0.004), 0.0039),
        ];
        for (m, table) in [(Material::Si, SI), (Material::GaAs, GAAS)] {
            let curve = NielCurve::builtin(m, ParticleKind::Proton).unwrap();
            for &(e, akkerman, summers) in table {
                let lo = akkerman.map_or(summers, |a| a.min(summers)) / 1.2;
                let hi = akkerman.map_or(summers, |a| a.max(summers)) * 1.2;
                let v = curve.eval(e);
                assert!(
                    (lo..=hi).contains(&v),
                    "{} proton NIEL @{e} MeV = {v:.3e}, ECSS envelope {lo:.3e}-{hi:.3e}",
                    m.name()
                );
            }
        }
    }

    /// The shipped electron curves against ECSS-E-HB-10-12A Table 8 (Akkerman
    /// et al.). Measured 2026-12-02: computed/Akkerman 0.83-0.86 (Si) and
    /// 0.83-0.91 (GaAs) over 0.4-200 MeV; band 0.78-1.0.
    #[test]
    fn builtin_electron_curves_match_ecss_table() {
        const TABLE: &[(f64, f64, f64)] = &[
            (0.4, 1.28e-5, 7.52e-6),
            (1.0, 3.21e-5, 2.40e-5),
            (2.0, 5.22e-5, 4.10e-5),
            (10.0, 1.09e-4, 8.94e-5),
            (100.0, 1.69e-4, 1.58e-4),
            (200.0, 1.73e-4, 1.73e-4),
        ];
        let si = NielCurve::builtin(Material::Si, ParticleKind::Electron).unwrap();
        let gaas = NielCurve::builtin(Material::GaAs, ParticleKind::Electron).unwrap();
        for &(e, si_ref, gaas_ref) in TABLE {
            for (name, curve, reference) in [("Si", &si, si_ref), ("GaAs", &gaas, gaas_ref)] {
                let ratio = curve.eval(e) / reference;
                assert!(
                    (0.78..=1.0).contains(&ratio),
                    "{name} electron NIEL @{e} MeV: {ratio:.3} of ECSS Table 8"
                );
            }
        }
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
        // Every tabulated node evaluates to its own value exactly.
        for &(e, v) in c.points() {
            assert!(
                (c.eval(e) - v).abs() <= 1e-12 * v,
                "node {e} MeV: {} vs {v}",
                c.eval(e)
            );
        }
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

    /// Neutron NIEL against the ASTM E722 displacement functions as Sandia
    /// tabulates them: Si (SAND2016-2269, in OSTI 1259547) and GaAs (OSTI
    /// 1868140, Table A-1), averaged in ln E over each band. Other nuclear data
    /// and another threshold model. Measured 2026-12-25: Si 0.86-1.08, GaAs
    /// 0.87-1.18.
    #[test]
    fn neutron_curves_match_the_astm_e722_functions() {
        // (E from, to [MeV], Si, GaAs [MeV cm2/g])
        const BANDS: &[(f64, f64, f64, f64)] = &[
            (0.1, 0.3, 8.723e-4, 2.200e-4),
            (0.3, 0.6, 1.258e-3, 3.676e-4),
            (0.6, 1.0, 1.767e-3, 4.636e-4),
            (1.0, 1.5, 1.799e-3, 5.341e-4),
            (1.5, 2.5, 2.514e-3, 6.893e-4),
            (2.5, 4.0, 2.547e-3, 1.040e-3),
            (4.0, 8.0, 3.368e-3, 1.359e-3),
            (8.0, 14.0, 3.706e-3, 1.745e-3),
            (14.0, 19.9, 4.033e-3, 2.479e-3),
        ];
        let si = MaterialNiel::builtin(Material::Si)
            .unwrap()
            .neutron
            .unwrap();
        let gaas = MaterialNiel::builtin(Material::GaAs).unwrap();
        let gaas = gaas.neutron.unwrap();
        for &(lo, hi, si_ref, gaas_ref) in BANDS {
            for (name, curve, reference) in [("Si", &si, si_ref), ("GaAs", &gaas, gaas_ref)] {
                let n = 200;
                let mean = (0..n)
                    .map(|i| curve.eval(lo * (hi / lo).powf((i as f64 + 0.5) / n as f64)))
                    .sum::<f64>()
                    / n as f64;
                let r = mean / reference;
                assert!(
                    (0.80..=1.25).contains(&r),
                    "{name} neutron NIEL over {lo}-{hi} MeV: {r:.3} of ASTM E722"
                );
            }
        }
    }

    /// Hydrogen adds nothing, an element without data is named.
    #[test]
    fn neutron_curve_of_a_composition() {
        use std::str::FromStr;
        let pe = crate::physics::MaterialKind::from_str("polyethylene_non_borated").unwrap();
        let curve = neutron_niel_curve(pe.elements(), "PE").unwrap();
        assert!(curve.eval(1.0) > 0.0 && !curve.label().contains("nothing for"));
        let mut odd = pe.elements().to_vec();
        odd[0].z = 91;
        odd[0].element = "Pa".into();
        let curve = neutron_niel_curve(&odd, "odd").unwrap();
        assert!(
            curve.label().contains("nothing for Pa"),
            "{}",
            curve.label()
        );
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

/// Per-element neutron NIEL [MeV·cm²/g of the element], all reactions, by
/// `srtc data build-niel --neutron-table` ([`super::neutron_niel`]).
const NEUTRON_ELEMENTS: &str = include_str!("../../data/niel/neutron_elements.csv");

/// Neutron NIEL of a composition: the weight-fraction sum of its elements'
/// columns. Hydrogen is left out on purpose (its recoils are transported
/// protons); any other element without data is named in the label.
pub fn neutron_niel_curve(
    elements: &[crate::physics::materials::ElementFraction],
    name: &str,
) -> Result<NielCurve> {
    static TABLE: std::sync::OnceLock<ElementTable> = std::sync::OnceLock::new();
    let (grid, cols) = TABLE.get_or_init(|| parse_element_table(NEUTRON_ELEMENTS));
    let mut sum = vec![0.0; grid.len()];
    let mut missing = Vec::new();
    for el in elements {
        match cols.get(&el.z) {
            Some(col) => sum
                .iter_mut()
                .zip(col)
                .for_each(|(s, v)| *s += el.weight_fraction * v),
            None if el.z > 1 => missing.push(el.element.clone()),
            None => {}
        }
    }
    let label = if missing.is_empty() {
        format!("{name} neutron (JENDL-5, computed)")
    } else {
        format!(
            "{name} neutron (JENDL-5, computed; nothing for {})",
            missing.join(",")
        )
    };
    NielCurve::from_points(grid.iter().copied().zip(sum).collect(), label)
}

/// Per-element proton nuclear-inelastic NIEL [MeV·cm²/g of the element], by
/// `srtc data build-niel --element-table` from the ENDF MF6 MT5 recoil spectra
/// of every natural isotope.
const PROTON_NUCLEAR_ELEMENTS: &str = include_str!("../../data/niel/proton_nuclear_elements.csv");

/// Energy grid [MeV] and Z → column of a per-element table.
type ElementTable = (Vec<f64>, std::collections::HashMap<u32, Vec<f64>>);

fn proton_nuclear_table() -> &'static ElementTable {
    static TABLE: std::sync::OnceLock<ElementTable> = std::sync::OnceLock::new();
    TABLE.get_or_init(|| parse_element_table(PROTON_NUCLEAR_ELEMENTS))
}

fn parse_element_table(text: &str) -> ElementTable {
    let mut lines = text
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty());
    let zs: Vec<u32> = lines
        .next()
        .expect("element table header")
        .split(',')
        .skip(1)
        .map(|c| c.trim_start_matches('Z').parse().expect("Z column"))
        .collect();
    let mut grid = Vec::new();
    let mut cols: Vec<Vec<f64>> = vec![Vec::new(); zs.len()];
    for line in lines {
        let mut f = line.split(',');
        grid.push(f.next().expect("energy").parse().expect("energy"));
        for (col, v) in cols.iter_mut().zip(f) {
            col.push(v.parse().expect("NIEL"));
        }
    }
    (grid, zs.into_iter().zip(cols).collect())
}

/// Proton nuclear-inelastic NIEL [MeV·cm²/g] of one element at `e_mev`
/// (linear in ln E between table points; zero outside the table). `None` when
/// the table has no column for `z`.
pub fn proton_nuclear_niel_element(z: u32, e_mev: f64) -> Option<f64> {
    let (grid, cols) = proton_nuclear_table();
    let col = cols.get(&z)?;
    if e_mev < grid[0] || e_mev > grid[grid.len() - 1] {
        return Some(0.0);
    }
    let i = grid
        .partition_point(|&e| e <= e_mev)
        .clamp(1, grid.len() - 1);
    let t = (e_mev / grid[i - 1]).ln() / (grid[i] / grid[i - 1]).ln();
    Some(col[i - 1] + t * (col[i] - col[i - 1]))
}

/// Add the proton nuclear-inelastic term to a Coulomb curve: the
/// weight-fraction sum of the elements' columns (Bragg additivity). Returns the
/// curve and the elements the table does not cover (Coulomb-only there); the
/// curve's label records both.
pub fn add_proton_nuclear_term(
    coulomb: &NielCurve,
    elements: &[crate::physics::materials::ElementFraction],
) -> Result<(NielCurve, Vec<String>)> {
    let mut missing = Vec::new();
    let mut covered = Vec::new();
    for el in elements {
        if proton_nuclear_niel_element(el.z, 1.0).is_some() {
            covered.push(el);
        } else if el.z > 2 {
            // Hydrogen and helium have no target-recoil channel to miss.
            missing.push(el.element.clone());
        }
    }
    let points: Vec<(f64, f64)> = coulomb
        .points()
        .iter()
        .map(|&(e, v)| {
            let nuclear: f64 = covered
                .iter()
                .map(|el| el.weight_fraction * proton_nuclear_niel_element(el.z, e).unwrap_or(0.0))
                .sum();
            (e, v + nuclear)
        })
        .collect();
    let base = coulomb.label().replace(" (Coulomb-only)", "");
    let label = if missing.is_empty() {
        format!("{base}(coulomb+nuclear)")
    } else {
        format!(
            "{base}(coulomb+nuclear; coulomb-only for {})",
            missing.join(",")
        )
    };
    Ok((NielCurve::from_points(points, label)?, missing))
}

#[cfg(test)]
mod element_table_tests {
    use super::*;
    use std::str::FromStr;

    /// A compendium material's computed proton curve (Coulomb + the shipped
    /// per-element nuclear table) reproduces the curve `build-niel` wrote for
    /// the same composition from the raw ENDF store.
    #[test]
    fn computed_curve_matches_the_shipped_curve_from_the_endf_store() {
        for (slug, shipped) in [
            ("silicon", Material::Si),
            ("gallium_arsenide", Material::GaAs),
            ("germanium_high_purity", Material::Ge),
        ] {
            let kind = crate::physics::MaterialKind::from_str(slug).expect(slug);
            let computed = MaterialNiel::computed(kind).expect("computed");
            let reference = NielCurve::builtin(shipped, ParticleKind::Proton).expect("builtin");
            for e in [0.1, 1.0, 10.0, 30.0, 100.0, 300.0, 1000.0] {
                let r = computed.proton.eval(e) / reference.eval(e);
                assert!(
                    (0.99..=1.01).contains(&r),
                    "{slug} proton NIEL at {e} MeV: computed / shipped = {r:.4}"
                );
            }
            assert!(
                computed.proton.label().contains("coulomb+nuclear")
                    && !computed.proton.label().contains("coulomb-only"),
                "{slug}: {}",
                computed.proton.label()
            );
        }
    }

    /// An element with no column is reported, not silently dropped.
    #[test]
    fn uncovered_elements_are_named() {
        let coulomb = NielCurve::from_points(vec![(10.0, 1.0), (100.0, 1.0)], "c").unwrap();
        let mut odd = crate::physics::MaterialKind::from_str("gallium_arsenide")
            .unwrap()
            .elements()
            .to_vec();
        odd[0].z = 85;
        odd[0].element = "At".into();
        let (curve, missing) = add_proton_nuclear_term(&coulomb, &odd).unwrap();
        assert_eq!(missing, ["At"]);
        assert!(
            curve.label().contains("coulomb-only for At"),
            "{}",
            curve.label()
        );
        // The covered element still adds its share.
        let want =
            1.0 + odd[1].weight_fraction * proton_nuclear_niel_element(odd[1].z, 100.0).unwrap();
        assert!(want > 1.0 && (curve.eval(100.0) / want - 1.0).abs() < 1e-12);
    }
}
