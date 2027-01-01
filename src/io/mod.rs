use anyhow::{bail, Context, Result};
use serde::Deserialize;
use std::collections::HashMap;
use std::fmt;
use std::fs;
use std::path::{Path, PathBuf};
use std::str::FromStr;

use crate::physics::ion::parse_particle_spec;
use crate::physics::{MaterialKind, ParticleKind};

/// Heavy-ion (GCR) environment files — OLTARIS BON2020 and CREME96.
pub mod hi_env;

#[derive(Debug, Clone, Deserialize)]
pub struct SimulationConfig {
    pub source: SourceConfig,
    pub geometry: GeometryConfig,
    pub scoring: ScoringConfig,
    pub physics: PhysicsConfig,
    #[serde(default)]
    pub transport: TransportConfig,
    /// User-defined multigroup energy meshes (`ilog` / `ilin`).
    #[serde(default)]
    pub energy_groups: EnergyGroupsConfig,
    /// Optional ray-trace sectoring configuration (`RAYTRACE` deck card).
    #[serde(default)]
    pub raytrace: Option<RaytraceConfig>,
    /// Named dose-depth curves from `RAYTRACE_CURVE` deck cards.
    #[serde(default)]
    pub raytrace_curves: HashMap<String, PathBuf>,
    /// Named spectrum-depth tables from `RAYTRACE_SPECTRUM` deck cards.
    #[serde(default)]
    pub raytrace_spectra: HashMap<String, PathBuf>,
    /// MCNP cell/surface geometry for `RAYTRACE GEOMETRY=MCNP` (`geometry_3d`).
    #[serde(default)]
    pub mcnp_geometry: Option<McnpGeometryConfig>,
}

/// MCNP-format CSG geometry embedded in or referenced from a deck.
#[derive(Debug, Clone, Default, Deserialize)]
pub struct McnpGeometryConfig {
    /// Inline MCNP cell/surface/detector lines (`MCNP_GEOMETRY BEGIN` … `END`).
    #[serde(default)]
    pub inline_text: String,
    /// External `.mcnp` geometry file (`MCNP_GEOMETRY FILE=…`).
    #[serde(default)]
    pub file: Option<PathBuf>,
    /// Map MCNP material-card numbers (`m1`, `m2`, …) to [`MaterialKind`].
    #[serde(default)]
    pub material_map: HashMap<usize, MaterialKind>,
}

impl McnpGeometryConfig {
    /// Resolved geometry text: inline block plus optional file contents.
    pub fn resolved_text(&self, deck_dir: Option<&Path>) -> Result<String> {
        let mut text = self.inline_text.clone();
        if let Some(path) = &self.file {
            let resolved = if path.is_absolute() {
                path.clone()
            } else if let Some(dir) = deck_dir {
                dir.join(path)
            } else {
                path.clone()
            };
            let file_text = fs::read_to_string(&resolved)
                .with_context(|| format!("read MCNP geometry file {}", resolved.display()))?;
            if !text.is_empty() && !text.ends_with('\n') {
                text.push('\n');
            }
            text.push_str(&file_text);
        }
        if text.trim().is_empty() {
            bail!("MCNP geometry is empty");
        }
        Ok(text)
    }
}

/// Multigroup energy structure for each coupled particle block.
#[derive(Debug, Clone, Default, Deserialize)]
pub struct EnergyGroupsConfig {
    #[serde(default)]
    pub hadron: Option<srtc_data::EnergyGroupSpec>,
    #[serde(default)]
    pub electron: Option<srtc_data::EnergyGroupSpec>,
    #[serde(default)]
    pub photon: Option<srtc_data::EnergyGroupSpec>,
}

impl EnergyGroupsConfig {
    pub fn to_srtc_config(&self) -> srtc_data::EnergyGroupConfig {
        srtc_data::EnergyGroupConfig {
            hadron: self.hadron.clone(),
            electron: self.electron.clone(),
            photon: self.photon.clone(),
            neutron: None,
        }
    }

    pub fn is_empty(&self) -> bool {
        self.hadron.is_none() && self.electron.is_none() && self.photon.is_none()
    }
}

/// Maximum energy [MeV] tabulated in deck/TOML source spectra (inline or CSV paths).
pub fn max_spectrum_energy_mev(config: &SimulationConfig) -> Option<f64> {
    spectrum_energy_caps(config).global_max()
}

/// Species-specific spectrum maximum energies for multigroup `e_max` defaults.
pub fn spectrum_energy_caps(config: &SimulationConfig) -> srtc_data::SpectrumEnergyCaps {
    let mut electron_mev = None;
    let mut proton_mev = None;
    let sources = config.source.particle_sources().unwrap_or_default();
    for spec in &sources {
        let max_e = max_energy_from_particle_source(spec);
        if max_e.is_none() {
            continue;
        }
        let e = max_e.unwrap();
        if uses_electron_spectrum_cap(spec.particle) {
            electron_mev = Some(electron_mev.map_or(e, |m: f64| m.max(e)));
        } else {
            proton_mev = Some(proton_mev.map_or(e, |m: f64| m.max(e)));
        }
    }
    srtc_data::SpectrumEnergyCaps {
        electron_mev,
        proton_mev,
    }
}

fn uses_electron_spectrum_cap(particle: ParticleKind) -> bool {
    matches!(particle, ParticleKind::Electron | ParticleKind::Photon)
}

fn max_energy_from_particle_source(spec: &ParticleSourceSpec) -> Option<f64> {
    let mut max_e = srtc_data::max_particle_energy_from_spectrum(
        spec.inline_spectrum.iter().map(|pt| pt.energy_mev),
    );
    if !spec.spectrum_csv.is_empty() && !spec.spectrum_csv.eq_ignore_ascii_case("inline") {
        if let Ok(text) = fs::read_to_string(&spec.spectrum_csv) {
            for line in text.lines() {
                let line = line.trim();
                if line.is_empty() || line.starts_with('#') {
                    continue;
                }
                if let Some(e) = line
                    .split_whitespace()
                    .next()
                    .and_then(|t| t.parse::<f64>().ok())
                    .filter(|e| *e > 0.0)
                {
                    max_e = Some(max_e.map_or(e, |m: f64| m.max(e)));
                }
            }
        }
    }
    max_e
}

#[derive(Debug, Clone, Deserialize)]
pub struct SourceConfig {
    pub particle: ParticleKind,
    #[serde(default)]
    pub spectrum_csv: String,
    #[serde(default = "default_spectrum_unit")]
    pub spectrum_unit: String,
    #[serde(default = "default_spectrum_form")]
    pub spectrum_form: String,
    #[serde(default = "default_spectrum_interpolation")]
    pub spectrum_interpolation: String,
    #[serde(default)]
    pub inline_spectrum: Vec<SpectrumPoint>,
    #[serde(default)]
    pub spectra: Vec<ParticleSourceSpec>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct ParticleSourceSpec {
    pub particle: ParticleKind,
    #[serde(default)]
    pub spectrum_csv: String,
    #[serde(default = "default_spectrum_unit")]
    pub spectrum_unit: String,
    #[serde(default = "default_spectrum_form")]
    pub spectrum_form: String,
    #[serde(default = "default_spectrum_interpolation")]
    pub spectrum_interpolation: String,
    #[serde(default)]
    pub inline_spectrum: Vec<SpectrumPoint>,
}

impl SourceConfig {
    pub fn particle_sources(&self) -> Result<Vec<ParticleSourceSpec>> {
        if !self.spectra.is_empty() {
            return Ok(self.spectra.clone());
        }
        Ok(vec![ParticleSourceSpec {
            particle: self.particle,
            spectrum_csv: self.spectrum_csv.clone(),
            spectrum_unit: self.spectrum_unit.clone(),
            spectrum_form: self.spectrum_form.clone(),
            spectrum_interpolation: self.spectrum_interpolation.clone(),
            inline_spectrum: self.inline_spectrum.clone(),
        }])
    }
}

#[derive(Debug, Clone, Deserialize)]
pub struct SpectrumPoint {
    pub energy_mev: f64,
    pub value: f64,
}

/// Refuse a spectrum point that cannot be a flux at an energy. `at` says where
/// it was read from. Such points used to be dropped, and one `nan` in four
/// changed a dose sixfold without a word (#152). Zero is allowed: exports pad
/// the ends of their energy grid with it, and the readers leave those out.
pub fn check_spectrum_point(energy_mev: f64, value: f64, at: impl std::fmt::Display) -> Result<()> {
    for (what, v) in [("energy", energy_mev), ("flux", value)] {
        if !v.is_finite() {
            bail!("{at}: the {what} is not a number ({v})");
        }
        if v < 0.0 {
            bail!("{at}: the {what} is negative ({v})");
        }
    }
    Ok(())
}

#[derive(Debug, Clone, Deserialize)]
pub struct GeometryConfig {
    pub shield_material: MaterialKind,
    pub detector_material: MaterialKind,
    pub detector_thickness_cm: f64,
    #[serde(default)]
    pub layers: Vec<ShieldLayer>,
    /// Explicit mass densities from `MATERIAL DENSITY_G_CM3=` cards, keyed by material name.
    #[serde(default)]
    pub material_densities: HashMap<String, f64>,
    /// Deck name from `DETECTOR MATERIAL=...` for density lookup.
    #[serde(default)]
    pub detector_material_name: String,
}

impl GeometryConfig {
    pub fn density_g_cm3(&self, material_name: &str, kind: MaterialKind) -> f64 {
        self.material_densities
            .get(&material_name.to_ascii_uppercase())
            .copied()
            .unwrap_or_else(|| kind.density_g_cm3())
    }

    pub fn detector_density_g_cm3(&self) -> f64 {
        if self.detector_material_name.is_empty() {
            self.detector_material.density_g_cm3()
        } else {
            self.density_g_cm3(&self.detector_material_name, self.detector_material)
        }
    }
}

#[derive(Debug, Clone, Deserialize)]
pub struct ShieldLayer {
    #[serde(default)]
    pub order: usize,
    pub material: MaterialKind,
    pub thickness_g_cm2: f64,
}

#[derive(Debug, Clone, Deserialize)]
pub struct ScoringConfig {
    #[serde(default = "default_detector_area_cm2")]
    pub detector_area_cm2: f64,
    #[serde(default)]
    pub detector_mass_kg: Option<f64>,
    /// Optional semiconductor (si/gaas/ge/gan) for a displacement-damage-dose
    /// tally. When set, a run folds the transported proton/electron spectrum with
    /// the material's NIEL curve and writes `<stem>_ddd.csv`.
    #[serde(default)]
    pub ddd_material: Option<String>,
    /// Optional NIEL CSV override for the proton channel (SR-NIEL export).
    #[serde(default)]
    pub ddd_niel_proton_csv: Option<String>,
    /// Optional NIEL CSV override for the electron channel.
    #[serde(default)]
    pub ddd_niel_electron_csv: Option<String>,
    /// Energy-dependent response multipliers (PHITS-`[Multiplier]`-style). Each
    /// folds the transported fluence with an energy→response table and is written
    /// to `<stem>_multipliers.csv`. Sourced from `MULTIPLIER` deck cards.
    #[serde(default)]
    pub multipliers: Vec<MultiplierDeckSpec>,
}

/// Serde-friendly deck form of a response multiplier, resolved to a
/// `damage::MultiplierSpec` at run time. `response` encodes the source:
/// `bio_dose` | `ddd:<material>` | `file:<path>` | `pairs:e1:v1,e2:v2,…`.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct MultiplierDeckSpec {
    pub name: String,
    #[serde(default = "default_multiplier_particle")]
    pub particle: String,
    pub response: String,
}

fn default_multiplier_particle() -> String {
    "proton".to_string()
}

impl Default for ScoringConfig {
    fn default() -> Self {
        Self {
            detector_area_cm2: default_detector_area_cm2(),
            detector_mass_kg: None,
            ddd_material: None,
            ddd_niel_proton_csv: None,
            ddd_niel_electron_csv: None,
            multipliers: Vec::new(),
        }
    }
}

impl ScoringConfig {
    pub fn detector_mass_kg(&self, geometry: &GeometryConfig) -> f64 {
        self.detector_mass_kg.unwrap_or_else(|| {
            geometry.detector_density_g_cm3()
                * geometry.detector_thickness_cm
                * self.detector_area_cm2
                * 1.0e-3
        })
    }
}

#[derive(Debug, Clone, Deserialize)]
pub struct PhysicsConfig {
    /// Pointwise library directory (resolved relative to the config file).
    pub data_dir: String,
    /// Library provider label. A value containing `jendl` (or a `data_dir`
    /// whose name does) lets `srtc run` build missing per-material libraries
    /// on demand from a source checkout.
    #[serde(default = "default_provider")]
    pub provider: String,
    /// Parsed (`PHYSICS STOPPING=`) but not read by the transport, which
    /// always uses total stopping power.
    #[serde(default = "default_stopping_mode")]
    pub stopping_mode: String,
    /// Parsed (`PHYSICS EFFECTIVE_CHARGE_SCALING=`) but not read: helium reads
    /// the ASTAR alpha curve and z > 2 ions are bare-charge z²·S_p(E/A)
    /// (`PhysicsTables::stopping_power`).
    #[serde(default)]
    pub allow_effective_charge_scaling: bool,
}

/// Primary transport/scoring engine for a deck run.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum TransportMethod {
    #[default]
    MonteCarlo,
    /// 3D multigroup Monte Carlo forward (`srtc mc3d`, `workflow = pure_forward`).
    Mc3dForward,
    /// 3D multigroup Monte Carlo adjoint (`srtc mc3d`, `workflow = pure_adjoint`).
    Mc3dAdjoint,
    /// Solid-angle ray-trace (`srtc raytrace`): per-ray, per-material
    /// deterministic transport of the SOURCE spectra (`raytrace::deterministic`).
    Raytrace,
}

/// Geometry model for [`RaytraceConfig`] path-length integration.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum RaytraceGeometry {
    /// Concentric spherical shell; detector at centre sees constant chord depth.
    #[default]
    Sphere,
    /// 1-D slab stack with slant depth scaled by 1/|cos θ| (normal = +z).
    SlabStack,
    /// Multi-material layer stack (same slant-depth rules as [`SlabStack`]).
    LayeredStack,
    /// CSG spherical Al shell built from deck layers (`geometry_3d` feature).
    Csg,
    /// Cubic block centered on the detector; slant depth varies with direction.
    Cube,
    /// MCNP cell/surface CSG from [`McnpGeometryConfig`] (`geometry_3d` feature).
    Mcnp,
}

/// Ray-trace primary output. Both modes run the same per-material
/// deterministic transport of the SOURCE spectra; they differ only in which
/// table is written first.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum RaytraceMode {
    /// Detector dose row; spectra, LET and thickness go to sidecars.
    #[default]
    Dose,
    /// Fan-averaged transmitted spectra (filtered to `spectrum_particle` when
    /// set); the dose row goes to a sidecar.
    Spectrum,
}

/// Ray-trace sectoring parameters from a `RAYTRACE` deck card.
#[derive(Debug, Clone, Deserialize)]
pub struct RaytraceConfig {
    #[serde(default = "default_raytrace_n_azimuth")]
    pub n_azimuth: usize,
    #[serde(default = "default_raytrace_n_polar")]
    pub n_polar: usize,
    #[serde(default)]
    pub mode: RaytraceMode,
    /// Path to tabulated dose-vs-depth curve (depth in g/cm² unless
    /// `depth_in_mm`). Optional cross-check only (`curve_dose_rad_day`): it is
    /// read at each ray's total depth, so it ignores the path's materials.
    pub dose_curve: Option<PathBuf>,
    /// Named curve from [`SimulationConfig::raytrace_curves`] (`RAYTRACE CURVE=`).
    #[serde(default)]
    pub curve_name: Option<String>,
    /// Path to spectrum-vs-depth table or directory of per-depth CSVs.
    /// Accepted but not used by `srtc raytrace` (`MODE=SPECTRUM` transports the
    /// SOURCE spectra per material and says so when this is set); still read by
    /// `RaytraceSpectrumRunner` / `load_spectrum_for_config`.
    pub spectrum_curve: Option<PathBuf>,
    /// Named spectrum table from [`SimulationConfig::raytrace_spectra`]; same
    /// status as `spectrum_curve`.
    #[serde(default)]
    pub spectrum_curve_name: Option<String>,
    /// `MODE=SPECTRUM` output filter: write only this species' transmitted
    /// spectrum (every species when `None`).
    #[serde(default)]
    pub spectrum_particle: Option<ParticleKind>,
    /// Reference depth [g/cm²] when `spectrum_curve` is a single-depth CSV
    /// (legacy table path only).
    #[serde(default)]
    pub spectrum_reference_depth_g_cm2: Option<f64>,
    #[serde(default)]
    pub geometry: RaytraceGeometry,
    #[serde(default = "default_raytrace_detector_position")]
    pub detector_position_cm: [f64; 3],
    #[serde(default = "default_raytrace_source_extent")]
    pub source_extent_cm: f64,
    /// When true, depth column in `dose_curve` is Al thickness [mm].
    #[serde(default)]
    pub depth_in_mm: bool,
    /// Log-log interpolation between curve points (default: linear).
    #[serde(default)]
    pub log_log_interpolation: bool,
    /// `DETERMINISTIC=1` on the deck. Redundant: `srtc raytrace` always runs the
    /// deterministic per-ray transport (`raytrace::deterministic`), which needs
    /// the deck's SPECTRUM block(s) and `PHYSICS DATA_DIR`. Kept so old decks
    /// still parse.
    #[serde(default)]
    pub deterministic: bool,
    /// `DETECTOR_NORMAL_X/Y/Z` on the RAYTRACE card: the detector is a FLAT
    /// layer with this normal (a solar cell, a film), `DETECTOR THICKNESS_CM`
    /// thick along it. A ray at angle theta to the normal then crosses
    /// thickness / |cos theta| of detector. Unset (the default), the detector
    /// is compact: one thickness in every direction. The two differ only for
    /// particles that stop in the detector (`docs/PLASMA_SPECTRA.md`).
    #[serde(default)]
    pub detector_normal: Option<[f64; 3]>,
}

fn default_raytrace_n_azimuth() -> usize {
    180
}

fn default_raytrace_n_polar() -> usize {
    90
}

fn default_raytrace_detector_position() -> [f64; 3] {
    [0.0, 0.0, 0.0]
}

fn default_raytrace_source_extent() -> f64 {
    50.0
}

impl FromStr for RaytraceGeometry {
    type Err = anyhow::Error;

    fn from_str(value: &str) -> Result<Self> {
        match value.trim().to_ascii_lowercase().replace('-', "_").as_str() {
            "sphere" | "spherical" | "spherical_4pi" | "4pi" | "shell" => Ok(Self::Sphere),
            "slab" | "slab_stack" | "layers" | "layer_stack" | "infinite_slab" => {
                Ok(Self::SlabStack)
            }
            "layered" | "layered_stack" | "multi_material" | "multimaterial" => {
                Ok(Self::LayeredStack)
            }
            "csg" | "mc3d" | "3d" => Ok(Self::Csg),
            "cube" | "box" | "cubic" => Ok(Self::Cube),
            "mcnp" | "csg_mcnp" | "cells" => Ok(Self::Mcnp),
            other => bail!("unknown raytrace geometry '{other}'"),
        }
    }
}

impl<'de> Deserialize<'de> for RaytraceGeometry {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: serde::Deserializer<'de>,
    {
        let value = String::deserialize(deserializer)?;
        Self::from_str(&value).map_err(serde::de::Error::custom)
    }
}

impl FromStr for RaytraceMode {
    type Err = anyhow::Error;

    fn from_str(value: &str) -> Result<Self> {
        match value.trim().to_ascii_lowercase().replace('-', "_").as_str() {
            "dose" | "dose_depth" | "depth" => Ok(Self::Dose),
            "spectrum" | "spectra" | "fluence" => Ok(Self::Spectrum),
            other => bail!("unknown raytrace mode '{other}'"),
        }
    }
}

impl<'de> Deserialize<'de> for RaytraceMode {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: serde::Deserializer<'de>,
    {
        let value = String::deserialize(deserializer)?;
        Self::from_str(&value).map_err(serde::de::Error::custom)
    }
}

#[derive(Debug, Clone, Deserialize)]
pub struct TransportConfig {
    /// Tracking floor [MeV, total kinetic energy] for protons, neutrons and
    /// every other non-lepton (`TRANSPORT EMIN_MEV`, default 0.1). Ions with
    /// A ≥ 2 use the larger of this and `ion_min_energy_mev_per_nucleon × A`.
    #[serde(default = "default_min_energy")]
    pub min_energy_mev: f64,
    /// Heavy-ion tracking cut, in kinetic energy **per nucleon** [MeV/u].
    ///
    /// An ion below this is dropped from transport and from every LET tally:
    /// its residual range is microscopic (Fe-56 at 10 MeV/u ranges ~0.03 g/cm²),
    /// so it cannot cross a shield or reach a sensitive volume, but because LET
    /// rises as an ion slows it would otherwise dominate the top of the LET
    /// spectrum with tracks that go nowhere. 10 MeV/u is the CREME96 convention.
    ///
    /// Applies to ions with A ≥ 2 only — protons keep `min_energy_mev`, since a
    /// 10 MeV cut on protons would discard the bulk of shallow proton dose.
    #[serde(default = "default_ion_min_energy_per_nucleon")]
    pub ion_min_energy_mev_per_nucleon: f64,
    /// Electron tracking cut [MeV] (default 1 keV).
    #[serde(default = "default_electron_energy_cut_mev")]
    pub electron_energy_cut_mev: f64,
    /// Electron range cut [µm of the current material] (default 1 µm): an
    /// electron whose CSDA range is shorter is stopped (`ParticleCuts::is_electron_cut`).
    #[serde(default = "default_electron_range_cut_um")]
    pub electron_range_cut_um: f64,
    /// Photon tracking cut [MeV] (default 1 keV).
    #[serde(default = "default_photon_energy_cut_mev")]
    pub photon_energy_cut_mev: f64,
    /// Safety cap on continuous steps per history (all tracks combined).
    #[serde(default = "default_max_steps")]
    pub max_steps_per_history: usize,
    /// Fraction of the current energy a charged particle may lose in one
    /// continuous step, `Δx = step_fraction · E / S(E)` (default 0.03).
    #[serde(default = "default_step_fraction")]
    pub step_fraction: f64,
    #[serde(default)]
    pub geometry: TransportGeometry,
    #[serde(default)]
    pub method: TransportMethod,
    /// Monte Carlo history count from deck (`TRANSPORT HISTORIES=`). Meaning
    /// depends on [`HistorySamplingMode`]: per-bin count or total population.
    #[serde(default)]
    pub histories: Option<u64>,
    #[serde(default)]
    pub sampling: HistorySamplingMode,
    /// Additional transmitted-particle species to score in spectrum tallies even when
    /// they are absent from the primary source (e.g. heavy-ion fragmentation products).
    #[serde(default)]
    pub extra_spectrum_tally_particles: Vec<ParticleKind>,
    /// Transmitted-spectrum tally lower energy bound [MeV]. Defaults to 0.1 MeV.
    #[serde(default)]
    pub spectrum_tally_emin_mev: Option<f64>,
    /// Transmitted-spectrum tally upper energy bound [MeV]. Defaults to 1747.498 MeV.
    #[serde(default)]
    pub spectrum_tally_emax_mev: Option<f64>,
    /// Transmitted-spectrum tally bin count. Defaults to 96 log-spaced bins.
    #[serde(default)]
    pub spectrum_tally_bins: Option<usize>,
    /// When true, secondaries from heavy-ion primary histories score to a separate
    /// debug spectrum bucket (`hi_secondary` rows) instead of the main tallies.
    #[serde(default = "default_separate_hi_secondary_tally")]
    pub separate_hi_secondary_tally: bool,
}

impl Default for TransportConfig {
    fn default() -> Self {
        Self {
            min_energy_mev: default_min_energy(),
            ion_min_energy_mev_per_nucleon: default_ion_min_energy_per_nucleon(),
            electron_energy_cut_mev: default_electron_energy_cut_mev(),
            electron_range_cut_um: default_electron_range_cut_um(),
            photon_energy_cut_mev: default_photon_energy_cut_mev(),
            max_steps_per_history: default_max_steps(),
            step_fraction: default_step_fraction(),
            geometry: TransportGeometry::default(),
            method: TransportMethod::MonteCarlo,
            histories: None,
            sampling: HistorySamplingMode::FixedPerBin,
            extra_spectrum_tally_particles: Vec::new(),
            spectrum_tally_emin_mev: None,
            spectrum_tally_emax_mev: None,
            spectrum_tally_bins: None,
            separate_hi_secondary_tally: default_separate_hi_secondary_tally(),
        }
    }
}

fn default_separate_hi_secondary_tally() -> bool {
    true
}

/// How Monte Carlo histories are drawn from tabulated spectrum energy bins.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum HistorySamplingMode {
    /// Run a fixed number of histories in **each** adjacent spectrum energy bin
    /// (stratified sampling; default). Energy is sampled within the bin; weights
    /// normalize so the weighted sum estimates the bin integral.
    #[default]
    FixedPerBin,
    /// Draw a fixed **total** number of histories from the spectrum. Each history
    /// selects a bin with probability proportional to that bin's integrated
    /// fluence, then samples energy within the bin.
    Population,
}

impl fmt::Display for HistorySamplingMode {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::FixedPerBin => "fixed_per_bin",
            Self::Population => "population",
        })
    }
}

impl FromStr for HistorySamplingMode {
    type Err = anyhow::Error;

    fn from_str(value: &str) -> Result<Self> {
        match value.trim().to_ascii_lowercase().replace('-', "_").as_str() {
            "fixed_per_bin" | "per_bin" | "stratified" | "fixed" | "bin" => Ok(Self::FixedPerBin),
            "population" | "flux_weighted" | "weighted" | "sample" | "distribution" => {
                Ok(Self::Population)
            }
            other => bail!("unknown history sampling mode '{other}'"),
        }
    }
}

impl<'de> Deserialize<'de> for HistorySamplingMode {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: serde::Deserializer<'de>,
    {
        let value = String::deserialize(deserializer)?;
        Self::from_str(&value).map_err(serde::de::Error::custom)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum TransportGeometry {
    #[default]
    StraightAhead,
    InfiniteSlab,
    Spherical4Pi,
}

impl TransportGeometry {
    /// Scale applied to differential environment fluence for this geometry:
    /// 0.25 (the one-sided current of an isotropic field through a plane) for
    /// infinite-slab and straight-ahead, 1.0 (full 4π) for spherical-4π.
    pub fn fluence_scale(self) -> f64 {
        match self {
            Self::InfiniteSlab | Self::StraightAhead => 0.25,
            Self::Spherical4Pi => 1.0,
        }
    }
}

impl fmt::Display for TransportMethod {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::MonteCarlo => "forward_mc",
            Self::Mc3dForward => "mc3d_forward",
            Self::Mc3dAdjoint => "mc3d_adjoint",
            Self::Raytrace => "raytrace",
        })
    }
}

impl fmt::Display for TransportGeometry {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::StraightAhead => "straight_ahead",
            Self::InfiniteSlab => "infinite_slab",
            Self::Spherical4Pi => "spherical_4pi",
        })
    }
}

impl FromStr for TransportGeometry {
    type Err = anyhow::Error;

    fn from_str(value: &str) -> Result<Self> {
        match value.trim().to_ascii_lowercase().replace('-', "_").as_str() {
            "straight" | "straight_ahead" | "straightahead" | "one_d" | "1d" => {
                Ok(Self::StraightAhead)
            }
            "infinite" | "infinite_slab" | "infinite_plane" | "plane" | "isotropic_slab"
            | "isotropic" => Ok(Self::InfiniteSlab),
            "spherical" | "spherical_4pi" | "spherical4pi" | "4pi" | "solid_sphere"
            | "sphere_centre" | "sphere_center" => Ok(Self::Spherical4Pi),
            "semi_infinite" | "semi_infinite_slab" | "half_space" => bail!(
                "semi-infinite slab is a half-space backscatter/albedo setup, not a finite shield-thickness dose-depth geometry; use INFINITE_SLAB or SPHERICAL_4PI"
            ),
            other => bail!("unknown transport geometry '{other}'"),
        }
    }
}

impl<'de> Deserialize<'de> for TransportGeometry {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: serde::Deserializer<'de>,
    {
        let value = String::deserialize(deserializer)?;
        Self::from_str(&value).map_err(serde::de::Error::custom)
    }
}

impl FromStr for TransportMethod {
    type Err = anyhow::Error;

    fn from_str(value: &str) -> Result<Self> {
        match value.trim().to_ascii_lowercase().replace('-', "_").as_str() {
            "mc" | "monte_carlo" | "montecarlo" | "forward" | "forward_mc" => Ok(Self::MonteCarlo),
            "mc3d_forward" | "mc3dforward" | "3d_forward" | "forward_3d" | "mc3d_mc_forward" => {
                Ok(Self::Mc3dForward)
            }
            "mc3d_adjoint" | "mc3dadjoint" | "3d_adjoint" | "adjoint_3d" | "mc3d_mc_adjoint" => {
                Ok(Self::Mc3dAdjoint)
            }
            "raytrace" | "ray_trace" | "sectoring" => Ok(Self::Raytrace),
            other => bail!(
                "unknown transport method '{other}'; supported methods are \
                 FORWARD_MC (1D forward Monte Carlo), MC3D_FORWARD (3D forward \
                 Monte Carlo), MC3D_ADJOINT (3D adjoint Monte Carlo), and \
                 RAYTRACE (solid-angle dose-depth estimate)"
            ),
        }
    }
}

impl<'de> Deserialize<'de> for TransportMethod {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: serde::Deserializer<'de>,
    {
        let value = String::deserialize(deserializer)?;
        Self::from_str(&value).map_err(serde::de::Error::custom)
    }
}

fn default_spectrum_unit() -> String {
    "per_day_cm2_mev".to_string()
}

fn default_spectrum_form() -> String {
    "differential".to_string()
}

fn default_spectrum_interpolation() -> String {
    "log_linear".to_string()
}

fn default_min_energy() -> f64 {
    0.1
}

/// Default heavy-ion tracking cut [MeV/nucleon]. CREME96's convention, and the
/// energy below which an ion's residual range stops mattering — see
/// `TransportConfig::ion_min_energy_mev_per_nucleon`.
pub const DEFAULT_ION_MIN_MEV_PER_NUCLEON: f64 = 10.0;

fn default_ion_min_energy_per_nucleon() -> f64 {
    DEFAULT_ION_MIN_MEV_PER_NUCLEON
}

fn default_electron_energy_cut_mev() -> f64 {
    0.001
}

fn default_electron_range_cut_um() -> f64 {
    1.0
}

fn default_photon_energy_cut_mev() -> f64 {
    0.001
}

fn default_max_steps() -> usize {
    20_000
}

fn default_step_fraction() -> f64 {
    0.03
}

fn default_provider() -> String {
    "sample".to_string()
}

fn default_stopping_mode() -> String {
    "total".to_string()
}

fn default_detector_area_cm2() -> f64 {
    1.0
}

pub fn read_config(path: &Path) -> Result<SimulationConfig> {
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let base = path.parent().unwrap_or_else(|| Path::new("."));
    let mut config: SimulationConfig = if path.extension().and_then(|s| s.to_str()) == Some("toml")
        || text.trim_start().starts_with('[')
    {
        toml::from_str(&text).context("parsing TOML config")?
    } else {
        parse_novice_deck(&text).with_context(|| format!("parsing deck file {}", path.display()))?
    };
    if !config.source.spectrum_csv.is_empty()
        && !config.source.spectrum_csv.eq_ignore_ascii_case("inline")
    {
        config.source.spectrum_csv = resolve_relative(base, &config.source.spectrum_csv);
    }
    for spec in &mut config.source.spectra {
        if !spec.spectrum_csv.is_empty() && !spec.spectrum_csv.eq_ignore_ascii_case("inline") {
            spec.spectrum_csv = resolve_relative(base, &spec.spectrum_csv);
        }
    }
    config.physics.data_dir = resolve_relative(base, &config.physics.data_dir);
    if let Some(rt) = config.raytrace.as_mut() {
        if let Some(path) = rt.dose_curve.as_mut() {
            if !path.is_absolute() {
                *path = base.join(&*path);
            }
        }
        if let Some(path) = rt.spectrum_curve.as_mut() {
            if !path.is_absolute() {
                *path = base.join(&*path);
            }
        }
    }
    for path in config.raytrace_curves.values_mut() {
        if !path.is_absolute() {
            *path = base.join(&*path);
        }
    }
    for path in config.raytrace_spectra.values_mut() {
        if !path.is_absolute() {
            *path = base.join(&*path);
        }
    }
    for spec in config.source.particle_sources()? {
        validate_primary_source(spec.particle, None, "source")?;
    }
    Ok(config)
}

pub fn parse_novice_deck(text: &str) -> Result<SimulationConfig> {
    let mut spectra: Vec<ParticleSourceSpec> = Vec::new();
    let mut material_densities: HashMap<String, f64> = HashMap::new();
    let mut shield_material = None;
    let mut shield_line = None;
    let mut layers = Vec::new();
    let mut detector_material = None;
    let mut detector_material_name = String::new();
    let mut detector_line = None;
    let mut detector_thickness_cm = None;
    let mut detector_area_cm2 = default_detector_area_cm2();
    let mut detector_mass_kg = None;
    let mut multipliers: Vec<MultiplierDeckSpec> = Vec::new();
    let mut data_dir = None;
    let mut provider = default_provider();
    let mut stopping_mode = default_stopping_mode();
    let mut allow_effective_charge_scaling = false;
    let mut min_energy_mev = default_min_energy();
    let mut ion_min_energy_mev_per_nucleon = default_ion_min_energy_per_nucleon();
    let mut electron_energy_cut_mev = default_electron_energy_cut_mev();
    let mut electron_range_cut_um = default_electron_range_cut_um();
    let mut photon_energy_cut_mev = default_photon_energy_cut_mev();
    let mut max_steps_per_history = default_max_steps();
    let mut step_fraction = default_step_fraction();
    let mut transport_geometry = TransportGeometry::default();
    let mut transport_method = TransportMethod::MonteCarlo;
    let mut transport_histories = None;
    let mut history_sampling = HistorySamplingMode::FixedPerBin;
    let mut materials: HashMap<String, MaterialKind> = HashMap::new();
    let mut energy_groups = EnergyGroupsConfig::default();
    let mut raytrace: Option<RaytraceConfig> = None;
    let mut raytrace_curves: HashMap<String, PathBuf> = HashMap::new();
    let mut raytrace_spectra: HashMap<String, PathBuf> = HashMap::new();
    let mut mcnp_geometry: Option<McnpGeometryConfig> = None;
    let mut mcnp_inline = String::new();
    let mut detector_position_cm: Option<[f64; 3]> = None;

    let lines: Vec<_> = text.lines().collect();
    let mut line_no = 0usize;
    while line_no < lines.len() {
        let raw = lines[line_no];
        let line = strip_comment(raw).trim();
        if line.is_empty() {
            line_no += 1;
            continue;
        }
        let tokens = tokenize_fields(line);
        let card = tokens
            .first()
            .map(|s| s.to_ascii_uppercase())
            .ok_or_else(|| deck_err(line_no, "DECK", "empty card line"))?;
        let fields = parse_fields(tokens.iter().skip(1).map(String::as_str));
        match card.as_str() {
            "TITLE" | "END" => {}
            "MATERIAL" => {
                let name = field_value(&fields, "NAME")
                    .or_else(|| fields.get("_pos0").map(String::as_str))
                    .with_context(|| deck_context(line_no, "MATERIAL", "requires NAME"))?;
                let kind = parse_material(name).with_context(|| {
                    deck_context(line_no, "MATERIAL", format!("unknown material '{name}'"))
                })?;
                materials.insert(name.to_ascii_uppercase(), kind);
                if let Some(density) =
                    parse_optional_f64(&fields, "DENSITY_G_CM3", line_no, "MATERIAL")?
                        .or(parse_optional_f64(&fields, "DENSITY", line_no, "MATERIAL")?)
                {
                    material_densities.insert(name.to_ascii_uppercase(), density);
                }
            }
            "SPECTRUM" => {
                let spec = parse_spectrum_card(&fields, line_no, &lines, &mut line_no)?;
                spectra.push(spec);
            }
            "SOURCE" => {
                bail!(deck_context(
                    line_no,
                    "SOURCE",
                    "deprecated; use SPECTRUM with PARTICLE, optional UNIT/FORM/INTERP, and FILE or inline points"
                ));
            }
            "SHIELD" | "SLAB" | "LAYER" => {
                shield_line.get_or_insert(line_no);
                let value = field_value_required(&fields, "MATERIAL", line_no, card.as_str())?;
                let material = resolve_material(value, &materials, line_no, card.as_str())?;
                shield_material.get_or_insert(material);
                if let Some(thickness) = parse_layer_thickness_g_cm2(
                    &fields,
                    value,
                    material,
                    &material_densities,
                    line_no,
                    card.as_str(),
                )? {
                    let order = parse_optional_usize(&fields, "ORDER", line_no, card.as_str())?
                        .unwrap_or(layers.len() + 1);
                    layers.push(ShieldLayer {
                        order,
                        material,
                        thickness_g_cm2: thickness,
                    });
                }
            }
            "DETECTOR" => {
                detector_line = Some(line_no);
                let material = field_value_required(&fields, "MATERIAL", line_no, "DETECTOR")?;
                detector_material_name = material.to_ascii_uppercase();
                let resolved_material =
                    resolve_material(material, &materials, line_no, "DETECTOR")?;
                detector_material = Some(resolved_material);
                detector_thickness_cm = Some(parse_detector_thickness(
                    &fields,
                    material,
                    resolved_material,
                    &material_densities,
                    line_no,
                )?);
                if let Some(area) = parse_optional_f64(&fields, "AREA_CM2", line_no, "DETECTOR")? {
                    detector_area_cm2 = area;
                } else if let Some(area) = parse_optional_f64(&fields, "AREA", line_no, "DETECTOR")?
                {
                    detector_area_cm2 = area;
                }
                detector_mass_kg = parse_optional_f64(&fields, "MASS_KG", line_no, "DETECTOR")?;
                if let Some(x) = parse_optional_f64(&fields, "X", line_no, "DETECTOR")? {
                    let y = parse_optional_f64(&fields, "Y", line_no, "DETECTOR")?.unwrap_or(0.0);
                    let z = parse_optional_f64(&fields, "Z", line_no, "DETECTOR")?.unwrap_or(0.0);
                    detector_position_cm = Some([x, y, z]);
                } else if field_value(&fields, "POINT").is_some()
                    || fields.keys().any(|k| k.eq_ignore_ascii_case("POINT"))
                {
                    let x = parse_optional_f64(&fields, "DETECTOR_X", line_no, "DETECTOR")?
                        .or(parse_pos_f64(&fields, 0))
                        .unwrap_or(0.0);
                    let y = parse_optional_f64(&fields, "DETECTOR_Y", line_no, "DETECTOR")?
                        .or(parse_pos_f64(&fields, 1))
                        .unwrap_or(0.0);
                    let z = parse_optional_f64(&fields, "DETECTOR_Z", line_no, "DETECTOR")?
                        .or(parse_pos_f64(&fields, 2))
                        .unwrap_or(0.0);
                    detector_position_cm = Some([x, y, z]);
                }
            }
            "MULTIPLIER" => {
                // PHITS-[Multiplier]-style energy→response fold. Sources:
                //   RESPONSE=bio_dose | RESPONSE=ddd:<material> | FILE=<csv> | PAIRS=e:v,e:v
                let name =
                    field_value_required(&fields, "NAME", line_no, "MULTIPLIER")?.to_string();
                let particle = field_value(&fields, "PARTICLE")
                    .unwrap_or("proton")
                    .to_ascii_lowercase();
                let response = if let Some(v) = field_value(&fields, "RESPONSE") {
                    v.to_ascii_lowercase()
                } else if let Some(v) = field_value(&fields, "FILE") {
                    format!("file:{v}")
                } else if let Some(v) = field_value(&fields, "PAIRS") {
                    format!("pairs:{v}")
                } else {
                    bail!(deck_context(
                        line_no,
                        "MULTIPLIER",
                        "requires RESPONSE=, FILE=, or PAIRS="
                    ));
                };
                multipliers.push(MultiplierDeckSpec {
                    name,
                    particle,
                    response,
                });
            }
            "PHYSICS" => {
                data_dir = Some(
                    field_value(&fields, "DATA_DIR")
                        .or_else(|| field_value(&fields, "DATA"))
                        .unwrap_or("../data/processed")
                        .to_string(),
                );
                if let Some(value) = field_value(&fields, "PROVIDER") {
                    provider = value.to_ascii_lowercase();
                }
                if let Some(value) = field_value(&fields, "STOPPING") {
                    stopping_mode = value.to_ascii_lowercase();
                }
                if let Some(value) = field_value(&fields, "EFFECTIVE_CHARGE_SCALING") {
                    allow_effective_charge_scaling =
                        parse_bool(value, line_no, "PHYSICS", "EFFECTIVE_CHARGE_SCALING")?;
                }
            }
            "TRANSPORT" => {
                if let Some(value) = parse_optional_f64(&fields, "EMIN_MEV", line_no, "TRANSPORT")?
                {
                    min_energy_mev = value;
                } else if let Some(value) =
                    parse_optional_f64(&fields, "EMIN", line_no, "TRANSPORT")?
                {
                    min_energy_mev = value;
                }
                if let Some(value) =
                    parse_optional_f64(&fields, "ION_EMIN_MEV_PER_NUCLEON", line_no, "TRANSPORT")?
                {
                    ion_min_energy_mev_per_nucleon = value;
                } else if let Some(value) =
                    parse_optional_f64(&fields, "ION_EMIN_MEV_U", line_no, "TRANSPORT")?
                {
                    ion_min_energy_mev_per_nucleon = value;
                }
                if let Some(value) =
                    parse_optional_f64(&fields, "ELECTRON_ENERGY_CUT_KEV", line_no, "TRANSPORT")?
                {
                    electron_energy_cut_mev = value * 1.0e-3;
                } else if let Some(value) =
                    parse_optional_f64(&fields, "ELECTRON_ENERGY_CUT_MEV", line_no, "TRANSPORT")?
                {
                    electron_energy_cut_mev = value;
                }
                if let Some(value) =
                    parse_optional_f64(&fields, "ELECTRON_RANGE_CUT_UM", line_no, "TRANSPORT")?
                {
                    electron_range_cut_um = value;
                }
                if let Some(value) =
                    parse_optional_f64(&fields, "PHOTON_ENERGY_CUT_KEV", line_no, "TRANSPORT")?
                {
                    photon_energy_cut_mev = value * 1.0e-3;
                } else if let Some(value) =
                    parse_optional_f64(&fields, "PHOTON_ENERGY_CUT_MEV", line_no, "TRANSPORT")?
                {
                    photon_energy_cut_mev = value;
                }
                if let Some(value) =
                    parse_optional_usize(&fields, "MAX_STEPS", line_no, "TRANSPORT")?
                {
                    max_steps_per_history = value;
                } else if let Some(value) =
                    parse_optional_usize(&fields, "MAXSTEPS", line_no, "TRANSPORT")?
                {
                    max_steps_per_history = value;
                }
                if let Some(value) =
                    parse_optional_f64(&fields, "STEP_FRACTION", line_no, "TRANSPORT")?
                {
                    step_fraction = value;
                }
                if let Some(value) =
                    field_value(&fields, "GEOMETRY").or_else(|| field_value(&fields, "GEOM"))
                {
                    transport_geometry = TransportGeometry::from_str(value).with_context(|| {
                        deck_context(line_no, "TRANSPORT", format!("invalid GEOMETRY='{value}'"))
                    })?;
                }
                if let Some(value) = field_value(&fields, "METHOD") {
                    transport_method = TransportMethod::from_str(value).with_context(|| {
                        deck_context(line_no, "TRANSPORT", format!("invalid METHOD='{value}'"))
                    })?;
                }
                if let Some(value) = parse_optional_u64(&fields, "HISTORIES", line_no, "TRANSPORT")?
                {
                    transport_histories = Some(value);
                }
                if let Some(value) = field_value(&fields, "SAMPLING") {
                    history_sampling = HistorySamplingMode::from_str(value).with_context(|| {
                        deck_context(line_no, "TRANSPORT", format!("invalid SAMPLING='{value}'"))
                    })?;
                }
            }
            "GROUPS" | "ENERGY_GROUPS" | "ENERGYGROUPS" => {
                // Positional MCNP-style: GROUPS hadron ilog 1.0 1000.0 100
                let positional: Vec<&str> = tokens.iter().skip(1).map(String::as_str).collect();
                if positional.is_empty() {
                    bail!(deck_context(
                        line_no,
                        "GROUPS",
                        "requires particle keyword and ilog/ilin parameters"
                    ));
                }
                let line_body = positional.join(" ");
                let (particle, spec) = srtc_data::parse_energy_group_line(&line_body)
                    .with_context(|| deck_context(line_no, "GROUPS", line_body.clone()))?;
                match particle {
                    srtc_data::ParticleGroupKind::Hadron => energy_groups.hadron = Some(spec),
                    srtc_data::ParticleGroupKind::Electron => energy_groups.electron = Some(spec),
                    srtc_data::ParticleGroupKind::Photon => energy_groups.photon = Some(spec),
                }
            }
            "RAYTRACE_CURVE" => {
                let name = field_value(&fields, "NAME")
                    .with_context(|| deck_context(line_no, "RAYTRACE_CURVE", "requires NAME"))?;
                let file = field_value(&fields, "FILE")
                    .or_else(|| field_value(&fields, "CURVE"))
                    .or_else(|| field_value(&fields, "PATH"))
                    .with_context(|| deck_context(line_no, "RAYTRACE_CURVE", "requires FILE"))?;
                raytrace_curves.insert(name.to_ascii_uppercase(), PathBuf::from(file));
            }
            "RAYTRACE_SPECTRUM" => {
                let name = field_value(&fields, "NAME")
                    .with_context(|| deck_context(line_no, "RAYTRACE_SPECTRUM", "requires NAME"))?;
                let file = field_value(&fields, "FILE")
                    .or_else(|| field_value(&fields, "PATH"))
                    .with_context(|| deck_context(line_no, "RAYTRACE_SPECTRUM", "requires FILE"))?;
                raytrace_spectra.insert(name.to_ascii_uppercase(), PathBuf::from(file));
            }
            "RAYTRACE" => {
                let mut cfg = raytrace.take().unwrap_or_else(|| RaytraceConfig {
                    n_azimuth: default_raytrace_n_azimuth(),
                    n_polar: default_raytrace_n_polar(),
                    mode: RaytraceMode::default(),
                    dose_curve: None,
                    curve_name: None,
                    spectrum_curve: None,
                    spectrum_curve_name: None,
                    spectrum_particle: None,
                    spectrum_reference_depth_g_cm2: None,
                    geometry: RaytraceGeometry::default(),
                    detector_position_cm: default_raytrace_detector_position(),
                    source_extent_cm: default_raytrace_source_extent(),
                    depth_in_mm: false,
                    log_log_interpolation: false,
                    deterministic: false,
                    detector_normal: None,
                });
                if let Some(value) =
                    parse_optional_usize(&fields, "N_AZIMUTH", line_no, "RAYTRACE")?.or(
                        parse_optional_usize(&fields, "AZIMUTH", line_no, "RAYTRACE")?,
                    )
                {
                    cfg.n_azimuth = value;
                }
                if let Some(value) = parse_optional_usize(&fields, "N_POLAR", line_no, "RAYTRACE")?
                    .or(parse_optional_usize(&fields, "POLAR", line_no, "RAYTRACE")?)
                {
                    cfg.n_polar = value;
                }
                if let Some(value) =
                    field_value(&fields, "DOSE_CURVE").or_else(|| field_value(&fields, "FILE"))
                {
                    cfg.dose_curve = Some(PathBuf::from(value));
                }
                if let Some(value) =
                    field_value(&fields, "CURVE").or_else(|| field_value(&fields, "CURVE_NAME"))
                {
                    cfg.curve_name = Some(value.to_ascii_uppercase());
                }
                if let Some(value) =
                    field_value(&fields, "MODE").or_else(|| field_value(&fields, "RAYTRACE_MODE"))
                {
                    cfg.mode = RaytraceMode::from_str(value).with_context(|| {
                        deck_context(line_no, "RAYTRACE", format!("invalid MODE='{value}'"))
                    })?;
                }
                if field_value(&fields, "SPECTRUM_CURVE").is_some()
                    || field_value(&fields, "SPECTRUM_FILE").is_some()
                {
                    cfg.mode = RaytraceMode::Spectrum;
                }
                if let Some(value) = field_value(&fields, "SPECTRUM_CURVE")
                    .or_else(|| field_value(&fields, "SPECTRUM_FILE"))
                {
                    cfg.spectrum_curve = Some(PathBuf::from(value));
                }
                // `SPECTRUM=` is overloaded: a path (legacy table), `proton` /
                // `neutron` (output filter), or anything else as a named legacy
                // table. Only p/n are taken as a filter — a holdover from the
                // p/n spectrum-vs-depth tables — so `SPECTRUM=electron` becomes
                // an (unused) table name; `SPECTRUM_PARTICLE=` accepts any species.
                if let Some(value) = field_value(&fields, "SPECTRUM")
                    .or_else(|| field_value(&fields, "SPECTRUM_NAME"))
                {
                    if value.contains('/') || value.contains('\\') || value.ends_with(".csv") {
                        cfg.spectrum_curve = Some(PathBuf::from(value));
                        cfg.mode = RaytraceMode::Spectrum;
                    } else if let Ok(particle) = ParticleKind::from_str(value) {
                        if matches!(particle, ParticleKind::Proton | ParticleKind::Neutron) {
                            cfg.spectrum_particle = Some(particle);
                            cfg.mode = RaytraceMode::Spectrum;
                        } else {
                            cfg.spectrum_curve_name = Some(value.to_ascii_uppercase());
                            cfg.mode = RaytraceMode::Spectrum;
                        }
                    } else {
                        cfg.spectrum_curve_name = Some(value.to_ascii_uppercase());
                        cfg.mode = RaytraceMode::Spectrum;
                    }
                }
                if let Some(value) = field_value(&fields, "SPECTRUM_PARTICLE") {
                    cfg.spectrum_particle =
                        Some(ParticleKind::from_str(value).with_context(|| {
                            deck_context(line_no, "RAYTRACE", format!("invalid particle '{value}'"))
                        })?);
                }
                if let Some(value) =
                    parse_optional_f64(&fields, "SPECTRUM_DEPTH_G_CM2", line_no, "RAYTRACE")?
                {
                    cfg.spectrum_reference_depth_g_cm2 = Some(value);
                }
                if let Some(value) = field_value(&fields, "GEOMETRY") {
                    cfg.geometry = RaytraceGeometry::from_str(value).with_context(|| {
                        deck_context(line_no, "RAYTRACE", format!("invalid GEOMETRY='{value}'"))
                    })?;
                }
                let mut normal = [0.0f64; 3];
                let mut any_normal = false;
                for (axis, key) in [
                    "DETECTOR_NORMAL_X",
                    "DETECTOR_NORMAL_Y",
                    "DETECTOR_NORMAL_Z",
                ]
                .into_iter()
                .enumerate()
                {
                    if let Some(value) = parse_optional_f64(&fields, key, line_no, "RAYTRACE")? {
                        normal[axis] = value;
                        any_normal = true;
                    }
                }
                if any_normal {
                    if normal.iter().map(|c| c * c).sum::<f64>() <= 0.0 {
                        bail!(deck_context(
                            line_no,
                            "RAYTRACE",
                            "DETECTOR_NORMAL_X/Y/Z must not all be zero".to_string()
                        ));
                    }
                    cfg.detector_normal = Some(normal);
                }
                if let Some(value) = parse_optional_f64(&fields, "DETECTOR_X", line_no, "RAYTRACE")?
                {
                    cfg.detector_position_cm[0] = value;
                }
                if let Some(value) = parse_optional_f64(&fields, "DETECTOR_Y", line_no, "RAYTRACE")?
                {
                    cfg.detector_position_cm[1] = value;
                }
                if let Some(value) = parse_optional_f64(&fields, "DETECTOR_Z", line_no, "RAYTRACE")?
                {
                    cfg.detector_position_cm[2] = value;
                }
                if let Some(value) =
                    parse_optional_f64(&fields, "SOURCE_EXTENT_CM", line_no, "RAYTRACE")?
                {
                    cfg.source_extent_cm = value;
                }
                if let Some(value) = field_value(&fields, "DEPTH_UNIT") {
                    cfg.depth_in_mm = matches!(
                        value.to_ascii_lowercase().as_str(),
                        "mm" | "depth_mm" | "millimeter" | "millimetre"
                    );
                }
                if let Some(value) = field_value(&fields, "DEPTH_IN_MM") {
                    cfg.depth_in_mm = deck_flag(value);
                }
                if let Some(value) = field_value(&fields, "DETERMINISTIC") {
                    cfg.deterministic = deck_flag(value);
                }
                if let Some(value) = field_value(&fields, "INTERP") {
                    cfg.log_log_interpolation = matches!(
                        value.to_ascii_lowercase().as_str(),
                        "log" | "log_log" | "loglog"
                    );
                }
                raytrace = Some(cfg);
                transport_method = TransportMethod::Raytrace;
            }
            "MCNP_GEOMETRY" | "MCNP" => {
                if let Some(path) =
                    field_value(&fields, "FILE").or_else(|| field_value(&fields, "PATH"))
                {
                    let entry = mcnp_geometry.get_or_insert_with(McnpGeometryConfig::default);
                    entry.file = Some(PathBuf::from(path));
                } else if field_value(&fields, "BEGIN").is_some()
                    || fields
                        .get("_pos0")
                        .map(|s| s.eq_ignore_ascii_case("BEGIN"))
                        .unwrap_or(false)
                {
                    line_no += 1;
                    let mut found_end = false;
                    while line_no < lines.len() {
                        let block_line = strip_comment(lines[line_no]).trim();
                        if block_line.eq_ignore_ascii_case("END")
                            || block_line.eq_ignore_ascii_case("END_MCNP_GEOMETRY")
                            || block_line.eq_ignore_ascii_case("END MCNP_GEOMETRY")
                        {
                            found_end = true;
                            break;
                        }
                        if !block_line.is_empty() {
                            if let Some(card) = block_line.split_whitespace().next() {
                                if is_deck_card(card) {
                                    bail!(deck_context(
                                        line_no,
                                        "MCNP_GEOMETRY",
                                        format!("missing END before '{card}'")
                                    ));
                                }
                            }
                            mcnp_inline.push_str(block_line);
                            mcnp_inline.push('\n');
                        }
                        line_no += 1;
                    }
                    if !found_end {
                        bail!(deck_context(line_no, "MCNP_GEOMETRY", "missing END"));
                    }
                } else {
                    bail!(deck_context(
                        line_no,
                        "MCNP_GEOMETRY",
                        "requires FILE=path or BEGIN … END block"
                    ));
                }
            }
            "MCNP_MATERIAL" | "MCELL" => {
                let id = parse_optional_usize(&fields, "ID", line_no, card.as_str())?
                    .or_else(|| parse_pos_usize(&fields, 0))
                    .with_context(|| {
                        deck_context(line_no, card.as_str(), "requires ID or positional id")
                    })?;
                let material_name = field_value(&fields, "MATERIAL")
                    .or_else(|| field_value(&fields, "NAME"))
                    .or_else(|| parse_pos_str(&fields, 1))
                    .with_context(|| {
                        deck_context(line_no, card.as_str(), "requires MATERIAL=name")
                    })?;
                let kind = resolve_material(material_name, &materials, line_no, card.as_str())?;
                let entry = mcnp_geometry.get_or_insert_with(McnpGeometryConfig::default);
                entry.material_map.insert(id, kind);
            }
            "SURFACES" => {
                line_no += 1;
                while line_no < lines.len() {
                    let block_line = strip_comment(lines[line_no]).trim();
                    if block_line.is_empty() {
                        line_no += 1;
                        continue;
                    }
                    if let Some(card) = block_line.split_whitespace().next() {
                        if is_deck_card(card)
                            || block_line.eq_ignore_ascii_case("END")
                            || block_line.eq_ignore_ascii_case("END_SURFACES")
                        {
                            if block_line.eq_ignore_ascii_case("END")
                                || block_line.eq_ignore_ascii_case("END_SURFACES")
                            {
                                break;
                            }
                            break;
                        }
                    }
                    mcnp_inline.push_str(block_line);
                    mcnp_inline.push('\n');
                    line_no += 1;
                }
                continue;
            }
            "CELLS" | "CELL" => {
                line_no += 1;
                while line_no < lines.len() {
                    let block_line = strip_comment(lines[line_no]).trim();
                    if block_line.is_empty() {
                        line_no += 1;
                        continue;
                    }
                    if let Some(card) = block_line.split_whitespace().next() {
                        if is_deck_card(card)
                            || block_line.eq_ignore_ascii_case("END")
                            || block_line.eq_ignore_ascii_case("END_CELLS")
                        {
                            if block_line.eq_ignore_ascii_case("END")
                                || block_line.eq_ignore_ascii_case("END_CELLS")
                            {
                                break;
                            }
                            break;
                        }
                    }
                    mcnp_inline.push_str(block_line);
                    mcnp_inline.push('\n');
                    line_no += 1;
                }
                continue;
            }
            other => bail!(deck_context(
                line_no,
                "DECK",
                format!("unknown card '{other}'")
            )),
        }
        line_no += 1;
    }
    if layers.iter().any(|layer| layer.order > 0) {
        layers.sort_by_key(|layer| layer.order);
    }

    if !mcnp_inline.is_empty() {
        let entry = mcnp_geometry.get_or_insert_with(McnpGeometryConfig::default);
        if !entry.inline_text.is_empty() && !entry.inline_text.ends_with('\n') {
            entry.inline_text.push('\n');
        }
        entry.inline_text.push_str(&mcnp_inline);
    }

    if let (Some(rt), Some(pos)) = (&mut raytrace, detector_position_cm) {
        if rt.detector_position_cm == default_raytrace_detector_position() {
            rt.detector_position_cm = pos;
        }
    }

    let source = if spectra.is_empty() {
        bail!("at least one SPECTRUM card is required");
    } else {
        SourceConfig {
            particle: spectra[0].particle,
            spectrum_csv: String::new(),
            spectrum_unit: default_spectrum_unit(),
            spectrum_form: default_spectrum_form(),
            spectrum_interpolation: default_spectrum_interpolation(),
            inline_spectrum: Vec::new(),
            spectra,
        }
    };

    Ok(SimulationConfig {
        source,
        geometry: GeometryConfig {
            shield_material: shield_material.with_context(|| {
                shield_line
                    .map(|line| deck_context(line, "SHIELD", "MATERIAL is required"))
                    .unwrap_or_else(|| "SHIELD card is required".to_string())
            })?,
            detector_material: detector_material.with_context(|| {
                detector_line
                    .map(|line| deck_context(line, "DETECTOR", "MATERIAL is required"))
                    .unwrap_or_else(|| "DETECTOR card is required".to_string())
            })?,
            detector_thickness_cm: detector_thickness_cm.with_context(|| {
                detector_line
                    .map(|line| {
                        deck_context(line, "DETECTOR", "THICKNESS_CM (or THICKNESS) is required")
                    })
                    .unwrap_or_else(|| "DETECTOR THICKNESS_CM is required".to_string())
            })?,
            layers,
            material_densities,
            detector_material_name,
        },
        scoring: ScoringConfig {
            detector_area_cm2,
            detector_mass_kg,
            multipliers,
            ..Default::default()
        },
        physics: PhysicsConfig {
            data_dir: data_dir.unwrap_or_else(|| "../data/processed".to_string()),
            provider,
            stopping_mode,
            allow_effective_charge_scaling,
        },
        transport: TransportConfig {
            min_energy_mev,
            ion_min_energy_mev_per_nucleon,
            electron_energy_cut_mev,
            electron_range_cut_um,
            photon_energy_cut_mev,
            max_steps_per_history,
            step_fraction,
            geometry: transport_geometry,
            method: transport_method,
            histories: transport_histories,
            sampling: history_sampling,
            extra_spectrum_tally_particles: Vec::new(),
            spectrum_tally_emin_mev: None,
            spectrum_tally_emax_mev: None,
            spectrum_tally_bins: None,
            separate_hi_secondary_tally: default_separate_hi_secondary_tally(),
        },
        energy_groups,
        raytrace,
        raytrace_curves,
        raytrace_spectra,
        mcnp_geometry,
    })
}

fn strip_comment(line: &str) -> &str {
    let trimmed = line.trim_start();
    if trimmed.starts_with('#') || trimmed.starts_with('*') || trimmed.starts_with('!') {
        return "";
    }
    line.split(['#', '!']).next().unwrap_or(line)
}

fn parse_fields<'a>(parts: impl Iterator<Item = &'a str>) -> HashMap<String, String> {
    let mut fields = HashMap::new();
    let mut pos = 0usize;
    for part in parts {
        let part = part.trim_matches('"');
        if let Some((key, value)) = part.split_once('=') {
            fields.insert(
                key.trim().to_ascii_uppercase(),
                value.trim().trim_matches('"').to_string(),
            );
        } else {
            fields.insert(format!("_pos{pos}"), part.to_string());
            pos += 1;
        }
    }
    fields
}

fn tokenize_fields(line: &str) -> Vec<String> {
    let mut tokens = Vec::new();
    let mut current = String::new();
    let mut in_quotes = false;
    for ch in line.chars() {
        match ch {
            '"' => in_quotes = !in_quotes,
            ch if ch.is_whitespace() && !in_quotes => {
                if !current.is_empty() {
                    tokens.push(std::mem::take(&mut current));
                }
            }
            _ => current.push(ch),
        }
    }
    if !current.is_empty() {
        tokens.push(current);
    }
    tokens
}

fn field_value<'a>(fields: &'a HashMap<String, String>, key: &str) -> Option<&'a str> {
    fields.get(&key.to_ascii_uppercase()).map(String::as_str)
}

/// Truthy deck flag values (`X=1`, `X=TRUE`, `X=ON`, `X=YES`).
fn deck_flag(value: &str) -> bool {
    matches!(
        value.to_ascii_lowercase().as_str(),
        "1" | "true" | "on" | "yes"
    )
}

fn deck_line_no(line_no: usize) -> usize {
    line_no + 1
}

fn deck_context(line_no: usize, section: &str, detail: impl std::fmt::Display) -> String {
    format!("line {} ({}): {}", deck_line_no(line_no), section, detail)
}

fn deck_err(line_no: usize, section: &str, detail: impl std::fmt::Display) -> anyhow::Error {
    anyhow::anyhow!(deck_context(line_no, section, detail))
}

fn field_value_required<'a>(
    fields: &'a HashMap<String, String>,
    key: &str,
    line_no: usize,
    section: &str,
) -> Result<&'a str> {
    field_value(fields, key)
        .with_context(|| deck_context(line_no, section, format!("missing field {key}")))
}

fn validate_primary_source(
    particle: ParticleKind,
    line_no: Option<usize>,
    section: &str,
) -> Result<()> {
    if particle == ParticleKind::Photon {
        let detail = "photons cannot be used as a primary source; use PROTON or ELECTRON \
            (photons are produced as secondaries during transport)";
        match line_no {
            Some(line_no) => bail!(deck_context(line_no, section, detail)),
            None => bail!("{section}: {detail}"),
        }
    }
    Ok(())
}

fn parse_material(value: &str) -> Result<MaterialKind> {
    MaterialKind::from_str(value)
}

fn resolve_material(
    value: &str,
    materials: &HashMap<String, MaterialKind>,
    line_no: usize,
    section: &str,
) -> Result<MaterialKind> {
    materials
        .get(&value.to_ascii_uppercase())
        .copied()
        .map(Ok)
        .unwrap_or_else(|| {
            parse_material(value).with_context(|| {
                deck_context(line_no, section, format!("unknown MATERIAL '{value}'"))
            })
        })
}

fn parse_f64_required(
    fields: &HashMap<String, String>,
    key: &str,
    line_no: usize,
    section: &str,
) -> Result<f64> {
    let value = field_value_required(fields, key, line_no, section)?;
    value
        .parse::<f64>()
        .with_context(|| deck_context(line_no, section, format!("invalid {key} value '{value}'")))
}

fn areal_density_from_thickness_mm(
    thickness_mm: f64,
    material_name: &str,
    material: MaterialKind,
    material_densities: &HashMap<String, f64>,
) -> Result<f64> {
    let key = material_name.to_ascii_uppercase();
    let density = material_densities
        .get(&key)
        .copied()
        .unwrap_or_else(|| material.density_g_cm3());
    Ok(density * thickness_mm / 10.0)
}

fn parse_layer_thickness_g_cm2(
    fields: &HashMap<String, String>,
    material_name: &str,
    material: MaterialKind,
    material_densities: &HashMap<String, f64>,
    line_no: usize,
    section: &str,
) -> Result<Option<f64>> {
    let areal = parse_optional_f64(fields, "THICKNESS_G_CM2", line_no, section)?
        .or(parse_optional_f64(fields, "AREAL_G_CM2", line_no, section)?)
        .or(parse_optional_f64(fields, "THICKNESS", line_no, section)?);
    let thickness_mm = parse_optional_f64(fields, "THICKNESS_MM", line_no, section)?;
    if areal.is_some() && thickness_mm.is_some() {
        bail!(deck_context(
            line_no,
            section,
            "specify either areal thickness (THICKNESS_G_CM2) or THICKNESS_MM, not both"
        ));
    }
    if let Some(thickness_mm) = thickness_mm {
        return Ok(Some(areal_density_from_thickness_mm(
            thickness_mm,
            material_name,
            material,
            material_densities,
        )?));
    }
    Ok(areal)
}

fn parse_detector_thickness(
    fields: &HashMap<String, String>,
    material_name: &str,
    material: MaterialKind,
    material_densities: &HashMap<String, f64>,
    line_no: usize,
) -> Result<f64> {
    if let Some(thickness_mm) = parse_optional_f64(fields, "THICKNESS_MM", line_no, "DETECTOR")? {
        let _ = (material_name, material, material_densities);
        return Ok(thickness_mm / 10.0);
    }
    if field_value(fields, "THICKNESS_CM").is_some() {
        parse_f64_required(fields, "THICKNESS_CM", line_no, "DETECTOR")
    } else if field_value(fields, "THICKNESS").is_some() {
        parse_f64_required(fields, "THICKNESS", line_no, "DETECTOR")
    } else {
        bail!(deck_context(
            line_no,
            "DETECTOR",
            "missing field THICKNESS_CM, THICKNESS, or THICKNESS_MM"
        ))
    }
}

fn is_deck_card(token: &str) -> bool {
    matches!(
        token.to_ascii_uppercase().as_str(),
        "TITLE"
            | "END"
            | "MATERIAL"
            | "SOURCE"
            | "SPECTRUM"
            | "SHIELD"
            | "SLAB"
            | "LAYER"
            | "DETECTOR"
            | "PHYSICS"
            | "TRANSPORT"
            | "RAYTRACE"
            | "RAYTRACE_CURVE"
            | "RAYTRACE_SPECTRUM"
            | "MCNP_GEOMETRY"
            | "MCNP"
            | "MCNP_MATERIAL"
            | "MCELL"
            | "SURFACES"
            | "CELLS"
            | "CELL"
    )
}

fn parse_pos_f64(fields: &HashMap<String, String>, index: usize) -> Option<f64> {
    fields
        .get(&format!("_pos{index}"))
        .and_then(|s| s.parse::<f64>().ok())
}

fn parse_pos_usize(fields: &HashMap<String, String>, index: usize) -> Option<usize> {
    fields
        .get(&format!("_pos{index}"))
        .and_then(|s| s.parse::<usize>().ok())
}

fn parse_pos_str(fields: &HashMap<String, String>, index: usize) -> Option<&str> {
    fields.get(&format!("_pos{index}")).map(String::as_str)
}

fn parse_optional_f64(
    fields: &HashMap<String, String>,
    key: &str,
    line_no: usize,
    section: &str,
) -> Result<Option<f64>> {
    field_value(fields, key)
        .map(|value| {
            value.parse::<f64>().with_context(|| {
                deck_context(line_no, section, format!("invalid {key} value '{value}'"))
            })
        })
        .transpose()
}

fn parse_optional_usize(
    fields: &HashMap<String, String>,
    key: &str,
    line_no: usize,
    section: &str,
) -> Result<Option<usize>> {
    field_value(fields, key)
        .map(|value| {
            value.parse::<usize>().with_context(|| {
                deck_context(line_no, section, format!("invalid {key} value '{value}'"))
            })
        })
        .transpose()
}

fn parse_optional_u64(
    fields: &HashMap<String, String>,
    key: &str,
    line_no: usize,
    section: &str,
) -> Result<Option<u64>> {
    field_value(fields, key)
        .map(|value| {
            value.parse::<u64>().with_context(|| {
                deck_context(line_no, section, format!("invalid {key} value '{value}'"))
            })
        })
        .transpose()
}

fn parse_bool(value: &str, line_no: usize, section: &str, field: &str) -> Result<bool> {
    match value.to_ascii_lowercase().as_str() {
        "true" | "yes" | "on" | "1" => Ok(true),
        "false" | "no" | "off" | "0" => Ok(false),
        _ => bail!(deck_context(
            line_no,
            section,
            format!("invalid {field} value '{value}' (expected yes/no)")
        )),
    }
}

fn spectrum_file_path(fields: &HashMap<String, String>) -> Option<&str> {
    field_value(fields, "FILE")
        .or_else(|| field_value(fields, "SPECTRUM"))
        .or_else(|| field_value(fields, "PATH"))
}

fn parse_spectrum_card(
    fields: &HashMap<String, String>,
    line_no: usize,
    lines: &[&str],
    line_no_ref: &mut usize,
) -> Result<ParticleSourceSpec> {
    let value = field_value_required(fields, "PARTICLE", line_no, "SPECTRUM")?;
    let particle = parse_particle_spec(value, fields).with_context(|| {
        deck_context(line_no, "SPECTRUM", format!("invalid PARTICLE '{value}'"))
    })?;
    validate_primary_source(particle, Some(line_no), "SPECTRUM")?;

    let unit = field_value(fields, "UNIT")
        .map(|value| value.to_ascii_lowercase())
        .unwrap_or_else(default_spectrum_unit);
    let form = field_value(fields, "FORM")
        .or_else(|| field_value(fields, "TYPE"))
        .map(|value| value.to_ascii_lowercase())
        .unwrap_or_else(default_spectrum_form);
    let interpolation = field_value(fields, "INTERP")
        .or_else(|| field_value(fields, "INTERPOLATION"))
        .map(|value| value.to_ascii_lowercase())
        .unwrap_or_else(default_spectrum_interpolation);

    if let Some(path) = spectrum_file_path(fields) {
        return Ok(ParticleSourceSpec {
            particle,
            spectrum_csv: path.to_string(),
            spectrum_unit: unit,
            spectrum_form: form,
            spectrum_interpolation: interpolation,
            inline_spectrum: Vec::new(),
        });
    }

    let mut inline_points = Vec::new();
    *line_no_ref += 1;
    let mut found_end = false;
    while *line_no_ref < lines.len() {
        let spectrum_line = strip_comment(lines[*line_no_ref]).trim();
        if spectrum_line.eq_ignore_ascii_case("END_SPECTRUM")
            || spectrum_line.eq_ignore_ascii_case("END SPECTRUM")
        {
            found_end = true;
            break;
        }
        if !spectrum_line.is_empty() {
            if let Some(card) = spectrum_line.split_whitespace().next() {
                if is_deck_card(card) {
                    bail!(deck_context(
                        *line_no_ref,
                        "SPECTRUM",
                        format!("missing END_SPECTRUM before '{card}'")
                    ));
                }
            }
            inline_points.push(parse_spectrum_point(spectrum_line, *line_no_ref)?);
        }
        *line_no_ref += 1;
    }
    if !found_end {
        bail!(deck_context(
            line_no_ref.saturating_sub(1),
            "SPECTRUM",
            "missing END_SPECTRUM"
        ));
    }
    if inline_points.is_empty() {
        bail!(deck_context(
            line_no,
            "SPECTRUM",
            "inline spectrum requires energy/value points or FILE/SPECTRUM/PATH"
        ));
    }

    Ok(ParticleSourceSpec {
        particle,
        spectrum_csv: "inline".to_string(),
        spectrum_unit: unit,
        spectrum_form: form,
        spectrum_interpolation: interpolation,
        inline_spectrum: inline_points,
    })
}

fn parse_spectrum_point(line: &str, line_no: usize) -> Result<SpectrumPoint> {
    let fields = parse_fields(line.split_whitespace());
    if let Some(energy) =
        field_value(&fields, "E_MEV").or_else(|| field_value(&fields, "ENERGY_MEV"))
    {
        let value = field_value(&fields, "VALUE")
            .or_else(|| field_value(&fields, "FLUX"))
            .or_else(|| field_value(&fields, "INTEGRAL"))
            .with_context(|| deck_context(line_no, "SPECTRUM", "spectrum point missing VALUE"))?;
        return Ok(SpectrumPoint {
            energy_mev: energy.parse().with_context(|| {
                deck_context(line_no, "SPECTRUM", format!("invalid energy '{energy}'"))
            })?,
            value: value.parse().with_context(|| {
                deck_context(line_no, "SPECTRUM", format!("invalid value '{value}'"))
            })?,
        });
    }

    let energy = fields
        .get("_pos0")
        .with_context(|| deck_context(line_no, "SPECTRUM", "spectrum point missing energy"))?;
    let value = fields
        .get("_pos1")
        .with_context(|| deck_context(line_no, "SPECTRUM", "spectrum point missing value"))?;
    Ok(SpectrumPoint {
        energy_mev: energy.parse().with_context(|| {
            deck_context(line_no, "SPECTRUM", format!("invalid energy '{energy}'"))
        })?,
        value: value.parse().with_context(|| {
            deck_context(line_no, "SPECTRUM", format!("invalid value '{value}'"))
        })?,
    })
}

fn resolve_relative(base: &Path, value: &str) -> String {
    let path = Path::new(value);
    if path.is_absolute() {
        value.to_string()
    } else {
        base.join(path).to_string_lossy().to_string()
    }
}

#[derive(Debug, Clone)]
pub struct Spectrum {
    pub points: Vec<(f64, f64)>,
    interpolation: SpectrumInterpolation,
}

#[derive(Debug, Clone, Copy)]
enum SpectrumInterpolation {
    Linear,
    LogLinear,
}

impl SpectrumInterpolation {
    fn from_str(value: &str) -> Result<Self> {
        match value.to_ascii_lowercase().as_str() {
            "linear" => Ok(Self::Linear),
            "log_linear" | "log-linear" | "loglog" | "log_log" | "log-log" => Ok(Self::LogLinear),
            other => bail!("unknown spectrum interpolation '{}'", other),
        }
    }
}

impl Spectrum {
    pub fn from_points(points: Vec<(f64, f64)>) -> Self {
        Self {
            points,
            interpolation: SpectrumInterpolation::LogLinear,
        }
    }

    pub fn load(path: &Path) -> Result<Self> {
        // The first line is a heading only when it is not a pair of numbers:
        // taking it for one regardless dropped the lowest-energy point of a
        // file without a heading.
        let mut reader = csv::ReaderBuilder::new()
            .has_headers(false)
            .from_path(path)
            .with_context(|| format!("opening spectrum {}", path.display()))?;
        let mut points = Vec::new();
        for (row, rec) in reader.records().enumerate() {
            let rec = rec.with_context(|| format!("reading spectrum {}", path.display()))?;
            let line = rec.position().map_or(0, |p| p.line());
            let at = format!("{} line {line}", path.display());
            let numeric = |i: usize| rec.get(i).is_some_and(|t| t.trim().parse::<f64>().is_ok());
            if row == 0 && !numeric(0) && !numeric(1) {
                continue;
            }
            let number = |i: usize, what: &str| -> Result<f64> {
                let text = rec
                    .get(i)
                    .with_context(|| format!("{at}: no {what} column"))?
                    .trim();
                text.parse()
                    .with_context(|| format!("{at}: invalid {what} {text:?}"))
            };
            let (e, f) = (number(0, "energy")?, number(1, "flux")?);
            check_spectrum_point(e, f, &at)?;
            if e > 0.0 && f > 0.0 {
                points.push((e, f));
            }
        }
        points.sort_by(|a, b| a.0.total_cmp(&b.0));
        Ok(Self {
            points,
            interpolation: SpectrumInterpolation::LogLinear,
        })
    }

    pub fn from_source(source: &SourceConfig) -> Result<Self> {
        let specs = source.particle_sources()?;
        if specs.len() != 1 {
            bail!(
                "source defines {} spectra; transport expects PrimarySourceMix for multi-source runs",
                specs.len()
            );
        }
        Self::from_spec(&specs[0])
    }

    pub fn from_spec(spec: &ParticleSourceSpec) -> Result<Self> {
        let interpolation = SpectrumInterpolation::from_str(&spec.spectrum_interpolation)?;
        if !spec.inline_spectrum.is_empty() {
            for (i, p) in spec.inline_spectrum.iter().enumerate() {
                let at = format!("inline {} spectrum, point {}", spec.particle, i + 1);
                check_spectrum_point(p.energy_mev, p.value, at)?;
            }
            let mut points: Vec<(f64, f64)> = spec
                .inline_spectrum
                .iter()
                .filter(|point| point.energy_mev > 0.0 && point.value >= 0.0)
                .map(|point| (point.energy_mev, point.value))
                .collect();
            points.sort_by(|a, b| a.0.total_cmp(&b.0));
            if spec.spectrum_form.eq_ignore_ascii_case("integral") {
                points = integral_to_differential(&points);
            }
            return Ok(Self {
                points,
                interpolation,
            });
        }
        if spec.spectrum_csv.is_empty() || spec.spectrum_csv.eq_ignore_ascii_case("inline") {
            bail!(
                "inline {} spectrum has no points; use FILE/SPECTRUM/PATH or add energy/value rows",
                spec.particle
            );
        }
        let mut spectrum = Self::load(Path::new(&spec.spectrum_csv))?;
        spectrum.interpolation = interpolation;
        if spec.spectrum_form.eq_ignore_ascii_case("integral") {
            spectrum.points = integral_to_differential(&spectrum.points);
        }
        Ok(spectrum)
    }

    pub fn integral(&self) -> f64 {
        self.points
            .windows(2)
            .enumerate()
            .map(|(index, _)| self.bin_integral(index))
            .sum()
    }

    pub fn interval_count(&self) -> usize {
        self.points.len().saturating_sub(1)
    }

    /// Index of the spectrum bin containing `energy_mev`, if any.
    pub fn bin_index_for_energy(&self, energy_mev: f64) -> Option<usize> {
        for bin in 0..self.interval_count() {
            let low = self.points[bin].0;
            let high = self.points[bin + 1].0;
            if energy_mev >= low && energy_mev <= high {
                return Some(bin);
            }
        }
        None
    }

    pub fn bin_integral(&self, bin_index: usize) -> f64 {
        let (e0, f0) = self.points[bin_index];
        let (e1, f1) = self.points[bin_index + 1];
        if e1 <= e0 {
            return 0.0;
        }
        match self.interpolation {
            SpectrumInterpolation::Linear => 0.5 * (f0 + f1) * (e1 - e0),
            SpectrumInterpolation::LogLinear => log_linear_bin_integral(e0, f0, e1, f1),
        }
    }

    /// Sample one history from a fixed energy bin. The returned weight is normalized so that
    /// `histories_per_bin` samples in the bin estimate the bin's contribution to the external
    /// differential spectrum integral.
    pub fn sample_in_bin<R: rand::Rng>(
        &self,
        bin_index: usize,
        histories_per_bin: u64,
        rng: &mut R,
    ) -> Option<(f64, f64)> {
        if bin_index + 1 >= self.points.len() || histories_per_bin == 0 {
            return None;
        }
        let low = self.points[bin_index].0;
        let high = self.points[bin_index + 1].0;
        if high <= low {
            return None;
        }
        let histories = histories_per_bin as f64;
        let (energy, weight_factor) = match self.interpolation {
            SpectrumInterpolation::Linear => {
                let width = high - low;
                (rng.gen_range(low..high), width)
            }
            SpectrumInterpolation::LogLinear => {
                if low <= 0.0 {
                    let width = high - low;
                    (rng.gen_range(low..high), width)
                } else {
                    let log_low = low.ln();
                    let log_high = high.ln();
                    let energy = rng.gen_range(log_low..log_high).exp();
                    (energy, energy * (log_high - log_low))
                }
            }
        };
        let flux = self.interpolate_flux(energy);
        if flux <= 0.0 {
            return None;
        }
        Some((energy, flux * weight_factor / histories))
    }

    /// Sample one history from the full spectrum with bin selection weighted by
    /// each bin's integrated fluence. `total_histories` is the total count for
    /// this primary spectrum (not per bin).
    pub fn sample_population<R: rand::Rng>(
        &self,
        total_histories: u64,
        rng: &mut R,
    ) -> Option<(f64, f64)> {
        if total_histories == 0 || self.interval_count() == 0 {
            return None;
        }
        let bin_index = self.sample_bin_index_weighted(rng)?;
        let bin_integral = self.bin_integral(bin_index);
        if bin_integral <= 0.0 {
            return None;
        }
        let low = self.points[bin_index].0;
        let high = self.points[bin_index + 1].0;
        if high <= low {
            return None;
        }
        let total_integral = self.integral();
        if total_integral <= 0.0 {
            return None;
        }
        let histories = total_histories as f64;
        let (energy, weight_factor) = match self.interpolation {
            SpectrumInterpolation::Linear => {
                let width = high - low;
                (rng.gen_range(low..high), width)
            }
            SpectrumInterpolation::LogLinear => {
                if low <= 0.0 {
                    let width = high - low;
                    (rng.gen_range(low..high), width)
                } else {
                    let log_low = low.ln();
                    let log_high = high.ln();
                    let energy = rng.gen_range(log_low..log_high).exp();
                    (energy, energy * (log_high - log_low))
                }
            }
        };
        let flux = self.interpolate_flux(energy);
        if flux <= 0.0 {
            return None;
        }
        let bin_probability = bin_integral / total_integral;
        Some((energy, flux * weight_factor / (histories * bin_probability)))
    }

    /// Fluence tabulation representing a single spectrum bin (for adjoint per-bin mode).
    pub fn fluence_for_bin(&self, bin_index: usize) -> Option<Vec<SpectrumPoint>> {
        if bin_index + 1 >= self.points.len() {
            return None;
        }
        let e0 = self.points[bin_index].0;
        let e1 = self.points[bin_index + 1].0;
        if e1 <= e0 {
            return None;
        }
        let integral = self.bin_integral(bin_index);
        if integral <= 0.0 {
            return None;
        }
        let flux = integral / (e1 - e0);
        Some(vec![
            SpectrumPoint {
                energy_mev: e0,
                value: flux,
            },
            SpectrumPoint {
                energy_mev: e1,
                value: flux,
            },
        ])
    }

    fn sample_bin_index_weighted<R: rand::Rng>(&self, rng: &mut R) -> Option<usize> {
        let n = self.interval_count();
        if n == 0 {
            return None;
        }
        let total: f64 = (0..n).map(|i| self.bin_integral(i)).sum();
        if total <= 0.0 {
            return None;
        }
        let target = rng.gen::<f64>() * total;
        let mut cumulative = 0.0;
        for i in 0..n {
            cumulative += self.bin_integral(i);
            if target <= cumulative {
                return Some(i);
            }
        }
        Some(n - 1)
    }

    pub fn sample_linear_bin<R: rand::Rng>(&self, rng: &mut R) -> Option<(f64, f64)> {
        if self.points.len() < 2 {
            return None;
        }
        let interval_count = self.points.len() - 1;
        let i = rng.gen_range(0..interval_count);
        let low = self.points[i].0;
        let high = self.points[i + 1].0;
        if high <= low {
            return None;
        };
        let (energy, weight_factor) = match self.interpolation {
            SpectrumInterpolation::Linear => {
                let width = high - low;
                (rng.gen_range(low..high), width * interval_count as f64)
            }
            SpectrumInterpolation::LogLinear => {
                if low <= 0.0 {
                    let width = high - low;
                    (rng.gen_range(low..high), width * interval_count as f64)
                } else {
                    let log_low = low.ln();
                    let log_high = high.ln();
                    let energy = rng.gen_range(log_low..log_high).exp();
                    (
                        energy,
                        energy * (log_high - log_low) * interval_count as f64,
                    )
                }
            }
        };
        let weight = self.interpolate_flux(energy) * weight_factor;
        Some((energy, weight))
    }

    pub fn interpolate_flux(&self, energy_mev: f64) -> f64 {
        if self.points.is_empty() {
            return 0.0;
        }
        if energy_mev <= self.points[0].0 {
            return self.points[0].1;
        }
        if energy_mev >= self.points[self.points.len() - 1].0 {
            return self.points[self.points.len() - 1].1;
        }
        for w in self.points.windows(2) {
            let (e0, f0) = w[0];
            let (e1, f1) = w[1];
            if e0 <= energy_mev && energy_mev <= e1 {
                return match self.interpolation {
                    SpectrumInterpolation::Linear => {
                        let t = (energy_mev - e0) / (e1 - e0);
                        f0 + t * (f1 - f0)
                    }
                    SpectrumInterpolation::LogLinear => {
                        log_linear_interpolate(e0, f0, e1, f1, energy_mev)
                    }
                };
            }
        }
        0.0
    }

    pub fn peak_energy(&self) -> Option<f64> {
        self.points
            .iter()
            .max_by(|a, b| a.1.total_cmp(&b.1))
            .map(|(e, _)| *e)
    }
}

fn log_linear_interpolate(e0: f64, f0: f64, e1: f64, f1: f64, energy_mev: f64) -> f64 {
    if e0 <= 0.0 || e1 <= 0.0 || f0 <= 0.0 || f1 <= 0.0 || e0 == e1 {
        let t = (energy_mev - e0) / (e1 - e0);
        return f0 + t * (f1 - f0);
    }
    let t = (energy_mev.ln() - e0.ln()) / (e1.ln() - e0.ln());
    (f0.ln() + t * (f1.ln() - f0.ln())).exp()
}

/// Analytic integral of log-linear interpolated flux φ(E) ∝ E^k over [e0, e1].
fn log_linear_bin_integral(e0: f64, f0: f64, e1: f64, f1: f64) -> f64 {
    if e1 <= e0 {
        return 0.0;
    }
    if e0 <= 0.0 || e1 <= 0.0 || f0 <= 0.0 || f1 <= 0.0 {
        return 0.5 * (f0 + f1) * (e1 - e0);
    }
    let log_e_ratio = (e1 / e0).ln();
    if log_e_ratio.abs() < f64::EPSILON {
        return f0 * (e1 - e0);
    }
    let k = (f1 / f0).ln() / log_e_ratio;
    if (k + 1.0).abs() < 1e-12 {
        f0 * e0 * log_e_ratio
    } else {
        f0 * (e1.powf(k + 1.0) - e0.powf(k + 1.0)) / ((k + 1.0) * e0.powf(k))
    }
}

fn integral_to_differential(points: &[(f64, f64)]) -> Vec<(f64, f64)> {
    points
        .windows(2)
        .filter_map(|w| {
            let (e0, i0) = w[0];
            let (e1, i1) = w[1];
            let width = e1 - e0;
            if width <= 0.0 {
                return None;
            }
            let differential = ((i0 - i1) / width).max(0.0);
            Some(((e0 * e1).sqrt(), differential))
        })
        .collect()
}

#[derive(Debug, Clone, Deserialize)]
pub struct OltarisDoseRow {
    #[serde(rename = "Depth in aluminum (g/cm2)")]
    pub depth_g_cm2: f64,
    #[serde(rename = "Series 1")]
    pub dose_mgy_day: f64,
}

pub fn read_oltaris_dose(path: &Path) -> Result<Vec<OltarisDoseRow>> {
    let mut reader = csv::Reader::from_path(path)?;
    let mut rows = Vec::new();
    for row in reader.deserialize() {
        rows.push(row?);
    }
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_layer_thickness_mm_with_material_density() {
        let deck = r#"
            MATERIAL NAME=AL DENSITY_G_CM3=2.698
            MATERIAL NAME=SI DENSITY_G_CM3=2.33
            SPECTRUM PARTICLE=PROTON FILE=s.csv
            LAYER ORDER=1 MATERIAL=AL THICKNESS_MM=10.0
            DETECTOR MATERIAL=SI THICKNESS_CM=0.01 AREA_CM2=1.0
            PHYSICS DATA_DIR=data/processed
        "#;
        let config = parse_novice_deck(deck).unwrap();
        assert_eq!(config.geometry.layers.len(), 1);
        assert!((config.geometry.layers[0].thickness_g_cm2 - 2.698).abs() < 1e-9);
        assert!((config.geometry.material_densities["AL"] - 2.698).abs() < 1e-9);
    }

    #[test]
    fn parses_layer_thickness_mm_with_compendium_density() {
        let deck = r#"
            SPECTRUM PARTICLE=PROTON FILE=s.csv
            LAYER ORDER=1 MATERIAL=AL THICKNESS_MM=10.0
            DETECTOR MATERIAL=SI THICKNESS_CM=0.01
            PHYSICS DATA_DIR=data/processed
        "#;
        let config = parse_novice_deck(deck).unwrap();
        assert!((config.geometry.layers[0].thickness_g_cm2 - 2.6989).abs() < 1e-9);
    }

    #[test]
    fn parses_detector_thickness_mm_with_material_density() {
        let deck = r#"
            MATERIAL NAME=SI DENSITY_G_CM3=2.33
            SPECTRUM PARTICLE=PROTON FILE=s.csv
            SHIELD MATERIAL=AL
            DETECTOR MATERIAL=SI THICKNESS_MM=0.1 AREA_CM2=1.0
            PHYSICS DATA_DIR=data/processed
        "#;
        let config = parse_novice_deck(deck).unwrap();
        assert!((config.geometry.detector_thickness_cm - 0.01).abs() < 1e-12);
        assert_eq!(config.geometry.detector_material_name, "SI");
    }

    #[test]
    fn population_sample_weights_match_total_integral() {
        let spectrum = Spectrum::from_points(vec![(0.1, 1.0e4), (1.0, 1.0e3), (10.0, 1.0e2)]);
        let total_histories = 50_000_u64;
        let mut rng = rand::thread_rng();
        let mut weighted_sum = 0.0;
        for _ in 0..total_histories {
            let (_, weight) = spectrum
                .sample_population(total_histories, &mut rng)
                .unwrap();
            weighted_sum += weight;
        }
        // The spectrum is exactly ∝ 1/E and sampling is uniform in ln E, so
        // every weight is identical: the sum is exact to round-off (measured
        // 1.3e-13 relative, 2026-11-28) whatever the RNG draws. Was 5%.
        assert!(
            (weighted_sum - spectrum.integral()).abs() < 1e-9 * spectrum.integral(),
            "population weights {weighted_sum} vs integral {}",
            spectrum.integral()
        );
    }

    #[test]
    fn deck_parses_transport_histories_and_sampling() {
        let deck = r#"
SPECTRUM PARTICLE=PROTON FILE=s.csv
SHIELD MATERIAL=AL
DETECTOR MATERIAL=SI THICKNESS_CM=0.01
PHYSICS DATA_DIR=data/processed
TRANSPORT HISTORIES=100000 SAMPLING=POPULATION
"#;
        let config = parse_novice_deck(deck).unwrap();
        assert_eq!(config.transport.histories, Some(100_000));
        assert_eq!(config.transport.sampling, HistorySamplingMode::Population);
    }

    #[test]
    fn stratified_sample_weights_match_bin_integral() {
        let spectrum = Spectrum::from_points(vec![(0.1, 1.0e4), (1.0, 1.0e3), (10.0, 1.0e2)]);
        let histories_per_bin = 10_000_u64;
        let mut rng = rand::thread_rng();
        let mut weighted_sum = 0.0;
        for bin_index in 0..spectrum.interval_count() {
            let mut bin_weight = 0.0;
            for _ in 0..histories_per_bin {
                let (_, weight) = spectrum
                    .sample_in_bin(bin_index, histories_per_bin, &mut rng)
                    .unwrap();
                bin_weight += weight;
            }
            weighted_sum += bin_weight;
            // 1/E spectrum + ln E sampling → constant weights, exact to
            // round-off (measured 8.6e-14, 2026-11-28). Was 5%.
            assert!(
                (bin_weight - spectrum.bin_integral(bin_index)).abs()
                    < 1e-9 * spectrum.bin_integral(bin_index)
            );
        }
        assert!((weighted_sum - spectrum.integral()).abs() < 1e-9 * spectrum.integral());
    }

    #[test]
    fn spectrum_integral_uses_trapezoids() {
        let spectrum = Spectrum {
            points: vec![(0.0, 0.0), (2.0, 2.0)],
            interpolation: SpectrumInterpolation::Linear,
        };
        assert_eq!(spectrum.integral(), 2.0);
    }

    #[test]
    fn scoring_mass_defaults_to_unit_area_slab() {
        let scoring = ScoringConfig {
            detector_area_cm2: 1.0,
            detector_mass_kg: None,
            ..Default::default()
        };
        let geometry = GeometryConfig {
            shield_material: MaterialKind::Al,
            detector_material: MaterialKind::Si,
            detector_thickness_cm: 0.01,
            layers: Vec::new(),
            material_densities: HashMap::new(),
            detector_material_name: String::new(),
        };
        let mass = scoring.detector_mass_kg(&geometry);
        assert!((mass - 2.33e-5).abs() < 1e-12);
    }

    #[test]
    fn water_detector_mass_uses_unit_density() {
        let scoring = ScoringConfig {
            detector_area_cm2: 1.0,
            detector_mass_kg: None,
            ..Default::default()
        };
        let geometry = GeometryConfig {
            shield_material: MaterialKind::Al,
            detector_material: MaterialKind::Water,
            detector_thickness_cm: 1.0,
            layers: Vec::new(),
            material_densities: HashMap::new(),
            detector_material_name: String::new(),
        };
        let mass = scoring.detector_mass_kg(&geometry);
        assert!((mass - 0.997e-3).abs() < 1e-12);
    }

    #[test]
    fn parses_quoted_compendium_material_names() {
        let deck = r#"
            SPECTRUM PARTICLE=PROTON FILE=spectrum.csv
            LAYER ORDER=1 MATERIAL="Aluminum, alloy 6061-O" THICKNESS_MM=1.0
            DETECTOR MATERIAL="Water, Liquid" THICKNESS_MM=1.0 AREA_CM2=1.0
            PHYSICS DATA_DIR=data/processed
        "#;
        let config = parse_novice_deck(deck).unwrap();
        assert_eq!(
            config.geometry.layers[0].material.name(),
            "Aluminum, alloy 6061-O"
        );
        assert_eq!(config.geometry.detector_material, MaterialKind::Water);
    }

    #[test]
    fn parses_energy_groups_deck_line() {
        let deck = r#"
            SPECTRUM PARTICLE=PROTON FILE=spectrum.csv
            SHIELD MATERIAL=AL
            DETECTOR MATERIAL=SI THICKNESS_CM=0.01
            PHYSICS DATA_DIR=data/processed
            GROUPS hadron ilog 1.0 1000.0 100
            GROUPS electron ilog 1e-3 100.0 200
        "#;
        let config = parse_novice_deck(deck).unwrap();
        let h = config.energy_groups.hadron.as_ref().unwrap();
        assert_eq!(
            h,
            &srtc_data::EnergyGroupSpec::log_uniform(1.0, Some(1000.0), 100)
        );
        let e = config.energy_groups.electron.as_ref().unwrap();
        assert_eq!(
            e,
            &srtc_data::EnergyGroupSpec::log_uniform(1.0e-3, Some(100.0), 200)
        );
    }

    #[test]
    fn parses_mcn_like_short_groups_line() {
        let deck = r#"
            SPECTRUM PARTICLE=PROTON FILE=spectrum.csv
            SHIELD MATERIAL=AL
            DETECTOR MATERIAL=SI THICKNESS_CM=0.01
            PHYSICS DATA_DIR=data/processed
            GROUPS 1 ilog 1000 100
        "#;
        let config = parse_novice_deck(deck).unwrap();
        assert_eq!(
            config.energy_groups.hadron.as_ref().unwrap(),
            &srtc_data::EnergyGroupSpec::log_uniform(1.0e-3, Some(1000.0), 100)
        );
    }

    #[test]
    fn parses_iron_tungsten_water_in_deck() {
        let deck = r#"
            MATERIAL NAME=IRON
            MATERIAL NAME=TUNGSTEN
            MATERIAL NAME=WATER
            MATERIAL NAME=SI
            SPECTRUM PARTICLE=PROTON FILE=spectrum.csv
            SHIELD MATERIAL=IRON
            DETECTOR MATERIAL=WATER THICKNESS_CM=0.1 AREA_CM2=1.0
            PHYSICS DATA_DIR=data/processed
        "#;
        let config = parse_novice_deck(deck).unwrap();
        assert_eq!(config.geometry.shield_material, MaterialKind::Iron);
        assert_eq!(config.geometry.detector_material, MaterialKind::Water);
    }

    #[test]
    fn parses_novice_style_deck() {
        let deck = r#"
            TITLE EXAMPLE
            MATERIAL NAME=AL Z=13 A=26.9815385 DENSITY_G_CM3=2.698
            MATERIAL NAME=SI Z=14 A=28.085 DENSITY_G_CM3=2.33
            SPECTRUM PARTICLE=PROTON FILE=../test_spectrums/350kmx350kmx53deg_proton_0gcm2.csv UNIT=PER_DAY_CM2_MEV
            SHIELD MATERIAL=AL
            DETECTOR MATERIAL=SI THICKNESS_CM=0.01 AREA_CM2=1.0
            PHYSICS DATA_DIR=../data/processed PROVIDER=SAMPLE STOPPING=TOTAL EFFECTIVE_CHARGE_SCALING=NO
            TRANSPORT EMIN_MEV=0.1 MAX_STEPS=20000 STEP_FRACTION=0.03
            END
        "#;
        let config = parse_novice_deck(deck).unwrap();
        assert_eq!(config.source.spectra.len(), 1);
        assert_eq!(config.source.spectra[0].particle, ParticleKind::Proton);
        assert_eq!(config.geometry.shield_material, MaterialKind::Al);
        assert_eq!(config.geometry.detector_material, MaterialKind::Si);
        assert!(config.geometry.layers.is_empty());
        assert_eq!(config.scoring.detector_area_cm2, 1.0);
        assert_eq!(config.transport.max_steps_per_history, 20_000);
    }

    /// The heavy-ion tracking cut is a `TRANSPORT` field with a 10 MeV/u default
    /// (CREME96's convention), settable per deck.
    #[test]
    fn parses_transport_ion_cut() {
        let base = r#"
            SPECTRUM PARTICLE=ION Z=26 A=56 UNIT=PER_DAY_CM2_MEV
            5.6e3 1
            5.6e4 1
            END_SPECTRUM
            SHIELD MATERIAL=AL
            DETECTOR MATERIAL=SI THICKNESS_CM=0.01
            PHYSICS DATA_DIR=../data/processed
        "#;
        let default = parse_novice_deck(&format!(
            "{base}
            TRANSPORT EMIN_MEV=0.1
"
        ))
        .unwrap();
        assert_eq!(
            default.transport.ion_min_energy_mev_per_nucleon,
            DEFAULT_ION_MIN_MEV_PER_NUCLEON
        );

        for card in ["ION_EMIN_MEV_PER_NUCLEON=2.5", "ION_EMIN_MEV_U=2.5"] {
            let cfg = parse_novice_deck(&format!(
                "{base}
            TRANSPORT {card}
"
            ))
            .unwrap();
            assert_eq!(
                cfg.transport.ion_min_energy_mev_per_nucleon, 2.5,
                "TRANSPORT {card} should set the ion cut"
            );
        }
    }

    #[test]
    fn a_spectrum_file_loads_the_same_with_and_without_a_heading() {
        let dir = tempfile::tempdir().unwrap();
        let load = |text: &str| {
            let path = dir.path().join("s.csv");
            std::fs::write(&path, text).unwrap();
            Spectrum::load(&path).map(|s| s.points)
        };
        let points = vec![(1.0, 1e6), (10.0, 1e5), (100.0, 1e3)];
        let rows = "1,1e6\n10,1e5\n100,1e3\n";
        assert_eq!(load(rows).unwrap(), points);
        assert_eq!(load(&format!("e,flux\n{rows}")).unwrap(), points);
        // Zeros pad the ends of an exported grid; they are left out, not refused.
        assert_eq!(load(&format!("e,flux\n0.1,0\n{rows}")).unwrap(), points);
        for bad in ["10,nan", "10,-1", "inf,1", "-1,1", "10,x"] {
            let err = load(&format!("{rows}{bad}\n")).unwrap_err().to_string();
            assert!(err.contains("s.csv line 4"), "{bad}: {err}");
        }
    }

    #[test]
    fn parses_transport_lepton_cuts() {
        let deck = r#"
            SPECTRUM PARTICLE=ELECTRON UNIT=PER_DAY_CM2_MEV
            0.1 1
            1.0 1
            END_SPECTRUM
            SHIELD MATERIAL=AL
            DETECTOR MATERIAL=SI THICKNESS_CM=0.01
            PHYSICS DATA_DIR=data/processed
            TRANSPORT ELECTRON_ENERGY_CUT_KEV=2 ELECTRON_RANGE_CUT_UM=0.5 PHOTON_ENERGY_CUT_KEV=3
        "#;
        let config = parse_novice_deck(deck).unwrap();
        assert!((config.transport.electron_energy_cut_mev - 0.002).abs() < 1e-12);
        assert!((config.transport.electron_range_cut_um - 0.5).abs() < 1e-12);
        assert!((config.transport.photon_energy_cut_mev - 0.003).abs() < 1e-12);
    }

    #[test]
    fn parses_transport_geometry_modes() {
        let deck = r#"
            SPECTRUM PARTICLE=ELECTRON UNIT=PER_DAY_CM2_MEV
            0.1 1
            1.0 1
            END_SPECTRUM
            SHIELD MATERIAL=AL
            DETECTOR MATERIAL=SI THICKNESS_CM=0.01
            PHYSICS DATA_DIR=data/processed
            TRANSPORT GEOMETRY=SPHERICAL_4PI
        "#;
        let config = parse_novice_deck(deck).unwrap();
        assert_eq!(config.transport.geometry, TransportGeometry::Spherical4Pi);
    }

    #[test]
    fn parses_mc3d_transport_methods() {
        use std::str::FromStr;
        assert_eq!(
            TransportMethod::from_str("MC3D_FORWARD").unwrap(),
            TransportMethod::Mc3dForward
        );
        assert_eq!(
            TransportMethod::from_str("3d_adjoint").unwrap(),
            TransportMethod::Mc3dAdjoint
        );
        let deck = r#"
            SPECTRUM PARTICLE=PROTON FILE=test.csv
            SHIELD MATERIAL=AL
            DETECTOR MATERIAL=SI THICKNESS_CM=0.01
            PHYSICS DATA_DIR=data/processed
            TRANSPORT METHOD=MC3D_FORWARD
        "#;
        let config = parse_novice_deck(deck).unwrap();
        assert_eq!(config.transport.method, TransportMethod::Mc3dForward);
    }

    #[test]
    fn parses_raytrace_card() {
        let deck = r#"
            SPECTRUM PARTICLE=PROTON FILE=test.csv
            SHIELD MATERIAL=AL THICKNESS_MM=1.0
            DETECTOR MATERIAL=SI THICKNESS_CM=0.01
            PHYSICS DATA_DIR=data/processed
            RAYTRACE N_AZIMUTH=180 N_POLAR=90 GEOMETRY=SPHERE DOSE_CURVE=curve.csv
        "#;
        let config = parse_novice_deck(deck).unwrap();
        assert_eq!(config.transport.method, TransportMethod::Raytrace);
        let rt = config.raytrace.as_ref().unwrap();
        assert_eq!(rt.n_azimuth, 180);
        assert_eq!(rt.n_polar, 90);
        assert_eq!(rt.geometry, RaytraceGeometry::Sphere);
        assert_eq!(rt.dose_curve.as_ref().unwrap(), &PathBuf::from("curve.csv"));
        assert!(!config.geometry.layers.is_empty());
    }

    #[test]
    fn parses_named_raytrace_curves() {
        let deck = r#"
            SPECTRUM PARTICLE=PROTON FILE=test.csv
            SHIELD MATERIAL=AL THICKNESS_MM=1.0
            DETECTOR MATERIAL=SI THICKNESS_CM=0.01
            PHYSICS DATA_DIR=data/processed
            RAYTRACE_CURVE NAME=AL_PROTON FILE=curves/ap9_proton_al.csv
            RAYTRACE_CURVE NAME=AL_ELECTRON FILE=curves/ae9_electron_al.csv
            RAYTRACE N_AZIMUTH=90 N_POLAR=45 GEOMETRY=SPHERE CURVE=AL_PROTON
        "#;
        let config = parse_novice_deck(deck).unwrap();
        assert_eq!(config.raytrace_curves.len(), 2);
        assert_eq!(
            config.raytrace_curves.get("AL_PROTON").unwrap(),
            &PathBuf::from("curves/ap9_proton_al.csv")
        );
        let rt = config.raytrace.as_ref().unwrap();
        assert_eq!(rt.curve_name.as_deref(), Some("AL_PROTON"));
        assert!(rt.dose_curve.is_none());
    }

    #[test]
    fn rejects_semi_infinite_slab_for_finite_dose_depth_runs() {
        let deck = r#"
            SPECTRUM PARTICLE=ELECTRON UNIT=PER_DAY_CM2_MEV
            0.1 1
            1.0 1
            END_SPECTRUM
            SHIELD MATERIAL=AL
            DETECTOR MATERIAL=SI THICKNESS_CM=0.01
            PHYSICS DATA_DIR=data/processed
            TRANSPORT GEOMETRY=SEMI_INFINITE_SLAB
        "#;
        let err = parse_novice_deck(deck).unwrap_err().to_string();
        assert!(err.contains("invalid GEOMETRY"));
    }

    #[test]
    fn parses_layered_deck() {
        let deck = r#"
            MATERIAL NAME=STEEL
            MATERIAL NAME=AL
            MATERIAL NAME=PE
            SPECTRUM PARTICLE=PROTON FILE=spectrum.csv
            LAYER ORDER=3 MATERIAL=PE THICKNESS_G_CM2=1.0
            LAYER ORDER=1 MATERIAL=STEEL THICKNESS_G_CM2=0.5
            LAYER ORDER=2 MATERIAL=AL THICKNESS_G_CM2=2.0
            DETECTOR MATERIAL=SI THICKNESS_CM=0.01 AREA_CM2=1.0
            PHYSICS DATA_DIR=data/processed
        "#;
        let config = parse_novice_deck(deck).unwrap();
        assert_eq!(config.geometry.layers.len(), 3);
        assert_eq!(
            config.geometry.layers[0].material,
            MaterialKind::StainlessSteel
        );
        assert_eq!(
            config.geometry.layers[2].material,
            MaterialKind::Polyethylene
        );
    }

    #[test]
    fn parses_inline_integral_spectrum() {
        let deck = r#"
            MATERIAL NAME=AL
            MATERIAL NAME=SI
            SPECTRUM PARTICLE=ELECTRON UNIT=PER_DAY_CM2 FORM=INTEGRAL INTERP=LOG_LINEAR
            1.0 100.0
            10.0 10.0
            100.0 1.0
            END_SPECTRUM
            SHIELD MATERIAL=AL
            DETECTOR MATERIAL=SI THICKNESS_CM=0.01 AREA_CM2=1.0
            PHYSICS DATA_DIR=data/processed
        "#;
        let config = parse_novice_deck(deck).unwrap();
        assert_eq!(config.source.particle, ParticleKind::Electron);
        assert_eq!(config.source.spectra.len(), 1);
        assert_eq!(config.source.spectra[0].inline_spectrum.len(), 3);
        let spectrum = Spectrum::from_source(&config.source).unwrap();
        // Differential = drop over width, at the geometric middle of each
        // interval: 90/9 at sqrt(10) MeV and 9/90 at sqrt(1000).
        assert_eq!(spectrum.points.len(), 2);
        for (got, want) in spectrum
            .points
            .iter()
            .zip([(10f64.sqrt(), 10.0), (1000f64.sqrt(), 0.1)])
        {
            assert!((got.0 / want.0 - 1.0).abs() < 1e-9, "{got:?} vs {want:?}");
            assert!((got.1 / want.1 - 1.0).abs() < 1e-9, "{got:?} vs {want:?}");
        }
    }

    #[test]
    fn parses_mixed_proton_file_and_electron_inline_spectra() {
        let deck = r#"
            MATERIAL NAME=AL
            MATERIAL NAME=SI
            SPECTRUM PARTICLE=PROTON FILE=../test_spectrums/350kmx350kmx53deg_proton_0gcm2.csv
            SPECTRUM PARTICLE=ELECTRON FORM=DIFFERENTIAL INTERP=LOG_LINEAR
            0.1 1.0e4
            1.0 1.0e3
            END_SPECTRUM
            SHIELD MATERIAL=AL
            DETECTOR MATERIAL=SI THICKNESS_CM=0.01 AREA_CM2=1.0
            PHYSICS DATA_DIR=data/processed
        "#;
        let config = parse_novice_deck(deck).unwrap();
        assert_eq!(config.source.spectra.len(), 2);
        assert_eq!(config.source.spectra[0].particle, ParticleKind::Proton);
        assert!(config.source.spectra[0]
            .spectrum_csv
            .contains("350kmx350kmx53deg_proton_0gcm2.csv"));
        assert_eq!(config.source.spectra[1].particle, ParticleKind::Electron);
        assert_eq!(config.source.spectra[1].inline_spectrum.len(), 2);
    }

    #[test]
    fn rejects_deprecated_source_card() {
        let deck = r#"
            MATERIAL NAME=AL
            SOURCE PARTICLE=PROTON FILE=s.csv
            SHIELD MATERIAL=AL
            DETECTOR MATERIAL=SI THICKNESS_CM=0.01
            PHYSICS DATA_DIR=data/processed
        "#;
        let err = parse_novice_deck(deck).unwrap_err().to_string();
        assert!(err.contains("(SOURCE)"), "{err}");
        assert!(err.contains("deprecated"), "{err}");
    }

    #[test]
    fn rejects_photon_primary_source() {
        let deck = r#"
            MATERIAL NAME=AL
            MATERIAL NAME=SI
            SPECTRUM PARTICLE=PHOTON UNIT=PER_DAY_CM2_MEV FORM=DIFFERENTIAL INTERP=LOG_LINEAR
            0.1 100.0
            1.0 10.0
            END_SPECTRUM
            SHIELD MATERIAL=AL
            DETECTOR MATERIAL=SI THICKNESS_CM=0.01 AREA_CM2=1.0
            PHYSICS DATA_DIR=data/processed
        "#;
        let err = parse_novice_deck(deck).unwrap_err().to_string();
        assert!(err.contains("(SPECTRUM)"), "{err}");
        assert!(
            err.contains("photons cannot be used as a primary source"),
            "{err}"
        );
    }

    #[test]
    fn deck_errors_report_line_and_section_for_invalid_detector_thickness() {
        let deck = "\
MATERIAL NAME=AL
SPECTRUM PARTICLE=PROTON FILE=s.csv
SHIELD MATERIAL=AL
DETECTOR MATERIAL=SI THICKNESS_CM=bad AREA_CM2=1.0
PHYSICS DATA_DIR=data/processed
";
        let err = parse_novice_deck(deck).unwrap_err().to_string();
        assert!(err.contains("line 4 (DETECTOR)"), "{err}");
        assert!(err.contains("THICKNESS_CM"), "{err}");
    }

    #[test]
    fn deck_errors_report_line_and_section_for_unknown_source_particle() {
        let deck = "\
MATERIAL NAME=AL
SPECTRUM PARTICLE=GAMMA FILE=s.csv
SHIELD MATERIAL=AL
DETECTOR MATERIAL=SI THICKNESS_CM=0.01 AREA_CM2=1.0
PHYSICS DATA_DIR=data/processed
";
        let err = parse_novice_deck(deck).unwrap_err().to_string();
        assert!(err.contains("line 2 (SPECTRUM)"), "{err}");
        assert!(err.contains("PARTICLE"), "{err}");
    }

    #[test]
    fn deck_errors_report_line_and_section_for_unknown_shield_material() {
        let deck = "\
MATERIAL NAME=AL
SPECTRUM PARTICLE=PROTON FILE=s.csv
SHIELD MATERIAL=UNOBTANIUM
DETECTOR MATERIAL=SI THICKNESS_CM=0.01 AREA_CM2=1.0
PHYSICS DATA_DIR=data/processed
";
        let err = parse_novice_deck(deck).unwrap_err().to_string();
        assert!(err.contains("line 3 (SHIELD)"), "{err}");
        assert!(err.contains("MATERIAL"), "{err}");
    }

    #[test]
    fn deck_errors_report_line_and_section_for_invalid_spectrum_point() {
        let deck = "\
MATERIAL NAME=AL
SPECTRUM PARTICLE=PROTON
not_a_number 1.0
END_SPECTRUM
SHIELD MATERIAL=AL
DETECTOR MATERIAL=SI THICKNESS_CM=0.01 AREA_CM2=1.0
PHYSICS DATA_DIR=data/processed
";
        let err = parse_novice_deck(deck).unwrap_err().to_string();
        assert!(err.contains("line 3 (SPECTRUM)"), "{err}");
    }

    #[test]
    fn deck_errors_report_missing_end_spectrum() {
        let deck = "\
MATERIAL NAME=AL
SPECTRUM PARTICLE=PROTON
1.0 1.0
SHIELD MATERIAL=AL
DETECTOR MATERIAL=SI THICKNESS_CM=0.01 AREA_CM2=1.0
PHYSICS DATA_DIR=data/processed
";
        let err = parse_novice_deck(deck).unwrap_err().to_string();
        assert!(err.contains("line 4 (SPECTRUM)"), "{err}");
        assert!(err.contains("END_SPECTRUM"), "{err}");
    }

    #[test]
    fn parses_heavy_ion_spectrum_card() {
        let deck = r#"
SPECTRUM PARTICLE=ION Z=6 A=12 UNIT=PER_DAY_CM2_MEV FORM=DIFFERENTIAL INTERP=LOG_LINEAR
1000.0 1.0
END_SPECTRUM
SHIELD MATERIAL=AL THICKNESS_G_CM2=1.0
DETECTOR MATERIAL=SI THICKNESS_CM=0.01 AREA_CM2=1.0
PHYSICS DATA_DIR=data/processed
"#;
        let config = parse_novice_deck(deck).unwrap();
        let specs = config.source.particle_sources().unwrap();
        assert_eq!(specs.len(), 1);
        assert_eq!(specs[0].particle, ParticleKind::HeavyIon { z: 6, a: 12 });
    }

    #[test]
    fn spectrum_energy_caps_use_species_specific_max() {
        let deck = r#"
            SPECTRUM PARTICLE=ELECTRON
            80 1.0
            END_SPECTRUM
            SPECTRUM PARTICLE=PROTON
            2000 1.0
            END_SPECTRUM
            SHIELD MATERIAL=AL
            DETECTOR MATERIAL=SI THICKNESS_CM=0.01 AREA_CM2=1.0
            PHYSICS DATA_DIR=data/processed
        "#;
        let config = parse_novice_deck(deck).unwrap();
        let caps = spectrum_energy_caps(&config);
        assert_eq!(caps.electron_mev, Some(80.0));
        assert_eq!(caps.proton_mev, Some(2000.0));
        assert_ne!(caps.electron_mev, caps.proton_mev);
    }
}
