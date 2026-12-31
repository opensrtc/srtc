//! Run configuration and weight-window parameters (Part 5).
//!
//! [`TransportConfig`] is the fully-resolved runtime config. It is built from a
//! TOML file (see `transport_config.toml` at the repo root) via intermediate
//! serde structs so the on-disk layout (a `[workflow_params]` table, a
//! `[weight]` table) can stay ergonomic while the runtime types stay strict.

use std::path::{Path, PathBuf};

use serde::Deserialize;

use crate::io::HistorySamplingMode;

use super::forward_source::{GaussianSpread, HemisphereDistribution};
use super::mesh_tally::MeshTallySpec;
use super::ParticleType;
use super::TransportMode;

/// Which orchestration to run (Part 3).
#[derive(Debug, Clone)]
pub enum WorkflowMode {
    /// Adjoint-only: score the adjoint source response directly.
    PureAdjoint,
    /// Workflow B: adjoint to a surface, write a surface source, then run
    /// forward histories from that surface source into the volume detector.
    AdjointSurfaceForward {
        surface_detector_id: usize,
        volume_detector_id: usize,
        surface_source_path: PathBuf,
        forward_per_adjoint: usize,
    },
    /// Two-step surface coupling: reverse-transport from a coupling surface out
    /// to the environment to obtain the boundary flux crossing it, then forward
    /// transport that flux inward and tally the volume-averaged flux and dose in
    /// a volume detector.
    ///
    /// The reverse leg is reciprocity used directly: an adjoint history born on
    /// the surface in energy group `g` and polar-angle bin `a`, folded against
    /// the environment (on entering a material source region, or — for the usual
    /// void environment region — as it leaves the geometry), estimates the
    /// forward angular flux on that surface in `(g, a)`. That is
    /// the boundary flux, obtained without transporting the environment through
    /// everything outside the part — which is the whole reason to run it in
    /// reverse when the part is small and deeply buried.
    ///
    /// The collected surface source is written to `surface_source_path` and can
    /// be reused: the outside of the problem does not change when the inside
    /// does, so many interior analyses can share one boundary flux.
    SurfaceCoupled {
        surface_detector_id: usize,
        volume_detector_id: usize,
        surface_source_path: PathBuf,
        /// Forward histories per collected adjoint history.
        forward_per_adjoint: usize,
        /// Reuse `surface_source_path` if it exists instead of collecting it.
        reuse_surface_source: bool,
    },
    /// Plain analog/biased forward transport.
    PureForward,
}

/// Weight-window and importance parameters (Part 5).
#[derive(Debug, Clone, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct WeightConfig {
    /// Lower weight-window multiplier (window lower bound = ww_lo * target).
    pub ww_lo: f64,
    /// Upper weight-window multiplier (window upper bound = ww_hi * target).
    pub ww_hi: f64,
    /// Survival weight = ww_survival_multiplier * roulette threshold.
    pub ww_survival_multiplier: f64,
    /// Per-region importance (indexed by region id).
    pub region_importances: Vec<f64>,
    /// Explicit adjoint source birth weight (overrides the computed value).
    pub adjoint_source_weight: Option<f64>,
    /// Per-energy-group detector response R(E).
    pub detector_response: Vec<f64>,
    /// Build `detector_response` from a material dose-response instead of a raw vector.
    /// Currently `"silicon"` is supported (mirrors the validated spherical adjoint path).
    pub detector_response_material: Option<String>,
    /// Detector slab areal mass [g/cm²] for the charged-particle dose response cap
    /// (thin-detector limit; defaults to 1e-3 g/cm²).
    pub detector_areal_g_cm2: Option<f64>,
    /// Pure-adjoint: birth at this point detector id instead of the first one. Enables a
    /// batch of per-detector adjoint runs over a deck with several point detectors.
    pub adjoint_point_detector_id: Option<usize>,
    /// Pure-adjoint: birth uniformly inside this VOLUME detector's region instead
    /// of at a point.
    ///
    /// The adjoint source has to match the tally it is answering for: a volume
    /// detector averages over its region, so its adjoint source must fill that
    /// region. Takes precedence over `adjoint_point_detector_id` when both are
    /// set. As the region shrinks the two converge, which is the check in
    /// `tests/adjoint_surface_coupling.rs`.
    pub adjoint_volume_detector_id: Option<usize>,
    /// Pure-adjoint: use the full Si dose response (all electron/photon/proton groups) and
    /// coupled cross sections, so adjoint particles are born per particle type (per energy
    /// bin) and the score bins into per-species dose. Off = validated single-block path.
    pub adjoint_full_species: bool,
    /// Transport neutrons in an ADJOINT run. Unset: off, unless the run has a
    /// neutron source. Off, no neutron is born at a detector or produced along
    /// the way, so the dose leaves out everything neutrons carry (their own
    /// kerma and the protons they knock on). Forward runs ignore it. Resolved
    /// by [`crate::mc3d::adjoint_species::resolve_adjoint_neutrons`].
    pub adjoint_neutrons: Option<bool>,
    /// Transport the neutrons a FORWARD run makes (default: yes). Off, they
    /// leave with their energy. For a forward pass that belongs to an adjoint
    /// run without neutrons, so both describe the same calculation.
    pub forward_neutrons: bool,
    /// Emit per-detector weight diagnostics at the end of the run.
    pub weight_diagnostics: bool,
}

impl Default for WeightConfig {
    fn default() -> Self {
        Self {
            ww_lo: 0.25,
            ww_hi: 4.0,
            ww_survival_multiplier: 2.0,
            region_importances: Vec::new(),
            adjoint_source_weight: None,
            detector_response: Vec::new(),
            detector_response_material: None,
            detector_areal_g_cm2: None,
            adjoint_point_detector_id: None,
            adjoint_volume_detector_id: None,
            adjoint_full_species: false,
            adjoint_neutrons: None,
            forward_neutrons: true,
            weight_diagnostics: true,
        }
    }
}

impl WeightConfig {
    /// Importance of a region id, defaulting to `1.0` when not configured.
    pub fn importance(&self, region_id: usize) -> f64 {
        self.region_importances
            .get(region_id)
            .copied()
            .unwrap_or(1.0)
    }

    /// Roulette threshold (lower window) for a target weight.
    pub fn roulette_threshold(&self, target_weight: f64) -> f64 {
        self.ww_lo * target_weight
    }

    /// Split threshold (upper window) for a target weight.
    pub fn split_threshold(&self, target_weight: f64) -> f64 {
        self.ww_hi * target_weight
    }
}

/// Which forward primary source a `pure_forward` run launches.
///
/// `Region` is the historical white-boundary source and stays the default, so a
/// config written before the beam sources existed keeps its meaning.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ForwardSourceKind {
    /// Isotropic primaries filling a void region, energy from a spectrum.
    #[default]
    Region,
    /// Monoenergetic isotropic point source.
    Point,
    /// Monoenergetic monodirectional beam from a point.
    Pencil,
    /// Monoenergetic emission from a surface that exists in the geometry.
    Surface,
}

/// Forward source definition. Which fields are required depends on [`kind`];
/// [`ForwardSourceConfig::validate`] is the single place that enforces it.
#[derive(Debug, Clone)]
pub struct ForwardSourceConfig {
    pub kind: ForwardSourceKind,
    /// Void region id where space-environment primaries are born (`kind = region`).
    pub region_id: usize,
    pub particle: ParticleType,
    /// Monoenergetic birth energy [MeV] — required for point/pencil/surface.
    pub energy_mev: Option<f64>,
    /// Birth point [cm] for point/pencil.
    pub position: Option<[f64; 3]>,
    /// Beam axis for pencil (need not be normalised).
    pub direction: Option<[f64; 3]>,
    /// Deck surface id for `kind = surface`.
    pub surface_id: Option<usize>,
    /// Emitting-disc radius [cm] on a planar surface; unused for a sphere.
    pub radius_cm: Option<f64>,
    /// `cosine` (Lambert) or `isotropic` hemisphere for a surface source.
    pub hemisphere: HemisphereDistribution,
    /// Emit along `+normal` (default) or `-normal` (e.g. a sphere firing inward).
    pub along_normal: bool,
    /// Optional Gaussian smearing of position, energy and direction.
    pub spread: GaussianSpread,
    /// IRENE-style differential fluence CSV; when omitted, `source_path` HDF5 is used.
    pub fluence_file: Option<PathBuf>,
    /// Explicit fluence scale; when omitted, [`transport_geometry`] selects 0.25 (slab) or 1.0 (4π).
    pub fluence_scale: Option<f64>,
    /// Geometry convention for default fluence scaling (see [`crate::io::TransportGeometry::fluence_scale`]).
    pub transport_geometry: Option<crate::io::TransportGeometry>,
    /// Al shell thickness [mm] for spherical 4π exit correction (forward/adjoint).
    pub shield_mm: Option<f64>,
    /// Inner region id (detector or central void); defaults to `0` when `shield_mm` is set.
    pub inner_region: Option<usize>,
    /// Shield region id; defaults to `1` when `shield_mm` is set.
    pub shield_region: Option<usize>,
    /// Additional species filling the SAME source region, each with its own
    /// fluence file.
    ///
    /// A coupled multigroup source vector is indexed by the coupled group, and
    /// the species blocks are disjoint — so several environments merge by
    /// elementwise addition with no interaction. This is what lets one
    /// surface-coupled run carry a proton AND an electron environment instead of
    /// needing a run per species.
    pub extra: Vec<ExtraEnvironment>,
}

/// One additional species' environment in the same source region.
#[derive(Debug, Clone)]
pub struct ExtraEnvironment {
    pub particle: ParticleType,
    pub fluence_file: PathBuf,
}

/// `[[forward_source.extra]]` table.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawExtraEnvironment {
    particle: String,
    fluence_file: PathBuf,
}

impl ForwardSourceConfig {
    /// Resolved fluence scale after applying geometry defaults.
    pub fn effective_fluence_scale(&self) -> f64 {
        self.fluence_scale.unwrap_or_else(|| {
            self.transport_geometry
                .map(crate::io::TransportGeometry::fluence_scale)
                .unwrap_or(1.0)
        })
    }

    /// Reject a source whose required fields are missing, at parse time, with a
    /// message naming the key — rather than birthing zero primaries and
    /// reporting a silent zero dose.
    pub fn validate(&self) -> Result<(), ConfigError> {
        let need_energy = |k: &str| -> Result<(), ConfigError> {
            match self.energy_mev {
                Some(e) if e > 0.0 => Ok(()),
                Some(e) => Err(ConfigError::InvalidForwardSource(format!(
                    "forward_source.energy_mev must be positive for kind = \"{k}\" (got {e})"
                ))),
                None => Err(ConfigError::InvalidForwardSource(format!(
                    "forward_source.energy_mev is required for kind = \"{k}\" \
                     (beam sources are monoenergetic; use kind = \"region\" for a spectrum)"
                ))),
            }
        };
        match self.kind {
            ForwardSourceKind::Region => {}
            ForwardSourceKind::Point => need_energy("point")?,
            ForwardSourceKind::Pencil => {
                need_energy("pencil")?;
                let d = self.direction.ok_or_else(|| {
                    ConfigError::InvalidForwardSource(
                        "forward_source.direction is required for kind = \"pencil\"".into(),
                    )
                })?;
                if d.iter().all(|c| *c == 0.0) {
                    return Err(ConfigError::InvalidForwardSource(
                        "forward_source.direction must not be the zero vector".into(),
                    ));
                }
            }
            ForwardSourceKind::Surface => {
                need_energy("surface")?;
                if self.surface_id.is_none() {
                    return Err(ConfigError::InvalidForwardSource(
                        "forward_source.surface_id is required for kind = \"surface\"".into(),
                    ));
                }
            }
        }
        for (name, v) in [
            ("spatial_sigma_cm", self.spread.spatial_sigma_cm),
            ("energy_sigma_mev", self.spread.energy_sigma_mev),
            ("angular_sigma_deg", self.spread.angular_sigma_deg),
        ] {
            if v < 0.0 {
                return Err(ConfigError::InvalidForwardSource(format!(
                    "forward_source.spread.{name} must not be negative (got {v})"
                )));
            }
        }
        Ok(())
    }
}

/// Fully resolved runtime configuration (Part 5).
#[derive(Debug, Clone)]
pub struct TransportConfig {
    pub mode: TransportMode,
    pub workflow: WorkflowMode,
    pub weight: WeightConfig,
    pub n_histories: usize,
    pub output_path: PathBuf,
    pub geometry_path: PathBuf,
    pub xs_path: PathBuf,
    pub source_path: PathBuf,
    pub track_output: Option<PathBuf>,
    /// RNG seed. The CLI `--seed` flag still wins when given, so a config can
    /// carry a reproducible default without taking the flag away.
    pub seed: Option<u64>,
    /// When set with `workflow = pure_forward`, defines the primary source.
    pub forward_source: Option<ForwardSourceConfig>,
    /// How forward primaries are drawn from multigroup source bins.
    pub source_sampling: HistorySamplingMode,
    /// Cartesian mesh tallies (`[[mesh_tally]]`), written as VTK ImageData.
    pub mesh_tallies: Vec<MeshTallySpec>,
    /// Internal-charging analysis (`[charging]`).
    pub charging: ChargingConfig,
    /// Displacement-damage dose at point detectors (`[displacement_damage]`).
    pub displacement_damage: DisplacementDamageConfig,
}

fn default_mc3d_source_sampling() -> HistorySamplingMode {
    HistorySamplingMode::Population
}

/// Errors building a [`TransportConfig`] from a file.
#[derive(Debug)]
pub enum ConfigError {
    Io(std::io::Error),
    Parse(toml::de::Error),
    /// A workflow that needs `[workflow_params]` was selected but the table was
    /// missing or incomplete.
    MissingWorkflowParams(&'static str),
    InvalidForwardParticle(String),
    /// A `[forward_source]` whose required keys for its `kind` are missing or
    /// inconsistent. Carries the key name so the message is actionable.
    InvalidForwardSource(String),
    /// `n_histories = 0`: the run would report a dose of 0 ± 0.
    NoHistories,
}

impl std::fmt::Display for ConfigError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ConfigError::Io(e) => write!(f, "reading config: {e}"),
            ConfigError::Parse(e) => write!(f, "parsing config TOML: {e}"),
            ConfigError::MissingWorkflowParams(w) => {
                write!(f, "workflow `{w}` requires a [workflow_params] table")
            }
            ConfigError::InvalidForwardParticle(msg) => {
                write!(f, "invalid forward_source particle: {msg}")
            }
            ConfigError::InvalidForwardSource(msg) => write!(f, "{msg}"),
            ConfigError::NoHistories => write!(f, "n_histories must be 1 or more, got 0"),
        }
    }
}

impl std::error::Error for ConfigError {}

/// On-disk workflow selector.
#[derive(Debug, Clone, Copy, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
enum RawWorkflow {
    PureAdjoint,
    AdjointSurfaceForward,
    SurfaceCoupled,
    PureForward,
}

/// `[forward_source.spread]` table.
#[derive(Debug, Clone, Copy, Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
struct RawSpread {
    spatial_sigma_cm: f64,
    energy_sigma_mev: f64,
    angular_sigma_deg: f64,
}

/// `[forward_source]` table for 3D forward runs.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawForwardSource {
    #[serde(default)]
    kind: ForwardSourceKind,
    /// Required only for `kind = "region"`; the beam kinds do not use it.
    #[serde(default)]
    region_id: usize,
    particle: String,
    #[serde(default)]
    energy_mev: Option<f64>,
    #[serde(default)]
    position: Option<[f64; 3]>,
    #[serde(default)]
    direction: Option<[f64; 3]>,
    #[serde(default)]
    surface_id: Option<usize>,
    #[serde(default)]
    radius_cm: Option<f64>,
    /// `cosine` (default, Lambert) or `isotropic`.
    #[serde(default)]
    hemisphere: Option<String>,
    #[serde(default = "default_along_normal")]
    along_normal: bool,
    #[serde(default)]
    spread: RawSpread,
    #[serde(default)]
    fluence_file: Option<PathBuf>,
    #[serde(default)]
    extra: Vec<RawExtraEnvironment>,
    #[serde(default)]
    fluence_scale: Option<f64>,
    #[serde(default)]
    transport_geometry: Option<crate::io::TransportGeometry>,
    #[serde(default)]
    shield_mm: Option<f64>,
    #[serde(default)]
    inner_region: Option<usize>,
    #[serde(default)]
    shield_region: Option<usize>,
}

fn default_along_normal() -> bool {
    true
}

fn parse_forward_particle(s: &str) -> Result<ParticleType, ConfigError> {
    use std::str::FromStr;
    ParticleType::from_str(s).map_err(|e| ConfigError::InvalidForwardParticle(e.to_string()))
}

fn parse_hemisphere(s: Option<&str>) -> Result<HemisphereDistribution, ConfigError> {
    match s.map(|v| v.trim().to_ascii_lowercase()).as_deref() {
        None | Some("cosine") | Some("lambert") => Ok(HemisphereDistribution::Cosine),
        Some("isotropic") | Some("uniform") => Ok(HemisphereDistribution::Isotropic),
        Some(other) => Err(ConfigError::InvalidForwardSource(format!(
            "forward_source.hemisphere '{other}' is not recognised (use \"cosine\" or \"isotropic\")"
        ))),
    }
}

/// `[charging]` table — internal (deep-dielectric) charging analysis.
///
/// Off by default: the fold itself is a sum over a flux vector the run already has,
/// but a tally field that appears unbidden is a field every downstream consumer has
/// to learn to ignore. Enabling it is what puts `charging` in the tally JSON.
#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ChargingConfig {
    pub enabled: bool,
    /// Lower energy cut [MeV] on the electron integral. See
    /// [`crate::charging::DEFAULT_EMIN_MEV`] for why 100 keV.
    pub emin_mev: f64,
    /// Window the arriving fluence was accumulated over [days], which the current
    /// is averaged across.
    ///
    /// The default of 1 day is correct for SRTC's native per-day **flux**
    /// convention and wrong for a time-integrated **fluence** source, where it has
    /// to be set to the real duration — a 5-year mission fluence left at 1 day
    /// overstates the current by ~1800×.
    pub averaging_days: f64,
}

impl Default for ChargingConfig {
    fn default() -> Self {
        Self {
            enabled: false,
            emin_mev: crate::charging::DEFAULT_EMIN_MEV,
            averaging_days: crate::charging::DEFAULT_AVERAGING_DAYS,
        }
    }
}

/// `[displacement_damage]` table — displacement-damage dose (DDD) at the point
/// detectors of a pure-adjoint run, in MeV/g per unit of the source's time
/// normalisation.
///
/// The adjoint histories are the ones the ionising dose already runs: each
/// material's stop-capped NIEL response ([`crate::damage::niel_group_response`])
/// is folded over the same per-group detector fluence, so listing materials
/// costs no transport.
#[derive(Debug, Clone, Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct DisplacementDamageConfig {
    /// Cell materials to report: a compendium (or user) material name or slug,
    /// or one of the semiconductor short names `si`, `gaas`, `ge`, `gan`,
    /// `sic`, `sio2`. Empty = no displacement-damage output.
    pub materials: Vec<String>,
    /// Cell areal thickness [g/cm²] for the stop cap. Defaults to
    /// `weight.detector_areal_g_cm2`.
    pub detector_areal_g_cm2: Option<f64>,
    /// User NIEL tables (`energy_MeV,NIEL_MeV_cm2_per_g`), used verbatim in
    /// place of the computed curve. Only with exactly one material.
    pub niel_proton_csv: Option<PathBuf>,
    pub niel_electron_csv: Option<PathBuf>,
    /// Arriving species to fold: any of `"proton"`, `"electron"`. Empty = both.
    pub particles: Vec<String>,
}

/// `[workflow_params]` table.
#[derive(Debug, Clone, Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
struct RawWorkflowParams {
    surface_detector_id: usize,
    volume_detector_id: usize,
    surface_source_path: PathBuf,
    forward_per_adjoint: usize,
    reuse_surface_source: bool,
}

/// Top-level on-disk config. Every table refuses a key it does not know: a
/// misspelled setting used to leave its default in force without a word (#153).
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawConfig {
    mode: TransportMode,
    workflow: RawWorkflow,
    n_histories: usize,
    output_path: PathBuf,
    geometry_path: PathBuf,
    xs_path: PathBuf,
    source_path: PathBuf,
    #[serde(default)]
    track_output: Option<PathBuf>,
    #[serde(default)]
    seed: Option<u64>,
    #[serde(default)]
    workflow_params: Option<RawWorkflowParams>,
    #[serde(default)]
    forward_source: Option<RawForwardSource>,
    #[serde(default = "default_mc3d_source_sampling")]
    source_sampling: HistorySamplingMode,
    #[serde(default)]
    weight: WeightConfig,
    #[serde(default)]
    mesh_tally: Vec<MeshTallySpec>,
    #[serde(default)]
    charging: ChargingConfig,
    #[serde(default)]
    displacement_damage: DisplacementDamageConfig,
}

impl TransportConfig {
    /// Parse a [`TransportConfig`] from a TOML string.
    pub fn from_toml_str(s: &str) -> Result<Self, ConfigError> {
        let raw: RawConfig = toml::from_str(s).map_err(ConfigError::Parse)?;
        Self::from_raw(raw)
    }

    /// Read and parse a [`TransportConfig`] from a TOML file.
    pub fn from_file(path: impl AsRef<Path>) -> Result<Self, ConfigError> {
        let text = std::fs::read_to_string(path).map_err(ConfigError::Io)?;
        Self::from_toml_str(&text)
    }

    fn from_raw(raw: RawConfig) -> Result<Self, ConfigError> {
        if raw.n_histories == 0 {
            return Err(ConfigError::NoHistories);
        }
        let workflow = match raw.workflow {
            RawWorkflow::PureAdjoint => WorkflowMode::PureAdjoint,
            RawWorkflow::PureForward => WorkflowMode::PureForward,
            RawWorkflow::AdjointSurfaceForward => {
                let p = raw
                    .workflow_params
                    .ok_or(ConfigError::MissingWorkflowParams(
                        "adjoint_surface_forward",
                    ))?;
                WorkflowMode::AdjointSurfaceForward {
                    surface_detector_id: p.surface_detector_id,
                    volume_detector_id: p.volume_detector_id,
                    surface_source_path: p.surface_source_path,
                    forward_per_adjoint: p.forward_per_adjoint,
                }
            }
            RawWorkflow::SurfaceCoupled => {
                let p = raw
                    .workflow_params
                    .ok_or(ConfigError::MissingWorkflowParams("surface_coupled"))?;
                WorkflowMode::SurfaceCoupled {
                    surface_detector_id: p.surface_detector_id,
                    volume_detector_id: p.volume_detector_id,
                    surface_source_path: p.surface_source_path,
                    forward_per_adjoint: p.forward_per_adjoint.max(1),
                    reuse_surface_source: p.reuse_surface_source,
                }
            }
        };
        let forward_source = raw
            .forward_source
            .map(|f| {
                Ok(ForwardSourceConfig {
                    kind: f.kind,
                    region_id: f.region_id,
                    particle: parse_forward_particle(&f.particle)?,
                    energy_mev: f.energy_mev,
                    position: f.position,
                    direction: f.direction,
                    surface_id: f.surface_id,
                    radius_cm: f.radius_cm,
                    hemisphere: parse_hemisphere(f.hemisphere.as_deref())?,
                    along_normal: f.along_normal,
                    spread: GaussianSpread {
                        spatial_sigma_cm: f.spread.spatial_sigma_cm,
                        energy_sigma_mev: f.spread.energy_sigma_mev,
                        angular_sigma_deg: f.spread.angular_sigma_deg,
                    },
                    fluence_file: f.fluence_file,
                    extra: f
                        .extra
                        .into_iter()
                        .map(|e| {
                            Ok(ExtraEnvironment {
                                particle: parse_forward_particle(&e.particle)?,
                                fluence_file: e.fluence_file,
                            })
                        })
                        .collect::<Result<Vec<_>, ConfigError>>()?,
                    fluence_scale: f.fluence_scale,
                    transport_geometry: f.transport_geometry,
                    shield_mm: f.shield_mm,
                    inner_region: f.inner_region,
                    shield_region: f.shield_region,
                })
            })
            .transpose()?;
        if let Some(src) = &forward_source {
            src.validate()?;
        }
        for m in &raw.mesh_tally {
            m.validate()
                .map_err(|e| ConfigError::InvalidForwardSource(e.to_string()))?;
        }
        Ok(Self {
            mode: raw.mode,
            workflow,
            weight: raw.weight,
            n_histories: raw.n_histories,
            output_path: raw.output_path,
            geometry_path: raw.geometry_path,
            xs_path: raw.xs_path,
            source_path: raw.source_path,
            track_output: raw.track_output,
            seed: raw.seed,
            forward_source,
            source_sampling: raw.source_sampling,
            mesh_tallies: raw.mesh_tally,
            charging: raw.charging,
            displacement_damage: raw.displacement_damage,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const EXAMPLE: &str = include_str!("../../transport_config.toml");

    /// The coupled workflow and its params round-trip from TOML, including the
    /// extra environments that let one run carry several species.
    #[test]
    fn parses_surface_coupled_workflow() {
        let toml = r#"
mode = "adjoint"
workflow = "surface_coupled"
n_histories = 4000
output_path = "results.h5"
geometry_path = "g.mcnp"
xs_path = "/data"
source_path = "/data"

[workflow_params]
surface_detector_id = 7
volume_detector_id = 9
surface_source_path = "boundary_flux.h5"
forward_per_adjoint = 3
reuse_surface_source = true

[forward_source]
region_id = 4
particle = "proton"
fluence_file = "source.csv"

[[forward_source.extra]]
particle = "electron"
fluence_file = "source_electron.csv"
"#;
        let cfg = TransportConfig::from_toml_str(toml).expect("surface_coupled config parses");
        match cfg.workflow {
            WorkflowMode::SurfaceCoupled {
                surface_detector_id,
                volume_detector_id,
                forward_per_adjoint,
                reuse_surface_source,
                ref surface_source_path,
            } => {
                assert_eq!(surface_detector_id, 7);
                assert_eq!(volume_detector_id, 9);
                assert_eq!(forward_per_adjoint, 3);
                assert!(reuse_surface_source);
                assert_eq!(surface_source_path.to_str(), Some("boundary_flux.h5"));
            }
            ref other => panic!("expected surface_coupled, got {other:?}"),
        }
        let fwd = cfg.forward_source.expect("forward_source");
        assert_eq!(fwd.particle, ParticleType::Proton);
        assert_eq!(fwd.extra.len(), 1, "the second environment did not parse");
        assert_eq!(fwd.extra[0].particle, ParticleType::Electron);
    }

    /// Helium environments parse to their own species (routed into the
    /// multigroup helium blocks downstream), never to a proton.
    #[test]
    fn helium_environments_parse_as_helium() {
        let toml = r#"
mode = "forward"
workflow = "pure_forward"
n_histories = 10
output_path = "o.h5"
geometry_path = "g.mcnp"
xs_path = "x"
source_path = "x"

[forward_source]
region_id = 1
particle = "alpha"
fluence_file = "source.csv"

[[forward_source.extra]]
particle = "he3"
fluence_file = "source_he3.csv"
"#;
        let cfg = TransportConfig::from_toml_str(toml).expect("helium config parses");
        let fwd = cfg.forward_source.expect("forward_source");
        assert_eq!(fwd.particle, ParticleType::Alpha);
        assert_eq!(fwd.extra[0].particle, ParticleType::He3);
    }

    /// `forward_per_adjoint = 0` would run zero forward histories and report a
    /// silent zero, so it is floored rather than taken literally.
    #[test]
    fn surface_coupled_forward_per_adjoint_is_at_least_one() {
        let toml = r#"
mode = "adjoint"
workflow = "surface_coupled"
n_histories = 10
output_path = "r.h5"
geometry_path = "g.mcnp"
xs_path = "/d"
source_path = "/d"

[workflow_params]
surface_detector_id = 1
volume_detector_id = 2
surface_source_path = "b.h5"
forward_per_adjoint = 0
"#;
        let cfg = TransportConfig::from_toml_str(toml).unwrap();
        match cfg.workflow {
            WorkflowMode::SurfaceCoupled {
                forward_per_adjoint,
                ..
            } => {
                assert_eq!(forward_per_adjoint, 1)
            }
            ref other => panic!("expected surface_coupled, got {other:?}"),
        }
    }

    /// A config with no environments at all still parses — the run reports the
    /// empty boundary flux itself, with a message naming the cause.
    #[test]
    fn surface_coupled_without_workflow_params_is_an_error() {
        let toml = r#"
mode = "adjoint"
workflow = "surface_coupled"
n_histories = 10
output_path = "r.h5"
geometry_path = "g.mcnp"
xs_path = "/d"
source_path = "/d"
"#;
        let err = TransportConfig::from_toml_str(toml).unwrap_err();
        assert!(
            matches!(err, ConfigError::MissingWorkflowParams("surface_coupled")),
            "expected a missing-params error naming the workflow, got {err:?}"
        );
    }

    /// Every table refuses a key it does not know, and the message names it.
    #[test]
    fn a_misspelled_setting_is_refused_in_every_table() {
        let head = "mode = \"adjoint\"\nworkflow = \"pure_adjoint\"\nn_histories = 10\n\
                    output_path = \"r.h5\"\ngeometry_path = \"g\"\nxs_path = \"d\"\nsource_path = \"d\"\n";
        let source = "[forward_source]\nregion_id = 1\nparticle = \"proton\"\n";
        let mesh = "[[mesh_tally]]\nname = \"m\"\norigin = [0, 0, 0]\nsize = [1, 1, 1]\nbins = [1, 1, 1]\n";
        for (good, key) in [
            (String::new(), "n_historys = 5"),
            ("[weight]\n".into(), "adjoint_neutron = true"),
            ("[workflow_params]\n".into(), "forward_per_adjiont = 2"),
            (source.to_string(), "spatial_sigma = 1.0"),
            (
                format!(
                    "{source}[[forward_source.extra]]\nparticle = \"electron\"\nfluence_file = \"e\"\n"
                ),
                "scale = 2.0",
            ),
            (mesh.to_string(), "scores = [\"dose\"]"),
        ] {
            TransportConfig::from_toml_str(&format!("{head}{good}")).expect("valid without the key");
            let err = TransportConfig::from_toml_str(&format!("{head}{good}{key}\n")).unwrap_err();
            let name = key.split(' ').next().unwrap();
            assert!(err.to_string().contains(name), "{name}: {err}");
        }
        let none = head.replace("n_histories = 10", "n_histories = 0");
        assert!(matches!(
            TransportConfig::from_toml_str(&none),
            Err(ConfigError::NoHistories)
        ));
    }

    #[test]
    fn parses_example_config() {
        let cfg = TransportConfig::from_toml_str(EXAMPLE).expect("example config parses");
        assert_eq!(cfg.mode, TransportMode::Adjoint);
        assert_eq!(cfg.n_histories, 1_000_000);
        assert!(cfg.weight.weight_diagnostics);
        assert_eq!(cfg.weight.region_importances, vec![0.5, 1.0, 2.0, 0.0]);
        match cfg.workflow {
            WorkflowMode::AdjointSurfaceForward {
                surface_detector_id,
                volume_detector_id,
                forward_per_adjoint,
                ..
            } => {
                assert_eq!(surface_detector_id, 2);
                assert_eq!(volume_detector_id, 3);
                assert_eq!(forward_per_adjoint, 5);
            }
            other => panic!("expected adjoint_surface_forward, got {other:?}"),
        }
    }

    #[test]
    fn parses_forward_source_table() {
        let text = r#"
mode = "forward"
workflow = "pure_forward"
n_histories = 100
output_path = "out.h5"
geometry_path = "geom.mcnp"
xs_path = "data"
source_path = "data"

[forward_source]
region_id = 0
particle = "electron"
fluence_file = "test_spectrums/foo.csv"
fluence_scale = 0.25
"#;
        let cfg = TransportConfig::from_toml_str(text).expect("parse");
        let fwd = cfg.forward_source.expect("forward_source");
        assert_eq!(fwd.region_id, 0);
        assert_eq!(fwd.particle, ParticleType::Electron);
        assert!((fwd.effective_fluence_scale() - 0.25).abs() < 1e-12);
        match cfg.workflow {
            WorkflowMode::PureForward => {}
            other => panic!("expected pure_forward, got {other:?}"),
        }
    }

    #[test]
    fn parses_detector_response_material() {
        let text = r#"
mode = "adjoint"
workflow = "pure_adjoint"
n_histories = 100
output_path = "out.h5"
geometry_path = "geom.mcnp"
xs_path = "data"
source_path = "data"

[weight]
detector_response_material = "silicon"
detector_areal_g_cm2 = 0.1
"#;
        let cfg = TransportConfig::from_toml_str(text).expect("parse");
        assert_eq!(
            cfg.weight.detector_response_material.as_deref(),
            Some("silicon")
        );
        assert_eq!(cfg.weight.detector_areal_g_cm2, Some(0.1));
    }

    #[test]
    fn forward_source_geometry_default_scale() {
        let text = r#"
mode = "forward"
workflow = "pure_forward"
n_histories = 100
output_path = "out.h5"
geometry_path = "geom.mcnp"
xs_path = "data"
source_path = "data"

[forward_source]
region_id = 2
particle = "proton"
fluence_file = "test_spectrums/foo.csv"
transport_geometry = "spherical_4pi"
"#;
        let cfg = TransportConfig::from_toml_str(text).expect("parse");
        let fwd = cfg.forward_source.expect("forward_source");
        assert!((fwd.effective_fluence_scale() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn parses_source_sampling_table() {
        let text = r#"
mode = "forward"
workflow = "pure_forward"
n_histories = 100
output_path = "out.h5"
geometry_path = "geom.mcnp"
xs_path = "data"
source_path = "data"
source_sampling = "fixed_per_bin"

[forward_source]
region_id = 0
particle = "proton"
fluence_file = "test_spectrums/foo.csv"
"#;
        let cfg = TransportConfig::from_toml_str(text).expect("parse");
        assert_eq!(cfg.source_sampling, HistorySamplingMode::FixedPerBin);
    }

    #[test]
    fn weight_defaults_are_spec_values() {
        let w = WeightConfig::default();
        assert_eq!(w.adjoint_neutrons, None, "unset, so the run decides");
        assert_eq!(w.ww_lo, 0.25);
        assert_eq!(w.ww_hi, 4.0);
        assert_eq!(w.ww_survival_multiplier, 2.0);
    }

    // ── forward source kinds ─────────────────────────────────────────────────

    fn forward_config(source_table: &str) -> Result<TransportConfig, ConfigError> {
        TransportConfig::from_toml_str(&format!(
            r#"
mode = "forward"
workflow = "pure_forward"
n_histories = 100
output_path = "out.h5"
geometry_path = "geom.mcnp"
xs_path = "data"
source_path = "data"

[forward_source]
{source_table}
"#
        ))
    }

    /// A `[forward_source]` written before `kind` existed keeps meaning the
    /// white-boundary region source.
    #[test]
    fn omitted_kind_defaults_to_region() {
        let cfg = forward_config("region_id = 2\nparticle = \"proton\"").expect("parse");
        let src = cfg.forward_source.expect("source");
        assert_eq!(src.kind, ForwardSourceKind::Region);
        assert_eq!(src.region_id, 2);
        assert!(src.spread.is_identity());
    }

    #[test]
    fn seed_is_optional_and_read_when_present() {
        assert_eq!(
            forward_config("region_id = 0\nparticle = \"proton\"")
                .expect("parse")
                .seed,
            None
        );
        let cfg = TransportConfig::from_toml_str(
            r#"
mode = "forward"
workflow = "pure_forward"
n_histories = 100
seed = 4242
output_path = "out.h5"
geometry_path = "geom.mcnp"
xs_path = "data"
source_path = "data"
"#,
        )
        .expect("parse");
        assert_eq!(cfg.seed, Some(4242));
    }

    #[test]
    fn beam_kinds_parse_their_fields() {
        let cfg = forward_config(
            "kind = \"pencil\"\nparticle = \"proton\"\nenergy_mev = 100.0\n\
             position = [0.0, 0.0, -20.0]\ndirection = [0.0, 0.0, 1.0]",
        )
        .expect("parse");
        let src = cfg.forward_source.expect("source");
        assert_eq!(src.kind, ForwardSourceKind::Pencil);
        assert_eq!(src.energy_mev, Some(100.0));
        assert_eq!(src.direction, Some([0.0, 0.0, 1.0]));

        let cfg = forward_config(
            "kind = \"surface\"\nparticle = \"electron\"\nenergy_mev = 5.0\n\
             surface_id = 3\nradius_cm = 2.0\nhemisphere = \"isotropic\"\nalong_normal = false",
        )
        .expect("parse");
        let src = cfg.forward_source.expect("source");
        assert_eq!(src.surface_id, Some(3));
        assert_eq!(src.hemisphere, HemisphereDistribution::Isotropic);
        assert!(!src.along_normal);
    }

    #[test]
    fn spread_table_parses_and_defaults_to_exact() {
        let cfg = forward_config(
            "kind = \"pencil\"\nparticle = \"proton\"\nenergy_mev = 10.0\n\
             direction = [0.0, 0.0, 1.0]\n\n[forward_source.spread]\n\
             spatial_sigma_cm = 0.25\nenergy_sigma_mev = 1.0\nangular_sigma_deg = 2.0",
        )
        .expect("parse");
        let s = cfg.forward_source.expect("source").spread;
        assert_eq!(s.spatial_sigma_cm, 0.25);
        assert_eq!(s.energy_sigma_mev, 1.0);
        assert_eq!(s.angular_sigma_deg, 2.0);
        assert!(!s.is_identity());
    }

    /// A source missing a key its kind needs must fail at parse time — birthing
    /// zero primaries and reporting a silent zero would be far worse.
    #[test]
    fn incomplete_beam_sources_are_rejected_at_parse_time() {
        let cases = [
            ("kind = \"point\"\nparticle = \"proton\"", "energy_mev"),
            (
                "kind = \"pencil\"\nparticle = \"proton\"\nenergy_mev = 1.0",
                "direction",
            ),
            (
                "kind = \"pencil\"\nparticle = \"proton\"\nenergy_mev = 1.0\ndirection = [0.0, 0.0, 0.0]",
                "zero vector",
            ),
            (
                "kind = \"surface\"\nparticle = \"proton\"\nenergy_mev = 1.0",
                "surface_id",
            ),
            (
                "kind = \"point\"\nparticle = \"proton\"\nenergy_mev = -1.0",
                "positive",
            ),
            (
                "kind = \"point\"\nparticle = \"proton\"\nenergy_mev = 1.0\n\
                 [forward_source.spread]\nspatial_sigma_cm = -1.0",
                "negative",
            ),
        ];
        for (table, needle) in cases {
            let err = forward_config(table)
                .err()
                .unwrap_or_else(|| panic!("{table:?} should not parse"))
                .to_string();
            assert!(
                err.contains(needle),
                "{table:?} gave {err:?}, expected it to mention {needle:?}"
            );
        }
    }

    #[test]
    fn unknown_hemisphere_is_named_in_the_error() {
        let err = forward_config(
            "kind = \"surface\"\nparticle = \"proton\"\nenergy_mev = 1.0\n\
             surface_id = 1\nhemisphere = \"sideways\"",
        )
        .expect_err("should not parse")
        .to_string();
        assert!(err.contains("sideways"), "{err}");
    }
}
