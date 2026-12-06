//! User-defined multigroup energy structures (MCNP-inspired deck syntax).
//!
//! Deck keywords `ilog` and `ilin` select log-uniform (equal lethargy / uniform in
//! ln E) and linear energy meshes. SRTC uses **natural logarithm** spacing for
//! `ilog`, which is the standard reactor/transport convention (equal lethargy
//! width). MCNP's `ilog` on source cards denotes log-*interpolation* between
//! tabulated points, not log10 bin edges; our multigroup mesh follows the
//! lethargy convention used throughout this crate (`GroupStructure::make_log_structure`).

use anyhow::{bail, Context, Result};
use serde::{Deserialize, Serialize};

use super::groups::GroupStructure;

/// Which coupled particle block a group specification applies to.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ParticleGroupKind {
    Hadron,
    Electron,
    Photon,
}

impl ParticleGroupKind {
    pub fn parse(token: &str) -> Option<Self> {
        match token.to_ascii_lowercase().as_str() {
            "hadron" | "neutron" | "proton" | "h" | "n" | "1" => Some(Self::Hadron),
            "electron" | "e" | "2" => Some(Self::Electron),
            "photon" | "gamma" | "g" | "3" => Some(Self::Photon),
            _ => None,
        }
    }

    /// Default lower mesh bound [MeV] for deck two-arg `ilog`/`ilin` lines (1 keV for all blocks).
    pub fn default_e_min_mev(self) -> f64 {
        1.0e-3
    }
}

/// Species-specific spectrum energy caps used when `e_max_mev` is omitted from a group spec.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct SpectrumEnergyCaps {
    /// Maximum from electron and photon source spectra (AE9 lepton / γ lines).
    pub electron_mev: Option<f64>,
    /// Maximum from proton, neutron, and ion source spectra (AP9, GCR, HI primaries).
    pub proton_mev: Option<f64>,
}

impl SpectrumEnergyCaps {
    pub fn global_max(self) -> Option<f64> {
        match (self.electron_mev, self.proton_mev) {
            (Some(a), Some(b)) => Some(a.max(b)),
            (Some(a), None) => Some(a),
            (None, Some(b)) => Some(b),
            (None, None) => None,
        }
    }

    pub fn for_particle_group(self, particle: ParticleGroupKind) -> Option<f64> {
        match particle {
            ParticleGroupKind::Hadron => self.proton_mev,
            ParticleGroupKind::Electron | ParticleGroupKind::Photon => self.electron_mev,
        }
    }
}

/// Multigroup energy mesh selection for one particle block.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum EnergyGroupSpec {
    /// Equal lethargy width (uniform in ln E); deck keyword `ilog`.
    LogUniform {
        e_min_mev: f64,
        /// When `None`, resolved from the run spectrum maximum at build time.
        e_max_mev: Option<f64>,
        n_groups: usize,
    },
    /// Equal energy width; deck keyword `ilin`.
    Linear {
        e_min_mev: f64,
        e_max_mev: Option<f64>,
        n_groups: usize,
    },
    /// Explicit boundaries [MeV], descending (high energy first). The neutron
    /// mesh, and any mesh read back from a library, is given this way.
    Explicit { bounds_mev: Vec<f64> },
}

/// The default neutron mesh [MeV boundaries, descending], 1e-5 eV – 2 GeV:
///
/// | range | groups/decade |
/// |---|---|
/// | 1e-5 – 0.1 eV | one thermal group |
/// | 0.1 eV – 1 keV | 10 |
/// | 1 keV – 1 MeV | 50 (the resolved resonances and their windows) |
/// | 1 – 20 MeV | 30 |
/// | 20 MeV – 2 GeV | 15 |
///
/// Until 2026-12 neutrons shared the 100-group proton mesh, 1 keV – 2 GeV:
/// iron's resonance region had six groups a decade (the 24 keV window shared
/// a group with the 27.7 keV resonance), and a neutron slowing past 1 keV
/// left the mesh before it could thermalise and be captured. Behind 10 cm of
/// iron the 1–100 keV flux read 1.75–2.1× PHITS.
pub fn default_neutron_bounds_mev() -> Vec<f64> {
    let segments: [(f64, f64, usize); 4] = [
        (2000.0, 20.0, 15),
        (20.0, 1.0, 30),
        (1.0, 1.0e-3, 50),
        (1.0e-3, 1.0e-7, 10),
    ];
    let mut b = vec![segments[0].0];
    for (hi, lo, per_decade) in segments {
        let n = ((hi / lo).log10() * per_decade as f64).round().max(1.0) as usize;
        for i in 1..=n {
            b.push(hi * (lo / hi).powf(i as f64 / n as f64));
        }
    }
    // The thermal group.
    b.push(1.0e-11);
    b
}

impl EnergyGroupSpec {
    pub fn log_uniform(e_min_mev: f64, e_max_mev: Option<f64>, n_groups: usize) -> Self {
        Self::LogUniform {
            e_min_mev,
            e_max_mev,
            n_groups,
        }
    }

    pub fn linear(e_min_mev: f64, e_max_mev: Option<f64>, n_groups: usize) -> Self {
        Self::Linear {
            e_min_mev,
            e_max_mev,
            n_groups,
        }
    }

    pub fn n_groups(&self) -> usize {
        match self {
            Self::LogUniform { n_groups, .. } | Self::Linear { n_groups, .. } => *n_groups,
            Self::Explicit { bounds_mev } => bounds_mev.len().saturating_sub(1),
        }
    }

    /// Resolve `e_max_mev` from the spec or `spectrum_max_mev`, then build the mesh [eV].
    pub fn to_group_structure(
        &self,
        particle: ParticleGroupKind,
        spectrum_max_mev: Option<f64>,
    ) -> Result<GroupStructure> {
        match self {
            Self::LogUniform {
                e_min_mev,
                e_max_mev,
                n_groups,
            } => {
                let e_max = resolve_e_max_mev(*e_max_mev, spectrum_max_mev, particle)?;
                let e_min = *e_min_mev;
                Ok(GroupStructure::make_log_structure(
                    e_min * 1.0e6,
                    e_max * 1.0e6,
                    *n_groups,
                ))
            }
            Self::Linear {
                e_min_mev,
                e_max_mev,
                n_groups,
            } => {
                let e_max = resolve_e_max_mev(*e_max_mev, spectrum_max_mev, particle)?;
                let e_min = *e_min_mev;
                Ok(GroupStructure::make_linear_structure(
                    e_min * 1.0e6,
                    e_max * 1.0e6,
                    *n_groups,
                ))
            }
            Self::Explicit { bounds_mev } => {
                if bounds_mev.len() < 2
                    || bounds_mev.windows(2).any(|w| !(w[0] > w[1]))
                    || bounds_mev[bounds_mev.len() - 1] <= 0.0
                {
                    bail!("explicit group bounds must be positive and strictly descending");
                }
                Ok(GroupStructure {
                    bounds_ev: bounds_mev.iter().map(|e| e * 1.0e6).collect(),
                })
            }
        }
    }
}

fn fill_spec_e_max_from_caps(
    spec: &mut EnergyGroupSpec,
    particle: ParticleGroupKind,
    caps: SpectrumEnergyCaps,
) {
    let cap = caps.for_particle_group(particle);
    match spec {
        EnergyGroupSpec::LogUniform { e_max_mev, .. }
        | EnergyGroupSpec::Linear { e_max_mev, .. } => {
            if e_max_mev.is_none() {
                *e_max_mev = cap;
            }
        }
        EnergyGroupSpec::Explicit { .. } => {}
    }
}

fn resolve_e_max_mev(
    spec_max: Option<f64>,
    spectrum_max_mev: Option<f64>,
    particle: ParticleGroupKind,
) -> Result<f64> {
    if let Some(e) = spec_max {
        return Ok(e);
    }
    if let Some(e) = spectrum_max_mev {
        return Ok(e);
    }
    Ok(match particle {
        ParticleGroupKind::Hadron => 2000.0,
        ParticleGroupKind::Electron | ParticleGroupKind::Photon => 100.0,
    })
}

/// Per-particle multigroup specifications for a transport run.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct EnergyGroupConfig {
    pub hadron: Option<EnergyGroupSpec>,
    pub electron: Option<EnergyGroupSpec>,
    pub photon: Option<EnergyGroupSpec>,
    /// The neutron mesh; `None` takes [`default_neutron_bounds_mev`].
    pub neutron: Option<EnergyGroupSpec>,
}

impl EnergyGroupConfig {
    pub fn is_empty(&self) -> bool {
        self.hadron.is_none()
            && self.electron.is_none()
            && self.photon.is_none()
            && self.neutron.is_none()
    }

    /// Default multigroup meshes for space-radiation runs (log-spaced all blocks).
    pub fn legacy_defaults() -> Self {
        Self {
            hadron: Some(EnergyGroupSpec::log_uniform(1.0e-3, Some(2000.0), 100)),
            electron: Some(EnergyGroupSpec::log_uniform(1.0e-3, Some(100.0), 200)),
            photon: Some(EnergyGroupSpec::log_uniform(1.0e-3, Some(100.0), 200)),
            neutron: None,
        }
    }

    /// Space-radiation oriented defaults: log meshes with species-specific spectrum-capped E_max.
    pub fn space_radiation(caps: SpectrumEnergyCaps) -> Self {
        Self {
            hadron: Some(EnergyGroupSpec::log_uniform(1.0e-3, None, 100)),
            electron: Some(EnergyGroupSpec::log_uniform(1.0e-3, None, 200)),
            photon: Some(EnergyGroupSpec::log_uniform(1.0e-3, None, 200)),
            neutron: None,
        }
        .with_spectrum_caps(caps)
    }

    /// Fill omitted `e_max_mev` from per-species spectrum caps (explicit spec values win).
    pub fn with_spectrum_caps(self, caps: SpectrumEnergyCaps) -> Self {
        let mut out = self;
        if let Some(spec) = out.hadron.as_mut() {
            fill_spec_e_max_from_caps(spec, ParticleGroupKind::Hadron, caps);
        }
        if let Some(spec) = out.electron.as_mut() {
            fill_spec_e_max_from_caps(spec, ParticleGroupKind::Electron, caps);
        }
        if let Some(spec) = out.photon.as_mut() {
            fill_spec_e_max_from_caps(spec, ParticleGroupKind::Photon, caps);
        }
        out
    }

    pub fn resolved_hadron(&self) -> EnergyGroupSpec {
        self.hadron
            .clone()
            .unwrap_or_else(|| EnergyGroupSpec::log_uniform(1.0e-3, None, 100))
    }

    pub fn resolved_electron(&self) -> EnergyGroupSpec {
        self.electron
            .clone()
            .unwrap_or_else(|| EnergyGroupSpec::log_uniform(1.0e-3, None, 200))
    }

    pub fn resolved_photon(&self) -> EnergyGroupSpec {
        self.photon
            .clone()
            .unwrap_or_else(|| EnergyGroupSpec::log_uniform(1.0e-3, None, 200))
    }

    pub fn resolved_neutron(&self) -> EnergyGroupSpec {
        self.neutron
            .clone()
            .unwrap_or_else(|| EnergyGroupSpec::Explicit {
                bounds_mev: default_neutron_bounds_mev(),
            })
    }

    pub fn to_build_config(&self, caps: SpectrumEnergyCaps) -> ResolvedEnergyGroupConfig {
        ResolvedEnergyGroupConfig {
            neutron: self.resolved_neutron(),
            hadron: self.resolved_hadron(),
            electron: self.resolved_electron(),
            photon: self.resolved_photon(),
            spectrum_caps: caps,
        }
    }
}

/// Fully resolved specs ready for multigroup matrix generation.
#[derive(Debug, Clone)]
pub struct ResolvedEnergyGroupConfig {
    pub neutron: EnergyGroupSpec,
    pub hadron: EnergyGroupSpec,
    pub electron: EnergyGroupSpec,
    pub photon: EnergyGroupSpec,
    pub spectrum_caps: SpectrumEnergyCaps,
}

impl ResolvedEnergyGroupConfig {
    pub fn legacy() -> Self {
        EnergyGroupConfig::legacy_defaults().to_build_config(SpectrumEnergyCaps::default())
    }

    pub fn expected_n_h(&self) -> usize {
        self.hadron.n_groups()
    }

    pub fn expected_n_n(&self) -> usize {
        self.neutron.n_groups()
    }

    pub fn expected_n_e(&self) -> usize {
        self.electron.n_groups()
    }

    pub fn expected_n_g(&self) -> usize {
        self.photon.n_groups()
    }
}

/// Maximum tabulated energy [MeV] from a list of spectrum points.
pub fn max_particle_energy_from_spectrum(
    energies_mev: impl IntoIterator<Item = f64>,
) -> Option<f64> {
    energies_mev
        .into_iter()
        .filter(|e| *e > 0.0 && e.is_finite())
        .max_by(f64::total_cmp)
}

/// Parse one MCNP-style energy-group deck line.
///
/// Supported forms (whitespace-separated, `#` comments stripped by caller):
///
/// ```text
/// hadron  ilog  1.0   1000.0  100
/// hadron  ilog  1000.0        100      # e_min defaults to 1 MeV for hadron
/// 1       ilog  1000.0        100      # block id 1 = hadron
/// electron ilin 1e-3  100.0   200
/// ```
pub fn parse_energy_group_line(line: &str) -> Result<(ParticleGroupKind, EnergyGroupSpec)> {
    let tokens: Vec<&str> = line.split_whitespace().collect();
    if tokens.len() < 2 {
        bail!("energy group line needs at least particle and keyword: {line:?}");
    }
    let particle = ParticleGroupKind::parse(tokens[0])
        .with_context(|| format!("unknown particle/block id '{}'", tokens[0]))?;
    let keyword = tokens[1].to_ascii_lowercase();
    match keyword.as_str() {
        "vitamin_j" | "vitamin-j" | "vitaminj" | "vj" => {
            bail!(
                "VITAMIN-J hadron groups are no longer supported; use ilog (e.g. 'hadron ilog 2000 100')"
            );
        }
        "ilog" | "log" | "log_uniform" => parse_spacing_line(particle, &tokens[2..], true, line),
        "ilin" | "lin" | "linear" => parse_spacing_line(particle, &tokens[2..], false, line),
        other => bail!("unknown energy group keyword '{other}' in line: {line}"),
    }
}

fn parse_spacing_line(
    particle: ParticleGroupKind,
    args: &[&str],
    log: bool,
    line: &str,
) -> Result<(ParticleGroupKind, EnergyGroupSpec)> {
    let (e_min_mev, e_max_mev, n_groups) = match args.len() {
        2 => {
            let e_max = parse_f64(args[0], "e_max")?;
            let n = parse_usize(args[1], "n_groups")?;
            (particle.default_e_min_mev(), Some(e_max), n)
        }
        3 => {
            let e_min = parse_f64(args[0], "e_min")?;
            let e_max = parse_f64(args[1], "e_max")?;
            let n = parse_usize(args[2], "n_groups")?;
            (e_min, Some(e_max), n)
        }
        0 => bail!("{line}: ilog/ilin requires e_max and n_groups (or e_min e_max n_groups)"),
        _ => bail!("{line}: expected 2 or 3 numeric arguments after ilog/ilin"),
    };
    if n_groups < 1 {
        bail!("n_groups must be >= 1");
    }
    if e_min_mev <= 0.0 || e_max_mev <= Some(e_min_mev) {
        bail!("require 0 < e_min < e_max (got e_min={e_min_mev}, e_max={e_max_mev:?})");
    }
    let spec = if log {
        EnergyGroupSpec::log_uniform(e_min_mev, e_max_mev, n_groups)
    } else {
        EnergyGroupSpec::linear(e_min_mev, e_max_mev, n_groups)
    };
    Ok((particle, spec))
}

fn parse_f64(s: &str, label: &str) -> Result<f64> {
    s.parse::<f64>()
        .with_context(|| format!("invalid {label} '{s}'"))
}

fn parse_usize(s: &str, label: &str) -> Result<usize> {
    s.parse::<usize>()
        .with_context(|| format!("invalid {label} '{s}'"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_vitamin_j_keyword() {
        let err = parse_energy_group_line("hadron vitamin_j").unwrap_err();
        assert!(err.to_string().contains("no longer supported"));
    }

    #[test]
    fn parse_hadron_ilog_full_line() {
        let (p, spec) = parse_energy_group_line("hadron ilog 1.0 1000.0 100").unwrap();
        assert_eq!(p, ParticleGroupKind::Hadron);
        assert_eq!(spec, EnergyGroupSpec::log_uniform(1.0, Some(1000.0), 100));
    }

    #[test]
    fn parse_mcn_like_short_form() {
        let (p, spec) = parse_energy_group_line("1 ilog 1000 100").unwrap();
        assert_eq!(p, ParticleGroupKind::Hadron);
        assert_eq!(
            spec,
            EnergyGroupSpec::log_uniform(1.0e-3, Some(1000.0), 100)
        );
    }

    #[test]
    fn parse_electron_ilin() {
        let (p, spec) = parse_energy_group_line("electron ilin 1e-3 100.0 200").unwrap();
        assert_eq!(p, ParticleGroupKind::Electron);
        assert_eq!(spec, EnergyGroupSpec::linear(1.0e-3, Some(100.0), 200));
    }

    #[test]
    fn log_uniform_100_bins_from_1_to_1000_mev() {
        let spec = EnergyGroupSpec::log_uniform(1.0, Some(1000.0), 100);
        let gs = spec
            .to_group_structure(ParticleGroupKind::Hadron, None)
            .unwrap();
        assert_eq!(gs.n_groups(), 100);
        assert!((gs.bounds_ev[0] / 1.0e9 - 1.0).abs() < 1e-9);
        assert!((gs.bounds_ev[100] / 1.0e6 - 1.0).abs() < 1e-9);
        let w0 = gs.lethargy_width(0);
        for g in 1..100 {
            assert!((gs.lethargy_width(g) - w0).abs() < 1e-9);
        }
    }

    #[test]
    fn e_max_from_spectrum_when_omitted() {
        let spec = EnergyGroupSpec::log_uniform(1.0, None, 10);
        let gs = spec
            .to_group_structure(ParticleGroupKind::Hadron, Some(500.0))
            .unwrap();
        assert!((gs.bounds_ev[0] - 500.0e6).abs() / 500.0e6 < 1e-9);
    }

    #[test]
    fn default_e_min_is_one_kev_for_all_blocks() {
        assert_eq!(ParticleGroupKind::Hadron.default_e_min_mev(), 1.0e-3);
        assert_eq!(ParticleGroupKind::Electron.default_e_min_mev(), 1.0e-3);
        assert_eq!(ParticleGroupKind::Photon.default_e_min_mev(), 1.0e-3);
    }

    #[test]
    fn species_specific_e_max_from_caps() {
        let caps = SpectrumEnergyCaps {
            electron_mev: Some(50.0),
            proton_mev: Some(1500.0),
        };
        let spec_e = EnergyGroupSpec::log_uniform(1.0e-3, None, 10);
        let gs_e = spec_e
            .to_group_structure(
                ParticleGroupKind::Electron,
                caps.for_particle_group(ParticleGroupKind::Electron),
            )
            .unwrap();
        assert!((gs_e.bounds_ev[0] / 50.0e6 - 1.0).abs() < 1e-9);

        let spec_h = EnergyGroupSpec::log_uniform(1.0e-3, None, 10);
        let gs_h = spec_h
            .to_group_structure(
                ParticleGroupKind::Hadron,
                caps.for_particle_group(ParticleGroupKind::Hadron),
            )
            .unwrap();
        assert!((gs_h.bounds_ev[0] / 1500.0e6 - 1.0).abs() < 1e-9);
        assert!((gs_h.bounds_ev[0] - gs_e.bounds_ev[0]).abs() > 1.0e6);
    }

    #[test]
    fn resolved_defaults_use_one_kev_e_min() {
        let cfg = EnergyGroupConfig::default();
        let resolved = cfg.to_build_config(SpectrumEnergyCaps::default());
        match resolved.electron {
            EnergyGroupSpec::LogUniform { e_min_mev, .. } => assert_eq!(e_min_mev, 1.0e-3),
            _ => panic!("expected log uniform electron default"),
        }
    }
}
