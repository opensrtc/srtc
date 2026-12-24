use anyhow::{bail, Result};
use serde::Deserialize;
use std::fmt;
use std::str::FromStr;

pub use super::materials::MaterialKind;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum ParticleKind {
    Proton,
    Neutron,
    Electron,
    Photon,
    Alpha,
    Deuteron,
    Triton,
    He3,
    /// Generic ion for GCR / heavy-ion transport (Z > He or uncommon isotopes).
    HeavyIon {
        z: u8,
        a: u16,
    },
    /// Test/scoring particle: zero cross section, no stopping, no reactions.
    Rustino,
}

impl ParticleKind {
    pub fn charge(self) -> i32 {
        match self {
            ParticleKind::Proton => 1,
            ParticleKind::Neutron => 0,
            ParticleKind::Electron => -1,
            ParticleKind::Photon => 0,
            ParticleKind::Alpha => 2,
            ParticleKind::Deuteron => 1,
            ParticleKind::Triton => 1,
            ParticleKind::He3 => 2,
            ParticleKind::HeavyIon { z, .. } => z as i32,
            ParticleKind::Rustino => 0,
        }
    }

    pub fn mass_number(self) -> f64 {
        match self {
            ParticleKind::Proton | ParticleKind::Neutron => 1.0,
            ParticleKind::Electron => 5.446e-4,
            ParticleKind::Photon => 0.0,
            ParticleKind::Alpha => 4.0,
            ParticleKind::Deuteron => 2.0,
            ParticleKind::Triton | ParticleKind::He3 => 3.0,
            ParticleKind::HeavyIon { a, .. } => a as f64,
            ParticleKind::Rustino => 1.0,
        }
    }

    pub fn is_charged(self) -> bool {
        self.charge() != 0
    }

    /// True for particles used only in scoring/conservation checks (no material interactions).
    pub fn is_scoring_only(self) -> bool {
        matches!(self, ParticleKind::Rustino)
    }
}

impl fmt::Display for ParticleKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ParticleKind::Proton => f.write_str("proton"),
            ParticleKind::Neutron => f.write_str("neutron"),
            ParticleKind::Electron => f.write_str("electron"),
            ParticleKind::Photon => f.write_str("photon"),
            ParticleKind::Alpha => f.write_str("alpha"),
            ParticleKind::Deuteron => f.write_str("deuteron"),
            ParticleKind::Triton => f.write_str("triton"),
            ParticleKind::He3 => f.write_str("he3"),
            ParticleKind::Rustino => f.write_str("rustino"),
            ParticleKind::HeavyIon { z, a } => {
                write!(f, "{}{}", crate::physics::ion::element_symbol_public(*z), a)
            }
        }
    }
}

impl FromStr for ParticleKind {
    type Err = anyhow::Error;

    fn from_str(s: &str) -> Result<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "p" | "proton" => Ok(Self::Proton),
            "n" | "neutron" => Ok(Self::Neutron),
            "e-" | "electron" => Ok(Self::Electron),
            "photon" => Ok(Self::Photon),
            "alpha" | "he4" => Ok(Self::Alpha),
            "d" | "deuteron" => Ok(Self::Deuteron),
            "t" | "triton" => Ok(Self::Triton),
            "he3" => Ok(Self::He3),
            "rustino" => Ok(Self::Rustino),
            // `ion:Z:A`, the library's spelling of a nucleus (data/reference/ion_frag);
            // d, t, ³He and ⁴He map onto their own kinds.
            other if other.starts_with("ion:") => {
                let mut it = other[4..].split(':');
                let (Some(z), Some(a), None) = (it.next(), it.next(), it.next()) else {
                    bail!("bad ion spelling '{other}' (want ion:Z:A)")
                };
                let (z, a): (u8, u16) = (z.parse()?, a.parse()?);
                if z == 0 || a < u16::from(z) {
                    bail!("bad ion '{other}': need 1 ≤ Z ≤ A");
                }
                Ok(Self::from_ion(crate::physics::hadronic::heavy_ion::Ion {
                    z,
                    a,
                }))
            }
            other => bail!("unknown particle kind '{other}'"),
        }
    }
}

#[derive(Debug, Clone, Deserialize)]
pub struct StoppingPowerRow {
    #[serde(deserialize_with = "deserialize_particle")]
    pub particle: ParticleKind,
    #[serde(deserialize_with = "deserialize_material")]
    pub material: MaterialKind,
    #[serde(rename = "energy_MeV")]
    pub energy_mev: f64,
    #[serde(rename = "dEdx_MeV_cm2_g")]
    pub dedx_mev_cm2_g: f64,
}

#[derive(Debug, Clone, Deserialize)]
pub struct ReactionRow {
    #[serde(deserialize_with = "deserialize_particle")]
    pub projectile: ParticleKind,
    #[serde(deserialize_with = "deserialize_material")]
    pub target: MaterialKind,
    #[serde(rename = "energy_MeV")]
    pub energy_mev: f64,
    pub channel: String,
    pub sigma_barn: f64,
}

#[derive(Debug, Clone, PartialEq, Deserialize)]
pub struct ProductRow {
    pub channel: String,
    #[serde(deserialize_with = "deserialize_particle")]
    pub product: ParticleKind,
    pub multiplicity: f64,
    pub energy_fraction: f64,
}

pub fn deserialize_particle<'de, D>(deserializer: D) -> Result<ParticleKind, D::Error>
where
    D: serde::Deserializer<'de>,
{
    let s = String::deserialize(deserializer)?;
    ParticleKind::from_str(&s).map_err(serde::de::Error::custom)
}

pub fn deserialize_material<'de, D>(deserializer: D) -> Result<MaterialKind, D::Error>
where
    D: serde::Deserializer<'de>,
{
    let s = String::deserialize(deserializer)?;
    MaterialKind::from_str(&s).map_err(serde::de::Error::custom)
}
