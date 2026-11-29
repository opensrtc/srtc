//! Ion identity helpers: parsing deck particle tokens (`ION Z= A=`, `FE56`),
//! (Z, A) ↔ [`ParticleKind`] conversion (p, d, t, ³He and α get their own kinds;
//! everything else is `HeavyIon`), element symbols and the most-abundant
//! isotope used for per-element (CREME96) environments.

use anyhow::{bail, Result};
use std::collections::HashMap;
use std::str::FromStr;

use super::hadronic::heavy_ion::Ion;
use super::types::ParticleKind;

/// Map a compendium-style particle token plus optional `Z=` / `A=` fields to a runtime particle.
pub fn parse_particle_spec(token: &str, fields: &HashMap<String, String>) -> Result<ParticleKind> {
    let upper = token.trim().to_ascii_uppercase();
    if upper == "ION" {
        let z = parse_u8_field(fields, "Z")?;
        let a = parse_u16_field(fields, "A")?;
        return ParticleKind::from_z_a(z, a);
    }
    if let Some((z, a)) = parse_element_mass_token(&upper)? {
        return ParticleKind::from_z_a(z, a);
    }
    ParticleKind::from_str(token)
}

fn parse_u8_field(fields: &HashMap<String, String>, key: &str) -> Result<u8> {
    parse_numeric_field(fields, key)?
        .try_into()
        .map_err(|_| anyhow::anyhow!("invalid {key} value for PARTICLE=ION (must fit in u8)"))
}

fn parse_u16_field(fields: &HashMap<String, String>, key: &str) -> Result<u16> {
    parse_numeric_field(fields, key)?
        .try_into()
        .map_err(|_| anyhow::anyhow!("invalid {key} value for PARTICLE=ION"))
}

fn parse_numeric_field(fields: &HashMap<String, String>, key: &str) -> Result<u64> {
    let value = fields
        .get(key)
        .map(String::as_str)
        .ok_or_else(|| anyhow::anyhow!("missing field {key} for PARTICLE=ION"))?;
    value
        .parse::<u64>()
        .map_err(|_| anyhow::anyhow!("invalid {key} value '{value}'"))
}

/// Parse tokens like `C12`, `FE56`, `O16`.
fn parse_element_mass_token(token: &str) -> Result<Option<(u8, u16)>> {
    let Some((symbol, mass)) = split_symbol_mass(token) else {
        return Ok(None);
    };
    let z = element_z(symbol)?;
    let a: u16 = mass
        .parse()
        .map_err(|_| anyhow::anyhow!("invalid mass number in ion token '{token}'"))?;
    Ok(Some((z, a)))
}

fn split_symbol_mass(token: &str) -> Option<(&str, &str)> {
    let bytes = token.as_bytes();
    let mut split = bytes.len();
    while split > 0 && bytes[split - 1].is_ascii_digit() {
        split -= 1;
    }
    if split == 0 || split == bytes.len() {
        return None;
    }
    Some((&token[..split], &token[split..]))
}

fn element_z(symbol: &str) -> Result<u8> {
    static SYMBOLS: [&str; 119] = [
        "", "H", "HE", "LI", "BE", "B", "C", "N", "O", "F", "NE", "NA", "MG", "AL", "SI", "P", "S",
        "CL", "AR", "K", "CA", "SC", "TI", "V", "CR", "MN", "FE", "CO", "NI", "CU", "ZN", "GA",
        "GE", "AS", "SE", "BR", "KR", "RB", "SR", "Y", "ZR", "NB", "MO", "TC", "RU", "RH", "PD",
        "AG", "CD", "IN", "SN", "SB", "TE", "I", "XE", "CS", "BA", "LA", "CE", "PR", "ND", "PM",
        "SM", "EU", "GD", "TB", "DY", "HO", "ER", "TM", "YB", "LU", "HF", "TA", "W", "RE", "OS",
        "IR", "PT", "AU", "HG", "TL", "PB", "BI", "PO", "AT", "RN", "FR", "RA", "AC", "TH", "PA",
        "U", "NP", "PU", "AM", "CM", "BK", "CF", "ES", "FM", "MD", "NO", "LR", "RF", "DB", "SG",
        "BH", "HS", "MT", "DS", "RG", "CN", "NH", "FL", "MC", "LV", "TS", "OG",
    ];
    for (z, candidate) in SYMBOLS.iter().enumerate().skip(1) {
        if symbol.eq_ignore_ascii_case(candidate) {
            return Ok(z as u8);
        }
    }
    bail!("unknown element symbol '{symbol}' in ion token")
}

impl ParticleKind {
    pub fn from_z_a(z: u8, a: u16) -> Result<Self> {
        if z == 0 || a == 0 {
            bail!("invalid ion Z={z} A={a}");
        }
        if (a as f64) < z as f64 {
            bail!("invalid ion Z={z} A={a}: mass number must be >= atomic number");
        }
        Ok(match (z, a) {
            (1, 1) => ParticleKind::Proton,
            (1, 2) => ParticleKind::Deuteron,
            (1, 3) => ParticleKind::Triton,
            (2, 3) => ParticleKind::He3,
            (2, 4) => ParticleKind::Alpha,
            _ => ParticleKind::HeavyIon { z, a },
        })
    }

    pub fn to_ion(self) -> Ion {
        match self {
            ParticleKind::Proton => Ion { z: 1, a: 1 },
            ParticleKind::Neutron => Ion { z: 0, a: 1 },
            ParticleKind::Deuteron => Ion { z: 1, a: 2 },
            ParticleKind::Triton => Ion { z: 1, a: 3 },
            ParticleKind::He3 => Ion { z: 2, a: 3 },
            ParticleKind::Alpha => Ion { z: 2, a: 4 },
            ParticleKind::HeavyIon { z, a } => Ion { z, a },
            ParticleKind::Electron | ParticleKind::Photon | ParticleKind::Rustino => {
                Ion { z: 0, a: 1 }
            }
        }
    }

    pub fn from_ion(ion: Ion) -> Self {
        if ion.z == 0 {
            return ParticleKind::Neutron;
        }
        ParticleKind::from_z_a(ion.z, ion.a)
            .unwrap_or(ParticleKind::HeavyIon { z: ion.z, a: ion.a })
    }

    pub fn is_heavy_ion(self) -> bool {
        matches!(self, ParticleKind::HeavyIon { .. })
    }

    pub fn ion_label(self) -> String {
        match self {
            ParticleKind::HeavyIon { z, a } => format!("{}{}", element_symbol(z), a),
            other => other.to_string(),
        }
    }
}

pub fn element_symbol_public(z: u8) -> &'static str {
    element_symbol(z)
}

/// Atomic number for an element symbol (`Fe`, `fe`, `FE`), or `None` if it is
/// not one. Case-insensitive; the public face of `element_z` for readers that
/// parse element names out of environment files.
pub fn element_z_public(symbol: &str) -> Option<u8> {
    element_z(symbol).ok()
}

/// Mass number of the most abundant naturally-occurring isotope of element `z`
/// (the longest-lived one above bismuth, where nothing is stable).
///
/// Elemental-flux environments — CREME96 tabulates flux per element Z, not per
/// isotope — need an A to become a transportable `ParticleKind`, and this is the
/// standard choice for GCR work: Z=6 is C-12, Z=26 is Fe-56, Z=28 is Ni-58.
/// It matters through A in two places, the MeV/nucleon → total-MeV energy axis
/// and the mass-scaled stopping power, so the ~1% spread of a real isotopic mix
/// against this single representative is far below the environment model's own
/// uncertainty.
pub fn most_abundant_a(z: u8) -> Option<u16> {
    static A_OF_Z: [u16; 93] = [
        0, 1, 4, 7, 9, 11, 12, 14, 16, 19, 20, 23, 24, 27, 28, 31, 32, 35, 40, 39, 40, 45, 48, 51,
        52, 55, 56, 59, 58, 63, 64, 69, 74, 75, 80, 79, 84, 85, 88, 89, 90, 93, 98, 98, 102, 103,
        106, 107, 114, 115, 120, 121, 130, 127, 132, 133, 138, 139, 140, 141, 142, 145, 152, 153,
        158, 159, 164, 165, 166, 169, 174, 175, 180, 181, 184, 187, 192, 193, 195, 197, 202, 205,
        208, 209, 209, 210, 222, 223, 226, 227, 232, 231, 238,
    ];
    A_OF_Z.get(z as usize).copied().filter(|a| *a > 0)
}

fn element_symbol(z: u8) -> &'static str {
    static SYMBOLS: [&str; 119] = [
        "X", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P",
        "S", "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
        "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh",
        "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
        "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re",
        "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
        "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db",
        "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
    ];
    SYMBOLS.get(z as usize).copied().unwrap_or("X")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::physics::hadronic::heavy_ion::{
        total_reaction_cross_section_barn, TotalReactionModel,
    };
    use std::collections::HashMap;

    #[test]
    fn carbon12_tripathi_sigma_is_positive() {
        let projectile = Ion { z: 6, a: 12 };
        let target = Ion { z: 13, a: 27 };
        let sigma = total_reaction_cross_section_barn(
            projectile,
            target,
            100.0,
            TotalReactionModel::Tripathi,
        );
        assert!(sigma > 0.0);
    }

    #[test]
    fn parses_ion_card_with_z_and_a_fields() {
        let mut fields = HashMap::new();
        fields.insert("Z".into(), "26".into());
        fields.insert("A".into(), "56".into());
        let particle = parse_particle_spec("ION", &fields).unwrap();
        assert_eq!(particle, ParticleKind::HeavyIon { z: 26, a: 56 });
    }

    #[test]
    fn parses_element_mass_shorthand() {
        let particle = parse_particle_spec("C12", &HashMap::new()).unwrap();
        assert_eq!(particle, ParticleKind::HeavyIon { z: 6, a: 12 });
        let alpha = parse_particle_spec("HE4", &HashMap::new()).unwrap();
        assert_eq!(alpha, ParticleKind::Alpha);
    }

    #[test]
    fn round_trips_light_ions() {
        for ion in [Ion { z: 1, a: 1 }, Ion { z: 2, a: 4 }, Ion { z: 8, a: 16 }] {
            let kind = ParticleKind::from_ion(ion);
            assert_eq!(kind.to_ion(), ion);
        }
    }

    #[test]
    fn parses_rustino_test_particle() {
        let particle = parse_particle_spec("rustino", &HashMap::new()).unwrap();
        assert_eq!(particle, ParticleKind::Rustino);
        assert!(particle.is_scoring_only());
        assert!(!particle.is_charged());
    }
}
