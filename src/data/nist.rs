use anyhow::{Context, Result};
use std::fs;
use std::path::Path;

use crate::physics::{MaterialKind, ParticleKind};

#[derive(Debug, Clone)]
pub struct NistStoppingPoint {
    pub particle: ParticleKind,
    pub material: MaterialKind,
    pub energy_mev: f64,
    pub collision_mev_cm2_g: f64,
    pub radiative_or_nuclear_mev_cm2_g: f64,
    pub total_mev_cm2_g: f64,
    pub range_g_cm2: Option<f64>,
}

pub fn parse_nist_text(
    path: &Path,
    particle: ParticleKind,
    material: MaterialKind,
) -> Result<Vec<NistStoppingPoint>> {
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    Ok(parse_nist_table(&text, particle, material))
}

pub fn parse_nist_table(
    text: &str,
    particle: ParticleKind,
    material: MaterialKind,
) -> Vec<NistStoppingPoint> {
    let mut rows = Vec::new();
    for line in text.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let tokens: Vec<_> = trimmed
            .split(|c: char| c == ',' || c.is_whitespace())
            .filter(|s| !s.is_empty())
            .collect();
        if tokens.len() < 4 {
            continue;
        }
        let Ok(energy_mev) = parse_num(tokens[0]) else {
            continue;
        };
        let Ok(collision) = parse_num(tokens[1]) else {
            continue;
        };
        let Ok(extra) = parse_num(tokens[2]) else {
            continue;
        };
        let Ok(total) = parse_num(tokens[3]) else {
            continue;
        };
        let range = tokens.get(4).and_then(|v| parse_num(v).ok());
        rows.push(NistStoppingPoint {
            particle,
            material,
            energy_mev,
            collision_mev_cm2_g: collision,
            radiative_or_nuclear_mev_cm2_g: extra,
            total_mev_cm2_g: total,
            range_g_cm2: range,
        });
    }
    rows.sort_by(|a, b| a.energy_mev.total_cmp(&b.energy_mev));
    rows
}

pub fn write_normalized(path: &Path, rows: &[NistStoppingPoint]) -> Result<()> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent)?;
    }
    let mut writer = csv::Writer::from_path(path)?;
    writer.write_record([
        "particle",
        "material",
        "energy_MeV",
        "collision_MeV_cm2_g",
        "radiative_or_nuclear_MeV_cm2_g",
        "total_MeV_cm2_g",
        "range_g_cm2",
    ])?;
    for row in rows {
        writer.write_record([
            row.particle.to_string(),
            row.material.to_string(),
            row.energy_mev.to_string(),
            row.collision_mev_cm2_g.to_string(),
            row.radiative_or_nuclear_mev_cm2_g.to_string(),
            row.total_mev_cm2_g.to_string(),
            row.range_g_cm2.unwrap_or(0.0).to_string(),
        ])?;
    }
    writer.flush()?;
    Ok(())
}

fn parse_num(value: &str) -> Result<f64, std::num::ParseFloatError> {
    value.replace('D', "E").replace('d', "e").parse()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_nist_fixture() {
        let text = include_str!("../../data/fixtures/nist_pstar_al.txt");
        let rows = parse_nist_table(text, ParticleKind::Proton, MaterialKind::Al);
        assert_eq!(rows.len(), 3);
        assert!((rows[1].total_mev_cm2_g - 7.5).abs() < 1e-12);
    }
}
