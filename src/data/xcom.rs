use anyhow::{Context, Result};
use std::fs;
use std::path::Path;

use crate::physics::lepton::photon::PhotonInteractionRow;
use crate::physics::MaterialKind;

pub fn parse_xcom_text(path: &Path, material: MaterialKind) -> Result<Vec<PhotonInteractionRow>> {
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    Ok(parse_xcom_table(&text, material))
}

pub fn parse_xcom_table(text: &str, material: MaterialKind) -> Vec<PhotonInteractionRow> {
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
        let Ok(photoelectric) = parse_num(tokens[1]) else {
            continue;
        };
        let Ok(compton) = parse_num(tokens[2]) else {
            continue;
        };
        let Ok(pair) = parse_num(tokens[3]) else {
            continue;
        };
        let total = tokens
            .get(4)
            .and_then(|v| parse_num(v).ok())
            .unwrap_or(photoelectric + compton + pair);
        rows.push(PhotonInteractionRow {
            material,
            energy_mev,
            photoelectric_cm2_g: photoelectric,
            compton_cm2_g: compton,
            pair_cm2_g: pair,
            total_cm2_g: total,
        });
    }
    rows.sort_by(|a, b| a.energy_mev.total_cmp(&b.energy_mev));
    rows
}

pub fn write_photon_interactions(path: &Path, rows: &[PhotonInteractionRow]) -> Result<()> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent)?;
    }
    let mut writer = csv::Writer::from_path(path)?;
    writer.write_record([
        "material",
        "energy_MeV",
        "photoelectric_cm2_g",
        "compton_cm2_g",
        "pair_cm2_g",
        "total_cm2_g",
    ])?;
    for row in rows {
        writer.write_record([
            row.material.to_string(),
            row.energy_mev.to_string(),
            row.photoelectric_cm2_g.to_string(),
            row.compton_cm2_g.to_string(),
            row.pair_cm2_g.to_string(),
            row.total_cm2_g.to_string(),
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
    fn parses_xcom_fixture() {
        let text = include_str!("../../data/fixtures/xcom_al.txt");
        let rows = parse_xcom_table(text, MaterialKind::Al);
        assert_eq!(rows.len(), 4);
        assert!((rows[2].total_cm2_g - 0.0605).abs() < 1e-12);
    }
}
