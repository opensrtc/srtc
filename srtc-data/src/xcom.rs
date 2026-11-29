use anyhow::{Context, Result};
use std::fs;
use std::path::Path;

#[derive(Debug, Clone)]
pub struct XcomPhotonPoint {
    pub material_name: String,
    pub energy_mev: f64,
    pub photoelectric_cm2_g: f64,
    pub compton_cm2_g: f64,
    pub pair_cm2_g: f64,
    pub total_cm2_g: f64,
}

pub fn parse_xcom_text(path: &Path, material_name: &str) -> Result<Vec<XcomPhotonPoint>> {
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    Ok(parse_xcom_table(&text, material_name))
}

pub fn parse_xcom_table(text: &str, material_name: &str) -> Vec<XcomPhotonPoint> {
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
        if tokens.len() < 5 {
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
        let Ok(total) = parse_num(tokens[4]) else {
            continue;
        };
        rows.push(XcomPhotonPoint {
            material_name: material_name.to_string(),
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

fn parse_num(value: &str) -> Result<f64, std::num::ParseFloatError> {
    value.replace('D', "E").replace('d', "e").parse()
}
