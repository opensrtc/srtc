use anyhow::{Context, Result};
use std::fs;
use std::path::Path;

#[derive(Debug, Clone)]
pub struct NistStoppingPoint {
    pub particle: String,
    pub material_name: String,
    pub energy_mev: f64,
    pub total_mev_cm2_g: f64,
}

pub fn parse_nist_text(
    path: &Path,
    particle: &str,
    material_name: &str,
) -> Result<Vec<NistStoppingPoint>> {
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    Ok(parse_nist_table(&text, particle, material_name))
}

pub fn parse_nist_table(text: &str, particle: &str, material_name: &str) -> Vec<NistStoppingPoint> {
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
        let Ok(_collision) = parse_num(tokens[1]) else {
            continue;
        };
        let Ok(_extra) = parse_num(tokens[2]) else {
            continue;
        };
        let Ok(total) = parse_num(tokens[3]) else {
            continue;
        };
        rows.push(NistStoppingPoint {
            particle: particle.to_string(),
            material_name: material_name.to_string(),
            energy_mev,
            total_mev_cm2_g: total,
        });
    }
    rows.sort_by(|a, b| a.energy_mev.total_cmp(&b.energy_mev));
    rows
}

fn parse_num(value: &str) -> Result<f64, std::num::ParseFloatError> {
    value.replace('D', "E").replace('d', "e").parse()
}
