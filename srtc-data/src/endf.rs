//! Minimal line-oriented ENDF reader used by the manifest/seed path
//! (`crate::pipeline`, `crate::tendl`). The evaluated and multigroup builds use
//! the full TAB1 parser in `crate::endf6` / `endf_mf*` instead.

use anyhow::{Context, Result};
use std::fs;
use std::path::Path;

#[derive(Debug, Clone)]
pub struct EndfCrossSection {
    pub mf: u32,
    pub mt: u32,
    pub points: Vec<(f64, f64)>,
}

#[derive(Debug, Clone)]
pub struct Mf6ProductPoint {
    pub product: String,
    pub law: u8,
    pub energy_mev: f64,
    pub value: f64,
}

pub fn parse_endf_file(path: &Path) -> Result<Vec<EndfCrossSection>> {
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    Ok(parse_endf_text(&text))
}

pub fn parse_endf_text(text: &str) -> Vec<EndfCrossSection> {
    let mut sections = Vec::new();
    let mut current: Option<EndfCrossSection> = None;

    for raw in text.lines() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if line.eq_ignore_ascii_case("END") {
            if let Some(section) = current.take() {
                sections.push(section);
            }
            continue;
        }
        let tokens: Vec<_> = line.split_whitespace().collect();
        if tokens.len() == 2 {
            if let (Ok(mf), Ok(mt)) = (tokens[0].parse::<u32>(), tokens[1].parse::<u32>()) {
                if let Some(section) = current.take() {
                    sections.push(section);
                }
                current = Some(EndfCrossSection {
                    mf,
                    mt,
                    points: Vec::new(),
                });
                continue;
            }
        }
        if tokens.len() >= 4 {
            if let (Ok(mf), Ok(mt), Ok(e), Ok(sigma)) = (
                tokens[0].parse::<u32>(),
                tokens[1].parse::<u32>(),
                parse_endf_float(tokens[2]),
                parse_endf_float(tokens[3]),
            ) {
                match &mut current {
                    Some(section) if section.mf == mf && section.mt == mt => {
                        section.points.push((e, sigma));
                    }
                    _ => {
                        if let Some(section) = current.take() {
                            sections.push(section);
                        }
                        current = Some(EndfCrossSection {
                            mf,
                            mt,
                            points: vec![(e, sigma)],
                        });
                    }
                }
                continue;
            }
        }
        if tokens.len() >= 2 {
            if let (Ok(e), Ok(sigma)) = (parse_endf_float(tokens[0]), parse_endf_float(tokens[1])) {
                if let Some(section) = &mut current {
                    section.points.push((e, sigma));
                }
            }
        }
    }

    if let Some(section) = current {
        sections.push(section);
    }
    for section in &mut sections {
        section.points.sort_by(|a, b| a.0.total_cmp(&b.0));
    }
    sections
}

pub fn parse_mf6_text(text: &str, _channel: &str) -> Vec<Mf6ProductPoint> {
    let mut rows = Vec::new();
    let mut current_law = 1u8;
    let mut current_mf = 0u32;
    let mut current_mt = 0u32;

    for raw in text.lines() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if line.eq_ignore_ascii_case("END") {
            continue;
        }
        let tokens: Vec<_> = line.split_whitespace().collect();
        if tokens.len() == 2 {
            if let (Ok(mf), Ok(mt)) = (tokens[0].parse::<u32>(), tokens[1].parse::<u32>()) {
                current_mf = mf;
                current_mt = mt;
                continue;
            }
        }
        if current_mf != 6 {
            continue;
        }
        if tokens.len() >= 4 {
            if let Ok(law) = tokens[0].parse::<u8>() {
                current_law = law;
            }
            if tokens[0].chars().all(|c| c.is_ascii_digit()) && tokens.len() >= 4 {
                if let (Ok(energy), Ok(value)) =
                    (parse_endf_float(tokens[2]), parse_endf_float(tokens[3]))
                {
                    rows.push(Mf6ProductPoint {
                        product: tokens[1].to_string(),
                        law: current_law,
                        energy_mev: energy,
                        value,
                    });
                }
                continue;
            }
        }
        if tokens.len() >= 3 {
            let product = tokens[0].to_string();
            let Ok(multiplicity) = tokens[1].parse::<f64>() else {
                continue;
            };
            let Ok(energy_fraction) = tokens[2].parse::<f64>() else {
                continue;
            };
            rows.push(Mf6ProductPoint {
                product: product.clone(),
                law: current_law,
                energy_mev: 0.0,
                value: multiplicity,
            });
            rows.push(Mf6ProductPoint {
                product,
                law: current_law,
                energy_mev: 1.0,
                value: energy_fraction,
            });
            let _ = current_mt;
        }
    }
    rows.iter_mut().for_each(|row| {
        row.product = row.product.to_ascii_lowercase();
    });
    rows
}

pub fn parse_endf_float(value: &str) -> Result<f64, std::num::ParseFloatError> {
    let value = value.trim().replace('D', "E").replace('d', "e");
    if value.is_empty() {
        return "".parse::<f64>();
    }
    if value.contains('E') || value.contains('e') {
        return value.parse();
    }
    if let Some(idx) = value[1..].find(['+', '-']) {
        let idx = idx + 1;
        let converted = format!("{}E{}", &value[..idx], &value[idx..]);
        converted.parse()
    } else {
        value.parse()
    }
}
