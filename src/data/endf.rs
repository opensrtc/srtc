use anyhow::{Context, Result};
use std::fs;
use std::path::Path;

#[derive(Debug, Clone)]
pub struct EndfCrossSection {
    pub mf: u32,
    pub mt: u32,
    pub points: Vec<(f64, f64)>,
}

pub fn parse_endf_file(path: &Path) -> Result<Vec<EndfCrossSection>> {
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    Ok(parse_endf_text(&text))
}

pub fn parse_endf_text(text: &str) -> Vec<EndfCrossSection> {
    // Minimal MVP parser. It supports fixture-friendly ENDF-like records:
    //   MF MT
    //   E SIGMA
    //   ...
    //   END
    // and also lines with at least four fields where fields 1,2 are MF/MT and fields 3,4 are E/sigma.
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

pub fn parse_endf_float(value: &str) -> Result<f64, std::num::ParseFloatError> {
    let value = value.replace('D', "E").replace('d', "e");
    if value.contains('E') || value.contains('e') {
        return value.parse();
    }
    // Handle classic ENDF mantissa+sign exponent, e.g. 1.23456+3.
    if let Some(idx) = value[1..].find(['+', '-']) {
        let idx = idx + 1;
        let converted = format!("{}E{}", &value[..idx], &value[idx..]);
        converted.parse()
    } else {
        value.parse()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_endf_fixture_sections() {
        let text = include_str!("../../data/fixtures/endf_xs_fixture.endf");
        let sections = parse_endf_text(text);
        assert_eq!(sections.len(), 2);
        assert_eq!(sections[0].mt, 2);
        assert_eq!(sections[0].points.len(), 3);
    }

    #[test]
    fn parses_endf_float_without_e() {
        let value = parse_endf_float("1.00000+3").unwrap();
        assert_eq!(value, 1000.0);
    }
}
