//! Heavy-ion (GCR) environment files: one reader, two formats.
//!
//! Everything downstream — `hi-environment`'s JSON dump, the heavy-ion depth
//! sweep, the dose-depth curve's ion column — wants the same thing: a list of
//! species, each a differential flux in SRTC's native **#/(cm²·day·MeV of total
//! ion energy)** against **total MeV**. This module is where an environment file
//! of either supported flavour becomes that.
//!
//! | Format | Recognised by | Axis as written | Flux as written |
//! |---|---|---|---|
//! | OLTARIS BON2020 | `array dimensions and data` header cards | MeV/amu | #/(cm²·day·EU*) |
//! | CREME96 | anything else | MeV/nucleon | #/(m²·s·sr·MeV/nuc) |
//!
//! ## Why CREME96 needs more care than BON2020
//!
//! BON2020 already writes the per-day, per-cm², omnidirectional convention SRTC
//! uses, so the only conversion is the per-amu energy axis (`oltaris_hi.rs` does
//! it). A CREME96 flux is a **directional rate**: per steradian, per second, per
//! square metre. Turning it into SRTC's units multiplies by 4π sr, by 1e-4 to
//! reach cm², and by 86400 to reach a day — a factor of ~108.6 all told, which is
//! exactly the kind of thing that silently produces a two-orders-of-magnitude
//! wrong dose if it is guessed at. So the assumed units are parsed out of the
//! file's own header when it states them, defaulted to CREME96's standard when it
//! does not, and **always reported** (`HiEnvironment::flux_note`) so the value
//! that was assumed is visible in the viewer rather than buried here.
//!
//! CREME96 tabulates flux per **element**, not per isotope; each Z is transported
//! as its most abundant isotope (`physics::ion::most_abundant_a`).

use std::path::Path;

use anyhow::{bail, Context, Result};

use crate::physics::ion::{element_symbol_public, element_z_public, most_abundant_a};
use crate::physics::ParticleKind;
// Seconds in a day — CREME96 rates are per second, SRTC's are per day. Crate-level
// because the charging fold needs the same number to divide a per-day fluence back
// down to a per-second current.
use crate::SECONDS_PER_DAY;

use super::SpectrumPoint;

/// cm² in a m² — CREME96 fluxes are per m².
const CM2_PER_M2: f64 = 1.0e4;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HiEnvFormat {
    /// OLTARIS BON2020 boundary/transmitted flux (`hi_flux_boundary.dat`).
    OltarisBon2020,
    /// CREME96-style per-element GCR flux table.
    Creme96,
}

impl HiEnvFormat {
    pub fn as_str(self) -> &'static str {
        match self {
            HiEnvFormat::OltarisBon2020 => "oltaris_bon2020",
            HiEnvFormat::Creme96 => "creme96",
        }
    }
}

impl std::str::FromStr for HiEnvFormat {
    type Err = anyhow::Error;
    fn from_str(s: &str) -> Result<Self> {
        match s
            .trim()
            .to_ascii_lowercase()
            .replace(['-', ' '], "_")
            .as_str()
        {
            "oltaris" | "oltaris_bon2020" | "bon2020" => Ok(HiEnvFormat::OltarisBon2020),
            "creme" | "creme96" | "crememc" | "creme_mc" => Ok(HiEnvFormat::Creme96),
            other => bail!("unknown heavy-ion environment format '{other}' (oltaris | creme96)"),
        }
    }
}

/// One species' differential flux, already in SRTC units.
#[derive(Debug, Clone)]
pub struct HiEnvSpecies {
    pub particle: ParticleKind,
    /// Display/selection name (`proton`, `alpha`, `Fe56`) — what `--species`
    /// matches and what the viewer's species filter lists.
    pub name: String,
    /// Differential flux #/(cm²·day·MeV) against TOTAL ion energy [MeV].
    pub points: Vec<SpectrumPoint>,
}

#[derive(Debug, Clone)]
pub struct HiEnvironment {
    pub format: HiEnvFormat,
    /// Human-readable statement of the unit convention the file was read under
    /// and any conversion applied — surfaced to the user, never silently held.
    pub flux_note: String,
    pub species: Vec<HiEnvSpecies>,
}

/// Which format a file is, from its content (not its extension): only OLTARIS
/// writes the `... array dimensions and data` header cards.
pub fn detect_format(text: &str) -> HiEnvFormat {
    if text.contains("array dimensions and data") {
        HiEnvFormat::OltarisBon2020
    } else {
        HiEnvFormat::Creme96
    }
}

/// Read a heavy-ion environment, auto-detecting the format (pass `format` to
/// force one — useful when a CREME96 export happens to carry OLTARIS-looking
/// text, or to get a clear error instead of a misparse).
pub fn load_hi_environment(path: &Path, format: Option<HiEnvFormat>) -> Result<HiEnvironment> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("reading heavy-ion environment {}", path.display()))?;
    let format = format.unwrap_or_else(|| detect_format(&text));
    match format {
        HiEnvFormat::OltarisBon2020 => load_oltaris(path),
        HiEnvFormat::Creme96 => parse_creme96(&text)
            .with_context(|| format!("parsing CREME96 heavy-ion environment {}", path.display())),
    }
}

fn load_oltaris(path: &Path) -> Result<HiEnvironment> {
    use crate::validation::oltaris_hi::{oltaris_particle_spectrum, parse_oltaris_hi_flux};

    let parsed = parse_oltaris_hi_flux(path)
        .with_context(|| format!("parsing heavy-ion environment {}", path.display()))?;
    let mut species = Vec::new();
    for index in 0..parsed.particles.len() {
        // Rows the resolver does not support (positrons, muons, pions) are
        // absent rather than zero — same as every other OLTARIS reader here.
        let Some(spec) = oltaris_particle_spectrum(&parsed, index) else {
            continue;
        };
        species.push(HiEnvSpecies {
            particle: spec.particle,
            name: spec.oltaris_name,
            points: spec.points,
        });
    }
    Ok(HiEnvironment {
        format: HiEnvFormat::OltarisBon2020,
        flux_note: "OLTARIS BON2020: #/(cm²·day·EU*) vs EU* (MeV/amu for ions) — \
                    converted to #/(cm²·day·MeV) vs total MeV"
            .to_string(),
        species,
    })
}

/// The unit convention a CREME96 file's flux column is in. Defaults are
/// CREME96's own (`#/(m²·s·sr·MeV/nuc)`); each field is overridden individually
/// when the file's header states something else.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Creme96Units {
    per_steradian: bool,
    /// Area unit: `1e4` when the flux is per m² (→ per cm²), `1.0` when already per cm².
    area_to_cm2: f64,
    /// Time unit: `86400` when the flux is per second (→ per day), `1.0` when already per day.
    time_to_day: f64,
}

impl Default for Creme96Units {
    fn default() -> Self {
        Self {
            per_steradian: true,
            area_to_cm2: 1.0 / CM2_PER_M2,
            time_to_day: SECONDS_PER_DAY,
        }
    }
}

impl Creme96Units {
    /// Scalar that takes the file's flux value to #/(cm²·day·MeV-per-nucleon).
    fn scale(&self) -> f64 {
        let omega = if self.per_steradian {
            4.0 * std::f64::consts::PI
        } else {
            1.0
        };
        omega * self.area_to_cm2 * self.time_to_day
    }

    fn describe(&self) -> String {
        let area = if self.area_to_cm2 == 1.0 {
            "cm²"
        } else {
            "m²"
        };
        let time = if self.time_to_day == 1.0 { "day" } else { "s" };
        let sr = if self.per_steradian { "·sr" } else { "" };
        format!(
            "CREME96: #/({area}·{time}{sr}·MeV/nuc) vs MeV/nucleon — ×{:.4e} to \
             #/(cm²·day·MeV) vs total MeV",
            self.scale()
        )
    }
}

/// Read the unit convention out of a CREME96 header. Only an explicit mention
/// overrides a default: a header that says nothing leaves CREME96's standard
/// units in place rather than guessing from the magnitude of the numbers.
fn creme96_units(header: &str) -> Creme96Units {
    let h = header.to_ascii_lowercase().replace(['^', '*'], "");
    let mut units = Creme96Units::default();
    if h.contains("/cm2") || h.contains("cm2-") || h.contains("cm2 ") || h.contains("(cm2") {
        units.area_to_cm2 = 1.0;
    }
    if h.contains("/day") || h.contains("day-") || h.contains("per day") || h.contains("day)") {
        units.time_to_day = 1.0;
    }
    // Omnidirectional/isotropic files state one or the other; a file that
    // mentions neither `sr` nor "omni" keeps CREME96's per-steradian default.
    if h.contains("omni") || h.contains("isotropic") || h.contains("4pi") || h.contains("4 pi") {
        units.per_steradian = false;
    } else if !h.contains("sr") {
        // No steradian anywhere in the header: still CREME96's default (its own
        // documentation writes the unit as #/m2-s-sr-MeV/nuc), left as-is.
    }
    units
}

/// What one non-data line turned out to be.
#[derive(Debug, Clone, PartialEq, Eq)]
enum HeaderKind {
    /// A species block header that resolved to (Z, A).
    Species(u8, u16),
    /// Written like a species header (`Z = 93`, `ION Xx`) but naming something
    /// this build cannot transport. Distinguished from prose so its data rows
    /// are DROPPED rather than silently appended to the previous species —
    /// which is what a plain `None` here would cause.
    Unsupported(String),
    /// Prose, units, a title — anything else.
    Other,
}

/// A CREME96 element-block header: `Z = 26`, `Z=26`, `ION 26`, `ELEMENT 26`,
/// `Fe`, `Fe56`, or a bare `26` on its own line.
fn creme96_species_header(line: &str) -> HeaderKind {
    let t = line.trim().trim_start_matches(['#', '!', '%', '*']).trim();
    if t.is_empty() {
        return HeaderKind::Other;
    }
    let upper = t.to_ascii_uppercase();
    let tokens: Vec<&str> = upper
        .split(|c: char| !c.is_ascii_alphanumeric())
        .filter(|s| !s.is_empty())
        .collect();
    if tokens.is_empty() {
        return HeaderKind::Other;
    }

    // `Z = 26`, `ION 26`, `ELEMENT 26 56`, `ISOTOPE 26 56`
    if matches!(
        tokens[0],
        "Z" | "ION" | "ELEMENT" | "ISOTOPE" | "SPECIES" | "NUCLEUS"
    ) {
        let nums: Vec<u32> = tokens[1..].iter().filter_map(|t| t.parse().ok()).collect();
        if let Some(&z) = nums.first() {
            let za = u8::try_from(z).ok().and_then(|z| {
                let a = nums
                    .get(1)
                    .and_then(|a| u16::try_from(*a).ok())
                    .or_else(|| most_abundant_a(z))?;
                Some((z, a))
            });
            return match za {
                Some((z, a)) => HeaderKind::Species(z, a),
                None => HeaderKind::Unsupported(t.to_string()),
            };
        }
        // `ION FE56` / `SPECIES FE`
        return match tokens.get(1).and_then(|sym| symbol_token_to_za(sym)) {
            Some((z, a)) => HeaderKind::Species(z, a),
            None => HeaderKind::Unsupported(t.to_string()),
        };
    }

    // A bare element symbol or symbol+mass (`FE`, `FE56`, `C12`).
    if tokens.len() == 1 {
        if let Some((z, a)) = symbol_token_to_za(tokens[0]) {
            return HeaderKind::Species(z, a);
        }
        // A bare atomic number on its own line.
        if let Ok(z) = tokens[0].parse::<u8>() {
            return match most_abundant_a(z) {
                Some(a) => HeaderKind::Species(z, a),
                None => HeaderKind::Unsupported(t.to_string()),
            };
        }
    }
    HeaderKind::Other
}

/// `FE` → (26, 56); `FE56` → (26, 56); anything else → None.
fn symbol_token_to_za(token: &str) -> Option<(u8, u16)> {
    let split = token
        .char_indices()
        .find(|(_, c)| c.is_ascii_digit())
        .map(|(i, _)| i)
        .unwrap_or(token.len());
    let (symbol, mass) = token.split_at(split);
    let z = element_z_public(symbol)?;
    if mass.is_empty() {
        most_abundant_a(z).map(|a| (z, a))
    } else {
        mass.parse::<u16>().ok().map(|a| (z, a))
    }
}

/// Element names on a wide-table header row (`Energy H He Li …`), if that is
/// what the line is: every token after the first must be an element symbol.
fn creme96_wide_header(line: &str) -> Option<Vec<(u8, u16)>> {
    let t = line.trim().trim_start_matches(['#', '!', '%', '*']).trim();
    let tokens: Vec<&str> = t
        .split(|c: char| c.is_whitespace() || c == ',' || c == ';' || c == '\t')
        .filter(|s| !s.is_empty())
        .collect();
    if tokens.len() < 3 {
        return None;
    }
    // The first token is the energy column's label in some form; the rest must
    // all resolve as elements, or this is not a species header.
    let first = tokens[0].to_ascii_lowercase();
    if !(first.contains("energy") || first.contains("mev") || first.starts_with('e')) {
        return None;
    }
    let mut out = Vec::new();
    for token in &tokens[1..] {
        // Strip a trailing unit parenthetical (`H(#/m2)`), then resolve.
        let clean: String = token
            .chars()
            .take_while(|c| c.is_ascii_alphanumeric())
            .collect();
        let za = symbol_token_to_za(&clean.to_ascii_uppercase())?;
        out.push(za);
    }
    Some(out)
}

fn numeric_fields(line: &str) -> Vec<f64> {
    line.split(|c: char| c.is_whitespace() || c == ',' || c == ';')
        .filter(|s| !s.is_empty())
        .map(|s| s.trim().trim_matches('"'))
        .map(|s| s.parse::<f64>().unwrap_or(f64::NAN))
        .collect()
}

/// Parse CREME96 text in either of its two layouts:
///
/// - **per-element blocks**: a species header line (`Z = 26`) followed by
///   `energy  flux` rows, repeated per element;
/// - **wide table**: an `Energy H He Li …` header followed by rows of one
///   energy and one flux per element.
pub fn parse_creme96(text: &str) -> Result<HiEnvironment> {
    // Everything before the first data row is the header, for unit sniffing.
    let header: String = text
        .lines()
        .take_while(|l| numeric_fields(l).iter().filter(|v| v.is_finite()).count() < 2)
        .collect::<Vec<_>>()
        .join("\n");
    let units = creme96_units(&header);
    let scale = units.scale();

    // (z, a) → energy [MeV/nuc] → flux, accumulated in file order.
    let mut order: Vec<(u8, u16)> = Vec::new();
    let mut rows: Vec<Vec<(f64, f64)>> = Vec::new();
    let index_of =
        |order: &mut Vec<(u8, u16)>, rows: &mut Vec<Vec<(f64, f64)>>, za: (u8, u16)| -> usize {
            if let Some(i) = order.iter().position(|x| *x == za) {
                i
            } else {
                order.push(za);
                rows.push(Vec::new());
                order.len() - 1
            }
        };

    let mut wide: Option<Vec<(u8, u16)>> = None;
    let mut current: Option<(u8, u16)> = None;
    // True after an `Unsupported` header: its rows belong to a species this
    // build cannot transport, so they are dropped rather than credited to
    // whichever species was open before it.
    let mut skipping_unsupported = false;

    for line in text.lines() {
        let values = numeric_fields(line);
        let numeric = values.len() >= 2 && values.iter().all(|v| v.is_finite());

        if !numeric {
            // Header-ish line: a species block header, a wide-table header, or
            // ordinary prose to ignore.
            if let Some(cols) = creme96_wide_header(line) {
                wide = Some(cols);
                current = None;
                skipping_unsupported = false;
                continue;
            }
            match creme96_species_header(line) {
                HeaderKind::Species(z, a) => {
                    current = Some((z, a));
                    skipping_unsupported = false;
                }
                HeaderKind::Unsupported(what) => {
                    eprintln!("srtc: skipping unsupported heavy-ion species header '{what}'");
                    current = None;
                    skipping_unsupported = true;
                }
                HeaderKind::Other => {}
            }
            continue;
        }

        if let Some(cols) = &wide {
            // Wide table: energy, then one flux per element column. A short row
            // is truncated data, not a different species set — take what is there.
            let energy = values[0];
            for (i, za) in cols.iter().enumerate() {
                let Some(&flux) = values.get(i + 1) else {
                    break;
                };
                let slot = index_of(&mut order, &mut rows, *za);
                rows[slot].push((energy, flux));
            }
            continue;
        }

        let Some(za) = current else {
            if skipping_unsupported {
                continue;
            }
            // Two numeric columns before any species header: a single unlabelled
            // spectrum is ambiguous (which ion?), so say so rather than guess.
            bail!(
                "found data rows before any species header (expected a line like \
                 'Z = 26', 'Fe56', or an 'Energy H He …' column header)"
            );
        };
        let slot = index_of(&mut order, &mut rows, za);
        rows[slot].push((values[0], values[1]));
    }

    if order.is_empty() {
        bail!("no species found — the file has no 'Z = …'/element header and no wide-table header");
    }

    let mut species = Vec::new();
    for (za, data) in order.iter().zip(rows.iter()) {
        let (z, a) = *za;
        let Ok(particle) = ParticleKind::from_z_a(z, a) else {
            eprintln!("srtc: skipping unsupported CREME96 species Z={z} A={a}");
            continue;
        };
        let a_f = a as f64;
        // Per nucleon → total: E_total = A·E/n, and the differential flux per
        // MeV/nuc becomes per MeV of total energy by dividing by A (the same
        // Jacobian `oltaris_hi::srtc_differential_flux` applies).
        let mut points: Vec<SpectrumPoint> = data
            .iter()
            .filter(|(e, v)| *e > 0.0 && *v > 0.0)
            .map(|(e, v)| SpectrumPoint {
                energy_mev: e * a_f,
                value: v * scale / a_f,
            })
            .collect();
        if points.is_empty() {
            continue;
        }
        points.sort_by(|x, y| {
            x.energy_mev
                .partial_cmp(&y.energy_mev)
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        species.push(HiEnvSpecies {
            particle,
            name: species_name(particle, z, a),
            points,
        });
    }

    if species.is_empty() {
        bail!("every species in the file was empty or unsupported");
    }
    Ok(HiEnvironment {
        format: HiEnvFormat::Creme96,
        flux_note: units.describe(),
        species,
    })
}

/// The name a species is listed and selected by. Matches OLTARIS' own naming for
/// the light species (`proton`, `alpha`, …) so a `--species proton,Fe56`
/// selection means the same thing whichever format the environment came from.
fn species_name(particle: ParticleKind, z: u8, a: u16) -> String {
    match particle {
        ParticleKind::Proton => "proton".to_string(),
        ParticleKind::Deuteron => "deuteron".to_string(),
        ParticleKind::Triton => "triton".to_string(),
        ParticleKind::He3 => "helion".to_string(),
        ParticleKind::Alpha => "alpha".to_string(),
        _ => format!("{}{}", element_symbol_public(z), a),
    }
}

/// Integrate a differential spectrum over energy [#/(cm²·day)] — trapezoid on
/// the file's own grid, matching `oltaris_hi::integrate_oltaris_flux`.
pub fn integrate_flux(points: &[SpectrumPoint]) -> f64 {
    if points.len() < 2 {
        return points.first().map(|p| p.value).unwrap_or(0.0);
    }
    points
        .windows(2)
        .map(|w| 0.5 * (w[0].value + w[1].value) * (w[1].energy_mev - w[0].energy_mev))
        .sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    const BLOCKS: &str = "\
! CREME96 GCR flux, solar minimum
! Energy (MeV/nuc)   Flux (#/m2-s-sr-MeV/nuc)
Z = 1
  1.000E+01  1.000E-01
  1.000E+02  1.000E-02
  1.000E+03  1.000E-04
Z = 26
  1.000E+01  1.000E-06
  1.000E+02  1.000E-07
  1.000E+03  1.000E-09
";

    const WIDE: &str = "\
# CREME96 differential flux  [#/m2/s/sr/(MeV/nuc)]
# Energy   H    He   Fe
1.0e1  1.0e-1  1.0e-2  1.0e-6
1.0e2  1.0e-2  1.0e-3  1.0e-7
";

    /// The conversion factor is the whole reason this reader exists: a CREME96
    /// value is per m², per second, per steradian, and SRTC wants per cm², per
    /// day, omnidirectional. Getting it wrong is a factor of ~108.6 in dose.
    #[test]
    fn creme96_units_convert_to_per_cm2_day() {
        let env = parse_creme96(BLOCKS).unwrap();
        let proton = env.species.iter().find(|s| s.name == "proton").unwrap();
        // A = 1, so the energy axis is unchanged and only the flux scales.
        assert_eq!(proton.points[0].energy_mev, 10.0);
        let expected = 1.0e-1 * 4.0 * std::f64::consts::PI * 1.0e-4 * 86400.0;
        assert!(
            (proton.points[0].value - expected).abs() < 1e-9 * expected,
            "got {} want {expected}",
            proton.points[0].value
        );
    }

    /// Per-nucleon → total energy, with the matching 1/A on the differential.
    #[test]
    fn creme96_scales_the_energy_axis_by_mass_number() {
        let env = parse_creme96(BLOCKS).unwrap();
        let fe = env.species.iter().find(|s| s.name == "Fe56").unwrap();
        assert_eq!(fe.particle, ParticleKind::HeavyIon { z: 26, a: 56 });
        assert!((fe.points[0].energy_mev - 560.0).abs() < 1e-9);
        let expected = 1.0e-6 * 4.0 * std::f64::consts::PI * 1.0e-4 * 86400.0 / 56.0;
        assert!((fe.points[0].value - expected).abs() < 1e-9 * expected);
    }

    #[test]
    fn creme96_reads_the_wide_table_layout() {
        let env = parse_creme96(WIDE).unwrap();
        let names: Vec<&str> = env.species.iter().map(|s| s.name.as_str()).collect();
        assert_eq!(names, vec!["proton", "alpha", "Fe56"]);
        // Each species must read its own column, scaled by its own mass.
        let to_srtc = 4.0 * std::f64::consts::PI * 1.0e-4 * 86400.0;
        for (s, (a, flux)) in env
            .species
            .iter()
            .zip([(1.0, 1.0e-1), (4.0, 1.0e-2), (56.0, 1.0e-6)])
        {
            assert_eq!(s.points.len(), 2, "{} lost a row", s.name);
            for (p, decade) in s.points.iter().zip([1.0, 10.0]) {
                let (energy, value) = (10.0 * decade * a, flux / decade * to_srtc / a);
                assert!(
                    (p.energy_mev / energy - 1.0).abs() < 1e-9,
                    "{}: {p:?}",
                    s.name
                );
                assert!((p.value / value - 1.0).abs() < 1e-9, "{}: {p:?}", s.name);
            }
        }
    }

    /// A header that states per-cm²-per-day units must not also get the m²→cm²
    /// and s→day factors applied on top.
    #[test]
    fn creme96_header_units_override_the_defaults() {
        let text = BLOCKS.replace("#/m2-s-sr-MeV/nuc", "#/cm2/day/sr/(MeV/nuc)");
        let env = parse_creme96(&text).unwrap();
        let proton = env.species.iter().find(|s| s.name == "proton").unwrap();
        let expected = 1.0e-1 * 4.0 * std::f64::consts::PI;
        assert!((proton.points[0].value - expected).abs() < 1e-9 * expected);
        assert!(env.flux_note.contains("cm²"), "{}", env.flux_note);
    }

    #[test]
    fn creme96_accepts_symbol_headers_and_explicit_isotopes() {
        use HeaderKind::*;
        assert_eq!(creme96_species_header("Z = 26"), Species(26, 56));
        assert_eq!(creme96_species_header("Z=8"), Species(8, 16));
        assert_eq!(creme96_species_header("Fe"), Species(26, 56));
        assert_eq!(creme96_species_header("C12"), Species(6, 12));
        assert_eq!(creme96_species_header("ION 26 54"), Species(26, 54));
        assert_eq!(creme96_species_header("  14  "), Species(14, 28));
        assert_eq!(creme96_species_header("this is prose"), Other);
        // Written like a header, names nothing transportable.
        assert!(matches!(creme96_species_header("Z = 99"), Unsupported(_)));
        assert!(matches!(creme96_species_header("ION Xx"), Unsupported(_)));
    }

    /// Rows under a species header this build cannot transport must be DROPPED,
    /// not appended to whichever species was open before it — the silent
    /// failure mode of treating an unresolvable header as prose.
    #[test]
    fn creme96_drops_rows_under_an_unsupported_species_header() {
        let text = "! Energy (MeV/nuc)  Flux (#/m2-s-sr-MeV/nuc)\n\
                    Z = 26\n\
                    1.000E+01  1.000E-06\n\
                    1.000E+02  1.000E-07\n\
                    Z = 99\n\
                    1.000E+01  9.999E+00\n\
                    1.000E+02  9.999E+00\n";
        let env = parse_creme96(text).unwrap();
        assert_eq!(env.species.len(), 1);
        let fe = &env.species[0];
        assert_eq!(fe.name, "Fe56");
        assert_eq!(fe.points.len(), 2, "the Z=99 rows must not join Fe-56");
    }

    #[test]
    fn format_detection_keys_on_content_not_extension() {
        assert_eq!(detect_format(BLOCKS), HiEnvFormat::Creme96);
        assert_eq!(
            detect_format("C\tEnergy array dimensions and data\n 1 125\n"),
            HiEnvFormat::OltarisBon2020
        );
    }

    /// Unlabelled two-column data is ambiguous — which ion? — and must fail
    /// loudly rather than being silently attributed to whatever came first.
    #[test]
    fn creme96_rejects_data_with_no_species_header() {
        let err = parse_creme96("1.0 2.0\n3.0 4.0\n").unwrap_err().to_string();
        assert!(err.contains("species header"), "{err}");
    }
}
