//! Tabulated dose-vs-shield-depth curves for ray-trace scoring.
//!
//! In `srtc raytrace` a curve is a cross-check only (`curve_dose_rad_day`):
//! the reported dose comes from the per-material deterministic engine. A curve
//! is looked up at a ray's total areal depth, so it treats every material on
//! the path as the curve's own.

use std::fs;
use std::path::Path;

use anyhow::{bail, Context, Result};

/// Parsed column units from a dose-depth CSV header row.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct CurveUnits {
    /// Human-readable depth column label (e.g. `depth (mm Aluminum)`).
    pub depth: String,
    /// Human-readable dose column label (e.g. `dose (rad/day)`).
    pub dose: String,
}

/// Options when loading a dose-depth curve from disk.
#[derive(Debug, Clone)]
pub struct CurveLoadOptions {
    /// Deck `DEPTH_UNIT=MM` fallback when the CSV has no units header.
    pub depth_is_mm: bool,
    pub log_log: bool,
    /// Material density [g/cm³] for mm→g/cm² conversion (Al default).
    pub default_density_g_cm3: f64,
}

impl Default for CurveLoadOptions {
    fn default() -> Self {
        Self {
            depth_is_mm: false,
            log_log: false,
            default_density_g_cm3: crate::validation::shield2dose::AL_DENSITY_G_CM3,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum DepthUnit {
    GCm2,
    Mm { density_g_cm3: f64 },
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum DoseUnit {
    RadPerDay,
    Gy,
}

/// Dose response as a function of shield areal depth [g/cm²].
///
/// Tabulated doses are stored internally as **rad/day** (matching ray-trace output).
#[derive(Debug, Clone)]
pub struct DoseDepthCurve {
    depths_g_cm2: Vec<f64>,
    doses_rad_day: Vec<f64>,
    log_log: bool,
    units: CurveUnits,
}

impl DoseDepthCurve {
    /// Build from parallel depth/dose arrays (must be same length, depths strictly increasing).
    ///
    /// Depths are [g/cm²]; doses are [rad/day].
    pub fn from_tabulation(depths_g_cm2: Vec<f64>, doses: Vec<f64>, log_log: bool) -> Result<Self> {
        if depths_g_cm2.len() != doses.len() || depths_g_cm2.is_empty() {
            bail!("dose-depth curve requires at least one (depth, dose) pair");
        }
        for w in depths_g_cm2.windows(2) {
            if w[1] <= w[0] {
                bail!("dose-depth depths must be strictly increasing");
            }
        }
        Ok(Self {
            depths_g_cm2,
            doses_rad_day: doses,
            log_log,
            units: CurveUnits {
                depth: "g/cm²".into(),
                dose: "rad/day".into(),
            },
        })
    }

    /// Identity curve `dose = depth` (validation helper).
    pub fn linear_identity() -> Self {
        Self {
            depths_g_cm2: vec![0.0, 1.0e6],
            doses_rad_day: vec![0.0, 1.0e6],
            log_log: false,
            units: CurveUnits {
                depth: "g/cm²".into(),
                dose: "rad/day".into(),
            },
        }
    }

    pub fn depths(&self) -> &[f64] {
        &self.depths_g_cm2
    }

    pub fn doses(&self) -> &[f64] {
        &self.doses_rad_day
    }

    pub fn units(&self) -> &CurveUnits {
        &self.units
    }

    /// Interpolated dose [rad/day] at `depth_g_cm2`.
    pub fn dose_at(&self, depth_g_cm2: f64) -> f64 {
        if depth_g_cm2 <= self.depths_g_cm2[0] {
            return self.doses_rad_day[0];
        }
        if depth_g_cm2 >= *self.depths_g_cm2.last().unwrap() {
            return *self.doses_rad_day.last().unwrap();
        }
        let idx = self
            .depths_g_cm2
            .partition_point(|&d| d < depth_g_cm2)
            .saturating_sub(1);
        let x0 = self.depths_g_cm2[idx];
        let x1 = self.depths_g_cm2[idx + 1];
        let y0 = self.doses_rad_day[idx];
        let y1 = self.doses_rad_day[idx + 1];
        if self.log_log && y0 > 0.0 && y1 > 0.0 && x0 > 0.0 && x1 > 0.0 {
            let log_t = (depth_g_cm2.ln() - x0.ln()) / (x1.ln() - x0.ln());
            let log_y = y0.ln() + log_t * (y1.ln() - y0.ln());
            log_y.exp()
        } else {
            let t = (depth_g_cm2 - x0) / (x1 - x0);
            y0 + t * (y1 - y0)
        }
    }
}

/// Load a two-column depth/dose table, parsing an optional units header on the first line.
pub fn from_csv_with_header(path: &Path, options: &CurveLoadOptions) -> Result<DoseDepthCurve> {
    let text = fs::read_to_string(path)
        .with_context(|| format!("reading dose-depth curve {}", path.display()))?;
    parse_curve_text(&text, path, options)
}

/// Load a two-column depth/dose table from CSV or whitespace text.
///
/// Accepts:
/// - Units header: `depth (mm Aluminum), dose (Gy)` then numeric rows
/// - Legacy column names: `depth_g_cm2,dose_rad_day`
/// - Shield2Dose-style export with `# Shielding depths (mm):` header
pub fn load_dose_depth_curve(
    path: &Path,
    depth_is_mm: bool,
    log_log: bool,
) -> Result<DoseDepthCurve> {
    from_csv_with_header(
        path,
        &CurveLoadOptions {
            depth_is_mm,
            log_log,
            ..CurveLoadOptions::default()
        },
    )
}

fn parse_curve_text(text: &str, path: &Path, options: &CurveLoadOptions) -> Result<DoseDepthCurve> {
    if let Some(depths_mm) =
        crate::validation::shield2dose::parse_header_numbers(text, "Shielding depths (mm):")
    {
        let values = crate::validation::shield2dose::last_data_values(text)
            .with_context(|| format!("missing dose row in {}", path.display()))?;
        let doses: Vec<f64> = values.into_iter().skip(4).collect();
        if depths_mm.len() != doses.len() {
            bail!(
                "Shield2Dose depth count {} != dose count {}",
                depths_mm.len(),
                doses.len()
            );
        }
        let rho = options.default_density_g_cm3;
        let depths_g_cm2: Vec<f64> = depths_mm.iter().map(|mm| mm_to_g_cm2(*mm, rho)).collect();
        let mut curve = DoseDepthCurve::from_tabulation(depths_g_cm2, doses, options.log_log)?;
        curve.units = CurveUnits {
            depth: format!("mm Al (ρ={rho:.4} g/cm³)"),
            dose: "rad/day".into(),
        };
        return Ok(curve);
    }

    // `#` lines BEFORE the first numeric row are comments (provenance notes such
    // as `# spectrum: ...` under the units header) and are skipped. The first
    // `#` line AFTER numeric rows have started ends the table: `dose_depth_curve`
    // (src/main.rs) appends a `# SPECTRA ...` section after the dose table when
    // built with `--spectra`, with its own columns, which must not be read as
    // more depth/dose rows. (Stopping at the very first `#` line, as this used
    // to, read zero rows from any curve with a comment above its data.)
    let mut data_lines: Vec<&str> = Vec::new();
    let mut seen_numeric = false;
    for line in text.lines().map(str::trim).filter(|l| !l.is_empty()) {
        if line.starts_with('#') {
            if seen_numeric {
                break;
            }
            continue;
        }
        if split_columns(line)
            .first()
            .is_some_and(|c| c.parse::<f64>().is_ok())
        {
            seen_numeric = true;
        }
        data_lines.push(line);
    }

    let (depth_unit, dose_unit, units, skip_first) = if data_lines
        .first()
        .is_some_and(|line| looks_like_units_header(line))
    {
        let first = data_lines[0];
        let parts = split_columns(first);
        if parts.len() < 2 {
            bail!(
                "units header must have depth and dose columns in {}",
                path.display()
            );
        }
        let parsed = parse_units_columns(parts[0], parts[1], options.default_density_g_cm3)?;
        (parsed.0, parsed.1, parsed.2, true)
    } else {
        let depth_unit = if options.depth_is_mm {
            DepthUnit::Mm {
                density_g_cm3: options.default_density_g_cm3,
            }
        } else {
            DepthUnit::GCm2
        };
        let units = CurveUnits {
            depth: if options.depth_is_mm {
                format!("mm (ρ={:.4} g/cm³)", options.default_density_g_cm3)
            } else {
                "g/cm²".into()
            },
            dose: "rad/day".into(),
        };
        (depth_unit, DoseUnit::RadPerDay, units, false)
    };

    let mut depths = Vec::new();
    let mut doses = Vec::new();
    for (i, line) in data_lines.iter().enumerate() {
        if skip_first && i == 0 {
            continue;
        }
        let parts = split_columns(line);
        if parts.len() < 2 {
            continue;
        }
        if parts[0].eq_ignore_ascii_case("depth")
            || parts[0].eq_ignore_ascii_case("depth_g_cm2")
            || parts[0].eq_ignore_ascii_case("depth_mm")
        {
            continue;
        }
        let depth_raw: f64 = parts[0]
            .parse()
            .with_context(|| format!("invalid depth '{line}'"))?;
        let dose_raw: f64 = parts[1]
            .parse()
            .with_context(|| format!("invalid dose '{line}'"))?;
        depths.push(convert_depth(depth_raw, depth_unit));
        doses.push(convert_dose(dose_raw, dose_unit));
    }

    if depths.is_empty() {
        bail!("no dose-depth data rows in {}", path.display());
    }
    let mut curve = DoseDepthCurve::from_tabulation(depths, doses, options.log_log)?;
    curve.units = units;
    Ok(curve)
}

fn split_columns(line: &str) -> Vec<&str> {
    if line.contains(',') {
        line.split(',').map(str::trim).collect()
    } else {
        line.split_whitespace().collect()
    }
}

fn looks_like_units_header(line: &str) -> bool {
    let parts = split_columns(line);
    if parts.len() < 2 {
        return false;
    }
    if parts[0].parse::<f64>().is_ok() && parts[1].parse::<f64>().is_ok() {
        return false;
    }
    let d = parts[0].to_ascii_lowercase();
    let dose = parts[1].to_ascii_lowercase();
    d.contains("depth") || dose.contains("dose")
}

fn parse_units_columns(
    depth_col: &str,
    dose_col: &str,
    default_density: f64,
) -> Result<(DepthUnit, DoseUnit, CurveUnits)> {
    let depth_unit = parse_depth_unit(depth_col, default_density)?;
    let dose_unit = parse_dose_unit(dose_col)?;
    Ok((
        depth_unit,
        dose_unit,
        CurveUnits {
            depth: depth_col.trim().into(),
            dose: dose_col.trim().into(),
        },
    ))
}

fn parse_depth_unit(label: &str, default_density: f64) -> Result<DepthUnit> {
    let norm = normalize_unit_label(label);
    if norm.contains("g/cm") || norm.contains("g cm") {
        return Ok(DepthUnit::GCm2);
    }
    if norm.contains("mm") {
        let density =
            if norm.contains("aluminum") || norm.contains("aluminium") || norm.contains(" al") {
                default_density
            } else {
                default_density
            };
        return Ok(DepthUnit::Mm {
            density_g_cm3: density,
        });
    }
    if norm == "depth" || norm.contains("depth_g") {
        return Ok(DepthUnit::GCm2);
    }
    if norm.contains("depth_mm") {
        return Ok(DepthUnit::Mm {
            density_g_cm3: default_density,
        });
    }
    bail!("unsupported depth unit in column '{label}'");
}

fn parse_dose_unit(label: &str) -> Result<DoseUnit> {
    let norm = normalize_unit_label(label);
    if norm.contains("gy") || norm.contains("gray") {
        return Ok(DoseUnit::Gy);
    }
    if norm.contains("rad") {
        return Ok(DoseUnit::RadPerDay);
    }
    if norm == "dose" {
        return Ok(DoseUnit::RadPerDay);
    }
    bail!("unsupported dose unit in column '{label}'");
}

fn normalize_unit_label(label: &str) -> String {
    label
        .trim()
        .to_ascii_lowercase()
        .replace('²', "2")
        .replace(['(', ')', '[', ']'], " ")
        .replace('_', " ")
        .split_whitespace()
        .collect::<Vec<_>>()
        .join(" ")
}

fn mm_to_g_cm2(mm: f64, density_g_cm3: f64) -> f64 {
    mm * density_g_cm3 / 10.0
}

fn convert_depth(raw: f64, unit: DepthUnit) -> f64 {
    match unit {
        DepthUnit::GCm2 => raw,
        DepthUnit::Mm { density_g_cm3 } => mm_to_g_cm2(raw, density_g_cm3),
    }
}

/// 1 Gy = 100 rad; ray-trace output uses rad/day.
fn convert_dose(raw: f64, unit: DoseUnit) -> f64 {
    match unit {
        DoseUnit::RadPerDay => raw,
        DoseUnit::Gy => raw * 100.0,
    }
}

/// Default Al density for mm→g/cm² when the deck does not override it.
pub fn default_curve_density(geometry: &crate::io::GeometryConfig) -> f64 {
    geometry
        .material_densities
        .get("AL")
        .copied()
        .or_else(|| geometry.material_densities.get("ALUMINUM").copied())
        .unwrap_or_else(|| crate::physics::MaterialKind::Al.density_g_cm3())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn linear_interpolation() {
        let curve =
            DoseDepthCurve::from_tabulation(vec![0.0, 1.0, 2.0], vec![10.0, 5.0, 1.0], false)
                .unwrap();
        assert!((curve.dose_at(0.5) - 7.5).abs() < 1e-12);
        assert!((curve.dose_at(0.0) - 10.0).abs() < 1e-12);
        assert!((curve.dose_at(3.0) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn log_log_interpolation() {
        let curve =
            DoseDepthCurve::from_tabulation(vec![1.0, 10.0], vec![100.0, 1.0], true).unwrap();
        let mid = curve.dose_at(10.0_f64.sqrt());
        assert!((mid - 10.0).abs() < 1e-6);
    }

    #[test]
    fn parses_units_header_mm_al_and_gy() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("curve.csv");
        let mut f = fs::File::create(&path).unwrap();
        writeln!(f, "depth (mm Aluminum), dose (Gy)").unwrap();
        writeln!(f, "1.0, 0.01").unwrap();
        writeln!(f, "2.0, 0.005").unwrap();
        drop(f);

        let rho = crate::validation::shield2dose::AL_DENSITY_G_CM3;
        let curve = from_csv_with_header(&path, &CurveLoadOptions::default()).unwrap();
        assert_eq!(curve.units().depth, "depth (mm Aluminum)");
        assert_eq!(curve.units().dose, "dose (Gy)");
        assert!((curve.depths()[0] - mm_to_g_cm2(1.0, rho)).abs() < 1e-9);
        assert!((curve.doses()[0] - 1.0).abs() < 1e-9); // 0.01 Gy = 1 rad/day
    }

    /// A mission curve generated with a heavy-ion environment carries a
    /// `heavy_ion` dose column and `# HI` / `# LET` sections after the table.
    /// The raytrace reader must take the TOTAL (column 1, which already
    /// includes the ion dose) and stop dead at the first `#` — the `# HI` rows
    /// are 7 comma columns starting with a depth, so a reader that kept going
    /// would happily read them as more depth/dose pairs and produce a curve
    /// whose "depths" were per-species summaries.
    #[test]
    fn heavy_ion_curve_reads_the_total_and_stops_at_the_sections() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("mission.csv");
        fs::write(
            &path,
            "depth (mm Aluminum), dose (rad/day), proton (rad/day), heavy_ion (rad/day)\n\
             0,3.100424e-2,3.037237e-2,6.318678e-4\n\
             18.525379770285294,2.131381e-3,1.676956e-3,4.515840e-4\n\
             \n\
             # HI_SOURCE CREME96: #/(m2.s.sr.MeV/nuc)\n\
             # HI depth_g_cm2,species,z,a,integral_flux_per_cm2_day,dose_rad_day,mean_let_keV_um\n\
             0.000000,Fe56,26,56,1.226457e0,6.724629e-5,7.958178e2\n\
             5.000000,Fe56,26,56,1.011000e0,5.100000e-5,8.100000e2\n\
             \n\
             # LET depth_g_cm2,let_low_keV_um,let_high_keV_um,flux_per_cm2_day,integral_flux_above_per_cm2_day\n\
             0.000000,1.0e-2,1.1e-2,0.0e0,5.6e4\n",
        )
        .unwrap();

        let curve = from_csv_with_header(&path, &CurveLoadOptions::default()).unwrap();
        assert_eq!(curve.depths().len(), 2, "only the two real depth rows");
        // Column 1 is the total, ion dose already inside it.
        assert!((curve.doses()[0] - 3.100424e-2).abs() < 1e-12);
        let rho = crate::validation::shield2dose::AL_DENSITY_G_CM3;
        assert!((curve.depths()[1] - mm_to_g_cm2(18.525379770285294, rho)).abs() < 1e-9);
    }

    #[test]
    fn comment_lines_above_the_data_are_skipped() {
        // The shipped example curves carry provenance comments between the
        // units header and the rows; those must not end the table.
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("commented.csv");
        fs::write(
            &path,
            "depth (g/cm²), dose (rad/day)\n\
             # spectrum: mono 100 MeV proton\n\
             # fluence_scale: StraightAhead half-space (0.25)\n\
             0.01,1.6e-6\n\
             0.02,1.5e-6\n\
             # SPECTRA depth,particle,...\n\
             0.01,proton,1,2,3\n",
        )
        .unwrap();
        let curve = from_csv_with_header(&path, &CurveLoadOptions::default()).unwrap();
        assert_eq!(
            curve.depths().len(),
            2,
            "two rows, the SPECTRA section excluded"
        );
        assert!((curve.doses()[1] - 1.5e-6).abs() < 1e-18);
    }

    #[test]
    fn legacy_header_without_parens() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("legacy.csv");
        fs::write(&path, "depth_g_cm2,dose_rad_day\n0.0,1.0\n0.1,0.5\n").unwrap();
        let curve = from_csv_with_header(&path, &CurveLoadOptions::default()).unwrap();
        assert!((curve.depths()[1] - 0.1).abs() < 1e-12);
        assert!((curve.doses()[1] - 0.5).abs() < 1e-12);
    }

    #[test]
    fn no_header_defaults_to_g_cm2_and_rad_day() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("plain.csv");
        fs::write(&path, "0.0,1.0\n0.27,0.5\n").unwrap();
        let curve = from_csv_with_header(&path, &CurveLoadOptions::default()).unwrap();
        assert!((curve.depths()[1] - 0.27).abs() < 1e-12);
        assert!((curve.doses()[1] - 0.5).abs() < 1e-12);
    }

    #[test]
    fn mm_al_conversion_matches_shield2dose_density() {
        // 10 mm of Al in the mission curves is 2.70 g/cm² (nominal density),
        // and that is the default a curve in mm is read with.
        let rho = CurveLoadOptions::default().default_density_g_cm3;
        assert!((mm_to_g_cm2(10.0, rho) - 2.70).abs() < 2e-3, "{rho}");
    }
}
