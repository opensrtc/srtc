//! Parse default source spectra (AP9 proton CSV, AE9 electron IRENE file) so the
//! Environment tab starts with a realistic 350 km LEO spectrum for testing.

use std::path::Path;

use serde::Serialize;

#[derive(Debug, Clone, Serialize)]
pub struct Point {
    pub energy_mev: f64,
    pub value: f64,
}

/// Two-column `energy,flux` CSV (quoted headers/rows tolerated).
pub fn parse_two_column(path: &Path) -> Vec<Point> {
    let Ok(text) = std::fs::read_to_string(path) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    for line in text.lines() {
        let mut it = line.split(',');
        let e = it.next().unwrap_or("").trim().trim_matches('"');
        let v = it.next().unwrap_or("").trim().trim_matches('"');
        if let (Ok(e), Ok(v)) = (e.parse::<f64>(), v.parse::<f64>()) {
            if e > 0.0 && v > 0.0 {
                out.push(Point {
                    energy_mev: e,
                    value: v,
                });
            }
        }
    }
    out
}

/// IRENE fluence export: energy grid from the `# Energy levels (MeV): …` header,
/// fluences from the first data row (columns after datetime,posx,posy,posz).
pub fn parse_irene_fluence(path: &Path) -> Vec<Point> {
    let Ok(text) = std::fs::read_to_string(path) else {
        return Vec::new();
    };
    let energies: Vec<f64> = text
        .lines()
        .find(|l| l.contains("Energy levels"))
        .and_then(|l| l.split(':').nth(1))
        .map(|s| {
            s.split_whitespace()
                .filter_map(|t| t.parse::<f64>().ok())
                .collect()
        })
        .unwrap_or_default();

    let data_row = text
        .lines()
        .find(|l| !l.trim_start().starts_with('#') && !l.trim().is_empty());

    let mut out = Vec::new();
    if let Some(row) = data_row {
        let fields: Vec<&str> = row.split(',').collect();
        // datetime,posx,posy,posz then one fluence per energy level.
        for (i, e) in energies.iter().enumerate() {
            if let Some(v) = fields.get(4 + i).and_then(|f| f.trim().parse::<f64>().ok()) {
                if *e > 0.0 && v > 0.0 {
                    out.push(Point {
                        energy_mev: *e,
                        value: v,
                    });
                }
            }
        }
    }
    out
}

/// Auto-detect an IRENE fluence export (has an `Energy levels` header, any extension)
/// vs a plain 2-column CSV.
pub fn parse_auto(path: &Path) -> Vec<Point> {
    let is_irene = std::fs::read_to_string(path)
        .map(|t| t.lines().any(|l| l.contains("Energy levels")))
        .unwrap_or(false);
    if is_irene {
        parse_irene_fluence(path)
    } else {
        parse_two_column(path)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn parses_two_column_with_quotes() {
        let mut f = tempfile::NamedTempFile::new().unwrap();
        writeln!(f, "\"Energy\",\"flux\"\n0.1,10\n0.2,0\n0.5,5").unwrap();
        let pts = parse_two_column(f.path());
        assert_eq!(pts.len(), 2); // the 0-flux row is dropped
        assert_eq!(pts[0].energy_mev, 0.1);
    }

    #[test]
    fn parses_irene_fluence() {
        let mut f = tempfile::NamedTempFile::new().unwrap();
        writeln!(
            f,
            "# Energy levels (MeV):  0.1 0.5 1.0\n# datetime,posx,posy,posz,fluence\n57024.0,0,0,0,1.0e11,2.0e10,3.0e9"
        )
        .unwrap();
        let pts = parse_irene_fluence(f.path());
        assert_eq!(pts.len(), 3);
        assert_eq!(pts[1].energy_mev, 0.5);
        assert!((pts[1].value - 2.0e10).abs() < 1.0);
    }

    #[test]
    fn parse_auto_detects_irene_by_content_not_extension() {
        // A `.dat` IRENE export must still be recognised (content, not extension).
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("batch_example.dat");
        std::fs::write(
            &path,
            "# Energy levels (MeV):  0.1 0.5 1.0\n# datetime,posx,posy,posz,fluence\n57024.0,0,0,0,1.0e11,2.0e10,3.0e9\n",
        )
        .unwrap();
        let pts = parse_auto(&path);
        assert_eq!(pts.len(), 3);
        assert_eq!(pts[2].energy_mev, 1.0);
    }
}
