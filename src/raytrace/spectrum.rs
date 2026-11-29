//! Tabulated adjoint spectrum vs shield depth for ray-trace scoring.
//!
//! A [`SpectrumDepthTable`] is one material's spectrum-vs-depth table, read at
//! a ray's TOTAL areal depth. `MODE=SPECTRUM` no longer uses it — it runs the
//! per-material deterministic engine, and a run that still sets
//! `SPECTRUM_CURVE` / `RAYTRACE_SPECTRUM` is told so — but the loader and
//! `RaytraceSpectrumRunner` remain for the parity tests.

use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};

use crate::physics::ParticleKind;

/// One depth slice of a multigroup spectrum (proton or neutron).
#[derive(Debug, Clone, PartialEq)]
pub struct SpectrumDepthSlice {
    pub depth_g_cm2: f64,
    /// Group fluence values aligned with [`SpectrumDepthTable::bin_low_mev`].
    pub fluence: Vec<f64>,
}

/// Tabulated transmitted spectrum vs shield areal depth [g/cm²].
#[derive(Debug, Clone, PartialEq)]
pub struct SpectrumDepthTable {
    pub particle: ParticleKind,
    pub depths_g_cm2: Vec<f64>,
    pub slices: Vec<SpectrumDepthSlice>,
    pub bin_low_mev: Vec<f64>,
    pub bin_high_mev: Vec<f64>,
    pub log_log: bool,
}

impl SpectrumDepthTable {
    pub fn n_bins(&self) -> usize {
        self.bin_low_mev.len()
    }

    pub fn n_depths(&self) -> usize {
        self.depths_g_cm2.len()
    }

    /// Build from parallel depth slices (depths strictly increasing, bins aligned).
    pub fn from_slices(
        particle: ParticleKind,
        slices: Vec<SpectrumDepthSlice>,
        bin_low_mev: Vec<f64>,
        bin_high_mev: Vec<f64>,
        log_log: bool,
    ) -> Result<Self> {
        if slices.is_empty() || bin_low_mev.is_empty() || bin_low_mev.len() != bin_high_mev.len() {
            bail!("spectrum-depth table requires aligned depth slices and energy bins");
        }
        for s in &slices {
            if s.fluence.len() != bin_low_mev.len() {
                bail!(
                    "slice at depth {} has {} bins, expected {}",
                    s.depth_g_cm2,
                    s.fluence.len(),
                    bin_low_mev.len()
                );
            }
        }
        let mut depths_g_cm2: Vec<f64> = slices.iter().map(|s| s.depth_g_cm2).collect();
        depths_g_cm2.sort_by(|a, b| a.partial_cmp(b).unwrap());
        for w in depths_g_cm2.windows(2) {
            if w[1] <= w[0] {
                bail!("spectrum-depth depths must be strictly increasing");
            }
        }
        let mut ordered = slices;
        ordered.sort_by(|a, b| a.depth_g_cm2.partial_cmp(&b.depth_g_cm2).unwrap());
        Ok(Self {
            particle,
            depths_g_cm2,
            slices: ordered,
            bin_low_mev,
            bin_high_mev,
            log_log,
        })
    }

    /// Interpolate the spectrum at `depth_g_cm2` (per-bin linear or log-log).
    pub fn spectrum_at(&self, depth_g_cm2: f64) -> Vec<f64> {
        let n = self.n_bins();
        if self.depths_g_cm2.is_empty() {
            return vec![0.0; n];
        }
        if depth_g_cm2 <= self.depths_g_cm2[0] {
            return self.slices[0].fluence.clone();
        }
        if depth_g_cm2 >= *self.depths_g_cm2.last().unwrap() {
            return self.slices.last().unwrap().fluence.clone();
        }
        let idx = self
            .depths_g_cm2
            .partition_point(|&d| d < depth_g_cm2)
            .saturating_sub(1);
        let x0 = self.depths_g_cm2[idx];
        let x1 = self.depths_g_cm2[idx + 1];
        let y0 = &self.slices[idx].fluence;
        let y1 = &self.slices[idx + 1].fluence;
        let mut out = vec![0.0; n];
        for b in 0..n {
            out[b] = interpolate_scalar(depth_g_cm2, x0, x1, y0[b], y1[b], self.log_log);
        }
        out
    }

    /// Validation helper: spectrum proportional to depth in each bin.
    pub fn linear_depth_test(particle: ParticleKind, depths: &[f64], n_bins: usize) -> Self {
        let bin_low: Vec<f64> = (0..n_bins).map(|i| i as f64).collect();
        let bin_high: Vec<f64> = (0..n_bins).map(|i| (i + 1) as f64).collect();
        let slices = depths
            .iter()
            .map(|&d| SpectrumDepthSlice {
                depth_g_cm2: d,
                fluence: (0..n_bins).map(|b| d * (b as f64 + 1.0)).collect(),
            })
            .collect();
        Self::from_slices(particle, slices, bin_low, bin_high, false).unwrap()
    }
}

fn interpolate_scalar(x: f64, x0: f64, x1: f64, y0: f64, y1: f64, log_log: bool) -> f64 {
    if log_log && y0 > 0.0 && y1 > 0.0 && x0 > 0.0 && x1 > 0.0 {
        let log_t = (x.ln() - x0.ln()) / (x1.ln() - x0.ln());
        let log_y = y0.ln() + log_t * (y1.ln() - y0.ln());
        log_y.exp()
    } else {
        let t = (x - x0) / (x1 - x0);
        y0 + t * (y1 - y0)
    }
}

/// Result of a solid-angle-averaged spectrum ray trace.
#[derive(Debug, Clone, PartialEq)]
pub struct SpectrumAtDetector {
    pub particle: ParticleKind,
    pub fluence: Vec<f64>,
    pub n_rays: usize,
    pub mean_depth_g_cm2: f64,
    pub min_depth_g_cm2: f64,
    pub max_depth_g_cm2: f64,
    pub bin_low_mev: Vec<f64>,
    pub bin_high_mev: Vec<f64>,
}

/// Load a multi-depth spectrum table from IRENE-style proton CSV files.
///
/// Each file is `energy, fluence` with a header containing the depth in Al g/cm².
pub fn load_proton_spectrum_depth_files(paths: &[(f64, PathBuf)]) -> Result<SpectrumDepthTable> {
    if paths.is_empty() {
        bail!("no spectrum-depth files provided");
    }
    let mut slices = Vec::with_capacity(paths.len());
    let mut bin_low = Vec::new();
    let mut bin_high = Vec::new();
    for (depth, path) in paths {
        let (energies, values) = parse_irene_proton_csv(path)?;
        if bin_low.is_empty() {
            for w in energies.windows(2) {
                bin_low.push(w[0]);
                bin_high.push(w[1]);
            }
            if energies.len() >= 2 {
                let last = *energies.last().unwrap();
                let step = energies[1] - energies[0];
                bin_low.push(last);
                bin_high.push(last + step.max(last * 0.1));
            }
        } else if values.len() != bin_low.len() {
            bail!(
                "spectrum bin count mismatch in {} ({} vs {})",
                path.display(),
                values.len(),
                bin_low.len()
            );
        }
        slices.push(SpectrumDepthSlice {
            depth_g_cm2: *depth,
            fluence: values,
        });
    }
    SpectrumDepthTable::from_slices(ParticleKind::Proton, slices, bin_low, bin_high, true)
}

pub fn parse_irene_proton_csv(path: &Path) -> Result<(Vec<f64>, Vec<f64>)> {
    let text =
        fs::read_to_string(path).with_context(|| format!("reading spectrum {}", path.display()))?;
    let mut energies = Vec::new();
    let mut values = Vec::new();
    for line in text.lines().skip(1) {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        let parts: Vec<&str> = line.split(',').collect();
        if parts.len() < 2 {
            continue;
        }
        let e: f64 = parts[0]
            .trim()
            .trim_matches('"')
            .parse()
            .with_context(|| format!("invalid energy in {}", path.display()))?;
        let v: f64 = parts[1]
            .trim()
            .parse()
            .with_context(|| format!("invalid fluence in {}", path.display()))?;
        energies.push(e);
        values.push(v);
    }
    if energies.is_empty() {
        bail!("no spectrum rows in {}", path.display());
    }
    Ok((energies, values))
}

/// Parse depth [g/cm²] from filenames like `..._proton_0p5gcm2.csv`.
pub fn depth_from_proton_filename(name: &str) -> Option<f64> {
    let stem = Path::new(name).file_stem()?.to_str()?;
    let marker = "_proton_";
    let idx = stem.find(marker)? + marker.len();
    let tail = &stem[idx..];
    let depth_str = tail.strip_suffix("gcm2")?;
    let normalized = depth_str.replace('p', ".");
    normalized.parse().ok()
}

/// Lowercase filename prefix for a spectrum-vs-depth particle.
pub fn particle_dir_name(p: ParticleKind) -> Result<&'static str> {
    Ok(match p {
        ParticleKind::Proton => "proton",
        ParticleKind::Neutron => "neutron",
        ParticleKind::Electron => "electron",
        ParticleKind::Photon => "photon",
        other => bail!("spectrum-vs-depth not supported for {other:?}"),
    })
}

/// Parse depth [g/cm²] from a `<particle>_<d>gcm2.csv` filename (the generated
/// format), e.g. `neutron_5.0000gcm2.csv` or `proton_0p5gcm2.csv`. Requires the
/// exact particle prefix so `photon_` never matches `proton_`.
pub fn depth_from_filename(name: &str, particle: &str) -> Option<f64> {
    let stem = Path::new(name).file_stem()?.to_str()?;
    let tail = stem.strip_prefix(particle)?.strip_prefix('_')?;
    let depth_str = tail.strip_suffix("gcm2")?;
    depth_str.replace('p', ".").parse().ok()
}

/// Read a generated `<particle>_<d>gcm2.csv` (`bin_low_MeV,bin_high_MeV,fluence`).
fn parse_binned_spectrum_csv(path: &Path) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>)> {
    let text =
        fs::read_to_string(path).with_context(|| format!("reading spectrum {}", path.display()))?;
    let (mut lo, mut hi, mut fl) = (Vec::new(), Vec::new(), Vec::new());
    for line in text.lines().skip(1) {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        let p: Vec<&str> = line.split(',').collect();
        if p.len() < 3 {
            continue;
        }
        lo.push(
            p[0].trim()
                .parse()
                .with_context(|| format!("bin_low in {}", path.display()))?,
        );
        hi.push(
            p[1].trim()
                .parse()
                .with_context(|| format!("bin_high in {}", path.display()))?,
        );
        fl.push(
            p[2].trim()
                .parse()
                .with_context(|| format!("fluence in {}", path.display()))?,
        );
    }
    if lo.is_empty() {
        bail!("no spectrum rows in {}", path.display());
    }
    Ok((lo, hi, fl))
}

/// True if `dir` holds generated `<particle>_*gcm2.csv` files for `particle`.
pub fn dir_has_spectrum_files(dir: &Path, particle: ParticleKind) -> bool {
    let Ok(pname) = particle_dir_name(particle) else {
        return false;
    };
    let Ok(rd) = fs::read_dir(dir) else {
        return false;
    };
    rd.flatten()
        .any(|e| depth_from_filename(&e.file_name().to_string_lossy(), pname).is_some())
}

/// Load a spectrum-depth table from a directory of generated
/// `<particle>_<d>gcm2.csv` files (columns `bin_low_MeV,bin_high_MeV,fluence`).
pub fn load_spectrum_depth_dir(dir: &Path, particle: ParticleKind) -> Result<SpectrumDepthTable> {
    let pname = particle_dir_name(particle)?;
    let mut entries: Vec<(f64, PathBuf)> = Vec::new();
    for entry in fs::read_dir(dir).with_context(|| format!("reading {}", dir.display()))? {
        let entry = entry?;
        let name = entry.file_name();
        if let Some(d) = depth_from_filename(&name.to_string_lossy(), pname) {
            entries.push((d, entry.path()));
        }
    }
    if entries.is_empty() {
        bail!("no {pname}_*gcm2.csv files in {}", dir.display());
    }
    entries.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));

    let mut slices = Vec::with_capacity(entries.len());
    let mut bin_low: Vec<f64> = Vec::new();
    let mut bin_high: Vec<f64> = Vec::new();
    for (depth, path) in &entries {
        let (lo, hi, fluence) = parse_binned_spectrum_csv(path)?;
        if bin_low.is_empty() {
            bin_low = lo;
            bin_high = hi;
        } else if fluence.len() != bin_low.len() {
            bail!(
                "spectrum bin count mismatch in {} ({} vs {})",
                path.display(),
                fluence.len(),
                bin_low.len()
            );
        }
        slices.push(SpectrumDepthSlice {
            depth_g_cm2: *depth,
            fluence,
        });
    }
    SpectrumDepthTable::from_slices(particle, slices, bin_low, bin_high, true)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn depth_from_filename_parses() {
        assert!(
            (depth_from_proton_filename("350kmx350kmx53deg_proton_0p5gcm2.csv").unwrap() - 0.5)
                .abs()
                < 1e-12
        );
        assert!(
            (depth_from_proton_filename("350kmx350kmx53deg_proton_10p0gcm2.csv").unwrap() - 10.0)
                .abs()
                < 1e-12
        );
    }

    #[test]
    fn spectrum_interpolation_linear() {
        let table = SpectrumDepthTable::linear_depth_test(ParticleKind::Proton, &[1.0, 2.0], 2);
        let s = table.spectrum_at(1.5);
        assert!((s[0] - 1.5).abs() < 1e-12);
        assert!((s[1] - 3.0).abs() < 1e-12);
    }

    #[test]
    fn generated_filename_depth_parses_per_particle() {
        assert_eq!(
            depth_from_filename("neutron_5.0000gcm2.csv", "neutron"),
            Some(5.0)
        );
        assert_eq!(
            depth_from_filename("proton_0p5gcm2.csv", "proton"),
            Some(0.5)
        );
        // Exact prefix: photon_ must not match proton_ and vice versa.
        assert_eq!(depth_from_filename("photon_1.0000gcm2.csv", "proton"), None);
        assert_eq!(depth_from_filename("proton_1.0000gcm2.csv", "photon"), None);
    }

    #[test]
    fn load_generated_spectrum_dir_interpolates() {
        let dir = std::env::temp_dir().join(format!("srtc_specdir_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        // Two depths, two bins; fluence doubles from depth 0 → 10.
        std::fs::write(
            dir.join("neutron_0.0000gcm2.csv"),
            "bin_low_MeV,bin_high_MeV,fluence\n1.0,2.0,10.0\n2.0,4.0,4.0\n",
        )
        .unwrap();
        std::fs::write(
            dir.join("neutron_10.0000gcm2.csv"),
            "bin_low_MeV,bin_high_MeV,fluence\n1.0,2.0,20.0\n2.0,4.0,8.0\n",
        )
        .unwrap();
        let table = load_spectrum_depth_dir(&dir, ParticleKind::Neutron).unwrap();
        assert_eq!(table.n_depths(), 2);
        let mid = table.spectrum_at(5.0); // halfway
        assert!((mid[0] - 15.0).abs() < 1e-9, "{mid:?}");
        assert!((mid[1] - 6.0).abs() < 1e-9, "{mid:?}");
        std::fs::remove_dir_all(&dir).ok();
    }
}
