use std::collections::HashMap;
use std::fs::File;
use std::io::Write;
use std::path::Path;

use anyhow::{Context, Result};

use crate::io::{HistorySamplingMode, SimulationConfig, Spectrum};
use crate::physics::ParticleKind;

#[derive(Debug, Clone)]
pub struct SampledPrimary {
    pub bin_index: usize,
    pub energy_mev: f64,
    pub weight: f64,
}

#[derive(Debug, Default, Clone)]
pub struct SpectrumSampleStats {
    by_particle: HashMap<ParticleKind, Vec<SampledPrimary>>,
}

impl SpectrumSampleStats {
    pub fn record(
        &mut self,
        primary: ParticleKind,
        bin_index: usize,
        energy_mev: f64,
        weight: f64,
    ) {
        if !weight.is_finite() || weight <= 0.0 || !energy_mev.is_finite() || energy_mev <= 0.0 {
            return;
        }
        self.by_particle
            .entry(primary)
            .or_default()
            .push(SampledPrimary {
                bin_index,
                energy_mev,
                weight,
            });
    }

    pub fn merge(&mut self, other: &Self) {
        for (primary, rows) in &other.by_particle {
            self.by_particle
                .entry(*primary)
                .or_default()
                .extend(rows.iter().cloned());
        }
    }

    pub fn write_reports(
        &self,
        cfg: &SimulationConfig,
        sampling: HistorySamplingMode,
        history_count: u64,
        debug_dir: &Path,
    ) -> Result<()> {
        let out = debug_dir.join("spectrum");
        std::fs::create_dir_all(&out)?;
        write_sampling_metadata(&out, sampling, history_count, true)?;

        for spec in cfg.source.particle_sources()? {
            let spectrum = Spectrum::from_spec(&spec)?;
            write_external_spectrum(&out, spec.particle, &spectrum)?;
            let samples = self
                .by_particle
                .get(&spec.particle)
                .map(Vec::as_slice)
                .unwrap_or(&[]);
            write_sampled_points(&out, spec.particle, &spectrum, samples)?;
            write_binned_comparison(&out, spec.particle, &spectrum, samples)?;
        }

        Ok(())
    }
}

pub fn write_external_spectra(cfg: &SimulationConfig, debug_dir: &Path) -> Result<()> {
    let out = debug_dir.join("spectrum");
    std::fs::create_dir_all(&out)?;
    write_sampling_metadata(&out, HistorySamplingMode::Population, 0, false)?;
    for spec in cfg.source.particle_sources()? {
        let spectrum = Spectrum::from_spec(&spec)?;
        write_external_spectrum(&out, spec.particle, &spectrum)?;
    }
    Ok(())
}

fn write_sampling_metadata(
    out: &Path,
    sampling: HistorySamplingMode,
    history_count: u64,
    mc_samples_present: bool,
) -> Result<()> {
    let mut meta = File::create(out.join("sampling_metadata.csv"))?;
    writeln!(meta, "field,value")?;
    writeln!(meta, "sampling_mode,{sampling}")?;
    writeln!(meta, "history_count,{history_count}")?;
    writeln!(meta, "mc_samples_present,{mc_samples_present}")?;
    writeln!(
        meta,
        "notes,\"{}\"",
        if mc_samples_present {
            sampling_description(sampling, history_count)
        } else {
            "adjoint or non-MC run: external tabulation only".to_string()
        }
    )?;
    Ok(())
}

fn sampling_description(sampling: HistorySamplingMode, history_count: u64) -> String {
    match sampling {
        HistorySamplingMode::FixedPerBin => {
            format!("{history_count} MC histories per spectrum energy bin (stratified)")
        }
        HistorySamplingMode::Population => {
            format!("{history_count} total MC histories per primary (flux-weighted bin selection)")
        }
    }
}

fn write_external_spectrum(out: &Path, particle: ParticleKind, spectrum: &Spectrum) -> Result<()> {
    let path = out.join(format!("{particle}_external.csv"));
    let mut file = File::create(&path).with_context(|| format!("creating {}", path.display()))?;
    writeln!(file, "energy_mev,differential_flux")?;
    for (energy_mev, flux) in &spectrum.points {
        writeln!(file, "{energy_mev},{flux:.6e}")?;
    }

    let bins_path = out.join(format!("{particle}_external_bins.csv"));
    let mut bins = File::create(&bins_path)?;
    writeln!(
        bins,
        "bin_index,bin_low_mev,bin_high_mev,bin_mid_mev,bin_integral,avg_flux_in_bin"
    )?;
    for bin in 0..spectrum.interval_count() {
        let e0 = spectrum.points[bin].0;
        let e1 = spectrum.points[bin + 1].0;
        let mid = if e0 > 0.0 && e1 > 0.0 {
            (e0 * e1).sqrt()
        } else {
            0.5 * (e0 + e1)
        };
        let integral = spectrum.bin_integral(bin);
        let width = (e1 - e0).max(1e-30);
        writeln!(
            bins,
            "{bin},{e0},{e1},{mid},{integral:.6e},{:.6e}",
            integral / width
        )?;
    }
    Ok(())
}

fn write_sampled_points(
    out: &Path,
    particle: ParticleKind,
    spectrum: &Spectrum,
    samples: &[SampledPrimary],
) -> Result<()> {
    let path = out.join(format!("{particle}_sampled.csv"));
    let mut file = File::create(&path).with_context(|| format!("creating {}", path.display()))?;
    writeln!(
        file,
        "sample_index,bin_index,energy_mev,sample_weight,external_flux_at_energy"
    )?;
    for (index, sample) in samples.iter().enumerate() {
        let flux = spectrum.interpolate_flux(sample.energy_mev);
        let bin = resolve_bin_index(spectrum, sample);
        writeln!(
            file,
            "{index},{bin},{:.9},{:.9e},{flux:.6e}",
            sample.energy_mev, sample.weight
        )?;
    }
    Ok(())
}

fn write_binned_comparison(
    out: &Path,
    particle: ParticleKind,
    spectrum: &Spectrum,
    samples: &[SampledPrimary],
) -> Result<()> {
    let path = out.join(format!("{particle}_binned_compare.csv"));
    let mut file = File::create(&path).with_context(|| format!("creating {}", path.display()))?;

    let mut sampled_weight = vec![0.0; spectrum.interval_count()];
    let mut sampled_count = vec![0_u64; spectrum.interval_count()];
    for sample in samples {
        let bin = resolve_bin_index(spectrum, sample);
        if bin < sampled_weight.len() {
            sampled_weight[bin] += sample.weight;
            sampled_count[bin] += 1;
        }
    }

    writeln!(
        file,
        "bin_index,bin_low_mev,bin_high_mev,bin_mid_mev,external_bin_integral,external_avg_flux,sampled_weight_sum,sample_count"
    )?;
    for bin in 0..spectrum.interval_count() {
        let e0 = spectrum.points[bin].0;
        let e1 = spectrum.points[bin + 1].0;
        let mid = if e0 > 0.0 && e1 > 0.0 {
            (e0 * e1).sqrt()
        } else {
            0.5 * (e0 + e1)
        };
        let integral = spectrum.bin_integral(bin);
        let width = (e1 - e0).max(1e-30);
        let avg = integral / width;
        writeln!(
            file,
            "{bin},{e0},{e1},{mid},{integral:.6e},{avg:.6e},{:.6e},{}",
            sampled_weight[bin], sampled_count[bin]
        )?;
    }

    let scatter_path = out.join(format!("{particle}_sampled_scatter.csv"));
    let mut scatter = File::create(&scatter_path)?;
    writeln!(
        scatter,
        "energy_mev,sample_weight,external_flux_at_energy,bin_index"
    )?;
    for sample in samples {
        let flux = spectrum.interpolate_flux(sample.energy_mev);
        let bin = resolve_bin_index(spectrum, sample);
        writeln!(
            scatter,
            "{:.9},{:.9e},{flux:.6e},{bin}",
            sample.energy_mev, sample.weight
        )?;
    }

    Ok(())
}

fn resolve_bin_index(spectrum: &Spectrum, sample: &SampledPrimary) -> usize {
    if sample.bin_index < spectrum.interval_count() {
        let e0 = spectrum.points[sample.bin_index].0;
        let e1 = spectrum.points[sample.bin_index + 1].0;
        if sample.energy_mev >= e0 && sample.energy_mev <= e1 {
            return sample.bin_index;
        }
    }
    spectrum
        .bin_index_for_energy(sample.energy_mev)
        .unwrap_or(sample.bin_index)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn binned_compare_aggregates_sampled_weights() {
        let spectrum = Spectrum::from_points(vec![(0.1, 1.0e4), (1.0, 1.0e3), (10.0, 1.0e2)]);
        let samples = vec![
            SampledPrimary {
                bin_index: 0,
                energy_mev: 0.2,
                weight: 1.0,
            },
            SampledPrimary {
                bin_index: 0,
                energy_mev: 0.5,
                weight: 2.0,
            },
            SampledPrimary {
                bin_index: 1,
                energy_mev: 2.0,
                weight: 3.0,
            },
        ];
        let dir = tempfile::tempdir().unwrap();
        write_binned_comparison(dir.path(), ParticleKind::Proton, &spectrum, &samples).unwrap();
        let text = std::fs::read_to_string(dir.path().join("proton_binned_compare.csv")).unwrap();
        assert!(text.contains("sample_count"));
        assert!(text.lines().nth(1).unwrap_or("").contains(",3.000000e0,2"));
    }
}
