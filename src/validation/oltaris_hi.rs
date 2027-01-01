//! OLTARIS BON2020 heavy-ion transport benchmark.
//!
//! Compares 1D forward Monte Carlo transport of the OLTARIS boundary flux through
//! aluminum shielding against OLTARIS-reported transmitted flux spectra at depth.

use anyhow::{Context, Result};
use std::collections::HashMap;
use std::path::{Path, PathBuf};

use crate::io::{
    GeometryConfig, HistorySamplingMode, PhysicsConfig, ScoringConfig, ShieldLayer,
    SimulationConfig, SourceConfig, SpectrumPoint, TransportConfig, TransportGeometry,
};
use crate::physics::ion::parse_particle_spec;
use crate::physics::{MaterialKind, ParticleKind};
use crate::transport::{RunRequest, RunResult, TransportEngine};

pub const DEFAULT_SPECTRUM_DIR: &str = "test_spectrums/oltaris_bon2020_hi/spectrums";
pub const BOUNDARY_SPECTRUM: &str = "hi_flux_boundary.dat";

/// Log-spaced transmitted-spectrum tally matching the OLTARIS EU* grid (125 bins,
/// 0.01–1e8 MeV) so high-energy GCR primaries and heavy ions are not clipped.
pub const OLTARIS_HI_TALLY_EMIN_MEV: f64 = 0.01;
pub const OLTARIS_HI_TALLY_EMAX_MEV: f64 = 1.0e8;
pub const OLTARIS_HI_TALLY_BINS: usize = 125;

/// OLTARIS transmitted-flux reference files and matching Al shield depths [g/cm²].
pub const OLTARIS_HI_DEPTH_CASES: [(&str, f64); 7] = [
    ("hi_Flux_0p1gcm2.dat", 0.1),
    ("hi_Flux_0p4gcm2.dat", 0.4),
    ("hi_Flux_1_gcm2.dat", 1.0),
    ("hi_Flux_2_gcm2.dat", 2.0),
    ("hi_Flux_5_gcm2.dat", 5.0),
    ("hi_Flux_10_gcm2.dat", 10.0),
    ("hi_Flux_20_gcm2.dat", 20.0),
];

#[derive(Debug, Clone)]
pub struct OltarisHiFlux {
    pub energies_eu: Vec<f64>,
    pub particles: Vec<String>,
    /// `flux[particle_index][energy_index]`, differential #/(EU*·day·cm²).
    pub flux: Vec<Vec<f64>>,
}

#[derive(Debug, Clone)]
pub struct OltarisHiParticleSpectrum {
    pub particle: ParticleKind,
    pub oltaris_name: String,
    /// Differential flux #/(cm²·day·MeV) on the OLTARIS energy grid.
    pub points: Vec<SpectrumPoint>,
}

#[derive(Debug, Clone)]
pub struct OltarisHiDepthResult {
    pub depth_g_cm2: f64,
    pub reference_file: String,
    pub particle: ParticleKind,
    pub oltaris_name: String,
    pub oltaris_integral: f64,
    pub srtc_integral: f64,
    pub ratio_srtc_to_oltaris: f64,
    pub rel_error_pct: f64,
    pub histories: u64,
}

fn percent(numerator: f64, denominator: f64) -> f64 {
    if denominator == 0.0 {
        f64::NAN
    } else {
        100.0 * numerator / denominator
    }
}

/// Parse an OLTARIS 3D flux `.dat` file (Energy × Particle × Flux).
pub fn parse_oltaris_hi_flux(path: &Path) -> Result<OltarisHiFlux> {
    let text =
        std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let lines: Vec<&str> = text.lines().collect();

    let mut energies_eu = Vec::new();
    let mut particles = Vec::new();
    let mut flux_values = Vec::new();

    let mut i = 0usize;
    while i < lines.len() {
        let line = lines[i];
        if line.contains("Energy array dimensions and data") {
            let nums: Vec<usize> = lines[i + 1]
                .split_whitespace()
                .filter_map(|v| v.parse().ok())
                .collect();
            let n = *nums.get(1).context("missing energy dimension")?;
            i += 2;
            while energies_eu.len() < n {
                energies_eu.extend(
                    lines[i]
                        .split_whitespace()
                        .filter_map(|v| v.parse::<f64>().ok()),
                );
                i += 1;
            }
            continue;
        }
        if line.contains("Particle array dimensions and data") {
            let nums: Vec<usize> = lines[i + 1]
                .split_whitespace()
                .filter_map(|v| v.parse().ok())
                .collect();
            let n = *nums.get(1).context("missing particle dimension")?;
            i += 2;
            let mut names = Vec::new();
            while names.len() < n {
                names.extend(lines[i].split_whitespace().map(str::to_string));
                i += 1;
            }
            particles = names.into_iter().take(n).collect();
            continue;
        }
        if line.contains("array dimensions and data") && !line.contains("Energy") {
            i += 2;
            while i < lines.len() {
                let data_line = lines[i].trim();
                if data_line.is_empty() || data_line.starts_with('C') {
                    break;
                }
                flux_values.extend(
                    data_line
                        .split_whitespace()
                        .filter_map(|v| v.parse::<f64>().ok()),
                );
                i += 1;
            }
            break;
        }
        i += 1;
    }

    anyhow::ensure!(
        !energies_eu.is_empty(),
        "missing energy axis in {}",
        path.display()
    );
    anyhow::ensure!(
        !particles.is_empty(),
        "missing particle axis in {}",
        path.display()
    );
    anyhow::ensure!(
        flux_values.len() == energies_eu.len() * particles.len(),
        "flux array size mismatch in {}: got {} values for {}×{} grid",
        path.display(),
        flux_values.len(),
        particles.len(),
        energies_eu.len()
    );

    let n_e = energies_eu.len();
    let mut flux = vec![vec![0.0; n_e]; particles.len()];
    for (p, row) in flux.iter_mut().enumerate() {
        let base = p * n_e;
        row.copy_from_slice(&flux_values[base..base + n_e]);
    }

    Ok(OltarisHiFlux {
        energies_eu,
        particles,
        flux,
    })
}

fn oltaris_energy_is_per_amu(name: &str) -> bool {
    !matches!(
        name.trim().to_ascii_lowercase().as_str(),
        "photon" | "electron" | "positron"
    )
}

pub fn oltaris_particle_kind(name: &str) -> Option<ParticleKind> {
    let lower = name.trim().to_ascii_lowercase();
    match lower.as_str() {
        "helion" => Some(ParticleKind::He3),
        "positron" | "mu-" | "mu+" | "pi-" | "pi+" => None,
        "proton" | "neutron" | "electron" | "photon" | "deuteron" | "triton" | "alpha" => {
            lower.parse().ok()
        }
        _ => parse_particle_spec(name, &HashMap::new()).ok(),
    }
}

fn srtc_energy_mev(particle: ParticleKind, energy_eu: f64) -> f64 {
    if matches!(particle, ParticleKind::Photon | ParticleKind::Electron) {
        energy_eu
    } else {
        energy_eu * particle.mass_number()
    }
}

fn srtc_differential_flux(particle: ParticleKind, _energy_eu: f64, flux_eu: f64) -> f64 {
    if matches!(particle, ParticleKind::Photon | ParticleKind::Electron) {
        flux_eu
    } else {
        flux_eu / particle.mass_number()
    }
}

/// Convert one OLTARIS particle row to SRTC differential spectrum points.
pub fn oltaris_particle_spectrum(
    file: &OltarisHiFlux,
    particle_index: usize,
) -> Option<OltarisHiParticleSpectrum> {
    let name = file.particles.get(particle_index)?.clone();
    let particle = oltaris_particle_kind(&name)?;
    let per_amu = oltaris_energy_is_per_amu(&name);
    let mut points = Vec::new();
    for (energy_eu, &flux_eu) in file.energies_eu.iter().zip(&file.flux[particle_index]) {
        if *energy_eu <= 0.0 || flux_eu <= 0.0 {
            continue;
        }
        let energy_mev = if per_amu {
            srtc_energy_mev(particle, *energy_eu)
        } else {
            *energy_eu
        };
        let value = if per_amu {
            srtc_differential_flux(particle, *energy_eu, flux_eu)
        } else {
            flux_eu
        };
        points.push(SpectrumPoint { energy_mev, value });
    }
    if points.is_empty() {
        return None;
    }
    Some(OltarisHiParticleSpectrum {
        particle,
        oltaris_name: name,
        points,
    })
}

/// Supported boundary source spectra for SRTC transport.
/// One silicon quantity behind a shield, OLTARIS's transmitted flux and SRTC's
/// folded with the same (SRTC) silicon stopping powers.
#[derive(Debug, Clone)]
pub struct OltarisHiSiliconResult {
    pub depth_g_cm2: f64,
    pub quantity: String,
    pub oltaris: f64,
    pub srtc: f64,
}

/// Ions below this [MeV/n] are left out of both sides: SRTC cuts them there.
pub const SILICON_FOLD_MIN_MEV_PER_NUCLEON: f64 = 10.0;
/// LET thresholds of the integral-flux rows [MeV·cm²/mg].
pub const SILICON_FOLD_LET_THRESHOLDS: [f64; 5] = [0.1, 1.0, 5.0, 10.0, 20.0];

/// Flux elements `(energy [MeV], flux [1/(cm²·day)])` of one species.
type FluxElements = Vec<(f64, f64)>;

/// Points per tabulated energy interval, so a threshold falls inside one.
const FOLD_SUBDIVISION: usize = 16;

fn oltaris_flux_elements(points: &[SpectrumPoint]) -> FluxElements {
    let mut out = Vec::new();
    for pair in points.windows(2) {
        let (a, b) = (&pair[0], &pair[1]);
        let width = (b.energy_mev - a.energy_mev) / FOLD_SUBDIVISION as f64;
        for i in 0..FOLD_SUBDIVISION {
            let f = (i as f64 + 0.5) / FOLD_SUBDIVISION as f64;
            out.push((
                a.energy_mev + f * (b.energy_mev - a.energy_mev),
                (a.value + f * (b.value - a.value)) * width,
            ));
        }
    }
    out
}

fn srtc_flux_elements(bins: &[(f64, f64, f64)]) -> FluxElements {
    let mut out = Vec::new();
    for &(lo, hi, counts) in bins.iter().filter(|b| b.2 > 0.0) {
        for i in 0..FOLD_SUBDIVISION {
            let f = (i as f64 + 0.5) / FOLD_SUBDIVISION as f64;
            out.push((lo + f * (hi - lo), counts / FOLD_SUBDIVISION as f64));
        }
    }
    out
}

/// Silicon dose rate [rad/day] of protons, of light ions (A ≤ 4) and of
/// heavier ions, then the integral LET flux [1/(cm²·day)] above each of
/// [`SILICON_FOLD_LET_THRESHOLDS`]. Thin-detector dose: flux × stopping power.
fn silicon_fold(
    tables: &crate::physics::PhysicsTables,
    species: &[(ParticleKind, FluxElements)],
) -> Vec<(String, f64)> {
    const RAD_PER_MEV_G: f64 = 1.602_176_634e-8;
    let mut dose = [0.0f64; 3];
    let mut above = [0.0f64; SILICON_FOLD_LET_THRESHOLDS.len()];
    for (particle, elements) in species {
        if !particle.is_charged() || matches!(particle, ParticleKind::Electron) {
            continue;
        }
        let a = particle.mass_number();
        let class = match a {
            a if a < 1.5 => 0,
            a if a < 4.5 => 1,
            _ => 2,
        };
        for &(e, flux) in elements {
            if e / a < SILICON_FOLD_MIN_MEV_PER_NUCLEON {
                continue;
            }
            let Some(s) = tables.stopping_power(*particle, MaterialKind::Si, e) else {
                continue;
            };
            dose[class] += flux * s * RAD_PER_MEV_G;
            for (total, threshold) in above.iter_mut().zip(SILICON_FOLD_LET_THRESHOLDS) {
                if s * 1.0e-3 >= threshold {
                    *total += flux;
                }
            }
        }
    }
    let mut out = vec![
        ("dose, protons [rad/day]".to_string(), dose[0]),
        ("dose, H-2 to He-4 [rad/day]".to_string(), dose[1]),
        ("dose, heavier ions [rad/day]".to_string(), dose[2]),
        ("dose, all ions [rad/day]".to_string(), dose.iter().sum()),
    ];
    for (total, threshold) in above.iter().zip(SILICON_FOLD_LET_THRESHOLDS) {
        out.push((
            format!("flux with LET > {threshold} MeV cm2/mg [1/cm2/day]"),
            *total,
        ));
    }
    out
}

/// Both codes' silicon dose and LET flux behind one shield.
fn silicon_results(
    tables: &crate::physics::PhysicsTables,
    depth_g_cm2: f64,
    reference: &OltarisHiFlux,
    srtc_rows: &[(ParticleKind, Vec<(f64, f64, f64)>)],
) -> Vec<OltarisHiSiliconResult> {
    let theirs: Vec<_> = boundary_source_spectra(reference)
        .into_iter()
        .map(|s| (s.particle, oltaris_flux_elements(&s.points)))
        .collect();
    let ours: Vec<_> = srtc_rows
        .iter()
        .map(|(p, bins)| (*p, srtc_flux_elements(bins)))
        .collect();
    silicon_fold(tables, &theirs)
        .into_iter()
        .zip(silicon_fold(tables, &ours))
        .map(|((quantity, oltaris), (_, srtc))| OltarisHiSiliconResult {
            depth_g_cm2,
            quantity,
            oltaris,
            srtc,
        })
        .collect()
}

fn write_silicon_results(output: &Path, results: &[OltarisHiSiliconResult]) -> Result<()> {
    let path = output.join("oltaris_hi_silicon_dose_let.csv");
    let mut writer = crate::provenance::csv_writer(&path)?;
    writer.write_record([
        "depth_g_cm2",
        "quantity",
        "oltaris",
        "srtc",
        "ratio_srtc_to_oltaris",
    ])?;
    println!("\nSilicon dose and LET, both fluxes folded with the same stopping powers");
    for r in results {
        let ratio = r.srtc / r.oltaris;
        println!(
            "{:6.1} g/cm²  {:<46} {:11.4e} {:11.4e} {:7.3}",
            r.depth_g_cm2, r.quantity, r.oltaris, r.srtc, ratio
        );
        writer.write_record([
            r.depth_g_cm2.to_string(),
            r.quantity.clone(),
            r.oltaris.to_string(),
            r.srtc.to_string(),
            ratio.to_string(),
        ])?;
    }
    writer.flush()?;
    eprintln!("Wrote {}", path.display());
    Ok(())
}

pub fn boundary_source_spectra(boundary: &OltarisHiFlux) -> Vec<OltarisHiParticleSpectrum> {
    (0..boundary.particles.len())
        .filter_map(|index| oltaris_particle_spectrum(boundary, index))
        .collect()
}

/// Integrate differential flux on the OLTARIS log-spaced EU grid [#/(cm²·day)].
pub fn integrate_oltaris_flux(points: &[SpectrumPoint]) -> f64 {
    if points.len() < 2 {
        return points.first().map(|p| p.value).unwrap_or(0.0);
    }
    points
        .windows(2)
        .map(|pair| {
            let (left, right) = (&pair[0], &pair[1]);
            let width = right.energy_mev - left.energy_mev;
            0.5 * (left.value + right.value) * width
        })
        .sum()
}

fn integrate_spectrum_rows(
    rows: &[(ParticleKind, Vec<(f64, f64, f64)>)],
    particle: ParticleKind,
) -> f64 {
    let Some((_, bins)) = rows.iter().find(|(kind, _)| *kind == particle) else {
        return 0.0;
    };
    // Population-sampling weights are already absolute differential-flux units
    // [#/(cm²·day·MeV)] per history, so the bin weights sum directly to the
    // transmitted fluence integral [#/(cm²·day)].
    bins.iter().map(|(_, _, counts)| counts).sum()
}

fn spectrum_rows_by_particle(run: &RunResult) -> Vec<(ParticleKind, Vec<(f64, f64, f64)>)> {
    let mut out: Vec<(ParticleKind, Vec<(f64, f64, f64)>)> = Vec::new();
    for row in &run.spectrum_rows {
        let Some(particle) = row.particle else {
            continue;
        };
        let entry = out.iter_mut().find(|(kind, _)| *kind == particle);
        let bins = match entry {
            Some((_, bins)) => bins,
            None => {
                out.push((particle, Vec::new()));
                &mut out.last_mut().unwrap().1
            }
        };
        bins.push((row.bin_low_mev, row.bin_high_mev, row.weighted_counts));
    }
    out
}

pub fn oltaris_supported_particles(file: &OltarisHiFlux) -> Vec<ParticleKind> {
    let mut particles = Vec::new();
    for index in 0..file.particles.len() {
        if let Some(spec) = oltaris_particle_spectrum(file, index) {
            if !particles.contains(&spec.particle) {
                particles.push(spec.particle);
            }
        }
    }
    particles
}

pub fn hi_transport_config(
    boundary: &OltarisHiFlux,
    data_dir: &Path,
    detector_thickness_cm: f64,
    min_energy_mev: f64,
    geometry: TransportGeometry,
) -> Result<SimulationConfig> {
    let sources = boundary_source_spectra(boundary);
    anyhow::ensure!(
        !sources.is_empty(),
        "boundary flux contains no supported particle species"
    );
    // Every species OLTARIS names (boundary flux or not), plus the light ions
    // the nuclear reactions make in the shield: d, t, ³He and fragment
    // isotopes such as ¹³C have no boundary flux in BON2020, so tallying only
    // the boundary's populated species read them all as zero.
    let mut extra_tally_particles = oltaris_supported_particles(boundary);
    for name in &boundary.particles {
        if let Some(kind) = oltaris_particle_kind(name) {
            if !extra_tally_particles.contains(&kind) {
                extra_tally_particles.push(kind);
            }
        }
    }
    for kind in [
        ParticleKind::Deuteron,
        ParticleKind::Triton,
        ParticleKind::He3,
        ParticleKind::Alpha,
    ] {
        if !extra_tally_particles.contains(&kind) {
            extra_tally_particles.push(kind);
        }
    }
    Ok(SimulationConfig {
        source: SourceConfig {
            particle: sources[0].particle,
            spectrum_csv: "inline".to_string(),
            spectrum_unit: "per_cm2_mev_interval".to_string(),
            spectrum_form: "differential".to_string(),
            spectrum_interpolation: "log_linear".to_string(),
            inline_spectrum: Vec::new(),
            spectra: sources
                .into_iter()
                .map(|spec| crate::io::ParticleSourceSpec {
                    particle: spec.particle,
                    spectrum_csv: "inline".to_string(),
                    spectrum_unit: "per_cm2_mev_interval".to_string(),
                    spectrum_form: "differential".to_string(),
                    spectrum_interpolation: "log_linear".to_string(),
                    inline_spectrum: spec.points,
                })
                .collect(),
        },
        geometry: GeometryConfig {
            shield_material: MaterialKind::Al,
            detector_material: MaterialKind::Si,
            detector_thickness_cm,
            layers: Vec::<ShieldLayer>::new(),
            material_densities: HashMap::new(),
            detector_material_name: "SI".to_string(),
        },
        scoring: ScoringConfig {
            detector_area_cm2: 1.0,
            detector_mass_kg: None,
            ..Default::default()
        },
        physics: PhysicsConfig {
            data_dir: data_dir.to_string_lossy().to_string(),
            provider: "jendl".to_string(),
            stopping_mode: "total".to_string(),
            allow_effective_charge_scaling: false,
        },
        transport: TransportConfig {
            min_energy_mev,
            geometry,
            extra_spectrum_tally_particles: extra_tally_particles,
            spectrum_tally_emin_mev: Some(OLTARIS_HI_TALLY_EMIN_MEV),
            spectrum_tally_emax_mev: Some(OLTARIS_HI_TALLY_EMAX_MEV),
            spectrum_tally_bins: Some(OLTARIS_HI_TALLY_BINS),
            ..TransportConfig::default()
        },
        energy_groups: Default::default(),
        raytrace: None,
        raytrace_curves: Default::default(),
        raytrace_spectra: Default::default(),
        mcnp_geometry: None,
    })
}

pub fn compare_oltaris_hi(
    spectrum_dir: &Path,
    data_dir: &Path,
    output: &Path,
    detector_thickness_cm: f64,
    histories_per_species: u64,
    seed: u64,
    min_energy_mev: f64,
    transport_geometry: TransportGeometry,
) -> Result<Vec<OltarisHiDepthResult>> {
    std::fs::create_dir_all(output).with_context(|| format!("creating {}", output.display()))?;

    let boundary_path = spectrum_dir.join(BOUNDARY_SPECTRUM);
    let boundary = parse_oltaris_hi_flux(&boundary_path)
        .with_context(|| format!("parsing boundary flux {}", boundary_path.display()))?;
    let config = hi_transport_config(
        &boundary,
        data_dir,
        detector_thickness_cm,
        min_energy_mev,
        transport_geometry,
    )?;
    let engine = TransportEngine::new(config)?;

    let mut all_results = Vec::new();
    let mut silicon = Vec::new();
    let summary_path = output.join("oltaris_hi_flux_comparison.csv");
    let mut writer = crate::provenance::csv_writer(&summary_path)?;
    writer.write_record([
        "depth_g_cm2",
        "reference_file",
        "particle",
        "oltaris_name",
        "oltaris_integral_per_cm2_day",
        "srtc_integral_per_cm2_day",
        "ratio_srtc_to_oltaris",
        "rel_error_pct",
        "histories_per_species",
    ])?;

    println!(
        "{:>8} {:>12} {:>12} {:>12} {:>10} {:>10}",
        "g/cm²", "particle", "OLT int", "SRTC int", "ratio", "err %"
    );
    println!("{}", "-".repeat(72));

    for (file_name, depth_g_cm2) in OLTARIS_HI_DEPTH_CASES {
        let reference_path = spectrum_dir.join(file_name);
        let reference = parse_oltaris_hi_flux(&reference_path)
            .with_context(|| format!("parsing reference flux {}", reference_path.display()))?;
        let task_seed = seed.wrapping_add((depth_g_cm2 * 1000.0) as u64);
        let run = engine
            .run(RunRequest::new(
                depth_g_cm2,
                histories_per_species,
                HistorySamplingMode::Population,
                task_seed,
            ))
            .with_context(|| format!("transport at {:.1} g/cm² Al", depth_g_cm2))?;
        let srtc_rows = spectrum_rows_by_particle(&run);
        write_depth_spectra(output, depth_g_cm2, &srtc_rows)?;
        silicon.extend(silicon_results(
            engine.tables(),
            depth_g_cm2,
            &reference,
            &srtc_rows,
        ));

        for particle_index in 0..reference.particles.len() {
            let Some(spec) = oltaris_particle_spectrum(&reference, particle_index) else {
                continue;
            };
            let oltaris_integral = integrate_oltaris_flux(&spec.points);
            if oltaris_integral <= 0.0 {
                continue;
            }
            let srtc_integral = integrate_spectrum_rows(&srtc_rows, spec.particle);
            let ratio = srtc_integral / oltaris_integral;
            let rel_error_pct = percent(srtc_integral - oltaris_integral, oltaris_integral);
            println!(
                "{:8.1} {:>12} {:12.4e} {:12.4e} {:10.3} {:10.1}",
                depth_g_cm2, spec.particle, oltaris_integral, srtc_integral, ratio, rel_error_pct,
            );
            let row = OltarisHiDepthResult {
                depth_g_cm2,
                reference_file: file_name.to_string(),
                particle: spec.particle,
                oltaris_name: spec.oltaris_name.clone(),
                oltaris_integral,
                srtc_integral,
                ratio_srtc_to_oltaris: ratio,
                rel_error_pct,
                histories: run.histories,
            };
            writer.write_record([
                depth_g_cm2.to_string(),
                file_name.to_string(),
                spec.particle.to_string(),
                spec.oltaris_name,
                oltaris_integral.to_string(),
                srtc_integral.to_string(),
                ratio.to_string(),
                rel_error_pct.to_string(),
                histories_per_species.to_string(),
            ])?;
            all_results.push(row);
        }
    }

    writer.flush()?;
    write_markdown(output, &all_results)?;
    write_silicon_results(output, &silicon)?;
    eprintln!("Wrote {}", summary_path.display());
    Ok(all_results)
}

fn write_depth_spectra(
    output: &Path,
    depth_g_cm2: f64,
    rows: &[(ParticleKind, Vec<(f64, f64, f64)>)],
) -> Result<()> {
    let path = output.join(format!("srtc_spectrum_{depth_g_cm2:.1}gcm2.csv"));
    let mut writer = crate::provenance::csv_writer(&path)?;
    writer.write_record([
        "depth_g_cm2",
        "particle",
        "bin_low_MeV",
        "bin_high_MeV",
        "weighted_counts",
    ])?;
    for (particle, bins) in rows {
        for (low, high, counts) in bins {
            if *counts <= 0.0 {
                continue;
            }
            writer.write_record([
                depth_g_cm2.to_string(),
                particle.to_string(),
                low.to_string(),
                high.to_string(),
                counts.to_string(),
            ])?;
        }
    }
    writer.flush()?;
    Ok(())
}

fn write_markdown(output: &Path, results: &[OltarisHiDepthResult]) -> Result<()> {
    let path = output.join("oltaris_hi_flux_comparison.md");
    let mut body = String::from(
        "# OLTARIS BON2020 heavy-ion flux comparison\n\n\
         Forward 1D straight-ahead Monte Carlo transport of the OLTARIS boundary flux \
         through aluminum, compared to OLTARIS transmitted flux at depth.\n\n\
         Integrals are trapezoidal sums of differential flux [#/(cm²·day)] on each \
         species' OLTARIS energy grid.\n\n\
         | depth [g/cm²] | particle | OLTARIS integral | SRTC integral | ratio | err % |\n\
         |---:|---|---:|---:|---:|---:|\n",
    );
    for row in results {
        body.push_str(&format!(
            "| {:.1} | {} | {:.4e} | {:.4e} | {:.3} | {:.1} |\n",
            row.depth_g_cm2,
            row.particle,
            row.oltaris_integral,
            row.srtc_integral,
            row.ratio_srtc_to_oltaris,
            row.rel_error_pct,
        ));
    }
    std::fs::write(&path, crate::provenance::stamp(&path, &body))?;
    eprintln!("Wrote {}", path.display());
    Ok(())
}

pub fn default_spectrum_dir() -> PathBuf {
    PathBuf::from(DEFAULT_SPECTRUM_DIR)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn spectrum_dir() -> PathBuf {
        PathBuf::from(DEFAULT_SPECTRUM_DIR)
    }

    #[test]
    fn parses_boundary_flux_grid() {
        let path = spectrum_dir().join(BOUNDARY_SPECTRUM);
        if !path.is_file() {
            crate::testsupport::note_skip(&format!("no {}", path.display()));
            return;
        }
        let file = parse_oltaris_hi_flux(&path).expect("parse boundary");
        assert_eq!(file.energies_eu.len(), 125);
        assert_eq!(file.particles.len(), 59);
        assert_eq!(file.flux.len(), 59);
        assert_eq!(file.flux[0].len(), 125);
    }

    #[test]
    fn boundary_proton_flux_is_populated() {
        let path = spectrum_dir().join(BOUNDARY_SPECTRUM);
        if !path.is_file() {
            crate::testsupport::note_skip(&format!("no {}", path.display()));
            return;
        }
        let file = parse_oltaris_hi_flux(&path).expect("parse boundary");
        let proton_index = file
            .particles
            .iter()
            .position(|name| name.eq_ignore_ascii_case("proton"))
            .expect("proton species");
        let spec = oltaris_particle_spectrum(&file, proton_index).expect("proton spectrum");
        let integral = integrate_oltaris_flux(&spec.points);
        // Trapezoid of the file's proton column, outside this code: protons
        // per cm² per day.
        assert!(
            (integral / 4.928e4 - 1.0).abs() < 0.01,
            "proton boundary integral {integral:.4e}"
        );
    }

    #[test]
    fn transmitted_alpha_flux_decreases_with_depth() {
        let dir = spectrum_dir();
        if !dir.join("hi_Flux_0p1gcm2.dat").is_file() {
            crate::testsupport::note_skip("depth spectra unavailable");
            return;
        }
        let shallow = parse_oltaris_hi_flux(&dir.join("hi_Flux_0p1gcm2.dat")).unwrap();
        let deep = parse_oltaris_hi_flux(&dir.join("hi_Flux_20_gcm2.dat")).unwrap();
        let alpha = |file: &OltarisHiFlux| {
            let idx = file
                .particles
                .iter()
                .position(|n| n.eq_ignore_ascii_case("alpha"))
                .unwrap();
            integrate_oltaris_flux(&oltaris_particle_spectrum(file, idx).unwrap().points)
        };
        assert!(
            alpha(&shallow) > alpha(&deep),
            "OLTARIS alpha flux should attenuate with depth (protons can grow from secondaries)"
        );
    }

    #[test]
    fn maps_oltaris_isotope_tokens() {
        assert_eq!(
            oltaris_particle_kind("Fe56"),
            Some(ParticleKind::HeavyIon { z: 26, a: 56 })
        );
        assert_eq!(oltaris_particle_kind("helion"), Some(ParticleKind::He3));
        assert!(oltaris_particle_kind("mu-").is_none());
    }

    #[test]
    fn depth_case_filenames_exist() {
        let dir = spectrum_dir();
        for (name, _) in OLTARIS_HI_DEPTH_CASES {
            assert!(
                dir.join(name).is_file(),
                "missing reference spectrum {}",
                name
            );
        }
        assert!(dir.join(BOUNDARY_SPECTRUM).is_file());
    }

    #[test]
    fn transmitted_fluence_sums_tally_bin_weights() {
        let rows = vec![(ParticleKind::Proton, vec![(1.0, 2.0, 3.0), (2.0, 4.0, 5.0)])];
        assert_eq!(integrate_spectrum_rows(&rows, ParticleKind::Proton), 8.0);
    }

    /// Forward MC transmitted proton fluence at 0.1 g/cm² Al should be the same
    /// order of magnitude as OLTARIS (not the ~1e5 under-count from dividing by
    /// total primary histories).
    #[test]
    fn proton_transmitted_flux_matches_oltaris_order_at_0p1g() {
        let dir = spectrum_dir();
        let boundary_path = dir.join(BOUNDARY_SPECTRUM);
        if !boundary_path.is_file() {
            crate::testsupport::note_skip(&format!("no {}", boundary_path.display()));
            return;
        }
        let data_dir = Path::new("data/processed/jendl-5");
        if !data_dir.join("em_stopping.h5").is_file() {
            crate::testsupport::note_skip("physics tables unavailable");
            return;
        }
        let boundary = parse_oltaris_hi_flux(&boundary_path).expect("boundary");
        let reference = parse_oltaris_hi_flux(&dir.join("hi_Flux_0p1gcm2.dat")).expect("0.1 g");
        let config = hi_transport_config(
            &boundary,
            data_dir,
            0.01,
            0.01,
            TransportGeometry::StraightAhead,
        )
        .expect("config");
        let engine = TransportEngine::new(config).expect("engine");
        let run = engine
            .run(RunRequest::new(
                0.1,
                20_000,
                HistorySamplingMode::Population,
                42,
            ))
            .expect("transport");
        let srtc_rows = spectrum_rows_by_particle(&run);
        let srtc = integrate_spectrum_rows(&srtc_rows, ParticleKind::Proton);
        let oltaris_idx = reference
            .particles
            .iter()
            .position(|n| n.eq_ignore_ascii_case("proton"))
            .expect("proton");
        let oltaris = integrate_oltaris_flux(
            &oltaris_particle_spectrum(&reference, oltaris_idx)
                .expect("proton spec")
                .points,
        );
        let ratio = srtc / oltaris;
        // Measured 0.9929–0.9957 over 4 seeds (sd 0.13%, 2026-11-28), and the
        // deterministic ion engine reads 0.993 here (`tests/heavy_ion_oltaris.rs`):
        // at 0.1 g/cm² nothing has been transported yet. ±5% is the
        // ingestion/normalisation tolerance; the old 0.05–5 only caught the
        // 1e5 per-history normalisation slip it was written for.
        assert!(
            ratio > 0.95 && ratio < 1.05,
            "proton transmitted fluence ratio {ratio} at 0.1 g/cm² (srtc={srtc}, oltaris={oltaris})"
        );
    }

    /// Carbon ions alone make neutrons in 5 g/cm² of aluminium.
    #[test]
    fn carbon_transport_produces_neutron_secondaries_at_depth() {
        let dir = spectrum_dir();
        let boundary_path = dir.join(BOUNDARY_SPECTRUM);
        if !boundary_path.is_file() {
            crate::testsupport::note_skip(&format!("no {}", boundary_path.display()));
            return;
        }
        let data_dir = Path::new("data/processed/jendl-5");
        if !data_dir.join("em_stopping.h5").is_file() {
            crate::testsupport::note_skip("physics tables unavailable");
            return;
        }
        let mut boundary = parse_oltaris_hi_flux(&boundary_path).expect("boundary");
        let carbon = ParticleKind::HeavyIon { z: 6, a: 12 };
        for (name, flux) in boundary.particles.iter().zip(&mut boundary.flux) {
            if oltaris_particle_kind(name) != Some(carbon) {
                flux.iter_mut().for_each(|v| *v = 0.0);
            }
        }
        let sources = boundary_source_spectra(&boundary);
        assert_eq!(sources.len(), 1, "carbon is the only source");
        let ions = integrate_oltaris_flux(&sources[0].points);
        let config = hi_transport_config(
            &boundary,
            data_dir,
            0.01,
            0.01,
            TransportGeometry::StraightAhead,
        )
        .expect("config");
        let engine = TransportEngine::new(config).expect("engine");
        let run = engine
            .run(RunRequest::new(
                5.0,
                10_000,
                HistorySamplingMode::Population,
                99,
            ))
            .expect("transport");
        let srtc_rows = spectrum_rows_by_particle(&run);
        let neutrons = integrate_spectrum_rows(&srtc_rows, ParticleKind::Neutron);
        // By hand from `data/reference/ion_frag` over this spectrum: 13.9% of
        // the ions react, leaving 0.89 neutrons per ion. What the fragments
        // make further on comes on top. Measured 1.00 (sd 0.022, 4 seeds, the
        // full and the charged-only library alike).
        let per_ion = neutrons / ions;
        assert!(
            (0.89..1.12).contains(&per_ion),
            "{per_ion} neutrons per carbon ion at 5 g/cm²"
        );
    }
}
