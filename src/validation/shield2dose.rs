use anyhow::{Context, Result};
use rayon::prelude::*;
use std::collections::HashSet;
use std::path::Path;
use std::sync::Arc;
use std::thread;

use crate::io::{
    GeometryConfig, HistorySamplingMode, PhysicsConfig, ScoringConfig, ShieldLayer,
    SimulationConfig, SourceConfig, SpectrumPoint, TransportConfig, TransportGeometry,
};
use crate::parallel::resolve_jobs;
use crate::physics::{MaterialKind, ParticleKind};
use crate::tally::ParticleDoseRow;
use crate::transport::{RunRequest, RunResult, TransportEngine};

pub const AL_DENSITY_G_CM3: f64 = 2.6989;

#[derive(Debug, Clone, Copy)]
pub struct Shield2DoseCase {
    pub model: &'static str,
    pub particle_label: &'static str,
    pub particle: ParticleKind,
    pub fluence_file: &'static str,
    pub dose_file: &'static str,
    pub min_energy_mev: f64,
}

pub const SHIELD2DOSE_CASES: [Shield2DoseCase; 2] = [
    Shield2DoseCase {
        model: "AP9",
        particle_label: "proton",
        particle: ParticleKind::Proton,
        fluence_file: "350x350x53.AP9.output_mean_fluenceIntv.txt",
        dose_file: "350x350x53.AP9.output_mean_doseaccumIntv.txt",
        min_energy_mev: 0.1,
    },
    Shield2DoseCase {
        model: "AE9",
        particle_label: "electron",
        particle: ParticleKind::Electron,
        fluence_file: "350x350x53.AE9.output_mean_fluenceIntv.txt",
        dose_file: "350x350x53.AE9.output_mean_doseaccumIntv.txt",
        min_energy_mev: 0.04,
    },
];

#[derive(Clone)]
pub struct DepthTask {
    case_index: usize,
    depth_index: usize,
    case: Shield2DoseCase,
    engine: Arc<TransportEngine>,
    shield_mm: f64,
    shield2dose_rad: f64,
    histories_per_bin: u64,
    seed: u64,
}

impl DepthTask {
    /// Case metadata (particle label, model) — for external depth filtering
    /// (e.g. the reference-curve regression tests).
    pub fn case(&self) -> &Shield2DoseCase {
        &self.case
    }

    /// Al shield depth [mm] for this task.
    pub fn shield_mm(&self) -> f64 {
        self.shield_mm
    }
}

#[derive(Debug)]
pub struct Shield2DoseDepthResult {
    pub case_index: usize,
    pub depth_index: usize,
    pub particle_label: &'static str,
    pub model: &'static str,
    pub shield_mm: f64,
    pub shield_g_cm2: f64,
    pub shield2dose_rad: f64,
    pub run: RunResult,
    pub worker_thread: thread::ThreadId,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParallelComparisonMeta {
    pub task_count: usize,
    pub worker_count: usize,
    pub used_parallel: bool,
    pub worker_threads: Vec<thread::ThreadId>,
}

pub fn build_tasks(
    export_dir: &Path,
    data_dir: &Path,
    detector_thickness_cm: f64,
    transport_geometry: TransportGeometry,
    histories_per_bin: u64,
    seed: u64,
) -> Result<Vec<DepthTask>> {
    let mut tasks = Vec::new();
    for (case_index, case) in SHIELD2DOSE_CASES.iter().enumerate() {
        let (fluence_path, dose_path) = resolve_case_files(export_dir, case)?;
        let fluence = parse_irene_fluence(&fluence_path)
            .with_context(|| format!("parsing IRENE fluence for {}", case.model))?;
        let dose = parse_shield2dose(&dose_path)
            .with_context(|| format!("parsing Shield2Dose doses for {}", case.model))?;
        let config = shield2dose_config(
            *case,
            &fluence,
            data_dir,
            detector_thickness_cm,
            case.min_energy_mev,
            transport_geometry,
        );
        let engine = Arc::new(TransportEngine::new(config)?);
        for (depth_index, (shield_mm, shield2dose_rad)) in dose.into_iter().enumerate() {
            tasks.push(DepthTask {
                case_index,
                depth_index,
                case: *case,
                engine: engine.clone(),
                shield_mm,
                shield2dose_rad,
                histories_per_bin,
                seed,
            });
        }
    }
    Ok(tasks)
}

pub fn run_depth_tasks_parallel(
    tasks: &[DepthTask],
    jobs: usize,
) -> Result<(Vec<Shield2DoseDepthResult>, ParallelComparisonMeta)> {
    let worker_count = jobs.max(1);
    let used_parallel = tasks.len() > 1 && worker_count > 1;

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(worker_count)
        .build()
        .context("building rayon thread pool for Shield2Dose comparison")?;

    let mut results: Vec<Shield2DoseDepthResult> = pool.install(|| {
        tasks
            .par_iter()
            .map(run_depth_task)
            .collect::<Result<Vec<_>>>()
    })?;
    results.sort_by_key(|result| (result.case_index, result.depth_index));

    let worker_threads: Vec<_> = results
        .iter()
        .map(|result| result.worker_thread)
        .collect::<HashSet<_>>()
        .into_iter()
        .collect();

    Ok((
        results,
        ParallelComparisonMeta {
            task_count: tasks.len(),
            worker_count,
            used_parallel,
            worker_threads,
        },
    ))
}

fn run_depth_task(task: &DepthTask) -> Result<Shield2DoseDepthResult> {
    let worker_thread = thread::current().id();
    let shield_g_cm2 = task.shield_mm * AL_DENSITY_G_CM3 / 10.0;
    let task_seed = task
        .seed
        .wrapping_add((task.case_index as u64).wrapping_mul(10_000))
        .wrapping_add(task.depth_index as u64);
    let run = task
        .engine
        .run(RunRequest::new(
            shield_g_cm2,
            task.histories_per_bin,
            HistorySamplingMode::FixedPerBin,
            task_seed,
        ))
        .with_context(|| {
            format!(
                "transport run for {} at {:.1} mm Al",
                task.case.particle_label, task.shield_mm
            )
        })?;
    Ok(Shield2DoseDepthResult {
        case_index: task.case_index,
        depth_index: task.depth_index,
        particle_label: task.case.particle_label,
        model: task.case.model,
        shield_mm: task.shield_mm,
        shield_g_cm2,
        shield2dose_rad: task.shield2dose_rad,
        run,
        worker_thread,
    })
}

pub fn compare_shield2dose(
    export_dir: &Path,
    data_dir: &Path,
    output: &Path,
    detector_thickness_cm: f64,
    transport_geometry: TransportGeometry,
    histories_per_bin: u64,
    seed: u64,
    jobs: usize,
) -> Result<()> {
    std::fs::create_dir_all(output).with_context(|| format!("creating {}", output.display()))?;
    let csv_path = output.join("shield2dose_comparison.csv");

    let tasks = build_tasks(
        export_dir,
        data_dir,
        detector_thickness_cm,
        transport_geometry,
        histories_per_bin,
        seed,
    )?;
    let worker_count = resolve_jobs(Some(jobs), tasks.len());
    let (results, meta) = run_depth_tasks_parallel(&tasks, worker_count)?;

    let mut writer = crate::provenance::csv_writer(&csv_path)?;
    writer.write_record([
        "particle",
        "model",
        "transport_geometry",
        "shield_mm_al",
        "shield_g_cm2_al",
        "shield2dose_rad",
        "srtc_rad",
        "srtc_std_dev_rad",
        "srtc_rel_std_dev_pct",
        "abs_error_rad",
        "rel_error_vs_shield2dose_pct",
        "ratio_srtc_to_shield2dose",
        "histories",
        "srtc_electron_rad",
        "srtc_photon_rad",
        "srtc_proton_rad",
        "srtc_neutron_rad",
    ])?;

    println!(
        "{:>8} {:>8} {:>12} {:>12} {:>12} {:>9} {:>9}",
        "particle", "Al mm", "S2D rad", "SRTC rad", "std dev", "err %", "RSD %"
    );
    println!("{}", "-".repeat(82));

    for result in &results {
        let std_dev = result.run.dose_std_dev_rad.unwrap_or(f64::NAN);
        let srtc_rel_std_dev_pct = percent(std_dev, result.run.dose_rad_day);
        let abs_error = result.run.dose_rad_day - result.shield2dose_rad;
        let rel_error_pct = percent(abs_error, result.shield2dose_rad);
        let ratio = if result.shield2dose_rad > 0.0 {
            result.run.dose_rad_day / result.shield2dose_rad
        } else {
            f64::NAN
        };
        let electron_rad = dose_for_particle(&result.run.dose_rows, ParticleKind::Electron);
        let photon_rad = dose_for_particle(&result.run.dose_rows, ParticleKind::Photon);
        let proton_rad = dose_for_particle(&result.run.dose_rows, ParticleKind::Proton);
        let neutron_rad = dose_for_particle(&result.run.dose_rows, ParticleKind::Neutron);
        println!(
            "{:>8} {:8.1} {:12.4e} {:12.4e} {:12.3e} {:9.2} {:9.2}  e-={:.2e} γ={:.2e} p={:.2e} n={:.2e}",
            result.particle_label,
            result.shield_mm,
            result.shield2dose_rad,
            result.run.dose_rad_day,
            std_dev,
            rel_error_pct,
            srtc_rel_std_dev_pct,
            electron_rad,
            photon_rad,
            proton_rad,
            neutron_rad,
        );
        writer.write_record([
            result.particle_label.to_string(),
            result.model.to_string(),
            transport_geometry.to_string(),
            result.shield_mm.to_string(),
            result.shield_g_cm2.to_string(),
            result.shield2dose_rad.to_string(),
            result.run.dose_rad_day.to_string(),
            std_dev.to_string(),
            srtc_rel_std_dev_pct.to_string(),
            abs_error.to_string(),
            rel_error_pct.to_string(),
            ratio.to_string(),
            result.run.histories.to_string(),
            electron_rad.to_string(),
            photon_rad.to_string(),
            proton_rad.to_string(),
            neutron_rad.to_string(),
        ])?;
    }

    writer.flush()?;
    eprintln!(
        "Wrote {} ({} tasks, {} threads, parallel={})",
        csv_path.display(),
        meta.task_count,
        meta.worker_count,
        meta.used_parallel
    );
    Ok(())
}

pub fn parse_irene_fluence(path: &Path) -> Result<Vec<SpectrumPoint>> {
    let text =
        std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let energies = parse_header_numbers(&text, "Energy levels (MeV):")
        .with_context(|| format!("missing energy header in {}", path.display()))?;
    let values = last_data_values(&text)
        .with_context(|| format!("missing fluence data rows in {}", path.display()))?;
    let points: Vec<(f64, f64)> = values
        .into_iter()
        .skip(4)
        .take(energies.len())
        .zip(energies)
        .collect();
    for &(value, energy_mev) in &points {
        let at = format!("{}, value at {energy_mev} MeV", path.display());
        crate::io::check_spectrum_point(energy_mev, value, at)?;
    }
    Ok(points
        .into_iter()
        .filter_map(|(value, energy_mev)| {
            (energy_mev > 0.0 && value > 0.0).then_some(SpectrumPoint { energy_mev, value })
        })
        .collect())
}

/// Read a differential fluence spectrum in either accepted layout.
///
/// Two formats are in circulation and both reach the 3D forward source:
///  * the Shield2Dose/IRENE export ([`parse_irene_fluence`]) — an
///    `Energy levels (MeV):` header plus one wide data row; this is what the
///    viewer transcodes to (`runspec::write_irene_fluence`);
///  * a plain two-column `energy_mev,value` CSV with an optional header line,
///    which is what everything under `test_spectrums/` actually is.
///
/// Sniffing rather than requiring the wide format keeps a hand-written spectrum
/// usable directly instead of failing with "missing energy header".
pub fn parse_fluence_csv(path: &Path) -> Result<Vec<SpectrumPoint>> {
    let text =
        std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    if parse_header_numbers(&text, "Energy levels (MeV):").is_some() {
        let points = parse_irene_fluence(path)?;
        if !points.is_empty() {
            return Ok(points);
        }
    }
    let mut points = Vec::new();
    for (i, line) in text.lines().enumerate() {
        // Strip a UTF-8 BOM and skip comments/blank lines.
        let line = line.trim_start_matches('\u{feff}').trim();
        if line.is_empty() || line.starts_with('#') || line.starts_with('!') {
            continue;
        }
        let mut fields = line.split(',');
        let (Some(a), Some(b)) = (fields.next(), fields.next()) else {
            continue;
        };
        let strip = |s: &str| s.trim().trim_matches('"').to_string();
        // A header row simply fails to parse and is skipped.
        if let (Ok(energy_mev), Ok(value)) = (strip(a).parse::<f64>(), strip(b).parse::<f64>()) {
            let at = format!("{} line {}", path.display(), i + 1);
            crate::io::check_spectrum_point(energy_mev, value, at)?;
            if energy_mev > 0.0 && value > 0.0 {
                points.push(SpectrumPoint { energy_mev, value });
            }
        }
    }
    if points.is_empty() {
        anyhow::bail!(
            "{} has no usable spectrum rows: expected an `Energy levels (MeV):` \
             header or plain `energy_mev,value` lines",
            path.display()
        );
    }
    points.sort_by(|a, b| a.energy_mev.total_cmp(&b.energy_mev));
    Ok(points)
}

/// Shield2Dose / IRENE export label from `# Shielding geometry:` (e.g. `Spherical4pi`).
pub fn parse_shield2dose_geometry(path: &Path) -> Result<String> {
    let text =
        std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    text.lines()
        .find_map(|line| {
            line.split_once("Shielding geometry:")
                .map(|(_, value)| value.trim().to_string())
        })
        .with_context(|| format!("missing Shielding geometry header in {}", path.display()))
}

/// Map a Shield2Dose geometry label to the closest SRTC transport geometry.
///
/// | Shield2Dose | SRTC | Notes |
/// |-------------|------|-------|
/// | `FiniteSlab` | `infinite_slab` | 2π isotropic on a finite planar slab (transmission surface) |
/// | `SemiInfiniteSlab` | `straight_ahead` | depth dose in a semi-infinite medium (ShieldDose straight-ahead) |
/// | `Spherical4pi` | `spherical_4pi` | solid spherical shell, 4π isotropic |
pub fn transport_geometry_for_shield2dose(geometry: &str) -> Result<TransportGeometry> {
    let key = geometry
        .trim()
        .to_ascii_lowercase()
        .replace([' ', '-', '_'], "");
    Ok(match key.as_str() {
        "spherical4pi" | "spherical" => TransportGeometry::Spherical4Pi,
        "finiteslab" => TransportGeometry::InfiniteSlab,
        "semiinfiniteslab" | "semiinfinite" => TransportGeometry::StraightAhead,
        "spherical2pi" => TransportGeometry::InfiniteSlab,
        other => {
            anyhow::bail!("unknown Shield2Dose geometry '{other}' (from header value '{geometry}')")
        }
    })
}

pub fn is_finite_slab_geometry(geometry: &str) -> bool {
    geometry
        .trim()
        .to_ascii_lowercase()
        .replace([' ', '-', '_'], "")
        == "finiteslab"
}

pub fn is_semi_infinite_slab_geometry(geometry: &str) -> bool {
    matches!(
        geometry
            .trim()
            .to_ascii_lowercase()
            .replace([' ', '-', '_'], "")
            .as_str(),
        "semiinfiniteslab" | "semiinfinite"
    )
}

pub fn find_export_file(export_dir: &Path, model: &str, kind: &str) -> Result<std::path::PathBuf> {
    let static_name = SHIELD2DOSE_CASES
        .iter()
        .find(|case| case.model.eq_ignore_ascii_case(model))
        .map(|case| match kind {
            "fluenceIntv" => case.fluence_file,
            "doseaccumIntv" => case.dose_file,
            _ => "",
        })
        .filter(|name| !name.is_empty());
    if let Some(name) = static_name {
        let path = export_dir.join(name);
        if path.is_file() {
            return Ok(path);
        }
    }

    let suffix = format!(".{model}.output_mean_{kind}.txt");
    let mut matches: Vec<_> = std::fs::read_dir(export_dir)
        .with_context(|| format!("reading {}", export_dir.display()))?
        .filter_map(|entry| entry.ok())
        .map(|entry| entry.path())
        .filter(|path| {
            path.is_file()
                && path
                    .file_name()
                    .and_then(|name| name.to_str())
                    .is_some_and(|name| name.ends_with(&suffix))
        })
        .collect();
    matches.sort();
    matches.into_iter().next().with_context(|| {
        format!(
            "no *.{model}.output_mean_{kind}.txt in {}",
            export_dir.display()
        )
    })
}

pub fn resolve_case_files(
    export_dir: &Path,
    case: &Shield2DoseCase,
) -> Result<(std::path::PathBuf, std::path::PathBuf)> {
    Ok((
        find_export_file(export_dir, case.model, "fluenceIntv")?,
        find_export_file(export_dir, case.model, "doseaccumIntv")?,
    ))
}

#[derive(Debug, Clone)]
pub struct SlabReference {
    pub export_dir: std::path::PathBuf,
    pub shield2dose_geometry: String,
    pub srtc_geometry: TransportGeometry,
}

pub fn inspect_export_dir(export_dir: &Path) -> Result<SlabReference> {
    let dose_path = find_export_file(export_dir, "AP9", "doseaccumIntv")?;
    let shield2dose_geometry = parse_shield2dose_geometry(&dose_path)?;
    let srtc_geometry = transport_geometry_for_shield2dose(&shield2dose_geometry)?;
    Ok(SlabReference {
        export_dir: export_dir.to_path_buf(),
        shield2dose_geometry,
        srtc_geometry,
    })
}

/// Scan `base` for IRENE export directories and return finite- and semi-infinite-slab refs.
pub fn discover_slab_export_dirs(
    base: &Path,
) -> Result<(Option<SlabReference>, Option<SlabReference>)> {
    let mut finite = None;
    let mut infinite = None;
    let entries = std::fs::read_dir(base).with_context(|| format!("reading {}", base.display()))?;
    for entry in entries {
        let path = entry?.path();
        if !path.is_dir() {
            continue;
        }
        let reference = match inspect_export_dir(&path) {
            Ok(reference) => reference,
            Err(_) => continue,
        };
        if is_finite_slab_geometry(&reference.shield2dose_geometry) {
            finite = Some(reference);
        } else if is_semi_infinite_slab_geometry(&reference.shield2dose_geometry) {
            infinite = Some(reference);
        }
    }
    Ok((finite, infinite))
}

pub fn parse_shield2dose(path: &Path) -> Result<Vec<(f64, f64)>> {
    let text =
        std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let depths = parse_header_numbers(&text, "Shielding depths (mm):")
        .with_context(|| format!("missing shielding depth header in {}", path.display()))?;
    let values = last_data_values(&text)
        .with_context(|| format!("missing Shield2Dose data rows in {}", path.display()))?;
    Ok(depths.into_iter().zip(values.into_iter().skip(4)).collect())
}

pub fn parse_header_numbers(text: &str, label: &str) -> Option<Vec<f64>> {
    // Return the first line where `label` is followed by at least one number, so a
    // stray mention of the label in a preceding comment (which parses to an empty
    // list) can't silently shadow the real header and zero out the spectrum.
    text.lines().find_map(|line| {
        let (_, values) = line.split_once(label)?;
        let nums: Vec<f64> = values
            .split_whitespace()
            .filter_map(|value| value.parse::<f64>().ok())
            .collect();
        (!nums.is_empty()).then_some(nums)
    })
}

pub fn last_data_values(text: &str) -> Option<Vec<f64>> {
    text.lines()
        .rfind(|line| !line.trim().is_empty() && !line.trim_start().starts_with('#'))
        .map(|line| {
            line.split(',')
                .filter_map(|value| value.trim().parse::<f64>().ok())
                .collect()
        })
}

/// Geometry-dependent fluence normalization factor for Shield2Dose comparisons.
///
/// Shield2Dose slab geometries (`FiniteSlab`, `SemiInfiniteSlab`) define dose in terms of
/// the one-sided particle current incident on the shield surface.  For an isotropic
/// (omnidirectional) environment, the cosine-weighted one-sided current is
///
///   J_one_side = Φ_omni / 4
///
/// where Φ_omni is the omnidirectional differential fluence (#/cm²/MeV) reported by IRENE.
/// SRTC's 1-D straight-ahead transport uses Φ_omni directly, so it must be down-scaled by
/// 0.25 to reproduce the Shield2Dose slab normalization.
///
/// For `Spherical4Pi` no adjustment is needed: the spherical geometry accumulates dose from
/// all 4π directions, and the SRTC straight-ahead approximation uses Φ_omni as-is.
/// Scale 3D adjoint history count for thick-shield electrons (high variance).
pub fn scaled_mc3d_histories(particle: ParticleKind, shield_mm: f64, base: usize) -> usize {
    if particle != ParticleKind::Electron {
        return base;
    }
    if shield_mm >= 100.0 {
        base.saturating_mul(20)
    } else if shield_mm >= 10.0 {
        base.saturating_mul(10)
    } else if shield_mm >= 1.0 {
        base.saturating_mul(4)
    } else {
        base
    }
}

pub fn slab_fluence_scale(geometry: TransportGeometry) -> f64 {
    geometry.fluence_scale()
}

/// Convert a thin-Si-detector exit response [MeV·cm²/g per source particle] to
/// rad, scaled by the slab fluence normalisation.
///
/// `dose_rad = exit_response × fluence_scale × MEV_TO_J × G_PER_KG × J_PER_KG_TO_RAD`.
/// The thin-detector estimator is independent of detector thickness and area
/// (`G_PER_KG` = 1000 g/kg converts the per-gram response to per-kg for rad).
pub fn exit_response_to_rad(exit_response: f64, fluence_scale: f64) -> f64 {
    const G_PER_KG: f64 = 1.0e3;
    if !exit_response.is_finite() {
        return f64::NAN;
    }
    exit_response * fluence_scale * crate::MEV_TO_J * G_PER_KG * crate::J_PER_KG_TO_RAD
}

pub fn shield2dose_config(
    case: Shield2DoseCase,
    fluence: &[SpectrumPoint],
    data_dir: &Path,
    detector_thickness_cm: f64,
    min_energy_mev: f64,
    transport_geometry: TransportGeometry,
) -> SimulationConfig {
    let scale = slab_fluence_scale(transport_geometry);
    let scaled_fluence: Vec<SpectrumPoint> = fluence
        .iter()
        .map(|p| SpectrumPoint {
            energy_mev: p.energy_mev,
            value: p.value * scale,
        })
        .collect();
    SimulationConfig {
        source: SourceConfig {
            particle: case.particle,
            spectrum_csv: "inline".to_string(),
            spectrum_unit: "per_cm2_mev_interval".to_string(),
            spectrum_form: "differential".to_string(),
            spectrum_interpolation: "log_linear".to_string(),
            inline_spectrum: scaled_fluence,
            spectra: Vec::new(),
        },
        geometry: GeometryConfig {
            shield_material: MaterialKind::Al,
            detector_material: MaterialKind::Si,
            detector_thickness_cm,
            layers: Vec::<ShieldLayer>::new(),
            material_densities: std::collections::HashMap::new(),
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
            geometry: transport_geometry,
            ..TransportConfig::default()
        },
        energy_groups: Default::default(),
        raytrace: None,
        raytrace_curves: Default::default(),
        raytrace_spectra: Default::default(),
        mcnp_geometry: None,
    }
}

/// Silicon detector mass (kg) used by the Shield2Dose forward MC configs, so the
/// adjoint absolute dose can be normalized to the same detector for comparison.
pub fn si_detector_mass_kg(detector_thickness_cm: f64, detector_area_cm2: f64) -> f64 {
    let geometry = GeometryConfig {
        shield_material: MaterialKind::Al,
        detector_material: MaterialKind::Si,
        detector_thickness_cm,
        layers: Vec::new(),
        material_densities: std::collections::HashMap::new(),
        detector_material_name: "SI".to_string(),
    };
    let scoring = ScoringConfig {
        detector_area_cm2,
        detector_mass_kg: None,
        ..Default::default()
    };
    scoring.detector_mass_kg(&geometry)
}

pub fn dose_for_particle(rows: &[ParticleDoseRow], particle: ParticleKind) -> f64 {
    rows.iter()
        .find(|row| row.particle == Some(particle))
        .map(|row| row.dose_rad)
        .unwrap_or(0.0)
}

fn percent(numerator: f64, denominator: f64) -> f64 {
    if denominator == 0.0 {
        f64::NAN
    } else {
        100.0 * numerator / denominator
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::TransportGeometry;
    use std::collections::HashMap;
    use std::str::FromStr;

    /// Library for the threading test, which needs aluminium and silicon and
    /// nothing else: the evaluated library when one is installed, else the
    /// build-written root. An install that DOWNLOADS its library has no raw
    /// evaluations, so its root holds stopping tables and no materials; the
    /// engine then tried to rebuild them and failed (2026-12-12, macOS).
    fn threading_test_library() -> &'static Path {
        if Path::new(EVALUATED_LIB).join("hadronic.h5").is_file() {
            Path::new(EVALUATED_LIB)
        } else {
            Path::new("data/processed")
        }
    }

    fn synthetic_depth_tasks(count: usize, histories_per_bin: u64) -> Vec<DepthTask> {
        let config = shield2dose_config(
            SHIELD2DOSE_CASES[0],
            &[
                SpectrumPoint {
                    energy_mev: 100.0,
                    value: 1.0,
                },
                SpectrumPoint {
                    energy_mev: 100.1,
                    value: 1.0,
                },
            ],
            threading_test_library(),
            0.01,
            0.1,
            TransportGeometry::default(),
        );
        let engine = Arc::new(TransportEngine::new(config).expect("transport engine"));
        (0..count)
            .map(|depth_index| DepthTask {
                case_index: 0,
                depth_index,
                case: SHIELD2DOSE_CASES[0],
                engine: engine.clone(),
                shield_mm: 0.1 * (depth_index as f64 + 1.0),
                shield2dose_rad: 1.0,
                histories_per_bin,
                seed: 42,
            })
            .collect()
    }

    #[test]
    fn shield2dose_helpers_parse_headers_and_last_data_row() {
        let export = "\
# Energy levels (MeV): 0.1 1 10
# Shielding depths (mm): 0.1 0.2 1.0
1,2,3,4,5,6,7
8,9,10,11,12,13,14
";
        assert_eq!(
            parse_header_numbers(export, "Energy levels (MeV):").unwrap(),
            vec![0.1, 1.0, 10.0]
        );
        assert_eq!(
            parse_header_numbers(export, "Shielding depths (mm):").unwrap(),
            vec![0.1, 0.2, 1.0]
        );
        assert_eq!(
            last_data_values(export).unwrap(),
            vec![8.0, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0]
        );
    }

    #[test]
    fn transport_geometry_maps_shield2dose_labels() {
        assert_eq!(
            transport_geometry_for_shield2dose("FiniteSlab").unwrap(),
            TransportGeometry::InfiniteSlab
        );
        assert_eq!(
            transport_geometry_for_shield2dose("SemiInfiniteSlab").unwrap(),
            TransportGeometry::StraightAhead
        );
        assert_eq!(
            transport_geometry_for_shield2dose("Spherical4pi").unwrap(),
            TransportGeometry::Spherical4Pi
        );
    }

    #[test]
    fn parse_shield2dose_geometry_reads_header() {
        let export = Path::new(
            "test_spectrums/350x350x53_export/350x350x53.AP9.output_mean_doseaccumIntv.txt",
        );
        let geometry = parse_shield2dose_geometry(export).expect("geometry header");
        assert_eq!(geometry, "Spherical4pi");
    }

    #[test]
    fn shield2dose_parallel_comparison_uses_multiple_threads() {
        if !crate::processed_libraries_present()
            && !Path::new(EVALUATED_LIB).join("hadronic.h5").is_file()
        {
            eprintln!("skip: physics libraries (data/processed) unavailable");
            return;
        }
        let tasks = synthetic_depth_tasks(6, 500);
        let (results, meta) = run_depth_tasks_parallel(&tasks, 2).expect("parallel comparison");
        assert_eq!(meta.task_count, 6);
        assert!(meta.worker_count >= 2);
        assert!(meta.used_parallel);
        assert!(
            meta.worker_threads.len() >= 2,
            "expected work on multiple rayon threads, got {:?}",
            meta.worker_threads
        );
        assert_eq!(results.len(), 6);
    }

    #[test]
    fn silicon_detector_shield_materials_are_available() {
        let ss304l = MaterialKind::from_str("SS304L")
            .or_else(|_| MaterialKind::from_str("Steel, Stainless 304"))
            .expect("SS304L alias");
        let graphite = MaterialKind::from_str("graphite").expect("graphite alias");
        let polyethylene = MaterialKind::Polyethylene;

        assert_eq!(ss304l, MaterialKind::StainlessSteel);
        assert_eq!(graphite, MaterialKind::Graphite);
        assert_eq!(polyethylene.name(), "Polyethylene, Non-borated");
    }

    const EVALUATED_LIB: &str = "data/processed/jendl-5";

    #[test]
    fn silicon_detector_shield_materials_score_proton_dose() {
        // Graphite and SS304L shields need their own photon and hadronic data,
        // which only the evaluated library carries (the seed library has seven
        // placeholder materials, and nothing is scaled from aluminium any more).
        if !Path::new(EVALUATED_LIB).join("hadronic.h5").is_file() {
            eprintln!("skip: evaluated library ({EVALUATED_LIB}) unavailable");
            return;
        }
        let shields = [
            (MaterialKind::StainlessSteel, "SS304L"),
            (MaterialKind::Graphite, "graphite"),
            (MaterialKind::Polyethylene, "polyethylene"),
        ];
        for (shield, label) in shields {
            let config = shield2dose_config(
                SHIELD2DOSE_CASES[0],
                &[
                    SpectrumPoint {
                        energy_mev: 50.0,
                        value: 1.0,
                    },
                    SpectrumPoint {
                        energy_mev: 50.1,
                        value: 1.0,
                    },
                ],
                Path::new(EVALUATED_LIB),
                0.01,
                0.1,
                TransportGeometry::default(),
            );
            let mut geometry = config.geometry.clone();
            geometry.shield_material = shield;
            let mut sim = config;
            sim.geometry = geometry;
            let engine = TransportEngine::new(sim).expect("transport engine");
            let result = engine
                .run(RunRequest::new(
                    1.0,
                    4_000,
                    HistorySamplingMode::FixedPerBin,
                    100,
                ))
                .unwrap_or_else(|err| panic!("{label} shield run failed: {err}"));
            assert!(
                result.dose_rad_day.is_finite(),
                "{label} dose should be finite"
            );
            if shield != MaterialKind::StainlessSteel {
                assert!(
                    result.dose_rad_day > 0.0,
                    "{label} should score non-zero Si detector dose"
                );
            }
        }
    }

    #[test]
    fn ss304l_graphite_polyethylene_shields_score_distinct_si_doses() {
        // Graphite and SS304L shields need their own photon and hadronic data,
        // which only the evaluated library carries (the seed library has seven
        // placeholder materials, and nothing is scaled from aluminium any more).
        if !Path::new(EVALUATED_LIB).join("hadronic.h5").is_file() {
            eprintln!("skip: evaluated library ({EVALUATED_LIB}) unavailable");
            return;
        }
        let depth_g_cm2 = 1.0;
        let energy_mev = 100.0;
        let histories = 8_000;
        let seeds = [7_u64, 8, 9];
        let mut ratios = Vec::new();
        for seed in seeds {
            let ss = run_mono_si_dose(
                MaterialKind::StainlessSteel,
                depth_g_cm2,
                energy_mev,
                histories,
                seed,
            );
            let pe = run_mono_si_dose(
                MaterialKind::Polyethylene,
                depth_g_cm2,
                energy_mev,
                histories,
                seed,
            );
            assert!(ss.is_finite() && pe.is_finite());
            assert!(
                ss > 0.0 || pe > 0.0,
                "expected at least one non-zero Si dose"
            );
            if pe > 0.0 {
                ratios.push(ss / pe);
            }
        }
        let mean_ratio = ratios.iter().sum::<f64>() / ratios.len() as f64;
        // Measured 0.959–0.961 over 4 seed sets (per-seed sd 0.2%, 2026-11-28).
        // Pinned two-sided at ±3%: the old one-sided ≥ 0.5 could not see SS304L
        // and polyethylene trade places.
        assert!(
            (0.93..=0.99).contains(&mean_ratio),
            "SS304L Si dose should not be dramatically lower than polyethylene at equal g/cm2; mean ratio={mean_ratio:.3}"
        );

        let graphite = run_mono_si_dose(
            MaterialKind::Graphite,
            depth_g_cm2,
            energy_mev,
            histories,
            7,
        );
        assert!(graphite.is_finite());
    }

    fn run_mono_si_dose(
        shield: MaterialKind,
        depth_g_cm2: f64,
        energy_mev: f64,
        histories: u64,
        seed: u64,
    ) -> f64 {
        let config = monoenergetic_si_detector_config(shield, energy_mev);
        let engine = TransportEngine::new(config).expect("transport engine");
        engine
            .run(RunRequest::new(
                depth_g_cm2,
                histories,
                HistorySamplingMode::FixedPerBin,
                seed,
            ))
            .expect("transport run")
            .dose_rad_day
    }

    fn monoenergetic_si_detector_config(shield: MaterialKind, energy_mev: f64) -> SimulationConfig {
        SimulationConfig {
            source: SourceConfig {
                particle: ParticleKind::Proton,
                spectrum_csv: "inline".to_string(),
                spectrum_unit: "per_history".to_string(),
                spectrum_form: "differential".to_string(),
                spectrum_interpolation: "log_linear".to_string(),
                inline_spectrum: vec![
                    SpectrumPoint {
                        energy_mev,
                        value: 1.0,
                    },
                    SpectrumPoint {
                        energy_mev: energy_mev * 1.001,
                        value: 1.0,
                    },
                ],
                spectra: Vec::new(),
            },
            geometry: GeometryConfig {
                shield_material: shield,
                detector_material: MaterialKind::Si,
                detector_thickness_cm: 0.01,
                layers: Vec::new(),
                material_densities: HashMap::new(),
                detector_material_name: String::new(),
            },
            scoring: ScoringConfig {
                detector_area_cm2: 1.0,
                detector_mass_kg: None,
                ..Default::default()
            },
            physics: PhysicsConfig {
                data_dir: EVALUATED_LIB.to_string(),
                provider: "sample".to_string(),
                stopping_mode: "total".to_string(),
                allow_effective_charge_scaling: false,
            },
            transport: TransportConfig {
                min_energy_mev: 0.1,
                geometry: TransportGeometry::InfiniteSlab,
                ..TransportConfig::default()
            },
            energy_groups: Default::default(),
            raytrace: None,
            raytrace_curves: Default::default(),
            raytrace_spectra: Default::default(),
            mcnp_geometry: None,
        }
    }
}
