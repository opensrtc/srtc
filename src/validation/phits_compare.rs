//! Compare PHITS 3.33 forward reference runs with SRTC mc3d counterparts.

use anyhow::{bail, Context, Result};
use rayon::prelude::*;
use serde::Deserialize;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;

use crate::parallel::resolve_jobs;

#[derive(Debug, Clone, Deserialize)]
pub struct PhitsCase {
    pub id: String,
    pub deck: String,
    pub category: String,
    pub srtc_kind: String,
    pub description: String,
    #[serde(default)]
    pub al_mm: Option<f64>,
}

#[derive(Debug, Clone, Deserialize)]
struct Manifest {
    case: Vec<PhitsCase>,
}

#[derive(Debug, Clone, Default)]
pub struct PhitsLogSummary {
    pub geometry_boundary_crossings: Option<f64>,
    pub escape_leakage: Option<f64>,
    pub leaked_particles: Option<f64>,
    pub leaked_weight: Option<f64>,
    pub leak_weight_per_source: Option<f64>,
    pub total_histories: Option<f64>,
}

/// Runtime knobs for long SRTC mc3d runs (secondary stack cap, tally checkpoints).
#[derive(Debug, Clone, Default)]
pub struct PhitsMc3dRuntime {
    pub max_secondary_stack: Option<usize>,
    pub tally_checkpoint_dir: Option<PathBuf>,
    pub tally_checkpoint_interval: usize,
}

#[derive(Debug, Clone)]
pub struct CompareRow {
    pub case_id: String,
    pub category: String,
    pub description: String,
    pub phits_metric: String,
    pub phits_value: f64,
    pub srtc_metric: String,
    pub srtc_value: f64,
    pub rel_diff_pct: f64,
    pub notes: String,
}

pub fn load_manifest(examples_phits_fwd: &Path) -> Result<Vec<PhitsCase>> {
    let path = examples_phits_fwd.join("manifest.toml");
    let text =
        std::fs::read_to_string(&path).with_context(|| format!("reading {}", path.display()))?;
    let manifest: Manifest = toml::from_str(&text).context("parsing manifest.toml")?;
    Ok(manifest.case)
}

fn cluster_n_histories_for_manifest(al_mm: f64) -> usize {
    if al_mm >= 100.0 {
        500_000
    } else if al_mm >= 50.0 {
        200_000
    } else if al_mm >= 10.0 {
        100_000
    } else if al_mm >= 1.0 {
        50_000
    } else {
        20_000
    }
}

fn srtc_analogue_json(case: &PhitsCase, export_dir: &Path) -> serde_json::Value {
    use serde_json::json;
    let mut spec = json!({
        "engine": "srtc mc3d forward",
        "workflow": "PureForward",
        "multigroup_data": "data/processed/jendl-5/multigroup_coupled.h5",
        "stopping_tables": "data/processed/jendl-5",
    });
    match case.srtc_kind.as_str() {
        "transport_pencil" => {
            spec["geometry"] = json!("void box 1 cm; AnalyticXs sigma=0");
            spec["source"] = json!({
                "type": "PencilBeamSource",
                "particle": "photon (zero-XS transport check)",
                "position_cm": [0.5, 0.5, 0.1],
                "direction": "+z",
                "energy_mev": 10.0,
                "weight": 2.5,
                "n_histories": 500
            });
        }
        "transport_planar_isotropic" => {
            spec["geometry"] = json!("void z-slab 0<z<1 cm");
            spec["source"] = json!({
                "type": "PlanarSurfaceSource",
                "distribution": "Isotropic forward hemisphere",
                "position_cm": [0.0, 0.0, 0.1],
                "normal": "+z",
                "energy_mev": 10.0,
                "n_histories": 80000
            });
        }
        "transport_planar_cosine" => {
            spec["geometry"] = json!("void z-slab 0<z<1 cm");
            spec["source"] = json!({
                "type": "PlanarSurfaceSource",
                "distribution": "Cosine (Lambert)",
                "position_cm": [0.0, 0.0, 0.1],
                "normal": "+z",
                "energy_mev": 10.0,
                "n_histories": 80000
            });
        }
        "dose_slab" => {
            spec["geometry"] = json!("Al 0.1 mm + Si 1 mm slab, beam radius 0.25 cm");
            spec["source"] = json!({
                "type": "PencilBeamSource",
                "particle": "proton",
                "energy_mev": 100.0,
                "position_cm": [0.0, 0.0, -5.0],
                "n_histories": 20000
            });
        }
        "dose_sphere" => {
            spec["geometry"] = json!({
                "si_sphere_radius_cm": 0.001,
                "al_thickness_cm": case.al_mm.unwrap_or(0.1) / 10.0
            });
            spec["source"] = json!({
                "type": "PencilBeamSource",
                "particle": "proton",
                "energy_mev": 100.0,
                "n_histories": 20000
            });
        }
        "dose_slab_electron" | "dose_slab_photon" => {
            spec["geometry"] = json!("Al 1 g/cm² (~0.37 cm) + Si 1 mm slab");
            spec["source"] = json!({
                "type": "PencilBeamSource",
                "particle": if case.srtc_kind == "dose_slab_electron" { "electron" } else { "photon" },
                "energy_mev": 1.0,
                "n_histories": 20000
            });
        }
        "dose_cluster_mono_proton" => {
            spec["geometry"] = json!({
                "si_cluster": "5x5x5 r=10 um pitch=30 um",
                "al_thickness_mm": case.al_mm
            });
            spec["source"] = json!({
                "type": "PencilBeamSource",
                "particle": "proton",
                "energy_mev": 100.0,
                "note": "SRTC exterior-void pencil geometry pending"
            });
        }
        kind @ ("dose_cluster_ap9"
        | "dose_cluster_ae9"
        | "dose_cluster_photon"
        | "dose_cluster_hi") => {
            spec["geometry"] = json!({
                "si_cluster": "5x5x5 r=10 um pitch=30 um",
                "al_thickness_mm": case.al_mm
            });
            let (src, file) = match kind {
                "dose_cluster_ap9" => (
                    "SphericalExteriorSource + IRENE AP9",
                    export_dir.join("350x350x53.AP9.output_mean_fluenceIntv.txt"),
                ),
                "dose_cluster_ae9" => (
                    "SphericalExteriorSource + IRENE AE9",
                    export_dir.join("350x350x53.AE9.output_mean_fluenceIntv.txt"),
                ),
                "dose_cluster_photon" => (
                    "SphericalExteriorSource + representative photon TSV",
                    PathBuf::from("tests/phits_fwd/photon_exterior_spectrum.tsv"),
                ),
                _ => (
                    "flux-weighted OLTARIS HI per-species forward",
                    export_dir
                        .parent()
                        .unwrap_or(export_dir)
                        .join("oltaris_bon2020_hi/spectrums/hi_flux_boundary.dat"),
                ),
            };
            spec["source"] = json!({
                "type": src,
                "spectrum_file": file.display().to_string(),
                "n_histories": cluster_n_histories_for_manifest(case.al_mm.unwrap_or(0.1))
            });
        }
        other => {
            spec["note"] = json!(format!("unmapped srtc_kind {other}"));
        }
    }
    spec
}

/// Copy tracked PHITS deck + write SRTC analogue spec beside run artifacts.
pub fn archive_case_inputs(
    examples_phits_fwd: &Path,
    export_dir: &Path,
    case: &PhitsCase,
    case_out: &Path,
) -> Result<()> {
    std::fs::create_dir_all(case_out)?;
    let deck_src = examples_phits_fwd.join(&case.deck);
    if deck_src.is_file() {
        std::fs::copy(&deck_src, case_out.join("phits.inp"))
            .with_context(|| format!("copying {}", deck_src.display()))?;
    }
    let manifest_src = examples_phits_fwd.join("manifest.toml");
    if manifest_src.is_file() {
        let _ = std::fs::copy(&manifest_src, case_out.join("manifest.toml"));
    }
    let doc = serde_json::json!({
        "case_id": case.id,
        "category": case.category,
        "srtc_kind": case.srtc_kind,
        "description": case.description,
        "phits_deck": case.deck,
        "al_mm": case.al_mm,
        "srtc_analogue": srtc_analogue_json(case, export_dir),
    });
    std::fs::write(
        case_out.join("srtc_case.json"),
        serde_json::to_string_pretty(&doc)?,
    )?;
    Ok(())
}

pub fn import_phits_run(from: &Path, to: &Path) -> Result<()> {
    if !from.is_dir() {
        bail!("import source not found: {}", from.display());
    }
    std::fs::create_dir_all(to)?;
    for entry in std::fs::read_dir(from)? {
        let entry = entry?;
        let path = entry.path();
        if path.is_file() {
            let name = path.file_name().unwrap();
            std::fs::copy(&path, to.join(name))?;
        }
    }
    Ok(())
}

/// The PHITS launcher to use when a caller does not name one.
///
/// PHITS is licensed per user by JAEA / OECD-NEA and is not bundled, so there is
/// no path that is right for everyone: `SRTC_PHITS_BIN` names the launcher, and
/// the fallback resolves `phits.sh` on `PATH`. Every PHITS comparison is a
/// developer validation harness, never part of a transport run.
pub fn default_phits_sh() -> PathBuf {
    std::env::var_os("SRTC_PHITS_BIN")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("phits.sh"))
}

pub fn run_phits_deck(phits_sh: &Path, deck_path: &Path, output_dir: &Path) -> Result<()> {
    if !deck_path.is_file() {
        bail!("PHITS deck not found: {}", deck_path.display());
    }
    // A bare command name (no separator) is resolved on PATH by Command::new, so
    // only a path-shaped launcher can be checked for existence here.
    let path_shaped = phits_sh.components().count() > 1;
    if path_shaped && !phits_sh.exists() {
        bail!(
            "PHITS launcher not found: {}\n\
             PHITS is licensed per user by JAEA / OECD-NEA and is not bundled with SRTC.\n\
             Point SRTC at your own install with SRTC_PHITS_BIN=/path/to/phits.sh (or --phits-sh).",
            phits_sh.display()
        );
    }
    std::fs::create_dir_all(output_dir)?;
    let deck_name = deck_path
        .file_name()
        .and_then(|s| s.to_str())
        .context("deck filename")?;
    std::fs::copy(deck_path, output_dir.join(deck_name))?;
    let status = Command::new(phits_sh)
        .current_dir(output_dir)
        .arg(deck_name)
        .status()
        .with_context(|| format!("running {}", phits_sh.display()))?;
    if !status.success() {
        bail!("PHITS exited with {:?}", status.code());
    }
    Ok(())
}

/// Run manifest PHITS decks in parallel (one subprocess per case, own output dir).
pub fn run_phits_cases_parallel(
    phits_sh: &Path,
    examples_phits_fwd: &Path,
    output: &Path,
    cases: &[PhitsCase],
    jobs: usize,
) -> Result<()> {
    if cases.is_empty() {
        return Ok(());
    }
    let worker_count = resolve_jobs(Some(jobs), cases.len());
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(worker_count)
        .build()
        .context("building rayon thread pool for PHITS runs")?;
    eprintln!(
        "Running {} PHITS case(s) with {} worker thread(s)",
        cases.len(),
        worker_count
    );
    pool.install(|| {
        cases.par_iter().try_for_each(|case| {
            let deck_path = examples_phits_fwd.join(&case.deck);
            let case_out = output.join("phits_runs").join(&case.id);
            if case_out.exists() {
                std::fs::remove_dir_all(&case_out)?;
            }
            eprintln!("PHITS start: {}", case.id);
            let result = run_phits_deck(phits_sh, &deck_path, &case_out);
            if result.is_ok() {
                eprintln!("PHITS done:  {}", case.id);
            }
            result
        })
    })
}

pub fn parse_phits_log(path: &Path) -> Result<PhitsLogSummary> {
    let text =
        std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut summary = PhitsLogSummary::default();
    let mut in_leak = false;

    for line in text.lines() {
        if line.contains("geometry boundary crossing") {
            if let Some(v) = parse_ncol_value(line) {
                summary.geometry_boundary_crossings = Some(v);
            }
        } else if line.contains("termination by escape or leakage") {
            if let Some(v) = parse_ncol_value(line) {
                summary.escape_leakage = Some(v);
            }
        } else if line.contains(": source")
            && line
                .trim_start()
                .chars()
                .next()
                .is_some_and(|c| c.is_ascii_digit())
        {
            if let Some(v) = parse_ncol_value(line) {
                summary.total_histories = Some(v);
            }
        } else if line.contains("leak. particles") {
            in_leak = true;
        } else if in_leak && line.contains("proton") {
            let parts: Vec<_> = line.split_whitespace().collect();
            if parts.len() >= 4 && parts[0] == "proton" {
                summary.leaked_particles = parts[1].parse().ok();
                summary.leaked_weight = parts[2].parse().ok();
                summary.leak_weight_per_source = parts[3].parse().ok();
            }
            in_leak = false;
        }
    }

    Ok(summary)
}

fn parse_ncol_value(line: &str) -> Option<f64> {
    let mut parts = line.split_whitespace();
    let first = parts.next()?;
    first.trim_end_matches('.').parse().ok()
}

pub fn parse_deposit_reg(path: &Path) -> Result<Option<f64>> {
    Ok(parse_deposit_reg_all(path)?.into_iter().sum::<f64>().into())
}

pub fn parse_deposit_reg_all(path: &Path) -> Result<Vec<f64>> {
    let text =
        std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut values = Vec::new();
    for line in text.lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let parts: Vec<_> = line.split_whitespace().collect();
        if parts.len() >= 4 && parts[0].chars().all(|c| c.is_ascii_digit()) {
            if let Ok(v) = parts[parts.len() - 2].parse::<f64>() {
                values.push(v);
            }
        }
    }
    Ok(values)
}

pub fn parse_deposit_reg_rel_err(path: &Path) -> Result<Option<f64>> {
    let values = parse_deposit_reg_rel_err_all(path)?;
    if values.is_empty() {
        return Ok(None);
    }
    let vals = parse_deposit_reg_all(path)?;
    if vals.len() != values.len() {
        let n = values.len() as f64;
        return Ok(Some(values.iter().sum::<f64>() / n));
    }
    let total: f64 = vals.iter().sum();
    if total == 0.0 {
        return Ok(None);
    }
    let err_sq: f64 = vals
        .iter()
        .zip(values.iter())
        .map(|(v, r)| (v * r).powi(2))
        .sum();
    Ok(Some(err_sq.sqrt() / total))
}

pub fn parse_deposit_reg_rel_err_all(path: &Path) -> Result<Vec<f64>> {
    let text =
        std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut values = Vec::new();
    for line in text.lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let parts: Vec<_> = line.split_whitespace().collect();
        if parts.len() >= 5 && parts[0].chars().all(|c| c.is_ascii_digit()) {
            if let Ok(v) = parts[parts.len() - 1].parse::<f64>() {
                values.push(v);
            }
        }
    }
    Ok(values)
}

pub fn parse_deposit_volume_cm3(path: &Path) -> Result<Option<f64>> {
    Ok(parse_deposit_volume_all(path)?
        .into_iter()
        .sum::<f64>()
        .into())
}

pub fn parse_deposit_volume_all(path: &Path) -> Result<Vec<f64>> {
    let text =
        std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut values = Vec::new();
    for line in text.lines() {
        if line.contains("vol") && line.contains('#') {
            continue;
        }
        let parts: Vec<_> = line.split_whitespace().collect();
        if parts.len() >= 3 && parts[0].chars().all(|c| c.is_ascii_digit()) {
            if let Ok(v) = parts[2].parse::<f64>() {
                values.push(v);
            }
        }
    }
    Ok(values)
}

/// Log-spaced PHITS e-type=3 bin edges (e-lower, e-upper) [MeV] from a T-Cross eng file.
pub fn parse_cross_exit_eng_bin_edges(path: &Path) -> Result<Vec<(f64, f64)>> {
    if !path.is_file() {
        return Ok(Vec::new());
    }
    let text =
        std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut in_table = false;
    let mut edges = Vec::new();
    for line in text.lines() {
        let t = line.trim();
        if t.contains("e-lower") || t.contains("e-upper") {
            in_table = true;
            continue;
        }
        if !in_table || t.is_empty() || t.starts_with('#') {
            continue;
        }
        if t.starts_with("---") || t.starts_with("'") {
            break;
        }
        let parts: Vec<_> = t.split_whitespace().collect();
        if parts.len() >= 3 {
            if let (Ok(lo), Ok(hi)) = (parts[0].parse::<f64>(), parts[1].parse::<f64>()) {
                edges.push((lo, hi));
            }
        }
    }
    Ok(edges)
}

/// Geometric-mean peak energy [MeV] for the given eng-bin index in a T-Cross file.
pub fn peak_energy_mev_from_phits_eng(path: &Path, peak_bin_index: usize) -> Option<f64> {
    let edges = parse_cross_exit_eng_bin_edges(path).ok()?;
    let (lo, hi) = edges.get(peak_bin_index)?;
    if *lo > 0.0 && *hi > 0.0 {
        Some((lo * hi).sqrt())
    } else {
        None
    }
}

/// Map PHITS eng-bin flux onto multigroup indices `[group_lo, group_hi)` by bin center.
pub fn rebin_phits_eng_flux_onto_mg_groups(
    phits_flux: &[f64],
    phits_edges: &[(f64, f64)],
    group_lo: usize,
    group_hi: usize,
    group_energies_mev: &[f64],
) -> Vec<f64> {
    let n = group_hi.saturating_sub(group_lo);
    let mut out = vec![0.0; n];
    if n == 0 || group_lo >= group_energies_mev.len() {
        return out;
    }
    let hi = group_hi.min(group_energies_mev.len());
    let local_energies = &group_energies_mev[group_lo..hi];
    for (&flux, &(lo, hi_e)) in phits_flux.iter().zip(phits_edges.iter()) {
        if flux == 0.0 || lo <= 0.0 || hi_e <= 0.0 {
            continue;
        }
        let e_center = (lo * hi_e).sqrt();
        let mut best = 0usize;
        let mut best_d = f64::INFINITY;
        for (i, &e) in local_energies.iter().enumerate() {
            let d = (e - e_center).abs();
            if d < best_d {
                best_d = d;
                best = i;
            }
        }
        out[best] += flux;
    }
    out
}

/// Relative L2 norm [%] between two per-group current vectors [#/src].
pub fn spectrum_current_l2_rel_pct(a: &[f64], b: &[f64]) -> f64 {
    if a.len() != b.len() || a.is_empty() {
        return f64::NAN;
    }
    let diff_sq: f64 = a.iter().zip(b.iter()).map(|(x, y)| (x - y).powi(2)).sum();
    let ref_sq: f64 = b.iter().map(|v| v * v).sum();
    if ref_sq > 0.0 {
        100.0 * diff_sq.sqrt() / ref_sq.sqrt()
    } else {
        f64::NAN
    }
}

/// Energy-bin values from ``cross_*_eng.out`` (``axis=eng``).
pub fn parse_cross_exit_eng_bins(path: &Path) -> Result<Vec<f64>> {
    if !path.is_file() {
        return Ok(Vec::new());
    }
    let text =
        std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut in_table = false;
    let mut bins = Vec::new();
    for line in text.lines() {
        let t = line.trim();
        if t.contains("e-lower") || t.contains("e-upper") {
            in_table = true;
            continue;
        }
        if !in_table || t.is_empty() || t.starts_with('#') {
            continue;
        }
        if t.starts_with("---") || t.starts_with("'") {
            break;
        }
        let parts: Vec<_> = t.split_whitespace().collect();
        if parts.len() >= 3 {
            if let Ok(v) = parts[parts.len() - 2].parse::<f64>() {
                bins.push(v);
            }
        }
    }
    Ok(bins)
}

/// Integrated flux per cos bin from ``cross_exit_cos.out`` (``axis=cos``).
pub fn parse_cross_exit_cos_bins(path: &Path) -> Result<Vec<f64>> {
    if !path.is_file() {
        return Ok(Vec::new());
    }
    let text =
        std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut in_table = false;
    let mut bins = Vec::new();
    for line in text.lines() {
        let t = line.trim();
        if t.starts_with("#  a-lower") {
            in_table = true;
            continue;
        }
        if !in_table || t.is_empty() || t.starts_with('#') {
            continue;
        }
        if t.starts_with("---") {
            break;
        }
        let parts: Vec<_> = t.split_whitespace().collect();
        if parts.len() >= 3 {
            if let Ok(v) = parts[2].parse::<f64>() {
                bins.push(v);
            }
        }
    }
    Ok(bins)
}

#[cfg(feature = "geometry_3d")]
mod srtc {
    use super::*;
    use crate::adjoint::MultigroupData;
    use crate::io::HistorySamplingMode;
    use crate::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
    use crate::mc3d::detector::{DetectorBank, SurfaceDetector, SurfaceSide, VolumetricDetector};
    use crate::mc3d::forward_source::{
        HemisphereDistribution, PencilBeamSource, PlanarSurfaceSource,
    };
    use crate::mc3d::mgxs::{AnalyticXs, MultigroupXs};
    use crate::mc3d::run_options::Mc3dRuntimeOptions;
    use crate::mc3d::slab::{
        build_spherical_si_al_geometry, build_void_box_geometry, build_void_z_slab_geometry,
        sphere_volume_and_mass, SiClusterParams,
    };
    use crate::mc3d::spherical_forward_run::spherical_forward_dose_mm;
    use crate::mc3d::workflow::WorkflowRunner;
    use crate::mc3d::{ParticleType, TransportMode};
    use crate::physics::ParticleKind;
    use crate::physics::{MaterialKind, PhysicsTables};
    use crate::validation::oltaris_hi::{
        boundary_source_spectra, integrate_oltaris_flux, parse_oltaris_hi_flux, BOUNDARY_SPECTRUM,
    };
    use crate::validation::shield2dose::parse_irene_fluence;
    use crate::{J_PER_KG_TO_RAD, MEV_TO_J};
    use geometry::region::{Region, RegionNode, Sense};
    use geometry::{DVec3, Geometry, Surface};
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    pub fn mc3d_runtime_from_phits(r: &PhitsMc3dRuntime) -> Mc3dRuntimeOptions {
        let mut opts = Mc3dRuntimeOptions::default();
        if let Some(cap) = r.max_secondary_stack {
            opts = opts.with_max_secondary_stack(cap);
        }
        if let Some(dir) = r.tally_checkpoint_dir.clone() {
            let interval = r.tally_checkpoint_interval.max(1);
            opts = opts.with_tally_checkpoints(dir, interval);
        }
        opts
    }

    pub fn mc3d_runtime_for_case(r: &PhitsMc3dRuntime, case_out: &Path) -> Mc3dRuntimeOptions {
        let mut opts = mc3d_runtime_from_phits(r);
        if r.tally_checkpoint_dir.is_some() {
            opts.tally_checkpoint_dir = Some(case_out.join("tally_checkpoints"));
        }
        opts
    }

    fn pos(id: usize) -> RegionNode {
        RegionNode::Halfspace {
            surface_id: id,
            sense: Sense::Positive,
        }
    }
    fn neg(id: usize) -> RegionNode {
        RegionNode::Halfspace {
            surface_id: id,
            sense: Sense::Negative,
        }
    }

    pub fn run_pencil_void_flux() -> Result<f64> {
        let side = 1.0;
        let (geometry, layout) = build_void_box_geometry(side);
        let mut bank = DetectorBank::new();
        let mut exit = SurfaceDetector::new(1, "exit_z", layout.exit_surface_id, 1);
        exit.n_sides = SurfaceSide::Outward;
        bank.surface_detectors.push(exit);

        let beam_weight = 2.5;
        let config = TransportConfig {
            mesh_tallies: Vec::new(),
            charging: Default::default(),
            displacement_damage: Default::default(),
            seed: None,
            mode: TransportMode::Forward,
            workflow: WorkflowMode::PureForward,
            n_histories: 500,
            geometry_path: PathBuf::from("void_box.mcnp"),
            xs_path: PathBuf::from("data"),
            source_path: PathBuf::from("data"),
            output_path: PathBuf::from("void_box.h5"),
            track_output: None,
            forward_source: None,
            source_sampling: HistorySamplingMode::Population,
            weight: WeightConfig::default(),
        };
        let xs = AnalyticXs::single_group(0.0, 0.0);
        let mut runner = WorkflowRunner::new(config, geometry, Box::new(xs), None, bank);
        runner.forward_pencil_beam = Some(PencilBeamSource::new(
            DVec3::new(0.5, 0.5, 0.1),
            DVec3::Z,
            10.0,
            beam_weight,
            ParticleType::Photon,
        ));
        let mut rng = ChaCha8Rng::seed_from_u64(42);
        let _result = runner.run(&mut rng);
        let det = &runner.detectors.surface_detectors[0];
        Ok(det.current_tally[1].iter().sum())
    }

    pub fn run_planar_exit_flux(dist: HemisphereDistribution, seed: u64) -> Result<f64> {
        let (geometry, layout) = build_void_z_slab_geometry(1.0);
        let mut bank = DetectorBank::new();
        let mut exit = SurfaceDetector::new(1, "exit_z", layout.exit_surface_id, 1);
        exit.n_sides = SurfaceSide::Outward;
        bank.surface_detectors.push(exit);

        let config = TransportConfig {
            mesh_tallies: Vec::new(),
            charging: Default::default(),
            displacement_damage: Default::default(),
            seed: None,
            mode: TransportMode::Forward,
            workflow: WorkflowMode::PureForward,
            n_histories: 80_000,
            geometry_path: PathBuf::from("void_z_slab.mcnp"),
            xs_path: PathBuf::from("data"),
            source_path: PathBuf::from("data"),
            output_path: PathBuf::from("void_z_slab.h5"),
            track_output: None,
            forward_source: None,
            source_sampling: HistorySamplingMode::Population,
            weight: WeightConfig::default(),
        };
        let xs = AnalyticXs::single_group(0.0, 0.0);
        let mut runner = WorkflowRunner::new(config, geometry, Box::new(xs), None, bank);
        runner.forward_planar_source = Some(PlanarSurfaceSource::new(
            DVec3::new(0.0, 0.0, 0.1),
            DVec3::Z,
            dist,
            10.0,
            1.0,
            ParticleType::Photon,
        ));
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let _result = runner.run(&mut rng);
        Ok(runner.detectors.surface_detectors[0]
            .angular_tally
            .iter()
            .map(|row| row[0])
            .sum())
    }

    pub fn angular_distribution_max_rel_err(bins: &[f64], dist: HemisphereDistribution) -> f64 {
        if bins.is_empty() {
            return f64::NAN;
        }
        let total: f64 = bins.iter().sum();
        if total <= 0.0 {
            return f64::NAN;
        }
        let n = bins.len();
        bins.iter()
            .enumerate()
            .map(|(i, &obs)| {
                let expected =
                    crate::mc3d::forward_source::expected_hemisphere_bin_fraction(dist, i, n)
                        * total;
                if expected > 0.0 {
                    (obs - expected).abs() / expected
                } else {
                    0.0
                }
            })
            .fold(0.0_f64, f64::max)
    }

    pub fn run_planar_angular_max_rel_err(dist: HemisphereDistribution, seed: u64) -> Result<f64> {
        let (geometry, layout) = build_void_z_slab_geometry(1.0);
        let mut bank = DetectorBank::new();
        let mut exit = SurfaceDetector::new(1, "exit_z", layout.exit_surface_id, 1);
        exit.n_sides = SurfaceSide::Outward;
        bank.surface_detectors.push(exit);

        let config = TransportConfig {
            mesh_tallies: Vec::new(),
            charging: Default::default(),
            displacement_damage: Default::default(),
            seed: None,
            mode: TransportMode::Forward,
            workflow: WorkflowMode::PureForward,
            n_histories: 80_000,
            geometry_path: PathBuf::from("void_z_slab.mcnp"),
            xs_path: PathBuf::from("data"),
            source_path: PathBuf::from("data"),
            output_path: PathBuf::from("void_z_slab.h5"),
            track_output: None,
            forward_source: None,
            source_sampling: HistorySamplingMode::Population,
            weight: WeightConfig::default(),
        };
        let xs = AnalyticXs::single_group(0.0, 0.0);
        let mut runner = WorkflowRunner::new(config, geometry, Box::new(xs), None, bank);
        runner.forward_planar_source = Some(PlanarSurfaceSource::new(
            DVec3::new(0.0, 0.0, 0.1),
            DVec3::Z,
            dist,
            10.0,
            1.0,
            ParticleType::Photon,
        ));
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let _result = runner.run(&mut rng);
        let det = &runner.detectors.surface_detectors[0];
        let bins: Vec<f64> = det.angular_tally.iter().map(|row| row[0]).collect();
        Ok(angular_distribution_max_rel_err(&bins, dist))
    }

    pub fn run_mono_slab_dose_mev_per_source(
        particle: ParticleType,
        energy_mev: f64,
        shield_material: MaterialKind,
        t_shield_cm: f64,
        t_si_cm: f64,
        mg: &MultigroupData,
        tables: &PhysicsTables,
        n_histories: usize,
        seed: u64,
        runtime: Option<&Mc3dRuntimeOptions>,
    ) -> Result<f64> {
        let r_beam = 0.25;
        let (geometry, si_region) =
            build_shield_si_slab_geometry(shield_material, t_shield_cm, t_si_cm, r_beam);
        let vol = std::f64::consts::PI * r_beam * r_beam * t_si_cm;
        let mass = vol * MaterialKind::Si.density_g_cm3() / 1.0e3;

        if mg.material(shield_material.id()).is_none() {
            anyhow::bail!(
                "multigroup data missing for shield material {}",
                shield_material
            );
        }
        let al_m = mg
            .material(MaterialKind::Al.id())
            .context("Al multigroup reference layout")?;
        let n_groups = al_m.n_total;
        let mut bank = DetectorBank::new();
        let mut vol_det = VolumetricDetector::new(1, "si_slab", si_region, n_groups);
        vol_det.region_volume = vol;
        vol_det.region_mass = mass;
        bank.volumetric_detectors.push(vol_det);

        let config = TransportConfig {
            mesh_tallies: Vec::new(),
            charging: Default::default(),
            displacement_damage: Default::default(),
            seed: None,
            mode: TransportMode::Forward,
            workflow: WorkflowMode::PureForward,
            n_histories,
            geometry_path: PathBuf::from("mono_slab.mcnp"),
            xs_path: PathBuf::from("data"),
            source_path: PathBuf::from("data"),
            output_path: PathBuf::from("mono_slab.h5"),
            track_output: None,
            forward_source: None,
            source_sampling: HistorySamplingMode::Population,
            weight: WeightConfig::default(),
        };
        let xs = MultigroupXs::for_species(mg, particle)?;
        let mut runner =
            WorkflowRunner::new(config, geometry, Box::new(xs), Some(tables.clone()), bank);
        runner.forward_pencil_beam = Some(PencilBeamSource::new(
            DVec3::new(0.0, 0.0, -5.0),
            DVec3::Z,
            energy_mev,
            1.0,
            particle,
        ));
        runner.particle_type = particle;
        if let Some(opts) = runtime {
            opts.apply_to_runner(&mut runner);
        } else if particle == ParticleType::Electron {
            Mc3dRuntimeOptions::default()
                .unlimited_coupled_secondaries()
                .apply_to_runner(&mut runner);
        }
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let _result = runner.run(&mut rng);
        let det = &runner.detectors.volumetric_detectors[0];
        Ok(volumetric_total_deposition_mev_per_source(det, n_histories, mass).0)
    }

    fn build_shield_si_slab_geometry(
        shield_material: MaterialKind,
        t_shield_cm: f64,
        t_si_cm: f64,
        beam_radius_cm: f64,
    ) -> (Geometry, usize) {
        let surfaces = vec![
            Surface::Pz(0.0),
            Surface::Pz(t_shield_cm),
            Surface::Pz(t_shield_cm + t_si_cm),
            Surface::So(100.0),
        ];
        let si_region_index = 2usize;
        let shield_mid = shield_material.id() as usize;
        let regions = vec![
            Region {
                id: 0,
                name: "beam_gap".into(),
                material_id: 0,
                density: None,
                importance: 1.0,
                is_void: true,
                is_world: false,
                tree: neg(0),
            },
            Region {
                id: 1,
                name: "shield".into(),
                material_id: shield_mid,
                density: None,
                importance: 1.0,
                is_void: false,
                is_world: false,
                tree: RegionNode::Intersection(vec![pos(0), neg(1)]),
            },
            Region {
                id: 2,
                name: "si".into(),
                material_id: MaterialKind::Si.id() as usize,
                density: None,
                importance: 1.0,
                is_void: false,
                is_world: false,
                tree: RegionNode::Intersection(vec![pos(1), neg(2)]),
            },
            Region {
                id: 3,
                name: "downstream".into(),
                material_id: 0,
                density: None,
                importance: 1.0,
                is_void: true,
                is_world: false,
                tree: pos(2),
            },
            Region {
                id: 4,
                name: "world".into(),
                material_id: 0,
                density: None,
                importance: 0.0,
                is_void: false,
                is_world: true,
                tree: pos(3),
            },
        ];
        let _ = beam_radius_cm;
        (
            Geometry::new(surfaces, regions, Vec::new()),
            si_region_index,
        )
    }

    pub fn volumetric_total_deposition_mev_per_source(
        det: &crate::mc3d::detector::VolumetricDetector,
        n_histories: usize,
        mass_kg: f64,
    ) -> (f64, f64) {
        let n = n_histories.max(1) as f64;
        let sum: f64 = det.dose.iter().sum();
        let sum_sq: f64 = det.dose_sq.iter().sum();
        let mean_mev_per_kg = sum / n;
        let var = (sum_sq / n - mean_mev_per_kg * mean_mev_per_kg).max(0.0);
        let se_mev_per_kg = (var / n).sqrt();
        let mean = mean_mev_per_kg * mass_kg;
        let rel_unc = if mean != 0.0 {
            se_mev_per_kg * mass_kg / mean.abs()
        } else {
            f64::NAN
        };
        (mean, rel_unc)
    }

    pub fn run_mono_slab_dose_mev_per_source_with_unc(
        particle: ParticleType,
        energy_mev: f64,
        shield_material: MaterialKind,
        t_shield_cm: f64,
        t_si_cm: f64,
        mg: &MultigroupData,
        tables: &PhysicsTables,
        n_histories: usize,
        seed: u64,
        runtime: Option<&Mc3dRuntimeOptions>,
    ) -> Result<(f64, f64)> {
        let r_beam = 0.25;
        let (geometry, si_region) =
            build_shield_si_slab_geometry(shield_material, t_shield_cm, t_si_cm, r_beam);
        let vol = std::f64::consts::PI * r_beam * r_beam * t_si_cm;
        let mass = vol * MaterialKind::Si.density_g_cm3() / 1.0e3;

        if mg.material(shield_material.id()).is_none() {
            anyhow::bail!(
                "multigroup data missing for shield material {}",
                shield_material
            );
        }
        let al_m = mg
            .material(MaterialKind::Al.id())
            .context("Al multigroup reference layout")?;
        let n_groups = al_m.n_total;
        let mut bank = DetectorBank::new();
        let mut vol_det = VolumetricDetector::new(1, "si_slab", si_region, n_groups);
        vol_det.region_volume = vol;
        vol_det.region_mass = mass;
        bank.volumetric_detectors.push(vol_det);

        let config = TransportConfig {
            mesh_tallies: Vec::new(),
            charging: Default::default(),
            displacement_damage: Default::default(),
            seed: None,
            mode: TransportMode::Forward,
            workflow: WorkflowMode::PureForward,
            n_histories,
            geometry_path: PathBuf::from("mono_slab.mcnp"),
            xs_path: PathBuf::from("data"),
            source_path: PathBuf::from("data"),
            output_path: PathBuf::from("mono_slab.h5"),
            track_output: None,
            forward_source: None,
            source_sampling: HistorySamplingMode::Population,
            weight: WeightConfig::default(),
        };
        let xs = MultigroupXs::for_species(mg, particle)?;
        let mut runner =
            WorkflowRunner::new(config, geometry, Box::new(xs), Some(tables.clone()), bank);
        runner.forward_pencil_beam = Some(PencilBeamSource::new(
            DVec3::new(0.0, 0.0, -5.0),
            DVec3::Z,
            energy_mev,
            1.0,
            particle,
        ));
        runner.particle_type = particle;
        if let Some(opts) = runtime {
            opts.apply_to_runner(&mut runner);
        } else if particle == ParticleType::Electron {
            Mc3dRuntimeOptions::default()
                .unlimited_coupled_secondaries()
                .apply_to_runner(&mut runner);
        }
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let _result = runner.run(&mut rng);
        let det = &runner.detectors.volumetric_detectors[0];
        Ok(volumetric_total_deposition_mev_per_source(
            det,
            n_histories,
            mass,
        ))
    }

    pub fn run_mono_proton_slab_dose_mev_per_source(
        mg: &MultigroupData,
        tables: &PhysicsTables,
        n_histories: usize,
        seed: u64,
    ) -> Result<f64> {
        run_mono_slab_dose_mev_per_source(
            ParticleType::Proton,
            100.0,
            MaterialKind::Al,
            0.01,
            0.10,
            mg,
            tables,
            n_histories,
            seed,
            None,
        )
    }

    pub fn run_mono_proton_sphere_dose_mev_per_source(
        mg: &MultigroupData,
        tables: &PhysicsTables,
        si_radius_cm: f64,
        al_thickness_cm: f64,
        n_histories: usize,
        seed: u64,
    ) -> Result<f64> {
        let (geometry, layout) =
            build_spherical_si_al_geometry(si_radius_cm, al_thickness_cm, 20.0);
        let (vol, mass) = sphere_volume_and_mass(si_radius_cm, MaterialKind::Si.density_g_cm3());

        let al_m = mg
            .material(MaterialKind::Al.id())
            .context("Al multigroup data")?;
        let n_groups = al_m.n_total;
        let mut bank = DetectorBank::new();
        let mut vol_det = VolumetricDetector::new(1, "si_sphere", layout.detector_region, n_groups);
        vol_det.region_volume = vol;
        vol_det.region_mass = mass;
        bank.volumetric_detectors.push(vol_det);

        let config = TransportConfig {
            mesh_tallies: Vec::new(),
            charging: Default::default(),
            displacement_damage: Default::default(),
            seed: None,
            mode: TransportMode::Forward,
            workflow: WorkflowMode::PureForward,
            n_histories,
            geometry_path: PathBuf::from("sphere.mcnp"),
            xs_path: PathBuf::from("data"),
            source_path: PathBuf::from("data"),
            output_path: PathBuf::from("sphere.h5"),
            track_output: None,
            forward_source: None,
            source_sampling: HistorySamplingMode::Population,
            weight: WeightConfig::default(),
        };
        let xs = MultigroupXs::for_species(mg, ParticleType::Proton)?;
        let mut runner =
            WorkflowRunner::new(config, geometry, Box::new(xs), Some(tables.clone()), bank);
        runner.forward_pencil_beam = Some(PencilBeamSource::new(
            DVec3::new(0.0, 0.0, -5.0),
            DVec3::Z,
            100.0,
            1.0,
            ParticleType::Proton,
        ));
        runner.particle_type = ParticleType::Proton;
        let _ = layout;
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let _result = runner.run(&mut rng);
        let det = &runner.detectors.volumetric_detectors[0];
        let sum: f64 = det.dose.iter().sum();
        Ok(sum / n_histories as f64 * mass)
    }

    pub fn run_cluster_spectrum_dose_rad_day(
        fluence: &[crate::io::SpectrumPoint],
        particle: ParticleType,
        mg: &MultigroupData,
        tables: &PhysicsTables,
        data_dir: &Path,
        al_mm: f64,
        n_histories: usize,
        seed: u64,
        runtime: Option<&Mc3dRuntimeOptions>,
    ) -> Result<f64> {
        let si_radius_cm = SiClusterParams::default().sphere_radius_cm;
        let dose = spherical_forward_dose_mm(
            al_mm,
            si_radius_cm,
            fluence,
            particle,
            mg,
            tables,
            data_dir,
            n_histories,
            seed,
            runtime,
            HistorySamplingMode::FixedPerBin,
        )?;
        Ok(dose.dose_rad_day)
    }

    pub fn run_cluster_ap9_dose_rad_day(
        export_dir: &Path,
        mg: &MultigroupData,
        tables: &PhysicsTables,
        data_dir: &Path,
        al_mm: f64,
        n_histories: usize,
        seed: u64,
        runtime: Option<&Mc3dRuntimeOptions>,
    ) -> Result<f64> {
        let fluence_path = export_dir.join("350x350x53.AP9.output_mean_fluenceIntv.txt");
        let fluence = parse_irene_fluence(&fluence_path)?;
        run_cluster_spectrum_dose_rad_day(
            &fluence,
            ParticleType::Proton,
            mg,
            tables,
            data_dir,
            al_mm,
            n_histories,
            seed,
            runtime,
        )
    }

    pub fn run_cluster_ae9_dose_rad_day(
        export_dir: &Path,
        mg: &MultigroupData,
        tables: &PhysicsTables,
        data_dir: &Path,
        al_mm: f64,
        n_histories: usize,
        seed: u64,
        runtime: Option<&Mc3dRuntimeOptions>,
    ) -> Result<f64> {
        let fluence_path = export_dir.join("350x350x53.AE9.output_mean_fluenceIntv.txt");
        let fluence = parse_irene_fluence(&fluence_path)?;
        run_cluster_spectrum_dose_rad_day(
            &fluence,
            ParticleType::Electron,
            mg,
            tables,
            data_dir,
            al_mm,
            n_histories,
            seed,
            runtime,
        )
    }

    pub fn parse_photon_exterior_spectrum(path: &Path) -> Result<Vec<crate::io::SpectrumPoint>> {
        let text =
            std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
        let mut points = Vec::new();
        for line in text.lines() {
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let mut cols = line.split_whitespace();
            let energy_mev: f64 = cols
                .next()
                .context("photon spectrum row missing energy")?
                .parse()
                .context("invalid photon spectrum energy")?;
            let value: f64 = cols
                .next()
                .context("photon spectrum row missing fluence")?
                .parse()
                .context("invalid photon spectrum fluence")?;
            if energy_mev > 0.0 && value > 0.0 {
                points.push(crate::io::SpectrumPoint { energy_mev, value });
            }
        }
        anyhow::ensure!(
            points.len() >= 2,
            "photon exterior spectrum needs at least two bins in {}",
            path.display()
        );
        Ok(points)
    }

    pub fn run_cluster_photon_dose_rad_day(
        examples_phits_fwd: &Path,
        mg: &MultigroupData,
        tables: &PhysicsTables,
        data_dir: &Path,
        al_mm: f64,
        n_histories: usize,
        seed: u64,
        runtime: Option<&Mc3dRuntimeOptions>,
    ) -> Result<f64> {
        let fluence_path = examples_phits_fwd.join("photon_exterior_spectrum.tsv");
        let fluence = parse_photon_exterior_spectrum(&fluence_path)?;
        run_cluster_spectrum_dose_rad_day(
            &fluence,
            ParticleType::Photon,
            mg,
            tables,
            data_dir,
            al_mm,
            n_histories,
            seed,
            runtime,
        )
    }

    pub fn run_cluster_hi_dose_rad_day(
        spectrum_dir: &Path,
        mg: &MultigroupData,
        tables: &PhysicsTables,
        data_dir: &Path,
        al_mm: f64,
        n_histories: usize,
        seed: u64,
        checkpoint_dir: Option<&Path>,
        runtime: Option<&Mc3dRuntimeOptions>,
    ) -> Result<f64> {
        let boundary_path = spectrum_dir.join(BOUNDARY_SPECTRUM);
        let boundary = parse_oltaris_hi_flux(&boundary_path)?;
        let specs: Vec<_> = boundary_source_spectra(&boundary)
            .into_iter()
            .filter(|spec| !matches!(spec.particle, ParticleKind::Photon | ParticleKind::Electron))
            .collect();
        anyhow::ensure!(
            !specs.is_empty(),
            "OLTARIS boundary has no supported heavy-ion species"
        );

        let integrals: Vec<f64> = specs
            .iter()
            .map(|spec| integrate_oltaris_flux(&spec.points))
            .collect();
        let total: f64 = integrals.iter().sum();
        anyhow::ensure!(total > 0.0, "OLTARIS heavy-ion integrals sum to zero");

        let checkpoint_path = checkpoint_dir.map(|d| d.join("cluster_hi_species.csv"));
        let per_spec_floor = if n_histories < 10_000 {
            (n_histories / specs.len().max(1)).max(50)
        } else {
            (n_histories / specs.len().max(1)).max(500)
        };

        let mut dose_weighted = 0.0;
        for (spec, integral) in specs.iter().zip(integrals) {
            if integral <= 0.0 {
                continue;
            }
            let n_spec = ((n_histories as f64) * integral / total)
                .round()
                .max(per_spec_floor as f64) as usize;
            let species_runtime = runtime.map(|base| {
                let mut opts = base.clone();
                if let Some(ref dir) = base.tally_checkpoint_dir {
                    opts.tally_checkpoint_dir =
                        Some(dir.join(spec.oltaris_name.replace(['/', ' '], "_")));
                }
                opts
            });
            let dose = run_cluster_spectrum_dose_rad_day(
                &spec.points,
                spec.particle,
                mg,
                tables,
                data_dir,
                al_mm,
                n_spec,
                seed.wrapping_add(spec.oltaris_name.len() as u64),
                species_runtime.as_ref(),
            )?;
            if let Some(ref path) = checkpoint_path {
                append_cluster_hi_species_row(
                    path,
                    al_mm,
                    &spec.oltaris_name,
                    &spec.particle.to_string(),
                    n_spec,
                    dose,
                )?;
            }
            dose_weighted += integral * dose;
        }
        Ok(dose_weighted / total)
    }

    pub fn phits_deposit_to_dose_rad_day(mev_per_source: f64, si_mass_kg: f64) -> f64 {
        if si_mass_kg <= 0.0 {
            return 0.0;
        }
        let mev_per_kg = mev_per_source / si_mass_kg;
        mev_per_kg * MEV_TO_J * J_PER_KG_TO_RAD
    }

    /// Match ``gen_cluster_decks.py::maxcas_for_depth_mm``.
    pub fn cluster_n_histories(al_mm: f64) -> usize {
        if al_mm >= 100.0 {
            500_000
        } else if al_mm >= 50.0 {
            200_000
        } else if al_mm >= 10.0 {
            100_000
        } else if al_mm >= 1.0 {
            50_000
        } else {
            20_000
        }
    }

    pub fn default_cluster_si_volume_and_mass() -> (f64, f64) {
        let cluster = SiClusterParams::default();
        let (one_vol, one_mass) =
            sphere_volume_and_mass(cluster.sphere_radius_cm, MaterialKind::Si.density_g_cm3());
        let n = cluster.lattice_n.pow(3) as f64;
        (one_vol * n, one_mass * n)
    }
}

#[cfg(feature = "geometry_3d")]
pub use srtc::run_mono_slab_dose_mev_per_source;
#[cfg(feature = "geometry_3d")]
pub use srtc::run_mono_slab_dose_mev_per_source_with_unc;

#[cfg(feature = "geometry_3d")]
use crate::mc3d::forward_source::HemisphereDistribution;
#[cfg(feature = "geometry_3d")]
use crate::mc3d::ParticleType;
#[cfg(feature = "geometry_3d")]
use srtc::*;

pub fn compare_phits(
    examples_phits_fwd: &Path,
    output: &Path,
    phits_sh: &Path,
    mg_data_dir: &Path,
    data_dir: &Path,
    export_dir: &Path,
    run_phits: bool,
    run_srtc: bool,
    srtc_only: bool,
    case_filter: Option<&[String]>,
    seed: u64,
    jobs: usize,
    mc_histories: Option<usize>,
    runtime: &PhitsMc3dRuntime,
) -> Result<()> {
    #[cfg(not(feature = "geometry_3d"))]
    let _ = (mg_data_dir, data_dir, run_srtc, seed, mc_histories, runtime);

    let cases = load_manifest(examples_phits_fwd)?;
    std::fs::create_dir_all(output)?;
    std::fs::copy(
        examples_phits_fwd.join("manifest.toml"),
        output.join("manifest.toml"),
    )
    .ok();

    let mut selected: Vec<PhitsCase> = cases
        .into_iter()
        .filter(|case| {
            case_filter
                .map(|filter| filter.iter().any(|id| id == &case.id))
                .unwrap_or(true)
        })
        .collect();
    anyhow::ensure!(!selected.is_empty(), "no manifest cases matched the filter");

    if run_phits {
        run_phits_cases_parallel(phits_sh, examples_phits_fwd, output, &selected, jobs)?;
    } else if !srtc_only {
        selected.retain(|case| {
            output
                .join("phits_runs")
                .join(&case.id)
                .join("phits.out")
                .is_file()
        });
        anyhow::ensure!(
            !selected.is_empty(),
            "no cases with PHITS outputs (import queue runs, use --srtc-only, or drop --skip-phits)"
        );
        eprintln!(
            "Comparing {} manifest case(s) with existing PHITS outputs",
            selected.len()
        );
    } else {
        eprintln!(
            "Running SRTC only for {} manifest case(s) (PHITS column omitted)",
            selected.len()
        );
    }

    #[cfg(feature = "geometry_3d")]
    let (mg, tables) = if run_srtc {
        (
            Some(crate::adjoint::MultigroupData::load(mg_data_dir)?),
            Some(crate::physics::PhysicsTables::load(data_dir)?),
        )
    } else {
        (None, None)
    };

    let checkpoint_csv = init_compare_checkpoint(output)?;
    let mut rows = Vec::new();

    for case in &selected {
        let n_before = rows.len();
        let case_out = output.join("phits_runs").join(&case.id);
        archive_case_inputs(examples_phits_fwd, export_dir, case, &case_out)?;

        let log_path = case_out.join("phits.out");
        if !srtc_only && !log_path.is_file() {
            bail!(
                "missing {} (run with --run-phits or populate tests/comparisons/phits/compare/phits_runs/{})",
                log_path.display(),
                case.id
            );
        }
        let log = if log_path.is_file() {
            parse_phits_log(&log_path)?
        } else {
            PhitsLogSummary::default()
        };

        match case.srtc_kind.as_str() {
            "transport_pencil" => {
                let phits_val = log.leak_weight_per_source.unwrap_or(0.0);
                #[cfg(feature = "geometry_3d")]
                let srtc_val = if run_srtc {
                    run_pencil_void_flux()? / 500.0
                } else {
                    f64::NAN
                };
                #[cfg(not(feature = "geometry_3d"))]
                let srtc_val = f64::NAN;
                rows.push(row(
                    case,
                    "leak_weight_per_source",
                    phits_val,
                    "exit_flux_per_history",
                    srtc_val,
                    "Target totfact=2.5; SRTC photon zero-XS vs PHITS proton void",
                ));
            }
            "transport_planar_isotropic" => {
                let phits_val = log.leaked_particles.unwrap_or(0.0);
                #[cfg(feature = "geometry_3d")]
                let srtc_val = if run_srtc {
                    run_planar_exit_flux(HemisphereDistribution::Isotropic, 2002)?
                } else {
                    f64::NAN
                };
                #[cfg(not(feature = "geometry_3d"))]
                let srtc_val = f64::NAN;
                rows.push(row(
                    case,
                    "leaked_primaries",
                    phits_val,
                    "exit_flux_sum",
                    srtc_val,
                    "Total exit current at z=1 void face",
                ));
                let cos_bins = parse_cross_exit_cos_bins(&case_out.join("cross_exit_cos.out"))?;
                if !cos_bins.is_empty() {
                    #[cfg(feature = "geometry_3d")]
                    let phits_ang = srtc::angular_distribution_max_rel_err(
                        &cos_bins,
                        HemisphereDistribution::Isotropic,
                    );
                    #[cfg(not(feature = "geometry_3d"))]
                    let phits_ang = f64::NAN;
                    #[cfg(feature = "geometry_3d")]
                    let srtc_ang = if run_srtc {
                        srtc::run_planar_angular_max_rel_err(
                            HemisphereDistribution::Isotropic,
                            2002,
                        )?
                    } else {
                        f64::NAN
                    };
                    #[cfg(not(feature = "geometry_3d"))]
                    let srtc_ang = f64::NAN;
                    rows.push(row(
                        case,
                        "angular_max_rel_err",
                        phits_ang,
                        "angular_max_rel_err",
                        srtc_ang,
                        "10 cos bins on exit face; expect ~0.08 isotropic MC tolerance",
                    ));
                }
            }
            "transport_planar_cosine" => {
                let phits_val = log.leaked_particles.unwrap_or(0.0);
                #[cfg(feature = "geometry_3d")]
                let srtc_val = if run_srtc {
                    run_planar_exit_flux(HemisphereDistribution::Cosine, 1001)?
                } else {
                    f64::NAN
                };
                #[cfg(not(feature = "geometry_3d"))]
                let srtc_val = f64::NAN;
                rows.push(row(
                    case,
                    "leaked_primaries",
                    phits_val,
                    "exit_flux_sum",
                    srtc_val,
                    "PHITS dom=-1 Lambert cosine; SRTC Lambert hemisphere",
                ));
                let cos_bins = parse_cross_exit_cos_bins(&case_out.join("cross_exit_cos.out"))?;
                if !cos_bins.is_empty() {
                    #[cfg(feature = "geometry_3d")]
                    let phits_ang = srtc::angular_distribution_max_rel_err(
                        &cos_bins,
                        HemisphereDistribution::Cosine,
                    );
                    #[cfg(not(feature = "geometry_3d"))]
                    let phits_ang = f64::NAN;
                    #[cfg(feature = "geometry_3d")]
                    let srtc_ang = if run_srtc {
                        srtc::run_planar_angular_max_rel_err(HemisphereDistribution::Cosine, 1001)?
                    } else {
                        f64::NAN
                    };
                    #[cfg(not(feature = "geometry_3d"))]
                    let srtc_ang = f64::NAN;
                    rows.push(row(
                        case,
                        "angular_max_rel_err",
                        phits_ang,
                        "angular_max_rel_err",
                        srtc_ang,
                        "10 cos bins; expect ~0.12 cosine MC tolerance",
                    ));
                }
            }
            "dose_slab" | "dose_sphere" => {
                let deposit_path = case_out.join("deposit_si.out");
                let dose_mev_cm3 = parse_deposit_reg(&deposit_path)?.unwrap_or(0.0);
                let vol = parse_deposit_volume_cm3(&deposit_path)?.unwrap_or(1.0);
                let phits_mev = dose_mev_cm3 * vol;

                #[cfg(feature = "geometry_3d")]
                let srtc_mev = if run_srtc {
                    let mg = mg.as_ref().unwrap();
                    let tables = tables.as_ref().unwrap();
                    let n_hist = 20_000usize;
                    if case.srtc_kind == "dose_slab" {
                        run_mono_proton_slab_dose_mev_per_source(mg, tables, n_hist, seed)?
                    } else {
                        let al_mm = case.al_mm.unwrap_or(0.1);
                        let al_cm = al_mm / 10.0;
                        run_mono_proton_sphere_dose_mev_per_source(
                            mg,
                            tables,
                            0.001,
                            al_cm,
                            n_hist,
                            seed.wrapping_add((al_mm * 1000.0) as u64),
                        )?
                    }
                } else {
                    f64::NAN
                };
                #[cfg(not(feature = "geometry_3d"))]
                let srtc_mev = f64::NAN;

                rows.push(row(
                    case,
                    "total_deposition_MeV_per_source",
                    phits_mev,
                    "total_deposition_MeV_per_source",
                    srtc_mev,
                    "JENDL-5 continuous (PHITS) vs multigroup SRTC; geometry may differ (cluster vs sphere)",
                ));
            }
            "dose_slab_electron" | "dose_slab_photon" => {
                let deposit_path = case_out.join("deposit_si.out");
                let dose_mev_cm3 = parse_deposit_reg(&deposit_path)?.unwrap_or(0.0);
                let vol = parse_deposit_volume_cm3(&deposit_path)?.unwrap_or(1.0);
                let phits_mev = dose_mev_cm3 * vol;
                #[cfg(feature = "geometry_3d")]
                let t_al = 1.0 / 2.70;
                #[cfg(feature = "geometry_3d")]
                let particle = if case.srtc_kind == "dose_slab_electron" {
                    ParticleType::Electron
                } else {
                    ParticleType::Photon
                };
                #[cfg(feature = "geometry_3d")]
                let srtc_mev = if run_srtc {
                    let mg = mg.as_ref().unwrap();
                    let tables = tables.as_ref().unwrap();
                    let runtime = crate::mc3d::run_options::Mc3dRuntimeOptions::default()
                        .unlimited_coupled_secondaries();
                    srtc::run_mono_slab_dose_mev_per_source(
                        particle,
                        1.0,
                        crate::physics::MaterialKind::Al,
                        t_al,
                        0.10,
                        mg,
                        tables,
                        20_000,
                        seed,
                        Some(&runtime),
                    )?
                } else {
                    f64::NAN
                };
                #[cfg(not(feature = "geometry_3d"))]
                let srtc_mev = f64::NAN;
                rows.push(row(
                    case,
                    "total_deposition_MeV_per_source",
                    phits_mev,
                    "total_deposition_MeV_per_source",
                    srtc_mev,
                    "1 MeV lepton through 1 g/cm² Al; mc3d multigroup forward",
                ));
            }
            "dose_cluster_mono_proton" => {
                #[cfg(feature = "geometry_3d")]
                let phits_mev = {
                    let deposit_path = case_out.join("deposit_si.out");
                    let dose_rows = parse_deposit_reg_all(&deposit_path)?;
                    let dose_mev_cm3: f64 = dose_rows.iter().sum();
                    let (total_vol, _si_mass_kg) = default_cluster_si_volume_and_mass();
                    dose_mev_cm3 * total_vol
                };
                #[cfg(not(feature = "geometry_3d"))]
                let phits_mev = 0.0;
                rows.push(row(
                    case,
                    "total_deposition_MeV_per_source",
                    phits_mev,
                    "total_deposition_MeV_per_source",
                    f64::NAN,
                    "100 MeV pencil through 5³ Si cluster; SRTC exterior-void geometry pending",
                ));
            }
            kind @ ("dose_cluster_ap9"
            | "dose_cluster_ae9"
            | "dose_cluster_photon"
            | "dose_cluster_hi") => {
                #[cfg(feature = "geometry_3d")]
                let phits_rad = if srtc_only {
                    f64::NAN
                } else {
                    let deposit_path = case_out.join("deposit_si.out");
                    let dose_rows = parse_deposit_reg_all(&deposit_path)?;
                    let dose_mev_cm3: f64 = dose_rows.iter().sum();
                    let (total_vol, si_mass_kg) = default_cluster_si_volume_and_mass();
                    let phits_mev = dose_mev_cm3 * total_vol;
                    phits_deposit_to_dose_rad_day(phits_mev, si_mass_kg)
                };
                #[cfg(not(feature = "geometry_3d"))]
                let phits_rad = f64::NAN;

                #[cfg(feature = "geometry_3d")]
                let oltaris_dir = export_dir
                    .parent()
                    .unwrap_or(export_dir)
                    .join("oltaris_bon2020_hi/spectrums");

                #[cfg(feature = "geometry_3d")]
                let srtc_rad = if run_srtc {
                    let mg = mg.as_ref().unwrap();
                    let tables = tables.as_ref().unwrap();
                    let al_mm = case.al_mm.unwrap_or(0.1);
                    let n_hist = mc_histories.unwrap_or_else(|| cluster_n_histories(al_mm));
                    let case_seed = seed.wrapping_add((al_mm * 1000.0) as u64);
                    let case_runtime = mc3d_runtime_for_case(runtime, &case_out);
                    let runtime_ref = Some(&case_runtime);
                    match kind {
                        "dose_cluster_ap9" => run_cluster_ap9_dose_rad_day(
                            export_dir,
                            mg,
                            tables,
                            data_dir,
                            al_mm,
                            n_hist,
                            case_seed,
                            runtime_ref,
                        )?,
                        "dose_cluster_ae9" => run_cluster_ae9_dose_rad_day(
                            export_dir,
                            mg,
                            tables,
                            data_dir,
                            al_mm,
                            n_hist,
                            case_seed,
                            runtime_ref,
                        )?,
                        "dose_cluster_photon" => run_cluster_photon_dose_rad_day(
                            examples_phits_fwd,
                            mg,
                            tables,
                            data_dir,
                            al_mm,
                            n_hist,
                            case_seed,
                            runtime_ref,
                        )?,
                        "dose_cluster_hi" => run_cluster_hi_dose_rad_day(
                            &oltaris_dir,
                            mg,
                            tables,
                            data_dir,
                            al_mm,
                            n_hist,
                            case_seed,
                            Some(&case_out),
                            runtime_ref,
                        )?,
                        _ => unreachable!(),
                    }
                } else {
                    f64::NAN
                };
                #[cfg(not(feature = "geometry_3d"))]
                let srtc_rad = f64::NAN;

                let notes = match kind {
                    "dose_cluster_ap9" => {
                        "IRENE AP9 proton; negs=1; part=all; totfact=(ΣJ²/ΣJ)²×C_ext"
                    }
                    "dose_cluster_ae9" => {
                        "IRENE AE9 electron; negs=2 EGS secondaries; part=all dose tally"
                    }
                    "dose_cluster_photon" => {
                        "Representative exterior photon spectrum; negs=2; part=all (primary+secondary)"
                    }
                    "dose_cluster_hi" => {
                        "OLTARIS sampled HI multi-source; SRTC=flux-weighted per-species 3D forward"
                    }
                    _ => "",
                };

                rows.push(row(
                    case,
                    "dose_rad_day",
                    phits_rad,
                    "dose_rad_day",
                    srtc_rad,
                    notes,
                ));
            }
            "sphere_exit_void" | "sphere_exit_al_electron" => {
                #[cfg(feature = "geometry_3d")]
                {
                    use crate::mc3d::ParticleType;
                    use crate::validation::sphere_exit_spectrum_compare::{
                        phits_escape_fraction, srtc_escape_fraction, DEFAULT_PHITS_MAXCAS,
                    };
                    let radius = 1.0_f64;
                    let rustino = case.srtc_kind == "sphere_exit_void";
                    let (energy, primary) = if rustino {
                        (100.0, ParticleType::Proton)
                    } else {
                        (5.0, ParticleType::Electron)
                    };
                    let phits_maxcas = DEFAULT_PHITS_MAXCAS;
                    let phits_esc = phits_escape_fraction(&case_out, phits_maxcas, radius)?;
                    let srtc_esc = if run_srtc {
                        if let (Some(ref mg), Some(ref tables)) = (&mg, &tables) {
                            srtc_escape_fraction(
                                radius,
                                rustino,
                                energy,
                                primary,
                                5_000,
                                seed,
                                mg,
                                tables,
                                false,
                                crate::physics::MaterialKind::Al,
                            )?
                        } else {
                            f64::NAN
                        }
                    } else {
                        f64::NAN
                    };
                    rows.push(row(
                        case,
                        "escape_fraction",
                        phits_esc,
                        "escape_fraction",
                        srtc_esc,
                        "Isotropic point at sphere center; escape current ≈1 [/src]; flux = J/(4πr²)",
                    ));
                }
                #[cfg(not(feature = "geometry_3d"))]
                {
                    bail!(
                        "compare-phits case {} requires --features geometry_3d",
                        case.id
                    );
                }
            }
            other => bail!("unknown srtc_kind {other} in {}", case.id),
        }
        if rows.len() > n_before {
            append_compare_checkpoint(&checkpoint_csv, &rows[rows.len() - 1])?;
        }
    }

    write_outputs(output, &rows)?;
    print_table(&rows);
    Ok(())
}

fn row(
    case: &PhitsCase,
    phits_metric: &str,
    phits_value: f64,
    srtc_metric: &str,
    srtc_value: f64,
    notes: &str,
) -> CompareRow {
    let rel = if srtc_value.is_finite() && srtc_value.abs() > 0.0 {
        100.0 * (phits_value - srtc_value) / srtc_value
    } else {
        f64::NAN
    };
    CompareRow {
        case_id: case.id.clone(),
        category: case.category.clone(),
        description: case.description.clone(),
        phits_metric: phits_metric.to_string(),
        phits_value,
        srtc_metric: srtc_metric.to_string(),
        srtc_value,
        rel_diff_pct: rel,
        notes: notes.to_string(),
    }
}

const COMPARE_CSV_HEADER: &str =
    "case_id,category,description,phits_metric,phits_value,srtc_metric,srtc_value,rel_diff_pct,notes";

fn write_compare_csv(csv_path: &Path, rows: &[CompareRow]) -> Result<()> {
    let mut wtr = crate::provenance::csv_writer(csv_path)?;
    for r in rows {
        write_compare_row_record(&mut wtr, r)?;
    }
    wtr.flush()?;
    Ok(())
}

fn write_compare_row_record<W: std::io::Write>(
    wtr: &mut csv::Writer<W>,
    r: &CompareRow,
) -> Result<()> {
    wtr.write_record([
        &r.case_id,
        &r.category,
        &r.description,
        &r.phits_metric,
        &format!("{:.6e}", r.phits_value),
        &r.srtc_metric,
        &format!("{:.6e}", r.srtc_value),
        &format!("{:.4}", r.rel_diff_pct),
        &r.notes,
    ])?;
    Ok(())
}

/// Initialize (truncate) the compare CSV and write the header row.
fn init_compare_checkpoint(output: &Path) -> Result<PathBuf> {
    let csv_path = output.join("phits_compare.csv");
    std::fs::write(
        &csv_path,
        format!(
            "{}\n{COMPARE_CSV_HEADER}\n",
            crate::provenance::provenance_comment()
        ),
    )?;
    Ok(csv_path)
}

/// Append one compare row so partial runs survive OOM or interruption.
fn append_compare_checkpoint(csv_path: &Path, r: &CompareRow) -> Result<()> {
    use std::io::Write;
    let mut file = std::fs::OpenOptions::new().append(true).open(csv_path)?;
    let mut buf = Vec::new();
    {
        let mut wtr = csv::Writer::from_writer(&mut buf);
        write_compare_row_record(&mut wtr, r)?;
        wtr.flush()?;
    }
    file.write_all(&buf)?;
    file.flush()?;
    Ok(())
}

#[cfg(feature = "geometry_3d")]
fn append_cluster_hi_species_row(
    path: &Path,
    al_mm: f64,
    species: &str,
    particle_label: &str,
    n_histories: usize,
    dose_rad_day: f64,
) -> Result<()> {
    use std::io::Write;
    let new_file = !path.is_file();
    let mut file = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(path)?;
    if new_file {
        writeln!(file, "al_mm,species,particle,n_histories,dose_rad_day")?;
    }
    writeln!(
        file,
        "{al_mm},{species},{particle_label},{n_histories},{dose_rad_day:.6e}"
    )?;
    file.flush()?;
    Ok(())
}

fn write_outputs(output: &Path, rows: &[CompareRow]) -> Result<()> {
    let csv_path = output.join("phits_compare.csv");
    write_compare_csv(&csv_path, rows)?;

    let md_path = output.join("phits_compare.md");
    let mut md = String::new();
    writeln!(md, "# PHITS vs SRTC forward comparison\n")?;
    writeln!(md, "| Case | PHITS | SRTC | Rel diff % | Notes |")?;
    writeln!(md, "|------|-------|------|------------|-------|")?;
    for r in rows {
        writeln!(
            md,
            "| {} | {:.4e} ({}) | {:.4e} ({}) | {:.2} | {} |",
            r.case_id,
            r.phits_value,
            r.phits_metric,
            r.srtc_value,
            r.srtc_metric,
            r.rel_diff_pct,
            r.notes
        )?;
    }
    std::fs::write(&md_path, crate::provenance::stamp(&md_path, &md))?;
    eprintln!("Wrote {} and {}", csv_path.display(), md_path.display());
    Ok(())
}

fn print_table(rows: &[CompareRow]) {
    println!("\n=== PHITS vs SRTC ===");
    for r in rows {
        println!(
            "{:24} PHITS {:12.4e}  SRTC {:12.4e}  rel {:>8.2}%",
            r.case_id, r.phits_value, r.srtc_value, r.rel_diff_pct
        );
    }
}
