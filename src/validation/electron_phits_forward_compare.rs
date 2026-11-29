//! 5 MeV electron pencil-beam Al thickness sweep: PHITS slab decks vs SRTC mc3d forward.
//!
//! PHITS decks are generated via [`tests/phits_fwd/phits_slab_gen.py`] (slab geometry matching
//! SRTC `run_mono_slab_dose_mev_per_source`). SRTC runs use unlimited coupled secondaries for
//! bremsstrahlung photon production.

use anyhow::{bail, Context, Result};
use rayon::prelude::*;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;

use crate::adjoint::MultigroupData;
use crate::mc3d::run_options::Mc3dRuntimeOptions;
use crate::mc3d::ParticleType;
use crate::parallel::resolve_jobs;
use crate::physics::{MaterialKind, PhysicsTables};
use crate::validation::phits_compare::{
    parse_deposit_reg, parse_deposit_reg_rel_err, parse_deposit_volume_cm3, run_phits_deck,
};

pub const DEFAULT_ENERGY_MEV: f64 = 5.0;
pub const DEFAULT_THICKNESSES_MM: &[f64] = &[0.1, 1.0, 3.0, 10.0, 20.0, 37.0];
const SI_DETECTOR_CM: f64 = 0.1;

#[derive(Debug, Clone)]
pub struct ElectronPhitsForwardRow {
    pub case_id: String,
    pub al_mm: f64,
    pub phits_maxcas: usize,
    pub srtc_histories: usize,
    pub phits_mev_per_source: f64,
    pub phits_rel_unc: f64,
    pub srtc_mev_per_source: f64,
    pub srtc_rel_unc: f64,
    pub rel_diff_pct: f64,
}

fn thickness_tag_mm(al_mm: f64) -> String {
    if (al_mm - al_mm.round()).abs() < 1e-6 && al_mm >= 1.0 {
        format!("{:.0}", al_mm)
    } else {
        format!("{:.1}", al_mm).replace('.', "p")
    }
}

pub fn case_id(energy_mev: f64, al_mm: f64) -> String {
    format!(
        "electron_{}mev_al_{}mm",
        energy_mev,
        thickness_tag_mm(al_mm)
    )
}

/// Default SRTC primary histories per thickness (PHITS uses higher `maxcas` separately).
pub const DEFAULT_SRTC_HISTORIES: usize = 5_000;

pub fn phits_maxcas_for_thickness(al_mm: f64) -> usize {
    if al_mm >= 20.0 {
        100_000
    } else if al_mm >= 10.0 {
        50_000
    } else if al_mm >= 1.0 {
        50_000
    } else {
        20_000
    }
}

pub fn srtc_histories_for_thickness(_al_mm: f64, override_histories: Option<usize>) -> usize {
    override_histories.unwrap_or(DEFAULT_SRTC_HISTORIES)
}

#[allow(unused_variables)]
pub fn n_histories_for_thickness(al_mm: f64) -> usize {
    phits_maxcas_for_thickness(al_mm)
}

fn generate_phits_deck(
    phits_fwd: &Path,
    energy_mev: f64,
    al_mm: f64,
    deck_path: &Path,
    maxcas: usize,
) -> Result<()> {
    let script = phits_fwd.join("phits_slab_gen.py");
    if !script.is_file() {
        bail!("missing PHITS deck generator {}", script.display());
    }
    if let Some(parent) = deck_path.parent() {
        std::fs::create_dir_all(parent)?;
    }
    let status = Command::new("python3")
        .arg(&script)
        .arg("--energy-mev")
        .arg(format!("{energy_mev}"))
        .arg("--thickness-mm")
        .arg(format!("{al_mm}"))
        .arg("--maxcas")
        .arg(maxcas.to_string())
        .arg("--out")
        .arg(deck_path)
        .status()
        .with_context(|| format!("generating PHITS deck {}", deck_path.display()))?;
    if !status.success() {
        bail!(
            "phits_slab_gen.py failed for {} mm Al (exit {status:?})",
            al_mm
        );
    }
    Ok(())
}

fn phits_mev_per_source(case_out: &Path) -> Result<(f64, f64)> {
    let deposit_path = case_out.join("deposit_si.out");
    let dose_mev_cm3 = parse_deposit_reg(&deposit_path)?.unwrap_or(0.0);
    let vol = parse_deposit_volume_cm3(&deposit_path)?.unwrap_or(1.0);
    let rel_unc = parse_deposit_reg_rel_err(&deposit_path)?.unwrap_or(f64::NAN);
    Ok((dose_mev_cm3 * vol, rel_unc))
}

fn rel_diff_pct(computed: f64, reference: f64) -> f64 {
    if computed.is_finite() && reference.is_finite() && reference != 0.0 {
        100.0 * (computed - reference) / reference
    } else {
        f64::NAN
    }
}

struct SweepCase {
    al_mm: f64,
    phits_maxcas: usize,
    srtc_histories: usize,
    deck_path: PathBuf,
    case_out: PathBuf,
}

#[cfg(feature = "geometry_3d")]
fn run_srtc_case(
    al_mm: f64,
    energy_mev: f64,
    n_histories: usize,
    seed: u64,
    mg: &MultigroupData,
    tables: &PhysicsTables,
) -> Result<(f64, f64)> {
    let t_al_cm = al_mm / 10.0;
    let runtime = Mc3dRuntimeOptions::default().unlimited_coupled_secondaries();
    crate::validation::phits_compare::run_mono_slab_dose_mev_per_source_with_unc(
        ParticleType::Electron,
        energy_mev,
        MaterialKind::Al,
        t_al_cm,
        SI_DETECTOR_CM,
        mg,
        tables,
        n_histories,
        seed,
        Some(&runtime),
    )
}

pub fn compare_electron_phits_forward(
    phits_fwd: &Path,
    output: &Path,
    phits_sh: &Path,
    mg_data_dir: &Path,
    data_dir: &Path,
    energy_mev: f64,
    thicknesses_mm: &[f64],
    seed: u64,
    jobs: usize,
    srtc_histories: Option<usize>,
    skip_phits: bool,
    skip_srtc: bool,
) -> Result<Vec<ElectronPhitsForwardRow>> {
    anyhow::ensure!(
        !thicknesses_mm.is_empty(),
        "thickness list must not be empty"
    );
    std::fs::create_dir_all(output)?;

    let decks_dir = output.join("decks");
    std::fs::create_dir_all(&decks_dir)?;

    let cases: Vec<SweepCase> = thicknesses_mm
        .iter()
        .map(|&al_mm| {
            let id = case_id(energy_mev, al_mm);
            let phits_maxcas = phits_maxcas_for_thickness(al_mm);
            let srtc_histories = srtc_histories_for_thickness(al_mm, srtc_histories);
            SweepCase {
                al_mm,
                phits_maxcas,
                srtc_histories,
                deck_path: decks_dir.join(format!("{id}.inp")),
                case_out: output.join("phits_runs").join(&id),
            }
        })
        .collect();

    for case in &cases {
        generate_phits_deck(
            phits_fwd,
            energy_mev,
            case.al_mm,
            &case.deck_path,
            case.phits_maxcas,
        )?;
    }

    if !skip_phits {
        let phits_workers = resolve_jobs(Some(jobs), cases.len());
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(phits_workers)
            .build()
            .context("building rayon thread pool for PHITS electron sweep")?;
        eprintln!(
            "Running {} PHITS electron slab case(s) with {} worker thread(s)",
            cases.len(),
            phits_workers
        );
        pool.install(|| {
            cases.par_iter().try_for_each(|case| {
                if case.case_out.exists() {
                    std::fs::remove_dir_all(&case.case_out)?;
                }
                eprintln!("PHITS start: {}", case_id(energy_mev, case.al_mm));
                run_phits_deck(phits_sh, &case.deck_path, &case.case_out)?;
                eprintln!("PHITS done:  {}", case_id(energy_mev, case.al_mm));
                Ok::<(), anyhow::Error>(())
            })
        })?;
    } else {
        for case in &cases {
            let deposit = case.case_out.join("deposit_si.out");
            if !deposit.is_file() {
                bail!(
                    "missing {} (run PHITS first or drop --skip-phits)",
                    deposit.display()
                );
            }
        }
    }

    #[cfg(feature = "geometry_3d")]
    let mg_tables = if !skip_srtc {
        Some((
            MultigroupData::load(mg_data_dir)?,
            PhysicsTables::load(data_dir)?,
        ))
    } else {
        None
    };

    #[cfg(not(feature = "geometry_3d"))]
    if !skip_srtc {
        bail!("compare-electron-phits-forward requires geometry_3d feature for SRTC runs");
    }

    let worker_count = resolve_jobs(Some(jobs), cases.len());
    if !skip_srtc {
        eprintln!(
            "Running {} SRTC electron slab case(s) with {} worker thread(s)",
            cases.len(),
            worker_count
        );
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(worker_count)
        .build()
        .context("building rayon thread pool for electron forward compare")?;

    let mut rows: Vec<ElectronPhitsForwardRow> = pool.install(|| {
        cases
            .par_iter()
            .map(|case| {
                let id = case_id(energy_mev, case.al_mm);
                let (phits_mev, phits_rel_unc) = phits_mev_per_source(&case.case_out)?;

                #[cfg(feature = "geometry_3d")]
                let (srtc_mev, srtc_rel_unc) = if let Some((ref mg, ref tables)) = mg_tables {
                    let case_seed = seed.wrapping_add((case.al_mm * 1000.0) as u64);
                    eprintln!("SRTC start: {id}");
                    let result = run_srtc_case(
                        case.al_mm,
                        energy_mev,
                        case.srtc_histories,
                        case_seed,
                        mg,
                        tables,
                    )?;
                    eprintln!("SRTC done:  {id}");
                    result
                } else {
                    (f64::NAN, f64::NAN)
                };
                #[cfg(not(feature = "geometry_3d"))]
                let (srtc_mev, srtc_rel_unc) = (f64::NAN, f64::NAN);

                Ok(ElectronPhitsForwardRow {
                    case_id: id,
                    al_mm: case.al_mm,
                    phits_maxcas: case.phits_maxcas,
                    srtc_histories: case.srtc_histories,
                    phits_mev_per_source: phits_mev,
                    phits_rel_unc,
                    srtc_mev_per_source: srtc_mev,
                    srtc_rel_unc,
                    rel_diff_pct: rel_diff_pct(srtc_mev, phits_mev),
                })
            })
            .collect::<Result<Vec<_>>>()
    })?;

    rows.sort_by(|a, b| {
        a.al_mm
            .partial_cmp(&b.al_mm)
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    write_outputs(output, energy_mev, &rows)?;
    Ok(rows)
}

const CSV_HEADER: &str = "case_id,al_mm,phits_maxcas,srtc_histories,phits_MeV_per_source,phits_rel_unc,srtc_MeV_per_source,srtc_rel_unc,rel_diff_pct";

fn write_outputs(output: &Path, energy_mev: f64, rows: &[ElectronPhitsForwardRow]) -> Result<()> {
    let csv_path = output.join("electron_phits_forward.csv");
    let mut csv = String::from(CSV_HEADER);
    csv.push('\n');
    for r in rows {
        writeln!(
            csv,
            "{},{},{},{},{:.6e},{:.4},{:.6e},{:.4},{:.4}",
            r.case_id,
            r.al_mm,
            r.phits_maxcas,
            r.srtc_histories,
            r.phits_mev_per_source,
            r.phits_rel_unc,
            r.srtc_mev_per_source,
            r.srtc_rel_unc,
            r.rel_diff_pct,
        )?;
    }
    std::fs::write(&csv_path, crate::provenance::stamp(&csv_path, &csv))?;

    let md_path = output.join("electron_phits_forward.md");
    let mut md = String::new();
    writeln!(
        md,
        "# Electron PHITS vs SRTC forward ({energy_mev} MeV pencil, Al slab)\n"
    )?;
    writeln!(
        md,
        "PHITS decks from `phits_slab_gen.py`; SRTC mc3d with unlimited coupled secondaries.\n"
    )?;
    writeln!(
        md,
        "| Al [mm] | PHITS MeV/src | PHITS unc | SRTC MeV/src | SRTC unc | Rel diff % | PHITS maxcas | SRTC hist |"
    )?;
    writeln!(
        md,
        "|---------|---------------|-----------|--------------|----------|------------|--------------|-----------|"
    )?;
    for r in rows {
        writeln!(
            md,
            "| {:.3} | {:.4e} | {:.1}% | {:.4e} | {:.1}% | {:.2} | {} | {} |",
            r.al_mm,
            r.phits_mev_per_source,
            r.phits_rel_unc * 100.0,
            r.srtc_mev_per_source,
            r.srtc_rel_unc * 100.0,
            r.rel_diff_pct,
            r.phits_maxcas,
            r.srtc_histories,
        )?;
    }
    std::fs::write(&md_path, crate::provenance::stamp(&md_path, &md))?;
    eprintln!("Wrote {}", csv_path.display());
    Ok(())
}
