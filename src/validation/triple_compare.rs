//! Shield2Dose vs. SRTC forward MC comparison: Shield2Dose reference doses
//! against SRTC 1D forward Monte Carlo.

use anyhow::{Context, Result};
use std::fmt::Write as _;
use std::path::Path;

use crate::io::TransportGeometry;
use crate::parallel::resolve_jobs;
use crate::validation::shield2dose::{
    build_tasks, parse_irene_fluence, parse_shield2dose, run_depth_tasks_parallel,
    SHIELD2DOSE_CASES,
};

/// Run the Shield2Dose vs SRTC forward MC benchmark for AP9 protons and AE9 electrons.
#[allow(clippy::too_many_arguments)]
pub fn compare_all(
    export_dir: &Path,
    data_dir: &Path,
    _mg_data_dir: &Path,
    output: &Path,
    detector_thickness_cm: f64,
    transport_geometry: TransportGeometry,
    histories_per_bin: u64,
    seed: u64,
    jobs: usize,
) -> Result<()> {
    std::fs::create_dir_all(output).with_context(|| format!("creating {}", output.display()))?;
    let csv_path = output.join("triple_compare.csv");
    let md_path = output.join("triple_compare.md");
    let mut report_rows: Vec<CompareRow> = Vec::new();

    let tasks = build_tasks(
        export_dir,
        data_dir,
        detector_thickness_cm,
        transport_geometry,
        histories_per_bin,
        seed,
    )?;
    let worker_count = resolve_jobs(Some(jobs), tasks.len());
    let (mc_results, meta) = run_depth_tasks_parallel(&tasks, worker_count)?;

    let mut writer = crate::provenance::csv_writer(&csv_path)?;
    writer.write_record([
        "particle",
        "model",
        "shield_mm_al",
        "shield_g_cm2_al",
        "shield2dose_rad",
        "srtc_forward_rad",
        "srtc_forward_std_rad",
        "rel_err_fwd_vs_s2d_pct",
        "histories",
    ])?;

    println!(
        "{:>8} {:>8} {:>12} {:>12} {:>9}",
        "particle", "Al mm", "S2D rad", "MC fwd", "fwd%S2D"
    );
    println!("{}", "-".repeat(56));

    for case in SHIELD2DOSE_CASES {
        let (fluence_path, dose_path) =
            crate::validation::shield2dose::resolve_case_files(export_dir, &case)?;
        let _fluence = parse_irene_fluence(&fluence_path)?;
        let dose_depths = parse_shield2dose(&dose_path)?;

        for (depth_index, (shield_mm, shield2dose_rad)) in dose_depths.iter().enumerate() {
            let mc = mc_results
                .iter()
                .find(|r| r.particle_label == case.particle_label && r.depth_index == depth_index)
                .with_context(|| {
                    format!(
                        "missing MC result for {} at {:.1} mm",
                        case.particle_label, shield_mm
                    )
                })?;
            let srtc_forward_rad = mc.run.dose_rad_day;
            let shield_g_cm2 = *shield_mm * crate::validation::shield2dose::AL_DENSITY_G_CM3 / 10.0;
            let rel_fwd_s2d = rel_err_pct(srtc_forward_rad, *shield2dose_rad);

            println!(
                "{:>8} {:8.1} {:12.4e} {:12.4e} {:9.2}",
                case.particle_label, shield_mm, shield2dose_rad, srtc_forward_rad, rel_fwd_s2d,
            );

            writer.write_record([
                case.particle_label.to_string(),
                case.model.to_string(),
                shield_mm.to_string(),
                shield_g_cm2.to_string(),
                shield2dose_rad.to_string(),
                srtc_forward_rad.to_string(),
                mc.run.dose_std_dev_rad.unwrap_or(f64::NAN).to_string(),
                rel_fwd_s2d.to_string(),
                mc.run.histories.to_string(),
            ])?;

            report_rows.push(CompareRow {
                particle: case.particle_label,
                model: case.model,
                shield_mm: *shield_mm,
                shield2dose_rad: *shield2dose_rad,
                srtc_forward_rad,
                rel_fwd_s2d,
            });
        }
    }

    writer.flush()?;
    write_markdown(&md_path, &report_rows)?;
    eprintln!(
        "Wrote {} and {} ({} MC tasks, {} threads, parallel={})",
        csv_path.display(),
        md_path.display(),
        meta.task_count,
        meta.worker_count,
        meta.used_parallel
    );
    Ok(())
}

#[derive(Debug, Clone, Copy)]
struct CompareRow {
    particle: &'static str,
    model: &'static str,
    shield_mm: f64,
    shield2dose_rad: f64,
    srtc_forward_rad: f64,
    rel_fwd_s2d: f64,
}

const SUMMARY_DEPTHS_MM: [f64; 6] = [0.1, 0.5, 1.0, 10.0, 50.0, 100.0];

fn write_markdown(path: &Path, rows: &[CompareRow]) -> Result<()> {
    let mut out = String::new();
    writeln!(
        out,
        "# Shield2Dose vs SRTC forward MC\n\n\
         Benchmark of **Shield2Dose** reference doses against **SRTC forward Monte Carlo** \
         (collision transport through an Al slab + Si detector). Aluminum shield thickness is \
         varied; AP9 protons and AE9 electrons use IRENE export fluence and the same depth grid \
         as Shield2Dose.\n\n\
         Relative error: `(SRTC − reference) / reference × 100%`.\n"
    )?;

    for (particle, model, heading) in [
        ("proton", "AP9", "## Protons (AP9)"),
        ("electron", "AE9", "## Electrons (AE9)"),
    ] {
        let subset: Vec<CompareRow> = rows
            .iter()
            .copied()
            .filter(|r| r.particle == particle && r.model == model)
            .collect();
        writeln!(out, "{heading}\n")?;
        markdown_table(&mut out, &subset)?;
        writeln!(out)?;
    }

    writeln!(
        out,
        "## Summary at key depths\n\n\
         Selected rows nearest shallow (~0.1–1 mm), mid (~10 mm), and deep (~50–100 mm) aluminum.\n"
    )?;
    for (particle, model, heading) in [
        ("proton", "AP9", "### Protons"),
        ("electron", "AE9", "### Electrons"),
    ] {
        let subset: Vec<CompareRow> = rows
            .iter()
            .copied()
            .filter(|r| r.particle == particle && r.model == model)
            .collect();
        let summary: Vec<CompareRow> = SUMMARY_DEPTHS_MM
            .iter()
            .filter_map(|depth| nearest_row(&subset, *depth))
            .collect();
        writeln!(out, "{heading}\n")?;
        markdown_table(&mut out, &summary)?;
        writeln!(out)?;
    }

    std::fs::write(path, crate::provenance::stamp(path, &out))
        .with_context(|| format!("writing {}", path.display()))?;
    Ok(())
}

fn nearest_row(rows: &[CompareRow], depth_mm: f64) -> Option<CompareRow> {
    rows.iter().copied().min_by(|a, b| {
        (a.shield_mm - depth_mm)
            .abs()
            .partial_cmp(&(b.shield_mm - depth_mm).abs())
            .unwrap_or(std::cmp::Ordering::Equal)
    })
}

fn markdown_table(out: &mut String, rows: &[CompareRow]) -> Result<()> {
    writeln!(
        out,
        "| Shield (mm Al) | Shield2Dose (rad/day) | SRTC Forward (rad/day) | Fwd vs S2D (%) |"
    )?;
    writeln!(out, "|---:|---:|---:|---:|")?;
    for row in rows {
        writeln!(
            out,
            "| {} | {} | {} | {} |",
            format_shield_mm(row.shield_mm),
            format_dose_rad(row.shield2dose_rad),
            format_dose_rad(row.srtc_forward_rad),
            format_pct(row.rel_fwd_s2d),
        )?;
    }
    Ok(())
}

fn format_shield_mm(mm: f64) -> String {
    if (mm - mm.round()).abs() < 1e-6 {
        format!("{}", mm.round() as i64)
    } else {
        let s = format!("{mm:.4}");
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

fn format_dose_rad(v: f64) -> String {
    if !v.is_finite() {
        return "—".to_string();
    }
    if v == 0.0 {
        return "0".to_string();
    }
    let av = v.abs();
    if !(1e-3..1e4).contains(&av) {
        format!("{v:.3e}")
    } else if av >= 100.0 {
        format!("{v:.2}")
    } else if av >= 1.0 {
        format!("{v:.3}")
    } else {
        format!("{v:.4}")
    }
}

fn format_pct(v: f64) -> String {
    if !v.is_finite() {
        "—".to_string()
    } else {
        format!("{v:.2}")
    }
}

fn rel_err_pct(value: f64, reference: f64) -> f64 {
    if reference == 0.0 || !reference.is_finite() {
        f64::NAN
    } else {
        100.0 * (value - reference) / reference
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn format_dose_uses_scientific_for_extremes() {
        assert_eq!(format_dose_rad(1.272e-6), "1.272e-6");
        assert_eq!(format_dose_rad(6980.20513), "6980.21");
        assert_eq!(format_dose_rad(0.0), "0");
        assert!(!format_dose_rad(f64::NAN).is_empty());
    }

    #[test]
    fn format_pct_handles_nan() {
        assert_eq!(format_pct(f64::NAN), "—");
        assert_eq!(format_pct(-34.973), "-34.97");
    }

    #[test]
    fn nearest_row_picks_closest_depth() {
        let rows = [
            CompareRow {
                particle: "proton",
                model: "AP9",
                shield_mm: 0.9,
                shield2dose_rad: 0.0,
                srtc_forward_rad: 0.0,
                rel_fwd_s2d: 0.0,
            },
            CompareRow {
                particle: "proton",
                model: "AP9",
                shield_mm: 1.0,
                shield2dose_rad: 0.0,
                srtc_forward_rad: 0.0,
                rel_fwd_s2d: 0.0,
            },
        ];
        assert_eq!(nearest_row(&rows, 1.0).unwrap().shield_mm, 1.0);
        assert_eq!(nearest_row(&rows, 0.96).unwrap().shield_mm, 1.0);
    }
}
