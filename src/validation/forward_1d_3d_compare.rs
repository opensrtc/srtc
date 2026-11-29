//! Compare 1-D forward `Spherical4Pi` transport with 3-D forward MC in a
//! central Si sphere surrounded by Al shells of varying thickness.

#[cfg(feature = "geometry_3d")]
mod inner {
    use anyhow::{Context, Result};
    use std::fmt::Write as _;
    use std::path::Path;

    use crate::adjoint::MultigroupData;
    use crate::io::{HistorySamplingMode, TransportGeometry};
    use crate::mc3d::spherical_forward_run::spherical_forward_dose_mm;
    use crate::parallel::resolve_jobs;
    use crate::physics::{MaterialKind, PhysicsTables};
    use crate::validation::shield2dose::{
        build_tasks, parse_irene_fluence, parse_shield2dose, resolve_case_files,
        run_depth_tasks_parallel, scaled_mc3d_histories, SHIELD2DOSE_CASES,
    };

    const SUMMARY_DEPTHS_MM: [f64; 5] = [0.1, 1.0, 10.0, 50.0, 100.0];

    #[derive(Debug, Clone)]
    struct Row {
        particle: String,
        depth_label: String,
        shield_mm: f64,
        shield_g_cm2: f64,
        shield2dose_rad: f64,
        fwd_1d_rad: f64,
        fwd_1d_std_rad: f64,
        fwd_3d_rad: f64,
        fwd_3d_std_rad: f64,
        rel_3d_vs_1d_pct: f64,
        rel_1d_vs_ref_pct: f64,
        rel_3d_vs_ref_pct: f64,
        histories_1d: u64,
        histories_3d: usize,
    }

    pub fn compare_forward_1d_3d(
        export_dir: &Path,
        data_dir: &Path,
        mg_data_dir: &Path,
        output: &Path,
        detector_thickness_cm: f64,
        histories_1d: u64,
        histories_3d: usize,
        seed: u64,
        jobs: usize,
        all_depths: bool,
        tables_only: bool,
    ) -> Result<()> {
        std::fs::create_dir_all(output)
            .with_context(|| format!("creating {}", output.display()))?;
        let csv_path = output.join("forward_1d_3d_compare.csv");
        let md_path = output.join("forward_1d_3d_compare.md");

        if tables_only {
            let rows = load_rows_from_csv(&csv_path)?;
            print_comparison_tables(&rows);
            regenerate_markdown(
                &md_path,
                &rows,
                detector_thickness_cm,
                0.0,
                histories_1d,
                histories_3d,
            )?;
            eprintln!(
                "Printed tables from {} (refreshed {})",
                csv_path.display(),
                md_path.display()
            );
            return Ok(());
        }

        let geometry = TransportGeometry::Spherical4Pi;
        let si_sphere_radius_cm = detector_thickness_cm * 0.1;
        let mg = MultigroupData::load(mg_data_dir)?;
        let tables = PhysicsTables::load(data_dir)?;

        let tasks = build_tasks(
            export_dir,
            data_dir,
            detector_thickness_cm,
            geometry,
            histories_1d,
            seed,
        )?;
        let worker_count = resolve_jobs(Some(jobs), tasks.len());
        let (mc_results, _) = run_depth_tasks_parallel(&tasks, worker_count)?;

        let mut rows = Vec::new();
        for case in SHIELD2DOSE_CASES.iter() {
            let (fluence_path, dose_path) = resolve_case_files(export_dir, case)?;
            let fluence = parse_irene_fluence(&fluence_path)?;
            let mut dose_depths = parse_shield2dose(&dose_path)?;
            dose_depths = filter_mm_depths(&dose_depths, all_depths);

            for (depth_index, (shield_mm, shield2dose_rad)) in dose_depths.iter().enumerate() {
                let mc = mc_results
                    .iter()
                    .find(|r| {
                        r.particle_label == case.particle_label
                            && (r.shield_mm - shield_mm).abs() < 0.05
                    })
                    .with_context(|| {
                        format!(
                            "missing 1-D forward MC for {} at {shield_mm} mm",
                            case.particle_label
                        )
                    })?;

                let task_seed = seed
                    .wrapping_add(case.particle_label.len() as u64 * 1_000)
                    .wrapping_add(depth_index as u64);
                let n_3d = scaled_mc3d_histories(case.particle, *shield_mm, histories_3d);
                let fwd3d = spherical_forward_dose_mm(
                    *shield_mm,
                    si_sphere_radius_cm,
                    &fluence,
                    case.particle,
                    &mg,
                    &tables,
                    data_dir,
                    n_3d,
                    task_seed,
                    None,
                    HistorySamplingMode::FixedPerBin,
                )?;

                rows.push(Row {
                    particle: case.particle_label.to_string(),
                    depth_label: format!("{shield_mm:.1} mm Al"),
                    shield_mm: *shield_mm,
                    shield_g_cm2: *shield_mm * MaterialKind::Al.density_g_cm3() / 10.0,
                    shield2dose_rad: *shield2dose_rad,
                    fwd_1d_rad: mc.run.dose_rad_day,
                    fwd_1d_std_rad: mc.run.dose_std_dev_rad.unwrap_or(f64::NAN),
                    fwd_3d_rad: fwd3d.dose_rad_day,
                    fwd_3d_std_rad: fwd3d.dose_std_rad,
                    rel_3d_vs_1d_pct: rel_err_pct(fwd3d.dose_rad_day, mc.run.dose_rad_day),
                    rel_1d_vs_ref_pct: rel_err_pct(mc.run.dose_rad_day, *shield2dose_rad),
                    rel_3d_vs_ref_pct: rel_err_pct(fwd3d.dose_rad_day, *shield2dose_rad),
                    histories_1d: mc.run.histories,
                    histories_3d: n_3d,
                });
            }
        }

        write_outputs(
            &csv_path,
            &md_path,
            &rows,
            detector_thickness_cm,
            si_sphere_radius_cm,
            histories_1d,
            histories_3d,
        )?;
        print_comparison_tables(&rows);
        Ok(())
    }

    fn load_rows_from_csv(path: &Path) -> Result<Vec<Row>> {
        let mut rdr = crate::provenance::csv_reader_builder()
            .from_path(path)
            .with_context(|| format!("reading {}", path.display()))?;
        let mut rows = Vec::new();
        for rec in rdr.records() {
            let rec = rec?;
            rows.push(Row {
                particle: rec.get(0).unwrap_or("").to_string(),
                depth_label: rec.get(1).unwrap_or("").to_string(),
                shield_mm: rec.get(2).unwrap_or("0").parse().unwrap_or(0.0),
                shield_g_cm2: rec.get(3).unwrap_or("0").parse().unwrap_or(0.0),
                shield2dose_rad: rec.get(4).unwrap_or("0").parse().unwrap_or(0.0),
                fwd_1d_rad: rec.get(5).unwrap_or("0").parse().unwrap_or(0.0),
                fwd_1d_std_rad: rec.get(6).unwrap_or("nan").parse().unwrap_or(f64::NAN),
                fwd_3d_rad: rec.get(7).unwrap_or("0").parse().unwrap_or(0.0),
                fwd_3d_std_rad: rec.get(8).unwrap_or("nan").parse().unwrap_or(f64::NAN),
                rel_3d_vs_1d_pct: rec.get(9).unwrap_or("nan").parse().unwrap_or(f64::NAN),
                rel_1d_vs_ref_pct: rec.get(10).unwrap_or("nan").parse().unwrap_or(f64::NAN),
                rel_3d_vs_ref_pct: rec.get(11).unwrap_or("nan").parse().unwrap_or(f64::NAN),
                histories_1d: rec.get(12).unwrap_or("0").parse().unwrap_or(0),
                histories_3d: rec.get(13).unwrap_or("0").parse().unwrap_or(0),
            });
        }
        Ok(rows)
    }

    /// Print per-particle comparison tables to stdout (rad/day).
    fn print_comparison_tables(rows: &[Row]) {
        println!("\n=== Forward 1D (Spherical4π) vs 3D (Si cluster) ===\n");
        for particle in ["proton", "electron"] {
            let subset: Vec<_> = rows.iter().filter(|r| r.particle == particle).collect();
            if subset.is_empty() {
                continue;
            }
            println!("--- {particle} (rad/day) ---");
            println!(
                "{:<12} {:>12} {:>12} {:>12} {:>10} {:>10} {:>10}",
                "Al depth",
                "Shield2Dose",
                "1D fwd 4π",
                "3D fwd Si",
                "3D−1D %",
                "3D−ref %",
                "1D−ref %"
            );
            println!("{}", "-".repeat(90));
            for row in subset {
                println!(
                    "{:<12} {:12.4e} {:12.4e} {:12.4e} {:10.1} {:10.1} {:10.1}",
                    row.depth_label,
                    row.shield2dose_rad,
                    row.fwd_1d_rad,
                    row.fwd_3d_rad,
                    row.rel_3d_vs_1d_pct,
                    row.rel_3d_vs_ref_pct,
                    row.rel_1d_vs_ref_pct,
                );
            }
            println!();
        }
    }

    fn filter_mm_depths(all: &[(f64, f64)], use_all: bool) -> Vec<(f64, f64)> {
        if use_all {
            return all.to_vec();
        }
        all.iter()
            .filter(|(mm, _)| SUMMARY_DEPTHS_MM.iter().any(|d| (d - mm).abs() < 0.05))
            .copied()
            .collect()
    }

    fn rel_err_pct(model: f64, reference: f64) -> f64 {
        if reference.abs() < 1.0e-30 {
            return f64::NAN;
        }
        (model / reference - 1.0) * 100.0
    }

    fn write_outputs(
        csv_path: &Path,
        md_path: &Path,
        rows: &[Row],
        detector_thickness_cm: f64,
        si_sphere_radius_cm: f64,
        histories_1d: u64,
        histories_3d: usize,
    ) -> Result<()> {
        let mut w = crate::provenance::csv_writer(csv_path)?;

        w.write_record([
            "particle",
            "depth_label",
            "shield_mm_al",
            "shield_g_cm2_al",
            "shield2dose_rad",
            "fwd_1d_spherical4pi",
            "fwd_1d_std",
            "fwd_3d_si_sphere",
            "fwd_3d_std",
            "rel_err_3d_vs_1d_pct",
            "rel_err_1d_vs_ref_pct",
            "rel_err_3d_vs_ref_pct",
            "histories_1d",
            "histories_3d",
        ])?;

        for row in rows {
            w.write_record([
                row.particle.clone(),
                row.depth_label.clone(),
                row.shield_mm.to_string(),
                row.shield_g_cm2.to_string(),
                row.shield2dose_rad.to_string(),
                row.fwd_1d_rad.to_string(),
                row.fwd_1d_std_rad.to_string(),
                row.fwd_3d_rad.to_string(),
                row.fwd_3d_std_rad.to_string(),
                row.rel_3d_vs_1d_pct.to_string(),
                row.rel_1d_vs_ref_pct.to_string(),
                row.rel_3d_vs_ref_pct.to_string(),
                row.histories_1d.to_string(),
                row.histories_3d.to_string(),
            ])?;
        }
        w.flush()?;
        regenerate_markdown(
            md_path,
            rows,
            detector_thickness_cm,
            si_sphere_radius_cm,
            histories_1d,
            histories_3d,
        )?;
        eprintln!("Wrote {} and {}", csv_path.display(), md_path.display());
        Ok(())
    }

    fn regenerate_markdown(
        md_path: &Path,
        rows: &[Row],
        detector_thickness_cm: f64,
        si_sphere_radius_cm: f64,
        histories_1d: u64,
        histories_3d: usize,
    ) -> Result<()> {
        let mut md = String::new();
        let si_r = if si_sphere_radius_cm > 0.0 {
            si_sphere_radius_cm
        } else {
            detector_thickness_cm * 0.1
        };
        writeln!(
            md,
            "# Forward 1D vs 3D comparison\n\n\
             **Geometry:** 1-D `Spherical4Pi` forward transport vs 3-D forward MC with a \
             5×5×5 lattice of Si micro-spheres (radius {:.4} cm) inside concentric Al shells at \
             IRENE AE9/AP9 shield depths. The 3-D source is isotropic 4π flux on the Al outer \
             surface (inward hemisphere).\n\n\
             1D histories: {histories_1d}; 3D base histories: {histories_3d} (electrons scale up at depth).\n",
            si_r,
        )?;

        for particle in ["electron", "proton"] {
            let subset: Vec<_> = rows.iter().filter(|r| r.particle == particle).collect();
            if subset.is_empty() {
                continue;
            }
            writeln!(md, "\n## {particle}\n")?;
            writeln!(
                md,
                "| Al depth | Shield2Dose | 1D fwd 4π | 3D fwd Si sphere | 3D−1D % | 3D−ref % | 1D−ref % |"
            )?;
            writeln!(
                md,
                "|----------|------------:|----------:|-----------------:|--------:|---------:|---------:|"
            )?;
            for row in subset {
                writeln!(
                    md,
                    "| {} | {:.4e} | {:.4e} | {:.4e} | {:.1} | {:.1} | {:.1} |",
                    row.depth_label,
                    row.shield2dose_rad,
                    row.fwd_1d_rad,
                    row.fwd_3d_rad,
                    row.rel_3d_vs_1d_pct,
                    row.rel_3d_vs_ref_pct,
                    row.rel_1d_vs_ref_pct,
                )?;
            }
        }

        std::fs::write(md_path, crate::provenance::stamp(md_path, &md))?;
        Ok(())
    }
}

#[cfg(feature = "geometry_3d")]
pub use inner::compare_forward_1d_3d;

#[cfg(not(feature = "geometry_3d"))]
pub fn compare_forward_1d_3d(
    _export_dir: &std::path::Path,
    _data_dir: &std::path::Path,
    _mg_data_dir: &std::path::Path,
    _output: &std::path::Path,
    _detector_thickness_cm: f64,
    _histories_1d: u64,
    _histories_3d: usize,
    _seed: u64,
    _jobs: usize,
    _all_depths: bool,
    _tables_only: bool,
) -> anyhow::Result<()> {
    anyhow::bail!(
        "compare-forward-1d-3d requires `geometry_3d`; rebuild with \
         `cargo run --features geometry_3d -- compare-forward-1d-3d ...`"
    )
}
