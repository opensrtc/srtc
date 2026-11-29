//! 4π spherical comparisons: OLTARIS (protons, heavy ions) and Shield2Dose
//! (electrons) vs SRTC 1-D `Spherical4Pi` transport and 3-D CSG adjoint MC in
//! a solid aluminum spherical shell with a central point detector.

#[cfg(feature = "geometry_3d")]
mod inner {
    use anyhow::{Context, Result};
    use std::fmt::Write as _;
    use std::path::Path;

    use crate::adjoint::MultigroupData;
    use crate::io::{
        read_config, read_oltaris_dose, HistorySamplingMode, Spectrum, SpectrumPoint,
        TransportGeometry,
    };
    use crate::mc3d::spherical_run::{spherical_adjoint_dose_g_cm2, spherical_adjoint_dose_mm};
    use crate::parallel::resolve_jobs;
    use crate::physics::{MaterialKind, ParticleKind, PhysicsTables};
    use crate::transport::{RunRequest, TransportEngine};
    use crate::validation::oltaris_hi::{
        compare_oltaris_hi, integrate_oltaris_flux, oltaris_particle_spectrum,
        parse_oltaris_hi_flux, OLTARIS_HI_DEPTH_CASES,
    };
    use crate::validation::shield2dose::{
        build_tasks, parse_irene_fluence, parse_shield2dose, resolve_case_files,
        run_depth_tasks_parallel, scaled_mc3d_histories, SHIELD2DOSE_CASES,
    };
    use crate::MGY_TO_RAD;

    const SUMMARY_DEPTHS_MM: [f64; 5] = [0.1, 1.0, 10.0, 50.0, 100.0];

    #[derive(Debug, Clone)]
    struct Row {
        benchmark: String,
        particle: String,
        depth_label: String,
        depth_mm: Option<f64>,
        depth_g_cm2: Option<f64>,
        reference: f64,
        reference_units: String,
        srtc_1d: f64,
        srtc_1d_std: f64,
        srtc_3d: Option<f64>,
        srtc_3d_std: Option<f64>,
        rel_3d_vs_ref_pct: f64,
        rel_1d_vs_ref_pct: f64,
        histories_1d: u64,
        histories_3d: usize,
    }

    pub fn compare_spherical_4pi(
        shield2dose_export: &Path,
        oltaris_config: &Path,
        oltaris_depths: &Path,
        oltaris_hi_spectrum_dir: &Path,
        data_dir: &Path,
        mg_data_dir: &Path,
        output: &Path,
        detector_thickness_cm: f64,
        histories_1d: u64,
        histories_3d: usize,
        seed: u64,
        jobs: usize,
        all_depths: bool,
    ) -> Result<()> {
        std::fs::create_dir_all(output)
            .with_context(|| format!("creating {}", output.display()))?;
        let geometry = TransportGeometry::Spherical4Pi;
        let mut rows: Vec<Row> = Vec::new();

        let mg = MultigroupData::load(mg_data_dir)?;
        let tables = PhysicsTables::load(data_dir)?;

        // --- Shield2Dose electrons (AE9, Spherical4pi export) ---
        rows.extend(compare_shield2dose_electrons(
            shield2dose_export,
            data_dir,
            &mg,
            &tables,
            detector_thickness_cm,
            geometry,
            histories_1d,
            histories_3d,
            seed,
            jobs,
            all_depths,
        )?);

        // --- OLTARIS protons (dose vs depth) ---
        rows.extend(compare_oltaris_protons(
            oltaris_config,
            oltaris_depths,
            data_dir,
            &mg,
            &tables,
            detector_thickness_cm,
            geometry,
            histories_1d,
            histories_3d,
            seed,
        )?);

        // --- OLTARIS heavy ions (transmitted flux integrals, 1-D Spherical4Pi) ---
        rows.extend(compare_oltaris_hi_flux(
            oltaris_hi_spectrum_dir,
            data_dir,
            geometry,
            histories_1d,
            seed,
        )?);

        write_outputs(output, &rows, histories_1d, histories_3d)?;
        Ok(())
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

    fn compare_shield2dose_electrons(
        export_dir: &Path,
        data_dir: &Path,
        mg: &MultigroupData,
        tables: &PhysicsTables,
        detector_thickness_cm: f64,
        geometry: TransportGeometry,
        histories_1d: u64,
        histories_3d: usize,
        seed: u64,
        jobs: usize,
        all_depths: bool,
    ) -> Result<Vec<Row>> {
        let case = SHIELD2DOSE_CASES
            .iter()
            .find(|c| c.particle == ParticleKind::Electron)
            .context("AE9 electron case missing")?;
        let (fluence_path, dose_path) = resolve_case_files(export_dir, case)?;
        let fluence = parse_irene_fluence(&fluence_path)?;
        let mut dose_depths = parse_shield2dose(&dose_path)?;
        dose_depths = filter_mm_depths(&dose_depths, all_depths);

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
        for (depth_index, (shield_mm, shield2dose_rad)) in dose_depths.iter().enumerate() {
            let mc = mc_results
                .iter()
                .find(|r| {
                    r.particle_label == case.particle_label
                        && (r.shield_mm - shield_mm).abs() < 0.05
                })
                .with_context(|| format!("missing 1-D MC for electron at {shield_mm} mm"))?;

            let task_seed = seed.wrapping_add(10_000).wrapping_add(depth_index as u64);
            let n_3d = scaled_mc3d_histories(ParticleKind::Electron, *shield_mm, histories_3d);
            let adj = spherical_adjoint_dose_mm(
                *shield_mm,
                &fluence,
                ParticleKind::Electron,
                mg,
                tables,
                data_dir,
                detector_thickness_cm,
                n_3d,
                task_seed,
            )?;

            rows.push(Row {
                benchmark: "shield2dose_electron".into(),
                particle: "electron".into(),
                depth_label: format!("{shield_mm:.1} mm Al"),
                depth_mm: Some(*shield_mm),
                depth_g_cm2: Some(*shield_mm * MaterialKind::Al.density_g_cm3() / 10.0),
                reference: *shield2dose_rad,
                reference_units: "rad/day".into(),
                srtc_1d: mc.run.dose_rad_day,
                srtc_1d_std: mc.run.dose_std_dev_rad.unwrap_or(f64::NAN),
                srtc_3d: Some(adj.dose_rad_day),
                srtc_3d_std: Some(adj.dose_std_rad),
                rel_3d_vs_ref_pct: rel_err_pct(adj.dose_rad_day, *shield2dose_rad),
                rel_1d_vs_ref_pct: rel_err_pct(mc.run.dose_rad_day, *shield2dose_rad),
                histories_1d: mc.run.histories,
                histories_3d: n_3d,
            });
        }
        Ok(rows)
    }

    fn compare_oltaris_protons(
        config_path: &Path,
        depths_path: &Path,
        data_dir: &Path,
        mg: &MultigroupData,
        tables: &PhysicsTables,
        detector_thickness_cm: f64,
        geometry: TransportGeometry,
        histories_1d: u64,
        histories_3d: usize,
        seed: u64,
    ) -> Result<Vec<Row>> {
        let mut cfg = read_config(config_path)?;
        cfg.transport.geometry = geometry;
        let engine = TransportEngine::new(cfg.clone())?;
        let oltaris_rows = read_oltaris_dose(depths_path)?;
        let spectrum = Spectrum::from_source(&cfg.source)?;
        let fluence: Vec<SpectrumPoint> = spectrum
            .points
            .iter()
            .map(|(e, v)| SpectrumPoint {
                energy_mev: *e,
                value: *v,
            })
            .collect();

        let mut rows = Vec::new();
        for (i, row) in oltaris_rows
            .iter()
            .filter(|r| r.depth_g_cm2 > 0.0)
            .enumerate()
        {
            let result = engine.run(RunRequest {
                shield_depth_g_cm2: row.depth_g_cm2,
                history_count: histories_1d,
                sampling: HistorySamplingMode::FixedPerBin,
                seed: seed.wrapping_add(20_000 + i as u64),
                debug: false,
            })?;
            let olt_rad = row.dose_mgy_day * MGY_TO_RAD;
            let task_seed = seed.wrapping_add(30_000 + i as u64);
            let adj = spherical_adjoint_dose_g_cm2(
                row.depth_g_cm2,
                &fluence,
                ParticleKind::Proton,
                mg,
                tables,
                data_dir,
                detector_thickness_cm,
                histories_3d,
                task_seed,
            )?;

            rows.push(Row {
                benchmark: "oltaris_proton".into(),
                particle: "proton".into(),
                depth_label: format!("{:.4} g/cm² Al", row.depth_g_cm2),
                depth_mm: None,
                depth_g_cm2: Some(row.depth_g_cm2),
                reference: olt_rad,
                reference_units: "rad/day".into(),
                srtc_1d: result.dose_rad_day,
                srtc_1d_std: result.dose_std_dev_rad.unwrap_or(f64::NAN),
                srtc_3d: Some(adj.dose_rad_day),
                srtc_3d_std: Some(adj.dose_std_rad),
                rel_3d_vs_ref_pct: rel_err_pct(adj.dose_rad_day, olt_rad),
                rel_1d_vs_ref_pct: rel_err_pct(result.dose_rad_day, olt_rad),
                histories_1d: result.histories,
                histories_3d,
            });
        }
        Ok(rows)
    }

    fn compare_oltaris_hi_flux(
        spectrum_dir: &Path,
        data_dir: &Path,
        geometry: TransportGeometry,
        histories_per_species: u64,
        seed: u64,
    ) -> Result<Vec<Row>> {
        let hi_out = std::env::temp_dir().join(format!("srtc_hi_flux_{seed}"));
        let hi_results = compare_oltaris_hi(
            spectrum_dir,
            data_dir,
            &hi_out,
            0.01,
            histories_per_species,
            seed,
            0.01,
            geometry,
        )?;

        let mut rows = Vec::new();
        for (file, depth_g_cm2) in OLTARIS_HI_DEPTH_CASES {
            let ref_path = spectrum_dir.join(file);
            let reference = parse_oltaris_hi_flux(&ref_path)?;
            for p_idx in 0..reference.particles.len() {
                let Some(spec) = oltaris_particle_spectrum(&reference, p_idx) else {
                    continue;
                };
                let olt_int = integrate_oltaris_flux(&spec.points);
                let srtc_int = hi_results
                    .iter()
                    .find(|r| {
                        (r.depth_g_cm2 - depth_g_cm2).abs() < 1e-9
                            && r.particle == spec.particle
                            && r.oltaris_name == spec.oltaris_name
                    })
                    .map(|r| r.srtc_integral)
                    .unwrap_or(f64::NAN);

                rows.push(Row {
                    benchmark: format!("oltaris_hi_{}", spec.oltaris_name),
                    particle: format!("{:?}", spec.particle),
                    depth_label: format!("{depth_g_cm2} g/cm² Al"),
                    depth_mm: None,
                    depth_g_cm2: Some(depth_g_cm2),
                    reference: olt_int,
                    reference_units: "#/cm²/day".into(),
                    srtc_1d: srtc_int,
                    srtc_1d_std: f64::NAN,
                    srtc_3d: None,
                    srtc_3d_std: None,
                    rel_3d_vs_ref_pct: f64::NAN,
                    rel_1d_vs_ref_pct: rel_err_pct(srtc_int, olt_int),
                    histories_1d: histories_per_species,
                    histories_3d: 0,
                });
            }
        }
        let _ = std::fs::remove_dir_all(hi_out);
        Ok(rows)
    }

    fn rel_err_pct(computed: f64, reference: f64) -> f64 {
        if !computed.is_finite() || !reference.is_finite() || reference == 0.0 {
            f64::NAN
        } else {
            100.0 * (computed - reference) / reference
        }
    }

    fn write_outputs(
        output: &Path,
        rows: &[Row],
        histories_1d: u64,
        histories_3d: usize,
    ) -> Result<()> {
        let csv_path = output.join("spherical_4pi_compare.csv");
        let md_path = output.join("spherical_4pi_compare.md");
        let mut w = crate::provenance::csv_writer(&csv_path)?;
        w.write_record([
            "benchmark",
            "particle",
            "depth",
            "depth_mm_al",
            "depth_g_cm2_al",
            "reference",
            "reference_units",
            "srtc_1d_spherical4pi",
            "srtc_1d_std",
            "srtc_3d_csg_sphere",
            "srtc_3d_std",
            "rel_err_3d_vs_ref_pct",
            "rel_err_1d_vs_ref_pct",
            "histories_1d",
            "histories_3d",
        ])?;

        println!(
            "{:>22} {:>10} {:>12} {:>12} {:>12} {:>9}",
            "benchmark", "depth", "reference", "1D 4π", "3D sphere", "3D%ref"
        );
        println!("{}", "-".repeat(90));

        for row in rows {
            println!(
                "{:>22} {:>10} {:12.4e} {:12.4e} {:>12} {:9.1}",
                row.benchmark,
                row.depth_label,
                row.reference,
                row.srtc_1d,
                row.srtc_3d
                    .map(|v| format!("{v:.4e}"))
                    .unwrap_or_else(|| "n/a".into()),
                row.rel_3d_vs_ref_pct,
            );
            w.write_record([
                row.benchmark.clone(),
                row.particle.clone(),
                row.depth_label.clone(),
                row.depth_mm.map(|v| v.to_string()).unwrap_or_default(),
                row.depth_g_cm2.map(|v| v.to_string()).unwrap_or_default(),
                row.reference.to_string(),
                row.reference_units.clone(),
                row.srtc_1d.to_string(),
                row.srtc_1d_std.to_string(),
                row.srtc_3d
                    .map(|v| v.to_string())
                    .unwrap_or_else(String::new),
                row.srtc_3d_std
                    .map(|v| v.to_string())
                    .unwrap_or_else(String::new),
                row.rel_3d_vs_ref_pct.to_string(),
                row.rel_1d_vs_ref_pct.to_string(),
                row.histories_1d.to_string(),
                row.histories_3d.to_string(),
            ])?;
        }
        w.flush()?;

        let mut md = String::new();
        writeln!(
            md,
            "# Spherical 4π comparison\n\n\
             References: **Shield2Dose** (IRENE AE9 electrons, Spherical4pi geometry) and \
             **OLTARIS** (350 km protons + BON2020 heavy-ion transmitted flux).\n\n\
             SRTC methods:\n\n\
             - **1D Spherical4Pi** — existing 1-D transport with 4π angular correction\n\
             - **3D CSG sphere** — multigroup adjoint MC, central point detector in a solid \
             Al spherical shell (`geometry_3d`)\n\n\
             1D histories: {histories_1d}; 3D histories per depth: {histories_3d}.\n"
        )?;
        for bench in ["shield2dose_electron", "oltaris_proton"] {
            writeln!(md, "\n## {bench}\n")?;
            writeln!(
                md,
                "| Depth | Reference | 1D 4π | 3D sphere | 3D−ref % | 1D−ref % |"
            )?;
            writeln!(
                md,
                "|-------|----------:|------:|----------:|---------:|---------:|"
            )?;
            for row in rows.iter().filter(|r| r.benchmark == bench) {
                let d3 = row
                    .srtc_3d
                    .map(|v| format!("{v:.4e}"))
                    .unwrap_or_else(|| "—".into());
                writeln!(
                    md,
                    "| {} | {:.4e} | {:.4e} | {} | {:.1} | {:.1} |",
                    row.depth_label,
                    row.reference,
                    row.srtc_1d,
                    d3,
                    row.rel_3d_vs_ref_pct,
                    row.rel_1d_vs_ref_pct,
                )?;
            }
        }
        std::fs::write(&md_path, crate::provenance::stamp(&md_path, &md))?;
        eprintln!("Wrote {} and {}", csv_path.display(), md_path.display());
        Ok(())
    }
}

#[cfg(feature = "geometry_3d")]
pub use inner::compare_spherical_4pi;

#[cfg(not(feature = "geometry_3d"))]
pub fn compare_spherical_4pi(
    _shield2dose_export: &std::path::Path,
    _oltaris_config: &std::path::Path,
    _oltaris_depths: &std::path::Path,
    _oltaris_hi_spectrum_dir: &std::path::Path,
    _data_dir: &std::path::Path,
    _mg_data_dir: &std::path::Path,
    _output: &std::path::Path,
    _detector_thickness_cm: f64,
    _histories_1d: u64,
    _histories_3d: usize,
    _seed: u64,
    _jobs: usize,
    _all_depths: bool,
) -> anyhow::Result<()> {
    anyhow::bail!(
        "compare-spherical-4pi requires `geometry_3d`; rebuild with \
         `cargo run --features geometry_3d -- compare-spherical-4pi ...`"
    )
}
