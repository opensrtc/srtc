//! Compare 1-D forward MC and 3-D adjoint MC on the IRENE 350 km
//! proton/electron spectra (transport-only, no external tools).

#[cfg(feature = "geometry_3d")]
mod inner {
    use anyhow::{Context, Result};
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;
    use std::fmt::Write as _;
    use std::path::Path;

    use crate::adjoint::data::MultigroupData as Data;
    use crate::adjoint::MultigroupData;
    use crate::io::{HistorySamplingMode, TransportGeometry};
    use crate::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
    use crate::mc3d::detector::{DetectorBank, PointDetector};
    use crate::mc3d::mgxs::MultigroupXs;
    use crate::mc3d::slab::{build_shield_slab_geometry_with_mode, SiDetectorMode};
    use crate::mc3d::source::SourceSpectrum;
    use crate::mc3d::spherical_run::spherical_adjoint_dose_mm;
    use crate::mc3d::workflow::WorkflowRunner;
    use crate::mc3d::TransportMode;
    use crate::parallel::resolve_jobs;
    use crate::physics::{MaterialKind, PhysicsTables};
    use crate::validation::shield2dose::{
        build_tasks, parse_irene_fluence, parse_shield2dose, resolve_case_files,
        run_depth_tasks_parallel, scaled_mc3d_histories, slab_fluence_scale, SHIELD2DOSE_CASES,
    };

    use crate::{J_PER_KG_TO_RAD, MEV_TO_J};

    const G_PER_KG: f64 = 1.0e3;
    const SUMMARY_DEPTHS_MM: [f64; 5] = [0.1, 1.0, 10.0, 50.0, 100.0];

    /// Mask the Si detector response to the particle species' coupled block.
    fn particle_si_response(
        m: &srtc_data::MultigroupMatrices,
        tables: &PhysicsTables,
        particle: crate::physics::ParticleKind,
        detector_areal_g_cm2: f64,
    ) -> Vec<f64> {
        let full = Data::si_detector_response(m, tables, detector_areal_g_cm2);
        let mut masked = vec![0.0; full.len()];
        let (base, n) = match particle {
            crate::physics::ParticleKind::Electron => (m.electron_base(), m.n_e()),
            crate::physics::ParticleKind::Photon => (m.photon_base(), m.n_g()),
            crate::physics::ParticleKind::Proton => (m.hadron_base(), m.n_h()),
            _ => return masked,
        };
        for g in 0..n.min(full.len().saturating_sub(base)) {
            masked[base + g] = full[base + g];
        }
        masked
    }

    fn filter_depths(all: &[(f64, f64)], use_all: bool) -> Vec<(f64, f64)> {
        if use_all {
            return all.to_vec();
        }
        all.iter()
            .filter(|(mm, _)| SUMMARY_DEPTHS_MM.iter().any(|d| (d - mm).abs() < 0.05))
            .copied()
            .collect()
    }

    #[derive(Debug, Clone)]
    struct Row {
        particle: &'static str,
        shield_mm: f64,
        fwd_rad: f64,
        adj_3d_rad: f64,
        adj_3d_std_rad: f64,
        rel_3d_vs_fwd_pct: f64,
    }

    /// Run the two-way transport comparison for AP9 protons and AE9 electrons.
    pub fn compare_transport_modes(
        export_dir: &Path,
        data_dir: &Path,
        mg_data_dir: &Path,
        output: &Path,
        detector_thickness_cm: f64,
        transport_geometry: TransportGeometry,
        histories_per_bin: u64,
        mc3d_histories: usize,
        seed: u64,
        jobs: usize,
        all_depths: bool,
    ) -> Result<()> {
        std::fs::create_dir_all(output)
            .with_context(|| format!("creating {}", output.display()))?;

        let fluence_scale = slab_fluence_scale(transport_geometry);
        let mg = MultigroupData::load(mg_data_dir)?;
        let tables = PhysicsTables::load(data_dir)?;
        let al_m = mg
            .material(MaterialKind::Al.id())
            .context("Al multigroup data missing")?;
        let n_groups = al_m.n_total;
        let detector_areal_g_cm2 = MaterialKind::Si.density_g_cm3() * detector_thickness_cm;

        // 1-D forward MC (reuse the Shield2Dose depth-task harness).
        let tasks = build_tasks(
            export_dir,
            data_dir,
            detector_thickness_cm,
            transport_geometry,
            histories_per_bin,
            seed,
        )?;
        let worker_count = resolve_jobs(Some(jobs), tasks.len());
        let (mc_results, _meta) = run_depth_tasks_parallel(&tasks, worker_count)?;

        let csv_path = output.join("transport_modes_compare.csv");
        let md_path = output.join("transport_modes_compare.md");
        let mut rows: Vec<Row> = Vec::new();

        let mut writer = crate::provenance::csv_writer(&csv_path)?;
        writer.write_record([
            "particle",
            "shield_mm_al",
            "srtc_1d_forward_rad",
            "srtc_1d_forward_std_rad",
            "srtc_3d_adjoint_mc_rad",
            "srtc_3d_adjoint_mc_std_rad",
            "rel_err_3d_vs_fwd_pct",
            "histories_1d",
            "histories_3d",
        ])?;

        println!(
            "{:>8} {:>8} {:>12} {:>12} {:>9}",
            "particle", "Al mm", "1D fwd", "3D adj MC", "3D%fwd"
        );
        println!("{}", "-".repeat(60));

        for case in SHIELD2DOSE_CASES {
            let (fluence_path, dose_path) = resolve_case_files(export_dir, &case)?;
            let fluence = parse_irene_fluence(&fluence_path)?;
            let dose_depths = parse_shield2dose(&dose_path)?;
            let dose_depths = filter_depths(&dose_depths, all_depths);

            let scaled_fluence: Vec<_> = fluence
                .iter()
                .map(|p| crate::io::SpectrumPoint {
                    energy_mev: p.energy_mev,
                    value: p.value * fluence_scale,
                })
                .collect();
            let r_si = particle_si_response(al_m, &tables, case.particle, detector_areal_g_cm2);

            for (depth_index, (shield_mm, _shield2dose)) in dose_depths.iter().enumerate() {
                let mc = mc_results
                    .iter()
                    .find(|r| {
                        r.particle_label == case.particle_label
                            && (r.shield_mm - shield_mm).abs() < 0.05
                    })
                    .with_context(|| {
                        format!(
                            "missing 1-D MC result for {} at {:.1} mm",
                            case.particle_label, shield_mm
                        )
                    })?;

                let fwd_rad = mc.run.dose_rad_day;
                let fwd_std = mc.run.dose_std_dev_rad.unwrap_or(f64::NAN);

                let task_seed = seed
                    .wrapping_add((case.particle_label.as_bytes()[0] as u64).wrapping_mul(1_000))
                    .wrapping_add(depth_index as u64);
                let histories_3d = scaled_mc3d_histories(case.particle, *shield_mm, mc3d_histories);

                let (adj_3d_rad, adj_3d_std) =
                    if transport_geometry == TransportGeometry::Spherical4Pi {
                        let adj = spherical_adjoint_dose_mm(
                            *shield_mm,
                            &scaled_fluence,
                            case.particle,
                            &mg,
                            &tables,
                            data_dir,
                            detector_thickness_cm,
                            histories_3d,
                            task_seed,
                        )?;
                        (adj.dose_rad_day, adj.dose_std_rad)
                    } else {
                        let shield_cm = shield_mm / 10.0;
                        let (geometry, layout) = build_shield_slab_geometry_with_mode(
                            shield_cm,
                            detector_thickness_cm,
                            50.0,
                            SiDetectorMode::Thin,
                        );

                        let mut bank = DetectorBank::new();
                        bank.point_detectors.push(PointDetector::new(
                            1,
                            "Si",
                            layout.detector_position,
                            n_groups,
                        ));

                        let source = SourceSpectrum::from_irene_fluence(
                            al_m,
                            &scaled_fluence,
                            case.particle,
                            Some(layout.source_region),
                            1.0,
                        );

                        let config = TransportConfig {
                            mesh_tallies: Vec::new(),
                            charging: Default::default(),
                            displacement_damage: Default::default(),
                            seed: None,
                            mode: TransportMode::Adjoint,
                            workflow: WorkflowMode::PureAdjoint,
                            n_histories: histories_3d,
                            geometry_path: output.join("stub.mcnp"),
                            xs_path: data_dir.to_path_buf(),
                            source_path: data_dir.to_path_buf(),
                            output_path: output.join("mc3d_stub.h5"),
                            track_output: None,
                            forward_source: None,
                            source_sampling: HistorySamplingMode::Population,
                            weight: WeightConfig {
                                detector_response: r_si.clone(),
                                weight_diagnostics: false,
                                ..WeightConfig::default()
                            },
                        };

                        let xs = MultigroupXs::for_species(&mg, case.particle)?;
                        let stopping = PhysicsTables::load(data_dir).ok();
                        let mut runner =
                            WorkflowRunner::new(config, geometry, Box::new(xs), stopping, bank);
                        runner.source_spectrum = Some(source);
                        runner.particle_type = case.particle;
                        runner.adjoint_direction_toward = Some(geometry::DVec3::NEG_Z);

                        let mut rng = ChaCha8Rng::seed_from_u64(task_seed);
                        let result = runner.run(&mut rng);

                        let n = histories_3d.max(1) as f64;
                        let mean_score = result.weight_diag.adjoint_score_sum / n;
                        let var = (result.weight_diag.adjoint_score_sq_sum / n
                            - mean_score * mean_score)
                            .max(0.0);
                        let score_se = (var / n).sqrt();
                        let conv = MEV_TO_J * G_PER_KG * J_PER_KG_TO_RAD;
                        (mean_score * conv, score_se * conv)
                    };

                let rel_3d_fwd = rel_err_pct(adj_3d_rad, fwd_rad);

                println!(
                    "{:>8} {:8.1} {:12.4e} {:12.4e} {:9.2}",
                    case.particle_label, shield_mm, fwd_rad, adj_3d_rad, rel_3d_fwd,
                );

                writer.write_record([
                    case.particle_label.to_string(),
                    shield_mm.to_string(),
                    fwd_rad.to_string(),
                    fwd_std.to_string(),
                    adj_3d_rad.to_string(),
                    adj_3d_std.to_string(),
                    rel_3d_fwd.to_string(),
                    mc.run.histories.to_string(),
                    histories_3d.to_string(),
                ])?;

                rows.push(Row {
                    particle: case.particle_label,
                    shield_mm: *shield_mm,
                    fwd_rad,
                    adj_3d_rad,
                    adj_3d_std_rad: adj_3d_std,
                    rel_3d_vs_fwd_pct: rel_3d_fwd,
                });
            }
        }

        writer.flush()?;
        write_markdown(&md_path, &rows, transport_geometry, mc3d_histories)?;
        eprintln!("Wrote {} and {}", csv_path.display(), md_path.display());
        Ok(())
    }

    fn rel_err_pct(computed: f64, reference: f64) -> f64 {
        if !computed.is_finite() || !reference.is_finite() || reference == 0.0 {
            f64::NAN
        } else {
            100.0 * (computed - reference) / reference
        }
    }

    fn write_markdown(
        path: &Path,
        rows: &[Row],
        geometry: TransportGeometry,
        mc3d_histories: usize,
    ) -> Result<()> {
        let mut out = String::new();
        writeln!(
            out,
            "# Transport modes comparison (IRENE 350 km)\n\n\
             Two SRTC transport methods on the same AP9 proton / AE9 electron IRENE \
             fluence (`test_spectrums/350x350x53_export`):\n\n\
             | Method | Description |\n\
             |--------|-------------|\n\
             | **1D forward MC** | Collision transport through an Al slab + Si detector (`TransportEngine`) |\n\
             | **3D adjoint MC** | CSG multigroup adjoint MC (`mc3d`; slab stack or spherical shell) |\n\n\
             Transport geometry: `{geometry:?}`. Base 3D histories: {mc3d_histories} \
             (electrons scale up at depth via `scaled_mc3d_histories`).\n\n\
             ## Summary (selected depths)\n"
        )?;

        for particle in ["proton", "electron"] {
            writeln!(out, "\n### {particle}\n")?;
            writeln!(out, "| Al (mm) | 1D fwd (rad/d) | 3D adj MC | 3D−fwd % |")?;
            writeln!(out, "|--------:|---------------:|----------:|---------:|")?;
            for row in rows.iter().filter(|r| r.particle == particle) {
                if ![0.1, 1.0, 10.0, 50.0, 100.0].contains(&row.shield_mm) {
                    continue;
                }
                writeln!(
                    out,
                    "| {:.1} | {:.4e} | {:.4e} ± {:.2e} | {:.1} |",
                    row.shield_mm,
                    row.fwd_rad,
                    row.adj_3d_rad,
                    row.adj_3d_std_rad,
                    row.rel_3d_vs_fwd_pct,
                )?;
            }
        }
        std::fs::write(path, crate::provenance::stamp(path, &out))?;
        Ok(())
    }
}

#[cfg(feature = "geometry_3d")]
pub use inner::compare_transport_modes;

#[cfg(not(feature = "geometry_3d"))]
pub fn compare_transport_modes(
    _export_dir: &std::path::Path,
    _data_dir: &std::path::Path,
    _mg_data_dir: &std::path::Path,
    _output: &std::path::Path,
    _detector_thickness_cm: f64,
    _transport_geometry: crate::io::TransportGeometry,
    _histories_per_bin: u64,
    _mc3d_histories: usize,
    _seed: u64,
    _jobs: usize,
    _all_depths: bool,
) -> anyhow::Result<()> {
    anyhow::bail!(
        "compare-transport-modes requires the `geometry_3d` feature; rebuild with \
         `cargo run --features geometry_3d -- compare-transport-modes ...`"
    )
}
