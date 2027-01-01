//! Solid-sphere isotropic point source → exit spectrum at outer boundary (PHITS vs SRTC).
//!
//! Replaces slab dose-depth forward compares for small targets. Metrics: integrated outward
//! **current** [#/source] (escape fraction), **surface flux** [#/(cm²·source)] = current/(4πr²),
//! peak energy bin, and rustino void normalization (escape current ≈ 1).

#[cfg(feature = "geometry_3d")]
mod inner {
    use anyhow::{Context, Result};
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;
    use rayon::prelude::*;
    use std::fmt::Write as _;
    use std::path::{Path, PathBuf};
    use std::process::Command;

    use crate::adjoint::MultigroupData;
    use crate::io::HistorySamplingMode;
    use crate::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
    use crate::mc3d::detector::{DetectorBank, SurfaceDetector, SurfaceSide};
    use crate::mc3d::forward_source::IsotropicPointSource;
    use crate::mc3d::mgxs::MultigroupXs;
    use crate::mc3d::run_options::Mc3dRuntimeOptions;
    use crate::mc3d::slab::build_solid_sphere_geometry;
    use crate::mc3d::workflow::WorkflowRunner;
    use crate::mc3d::{ParticleType, TransportMode};
    use crate::parallel::resolve_jobs;
    use crate::physics::{MaterialKind, PhysicsTables};
    use crate::validation::phits_compare::{
        parse_cross_exit_eng_bin_edges, parse_cross_exit_eng_bins, peak_energy_mev_from_phits_eng,
        rebin_phits_eng_flux_onto_mg_groups, run_phits_deck, spectrum_current_l2_rel_pct,
    };

    const DEFAULT_RADIUS_CM: f64 = 1.0;
    pub const DEFAULT_SRTC_HISTORIES: usize = 5_000;
    pub const DEFAULT_PHITS_MAXCAS: usize = 5_000;
    pub const DEFAULT_RADII_CM: &[f64] = &[0.1, 0.3, 0.5, 1.0, 2.0, 5.0];

    /// Runtime options for sphere exit validation (energy cut only; no arbitrary caps).
    fn sphere_exit_runtime(_primary: ParticleType, _rustino_void: bool) -> Mc3dRuntimeOptions {
        Mc3dRuntimeOptions::default()
    }

    fn radius_tag_cm(radius_cm: f64) -> String {
        if (radius_cm - radius_cm.round()).abs() < 1e-6 && radius_cm >= 1.0 {
            format!("{:.0}", radius_cm)
        } else {
            format!("{:.3}", radius_cm).replace('.', "p")
        }
    }

    fn case_id_for(
        rustino_void: bool,
        particle_str: &str,
        energy_mev: f64,
        radius_cm: f64,
        material_label: &str,
    ) -> String {
        let rtag = radius_tag_cm(radius_cm);
        if rustino_void {
            format!("sphere_point_void_{particle_str}_{energy_mev}mev_r{rtag}cm")
        } else {
            let mat = material_label.to_lowercase();
            format!("sphere_point_{mat}_{particle_str}_{energy_mev}mev_r{rtag}cm")
        }
    }

    /// Sphere outer surface area 4πr² [cm²].
    pub fn sphere_surface_area_cm2(radius_cm: f64) -> f64 {
        4.0 * std::f64::consts::PI * radius_cm * radius_cm
    }

    /// Outward scalar flux [#/(cm²·source)] from integrated surface current [#/source].
    pub fn surface_flux_from_current_per_source(current_per_source: f64, radius_cm: f64) -> f64 {
        let area = sphere_surface_area_cm2(radius_cm);
        if area > 0.0 {
            current_per_source / area
        } else {
            f64::NAN
        }
    }

    #[derive(Debug, Clone)]
    pub struct SpeciesExitMetrics {
        pub species: &'static str,
        /// Integrated outward surface current [#/source] (sum of T-Cross eng bins).
        pub integrated_current_per_source: f64,
        /// Surface scalar flux [#/(cm²·source)] = current / (4πr²).
        pub integrated_flux_per_source: f64,
        pub peak_bin_index: Option<usize>,
        /// Peak eng-bin outward current [#/source].
        pub peak_bin_current: f64,
        /// Peak eng-bin outward flux [#/(cm²·source)].
        pub peak_bin_flux: f64,
        /// Geometric-mean peak energy [MeV] (from eng-bin edges).
        pub peak_energy_mev: Option<f64>,
        /// Per-group outward current [#/src] on the species block (SRTC only).
        pub group_current_per_source: Option<Vec<f64>>,
        pub group_lo: Option<usize>,
        /// PHITS flux rebinned onto the same multigroup mesh, integrated to J [#/src].
        pub phits_rebinned_j_per_src: Option<f64>,
        /// L2 difference [%] between rebinned PHITS and SRTC per-group currents.
        pub spectrum_l2_rel_pct: Option<f64>,
    }

    impl SpeciesExitMetrics {
        /// Back-compat alias for integrated outward current.
        pub fn integrated_per_source(&self) -> f64 {
            self.integrated_current_per_source
        }
    }

    #[derive(Debug, Clone)]
    pub struct SphereExitCompareRow {
        pub case_id: String,
        pub radius_cm: f64,
        pub rustino_void: bool,
        pub energy_mev: f64,
        pub primary_particle: String,
        pub n_histories: usize,
        pub phits: Vec<SpeciesExitMetrics>,
        pub srtc: Vec<SpeciesExitMetrics>,
        pub escape_fraction_srtc: f64,
        pub escape_fraction_phits: f64,
    }

    fn peak_from_bins(bins: &[f64]) -> (Option<usize>, f64) {
        let mut best_i = None;
        let mut best_v = 0.0;
        for (i, &v) in bins.iter().enumerate() {
            if v > best_v {
                best_v = v;
                best_i = Some(i);
            }
        }
        (best_i, best_v)
    }

    fn metrics_from_phits_flux_bins(
        species: &'static str,
        bins: &[f64],
        radius_cm: f64,
        eng_path: &Path,
    ) -> SpeciesExitMetrics {
        let flux_per_source: f64 = bins.iter().sum();
        let current_per_source = flux_per_source * sphere_surface_area_cm2(radius_cm);
        let (peak_bin_index, peak_bin_flux) = peak_from_bins(bins);
        let peak_energy_mev =
            peak_bin_index.and_then(|i| peak_energy_mev_from_phits_eng(eng_path, i));
        SpeciesExitMetrics {
            species,
            integrated_current_per_source: current_per_source,
            integrated_flux_per_source: flux_per_source,
            peak_bin_index,
            peak_bin_current: peak_bin_flux * sphere_surface_area_cm2(radius_cm),
            peak_bin_flux,
            peak_energy_mev,
            group_current_per_source: None,
            group_lo: None,
            phits_rebinned_j_per_src: None,
            spectrum_l2_rel_pct: None,
        }
    }

    fn phits_species_metrics(
        case_out: &Path,
        _phits_maxcas: usize,
        radius_cm: f64,
    ) -> Result<Vec<SpeciesExitMetrics>> {
        let mut out = Vec::new();
        for (species, file) in [
            ("electron", "cross_exit_electron.out"),
            ("photon", "cross_exit_photon.out"),
            ("proton", "cross_exit_proton.out"),
            ("neutron", "cross_exit_neutron.out"),
        ] {
            let path = case_out.join(file);
            if path.is_file() {
                let bins = parse_cross_exit_eng_bins(&path)?;
                if bins.iter().any(|v| *v != 0.0) {
                    out.push(metrics_from_phits_flux_bins(
                        species, &bins, radius_cm, &path,
                    ));
                }
            }
        }
        Ok(out)
    }

    fn enrich_spectrum_mesh_compare(
        phits: &mut [SpeciesExitMetrics],
        srtc: &mut [SpeciesExitMetrics],
        case_out: &Path,
        radius_cm: f64,
        mg: &MultigroupData,
        material: MaterialKind,
    ) -> Result<()> {
        let m = mg
            .material(material.id())
            .with_context(|| format!("{material} multigroup layout"))?;
        let ge: Vec<f64> = m.group_energies().iter().map(|e_ev| e_ev / 1.0e6).collect();
        let area = sphere_surface_area_cm2(radius_cm);

        for (species, lo, hi) in [
            ("electron", 0usize, m.n_e()),
            ("photon", m.n_e(), m.n_e() + m.n_g()),
        ] {
            let path = case_out.join(format!("cross_exit_{species}.out"));
            let bins = parse_cross_exit_eng_bins(&path)?;
            let edges = parse_cross_exit_eng_bin_edges(&path)?;
            if bins.is_empty() || edges.is_empty() {
                continue;
            }
            let rebinned_flux = rebin_phits_eng_flux_onto_mg_groups(&bins, &edges, lo, hi, &ge);
            let rebinned_j = rebinned_flux.iter().sum::<f64>() * area;
            let rebinned_j_vec: Vec<f64> = rebinned_flux.iter().map(|f| f * area).collect();

            if let Some(ph) = phits.iter_mut().find(|m| m.species == species) {
                ph.phits_rebinned_j_per_src = Some(rebinned_j);
            }
            if let Some(sr) = srtc.iter_mut().find(|m| m.species == species) {
                if let Some(srtc_groups) = &sr.group_current_per_source {
                    sr.spectrum_l2_rel_pct =
                        Some(spectrum_current_l2_rel_pct(&rebinned_j_vec, srtc_groups));
                }
            }
        }
        Ok(())
    }

    fn split_histories_across_workers(total: usize, workers: usize) -> Vec<usize> {
        let workers = workers.max(1);
        let base = total / workers;
        let rem = total % workers;
        (0..workers)
            .map(|i| base + usize::from(i < rem))
            .filter(|&n| n > 0)
            .collect()
    }

    fn merge_surface_detector_banks(banks: &[DetectorBank]) -> DetectorBank {
        let mut merged = banks[0].clone();
        for bank in banks.iter().skip(1) {
            merged.merge_history_stats(bank);
            for (m, d) in merged
                .surface_detectors
                .iter_mut()
                .zip(bank.surface_detectors.iter())
            {
                for side in 0..2 {
                    for (a, b) in m.current_tally[side]
                        .iter_mut()
                        .zip(d.current_tally[side].iter())
                    {
                        *a += *b;
                    }
                }
            }
        }
        merged
    }

    fn build_sphere_exit_runner(
        radius_cm: f64,
        rustino_void: bool,
        energy_mev: f64,
        primary: ParticleType,
        n_histories: usize,
        mg: &MultigroupData,
        tables: &PhysicsTables,
        brems_off: bool,
        material: MaterialKind,
    ) -> Result<(WorkflowRunner, f64)> {
        let (geometry, layout) = build_solid_sphere_geometry(radius_cm, material, rustino_void);
        let al_m = mg
            .material(material.id())
            .with_context(|| format!("{material} multigroup layout"))?;
        let n_groups = al_m.n_total;
        let surface_area = sphere_surface_area_cm2(layout.radius_cm);

        let mut bank = DetectorBank::new();
        for (id, species) in [
            (1usize, ParticleType::Electron),
            (2, ParticleType::Photon),
            (3, ParticleType::Proton),
            (4, ParticleType::Neutron),
        ] {
            let mut det = SurfaceDetector::new(
                id,
                format!("exit_{species}"),
                layout.outer_surface_id,
                n_groups,
            );
            det.n_sides = SurfaceSide::Outward;
            det.surface_area = surface_area;
            det.species_filter = Some(species);
            bank.surface_detectors.push(det);
        }

        let config = TransportConfig {
            mesh_tallies: Vec::new(),
            charging: Default::default(),
            displacement_damage: Default::default(),
            seed: None,
            mode: TransportMode::Forward,
            workflow: WorkflowMode::PureForward,
            n_histories,
            geometry_path: PathBuf::from("sphere_exit.mcnp"),
            xs_path: PathBuf::from("data"),
            source_path: PathBuf::from("data"),
            output_path: PathBuf::from("sphere_exit.h5"),
            track_output: None,
            forward_source: None,
            source_sampling: HistorySamplingMode::Population,
            weight: WeightConfig::default(),
        };
        let mut xs = MultigroupXs::for_species(mg, primary)?;
        if brems_off && primary == ParticleType::Electron {
            xs = xs.with_material(
                material.id() as usize,
                crate::mc3d::mgxs::zero_electron_brems(al_m),
            );
        }
        let mut runner =
            WorkflowRunner::new(config, geometry, Box::new(xs), Some(tables.clone()), bank);
        sphere_exit_runtime(primary, rustino_void).apply_to_runner(&mut runner);
        runner.forward_isotropic_point = Some(IsotropicPointSource::new(
            geometry::DVec3::ZERO,
            energy_mev,
            1.0,
            primary,
        ));
        runner.particle_type = primary;
        Ok((runner, layout.radius_cm))
    }

    fn metrics_from_surface_detectors(
        detectors: &[SurfaceDetector],
        n_histories: usize,
        radius_cm: f64,
        al_m: &srtc_data::MultigroupMatrices,
    ) -> (Vec<SpeciesExitMetrics>, f64) {
        let group_energies_mev: Vec<f64> = al_m
            .group_energies()
            .iter()
            .map(|e_ev| e_ev / 1.0e6)
            .collect();

        let species_block = |name: &str| -> (usize, usize) {
            match name {
                "electron" => (0, al_m.n_e()),
                "photon" => (al_m.n_e(), al_m.n_e() + al_m.n_g()),
                "neutron" => (al_m.n_e() + al_m.n_g(), al_m.neutron_end()),
                _ => (al_m.n_e() + al_m.n_g(), al_m.neutron_end()),
            }
        };

        let mut metrics = Vec::new();
        let mut total_escape = 0.0;
        for det in detectors {
            let name = det.name.as_str();
            let species = if name.contains("electron") {
                "electron"
            } else if name.contains("photon") {
                "photon"
            } else if name.contains("neutron") {
                "neutron"
            } else {
                "proton"
            };
            let (blo, bhi) = species_block(species);
            let outward: f64 = det.current_tally[1].iter().sum();
            let current_per_source = outward / n_histories as f64;
            let flux_per_source =
                surface_flux_from_current_per_source(current_per_source, radius_cm);
            total_escape += current_per_source;
            let (peak_bin_index, peak_bin_raw) = peak_from_bins(&det.current_tally[1]);
            let peak_current = peak_bin_raw / n_histories as f64;
            let peak_flux = surface_flux_from_current_per_source(peak_current, radius_cm);
            let peak_energy_mev = peak_bin_index.and_then(|i| {
                group_energies_mev
                    .get(i)
                    .copied()
                    .filter(|e| e.is_finite() && *e > 0.0)
            });
            let group_current_per_source: Vec<f64> = det.current_tally[1][blo..bhi]
                .iter()
                .map(|v| v / n_histories as f64)
                .collect();
            metrics.push(SpeciesExitMetrics {
                species,
                integrated_current_per_source: current_per_source,
                integrated_flux_per_source: flux_per_source,
                peak_bin_index,
                peak_bin_current: peak_current,
                peak_bin_flux: peak_flux,
                peak_energy_mev,
                group_current_per_source: Some(group_current_per_source),
                group_lo: Some(blo),
                phits_rebinned_j_per_src: None,
                spectrum_l2_rel_pct: None,
            });
        }
        (metrics, total_escape)
    }

    fn run_srtc_sphere_exit(
        radius_cm: f64,
        rustino_void: bool,
        energy_mev: f64,
        primary: ParticleType,
        n_histories: usize,
        seed: u64,
        mg: &MultigroupData,
        tables: &PhysicsTables,
        brems_off: bool,
        history_jobs: usize,
        material: MaterialKind,
    ) -> Result<(Vec<SpeciesExitMetrics>, f64)> {
        let al_m = mg
            .material(material.id())
            .with_context(|| format!("{material} multigroup layout"))?;

        let detectors = if history_jobs <= 1 {
            let (mut runner, _) = build_sphere_exit_runner(
                radius_cm,
                rustino_void,
                energy_mev,
                primary,
                n_histories,
                mg,
                tables,
                brems_off,
                material,
            )?;
            let mut rng = ChaCha8Rng::seed_from_u64(seed);
            runner.run(&mut rng);
            runner.detectors.surface_detectors
        } else {
            let chunks = split_histories_across_workers(n_histories, history_jobs);
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(chunks.len())
                .build()
                .context("building rayon thread pool for SRTC sphere histories")?;
            let banks: Vec<DetectorBank> = pool.install(|| {
                chunks
                    .par_iter()
                    .enumerate()
                    .map(|(worker, &chunk_histories)| {
                        let (mut runner, _) = build_sphere_exit_runner(
                            radius_cm,
                            rustino_void,
                            energy_mev,
                            primary,
                            chunk_histories,
                            mg,
                            tables,
                            brems_off,
                            material,
                        )?;
                        let chunk_seed = seed.wrapping_add(worker as u64).wrapping_mul(1_000_003);
                        let mut rng = ChaCha8Rng::seed_from_u64(chunk_seed);
                        runner.run(&mut rng);
                        Ok(runner.detectors)
                    })
                    .collect::<Result<Vec<_>>>()
            })?;
            merge_surface_detector_banks(&banks).surface_detectors
        };

        Ok(metrics_from_surface_detectors(
            &detectors,
            n_histories,
            radius_cm,
            al_m,
        ))
    }

    fn generate_deck(
        phits_fwd: &Path,
        deck_path: &Path,
        energy_mev: f64,
        particle: &str,
        radius_cm: f64,
        rustino_void: bool,
        maxcas: usize,
        material: &str,
    ) -> Result<()> {
        let script = phits_fwd.join("phits_sphere_point_gen.py");
        if let Some(parent) = deck_path.parent() {
            std::fs::create_dir_all(parent)?;
        }
        let status = Command::new("python3")
            .arg(&script)
            .arg("--energy-mev")
            .arg(energy_mev.to_string())
            .arg("--particle")
            .arg(particle)
            .arg("--radius-cm")
            .arg(radius_cm.to_string())
            .arg("--material")
            .arg(material)
            .arg("--maxcas")
            .arg(maxcas.to_string())
            .args(rustino_void.then_some("--rustino-void"))
            .arg("--out")
            .arg(deck_path)
            .status()
            .with_context(|| format!("generating {}", deck_path.display()))?;
        anyhow::ensure!(status.success(), "phits_sphere_point_gen failed");
        Ok(())
    }

    pub fn compare_sphere_exit_spectrum(
        phits_fwd: &Path,
        output: &Path,
        phits_sh: &Path,
        mg_data_dir: &Path,
        data_dir: &Path,
        energy_mev: f64,
        radius_cm: f64,
        rustino_void: bool,
        primary_particle: ParticleType,
        srtc_histories: usize,
        phits_maxcas: usize,
        seed: u64,
        skip_phits: bool,
        skip_srtc: bool,
        write_reports: bool,
        brems_off: bool,
        material: MaterialKind,
    ) -> Result<SphereExitCompareRow> {
        std::fs::create_dir_all(output)?;
        let particle_str = match primary_particle {
            ParticleType::Electron => "electron",
            ParticleType::Photon => "photon",
            ParticleType::Proton => "proton",
            ParticleType::Neutron => "neutron",
            _ => "proton",
        };
        let mat_label = material.to_string();
        let case_id = case_id_for(
            rustino_void,
            particle_str,
            energy_mev,
            radius_cm,
            &mat_label,
        );
        let deck_path = output.join("decks").join(format!("{case_id}.inp"));
        generate_deck(
            phits_fwd,
            &deck_path,
            energy_mev,
            particle_str,
            radius_cm,
            rustino_void,
            phits_maxcas,
            &mat_label,
        )?;

        let case_out = output.join("phits_runs").join(&case_id);
        if !skip_phits {
            if case_out.exists() {
                std::fs::remove_dir_all(&case_out)?;
            }
            run_phits_deck(phits_sh, &deck_path, &case_out)?;
        }

        let phits = if skip_phits {
            Vec::new()
        } else {
            phits_species_metrics(&case_out, phits_maxcas, radius_cm)?
        };

        let (mut srtc, escape_srtc) = if skip_srtc {
            (Vec::new(), f64::NAN)
        } else {
            let mg = MultigroupData::load(mg_data_dir)?;
            let tables = PhysicsTables::load(data_dir)?;
            run_srtc_sphere_exit(
                radius_cm,
                rustino_void,
                energy_mev,
                primary_particle,
                srtc_histories,
                seed,
                &mg,
                &tables,
                brems_off,
                1,
                material,
            )?
        };

        let mut phits = phits;
        if !skip_phits && !skip_srtc && !srtc.is_empty() {
            let mg = MultigroupData::load(mg_data_dir)?;
            enrich_spectrum_mesh_compare(
                &mut phits, &mut srtc, &case_out, radius_cm, &mg, material,
            )?;
        }

        let escape_phits = phits.iter().map(|m| m.integrated_current_per_source).sum();

        let row = SphereExitCompareRow {
            case_id: case_id.clone(),
            radius_cm,
            rustino_void,
            energy_mev,
            primary_particle: particle_str.to_string(),
            n_histories: srtc_histories,
            phits,
            srtc,
            escape_fraction_srtc: escape_srtc,
            escape_fraction_phits: escape_phits,
        };
        if write_reports {
            write_row(output, &row)?;
        }
        Ok(row)
    }

    #[derive(Debug, Clone)]
    struct SphereExitCaseSpec {
        energy_mev: f64,
        radius_cm: f64,
        rustino_void: bool,
        primary_particle: ParticleType,
        seed: u64,
        case_id: String,
        deck_path: PathBuf,
        case_out: PathBuf,
        material: MaterialKind,
    }

    fn particle_str(primary: ParticleType) -> &'static str {
        match primary {
            ParticleType::Electron => "electron",
            ParticleType::Photon => "photon",
            ParticleType::Proton => "proton",
            ParticleType::Neutron => "neutron",
            _ => "proton",
        }
    }

    const SCORED_SPECIES: &[&str] = &["electron", "photon", "proton", "neutron"];

    fn fmt_opt_usize(v: Option<usize>) -> String {
        v.map(|i| i.to_string()).unwrap_or_default()
    }

    fn fmt_opt_mev(v: Option<f64>) -> String {
        v.map(|x| format!("{x:.6}"))
            .unwrap_or_else(|| "NaN".to_string())
    }

    fn assemble_row(
        spec: &SphereExitCaseSpec,
        phits_maxcas: usize,
        srtc_histories: usize,
        skip_phits: bool,
        skip_srtc: bool,
        mg: Option<&MultigroupData>,
        tables: Option<&PhysicsTables>,
        brems_off: bool,
        history_jobs_per_case: usize,
    ) -> Result<SphereExitCompareRow> {
        let mut phits = if skip_phits {
            Vec::new()
        } else {
            phits_species_metrics(&spec.case_out, phits_maxcas, spec.radius_cm)?
        };

        let (mut srtc, escape_srtc) = if skip_srtc {
            (Vec::new(), f64::NAN)
        } else {
            let (mg, tables) = mg
                .zip(tables)
                .context("multigroup data required for SRTC sphere exit")?;
            let (metrics, escape) = run_srtc_sphere_exit(
                spec.radius_cm,
                spec.rustino_void,
                spec.energy_mev,
                spec.primary_particle,
                srtc_histories,
                spec.seed,
                mg,
                tables,
                brems_off,
                history_jobs_per_case,
                spec.material,
            )?;
            (metrics, escape)
        };

        if !skip_phits && !skip_srtc && !srtc.is_empty() {
            if let Some(mg) = mg {
                enrich_spectrum_mesh_compare(
                    &mut phits,
                    &mut srtc,
                    &spec.case_out,
                    spec.radius_cm,
                    mg,
                    spec.material,
                )?;
            }
        }

        let escape_phits = phits.iter().map(|m| m.integrated_current_per_source).sum();

        Ok(SphereExitCompareRow {
            case_id: spec.case_id.clone(),
            radius_cm: spec.radius_cm,
            rustino_void: spec.rustino_void,
            energy_mev: spec.energy_mev,
            primary_particle: particle_str(spec.primary_particle).to_string(),
            n_histories: srtc_histories,
            phits,
            srtc,
            escape_fraction_srtc: escape_srtc,
            escape_fraction_phits: escape_phits,
        })
    }

    fn compare_sphere_exit_cases_parallel(
        phits_fwd: &Path,
        output: &Path,
        phits_sh: &Path,
        mg_data_dir: &Path,
        data_dir: &Path,
        specs: &[SphereExitCaseSpec],
        srtc_histories: usize,
        phits_maxcas: usize,
        skip_phits: bool,
        skip_srtc: bool,
        jobs: usize,
        brems_off: bool,
    ) -> Result<Vec<SphereExitCompareRow>> {
        std::fs::create_dir_all(output)?;
        let decks_dir = output.join("decks");
        std::fs::create_dir_all(&decks_dir)?;

        for spec in specs {
            generate_deck(
                phits_fwd,
                &spec.deck_path,
                spec.energy_mev,
                particle_str(spec.primary_particle),
                spec.radius_cm,
                spec.rustino_void,
                phits_maxcas,
                &spec.material.to_string(),
            )?;
        }

        if !skip_phits {
            let phits_workers = resolve_jobs(Some(jobs), specs.len());
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(phits_workers)
                .build()
                .context("building rayon thread pool for PHITS sphere exit")?;
            eprintln!(
                "Running {} PHITS sphere-exit case(s) with {} worker thread(s)",
                specs.len(),
                phits_workers
            );
            pool.install(|| {
                specs.par_iter().try_for_each(|spec| {
                    if spec.case_out.exists() {
                        std::fs::remove_dir_all(&spec.case_out)?;
                    }
                    eprintln!("PHITS start: {}", spec.case_id);
                    run_phits_deck(phits_sh, &spec.deck_path, &spec.case_out)?;
                    eprintln!("PHITS done:  {}", spec.case_id);
                    Ok::<(), anyhow::Error>(())
                })
            })?;
        }

        let mg_tables = if !skip_srtc {
            Some((
                MultigroupData::load(mg_data_dir)?,
                PhysicsTables::load(data_dir)?,
            ))
        } else {
            None
        };

        let case_workers = resolve_jobs(Some(jobs), specs.len());
        let history_jobs_per_case = if skip_srtc {
            1
        } else {
            (jobs / case_workers).max(1)
        };
        if !skip_srtc {
            eprintln!(
                "Running {} SRTC sphere-exit case(s) with {} case worker(s), {} history thread(s)/case",
                specs.len(),
                case_workers,
                history_jobs_per_case
            );
        }
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(case_workers)
            .build()
            .context("building rayon thread pool for SRTC sphere exit")?;

        let mut rows: Vec<SphereExitCompareRow> = pool.install(|| {
            specs
                .par_iter()
                .map(|spec| {
                    if !skip_srtc {
                        eprintln!("SRTC start: {}", spec.case_id);
                    }
                    let row = assemble_row(
                        spec,
                        phits_maxcas,
                        srtc_histories,
                        skip_phits,
                        skip_srtc,
                        mg_tables.as_ref().map(|(mg, _)| mg),
                        mg_tables.as_ref().map(|(_, tables)| tables),
                        brems_off,
                        history_jobs_per_case,
                    )?;
                    if !skip_srtc {
                        eprintln!("SRTC done:  {}", spec.case_id);
                    }
                    Ok(row)
                })
                .collect::<Result<Vec<_>>>()
        })?;

        rows.sort_by(|a, b| {
            a.radius_cm
                .partial_cmp(&b.radius_cm)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then_with(|| a.case_id.cmp(&b.case_id))
        });
        Ok(rows)
    }

    pub fn compare_sphere_exit_radius_sweep(
        phits_fwd: &Path,
        output: &Path,
        phits_sh: &Path,
        mg_data_dir: &Path,
        data_dir: &Path,
        energy_mev: f64,
        radii_cm: &[f64],
        primary_particle: ParticleType,
        srtc_histories: usize,
        phits_maxcas: usize,
        seed: u64,
        skip_phits: bool,
        skip_srtc: bool,
        jobs: usize,
        brems_off: bool,
        material: MaterialKind,
    ) -> Result<Vec<SphereExitCompareRow>> {
        let particle = particle_str(primary_particle);
        let mat_label = material.to_string();
        let specs: Vec<SphereExitCaseSpec> = radii_cm
            .iter()
            .enumerate()
            .map(|(i, &radius_cm)| {
                let case_id = case_id_for(false, particle, energy_mev, radius_cm, &mat_label);
                SphereExitCaseSpec {
                    energy_mev,
                    radius_cm,
                    rustino_void: false,
                    primary_particle,
                    seed: seed.wrapping_add(i as u64).wrapping_add(100),
                    deck_path: output.join("decks").join(format!("{case_id}.inp")),
                    case_out: output.join("phits_runs").join(&case_id),
                    case_id,
                    material,
                }
            })
            .collect();

        let rows = compare_sphere_exit_cases_parallel(
            phits_fwd,
            output,
            phits_sh,
            mg_data_dir,
            data_dir,
            &specs,
            srtc_histories,
            phits_maxcas,
            skip_phits,
            skip_srtc,
            jobs,
            brems_off,
        )?;
        write_sweep_outputs(output, "sphere_exit_radius_sweep", &rows)?;
        Ok(rows)
    }

    const SPECIES_THICKNESS_SWEEPS: &[(&str, f64, ParticleType, &str)] = &[
        ("electron", 5.0, ParticleType::Electron, "al_electron_5mev"),
        ("proton", 10.0, ParticleType::Proton, "al_proton_10mev"),
        ("photon", 1.0, ParticleType::Photon, "al_photon_1mev"),
        ("neutron", 14.0, ParticleType::Neutron, "al_neutron_14mev"),
    ];

    pub fn compare_sphere_exit_species_thickness_sweep(
        phits_fwd: &Path,
        output: &Path,
        phits_sh: &Path,
        mg_data_dir: &Path,
        data_dir: &Path,
        srtc_histories: usize,
        phits_maxcas: usize,
        seed: u64,
        skip_phits: bool,
        skip_srtc: bool,
        jobs: usize,
        brems_off: bool,
    ) -> Result<Vec<SphereExitCompareRow>> {
        let mut specs = Vec::with_capacity(SPECIES_THICKNESS_SWEEPS.len() * DEFAULT_RADII_CM.len());
        let mut spec_index = 0u64;
        for &(particle, energy_mev, primary, _) in SPECIES_THICKNESS_SWEEPS {
            for (i, &radius_cm) in DEFAULT_RADII_CM.iter().enumerate() {
                let case_id = case_id_for(false, particle, energy_mev, radius_cm, "Al");
                specs.push(SphereExitCaseSpec {
                    energy_mev,
                    radius_cm,
                    rustino_void: false,
                    primary_particle: primary,
                    seed: seed
                        .wrapping_add(spec_index)
                        .wrapping_add(i as u64)
                        .wrapping_add(100),
                    deck_path: output.join("decks").join(format!("{case_id}.inp")),
                    case_out: output.join("phits_runs").join(&case_id),
                    case_id,
                    material: MaterialKind::Al,
                });
                spec_index += 1;
            }
        }

        let rows = compare_sphere_exit_cases_parallel(
            phits_fwd,
            output,
            phits_sh,
            mg_data_dir,
            data_dir,
            &specs,
            srtc_histories,
            phits_maxcas,
            skip_phits,
            skip_srtc,
            jobs,
            brems_off,
        )?;

        for &(particle, energy_mev, _, subdir) in SPECIES_THICKNESS_SWEEPS {
            let species_rows: Vec<SphereExitCompareRow> = rows
                .iter()
                .filter(|row| {
                    row.primary_particle == particle && (row.energy_mev - energy_mev).abs() < 1e-9
                })
                .cloned()
                .collect();
            let sub_output = output.join(subdir);
            std::fs::create_dir_all(&sub_output)?;
            write_sweep_outputs(&sub_output, "sphere_exit_radius_sweep", &species_rows)?;
        }

        Ok(rows)
    }

    fn write_sweep_outputs(output: &Path, stem: &str, rows: &[SphereExitCompareRow]) -> Result<()> {
        let csv_path = output.join(format!("{stem}.csv"));
        let md_path = output.join(format!("{stem}.md"));
        let header = "case_id,radius_cm,rustino_void,energy_mev,species,\
phits_current_per_src,phits_flux_per_src,srtc_current_per_src,srtc_flux_per_src,\
phits_peak_bin,srtc_peak_bin,phits_peak_energy_mev,srtc_peak_energy_mev,\
phits_peak_current,srtc_peak_current,phits_peak_flux,srtc_peak_flux,\
phits_rebinned_j,spectrum_l2_rel_pct,escape_phits,escape_srtc";
        let mut csv = format!("{header}\n");
        for row in rows {
            for species in SCORED_SPECIES {
                let ph = row.phits.iter().find(|m| m.species == *species);
                let sr = row.srtc.iter().find(|m| m.species == *species);
                if ph.is_none() && sr.is_none() {
                    continue;
                }
                writeln!(
                    csv,
                    "{},{},{},{},{},{:.6e},{:.6e},{:.6e},{:.6e},{},{},{},{},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e}",
                    row.case_id,
                    row.radius_cm,
                    row.rustino_void,
                    row.energy_mev,
                    species,
                    ph.map(|m| m.integrated_current_per_source)
                        .unwrap_or(f64::NAN),
                    ph.map(|m| m.integrated_flux_per_source)
                        .unwrap_or(f64::NAN),
                    sr.map(|m| m.integrated_current_per_source)
                        .unwrap_or(f64::NAN),
                    sr.map(|m| m.integrated_flux_per_source)
                        .unwrap_or(f64::NAN),
                    fmt_opt_usize(ph.and_then(|m| m.peak_bin_index)),
                    fmt_opt_usize(sr.and_then(|m| m.peak_bin_index)),
                    fmt_opt_mev(ph.and_then(|m| m.peak_energy_mev)),
                    fmt_opt_mev(sr.and_then(|m| m.peak_energy_mev)),
                    ph.map(|m| m.peak_bin_current).unwrap_or(f64::NAN),
                    sr.map(|m| m.peak_bin_current).unwrap_or(f64::NAN),
                    ph.map(|m| m.peak_bin_flux).unwrap_or(f64::NAN),
                    sr.map(|m| m.peak_bin_flux).unwrap_or(f64::NAN),
                    ph.and_then(|m| m.phits_rebinned_j_per_src)
                        .unwrap_or(f64::NAN),
                    sr.and_then(|m| m.spectrum_l2_rel_pct)
                        .unwrap_or(f64::NAN),
                    row.escape_fraction_phits,
                    row.escape_fraction_srtc,
                )?;
            }
        }
        std::fs::write(&csv_path, crate::provenance::stamp(&csv_path, &csv))?;

        let mut md = String::from("# Sphere exit radius sweep\n\n");
        md.push_str(
            "Flux [#/(cm²·src)] = outward current / (4πr²). Escape fraction uses current (expect ≈1 void).\n\n",
        );
        md.push_str("| R [cm] | species | PHITS J [/src] | SRTC J [/src] | PHITS Φ [/src/cm²] | SRTC Φ [/src/cm²] | PHITS E_peak [MeV] | SRTC E_peak [MeV] | PHITS J_peak | SRTC J_peak | escape PHITS | escape SRTC |\n");
        md.push_str("|--------|---------|---------------|---------------|------------------|------------------|-------------------|------------------|-------------|-------------|--------------|-------------|\n");
        for row in rows {
            for species in SCORED_SPECIES {
                let ph = row.phits.iter().find(|m| m.species == *species);
                let sr = row.srtc.iter().find(|m| m.species == *species);
                if ph.is_none() && sr.is_none() {
                    continue;
                }
                writeln!(
                    md,
                    "| {:.3} | {} | {:.4e} | {:.4e} | {:.4e} | {:.4e} | {} | {} | {:.4e} | {:.4e} | {:.4} | {:.4} |",
                    row.radius_cm,
                    species,
                    ph.map(|m| m.integrated_current_per_source)
                        .unwrap_or(f64::NAN),
                    sr.map(|m| m.integrated_current_per_source)
                        .unwrap_or(f64::NAN),
                    ph.map(|m| m.integrated_flux_per_source)
                        .unwrap_or(f64::NAN),
                    sr.map(|m| m.integrated_flux_per_source)
                        .unwrap_or(f64::NAN),
                    fmt_opt_mev(ph.and_then(|m| m.peak_energy_mev)),
                    fmt_opt_mev(sr.and_then(|m| m.peak_energy_mev)),
                    ph.map(|m| m.peak_bin_current).unwrap_or(f64::NAN),
                    sr.map(|m| m.peak_bin_current).unwrap_or(f64::NAN),
                    row.escape_fraction_phits,
                    row.escape_fraction_srtc,
                )?;
            }
        }
        std::fs::write(&md_path, crate::provenance::stamp(&md_path, &md))?;
        eprintln!("Wrote {} and {}", csv_path.display(), md_path.display());
        Ok(())
    }

    fn write_row(output: &Path, row: &SphereExitCompareRow) -> Result<()> {
        let csv_path = output.join("sphere_exit_spectrum.csv");
        let md_path = output.join("sphere_exit_spectrum.md");
        let header = "case_id,radius_cm,rustino_void,energy_mev,species,\
phits_current_per_src,phits_flux_per_src,srtc_current_per_src,srtc_flux_per_src,\
phits_peak_bin,srtc_peak_bin,phits_peak_energy_mev,srtc_peak_energy_mev,\
phits_peak_current,srtc_peak_current,phits_peak_flux,srtc_peak_flux,\
phits_rebinned_j,spectrum_l2_rel_pct,escape_phits,escape_srtc";
        let mut csv = if csv_path.is_file() {
            std::fs::read_to_string(&csv_path)?
        } else {
            format!("{header}\n")
        };
        if !csv.starts_with("case_id") {
            csv = format!("{header}\n{csv}");
        }
        for species in SCORED_SPECIES {
            let ph = row.phits.iter().find(|m| m.species == *species);
            let sr = row.srtc.iter().find(|m| m.species == *species);
            if ph.is_none() && sr.is_none() {
                continue;
            }
            writeln!(
                csv,
                "{},{},{},{},{},{:.6e},{:.6e},{:.6e},{:.6e},{},{},{},{},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e}",
                row.case_id,
                row.radius_cm,
                row.rustino_void,
                row.energy_mev,
                species,
                ph.map(|m| m.integrated_current_per_source)
                    .unwrap_or(f64::NAN),
                ph.map(|m| m.integrated_flux_per_source)
                    .unwrap_or(f64::NAN),
                sr.map(|m| m.integrated_current_per_source)
                    .unwrap_or(f64::NAN),
                sr.map(|m| m.integrated_flux_per_source)
                    .unwrap_or(f64::NAN),
                fmt_opt_usize(ph.and_then(|m| m.peak_bin_index)),
                fmt_opt_usize(sr.and_then(|m| m.peak_bin_index)),
                fmt_opt_mev(ph.and_then(|m| m.peak_energy_mev)),
                fmt_opt_mev(sr.and_then(|m| m.peak_energy_mev)),
                ph.map(|m| m.peak_bin_current).unwrap_or(f64::NAN),
                sr.map(|m| m.peak_bin_current).unwrap_or(f64::NAN),
                ph.map(|m| m.peak_bin_flux).unwrap_or(f64::NAN),
                sr.map(|m| m.peak_bin_flux).unwrap_or(f64::NAN),
                ph.and_then(|m| m.phits_rebinned_j_per_src)
                    .unwrap_or(f64::NAN),
                sr.and_then(|m| m.spectrum_l2_rel_pct)
                    .unwrap_or(f64::NAN),
                row.escape_fraction_phits,
                row.escape_fraction_srtc,
            )?;
        }
        std::fs::write(&csv_path, csv)?;

        let area = sphere_surface_area_cm2(row.radius_cm);
        let void_flux_expect = surface_flux_from_current_per_source(1.0, row.radius_cm);
        let mut md = String::new();
        writeln!(
            md,
            "# Sphere exit spectrum: {} (R={} cm, {} MeV {})\n",
            row.case_id, row.radius_cm, row.energy_mev, row.primary_particle
        )?;
        writeln!(
            md,
            "Isotropic point source at sphere center (1 primary / source). \
             **Current** J [#/src] = sum of outward T-Cross eng bins; \
             **flux** Φ [#/(cm²·src)] = J / (4πr²) with 4πr² = {area:.4} cm².\n"
        )?;
        if row.rustino_void {
            writeln!(
                md,
                "**Rustino void:** escape current PHITS={:.4}, SRTC={:.4} (expect ≈1.0); \
                 primary flux Φ ≈ {void_flux_expect:.4e} #/(cm²·src).\n",
                row.escape_fraction_phits, row.escape_fraction_srtc
            )?;
        }
        writeln!(
            md,
            "| species | PHITS J [/src] | SRTC J [/src] | PHITS Φ [/src/cm²] | SRTC Φ [/src/cm²] | PHITS E_peak [MeV] | SRTC E_peak [MeV] | PHITS J_peak | SRTC J_peak |"
        )?;
        writeln!(
            md,
            "|---------|---------------|---------------|------------------|------------------|-------------------|------------------|-------------|-------------|"
        )?;
        for species in SCORED_SPECIES {
            let ph = row.phits.iter().find(|m| m.species == *species);
            let sr = row.srtc.iter().find(|m| m.species == *species);
            if ph.is_none() && sr.is_none() {
                continue;
            }
            writeln!(
                md,
                "| {} | {:.4e} | {:.4e} | {:.4e} | {:.4e} | {} | {} | {:.4e} | {:.4e} |",
                species,
                ph.map(|m| m.integrated_current_per_source)
                    .unwrap_or(f64::NAN),
                sr.map(|m| m.integrated_current_per_source)
                    .unwrap_or(f64::NAN),
                ph.map(|m| m.integrated_flux_per_source).unwrap_or(f64::NAN),
                sr.map(|m| m.integrated_flux_per_source).unwrap_or(f64::NAN),
                fmt_opt_mev(ph.and_then(|m| m.peak_energy_mev)),
                fmt_opt_mev(sr.and_then(|m| m.peak_energy_mev)),
                ph.map(|m| m.peak_bin_current).unwrap_or(f64::NAN),
                sr.map(|m| m.peak_bin_current).unwrap_or(f64::NAN),
            )?;
        }
        std::fs::write(&md_path, crate::provenance::stamp(&md_path, &md))?;
        eprintln!("Wrote {}", csv_path.display());
        Ok(())
    }

    pub fn run_default_suite(
        phits_fwd: &Path,
        output: &Path,
        phits_sh: &Path,
        mg_data_dir: &Path,
        data_dir: &Path,
        seed: u64,
        skip_phits: bool,
        skip_srtc: bool,
        jobs: usize,
        brems_off: bool,
    ) -> Result<Vec<SphereExitCompareRow>> {
        let void_id = case_id_for(true, "proton", 100.0, DEFAULT_RADIUS_CM, "Al");
        let al_id = case_id_for(false, "electron", 5.0, DEFAULT_RADIUS_CM, "Al");
        let specs = [
            SphereExitCaseSpec {
                energy_mev: 100.0,
                radius_cm: DEFAULT_RADIUS_CM,
                rustino_void: true,
                primary_particle: ParticleType::Proton,
                seed,
                case_id: void_id.clone(),
                deck_path: output.join("decks").join(format!("{void_id}.inp")),
                case_out: output.join("phits_runs").join(&void_id),
                material: MaterialKind::Al,
            },
            SphereExitCaseSpec {
                energy_mev: 5.0,
                radius_cm: DEFAULT_RADIUS_CM,
                rustino_void: false,
                primary_particle: ParticleType::Electron,
                seed: seed.wrapping_add(1),
                case_id: al_id.clone(),
                deck_path: output.join("decks").join(format!("{al_id}.inp")),
                case_out: output.join("phits_runs").join(&al_id),
                material: MaterialKind::Al,
            },
        ];

        let rows = compare_sphere_exit_cases_parallel(
            phits_fwd,
            output,
            phits_sh,
            mg_data_dir,
            data_dir,
            &specs,
            DEFAULT_SRTC_HISTORIES,
            DEFAULT_PHITS_MAXCAS,
            skip_phits,
            skip_srtc,
            jobs,
            brems_off,
        )?;
        for row in &rows {
            write_row(output, row)?;
        }
        Ok(rows)
    }

    /// Sum of integrated outward current [/source] from PHITS T-Cross eng bins.
    pub fn phits_escape_fraction(
        case_out: &Path,
        phits_maxcas: usize,
        radius_cm: f64,
    ) -> Result<f64> {
        Ok(phits_species_metrics(case_out, phits_maxcas, radius_cm)?
            .iter()
            .map(|m| m.integrated_current_per_source)
            .sum())
    }

    pub fn srtc_escape_fraction(
        radius_cm: f64,
        rustino_void: bool,
        energy_mev: f64,
        primary: ParticleType,
        n_histories: usize,
        seed: u64,
        mg: &MultigroupData,
        tables: &PhysicsTables,
        brems_off: bool,
        material: MaterialKind,
    ) -> Result<f64> {
        Ok(run_srtc_sphere_exit(
            radius_cm,
            rustino_void,
            energy_mev,
            primary,
            n_histories,
            seed,
            mg,
            tables,
            brems_off,
            1,
            material,
        )?
        .1)
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        /// Cross-species collisions of a 5 MeV electron land in each group in
        /// proportion to its coupling, and happen at the coupling's share.
        #[test]
        fn cross_production_samples_the_couplings() {
            use crate::mc3d::mgxs::{CollisionKind, CrossSections, MultigroupXs};
            use crate::physics::MaterialKind;
            use rand::SeedableRng;
            use rand_chacha::ChaCha8Rng;

            let data = std::path::Path::new("data/processed/jendl-5");
            if !data.join("multigroup_coupled.h5").is_file() {
                crate::testsupport::note_skip("multigroup data unavailable");
                return;
            }
            let mg = crate::adjoint::MultigroupData::load(data).expect("mg");
            let xs = MultigroupXs::for_species(&mg, ParticleType::Electron).expect("xs");
            let material_id = MaterialKind::Al.id() as usize;
            let mode = TransportMode::Forward;
            let from = CrossSections::group_of_energy(&xs, 5.0);
            let (same, cross) = xs.reactive_macroscopic_cm1(from, material_id, mode);
            assert!(cross > 0.0, "no cross-species coupling at 5 MeV");

            let mut rng = ChaCha8Rng::seed_from_u64(99);
            let mut landed = std::collections::BTreeMap::new();
            let (n, mut made) = (100_000, 0usize);
            for _ in 0..n {
                let sample = xs.sample_collision(from, material_id, mode, &mut rng);
                if sample.kind == CollisionKind::CrossSpeciesProduction {
                    *landed.entry(sample.out_group).or_insert(0usize) += 1;
                    made += 1;
                }
            }
            let near = |count: usize, of: usize, p: f64| {
                let sigma = (p * (1.0 - p) / of as f64).sqrt();
                (count as f64 / of as f64 - p).abs() < 4.5 * sigma
            };
            let share = cross / (same + cross);
            assert!(near(made, n, share), "{made} of {n} cross, not {share}");
            let mut covered = 0.0;
            for (&to, &count) in &landed {
                let p = xs.coupling_macroscopic_cm1(from, to, material_id, mode) / cross;
                assert!(p > 0.0, "landed in uncoupled group {to}");
                covered += p;
                if p * made as f64 > 20.0 {
                    assert!(
                        near(count, made, p),
                        "group {to}: {count} of {made}, not {p}"
                    );
                }
            }
            assert!(
                covered > 0.99,
                "groups reached hold {covered} of the coupling"
            );
        }

        #[test]
        fn surface_flux_scales_with_inverse_area() {
            let r = 2.0;
            let area = sphere_surface_area_cm2(r);
            assert!((area - 4.0 * std::f64::consts::PI * r * r).abs() < 1e-12);
            let current = 1.0;
            let flux = surface_flux_from_current_per_source(current, r);
            assert!((flux * area - current).abs() < 1e-12);
            assert!((flux - 1.0 / (4.0 * std::f64::consts::PI * r * r)).abs() < 1e-12);
        }
    }
}

#[cfg(feature = "geometry_3d")]
pub use inner::*;

#[cfg(not(feature = "geometry_3d"))]
pub fn run_default_suite(
    _phits_fwd: &Path,
    _output: &Path,
    _phits_sh: &Path,
    _mg_data_dir: &Path,
    _data_dir: &Path,
    _seed: u64,
    _skip_phits: bool,
    _skip_srtc: bool,
    _jobs: usize,
    _brems_off: bool,
) -> anyhow::Result<Vec<()>> {
    anyhow::bail!("compare-sphere-exit-spectrum requires geometry_3d")
}
