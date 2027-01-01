//! Reusable rustino (zero-σ) weighting validation gate for 1D vs 3D compare harnesses.
//!
//! Run before real-particle experiments to verify source normalization and geometry
//! weighting. Forward checks the 1D transmission against 1 and the 3D track length
//! against its closed form; adjoint
//! checks 1D forward exit response vs 3D adjoint MC with [`AnalyticXs`] (zero σ).

#[cfg(feature = "geometry_3d")]
mod inner {
    use anyhow::{Context, Result};
    use std::path::Path;

    use srtc_data::MultigroupMatrices;

    use crate::adjoint::data::MultigroupData as Data;
    use crate::adjoint::MultigroupData;
    use crate::io::{HistorySamplingMode, SimulationConfig, TransportGeometry};
    use crate::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
    use crate::mc3d::detector::{DetectorBank, PointDetector};
    use crate::mc3d::mgxs::AnalyticXs;
    use crate::mc3d::slab::{
        build_shield_slab_geometry_with_mode, build_spherical_al_shell_geometry,
        sphere_volume_and_mass, thickness_cm_from_mm, SiDetectorMode,
    };
    use crate::mc3d::source::SourceSpectrum;
    use crate::mc3d::spherical_correction::SphericalExitCorrection;
    use crate::mc3d::spherical_forward_run::{
        default_si_sphere_radius_cm, solid_si_sphere_forward_mm,
    };
    use crate::mc3d::workflow::WorkflowRunner;
    use crate::mc3d::TransportMode;
    use crate::physics::{MaterialKind, ParticleKind, PhysicsTables};
    use crate::transport::{RunRequest, RunResult, TransportEngine};
    use crate::validation::mono_forward_1d_3d_compare::{
        mono_spherical4pi_config, monoenergetic_fluence,
    };
    use crate::validation::shield2dose::exit_response_to_rad;
    use crate::validation::shield2dose::{scaled_mc3d_histories, slab_fluence_scale};
    use crate::{J_PER_KG_TO_RAD, MEV_TO_J};

    const G_PER_KG: f64 = 1.0e3;
    const AL_DENSITY_G_CM3: f64 = 2.7;

    /// Default relative tolerance on 1D transmission (|T−1|). Nothing interacts;
    /// what is left is the source line's two zero edges, which draw 1 history in
    /// 1000 and score nothing (sd 0.07% at 2,000 histories).
    pub const DEFAULT_TOL_1D_TRANSMISSION_PCT: f64 = 0.5;
    /// Default relative tolerance for adjoint 1D reference vs 3D AnalyticXs MC.
    /// A straight-ahead zero-σ problem has no scatter to allow for.
    pub const DEFAULT_TOL_ADJOINT_REL_PCT: f64 = 0.5;
    /// Allowed distance of the 3D track length from its closed form, in standard
    /// errors of [`sphere_track_length_rel_sigma`].
    pub const DEFAULT_TOL_TRACK_SIGMAS: f64 = 5.0;

    /// Mean track length [cm per source particle] in a sphere of radius `r_cm`
    /// under an isotropic exterior source on a concentric sphere of radius
    /// `r_source_cm`, with nothing in the way: V/(πR²).
    pub fn sphere_track_length_closed_form(r_cm: f64, r_source_cm: f64) -> f64 {
        4.0 / 3.0 * r_cm.powi(3) / r_source_cm.powi(2)
    }

    /// Relative standard error of that mean over `n` histories. A history hits
    /// with probability p = (r/R)² and then has chord moments ⟨c⟩ = 4r/3,
    /// ⟨c²⟩ = 2r², so the variance is ⟨c²⟩/(p⟨c⟩²) − 1 = 9/(8p) − 1.
    pub fn sphere_track_length_rel_sigma(r_cm: f64, r_source_cm: f64, n: usize) -> f64 {
        let p = (r_cm / r_source_cm).powi(2);
        ((1.125 / p - 1.0) / n.max(1) as f64).sqrt()
    }

    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    pub enum RustinoGateMode {
        Forward,
        Adjoint,
    }

    #[derive(Debug, Clone)]
    pub struct RustinoGateConfig {
        pub data_dir: std::path::PathBuf,
        pub mg_data_dir: std::path::PathBuf,
        /// Primary species for Si response masking and 3D adjoint MC birth.
        pub particle: ParticleKind,
        pub energy_mev: f64,
        pub detector_thickness_cm: f64,
        pub depths_mm: Vec<f64>,
        pub histories_1d: u64,
        pub histories_3d: usize,
        pub seed: u64,
        pub mode: RustinoGateMode,
        /// Used for adjoint gate (slab vs spherical 4π).
        pub transport_geometry: TransportGeometry,
        pub tol_1d_transmission_pct: f64,
        pub tol_adjoint_rel_pct: f64,
        pub tol_track_sigmas: f64,
    }

    impl RustinoGateConfig {
        pub fn forward(
            data_dir: &Path,
            mg_data_dir: &Path,
            energy_mev: f64,
            detector_thickness_cm: f64,
            depths_mm: &[f64],
            histories_1d: u64,
            histories_3d: usize,
            seed: u64,
        ) -> Self {
            Self {
                data_dir: data_dir.to_path_buf(),
                mg_data_dir: mg_data_dir.to_path_buf(),
                particle: ParticleKind::Rustino,
                energy_mev,
                detector_thickness_cm,
                depths_mm: depths_mm.to_vec(),
                histories_1d,
                histories_3d,
                seed,
                mode: RustinoGateMode::Forward,
                transport_geometry: TransportGeometry::Spherical4Pi,
                tol_1d_transmission_pct: DEFAULT_TOL_1D_TRANSMISSION_PCT,
                tol_adjoint_rel_pct: DEFAULT_TOL_ADJOINT_REL_PCT,
                tol_track_sigmas: DEFAULT_TOL_TRACK_SIGMAS,
            }
        }

        pub fn adjoint(
            data_dir: &Path,
            mg_data_dir: &Path,
            energy_mev: f64,
            detector_thickness_cm: f64,
            depths_mm: &[f64],
            histories_3d: usize,
            seed: u64,
            transport_geometry: TransportGeometry,
        ) -> Self {
            Self {
                data_dir: data_dir.to_path_buf(),
                mg_data_dir: mg_data_dir.to_path_buf(),
                particle: ParticleKind::Rustino,
                energy_mev,
                detector_thickness_cm,
                depths_mm: depths_mm.to_vec(),
                histories_1d: 2_000,
                histories_3d,
                seed,
                mode: RustinoGateMode::Adjoint,
                transport_geometry,
                tol_1d_transmission_pct: DEFAULT_TOL_1D_TRANSMISSION_PCT,
                tol_adjoint_rel_pct: DEFAULT_TOL_ADJOINT_REL_PCT,
                tol_track_sigmas: DEFAULT_TOL_TRACK_SIGMAS,
            }
        }
    }

    #[derive(Debug, Clone)]
    pub struct RustinoGateDepthResult {
        pub shield_mm: f64,
        pub fluence_1d_corrected: f64,
        pub track_length_3d: f64,
        /// Track length over its closed form; 1 for a correct source and tally.
        pub transmission_3d_est: f64,
        /// Relative standard error expected of `transmission_3d_est`.
        pub transmission_3d_sigma: f64,
        pub rel_transmission_3d_vs_1d_pct: f64,
        pub adj_1d_ref_rad: f64,
        pub adj_3d_rad: f64,
        pub rel_adjoint_3d_vs_1d_pct: f64,
        pub passed: bool,
    }

    #[derive(Debug, Clone)]
    pub struct RustinoGateReport {
        pub mode: RustinoGateMode,
        pub passed: bool,
        pub depths: Vec<RustinoGateDepthResult>,
        pub failures: Vec<String>,
    }

    impl RustinoGateReport {
        pub fn print_summary(&self) {
            match self.mode {
                RustinoGateMode::Forward => {
                    println!("\n=== Rustino preflight (forward weighting) ===");
                    for d in &self.depths {
                        let status = if d.passed { "PASS" } else { "FAIL" };
                        println!(
                            "  Al {:>6.1} mm  1D T={:.4e}  3D track={:.4e}  T={:.4} ± {:.4}  [{status}]",
                            d.shield_mm,
                            d.fluence_1d_corrected,
                            d.track_length_3d,
                            d.transmission_3d_est,
                            d.transmission_3d_sigma,
                        );
                    }
                }
                RustinoGateMode::Adjoint => {
                    println!("\n=== Rustino preflight (adjoint normalization) ===");
                    for d in &self.depths {
                        let status = if d.passed { "PASS" } else { "FAIL" };
                        println!(
                            "  Al {:>6.1} mm  1D ref={:.4e}  3D adj={:.4e}  Δ={:+.1}%  [{status}]",
                            d.shield_mm, d.adj_1d_ref_rad, d.adj_3d_rad, d.rel_adjoint_3d_vs_1d_pct,
                        );
                    }
                }
            }
            if self.passed {
                println!("Rustino preflight: PASS");
            } else {
                println!("Rustino preflight: FAIL");
                for f in &self.failures {
                    eprintln!("  - {f}");
                }
            }
        }
    }

    fn shield_g_cm2_from_mm(shield_mm: f64) -> f64 {
        shield_mm * AL_DENSITY_G_CM3 / 10.0
    }

    fn fluence_1d_from_run(run: &RunResult, particle: ParticleKind) -> f64 {
        run.spectrum_rows
            .iter()
            .filter(|row| row.particle == Some(particle))
            .map(|row| row.weighted_counts)
            .sum()
    }

    /// Zero-σ 1D transport: Rustino for fluence (σ-independent transmission).
    fn run_1d_zero_sigma(
        config: &SimulationConfig,
        shield_g_cm2: f64,
        histories: u64,
        seed: u64,
    ) -> Result<RunResult> {
        let engine = TransportEngine::new(config.clone())?;
        engine
            .run(RunRequest::new(
                shield_g_cm2,
                histories,
                HistorySamplingMode::Population,
                seed,
            ))
            .context("1-D zero-σ transport for preflight")
    }

    fn config_for_geometry(
        particle: ParticleKind,
        energy_mev: f64,
        data_dir: &Path,
        detector_thickness_cm: f64,
        geometry: TransportGeometry,
    ) -> SimulationConfig {
        let mut config =
            mono_spherical4pi_config(particle, energy_mev, data_dir, detector_thickness_cm);
        config.transport.geometry = geometry;
        config
    }

    fn si_response_at_energy(
        m: &MultigroupMatrices,
        tables: &PhysicsTables,
        particle: ParticleKind,
        energy_mev: f64,
        detector_areal_g_cm2: f64,
    ) -> f64 {
        let r = Data::si_detector_response(m, tables, detector_areal_g_cm2);
        let (base, gs) = match particle {
            ParticleKind::Electron => (m.electron_base(), Data::electron_structure(m)),
            ParticleKind::Photon => (m.photon_base(), Data::photon_structure(m)),
            _ => (m.hadron_base(), Data::hadron_structure(m)),
        };
        for g in 0..gs.n_groups() {
            let (lo_ev, hi_ev) = gs.group_bounds(g);
            let lo = lo_ev / 1.0e6;
            let hi = hi_ev / 1.0e6;
            if energy_mev >= lo && energy_mev < hi {
                return r[base + g];
            }
        }
        r[base]
    }

    fn exit_response_from_1d_zero_sigma(
        fluence_1d_corrected: f64,
        m: &MultigroupMatrices,
        tables: &PhysicsTables,
        particle: ParticleKind,
        energy_mev: f64,
        detector_areal_g_cm2: f64,
    ) -> f64 {
        let r = si_response_at_energy(m, tables, particle, energy_mev, detector_areal_g_cm2);
        fluence_1d_corrected * r
    }

    fn run_3d_zero_sigma_adjoint_mc(
        particle: ParticleKind,
        shield_mm: f64,
        energy_mev: f64,
        mg: &MultigroupData,
        tables: &PhysicsTables,
        detector_thickness_cm: f64,
        n_histories: usize,
        seed: u64,
        output_stub: &Path,
        spherical: bool,
        fluence_scale: f64,
    ) -> Result<f64> {
        use rand::SeedableRng;
        use rand_chacha::ChaCha8Rng;

        let al_m = mg
            .material(MaterialKind::Al.id())
            .context("Al multigroup data missing")?;
        let detector_areal = MaterialKind::Si.density_g_cm3() * detector_thickness_cm;
        let r_val = si_response_at_energy(al_m, tables, particle, energy_mev, detector_areal);
        // AnalyticXs is single-group; keep source, detector, and XS aligned on one bin.
        let n_groups = 1;
        let r_si = vec![r_val];

        let (geometry, source_region, detector_pos, direction_toward, exit_correction) =
            if spherical {
                let thickness_cm = thickness_cm_from_mm(shield_mm);
                let (geometry, layout) = build_spherical_al_shell_geometry(thickness_cm, 100.0);
                let ec = SphericalExitCorrection::al_shell_mm(
                    shield_mm,
                    layout.void_region,
                    layout.shield_region,
                    tables.clone(),
                );
                (
                    geometry,
                    layout.source_region,
                    layout.detector_position,
                    None,
                    Some(ec),
                )
            } else {
                let shield_cm = shield_mm / 10.0;
                let (geometry, layout) = build_shield_slab_geometry_with_mode(
                    shield_cm,
                    detector_thickness_cm,
                    50.0,
                    SiDetectorMode::Thin,
                );
                (
                    geometry,
                    layout.source_region,
                    layout.detector_position,
                    Some(geometry::DVec3::NEG_Z),
                    None,
                )
            };

        let mut bank = DetectorBank::new();
        bank.point_detectors.push(PointDetector::new(
            1,
            if spherical { "center" } else { "Si" },
            detector_pos,
            n_groups,
        ));

        let source =
            SourceSpectrum::uniform_single_group(fluence_scale, energy_mev, Some(source_region));

        let config = TransportConfig {
            mesh_tallies: Vec::new(),
            charging: Default::default(),
            displacement_damage: Default::default(),
            seed: None,
            mode: TransportMode::Adjoint,
            workflow: WorkflowMode::PureAdjoint,
            n_histories,
            geometry_path: output_stub.join("rustino_gate_stub.mcnp"),
            xs_path: output_stub.to_path_buf(),
            source_path: output_stub.to_path_buf(),
            output_path: output_stub.join("rustino_gate_stub.h5"),
            track_output: None,
            forward_source: None,
            source_sampling: HistorySamplingMode::Population,
            weight: WeightConfig {
                detector_response: r_si,
                weight_diagnostics: false,
                ..WeightConfig::default()
            },
        };

        let xs = AnalyticXs::single_group(0.0, 0.0);
        let mut runner = WorkflowRunner::new(config, geometry, Box::new(xs), None, bank);
        runner.source_spectrum = Some(source);
        runner.particle_type = particle;
        runner.adjoint_direction_toward = direction_toward;
        runner.exit_correction = exit_correction;

        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let result = runner.run(&mut rng);
        let n = n_histories.max(1) as f64;
        let mean_score = result.weight_diag.adjoint_score_sum / n;
        Ok(mean_score * MEV_TO_J * G_PER_KG * J_PER_KG_TO_RAD)
    }

    fn rel_err_pct(computed: f64, reference: f64) -> f64 {
        if !computed.is_finite() || !reference.is_finite() || reference == 0.0 {
            f64::NAN
        } else {
            100.0 * (computed - reference) / reference
        }
    }

    pub fn run_rustino_weighting_check(config: &RustinoGateConfig) -> Result<RustinoGateReport> {
        let mg = MultigroupData::load(&config.mg_data_dir)?;
        let tables = PhysicsTables::load(&config.data_dir)?;
        let al_m = mg
            .material(MaterialKind::Al.id())
            .ok_or_else(|| anyhow::anyhow!("Al multigroup data missing"))?;
        let detector_areal = MaterialKind::Si.density_g_cm3() * config.detector_thickness_cm;
        let fluence_scale = slab_fluence_scale(config.transport_geometry);

        let mut depths = Vec::new();
        let mut failures = Vec::new();

        match config.mode {
            RustinoGateMode::Forward => {
                let si_radius_cm = default_si_sphere_radius_cm(config.detector_thickness_cm);
                let (si_volume_cm3, _) =
                    sphere_volume_and_mass(si_radius_cm, MaterialKind::Si.density_g_cm3());
                let fluence = monoenergetic_fluence(config.energy_mev);
                let sim_config = config_for_geometry(
                    ParticleKind::Rustino,
                    config.energy_mev,
                    &config.data_dir,
                    config.detector_thickness_cm,
                    TransportGeometry::Spherical4Pi,
                );

                for (depth_index, &shield_mm) in config.depths_mm.iter().enumerate() {
                    let shield_g_cm2 = shield_g_cm2_from_mm(shield_mm);
                    let task_seed = config
                        .seed
                        .wrapping_add((config.energy_mev * 1000.0) as u64)
                        .wrapping_add(depth_index as u64);
                    let n_3d =
                        scaled_mc3d_histories(config.particle, shield_mm, config.histories_3d);

                    let run_1d = run_1d_zero_sigma(
                        &sim_config,
                        shield_g_cm2,
                        config.histories_1d,
                        task_seed,
                    )?;
                    let fwd_3d = solid_si_sphere_forward_mm(
                        shield_mm,
                        si_radius_cm,
                        &fluence,
                        config.particle,
                        &mg,
                        &tables,
                        &config.data_dir,
                        n_3d,
                        task_seed.wrapping_add(1),
                        true,
                        None,
                        HistorySamplingMode::Population,
                    )?;

                    let fluence_1d_corrected = fluence_1d_from_run(&run_1d, ParticleKind::Rustino);
                    let track_length_3d = fwd_3d.flux_by_group.iter().sum::<f64>() * si_volume_cm3;
                    let r_source_cm = si_radius_cm + thickness_cm_from_mm(shield_mm);
                    let transmission_3d_est = track_length_3d
                        / sphere_track_length_closed_form(si_radius_cm, r_source_cm);
                    let sigma = sphere_track_length_rel_sigma(si_radius_cm, r_source_cm, n_3d);
                    let rel_trans = rel_err_pct(transmission_3d_est, fluence_1d_corrected);

                    let mut depth_passed = true;
                    let tol = config.tol_1d_transmission_pct / 100.0;
                    if !fluence_1d_corrected.is_finite() || (fluence_1d_corrected - 1.0).abs() > tol
                    {
                        depth_passed = false;
                        failures.push(format!(
                            "Al {shield_mm:.1} mm: 1D corrected transmission \
                             {fluence_1d_corrected:.4e} not within ±{:.1}% of 1.0",
                            config.tol_1d_transmission_pct
                        ));
                    }
                    // Negated so that a NaN fails.
                    if !((transmission_3d_est - 1.0).abs() <= config.tol_track_sigmas * sigma) {
                        depth_passed = false;
                        failures.push(format!(
                            "Al {shield_mm:.1} mm: 3D track length {track_length_3d:.4e} cm is \
                             {transmission_3d_est:.4} ± {sigma:.4} of V/(πR²)"
                        ));
                    }

                    depths.push(RustinoGateDepthResult {
                        shield_mm,
                        fluence_1d_corrected,
                        track_length_3d,
                        transmission_3d_est,
                        transmission_3d_sigma: sigma,
                        rel_transmission_3d_vs_1d_pct: rel_trans,
                        adj_1d_ref_rad: f64::NAN,
                        adj_3d_rad: f64::NAN,
                        rel_adjoint_3d_vs_1d_pct: f64::NAN,
                        passed: depth_passed,
                    });
                }
            }
            RustinoGateMode::Adjoint => {
                // Zero-σ transmission is species-independent; Rustino 1D fluence ×
                // particle-specific Si response forms the adjoint reference.
                let sim_config = config_for_geometry(
                    ParticleKind::Rustino,
                    config.energy_mev,
                    &config.data_dir,
                    config.detector_thickness_cm,
                    config.transport_geometry,
                );
                let stub = config.data_dir.join(".rustino_gate_stub");

                for (depth_index, &shield_mm) in config.depths_mm.iter().enumerate() {
                    let shield_g_cm2 = shield_g_cm2_from_mm(shield_mm);
                    let task_seed = config
                        .seed
                        .wrapping_add((config.energy_mev * 1000.0) as u64)
                        .wrapping_add(depth_index as u64);
                    let n_3d =
                        scaled_mc3d_histories(config.particle, shield_mm, config.histories_3d);

                    let run_1d = run_1d_zero_sigma(
                        &sim_config,
                        shield_g_cm2,
                        config.histories_1d,
                        task_seed,
                    )?;
                    let fluence_1d_corrected = fluence_1d_from_run(&run_1d, ParticleKind::Rustino);
                    let exit_response = exit_response_from_1d_zero_sigma(
                        fluence_1d_corrected,
                        al_m,
                        &tables,
                        config.particle,
                        config.energy_mev,
                        detector_areal,
                    );
                    let adj_1d_ref = exit_response_to_rad(exit_response, fluence_scale);

                    let adj_3d = run_3d_zero_sigma_adjoint_mc(
                        config.particle,
                        shield_mm,
                        config.energy_mev,
                        &mg,
                        &tables,
                        config.detector_thickness_cm,
                        n_3d,
                        task_seed.wrapping_add(1),
                        &stub,
                        config.transport_geometry == TransportGeometry::Spherical4Pi,
                        fluence_scale,
                    )?;

                    let rel_adj = rel_err_pct(adj_3d, adj_1d_ref);
                    let mut depth_passed = true;
                    if !adj_1d_ref.is_finite() || adj_1d_ref <= 0.0 {
                        depth_passed = false;
                        failures.push(format!(
                            "Al {shield_mm:.1} mm: invalid 1D rustino adjoint reference \
                             {adj_1d_ref:.4e}"
                        ));
                    } else if !rel_adj.is_finite() || rel_adj.abs() > config.tol_adjoint_rel_pct {
                        depth_passed = false;
                        failures.push(format!(
                            "Al {shield_mm:.1} mm: adjoint 3D vs 1D ref {rel_adj:+.1}% \
                             exceeds ±{:.1}%",
                            config.tol_adjoint_rel_pct
                        ));
                    }

                    depths.push(RustinoGateDepthResult {
                        shield_mm,
                        fluence_1d_corrected,
                        track_length_3d: f64::NAN,
                        transmission_3d_est: f64::NAN,
                        transmission_3d_sigma: f64::NAN,
                        rel_transmission_3d_vs_1d_pct: f64::NAN,
                        adj_1d_ref_rad: adj_1d_ref,
                        adj_3d_rad: adj_3d,
                        rel_adjoint_3d_vs_1d_pct: rel_adj,
                        passed: depth_passed,
                    });
                }
            }
        }

        let passed = failures.is_empty() && depths.iter().all(|d| d.passed);
        Ok(RustinoGateReport {
            mode: config.mode,
            passed,
            depths,
            failures,
        })
    }

    /// Run rustino preflight and exit non-zero on failure.
    pub fn enforce_rustino_preflight(config: &RustinoGateConfig) -> Result<()> {
        let report = run_rustino_weighting_check(config)?;
        report.print_summary();
        if !report.passed {
            anyhow::bail!(
                "rustino preflight failed ({} issue(s))",
                report.failures.len()
            );
        }
        Ok(())
    }
}

#[cfg(feature = "geometry_3d")]
pub use inner::{
    enforce_rustino_preflight, run_rustino_weighting_check, sphere_track_length_closed_form,
    sphere_track_length_rel_sigma, RustinoGateConfig, RustinoGateDepthResult, RustinoGateMode,
    RustinoGateReport, DEFAULT_TOL_1D_TRANSMISSION_PCT, DEFAULT_TOL_ADJOINT_REL_PCT,
    DEFAULT_TOL_TRACK_SIGMAS,
};

#[cfg(not(feature = "geometry_3d"))]
#[derive(Debug, Clone)]
pub struct RustinoGateConfig;

#[cfg(not(feature = "geometry_3d"))]
#[derive(Debug, Clone)]
pub struct RustinoGateReport {
    pub passed: bool,
}

#[cfg(not(feature = "geometry_3d"))]
pub fn run_rustino_weighting_check(
    _config: &RustinoGateConfig,
) -> anyhow::Result<RustinoGateReport> {
    Ok(RustinoGateReport { passed: true })
}

#[cfg(not(feature = "geometry_3d"))]
pub fn enforce_rustino_preflight(_config: &RustinoGateConfig) -> anyhow::Result<()> {
    Ok(())
}
