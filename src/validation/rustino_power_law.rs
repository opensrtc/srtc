//! Rustino (zero-σ) power-law spectrum validation: adjoint stratified birth,
//! forward 3D slab, and forward 1D FixedPerBin checks.
//!
//! See `docs/adjoint-validation-strategy.md` (L1.5).

#[cfg(feature = "geometry_3d")]
mod inner {
    use anyhow::{Context, Result};
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;
    use std::path::Path;

    use srtc_data::MultigroupMatrices;

    use crate::adjoint::MultigroupData;

    use crate::adjoint::data::MultigroupData as Data;
    use crate::io::{
        GeometryConfig, HistorySamplingMode, PhysicsConfig, ScoringConfig, SimulationConfig,
        SourceConfig, Spectrum, TransportConfig, TransportGeometry,
    };
    use crate::mc3d::config::{TransportConfig as Mc3dConfig, WeightConfig, WorkflowMode};
    use crate::mc3d::detector::{DetectorBank, PointDetector, VolumetricDetector};
    use crate::mc3d::forward_source::sample_position_in_region;
    use crate::mc3d::forward_source::{
        nonzero_groups_in_range, stratified_group_weight, stratified_history_count,
    };
    use crate::mc3d::mgxs::{AnalyticXs, CrossSections};
    use crate::mc3d::particle::Particle;
    use crate::mc3d::slab::{build_shield_slab_geometry_with_mode, SiDetectorMode};
    use crate::mc3d::source::{AdjointSource, SourceSpectrum};
    use crate::mc3d::workflow::WorkflowRunner;
    use crate::mc3d::{ParticleType, TransportMode};
    use crate::physics::{MaterialKind, ParticleKind};
    use crate::transport::{RunRequest, RunResult, TransportEngine};
    use crate::validation::shield2dose::slab_fluence_scale;
    use geometry::DVec3;

    /// Default power-law index E^(−α) for space-like test spectra.
    pub const DEFAULT_SPECTRAL_INDEX: f64 = 2.0;
    pub const DEFAULT_E_MIN_MEV: f64 = 1.0;
    pub const DEFAULT_E_MAX_MEV: f64 = 1000.0;
    pub const DEFAULT_AMPLITUDE: f64 = 1.0;
    pub const DEFAULT_TABULATION_POINTS: usize = 48;

    /// Max relative deviation from the mean (flatness / shape gate).
    pub const DEFAULT_FLAT_REL_TOL: f64 = 0.20;
    /// Max relative error on normalized power-law shape.
    pub const DEFAULT_SHAPE_REL_TOL: f64 = 0.25;

    #[derive(Debug, Clone)]
    pub struct PowerLawSpectrumConfig {
        pub spectral_index: f64,
        pub e_min_mev: f64,
        pub e_max_mev: f64,
        pub amplitude: f64,
        pub tabulation_points: usize,
    }

    impl Default for PowerLawSpectrumConfig {
        fn default() -> Self {
            Self {
                spectral_index: DEFAULT_SPECTRAL_INDEX,
                e_min_mev: DEFAULT_E_MIN_MEV,
                e_max_mev: DEFAULT_E_MAX_MEV,
                amplitude: DEFAULT_AMPLITUDE,
                tabulation_points: DEFAULT_TABULATION_POINTS,
            }
        }
    }

    #[derive(Debug, Clone)]
    pub struct RustinoPowerLawReport {
        pub adjoint_pre_norm_max_rel_dev: f64,
        pub adjoint_post_norm_shape_rel_err: f64,
        pub forward_3d_shape_rel_err: f64,
        pub forward_1d_pre_norm_max_rel_dev: f64,
        pub forward_1d_post_norm_shape_rel_err: f64,
        pub passed: bool,
        pub failures: Vec<String>,
    }

    pub fn max_rel_deviation_from_mean(values: &[f64]) -> f64 {
        let active: Vec<f64> = values
            .iter()
            .copied()
            .filter(|v| v.is_finite() && *v > 0.0)
            .collect();
        if active.len() < 2 {
            return f64::INFINITY;
        }
        let mean = active.iter().sum::<f64>() / active.len() as f64;
        if mean <= 0.0 {
            return f64::INFINITY;
        }
        active
            .iter()
            .map(|v| (v - mean).abs() / mean)
            .fold(0.0_f64, f64::max)
    }

    /// Worst relative difference between normalized shapes `a/Σa` and `b/Σb`
    /// over indices where both values are positive.
    pub fn normalized_shape_max_rel_err(a: &[f64], b: &[f64]) -> f64 {
        let n = a.len().min(b.len());
        if n == 0 {
            return f64::INFINITY;
        }
        let mut active = Vec::new();
        for i in 0..n {
            if a[i].is_finite() && b[i].is_finite() && a[i] > 0.0 && b[i] > 0.0 {
                active.push(i);
            }
        }
        if active.len() < 2 {
            return f64::INFINITY;
        }
        let sum_a: f64 = active.iter().map(|&i| a[i]).sum();
        let sum_b: f64 = active.iter().map(|&i| b[i]).sum();
        if sum_a <= 0.0 || sum_b <= 0.0 {
            return f64::INFINITY;
        }
        active
            .into_iter()
            .map(|i| {
                let na = a[i] / sum_a;
                let nb = b[i] / sum_b;
                let denom = nb.abs().max(1e-30);
                (na - nb).abs() / denom
            })
            .fold(0.0_f64, f64::max)
    }

    fn particle_block(m: &MultigroupMatrices, particle: ParticleType) -> (usize, usize) {
        match particle {
            ParticleType::Electron => (m.electron_base(), m.electron_base() + m.n_e()),
            ParticleType::Photon => (m.photon_base(), m.photon_base() + m.n_g()),
            _ => (m.hadron_base(), m.hadron_base() + m.n_h()),
        }
    }

    fn analytic_zero_xs(m: &MultigroupMatrices, particle: ParticleType) -> AnalyticXs {
        let (gs, n) = match particle {
            ParticleType::Electron => (Data::electron_structure(m), m.n_e()),
            ParticleType::Photon => (Data::photon_structure(m), m.n_g()),
            _ => (Data::hadron_structure(m), m.n_h()),
        };
        let energies: Vec<f64> = (0..n).map(|g| gs.midpoint_energy(g) / 1.0e6).collect();
        let zeros = vec![0.0; n];
        let scatter = vec![vec![0.0; n]; n];
        AnalyticXs::new(zeros, scatter, energies)
    }

    fn active_hadron_groups(source: &SourceSpectrum, lo: usize, hi: usize) -> Vec<usize> {
        nonzero_groups_in_range(&source.current, lo, hi)
    }

    /// Stratified adjoint: `histories_per_group` births per hadron group with uniform
    /// detector response. Returns per-group mean adjoint scores at the external source,
    /// indexed by BLOCK-LOCAL group (length = the particle block's group count; 0 for
    /// groups the source does not populate, which are not run).
    ///
    /// Block indexing is what callers compare against (`source.current[lo..hi]`, and
    /// the forward 3D flux, which is block-indexed too). This used to return only the
    /// active groups, compacted: harmless while every group of the block is active
    /// (uniform sources, the electron block), but the 1–1000 MeV power law leaves the
    /// four hadron groups above 1119 MeV empty (the mesh tops at 2000 MeV), so score
    /// `i` was compared against `J[i]` four groups away — an adjoint "shape error" of
    /// 3.97 for a transport that reproduced every group's J to 1.0000.
    pub fn run_adjoint_stratified_per_group(
        m: &MultigroupMatrices,
        shield_mm: f64,
        detector_thickness_cm: f64,
        source: &SourceSpectrum,
        histories_per_group: usize,
        seed: u64,
        output_stub: &Path,
        particle: ParticleType,
    ) -> Result<Vec<f64>> {
        use geometry::DVec3;

        let shield_cm = shield_mm / 10.0;
        let (geometry, layout) = build_shield_slab_geometry_with_mode(
            shield_cm,
            detector_thickness_cm,
            50.0,
            SiDetectorMode::Thin,
        );
        let (lo, hi) = particle_block(m, particle);
        let active = active_hadron_groups(source, lo, hi);
        let mut scores = vec![0.0; hi - lo];
        let mut counts = vec![0usize; hi - lo];

        let xs = analytic_zero_xs(m, particle);
        let mut bank = DetectorBank::new();
        bank.point_detectors.push(PointDetector::new(
            1,
            "Si",
            layout.detector_position,
            xs.n_groups(),
        ));

        let uniform_r: Vec<f64> = (0..xs.n_groups()).map(|_| 1.0).collect();
        let mut source = source.clone();
        source.region_id = Some(layout.source_region);

        let config = Mc3dConfig {
            mesh_tallies: Vec::new(),
            charging: Default::default(),
            displacement_damage: Default::default(),
            seed: None,
            mode: TransportMode::Adjoint,
            workflow: WorkflowMode::PureAdjoint,
            n_histories: histories_per_group,
            geometry_path: output_stub.join("rustino_pl_stub.mcnp"),
            xs_path: output_stub.to_path_buf(),
            source_path: output_stub.to_path_buf(),
            output_path: output_stub.join("rustino_pl_stub.h5"),
            track_output: None,
            forward_source: None,
            source_sampling: HistorySamplingMode::FixedPerBin,
            weight: WeightConfig {
                detector_response: uniform_r,
                adjoint_source_weight: Some(1.0),
                weight_diagnostics: false,
                ..WeightConfig::default()
            },
        };

        let mut runner = WorkflowRunner::new(config, geometry, Box::new(xs), None, bank);
        runner.source_spectrum = Some(source);
        runner.particle_type = particle;
        runner.adjoint_direction_toward = Some(DVec3::NEG_Z);

        let adjoint_source = AdjointSource::AtPointDetector {
            detector_id: 1,
            position: layout.detector_position,
        };

        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        for &g in &active {
            let local_group = g - lo;
            for _ in 0..histories_per_group {
                let mut p = adjoint_source.sample_particle(
                    local_group,
                    &runner.config.weight,
                    &runner.geometry,
                    runner.xs.as_ref(),
                    particle,
                    runner.adjoint_direction_toward,
                    &mut rng,
                );
                p.weight = 1.0;
                p.weight_birth = 1.0;
                let score = runner.run_single_history(p, &mut rng);
                scores[local_group] += score;
                counts[local_group] += 1;
            }
        }

        for (s, c) in scores.iter_mut().zip(counts.iter()) {
            if *c > 0 {
                *s /= *c as f64;
            }
        }
        Ok(scores)
    }

    /// Forward 3D rustino slab: stratified white-boundary source, point-detector flux per group.
    pub fn run_forward_3d_stratified(
        m: &MultigroupMatrices,
        shield_mm: f64,
        detector_thickness_cm: f64,
        source: &SourceSpectrum,
        histories_per_group: usize,
        seed: u64,
        output_stub: &Path,
        particle: ParticleType,
    ) -> Result<Vec<f64>> {
        let shield_cm = shield_mm / 10.0;
        let (geometry, layout) = build_shield_slab_geometry_with_mode(
            shield_cm,
            detector_thickness_cm,
            50.0,
            SiDetectorMode::Thin,
        );
        let (lo, hi) = particle_block(m, particle);
        let xs = analytic_zero_xs(m, particle);
        let group_energies: Vec<f64> = xs.group_energies.clone();

        let mut bank = DetectorBank::new();
        let mut vol =
            VolumetricDetector::new(1, "detector_void", layout.detector_region, xs.n_groups());
        vol.region_volume = 1.0;
        bank.volumetric_detectors.push(vol);

        let config = Mc3dConfig {
            mesh_tallies: Vec::new(),
            charging: Default::default(),
            displacement_damage: Default::default(),
            seed: None,
            mode: TransportMode::Forward,
            workflow: WorkflowMode::PureForward,
            n_histories: histories_per_group,
            geometry_path: output_stub.join("rustino_pl_fwd.mcnp"),
            xs_path: output_stub.to_path_buf(),
            source_path: output_stub.to_path_buf(),
            output_path: output_stub.join("rustino_pl_fwd.h5"),
            track_output: None,
            forward_source: None,
            source_sampling: HistorySamplingMode::FixedPerBin,
            weight: WeightConfig {
                weight_diagnostics: false,
                ..WeightConfig::default()
            },
        };

        let mut source = source.clone();
        source.region_id = Some(layout.source_region);

        let mut runner = WorkflowRunner::new(config, geometry, Box::new(xs), None, bank);
        runner.source_spectrum = Some(source.clone());
        runner.forward_source_region = Some(layout.source_region);
        runner.particle_type = particle;
        runner.source_group_range = Some((lo, hi));

        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let spectrum = source.clone();
        for g in nonzero_groups_in_range(&source.current, lo, hi) {
            let w = stratified_group_weight(&source.current, g, histories_per_group);
            let energy = if spectrum.group_energies.len() > g {
                spectrum.group_energies[g]
            } else {
                group_energies.get(g - lo).copied().unwrap_or(1.0)
            };
            for _ in 0..histories_per_group {
                let Some(position) =
                    sample_position_in_region(&runner.geometry, layout.source_region, &mut rng)
                else {
                    continue;
                };
                let p = Particle::new(
                    position,
                    DVec3::Z,
                    energy,
                    particle,
                    TransportMode::Forward,
                    w,
                );
                runner.run_single_history(p, &mut rng);
            }
        }

        let det = runner
            .detectors
            .volumetric_detectors
            .first()
            .context("volumetric detector missing")?;
        let n_hist =
            stratified_history_count(&source.current, (lo, hi), histories_per_group).max(1) as f64;
        Ok(det.flux.iter().map(|v| v / n_hist).collect())
    }

    pub fn zero_sigma_1d_config(
        particle: ParticleKind,
        spec: &PowerLawSpectrumConfig,
        data_dir: &Path,
        detector_thickness_cm: f64,
    ) -> SimulationConfig {
        let fluence = SourceSpectrum::power_law_fluence(
            spec.e_min_mev,
            spec.e_max_mev,
            spec.tabulation_points,
            spec.spectral_index,
            spec.amplitude,
        );
        SimulationConfig {
            source: SourceConfig {
                particle,
                spectrum_csv: "inline".to_string(),
                spectrum_unit: "differential".to_string(),
                spectrum_form: "differential".to_string(),
                spectrum_interpolation: "log_linear".to_string(),
                inline_spectrum: fluence,
                spectra: Vec::new(),
            },
            geometry: GeometryConfig {
                shield_material: MaterialKind::Al,
                detector_material: MaterialKind::Si,
                detector_thickness_cm,
                layers: Vec::new(),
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
                min_energy_mev: spec.e_min_mev * 0.5,
                geometry: TransportGeometry::StraightAhead,
                spectrum_tally_emin_mev: Some(spec.e_min_mev),
                spectrum_tally_emax_mev: Some(spec.e_max_mev),
                spectrum_tally_bins: Some(spec.tabulation_points),
                ..TransportConfig::default()
            },
            energy_groups: Default::default(),
            raytrace: None,
            raytrace_curves: Default::default(),
            raytrace_spectra: Default::default(),
            mcnp_geometry: None,
        }
    }

    fn run_forward_1d(
        config: &SimulationConfig,
        shield_g_cm2: f64,
        histories_per_bin: u64,
        seed: u64,
        sampling: HistorySamplingMode,
    ) -> Result<RunResult> {
        let engine = TransportEngine::new(config.clone())?;
        engine
            .run(RunRequest::new(
                shield_g_cm2,
                histories_per_bin,
                sampling,
                seed,
            ))
            .context("1-D rustino power-law transport")
    }

    fn spectrum_bin_integrals(config: &SimulationConfig) -> Result<Vec<f64>> {
        let spectrum = Spectrum::from_source(&config.source)?;
        Ok((0..spectrum.interval_count())
            .map(|b| spectrum.bin_integral(b))
            .collect())
    }

    pub fn rustino_1d_config(
        spec: &PowerLawSpectrumConfig,
        data_dir: &Path,
        detector_thickness_cm: f64,
    ) -> SimulationConfig {
        zero_sigma_1d_config(ParticleKind::Rustino, spec, data_dir, detector_thickness_cm)
    }

    fn particle_rows(run: &RunResult, particle: ParticleKind) -> Vec<f64> {
        run.spectrum_rows
            .iter()
            .filter(|row| row.particle == Some(particle))
            .map(|row| row.weighted_counts)
            .collect()
    }

    fn rustino_rows(run: &RunResult) -> Vec<f64> {
        particle_rows(run, ParticleKind::Rustino)
    }

    fn run_zero_sigma_power_law_checks(
        data_dir: &Path,
        spec: &PowerLawSpectrumConfig,
        shield_mm: f64,
        detector_thickness_cm: f64,
        histories_per_group: usize,
        histories_per_bin_1d: u64,
        seed: u64,
        particle: ParticleType,
    ) -> Result<RustinoPowerLawReport> {
        let mg = MultigroupData::load(data_dir)?;
        let al_m = mg
            .material(MaterialKind::Al.id())
            .context("Al multigroup data missing")?;
        let fluence_scale = slab_fluence_scale(TransportGeometry::StraightAhead);
        let stub = data_dir.join(".rustino_power_law_stub");

        let (lo, hi) = particle_block(al_m, particle);
        let power_source = SourceSpectrum::from_power_law(
            al_m,
            spec.e_min_mev,
            spec.e_max_mev,
            spec.tabulation_points,
            spec.spectral_index,
            spec.amplitude,
            particle,
            None,
            fluence_scale,
        );
        let uniform_source = SourceSpectrum::uniform_groups(al_m, particle, None);

        let expected = power_source.current[lo..hi].to_vec();

        let adj_pre = run_adjoint_stratified_per_group(
            al_m,
            shield_mm,
            detector_thickness_cm,
            &uniform_source,
            histories_per_group,
            seed,
            &stub,
            particle,
        )?;
        let adj_post = run_adjoint_stratified_per_group(
            al_m,
            shield_mm,
            detector_thickness_cm,
            &power_source,
            histories_per_group,
            seed.wrapping_add(1),
            &stub,
            particle,
        )?;

        let adj_pre_dev = max_rel_deviation_from_mean(&adj_pre);
        let adj_post_shape = normalized_shape_max_rel_err(&adj_post, &expected);

        let fwd_3d = run_forward_3d_stratified(
            al_m,
            shield_mm,
            detector_thickness_cm,
            &power_source,
            histories_per_group,
            seed.wrapping_add(2),
            &stub,
            particle,
        )?;
        let fwd_3d_shape = normalized_shape_max_rel_err(&fwd_3d, &expected);

        let sim =
            zero_sigma_1d_config(ParticleKind::Rustino, spec, data_dir, detector_thickness_cm);
        let shield_g_cm2 = shield_mm * 2.7 / 10.0;
        let run_1d = run_forward_1d(
            &sim,
            shield_g_cm2,
            histories_per_bin_1d,
            seed.wrapping_add(3),
            HistorySamplingMode::FixedPerBin,
        )?;
        let rows = rustino_rows(&run_1d);
        let bin_integrals = spectrum_bin_integrals(&sim)?;
        let n = rows.len().min(bin_integrals.len());
        let pre_norm: Vec<f64> = (0..n)
            .filter(|&i| bin_integrals[i] > 0.0 && rows[i] > 0.0)
            .map(|i| rows[i] / bin_integrals[i])
            .collect();
        let fwd_1d_pre = max_rel_deviation_from_mean(&pre_norm);
        let fwd_1d_post = normalized_shape_max_rel_err(&rows, &bin_integrals);

        let mut failures = Vec::new();
        if !adj_pre_dev.is_finite() || adj_pre_dev > DEFAULT_FLAT_REL_TOL {
            failures.push(format!(
                "adjoint pre-norm flatness {adj_pre_dev:.3} exceeds {DEFAULT_FLAT_REL_TOL:.3}"
            ));
        }
        if !adj_post_shape.is_finite() || adj_post_shape > DEFAULT_SHAPE_REL_TOL {
            failures.push(format!(
                "adjoint post-norm shape err {adj_post_shape:.3} exceeds {DEFAULT_SHAPE_REL_TOL:.3}"
            ));
        }
        if !fwd_3d_shape.is_finite() || fwd_3d_shape > DEFAULT_SHAPE_REL_TOL {
            failures.push(format!(
                "forward 3D shape err {fwd_3d_shape:.3} exceeds {DEFAULT_SHAPE_REL_TOL:.3}"
            ));
        }
        if !fwd_1d_pre.is_finite() || fwd_1d_pre > DEFAULT_FLAT_REL_TOL {
            failures.push(format!(
                "forward 1D pre-norm flatness {fwd_1d_pre:.3} exceeds {DEFAULT_FLAT_REL_TOL:.3}"
            ));
        }
        if !fwd_1d_post.is_finite() || fwd_1d_post > DEFAULT_SHAPE_REL_TOL {
            failures.push(format!(
                "forward 1D post-norm shape err {fwd_1d_post:.3} exceeds {DEFAULT_SHAPE_REL_TOL:.3}"
            ));
        }

        Ok(RustinoPowerLawReport {
            adjoint_pre_norm_max_rel_dev: adj_pre_dev,
            adjoint_post_norm_shape_rel_err: adj_post_shape,
            forward_3d_shape_rel_err: fwd_3d_shape,
            forward_1d_pre_norm_max_rel_dev: fwd_1d_pre,
            forward_1d_post_norm_shape_rel_err: fwd_1d_post,
            passed: failures.is_empty(),
            failures,
        })
    }

    /// Run the full rustino (hadron-block) power-law validation suite.
    pub fn run_rustino_power_law_checks(
        data_dir: &Path,
        spec: &PowerLawSpectrumConfig,
        shield_mm: f64,
        detector_thickness_cm: f64,
        histories_per_group: usize,
        histories_per_bin_1d: u64,
        seed: u64,
    ) -> Result<RustinoPowerLawReport> {
        run_zero_sigma_power_law_checks(
            data_dir,
            spec,
            shield_mm,
            detector_thickness_cm,
            histories_per_group,
            histories_per_bin_1d,
            seed,
            ParticleType::Rustino,
        )
    }

    /// Zero-σ electron-block power-law validation (E1.5 ladder).
    pub fn run_electron_power_law_checks(
        data_dir: &Path,
        spec: &PowerLawSpectrumConfig,
        shield_mm: f64,
        detector_thickness_cm: f64,
        histories_per_group: usize,
        histories_per_bin_1d: u64,
        seed: u64,
    ) -> Result<RustinoPowerLawReport> {
        run_zero_sigma_power_law_checks(
            data_dir,
            spec,
            shield_mm,
            detector_thickness_cm,
            histories_per_group,
            histories_per_bin_1d,
            seed,
            ParticleType::Electron,
        )
    }
}

#[cfg(feature = "geometry_3d")]
pub use inner::{
    max_rel_deviation_from_mean, normalized_shape_max_rel_err, run_adjoint_stratified_per_group,
    run_electron_power_law_checks, run_forward_3d_stratified, run_rustino_power_law_checks,
    rustino_1d_config, zero_sigma_1d_config, PowerLawSpectrumConfig, RustinoPowerLawReport,
    DEFAULT_AMPLITUDE, DEFAULT_E_MAX_MEV, DEFAULT_E_MIN_MEV, DEFAULT_FLAT_REL_TOL,
    DEFAULT_SHAPE_REL_TOL, DEFAULT_SPECTRAL_INDEX, DEFAULT_TABULATION_POINTS,
};
