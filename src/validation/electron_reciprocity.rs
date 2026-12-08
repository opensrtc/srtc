//! Forward ↔ adjoint electron dose-depth reciprocity on a matched Al slab.
//!
//! The 3-D multigroup adjoint operator is the transpose of the forward operator,
//! so for a fixed source `S` and detector response `R`:
//!
//! ```text
//!   Dose_forward(detector ← source S)  ==  Dose_adjoint(source S ← response R)
//! ```
//!
//! This is a *pure consistency* check: it must hold within Monte-Carlo statistics
//! **independent of physics fidelity**, because any physics error cancels between
//! the operator and its transpose. A flat forward/adjoint ratio across depths
//! means the adjoint transpose + dose-response/source weighting are correct; a
//! depth-dependent drift flags a real adjoint problem.
//!
//! Both legs reuse the production machinery and the same `si_detector_response`,
//! geometry builder, and slab fluence normalisation, so the absolute scales are
//! directly comparable. Electron-only (the brems-photon pass is excluded) to
//! isolate electron transport. Run with `SRTC_ELECTRON_DELTA` UNSET — the δ-ray
//! feature is forward-only and breaks the transpose symmetry.

#[cfg(feature = "geometry_3d")]
mod inner {
    use anyhow::{Context, Result};
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;
    use rayon::prelude::*;
    use std::path::Path;

    use crate::adjoint::data::MultigroupData as Data;
    use crate::adjoint::MultigroupData;
    use crate::io::HistorySamplingMode;
    use crate::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
    use crate::mc3d::detector::{DetectorBank, PointDetector, VolumetricDetector};
    use crate::mc3d::mgxs::MultigroupXs;
    use crate::mc3d::slab::{build_shield_slab_geometry_with_mode, SiDetectorMode};
    use crate::mc3d::source::SourceSpectrum;
    use crate::mc3d::workflow::WorkflowRunner;
    use crate::mc3d::{ParticleType, TransportMode};
    use crate::parallel::resolve_jobs;
    use crate::physics::{MaterialKind, PhysicsTables};
    use crate::{J_PER_KG_TO_RAD, MEV_TO_J};

    const G_PER_KG: f64 = 1.0e3;

    /// Forward Si dose proxy [MeV deposited / source, arbitrary unit mass] for a
    /// mono electron, using the **same isotropic region source and geometry as the
    /// adjoint** so the two legs share the source angular law. A volumetric
    /// track-length tally in the Si region gives the true deposited energy; the
    /// region mass is set to 1 because only the depth-normalised shape is compared.
    #[allow(clippy::too_many_arguments)]
    fn forward_electron_si_dose(
        e0_mev: f64,
        shield_mm: f64,
        mg: &MultigroupData,
        tables: &PhysicsTables,
        data_dir: &Path,
        detector_thickness_cm: f64,
        n_histories: usize,
        seed: u64,
    ) -> Result<(f64, Vec<f64>)> {
        let al_m = mg
            .material(MaterialKind::Al.id())
            .context("Al multigroup data missing")?;
        let n_groups = al_m.n_total;
        let shield_cm = shield_mm / 10.0;

        // Transport mode gives a physical Si slab (vs Thin's void+point response)
        // so the volumetric track-length tally has real material to deposit in.
        // Diagnostic (SRTC_RECIP_FWD_THIN=1): use Thin instead, so the forward measures
        // the flux in the SAME void cavity as the adjoint point response — a shared
        // observable. If shape_ratio → 1 with this + iso + CSD-off, the residual
        // under-attenuation was the Transport-vs-Thin observable mismatch, not transport.
        let fwd_mode = if std::env::var("SRTC_RECIP_FWD_THIN")
            .map(|v| v == "1")
            .unwrap_or(false)
        {
            SiDetectorMode::Thin
        } else {
            SiDetectorMode::Transport
        };
        let (geometry, layout) =
            build_shield_slab_geometry_with_mode(shield_cm, detector_thickness_cm, 50.0, fwd_mode);

        let mut bank = DetectorBank::new();
        let mut vol = VolumetricDetector::new(1, "si", layout.detector_region, n_groups);
        vol.region_volume = 1.0;
        vol.region_mass = 1.0; // shape-only: cancels in depth normalisation
        bank.volumetric_detectors.push(vol);

        // TRUE mono source: a single populated group at e0. (Do NOT use
        // `from_irene_fluence` with one point — its interpolator clamps flat to the
        // point value at every energy, producing a broadband 1 keV–100 MeV source, not
        // a line. That silently mislabeled this whole sweep; see the per-group diag.)
        let source = SourceSpectrum::mono_per_history(
            al_m,
            e0_mev,
            ParticleType::Electron,
            Some(layout.source_region),
        );

        let config = TransportConfig {
            mesh_tallies: Vec::new(),
            charging: Default::default(),
            displacement_damage: Default::default(),
            seed: None,
            mode: TransportMode::Forward,
            workflow: WorkflowMode::PureForward,
            n_histories,
            geometry_path: data_dir.join("recip_fwd.mcnp"),
            xs_path: data_dir.to_path_buf(),
            source_path: data_dir.to_path_buf(),
            output_path: data_dir.join("recip_fwd.h5"),
            track_output: None,
            forward_source: None,
            source_sampling: HistorySamplingMode::Population,
            weight: WeightConfig::default(),
        };

        let xs = MultigroupXs::for_species(mg, ParticleType::Electron)?;
        let mut runner =
            WorkflowRunner::new(config, geometry, Box::new(xs), Some(tables.clone()), bank);
        runner.source_spectrum = Some(source);
        runner.forward_source_region = Some(layout.source_region);
        runner.particle_type = ParticleType::Electron;

        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        runner.run(&mut rng);

        let det = &runner.detectors.volumetric_detectors[0];
        // De-confounded estimator: fold the forward per-group flux with the SAME
        // areal `si_detector_response` the adjoint leg seeds with, instead of the
        // volumetric energy-deposition dose. Both legs then measure the identical
        // functional ∫ φ(E)·R_Si(E), so `shape_ratio` isolates transport
        // reciprocity rather than a volumetric-vs-areal estimator mismatch.
        let detector_areal = MaterialKind::Si.density_g_cm3() * detector_thickness_cm;
        let response = Data::si_detector_response(al_m, tables, detector_areal);
        let (base, ne) = (al_m.electron_base(), al_m.n_e());
        let n = n_histories.max(1) as f64;
        // Per-electron-group forward dose contribution φ(det,g)·R(g)/N. This is the
        // forward decomposition of the dose by *detector/response* group g — the same
        // group index the adjoint births into — so the per-group ratio adj/fwd is a
        // strict reciprocity check (see `electron_reciprocity_per_group`).
        let mut per_group = vec![0.0; ne];
        let mut dose = 0.0;
        for g in 0..ne {
            let gi = base + g;
            let c = det.flux.get(gi).copied().unwrap_or(0.0)
                * response.get(gi).copied().unwrap_or(0.0)
                / n;
            per_group[g] = c;
            dose += c;
        }
        Ok((dose, per_group))
    }

    /// One depth point of the forward↔adjoint reciprocity sweep (electron dose).
    ///
    /// Both legs measure "dose in Si": the forward via a track-length volumetric
    /// tally (MeV/source), the adjoint via the response estimator (rad). Units
    /// differ, so the diagnostic is the **normalised attenuation shape**:
    /// `fwd_norm` and `adj_norm` are each divided by the shallowest depth, and
    /// `shape_ratio = fwd_norm/adj_norm` must be ≈ 1 across depth if the adjoint
    /// transpose tracks attenuation correctly.
    #[derive(Debug, Clone)]
    pub struct ReciprocityRow {
        pub shield_mm: f64,
        pub fwd_si_mev: f64,
        pub adj_rad: f64,
        pub adj_se_rad: f64,
        pub fwd_norm: f64,
        pub adj_norm: f64,
        pub shape_ratio: f64,
        pub histories: usize,
    }

    /// Mono-energetic electron adjoint dose at one slab depth (electron-only pass).
    #[allow(clippy::too_many_arguments)]
    fn adjoint_electron_dose(
        e0_mev: f64,
        shield_mm: f64,
        mg: &MultigroupData,
        tables: &PhysicsTables,
        data_dir: &Path,
        detector_thickness_cm: f64,
        n_histories: usize,
        seed: u64,
    ) -> Result<(f64, f64, Vec<f64>)> {
        let al_m = mg
            .material(MaterialKind::Al.id())
            .context("Al multigroup data missing")?;
        let n_groups = al_m.n_total;
        let detector_areal = MaterialKind::Si.density_g_cm3() * detector_thickness_cm;
        let shield_cm = shield_mm / 10.0;

        // Si dose response masked to the electron block (matches the forward fold).
        let full = Data::si_detector_response(al_m, tables, detector_areal);
        let mut response = vec![0.0; full.len()];
        let (base, n) = (al_m.electron_base(), al_m.n_e());
        for g in 0..n.min(full.len().saturating_sub(base)) {
            response[base + g] = full[base + g];
        }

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

        // TRUE mono source (single group at e0) — see the note in the forward leg.
        let source = SourceSpectrum::mono_per_history(
            al_m,
            e0_mev,
            ParticleType::Electron,
            Some(layout.source_region),
        );

        let config = TransportConfig {
            mesh_tallies: Vec::new(),
            charging: Default::default(),
            displacement_damage: Default::default(),
            seed: None,
            mode: TransportMode::Adjoint,
            workflow: WorkflowMode::PureAdjoint,
            n_histories,
            geometry_path: data_dir.join("recip_stub.mcnp"),
            xs_path: data_dir.to_path_buf(),
            source_path: data_dir.to_path_buf(),
            output_path: data_dir.join("recip_stub.h5"),
            track_output: None,
            forward_source: None,
            source_sampling: HistorySamplingMode::FixedPerBin,
            weight: WeightConfig {
                detector_response: response,
                weight_diagnostics: false,
                ..WeightConfig::default()
            },
        };

        let xs = MultigroupXs::for_species(mg, ParticleType::Electron)?;
        let stopping = PhysicsTables::load(data_dir).ok();
        let mut runner = WorkflowRunner::new(config, geometry, Box::new(xs), stopping, bank);
        runner.source_spectrum = Some(source);
        runner.particle_type = ParticleType::Electron;
        runner.adjoint_direction_toward = Some(geometry::DVec3::NEG_Z);

        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let result = runner.run(&mut rng);

        let n = n_histories.max(1) as f64;
        let mean = result.weight_diag.adjoint_score_sum / n;
        // FixedPerBin is STRATIFIED: n histories in EACH response group, and the
        // dose is the sum of the per-group means. Its variance is
        // Σ_g Var_g / n = (Σ s² / n − Σ_g m_g²) / n, with m_g = (Σ_{h∈g} s)/n the
        // group mean (`adjoint_spectrum` holds the per-group score sums). The
        // pooled form it replaces, Σ s²/n − (Σ_g m_g)², subtracts the square of
        // the SUM of the group means, goes negative, and was clamped to 0 — so
        // `adj_se_rad` always read zero.
        let sum_mg_sq: f64 = result
            .adjoint_spectrum
            .iter()
            .map(|s| (s / n) * (s / n))
            .sum();
        let var = (result.weight_diag.adjoint_score_sq_sum / n - sum_mg_sq).max(0.0);
        let se = (var / n).sqrt();
        let conv = MEV_TO_J * G_PER_KG * J_PER_KG_TO_RAD;
        // Per-birth-group adjoint dose contribution [rad]: adjoint_spectrum[g] is the
        // response-weighted score of pseudo-particles born in electron group g, so it is
        // the adjoint decomposition of the dose by the SAME group index as the forward
        // fold above. Σ_g of this == mean·conv (the scalar dose).
        let (base, ne) = (al_m.electron_base(), al_m.n_e());
        let mut per_group = vec![0.0; ne];
        for g in 0..ne {
            per_group[g] = result
                .adjoint_spectrum
                .get(base + g)
                .copied()
                .unwrap_or(0.0)
                * conv
                / n;
        }
        Ok((mean * conv, se * conv, per_group))
    }

    /// Forward↔adjoint electron dose-depth reciprocity sweep for a mono electron.
    #[allow(clippy::too_many_arguments)]
    pub fn electron_reciprocity_sweep(
        mg: &MultigroupData,
        tables: &PhysicsTables,
        data_dir: &Path,
        e0_mev: f64,
        depths_mm: &[f64],
        detector_thickness_cm: f64,
        histories: usize,
        seed: u64,
        jobs: usize,
    ) -> Result<Vec<ReciprocityRow>> {
        let tasks: Vec<(usize, f64)> = depths_mm.iter().copied().enumerate().collect();
        let worker_count = resolve_jobs(Some(jobs), tasks.len());
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(worker_count)
            .build()
            .context("building rayon pool for reciprocity sweep")?;

        let mut rows: Vec<ReciprocityRow> = pool.install(|| {
            tasks
                .par_iter()
                .map(|(i, shield_mm)| -> Result<ReciprocityRow> {
                    let task_seed = seed.wrapping_add(*i as u64 * 7919);
                    // Forward Si dose: volumetric tally with the SAME isotropic
                    // region source + geometry as the adjoint (matched angular law).
                    let (fwd_mev, _fwd_pg) = forward_electron_si_dose(
                        e0_mev,
                        *shield_mm,
                        mg,
                        tables,
                        data_dir,
                        detector_thickness_cm,
                        histories,
                        task_seed,
                    )?;
                    // Adjoint Si dose [rad] (same geometry depth, response estimator).
                    let (dose_adj, se_adj, _adj_pg) = adjoint_electron_dose(
                        e0_mev,
                        *shield_mm,
                        mg,
                        tables,
                        data_dir,
                        detector_thickness_cm,
                        histories,
                        task_seed.wrapping_add(0x9E37_79B9),
                    )?;
                    Ok(ReciprocityRow {
                        shield_mm: *shield_mm,
                        fwd_si_mev: fwd_mev,
                        adj_rad: dose_adj,
                        adj_se_rad: se_adj,
                        fwd_norm: f64::NAN,
                        adj_norm: f64::NAN,
                        shape_ratio: f64::NAN,
                        histories,
                    })
                })
                .collect::<Result<Vec<_>>>()
        })?;
        rows.sort_by(|a, b| a.shield_mm.partial_cmp(&b.shield_mm).unwrap());

        // Normalise each leg to the shallowest depth and form the shape ratio.
        if let Some(first) = rows.first().cloned() {
            for r in rows.iter_mut() {
                r.fwd_norm = if first.fwd_si_mev != 0.0 {
                    r.fwd_si_mev / first.fwd_si_mev
                } else {
                    f64::NAN
                };
                r.adj_norm = if first.adj_rad != 0.0 {
                    r.adj_rad / first.adj_rad
                } else {
                    f64::NAN
                };
                r.shape_ratio = if r.adj_norm != 0.0 && r.adj_norm.is_finite() {
                    r.fwd_norm / r.adj_norm
                } else {
                    f64::NAN
                };
            }
        }
        Ok(rows)
    }

    /// Per-electron-group forward vs adjoint dose contribution at each depth.
    ///
    /// The scalar `shape_ratio` sweep tells us the adjoint *under-attenuates* but not
    /// *which energies* break. This decomposes both legs by the detector/response group
    /// `g`: `fwd[d][g] = φ(det,g)·R(g)/N` (forward) and `adj[d][g] = adjoint_spectrum[g]/N`
    /// (adjoint, response-weighted birth score). By reciprocity `adj[d][g] == fwd[d][g]`
    /// per group at every depth; the group whose `adj/fwd` ratio grows with depth is the
    /// one whose reverse transport fails to attenuate — its midpoint energy names the
    /// mechanism (cutoff/lowest group, CSD downscatter band, etc.).
    pub struct PerGroupReciprocity {
        /// Electron-group midpoint energies [MeV], length = n_e.
        pub energies_mev: Vec<f64>,
        pub depths_mm: Vec<f64>,
        /// `fwd[depth][group]` forward dose contribution.
        pub fwd: Vec<Vec<f64>>,
        /// `adj[depth][group]` adjoint dose contribution.
        pub adj: Vec<Vec<f64>>,
    }

    /// Run the forward + adjoint legs at each depth and collect the per-group
    /// contributions (single-threaded; the per-group vectors are the payload).
    #[allow(clippy::too_many_arguments)]
    pub fn electron_reciprocity_per_group(
        mg: &MultigroupData,
        tables: &PhysicsTables,
        data_dir: &Path,
        e0_mev: f64,
        depths_mm: &[f64],
        detector_thickness_cm: f64,
        histories: usize,
        seed: u64,
    ) -> Result<PerGroupReciprocity> {
        let al_m = mg
            .material(MaterialKind::Al.id())
            .context("Al multigroup data missing")?;
        let gse = Data::electron_structure(al_m);
        let ne = al_m.n_e();
        let energies_mev: Vec<f64> = (0..ne).map(|g| gse.midpoint_energy(g) / 1.0e6).collect();

        let mut fwd = Vec::with_capacity(depths_mm.len());
        let mut adj = Vec::with_capacity(depths_mm.len());
        for (i, shield_mm) in depths_mm.iter().enumerate() {
            let task_seed = seed.wrapping_add(i as u64 * 7919);
            let (_, fwd_pg) = forward_electron_si_dose(
                e0_mev,
                *shield_mm,
                mg,
                tables,
                data_dir,
                detector_thickness_cm,
                histories,
                task_seed,
            )?;
            let (_, _, adj_pg) = adjoint_electron_dose(
                e0_mev,
                *shield_mm,
                mg,
                tables,
                data_dir,
                detector_thickness_cm,
                histories,
                task_seed.wrapping_add(0x9E37_79B9),
            )?;
            fwd.push(fwd_pg);
            adj.push(adj_pg);
        }
        Ok(PerGroupReciprocity {
            energies_mev,
            depths_mm: depths_mm.to_vec(),
            fwd,
            adj,
        })
    }

    /// Render the per-group reciprocity as a markdown table: one row per electron group
    /// that carries meaningful dose, columns = the per-depth adjoint/forward ratio. A
    /// row whose ratio climbs with depth is the divergent band. `dose_floor` filters out
    /// groups with negligible contribution (fraction of the peak group's dose).
    pub fn format_per_group_table(pg: &PerGroupReciprocity, dose_floor: f64) -> String {
        let ne = pg.energies_mev.len();
        // Peak per-group forward contribution across all depths, for the floor.
        let peak = pg
            .fwd
            .iter()
            .flat_map(|row| row.iter().copied())
            .fold(0.0_f64, f64::max)
            .max(f64::MIN_POSITIVE);

        let mut header = String::from("| e-group | E_mid [MeV] |");
        let mut sep = String::from("|---------|-------------|");
        for d in &pg.depths_mm {
            header.push_str(&format!(" {d:>7.2}mm |"));
            sep.push_str("----------|");
        }
        let mut s = String::from(
            "# Per-group electron reciprocity (adjoint/forward dose contribution)\n\n\
             Each cell is adj[g]/fwd[g] at that depth; = 1 ⇒ reciprocal. A row whose ratio\n\
             climbs with depth is the band where the reverse transport under-attenuates.\n\n",
        );
        s.push_str(&header);
        s.push('\n');
        s.push_str(&sep);
        s.push('\n');
        for g in 0..ne {
            // Keep groups whose forward contribution is meaningful at any depth.
            let g_peak = pg
                .fwd
                .iter()
                .map(|row| row.get(g).copied().unwrap_or(0.0))
                .fold(0.0_f64, f64::max);
            if g_peak < dose_floor * peak {
                continue;
            }
            let mut row = format!("| {:>7} | {:>11.4} |", g, pg.energies_mev[g]);
            for d in 0..pg.depths_mm.len() {
                let f = pg.fwd[d].get(g).copied().unwrap_or(0.0);
                let a = pg.adj[d].get(g).copied().unwrap_or(0.0);
                let cell = if f > 0.0 {
                    format!("{:>8.3}", a / f)
                } else {
                    "     -".to_string()
                };
                row.push_str(&format!(" {cell} |"));
            }
            s.push_str(&row);
            s.push('\n');
        }
        s
    }

    /// Render the sweep as a markdown table. The diagnostic is `shape_ratio`
    /// (normalised forward / normalised adjoint attenuation): ≈ 1 across depth
    /// means the adjoint tracks attenuation; a drift away from 1 localises where
    /// the adjoint dose-depth diverges from the forward.
    pub fn format_reciprocity_table(rows: &[ReciprocityRow], e0_mev: f64) -> String {
        let mut s = format!(
            "# Electron forward↔adjoint dose-depth reciprocity (Al slab, {e0_mev} MeV e⁻)\n\n\
             Both legs measure dose in Si (forward MeV/src volumetric, adjoint rad). \
             Normalised to shallowest depth; shape_ratio = fwd_norm/adj_norm ≈ 1 ⇒ \
             adjoint tracks attenuation.\n\n\
             | shield [mm] | fwd [MeV/src] | adj [rad] | fwd_norm | adj_norm | shape_ratio |\n\
             |-------------|---------------|-----------|----------|----------|-------------|\n"
        );
        for r in rows {
            s.push_str(&format!(
                "| {:>11.3} | {:>13.4e} | {:>9.4e} | {:>8.4} | {:>8.4} | {:>11.3} |\n",
                r.shield_mm, r.fwd_si_mev, r.adj_rad, r.fwd_norm, r.adj_norm, r.shape_ratio
            ));
        }
        s
    }
}

#[cfg(feature = "geometry_3d")]
pub use inner::{
    electron_reciprocity_per_group, electron_reciprocity_sweep, format_per_group_table,
    format_reciprocity_table, PerGroupReciprocity, ReciprocityRow,
};
