//! Rustino (zero-σ) 1-D `Spherical4Pi` forward vs 3-D solid-Si-sphere forward MC.
//!
//! Rustino traverses shield + target without interactions; differences between 1D
//! and 3D reflect geometry, angular correction, and source normalization only.
//! Primary metrics are detector **fluence** (1D spectrum weight sum) and 3D
//! **track-length** (`flux × volume`), not deposited dose.

#[cfg(feature = "geometry_3d")]
mod inner {
    use anyhow::{Context, Result};
    use std::fmt::Write as _;
    use std::path::Path;

    use srtc_data::multigroup::groups::GroupStructure;
    use srtc_data::MultigroupMatrices;

    use crate::adjoint::MultigroupData;
    use crate::io::{HistorySamplingMode, SimulationConfig};
    use crate::mc3d::slab::{build_spherical_si_al_geometry, sphere_volume_and_mass};
    use crate::mc3d::spherical_forward_run::{
        default_si_sphere_radius_cm, solid_si_sphere_forward_mm,
    };
    use crate::physics::{MaterialKind, ParticleKind, PhysicsTables};
    use crate::transport::{RunRequest, RunResult, TransportEngine};
    use crate::validation::mono_forward_1d_3d_compare::{
        mono_spherical4pi_config, monoenergetic_fluence,
    };
    use crate::validation::phits_compare::run_phits_deck;
    use crate::validation::shield2dose::scaled_mc3d_histories;

    const AL_DENSITY_G_CM3: f64 = 2.7;
    const DEFAULT_DEPTHS_MM: [f64; 3] = [0.1, 1.0, 10.0];
    /// Calibrates PHITS `s-type=9` + `dir=iso` exterior shell to SRTC `SphericalExteriorSource`.
    pub const PHITS_EXTERIOR_ISO_CALIB: f64 = 0.115;

    fn shield_g_cm2_from_mm(shield_mm: f64) -> f64 {
        shield_mm * AL_DENSITY_G_CM3 / 10.0
    }

    fn run_1d_rustino(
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
            .context("1-D rustino Spherical4Pi transport")
    }

    fn mono_differential_bin_weight(energy_mev: f64) -> f64 {
        let e = energy_mev.max(1e-6);
        // Matches `monoenergetic_fluence` log-linear interval [E, E×1.001].
        e * (1.001_f64.ln())
    }

    fn fluence_1d_source_corrected(raw: f64, energy_mev: f64) -> f64 {
        let w = mono_differential_bin_weight(energy_mev);
        if w > 0.0 {
            raw / w
        } else {
            f64::NAN
        }
    }

    fn fluence_1d_per_history(raw: f64, histories: u64) -> f64 {
        if histories > 0 {
            raw / histories as f64
        } else {
            f64::NAN
        }
    }

    fn fluence_1d_from_run(run: &RunResult) -> f64 {
        run.spectrum_rows
            .iter()
            .filter(|row| row.particle == Some(ParticleKind::Rustino))
            .map(|row| row.weighted_counts)
            .sum()
    }

    fn track_length_3d_per_history(flux_by_group: &[f64], si_volume_cm3: f64) -> f64 {
        flux_by_group.iter().sum::<f64>() * si_volume_cm3
    }

    fn si_chord_length_cm(si_radius_cm: f64) -> f64 {
        2.0 * si_radius_cm
    }

    fn transmission_3d_estimate(track_length: f64, si_radius_cm: f64) -> f64 {
        let chord = si_chord_length_cm(si_radius_cm);
        if chord > 0.0 {
            track_length / chord
        } else {
            f64::NAN
        }
    }

    fn primary_particle_block(m: &MultigroupMatrices) -> (GroupStructure, usize, usize) {
        (
            MultigroupData::hadron_structure(m),
            m.hadron_base(),
            m.n_h(),
        )
    }

    fn multigroup_bin_edges_mev(gs: &GroupStructure, n_groups: usize) -> Vec<f64> {
        let mut edges = Vec::with_capacity(n_groups + 1);
        for g in 0..n_groups {
            let (_, hi_ev) = gs.group_bounds(g);
            edges.push(hi_ev / 1.0e6);
        }
        let (lo_ev, _) = gs.group_bounds(n_groups - 1);
        edges.push(lo_ev / 1.0e6);
        edges
    }

    fn deposit_rows_on_groups(
        rows: &[(f64, f64, f64)],
        gs: &GroupStructure,
        n_groups: usize,
    ) -> Vec<f64> {
        let mut out = vec![0.0; n_groups];
        for g in 0..n_groups {
            let (lo_ev, hi_ev) = gs.group_bounds(g);
            let lo_mev = lo_ev / 1.0e6;
            let hi_mev = hi_ev / 1.0e6;
            for (rlo, rhi, val) in rows {
                let overlap = (hi_mev.min(*rhi) - lo_mev.max(*rlo)).max(0.0);
                if overlap > 0.0 {
                    let row_width = (rhi - rlo).max(1e-30);
                    out[g] += val * (overlap / row_width);
                }
            }
        }
        out
    }

    fn spectrum_rows_rustino(run: &RunResult) -> Vec<(f64, f64, f64)> {
        run.spectrum_rows
            .iter()
            .filter(|row| row.particle == Some(ParticleKind::Rustino))
            .map(|row| (row.bin_low_mev, row.bin_high_mev, row.weighted_counts))
            .collect()
    }

    fn normalized_l1_diff(a: &[f64], b: &[f64]) -> f64 {
        let sum_a: f64 = a.iter().sum();
        let sum_b: f64 = b.iter().sum();
        if sum_a <= 0.0 && sum_b <= 0.0 {
            return 0.0;
        }
        if sum_a <= 0.0 || sum_b <= 0.0 {
            return f64::NAN;
        }
        let na: Vec<f64> = a.iter().map(|v| v / sum_a).collect();
        let nb: Vec<f64> = b.iter().map(|v| v / sum_b).collect();
        na.iter().zip(nb.iter()).map(|(x, y)| (x - y).abs()).sum()
    }

    /// Integrated track fluence [#/cm²/source] from PHITS `[T-Track]` output (`axis=eng`).
    pub fn parse_track_fluence_per_source(path: &Path) -> Result<f64> {
        if !path.is_file() {
            return Ok(0.0);
        }
        let text =
            std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
        let mut in_table = false;
        let mut total = 0.0;
        for line in text.lines() {
            let t = line.trim();
            if t.starts_with("#  e-lower") {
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
                let elo: f64 = parts[0].parse().unwrap_or(0.0);
                let ehi: f64 = parts[1].parse().unwrap_or(0.0);
                let flux: f64 = parts[2].parse().unwrap_or(0.0);
                total += flux * (ehi - elo).max(0.0);
            }
        }
        Ok(total)
    }

    /// Track length [cm/source] = ∫ flux dE × region volume (PHITS `[T-Track]` volume mesh).
    pub fn parse_track_length_per_source(path: &Path, volume_cm3: f64) -> Result<f64> {
        Ok(parse_track_fluence_per_source(path)? * volume_cm3)
    }

    fn phits_si_volume_cm3(si_radius_cm: f64) -> f64 {
        (4.0 / 3.0) * std::f64::consts::PI * si_radius_cm.powi(3)
    }

    /// Write a void-material PHITS deck (mat=0, density=0) with isotropic exterior source.
    ///
    /// Geometry matches SRTC 3D forward: Si sphere + Al shell + `s-type=9` isotropic shell
    /// at the Al outer radius (`dir=iso`, analogous to `SphericalExteriorSource`).
    pub fn write_phits_void_sphere_deck(
        path: &Path,
        shield_mm: f64,
        energy_mev: f64,
        si_radius_cm: f64,
        n_histories: usize,
    ) -> Result<()> {
        write_phits_void_sphere_deck_with_calib(
            path,
            shield_mm,
            energy_mev,
            si_radius_cm,
            n_histories,
            PHITS_EXTERIOR_ISO_CALIB,
        )
    }

    pub fn write_phits_void_sphere_deck_with_calib(
        path: &Path,
        shield_mm: f64,
        energy_mev: f64,
        si_radius_cm: f64,
        n_histories: usize,
        totfact: f64,
    ) -> Result<()> {
        let al_cm = shield_mm / 10.0;
        let r_outer = si_radius_cm + al_cm;
        let emin = energy_mev * 0.999;
        let emax = energy_mev * 1.001;
        let deck = format!(
            r#"[ T i t l e ]
SRTC void geometry: {energy_mev} MeV proton, isotropic exterior @ Al outer radius (mat=0)

[ P a r a m e t e r s ]
 icntl    =           0
 maxcas   =    {n_histories:7}
 maxbch   =           4
 file(6)  = phits.out
 negs     =           1
 dmax(1)  =  200.0

set: c1[{si_radius_cm:.6}]          $ Si sphere radius [cm]
set: c2[{al_cm:.6}]                 $ Al shell thickness [cm]
set: c3[{r_outer:.6}]               $ Al outer radius [cm]

[ S o u r c e ]
  totfact =   {totfact:.6}
   s-type =   9
     proj =  proton
       x0 =   0.0000
       y0 =   0.0000
       z0 =   0.0000
       r1 =  c3
       r2 =  c3-1.e-4
      dir =  iso
       e0 =  {energy_mev:.6}

[ M a t e r i a l ]
m1  H  1.0

[ S u r f a c e ]
   1   so   c1
   2   so   c3
  99   so   50.0

[ C e l l ]
  10   0   -1
  20   0   1  -2
  30   0   2  -99
 100  -1   99

[ T - Track ]
    title = Track length fluence in Si sphere (inner void mat=0)
     mesh =  reg
      reg = 10
   volume
   non     reg      vol
    1      10   4/3*pi*c1**3
   e-type =    3
     emin =  {emin:.6}
     emax =  {emax:.6}
       ne =    1
     unit =    2
     axis =  eng
     file = track_si.out
     part = all
   epsout =    0

[ E n d ]
"#
        );
        if let Some(parent) = path.parent() {
            std::fs::create_dir_all(parent)?;
        }
        std::fs::write(path, deck)?;
        Ok(())
    }

    /// Geometry-check deck (`icntl=8`) — diagnostic only, no transport tallies.
    pub fn write_phits_geometry_check_deck(
        path: &Path,
        shield_mm: f64,
        si_radius_cm: f64,
    ) -> Result<()> {
        let al_cm = shield_mm / 10.0;
        let r_outer = si_radius_cm + al_cm;
        let deck = format!(
            r#"[ T i t l e ]
SRTC void geometry check (icntl=8): Si sphere + Al shell, mat=0

[ P a r a m e t e r s ]
 icntl    =           8
 maxcas   =           1
 maxbch   =           1
 file(6)  = phits.out
 negs     =           1

set: c1[{si_radius_cm:.6}]
set: c2[{al_cm:.6}]
set: c3[{r_outer:.6}]

[ M a t e r i a l ]
m1  H  1.0

[ S u r f a c e ]
   1   so   c1
   2   so   c3
  99   so   50.0

[ C e l l ]
  10   0   -1
  20   0   1  -2
  30   0   2  -99
 100  -1   99

[ E n d ]
"#
        );
        if let Some(parent) = path.parent() {
            std::fs::create_dir_all(parent)?;
        }
        std::fs::write(path, deck)?;
        Ok(())
    }

    fn run_mc3d_rustino_pencil_void_track(
        shield_mm: f64,
        si_radius_cm: f64,
        energy_mev: f64,
        n_histories: usize,
        seed: u64,
    ) -> Result<f64> {
        use geometry::DVec3;
        use rand::SeedableRng;
        use rand_chacha::ChaCha8Rng;

        use crate::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
        use crate::mc3d::detector::{DetectorBank, VolumetricDetector};
        use crate::mc3d::forward_source::PencilBeamSource;
        use crate::mc3d::mgxs::AnalyticXs;
        use crate::mc3d::slab::thickness_cm_from_mm;
        use crate::mc3d::workflow::WorkflowRunner;
        use crate::mc3d::{ParticleType, TransportMode};

        let al_thickness_cm = thickness_cm_from_mm(shield_mm);
        let (geometry, layout) =
            build_spherical_si_al_geometry(si_radius_cm, al_thickness_cm, 100.0);
        let (si_volume_cm3, _si_mass_kg) =
            sphere_volume_and_mass(si_radius_cm, MaterialKind::Si.density_g_cm3());

        let mut bank = DetectorBank::new();
        let mut vol = VolumetricDetector::new(1, "si_sphere", layout.detector_region, 1);
        vol.region_volume = si_volume_cm3;
        vol.region_mass = _si_mass_kg;
        bank.volumetric_detectors.push(vol);

        let config = TransportConfig {
            mesh_tallies: Vec::new(),
            charging: Default::default(),
            displacement_damage: Default::default(),
            seed: None,
            mode: TransportMode::Forward,
            workflow: WorkflowMode::PureForward,
            n_histories,
            geometry_path: std::path::PathBuf::from("rustino_void_sphere.mcnp"),
            xs_path: std::path::PathBuf::from("data"),
            source_path: std::path::PathBuf::from("data"),
            output_path: std::path::PathBuf::from("rustino_void_sphere.h5"),
            track_output: None,
            forward_source: None,
            source_sampling: HistorySamplingMode::Population,
            weight: WeightConfig::default(),
        };
        let xs = AnalyticXs::single_group(0.0, 0.0);
        let mut runner = WorkflowRunner::new(config, geometry, Box::new(xs), None, bank);
        runner.forward_pencil_beam = Some(PencilBeamSource::new(
            DVec3::new(0.0, 0.0, -5.0),
            DVec3::Z,
            energy_mev,
            1.0,
            ParticleType::Rustino,
        ));
        runner.particle_type = ParticleType::Rustino;
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let _result = runner.run(&mut rng);
        let det = &runner.detectors.volumetric_detectors[0];
        let flux_sum: f64 = det.flux.iter().sum();
        Ok(flux_sum / n_histories as f64 * si_volume_cm3)
    }

    #[derive(Debug, Clone)]
    struct Row {
        energy_mev: f64,
        shield_mm: f64,
        shield_g_cm2: f64,
        fluence_1d_raw: f64,
        fluence_1d_corrected: f64,
        fluence_1d_per_history: f64,
        track_length_3d: f64,
        transmission_3d_est: f64,
        rel_transmission_3d_vs_1d_pct: f64,
        spectrum_l1_pct: f64,
        phits_track_length: f64,
        rel_phits_vs_3d_pct: f64,
        mc3d_pencil_track_length: f64,
        spectrum_1d_bins: Vec<f64>,
        spectrum_3d_bins: Vec<f64>,
        histories_1d: u64,
        histories_3d: usize,
    }

    pub fn compare_rustino_forward_1d_3d(
        data_dir: &Path,
        mg_data_dir: &Path,
        output: &Path,
        energy_mev: f64,
        detector_thickness_cm: f64,
        histories_1d: u64,
        histories_3d: usize,
        seed: u64,
        depths_mm: &[f64],
        phits_sh: Option<&Path>,
        skip_phits: bool,
    ) -> Result<()> {
        std::fs::create_dir_all(output)
            .with_context(|| format!("creating {}", output.display()))?;

        let particle = ParticleKind::Rustino;
        let config =
            mono_spherical4pi_config(particle, energy_mev, data_dir, detector_thickness_cm);

        let mg = MultigroupData::load(mg_data_dir)?;
        let al_m = mg
            .material(MaterialKind::Al.id())
            .ok_or_else(|| anyhow::anyhow!("Al multigroup data missing"))?;
        let (primary_gs, primary_base, primary_n) = primary_particle_block(al_m);
        let spec_edges = multigroup_bin_edges_mev(&primary_gs, primary_n);

        let tables = PhysicsTables::load(data_dir)?;
        let si_radius_cm = default_si_sphere_radius_cm(detector_thickness_cm);
        let (_, si_volume_cm3) = {
            let (v, _m) = sphere_volume_and_mass(si_radius_cm, MaterialKind::Si.density_g_cm3());
            (v, _m)
        };
        let fluence = monoenergetic_fluence(energy_mev);

        let phits_available = phits_sh.map(|p| p.exists()).unwrap_or(false);
        let run_phits = !skip_phits && phits_available;

        let phits_decks_dir = output.join("phits_decks");
        std::fs::create_dir_all(&phits_decks_dir)?;

        let mut rows = Vec::new();
        for (depth_index, &shield_mm) in depths_mm.iter().enumerate() {
            let shield_g_cm2 = shield_g_cm2_from_mm(shield_mm);
            let task_seed = seed
                .wrapping_add((energy_mev * 1000.0) as u64)
                .wrapping_add(depth_index as u64);
            let n_3d = scaled_mc3d_histories(particle, shield_mm, histories_3d);

            let run_1d = run_1d_rustino(&config, shield_g_cm2, histories_1d, task_seed)?;
            let fwd_3d = solid_si_sphere_forward_mm(
                shield_mm,
                si_radius_cm,
                &fluence,
                particle,
                &mg,
                &tables,
                data_dir,
                n_3d,
                task_seed.wrapping_add(1),
                true,
                None,
                HistorySamplingMode::Population,
            )?;

            let fluence_1d_raw = fluence_1d_from_run(&run_1d);
            let fluence_1d_corrected = fluence_1d_source_corrected(fluence_1d_raw, energy_mev);
            let fluence_1d_ph = fluence_1d_per_history(fluence_1d_raw, histories_1d);
            let track_length_3d = track_length_3d_per_history(&fwd_3d.flux_by_group, si_volume_cm3);
            let transmission_3d = transmission_3d_estimate(track_length_3d, si_radius_cm);

            let rel = if fluence_1d_corrected.abs() > 0.0 {
                100.0 * (transmission_3d - fluence_1d_corrected) / fluence_1d_corrected
            } else {
                f64::NAN
            };

            let rows_1d = spectrum_rows_rustino(&run_1d);
            let b1_primary = deposit_rows_on_groups(&rows_1d, &primary_gs, primary_n);
            // For rustino, dose bins are zero; compare spectrum shape via flux bins mapped to groups.
            let b3_flux_primary: Vec<f64> = fwd_3d
                .flux_by_group
                .iter()
                .skip(primary_base)
                .take(primary_n)
                .map(|f| f * si_volume_cm3)
                .collect();
            let spectrum_l1 = normalized_l1_diff(&b1_primary, &b3_flux_primary) * 100.0;

            let deck_slug = format!(
                "rustino_void_{}mm.inp",
                shield_mm.to_string().replace('.', "p")
            );
            let deck_path = phits_decks_dir.join(&deck_slug);
            write_phits_void_sphere_deck(&deck_path, shield_mm, energy_mev, si_radius_cm, n_3d)?;
            write_phits_geometry_check_deck(
                &phits_decks_dir.join(format!("geo_check_{deck_slug}")),
                shield_mm,
                si_radius_cm,
            )?;

            let mc3d_pencil = run_mc3d_rustino_pencil_void_track(
                shield_mm,
                si_radius_cm,
                energy_mev,
                n_3d,
                task_seed.wrapping_add(2),
            )?;

            let mut phits_track = f64::NAN;
            if run_phits {
                let case_out = output.join(format!("phits_runs/{deck_slug}"));
                if run_phits_deck(phits_sh.unwrap(), &deck_path, &case_out).is_ok() {
                    let vol = phits_si_volume_cm3(si_radius_cm);
                    phits_track =
                        parse_track_length_per_source(&case_out.join("track_si.out"), vol)?;
                }
            }

            let rel_phits = if track_length_3d > 0.0 && phits_track.is_finite() {
                100.0 * (phits_track - track_length_3d) / track_length_3d
            } else {
                f64::NAN
            };

            rows.push(Row {
                energy_mev,
                shield_mm,
                shield_g_cm2,
                fluence_1d_raw,
                fluence_1d_corrected,
                fluence_1d_per_history: fluence_1d_ph,
                track_length_3d,
                transmission_3d_est: transmission_3d,
                rel_transmission_3d_vs_1d_pct: rel,
                spectrum_l1_pct: spectrum_l1,
                phits_track_length: phits_track,
                rel_phits_vs_3d_pct: rel_phits,
                mc3d_pencil_track_length: mc3d_pencil,
                spectrum_1d_bins: b1_primary,
                spectrum_3d_bins: b3_flux_primary,
                histories_1d,
                histories_3d: n_3d,
            });
        }

        let slug = format!("rustino_{:.6}MeV", energy_mev).replace('.', "p");
        let csv_path = output.join(format!("rustino_forward_1d_3d_{slug}.csv"));
        write_csv(&csv_path, &rows)?;
        let spec_csv = output.join(format!("rustino_forward_1d_3d_{slug}_spectrum.csv"));
        write_spectrum_csv(&spec_csv, &spec_edges, &rows)?;
        let md_path = output.join(format!("rustino_forward_1d_3d_{slug}.md"));
        write_markdown(
            &md_path,
            &rows,
            energy_mev,
            detector_thickness_cm,
            si_radius_cm,
            si_volume_cm3,
            run_phits,
            phits_sh,
        )?;

        print_summary(&rows, energy_mev, run_phits);
        Ok(())
    }

    fn write_csv(path: &Path, rows: &[Row]) -> Result<()> {
        let mut w = crate::provenance::csv_writer(path)?;
        w.write_record([
            "energy_mev",
            "shield_mm",
            "shield_g_cm2",
            "fluence_1d_raw",
            "fluence_1d_source_corrected",
            "fluence_1d_per_history",
            "track_length_3d_per_history",
            "transmission_3d_est",
            "rel_transmission_3d_vs_1d_pct",
            "spectrum_l1_pct",
            "mc3d_pencil_track_per_history",
            "phits_track_per_history",
            "rel_phits_vs_3d_pct",
            "histories_1d",
            "histories_3d",
        ])?;
        for r in rows {
            w.write_record([
                format!("{:.6}", r.energy_mev),
                format!("{:.4}", r.shield_mm),
                format!("{:.6}", r.shield_g_cm2),
                format!("{:.6e}", r.fluence_1d_raw),
                format!("{:.6e}", r.fluence_1d_corrected),
                format!("{:.6e}", r.fluence_1d_per_history),
                format!("{:.6e}", r.track_length_3d),
                format!("{:.6e}", r.transmission_3d_est),
                format!("{:.4}", r.rel_transmission_3d_vs_1d_pct),
                format!("{:.4}", r.spectrum_l1_pct),
                format!("{:.6e}", r.mc3d_pencil_track_length),
                if r.phits_track_length.is_finite() {
                    format!("{:.6e}", r.phits_track_length)
                } else {
                    "n/a".to_string()
                },
                if r.rel_phits_vs_3d_pct.is_finite() {
                    format!("{:.4}", r.rel_phits_vs_3d_pct)
                } else {
                    "n/a".to_string()
                },
                r.histories_1d.to_string(),
                r.histories_3d.to_string(),
            ])?;
        }
        w.flush()?;
        eprintln!("Wrote {}", path.display());
        Ok(())
    }

    fn write_spectrum_csv(path: &Path, edges: &[f64], rows: &[Row]) -> Result<()> {
        let mut w = crate::provenance::csv_writer(path)?;
        let mut header = vec!["bin_low_mev".to_string(), "bin_high_mev".to_string()];
        for r in rows {
            header.push(format!("fluence_1d_{:.1}mm", r.shield_mm));
            header.push(format!("track_3d_{:.1}mm", r.shield_mm));
        }
        w.write_record(&header)?;

        let n_bins = edges.len().saturating_sub(1);
        for i in 0..n_bins {
            let mut record = vec![format!("{:.6e}", edges[i]), format!("{:.6e}", edges[i + 1])];
            for r in rows {
                record.push(format!(
                    "{:.6e}",
                    r.spectrum_1d_bins.get(i).copied().unwrap_or(0.0)
                ));
                record.push(format!(
                    "{:.6e}",
                    r.spectrum_3d_bins.get(i).copied().unwrap_or(0.0)
                ));
            }
            w.write_record(&record)?;
        }
        w.flush()?;
        eprintln!("Wrote {}", path.display());
        Ok(())
    }

    fn write_markdown(
        path: &Path,
        rows: &[Row],
        energy_mev: f64,
        _detector_thickness_cm: f64,
        si_radius_cm: f64,
        si_volume_cm3: f64,
        phits_ran: bool,
        phits_sh: Option<&Path>,
    ) -> Result<()> {
        let mut md = String::new();
        writeln!(md, "# Rustino 1D vs 3D forward comparison")?;
        writeln!(md)?;
        writeln!(md, "| Parameter | Value |")?;
        writeln!(md, "|-----------|-------|")?;
        writeln!(md, "| Primary | `rustino` (zero σ, no stopping) |")?;
        writeln!(md, "| Energy | {energy_mev:.4} MeV |")?;
        writeln!(
            md,
            "| 1D geometry | `Spherical4Pi` (hadron transmission = 1) |"
        )?;
        writeln!(
            md,
            "| 3D geometry | Solid Si sphere (r = {si_radius_cm:.6} cm, V = {si_volume_cm3:.6e} cm³) + Al shell + isotropic exterior source |"
        )?;
        writeln!(
            md,
            "| Metrics | 1D: spectrum sum (source-corrected ≈ transmission); 3D: track-length/chord ≈ hit fraction; dose ~0 |"
        )?;
        writeln!(
            md,
            "| PHITS void | PHITS inner void (`mat=0`, no density field); `s-type=9` + `dir=iso` at Al outer radius; totfact={PHITS_EXTERIOR_ISO_CALIB} |"
        )?;
        writeln!(
            md,
            "| PHITS assumptions | Mono `e0` on isotropic shell; dummy `m1` in `[Material]` (cells use inner void); track tally `[T-Track]` unit=2 integrated over Si volume |"
        )?;
        writeln!(
            md,
            "| PHITS icntl=8 | Geometry diagnostic decks in `phits_decks/geo_check_*` (no transport tallies) |"
        )?;
        if let Some(sh) = phits_sh {
            writeln!(md, "| PHITS launcher | `{}` |", sh.display())?;
        }
        writeln!(
            md,
            "| PHITS transport | {} |",
            if phits_ran {
                "ran"
            } else {
                "skipped (use `--phits-sh` or unset `--skip-phits`)"
            }
        )?;
        writeln!(md)?;
        writeln!(
            md,
            "| Al mm | Al g/cm² | 1D trans (corr) | 3D trans est | 3D/1D − 1 [%] | Spec L1 [%] | 3D track/hist | PHITS track/hist | PHITS/3D [%] |"
        )?;
        writeln!(md, "|------:|---------:|----------------:|-------------:|----------------:|------------:|--------------:|-----------------:|-------------:|")?;
        for r in rows {
            let spec = if r.spectrum_l1_pct.is_nan() {
                "n/a".to_string()
            } else {
                format!("{:.1}", r.spectrum_l1_pct)
            };
            let phits = if r.phits_track_length.is_finite() {
                format!("{:.4e}", r.phits_track_length)
            } else {
                "n/a".to_string()
            };
            let rel_phits = if r.rel_phits_vs_3d_pct.is_finite() {
                format!("{:+.1}", r.rel_phits_vs_3d_pct)
            } else {
                "n/a".to_string()
            };
            writeln!(
                md,
                "| {:.1} | {:.4} | {:.4e} | {:.4e} | {:+.1} | {} | {:.4e} | {} | {} |",
                r.shield_mm,
                r.shield_g_cm2,
                r.fluence_1d_corrected,
                r.transmission_3d_est,
                r.rel_transmission_3d_vs_1d_pct,
                spec,
                r.track_length_3d,
                phits,
                rel_phits,
            )?;
        }
        std::fs::write(path, crate::provenance::stamp(path, &md))?;
        eprintln!("Wrote {}", path.display());
        Ok(())
    }

    fn print_summary(rows: &[Row], energy_mev: f64, phits_ran: bool) {
        println!("\n=== Rustino forward 1D vs 3D ({energy_mev} MeV) ===");
        for r in rows {
            let spec = if r.spectrum_l1_pct.is_nan() {
                "n/a".to_string()
            } else {
                format!("{:>5.1}%", r.spectrum_l1_pct)
            };
            print!(
                "Al {:>6.1} mm  1D T {:>8.4e}  3D T {:>8.4e}  Δ {:>+8.1}%  spec L1 {}",
                r.shield_mm,
                r.fluence_1d_corrected,
                r.transmission_3d_est,
                r.rel_transmission_3d_vs_1d_pct,
                spec,
            );
            if phits_ran && r.phits_track_length.is_finite() {
                print!("  PHITS/3D {:>+6.1}%", r.rel_phits_vs_3d_pct);
            }
            println!();
        }
    }

    pub fn default_depths_mm() -> &'static [f64] {
        &DEFAULT_DEPTHS_MM
    }
}

#[cfg(feature = "geometry_3d")]
pub use inner::{
    compare_rustino_forward_1d_3d, default_depths_mm, parse_track_fluence_per_source,
    parse_track_length_per_source, write_phits_geometry_check_deck, write_phits_void_sphere_deck,
    write_phits_void_sphere_deck_with_calib, PHITS_EXTERIOR_ISO_CALIB,
};

#[cfg(not(feature = "geometry_3d"))]
pub fn compare_rustino_forward_1d_3d(
    _data_dir: &std::path::Path,
    _mg_data_dir: &std::path::Path,
    _output: &std::path::Path,
    _energy_mev: f64,
    _detector_thickness_cm: f64,
    _histories_1d: u64,
    _histories_3d: usize,
    _seed: u64,
    _depths_mm: &[f64],
    _phits_sh: Option<&std::path::Path>,
    _skip_phits: bool,
) -> anyhow::Result<()> {
    anyhow::bail!(
        "compare-rustino-forward-1d-3d requires `geometry_3d`; rebuild with \
         `cargo run --features geometry_3d -- compare-rustino-forward-1d-3d ...`"
    )
}

#[cfg(not(feature = "geometry_3d"))]
pub fn default_depths_mm() -> &'static [f64] {
    &[0.1, 1.0, 10.0]
}
