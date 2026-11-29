//! Mono-energetic 1-D `Spherical4Pi` forward vs 3-D solid-Si-sphere forward MC.
//!
//! Geometry (both modes):
//! - Isotropic space environment → Al shield of varying thickness → Si detector
//!
//! 1-D uses the analytic `Spherical4Pi` transport engine with a narrow energy bin.
//! 3-D uses CSG (`build_spherical_si_al_geometry`) with [`SphericalExteriorSource`]
//! (isotropic inward hemisphere at the Al outer surface — 4π space fluence on a
//! spherical shield).

use crate::io::SpectrumPoint;

/// Narrow differential spectrum for a single primary energy [MeV] (continuous transport).
///
/// Returns a flat bin `[E×(1−δ/2), E×(1+δ/2)]` with φ = 1/ΔE [#/cm²/MeV] and **zero
/// outside**, so multigroup integration does not treat all higher energies as φ=1
/// (log-linear extrapolation above the upper knot would otherwise flatten the source).
pub fn monoenergetic_fluence(energy_mev: f64) -> Vec<SpectrumPoint> {
    let e = energy_mev.max(1e-6);
    const HALF_WIDTH_FRAC: f64 = 0.5e-3;
    let e_lo = e * (1.0 - HALF_WIDTH_FRAC);
    let e_hi = e * (1.0 + HALF_WIDTH_FRAC);
    let phi = 1.0 / (e_hi - e_lo).max(1e-30);
    vec![
        SpectrumPoint {
            energy_mev: e_lo * (1.0 - 1e-6),
            value: 0.0,
        },
        SpectrumPoint {
            energy_mev: e_lo,
            value: phi,
        },
        SpectrumPoint {
            energy_mev: e_hi,
            value: phi,
        },
        SpectrumPoint {
            energy_mev: e_hi * (1.0 + 1e-6),
            value: 0.0,
        },
    ]
}

/// Mono source aligned to the multigroup bin containing `energy_mev` (S_N transport).
///
/// Integrates to 1 #/cm² in exactly one group so lethargy quadrature inside the group
/// does not miss a sub-MeV continuous line.
pub fn monoenergetic_fluence_in_group(
    m: &srtc_data::MultigroupMatrices,
    energy_mev: f64,
    particle: crate::physics::ParticleKind,
) -> Result<Vec<SpectrumPoint>, String> {
    use crate::adjoint::data::MultigroupData as Data;

    let e_ev = energy_mev.max(1e-6) * 1.0e6;
    let (gs, _base, _n) = match particle {
        crate::physics::ParticleKind::Electron => {
            (Data::electron_structure(m), m.electron_base(), m.n_e())
        }
        crate::physics::ParticleKind::Photon => {
            (Data::photon_structure(m), m.photon_base(), m.n_g())
        }
        crate::physics::ParticleKind::Proton | crate::physics::ParticleKind::Neutron => {
            (Data::hadron_structure(m), m.hadron_base(), m.n_h())
        }
        _ => {
            return Err(format!("mono group fluence unsupported for {particle:?}"));
        }
    };
    let g = gs
        .group_index(e_ev)
        .ok_or_else(|| format!("{energy_mev} MeV outside {particle:?} groups"))?;
    let e_lo = gs.bounds_ev[g + 1] / 1.0e6;
    let e_hi = gs.bounds_ev[g] / 1.0e6;
    let phi = 1.0 / (e_hi - e_lo).max(1e-30);
    Ok(vec![
        SpectrumPoint {
            energy_mev: e_lo * (1.0 - 1e-6),
            value: 0.0,
        },
        SpectrumPoint {
            energy_mev: e_lo,
            value: phi,
        },
        SpectrumPoint {
            energy_mev: e_hi,
            value: phi,
        },
        SpectrumPoint {
            energy_mev: e_hi * (1.0 + 1e-6),
            value: 0.0,
        },
    ])
}

/// 1D transport deck for a mono-energetic primary (geometry set separately).
pub fn mono_spherical4pi_config(
    particle: crate::physics::ParticleKind,
    energy_mev: f64,
    data_dir: &std::path::Path,
    detector_thickness_cm: f64,
) -> crate::io::SimulationConfig {
    use crate::io::{
        GeometryConfig, PhysicsConfig, ScoringConfig, SourceConfig, TransportConfig,
        TransportGeometry,
    };
    use crate::physics::MaterialKind;

    let e = energy_mev.max(1e-6);
    crate::io::SimulationConfig {
        source: SourceConfig {
            particle,
            spectrum_csv: "inline".to_string(),
            spectrum_unit: "per_history".to_string(),
            spectrum_form: "differential".to_string(),
            spectrum_interpolation: "log_linear".to_string(),
            inline_spectrum: monoenergetic_fluence(e),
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
            min_energy_mev: (e * 0.01).max(0.01),
            geometry: TransportGeometry::Spherical4Pi,
            spectrum_tally_emin_mev: Some((e * 0.05).max(0.01)),
            spectrum_tally_emax_mev: Some(e * 20.0),
            spectrum_tally_bins: Some(48),
            ..TransportConfig::default()
        },
        energy_groups: Default::default(),
        raytrace: None,
        raytrace_curves: Default::default(),
        raytrace_spectra: Default::default(),
        mcnp_geometry: None,
    }
}

#[cfg(feature = "geometry_3d")]
mod inner {
    use anyhow::{Context, Result};
    use std::fmt::Write as _;
    use std::path::Path;

    use srtc_data::multigroup::groups::GroupStructure;
    use srtc_data::MultigroupMatrices;

    use crate::adjoint::MultigroupData;
    use crate::io::{HistorySamplingMode, SimulationConfig};
    use crate::mc3d::slab::sphere_volume_and_mass;
    use crate::mc3d::spherical_forward_run::{
        default_si_sphere_radius_cm, solid_si_sphere_forward_mm,
    };
    use crate::physics::{MaterialKind, ParticleKind, PhysicsTables};
    use crate::transport::{RunRequest, RunResult, TransportEngine};
    use crate::validation::phits_compare::run_phits_deck;
    use crate::validation::rustino_forward_1d_3d_compare::{
        parse_track_length_per_source, write_phits_geometry_check_deck,
        write_phits_void_sphere_deck, PHITS_EXTERIOR_ISO_CALIB,
    };
    use crate::validation::shield2dose::scaled_mc3d_histories;

    const AL_DENSITY_G_CM3: f64 = 2.7;
    const DEFAULT_DEPTHS_MM: [f64; 5] = [0.1, 1.0, 10.0, 50.0, 100.0];

    fn shield_g_cm2_from_mm(shield_mm: f64) -> f64 {
        shield_mm * AL_DENSITY_G_CM3 / 10.0
    }

    fn run_1d_mono(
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
            .context("1-D mono-energetic Spherical4Pi transport")
    }

    /// Overlap-weighted deposit of 1-D log tally rows onto multigroup bins.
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

    fn primary_particle_block(
        m: &MultigroupMatrices,
        particle: ParticleKind,
    ) -> (GroupStructure, usize, usize) {
        match particle {
            ParticleKind::Electron => (
                MultigroupData::electron_structure(m),
                m.electron_base(),
                m.n_e(),
            ),
            ParticleKind::Photon => (
                MultigroupData::photon_structure(m),
                m.photon_base(),
                m.n_g(),
            ),
            ParticleKind::Proton
            | ParticleKind::Neutron
            | ParticleKind::Alpha
            | ParticleKind::Deuteron
            | ParticleKind::Triton
            | ParticleKind::He3
            | ParticleKind::HeavyIon { .. }
            | ParticleKind::Rustino => (
                MultigroupData::hadron_structure(m),
                m.hadron_base(),
                m.n_h(),
            ),
        }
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

    fn spectrum_3d_primary_block(dose_by_group: &[f64], base: usize, n_groups: usize) -> Vec<f64> {
        dose_by_group
            .iter()
            .skip(base)
            .take(n_groups)
            .copied()
            .collect()
    }

    fn deposit_rows_on_coupled_groups(
        m: &MultigroupMatrices,
        rows: &[(Option<ParticleKind>, f64, f64, f64)],
    ) -> Vec<f64> {
        let mut out = vec![0.0; m.n_total];
        for (particle, lo, hi, val) in rows {
            let kind = particle.unwrap_or(ParticleKind::Proton);
            let (gs, base, n) = primary_particle_block(m, kind);
            let local = deposit_rows_on_groups(&[(*lo, *hi, *val)], &gs, n);
            for (g, v) in local.iter().enumerate() {
                out[base + g] += v;
            }
        }
        out
    }

    fn spectrum_rows_all(run: &RunResult) -> Vec<(Option<ParticleKind>, f64, f64, f64)> {
        run.spectrum_rows
            .iter()
            .map(|row| {
                (
                    row.particle,
                    row.bin_low_mev,
                    row.bin_high_mev,
                    row.weighted_counts,
                )
            })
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
        let na: Vec<f64> = if sum_a > 0.0 {
            a.iter().map(|v| v / sum_a).collect()
        } else {
            vec![0.0; a.len()]
        };
        let nb: Vec<f64> = if sum_b > 0.0 {
            b.iter().map(|v| v / sum_b).collect()
        } else {
            vec![0.0; b.len()]
        };
        na.iter().zip(nb.iter()).map(|(x, y)| (x - y).abs()).sum()
    }

    #[derive(Debug, Clone)]
    struct Row {
        particle: String,
        energy_mev: f64,
        shield_mm: f64,
        shield_g_cm2: f64,
        dose_1d_rad: f64,
        dose_1d_std_rad: f64,
        dose_3d_rad: f64,
        dose_3d_std_rad: f64,
        rel_3d_vs_1d_pct: f64,
        spectrum_l1_pct: f64,
        spectrum_1d_bins: Vec<f64>,
        spectrum_3d_bins: Vec<f64>,
        histories_1d: u64,
        histories_3d: usize,
        phits_track_length: f64,
        rustino_3d_track_length: f64,
        rel_phits_vs_3d_pct: f64,
    }

    pub fn compare_mono_forward_1d_3d(
        data_dir: &Path,
        mg_data_dir: &Path,
        output: &Path,
        particle: ParticleKind,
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

        let config =
            super::mono_spherical4pi_config(particle, energy_mev, data_dir, detector_thickness_cm);

        let mg = MultigroupData::load(mg_data_dir)?;
        let al_m = mg
            .material(MaterialKind::Al.id())
            .ok_or_else(|| anyhow::anyhow!("Al multigroup data missing"))?;
        let (primary_gs, _primary_base, primary_n) = primary_particle_block(al_m, particle);
        let spec_edges = multigroup_bin_edges_mev(&primary_gs, primary_n);
        let hadron_e_max_mev = primary_gs.bounds_ev.first().copied().unwrap_or(0.0) / 1.0e6;

        let tables = PhysicsTables::load(data_dir)?;
        let si_radius_cm = default_si_sphere_radius_cm(detector_thickness_cm);
        let fluence = super::monoenergetic_fluence(energy_mev);

        let phits_available = phits_sh.map(|p| p.exists()).unwrap_or(false);
        let run_phits = !skip_phits && phits_available;
        let phits_enabled = phits_sh.is_some();
        let phits_decks_dir = output.join("phits_decks");
        if phits_enabled {
            std::fs::create_dir_all(&phits_decks_dir)?;
        }
        let (si_volume_cm3, _) =
            sphere_volume_and_mass(si_radius_cm, MaterialKind::Si.density_g_cm3());

        let mut rows = Vec::new();
        for (depth_index, &shield_mm) in depths_mm.iter().enumerate() {
            let shield_g_cm2 = shield_g_cm2_from_mm(shield_mm);
            let task_seed = seed
                .wrapping_add((energy_mev * 1000.0) as u64)
                .wrapping_add(depth_index as u64);
            let n_3d = scaled_mc3d_histories(particle, shield_mm, histories_3d);

            let run_1d = run_1d_mono(&config, shield_g_cm2, histories_1d, task_seed)?;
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

            let rel = if run_1d.dose_rad_day.abs() > 0.0 {
                100.0 * (fwd_3d.dose_rad_day - run_1d.dose_rad_day) / run_1d.dose_rad_day
            } else {
                f64::NAN
            };

            let rows_1d = spectrum_rows_all(&run_1d);
            let b1_primary = {
                let b1 = deposit_rows_on_coupled_groups(al_m, &rows_1d);
                b1.iter()
                    .skip(_primary_base)
                    .take(primary_n)
                    .copied()
                    .collect::<Vec<_>>()
            };
            let b3_primary = spectrum_3d_primary_block(
                &fwd_3d.dose_mev_per_kg_by_group,
                _primary_base,
                primary_n,
            );
            let spectrum_l1 = normalized_l1_diff(&b1_primary, &b3_primary) * 100.0;

            let mut phits_track = f64::NAN;
            let mut track_3d_void = f64::NAN;
            let mut rel_phits = f64::NAN;

            if phits_enabled {
                let deck_slug = format!(
                    "mono_void_{}mm.inp",
                    shield_mm.to_string().replace('.', "p")
                );
                write_phits_void_sphere_deck(
                    &phits_decks_dir.join(&deck_slug),
                    shield_mm,
                    energy_mev,
                    si_radius_cm,
                    n_3d,
                )?;
                write_phits_geometry_check_deck(
                    &phits_decks_dir.join(format!("geo_check_{deck_slug}")),
                    shield_mm,
                    si_radius_cm,
                )?;

                let void_3d = solid_si_sphere_forward_mm(
                    shield_mm,
                    si_radius_cm,
                    &fluence,
                    ParticleKind::Rustino,
                    &mg,
                    &tables,
                    data_dir,
                    n_3d,
                    task_seed.wrapping_add(2),
                    true,
                    None,
                    HistorySamplingMode::Population,
                )?;
                track_3d_void = void_3d.flux_by_group.iter().sum::<f64>() * si_volume_cm3;

                if run_phits {
                    let case_out = output.join(format!("phits_runs/{deck_slug}"));
                    if run_phits_deck(
                        phits_sh.unwrap(),
                        &phits_decks_dir.join(&deck_slug),
                        &case_out,
                    )
                    .is_ok()
                    {
                        phits_track = parse_track_length_per_source(
                            &case_out.join("track_si.out"),
                            si_volume_cm3,
                        )?;
                    }
                }
                if track_3d_void > 0.0 && phits_track.is_finite() {
                    rel_phits = 100.0 * (phits_track - track_3d_void) / track_3d_void;
                }
            }

            rows.push(Row {
                particle: particle.to_string(),
                energy_mev,
                shield_mm,
                shield_g_cm2,
                dose_1d_rad: run_1d.dose_rad_day,
                dose_1d_std_rad: run_1d.dose_std_dev_rad.unwrap_or(f64::NAN),
                dose_3d_rad: fwd_3d.dose_rad_day,
                dose_3d_std_rad: fwd_3d.dose_std_rad,
                rel_3d_vs_1d_pct: rel,
                spectrum_l1_pct: spectrum_l1,
                spectrum_1d_bins: b1_primary,
                spectrum_3d_bins: b3_primary,
                histories_1d,
                histories_3d: n_3d,
                phits_track_length: phits_track,
                rustino_3d_track_length: track_3d_void,
                rel_phits_vs_3d_pct: rel_phits,
            });
        }

        let slug = format!("{}_{:.6}MeV", particle, energy_mev).replace('.', "p");
        let dose_csv = output.join(format!("mono_forward_1d_3d_{slug}.csv"));
        write_dose_csv(&dose_csv, &rows)?;
        let spec_csv = output.join(format!("mono_forward_1d_3d_{slug}_spectrum.csv"));
        write_spectrum_csv(&spec_csv, &spec_edges, &rows)?;

        let md_path = output.join(format!("mono_forward_1d_3d_{slug}.md"));
        write_markdown(
            &md_path,
            &rows,
            particle,
            energy_mev,
            detector_thickness_cm,
            si_radius_cm,
            hadron_e_max_mev,
            run_phits,
            phits_sh,
        )?;

        print_summary(&rows, particle, energy_mev, run_phits);
        Ok(())
    }

    fn write_dose_csv(path: &Path, rows: &[Row]) -> Result<()> {
        let mut w = crate::provenance::csv_writer(path)?;
        w.write_record([
            "particle",
            "energy_mev",
            "shield_mm",
            "shield_g_cm2",
            "dose_1d_rad_day",
            "dose_1d_std_rad",
            "dose_3d_rad_day",
            "dose_3d_std_rad",
            "rel_3d_vs_1d_pct",
            "spectrum_l1_pct",
            "histories_1d",
            "histories_3d",
            "phits_void_track_per_history",
            "rustino_3d_void_track_per_history",
            "rel_phits_vs_rustino_3d_pct",
        ])?;
        for r in rows {
            w.write_record([
                r.particle.clone(),
                format!("{:.6}", r.energy_mev),
                format!("{:.4}", r.shield_mm),
                format!("{:.6}", r.shield_g_cm2),
                format!("{:.6e}", r.dose_1d_rad),
                format!("{:.6e}", r.dose_1d_std_rad),
                format!("{:.6e}", r.dose_3d_rad),
                format!("{:.6e}", r.dose_3d_std_rad),
                format!("{:.4}", r.rel_3d_vs_1d_pct),
                format!("{:.4}", r.spectrum_l1_pct),
                r.histories_1d.to_string(),
                r.histories_3d.to_string(),
                if r.phits_track_length.is_finite() {
                    format!("{:.6e}", r.phits_track_length)
                } else {
                    "n/a".to_string()
                },
                format!("{:.6e}", r.rustino_3d_track_length),
                if r.rel_phits_vs_3d_pct.is_finite() {
                    format!("{:.4}", r.rel_phits_vs_3d_pct)
                } else {
                    "n/a".to_string()
                },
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
            header.push(format!("dose_1d_{:.1}mm", r.shield_mm));
            header.push(format!("dose_3d_{:.1}mm", r.shield_mm));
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
        particle: ParticleKind,
        energy_mev: f64,
        detector_thickness_cm: f64,
        si_radius_cm: f64,
        hadron_e_max_mev: f64,
        phits_ran: bool,
        phits_sh: Option<&Path>,
    ) -> Result<()> {
        let mut md = String::new();
        writeln!(md, "# Mono-energetic 1D vs 3D forward comparison")?;
        writeln!(md)?;
        writeln!(md, "| Parameter | Value |")?;
        writeln!(md, "|-----------|-------|")?;
        writeln!(md, "| Primary | `{particle}` |")?;
        writeln!(md, "| Energy | {energy_mev:.4} MeV |")?;
        if energy_mev > hadron_e_max_mev {
            writeln!(
                md,
                "| Spectrum note | Primary energy exceeds hadron mesh E_max ({hadron_e_max_mev:.2} MeV); L1 compares degraded hadron-block deposits only |"
            )?;
        }
        writeln!(md, "| 1D geometry | `Spherical4Pi` transport engine |")?;
        writeln!(
            md,
            "| 3D geometry | Solid Si sphere (r = {si_radius_cm:.6} cm) + Al shell + isotropic exterior source at Al outer surface |"
        )?;
        writeln!(
            md,
            "| Si target | Slab-equivalent sphere from detector thickness {detector_thickness_cm} cm (1 cm² face) |"
        )?;
        writeln!(md)?;
        writeln!(md, "## Dose comparison (interactive physics)")?;
        writeln!(md)?;
        writeln!(
            md,
            "| Al mm | Al g/cm² | 1D dose rad/day | 3D dose rad/day | 3D/1D − 1 [%] | Spectrum L1 [%] |"
        )?;
        writeln!(md, "|------:|---------:|----------------:|----------------:|----------------:|------------------:|")?;
        for r in rows {
            let spec = if r.spectrum_l1_pct.is_nan() {
                "n/a".to_string()
            } else {
                format!("{:.1}", r.spectrum_l1_pct)
            };
            writeln!(
                md,
                "| {:.1} | {:.4} | {:.4e} | {:.4e} | {:+.1} | {} |",
                r.shield_mm, r.shield_g_cm2, r.dose_1d_rad, r.dose_3d_rad, r.rel_3d_vs_1d_pct, spec,
            )?;
        }
        writeln!(md)?;
        writeln!(md, "## Void isotropic source check (Rustino 3D vs PHITS)")?;
        writeln!(md)?;
        writeln!(
            md,
            "| PHITS void | PHITS inner void (`mat=0`); `s-type=9` + `dir=iso`; totfact={PHITS_EXTERIOR_ISO_CALIB} |"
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
                "skipped (`--skip-phits` or missing launcher)"
            }
        )?;
        writeln!(
            md,
            "| SRTC analogue | Rustino 3D `SphericalExteriorSource` track length in Si sphere (geometry/source only) |"
        )?;
        writeln!(md)?;
        writeln!(
            md,
            "| Al mm | Rustino 3D track/hist | PHITS track/hist | PHITS/Rustino3D − 1 [%] |"
        )?;
        writeln!(
            md,
            "|------:|----------------------:|-----------------:|------------------------:|"
        )?;
        for r in rows {
            let phits = if r.phits_track_length.is_finite() {
                format!("{:.4e}", r.phits_track_length)
            } else {
                "n/a".to_string()
            };
            let rel = if r.rel_phits_vs_3d_pct.is_finite() {
                format!("{:+.1}", r.rel_phits_vs_3d_pct)
            } else {
                "n/a".to_string()
            };
            writeln!(
                md,
                "| {:.1} | {:.4e} | {} | {} |",
                r.shield_mm, r.rustino_3d_track_length, phits, rel,
            )?;
        }
        std::fs::write(path, crate::provenance::stamp(path, &md))?;
        eprintln!("Wrote {}", path.display());
        Ok(())
    }

    fn print_summary(rows: &[Row], particle: ParticleKind, energy_mev: f64, phits_ran: bool) {
        println!("\n=== Mono forward 1D vs 3D ({particle} {energy_mev} MeV) ===");
        for r in rows {
            let spec = if r.spectrum_l1_pct.is_nan() {
                "n/a".to_string()
            } else {
                format!("{:>5.1}%", r.spectrum_l1_pct)
            };
            print!(
                "Al {:>6.1} mm  1D {:>12.4e}  3D {:>12.4e}  Δ {:>+8.1}%  spec L1 {}",
                r.shield_mm, r.dose_1d_rad, r.dose_3d_rad, r.rel_3d_vs_1d_pct, spec,
            );
            if phits_ran && r.phits_track_length.is_finite() {
                print!("  PHITS/Rustino3D {:>+6.1}%", r.rel_phits_vs_3d_pct);
            }
            println!();
        }
    }

    pub fn default_depths_mm() -> &'static [f64] {
        &DEFAULT_DEPTHS_MM
    }
}

#[cfg(feature = "geometry_3d")]
pub use inner::{compare_mono_forward_1d_3d, default_depths_mm};

#[cfg(not(feature = "geometry_3d"))]
pub fn compare_mono_forward_1d_3d(
    _data_dir: &std::path::Path,
    _mg_data_dir: &std::path::Path,
    _output: &std::path::Path,
    _particle: crate::physics::ParticleKind,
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
        "compare-mono-forward-1d-3d requires `geometry_3d`; rebuild with \
         `cargo run --features geometry_3d -- compare-mono-forward-1d-3d ...`"
    )
}

#[cfg(not(feature = "geometry_3d"))]
pub fn default_depths_mm() -> &'static [f64] {
    &[0.1, 1.0, 10.0, 50.0, 100.0]
}
