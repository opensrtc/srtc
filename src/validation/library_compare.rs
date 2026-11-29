//! Library selection comparison: 3D adjoint MC dose vs depth in Al for
//! protons (AP9), electrons (AE9 primary), and bremsstrahlung photons (AE9 → γ)
//! across JENDL-5, JEFF-4.0, TENDL-2025, ENDF-B-VIII.1, and composite.

#[cfg(feature = "geometry_3d")]
mod inner {
    use anyhow::{Context, Result};
    use std::collections::HashMap;
    use std::fmt::Write as _;
    use std::path::{Path, PathBuf};

    use srtc_data::{LibrarySelection, MultigroupBuildConfig};

    use crate::io::TransportGeometry;
    use crate::physics::{MaterialKind, ParticleKind};
    use crate::validation::adjoint_3d_sweep::{sweep_adjoint_3d_irene, Adjoint3dRow};

    /// Libraries to compare when none are specified explicitly.
    pub const DEFAULT_LIBRARIES: &[LibrarySelection] = &[
        LibrarySelection::Jendl5,
        LibrarySelection::Jeff40,
        LibrarySelection::EndfB8,
        LibrarySelection::Tendl2025,
        LibrarySelection::Composite,
    ];

    fn lib_dirname(lib: LibrarySelection) -> &'static str {
        match lib {
            LibrarySelection::Jendl5 => "jendl-5",
            LibrarySelection::Jeff40 => "jeff-4.0",
            LibrarySelection::Tendl2025 => "tendl-2025",
            LibrarySelection::EndfB8 => "endf-b-viii.1",
            LibrarySelection::Composite => "composite",
        }
    }

    fn lib_label(lib: LibrarySelection) -> &'static str {
        match lib {
            LibrarySelection::Jendl5 => "JENDL-5",
            LibrarySelection::Jeff40 => "JEFF-4.0",
            LibrarySelection::Tendl2025 => "TENDL-2025",
            LibrarySelection::EndfB8 => "ENDF-B-VIII.1",
            LibrarySelection::Composite => "Composite",
        }
    }

    fn mm_key(mm: f64) -> u64 {
        (mm * 1000.0).round() as u64
    }

    /// Ensure `multigroup_coupled.h5` exists for `lib` under `{processed_base}/{lib_dirname}`.
    /// Stopping tables are pulled from `stopping_src_dir` (typically the JENDL-5 dir that
    /// already has `em_stopping.h5` so we don't re-derive NIST tables per library).
    fn ensure_mg_dir(
        repo: &Path,
        processed_base: &Path,
        lib: LibrarySelection,
        stopping_src_dir: &Path,
        jobs: usize,
    ) -> Result<PathBuf> {
        let lib_dir = processed_base.join(lib_dirname(lib));
        let mg_path = lib_dir.join("multigroup_coupled.h5");

        if mg_path.is_file() {
            eprintln!(
                "srtc: reusing {} multigroup data at {}",
                lib_label(lib),
                lib_dir.display()
            );
            return Ok(lib_dir);
        }

        eprintln!(
            "srtc: building {} multigroup data (Al + Si) ...",
            lib_label(lib)
        );
        std::fs::create_dir_all(&lib_dir)
            .with_context(|| format!("creating {}", lib_dir.display()))?;

        let material_ids = srtc_data::resolve_run_material_ids(repo, &["Al", "Si"])?;
        let cfg = MultigroupBuildConfig {
            out: lib_dir.clone(),
            library: lib,
            jobs,
            stopping_dir: Some(stopping_src_dir.to_path_buf()),
            ..Default::default()
        };
        srtc_data::build_multigroup(repo, &material_ids, &cfg)?;

        Ok(lib_dir)
    }

    /// Run the 3D adjoint dose-depth sweep for protons, electrons (primary + brem photon)
    /// across all specified libraries and write three comparison tables to `output`.
    ///
    /// - Proton table  : AP9 source → proton stopping dose
    /// - Electron table: AE9 source → primary electron dose (no brem)
    /// - Photon table  : AE9 source → bremsstrahlung photon dose (adjoint γ pass)
    pub fn compare_library_dose_depth(
        export_dir: &Path,
        data_dir: &Path,
        processed_base: &Path,
        output: &Path,
        mc3d_histories: usize,
        seed: u64,
        jobs: usize,
        libraries: &[LibrarySelection],
        depths_mm: &[f64],
    ) -> Result<()> {
        std::fs::create_dir_all(output)
            .with_context(|| format!("creating {}", output.display()))?;

        let repo = Path::new(env!("CARGO_MANIFEST_DIR"));
        // NIST stopping tables come from the default (JENDL-5) dir where they were
        // originally built; they are library-independent so we don't rebuild per library.
        let stopping_src = processed_base.join("jendl-5");

        let all_depths = depths_mm.is_empty();

        // ── per-library sweep ──────────────────────────────────────────────────
        let mut library_rows: Vec<(LibrarySelection, Vec<Adjoint3dRow>)> = Vec::new();

        for &lib in libraries {
            let mg_dir = ensure_mg_dir(repo, processed_base, lib, &stopping_src, jobs)?;
            let stub = output.join(lib_dirname(lib));
            std::fs::create_dir_all(&stub)?;

            eprintln!("srtc: running 3D adjoint sweep for {} ...", lib_label(lib));
            let rows = sweep_adjoint_3d_irene(
                export_dir,
                data_dir,
                &mg_dir,
                &stub,
                0.01,
                // Spherical4Pi (solid-sphere 4π): matches the Shield2Dose reference (its
                // export header is `Spherical4pi`) and the Geant4 adjoint sphere app.
                // StraightAhead (one-sided slab, fluence_scale 0.25) under-counts the 4π
                // dose ~4-8× — a geometry-convention mismatch, not an SRTC transport bug.
                TransportGeometry::Spherical4Pi,
                mc3d_histories,
                seed,
                all_depths,
                depths_mm,
                jobs,
            )?;
            library_rows.push((lib, rows));
        }

        // ── collect unique depths and S2D references ──────────────────────────
        let first = &library_rows[0].1;

        let proton_depths: Vec<f64> = {
            let mut v: Vec<f64> = first
                .iter()
                .filter(|r| r.particle == ParticleKind::Proton)
                .map(|r| r.shield_mm)
                .collect();
            v.sort_by(|a, b| a.partial_cmp(b).unwrap());
            v
        };
        let electron_depths: Vec<f64> = {
            let mut v: Vec<f64> = first
                .iter()
                .filter(|r| r.particle == ParticleKind::Electron)
                .map(|r| r.shield_mm)
                .collect();
            v.sort_by(|a, b| a.partial_cmp(b).unwrap());
            v
        };

        let proton_s2d: HashMap<u64, f64> = first
            .iter()
            .filter(|r| r.particle == ParticleKind::Proton)
            .map(|r| (mm_key(r.shield_mm), r.shield2dose_rad))
            .collect();
        let electron_s2d: HashMap<u64, f64> = first
            .iter()
            .filter(|r| r.particle == ParticleKind::Electron)
            .map(|r| (mm_key(r.shield_mm), r.shield2dose_rad))
            .collect();

        // ── write the three tables ─────────────────────────────────────────────
        write_table(
            output,
            "proton",
            "AP9 proton (total stopping dose)",
            &proton_depths,
            &library_rows,
            ParticleKind::Proton,
            &proton_s2d,
            libraries,
            |r| (r.adj_3d_rad, r.adj_3d_std_rad),
        )?;

        write_table(
            output,
            "electron_primary",
            "AE9 electron (primary ionisation dose only)",
            &electron_depths,
            &library_rows,
            ParticleKind::Electron,
            &electron_s2d,
            libraries,
            |r| (r.adj_3d_primary_rad, r.adj_3d_std_rad),
        )?;

        write_table(
            output,
            "photon_brem",
            "AE9 electron → bremsstrahlung photon dose in Si",
            &electron_depths,
            &library_rows,
            ParticleKind::Electron,
            // No direct S2D reference for the photon-only component.
            &HashMap::new(),
            libraries,
            |r| (r.adj_3d_photon_rad, r.adj_3d_std_rad),
        )?;

        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn write_table(
        output: &Path,
        tag: &str,
        title: &str,
        depths: &[f64],
        library_rows: &[(LibrarySelection, Vec<Adjoint3dRow>)],
        filter_particle: ParticleKind,
        s2d: &HashMap<u64, f64>,
        libraries: &[LibrarySelection],
        dose_fn: impl Fn(&Adjoint3dRow) -> (f64, f64),
    ) -> Result<()> {
        // (lib_idx, mm_key) → (dose, se)
        let mut dose_map: HashMap<(usize, u64), (f64, f64)> = HashMap::new();
        for (lib_idx, (_, rows)) in library_rows.iter().enumerate() {
            for r in rows.iter().filter(|r| r.particle == filter_particle) {
                let (dose, se) = dose_fn(r);
                dose_map.insert((lib_idx, mm_key(r.shield_mm)), (dose, se));
            }
        }

        let al_dens = MaterialKind::Al.density_g_cm3();

        // ── CSV ──
        let csv_path = output.join(format!("library_compare_{tag}.csv"));
        let mut csv = crate::provenance::csv_writer(&csv_path)?;
        let mut hdr: Vec<String> = vec!["depth_mm_al".into(), "depth_g_cm2_al".into()];
        for &lib in libraries {
            hdr.push(format!("{}_rad", lib_dirname(lib)));
            hdr.push(format!("{}_se_rad", lib_dirname(lib)));
        }
        hdr.push("shield2dose_rad".into());
        for &lib in libraries {
            hdr.push(format!("{}_pct_vs_jendl5", lib_dirname(lib)));
        }
        for &lib in libraries {
            hdr.push(format!("{}_pct_vs_s2d", lib_dirname(lib)));
        }
        csv.write_record(&hdr)?;

        for &d in depths {
            let key = mm_key(d);
            let s2d_val = s2d.get(&key).copied().unwrap_or(f64::NAN);
            let jendl_dose = dose_map.get(&(0, key)).map(|(v, _)| *v).unwrap_or(f64::NAN);

            let mut row: Vec<String> = vec![d.to_string(), (d * al_dens / 10.0).to_string()];
            for li in 0..libraries.len() {
                let (dose, se) = dose_map
                    .get(&(li, key))
                    .copied()
                    .unwrap_or((f64::NAN, f64::NAN));
                row.push(dose.to_string());
                row.push(se.to_string());
            }
            row.push(s2d_val.to_string());
            // pct vs jendl-5 (first library)
            for li in 0..libraries.len() {
                let dose = dose_map
                    .get(&(li, key))
                    .map(|(v, _)| *v)
                    .unwrap_or(f64::NAN);
                row.push(pct(dose, jendl_dose).to_string());
            }
            // pct vs s2d
            for li in 0..libraries.len() {
                let dose = dose_map
                    .get(&(li, key))
                    .map(|(v, _)| *v)
                    .unwrap_or(f64::NAN);
                row.push(pct(dose, s2d_val).to_string());
            }
            csv.write_record(&row)?;
        }
        csv.flush()?;

        // ── Markdown ──
        let md_path = output.join(format!("library_compare_{tag}.md"));
        let mut md = String::new();
        writeln!(md, "# Library comparison — {title}")?;
        writeln!(md)?;
        writeln!(
            md,
            "Source: IRENE 350 km AP9/AE9 spectra; Si thin detector (0.01 cm); Al slab; StraightAhead geometry."
        )?;
        writeln!(
            md,
            "S2D reference: Shield2Dose Spherical4π omnidirectional (geometry differs — see notes)."
        )?;
        writeln!(md)?;

        // Header row
        let mut hdr_md = "| Al (mm) | Al (g/cm²) |".to_string();
        for &lib in libraries {
            write!(hdr_md, " {} (rad) |", lib_label(lib))?;
        }
        if !s2d.is_empty() {
            hdr_md.push_str(" S2D (rad) |");
        }
        // ratio columns vs JENDL-5
        for &lib in libraries {
            write!(hdr_md, " {}÷JENDL-5 |", lib_label(lib))?;
        }
        if !s2d.is_empty() {
            for &lib in libraries {
                write!(hdr_md, " {}%S2D |", lib_label(lib))?;
            }
        }
        writeln!(md, "{hdr_md}")?;

        // Separator
        let n_extra = if s2d.is_empty() {
            0
        } else {
            1 + libraries.len()
        };
        let sep_cols = 2 + libraries.len() + libraries.len() + n_extra;
        let sep: String = (0..sep_cols).map(|_| "|:---:").collect::<String>() + "|";
        writeln!(md, "{sep}")?;

        // Data rows
        for &d in depths {
            let key = mm_key(d);
            let s2d_val = s2d.get(&key).copied().unwrap_or(f64::NAN);
            let jendl_dose = dose_map.get(&(0, key)).map(|(v, _)| *v).unwrap_or(f64::NAN);

            let mut row_md = format!("| {d:.1} | {:.3} |", d * al_dens / 10.0);
            for li in 0..libraries.len() {
                let dose = dose_map
                    .get(&(li, key))
                    .map(|(v, _)| *v)
                    .unwrap_or(f64::NAN);
                if dose.is_finite() && dose > 0.0 {
                    write!(row_md, " {dose:.3e} |")?;
                } else {
                    row_md.push_str(" — |");
                }
            }
            if !s2d.is_empty() {
                if s2d_val.is_finite() {
                    write!(row_md, " {s2d_val:.3e} |")?;
                } else {
                    row_md.push_str(" — |");
                }
            }
            for li in 0..libraries.len() {
                let dose = dose_map
                    .get(&(li, key))
                    .map(|(v, _)| *v)
                    .unwrap_or(f64::NAN);
                let r = ratio(dose, jendl_dose);
                if r.is_finite() {
                    write!(row_md, " {r:.3} |")?;
                } else {
                    row_md.push_str(" — |");
                }
            }
            if !s2d.is_empty() {
                for li in 0..libraries.len() {
                    let dose = dose_map
                        .get(&(li, key))
                        .map(|(v, _)| *v)
                        .unwrap_or(f64::NAN);
                    let p = pct(dose, s2d_val);
                    if p.is_finite() {
                        write!(row_md, " {:+.0}% |", p)?;
                    } else {
                        row_md.push_str(" — |");
                    }
                }
            }
            writeln!(md, "{row_md}")?;
        }

        writeln!(md)?;
        writeln!(
            md,
            "**Ratio columns**: library dose ÷ JENDL-5 dose (1.000 = identical)."
        )?;
        if !s2d.is_empty() {
            writeln!(
                md,
                "**%S2D**: (library − S2D) / S2D × 100.  \
                 Geometry mismatch (slab vs sphere) dominates at 2–10 mm Al."
            )?;
        }

        std::fs::write(&md_path, crate::provenance::stamp(&md_path, &md))?;
        eprintln!("library compare: wrote {}", md_path.display());
        Ok(())
    }

    fn pct(a: f64, reference: f64) -> f64 {
        if a.is_finite() && reference.is_finite() && reference != 0.0 {
            100.0 * (a - reference) / reference
        } else {
            f64::NAN
        }
    }

    fn ratio(a: f64, reference: f64) -> f64 {
        if a.is_finite() && reference.is_finite() && reference != 0.0 {
            a / reference
        } else {
            f64::NAN
        }
    }
}

#[cfg(feature = "geometry_3d")]
pub use inner::{compare_library_dose_depth, DEFAULT_LIBRARIES};

#[cfg(not(feature = "geometry_3d"))]
pub fn compare_library_dose_depth(
    _export_dir: &std::path::Path,
    _data_dir: &std::path::Path,
    _processed_base: &std::path::Path,
    _output: &std::path::Path,
    _mc3d_histories: usize,
    _seed: u64,
    _jobs: usize,
    _libraries: &[srtc_data::LibrarySelection],
    _depths_mm: &[f64],
) -> anyhow::Result<()> {
    anyhow::bail!("compare-library-selection requires --features geometry_3d")
}
