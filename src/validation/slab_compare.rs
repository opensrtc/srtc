//! Compare SRTC against Shield2Dose finite- and semi-infinite-slab references.

use anyhow::{bail, Context, Result};
use std::fmt::Write as _;
use std::path::Path;
use std::str::FromStr;

use crate::io::TransportGeometry;
use crate::parallel::resolve_jobs;
use crate::validation::shield2dose::{
    build_tasks, discover_slab_export_dirs, inspect_export_dir, parse_irene_fluence,
    parse_shield2dose, resolve_case_files, run_depth_tasks_parallel, SlabReference,
    AL_DENSITY_G_CM3, SHIELD2DOSE_CASES,
};

const SUMMARY_DEPTHS_MM: [f64; 6] = [0.1, 0.5, 1.0, 10.0, 50.0, 100.0];
const FINITE_GEOM: &str = "FiniteSlab";
const SEMI_GEOM: &str = "SemiInfiniteSlab";

#[derive(Debug, Clone)]
pub struct SlabCompareRow {
    pub shield2dose_geometry: String,
    pub srtc_geometry: TransportGeometry,
    pub particle: &'static str,
    pub model: &'static str,
    pub shield_mm: f64,
    pub shield2dose_rad: f64,
    pub srtc_forward_rad: f64,
    pub rel_fwd_s2d: f64,
}

/// Resolve finite- and semi-infinite-slab Shield2Dose export directories.
pub fn resolve_slab_references(
    finite_export_dir: Option<&Path>,
    infinite_export_dir: Option<&Path>,
    search_base: &Path,
) -> Result<Vec<SlabReference>> {
    let mut references = Vec::new();
    if let Some(dir) = finite_export_dir {
        references.push(inspect_export_dir(dir)?);
    }
    if let Some(dir) = infinite_export_dir {
        let reference = inspect_export_dir(dir)?;
        if !references
            .iter()
            .any(|existing| existing.export_dir == reference.export_dir)
        {
            references.push(reference);
        }
    }
    if references.is_empty() {
        let (finite, infinite) = discover_slab_export_dirs(search_base)?;
        if let Some(reference) = finite {
            references.push(reference);
        }
        if let Some(reference) = infinite {
            if !references
                .iter()
                .any(|existing| existing.export_dir == reference.export_dir)
            {
                references.push(reference);
            }
        }
    }
    if references.is_empty() {
        bail!(
            "no finite- or semi-infinite-slab Shield2Dose export directories found.\n\
             Place IRENE exports under {} (same layout as 350x350x53_export) with \
             `# Shielding geometry: FiniteSlab` or `# Shielding geometry: SemiInfiniteSlab`, \
             or pass --finite-export-dir / --infinite-export-dir explicitly.",
            search_base.display()
        );
    }
    Ok(references)
}

/// Rewrite `slab_compare.md` from an existing `slab_compare.csv` (no Monte Carlo).
pub fn regenerate_markdown_from_csv(
    csv_path: &Path,
    md_path: &Path,
    finite_export_dir: Option<&Path>,
    infinite_export_dir: Option<&Path>,
    search_base: &Path,
) -> Result<()> {
    let references = resolve_slab_references(finite_export_dir, infinite_export_dir, search_base)?;
    let rows = load_rows_from_csv(csv_path)?;
    write_markdown(md_path, &references, &rows)
}

pub fn compare_slab_geometries(
    finite_export_dir: Option<&Path>,
    infinite_export_dir: Option<&Path>,
    search_base: &Path,
    data_dir: &Path,
    _mg_data_dir: Option<&Path>,
    output: &Path,
    detector_thickness_cm: f64,
    histories_per_bin: u64,
    seed: u64,
    jobs: usize,
    markdown_only: bool,
) -> Result<Vec<SlabCompareRow>> {
    std::fs::create_dir_all(output).with_context(|| format!("creating {}", output.display()))?;
    let references = resolve_slab_references(finite_export_dir, infinite_export_dir, search_base)?;
    let csv_path = output.join("slab_compare.csv");
    let md_path = output.join("slab_compare.md");

    if markdown_only {
        regenerate_markdown_from_csv(
            &csv_path,
            &md_path,
            finite_export_dir,
            infinite_export_dir,
            search_base,
        )?;
        eprintln!("Wrote {} from {}", md_path.display(), csv_path.display());
        return load_rows_from_csv(&csv_path);
    }

    let mut rows = Vec::new();
    let mut writer = crate::provenance::csv_writer(&csv_path)?;
    writer.write_record([
        "shield2dose_geometry",
        "srtc_transport_geometry",
        "export_dir",
        "particle",
        "model",
        "shield_mm_al",
        "shield_g_cm2_al",
        "shield2dose_rad",
        "srtc_forward_rad",
        "srtc_forward_std_rad",
        "rel_err_fwd_vs_s2d_pct",
        "histories",
    ])?;

    println!(
        "{:>18} {:>14} {:>8} {:>8} {:>12} {:>12} {:>9}",
        "S2D geometry", "SRTC geom", "particle", "Al mm", "S2D rad", "SRTC rad", "fwd%S2D"
    );
    println!("{}", "-".repeat(96));

    for reference in &references {
        let tasks = build_tasks(
            &reference.export_dir,
            data_dir,
            detector_thickness_cm,
            reference.srtc_geometry,
            histories_per_bin,
            seed,
        )?;
        let worker_count = resolve_jobs(Some(jobs), tasks.len());
        let (mc_results, _meta) = run_depth_tasks_parallel(&tasks, worker_count)?;

        for case in SHIELD2DOSE_CASES {
            let (fluence_path, dose_path) = resolve_case_files(&reference.export_dir, &case)?;
            let _fluence = parse_irene_fluence(&fluence_path)?;
            let dose_depths = parse_shield2dose(&dose_path)?;

            for (depth_index, (shield_mm, shield2dose_rad)) in dose_depths.iter().enumerate() {
                let mc = mc_results
                    .iter()
                    .find(|result| {
                        result.particle_label == case.particle_label
                            && result.depth_index == depth_index
                    })
                    .with_context(|| {
                        format!(
                            "missing MC result for {} {} at {:.1} mm",
                            reference.shield2dose_geometry, case.particle_label, shield_mm
                        )
                    })?;
                let srtc_forward_rad = mc.run.dose_rad_day;
                let rel_fwd_s2d = rel_err_pct(srtc_forward_rad, *shield2dose_rad);
                let shield_g_cm2 = *shield_mm * AL_DENSITY_G_CM3 / 10.0;

                println!(
                    "{:>18} {:>14} {:>8} {:8.1} {:12.4e} {:12.4e} {:9.2}",
                    reference.shield2dose_geometry,
                    reference.srtc_geometry,
                    case.particle_label,
                    shield_mm,
                    shield2dose_rad,
                    srtc_forward_rad,
                    rel_fwd_s2d,
                );

                writer.write_record([
                    reference.shield2dose_geometry.clone(),
                    reference.srtc_geometry.to_string(),
                    reference.export_dir.display().to_string(),
                    case.particle_label.to_string(),
                    case.model.to_string(),
                    shield_mm.to_string(),
                    shield_g_cm2.to_string(),
                    shield2dose_rad.to_string(),
                    srtc_forward_rad.to_string(),
                    mc.run.dose_std_dev_rad.unwrap_or(f64::NAN).to_string(),
                    rel_fwd_s2d.to_string(),
                    mc.run.histories.to_string(),
                ])?;

                rows.push(SlabCompareRow {
                    shield2dose_geometry: reference.shield2dose_geometry.clone(),
                    srtc_geometry: reference.srtc_geometry,
                    particle: case.particle_label,
                    model: case.model,
                    shield_mm: *shield_mm,
                    shield2dose_rad: *shield2dose_rad,
                    srtc_forward_rad,
                    rel_fwd_s2d,
                });
            }
        }
    }

    writer.flush()?;
    write_markdown(&md_path, &references, &rows)?;
    eprintln!("Wrote {} and {}", csv_path.display(), md_path.display());
    Ok(rows)
}

fn load_rows_from_csv(csv_path: &Path) -> Result<Vec<SlabCompareRow>> {
    let mut reader = crate::provenance::csv_reader_builder()
        .from_path(csv_path)
        .with_context(|| format!("reading {}", csv_path.display()))?;
    // Look columns up by HEADER NAME, not position: CSVs written by older
    // revisions carry extra columns (the retired deterministic-adjoint set) and
    // positional indices silently read the wrong field.
    let headers = reader.headers().context("reading CSV header row")?.clone();
    let index_of = |name: &str| -> Result<usize> {
        headers
            .iter()
            .position(|h| h == name)
            .with_context(|| format!("{} has no '{name}' column", csv_path.display()))
    };
    let i_geometry = index_of("shield2dose_geometry")?;
    let i_srtc_geometry = index_of("srtc_transport_geometry")?;
    let i_particle = index_of("particle")?;
    let i_model = index_of("model")?;
    let i_shield_mm = index_of("shield_mm_al")?;
    let i_s2d_rad = index_of("shield2dose_rad")?;
    let i_fwd_rad = index_of("srtc_forward_rad")?;
    let i_rel_fwd = index_of("rel_err_fwd_vs_s2d_pct")?;

    let mut rows = Vec::new();
    for result in reader.records() {
        let record = result?;
        let field = |i: usize| record.get(i).unwrap_or_default();
        let srtc_geometry =
            TransportGeometry::from_str(field(i_srtc_geometry)).with_context(|| {
                format!(
                    "invalid srtc_transport_geometry {:?}",
                    field(i_srtc_geometry)
                )
            })?;
        let shield_mm: f64 = field(i_shield_mm).parse().context("shield_mm_al")?;
        let shield2dose_rad: f64 = field(i_s2d_rad).parse().context("shield2dose_rad")?;
        let srtc_forward_rad: f64 = field(i_fwd_rad).parse().context("srtc_forward_rad")?;
        let rel_fwd_s2d: f64 = field(i_rel_fwd).parse().context("rel_err_fwd_vs_s2d_pct")?;
        let particle = match field(i_particle) {
            "proton" => "proton",
            "electron" => "electron",
            other => bail!("unknown particle {other:?}"),
        };
        let model = match field(i_model) {
            "AP9" => "AP9",
            "AE9" => "AE9",
            other => bail!("unknown model {other:?}"),
        };
        rows.push(SlabCompareRow {
            shield2dose_geometry: field(i_geometry).to_string(),
            srtc_geometry,
            particle,
            model,
            shield_mm,
            shield2dose_rad,
            srtc_forward_rad,
            rel_fwd_s2d,
        });
    }
    Ok(rows)
}

fn write_markdown(
    path: &Path,
    references: &[SlabReference],
    rows: &[SlabCompareRow],
) -> Result<()> {
    let has_side_by_side = rows.iter().any(|r| r.shield2dose_geometry == FINITE_GEOM)
        && rows.iter().any(|r| r.shield2dose_geometry == SEMI_GEOM);

    let mut out = String::new();
    writeln!(
        out,
        "# Slab geometry comparison: Shield2Dose vs SRTC\n\n\
         Benchmark of Shield2Dose **FiniteSlab** and **SemiInfiniteSlab** reference doses against \
         **SRTC forward Monte Carlo** (collision transport with geometry mapped per export).\n\n\
         Relative errors: `(SRTC − Shield2Dose) / Shield2Dose × 100%` (same sign convention as \
         `triple_compare.md`).\n"
    )?;

    writeln!(out, "## Geometry mapping\n")?;
    writeln!(
        out,
        "| Shield2Dose geometry | SRTC transport geometry | Physical model |\n\
         |---|---|---|\n\
         | `FiniteSlab` | `infinite_slab` | 2π isotropic fluence on a finite planar Al slab; dose at transmission surface |\n\
         | `SemiInfiniteSlab` | `straight_ahead` | depth dose in a semi-infinite Al medium (ShieldDose straight-ahead) |\n\
         | `Spherical4pi` | `spherical_4pi` | solid spherical shell, 4π isotropic (included only if passed explicitly) |\n"
    )?;

    writeln!(out, "## Reference directories\n")?;
    for reference in references {
        writeln!(
            out,
            "- `{}`: Shield2Dose `{}` → SRTC `{}`",
            reference.export_dir.display(),
            reference.shield2dose_geometry,
            reference.srtc_geometry,
        )?;
    }
    writeln!(out)?;

    if has_side_by_side {
        writeln!(
            out,
            "## Side-by-side: finite slab vs semi-infinite\n\n\
             Shield2Dose references from `FiniteSlab` and `SemiInfiniteSlab` exports; SRTC uses \
             `infinite_slab` and `straight_ahead` respectively. Rows align on aluminum thickness (mm).\n"
        )?;
        for (particle, model, heading) in [
            ("proton", "AP9", "### Protons (AP9)"),
            ("electron", "AE9", "### Electrons (AE9)"),
        ] {
            writeln!(out, "{heading}\n")?;
            side_by_side_table(&mut out, rows, particle, model, None)?;
            writeln!(out)?;
        }
    }

    for reference in references {
        writeln!(
            out,
            "## {} (SRTC `{}`)\n",
            reference.shield2dose_geometry, reference.srtc_geometry
        )?;
        for (particle, model, heading) in [
            ("proton", "AP9", "### Protons (AP9)"),
            ("electron", "AE9", "### Electrons (AE9)"),
        ] {
            let subset: Vec<SlabCompareRow> = rows
                .iter()
                .filter(|row| {
                    row.shield2dose_geometry == reference.shield2dose_geometry
                        && row.particle == particle
                        && row.model == model
                })
                .cloned()
                .collect();
            writeln!(out, "{heading}\n")?;
            markdown_table(&mut out, &subset)?;
            writeln!(out)?;
        }
    }

    writeln!(
        out,
        "## Summary at key depths\n\n\
         Selected rows nearest {:.1}, {:.1}, {:.1}, {:.0}, {:.0}, and {:.0} mm aluminum \
         (closest depth on each reference grid).\n",
        SUMMARY_DEPTHS_MM[0],
        SUMMARY_DEPTHS_MM[1],
        SUMMARY_DEPTHS_MM[2],
        SUMMARY_DEPTHS_MM[3],
        SUMMARY_DEPTHS_MM[4],
        SUMMARY_DEPTHS_MM[5],
    )?;

    if has_side_by_side {
        writeln!(out, "### Combined finite vs semi-infinite\n")?;
        for (particle, model, heading) in [
            ("proton", "AP9", "#### Protons"),
            ("electron", "AE9", "#### Electrons"),
        ] {
            writeln!(out, "{heading}\n")?;
            side_by_side_table(&mut out, rows, particle, model, Some(&SUMMARY_DEPTHS_MM))?;
            writeln!(out)?;
        }
    }

    for reference in references {
        writeln!(out, "### {}\n", reference.shield2dose_geometry)?;
        for (particle, model, heading) in [
            ("proton", "AP9", "#### Protons"),
            ("electron", "AE9", "#### Electrons"),
        ] {
            let subset: Vec<SlabCompareRow> = rows
                .iter()
                .filter(|row| {
                    row.shield2dose_geometry == reference.shield2dose_geometry
                        && row.particle == particle
                        && row.model == model
                })
                .cloned()
                .collect();
            let summary: Vec<SlabCompareRow> = SUMMARY_DEPTHS_MM
                .iter()
                .filter_map(|depth| nearest_row(&subset, *depth))
                .collect();
            writeln!(out, "{heading}\n")?;
            markdown_table(&mut out, &summary)?;
            writeln!(out)?;
        }
    }

    writeln!(out, "### Notes\n")?;
    writeln!(
        out,
        "- **Finite vs semi-infinite (protons):** Shield2Dose references match between geometries at \
         the same depth; SRTC forward MC also matches when both use the same mapped transport for \
         this benchmark setup.\n\
         - **Finite vs semi-infinite (electrons):** Shield2Dose doses differ between `FiniteSlab` \
         and `SemiInfiniteSlab` at the same mm Al; SRTC forward tracks each reference separately.\n\
         - **Deep shields (900 mm):** Near-zero MC dose yields large negative percent errors vs \
         Shield2Dose.\n"
    )?;

    std::fs::write(path, crate::provenance::stamp(path, &out))
        .with_context(|| format!("writing {}", path.display()))?;
    Ok(())
}

fn side_by_side_table(
    out: &mut String,
    rows: &[SlabCompareRow],
    particle: &str,
    model: &str,
    depths: Option<&[f64]>,
) -> Result<()> {
    let finite: Vec<&SlabCompareRow> = rows
        .iter()
        .filter(|r| {
            r.shield2dose_geometry == FINITE_GEOM && r.particle == particle && r.model == model
        })
        .collect();
    let semi: Vec<&SlabCompareRow> = rows
        .iter()
        .filter(|r| {
            r.shield2dose_geometry == SEMI_GEOM && r.particle == particle && r.model == model
        })
        .collect();
    if finite.is_empty() || semi.is_empty() {
        return Ok(());
    }

    let shield_depths: Vec<f64> = if let Some(targets) = depths {
        targets
            .iter()
            .filter_map(|depth| nearest_row_ref(&finite, *depth).map(|r| r.shield_mm))
            .collect()
    } else {
        let mut depths: Vec<f64> = finite.iter().map(|r| r.shield_mm).collect();
        depths.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        depths
    };

    writeln!(
        out,
        "| Shield (mm Al) | Shield2Dose finite | SRTC fwd finite | Fwd err % | \
         Shield2Dose semi-∞ | SRTC fwd semi-∞ | Fwd err % |"
    )?;
    writeln!(out, "|---:|---:|---:|---:|---:|---:|---:|")?;
    for shield_mm in shield_depths {
        let f = find_at_depth(&finite, shield_mm);
        let s = find_at_depth(&semi, shield_mm);
        writeln!(
            out,
            "| {} | {} | {} | {} | {} | {} | {} |",
            format_shield_mm(shield_mm),
            format_dose_rad(f.map(|r| r.shield2dose_rad).unwrap_or(f64::NAN)),
            format_dose_rad(f.map(|r| r.srtc_forward_rad).unwrap_or(f64::NAN)),
            format_pct(f.map(|r| r.rel_fwd_s2d).unwrap_or(f64::NAN)),
            format_dose_rad(s.map(|r| r.shield2dose_rad).unwrap_or(f64::NAN)),
            format_dose_rad(s.map(|r| r.srtc_forward_rad).unwrap_or(f64::NAN)),
            format_pct(s.map(|r| r.rel_fwd_s2d).unwrap_or(f64::NAN)),
        )?;
    }
    Ok(())
}

fn find_at_depth<'a>(rows: &[&'a SlabCompareRow], shield_mm: f64) -> Option<&'a SlabCompareRow> {
    rows.iter()
        .copied()
        .find(|r| (r.shield_mm - shield_mm).abs() < 1e-6)
        .or_else(|| nearest_row_ref(rows, shield_mm))
}

fn nearest_row_ref<'a>(rows: &[&'a SlabCompareRow], depth_mm: f64) -> Option<&'a SlabCompareRow> {
    rows.iter().copied().min_by(|a, b| {
        (a.shield_mm - depth_mm)
            .abs()
            .partial_cmp(&(b.shield_mm - depth_mm).abs())
            .unwrap_or(std::cmp::Ordering::Equal)
    })
}

fn markdown_table(out: &mut String, rows: &[SlabCompareRow]) -> Result<()> {
    writeln!(
        out,
        "| Shield (mm Al) | Shield2Dose (rad/day) | SRTC Forward (rad/day) | Fwd vs S2D (%) |"
    )?;
    writeln!(out, "|---:|---:|---:|---:|")?;
    for row in rows {
        writeln!(
            out,
            "| {} | {} | {} | {} |",
            format_shield_mm(row.shield_mm),
            format_dose_rad(row.shield2dose_rad),
            format_dose_rad(row.srtc_forward_rad),
            format_pct(row.rel_fwd_s2d),
        )?;
    }
    Ok(())
}

fn nearest_row(rows: &[SlabCompareRow], depth_mm: f64) -> Option<SlabCompareRow> {
    rows.iter().cloned().min_by(|a, b| {
        (a.shield_mm - depth_mm)
            .abs()
            .partial_cmp(&(b.shield_mm - depth_mm).abs())
            .unwrap_or(std::cmp::Ordering::Equal)
    })
}

fn format_shield_mm(mm: f64) -> String {
    if (mm - mm.round()).abs() < 1e-6 {
        format!("{}", mm.round() as i64)
    } else {
        let s = format!("{mm:.4}");
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

fn format_dose_rad(v: f64) -> String {
    if !v.is_finite() {
        return "—".to_string();
    }
    if v == 0.0 {
        return "0".to_string();
    }
    let av = v.abs();
    if !(1e-3..1e4).contains(&av) {
        format!("{v:.3e}")
    } else if av >= 100.0 {
        format!("{v:.2}")
    } else if av >= 1.0 {
        format!("{v:.3}")
    } else {
        format!("{v:.4}")
    }
}

fn format_pct(v: f64) -> String {
    if !v.is_finite() {
        "—".to_string()
    } else {
        format!("{v:.2}")
    }
}

fn rel_err_pct(value: f64, reference: f64) -> f64 {
    if reference == 0.0 || !reference.is_finite() {
        f64::NAN
    } else {
        100.0 * (value - reference) / reference
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn resolve_slab_references_fails_without_slab_exports() {
        let empty =
            std::env::temp_dir().join(format!("srtc_slab_compare_empty_{}", std::process::id()));
        std::fs::create_dir_all(&empty).expect("temp dir");
        let err = resolve_slab_references(None, None, &empty)
            .unwrap_err()
            .to_string();
        let _ = std::fs::remove_dir(empty);
        assert!(err.contains("no finite- or semi-infinite-slab"));
    }

    /// The report is rebuilt from a CSV by column name: the two geometries side
    /// by side at one depth, with their doses and errors.
    #[test]
    fn markdown_is_rebuilt_from_a_csv() {
        let dir = tempfile::tempdir().expect("tempdir");
        let (csv, md) = (dir.path().join("slab.csv"), dir.path().join("slab.md"));
        std::fs::write(
            &csv,
            "particle,model,shield2dose_geometry,srtc_transport_geometry,retired,shield_mm_al,\
             shield2dose_rad,srtc_forward_rad,rel_err_fwd_vs_s2d_pct\n\
             proton,AP9,FiniteSlab,infinite_slab,9,2.5,40,30,-25\n\
             proton,AP9,SemiInfiniteSlab,straight_ahead,9,2.5,80,100,25\n",
        )
        .expect("write csv");
        regenerate_markdown_from_csv(&csv, &md, None, None, Path::new("test_spectrums"))
            .expect("regenerate markdown");
        let text = std::fs::read_to_string(&md).expect("read md");
        assert!(text.contains("Side-by-side: finite slab vs semi-infinite"));
        let row = text
            .lines()
            .skip_while(|line| !line.contains("Shield2Dose finite"))
            .nth(2)
            .expect("a row under the side-by-side header");
        let want = [
            format_shield_mm(2.5),
            format_dose_rad(40.0),
            format_dose_rad(30.0),
            format_pct(-25.0),
            format_dose_rad(80.0),
            format_dose_rad(100.0),
            format_pct(25.0),
        ];
        assert_eq!(row, format!("| {} |", want.join(" | ")));
    }

    #[test]
    fn spherical_export_is_not_auto_selected() {
        let export = Path::new("test_spectrums/350x350x53_export");
        if export.is_dir() {
            let reference = inspect_export_dir(export).expect("inspect spherical export");
            assert_eq!(reference.shield2dose_geometry, "Spherical4pi");
            let (finite, infinite) =
                discover_slab_export_dirs(Path::new("test_spectrums")).expect("discover");
            if let Some(finite) = finite {
                assert_eq!(finite.shield2dose_geometry, FINITE_GEOM);
            }
            if let Some(infinite) = infinite {
                assert_eq!(infinite.shield2dose_geometry, SEMI_GEOM);
            }
            assert_ne!(
                reference.shield2dose_geometry, FINITE_GEOM,
                "spherical export must not be classified as finite slab"
            );
        }
    }

    #[test]
    fn resolve_slab_references_finds_the_committed_exports() {
        let refs = resolve_slab_references(None, None, Path::new("test_spectrums"))
            .expect("the slab exports in test_spectrums");
        let found: Vec<&str> = refs
            .iter()
            .map(|r| r.shield2dose_geometry.as_str())
            .collect();
        assert_eq!(found, [FINITE_GEOM, SEMI_GEOM]);
    }
}
