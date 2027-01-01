use std::path::PathBuf;

use clap::{Parser, Subcommand};

use srtc_cad::importer::{import, ImportOptions};

#[derive(Parser)]
#[command(
    name = "srtc-cad",
    about = "STEP CAD import → SRTC mesh artifacts (OCCT-based). Phase 1: single-part files."
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Convert a STEP or IGES file to <out>/geometry.h5 + <out>/import_report.json.
    Import {
        /// Input .step / .stp file, or .igs / .iges (one part per solid or
        /// sewn shell; IGES carries no assembly structure).
        input: PathBuf,
        /// Output directory (created if missing).
        #[arg(long)]
        out: PathBuf,
        /// Meshing linear deflection (max chord error), mm.
        #[arg(long, default_value_t = 0.2)]
        lin_defl_mm: f64,
        /// Meshing angular deflection, degrees.
        #[arg(long, default_value_t = 20.0)]
        ang_defl_deg: f64,
        /// Sewing tolerance for healing, mm.
        #[arg(long, default_value_t = 1.0e-3)]
        sew_tol_mm: f64,
        /// Vertex weld tolerance, mm.
        #[arg(long, default_value_t = 1.0e-3)]
        weld_tol_mm: f64,
        /// Run the healing ladder even for valid B-reps.
        #[arg(long)]
        force_heal: bool,
        /// Disable OCCT parallel face meshing.
        #[arg(long)]
        serial: bool,
        /// Worker processes for assembly conversion (default: one per CPU).
        #[arg(long, default_value_t = 0)]
        jobs: usize,
        /// Import assemblies as a single compound part (pre-Phase-3 behavior).
        #[arg(long)]
        flat: bool,
        /// Close boundary loops up to this perimeter by ear clipping (0 = off).
        #[arg(long, default_value_t = 5.0)]
        max_hole_perimeter_mm: f64,
        /// Fallback for parts that stay non-watertight after repair.
        #[arg(long, value_enum, default_value_t = srtc_cad::importer::DegradedPolicy::Keep)]
        degraded: srtc_cad::importer::DegradedPolicy,
    },
    /// Export a geometry.h5 artifact as GDML (tessellated solids + placed
    /// instances) for Geant4.
    ExportGdml {
        /// Artifact dir (or geometry.h5 path) produced by `import`.
        input: PathBuf,
        /// Output .gdml file.
        #[arg(long)]
        out: PathBuf,
        /// Per-part material: <part-id-or-name>=<G4 NIST name>, repeatable
        /// (e.g. --material plate=G4_Al --material p0002=G4_STAINLESS-STEEL).
        #[arg(long = "material")]
        materials: Vec<String>,
        /// Material for parts without an explicit --material.
        #[arg(long, default_value = "G4_Al")]
        default_material: String,
        /// World box margin as a fraction of the model extent.
        #[arg(long, default_value_t = 0.2)]
        world_margin: f64,
    },
    /// Emit an MCNP-subset geometry deck placing every assembly instance
    /// (`MESH … instance=<k>` cards + fitted world sphere). The deck loads in
    /// the viewer GUI and in srtc raytrace/mc3d runs.
    EmitDeck {
        /// Artifact dir (or geometry.h5 path) produced by `import`.
        input: PathBuf,
        /// Output .mcnp deck path (MESH paths are written relative to it when
        /// possible).
        #[arg(long)]
        out: PathBuf,
        /// Per-part material: <part-id-or-name>=<matid>:<density>, repeatable.
        /// `matid` is a compendium id from data/compendium/materials.csv (182
        /// aluminum, 271 iron, 88 silicon), NOT an atomic number — e.g.
        /// --material plate=182:2.6989 --material bolt=271:7.874.
        #[arg(long = "material")]
        materials: Vec<String>,
        /// Material for parts without an explicit --material (matid:density).
        #[arg(long, default_value = "182:2.6989")]
        default_material: String,
    },
    /// Export each part of a geometry.h5 artifact as a binary STL (mm), for
    /// Geant4 CADMesh or other mesh consumers.
    ExportStl {
        /// Artifact dir (or geometry.h5 path) produced by `import`.
        input: PathBuf,
        /// Output directory for the .stl files.
        #[arg(long)]
        out: PathBuf,
    },
    /// Write a small synthetic STEP file for testing (box | cylinder | open-box |
    /// two-boxes). An output named .igs / .iges is written as IGES instead, as
    /// loose trimmed surfaces (what most CAD systems export); IGES also takes
    /// `subfigures`, a small nested assembly of shared parts.
    MakeTestStep {
        out: PathBuf,
        #[arg(long, default_value = "box")]
        shape: String,
    },
    /// Generate a parametric primitive STEP (sphere | cube) and import it to
    /// <out>/geometry.h5 in one step — for CSG-vs-STEP dose/raytrace studies.
    Primitive {
        /// Output artifact directory (created if missing). Holds part.step +
        /// geometry.h5 + import_report.json.
        #[arg(long)]
        out: PathBuf,
        /// "sphere" (radius = outer) or "cube" (half-extent = outer), centered.
        #[arg(long, default_value = "sphere")]
        kind: String,
        /// Sphere radius / cube half-extent, mm.
        #[arg(long)]
        outer: f64,
        /// Wall thickness (mm); 0 = solid, >0 cuts a concentric shell.
        #[arg(long, default_value_t = 0.0)]
        thickness: f64,
        /// Meshing linear deflection (max chord error), mm.
        #[arg(long, default_value_t = 0.02)]
        lin_defl_mm: f64,
        /// Meshing angular deflection, degrees.
        #[arg(long, default_value_t = 3.0)]
        ang_defl_deg: f64,
    },
    /// Print tool and OCCT versions.
    Info,
}

fn main() {
    let code = run().unwrap_or_else(|e| {
        eprintln!("error: {e:#}");
        1
    });
    // Not a normal return: on macOS OpenCASCADE's static destructors run in an
    // order that crashes (SIGSEGV, status 139) after the output is written, and
    // the importer then drops every part its workers converted (issue #149).
    // `run` has returned, so every output file is closed by now.
    srtc_cad::ffi::exit_without_destructors(code)
}

/// Runs the command and returns the exit status.
fn run() -> anyhow::Result<i32> {
    match Cli::parse().cmd {
        Cmd::Import {
            input,
            out,
            lin_defl_mm,
            ang_defl_deg,
            sew_tol_mm,
            weld_tol_mm,
            force_heal,
            serial,
            jobs,
            flat,
            max_hole_perimeter_mm,
            degraded,
        } => {
            let opts = ImportOptions {
                lin_defl_mm,
                ang_defl_deg,
                sew_tol_mm,
                weld_tol_mm,
                force_heal,
                parallel: !serial,
                jobs,
                flat,
                max_hole_perimeter_mm,
                degraded,
            };
            let report = import(&input, &out, &opts)?;
            for p in &report.parts {
                println!(
                    "  {}  {:<24} {:>8}  {:>9} tris  {:>12.6} cm3  {}",
                    p.id,
                    p.name,
                    p.outcome.as_str(),
                    p.mesh.triangles,
                    p.mesh.volume_cm3,
                    if p.warnings.is_empty() {
                        String::new()
                    } else {
                        format!("[{} warning(s)]", p.warnings.len())
                    }
                );
                for w in &p.warnings {
                    println!("        warning: {w}");
                }
            }
            let t = &report.totals;
            println!(
                "{}: {} part(s) — {} clean, {} healed, {} degraded, {} fallback, {} failed ({:.2} s)",
                report.source_file, t.parts, t.clean, t.healed, t.degraded, t.fallback,
                t.failed, report.elapsed_s
            );
            if let Some(asm) = &report.assembly {
                println!(
                    "assembly: {} instance(s) of {} prototype(s), roots: {}",
                    asm.instances.len(),
                    t.parts,
                    asm.roots.join(", ")
                );
            }
            // Phantom volumes change dose by orders of magnitude and are
            // invisible in the clean/healed/degraded tally, so they get their
            // own line rather than only a per-part warning scrolled past above.
            let phantom: Vec<&srtc_cad::report::PartReport> = report
                .parts
                .iter()
                .filter(|p| {
                    p.volume_check.verdict == srtc_cad::report::VolumeVerdict::PhantomVolume
                })
                .collect();
            if !phantom.is_empty() {
                eprintln!(
                    "\nWARNING: {} part(s) enclose volume their B-rep does not justify — \
                     likely CAD surface bodies. Runtime containment fills their cavities with \
                     material; on a truck cab this understated dose behind it by ~1e5.",
                    phantom.len()
                );
                for p in &phantom {
                    let ratio = p
                        .volume_check
                        .deviation_frac
                        .map(|d| format!("{:.1}x B-rep", d + 1.0))
                        .unwrap_or_else(|| "no B-rep solid".to_string());
                    eprintln!(
                        "  {} {:?}: {} cm3 mesh volume ({ratio})",
                        p.id, p.name, p.mesh.volume_cm3 as i64
                    );
                }
                eprintln!(
                    "  Void them or give them a mass-equivalent material before transport.\n"
                );
            }
            println!("wrote {}/geometry.h5 and import_report.json", out.display());
            // Only a fully failed import is a hard error; degraded parts are
            // reported and left to the user's judgement.
            if t.parts > 0 && t.failed == t.parts {
                eprintln!("error: every part failed to convert");
                return Ok(2);
            }
            Ok(0)
        }
        Cmd::ExportGdml {
            input,
            out,
            materials,
            default_material,
            world_margin,
        } => {
            let mut opts = srtc_cad::gdml::GdmlOptions {
                default_material,
                world_margin_frac: world_margin,
                ..Default::default()
            };
            for flag in &materials {
                let (k, v) = srtc_cad::gdml::parse_material_flag(flag)?;
                opts.materials.insert(k, v);
            }
            let exp = srtc_cad::gdml::load(&input)?;
            let warnings = srtc_cad::gdml::export_gdml(&exp, &opts, &out)?;
            for w in &warnings {
                eprintln!("warning: {w}");
            }
            println!(
                "wrote {} ({} solid(s), {} instance(s))",
                out.display(),
                exp.parts.len(),
                exp.instances.len()
            );
            Ok(0)
        }
        Cmd::EmitDeck {
            input,
            out,
            materials,
            default_material,
        } => {
            let mut opts = srtc_cad::deck_emit::DeckOptions::default();
            let (_, default) =
                srtc_cad::deck_emit::parse_material_flag(&format!("_={default_material}"))?;
            opts.default_material = default;
            for flag in &materials {
                let (k, v) = srtc_cad::deck_emit::parse_material_flag(flag)?;
                opts.materials.insert(k, v);
            }
            let exp = srtc_cad::gdml::load(&input)?;
            // Reference the artifact relative to the deck when possible.
            let h5 = if input.is_dir() {
                input.join("geometry.h5")
            } else {
                input.clone()
            };
            let h5_abs = h5.canonicalize().unwrap_or(h5);
            let deck_dir = out.parent().map(|p| {
                let p = if p.as_os_str().is_empty() {
                    std::path::Path::new(".")
                } else {
                    p
                };
                p.canonicalize().unwrap_or_else(|_| p.to_path_buf())
            });
            let mesh_file = deck_dir
                .as_deref()
                .and_then(|d| h5_abs.strip_prefix(d).ok())
                .map(|p| p.to_string_lossy().to_string())
                .unwrap_or_else(|| h5_abs.to_string_lossy().to_string());
            srtc_cad::deck_emit::emit_deck(&exp, &opts, &mesh_file, &out)?;
            println!(
                "wrote {} ({} placed instance(s), mesh file '{}')",
                out.display(),
                exp.instances.len(),
                mesh_file
            );
            Ok(0)
        }
        Cmd::ExportStl { input, out } => {
            let exp = srtc_cad::gdml::load(&input)?;
            let files = srtc_cad::gdml::export_stl_bundle(&exp, &out)?;
            for f in &files {
                println!("  {f}");
            }
            println!(
                "wrote {} STL file(s) to {} (units: mm)",
                files.len(),
                out.display()
            );
            Ok(0)
        }
        Cmd::MakeTestStep { out, shape } => {
            let path = out
                .to_str()
                .ok_or_else(|| anyhow::anyhow!("non-UTF8 path"))?;
            if srtc_cad::importer::is_iges(&out) {
                srtc_cad::ffi::write_test_iges(path, &shape, false)?;
            } else {
                srtc_cad::ffi::write_test_step(path, &shape)?;
            }
            println!("wrote {shape} test shape to {}", out.display());
            Ok(0)
        }
        Cmd::Primitive {
            out,
            kind,
            outer,
            thickness,
            lin_defl_mm,
            ang_defl_deg,
        } => {
            std::fs::create_dir_all(&out)
                .map_err(|e| anyhow::anyhow!("creating {}: {e}", out.display()))?;
            let step = out.join("part.step");
            let step_str = step
                .to_str()
                .ok_or_else(|| anyhow::anyhow!("non-UTF8 path"))?;
            srtc_cad::ffi::write_primitive_step(step_str, &kind, outer, thickness)?;
            let opts = ImportOptions {
                lin_defl_mm,
                ang_defl_deg,
                ..Default::default()
            };
            let report = import(&step, &out, &opts)?;
            let p = &report.parts[0];
            println!(
                "wrote {} {} (outer={outer}mm thickness={thickness}mm) → {}/geometry.h5 \
                 [{}, {} tris, {:.6} cm3]",
                kind,
                if thickness > 0.0 { "shell" } else { "solid" },
                out.display(),
                p.outcome.as_str(),
                p.mesh.triangles,
                p.mesh.volume_cm3,
            );
            if report.totals.failed > 0 {
                return Ok(2);
            }
            Ok(0)
        }
        Cmd::Info => {
            println!("srtc-cad {}", env!("CARGO_PKG_VERSION"));
            println!("OCCT {}", srtc_cad::ffi::occt_version());
            Ok(0)
        }
    }
}
