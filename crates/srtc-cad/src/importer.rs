//! Orchestrates STEP imports.
//!
//! Single parts run the in-process pipeline: OCCT shim → weld/audit → outcome
//! classification → `geometry.h5` + `import_report.json`. Assemblies (any file
//! with NEXT_ASSEMBLY_USAGE_OCCURRENCE records) go through the scale path of
//! docs/STEP_IMPORT_PLAN.md §3: streaming Part-21 scan → product-tree dedup →
//! per-prototype STEP extraction → parallel *worker processes* (crash
//! isolation; a segfaulting part fails alone) → merge into one instanced
//! artifact. The spool directory makes multi-hour imports resumable.

use std::collections::{HashMap, VecDeque};
use std::fs;
use std::io::Read;
use std::path::Path;
use std::process::Command;
use std::sync::{Arc, Mutex};
use std::time::{Instant, SystemTime, UNIX_EPOCH};

use anyhow::{anyhow, bail, Context, Result};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use crate::artifact::{self, ArtifactMeta, InstanceRecord};
use crate::assembly;
use crate::ffi;
use crate::mesh;
use crate::part21;
use crate::repair;
use crate::report::*;

/// What to do with parts that stay non-watertight after the whole repair
/// ladder (docs/STEP_IMPORT_PLAN.md §4, rung 4).
#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum DegradedPolicy {
    /// Store the open mesh; runtime tracking falls back to winding-number
    /// containment for it.
    Keep,
    /// Replace the mesh with its bounding box (flagged `fallback`).
    Bbox,
    /// Drop the part from the artifact (flagged `failed`).
    Skip,
}

#[derive(Debug, Clone)]
pub struct ImportOptions {
    /// BRepMesh linear deflection (max chord error), mm. Transport needs this
    /// well below the thinnest shielding wall, not render-quality small.
    pub lin_defl_mm: f64,
    /// BRepMesh angular deflection, degrees.
    pub ang_defl_deg: f64,
    /// Sewing tolerance for the healing ladder, mm.
    pub sew_tol_mm: f64,
    /// Vertex weld tolerance, mm.
    pub weld_tol_mm: f64,
    /// Heal even when the B-rep checks valid.
    pub force_heal: bool,
    /// Parallel face triangulation inside OCCT.
    pub parallel: bool,
    /// Worker processes for assembly conversion (0 = one per CPU, capped).
    pub jobs: usize,
    /// Force the whole-file (compound) path even for assemblies.
    pub flat: bool,
    /// Boundary loops up to this perimeter are closed by ear clipping
    /// (0 disables hole filling).
    pub max_hole_perimeter_mm: f64,
    /// Rung-4 fallback for parts that stay non-watertight.
    pub degraded: DegradedPolicy,
}

impl Default for ImportOptions {
    fn default() -> Self {
        Self {
            lin_defl_mm: 0.2,
            ang_defl_deg: 20.0,
            sew_tol_mm: 1.0e-3,
            weld_tol_mm: 1.0e-3,
            force_heal: false,
            parallel: true,
            jobs: 0,
            flat: false,
            max_hole_perimeter_mm: 5.0,
            degraded: DegradedPolicy::Keep,
        }
    }
}

/// Fractional |mesh − brep| volume disagreement above which a warning is added.
const VOLUME_WARN_FRAC: f64 = 0.05;

/// Above this mesh/B-rep volume ratio the discrepancy is no longer credible as
/// tessellation error — the mesh is bounding a different solid.
const PHANTOM_VOLUME_RATIO: f64 = 2.0;

/// A part that holds curves, points or sketches but no face: CAD systems export
/// construction geometry as products of their own. Nothing to repair.
const NO_SURFACES_WARNING: &str =
    "no surfaces or solids in this part (curves or sketch geometry only): nothing to mesh";

/// Largest |mesh − B-rep| / B-rep volume at which a fill of holes above the
/// perimeter cap is accepted (see the B-rep-certified fill in `convert`). Clean
/// parts at the default deflection sit well inside 1%.
const CERTIFIED_FILL_MAX_DEVIATION: f64 = 0.02;

/// Classify a part's enclosed volume against its B-rep.
///
/// Split out and unit-tested because the interesting case is the one the naive
/// check misses: when OCCT cannot form a solid, there is no B-rep volume to
/// compare against, so a "compare the volumes" test silently passes exactly
/// when the geometry is most wrong.
fn classify_volume(brep_volume_cm3: Option<f64>, audit: &mesh::MeshAudit) -> VolumeCheck {
    let bbox_volume: f64 = (0..3)
        .map(|k| (audit.bbox_max[k] - audit.bbox_min[k]).max(0.0))
        .product();
    let enclosure_frac = (bbox_volume > 0.0).then(|| audit.volume_cm3 / bbox_volume);

    // No B-rep volume: nothing to compare against. If the mesh nonetheless
    // encloses something, that volume is unverifiable and the part is almost
    // always a surface body.
    let Some(bv) = brep_volume_cm3.filter(|v| *v > 0.0) else {
        let verdict = if audit.volume_cm3 > 0.0 {
            VolumeVerdict::PhantomVolume
        } else {
            VolumeVerdict::NotChecked
        };
        return VolumeCheck {
            verdict,
            deviation_frac: None,
            enclosure_frac,
        };
    };

    let deviation_frac = (audit.volume_cm3 - bv) / bv;
    // Checked regardless of watertightness: a mesh that is both open *and*
    // enclosing several times its B-rep volume is the case worth catching.
    let verdict = if audit.volume_cm3 / bv > PHANTOM_VOLUME_RATIO {
        VolumeVerdict::PhantomVolume
    } else if deviation_frac.abs() > VOLUME_WARN_FRAC {
        VolumeVerdict::Deviation
    } else {
        VolumeVerdict::Ok
    };
    VolumeCheck {
        verdict,
        deviation_frac: Some(deviation_frac),
        enclosure_frac,
    }
}

/// True for a path named `.igs` / `.iges` (any case). The format is chosen by
/// extension, as CAD systems do; an IGES file under a STEP name fails in the STEP
/// reader with its own message.
pub fn is_iges(path: &Path) -> bool {
    path.extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("igs") || e.eq_ignore_ascii_case("iges"))
}

/// Import a STEP or IGES file. STEP assemblies take the split/parallel path unless
/// `opts.flat`; anything else (including files the Part-21 scanner cannot
/// digest) falls back to the whole-file OCCT pipeline.
pub fn import(step_path: &Path, out_dir: &Path, opts: &ImportOptions) -> Result<ImportReport> {
    // IGES has no assembly structure and is not Part-21 text: always whole-file.
    if !opts.flat && !is_iges(step_path) {
        match part21::scan(step_path) {
            Ok(index) if assembly::is_assembly(&index) => {
                return import_assembly(step_path, out_dir, opts, &index);
            }
            Ok(_) => {}
            Err(e) => {
                eprintln!(
                    "srtc-cad: Part-21 scan failed ({e:#}); falling back to whole-file import"
                );
            }
        }
    }
    import_flat(step_path, out_dir, opts)
}

fn import_flat(step_path: &Path, out_dir: &Path, opts: &ImportOptions) -> Result<ImportReport> {
    let started = Instant::now();
    fs::create_dir_all(out_dir)
        .with_context(|| format!("creating output dir {}", out_dir.display()))?;

    let source_sha256 = sha256_file(step_path)?;
    let params = ffi::ImportParams {
        lin_defl_mm: opts.lin_defl_mm,
        ang_defl_rad: opts.ang_defl_deg.to_radians(),
        sew_tol_mm: opts.sew_tol_mm,
        force_heal: opts.force_heal,
        parallel: opts.parallel,
    };
    let path_str = step_path
        .to_str()
        .ok_or_else(|| anyhow!("non-UTF8 path: {}", step_path.display()))?;
    let (raw_parts, raw_instances) = if is_iges(step_path) {
        ffi::import_iges(path_str, &params).map(|scene| (scene.parts, scene.instances))
    } else {
        ffi::import_step(path_str, &params).map(|parts| (parts, Vec::new()))
    }
    .map_err(|e| anyhow!("OCCT import of {}: {e}", step_path.display()))?;

    let weld_tol_cm = opts.weld_tol_mm * 0.1;
    let mut totals = Totals::default();
    let mut reports: Vec<PartReport> = Vec::with_capacity(raw_parts.len());
    let mut meshes: Vec<mesh::IndexedMesh> = Vec::with_capacity(raw_parts.len());

    for (i, raw) in raw_parts.iter().enumerate() {
        // mm → cm at the OCCT boundary; everything downstream is cm.
        let mut m = mesh::weld(&raw.vertices_mm, &raw.triangles, 0.1, weld_tol_cm);

        // Rung 2 of the repair ladder: orientation unification always (a
        // no-op on healthy meshes), hole filling only when boundary edges
        // remain and a threshold is set.
        // Coincident triangles first: they make every edge of a shared face
        // non-manifold, which fences the orientation pass into patches.
        let duplicates = repair::remove_duplicate_triangles(&mut m);
        let triangles_reoriented = repair::unify_orientation(&mut m);
        let mut audit = mesh::audit(&mut m);
        let mut repair_stats = repair::RepairStats::default();
        let mut hole_cap_used_mm = opts.max_hole_perimeter_mm;
        if audit.boundary_edges > 0 && opts.max_hole_perimeter_mm > 0.0 {
            // One escalation rung: if holes above the cap keep the mesh open,
            // retry at 10× before declaring the part degraded. Larger openings
            // than that are likely genuine (windows, vents) — capping them
            // would fake shielding mass, so they stay open.
            for cap_mm in [
                opts.max_hole_perimeter_mm,
                opts.max_hole_perimeter_mm * 10.0,
            ] {
                let stats = repair::fill_holes(&mut m, cap_mm * 0.1);
                repair_stats.holes_filled += stats.holes_filled;
                repair_stats.fill_triangles += stats.fill_triangles;
                repair_stats.holes_left_open = stats.holes_left_open;
                if stats.holes_filled > 0 {
                    repair::unify_orientation(&mut m);
                    audit = mesh::audit(&mut m);
                    hole_cap_used_mm = cap_mm;
                }
                if audit.boundary_edges == 0 || stats.holes_left_open == 0 {
                    break;
                }
            }
        }
        // B-rep-certified fill. The perimeter cap above exists because an opening
        // may be genuine (a window, a vent) and capping it would invent shielding.
        // But when OCCT holds a VALID solid for the part, the solid is closed by
        // definition, so every rim left in the mesh is a face the mesher dropped,
        // not an opening. Fill them all, and keep the result only if it closes the
        // mesh AND lands on the solid's own volume: the B-rep is the referee.
        let mut certified_fill = None;
        if audit.boundary_edges > 0 && raw.brep_valid_final && raw.brep_volume_mm3 > 0.0 {
            let brep_cm3 = raw.brep_volume_mm3 * 1.0e-3;
            let mut trial = m.clone();
            let stats = repair::fill_holes(&mut trial, f64::INFINITY);
            repair::unify_orientation(&mut trial);
            let trial_audit = mesh::audit(&mut trial);
            let dev = (trial_audit.volume_cm3 - brep_cm3) / brep_cm3;
            if trial_audit.watertight && dev.abs() <= CERTIFIED_FILL_MAX_DEVIATION {
                m = trial;
                audit = trial_audit;
                repair_stats.holes_filled += stats.holes_filled;
                repair_stats.fill_triangles += stats.fill_triangles;
                repair_stats.holes_left_open = 0;
                certified_fill = Some((stats.holes_filled, dev));
            }
        }
        let mesh_repaired = triangles_reoriented > 0
            || repair_stats.holes_filled > 0
            || duplicates != repair::DuplicateStats::default();

        let mut outcome = if m.triangles.is_empty() {
            Outcome::Failed
        } else if !audit.watertight {
            Outcome::Degraded
        } else if raw.healed || mesh_repaired {
            Outcome::Healed
        } else {
            Outcome::Clean
        };

        // Rung 4: policy for parts that stay open.
        let mut policy_warning = None;
        if outcome == Outcome::Degraded {
            match opts.degraded {
                DegradedPolicy::Keep => {}
                DegradedPolicy::Bbox => {
                    m = bbox_mesh(audit.bbox_min, audit.bbox_max);
                    let open_volume = audit.volume_cm3;
                    audit = mesh::audit(&mut m);
                    outcome = Outcome::Fallback;
                    policy_warning = Some(format!(
                        "unrepairable mesh replaced by its bounding box \
                         ({:.6} cm3; open-mesh signed volume was {:.6} cm3)",
                        audit.volume_cm3, open_volume
                    ));
                }
                DegradedPolicy::Skip => {
                    m.triangles.clear();
                    m.vertices.clear();
                    outcome = Outcome::Failed;
                    policy_warning =
                        Some("unrepairable mesh dropped (--degraded skip)".to_string());
                }
            }
        }
        totals.count(outcome);

        let brep_volume_cm3 = (raw.brep_volume_mm3 > 0.0).then_some(raw.brep_volume_mm3 * 1.0e-3);
        let volume_deviation_frac = match (brep_volume_cm3, audit.watertight) {
            (Some(bv), true) => Some((audit.volume_cm3 - bv) / bv),
            _ => None,
        };
        let volume_check = classify_volume(brep_volume_cm3, &audit);
        let mut warnings: Vec<String> = raw.warnings.iter().map(|w| w.to_string()).collect();
        if duplicates.cancelled > 0 {
            warnings.push(format!(
                "removed {} coincident triangle(s) in opposite pairs (interior wall between \
                 touching bodies)",
                duplicates.cancelled
            ));
        }
        if duplicates.same_winding > 0 {
            warnings.push(format!(
                "removed {} duplicate triangle(s) (a face listed more than once)",
                duplicates.same_winding
            ));
        }
        if audit.watertight && audit.nonmanifold_edges > 0 {
            warnings.push(format!(
                "{} edge(s) shared by more than two triangles (bodies touching along an \
                 edge); the surface is closed",
                audit.nonmanifold_edges
            ));
        }
        if let Some((holes, dev)) = certified_fill {
            warnings.push(format!(
                "closed {holes} hole(s) above the perimeter cap: the B-rep is a valid solid, \
                 and the closed mesh is within {:+.2}% of its volume",
                dev * 100.0
            ));
        }
        if triangles_reoriented > 0 {
            warnings.push(format!("reoriented {triangles_reoriented} triangle(s)"));
        }
        if repair_stats.holes_filled > 0 {
            warnings.push(format!(
                "filled {} hole(s) with {} triangle(s)",
                repair_stats.holes_filled, repair_stats.fill_triangles
            ));
        }
        if hole_cap_used_mm > opts.max_hole_perimeter_mm {
            warnings.push(format!(
                "hole fill escalated to {hole_cap_used_mm} mm perimeter \
                 (base {} mm)",
                opts.max_hole_perimeter_mm
            ));
        }
        if repair_stats.holes_left_open > 0 {
            warnings.push(format!(
                "{} hole(s) exceed --max-hole-perimeter-mm and stay open",
                repair_stats.holes_left_open
            ));
        }
        warnings.extend(policy_warning);
        match volume_check.verdict {
            VolumeVerdict::Deviation => {
                if let Some(dev) = volume_check.deviation_frac {
                    warnings.push(format!(
                        "mesh volume deviates {:+.1}% from B-rep volume (deflection too coarse?)",
                        dev * 100.0
                    ));
                }
            }
            VolumeVerdict::PhantomVolume => {
                // Deliberately not phrased as a tessellation problem: no
                // deflection setting closes a factor-of-two gap, and calling it
                // one sends the reader down the wrong path.
                let what = match volume_check.deviation_frac {
                    Some(dev) => format!("{:.1}x the B-rep volume", dev + 1.0),
                    None => {
                        "volume, but OCCT could not form a solid to check it against".to_string()
                    }
                };
                let enclosure = volume_check
                    .enclosure_frac
                    .map(|f| format!(", filling {:.0}% of its bounding box", f * 100.0))
                    .unwrap_or_default();
                warnings.push(format!(
                    "PHANTOM VOLUME: mesh encloses {what}{enclosure} — likely a CAD \
                     surface body; runtime containment will treat its cavity as solid \
                     material. Void it or replace it with a mass-equivalent material."
                ));
            }
            VolumeVerdict::Ok | VolumeVerdict::NotChecked => {}
        }

        reports.push(PartReport {
            id: format!("p{i:04}"),
            name: raw.name.clone(),
            outcome,
            brep: BrepReport {
                valid_initial: raw.brep_valid_initial,
                healed_applied: raw.healed,
                valid_final: raw.brep_valid_final,
                volume_cm3: brep_volume_cm3,
                area_cm2: (raw.brep_area_mm2 > 0.0).then_some(raw.brep_area_mm2 * 1.0e-2),
                faces: raw.n_faces,
                faces_meshed: raw.n_faces_meshed,
            },
            mesh: MeshReport {
                vertices_raw: raw.vertices_mm.len() / 3,
                vertices: m.vertices.len(),
                triangles: m.triangles.len(),
                boundary_edges: audit.boundary_edges,
                nonmanifold_edges: audit.nonmanifold_edges,
                misoriented_edges: audit.misoriented_edges,
                flipped_winding: audit.flipped_winding,
                watertight: audit.watertight,
                volume_cm3: audit.volume_cm3,
                area_cm2: audit.area_cm2,
                bbox_min: audit.bbox_min,
                bbox_max: audit.bbox_max,
                triangles_reoriented,
                holes_filled: repair_stats.holes_filled,
                fill_triangles: repair_stats.fill_triangles,
                holes_left_open: repair_stats.holes_left_open,
            },
            volume_deviation_frac,
            volume_check,
            warnings,
        });
        meshes.push(m);
    }

    let created_unix = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0);
    let occt_version = ffi::occt_version();
    let meta = ArtifactMeta {
        source_file: path_str,
        source_sha256: &source_sha256,
        occt_version: &occt_version,
        created_unix,
    };
    let stored: Vec<(&PartReport, &mesh::IndexedMesh)> = reports
        .iter()
        .zip(&meshes)
        .filter(|(r, _)| r.outcome != Outcome::Failed)
        .collect();

    // Placements the reader recovered (IGES subfigures). `/instances/prototype`
    // indexes the stored parts, which exclude failed ones: remap, and drop the
    // placements of a part that produced no geometry.
    let root_name = step_path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("assembly")
        .to_string();
    let mut stored_pos: HashMap<usize, u32> = HashMap::new();
    for (full, r) in reports.iter().enumerate() {
        if r.outcome != Outcome::Failed {
            stored_pos.insert(full, stored_pos.len() as u32);
        }
    }
    let rows_cm = |mm: &[f64]| -> [f64; 12] {
        let mut t = [0.0; 12];
        t.copy_from_slice(mm);
        for k in [3usize, 7, 11] {
            t[k] *= 0.1;
        }
        t
    };
    const IDENTITY: [f64; 12] = [1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0];
    let mut instance_records: Vec<InstanceRecord> = Vec::new();
    let mut instance_reports: Vec<InstanceReport> = Vec::new();
    for inst in &raw_instances {
        let full = inst.prototype as usize;
        let Some(&pos) = stored_pos.get(&full) else {
            continue;
        };
        let mut chain = vec![(root_name.clone(), IDENTITY)];
        for (name, t) in inst
            .level_names
            .iter()
            .zip(inst.level_transforms_mm.chunks_exact(12))
        {
            chain.push((name.clone(), rows_cm(t)));
        }
        let record = InstanceRecord {
            path: format!("{root_name}/{}", inst.path),
            prototype: pos,
            transform: rows_cm(&inst.transform_mm),
            chain,
        };
        instance_reports.push(InstanceReport {
            path: record.path.clone(),
            prototype: reports[full].id.clone(),
            transform_cm: record.transform,
            chain: record
                .chain
                .iter()
                .map(|(name, t)| crate::report::ChainLevelReport {
                    name: name.clone(),
                    transform_cm: *t,
                })
                .collect(),
        });
        instance_records.push(record);
    }
    artifact::write_geometry_h5(
        &out_dir.join("geometry.h5"),
        &meta,
        &stored,
        &instance_records,
    )?;

    let report = ImportReport {
        tool: "srtc-cad".into(),
        version: env!("CARGO_PKG_VERSION").into(),
        occt_version,
        created_unix,
        elapsed_s: started.elapsed().as_secs_f64(),
        source_file: path_str.to_owned(),
        source_sha256,
        params: ParamsReport {
            lin_defl_mm: opts.lin_defl_mm,
            ang_defl_deg: opts.ang_defl_deg,
            sew_tol_mm: opts.sew_tol_mm,
            weld_tol_mm: opts.weld_tol_mm,
            force_heal: opts.force_heal,
            parallel: opts.parallel,
            max_hole_perimeter_mm: opts.max_hole_perimeter_mm,
            degraded_policy: format!("{:?}", opts.degraded).to_lowercase(),
        },
        totals,
        parts: reports,
        assembly: (!instance_reports.is_empty()).then(|| AssemblyReport {
            roots: vec![root_name],
            unit_cm: 0.1,
            instances: instance_reports,
        }),
    };
    fs::write(
        out_dir.join("import_report.json"),
        serde_json::to_string_pretty(&report)?,
    )?;
    Ok(report)
}

// ── Assembly import (plan §3: dedup + parallel workers + resumable spool) ───

#[derive(Serialize, Deserialize, Clone, PartialEq)]
#[serde(rename_all = "snake_case")]
enum PartStatus {
    Pending,
    Done,
    Failed,
}

#[derive(Serialize, Deserialize, Clone)]
struct ManifestEntry {
    id: String,
    pd: u32,
    product: String,
    status: PartStatus,
}

#[derive(Serialize, Deserialize, Default)]
struct Manifest {
    source_sha256: String,
    entries: Vec<ManifestEntry>,
}

impl Manifest {
    fn load(path: &Path) -> Option<Manifest> {
        serde_json::from_str(&fs::read_to_string(path).ok()?).ok()
    }
    fn save(&self, path: &Path) -> Result<()> {
        let tmp = path.with_extension("json.tmp");
        fs::write(&tmp, serde_json::to_string_pretty(self)?)?;
        fs::rename(&tmp, path)?;
        Ok(())
    }
}

/// The `srtc-cad` binary to spawn as a worker. Normally the current
/// executable; under `cargo test` (where current_exe is the test binary) the
/// sibling `srtc-cad` from the profile dir. `SRTC_CAD_BIN` overrides both.
fn worker_exe() -> Result<std::path::PathBuf> {
    if let Ok(p) = std::env::var("SRTC_CAD_BIN") {
        return Ok(p.into());
    }
    let exe = std::env::current_exe().context("locating current executable")?;
    let name = format!("srtc-cad{}", std::env::consts::EXE_SUFFIX);
    if exe.file_name().is_some_and(|f| f == name.as_str()) {
        return Ok(exe);
    }
    for dir in [exe.parent(), exe.parent().and_then(Path::parent)]
        .into_iter()
        .flatten()
    {
        let candidate = dir.join(&name);
        if candidate.exists() {
            return Ok(candidate);
        }
    }
    bail!("cannot locate the srtc-cad worker binary (set SRTC_CAD_BIN)")
}

fn worker_args(part_step: &Path, out_dir: &Path, opts: &ImportOptions) -> Vec<String> {
    vec![
        "import".into(),
        part_step.display().to_string(),
        "--out".into(),
        out_dir.display().to_string(),
        "--lin-defl-mm".into(),
        opts.lin_defl_mm.to_string(),
        "--ang-defl-deg".into(),
        opts.ang_defl_deg.to_string(),
        "--sew-tol-mm".into(),
        opts.sew_tol_mm.to_string(),
        "--weld-tol-mm".into(),
        opts.weld_tol_mm.to_string(),
        "--max-hole-perimeter-mm".into(),
        opts.max_hole_perimeter_mm.to_string(),
        "--degraded".into(),
        format!("{:?}", opts.degraded).to_lowercase(),
        // Workers run serially inside OCCT; process-level parallelism already
        // saturates the machine and oversubscription only adds contention.
        "--serial".into(),
    ]
    .into_iter()
    .chain(opts.force_heal.then(|| "--force-heal".to_string()))
    .collect()
}

fn import_assembly(
    step_path: &Path,
    out_dir: &Path,
    opts: &ImportOptions,
    index: &part21::Part21Index,
) -> Result<ImportReport> {
    let started = Instant::now();
    fs::create_dir_all(out_dir)?;
    let spool = out_dir.join("spool");
    fs::create_dir_all(&spool)?;
    let source_sha256 = sha256_file(step_path)?;
    let path_str = step_path
        .to_str()
        .ok_or_else(|| anyhow!("non-UTF8 path: {}", step_path.display()))?;

    let graph = assembly::build(step_path, index)?;
    let protos = graph.leaf_prototypes();
    if protos.is_empty() {
        bail!("assembly has no leaf parts with geometry");
    }
    let instances = graph.flatten();
    let proto_index: std::collections::HashMap<u32, usize> =
        protos.iter().enumerate().map(|(i, &pd)| (pd, i)).collect();
    eprintln!(
        "srtc-cad: assembly with {} unique part(s), {} instance(s), unit {} cm",
        protos.len(),
        instances.len(),
        graph.unit_cm
    );

    // Manifest: reuse spool state only for the same source and part set.
    let manifest_path = spool.join("manifest.json");
    let fresh = Manifest {
        source_sha256: source_sha256.clone(),
        entries: protos
            .iter()
            .enumerate()
            .map(|(i, &pd)| ManifestEntry {
                id: format!("p{i:04}"),
                pd,
                product: graph.nodes[&pd].name.clone(),
                status: PartStatus::Pending,
            })
            .collect(),
    };
    let manifest = match Manifest::load(&manifest_path) {
        Some(m)
            if m.source_sha256 == fresh.source_sha256
                && m.entries.len() == fresh.entries.len()
                && m.entries
                    .iter()
                    .zip(&fresh.entries)
                    .all(|(a, b)| a.pd == b.pd) =>
        {
            let done = m
                .entries
                .iter()
                .filter(|e| e.status == PartStatus::Done)
                .count();
            if done > 0 {
                eprintln!(
                    "srtc-cad: resuming spool ({done} of {} parts already converted)",
                    m.entries.len()
                );
            }
            m
        }
        _ => fresh,
    };

    // Extract per-part STEP files (cheap; always re-done for pending parts).
    let n_total = manifest.entries.len();
    for (i, entry) in manifest.entries.iter().enumerate() {
        let dir = spool.join(&entry.id);
        fs::create_dir_all(&dir)?;
        let part_step = dir.join("part.step");
        if entry.status != PartStatus::Done || !part_step.exists() {
            let sdr = graph.nodes[&entry.pd]
                .sdr
                .ok_or_else(|| anyhow!("part {} has no shape representation", entry.product))?;
            assembly::extract_part_step(step_path, index, sdr, &entry.product, &part_step)?;
        }
        eprintln!("[import] extract {}/{n_total} {}", i + 1, entry.product);
    }

    // Fan out worker processes over pending/failed parts.
    let jobs = if opts.jobs == 0 {
        std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(4)
            .min(manifest.entries.len().max(1))
    } else {
        opts.jobs
    };
    let exe = worker_exe()?;
    let queue: VecDeque<usize> = manifest
        .entries
        .iter()
        .enumerate()
        .filter(|(_, e)| e.status != PartStatus::Done)
        .map(|(i, _)| i)
        .collect();
    let n_convert = queue.len();
    if n_convert > 0 {
        eprintln!("srtc-cad: converting {n_convert} part(s) with {jobs} worker(s)");
    }
    let queue = Arc::new(Mutex::new(queue));
    let manifest = Arc::new(Mutex::new(manifest));
    std::thread::scope(|scope| {
        for _ in 0..jobs.min(n_convert.max(1)) {
            let queue = Arc::clone(&queue);
            let manifest = Arc::clone(&manifest);
            let exe = &exe;
            let spool = &spool;
            let manifest_path = &manifest_path;
            scope.spawn(move || loop {
                let Some(i) = queue.lock().unwrap().pop_front() else {
                    return;
                };
                let (id, product) = {
                    let m = manifest.lock().unwrap();
                    (m.entries[i].id.clone(), m.entries[i].product.clone())
                };
                let dir = spool.join(&id);
                let status = Command::new(exe)
                    .args(worker_args(&dir.join("part.step"), &dir, opts))
                    .stdout(std::process::Stdio::null())
                    .stderr(std::process::Stdio::piped())
                    .output();
                let ok = match &status {
                    Ok(out) if out.status.success() => true,
                    Ok(out) => {
                        eprintln!(
                            "srtc-cad: worker for {id} ({product}) failed (status {:?}): {}",
                            out.status.code(),
                            String::from_utf8_lossy(&out.stderr).trim()
                        );
                        false
                    }
                    Err(e) => {
                        eprintln!("srtc-cad: worker spawn for {id} failed: {e}");
                        false
                    }
                };
                let mut m = manifest.lock().unwrap();
                m.entries[i].status = if ok {
                    PartStatus::Done
                } else {
                    PartStatus::Failed
                };
                if let Err(e) = m.save(manifest_path) {
                    eprintln!("srtc-cad: manifest save failed: {e}");
                }
                let done = m
                    .entries
                    .iter()
                    .filter(|e| e.status != PartStatus::Pending)
                    .count();
                let total = m.entries.len();
                eprintln!(
                    "[import] part {done}/{total} ({}%) {product}",
                    done * 100 / total.max(1)
                );
            });
        }
    });
    let manifest = Arc::try_unwrap(manifest)
        .map_err(|_| anyhow!("worker threads leaked"))?
        .into_inner()
        .unwrap();

    // Merge worker outputs into the final instanced artifact.
    let mut reports: Vec<PartReport> = Vec::with_capacity(protos.len());
    let mut meshes: Vec<Option<mesh::IndexedMesh>> = Vec::with_capacity(protos.len());
    let mut totals = Totals::default();
    for entry in &manifest.entries {
        let dir = spool.join(&entry.id);
        let loaded = (entry.status == PartStatus::Done)
            .then(|| -> Result<(PartReport, mesh::IndexedMesh)> {
                let worker: ImportReport =
                    serde_json::from_str(&fs::read_to_string(dir.join("import_report.json"))?)?;
                let mut part = worker
                    .parts
                    .into_iter()
                    .next()
                    .ok_or_else(|| anyhow!("worker report has no parts"))?;
                let (_, _, mesh) = artifact::read_geometry_h5(&dir.join("geometry.h5"))?
                    .into_iter()
                    .next()
                    .ok_or_else(|| anyhow!("worker artifact has no parts"))?;
                part.id = entry.id.clone();
                part.name = entry.product.clone();
                Ok((part, mesh))
            })
            .transpose()
            .unwrap_or_else(|e| {
                eprintln!("srtc-cad: merging {} failed: {e:#}", entry.id);
                None
            });
        match loaded {
            Some((part, mesh)) => {
                totals.count(part.outcome);
                reports.push(part);
                meshes.push(Some(mesh));
            }
            None => {
                totals.count(Outcome::Failed);
                let mut failed = failed_part(&entry.id, &entry.product);
                // A worker that wrote a report but found no faces was handed a part
                // with nothing to mesh: say that, it is not a conversion fault.
                let no_faces = fs::read_to_string(dir.join("import_report.json"))
                    .ok()
                    // Read loosely: an empty part's bounding box is ±inf, which
                    // JSON writes as null and the typed report cannot read back.
                    .and_then(|t| serde_json::from_str::<serde_json::Value>(&t).ok())
                    .is_some_and(|r| r["parts"][0]["brep"]["faces"].as_u64() == Some(0));
                if no_faces {
                    failed.warnings = vec![NO_SURFACES_WARNING.into()];
                }
                reports.push(failed);
                meshes.push(None);
            }
        }
    }

    // `/instances/prototype` indexes the h5's sorted part ids, which exclude
    // failed parts — remap full prototype indices to stored positions and drop
    // instances whose prototype produced no geometry (placing them would shift
    // every later index onto the wrong mesh).
    let stored_pos: HashMap<usize, u32> = meshes
        .iter()
        .enumerate()
        .filter(|(_, m)| m.is_some())
        .enumerate()
        .map(|(pos, (full, _))| (full, pos as u32))
        .collect();
    let mut dropped_instances = 0usize;
    let kept: Vec<(&assembly::FlatInstance, InstanceRecord, usize)> = instances
        .iter()
        .filter_map(|inst| {
            let full = proto_index[&inst.proto_pd];
            let Some(&pos) = stored_pos.get(&full) else {
                dropped_instances += 1;
                return None;
            };
            let mut transform = inst.transform.to_rows_3x4();
            for k in [3usize, 7, 11] {
                transform[k] *= graph.unit_cm;
            }
            Some((
                inst,
                InstanceRecord {
                    path: inst.path.clone(),
                    prototype: pos,
                    transform,
                    // Same unit scaling as the composed transform: rotations are
                    // dimensionless, translations are in file units.
                    chain: inst
                        .chain
                        .iter()
                        .map(|level| {
                            let mut t = level.placement.to_rows_3x4();
                            for k in [3usize, 7, 11] {
                                t[k] *= graph.unit_cm;
                            }
                            (level.name.clone(), t)
                        })
                        .collect(),
                },
                full,
            ))
        })
        .collect();
    if dropped_instances > 0 {
        eprintln!(
            "srtc-cad: dropped {dropped_instances} instance(s) whose prototype \
             part failed to convert"
        );
    }
    let instance_records: Vec<InstanceRecord> =
        kept.iter().map(|(_, rec, _)| rec.clone()).collect();
    let instance_reports: Vec<InstanceReport> = kept
        .iter()
        .map(|(inst, rec, full)| InstanceReport {
            path: inst.path.clone(),
            prototype: reports[*full].id.clone(),
            transform_cm: rec.transform,
            // Same per-level data the artifact stores; the report is what the
            // viewer reads when it places an assembly.
            chain: rec
                .chain
                .iter()
                .map(|(name, t)| crate::report::ChainLevelReport {
                    name: name.clone(),
                    transform_cm: *t,
                })
                .collect(),
        })
        .collect();

    let created_unix = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0);
    let occt_version = ffi::occt_version();
    let meta = ArtifactMeta {
        source_file: path_str,
        source_sha256: &source_sha256,
        occt_version: &occt_version,
        created_unix,
    };
    let stored: Vec<(&PartReport, &mesh::IndexedMesh)> = reports
        .iter()
        .zip(&meshes)
        .filter_map(|(r, m)| m.as_ref().map(|m| (r, m)))
        .collect();
    artifact::write_geometry_h5(
        &out_dir.join("geometry.h5"),
        &meta,
        &stored,
        &instance_records,
    )?;

    let report = ImportReport {
        tool: "srtc-cad".into(),
        version: env!("CARGO_PKG_VERSION").into(),
        occt_version,
        created_unix,
        elapsed_s: started.elapsed().as_secs_f64(),
        source_file: path_str.to_owned(),
        source_sha256,
        params: ParamsReport {
            lin_defl_mm: opts.lin_defl_mm,
            ang_defl_deg: opts.ang_defl_deg,
            sew_tol_mm: opts.sew_tol_mm,
            weld_tol_mm: opts.weld_tol_mm,
            force_heal: opts.force_heal,
            parallel: opts.parallel,
            max_hole_perimeter_mm: opts.max_hole_perimeter_mm,
            degraded_policy: format!("{:?}", opts.degraded).to_lowercase(),
        },
        totals,
        parts: reports,
        assembly: Some(AssemblyReport {
            roots: graph
                .roots
                .iter()
                .map(|pd| graph.nodes[pd].name.clone())
                .collect(),
            unit_cm: graph.unit_cm,
            instances: instance_reports,
        }),
    };
    fs::write(
        out_dir.join("import_report.json"),
        serde_json::to_string_pretty(&report)?,
    )?;
    Ok(report)
}

/// Outward-wound axis-aligned box mesh (the rung-4 bbox stand-in).
fn bbox_mesh(lo: [f64; 3], hi: [f64; 3]) -> mesh::IndexedMesh {
    let mut vertices = Vec::with_capacity(8);
    for z in [lo[2], hi[2]] {
        for y in [lo[1], hi[1]] {
            for x in [lo[0], hi[0]] {
                vertices.push([x, y, z]);
            }
        }
    }
    // Index bits: 0 = x, 1 = y, 2 = z. Quads wound outward.
    let quads: [[u32; 4]; 6] = [
        [0, 2, 3, 1], // z-
        [4, 5, 7, 6], // z+
        [0, 1, 5, 4], // y-
        [2, 6, 7, 3], // y+
        [0, 4, 6, 2], // x-
        [1, 3, 7, 5], // x+
    ];
    let mut triangles = Vec::with_capacity(12);
    for q in quads {
        triangles.push([q[0], q[1], q[2]]);
        triangles.push([q[0], q[2], q[3]]);
    }
    mesh::IndexedMesh {
        vertices,
        triangles,
    }
}

fn failed_part(id: &str, name: &str) -> PartReport {
    PartReport {
        id: id.to_string(),
        name: name.to_string(),
        outcome: Outcome::Failed,
        brep: BrepReport {
            valid_initial: false,
            healed_applied: false,
            valid_final: false,
            volume_cm3: None,
            area_cm2: None,
            faces: 0,
            faces_meshed: 0,
        },
        mesh: MeshReport {
            vertices_raw: 0,
            vertices: 0,
            triangles: 0,
            boundary_edges: 0,
            nonmanifold_edges: 0,
            misoriented_edges: 0,
            flipped_winding: false,
            watertight: false,
            volume_cm3: 0.0,
            area_cm2: 0.0,
            bbox_min: [0.0; 3],
            bbox_max: [0.0; 3],
            triangles_reoriented: 0,
            holes_filled: 0,
            fill_triangles: 0,
            holes_left_open: 0,
        },
        volume_deviation_frac: None,
        volume_check: VolumeCheck::not_checked(),
        warnings: vec!["worker conversion failed; see spool".into()],
    }
}

fn sha256_file(path: &Path) -> Result<String> {
    let mut file = fs::File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let mut hasher = Sha256::new();
    let mut buf = [0u8; 1 << 20];
    loop {
        let n = file.read(&mut buf)?;
        if n == 0 {
            break;
        }
        hasher.update(&buf[..n]);
    }
    Ok(format!("{:x}", hasher.finalize()))
}

#[cfg(test)]
mod volume_tests {
    use super::*;

    fn audit(volume_cm3: f64, bbox: f64, watertight: bool) -> mesh::MeshAudit {
        mesh::MeshAudit {
            boundary_edges: if watertight { 0 } else { 1267 },
            nonmanifold_edges: 0,
            misoriented_edges: 0,
            watertight,
            flipped_winding: false,
            volume_cm3,
            area_cm2: 0.0,
            bbox_min: [0.0; 3],
            bbox_max: [bbox; 3],
        }
    }

    #[test]
    fn agreeing_volumes_pass() {
        let c = classify_volume(Some(100.0), &audit(101.0, 10.0, true));
        assert_eq!(c.verdict, VolumeVerdict::Ok);
    }

    #[test]
    fn small_disagreement_reads_as_tessellation() {
        let c = classify_volume(Some(100.0), &audit(110.0, 10.0, true));
        assert_eq!(c.verdict, VolumeVerdict::Deviation);
        assert!((c.deviation_frac.unwrap() - 0.10).abs() < 1e-9);
    }

    /// The regression this whole check exists for: `Scania topline` is a
    /// zero-thickness CAD surface body. OCCT forms no solid, so the old
    /// "compare brep to mesh" test had nothing to compare and silently passed —
    /// while the mesh reported 14.3 million cm3, 61% of its own bounding box.
    #[test]
    fn surface_body_with_no_brep_solid_is_phantom() {
        let bbox = 285.0; // 285^3 ~= 23.4e6 cm3, the real cab's bounding box
        let c = classify_volume(None, &audit(14_313_850.0, bbox, false));
        assert_eq!(c.verdict, VolumeVerdict::PhantomVolume);
        assert_eq!(c.deviation_frac, None);
        assert!(c.enclosure_frac.unwrap() > 0.5, "{:?}", c.enclosure_frac);
    }

    /// `Reservatorio de Ar 2`: watertight, so the old check *did* fire — but
    /// only as "deflection too coarse?", which is the wrong diagnosis for 18x.
    #[test]
    fn watertight_but_eighteen_times_too_big_is_phantom_not_tessellation() {
        let c = classify_volume(Some(3_995.0), &audit(73_044.0, 100.0, true));
        assert_eq!(c.verdict, VolumeVerdict::PhantomVolume);
    }

    /// Non-watertight parts used to skip the check entirely. A degraded mesh
    /// that is only mildly off is still a tessellation-grade complaint, not a
    /// phantom — the truck's Engine and Chassis sit here at 1.2x and 1.9x.
    #[test]
    fn degraded_mesh_within_a_factor_of_two_is_only_a_deviation() {
        for (brep, mesh_vol) in [(241_701.0, 289_376.0), (132_252.0, 249_926.0)] {
            let c = classify_volume(Some(brep), &audit(mesh_vol, 200.0, false));
            assert_eq!(
                c.verdict,
                VolumeVerdict::Deviation,
                "brep {brep} mesh {mesh_vol}"
            );
        }
    }

    #[test]
    fn empty_mesh_without_a_brep_solid_is_not_checked() {
        let c = classify_volume(None, &audit(0.0, 0.0, false));
        assert_eq!(c.verdict, VolumeVerdict::NotChecked);
    }
}
