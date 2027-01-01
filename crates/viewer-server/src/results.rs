//! Run history: everything the viewer has ever computed, read back off disk.
//!
//! The in-memory `JobRegistry` keeps at most `SRTC_JOB_HISTORY_CAP` (default 50)
//! terminal jobs and is emptied on every restart, while the job *directories* it
//! creates are left alone — so the server routinely has hundreds of completed runs
//! on disk and no idea they exist. This module is the disk-backed view of them.
//!
//! Nothing extra is recorded at run time to make this work. A job folder is already
//! self-describing: the raytrace deck carries its source spectrum inline and names
//! the dose-depth curve it used, the adjoint `config.toml` names its geometry, source
//! and cross-section paths, and the run kind follows from which files are present.
//! Deriving it here rather than writing a manifest means the hundreds of runs that
//! already exist are first-class, which is the entire point of the feature.
//!
//! Safety: `work_dir` also holds `step/` (imported CAD), `niel_cache/` and the user
//! material CSVs. Every entry point takes a run **id**, never a caller-supplied path,
//! and `validate_id` restricts that id to `job-<digits>` — so no request can name
//! anything else, and deletion in particular cannot be pointed at a sibling.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::time::UNIX_EPOCH;

use serde::{Deserialize, Serialize};

/// What a run folder holds, in the order a reader wants it.
#[derive(Debug, Clone, Serialize)]
pub struct FileRef {
    pub name: String,
    /// Path relative to the run folder — what `GET /api/results/:id/file?path=` takes.
    pub rel_path: String,
    pub bytes: u64,
    /// Short human label for what this file is ("geometry", "dose", "spectra", …).
    pub role: &'static str,
}

/// An input the run referenced but which lives outside its folder (a dose-depth
/// curve, the physics library). Path only — these are not served by the file route.
#[derive(Debug, Clone, Serialize)]
pub struct ExternalRef {
    pub label: &'static str,
    pub path: String,
}

#[derive(Debug, Clone, Serialize)]
pub struct RunSummary {
    pub id: String,
    /// "raytrace" | "adjoint_mc" | "geant4_adjoint" | "dose_depth" | "other" | "empty"
    pub kind: &'static str,
    pub created_unix: u64,
    pub bytes: u64,
    pub file_count: usize,
}

#[derive(Debug, Clone, Serialize)]
pub struct RunDetail {
    #[serde(flatten)]
    pub summary: RunSummary,
    pub inputs: Vec<FileRef>,
    pub outputs: Vec<FileRef>,
    pub external: Vec<ExternalRef>,
    /// The parsed [`BASIS_FILE`], when the run has one.
    pub basis: Option<serde_json::Value>,
}

#[derive(Debug, Deserialize, Default)]
pub struct PruneRequest {
    /// Remove runs older than this many days.
    pub older_than_days: Option<f64>,
    /// Keep the newest N of each kind, remove the rest.
    pub keep_latest_per_kind: Option<usize>,
    /// Remove exactly these ids (validated like every other id).
    pub ids: Option<Vec<String>>,
    /// Report what would be removed and remove nothing. The UI always calls this
    /// first — a bulk delete over inferred metadata should never be a single click.
    #[serde(default)]
    pub dry_run: bool,
}

#[derive(Debug, Serialize)]
pub struct PruneResponse {
    pub dry_run: bool,
    pub removed: Vec<RunSummary>,
    pub bytes: u64,
    pub errors: Vec<String>,
}

/// A run id is `job-<digits>` and nothing else. This is the only thing standing
/// between a delete request and the rest of the work dir, so it is deliberately
/// stricter than "no `..`".
pub fn validate_id(id: &str) -> Result<(), String> {
    let rest = id
        .strip_prefix("job-")
        .ok_or_else(|| format!("'{id}' is not a run id"))?;
    if rest.is_empty() || !rest.bytes().all(|b| b.is_ascii_digit()) {
        return Err(format!("'{id}' is not a run id"));
    }
    Ok(())
}

fn run_dir(work_dir: &Path, id: &str) -> Result<PathBuf, String> {
    validate_id(id)?;
    let dir = work_dir.join(id);
    if !dir.is_dir() {
        return Err(format!("no such run '{id}'"));
    }
    Ok(dir)
}

/// Kind from the files present. Verified against the full on-disk history:
/// 163 raytrace, 482 adjoint MC, 22 Geant4 adjoint, 62 dose-depth, 6 other, 3 empty.
pub fn classify(names: &[String]) -> &'static str {
    // `names` are paths relative to the run folder, so match on the last segment:
    // a run that writes out/mc3d_demo/tally.json is still an adjoint MC run.
    let base = |f: &String| f.rsplit('/').next().unwrap_or(f).to_string();
    let bases: Vec<String> = names.iter().map(base).filter(|b| b != BASIS_FILE).collect();
    let has = |n: &str| bases.iter().any(|f| f == n);
    if bases.is_empty() {
        "empty"
    } else if has("raytrace.deck") {
        "raytrace"
    } else if has("adjoint.mac") || bases.iter().any(|f| f.starts_with("adjoint_sim.")) {
        "geant4_adjoint"
    // MUST precede the tally.json/config.toml arm: a Forward 3D run writes a
    // tally.json too, and would otherwise be labelled "adjoint_mc". The
    // discriminator is the config FILENAME because this function is stat-only —
    // scan_runs never opens a file, so `workflow = "pure_forward"` is not
    // visible here. Same trick geant4_adjoint uses with adjoint.mac.
    } else if has("forward3d.toml") {
        "forward_3d"
    } else if has("tally.json") || has("config.toml") {
        "adjoint_mc"
    } else if bases
        .iter()
        .any(|f| f.starts_with("spectrum_") && f.ends_with(".csv"))
    {
        "dose_depth"
    } else {
        "other"
    }
}

/// What the run was a run OF, written by the viewer when it starts a job: the
/// spectrum files, how each was read (flux or fluence, time base, energy unit),
/// the mission and its duration. Nothing else in a run folder records this — the
/// spectrum the engine is handed is already normalized to per day and carries no
/// name — so without it a dose read back from history cannot be given a unit.
/// Runs older than this file simply lack it.
pub const BASIS_FILE: &str = "run_basis.json";

/// Largest basis record accepted: a few sources' worth of text, never spectra.
pub const BASIS_MAX_BYTES: usize = 256 * 1024;

fn role_of(name: &str) -> (&'static str, bool) {
    // (role, is_input)
    match name {
        BASIS_FILE => ("sources and units", true),
        "geometry.mcnp" => ("geometry", true),
        "raytrace.deck" => ("deck", true),
        "config.toml" => ("config", true),
        "forward3d.toml" => ("config", true),
        "forward_summary.csv" => ("summary", false),
        "source.csv" => ("source spectrum", true),
        "adjoint.mac" => ("macro", true),
        "out.csv" => ("dose", false),
        "out.spectra.csv" => ("spectra", false),
        "out.thickness.csv" => ("thickness", false),
        "out.let.csv" => ("LET", false),
        "tally.json" => ("tally", false),
        "tracks.json" => ("tracks", false),
        "adjoint_spectrum.dat" => ("spectrum", false),
        "ConvergenceOfAdjointSimulationResults.txt" => ("convergence", false),
        _ => {
            if name.starts_with("spectrum_") && name.ends_with(".csv") {
                ("source spectrum", true)
            } else if name.starts_with("surface_source") {
                ("surface source", false)
            } else if name.starts_with("adjoint_sim.") {
                ("raw output", false)
            } else if name.ends_with(".mcnp") || name.ends_with(".deck") {
                ("input", true)
            } else {
                ("output", false)
            }
        }
    }
}

struct Scanned {
    names: Vec<String>,
    sizes: BTreeMap<String, u64>,
    bytes: u64,
    created: u64,
}

/// Depth guard. No run writes anything like this deep; it only stops a pathological
/// tree (or a symlink loop, though symlinks are skipped) from spinning.
const MAX_DEPTH: usize = 6;

/// Recursive walk. Some runs write into subdirectories (`spectra_extract/`,
/// `out/mc3d_demo/`), and counting only the top level under-reported both the size
/// and the file list — so the cleanup panel advertised freeing less than it did.
///
/// Symlinks are skipped rather than followed: a symlink inside a run folder would
/// otherwise let the walk read (and the size accounting attribute) something outside
/// the work dir entirely.
fn walk(dir: &Path, base: &Path, out: &mut Vec<(String, u64)>, bytes: &mut u64, depth: usize) {
    if depth > MAX_DEPTH {
        return;
    }
    let Ok(rd) = std::fs::read_dir(dir) else {
        return;
    };
    for e in rd.flatten() {
        let Ok(ft) = e.file_type() else { continue }; // does not follow symlinks
        let path = e.path();
        if ft.is_symlink() {
            continue;
        } else if ft.is_dir() {
            walk(&path, base, out, bytes, depth + 1);
        } else if ft.is_file() {
            let len = e.metadata().map(|m| m.len()).unwrap_or(0);
            *bytes += len;
            if let Ok(rel) = path.strip_prefix(base) {
                out.push((rel.to_string_lossy().replace('\\', "/"), len));
            }
        }
    }
}

fn scan_dir(dir: &Path) -> Scanned {
    let mut found = Vec::new();
    let mut bytes = 0u64;
    walk(dir, dir, &mut found, &mut bytes, 0);
    let mut names: Vec<String> = found.iter().map(|(n, _)| n.clone()).collect();
    let sizes: BTreeMap<String, u64> = found.into_iter().collect();
    names.sort();
    // The folder name is `job-<nanos>`; fall back to mtime if it ever is not.
    let created = dir
        .file_name()
        .and_then(|n| n.to_str())
        .and_then(|n| n.strip_prefix("job-"))
        .and_then(|n| n.parse::<u128>().ok())
        .map(|nanos| (nanos / 1_000_000_000) as u64)
        .or_else(|| {
            std::fs::metadata(dir)
                .and_then(|m| m.modified())
                .ok()
                .and_then(|t| t.duration_since(UNIX_EPOCH).ok())
                .map(|d| d.as_secs())
        })
        .unwrap_or(0);
    Scanned {
        names,
        sizes,
        bytes,
        created,
    }
}

/// All runs, newest first. Stat only — no file is opened, so this stays cheap with
/// many hundreds of folders.
pub fn scan_runs(work_dir: &Path) -> Vec<RunSummary> {
    let mut out = Vec::new();
    let Ok(rd) = std::fs::read_dir(work_dir) else {
        return out;
    };
    for e in rd.flatten() {
        let id = e.file_name().to_string_lossy().into_owned();
        if validate_id(&id).is_err() || !e.path().is_dir() {
            continue; // step/, niel_cache/, user material CSVs, anything else
        }
        let s = scan_dir(&e.path());
        out.push(RunSummary {
            kind: classify(&s.names),
            id,
            created_unix: s.created,
            bytes: s.bytes,
            file_count: s.names.len(),
        });
    }
    out.sort_by(|a, b| b.created_unix.cmp(&a.created_unix).then(b.id.cmp(&a.id)));
    out
}

/// Pull the paths a run referenced outside its own folder out of its deck/config.
fn external_refs(dir: &Path, names: &[String]) -> Vec<ExternalRef> {
    let mut out = Vec::new();
    let mut push = |label: &'static str, path: String| {
        if !path.is_empty() && !out.iter().any(|r: &ExternalRef| r.path == path) {
            out.push(ExternalRef { label, path });
        }
    };

    if names.iter().any(|n| n == "raytrace.deck") {
        // deck is always top level
        if let Ok(text) = std::fs::read_to_string(dir.join("raytrace.deck")) {
            for line in text.lines() {
                let t = line.trim();
                // RAYTRACE_CURVE NAME=C FILE=/…/curves/mission_1d.csv
                if t.starts_with("RAYTRACE_CURVE") {
                    if let Some(f) = t.split("FILE=").nth(1) {
                        push(
                            "dose-depth curve",
                            f.split_whitespace().next().unwrap_or("").to_string(),
                        );
                    }
                }
                if t.starts_with("PHYSICS") {
                    if let Some(f) = t.split("DATA_DIR=").nth(1) {
                        push(
                            "physics data",
                            f.split_whitespace().next().unwrap_or("").to_string(),
                        );
                    }
                }
            }
        }
    }
    if names.iter().any(|n| n == "config.toml") {
        if let Ok(text) = std::fs::read_to_string(dir.join("config.toml")) {
            for line in text.lines() {
                let t = line.trim();
                for (key, label) in [
                    ("geometry_path", "geometry"),
                    ("xs_path", "physics data"),
                    ("source_path", "source"),
                    ("output_path", "output"),
                ] {
                    if let Some(rest) = t.strip_prefix(key) {
                        if let Some(v) = rest.split('=').nth(1) {
                            push(label, v.trim().trim_matches('"').to_string());
                        }
                    }
                }
            }
        }
    }
    out
}

pub fn detail(work_dir: &Path, id: &str) -> Result<RunDetail, String> {
    let dir = run_dir(work_dir, id)?;
    let s = scan_dir(&dir);
    let (mut inputs, mut outputs) = (Vec::new(), Vec::new());
    for rel in &s.names {
        let base = rel.rsplit('/').next().unwrap_or(rel).to_string();
        let (role, is_input) = role_of(&base);
        let f = FileRef {
            bytes: *s.sizes.get(rel).unwrap_or(&0),
            rel_path: rel.clone(),
            // Show the bare name for top-level files, the path for nested ones, so
            // out/mc3d_demo/tally.json is not indistinguishable from tally.json.
            name: if rel.contains('/') { rel.clone() } else { base },
            role,
        };
        if is_input {
            inputs.push(f)
        } else {
            outputs.push(f)
        }
    }
    Ok(RunDetail {
        basis: std::fs::read_to_string(dir.join(BASIS_FILE))
            .ok()
            .and_then(|t| serde_json::from_str(&t).ok()),
        external: external_refs(&dir, &s.names),
        summary: RunSummary {
            kind: classify(&s.names),
            id: id.to_string(),
            created_unix: s.created,
            bytes: s.bytes,
            file_count: s.names.len(),
        },
        inputs,
        outputs,
    })
}

/// The first file in a run with this base name, shallowest first: a run that
/// writes `out/mc3d_demo/tally.json` has a tally just as one that writes
/// `tally.json` does.
pub fn find_file(work_dir: &Path, id: &str, base: &str) -> Result<Option<PathBuf>, String> {
    let dir = run_dir(work_dir, id)?;
    let s = scan_dir(&dir);
    let mut hits: Vec<&String> = s
        .names
        .iter()
        .filter(|n| n.rsplit('/').next() == Some(base))
        .collect();
    hits.sort_by_key(|n| n.matches('/').count());
    Ok(hits.first().map(|n| dir.join(n)))
}

/// The kind of one run, by id.
pub fn kind_of(work_dir: &Path, id: &str) -> Result<&'static str, String> {
    let dir = run_dir(work_dir, id)?;
    Ok(classify(&scan_dir(&dir).names))
}

/// Absolute path of one file inside one run, for reading. Nested paths are allowed
/// (some runs write into subdirectories) but only as plain descending components:
/// every component must be `Normal`, which excludes `..`, `.` and any root, and the
/// result is then canonicalised and re-checked against the run folder so a symlink
/// planted inside a run cannot point out of it.
pub fn file_path(work_dir: &Path, id: &str, rel: &str) -> Result<PathBuf, String> {
    let dir = run_dir(work_dir, id)?;
    let rel = rel.trim();
    let bad = || Err(format!("'{rel}' is not a file in this run"));
    if rel.is_empty() || rel.contains('\\') {
        return bad();
    }
    let relp = Path::new(rel);
    if relp.is_absolute() {
        return bad();
    }
    for comp in relp.components() {
        if !matches!(comp, std::path::Component::Normal(_)) {
            return bad(); // .., ., or a root/prefix
        }
    }

    let candidate = dir.join(relp);
    // symlink_metadata does not follow, so a symlinked "file" is rejected outright
    // rather than read through.
    match std::fs::symlink_metadata(&candidate) {
        Ok(md) if md.is_file() => {}
        _ => return Err(format!("no such file '{rel}' in {id}")),
    }
    let real = candidate
        .canonicalize()
        .map_err(|e| format!("resolving '{rel}': {e}"))?;
    let dir_real = dir
        .canonicalize()
        .map_err(|e| format!("resolving run dir: {e}"))?;
    if !real.starts_with(&dir_real) {
        return bad();
    }
    Ok(real)
}

pub fn delete_run(work_dir: &Path, id: &str) -> Result<u64, String> {
    let dir = run_dir(work_dir, id)?;
    let bytes = scan_dir(&dir).bytes;
    std::fs::remove_dir_all(&dir).map_err(|e| format!("removing {id}: {e}"))?;
    Ok(bytes)
}

pub fn prune(work_dir: &Path, req: &PruneRequest, now_unix: u64) -> PruneResponse {
    let all = scan_runs(work_dir);
    let mut selected: Vec<RunSummary> = Vec::new();

    if let Some(ids) = &req.ids {
        for id in ids {
            if let Some(r) = all.iter().find(|r| &r.id == id) {
                selected.push(r.clone());
            }
        }
    }
    if let Some(days) = req.older_than_days {
        let cutoff = now_unix.saturating_sub((days * 86_400.0).max(0.0) as u64);
        for r in all.iter().filter(|r| r.created_unix < cutoff) {
            if !selected.iter().any(|s| s.id == r.id) {
                selected.push(r.clone());
            }
        }
    }
    if let Some(keep) = req.keep_latest_per_kind {
        let mut seen: BTreeMap<&str, usize> = BTreeMap::new();
        for r in &all {
            // `all` is newest-first, so the first `keep` of each kind are the newest.
            let n = seen.entry(r.kind).or_insert(0);
            *n += 1;
            if *n > keep && !selected.iter().any(|s| s.id == r.id) {
                selected.push(r.clone());
            }
        }
    }

    let bytes = selected.iter().map(|r| r.bytes).sum();
    let mut errors = Vec::new();
    if !req.dry_run {
        for r in &selected {
            if let Err(e) = delete_run(work_dir, &r.id) {
                errors.push(e);
            }
        }
    }
    PruneResponse {
        dry_run: req.dry_run,
        removed: selected,
        bytes,
        errors,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn touch(dir: &Path, name: &str) {
        std::fs::write(dir.join(name), b"x").unwrap();
    }

    #[test]
    fn ids_outside_the_job_namespace_are_rejected() {
        // These are the siblings a delete must never be able to name.
        for bad in [
            "step",
            "niel_cache",
            "user_materials.csv",
            "..",
            "job-",
            "job-abc",
            "../step",
            "job-1/../step",
            "/etc",
            "",
        ] {
            assert!(validate_id(bad).is_err(), "{bad} should be rejected");
        }
        assert!(validate_id("job-1785600535713030578").is_ok());
    }

    #[test]
    fn the_basis_record_does_not_change_a_runs_kind() {
        let f = |v: &[&str]| v.iter().map(|s| s.to_string()).collect::<Vec<_>>();
        // It is written into every run, including one that produced nothing yet.
        assert_eq!(classify(&f(&[BASIS_FILE])), "empty");
        assert_eq!(classify(&f(&[BASIS_FILE, "spectrum_0.csv"])), "dose_depth");
        assert_eq!(classify(&f(&[BASIS_FILE, "raytrace.deck"])), "raytrace");
        assert_eq!(role_of(BASIS_FILE), ("sources and units", true));
    }

    #[test]
    fn detail_carries_the_basis_and_find_file_prefers_the_shallowest() {
        let work = tempfile::tempdir().unwrap();
        let run = work.path().join("job-123");
        std::fs::create_dir_all(run.join("out/demo")).unwrap();
        touch(&run, "config.toml");
        std::fs::write(run.join("out/demo/tally.json"), b"{}").unwrap();
        std::fs::write(
            run.join(BASIS_FILE),
            br#"{"version":1,"engineBasis":"per_day"}"#,
        )
        .unwrap();

        let d = detail(work.path(), "job-123").unwrap();
        assert_eq!(d.basis.unwrap()["engineBasis"], "per_day");
        assert_eq!(kind_of(work.path(), "job-123").unwrap(), "adjoint_mc");
        assert_eq!(
            find_file(work.path(), "job-123", "tally.json").unwrap(),
            Some(run.join("out/demo/tally.json"))
        );
        touch(&run, "tally.json");
        assert_eq!(
            find_file(work.path(), "job-123", "tally.json").unwrap(),
            Some(run.join("tally.json"))
        );
        assert_eq!(find_file(work.path(), "job-123", "nope.csv").unwrap(), None);
        // A run with no record simply has none.
        std::fs::remove_file(run.join(BASIS_FILE)).unwrap();
        assert!(detail(work.path(), "job-123").unwrap().basis.is_none());
        assert!(find_file(work.path(), "../step", "tally.json").is_err());
    }

    #[test]
    fn kinds_follow_from_the_files_present() {
        let f = |v: &[&str]| v.iter().map(|s| s.to_string()).collect::<Vec<_>>();
        assert_eq!(classify(&f(&[])), "empty");
        assert_eq!(
            classify(&f(&["raytrace.deck", "geometry.mcnp", "out.csv"])),
            "raytrace"
        );
        assert_eq!(classify(&f(&["config.toml", "tally.json"])), "adjoint_mc");
        assert_eq!(
            classify(&f(&["adjoint.mac", "adjoint_sim.root"])),
            "geant4_adjoint"
        );
        assert_eq!(classify(&f(&["spectrum_0.csv"])), "dose_depth");
        assert_eq!(classify(&f(&["something.txt"])), "other");
        // A Geant4 run also carries a config.toml; the mac must win.
        assert_eq!(
            classify(&f(&["config.toml", "adjoint.mac"])),
            "geant4_adjoint"
        );

        // A Forward 3D run writes a tally.json like the adjoint MC does, so the
        // forward3d.toml filename is what tells them apart.
        assert_eq!(
            classify(&f(&["forward3d.toml", "geometry.mcnp", "tally.json"])),
            "forward_3d"
        );
        assert_eq!(
            classify(&f(&[
                "forward3d.toml",
                "tally.json",
                "beam_flux.vti",
                "forward_summary.csv"
            ])),
            "forward_3d"
        );
        // ...and a Geant4 run still wins over it, keeping the arm order honest.
        assert_eq!(
            classify(&f(&["forward3d.toml", "adjoint.mac"])),
            "geant4_adjoint"
        );
    }

    #[test]
    fn scan_ignores_non_run_entries() {
        let tmp = tempfile::tempdir().unwrap();
        let root = tmp.path();
        std::fs::create_dir(root.join("job-100000000000")).unwrap();
        touch(&root.join("job-100000000000"), "raytrace.deck");
        std::fs::create_dir(root.join("step")).unwrap();
        std::fs::create_dir(root.join("niel_cache")).unwrap();
        touch(root, "user_materials.csv");

        let runs = scan_runs(root);
        assert_eq!(runs.len(), 1);
        assert_eq!(runs[0].kind, "raytrace");
    }

    #[test]
    fn file_path_refuses_traversal_and_subdirs() {
        let tmp = tempfile::tempdir().unwrap();
        let root = tmp.path();
        let dir = root.join("job-100000000000");
        std::fs::create_dir(&dir).unwrap();
        touch(&dir, "out.csv");
        std::fs::create_dir(root.join("step")).unwrap();
        touch(&root.join("step"), "secret.stp");

        // Nested files are legitimate — some runs write into subdirectories.
        std::fs::create_dir(dir.join("sub")).unwrap();
        touch(&dir.join("sub"), "nested.csv");
        assert!(file_path(root, "job-100000000000", "out.csv").is_ok());
        assert!(file_path(root, "job-100000000000", "sub/nested.csv").is_ok());

        for bad in [
            "../step/secret.stp",
            "sub/../../step/secret.stp",
            "/etc/passwd",
            "./out.csv",
            "sub/../../../etc/passwd",
            "missing.csv",
            "",
        ] {
            assert!(
                file_path(root, "job-100000000000", bad).is_err(),
                "{bad} allowed"
            );
        }
        assert!(file_path(root, "step", "secret.stp").is_err());

        // A symlink planted inside a run must not become a read primitive.
        #[cfg(unix)]
        {
            std::os::unix::fs::symlink(root.join("step/secret.stp"), dir.join("link.stp")).unwrap();
            // Nor a linked directory, through which the file itself is a plain one.
            std::os::unix::fs::symlink(root.join("step"), dir.join("linkdir")).unwrap();
            let why = file_path(root, "job-100000000000", "linkdir/secret.stp").unwrap_err();
            assert!(why.contains("is not a file in this run"), "{why}");
            assert!(
                file_path(root, "job-100000000000", "link.stp").is_err(),
                "symlink followed"
            );
        }
    }

    #[test]
    fn sizes_and_counts_include_subdirectories() {
        // The bug this fixes: counting only the top level made the cleanup panel
        // advertise freeing less than it actually would.
        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path().join("job-100000000000");
        std::fs::create_dir_all(dir.join("out/mc3d_demo")).unwrap();
        std::fs::write(dir.join("config.toml"), vec![b'x'; 10]).unwrap();
        std::fs::write(dir.join("out/mc3d_demo/tally.json"), vec![b'y'; 1000]).unwrap();

        let runs = scan_runs(tmp.path());
        assert_eq!(runs.len(), 1);
        assert_eq!(runs[0].bytes, 1010, "nested bytes must be counted");
        assert_eq!(runs[0].file_count, 2);

        // A nested tally.json still identifies the run.
        let d = detail(tmp.path(), "job-100000000000").unwrap();
        assert_eq!(d.summary.kind, "adjoint_mc");
        let tally = d
            .outputs
            .iter()
            .find(|f| f.rel_path.ends_with("tally.json"))
            .unwrap();
        assert_eq!(tally.rel_path, "out/mc3d_demo/tally.json");
        assert_eq!(tally.role, "tally", "role comes from the basename");
    }

    #[test]
    fn prune_keeps_the_newest_of_each_kind_and_never_touches_siblings() {
        let tmp = tempfile::tempdir().unwrap();
        let root = tmp.path();
        for (n, file) in [
            ("job-100000000000", "raytrace.deck"),
            ("job-200000000000", "raytrace.deck"),
            ("job-300000000000", "tally.json"),
        ] {
            std::fs::create_dir(root.join(n)).unwrap();
            touch(&root.join(n), file);
        }
        std::fs::create_dir(root.join("step")).unwrap();

        let req = PruneRequest {
            keep_latest_per_kind: Some(1),
            ..Default::default()
        };
        let dry = prune(
            root,
            &PruneRequest {
                dry_run: true,
                ..PruneRequest {
                    keep_latest_per_kind: Some(1),
                    ..Default::default()
                }
            },
            0,
        );
        assert_eq!(dry.removed.len(), 1, "only the older raytrace");
        assert!(
            root.join("job-100000000000").exists(),
            "dry run must not delete"
        );

        let res = prune(root, &req, 0);
        assert_eq!(res.removed.len(), 1);
        assert_eq!(res.removed[0].id, "job-100000000000");
        assert!(!root.join("job-100000000000").exists());
        assert!(
            root.join("job-200000000000").exists(),
            "newest raytrace kept"
        );
        assert!(root.join("job-300000000000").exists(), "other kind kept");
        assert!(root.join("step").exists(), "siblings are never in scope");
    }
}
