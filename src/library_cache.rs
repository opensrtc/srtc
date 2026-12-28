//! Opt-in, per-process cache of loaded physics libraries.
//!
//! Loading `multigroup_coupled.h5` and the pointwise tables costs ~4 s each
//! (mostly decompressing the dense transfer matrices), and every test in a
//! validation binary used to pay it again: ~8 s a test, most of the runtime of
//! the cheap physics tests. With `SRTC_LIBRARY_CACHE=1` the first load of a
//! library directory is kept and later loads in the same process get a clone
//! (`MultigroupData` shares its matrices behind `Arc`, so that clone is cheap).
//!
//! The key is the canonical directory plus the size and modification time of
//! every file directly in it, so a library rebuilt mid-process (the on-demand
//! builds do this) is loaded afresh rather than served stale. Off by default:
//! a long-lived server would otherwise pin every library it ever opened.
//! `srtc worker` turns it on for itself: keeping libraries between the
//! commands it runs is what that process is for.

use anyhow::Result;
use std::any::Any;
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, OnceLock};
use std::time::SystemTime;

type Fingerprint = (
    &'static str,
    u64,
    PathBuf,
    Vec<(PathBuf, u64, Option<SystemTime>)>,
);
type Slot = Arc<Mutex<Option<Arc<dyn Any + Send + Sync>>>>;

pub(crate) fn enabled() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| std::env::var("SRTC_LIBRARY_CACHE").is_ok_and(|v| !v.is_empty() && v != "0"))
}

fn fingerprint(kind: &'static str, part: u64, dir: &Path) -> Option<Fingerprint> {
    let dir = dir.canonicalize().ok()?;
    let scan = if dir.is_dir() {
        dir.clone()
    } else {
        dir.parent()?.to_path_buf()
    };
    let mut files = Vec::new();
    for entry in std::fs::read_dir(&scan).ok()? {
        let entry = entry.ok()?;
        let meta = std::fs::metadata(entry.path()).ok()?;
        if meta.is_file() {
            files.push((entry.path(), meta.len(), meta.modified().ok()));
        }
    }
    files.sort();
    Some((kind, part, dir, files))
}

/// `load()` once per (kind, library state) when the cache is enabled; a plain
/// `load()` otherwise. Failed loads are not cached.
pub(crate) fn cached<T, F>(kind: &'static str, dir: &Path, load: F) -> Result<T>
where
    T: Clone + Send + Sync + 'static,
    F: FnOnce() -> Result<T>,
{
    cached_part(kind, 0, dir, load)
}

/// As [`cached`], for one separately loadable `part` of a library (a material
/// of the multigroup file), so a process keeps only the parts it has used.
pub(crate) fn cached_part<T, F>(kind: &'static str, part: u64, dir: &Path, load: F) -> Result<T>
where
    T: Clone + Send + Sync + 'static,
    F: FnOnce() -> Result<T>,
{
    if !enabled() {
        return load();
    }
    let Some(key) = fingerprint(kind, part, dir) else {
        return load();
    };
    static SLOTS: OnceLock<Mutex<HashMap<Fingerprint, Slot>>> = OnceLock::new();
    let slot = SLOTS
        .get_or_init(Default::default)
        .lock()
        .unwrap_or_else(|e| e.into_inner())
        .entry(key)
        .or_default()
        .clone();
    // Per-key lock: concurrent tests wait for one load instead of each doing it.
    let mut held = slot.lock().unwrap_or_else(|e| e.into_inner());
    if let Some(v) = held.as_ref().and_then(|v| v.clone().downcast::<T>().ok()) {
        return Ok((*v).clone());
    }
    let value = load()?;
    *held = Some(Arc::new(value.clone()));
    Ok(value)
}
