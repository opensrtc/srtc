//! Which materials a physics library has been built for.
//!
//! No run starts on a material the library lacks. Runs used to build one on the
//! way: several minutes, inside a library other runs share, that nobody had asked
//! for. Now the run is refused, naming the material and the command that adds it;
//! `--build-missing` asks for the build.
//!
//! The library stores its data by material number, and a user's own materials
//! are numbered from [`FIRST_USER_ID`] in whatever order they were made. So the
//! number alone does not say the data belongs to the material: delete one, make
//! another, and the new one takes the number and would run on the old data. Each
//! build of a user material therefore records what it was built from
//! ([`RECIPES_FILE`]), and a material whose recipe is not the recorded one counts
//! as not built.

use std::collections::BTreeMap;
use std::collections::HashSet;
use std::path::{Path, PathBuf};
use std::sync::{Mutex, OnceLock};

use anyhow::{bail, Context, Result};
use sha2::{Digest, Sha256};

use crate::physics::MaterialKind;
use crate::provenance::DataLayer;

/// The compendium's ids stop below this one.
pub const FIRST_USER_ID: u16 = 411;

/// What each user material in the library was built from, one line per layer.
pub const RECIPES_FILE: &str = "user_materials_built.toml";

const LOCK_FILE: &str = ".build.lock";

fn layer_name(layer: DataLayer) -> &'static str {
    match layer {
        DataLayer::Pointwise => "pointwise",
        DataLayer::Multigroup => "multigroup",
    }
}

/// Why a material cannot be used.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Reason {
    /// The layer has no data under this number.
    NotBuilt,
    /// It has, but built from another density or composition, or from one it
    /// does not record.
    Changed,
}

/// One material a run needs and the library cannot give it.
#[derive(Debug, Clone, PartialEq)]
pub struct Unbuilt {
    pub id: u16,
    pub name: String,
    pub slug: String,
    pub layers: Vec<(DataLayer, Reason)>,
}

impl Unbuilt {
    fn describe(&self) -> String {
        let layers: Vec<&str> = self.layers.iter().map(|(l, _)| layer_name(*l)).collect();
        let why = if self.layers.iter().any(|(_, r)| *r == Reason::Changed) {
            "its data was built for another density or composition"
        } else {
            "not built"
        };
        format!(
            "{} (id {}, {}): {why}",
            self.name,
            self.id,
            layers.join(" and ")
        )
    }

    /// For the viewer and scripts (`srtc data coverage`).
    pub fn to_json(&self) -> serde_json::Value {
        serde_json::json!({
            "id": self.id,
            "name": self.name,
            "slug": self.slug,
            "layers": self.layers.iter().map(|(l, _)| layer_name(*l)).collect::<Vec<_>>(),
            "reason": if self.layers.iter().any(|(_, r)| *r == Reason::Changed) {
                "changed"
            } else {
                "not_built"
            },
        })
    }
}

/// Digest of what a material is made of: its density and its elements by weight.
/// `None` for a number nothing defines. The name is left out: renaming a
/// material does not change its physics.
fn recipe(id: u16) -> Option<String> {
    let material = MaterialKind::from_id(id).ok()?;
    let mut elements: Vec<(u32, f64)> = material
        .elements()
        .iter()
        .map(|e| (e.z, e.weight_fraction))
        .collect();
    elements.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let mut hash = Sha256::new();
    hash.update(format!("{:.9e}", material.density_g_cm3()));
    for (z, w) in elements {
        hash.update(format!(";{z}:{w:.9e}"));
    }
    Some(
        hash.finalize()
            .iter()
            .take(8)
            .map(|b| format!("{b:02x}"))
            .collect(),
    )
}

fn recipe_key(layer: DataLayer, id: u16) -> String {
    format!("{}.{id}", layer_name(layer))
}

fn read_recipes(dir: &Path) -> BTreeMap<String, String> {
    std::fs::read_to_string(dir.join(RECIPES_FILE))
        .unwrap_or_default()
        .lines()
        .filter(|l| !l.trim_start().starts_with('#'))
        .filter_map(|l| l.split_once('='))
        .map(|(k, v)| {
            (
                k.trim().trim_matches('"').to_string(),
                v.trim().trim_matches('"').to_string(),
            )
        })
        .collect()
}

/// Record what the user materials among `ids`, just built into `layer`, were
/// built from. Compendium materials need no record: their recipe is part of the
/// cross-section version the library is stamped with.
pub fn record_recipes(dir: &Path, layer: DataLayer, ids: &[u16]) -> Result<()> {
    let user: Vec<u16> = ids
        .iter()
        .copied()
        .filter(|id| *id >= FIRST_USER_ID)
        .collect();
    if user.is_empty() {
        return Ok(());
    }
    let mut recipes = read_recipes(dir);
    for id in user {
        match recipe(id) {
            Some(r) => recipes.insert(recipe_key(layer, id), r),
            None => recipes.remove(&recipe_key(layer, id)),
        };
    }
    let mut text = String::from(
        "# What each user material in this library was built from (density and\n\
         # composition). A material that no longer matches is built again, not run\n\
         # on this data. Written by `srtc data ...`.\n",
    );
    for (key, value) in &recipes {
        text.push_str(&format!("\"{key}\" = \"{value}\"\n"));
    }
    let path = dir.join(RECIPES_FILE);
    std::fs::write(&path, text).with_context(|| format!("writing {}", path.display()))
}

/// Every material number `layer` holds data under, or `None` if the library does
/// not say: no such file, or a pointwise library with no list of its materials.
fn stored_ids(dir: &Path, layer: DataLayer) -> Result<Option<Vec<u16>>> {
    match layer {
        DataLayer::Pointwise => Ok(std::fs::read_to_string(dir.join("run_materials.txt"))
            .ok()
            .map(|t| t.split(',').filter_map(|s| s.trim().parse().ok()).collect())),
        DataLayer::Multigroup => {
            let path = dir.join("multigroup_coupled.h5");
            if !path.is_file() {
                return Ok(None);
            }
            // The names alone: reading the matrices takes 20 s and 7 GB.
            let file =
                hdf5::File::open(&path).with_context(|| format!("opening {}", path.display()))?;
            let names = file
                .group("materials")
                .and_then(|g| g.member_names())
                .with_context(|| format!("reading {}", path.display()))?;
            Ok(Some(names.iter().filter_map(|n| n.parse().ok()).collect()))
        }
    }
}

fn state(
    id: u16,
    layer: DataLayer,
    stored: &[u16],
    recipes: &BTreeMap<String, String>,
) -> Option<Reason> {
    if !stored.contains(&id) {
        return Some(Reason::NotBuilt);
    }
    if id < FIRST_USER_ID {
        return None;
    }
    let now = recipe(id);
    (now.is_none() || recipes.get(&recipe_key(layer, id)) != now.as_ref())
        .then_some(Reason::Changed)
}

/// Materials `layer` can be run with, ascending; `None` as for a library that
/// does not say.
pub fn usable_ids(dir: &Path, layer: DataLayer) -> Result<Option<Vec<u16>>> {
    let Some(stored) = stored_ids(dir, layer)? else {
        return Ok(None);
    };
    let recipes = read_recipes(dir);
    let mut ids: Vec<u16> = stored
        .iter()
        .copied()
        .filter(|id| state(*id, layer, &stored, &recipes).is_none())
        .collect();
    ids.sort_unstable();
    Ok(Some(ids))
}

/// The materials among `ids` that `layers` of the library at `dir` cannot give a
/// run. A layer that does not say what it holds is left to the loaders, which
/// refuse a missing file or table themselves.
pub fn unbuilt(dir: &Path, ids: &[u16], layers: &[DataLayer]) -> Result<Vec<Unbuilt>> {
    let mut ids = ids.to_vec();
    ids.sort_unstable();
    ids.dedup();
    let recipes = read_recipes(dir);
    let mut found: BTreeMap<u16, Vec<(DataLayer, Reason)>> = BTreeMap::new();
    for &layer in layers {
        let Some(stored) = stored_ids(dir, layer)? else {
            continue;
        };
        for &id in &ids {
            if let Some(reason) = state(id, layer, &stored, &recipes) {
                found.entry(id).or_default().push((layer, reason));
            }
        }
    }
    Ok(found
        .into_iter()
        .map(|(id, layers)| {
            let definition = MaterialKind::from_id(id).ok().map(|m| m.definition());
            Unbuilt {
                id,
                name: definition.map_or_else(|| format!("material {id}"), |d| d.name.clone()),
                slug: definition.map_or_else(|| id.to_string(), |d| d.slug.clone()),
                layers,
            }
        })
        .collect())
}

/// Refuse a run that needs a material the library has not been built for, naming
/// each and the command that builds them all.
pub fn require_built(dir: &Path, ids: &[u16], layers: &[DataLayer]) -> Result<()> {
    let missing = unbuilt(dir, ids, layers)?;
    if missing.is_empty() {
        return Ok(());
    }
    let list: Vec<String> = missing.iter().map(Unbuilt::describe).collect();
    let slugs: Vec<&str> = missing.iter().map(|m| m.slug.as_str()).collect();
    bail!(
        "the physics library {} has no data for {} material(s) this run needs:\n  {}\nBuild them \
         first (several minutes each):\n  srtc data build-material --materials {} --out {}\nor \
         add --build-missing to this command. SRTC does not run on another material's data.",
        dir.display(),
        missing.len(),
        list.join("\n  "),
        slugs.join(","),
        dir.display()
    )
}

/// Held while a library is being written. Two builds at once each read the
/// library, add their own material and write the whole file back, so one of the
/// two was lost.
#[derive(Debug)]
pub struct BuildLock {
    /// `None` when this process already holds the library's lock: one build
    /// command runs others.
    held: Option<(std::fs::File, PathBuf)>,
}

fn locked_here() -> &'static Mutex<HashSet<PathBuf>> {
    static LOCKED: OnceLock<Mutex<HashSet<PathBuf>>> = OnceLock::new();
    LOCKED.get_or_init(Default::default)
}

impl BuildLock {
    /// Wait until no other process is building into `dir`, then keep them out.
    /// The operating system drops the lock if this process dies.
    pub fn acquire(dir: &Path) -> Result<Self> {
        std::fs::create_dir_all(dir).with_context(|| format!("creating {}", dir.display()))?;
        let dir = dir
            .canonicalize()
            .with_context(|| format!("resolving {}", dir.display()))?;
        let mut here = locked_here().lock().unwrap_or_else(|e| e.into_inner());
        if here.contains(&dir) {
            return Ok(Self { held: None });
        }
        let path = dir.join(LOCK_FILE);
        let file = std::fs::File::create(&path)
            .with_context(|| format!("the library {} cannot be written to", dir.display()))?;
        match file.try_lock() {
            Ok(()) => {}
            Err(std::fs::TryLockError::WouldBlock) => {
                eprintln!(
                    "srtc: another build is writing {}; waiting for it to finish",
                    dir.display()
                );
                file.lock()
                    .with_context(|| format!("waiting for {}", path.display()))?;
            }
            // A file system without locks: build anyway, as before.
            Err(std::fs::TryLockError::Error(e)) => {
                eprintln!("srtc: warning: {} cannot be locked ({e})", path.display());
            }
        }
        here.insert(dir.clone());
        Ok(Self {
            held: Some((file, dir)),
        })
    }
}

impl Drop for BuildLock {
    fn drop(&mut self) {
        if let Some((file, dir)) = self.held.take() {
            locked_here()
                .lock()
                .unwrap_or_else(|e| e.into_inner())
                .remove(&dir);
            let _ = file.unlock();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const BOTH: [DataLayer; 2] = [DataLayer::Pointwise, DataLayer::Multigroup];

    /// A library holding aluminium (182) and silicon (88), and number 411 in the
    /// multigroup layer only.
    fn library() -> tempfile::TempDir {
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(dir.path().join("run_materials.txt"), "88,182").unwrap();
        let file = hdf5::File::create(dir.path().join("multigroup_coupled.h5")).unwrap();
        let root = file.create_group("materials").unwrap();
        for id in ["88", "182", "411"] {
            root.create_group(id).unwrap();
        }
        dir
    }

    #[test]
    fn a_material_in_the_library_is_built_and_another_is_not() {
        let dir = library();
        assert_eq!(unbuilt(dir.path(), &[88, 182], &BOTH).unwrap(), vec![]);
        let missing = unbuilt(dir.path(), &[182, 11, 11], &BOTH).unwrap();
        assert_eq!(missing.len(), 1);
        assert_eq!((missing[0].id, missing[0].layers.len()), (11, 2));
        let err = require_built(dir.path(), &[182, 11], &BOTH)
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("Water, Liquid (id 11, pointwise and multigroup): not built")
                && err.contains("--materials water_liquid")
                && err.contains("--build-missing"),
            "{err}"
        );
    }

    #[test]
    fn a_number_with_no_record_of_its_recipe_is_not_trusted() {
        let dir = library();
        // Data is stored under 411, but nothing says from which recipe.
        assert_eq!(
            usable_ids(dir.path(), DataLayer::Multigroup).unwrap(),
            Some(vec![88, 182])
        );
        let missing = unbuilt(dir.path(), &[411], &[DataLayer::Multigroup]).unwrap();
        assert_eq!(
            missing[0].layers,
            [(DataLayer::Multigroup, Reason::Changed)]
        );
    }

    #[test]
    fn a_library_that_does_not_list_its_materials_is_left_to_the_loaders() {
        let dir = tempfile::tempdir().unwrap();
        assert_eq!(usable_ids(dir.path(), DataLayer::Pointwise).unwrap(), None);
        assert_eq!(unbuilt(dir.path(), &[182], &BOTH).unwrap(), vec![]);
    }

    #[test]
    fn a_recipe_is_its_density_and_composition() {
        let al = recipe(182).unwrap();
        assert_eq!(recipe(182).unwrap(), al);
        assert_ne!(recipe(88).unwrap(), al);
        assert_eq!(recipe(60_000), None);
    }

    #[test]
    fn one_process_can_nest_its_own_lock_and_another_waits() {
        let dir = tempfile::tempdir().unwrap();
        let outer = BuildLock::acquire(dir.path()).unwrap();
        let inner = BuildLock::acquire(dir.path()).unwrap();
        assert!(inner.held.is_none());
        drop(inner);
        // A second handle on the file is what another process has.
        let other = std::fs::File::open(dir.path().join(LOCK_FILE)).unwrap();
        assert!(other.try_lock().is_err());
        drop(outer);
        other.try_lock().unwrap();
    }
}
