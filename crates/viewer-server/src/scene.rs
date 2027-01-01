//! The JSON scene the frontend renders: per-region geometry + cell/material/density
//! metadata, and detector placements.

use anyhow::Result;
use geometry::{parse_geometry, Aabb, DVec3, DetectorKind, Geometry};
use serde::Serialize;

use crate::mesh::{region_render, RenderShape, DEFAULT_GRID};
use crate::shapes::{append_shapes, empty_geometry, UserShape};

/// Material label + density for one region, resolved from the deck or a user shape.
pub(crate) struct RegionMeta {
    pub(crate) material_name: String,
    pub(crate) density: f64,
}

/// Full scene handed to the browser.
#[derive(Debug, Clone, Serialize)]
pub struct SceneModel {
    /// Overall scene bounds `[min, max]` for camera framing.
    pub bounds: [[f64; 3]; 2],
    pub regions: Vec<RegionView>,
    pub detectors: Vec<DetectorView>,
    /// Shared display meshes referenced by `RenderShape::MeshInstance` — one
    /// per unique STEP prototype, not one per placed occurrence. Held by `Arc`
    /// so the scene, the display table, and the process-wide prototype cache
    /// all share one vertex buffer; serialized as plain inline objects (the
    /// JSON is identical to a `Vec<MeshProtoRender>`).
    #[serde(serialize_with = "serialize_protos")]
    pub mesh_protos: Vec<std::sync::Arc<crate::mesh::MeshProtoRender>>,
    /// Identity of the underlying geometry build (deck + shapes + mesh-file
    /// mtimes). A client echoing it via `known_geometry_token` receives a
    /// light response with `regions` and `mesh_protos` elided
    /// (`geometry_reused = true`) and keeps its previously transferred copies.
    pub geometry_token: String,
    /// True when `regions`/`mesh_protos` were elided because the client
    /// already holds this geometry.
    #[serde(default)]
    pub geometry_reused: bool,
    /// Identity of the mesh-prototype set alone (ordered files+groups+mtimes).
    /// Survives shape edits, so echoing it via `known_mesh_protos_token`
    /// elides just the prototype payload while regions still update.
    pub mesh_protos_token: String,
    /// True when only `mesh_protos` was elided (`regions` are fresh).
    #[serde(default)]
    pub mesh_protos_reused: bool,
}

/// Display-sharing table for STEP mesh surfaces, built while the geometry's
/// `MESH` references are still unresolved (resolution bakes the transform into
/// per-instance vertex copies, losing the prototype identity).
#[derive(Default)]
pub(crate) struct MeshDisplay {
    /// surface_id → (index into `protos`, world-from-part row-major 3×4 cm).
    pub(crate) by_surface: std::collections::HashMap<usize, (usize, [f64; 12])>,
    pub(crate) protos: Vec<std::sync::Arc<crate::mesh::MeshProtoRender>>,
    /// Hash of the ordered (file, group, mtime) prototype list — proto indices
    /// are reusable across builds exactly when this matches.
    pub(crate) protos_token: String,
}

/// Serialize `Arc<MeshProtoRender>` prototypes as a plain sequence of inline
/// objects — same JSON as a `Vec<MeshProtoRender>` (serde's `rc` feature is not
/// enabled, so the derive can't do this itself).
fn serialize_protos<S>(
    protos: &[std::sync::Arc<crate::mesh::MeshProtoRender>],
    serializer: S,
) -> Result<S::Ok, S::Error>
where
    S: serde::Serializer,
{
    serializer.collect_seq(protos.iter().map(|p| p.as_ref()))
}

/// Process-lifetime caches backing [`mesh_display_table`], factored out of the
/// function statics so their retention rules are unit-testable.
#[cfg(any(feature = "step-import", test))]
pub(crate) mod step_cache {
    use std::collections::HashMap;
    use std::sync::Arc;
    use std::time::SystemTime;

    use crate::mesh::MeshProtoRender;

    /// (path, part, instance, scale-bits, rotate-bits, offset-bits) → resolved
    /// selection, validated per file mtime. `rotate` belongs in the key: without
    /// it a rotation edit would hit a cached selection and silently do nothing.
    pub(crate) type SelKey = (
        String,
        Option<String>,
        Option<String>,
        u64,
        Option<[u64; 3]>,
        [u64; 3],
    );
    /// Resolved selection: (group name, world-from-part row-major 3×4 cm).
    pub(crate) type Selection = (String, [f64; 12]);

    /// Per-file `MESH` selection cache keyed on (path, mtime). Inserting under
    /// a new mtime drops entries for the same path with any other mtime, so a
    /// STEP re-import replaces — rather than accumulates next to — the stale
    /// per-file map.
    #[derive(Default)]
    pub(crate) struct SelectionCache {
        map: HashMap<(String, Option<SystemTime>), HashMap<SelKey, Selection>>,
    }

    impl SelectionCache {
        pub(crate) fn get(
            &self,
            path: &str,
            mtime: Option<SystemTime>,
            key: &SelKey,
        ) -> Option<Selection> {
            self.map
                .get(&(path.to_string(), mtime))
                .and_then(|per_file| per_file.get(key).cloned())
        }

        pub(crate) fn insert(
            &mut self,
            path: &str,
            mtime: Option<SystemTime>,
            key: SelKey,
            value: Selection,
        ) {
            // Evict stale-mtime generations of this path before inserting.
            self.map
                .retain(|(p, m), _| p.as_str() != path || *m == mtime);
            self.map
                .entry((path.to_string(), mtime))
                .or_default()
                .insert(key, value);
        }

        #[cfg(test)]
        pub(crate) fn files(&self) -> usize {
            self.map.len()
        }
    }

    /// Decimated prototypes are ~hundreds of kB each; keep only the most
    /// recently used few (same spirit as `GEOMETRY_CACHE_CAP`).
    pub(crate) const PROTO_CACHE_CAP: usize = 12;

    struct ProtoEntry {
        mtime: Option<SystemTime>,
        last_used: u64,
        proto: Arc<MeshProtoRender>,
    }

    /// LRU-bounded (path, group) → prototype cache, validated per file mtime.
    /// Lookups with a mismatched mtime drop the stale entry immediately.
    pub(crate) struct BoundedProtoCache {
        cap: usize,
        tick: u64,
        map: HashMap<(String, String), ProtoEntry>,
    }

    impl Default for BoundedProtoCache {
        fn default() -> Self {
            Self::new(PROTO_CACHE_CAP)
        }
    }

    impl BoundedProtoCache {
        pub(crate) fn new(cap: usize) -> Self {
            Self {
                cap: cap.max(1),
                tick: 0,
                map: HashMap::new(),
            }
        }

        pub(crate) fn get(
            &mut self,
            key: &(String, String),
            mtime: Option<SystemTime>,
        ) -> Option<Arc<MeshProtoRender>> {
            match self.map.get_mut(key) {
                Some(entry) if entry.mtime == mtime => {
                    self.tick += 1;
                    entry.last_used = self.tick;
                    Some(entry.proto.clone())
                }
                Some(_) => {
                    // File changed on disk: the cached prototype can never be
                    // served again, so free it now.
                    self.map.remove(key);
                    None
                }
                None => None,
            }
        }

        pub(crate) fn insert(
            &mut self,
            key: (String, String),
            mtime: Option<SystemTime>,
            proto: Arc<MeshProtoRender>,
        ) {
            self.tick += 1;
            self.map.insert(
                key,
                ProtoEntry {
                    mtime,
                    last_used: self.tick,
                    proto,
                },
            );
            while self.map.len() > self.cap {
                let lru = self
                    .map
                    .iter()
                    .min_by_key(|(_, e)| e.last_used)
                    .map(|(k, _)| k.clone())
                    .expect("non-empty map over cap");
                self.map.remove(&lru);
            }
        }

        /// Hold at least `needed` prototypes: the scene being built must fit
        /// whole. With the fixed cap of 12, an assembly of 1,127 distinct parts
        /// evicted its own prototypes as it built them, so every later rebuild
        /// (one material edit) re-read and re-decimated all of them — 26 s of
        /// a 29 s rebuild on a 400-instance scene. A smaller scene afterwards
        /// brings the cap back down, and the next insert trims to it.
        pub(crate) fn reserve_for(&mut self, needed: usize) {
            self.cap = needed.max(PROTO_CACHE_CAP);
        }

        #[cfg(test)]
        pub(crate) fn len(&self) -> usize {
            self.map.len()
        }
    }
}

/// Collect the shared-prototype display table from unresolved `MeshRef`
/// surfaces. Per-(file, group) decimated prototypes and per-instance selection
/// metadata are cached across geometry rebuilds (shape/detector edits never
/// touch the mesh files), revalidated by file mtime; misses decimate in
/// parallel. Failures are silently skipped — the affected region falls back to
/// the per-region render path (real errors surface from `resolve_mesh_refs`).
#[cfg(feature = "step-import")]
fn mesh_display_table(geometry: &Geometry, base_dir: &std::path::Path) -> MeshDisplay {
    use geometry::mesh_io::{load_trimesh, resolve_mesh_selection};
    use rayon::prelude::*;
    use std::collections::HashMap;
    use std::sync::{Arc, Mutex, OnceLock};

    use step_cache::{BoundedProtoCache, SelKey, SelectionCache};

    // Per-file selection cache; a re-imported file's new mtime evicts the old
    // generation on insert.
    static SELECTIONS: OnceLock<Mutex<SelectionCache>> = OnceLock::new();
    // (path, group) → decimated prototype, validated per file mtime and
    // LRU-bounded so re-imports/one-off scenes can't grow it forever.
    static PROTOS: OnceLock<Mutex<BoundedProtoCache>> = OnceLock::new();

    let selections = SELECTIONS.get_or_init(Default::default);
    let protos_cache = PROTOS.get_or_init(Default::default);

    // Resolve every MeshRef's (group, transform), via the per-file cache.
    struct RefSel {
        sid: usize,
        path: std::path::PathBuf,
        path_key: String,
        group: String,
        transform: [f64; 12],
    }
    let mut refs: Vec<RefSel> = Vec::new();
    for (sid, surface) in geometry.surfaces.iter().enumerate() {
        let geometry::Surface::MeshRef {
            file,
            part,
            instance,
            scale,
            rotate,
            offset,
        } = surface
        else {
            continue;
        };
        let path = base_dir.join(file);
        let path_key = path.display().to_string();
        let mtime = mesh_mtime(&path);
        let sel_key: SelKey = (
            path_key.clone(),
            part.clone(),
            instance.clone(),
            scale.to_bits(),
            rotate.map(|r| r.map(f64::to_bits)),
            offset.map(f64::to_bits),
        );
        let cached = selections.lock().unwrap().get(&path_key, mtime, &sel_key);
        let (group, transform) = match cached {
            Some(hit) => hit,
            None => {
                let Ok(resolved) = resolve_mesh_selection(
                    &path,
                    part.as_deref(),
                    instance.as_deref(),
                    *scale,
                    *rotate,
                    *offset,
                ) else {
                    continue;
                };
                selections
                    .lock()
                    .unwrap()
                    .insert(&path_key, mtime, sel_key, resolved.clone());
                resolved
            }
        };
        refs.push(RefSel {
            sid,
            path,
            path_key,
            group,
            transform,
        });
    }

    // Unique prototypes, decimated in parallel on cache miss.
    let mut unique: Vec<(String, std::path::PathBuf, String)> = Vec::new();
    let mut seen: HashMap<(String, String), usize> = HashMap::new();
    for r in &refs {
        let key = (r.path_key.clone(), r.group.clone());
        if let std::collections::hash_map::Entry::Vacant(e) = seen.entry(key) {
            e.insert(unique.len());
            unique.push((r.path_key.clone(), r.path.clone(), r.group.clone()));
        }
    }
    protos_cache.lock().unwrap().reserve_for(unique.len());
    let built: Vec<Option<Arc<crate::mesh::MeshProtoRender>>> = unique
        .par_iter()
        .map(|(path_key, path, group)| {
            let mtime = mesh_mtime(path);
            let key = (path_key.clone(), group.clone());
            if let Some(proto) = protos_cache.lock().unwrap().get(&key, mtime) {
                return Some(proto);
            }
            let mesh = load_trimesh(path, Some(group), None, 1.0, None, [0.0; 3]).ok()?;
            let proto = Arc::new(crate::mesh::proto_render(&mesh));
            protos_cache
                .lock()
                .unwrap()
                .insert(key, mtime, proto.clone());
            Some(proto)
        })
        .collect();

    let mut out = MeshDisplay::default();
    let mut proto_slot: HashMap<(String, String), usize> = HashMap::new();
    for r in &refs {
        let key = (r.path_key.clone(), r.group.clone());
        let Some(Some(proto)) = seen.get(&key).map(|&u| built[u].as_ref()) else {
            continue;
        };
        let slot = *proto_slot.entry(key).or_insert_with(|| {
            out.protos.push(proto.clone());
            out.protos.len() - 1
        });
        out.by_surface.insert(r.sid, (slot, r.transform));
    }
    // Ordered identity of the prototype set (slot order == first-appearance
    // order, so equal tokens guarantee index-compatible reuse).
    {
        use std::hash::{Hash, Hasher};
        let mut hasher = std::collections::hash_map::DefaultHasher::new();
        let mut ordered: Vec<(&(String, String), &usize)> = proto_slot.iter().collect();
        ordered.sort_by_key(|(_, &slot)| slot);
        for (key, _) in ordered {
            key.hash(&mut hasher);
            mesh_mtime(std::path::Path::new(&key.0)).hash(&mut hasher);
        }
        out.protos_token = format!("{:016x}", hasher.finish());
    }
    out
}

#[cfg(not(feature = "step-import"))]
fn mesh_display_table(_geometry: &Geometry, _base_dir: &std::path::Path) -> MeshDisplay {
    MeshDisplay::default()
}

/// One CSG cell: metadata for the info panel + how to draw it.
#[derive(Debug, Clone, Serialize)]
pub struct RegionView {
    /// 0-based region index (matches transport region id).
    pub id: usize,
    /// MCNP cell number (parsed from the `cell_<n>` name), if available.
    pub cell: Option<usize>,
    pub name: String,
    pub material_id: usize,
    /// Display label, e.g. `m1` or `void`.
    pub material_name: String,
    /// Mass density [g/cm³] from the cell card (0 for void/unknown).
    pub density_g_cm3: f64,
    pub is_void: bool,
    pub is_world: bool,
    pub render: RenderShape,
    /// World-space AABB `[min, max]` (cm), or `None` for the unbounded world cell
    /// and anything whose bounds are not finite.
    ///
    /// The viewer anchors part- and group-attached detectors on the centre of this,
    /// which is NOT the same point as a `MeshInstance` transform's translation: that
    /// is where the part's local origin lands, and STEP parts are authored in
    /// assembly coordinates, so the two are unrelated. On the 560-instance Scania
    /// assembly they differ by 0.95 cm at the median and 5.15 m at worst.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bounds: Option<[[f64; 3]; 2]>,
    /// The surface that bounds this region from outside — its own boundary.
    ///
    /// This is what "couple on this part's surface" resolves to: a GUI shape is
    /// built as the negative sense of exactly one outer surface (plus an inner
    /// one when it is shelled), so the outermost negative halfspace in the tree
    /// IS the part's skin, mesh parts included. `None` for the world cell and
    /// for a deck cell whose tree has no plain negative halfspace, where there
    /// is no single surface to mean.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bounding_surface_id: Option<usize>,
}

/// The first negative-sense halfspace in a region tree — the surface the region
/// lies inside of.
///
/// Union branches are skipped rather than guessed at: a region assembled from
/// several bodies has no single bounding surface, and returning one of them
/// would silently couple on part of the part.
pub fn bounding_surface_id(tree: &geometry::RegionNode) -> Option<usize> {
    match tree {
        geometry::RegionNode::Halfspace { surface_id, sense } => {
            matches!(sense, geometry::Sense::Negative).then_some(*surface_id)
        }
        geometry::RegionNode::Intersection(cs) => cs.iter().find_map(bounding_surface_id),
        geometry::RegionNode::Union(_) | geometry::RegionNode::Complement(_) => None,
    }
}

/// Detector placement for selectable markers/highlights.
#[derive(Debug, Clone, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum DetectorView {
    Point {
        id: usize,
        name: String,
        position: [f64; 3],
        /// Material id of the region containing the point (0 = void/none); the marker
        /// is tinted with this so it matches the region's color in the scene.
        material_id: usize,
    },
    Surface {
        id: usize,
        name: String,
        surface_id: usize,
    },
    Volume {
        id: usize,
        name: String,
        region_id: usize,
    },
}

/// A GUI-authored point detector (position only), appended to the deck as an
/// `FC<id> TYPE POINT x y z` card and rendered as a selectable marker.
#[derive(Debug, Clone, serde::Deserialize)]
pub struct PointDetector {
    pub x: f64,
    pub y: f64,
    pub z: f64,
    /// Optional human-readable name emitted as `FC<id> NAME <name>` and shown in results.
    #[serde(default)]
    pub name: Option<String>,
}

/// A volumetric (MCNP F4 flux / F6 dose) detector bound to a geometry region.
///
/// Unlike [`PointDetector`], which the GUI resolves to absolute coordinates,
/// this carries a **region id** — the scoring cell IS a shape in the model, so
/// the backend needs to know which one.
#[derive(Debug, Clone, serde::Deserialize, serde::Serialize)]
pub struct VolumeDetector {
    pub region_id: usize,
    #[serde(default)]
    pub name: Option<String>,
}

/// A surface-crossing detector, emitted as `FC<id> TYPE SURFACE surf_id=<n>`.
///
/// The surface is a geometry surface index — `RegionView::bounding_surface_id`
/// is the one that means "this part's own boundary".
#[derive(Debug, Clone, serde::Deserialize, Serialize)]
pub struct SurfaceDetector {
    pub surface_id: usize,
    #[serde(default)]
    pub name: Option<String>,
}

/// Parse an MCNP CSG deck string into a renderable [`SceneModel`].
#[cfg_attr(not(test), allow(dead_code))] // reached only from this module's tests
pub fn scene_from_deck(text: &str, grid: Option<usize>) -> Result<SceneModel> {
    build_scene_model(
        Some(text),
        None,
        &[],
        &[],
        grid.unwrap_or(DEFAULT_GRID),
        false,
    )
}

/// Build a scene from an optional base deck plus any GUI-authored shapes. The
/// shapes are appended as real geometry regions so they render (and later save)
/// identically to deck cells.
pub fn build_scene_model(
    base_text: Option<&str>,
    base_dir: Option<&std::path::Path>,
    shapes: &[UserShape],
    user_detectors: &[PointDetector],
    grid: usize,
    omit_deck_points: bool,
) -> Result<SceneModel> {
    build_scene_model_with_token(
        base_text,
        base_dir,
        shapes,
        user_detectors,
        grid,
        omit_deck_points,
        None,
        None,
    )
}

/// [`build_scene_model`] with the client's last geometry token: when it still
/// matches, the heavy `regions`/`mesh_protos` payloads (and their tessellation
/// cost) are skipped — detector edits round-trip in milliseconds.
#[allow(clippy::too_many_arguments)]
pub fn build_scene_model_with_token(
    base_text: Option<&str>,
    base_dir: Option<&std::path::Path>,
    shapes: &[UserShape],
    user_detectors: &[PointDetector],
    grid: usize,
    omit_deck_points: bool,
    known_token: Option<&str>,
    known_protos_token: Option<&str>,
) -> Result<SceneModel> {
    let build = cached_geometry_build(base_text, base_dir, shapes)?;
    if known_token == Some(build.token.as_str()) {
        let scene_aabb = scene_bounds(&build.geometry);
        return Ok(SceneModel {
            bounds: [scene_aabb.min, scene_aabb.max],
            regions: Vec::new(),
            detectors: detector_views(&build.geometry, user_detectors, omit_deck_points),
            mesh_protos: Vec::new(),
            geometry_token: build.token.clone(),
            geometry_reused: true,
            mesh_protos_token: build.mesh_display.protos_token.clone(),
            mesh_protos_reused: true,
        });
    }
    let mut scene = build_scene(&build, user_detectors, grid, omit_deck_points);
    // Geometry changed but the prototype set didn't (e.g. a CSG shape edit in
    // a CAD scene): elide just the heavy prototype payload.
    if known_protos_token == Some(scene.mesh_protos_token.as_str()) {
        scene.mesh_protos.clear();
        scene.mesh_protos_reused = true;
    }
    Ok(scene)
}

/// One fully resolved geometry (deck parse + STEP mesh resolution + display
/// decimation) — seconds of work on a large CAD scene, reused across requests
/// that don't change the geometry (detector edits, run launches, integrity).
pub(crate) struct GeometryBuild {
    pub geometry: Geometry,
    pub metas: Vec<RegionMeta>,
    pub(crate) mesh_display: MeshDisplay,
    /// Opaque identity of this build; changes when the deck text, shapes, or
    /// any referenced mesh file changes.
    pub token: String,
    /// Referenced mesh files + mtimes at build time (cache revalidation, so a
    /// STEP re-import invalidates the cached build).
    mesh_files: Vec<(std::path::PathBuf, Option<std::time::SystemTime>)>,
}

/// Resolved CAD placements carried from one geometry build to the next.
///
/// A placed part's triangles and BVH depend only on its file and placement —
/// not on its material, its name, or any other shape in the scene. Yet every
/// edit is a new geometry key, and a miss re-read and re-baked every placement:
/// on a 1,680-instance IGES assembly, 258 s to change one material, with the
/// navigator waiting behind it. Reusing the meshes makes that edit cost only
/// what actually changed.
///
/// The table holds exactly the placements of the last build that had any, so it
/// pins no memory beyond what that build (held by the geometry cache) already
/// does: the meshes are shared `Arc`s.
#[cfg(feature = "step-import")]
mod resolved_meshes {
    use geometry::{Geometry, Surface, TriMesh};
    use std::collections::HashMap;
    use std::sync::{Arc, Mutex};
    use std::time::SystemTime;

    /// (file, its mtime, part, instance, scale, rotation, offset) — everything
    /// `load_trimesh` reads. The mtime makes a re-import a different key.
    type Key = (
        String,
        Option<SystemTime>,
        Option<String>,
        Option<String>,
        u64,
        Option<[u64; 3]>,
        [u64; 3],
    );
    pub(super) type Placements = Vec<(usize, Key)>;

    static TABLE: Mutex<Option<HashMap<Key, Arc<TriMesh>>>> = Mutex::new(None);

    /// Replace every `MeshRef` the table already holds with its mesh. Returns
    /// each mesh surface's key (reused or not), for [`remember`].
    pub(super) fn reuse(geometry: &mut Geometry, base_dir: &std::path::Path) -> Placements {
        let mut mtimes: HashMap<String, Option<SystemTime>> = HashMap::new();
        let table = TABLE.lock().unwrap();
        let mut placements = Vec::new();
        for (sid, surface) in geometry.surfaces.iter_mut().enumerate() {
            let Surface::MeshRef {
                file,
                part,
                instance,
                scale,
                rotate,
                offset,
            } = surface
            else {
                continue;
            };
            let path = base_dir.join(&**file);
            let path_key = path.display().to_string();
            let mtime = *mtimes
                .entry(path_key.clone())
                .or_insert_with(|| super::mesh_mtime(&path));
            let key: Key = (
                path_key,
                mtime,
                part.clone(),
                instance.clone(),
                scale.to_bits(),
                rotate.map(|r| r.map(f64::to_bits)),
                offset.map(f64::to_bits),
            );
            if let Some(mesh) = table.as_ref().and_then(|t| t.get(&key)) {
                *surface = Surface::Mesh(mesh.clone());
            }
            placements.push((sid, key));
        }
        placements
    }

    /// Make the table this build's placements. A build with none leaves it
    /// alone, so a small unrelated request cannot empty it.
    pub(super) fn remember(geometry: &Geometry, placements: Placements) {
        if placements.is_empty() {
            return;
        }
        let table: HashMap<Key, Arc<TriMesh>> = placements
            .into_iter()
            .filter_map(|(sid, key)| match &geometry.surfaces[sid] {
                Surface::Mesh(mesh) => Some((key, mesh.clone())),
                _ => None,
            })
            .collect();
        *TABLE.lock().unwrap() = Some(table);
    }
}

#[cfg(not(feature = "step-import"))]
mod resolved_meshes {
    pub(super) fn reuse(_: &mut geometry::Geometry, _: &std::path::Path) {}
    pub(super) fn remember(_: &geometry::Geometry, _: ()) {}
}

const GEOMETRY_CACHE_CAP: usize = 2;
static GEOMETRY_CACHE: std::sync::Mutex<Vec<(u64, std::sync::Arc<GeometryBuild>)>> =
    std::sync::Mutex::new(Vec::new());

fn mesh_mtime(path: &std::path::Path) -> Option<std::time::SystemTime> {
    std::fs::metadata(path).and_then(|m| m.modified()).ok()
}

/// Move `key` to the front and return its value — the "recently used" half of
/// the LRU, which a plain `find` skips.
///
/// Without it this cache was insertion-ordered, not LRU: the scene the user is
/// actively editing stayed wherever it was first inserted, so the next two
/// distinct builds evicted it no matter how recently it had been used. Every
/// detector edit round-trips through here, and on a large CAD assembly a miss
/// costs a full STEP re-resolve — 16 s measured on a 187-part import, with the
/// GUI disabled behind it — so the entry being hit every second is precisely
/// the one that must not be dropped. The cap stays small on purpose: one build
/// of that assembly is ~1.3 GB resident.
fn take_to_front<T: Clone>(cache: &mut Vec<(u64, T)>, key: u64) -> Option<T> {
    let pos = cache.iter().position(|(k, _)| *k == key)?;
    let entry = cache.remove(pos);
    let value = entry.1.clone();
    cache.insert(0, entry);
    Some(value)
}

/// Cached [`build_geometry_and_meta`]: LRU over the last few distinct
/// (deck text, base dir, shapes) inputs, revalidated against mesh-file mtimes.
pub(crate) fn cached_geometry_build(
    base_text: Option<&str>,
    base_dir: Option<&std::path::Path>,
    shapes: &[UserShape],
) -> Result<std::sync::Arc<GeometryBuild>> {
    use std::hash::{Hash, Hasher};
    let mut hasher = std::collections::hash_map::DefaultHasher::new();
    base_text.hash(&mut hasher);
    base_dir.hash(&mut hasher);
    format!("{shapes:?}").hash(&mut hasher);
    let key = hasher.finish();

    if let Some(hit) = {
        let mut cache = GEOMETRY_CACHE.lock().unwrap();
        take_to_front(&mut cache, key)
    } {
        let fresh = hit
            .mesh_files
            .iter()
            .all(|(path, mtime)| mesh_mtime(path) == *mtime);
        if fresh {
            return Ok(hit);
        }
    }

    let (geometry, metas, mesh_display, mesh_files) =
        build_geometry_uncached(base_text, base_dir, shapes)?;
    let mut token_hasher = std::collections::hash_map::DefaultHasher::new();
    key.hash(&mut token_hasher);
    for (path, mtime) in &mesh_files {
        path.hash(&mut token_hasher);
        mtime.hash(&mut token_hasher);
    }
    let build = std::sync::Arc::new(GeometryBuild {
        geometry,
        metas,
        mesh_display,
        token: format!("{:016x}", token_hasher.finish()),
        mesh_files,
    });
    let mut cache = GEOMETRY_CACHE.lock().unwrap();
    cache.retain(|(k, _)| *k != key);
    cache.insert(0, (key, build.clone()));
    cache.truncate(GEOMETRY_CACHE_CAP);
    Ok(build)
}

/// Uncached variant for callers that need to mutate the geometry (rays.rs).
pub(crate) fn build_geometry_and_meta(
    base_text: Option<&str>,
    base_dir: Option<&std::path::Path>,
    shapes: &[UserShape],
) -> Result<(Geometry, Vec<RegionMeta>, MeshDisplay)> {
    let (geometry, metas, mesh_display, _mesh_files) =
        build_geometry_uncached(base_text, base_dir, shapes)?;
    Ok((geometry, metas, mesh_display))
}

/// Parse the base deck (or empty), append the GUI shapes, and resolve per-region
/// material label + density. Shared by the scene and ray-trace endpoints.
#[allow(clippy::type_complexity)]
fn build_geometry_uncached(
    base_text: Option<&str>,
    base_dir: Option<&std::path::Path>,
    shapes: &[UserShape],
) -> Result<(
    Geometry,
    Vec<RegionMeta>,
    MeshDisplay,
    Vec<(std::path::PathBuf, Option<std::time::SystemTime>)>,
)> {
    let mut geometry = match base_text {
        Some(text) => parse_geometry(text).map_err(|e| anyhow::anyhow!("parse geometry: {e}"))?,
        None => empty_geometry(),
    };

    // Metadata for base-deck regions (material label + cell-card density).
    let mut metas = Vec::with_capacity(geometry.regions.len());
    for region in &geometry.regions {
        let density = match region.density {
            Some(d) => crate::materials::cell_mass_density_g_cm3(region.material_id, d)
                .map_err(|e| anyhow::anyhow!("{}: {e}", region.name.replace('_', " ")))?,
            None => 0.0,
        };
        metas.push(RegionMeta {
            material_name: material_label(region.material_id),
            density,
        });
    }

    // Append GUI shapes and carry their material/density through.
    for meta in append_shapes(&mut geometry, shapes) {
        metas.push(RegionMeta {
            material_name: material_label(meta.material_id),
            density: meta.density,
        });
    }

    // Resolve STEP mesh references (MESH cards and MeshPart shapes) into real
    // triangles so containment, AABBs, and rendering all see the mesh. GUI
    // shapes carry absolute paths; deck-relative paths resolve against the
    // deck's directory when the deck was loaded from a server path (else the
    // server CWD). Without the step-import feature this errors only if a mesh
    // is actually referenced.
    let dir = base_dir.unwrap_or_else(|| std::path::Path::new("."));
    // Referenced mesh files (pre-resolution) with their current mtimes, for
    // cache revalidation.
    let mesh_files: Vec<(std::path::PathBuf, Option<std::time::SystemTime>)> = {
        let mut files: Vec<std::path::PathBuf> = geometry
            .surfaces
            .iter()
            .filter_map(|s| match s {
                geometry::Surface::MeshRef { file, .. } => Some(dir.join(file)),
                _ => None,
            })
            .collect();
        files.sort();
        files.dedup();
        files
            .into_iter()
            .map(|p| {
                let m = mesh_mtime(&p);
                (p, m)
            })
            .collect()
    };
    let mesh_display = mesh_display_table(&geometry, dir);
    // Placements the previous build already resolved are swapped in first, so
    // the resolver below only loads what is new.
    let placements = resolved_meshes::reuse(&mut geometry, dir);
    geometry::resolve_mesh_refs(&mut geometry, dir)
        .map_err(|e| anyhow::anyhow!("mesh part: {e}"))?;
    resolved_meshes::remember(&geometry, placements);

    Ok((geometry, metas, mesh_display, mesh_files))
}

fn build_scene(
    build: &GeometryBuild,
    user_detectors: &[PointDetector],
    grid: usize,
    omit_deck_points: bool,
) -> SceneModel {
    let geometry = &build.geometry;
    let metas = &build.metas;
    let mesh_display = &build.mesh_display;
    let scene_aabb = scene_bounds(geometry);

    let regions = (0..geometry.regions.len())
        .map(|id| {
            let region = &geometry.regions[id];
            let meta = metas.get(id);
            // STEP mesh parts draw a shared prototype with a per-instance
            // transform instead of a baked triangle copy per occurrence.
            let render = crate::mesh::lone_mesh_surface_id(&region.tree, &geometry.surfaces)
                .and_then(|sid| mesh_display.by_surface.get(&sid))
                .map(|&(proto, transform)| RenderShape::MeshInstance { proto, transform })
                .unwrap_or_else(|| region_render(geometry, id, scene_aabb, grid));
            RegionView {
                id,
                cell: parse_cell_number(&region.name),
                name: region.name.clone(),
                material_id: region.material_id,
                material_name: meta
                    .map(|m| m.material_name.clone())
                    .unwrap_or_else(|| material_label(region.material_id)),
                density_g_cm3: meta.map(|m| m.density).unwrap_or(0.0),
                is_void: region.is_void,
                is_world: region.is_world,
                render,
                bounds: region_bounds(geometry, id),
                bounding_surface_id: if region.is_world {
                    None
                } else {
                    bounding_surface_id(&region.tree)
                },
            }
        })
        .collect();

    let detectors = detector_views(geometry, user_detectors, omit_deck_points);

    SceneModel {
        bounds: [scene_aabb.min, scene_aabb.max],
        regions,
        detectors,
        mesh_protos: mesh_display.protos.clone(),
        geometry_token: build.token.clone(),
        geometry_reused: false,
        mesh_protos_token: mesh_display.protos_token.clone(),
        mesh_protos_reused: false,
    }
}

/// Detector markers: deck detectors (minus owned point cards) + GUI-authored
/// point detectors with ids continuing after the deck's, tinted by the
/// material of the containing region.
fn detector_views(
    geometry: &Geometry,
    user_detectors: &[PointDetector],
    omit_deck_points: bool,
) -> Vec<DetectorView> {
    // Material of the region a point sits in — used to tint the detector marker so it
    // matches the region color (falls back to void/0 when the point is outside).
    let material_at = |p: DVec3| -> usize {
        geometry
            .which_region(p)
            .and_then(|r| geometry.regions.get(r))
            .map(|r| r.material_id)
            .unwrap_or(0)
    };

    let mut detectors: Vec<DetectorView> = geometry
        .detectors
        .iter()
        // When the viewer owns point detectors it imports them into its editable list and
        // re-supplies them below, so drop the deck's own point detectors to avoid dupes.
        .filter(|d| !(omit_deck_points && matches!(d.kind, DetectorKind::Point { .. })))
        .map(|d| match d.kind {
            DetectorKind::Point { position } => DetectorView::Point {
                id: d.id,
                name: d.name.clone(),
                position: [position.x, position.y, position.z],
                material_id: material_at(position),
            },
            DetectorKind::Surface { surface_id } => DetectorView::Surface {
                id: d.id,
                name: d.name.clone(),
                surface_id,
            },
            DetectorKind::Volume { region_id } => DetectorView::Volume {
                id: d.id,
                name: d.name.clone(),
                region_id,
            },
        })
        .collect();

    // Append GUI-authored point detectors (ids after the deck's detectors) so they
    // render and can be selected; the last `user_detectors.len()` entries are theirs.
    let next_det = geometry.detectors.iter().map(|d| d.id).max().unwrap_or(0) + 1;
    for (next_det, pd) in (next_det..).zip(user_detectors) {
        let name = pd
            .name
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(|s| s.to_string())
            .unwrap_or_else(|| format!("FC{next_det}"));
        detectors.push(DetectorView::Point {
            id: next_det,
            name,
            position: [pd.x, pd.y, pd.z],
            material_id: material_at(DVec3::new(pd.x, pd.y, pd.z)),
        });
    }
    detectors
}

/// World-space AABB of one region, or `None` when it is the world cell or its bounds
/// are not finite. Mesh refs are resolved into real surfaces before this runs, so a
/// STEP part's box here is its placed geometry rather than its prototype's.
fn region_bounds(geometry: &Geometry, id: usize) -> Option<[[f64; 3]; 2]> {
    if geometry.regions[id].is_world {
        return None;
    }
    let a = geometry.region_aabb(id)?;
    let finite = a.min.iter().chain(a.max.iter()).all(|v| v.is_finite());
    (a.is_valid() && finite).then_some([a.min, a.max])
}

/// Union of finite, non-world region AABBs, with a margin. Falls back to a default
/// box when nothing is bounded.
pub(crate) fn scene_bounds(geometry: &Geometry) -> Aabb {
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    let mut any = false;
    for id in 0..geometry.regions.len() {
        if geometry.regions[id].is_world {
            continue;
        }
        let Some(a) = geometry.region_aabb(id) else {
            continue;
        };
        if !a.is_valid() || !a.min.iter().chain(a.max.iter()).all(|v| v.is_finite()) {
            continue;
        }
        any = true;
        for k in 0..3 {
            min[k] = min[k].min(a.min[k]);
            max[k] = max[k].max(a.max[k]);
        }
    }
    if !any {
        return Aabb {
            min: [-10.0; 3],
            max: [10.0; 3],
        };
    }
    // 10% margin so meshes/primitives aren't flush against the frame.
    let mut out = Aabb { min, max };
    for k in 0..3 {
        let span = (out.max[k] - out.min[k]).max(1e-3);
        out.min[k] -= 0.1 * span;
        out.max[k] += 0.1 * span;
    }
    out
}

fn material_label(material_id: usize) -> String {
    if material_id == 0 {
        "void".to_string()
    } else {
        format!("m{material_id}")
    }
}

pub(crate) fn parse_cell_number(name: &str) -> Option<usize> {
    name.strip_prefix("cell_").and_then(|s| s.parse().ok())
}

#[cfg(test)]
mod tests {
    use super::*;

    const DECK: &str = "\
c concentric spheres
1 SO 5
2 SO 10
10 1 -2.7 -1 imp=1.0
20 3 -8.0 1 -2 imp=1.0
30 0 2 imp=0.0
FC3 TYPE VOLUME region_id=1
";

    /// An assembly scene must ship ONE display mesh per unique prototype and
    /// place every occurrence as a `MeshInstance` — per-occurrence baked
    /// triangle copies are what made large CAD assemblies unusable to render.
    #[test]
    #[cfg(feature = "step-import")]
    fn assembly_scene_shares_mesh_prototypes() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/step");
        if !dir.join("as1_assembly.geo/geometry.h5").is_file() {
            eprintln!("skip: as1_assembly.geo not imported (run srtc-cad import)");
            return;
        }
        let text = std::fs::read_to_string(dir.join("as1_scene.mcnp")).unwrap();
        let scene =
            build_scene_model(Some(&text), Some(&dir), &[], &[], DEFAULT_GRID, false).unwrap();
        assert_eq!(
            scene.mesh_protos.len(),
            5,
            "one display mesh per unique prototype"
        );
        let instances = scene
            .regions
            .iter()
            .filter(|r| matches!(r.render, RenderShape::MeshInstance { .. }))
            .count();
        assert_eq!(
            instances, 18,
            "every occurrence renders as a shared-proto instance"
        );
        for p in &scene.mesh_protos {
            assert!(p.indices.len() % 3 == 0 && !p.positions.is_empty());
            assert!(p.indices.len() / 3 <= 10_000, "display budget exceeded");
        }
    }

    /// Every placed part must report a world AABB, and that box must actually
    /// contain the part — the detector anchor is its centre.
    ///
    /// The regression this pins: the viewer used to anchor part-attached detectors
    /// on the instance transform's translation, i.e. where the part's LOCAL ORIGIN
    /// lands. CAD exporters author parts in assembly coordinates, so that point is
    /// routinely outside the part. In as1_assembly the rod's origin sits 10 cm away
    /// at its end; on the Scania 8x4 assembly the worst case is 5.15 m. Asserting
    /// only "bounds exist" would not catch a regression back to the origin, so this
    /// also requires the translation to sit far from the centre relative to the part's
    /// own size for at least one instance. (Note "inside the AABB" is far too weak a
    /// bar: the rod's origin is at its END, which is still within its box.)
    #[test]
    #[cfg(feature = "step-import")]
    fn placed_parts_report_bounds_that_contain_them() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/step");
        if !dir.join("as1_assembly.geo/geometry.h5").is_file() {
            eprintln!("skip: as1_assembly.geo not imported (run srtc-cad import)");
            return;
        }
        let text = std::fs::read_to_string(dir.join("as1_scene.mcnp")).unwrap();
        let scene =
            build_scene_model(Some(&text), Some(&dir), &[], &[], DEFAULT_GRID, false).unwrap();

        // Worst |translation - centre|, as a fraction of the part's half-diagonal.
        let mut worst_origin_offset = 0.0_f64;
        let mut checked = 0;
        for r in &scene.regions {
            let RenderShape::MeshInstance { proto, transform } = r.render else {
                continue;
            };
            checked += 1;
            let b = r.bounds.expect("a placed part must report bounds");
            for k in 0..3 {
                assert!(b[1][k] > b[0][k], "degenerate AABB on {}: {b:?}", r.name);
            }
            // The anchor the viewer now uses.
            let centre = [
                (b[0][0] + b[1][0]) / 2.0,
                (b[0][1] + b[1][1]) / 2.0,
                (b[0][2] + b[1][2]) / 2.0,
            ];
            // The box is the one around the part's own vertices, placed.
            let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
            for p in scene.mesh_protos[proto].positions.chunks(3) {
                for k in 0..3 {
                    let row = &transform[4 * k..4 * k + 4];
                    let x = row[3] + (0..3).map(|j| row[j] * p[j] as f64).sum::<f64>();
                    lo[k] = lo[k].min(x);
                    hi[k] = hi[k].max(x);
                }
            }
            for k in 0..3 {
                assert!(
                    (lo[k] - b[0][k]).abs() < 0.02 && (hi[k] - b[1][k]).abs() < 0.02,
                    "{}: bounds {b:?}, vertices {lo:?} to {hi:?} cm",
                    r.name
                );
            }
            // The anchor it used to use, scored against the part's own scale so the
            // comparison means the same thing for a nut and for a chassis rail.
            let translation = [transform[3], transform[7], transform[11]];
            let half_diag = (0..3)
                .map(|k| (b[1][k] - b[0][k]).powi(2) / 4.0)
                .sum::<f64>()
                .sqrt();
            let offset = (0..3)
                .map(|k| (translation[k] - centre[k]).powi(2))
                .sum::<f64>()
                .sqrt();
            worst_origin_offset = worst_origin_offset.max(offset / half_diag);
        }
        assert_eq!(checked, 18, "every occurrence should be a placed instance");
        assert!(
            worst_origin_offset > 0.5,
            "fixture no longer exercises the bug: the worst part origin is only \
             {worst_origin_offset:.2} half-diagonals from its centre, so anchoring on \
             the transform would look nearly correct"
        );
    }

    #[test]
    fn resolves_material_and_density() {
        let scene = scene_from_deck(DECK, Some(16)).unwrap();
        let core = scene.regions.iter().find(|r| r.cell == Some(10)).unwrap();
        assert_eq!(core.material_id, 1);
        assert_eq!(core.material_name, "m1");
        assert!((core.density_g_cm3 - 2.7).abs() < 1e-9);

        let shell = scene.regions.iter().find(|r| r.cell == Some(20)).unwrap();
        assert!((shell.density_g_cm3 - 8.0).abs() < 1e-9);

        let world = scene.regions.iter().find(|r| r.is_world).unwrap();
        assert_eq!(world.material_name, "void");
        assert_eq!(world.density_g_cm3, 0.0);
    }

    /// A positive density is atoms/b-cm (MCNP): aluminium at 0.060238 atoms/b-cm
    /// is 2.6989 g/cm³, and at half that atom density half the mass.
    #[test]
    fn a_positive_density_is_an_atom_density() {
        let deck = "1 SO 5\n2 SO 10\n10 182 0.060238 -1 imp=1.0\n20 182 0.030119 1 -2 imp=1.0\n30 0 2 imp=0.0\n";
        let scene = scene_from_deck(deck, Some(16)).unwrap();
        assert!((scene.regions[0].density_g_cm3 / 2.6989 - 1.0).abs() < 1e-4);
        assert!((scene.regions[1].density_g_cm3 / 1.34945 - 1.0).abs() < 1e-4);
    }

    /// A g/cm³ value written without its minus sign is refused, with the fix.
    #[test]
    fn a_mass_density_without_its_sign_is_refused() {
        let deck = "1 SO 5\n10 182 2.6989 -1 imp=1.0\n20 0 1 imp=0.0\n";
        let err = scene_from_deck(deck, Some(16)).unwrap_err().to_string();
        assert!(err.contains("write -2.6989"), "{err}");
    }

    #[test]
    fn includes_volume_detector() {
        let scene = scene_from_deck(DECK, Some(16)).unwrap();
        assert!(matches!(
            scene.detectors.as_slice(),
            [DetectorView::Volume { region_id: 1, .. }]
        ));
    }

    #[test]
    fn selection_cache_evicts_stale_mtime_for_same_path() {
        use std::time::{Duration, SystemTime};
        let t0 = Some(SystemTime::UNIX_EPOCH);
        let t1 = Some(SystemTime::UNIX_EPOCH + Duration::from_secs(1));
        let key = |p: &str| -> step_cache::SelKey { (p.to_string(), None, None, 0, None, [0; 3]) };
        let sel = |g: &str| -> step_cache::Selection { (g.to_string(), [0.0; 12]) };

        let mut cache = step_cache::SelectionCache::default();
        cache.insert("a.h5", t0, key("a.h5"), sel("g_old"));
        cache.insert("b.h5", t0, key("b.h5"), sel("g_b"));
        assert_eq!(cache.files(), 2);

        // Re-import of a.h5 (new mtime): the t0 generation must be dropped,
        // b.h5 must be untouched.
        cache.insert("a.h5", t1, key("a.h5"), sel("g_new"));
        assert_eq!(cache.files(), 2, "stale-mtime generation was not evicted");
        assert!(cache.get("a.h5", t0, &key("a.h5")).is_none());
        assert_eq!(cache.get("a.h5", t1, &key("a.h5")).unwrap().0, "g_new");
        assert_eq!(cache.get("b.h5", t0, &key("b.h5")).unwrap().0, "g_b");
    }

    fn dummy_proto() -> std::sync::Arc<crate::mesh::MeshProtoRender> {
        std::sync::Arc::new(crate::mesh::MeshProtoRender {
            positions: vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0],
            indices: vec![0, 1, 2],
            source_triangles: 1,
        })
    }

    #[test]
    fn proto_cache_evicts_lru_beyond_cap() {
        let mut cache = step_cache::BoundedProtoCache::new(2);
        let key = |p: &str| (p.to_string(), "g".to_string());
        cache.insert(key("a"), None, dummy_proto());
        cache.insert(key("b"), None, dummy_proto());
        // Touch "a" so "b" becomes least recently used.
        assert!(cache.get(&key("a"), None).is_some());
        cache.insert(key("c"), None, dummy_proto());
        assert_eq!(cache.len(), 2, "cache exceeded its cap");
        assert!(cache.get(&key("b"), None).is_none(), "LRU entry survived");
        assert!(cache.get(&key("a"), None).is_some());
        assert!(cache.get(&key("c"), None).is_some());
    }

    #[test]
    fn proto_cache_holds_a_whole_scene_then_shrinks_back() {
        let n = step_cache::PROTO_CACHE_CAP * 3;
        let mut cache = step_cache::BoundedProtoCache::default();
        cache.reserve_for(n);
        for i in 0..n {
            cache.insert(("f".into(), format!("p{i}")), None, dummy_proto());
        }
        // Every prototype of the scene survives its own build.
        assert_eq!(cache.len(), n);
        // A small scene afterwards restores the default bound on its next insert.
        cache.reserve_for(1);
        cache.insert(("g".into(), "p".into()), None, dummy_proto());
        assert_eq!(cache.len(), step_cache::PROTO_CACHE_CAP);
    }

    #[test]
    fn proto_cache_drops_stale_mtime_on_lookup() {
        use std::time::{Duration, SystemTime};
        let t0 = Some(SystemTime::UNIX_EPOCH);
        let t1 = Some(SystemTime::UNIX_EPOCH + Duration::from_secs(1));
        let mut cache = step_cache::BoundedProtoCache::new(4);
        let key = ("a".to_string(), "g".to_string());
        cache.insert(key.clone(), t0, dummy_proto());
        assert!(cache.get(&key, t1).is_none(), "stale mtime must miss");
        assert_eq!(cache.len(), 0, "stale entry must be freed on lookup");
    }

    /// `mesh_protos` is held by `Arc` in memory but must serialize exactly as
    /// the plain inline objects the frontend has always received.
    #[test]
    fn mesh_protos_serialize_as_inline_objects() {
        let scene = SceneModel {
            bounds: [[0.0; 3], [1.0; 3]],
            regions: Vec::new(),
            detectors: Vec::new(),
            mesh_protos: vec![dummy_proto()],
            geometry_token: "t".into(),
            geometry_reused: false,
            mesh_protos_token: "p".into(),
            mesh_protos_reused: false,
        };
        let v = serde_json::to_value(&scene).unwrap();
        let proto = &v["mesh_protos"][0];
        assert_eq!(proto["source_triangles"], 1);
        assert_eq!(proto["positions"].as_array().unwrap().len(), 9);
        assert_eq!(proto["indices"], serde_json::json!([0, 1, 2]));
    }

    #[test]
    fn bounds_are_finite() {
        let scene = scene_from_deck(DECK, Some(16)).unwrap();
        assert!(scene.bounds[0].iter().all(|v| v.is_finite()));
        assert!(scene.bounds[1].iter().all(|v| v.is_finite()));
    }

    /// The geometry cache must evict by *use*, not by insertion order: the
    /// scene being edited is hit constantly and must outlive builds that were
    /// inserted after it. Before `take_to_front`, two unrelated builds evicted
    /// the active one and the next detector edit paid a full STEP re-resolve.
    #[test]
    fn a_cache_hit_saves_an_entry_from_the_next_eviction() {
        // Same shape as GEOMETRY_CACHE, with a stand-in payload.
        let mut cache: Vec<(u64, u32)> = Vec::new();
        let insert = |cache: &mut Vec<(u64, u32)>, key: u64, val: u32| {
            cache.retain(|(k, _)| *k != key);
            cache.insert(0, (key, val));
            cache.truncate(GEOMETRY_CACHE_CAP);
        };

        insert(&mut cache, 1, 10); // the scene under edit
        insert(&mut cache, 2, 20);
        // Editing detectors on scene 1 hits the cache; that use must count.
        assert_eq!(take_to_front(&mut cache, 1), Some(10));
        insert(&mut cache, 3, 30);

        assert_eq!(
            take_to_front(&mut cache, 1),
            Some(10),
            "the active scene was evicted"
        );
        assert_eq!(
            take_to_front(&mut cache, 2),
            None,
            "the stale entry should have gone instead"
        );
    }

    #[test]
    fn take_to_front_reports_a_miss_without_disturbing_the_order() {
        let mut cache: Vec<(u64, u32)> = vec![(1, 10), (2, 20)];
        assert_eq!(take_to_front(&mut cache, 9), None);
        assert_eq!(cache, vec![(1, 10), (2, 20)]);
    }
}
