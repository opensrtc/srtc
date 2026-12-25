//! Loader for `srtc-cad` `geometry.h5` mesh artifacts (schema v1, lengths cm).
//! Feature-gated (`mesh_hdf5`) so the base crate stays hdf5-free.

use std::collections::hash_map::Entry;
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use glam::DVec3;
use ndarray::Array2;
use thiserror::Error;

use crate::mesh::{Containment, TriMesh};

pub const SCHEMA: &str = "srtc-cad-geometry";

#[derive(Debug, Error)]
pub enum MeshIoError {
    #[error("hdf5 error reading {path}: {source}")]
    Hdf5 { path: String, source: hdf5::Error },
    #[error("{path} is not a {SCHEMA} artifact (schema attr = '{found}')")]
    WrongSchema { path: String, found: String },
    #[error("part '{wanted}' not found in {path}; available: {available}")]
    PartNotFound {
        wanted: String,
        path: String,
        available: String,
    },
    #[error("{path} holds {count} parts; pick one with part=<id|name> ({available})")]
    Ambiguous {
        path: String,
        count: usize,
        available: String,
    },
    #[error("part '{part}' in {path} is empty")]
    EmptyPart { part: String, path: String },
    #[error("instance '{wanted}' not found in {path} ({hint})")]
    InstanceNotFound {
        wanted: String,
        path: String,
        hint: String,
    },
}

fn h5err(path: &Path) -> impl Fn(hdf5::Error) -> MeshIoError + '_ {
    move |source| MeshIoError::Hdf5 {
        path: path.display().to_string(),
        source,
    }
}

/// An artifact's `/instances` table.
struct Instances {
    prototypes: Vec<u32>,
    /// Row-major 3x4 per instance.
    transforms: Array2<f64>,
    paths: Vec<hdf5::types::VarLenUnicode>,
}

impl Instances {
    /// Resolve a selector (index or occurrence path) into
    /// `(prototype index, row-major 3x4 transform)`.
    fn find(&self, path: &Path, selector: &str) -> Result<(usize, [f64; 12]), MeshIoError> {
        let not_found = |hint: String| MeshIoError::InstanceNotFound {
            wanted: selector.to_string(),
            path: path.display().to_string(),
            hint,
        };
        let index = match selector.parse::<usize>() {
            Ok(k) => k,
            Err(_) => self
                .paths
                .iter()
                .position(|p| p.as_str() == selector)
                .ok_or_else(|| {
                    not_found(format!(
                        "no such occurrence path; {} instance(s), e.g. '{}'",
                        self.paths.len(),
                        self.paths.first().map(|p| p.as_str()).unwrap_or("")
                    ))
                })?,
        };
        if index >= self.prototypes.len() {
            return Err(not_found(format!(
                "index out of range (0..{})",
                self.prototypes.len()
            )));
        }
        let mut m = [0.0f64; 12];
        for (k, v) in self.transforms.row(index).iter().enumerate() {
            m[k] = *v;
        }
        Ok((self.prototypes[index] as usize, m))
    }
}

/// One stored part, in its own frame.
struct StoredPart {
    vertices: Vec<DVec3>,
    triangles: Vec<[u32; 3]>,
    containment: Containment,
}

/// An open artifact. The part list, the instance table and each part are read
/// once and kept, so placing N occurrences costs one read of each prototype
/// rather than N passes over the whole file.
struct Artifact {
    path: PathBuf,
    file: hdf5::File,
    /// Part group ids, sorted: an instance's prototype is an index into it.
    ids: Vec<String>,
    instances: Option<Instances>,
    parts: HashMap<String, Arc<StoredPart>>,
}

fn part_name(group: &hdf5::Group) -> String {
    group
        .attr("name")
        .and_then(|a| a.read_scalar::<hdf5::types::VarLenUnicode>())
        .map(|v| v.as_str().to_owned())
        .unwrap_or_default()
}

fn check_schema(file: &hdf5::File, path: &Path) -> Result<(), MeshIoError> {
    let schema = file
        .attr("schema")
        .and_then(|a| a.read_scalar::<hdf5::types::VarLenUnicode>())
        .map(|v| v.as_str().to_owned())
        .unwrap_or_default();
    if schema != SCHEMA {
        return Err(MeshIoError::WrongSchema {
            path: path.display().to_string(),
            found: schema,
        });
    }
    Ok(())
}

/// Resolve a MESH selection (`part` / `instance`) to the stored part group id
/// and the world-from-part transform — row-major 3×4, cm, with `scale`, the
/// instance rigid transform, and `offset_cm` all folded in:
/// `v_world = M[..3]·v + M[3,7,11]`. Lets display code share one prototype
/// mesh across many placed instances instead of baking a copy per occurrence.
pub fn resolve_mesh_selection(
    path: &Path,
    part: Option<&str>,
    instance: Option<&str>,
    scale: f64,
    rotate: Option<[f64; 3]>,
    offset_cm: [f64; 3],
) -> Result<(String, [f64; 12]), MeshIoError> {
    Artifact::open(path)?.resolve(part, instance, scale, rotate, offset_cm)
}

impl Artifact {
    fn open(path: &Path) -> Result<Self, MeshIoError> {
        let err = h5err(path);
        let file = hdf5::File::open(path).map_err(&err)?;
        check_schema(&file, path)?;
        let mut ids = file
            .group("parts")
            .and_then(|g| g.member_names())
            .map_err(&err)?;
        ids.sort();
        Ok(Self {
            path: path.to_path_buf(),
            file,
            ids,
            instances: None,
            parts: HashMap::new(),
        })
    }

    fn instances(&mut self) -> Result<&Instances, MeshIoError> {
        if self.instances.is_none() {
            let err = h5err(&self.path);
            let g = self.file.group("instances").map_err(&err)?;
            self.instances = Some(Instances {
                prototypes: g
                    .dataset("prototype")
                    .and_then(|d| d.read_raw())
                    .map_err(&err)?,
                transforms: g
                    .dataset("transform")
                    .and_then(|d| d.read())
                    .map_err(&err)?,
                paths: g.dataset("path").and_then(|d| d.read_raw()).map_err(&err)?,
            });
        }
        Ok(self.instances.as_ref().expect("just read"))
    }

    /// `(part group id, world-from-part 3×4)` of a selection.
    fn resolve(
        &mut self,
        part: Option<&str>,
        instance: Option<&str>,
        scale: f64,
        rotate: Option<[f64; 3]>,
        offset_cm: [f64; 3],
    ) -> Result<(String, [f64; 12]), MeshIoError> {
        // Assembly instance selection: resolve the prototype index + transform.
        let placed = match instance {
            Some(sel) if !self.file.link_exists("instances") => {
                return Err(MeshIoError::InstanceNotFound {
                    wanted: sel.to_string(),
                    path: self.path.display().to_string(),
                    hint: "artifact has no /instances (single-part import?)".into(),
                })
            }
            Some(sel) => {
                let path = self.path.clone();
                Some(self.instances()?.find(&path, sel)?)
            }
            None => None,
        };
        let path = self.path.as_path();
        let root = self.file.group("parts").map_err(h5err(path))?;
        let ids = &self.ids;
        let describe = |ids: &[String]| -> String {
            ids.iter()
                .map(|id| {
                    let name = root.group(id).map(|g| part_name(&g)).unwrap_or_default();
                    format!("{id} ('{name}')")
                })
                .collect::<Vec<_>>()
                .join(", ")
        };

        let group_id = match (&placed, part) {
            // An instance names its prototype by index into the sorted part ids.
            (Some((proto, _)), _) => {
                ids.get(*proto)
                    .cloned()
                    .ok_or_else(|| MeshIoError::PartNotFound {
                        wanted: format!("prototype #{proto}"),
                        path: path.display().to_string(),
                        available: describe(ids),
                    })?
            }
            // A part id is tried first, by lookup: the names are only read when
            // `sel` is not an id. Testing id-or-name one group at a time opened
            // every group ahead of the match to read its name, so placing each
            // part of an N-part artifact by id cost N group opens apiece — on a
            // 1,127-part IGES import, 26 s of a 29 s scene build for 400 parts.
            // (`ids` is sorted above.) An id therefore wins over another part
            // that merely carries the same text as its name.
            (None, Some(sel)) => ids
                .binary_search_by(|id| id.as_str().cmp(sel))
                .ok()
                .map(|i| &ids[i])
                .or_else(|| {
                    ids.iter().find(|id| {
                        root.group(id)
                            .map(|g| part_name(&g) == sel)
                            .unwrap_or(false)
                    })
                })
                .cloned()
                .ok_or_else(|| MeshIoError::PartNotFound {
                    wanted: sel.to_string(),
                    path: path.display().to_string(),
                    available: describe(ids),
                })?,
            (None, None) => {
                if ids.len() != 1 {
                    return Err(MeshIoError::Ambiguous {
                        path: path.display().to_string(),
                        count: ids.len(),
                        available: describe(ids),
                    });
                }
                ids[0].clone()
            }
        };

        Ok((
            group_id,
            world_from_part(placed.map(|(_, m)| m), scale, rotate, offset_cm),
        ))
    }

    /// A part's stored mesh, read on first use.
    fn part(&mut self, group_id: &str) -> Result<Arc<StoredPart>, MeshIoError> {
        if let Some(p) = self.parts.get(group_id) {
            return Ok(Arc::clone(p));
        }
        let path = self.path.as_path();
        let err = h5err(path);
        let g = self
            .file
            .group("parts")
            .and_then(|root| root.group(group_id))
            .map_err(&err)?;
        let v: Array2<f64> = g.dataset("vertices").and_then(|d| d.read()).map_err(&err)?;
        let t: Array2<u32> = g
            .dataset("triangles")
            .and_then(|d| d.read())
            .map_err(&err)?;
        if v.nrows() == 0 || t.nrows() == 0 {
            return Err(MeshIoError::EmptyPart {
                part: group_id.to_string(),
                path: path.display().to_string(),
            });
        }

        // Parts the importer flagged non-watertight get tolerant (winding-number)
        // containment instead of ray parity — docs/STEP_IMPORT_PLAN.md §4, rung 3.
        // A missing attribute means watertight. (Existence-checked
        // first so hand-built artifacts without the attr don't spam HDF5-DIAG.)
        let watertight = if g
            .attr_names()
            .unwrap_or_default()
            .iter()
            .any(|n| n == "watertight")
        {
            g.attr("watertight")
                .and_then(|a| a.read_scalar::<u8>())
                .unwrap_or(1)
                != 0
        } else {
            true
        };
        let containment = if watertight {
            Containment::Parity
        } else {
            Containment::Winding
        };

        let part = Arc::new(StoredPart {
            vertices: v
                .rows()
                .into_iter()
                .map(|r| DVec3::new(r[0], r[1], r[2]))
                .collect(),
            triangles: t.rows().into_iter().map(|r| [r[0], r[1], r[2]]).collect(),
            containment,
        });
        self.parts.insert(group_id.to_string(), Arc::clone(&part));
        Ok(part)
    }
}

/// The world-from-part transform of a placement: `scale`, then the instance's
/// rigid transform, then the user's rotation and offset.
fn world_from_part(
    placed: Option<[f64; 12]>,
    scale: f64,
    rotate: Option<[f64; 3]>,
    offset_cm: [f64; 3],
) -> [f64; 12] {
    // v' = R_user·(R_inst·(scale·v) + t_inst) + offset
    //      (R_inst = I, t_inst = 0 for plain parts; R_user = I without `rotate`),
    // folded into one row-major 3×4. R_user is applied about the parent frame's
    // origin and before the translation, so (rotate, offset) is a plain rigid
    // placement — the same form as one level of a CAD assembly chain.
    let (rot, trans) = placed
        .map(|m| {
            (
                [
                    DVec3::new(m[0], m[1], m[2]),
                    DVec3::new(m[4], m[5], m[6]),
                    DVec3::new(m[8], m[9], m[10]),
                ],
                DVec3::new(m[3], m[7], m[11]),
            )
        })
        .unwrap_or(([DVec3::X, DVec3::Y, DVec3::Z], DVec3::ZERO));
    // rot[] holds the ROWS of R_inst (see the destructure above), so composing on
    // the left is a row-wise combination: row i of R_user·R_inst is
    // Σ_k R_user[i][k] · rot[k].
    let (rows, t) = match rotate.filter(|r| r.iter().any(|a| *a != 0.0)) {
        Some(deg) => {
            let u = euler_xyz_rows(deg);
            let combined = [
                rot[0] * u[0][0] + rot[1] * u[0][1] + rot[2] * u[0][2],
                rot[0] * u[1][0] + rot[1] * u[1][1] + rot[2] * u[1][2],
                rot[0] * u[2][0] + rot[1] * u[2][1] + rot[2] * u[2][2],
            ];
            let rotated_trans = DVec3::new(
                u[0][0] * trans.x + u[0][1] * trans.y + u[0][2] * trans.z,
                u[1][0] * trans.x + u[1][1] * trans.y + u[1][2] * trans.z,
                u[2][0] * trans.x + u[2][1] * trans.y + u[2][2] * trans.z,
            );
            (combined, rotated_trans + DVec3::from_array(offset_cm))
        }
        None => (rot, trans + DVec3::from_array(offset_cm)),
    };
    [
        scale * rows[0].x,
        scale * rows[0].y,
        scale * rows[0].z,
        t.x,
        scale * rows[1].x,
        scale * rows[1].y,
        scale * rows[1].z,
        t.y,
        scale * rows[2].x,
        scale * rows[2].y,
        scale * rows[2].z,
        t.z,
    ]
}

/// Euler degrees (fixed world axes, X → Y → Z) → rotation matrix ROWS.
///
/// `R = Rz · Ry · Rx`, matching `rotated_box_surface` in the viewer's shape
/// builder so a rotated BOX and a rotated MESH mean the same thing by the same
/// numbers.
fn euler_xyz_rows(deg: [f64; 3]) -> [[f64; 3]; 3] {
    let (sx, cx) = deg[0].to_radians().sin_cos();
    let (sy, cy) = deg[1].to_radians().sin_cos();
    let (sz, cz) = deg[2].to_radians().sin_cos();
    [
        [cz * cy, cz * sy * sx - sz * cx, cz * sy * cx + sz * sx],
        [sz * cy, sz * sy * sx + cz * cx, sz * sy * cx - cz * sx],
        [-sy, cy * sx, cy * cx],
    ]
}

/// Load one part from a `geometry.h5` artifact as a [`TriMesh`].
///
/// `part` selects by HDF5 group id (`p0000`) or by the part's `name`
/// attribute; `None` is allowed only for single-part artifacts.
///
/// `instance` places an assembly occurrence instead: an index into
/// `/instances` (`"3"`) or an occurrence path (`"as1/rod-assembly/nut"`).
/// It determines the prototype (so `part` may be `None`) and bakes the stored
/// rigid transform into the vertices.
///
/// `scale` multiplies prototype coordinates first (artifacts are cm; e.g.
/// `scale=0.1` for a file produced in mm); `rotate` is Euler degrees applied
/// about the parent frame's origin and `offset_cm` translates last:
/// `v' = R_user·(R·(scale·v) + t) + offset`.
pub fn load_trimesh(
    path: &Path,
    part: Option<&str>,
    instance: Option<&str>,
    scale: f64,
    rotate: Option<[f64; 3]>,
    offset_cm: [f64; 3],
) -> Result<TriMesh, MeshIoError> {
    let mut artifact = Artifact::open(path)?;
    let (group_id, m) = artifact.resolve(part, instance, scale, rotate, offset_cm)?;
    Ok(place(&*artifact.part(&group_id)?, &m))
}

/// One mesh to load: the arguments of [`load_trimesh`].
pub struct MeshRequest<'a> {
    pub path: PathBuf,
    pub part: Option<&'a str>,
    pub instance: Option<&'a str>,
    pub scale: f64,
    pub rotate: Option<[f64; 3]>,
    pub offset_cm: [f64; 3],
}

/// [`load_trimesh`] for a whole deck: each artifact is opened once and each
/// part read once, then the placed meshes and their search trees are built in
/// parallel. Results are in request order.
///
/// Loading 1,680 instances one by one spent 15 s re-reading the instance table
/// for each of them.
pub fn load_trimeshes(requests: &[MeshRequest]) -> Result<Vec<TriMesh>, MeshIoError> {
    use rayon::prelude::*;
    let mut artifacts: HashMap<&Path, Artifact> = HashMap::new();
    let mut placed = Vec::with_capacity(requests.len());
    for r in requests {
        let artifact = match artifacts.entry(&r.path) {
            Entry::Occupied(e) => e.into_mut(),
            Entry::Vacant(e) => e.insert(Artifact::open(&r.path)?),
        };
        let (id, m) = artifact.resolve(r.part, r.instance, r.scale, r.rotate, r.offset_cm)?;
        placed.push((artifact.part(&id)?, m));
    }
    drop(artifacts);
    Ok(placed.par_iter().map(|(part, m)| place(part, m)).collect())
}

/// The part's mesh in world coordinates, with its search trees.
fn place(part: &StoredPart, m: &[f64; 12]) -> TriMesh {
    let rows = [
        DVec3::new(m[0], m[1], m[2]),
        DVec3::new(m[4], m[5], m[6]),
        DVec3::new(m[8], m[9], m[10]),
    ];
    let trans = DVec3::new(m[3], m[7], m[11]);
    // Row-major 3x4 affine [R | t]. Triangles are not re-wound here, so a
    // transform with negative determinant (a mirror, or `scale < 0`) would
    // turn the mesh inside out for normals and winding containment.
    let vertices = part
        .vertices
        .iter()
        .map(|&p| DVec3::new(rows[0].dot(p), rows[1].dot(p), rows[2].dot(p)) + trans)
        .collect();
    TriMesh::new(vertices, part.triangles.clone()).with_containment(part.containment)
}
