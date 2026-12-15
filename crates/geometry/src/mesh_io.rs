//! Loader for `srtc-cad` `geometry.h5` mesh artifacts (schema v1, lengths cm).
//! Feature-gated (`mesh_hdf5`) so the base crate stays hdf5-free.

use std::path::Path;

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

/// Resolve an `/instances` selector (index or occurrence path) into
/// `(prototype index, row-major 3x4 transform)`.
fn find_instance(
    file: &hdf5::File,
    path: &Path,
    selector: &str,
) -> Result<(usize, [f64; 12]), MeshIoError> {
    let err = h5err(path);
    let not_found = |hint: String| MeshIoError::InstanceNotFound {
        wanted: selector.to_string(),
        path: path.display().to_string(),
        hint,
    };
    if !file.link_exists("instances") {
        return Err(not_found(
            "artifact has no /instances (single-part import?)".into(),
        ));
    }
    let gi = file.group("instances").map_err(&err)?;
    let protos: Vec<u32> = gi
        .dataset("prototype")
        .and_then(|d| d.read_raw())
        .map_err(&err)?;
    let transforms: Array2<f64> = gi
        .dataset("transform")
        .and_then(|d| d.read())
        .map_err(&err)?;
    let paths: Vec<hdf5::types::VarLenUnicode> = gi
        .dataset("path")
        .and_then(|d| d.read_raw())
        .map_err(&err)?;

    let index = match selector.parse::<usize>() {
        Ok(k) => k,
        Err(_) => paths
            .iter()
            .position(|p| p.as_str() == selector)
            .ok_or_else(|| {
                not_found(format!(
                    "no such occurrence path; {} instance(s), e.g. '{}'",
                    paths.len(),
                    paths.first().map(|p| p.as_str()).unwrap_or("")
                ))
            })?,
    };
    if index >= protos.len() {
        return Err(not_found(format!(
            "index out of range (0..{})",
            protos.len()
        )));
    }
    let mut m = [0.0f64; 12];
    for (k, v) in transforms.row(index).iter().enumerate() {
        m[k] = *v;
    }
    Ok((protos[index] as usize, m))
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
    let err = h5err(path);
    let file = hdf5::File::open(path).map_err(&err)?;
    check_schema(&file, path)?;
    resolve_selection_in(&file, path, part, instance, scale, rotate, offset_cm)
}

/// Selection resolution on an open artifact: `(group_id, world-from-part 3×4)`.
fn resolve_selection_in(
    file: &hdf5::File,
    path: &Path,
    part: Option<&str>,
    instance: Option<&str>,
    scale: f64,
    rotate: Option<[f64; 3]>,
    offset_cm: [f64; 3],
) -> Result<(String, [f64; 12]), MeshIoError> {
    let err = h5err(path);
    // Assembly instance selection: resolve the prototype index + transform.
    let placed = match instance {
        Some(sel) => Some(find_instance(file, path, sel)?),
        None => None,
    };

    let root = file.group("parts").map_err(&err)?;
    let mut ids = root.member_names().map_err(&err)?;
    ids.sort();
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
                    available: describe(&ids),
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
                available: describe(&ids),
            })?,
        (None, None) => {
            if ids.len() != 1 {
                return Err(MeshIoError::Ambiguous {
                    path: path.display().to_string(),
                    count: ids.len(),
                    available: describe(&ids),
                });
            }
            ids[0].clone()
        }
    };

    // v' = R_user·(R_inst·(scale·v) + t_inst) + offset
    //      (R_inst = I, t_inst = 0 for plain parts; R_user = I without `rotate`),
    // folded into one row-major 3×4. R_user is applied about the parent frame's
    // origin and before the translation, so (rotate, offset) is a plain rigid
    // placement — the same form as one level of a CAD assembly chain.
    let (rot, trans) = placed
        .map(|(_, m)| {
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
    let m = [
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
    ];
    Ok((group_id, m))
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
    let err = h5err(path);
    let file = hdf5::File::open(path).map_err(&err)?;
    check_schema(&file, path)?;
    let (group_id, m) =
        resolve_selection_in(&file, path, part, instance, scale, rotate, offset_cm)?;
    let root = file.group("parts").map_err(&err)?;

    let g = root.group(&group_id).map_err(&err)?;
    let v: Array2<f64> = g.dataset("vertices").and_then(|d| d.read()).map_err(&err)?;
    let t: Array2<u32> = g
        .dataset("triangles")
        .and_then(|d| d.read())
        .map_err(&err)?;
    if v.nrows() == 0 || t.nrows() == 0 {
        return Err(MeshIoError::EmptyPart {
            part: group_id,
            path: path.display().to_string(),
        });
    }

    let rows = [
        DVec3::new(m[0], m[1], m[2]),
        DVec3::new(m[4], m[5], m[6]),
        DVec3::new(m[8], m[9], m[10]),
    ];
    let trans = DVec3::new(m[3], m[7], m[11]);
    // Row-major 3x4 affine [R | t]. Triangles are not re-wound here, so a
    // transform with negative determinant (a mirror, or `scale < 0`) would
    // turn the mesh inside out for normals and winding containment.
    let vertices: Vec<DVec3> = v
        .rows()
        .into_iter()
        .map(|r| {
            let p = DVec3::new(r[0], r[1], r[2]);
            DVec3::new(rows[0].dot(p), rows[1].dot(p), rows[2].dot(p)) + trans
        })
        .collect();
    let triangles: Vec<[u32; 3]> = t.rows().into_iter().map(|r| [r[0], r[1], r[2]]).collect();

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
    Ok(TriMesh::new(vertices, triangles).with_containment(containment))
}
