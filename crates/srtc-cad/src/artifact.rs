//! `geometry.h5` mesh artifact writer/reader (schema v2).
//!
//! Layout (all lengths cm):
//! ```text
//! /                 attrs: schema, schema_version, units, source_file,
//! /                        source_sha256, occt_version, srtc_cad_version,
//! /                        created_unix
//! /parts/p0000      attrs: name, outcome, watertight, volume_cm3, area_cm2,
//! /                        bbox_min[3], bbox_max[3]
//! /parts/p0000/vertices   (N, 3) f64
//! /parts/p0000/triangles  (M, 3) u32
//! /instances/prototype    (K,) u32     — index into sorted part group ids
//! /instances/transform    (K, 12) f64  — row-major 3x4, translations cm
//! /instances/path         (K,) vlen str — occurrence path
//! /instances/level_count      (K,) u32       — chain levels per instance (v3)
//! /instances/level_transform  (L, 12) f64    — per-level 3x4, parent frame (v3)
//! /instances/level_name       (L,) vlen str  — per-level node name (v3)
//! ```
//!
//! `/instances` is written only for assemblies (schema v1 files simply lack
//! it); readers of `/parts` are agnostic to the version bump.
//!
//! v3 adds the per-level chain. `transform` is the composition of an instance's
//! levels and stays authoritative, so v1/v2 artifacts keep loading unchanged and
//! simply report an empty chain — the `schema` ATTR is deliberately untouched,
//! since `geometry::mesh_io` compares it for equality and any change there would
//! reject every previously imported file. The chain is what lets the viewer show
//! and edit a part's placement per sub-assembly instead of as one opaque matrix.

use std::path::Path;
use std::str::FromStr;

use anyhow::{anyhow, Context, Result};
use hdf5::types::VarLenUnicode;
use ndarray::{arr1, Array2};

use crate::mesh::IndexedMesh;
use crate::report::PartReport;

pub const SCHEMA: &str = "srtc-cad-geometry";
pub const SCHEMA_VERSION: u32 = 3;

pub struct ArtifactMeta<'a> {
    pub source_file: &'a str,
    pub source_sha256: &'a str,
    pub occt_version: &'a str,
    pub created_unix: u64,
}

fn write_str_attr(loc: &hdf5::Location, name: &str, value: &str) -> Result<()> {
    let v = VarLenUnicode::from_str(value).map_err(|e| anyhow!("attr {name}: {e}"))?;
    loc.new_attr::<VarLenUnicode>()
        .create(name)?
        .write_scalar(&v)?;
    Ok(())
}

/// One placed occurrence for `/instances`.
#[derive(Clone)]
pub struct InstanceRecord {
    pub path: String,
    /// Index into `parts` as passed to [`write_geometry_h5`].
    pub prototype: u32,
    /// Row-major 3x4, translations cm. The composition of `chain`.
    pub transform: [f64; 12],
    /// Assembly chain, root first: `(node name, row-major 3x4 in the PARENT's
    /// frame)`. Empty when read from a v1/v2 artifact, which composed it away.
    pub chain: Vec<(String, [f64; 12])>,
}

pub fn write_geometry_h5(
    path: &Path,
    meta: &ArtifactMeta,
    parts: &[(&PartReport, &IndexedMesh)],
    instances: &[InstanceRecord],
) -> Result<()> {
    let file = hdf5::File::create(path).with_context(|| format!("creating {}", path.display()))?;

    write_str_attr(&file, "schema", SCHEMA)?;
    file.new_attr::<u32>()
        .create("schema_version")?
        .write_scalar(&SCHEMA_VERSION)?;
    write_str_attr(&file, "units", "cm")?;
    write_str_attr(&file, "source_file", meta.source_file)?;
    write_str_attr(&file, "source_sha256", meta.source_sha256)?;
    write_str_attr(&file, "occt_version", meta.occt_version)?;
    write_str_attr(&file, "srtc_cad_version", env!("CARGO_PKG_VERSION"))?;
    file.new_attr::<u64>()
        .create("created_unix")?
        .write_scalar(&meta.created_unix)?;

    let root = file.create_group("parts")?;
    for (report, mesh) in parts {
        let g = root.create_group(&report.id)?;
        write_str_attr(&g, "name", &report.name)?;
        write_str_attr(&g, "outcome", report.outcome.as_str())?;
        g.new_attr::<u8>()
            .create("watertight")?
            .write_scalar(&u8::from(report.mesh.watertight))?;
        g.new_attr::<f64>()
            .create("volume_cm3")?
            .write_scalar(&report.mesh.volume_cm3)?;
        g.new_attr::<f64>()
            .create("area_cm2")?
            .write_scalar(&report.mesh.area_cm2)?;
        g.new_attr::<f64>()
            .shape(3)
            .create("bbox_min")?
            .write(&arr1(&report.mesh.bbox_min))?;
        g.new_attr::<f64>()
            .shape(3)
            .create("bbox_max")?
            .write(&arr1(&report.mesh.bbox_max))?;

        let n = mesh.vertices.len();
        let flat_v: Vec<f64> = mesh.vertices.iter().flatten().copied().collect();
        g.new_dataset_builder()
            .with_data(&Array2::from_shape_vec((n, 3), flat_v)?)
            .create("vertices")?;
        let m = mesh.triangles.len();
        let flat_t: Vec<u32> = mesh.triangles.iter().flatten().copied().collect();
        g.new_dataset_builder()
            .with_data(&Array2::from_shape_vec((m, 3), flat_t)?)
            .create("triangles")?;
    }

    if !instances.is_empty() {
        let gi = file.create_group("instances")?;
        let protos: Vec<u32> = instances.iter().map(|i| i.prototype).collect();
        gi.new_dataset_builder()
            .with_data(&ndarray::arr1(&protos))
            .create("prototype")?;
        let flat_t: Vec<f64> = instances.iter().flat_map(|i| i.transform).collect();
        gi.new_dataset_builder()
            .with_data(&Array2::from_shape_vec((instances.len(), 12), flat_t)?)
            .create("transform")?;
        let paths: Vec<VarLenUnicode> = instances
            .iter()
            .map(|i| VarLenUnicode::from_str(&i.path).map_err(|e| anyhow!("path: {e}")))
            .collect::<Result<_>>()?;
        gi.new_dataset_builder()
            .with_data(&ndarray::arr1(&paths))
            .create("path")?;

        // Per-level chain, stored ragged: counts per instance plus one flat run of
        // levels in instance order. Skipped entirely when no instance carries a
        // chain, so a v3 writer producing chain-less records still yields a file
        // indistinguishable from v2.
        let total: usize = instances.iter().map(|i| i.chain.len()).sum();
        if total > 0 {
            let counts: Vec<u32> = instances.iter().map(|i| i.chain.len() as u32).collect();
            gi.new_dataset_builder()
                .with_data(&ndarray::arr1(&counts))
                .create("level_count")?;
            let flat_l: Vec<f64> = instances
                .iter()
                .flat_map(|i| i.chain.iter().flat_map(|(_, t)| *t))
                .collect();
            gi.new_dataset_builder()
                .with_data(&Array2::from_shape_vec((total, 12), flat_l)?)
                .create("level_transform")?;
            let names: Vec<VarLenUnicode> = instances
                .iter()
                .flat_map(|i| i.chain.iter().map(|(n, _)| n.as_str()))
                .map(|n| VarLenUnicode::from_str(n).map_err(|e| anyhow!("level name: {e}")))
                .collect::<Result<_>>()?;
            gi.new_dataset_builder()
                .with_data(&ndarray::arr1(&names))
                .create("level_name")?;
        }
    }
    Ok(())
}

/// Read `/instances` back (empty for single-part artifacts).
pub fn read_instances(path: &Path) -> Result<Vec<InstanceRecord>> {
    let file = hdf5::File::open(path).with_context(|| format!("opening {}", path.display()))?;
    if !file.link_exists("instances") {
        return Ok(Vec::new());
    }
    let gi = file.group("instances")?;
    let protos: Vec<u32> = gi.dataset("prototype")?.read_raw()?;
    let transforms: Array2<f64> = gi.dataset("transform")?.read()?;
    let paths: Vec<VarLenUnicode> = gi.dataset("path")?.read_raw()?;

    // v3 chain, absent in v1/v2 files. Read as a flat run plus per-instance counts;
    // a truncated or inconsistent run is treated as no chain at all rather than
    // mis-sliced, since a wrongly-attributed level would silently misplace parts.
    let chains: Vec<Vec<(String, [f64; 12])>> = (|| {
        if !gi.link_exists("level_count") {
            return None;
        }
        let counts: Vec<u32> = gi.dataset("level_count").ok()?.read_raw().ok()?;
        let levels: Array2<f64> = gi.dataset("level_transform").ok()?.read().ok()?;
        let names: Vec<VarLenUnicode> = gi.dataset("level_name").ok()?.read_raw().ok()?;
        let total: usize = counts.iter().map(|&c| c as usize).sum();
        if counts.len() != protos.len() || levels.nrows() != total || names.len() != total {
            return None;
        }
        let mut out = Vec::with_capacity(counts.len());
        let mut at = 0usize;
        for &c in &counts {
            let mut chain = Vec::with_capacity(c as usize);
            for _ in 0..c {
                let mut t = [0.0; 12];
                for (k, v) in levels.row(at).iter().enumerate() {
                    t[k] = *v;
                }
                chain.push((names[at].as_str().to_owned(), t));
                at += 1;
            }
            out.push(chain);
        }
        Some(out)
    })()
    .unwrap_or_else(|| vec![Vec::new(); protos.len()]);

    Ok(protos
        .into_iter()
        .zip(transforms.rows())
        .zip(paths)
        .zip(chains)
        .map(|(((prototype, t), p), chain)| {
            let mut transform = [0.0; 12];
            for (k, v) in t.iter().enumerate() {
                transform[k] = *v;
            }
            InstanceRecord {
                path: p.as_str().to_owned(),
                prototype,
                transform,
                chain,
            }
        })
        .collect())
}

/// Minimal reader (used by tests and, later, the Phase-2 geometry loader):
/// returns `(group_id, name, mesh)` sorted by group id.
pub fn read_geometry_h5(path: &Path) -> Result<Vec<(String, String, IndexedMesh)>> {
    let file = hdf5::File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let schema: VarLenUnicode = file.attr("schema")?.read_scalar()?;
    if schema.as_str() != SCHEMA {
        return Err(anyhow!("not a {SCHEMA} file: {}", path.display()));
    }
    let root = file.group("parts")?;
    let mut ids = root.member_names()?;
    ids.sort();
    let mut out = Vec::with_capacity(ids.len());
    for id in ids {
        let g = root.group(&id)?;
        let name: VarLenUnicode = g.attr("name")?.read_scalar()?;
        let v: Array2<f64> = g.dataset("vertices")?.read()?;
        let t: Array2<u32> = g.dataset("triangles")?.read()?;
        let vertices = v.rows().into_iter().map(|r| [r[0], r[1], r[2]]).collect();
        let triangles = t.rows().into_iter().map(|r| [r[0], r[1], r[2]]).collect();
        out.push((
            id,
            name.as_str().to_owned(),
            IndexedMesh {
                vertices,
                triangles,
            },
        ));
    }
    Ok(out)
}
