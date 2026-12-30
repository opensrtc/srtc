//! Optional HDF5 I/O for coupled multigroup transfer matrices.
//!
//! Follows the optional-file pattern used by `em_electron_scatter.h5`: the file
//! is written by the `BuildMultigroup` generator and is not part of the
//! required library load loop. The reader returns an empty vector when the file
//! is absent.
//!
//! Layout: per material, `materials/{id}/forward/T_coupled` stores the full
//! combined `[l, from, to]` transfer array (format ≤ 2 also stored
//! `materials/{id}/adjoint/T_coupled`; see format 3); `sigma_total`, `sigma_transport`, and the per-particle
//! group-bound vectors are stored alongside. Scalar metadata (`l_max`,
//! `n_total`) is stored as single-element datasets.
//!
//! Format versions (root attribute `format_version`; absent ⇒ 1):
//! - 1: the layout above.
//! - 2 (2026-11-28): adds `materials/{id}/annihilation_gamma` — positron
//!   annihilation photon production `2·Σ_pair` [cm²/g] per photon group, kept
//!   OUT of `T_coupled` (see [`MultigroupMatrices::annihilation_gamma`]). A
//!   format-1 file still reads: the vector comes back empty and the 3D tracker
//!   warns that pair production there emits no 0.511 MeV photons. A material
//!   carried over verbatim from a format-1 file by a merge stays empty (the
//!   dataset is written only when present), so it is never mistaken for one
//!   that was built with the term.
//! - 3 (2026-12-09): drops `materials/{id}/adjoint/T_coupled`. The builder only
//!   ever wrote the per-order transpose of the forward operator
//!   (`TransferMatrix::transpose`), so the stored copy carried no information
//!   and was half of every material's bytes (~3.5 MB of ~7 compressed — the
//!   dominant cost of shipping a broad prebuilt library). The reader rebuilds
//!   it as that transpose; a format-1/2 file with the group present still
//!   reads it as stored.
//!
//! Since 2026-12-20 a material also carries `photoelectric_binding`, the atomic
//! binding energy photoelectric absorption leaves at the site [MeV·cm²/g] per
//! photon group (see [`MultigroupMatrices::photoelectric_binding`]). Optional,
//! like `annihilation_gamma`, and no format change: a file without it reads
//! with the vector empty, and its photo-electrons carry the full photon energy.
//!
//! Schema versions (root attribute `schema_version`; absent ⇒ 1) version the
//! BLOCK layout, independently of the format: 2 adds `group_bounds_alpha` /
//! `group_bounds_he3`, 3 adds `group_bounds_deuteron` / `group_bounds_triton`
//! and the per-group `nuclear_local_mev` (see [`MultigroupMatrices`]). Older
//! schemas read with those blocks empty.

use anyhow::{Context, Result};
use hdf5::File;
use ndarray::{Array1, ArrayView3};
use std::path::Path;

use crate::types::MultigroupMatrices;

/// gzip level for the transfer matrices. 4 gets essentially all of the
/// available ratio on data this sparse (13.4x measured on Al) at a fraction of
/// level 9's CPU — and this runs inside on-demand material builds, where wall
/// time is what the user feels.
const DEFLATE_LEVEL: u8 = 4;

pub fn write_multigroup_coupled(path: &Path, matrices: &[MultigroupMatrices]) -> Result<()> {
    write_with_schema(path, matrices, crate::types::MULTIGROUP_SCHEMA_VERSION)
}

/// `schema = 1` writes the pre-helium layout (no attribute, no helium
/// datasets), `schema = 2` the pre-deuteron/triton one — only the
/// back-compatibility tests ask for either.
fn write_with_schema(path: &Path, matrices: &[MultigroupMatrices], schema: u32) -> Result<()> {
    let w = MultigroupWriter::create_with_schema(path, schema)?;
    for m in matrices {
        w.write(m)?;
    }
    Ok(())
}

/// Writes `multigroup_coupled.h5` one material at a time, so a builder can drop
/// each material's matrices as soon as they are on disk. Holding the whole set
/// in memory first cost ~260 MB per material: 20.6 GB for the 79-material
/// standard library, roughly 100 GB for all 411 compendium materials.
pub struct MultigroupWriter {
    // Field order is drop order: the group handle closes before the file.
    root: hdf5::Group,
    _file: File,
    schema: u32,
}

impl MultigroupWriter {
    /// Create (truncate) `path` with the current schema and format.
    pub fn create(path: &Path) -> Result<Self> {
        Self::create_with_schema(path, crate::types::MULTIGROUP_SCHEMA_VERSION)
    }

    fn create_with_schema(path: &Path, schema: u32) -> Result<Self> {
        if let Some(parent) = path.parent() {
            std::fs::create_dir_all(parent).ok();
        }
        let file = File::create(path).with_context(|| format!("creating {}", path.display()))?;
        // Version the layout: readers report a schema-1 file (no helium blocks)
        // instead of guessing from which datasets happen to be present.
        if schema >= 2 {
            file.new_attr::<u32>()
                .create("schema_version")?
                .write_scalar(&schema)?;
        }
        file.new_attr::<u32>()
            .create("format_version")?
            .write_scalar(&crate::types::MULTIGROUP_FORMAT_VERSION)?;
        let root = file.create_group("materials")?;
        Ok(Self {
            root,
            _file: file,
            schema,
        })
    }

    /// Copy materials `ids` from another multigroup file verbatim: HDF5 copies
    /// each group's chunks as stored, without decompressing, so carrying a
    /// material into a rebuilt library costs milliseconds and no memory.
    /// Returns the ids copied; one not in `from` is an error.
    pub fn copy_from(&self, from: &Path, ids: &[u16]) -> Result<Vec<u16>> {
        let src = File::open(from).with_context(|| format!("opening {}", from.display()))?;
        let src_root = src.group("materials")?;
        let mut copied = Vec::new();
        for &id in ids {
            let name = id.to_string();
            anyhow::ensure!(
                src_root.link_exists(&name),
                "material {id} is not in {} (asked to reuse it)",
                from.display()
            );
            src_root
                .group(&name)?
                .copy_to(&self.root, &name)
                .with_context(|| format!("copying material {id} from {}", from.display()))?;
            copied.push(id);
        }
        Ok(copied)
    }

    /// Append one material. Only the forward operator is stored (format 3);
    /// `t_adjoint` is ignored and may be empty.
    pub fn write(&self, m: &MultigroupMatrices) -> Result<()> {
        let mat = self.root.create_group(&m.material_id.to_string())?;
        write_scalar_u64(&mat, "l_max", m.l_max as u64)?;
        write_scalar_u64(&mat, "n_total", m.n_total as u64)?;

        mat.new_dataset_builder()
            .with_data(&Array1::from(m.group_bounds_e.clone()))
            .create("group_bounds_e")?;
        mat.new_dataset_builder()
            .with_data(&Array1::from(m.group_bounds_g.clone()))
            .create("group_bounds_g")?;
        mat.new_dataset_builder()
            .with_data(&Array1::from(m.group_bounds_hadron.clone()))
            .create("group_bounds_hadron")?;
        // Neutron block boundaries (empty until Phase 1b); written unconditionally
        // so new libraries are self-describing. Legacy readers ignore it; the
        // reader below back-compat-defaults it to empty when absent.
        mat.new_dataset_builder()
            .with_data(&Array1::from(m.group_bounds_neutron.clone()))
            .create("group_bounds_neutron")?;
        // Helium blocks (schema 2): ⁴He then ³He, after the neutron block.
        if self.schema >= 2 {
            mat.new_dataset_builder()
                .with_data(&Array1::from(m.group_bounds_alpha.clone()))
                .create("group_bounds_alpha")?;
            mat.new_dataset_builder()
                .with_data(&Array1::from(m.group_bounds_he3.clone()))
                .create("group_bounds_he3")?;
        }
        // Deuteron / triton blocks and the local nuclear deposit (schema 3).
        if self.schema >= 3 {
            mat.new_dataset_builder()
                .with_data(&Array1::from(m.group_bounds_deuteron.clone()))
                .create("group_bounds_deuteron")?;
            mat.new_dataset_builder()
                .with_data(&Array1::from(m.group_bounds_triton.clone()))
                .create("group_bounds_triton")?;
            if !m.nuclear_local_mev.is_empty() {
                mat.new_dataset_builder()
                    .with_data(&Array1::from(m.nuclear_local_mev.clone()))
                    .create("nuclear_local_mev")?;
            }
        }
        if !m.proton_near.is_empty() {
            mat.new_dataset_builder()
                .with_data(&Array1::from(m.proton_near.clone()))
                .create("proton_near")?;
        }
        mat.new_dataset_builder()
            .with_data(&Array1::from(m.sigma_total.clone()))
            .create("sigma_total")?;
        mat.new_dataset_builder()
            .with_data(&Array1::from(m.sigma_transport.clone()))
            .create("sigma_transport")?;
        if !m.annihilation_gamma.is_empty() {
            mat.new_dataset_builder()
                .with_data(&Array1::from(m.annihilation_gamma.clone()))
                .create("annihilation_gamma")?;
        }
        if !m.photoelectric_binding.is_empty() {
            mat.new_dataset_builder()
                .with_data(&Array1::from(m.photoelectric_binding.clone()))
                .create("photoelectric_binding")?;
        }
        if !m.fluorescence_gamma.is_empty() {
            mat.new_dataset_builder()
                .with_data(&Array1::from(m.fluorescence_gamma.clone()))
                .create("fluorescence_gamma")?;
        }
        if !m.neutron_fine_total.is_empty() {
            mat.new_dataset_builder()
                .chunk((m.neutron_fine_total.len(),))
                .deflate(DEFLATE_LEVEL)
                .with_data(&Array1::from(m.neutron_fine_total.clone()))
                .create("neutron_fine_total")?;
        }

        let shape = (m.l_max + 1, m.n_total, m.n_total);
        let fwd =
            ArrayView3::from_shape(shape, &m.t_forward[..]).context("reshaping forward matrix")?;
        // The transfer matrices are ~92.5% zeros (block-structured: most
        // (from, to) pairs are forbidden), and were stored uncompressed at
        // 11.52 MB each — 23 MB per material, so a 13-material library was
        // 300 MB and the full 411-material compendium would be ~9.5 GB.
        // Chunked deflate gets 13x on this data, which is what makes shipping a
        // broad prebuilt material set thinkable at all. HDF5 filters are
        // transparent to readers, so nothing on the read path changes.
        //
        // Chunk on the (l, from) plane: `read_multigroup_coupled` reads each
        // dataset whole, and the runtime slices rows, so whole-row chunks avoid
        // decompressing unrelated rows if a lazy reader ever wants one.
        //
        // `max(1)` on the row length guards a degenerate material with no
        // groups: HDF5 rejects a chunk dimension of zero. (This read
        // `1.min(n_total.max(1))` in the middle slot, which is a constant 1 for
        // every n_total >= 1 and so said something other than what it did.)
        let chunk = (1, 1, m.n_total.max(1));
        // Forward only (format 3): the reader derives the adjoint.
        let fwd_group = mat.create_group("forward")?;
        fwd_group
            .new_dataset_builder()
            .chunk(chunk)
            .deflate(DEFLATE_LEVEL)
            .with_data(fwd)
            .create("T_coupled")?;
        Ok(())
    }
}

pub fn read_multigroup_coupled(path: &Path) -> Result<Vec<MultigroupMatrices>> {
    read_selected(path, None, true)
}

/// As [`read_multigroup_coupled`], but only the materials in `ids` (any not in
/// the file are simply absent from the result). A run needs the handful of
/// materials its geometry uses, and each material's matrices decode to tens of
/// MB: reading all 79 of the standard library took 37 s and 6.7 GB for a
/// two-material run.
pub fn read_multigroup_coupled_only(path: &Path, ids: &[u16]) -> Result<Vec<MultigroupMatrices>> {
    read_selected(path, Some(ids), true)
}

/// Every material's id, group bounds and cross-section vectors, WITHOUT the
/// transfer matrices (`t_forward` / `t_adjoint` are empty). For the questions
/// asked of a whole library -- which materials it holds, on which mesh -- that
/// would otherwise decompress every matrix in the file to answer them.
pub fn read_multigroup_headers(path: &Path) -> Result<Vec<MultigroupMatrices>> {
    read_selected(path, None, false)
}

fn read_selected(
    path: &Path,
    ids: Option<&[u16]>,
    with_matrices: bool,
) -> Result<Vec<MultigroupMatrices>> {
    if !path.is_file() {
        return Ok(Vec::new());
    }
    let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    // Files written before the attribute existed are schema 1.
    // Probe before opening: a failed open prints the HDF5 error stack.
    let schema_version: u32 = if file
        .attr_names()
        .map(|n| n.iter().any(|a| a == "schema_version"))
        .unwrap_or(false)
    {
        file.attr("schema_version")?.read_scalar()?
    } else {
        1
    };
    if schema_version > crate::types::MULTIGROUP_SCHEMA_VERSION {
        anyhow::bail!(
            "{} has multigroup schema {schema_version}, newer than this binary reads ({}); \
             update srtc or rebuild the library with `srtc data build-multigroup`",
            path.display(),
            crate::types::MULTIGROUP_SCHEMA_VERSION
        );
    }
    let root = file.group("materials")?;
    let mut out = Vec::new();
    for name in root.member_names()? {
        let material_id: u16 = name.parse().unwrap_or(0);
        if ids.is_some_and(|ids| !ids.contains(&material_id)) {
            continue;
        }
        let mat = root.group(&name)?;
        let l_max = read_scalar_u64(&mat, "l_max")? as usize;
        let n_total = read_scalar_u64(&mat, "n_total")? as usize;
        let group_bounds_e: Vec<f64> = mat.dataset("group_bounds_e")?.read_raw()?;
        let group_bounds_g: Vec<f64> = mat.dataset("group_bounds_g")?.read_raw()?;
        let group_bounds_hadron: Vec<f64> = mat.dataset("group_bounds_hadron")?.read_raw()?;
        // Back-compat: legacy libraries have no neutron block → empty (n_n() == 0).
        let group_bounds_neutron: Vec<f64> = mat
            .dataset("group_bounds_neutron")
            .and_then(|d| d.read_raw())
            .unwrap_or_default();
        // Schema 1 has no helium blocks → empty (n_alpha() == n_he3() == 0).
        let optional = |name: &str| -> Result<Vec<f64>> {
            Ok(if mat.link_exists(name) {
                mat.dataset(name)?.read_raw()?
            } else {
                Vec::new()
            })
        };
        let group_bounds_alpha = optional("group_bounds_alpha")?;
        let group_bounds_he3 = optional("group_bounds_he3")?;
        // Schema < 3: no deuteron / triton blocks, no local nuclear deposit.
        let group_bounds_deuteron = optional("group_bounds_deuteron")?;
        let group_bounds_triton = optional("group_bounds_triton")?;
        let nuclear_local_mev = optional("nuclear_local_mev")?;
        // Absent before 2026-12-30: near-elastic reactions are left out.
        let proton_near = optional("proton_near")?;
        // Absent before 2026-12-20: the photo-electron then carries it all.
        let photoelectric_binding = optional("photoelectric_binding")?;
        // Absent before 2026-12-29: no fluorescence photons.
        let fluorescence_gamma = optional("fluorescence_gamma")?;
        // Absent before 2026-12-29: neutron flights use the group value.
        let neutron_fine_total = optional("neutron_fine_total")?;
        let sigma_total: Vec<f64> = mat.dataset("sigma_total")?.read_raw()?;
        let sigma_transport: Vec<f64> = mat.dataset("sigma_transport")?.read_raw()?;
        // Format 2: absent in a format-1 library → empty (no annihilation term).
        let annihilation_gamma: Vec<f64> = mat
            .dataset("annihilation_gamma")
            .and_then(|d| d.read_raw())
            .unwrap_or_default();

        let (t_forward, t_adjoint) = if with_matrices {
            let fwd = mat
                .group("forward")?
                .dataset("T_coupled")?
                .read::<f64, ndarray::Ix3>()?;
            // Format ≤ 2 stored the adjoint; format 3 derives it. Either way it is
            // the per-Legendre-order transpose of the forward operator.
            let adj = if mat.link_exists("adjoint") {
                mat.group("adjoint")?
                    .dataset("T_coupled")?
                    .read::<f64, ndarray::Ix3>()?
                    .into_raw_vec()
            } else {
                let mut t = fwd.clone();
                t.swap_axes(1, 2);
                t.as_standard_layout().into_owned().into_raw_vec()
            };
            (fwd.into_raw_vec(), adj)
        } else {
            (Vec::new(), Vec::new())
        };

        out.push(MultigroupMatrices {
            material_id,
            l_max,
            n_total,
            group_bounds_e,
            group_bounds_g,
            group_bounds_hadron,
            group_bounds_neutron,
            group_bounds_alpha,
            group_bounds_he3,
            group_bounds_deuteron,
            group_bounds_triton,
            schema_version,
            t_forward,
            t_adjoint,
            sigma_total,
            sigma_transport,
            annihilation_gamma,
            nuclear_local_mev,
            proton_near,
            photoelectric_binding,
            fluorescence_gamma,
            neutron_fine_total,
        });
    }
    out.sort_by_key(|m| m.material_id);
    Ok(out)
}

/// The file's `format_version` attribute (1 when absent — a pre-versioning
/// library), or `None` when the file cannot be opened.
pub fn multigroup_format_version(path: &Path) -> Option<u32> {
    let file = File::open(path).ok()?;
    Some(
        file.attr("format_version")
            .and_then(|a| a.read_scalar::<u32>())
            .unwrap_or(1),
    )
}

fn write_scalar_u64(group: &hdf5::Group, name: &str, value: u64) -> Result<()> {
    group
        .new_dataset_builder()
        .with_data(&Array1::from(vec![value]))
        .create(name)?;
    Ok(())
}

fn read_scalar_u64(group: &hdf5::Group, name: &str) -> Result<u64> {
    let raw: Vec<u64> = group.dataset(name)?.read_raw()?;
    Ok(raw.first().copied().unwrap_or(0))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::MultigroupMatrices;

    #[test]
    fn neutron_block_survives_roundtrip() {
        // Tiny coupled matrix: e:1, γ:1, proton:1, neutron:1 → n_total = 4.
        let n_total = 4;
        let m = MultigroupMatrices {
            material_id: 182,
            l_max: 0,
            n_total,
            group_bounds_e: vec![1e9, 1e8],
            group_bounds_g: vec![1e6, 1e5],
            group_bounds_hadron: vec![1e8, 1e7],
            group_bounds_neutron: vec![1e7, 1e6],
            t_forward: vec![0.0; n_total * n_total],
            t_adjoint: vec![0.0; n_total * n_total],
            sigma_total: vec![0.1; n_total],
            sigma_transport: vec![0.1; n_total],
            annihilation_gamma: vec![0.25],
            ..Default::default()
        };
        assert_eq!(m.n_n(), 1);
        assert_eq!(m.neutron_base(), 3);

        let path = std::env::temp_dir().join(format!("srtc_mg_rt_{}.h5", std::process::id()));
        write_multigroup_coupled(&path, std::slice::from_ref(&m)).unwrap();
        let back = read_multigroup_coupled(&path).unwrap();
        let _ = std::fs::remove_file(&path);

        assert_eq!(back.len(), 1);
        let r = &back[0];
        assert_eq!(r.group_bounds_neutron, m.group_bounds_neutron);
        assert_eq!(r.n_n(), 1);
        assert_eq!(r.neutron_base(), 3);
        assert_eq!(r.n_total, n_total);
        assert_eq!(r.schema_version, crate::types::MULTIGROUP_SCHEMA_VERSION);
        assert!(!r.has_helium());
        assert_eq!(r.annihilation_gamma, m.annihilation_gamma);
        assert!(r.has_annihilation());
    }

    /// Helium blocks round-trip and sit after the neutron block; a file with
    /// no `schema_version` attribute reads as schema 1 with no helium.
    #[test]
    fn helium_blocks_survive_roundtrip_and_schema1_reads_without_them() {
        let n_total = 6;
        let m = MultigroupMatrices {
            material_id: 182,
            l_max: 0,
            n_total,
            group_bounds_e: vec![1e9, 1e8],
            group_bounds_g: vec![1e6, 1e5],
            group_bounds_hadron: vec![1e8, 1e7],
            group_bounds_neutron: vec![1e7, 1e6],
            group_bounds_alpha: vec![4e8, 4e7],
            group_bounds_he3: vec![3e8, 3e7],
            t_forward: vec![0.0; n_total * n_total],
            t_adjoint: vec![0.0; n_total * n_total],
            sigma_total: vec![0.1; n_total],
            sigma_transport: vec![0.1; n_total],
            ..Default::default()
        };
        assert_eq!((m.alpha_base(), m.he3_base(), m.he3_end()), (4, 5, 6));
        let path = std::env::temp_dir().join(format!("srtc_mg_he_{}.h5", std::process::id()));
        write_multigroup_coupled(&path, std::slice::from_ref(&m)).unwrap();
        let back = read_multigroup_coupled(&path).unwrap();
        assert_eq!(back[0].group_bounds_alpha, m.group_bounds_alpha);
        assert_eq!(back[0].group_bounds_he3, m.group_bounds_he3);
        assert!(back[0].has_helium());
        assert_eq!(back[0].group_energies().len(), n_total);

        // The pre-helium layout of the same operator's first four blocks.
        let n_old = 4;
        let old_m = MultigroupMatrices {
            n_total: n_old,
            group_bounds_alpha: Vec::new(),
            group_bounds_he3: Vec::new(),
            t_forward: vec![0.0; n_old * n_old],
            t_adjoint: vec![0.0; n_old * n_old],
            sigma_total: vec![0.1; n_old],
            sigma_transport: vec![0.1; n_old],
            ..m.clone()
        };
        write_with_schema(&path, std::slice::from_ref(&old_m), 1).unwrap();
        let old = read_multigroup_coupled(&path).unwrap();
        let _ = std::fs::remove_file(&path);
        assert_eq!(old[0].schema_version, 1);
        assert!(!old[0].has_helium());
        assert_eq!(old[0].alpha_base(), old[0].neutron_end());
    }

    /// Deuteron / triton blocks and the local nuclear deposit round-trip after
    /// ³He (schema 3); a schema-2 file reads with both blocks empty.
    #[test]
    fn deuteron_triton_blocks_survive_roundtrip_and_schema2_reads_without_them() {
        let n_total = 8;
        let mut local = vec![0.0; n_total];
        local[4] = 7.5;
        let m = MultigroupMatrices {
            material_id: 182,
            l_max: 0,
            n_total,
            group_bounds_e: vec![1e9, 1e8],
            group_bounds_g: vec![1e6, 1e5],
            group_bounds_hadron: vec![1e8, 1e7],
            group_bounds_neutron: vec![1e7, 1e6],
            group_bounds_alpha: vec![4e8, 4e7],
            group_bounds_he3: vec![3e8, 3e7],
            group_bounds_deuteron: vec![2e8, 2e7],
            group_bounds_triton: vec![3e8, 3e7],
            t_forward: vec![0.0; n_total * n_total],
            t_adjoint: vec![0.0; n_total * n_total],
            sigma_total: vec![0.1; n_total],
            sigma_transport: vec![0.1; n_total],
            nuclear_local_mev: local.clone(),
            ..Default::default()
        };
        assert_eq!(
            (m.deuteron_base(), m.triton_base(), m.triton_end()),
            (6, 7, 8)
        );
        let path = std::env::temp_dir().join(format!("srtc_mg_dt_{}.h5", std::process::id()));
        write_multigroup_coupled(&path, std::slice::from_ref(&m)).unwrap();
        let back = read_multigroup_coupled(&path).unwrap();
        assert_eq!(back[0].schema_version, 3);
        assert!(back[0].has_hydrogen_ions());
        assert_eq!(back[0].group_bounds_triton, m.group_bounds_triton);
        assert_eq!(back[0].nuclear_local_mev, local);
        assert_eq!(back[0].group_energies().len(), n_total);

        // The schema-2 layout of the first six blocks.
        let old_m = MultigroupMatrices {
            n_total: 6,
            group_bounds_deuteron: Vec::new(),
            group_bounds_triton: Vec::new(),
            nuclear_local_mev: Vec::new(),
            t_forward: vec![0.0; 36],
            t_adjoint: vec![0.0; 36],
            sigma_total: vec![0.1; 6],
            sigma_transport: vec![0.1; 6],
            ..m.clone()
        };
        write_with_schema(&path, std::slice::from_ref(&old_m), 2).unwrap();
        let old = read_multigroup_coupled(&path).unwrap();
        let _ = std::fs::remove_file(&path);
        assert_eq!(old[0].schema_version, 2);
        assert!(old[0].has_helium() && !old[0].has_hydrogen_ions());
        assert_eq!(old[0].deuteron_base(), old[0].he3_end());
        assert_eq!(old[0].nuclear_local(4), 0.0);
    }

    /// Format 3 stores the forward operator only; the reader's adjoint is its
    /// exact per-order transpose. A format-≤2 file's stored adjoint is still
    /// read as stored (here deliberately NOT the transpose, to prove it).
    #[test]
    fn adjoint_is_derived_from_forward_and_legacy_stored_adjoint_still_reads() {
        let (l_max, n) = (1, 3);
        // Non-symmetric, distinct per order, so a transposed or mis-strided
        // derivation cannot pass by accident.
        let t_forward: Vec<f64> = (0..(l_max + 1) * n * n).map(|i| 1.0 + i as f64).collect();
        let mut t_adjoint = vec![0.0; t_forward.len()];
        for l in 0..=l_max {
            for a in 0..n {
                for b in 0..n {
                    t_adjoint[(l * n + a) * n + b] = t_forward[(l * n + b) * n + a];
                }
            }
        }
        let m = MultigroupMatrices {
            material_id: 13,
            l_max,
            n_total: n,
            group_bounds_e: vec![1e9, 1e8],
            group_bounds_g: vec![1e6, 1e5],
            group_bounds_hadron: vec![1e8, 1e7],
            t_forward: t_forward.clone(),
            t_adjoint: t_adjoint.clone(),
            sigma_total: vec![0.1; n],
            sigma_transport: vec![0.1; n],
            ..Default::default()
        };
        let path = std::env::temp_dir().join(format!("srtc_mg_adj_{}.h5", std::process::id()));
        write_multigroup_coupled(&path, std::slice::from_ref(&m)).unwrap();
        {
            let f = File::open(&path).unwrap();
            assert!(!f.group("materials/13").unwrap().link_exists("adjoint"));
        }
        let back = read_multigroup_coupled(&path).unwrap();
        assert_eq!(back[0].t_forward, t_forward);
        assert_eq!(back[0].t_adjoint, t_adjoint);

        // A format-2 file carries its own adjoint group: read it verbatim.
        let stored: Vec<f64> = (0..t_forward.len()).map(|i| -(i as f64)).collect();
        {
            let f = hdf5::File::open_rw(&path).unwrap();
            f.group("materials/13")
                .unwrap()
                .create_group("adjoint")
                .unwrap()
                .new_dataset_builder()
                .with_data(
                    &ndarray::Array3::from_shape_vec((l_max + 1, n, n), stored.clone()).unwrap(),
                )
                .create("T_coupled")
                .unwrap();
        }
        let legacy = read_multigroup_coupled(&path).unwrap();
        let _ = std::fs::remove_file(&path);
        assert_eq!(legacy[0].t_adjoint, stored);
    }

    /// A format-1 material (no annihilation term) round-trips as format-1: the
    /// dataset is not invented, so the runtime can still tell it apart.
    #[test]
    fn legacy_material_without_annihilation_stays_legacy() {
        let n_total = 3;
        let m = MultigroupMatrices {
            material_id: 13,
            l_max: 0,
            n_total,
            group_bounds_e: vec![1e9, 1e8],
            group_bounds_g: vec![1e6, 1e5],
            group_bounds_hadron: vec![1e8, 1e7],
            group_bounds_neutron: Vec::new(),
            t_forward: vec![0.0; n_total * n_total],
            t_adjoint: vec![0.0; n_total * n_total],
            sigma_total: vec![0.1; n_total],
            sigma_transport: vec![0.1; n_total],
            annihilation_gamma: Vec::new(),
            ..Default::default()
        };
        let path = std::env::temp_dir().join(format!("srtc_mg_legacy_{}.h5", std::process::id()));
        write_multigroup_coupled(&path, std::slice::from_ref(&m)).unwrap();
        let version = multigroup_format_version(&path);
        let back = read_multigroup_coupled(&path).unwrap();
        let _ = std::fs::remove_file(&path);
        assert_eq!(version, Some(crate::types::MULTIGROUP_FORMAT_VERSION));
        assert!(back[0].annihilation_gamma.is_empty());
        assert!(!back[0].has_annihilation());
    }
}
