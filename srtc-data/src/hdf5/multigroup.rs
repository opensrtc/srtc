//! Optional HDF5 I/O for coupled multigroup transfer matrices.
//!
//! Follows the optional-file pattern used by `em_electron_scatter.h5`: the file
//! is written by the `BuildMultigroup` generator and is not part of the
//! required library load loop. The reader returns an empty vector when the file
//! is absent.
//!
//! Layout: per material, `materials/{id}/forward/T_coupled` and
//! `materials/{id}/adjoint/T_coupled` store the full combined `[l, from, to]`
//! transfer arrays; `sigma_total`, `sigma_transport`, and the per-particle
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
//!
//! Schema versions (root attribute `schema_version`; absent ⇒ 1) version the
//! BLOCK layout, independently of the format: 2 adds `group_bounds_alpha` /
//! `group_bounds_he3`, 3 adds `group_bounds_deuteron` / `group_bounds_triton`
//! and the per-group `nuclear_local_mev` (see [`MultigroupMatrices`]). Older
//! schemas read with those blocks empty.

use anyhow::{Context, Result};
use hdf5::File;
use ndarray::{Array1, Array3};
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
    for m in matrices {
        let mat = root.create_group(&m.material_id.to_string())?;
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
        if schema >= 2 {
            mat.new_dataset_builder()
                .with_data(&Array1::from(m.group_bounds_alpha.clone()))
                .create("group_bounds_alpha")?;
            mat.new_dataset_builder()
                .with_data(&Array1::from(m.group_bounds_he3.clone()))
                .create("group_bounds_he3")?;
        }
        // Deuteron / triton blocks and the local nuclear deposit (schema 3).
        if schema >= 3 {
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

        let shape = (m.l_max + 1, m.n_total, m.n_total);
        let fwd = Array3::from_shape_vec(shape, m.t_forward.clone())
            .context("reshaping forward matrix")?;
        let adj = Array3::from_shape_vec(shape, m.t_adjoint.clone())
            .context("reshaping adjoint matrix")?;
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
        let fwd_group = mat.create_group("forward")?;
        fwd_group
            .new_dataset_builder()
            .chunk(chunk)
            .deflate(DEFLATE_LEVEL)
            .with_data(&fwd)
            .create("T_coupled")?;
        let adj_group = mat.create_group("adjoint")?;
        adj_group
            .new_dataset_builder()
            .chunk(chunk)
            .deflate(DEFLATE_LEVEL)
            .with_data(&adj)
            .create("T_coupled")?;
    }
    Ok(())
}

pub fn read_multigroup_coupled(path: &Path) -> Result<Vec<MultigroupMatrices>> {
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
        let sigma_total: Vec<f64> = mat.dataset("sigma_total")?.read_raw()?;
        let sigma_transport: Vec<f64> = mat.dataset("sigma_transport")?.read_raw()?;
        // Format 2: absent in a format-1 library → empty (no annihilation term).
        let annihilation_gamma: Vec<f64> = mat
            .dataset("annihilation_gamma")
            .and_then(|d| d.read_raw())
            .unwrap_or_default();

        let fwd = mat
            .group("forward")?
            .dataset("T_coupled")?
            .read::<f64, ndarray::Ix3>()?;
        let adj = mat
            .group("adjoint")?
            .dataset("T_coupled")?
            .read::<f64, ndarray::Ix3>()?;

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
            t_forward: fwd.into_raw_vec(),
            t_adjoint: adj.into_raw_vec(),
            sigma_total,
            sigma_transport,
            annihilation_gamma,
            nuclear_local_mev,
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
