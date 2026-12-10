use anyhow::{Context, Result};
use hdf5::types::VarLenUnicode;
use hdf5::File;
use std::collections::BTreeMap;
use std::path::Path;
use std::str::FromStr;

use crate::types::PhysicsBundle;

pub fn write_libraries(out_dir: &Path, bundle: &PhysicsBundle) -> Result<()> {
    std::fs::create_dir_all(out_dir)?;
    write_materials(&out_dir.join("materials.h5"), bundle)?;
    write_stopping(&out_dir.join("em_stopping.h5"), &bundle.stopping)?;
    write_photons(&out_dir.join("em_photon.h5"), &bundle.photons)?;
    write_electron_scatter(
        &out_dir.join("em_electron_scatter.h5"),
        &bundle.electron_scatter,
    )?;
    write_hadronic(
        &out_dir.join("hadronic.h5"),
        &bundle.reactions,
        &bundle.products,
        &bundle.mf6,
        &bundle.mf6_spectra,
    )?;
    write_fragmentation(&out_dir.join("fragmentation.h5"), &bundle.fragmentation)?;
    write_index(out_dir)?;
    Ok(())
}

fn varlen_strings(values: &[String]) -> Result<Vec<VarLenUnicode>> {
    values
        .iter()
        .map(|value| VarLenUnicode::from_str(value).map_err(Into::into))
        .collect()
}

fn write_materials(path: &Path, bundle: &PhysicsBundle) -> Result<()> {
    let file = File::create(path).with_context(|| format!("creating {}", path.display()))?;
    let ids: Vec<u16> = bundle.materials.iter().map(|m| m.id).collect();
    let names = varlen_strings(
        &bundle
            .materials
            .iter()
            .map(|m| m.name.clone())
            .collect::<Vec<_>>(),
    )?;
    let slugs = varlen_strings(
        &bundle
            .materials
            .iter()
            .map(|m| m.slug.clone())
            .collect::<Vec<_>>(),
    )?;
    let density: Vec<f64> = bundle.materials.iter().map(|m| m.density_g_cm3).collect();
    let atomic_mass: Vec<f64> = bundle
        .materials
        .iter()
        .map(|m| m.atomic_mass_g_mol)
        .collect();
    let effective_z: Vec<f64> = bundle.materials.iter().map(|m| m.effective_z).collect();
    file.new_dataset_builder()
        .with_data(&ids)
        .create("material_id")?;
    file.new_dataset_builder()
        .with_data(&names)
        .create("name")?;
    file.new_dataset_builder()
        .with_data(&slugs)
        .create("slug")?;
    file.new_dataset_builder()
        .with_data(&density)
        .create("density_g_cm3")?;
    file.new_dataset_builder()
        .with_data(&atomic_mass)
        .create("atomic_mass_g_mol")?;
    file.new_dataset_builder()
        .with_data(&effective_z)
        .create("effective_z")?;

    let elem_group = file.create_group("elements")?;
    let elem_material_id: Vec<u16> = bundle.elements.iter().map(|e| e.material_id).collect();
    let elem_name = varlen_strings(
        &bundle
            .elements
            .iter()
            .map(|e| e.element.clone())
            .collect::<Vec<_>>(),
    )?;
    let elem_z: Vec<u32> = bundle.elements.iter().map(|e| e.z).collect();
    let elem_w: Vec<f64> = bundle.elements.iter().map(|e| e.weight_fraction).collect();
    let elem_a: Vec<f64> = bundle.elements.iter().map(|e| e.atom_fraction).collect();
    let elem_n: Vec<f64> = bundle
        .elements
        .iter()
        .map(|e| e.atom_density_atoms_b_cm)
        .collect();
    elem_group
        .new_dataset_builder()
        .with_data(&elem_material_id)
        .create("material_id")?;
    elem_group
        .new_dataset_builder()
        .with_data(&elem_name)
        .create("element")?;
    elem_group
        .new_dataset_builder()
        .with_data(&elem_z)
        .create("z")?;
    elem_group
        .new_dataset_builder()
        .with_data(&elem_w)
        .create("weight_fraction")?;
    elem_group
        .new_dataset_builder()
        .with_data(&elem_a)
        .create("atom_fraction")?;
    elem_group
        .new_dataset_builder()
        .with_data(&elem_n)
        .create("atom_density_atoms_b_cm")?;
    Ok(())
}

fn write_stopping(path: &Path, rows: &[crate::types::StoppingRow]) -> Result<()> {
    let file = File::create(path).with_context(|| format!("creating {}", path.display()))?;
    let mut grouped: BTreeMap<(u16, String), Vec<(f64, f64)>> = BTreeMap::new();
    for row in rows {
        grouped
            .entry((row.material_id, row.particle.clone()))
            .or_default()
            .push((row.energy_mev, row.dedx_mev_cm2_g));
    }
    let group = file.create_group("curves")?;
    for ((material_id, particle), mut points) in grouped {
        points.sort_by(|a, b| a.0.total_cmp(&b.0));
        let energies: Vec<f64> = points.iter().map(|p| p.0).collect();
        let dedx: Vec<f64> = points.iter().map(|p| p.1).collect();
        let name = format!("{material_id}/{particle}");
        let curve = group.create_group(&name)?;
        curve
            .new_dataset_builder()
            .with_data(&energies)
            .create("energy_mev")?;
        curve
            .new_dataset_builder()
            .with_data(&dedx)
            .create("dedx_mev_cm2_g")?;
    }
    Ok(())
}

fn write_photons(path: &Path, rows: &[crate::types::PhotonRow]) -> Result<()> {
    let file = File::create(path).with_context(|| format!("creating {}", path.display()))?;
    let mut grouped: BTreeMap<u16, Vec<&crate::types::PhotonRow>> = BTreeMap::new();
    for row in rows {
        grouped.entry(row.material_id).or_default().push(row);
    }
    let group = file.create_group("materials")?;
    for (material_id, mut material_rows) in grouped {
        material_rows.sort_by(|a, b| a.energy_mev.total_cmp(&b.energy_mev));
        let energy: Vec<f64> = material_rows.iter().map(|r| r.energy_mev).collect();
        let pe: Vec<f64> = material_rows
            .iter()
            .map(|r| r.photoelectric_cm2_g)
            .collect();
        let compton: Vec<f64> = material_rows.iter().map(|r| r.compton_cm2_g).collect();
        let pair: Vec<f64> = material_rows.iter().map(|r| r.pair_cm2_g).collect();
        let total: Vec<f64> = material_rows.iter().map(|r| r.total_cm2_g).collect();
        let mat = group.create_group(&material_id.to_string())?;
        mat.new_dataset_builder()
            .with_data(&energy)
            .create("energy_mev")?;
        mat.new_dataset_builder()
            .with_data(&pe)
            .create("photoelectric_cm2_g")?;
        mat.new_dataset_builder()
            .with_data(&compton)
            .create("compton_cm2_g")?;
        mat.new_dataset_builder()
            .with_data(&pair)
            .create("pair_cm2_g")?;
        mat.new_dataset_builder()
            .with_data(&total)
            .create("total_cm2_g")?;
    }
    Ok(())
}

fn write_electron_scatter(path: &Path, rows: &[crate::types::ElectronScatterRow]) -> Result<()> {
    let file = File::create(path).with_context(|| format!("creating {}", path.display()))?;
    let mut grouped: BTreeMap<u16, Vec<&crate::types::ElectronScatterRow>> = BTreeMap::new();
    for row in rows {
        grouped.entry(row.material_id).or_default().push(row);
    }
    let group = file.create_group("materials")?;
    for (material_id, mut material_rows) in grouped {
        material_rows.sort_by(|a, b| a.energy_mev.total_cmp(&b.energy_mev));
        let energy: Vec<f64> = material_rows.iter().map(|r| r.energy_mev).collect();
        let transport: Vec<f64> = material_rows.iter().map(|r| r.transport_cm2_g).collect();
        let mu_bar: Vec<f64> = material_rows.iter().map(|r| r.mu_bar).collect();
        let mat = group.create_group(&material_id.to_string())?;
        mat.new_dataset_builder()
            .with_data(&energy)
            .create("energy_mev")?;
        mat.new_dataset_builder()
            .with_data(&transport)
            .create("transport_cm2_g")?;
        mat.new_dataset_builder()
            .with_data(&mu_bar)
            .create("mu_bar")?;
    }
    Ok(())
}

/// Rows per chunk for the hadronic columns; also the gzip unit.
const HADRONIC_CHUNK: usize = 1 << 16;
/// gzip level for the hadronic columns (as for the multigroup matrices: level 4
/// gets nearly all of the ratio for a fraction of level 9's time).
const HADRONIC_DEFLATE: u8 = 4;

/// One numeric column, chunked and gzip-compressed (transparent to readers).
/// An empty column is written contiguous: HDF5 rejects a zero chunk dimension.
fn write_column<T: hdf5::H5Type>(group: &hdf5::Group, name: &str, values: &[T]) -> Result<()> {
    let builder = group.new_dataset_builder();
    if values.is_empty() {
        builder.with_data(values).create(name)?;
    } else {
        builder
            .chunk(values.len().min(HADRONIC_CHUNK))
            .deflate(HADRONIC_DEFLATE)
            .with_data(values)
            .create(name)?;
    }
    Ok(())
}

/// A string column with few distinct values, dictionary-encoded: `name` holds a
/// `u32` code per row and `name_labels` the distinct strings in first-seen
/// order (`hdf5::read::read_string_column` decodes it). Stored as one
/// variable-length string per row instead, the 1.5 M rows of an 11-material
/// library put 107 MB of global-heap objects — 55% of hadronic.h5 — behind
/// ~500 distinct channel names and 7 product names.
fn write_string_column<'a>(
    group: &hdf5::Group,
    name: &str,
    values: impl Iterator<Item = &'a str>,
) -> Result<()> {
    let mut index: std::collections::HashMap<&'a str, u32> = std::collections::HashMap::new();
    let mut labels: Vec<&'a str> = Vec::new();
    let codes: Vec<u32> = values
        .map(|v| {
            *index.entry(v).or_insert_with(|| {
                labels.push(v);
                (labels.len() - 1) as u32
            })
        })
        .collect();
    write_column(group, name, &codes)?;
    let labels = varlen_strings(&labels.iter().map(|l| l.to_string()).collect::<Vec<_>>())?;
    group
        .new_dataset_builder()
        .with_data(&labels)
        .create(format!("{name}_labels").as_str())?;
    Ok(())
}

pub(crate) fn write_hadronic(
    path: &Path,
    reactions: &[crate::types::ReactionRow],
    products: &[crate::types::ProductRow],
    mf6: &[crate::types::Mf6LawRow],
    mf6_spectra: &[crate::types::Mf6SpectrumRow],
) -> Result<()> {
    let file = File::create(path).with_context(|| format!("creating {}", path.display()))?;

    let rx = file.create_group("reactions")?;
    write_string_column(
        &rx,
        "projectile",
        reactions.iter().map(|r| r.projectile.as_str()),
    )?;
    write_column(
        &rx,
        "target_id",
        &reactions.iter().map(|r| r.target_id).collect::<Vec<u16>>(),
    )?;
    write_column(
        &rx,
        "energy_mev",
        &reactions.iter().map(|r| r.energy_mev).collect::<Vec<f64>>(),
    )?;
    write_string_column(&rx, "channel", reactions.iter().map(|r| r.channel.as_str()))?;
    write_column(
        &rx,
        "sigma_barn",
        &reactions.iter().map(|r| r.sigma_barn).collect::<Vec<f64>>(),
    )?;

    let pr = file.create_group("products")?;
    write_string_column(&pr, "channel", products.iter().map(|p| p.channel.as_str()))?;
    write_string_column(&pr, "product", products.iter().map(|p| p.product.as_str()))?;
    write_column(
        &pr,
        "multiplicity",
        &products
            .iter()
            .map(|p| p.multiplicity)
            .collect::<Vec<f64>>(),
    )?;
    write_column(
        &pr,
        "energy_fraction",
        &products
            .iter()
            .map(|p| p.energy_fraction)
            .collect::<Vec<f64>>(),
    )?;

    let mf = file.create_group("mf6")?;
    write_string_column(&mf, "channel", mf6.iter().map(|m| m.channel.as_str()))?;
    write_string_column(&mf, "product", mf6.iter().map(|m| m.product.as_str()))?;
    write_column(&mf, "law", &mf6.iter().map(|m| m.law).collect::<Vec<u8>>())?;
    write_column(
        &mf,
        "energy_mev",
        &mf6.iter().map(|m| m.energy_mev).collect::<Vec<f64>>(),
    )?;
    write_column(
        &mf,
        "value",
        &mf6.iter().map(|m| m.value).collect::<Vec<f64>>(),
    )?;

    let sp = file.create_group("mf6_spectra")?;
    write_string_column(
        &sp,
        "channel",
        mf6_spectra.iter().map(|m| m.channel.as_str()),
    )?;
    write_string_column(
        &sp,
        "product",
        mf6_spectra.iter().map(|m| m.product.as_str()),
    )?;
    write_column(
        &sp,
        "incident_mev",
        &mf6_spectra
            .iter()
            .map(|m| m.incident_mev)
            .collect::<Vec<f64>>(),
    )?;
    write_column(
        &sp,
        "secondary_mev",
        &mf6_spectra
            .iter()
            .map(|m| m.secondary_mev)
            .collect::<Vec<f64>>(),
    )?;
    write_column(
        &sp,
        "density",
        &mf6_spectra.iter().map(|m| m.density).collect::<Vec<f64>>(),
    )?;
    Ok(())
}

fn write_fragmentation(path: &Path, models: &[crate::types::FragmentationModel]) -> Result<()> {
    let file = File::create(path).with_context(|| format!("creating {}", path.display()))?;
    let group = file.create_group("models")?;
    for model in models {
        let mg = group.create_group(&model.name)?;
        mg.new_dataset_builder()
            .with_data(&model.projectile_z)
            .create("projectile_z")?;
        mg.new_dataset_builder()
            .with_data(&model.projectile_a)
            .create("projectile_a")?;
        mg.new_dataset_builder()
            .with_data(&model.target_z)
            .create("target_z")?;
        mg.new_dataset_builder()
            .with_data(&model.target_a)
            .create("target_a")?;
        mg.new_dataset_builder()
            .with_data(&model.energy_per_nucleon_mev)
            .create("energy_per_nucleon_mev")?;
        mg.new_dataset_builder()
            .with_data(&model.fragment_yield)
            .create("fragment_yield")?;
        mg.new_dataset_builder()
            .with_data(&model.energy_fraction)
            .create("energy_fraction")?;
        mg.new_dataset_builder()
            .with_data(&model.fragment_z)
            .create("fragment_z")?;
        mg.new_dataset_builder()
            .with_data(&model.fragment_a)
            .create("fragment_a")?;
    }
    Ok(())
}

fn write_index(out_dir: &Path) -> Result<()> {
    let index = out_dir.join("index.toml");
    let body = r#"version = 1
format = "hdf5"

[[files]]
name = "materials"
path = "materials.h5"
role = "compendium"

[[files]]
name = "em_stopping"
path = "em_stopping.h5"
role = "electromagnetic_stopping"

[[files]]
name = "em_photon"
path = "em_photon.h5"
role = "electromagnetic_photon"

[[files]]
name = "em_electron_scatter"
path = "em_electron_scatter.h5"
role = "electron_transport_scatter"

[[files]]
name = "hadronic"
path = "hadronic.h5"
role = "hadronic"

[[files]]
name = "fragmentation"
path = "fragmentation.h5"
role = "heavy_ion_fragmentation"

[[files]]
name = "multigroup_coupled"
path = "multigroup_coupled.h5"
role = "multigroup_coupled"
"#;
    std::fs::write(index, body)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::{Mf6LawRow, Mf6SpectrumRow, ProductRow, ReactionRow};

    fn rows() -> (
        Vec<ReactionRow>,
        Vec<ProductRow>,
        Vec<Mf6LawRow>,
        Vec<Mf6SpectrumRow>,
    ) {
        // Repeated and interleaved labels, so the codes are not just 0..n.
        let rx = ["neutron", "proton", "neutron", "ion:6:12"]
            .iter()
            .zip(["n_al_el", "p_al_inel", "n_al_inel", "n_al_el"])
            .enumerate()
            .map(|(i, (p, c))| ReactionRow {
                projectile: p.to_string(),
                target_id: 182 + i as u16,
                energy_mev: 1.5 * i as f64,
                channel: c.to_string(),
                sigma_barn: 0.25 + i as f64,
            })
            .collect();
        let pr = vec![
            ProductRow {
                channel: "a".into(),
                product: "neutron".into(),
                multiplicity: 2.0,
                energy_fraction: 0.5,
            },
            ProductRow {
                channel: "b".into(),
                product: "photon".into(),
                multiplicity: 1.0,
                energy_fraction: 0.1,
            },
            ProductRow {
                channel: "a".into(),
                product: "photon".into(),
                multiplicity: 3.0,
                energy_fraction: 0.2,
            },
        ];
        let mf = vec![
            Mf6LawRow {
                channel: "a".into(),
                product: "neutron".into(),
                law: 7,
                energy_mev: 2.0,
                value: 0.3,
            },
            Mf6LawRow {
                channel: "c".into(),
                product: "neutron".into(),
                law: 1,
                energy_mev: 4.0,
                value: 0.7,
            },
        ];
        let sp = (0..5)
            .map(|i| Mf6SpectrumRow {
                channel: if i % 2 == 0 { "a" } else { "b" }.into(),
                product: if i < 3 { "neutron" } else { "proton" }.into(),
                incident_mev: i as f64,
                secondary_mev: 0.5 * i as f64,
                density: 1e-3 * i as f64,
            })
            .collect();
        (rx, pr, mf, sp)
    }

    fn assert_same(
        path: &Path,
        (rx, pr, mf, sp): &(
            Vec<ReactionRow>,
            Vec<ProductRow>,
            Vec<Mf6LawRow>,
            Vec<Mf6SpectrumRow>,
        ),
    ) {
        let (r2, p2, m2, s2) = crate::hdf5::read::read_hadronic(path).unwrap();
        // The row types derive Debug but not PartialEq; Debug prints every field.
        assert_eq!(format!("{rx:?}"), format!("{r2:?}"));
        assert_eq!(format!("{pr:?}"), format!("{p2:?}"));
        assert_eq!(format!("{mf:?}"), format!("{m2:?}"));
        assert_eq!(format!("{sp:?}"), format!("{s2:?}"));
    }

    /// Dictionary-encoded string columns round-trip row for row, and the file
    /// carries no per-row variable-length strings.
    #[test]
    fn hadronic_roundtrips_with_coded_string_columns() {
        let data = rows();
        let path = std::env::temp_dir().join(format!("srtc_hadronic_rt_{}.h5", std::process::id()));
        write_hadronic(&path, &data.0, &data.1, &data.2, &data.3).unwrap();
        {
            let f = File::open(&path).unwrap();
            let ch = f.dataset("reactions/channel").unwrap();
            assert!(ch.dtype().unwrap().is::<u32>(), "channel must be u32 codes");
            let labels: Vec<VarLenUnicode> = f
                .dataset("reactions/channel_labels")
                .unwrap()
                .read_raw()
                .unwrap();
            assert_eq!(labels.len(), 3, "n_al_el, p_al_inel, n_al_inel");
        }
        assert_same(&path, &data);
        let _ = std::fs::remove_file(&path);
    }

    /// A library written before the encoding (one string per row) still reads.
    #[test]
    fn hadronic_reads_legacy_per_row_strings() {
        let data = rows();
        let path =
            std::env::temp_dir().join(format!("srtc_hadronic_legacy_{}.h5", std::process::id()));
        write_hadronic(&path, &data.0, &data.1, &data.2, &data.3).unwrap();
        {
            // Rewrite every string column the old way: drop codes + labels, write strings.
            let f = File::open_rw(&path).unwrap();
            let (rx, pr, mf, sp) = &data;
            let cols: Vec<(&str, &str, Vec<String>)> = vec![
                (
                    "reactions",
                    "projectile",
                    rx.iter().map(|r| r.projectile.clone()).collect(),
                ),
                (
                    "reactions",
                    "channel",
                    rx.iter().map(|r| r.channel.clone()).collect(),
                ),
                (
                    "products",
                    "channel",
                    pr.iter().map(|p| p.channel.clone()).collect(),
                ),
                (
                    "products",
                    "product",
                    pr.iter().map(|p| p.product.clone()).collect(),
                ),
                (
                    "mf6",
                    "channel",
                    mf.iter().map(|m| m.channel.clone()).collect(),
                ),
                (
                    "mf6",
                    "product",
                    mf.iter().map(|m| m.product.clone()).collect(),
                ),
                (
                    "mf6_spectra",
                    "channel",
                    sp.iter().map(|m| m.channel.clone()).collect(),
                ),
                (
                    "mf6_spectra",
                    "product",
                    sp.iter().map(|m| m.product.clone()).collect(),
                ),
            ];
            for (g, name, values) in cols {
                let g = f.group(g).unwrap();
                g.unlink(name).unwrap();
                g.unlink(&format!("{name}_labels")).unwrap();
                g.new_dataset_builder()
                    .with_data(&varlen_strings(&values).unwrap())
                    .create(name)
                    .unwrap();
            }
        }
        assert_same(&path, &data);
        let _ = std::fs::remove_file(&path);
    }
}
