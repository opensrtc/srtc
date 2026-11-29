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

fn write_hadronic(
    path: &Path,
    reactions: &[crate::types::ReactionRow],
    products: &[crate::types::ProductRow],
    mf6: &[crate::types::Mf6LawRow],
    mf6_spectra: &[crate::types::Mf6SpectrumRow],
) -> Result<()> {
    let file = File::create(path).with_context(|| format!("creating {}", path.display()))?;
    let projectile = varlen_strings(
        &reactions
            .iter()
            .map(|r| r.projectile.clone())
            .collect::<Vec<_>>(),
    )?;
    let target_id: Vec<u16> = reactions.iter().map(|r| r.target_id).collect();
    let energy: Vec<f64> = reactions.iter().map(|r| r.energy_mev).collect();
    let channel = varlen_strings(
        &reactions
            .iter()
            .map(|r| r.channel.clone())
            .collect::<Vec<_>>(),
    )?;
    let sigma: Vec<f64> = reactions.iter().map(|r| r.sigma_barn).collect();
    let rx = file.create_group("reactions")?;
    rx.new_dataset_builder()
        .with_data(&projectile)
        .create("projectile")?;
    rx.new_dataset_builder()
        .with_data(&target_id)
        .create("target_id")?;
    rx.new_dataset_builder()
        .with_data(&energy)
        .create("energy_mev")?;
    rx.new_dataset_builder()
        .with_data(&channel)
        .create("channel")?;
    rx.new_dataset_builder()
        .with_data(&sigma)
        .create("sigma_barn")?;

    let prod_channel = varlen_strings(
        &products
            .iter()
            .map(|p| p.channel.clone())
            .collect::<Vec<_>>(),
    )?;
    let prod_particle = varlen_strings(
        &products
            .iter()
            .map(|p| p.product.clone())
            .collect::<Vec<_>>(),
    )?;
    let prod_mult: Vec<f64> = products.iter().map(|p| p.multiplicity).collect();
    let prod_efrac: Vec<f64> = products.iter().map(|p| p.energy_fraction).collect();
    let pr = file.create_group("products")?;
    pr.new_dataset_builder()
        .with_data(&prod_channel)
        .create("channel")?;
    pr.new_dataset_builder()
        .with_data(&prod_particle)
        .create("product")?;
    pr.new_dataset_builder()
        .with_data(&prod_mult)
        .create("multiplicity")?;
    pr.new_dataset_builder()
        .with_data(&prod_efrac)
        .create("energy_fraction")?;

    let mf6_channel = varlen_strings(&mf6.iter().map(|m| m.channel.clone()).collect::<Vec<_>>())?;
    let mf6_product = varlen_strings(&mf6.iter().map(|m| m.product.clone()).collect::<Vec<_>>())?;
    let mf6_law: Vec<u8> = mf6.iter().map(|m| m.law).collect();
    let mf6_energy: Vec<f64> = mf6.iter().map(|m| m.energy_mev).collect();
    let mf6_value: Vec<f64> = mf6.iter().map(|m| m.value).collect();
    let mf = file.create_group("mf6")?;
    mf.new_dataset_builder()
        .with_data(&mf6_channel)
        .create("channel")?;
    mf.new_dataset_builder()
        .with_data(&mf6_product)
        .create("product")?;
    mf.new_dataset_builder().with_data(&mf6_law).create("law")?;
    mf.new_dataset_builder()
        .with_data(&mf6_energy)
        .create("energy_mev")?;
    mf.new_dataset_builder()
        .with_data(&mf6_value)
        .create("value")?;

    let sp_channel = varlen_strings(
        &mf6_spectra
            .iter()
            .map(|m| m.channel.clone())
            .collect::<Vec<_>>(),
    )?;
    let sp_product = varlen_strings(
        &mf6_spectra
            .iter()
            .map(|m| m.product.clone())
            .collect::<Vec<_>>(),
    )?;
    let sp_incident: Vec<f64> = mf6_spectra.iter().map(|m| m.incident_mev).collect();
    let sp_secondary: Vec<f64> = mf6_spectra.iter().map(|m| m.secondary_mev).collect();
    let sp_density: Vec<f64> = mf6_spectra.iter().map(|m| m.density).collect();
    let sp = file.create_group("mf6_spectra")?;
    sp.new_dataset_builder()
        .with_data(&sp_channel)
        .create("channel")?;
    sp.new_dataset_builder()
        .with_data(&sp_product)
        .create("product")?;
    sp.new_dataset_builder()
        .with_data(&sp_incident)
        .create("incident_mev")?;
    sp.new_dataset_builder()
        .with_data(&sp_secondary)
        .create("secondary_mev")?;
    sp.new_dataset_builder()
        .with_data(&sp_density)
        .create("density")?;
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
