use anyhow::{bail, Context, Result};
use hdf5::types::VarLenUnicode;
use hdf5::File;
use std::path::Path;

use crate::types::{
    CompendiumMaterial, ElectronScatterRow, ElementFraction, FragmentationModel, Mf6LawRow,
    Mf6SpectrumRow, PhotonRow, PhysicsBundle, ProductRow, ReactionRow, StoppingRow,
};

/// Load ONLY the stopping-power library (`em_stopping.h5`).
///
/// [`load_libraries`] reads the whole set — 67 MB for jendl-5, most of it
/// `hadronic.h5` and its MF6 product spectra — and parses all of it. Callers that
/// need nothing but dE/dx (LET evaluation, which is stopping power and nothing
/// else) pay ~25× the I/O and far more CPU than they need for it, and on a
/// container volume that is the difference between an instant answer and a wait
/// long enough to look like a hang.
pub fn load_stopping_library(dir: &Path) -> Result<Vec<StoppingRow>> {
    let stopping_path = dir.join("em_stopping.h5");
    if !stopping_path.is_file() {
        bail!(
            "missing physics library {} (run `cargo build` or set SRTC_SKIP_DATA_BUILD after building data)",
            stopping_path.display()
        );
    }
    read_stopping(&stopping_path)
}

pub fn load_libraries(dir: &Path) -> Result<PhysicsBundle> {
    let materials_path = dir.join("materials.h5");
    let stopping_path = dir.join("em_stopping.h5");
    let photon_path = dir.join("em_photon.h5");
    let hadronic_path = dir.join("hadronic.h5");
    let frag_path = dir.join("fragmentation.h5");
    for path in [
        &materials_path,
        &stopping_path,
        &photon_path,
        &hadronic_path,
        &frag_path,
    ] {
        if !path.is_file() {
            bail!(
                "missing physics library {} (run `cargo build` or set SRTC_SKIP_DATA_BUILD after building data)",
                path.display()
            );
        }
    }

    let (materials, elements) = read_materials(&materials_path)?;
    let stopping = read_stopping(&stopping_path)?;
    let photons = read_photons(&photon_path)?;
    // Optional: older libraries predate the electron transport-scatter table.
    let electron_scatter = read_electron_scatter(&dir.join("em_electron_scatter.h5"))?;
    let (reactions, products, mf6, mf6_spectra) = read_hadronic(&hadronic_path)?;
    let fragmentation = read_fragmentation(&frag_path)?;
    Ok(PhysicsBundle {
        materials,
        elements,
        stopping,
        photons,
        electron_scatter,
        reactions,
        products,
        mf6,
        mf6_spectra,
        fragmentation,
    })
}

/// A string column as `hdf5::write` stores it: dictionary-encoded (`name` =
/// `u32` codes, `name_labels` = the distinct strings) since 2026-12-09, or one
/// variable-length string per row in a library built before.
fn read_string_column(group: &hdf5::Group, name: &str) -> Result<Vec<String>> {
    let labels_name = format!("{name}_labels");
    if !group.link_exists(&labels_name) {
        return read_strings(&group.dataset(name)?);
    }
    let labels = read_strings(&group.dataset(&labels_name)?)?;
    let codes: Vec<u32> = group.dataset(name)?.read_raw()?;
    codes
        .iter()
        .map(|&c| {
            labels
                .get(c as usize)
                .cloned()
                .with_context(|| format!("{name}: code {c} outside its {} labels", labels.len()))
        })
        .collect()
}

fn read_strings(dataset: &hdf5::Dataset) -> Result<Vec<String>> {
    let raw: Vec<VarLenUnicode> = dataset.read_raw()?;
    Ok(raw
        .into_iter()
        .map(|value| value.as_str().to_string())
        .collect())
}

fn read_materials(path: &Path) -> Result<(Vec<CompendiumMaterial>, Vec<ElementFraction>)> {
    let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let ids: Vec<u16> = file.dataset("material_id")?.read_raw()?;
    let names = read_strings(&file.dataset("name")?)?;
    let slugs = read_strings(&file.dataset("slug")?)?;
    let density: Vec<f64> = file.dataset("density_g_cm3")?.read_raw()?;
    let atomic_mass: Vec<f64> = file.dataset("atomic_mass_g_mol")?.read_raw()?;
    let effective_z: Vec<f64> = file.dataset("effective_z")?.read_raw()?;
    let mut materials = Vec::with_capacity(ids.len());
    for i in 0..ids.len() {
        materials.push(CompendiumMaterial {
            id: ids[i],
            name: names[i].clone(),
            slug: slugs[i].clone(),
            density_g_cm3: density[i],
            atomic_mass_g_mol: atomic_mass[i],
            effective_z: effective_z[i],
            aliases: String::new(),
        });
    }
    let elem_group = file.group("elements")?;
    let elem_material_id: Vec<u16> = elem_group.dataset("material_id")?.read_raw()?;
    let elem_name = read_strings(&elem_group.dataset("element")?)?;
    let elem_z: Vec<u32> = elem_group.dataset("z")?.read_raw()?;
    let elem_w: Vec<f64> = elem_group.dataset("weight_fraction")?.read_raw()?;
    let elem_a: Vec<f64> = elem_group.dataset("atom_fraction")?.read_raw()?;
    let elem_n: Vec<f64> = elem_group.dataset("atom_density_atoms_b_cm")?.read_raw()?;
    let mut elements = Vec::with_capacity(elem_material_id.len());
    for i in 0..elem_material_id.len() {
        elements.push(ElementFraction {
            material_id: elem_material_id[i],
            element: elem_name[i].clone(),
            z: elem_z[i],
            weight_fraction: elem_w[i],
            atom_fraction: elem_a[i],
            atom_density_atoms_b_cm: elem_n[i],
        });
    }
    Ok((materials, elements))
}

fn read_stopping(path: &Path) -> Result<Vec<StoppingRow>> {
    let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let curves = file.group("curves")?;
    let mut rows = Vec::new();
    for material_name in curves.member_names()? {
        let material_id: u16 = material_name.parse()?;
        let material_group = curves.group(&material_name)?;
        for particle in material_group.member_names()? {
            let group = material_group.group(&particle)?;
            let energies: Vec<f64> = group.dataset("energy_mev")?.read_raw()?;
            let dedx: Vec<f64> = group.dataset("dedx_mev_cm2_g")?.read_raw()?;
            for (energy_mev, dedx_mev_cm2_g) in energies.into_iter().zip(dedx) {
                rows.push(StoppingRow {
                    material_id,
                    particle: particle.to_string(),
                    energy_mev,
                    dedx_mev_cm2_g,
                });
            }
        }
    }
    Ok(rows)
}

fn read_photons(path: &Path) -> Result<Vec<PhotonRow>> {
    let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let materials = file.group("materials")?;
    let mut rows = Vec::new();
    for name in materials.member_names()? {
        let material_id: u16 = name.parse()?;
        let group = materials.group(&name)?;
        let energy: Vec<f64> = group.dataset("energy_mev")?.read_raw()?;
        let pe: Vec<f64> = group.dataset("photoelectric_cm2_g")?.read_raw()?;
        let compton: Vec<f64> = group.dataset("compton_cm2_g")?.read_raw()?;
        let pair: Vec<f64> = group.dataset("pair_cm2_g")?.read_raw()?;
        let total: Vec<f64> = group.dataset("total_cm2_g")?.read_raw()?;
        for i in 0..energy.len() {
            rows.push(PhotonRow {
                material_id,
                energy_mev: energy[i],
                photoelectric_cm2_g: pe[i],
                compton_cm2_g: compton[i],
                pair_cm2_g: pair[i],
                total_cm2_g: total[i],
            });
        }
    }
    Ok(rows)
}

fn read_electron_scatter(path: &Path) -> Result<Vec<ElectronScatterRow>> {
    if !path.is_file() {
        return Ok(Vec::new());
    }
    let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let materials = file.group("materials")?;
    let mut rows = Vec::new();
    for name in materials.member_names()? {
        let material_id: u16 = name.parse()?;
        let group = materials.group(&name)?;
        let energy: Vec<f64> = group.dataset("energy_mev")?.read_raw()?;
        let transport: Vec<f64> = group.dataset("transport_cm2_g")?.read_raw()?;
        let mu_bar: Vec<f64> = group.dataset("mu_bar")?.read_raw()?;
        for i in 0..energy.len() {
            rows.push(ElectronScatterRow {
                material_id,
                energy_mev: energy[i],
                transport_cm2_g: transport[i],
                mu_bar: mu_bar[i],
            });
        }
    }
    Ok(rows)
}

#[allow(clippy::type_complexity)]
pub(crate) fn read_hadronic(
    path: &Path,
) -> Result<(
    Vec<ReactionRow>,
    Vec<ProductRow>,
    Vec<Mf6LawRow>,
    Vec<Mf6SpectrumRow>,
)> {
    let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let rx = file.group("reactions")?;
    let projectile = read_string_column(&rx, "projectile")?;
    let target_id: Vec<u16> = rx.dataset("target_id")?.read_raw()?;
    let energy: Vec<f64> = rx.dataset("energy_mev")?.read_raw()?;
    let channel = read_string_column(&rx, "channel")?;
    let sigma: Vec<f64> = rx.dataset("sigma_barn")?.read_raw()?;
    let mut reactions = Vec::with_capacity(projectile.len());
    for i in 0..projectile.len() {
        reactions.push(ReactionRow {
            projectile: projectile[i].clone(),
            target_id: target_id[i],
            energy_mev: energy[i],
            channel: channel[i].clone(),
            sigma_barn: sigma[i],
        });
    }

    let pr = file.group("products")?;
    let prod_channel = read_string_column(&pr, "channel")?;
    let prod_particle = read_string_column(&pr, "product")?;
    let prod_mult: Vec<f64> = pr.dataset("multiplicity")?.read_raw()?;
    let prod_efrac: Vec<f64> = pr.dataset("energy_fraction")?.read_raw()?;
    let mut products = Vec::with_capacity(prod_channel.len());
    for i in 0..prod_channel.len() {
        products.push(ProductRow {
            channel: prod_channel[i].clone(),
            product: prod_particle[i].clone(),
            multiplicity: prod_mult[i],
            energy_fraction: prod_efrac[i],
        });
    }

    let mf = file.group("mf6")?;
    let mf6_channel = read_string_column(&mf, "channel")?;
    let mf6_product = read_string_column(&mf, "product")?;
    let mf6_law: Vec<u8> = mf.dataset("law")?.read_raw()?;
    let mf6_energy: Vec<f64> = mf.dataset("energy_mev")?.read_raw()?;
    let mf6_value: Vec<f64> = mf.dataset("value")?.read_raw()?;
    let mut mf6 = Vec::with_capacity(mf6_channel.len());
    for i in 0..mf6_channel.len() {
        mf6.push(Mf6LawRow {
            channel: mf6_channel[i].clone(),
            product: mf6_product[i].clone(),
            law: mf6_law[i],
            energy_mev: mf6_energy[i],
            value: mf6_value[i],
        });
    }

    // MF6 LAW=7 emission spectra (absent in libraries built before this group
    // existed — read leniently and return empty in that case).
    let mut mf6_spectra = Vec::new();
    if let Ok(sp) = file.group("mf6_spectra") {
        let sp_channel = read_string_column(&sp, "channel")?;
        let sp_product = read_string_column(&sp, "product")?;
        let sp_incident: Vec<f64> = sp.dataset("incident_mev")?.read_raw()?;
        let sp_secondary: Vec<f64> = sp.dataset("secondary_mev")?.read_raw()?;
        let sp_density: Vec<f64> = sp.dataset("density")?.read_raw()?;
        mf6_spectra.reserve(sp_channel.len());
        for i in 0..sp_channel.len() {
            mf6_spectra.push(Mf6SpectrumRow {
                channel: sp_channel[i].clone(),
                product: sp_product[i].clone(),
                incident_mev: sp_incident[i],
                secondary_mev: sp_secondary[i],
                density: sp_density[i],
            });
        }
    }
    Ok((reactions, products, mf6, mf6_spectra))
}

fn read_fragmentation(path: &Path) -> Result<Vec<FragmentationModel>> {
    let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let models = file.group("models")?;
    let mut out = Vec::new();
    for name in models.member_names()? {
        let mg = models.group(&name)?;
        out.push(FragmentationModel {
            name,
            projectile_z: mg.dataset("projectile_z")?.read_raw()?,
            projectile_a: mg.dataset("projectile_a")?.read_raw()?,
            target_z: mg.dataset("target_z")?.read_raw()?,
            target_a: mg.dataset("target_a")?.read_raw()?,
            energy_per_nucleon_mev: mg.dataset("energy_per_nucleon_mev")?.read_raw()?,
            fragment_yield: mg.dataset("fragment_yield")?.read_raw()?,
            energy_fraction: mg.dataset("energy_fraction")?.read_raw()?,
            fragment_z: mg.dataset("fragment_z")?.read_raw()?,
            fragment_a: mg.dataset("fragment_a")?.read_raw()?,
        });
    }
    Ok(out)
}
