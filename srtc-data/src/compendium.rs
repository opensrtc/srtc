use anyhow::{Context, Result};
use std::path::Path;

use crate::types::{CompendiumMaterial, ElementFraction};

pub fn load_compendium(
    materials_csv: &Path,
    elements_csv: &Path,
) -> Result<(Vec<CompendiumMaterial>, Vec<ElementFraction>)> {
    let mut materials = read_materials(materials_csv)?;
    let mut elements = read_elements(elements_csv)?;

    // Runtime user-defined materials (viewer "New material…" builder) live outside
    // the repo compendium; merge them so name→id resolution and multigroup builds
    // (which need the elemental composition) cover them. Same env contract as the
    // srtc binary's embedded registry.
    if let Ok(dir) = std::env::var("SRTC_USER_MATERIALS_DIR") {
        let user_mats = Path::new(&dir).join("user_materials.csv");
        if user_mats.is_file() {
            let extra = read_materials(&user_mats)?;
            for m in &extra {
                if materials.iter().any(|b| b.id == m.id) {
                    anyhow::bail!(
                        "user material id {} collides with the compendium (user ids start at 411)",
                        m.id
                    );
                }
            }
            materials.extend(extra);
            let user_elems = Path::new(&dir).join("user_material_elements.csv");
            if user_elems.is_file() {
                elements.extend(read_elements(&user_elems)?);
            }
        }
    }

    Ok((materials, elements))
}

fn read_materials(path: &Path) -> Result<Vec<CompendiumMaterial>> {
    let mut reader =
        csv::Reader::from_path(path).with_context(|| format!("opening {}", path.display()))?;
    let mut rows = Vec::new();
    for row in reader.deserialize() {
        rows.push(row?);
    }
    Ok(rows)
}

fn read_elements(path: &Path) -> Result<Vec<ElementFraction>> {
    let mut reader =
        csv::Reader::from_path(path).with_context(|| format!("opening {}", path.display()))?;
    let mut rows = Vec::new();
    for row in reader.deserialize() {
        rows.push(row?);
    }
    Ok(rows)
}

pub fn material_by_alias<'a>(
    materials: &'a [CompendiumMaterial],
    name: &str,
) -> Option<&'a CompendiumMaterial> {
    let key = name.trim().to_ascii_lowercase();
    materials.iter().find(|material| {
        material.slug.eq_ignore_ascii_case(name)
            || material.name.eq_ignore_ascii_case(name)
            || material
                .aliases
                .split(';')
                .any(|alias| alias.trim().eq_ignore_ascii_case(&key))
    })
}

pub fn al_reference(materials: &[CompendiumMaterial]) -> Option<&CompendiumMaterial> {
    material_by_alias(materials, "Al").or_else(|| material_by_alias(materials, "aluminum"))
}
