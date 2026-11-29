use anyhow::{bail, Result};
use serde::{Deserialize, Deserializer};
use std::collections::HashMap;
use std::fmt;
use std::str::FromStr;
use std::sync::OnceLock;

const MATERIALS_CSV: &str = include_str!("../../data/compendium/materials.csv");
const ELEMENTS_CSV: &str = include_str!("../../data/compendium/material_elements.csv");

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct MaterialKind(u16);

#[derive(Debug, Clone)]
pub struct MaterialDefinition {
    pub id: u16,
    pub name: String,
    pub slug: String,
    pub density_g_cm3: f64,
    pub atomic_mass_g_mol: f64,
    pub effective_z: f64,
    pub elements: Vec<ElementFraction>,
}

#[derive(Debug, Clone)]
pub struct ElementFraction {
    pub element: String,
    pub z: u32,
    pub weight_fraction: f64,
    pub atom_fraction: f64,
    pub atom_density_atoms_b_cm: f64,
}

#[derive(Debug)]
struct MaterialRegistry {
    materials: Vec<MaterialDefinition>,
    /// id → index into `materials`. Base compendium ids are sequential (id ==
    /// index) but runtime user materials (ids ≥ 411 from
    /// `SRTC_USER_MATERIALS_DIR`) may have allocation gaps after deletions.
    index: HashMap<u16, usize>,
    aliases: HashMap<String, MaterialKind>,
}

#[derive(Debug, Deserialize)]
struct MaterialRow {
    id: u16,
    name: String,
    slug: String,
    density_g_cm3: f64,
    atomic_mass_g_mol: f64,
    effective_z: f64,
    aliases: String,
}

#[derive(Debug, Deserialize)]
struct ElementRow {
    material_id: u16,
    element: String,
    z: u32,
    weight_fraction: f64,
    atom_fraction: f64,
    atom_density_atoms_b_cm: f64,
}

#[allow(non_upper_case_globals)]
impl MaterialKind {
    pub const Water: Self = Self(11);
    pub const Si: Self = Self(88);
    pub const StainlessSteel: Self = Self(176);
    pub const Graphite: Self = Self(273);
    pub const Al: Self = Self(182);
    pub const Polyethylene: Self = Self(235);
    pub const Tungsten: Self = Self(269);
    pub const Iron: Self = Self(271);

    pub fn definition(self) -> &'static MaterialDefinition {
        let reg = registry();
        reg.index
            .get(&self.0)
            .map(|&i| &reg.materials[i])
            .unwrap_or_else(|| panic!("unknown material id {}", self.0))
    }

    pub fn name(self) -> &'static str {
        &self.definition().name
    }

    pub fn slug(self) -> &'static str {
        &self.definition().slug
    }

    pub fn density_g_cm3(self) -> f64 {
        self.definition().density_g_cm3
    }

    pub fn atomic_mass_g_mol(self) -> f64 {
        self.definition().atomic_mass_g_mol
    }

    /// Atom-fraction weighted effective charge used by approximate physics fallbacks.
    pub fn effective_z(self) -> f64 {
        self.definition().effective_z
    }

    pub fn elements(self) -> &'static [ElementFraction] {
        &self.definition().elements
    }

    pub fn from_id(id: u16) -> Result<Self> {
        if registry().index.contains_key(&id) {
            Ok(Self(id))
        } else {
            bail!("unknown material id {id}")
        }
    }

    pub fn id(self) -> u16 {
        self.0
    }

    fn display_label(self) -> &'static str {
        if self == Self::Al {
            "Al"
        } else if self == Self::Si {
            "Si"
        } else if self == Self::StainlessSteel {
            "SS"
        } else if self == Self::Graphite {
            "C"
        } else if self == Self::Polyethylene {
            "PE"
        } else if self == Self::Iron {
            "Fe"
        } else if self == Self::Tungsten {
            "W"
        } else if self == Self::Water {
            "Water"
        } else {
            self.slug()
        }
    }
}

impl fmt::Display for MaterialKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.display_label())
    }
}

impl FromStr for MaterialKind {
    type Err = anyhow::Error;

    fn from_str(s: &str) -> Result<Self> {
        let key = normalize_material_key(s);
        registry()
            .aliases
            .get(&key)
            .copied()
            .or_else(|| {
                registry()
                    .aliases
                    .get(&s.trim().to_ascii_lowercase())
                    .copied()
            })
            .ok_or_else(|| anyhow::anyhow!("unknown material '{s}'"))
    }
}

impl<'de> Deserialize<'de> for MaterialKind {
    fn deserialize<D>(deserializer: D) -> std::result::Result<Self, D::Error>
    where
        D: Deserializer<'de>,
    {
        let s = String::deserialize(deserializer)?;
        MaterialKind::from_str(&s).map_err(serde::de::Error::custom)
    }
}

pub fn material_count() -> usize {
    registry().materials.len()
}

pub fn materials() -> &'static [MaterialDefinition] {
    &registry().materials
}

fn registry() -> &'static MaterialRegistry {
    static REGISTRY: OnceLock<MaterialRegistry> = OnceLock::new();
    REGISTRY.get_or_init(|| load_registry().expect("embedded material registry is valid"))
}

fn load_registry() -> Result<MaterialRegistry> {
    let mut materials = read_materials()?;
    let mut elements: HashMap<u16, Vec<ElementFraction>> = HashMap::new();

    let mut reader = csv::Reader::from_reader(ELEMENTS_CSV.as_bytes());
    for row in reader.deserialize() {
        let row: ElementRow = row?;
        elements
            .entry(row.material_id)
            .or_default()
            .push(ElementFraction {
                element: row.element,
                z: row.z,
                weight_fraction: row.weight_fraction,
                atom_fraction: row.atom_fraction,
                atom_density_atoms_b_cm: row.atom_density_atoms_b_cm,
            });
    }

    for material in &mut materials {
        material.elements = elements.remove(&material.id).unwrap_or_default();
    }

    let mut aliases = HashMap::new();
    let mut reader = csv::Reader::from_reader(MATERIALS_CSV.as_bytes());
    for row in reader.deserialize() {
        let row: MaterialRow = row?;
        let material = MaterialKind(row.id);
        aliases.insert(normalize_material_key(&row.name), material);
        aliases.insert(normalize_material_key(&row.slug), material);
        for alias in row
            .aliases
            .split(';')
            .filter(|value| !value.trim().is_empty())
        {
            aliases.insert(normalize_material_key(alias), material);
            aliases.insert(alias.trim().to_ascii_lowercase(), material);
        }
    }

    if materials.len() != 411 {
        bail!(
            "expected 411 compendium materials, found {}",
            materials.len()
        );
    }

    if let Ok(dir) = std::env::var("SRTC_USER_MATERIALS_DIR") {
        let mats_path = std::path::Path::new(&dir).join("user_materials.csv");
        if mats_path.is_file() {
            let mats_csv = std::fs::read_to_string(&mats_path)?;
            let elems_csv = std::fs::read_to_string(
                std::path::Path::new(&dir).join("user_material_elements.csv"),
            )
            .unwrap_or_default();
            merge_user_materials(&mut materials, &mut aliases, &mats_csv, &elems_csv)?;
        }
    }

    let index = materials
        .iter()
        .enumerate()
        .map(|(i, m)| (m.id, i))
        .collect();
    Ok(MaterialRegistry {
        materials,
        index,
        aliases,
    })
}

/// Append user-defined materials (same CSV schemas as the compendium) to the
/// registry. User ids must not collide with the embedded compendium (0–410).
fn merge_user_materials(
    materials: &mut Vec<MaterialDefinition>,
    aliases: &mut HashMap<String, MaterialKind>,
    materials_csv: &str,
    elements_csv: &str,
) -> Result<()> {
    let mut elements: HashMap<u16, Vec<ElementFraction>> = HashMap::new();
    let mut reader = csv::Reader::from_reader(elements_csv.as_bytes());
    for row in reader.deserialize() {
        let row: ElementRow = row?;
        elements
            .entry(row.material_id)
            .or_default()
            .push(ElementFraction {
                element: row.element,
                z: row.z,
                weight_fraction: row.weight_fraction,
                atom_fraction: row.atom_fraction,
                atom_density_atoms_b_cm: row.atom_density_atoms_b_cm,
            });
    }

    let mut reader = csv::Reader::from_reader(materials_csv.as_bytes());
    for row in reader.deserialize() {
        let row: MaterialRow = row?;
        if (row.id as usize) < materials.len() && materials[row.id as usize].id == row.id {
            bail!(
                "user material id {} collides with the built-in compendium (user ids start at 411)",
                row.id
            );
        }
        let material = MaterialKind(row.id);
        aliases.insert(normalize_material_key(&row.name), material);
        aliases.insert(normalize_material_key(&row.slug), material);
        for alias in row
            .aliases
            .split(';')
            .filter(|value| !value.trim().is_empty())
        {
            aliases.insert(normalize_material_key(alias), material);
            aliases.insert(alias.trim().to_ascii_lowercase(), material);
        }
        materials.push(MaterialDefinition {
            id: row.id,
            name: row.name,
            slug: row.slug,
            density_g_cm3: row.density_g_cm3,
            atomic_mass_g_mol: row.atomic_mass_g_mol,
            effective_z: row.effective_z,
            elements: elements.remove(&row.id).unwrap_or_default(),
        });
    }
    Ok(())
}

fn read_materials() -> Result<Vec<MaterialDefinition>> {
    let mut reader = csv::Reader::from_reader(MATERIALS_CSV.as_bytes());
    let mut materials = Vec::new();
    for row in reader.deserialize() {
        let row: MaterialRow = row?;
        let id = row.id;
        if id as usize != materials.len() {
            bail!(
                "material ids must be sequential; expected {}",
                materials.len()
            );
        }
        materials.push(MaterialDefinition {
            id,
            name: row.name,
            slug: row.slug,
            density_g_cm3: row.density_g_cm3,
            atomic_mass_g_mol: row.atomic_mass_g_mol,
            effective_z: row.effective_z,
            elements: Vec::new(),
        });
    }
    Ok(materials)
}

fn normalize_material_key(value: &str) -> String {
    let mut out = String::new();
    let mut last_was_sep = false;
    for ch in value.trim().chars() {
        if ch.is_ascii_alphanumeric() {
            out.push(ch.to_ascii_lowercase());
            last_was_sep = false;
        } else if !last_was_sep {
            out.push('_');
            last_was_sep = true;
        }
    }
    out.trim_matches('_').to_string()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn user_materials_merge_and_resolve() {
        let mut materials = read_materials().unwrap();
        let mut aliases = HashMap::new();
        let mats_csv = "id,name,slug,density_g_cm3,atomic_mass_g_mol,effective_z,aliases\n\
             500,My Alloy,my_alloy,4.5,50.0,22.0,my alloy;my_alloy\n";
        let elems_csv =
            "material_id,element,z,weight_fraction,atom_fraction,atom_density_atoms_b_cm\n\
             500,Ti,22,1.0,1.0,0.0566\n";
        merge_user_materials(&mut materials, &mut aliases, mats_csv, elems_csv).unwrap();
        let m = materials.last().unwrap();
        assert_eq!(m.id, 500);
        assert_eq!(m.slug, "my_alloy");
        assert_eq!(m.elements.len(), 1);
        assert_eq!(m.elements[0].z, 22);
        assert_eq!(aliases.get("my_alloy"), Some(&MaterialKind(500)));
    }

    #[test]
    fn user_material_id_collision_is_rejected() {
        let mut materials = read_materials().unwrap();
        let mut aliases = HashMap::new();
        let mats_csv = "id,name,slug,density_g_cm3,atomic_mass_g_mol,effective_z,aliases\n\
             182,Fake Aluminum,fake_aluminum,1.0,1.0,1.0,\n";
        assert!(merge_user_materials(&mut materials, &mut aliases, mats_csv, "").is_err());
    }
}
