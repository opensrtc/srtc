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

/// First id of the density variants ([`MaterialKind::at_density`]), far above
/// the compendium (411) and any user material.
pub const DENSITY_VARIANT_BASE: u16 = 61_440;

struct DensityVariant {
    base: MaterialKind,
    definition: &'static MaterialDefinition,
}

static DENSITY_VARIANTS: [OnceLock<DensityVariant>; 4096] = [const { OnceLock::new() }; 4096];

/// Every density variant registered so far, as `(variant, material)`.
pub fn density_variants() -> impl Iterator<Item = (MaterialKind, MaterialKind)> {
    DENSITY_VARIANTS.iter().enumerate().map_while(|(i, slot)| {
        Some((
            MaterialKind(DENSITY_VARIANT_BASE + i as u16),
            slot.get()?.base,
        ))
    })
}

#[derive(Debug, Clone)]
pub struct MaterialDefinition {
    pub id: u16,
    pub name: String,
    pub slug: String,
    pub density_g_cm3: f64,
    pub atomic_mass_g_mol: f64,
    pub effective_z: f64,
    pub elements: Vec<ElementFraction>,
    /// Electron-physics constants derived from `elements` (see
    /// [`MaterialDefinition::derive_electron_constants`]).
    pub electron: ElectronConstants,
}

/// Per-gram electron-physics constants of a material, from its own element
/// composition. Never from the single atom-averaged `effective_z`, which for a
/// compound (water: Z = 3.33, A = 6.0) mis-states every Z² quantity.
#[derive(Debug, Clone, Copy, Default)]
pub struct ElectronConstants {
    /// Radiation length X₀ [g/cm²]: 1/X₀ = Σ wᵢ/X₀ᵢ over the elements, each
    /// X₀ᵢ = 716.4·Aᵢ / (Zᵢ(Zᵢ+1)·ln(287/√Zᵢ)) (Dahl's fit, PDG).
    pub radiation_length_g_cm2: f64,
    /// Σ wᵢ Zᵢ/Aᵢ [mol/g]: electrons per gram / N_A — the stopping-power weight.
    pub z_over_a: f64,
    /// Σ wᵢ Zᵢ(Zᵢ+1)/Aᵢ [mol/g]: the Coulomb multiple-scattering weight.
    pub zz1_over_a: f64,
}

impl ElectronConstants {
    /// Scattering-to-stopping charge, Σ w Z(Z+1)/A ÷ Σ w Z/A − 1: exactly Z
    /// for an element, 4.75 for polyethylene, 6.6 for water.
    pub fn scattering_z(&self) -> f64 {
        if self.z_over_a > 0.0 {
            self.zz1_over_a / self.z_over_a - 1.0
        } else {
            0.0
        }
    }
}

/// X₀ [g/cm²] of one element (Dahl's fit, PDG Eq. 34.26), the log clamped
/// for hydrogen-like Z as before.
fn element_radiation_length_g_cm2(z: f64, a_g_mol: f64) -> f64 {
    let z = z.clamp(1.0, 100.0);
    let log_term = (287.0 / z.sqrt()).ln().max(1.0);
    716.4 * a_g_mol.max(1.0) / (z * (z + 1.0) * log_term)
}

impl MaterialDefinition {
    /// Fill `electron` from the element list. With atom fractions aᵢ and the
    /// per-atom mean mass Ā (`atomic_mass_g_mol`), wᵢ/Aᵢ = aᵢ/Ā, so every
    /// per-gram sum needs only the composition already in the compendium. A
    /// material with no element rows is treated as the single element
    /// (`effective_z`, `atomic_mass_g_mol`).
    fn derive_electron_constants(&mut self) {
        let abar = self.atomic_mass_g_mol.max(1.0);
        let norm: f64 = self.elements.iter().map(|e| e.atom_fraction).sum();
        let parts: Vec<(f64, f64)> = if self.elements.is_empty() || norm <= 0.0 {
            vec![(self.effective_z, 1.0)]
        } else {
            self.elements
                .iter()
                .map(|e| (e.z as f64, e.atom_fraction / norm))
                .collect()
        };
        let (mut za, mut zz1a, mut inv_x0) = (0.0, 0.0, 0.0);
        for (z, a) in parts {
            za += a * z / abar;
            zz1a += a * z * (z + 1.0) / abar;
            // wᵢ/X₀ᵢ = (aᵢ/Ā)·Aᵢ/X₀ᵢ, and Aᵢ/X₀ᵢ needs no Aᵢ.
            inv_x0 += a / abar * 1.0 / element_radiation_length_g_cm2(z, 1.0);
        }
        self.electron = ElectronConstants {
            radiation_length_g_cm2: if inv_x0 > 0.0 {
                (1.0 / inv_x0).clamp(0.1, 1.0e4)
            } else {
                1.0e4
            },
            z_over_a: za,
            zz1_over_a: zz1a,
        };
    }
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
        if let Some(v) = self.variant() {
            return v.definition;
        }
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

    /// Composition-derived electron constants (radiation length, Z/A, Z(Z+1)/A).
    pub fn electron_constants(self) -> &'static ElectronConstants {
        &self.definition().electron
    }

    pub fn elements(self) -> &'static [ElementFraction] {
        &self.definition().elements
    }

    /// Total atom density [atoms/(barn·cm)] at [`Self::density_g_cm3`].
    pub fn atom_density_atoms_b_cm(self) -> f64 {
        self.elements()
            .iter()
            .map(|e| e.atom_density_atoms_b_cm)
            .sum()
    }

    /// This material at `density_g_cm3`: a cell made of foam, or of a part
    /// drawn solid at a reduced density. The variant has its own id (from
    /// [`DENSITY_VARIANT_BASE`]) and definition; every library lookup goes
    /// through [`Self::library`], since per-gram data do not depend on density.
    /// The same material and density always give the same id in one process.
    pub fn at_density(self, density_g_cm3: f64) -> Result<Self> {
        if !(density_g_cm3 > 0.0 && density_g_cm3.is_finite()) {
            bail!("{self}: a density must be a positive number, not {density_g_cm3}");
        }
        let base = self.library();
        if base.density_g_cm3() == density_g_cm3 {
            return Ok(base);
        }
        static REGISTER: std::sync::Mutex<()> = std::sync::Mutex::new(());
        let _guard = REGISTER.lock().unwrap_or_else(|e| e.into_inner());
        for (i, slot) in DENSITY_VARIANTS.iter().enumerate() {
            let id = DENSITY_VARIANT_BASE + i as u16;
            match slot.get() {
                Some(v) if v.base == base && v.definition.density_g_cm3 == density_g_cm3 => {
                    return Ok(Self(id));
                }
                Some(_) => {}
                None => {
                    let mut definition = base.definition().clone();
                    let scale = density_g_cm3 / definition.density_g_cm3;
                    definition.id = id;
                    definition.density_g_cm3 = density_g_cm3;
                    for e in &mut definition.elements {
                        e.atom_density_atoms_b_cm *= scale;
                    }
                    // Kept for the life of the process, like the catalogue.
                    let definition: &'static MaterialDefinition = Box::leak(Box::new(definition));
                    let _ = slot.set(DensityVariant { base, definition });
                    return Ok(Self(id));
                }
            }
        }
        bail!(
            "more than {} different cell densities in one process",
            DENSITY_VARIANTS.len()
        )
    }

    /// The material whose library data this one uses: itself, except for a
    /// density variant ([`Self::at_density`]).
    #[inline]
    pub fn library(self) -> Self {
        self.variant().map_or(self, |v| v.base)
    }

    #[inline]
    fn variant(self) -> Option<&'static DensityVariant> {
        DENSITY_VARIANTS
            .get(usize::from(self.0.checked_sub(DENSITY_VARIANT_BASE)?))?
            .get()
    }

    pub fn from_id(id: u16) -> Result<Self> {
        if Self(id).variant().is_some() || registry().index.contains_key(&id) {
            Ok(Self(id))
        } else {
            bail!("unknown material id {id}")
        }
    }

    pub fn id(self) -> u16 {
        self.0
    }

    fn display_label(self) -> &'static str {
        if self.library() != self {
            return self.library().display_label();
        }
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

/// Every name the registry resolves, as `(normalised key, material id)`, sorted.
///
/// These are the keys [`MaterialKind::from_str`] looks up — names, slugs and the
/// compendium's aliases after normalisation — so a caller outside the engine
/// (`srtc info`, the Python package) resolves a material name exactly as a deck
/// does instead of re-implementing the rules.
pub fn material_aliases() -> Vec<(String, u16)> {
    let mut out: Vec<(String, u16)> = registry()
        .aliases
        .iter()
        .map(|(key, kind)| (key.clone(), kind.id()))
        .collect();
    out.sort();
    out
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

    for material in &mut materials {
        material.derive_electron_constants();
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
            electron: ElectronConstants::default(),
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
            electron: ElectronConstants::default(),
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

    /// The exported alias table is what `from_str` looks up: every key in it
    /// must resolve, to the id it is listed with, and the short aliases decks
    /// rely on must be there.
    #[test]
    fn material_aliases_resolve_as_from_str_does() {
        let aliases = material_aliases();
        assert!(aliases.len() >= material_count());
        assert!(aliases.windows(2).all(|w| w[0] <= w[1]), "sorted");
        for (key, id) in &aliases {
            let resolved: MaterialKind = key.parse().unwrap_or_else(|_| panic!("{key}"));
            assert_eq!(resolved.id(), *id, "{key}");
        }
        let id_of = |key: &str| aliases.iter().find(|(k, _)| k == key).map(|(_, id)| *id);
        assert_eq!(id_of("al"), Some(MaterialKind::Al.id()));
        assert_eq!(id_of("aluminium"), Some(MaterialKind::Al.id()));
        assert_eq!(id_of("si"), Some(MaterialKind::Si.id()));
        assert_eq!(id_of("w"), Some(MaterialKind::Tungsten.id()));
    }

    /// X₀ from the element composition against the PDG table (water 36.08,
    /// polyethylene 44.77, Al 24.01, W 6.76 g/cm²; Dahl's fit is good to
    /// ~2.5%). The former atom-averaged single-Z formula gave water ~59.
    #[test]
    fn radiation_length_from_composition() {
        for (m, pdg) in [
            (MaterialKind::Water, 36.08),
            (MaterialKind::Polyethylene, 44.77),
            (MaterialKind::Al, 24.01),
            (MaterialKind::Tungsten, 6.76),
        ] {
            let x0 = m.electron_constants().radiation_length_g_cm2;
            assert!(
                (x0 / pdg - 1.0).abs() < 0.03,
                "{}: X0 {x0} vs PDG {pdg}",
                m.slug()
            );
        }
    }

    #[test]
    fn scattering_z_is_z_for_an_element() {
        assert!((MaterialKind::Al.electron_constants().scattering_z() - 13.0).abs() < 1e-9);
        let pe = MaterialKind::Polyethylene
            .electron_constants()
            .scattering_z();
        assert!((pe - 4.75).abs() < 0.02, "polyethylene {pe}");
    }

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
        let err = merge_user_materials(&mut materials, &mut aliases, mats_csv, "")
            .unwrap_err()
            .to_string();
        assert!(err.contains("182 collides with the built-in"), "{err}");
    }
}
