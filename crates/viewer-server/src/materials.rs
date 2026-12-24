//! Read the SRTC material registry (`data/compendium/materials.csv`) so the GUI can
//! assign **real** material ids/densities — the ids physics runs (`srtc raytrace` /
//! `srtc mc3d`) resolve via `MaterialKind::from_id`.

use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use serde::{Deserialize, Serialize};

use crate::elements;

/// User-defined material ids live above the embedded compendium (0–410).
pub const USER_MATERIAL_ID_BASE: usize = 411;

const AVOGADRO: f64 = 6.02214076e23;

/// Mean atomic mass [g/mol per atom] of a compendium material, for turning a
/// cell card's atom density into a mass density. `None` for a user material:
/// those live per work directory, so no one table holds them.
pub fn compendium_atomic_mass_g_mol(id: usize) -> Option<f64> {
    static MASSES: std::sync::OnceLock<std::collections::HashMap<usize, f64>> =
        std::sync::OnceLock::new();
    MASSES
        .get_or_init(|| {
            include_str!("../../../data/compendium/materials.csv")
                .lines()
                .skip(1)
                .filter_map(|line| {
                    let f = split_csv(line);
                    Some((
                        f.first()?.trim().parse().ok()?,
                        f.get(4)?.trim().parse().ok()?,
                    ))
                })
                .collect()
        })
        .get(&id)
        .copied()
}

/// Mass density [g/cm³] a cell card's density entry gives a cell of
/// `material_id`: negative entries are g/cm³, positive are atoms/(barn·cm).
pub fn cell_mass_density_g_cm3(material_id: usize, density: geometry::CellDensity) -> Result<f64> {
    match density {
        geometry::CellDensity::Mass(rho) => Ok(rho),
        geometry::CellDensity::Atoms(n) => {
            let Some(a) = compendium_atomic_mass_g_mol(material_id) else {
                bail!(
                    "material {material_id} is given an atom density ({n} atoms/b-cm), which \
                     can only be converted for a built-in material; write a mass density \
                     instead (a negative number, in g/cm³)"
                );
            };
            Ok(n * 1.0e24 * a / AVOGADRO)
        }
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct MaterialEntry {
    pub id: usize,
    pub name: String,
    pub slug: String,
    pub density_g_cm3: f64,
    /// High-fidelity pre-built hadronic tables exist (run_materials.txt).
    pub prebuilt: bool,
    /// Present in `multigroup_coupled.h5` — usable by the 3D adjoint.
    pub adjoint_ready: bool,
    /// User-defined (stored in the work dir, deletable, ids ≥ 411).
    pub user: bool,
    /// More than 5% hydrogen by weight (plastics, water): the same line as the
    /// engine's `mc3d::neutron_advice`. Neutrons matter differently there.
    pub hydrogen_rich: bool,
}

/// Ids of the materials in an elements table (`material_id,element,z,
/// weight_fraction,…`) that are more than 5% hydrogen by weight.
fn hydrogen_rich_ids(elements_csv: &Path) -> std::collections::HashSet<usize> {
    let text = std::fs::read_to_string(elements_csv).unwrap_or_default();
    text.lines()
        .filter_map(|l| {
            let f = split_csv(l);
            let z: u32 = f.get(2)?.trim().parse().ok()?;
            let w: f64 = f.get(3)?.trim().parse().ok()?;
            (z == 1 && w > 0.05).then(|| f[0].trim().parse().ok())?
        })
        .collect()
}

/// Fill the fidelity flags on a loaded material list: `prebuilt` from the
/// `run_materials.txt` id list, `adjoint_ready` from the multigroup HDF5's
/// material group keys (needs the `step-import` feature for libhdf5; without
/// it every entry stays `adjoint_ready = false`).
pub fn fill_fidelity_flags(mats: &mut [MaterialEntry], data_dir: &Path) {
    let prebuilt: std::collections::HashSet<usize> =
        match std::fs::read_to_string(data_dir.join("run_materials.txt")) {
            Ok(text) => text
                .split(',')
                .filter_map(|s| s.trim().parse().ok())
                .collect(),
            Err(_) => Default::default(),
        };
    let adjoint = adjoint_material_ids(data_dir);
    for m in mats.iter_mut() {
        m.prebuilt = prebuilt.contains(&m.id);
        m.adjoint_ready = adjoint.contains(&m.id);
    }
}

#[cfg(feature = "step-import")]
fn adjoint_material_ids(data_dir: &Path) -> std::collections::HashSet<usize> {
    let path = data_dir.join("multigroup_coupled.h5");
    let Ok(file) = hdf5::File::open(&path) else {
        return Default::default();
    };
    let Ok(group) = file.group("materials") else {
        return Default::default();
    };
    group
        .member_names()
        .unwrap_or_default()
        .into_iter()
        .filter_map(|n| n.parse().ok())
        .collect()
}

#[cfg(not(feature = "step-import"))]
fn adjoint_material_ids(_data_dir: &Path) -> std::collections::HashSet<usize> {
    Default::default()
}

/// Load `id,name,slug,density_g_cm3,…` rows (quoted names allowed).
pub fn load_materials(csv_path: &Path) -> Result<Vec<MaterialEntry>> {
    let text = std::fs::read_to_string(csv_path)
        .with_context(|| format!("reading materials registry {}", csv_path.display()))?;
    let hydrogen = hydrogen_rich_ids(&csv_path.with_file_name("material_elements.csv"));
    let mut out = Vec::new();
    for (i, line) in text.lines().enumerate() {
        if i == 0 || line.trim().is_empty() {
            continue; // header / blank
        }
        let f = split_csv(line);
        if f.len() < 4 {
            continue;
        }
        let (Ok(id), Ok(density)) = (f[0].trim().parse::<usize>(), f[3].trim().parse::<f64>())
        else {
            continue;
        };
        out.push(MaterialEntry {
            prebuilt: false,
            adjoint_ready: false,
            user: false,
            hydrogen_rich: hydrogen.contains(&id),
            id,
            name: f[1].clone(),
            slug: f[2].clone(),
            density_g_cm3: density,
        });
    }
    out.sort_by_key(|a| a.name.to_lowercase());
    Ok(out)
}

// ---------------------------------------------------------------------------
// User-defined materials (atom-percent builder)
// ---------------------------------------------------------------------------

#[derive(Debug, Deserialize)]
pub struct UserMaterialSpec {
    pub name: String,
    pub density_g_cm3: f64,
    /// Composition by atom percent (normalized server-side; need not sum to 100).
    pub elements: Vec<UserElementSpec>,
}

#[derive(Debug, Deserialize)]
pub struct UserElementSpec {
    pub z: u32,
    pub atom_pct: f64,
}

pub fn user_materials_csv(dir: &Path) -> PathBuf {
    dir.join("user_materials.csv")
}

fn user_elements_csv(dir: &Path) -> PathBuf {
    dir.join("user_material_elements.csv")
}

/// Load the user materials stored in `dir` (empty when none created yet).
pub fn load_user_materials(dir: &Path) -> Vec<MaterialEntry> {
    let Ok(text) = std::fs::read_to_string(user_materials_csv(dir)) else {
        return Vec::new();
    };
    let hydrogen = hydrogen_rich_ids(&user_elements_csv(dir));
    let mut out = Vec::new();
    for (i, line) in text.lines().enumerate() {
        if i == 0 || line.trim().is_empty() {
            continue;
        }
        let f = split_csv(line);
        if f.len() < 4 {
            continue;
        }
        let (Ok(id), Ok(density)) = (f[0].trim().parse::<usize>(), f[3].trim().parse::<f64>())
        else {
            continue;
        };
        out.push(MaterialEntry {
            prebuilt: false,
            adjoint_ready: false,
            user: true,
            hydrogen_rich: hydrogen.contains(&id),
            id,
            name: f[1].clone(),
            slug: f[2].clone(),
            density_g_cm3: density,
        });
    }
    out
}

/// Same key normalization as the srtc registry, so slugs/aliases resolve
/// identically on both sides.
fn slugify(value: &str) -> String {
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

/// Create a user material from an atom-percent composition, appending it to the
/// `user_materials.csv` / `user_material_elements.csv` pair in `dir` (the same
/// files the srtc binary loads via `SRTC_USER_MATERIALS_DIR`).
pub fn create_user_material(dir: &Path, spec: &UserMaterialSpec) -> Result<MaterialEntry> {
    let name = spec.name.trim();
    if name.is_empty() {
        bail!("material name is required");
    }
    if name.contains('"') {
        bail!("material name must not contain double quotes");
    }
    if !(spec.density_g_cm3.is_finite() && spec.density_g_cm3 > 0.0) {
        bail!("density must be a positive number [g/cm³]");
    }
    if spec.elements.is_empty() {
        bail!("at least one element is required");
    }
    let slug = slugify(name);
    if slug.is_empty() {
        bail!("material name must contain letters or digits");
    }

    let existing = load_user_materials(dir);
    if existing.iter().any(|m| m.slug == slug) {
        bail!("a user material named '{name}' already exists");
    }
    let id = existing
        .iter()
        .map(|m| m.id + 1)
        .max()
        .unwrap_or(USER_MATERIAL_ID_BASE)
        .max(USER_MATERIAL_ID_BASE);

    // Atom % → normalized atom fractions → weight fractions via atomic masses.
    let mut rows: Vec<(&'static elements::ElementInfo, f64)> = Vec::new();
    let mut pct_sum = 0.0;
    for e in &spec.elements {
        let info = elements::by_z(e.z).with_context(|| format!("unknown element Z={}", e.z))?;
        if !(e.atom_pct.is_finite() && e.atom_pct > 0.0) {
            bail!("atom percent for {} must be positive", info.symbol);
        }
        if rows.iter().any(|(i, _)| i.z == e.z) {
            bail!("element {} listed twice", info.symbol);
        }
        rows.push((info, e.atom_pct));
        pct_sum += e.atom_pct;
    }
    let mean_a: f64 = rows
        .iter()
        .map(|(i, p)| (p / pct_sum) * i.atomic_mass_g_mol)
        .sum();
    let effective_z: f64 = rows.iter().map(|(i, p)| (p / pct_sum) * i.z as f64).sum();
    // Total atom density [atoms/(b·cm)] = ρ·N_A/⟨A⟩ × 1e-24.
    let n_total = spec.density_g_cm3 * AVOGADRO / mean_a * 1.0e-24;

    let mats_path = user_materials_csv(dir);
    let elems_path = user_elements_csv(dir);
    std::fs::create_dir_all(dir).with_context(|| format!("creating {}", dir.display()))?;
    let mut mats_text = if mats_path.is_file() {
        std::fs::read_to_string(&mats_path)?
    } else {
        "id,name,slug,density_g_cm3,atomic_mass_g_mol,effective_z,aliases\n".to_string()
    };
    let mut elems_text = if elems_path.is_file() {
        std::fs::read_to_string(&elems_path)?
    } else {
        "material_id,element,z,weight_fraction,atom_fraction,atom_density_atoms_b_cm\n".to_string()
    };
    if !mats_text.ends_with('\n') {
        mats_text.push('\n');
    }
    if !elems_text.ends_with('\n') {
        elems_text.push('\n');
    }
    mats_text.push_str(&format!(
        "{id},\"{name}\",{slug},{},{},{},\"{}\"\n",
        spec.density_g_cm3,
        mean_a,
        effective_z,
        // The aliases column: "<lowercased name>;<slug>".
        name.to_lowercase() + ";" + &slug,
    ));
    for (info, pct) in &rows {
        let atom_fraction = pct / pct_sum;
        let weight_fraction = atom_fraction * info.atomic_mass_g_mol / mean_a;
        elems_text.push_str(&format!(
            "{id},{},{},{},{},{}\n",
            info.symbol,
            info.z,
            weight_fraction,
            atom_fraction,
            atom_fraction * n_total,
        ));
    }
    std::fs::write(&mats_path, mats_text)?;
    std::fs::write(&elems_path, elems_text)?;

    let hydrogen: f64 = rows
        .iter()
        .filter(|(i, _)| i.z == 1)
        .map(|(i, p)| p / pct_sum * i.atomic_mass_g_mol / mean_a)
        .sum();
    Ok(MaterialEntry {
        hydrogen_rich: hydrogen > 0.05,
        id,
        name: name.to_string(),
        slug,
        density_g_cm3: spec.density_g_cm3,
        prebuilt: false,
        adjoint_ready: false,
        user: true,
    })
}

/// Remove a user material (id ≥ 411) from both CSVs.
pub fn delete_user_material(dir: &Path, id: usize) -> Result<()> {
    if id < USER_MATERIAL_ID_BASE {
        bail!("material {id} is a built-in compendium entry and cannot be deleted");
    }
    let mats_path = user_materials_csv(dir);
    let text = std::fs::read_to_string(&mats_path)
        .with_context(|| format!("no user materials at {}", mats_path.display()))?;
    let prefix = format!("{id},");
    let kept: Vec<&str> = text.lines().filter(|l| !l.starts_with(&prefix)).collect();
    if kept.len() == text.lines().count() {
        bail!("user material {id} not found");
    }
    std::fs::write(&mats_path, kept.join("\n") + "\n")?;

    let elems_path = user_elements_csv(dir);
    if let Ok(etext) = std::fs::read_to_string(&elems_path) {
        let ekept: Vec<&str> = etext.lines().filter(|l| !l.starts_with(&prefix)).collect();
        std::fs::write(&elems_path, ekept.join("\n") + "\n")?;
    }
    Ok(())
}

/// Minimal quote-aware CSV field splitter (handles `"a, b"` names).
fn split_csv(line: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut in_quotes = false;
    for c in line.chars() {
        match c {
            '"' => in_quotes = !in_quotes,
            ',' if !in_quotes => {
                out.push(std::mem::take(&mut cur));
            }
            _ => cur.push(c),
        }
    }
    out.push(cur);
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fidelity_flags_from_run_materials() {
        let dir = std::env::temp_dir().join(format!("srtc_matflags_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("run_materials.txt"), "182, 88,271\n").unwrap();
        let mut mats = vec![
            MaterialEntry {
                hydrogen_rich: false,
                id: 182,
                name: "Aluminum".into(),
                slug: "aluminum".into(),
                density_g_cm3: 2.7,
                prebuilt: false,
                adjoint_ready: false,
                user: false,
            },
            MaterialEntry {
                hydrogen_rich: false,
                id: 5,
                name: "Boron".into(),
                slug: "boron".into(),
                density_g_cm3: 2.37,
                prebuilt: false,
                adjoint_ready: false,
                user: false,
            },
        ];
        fill_fidelity_flags(&mut mats, &dir);
        assert!(mats[0].prebuilt);
        assert!(!mats[1].prebuilt);
        // No multigroup_coupled.h5 in the temp dir → nothing is adjoint-ready.
        assert!(!mats[0].adjoint_ready && !mats[1].adjoint_ready);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn create_load_delete_user_material_roundtrip() {
        let dir = std::env::temp_dir().join(format!("srtc_usermat_{}", std::process::id()));
        std::fs::remove_dir_all(&dir).ok();
        let spec = UserMaterialSpec {
            name: "Test Water".into(),
            density_g_cm3: 1.0,
            elements: vec![
                UserElementSpec {
                    z: 1,
                    atom_pct: 66.667,
                },
                UserElementSpec {
                    z: 8,
                    atom_pct: 33.333,
                },
            ],
        };
        let entry = create_user_material(&dir, &spec).unwrap();
        assert_eq!(entry.id, USER_MATERIAL_ID_BASE);
        assert_eq!(entry.slug, "test_water");
        assert!(entry.user);

        // Weight fractions land on the H2O reference values (H ≈ 0.1119).
        let etext = std::fs::read_to_string(dir.join("user_material_elements.csv")).unwrap();
        let h_row: Vec<&str> = etext
            .lines()
            .find(|l| l.starts_with("411,H,"))
            .unwrap()
            .split(',')
            .collect();
        let w_h: f64 = h_row[3].parse().unwrap();
        assert!((w_h - 0.1119).abs() < 1e-3, "H weight fraction {w_h}");
        // Total atom density ≈ 0.1003 atoms/(b·cm) for water.
        let n_h: f64 = h_row[5].parse().unwrap();
        let o_row: Vec<&str> = etext
            .lines()
            .find(|l| l.starts_with("411,O,"))
            .unwrap()
            .split(',')
            .collect();
        let n_o: f64 = o_row[5].parse().unwrap();
        assert!(((n_h + n_o) - 0.1003).abs() < 1e-3, "n_total {}", n_h + n_o);

        // Duplicate name rejected; second material gets the next id.
        assert!(create_user_material(&dir, &spec).is_err());
        let spec2 = UserMaterialSpec {
            name: "Solid Titanium".into(),
            density_g_cm3: 4.51,
            elements: vec![UserElementSpec {
                z: 22,
                atom_pct: 100.0,
            }],
        };
        let e2 = create_user_material(&dir, &spec2).unwrap();
        assert_eq!(e2.id, USER_MATERIAL_ID_BASE + 1);

        let loaded = load_user_materials(&dir);
        assert_eq!(loaded.len(), 2);
        assert!(loaded.iter().all(|m| m.user));

        delete_user_material(&dir, entry.id).unwrap();
        let loaded = load_user_materials(&dir);
        assert_eq!(loaded.len(), 1);
        assert_eq!(loaded[0].id, USER_MATERIAL_ID_BASE + 1);
        // Element rows for the deleted id are gone too.
        let etext = std::fs::read_to_string(dir.join("user_material_elements.csv")).unwrap();
        assert!(!etext.lines().any(|l| l.starts_with("411,")));
        // Compendium ids are protected.
        assert!(delete_user_material(&dir, 182).is_err());
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn splits_quoted_names() {
        let f = split_csv(r#"11,"Water, Liquid",water_liquid,0.997,6.0,3.3,"h2o;water""#);
        assert_eq!(f[0], "11");
        assert_eq!(f[1], "Water, Liquid");
        assert_eq!(f[2], "water_liquid");
        assert_eq!(f[3], "0.997");
    }

    #[test]
    fn plastics_and_water_are_hydrogen_rich() {
        let csv = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/compendium/materials.csv");
        let mats = load_materials(&csv).unwrap();
        let rich = |slug: &str| mats.iter().find(|m| m.slug == slug).unwrap().hydrogen_rich;
        assert!(rich("polyethylene_non_borated") && rich("water_liquid"));
        assert!(!rich("aluminum") && !rich("tungsten"));
    }
}
