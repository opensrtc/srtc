//! Cross-section provenance: which nuclide evaluation actually backs each
//! material, per particle.
//!
//! Every transport stack now resolves nuclides through the single
//! `EndfCatalog::resolve_element` seam, so 1D pointwise, 3D multigroup forward
//! and 3D adjoint cannot disagree about which nuclide an element means. This
//! module reports what that resolver picks, alongside what the **legacy**
//! rounded-mass hint used to pick, so the change stays auditable.
//!
//! The two historical failure modes it exists to expose:
//!
//! - The multigroup build requested `A = 0` ("natural element"). The `n`/`p`
//!   sublibraries have no A=0 evaluations, so the catalog fell through to the
//!   lowest mass number on disk — Al-26 for aluminium, Fe-54 for iron.
//! - The pointwise build requested the rounded natural atomic mass, which lands
//!   on the dominant isotope for most elements but on radioactive or minor ones
//!   for others (Ni-59, Tl-204, Ag-105, Eu-152, Zr-91, Pb-207).
//!
//! See `docs/XS_LIBRARY_PLAN.md`.

use anyhow::{Context, Result};
use std::path::Path;

use crate::compendium::load_compendium;
use crate::endf_catalog::{element_symbol, EndfCatalog, LibrarySelection};
use crate::evaluated::element_atomic_mass;
use crate::types::{CompendiumMaterial, ElementFraction};

/// Sublibraries reported, in output order. `e`/`photo` are elemental (A=0
/// evaluations genuinely exist), `n`/`p` are isotopic.
pub const SUBLIBRARIES: [&str; 4] = ["n", "p", "e", "photo"];

/// One resolved (material, element, sublibrary) row.
#[derive(Debug, Clone)]
pub struct ProvenanceRow {
    pub material_id: u16,
    pub material_name: String,
    pub element: String,
    pub z: u32,
    pub atom_fraction: f64,
    pub weight_fraction: f64,
    pub sublibrary: String,
    /// Standard atomic weight [g/mol] (CIAAW) for this element.
    pub natural_mass: f64,
    /// Library directory supplying the evaluation the unified resolver picks.
    pub resolved_library: String,
    /// Mass number of the leading (most abundant) share; 0 = elemental.
    pub resolved_mass_number: Option<u32>,
    pub resolved_file: String,
    /// How many nuclides represent this element. 1 for the elemental `e`/`photo`
    /// evaluations; the natural isotope count for `n`/`p`.
    pub n_nuclides: usize,
    /// Fraction of the element's natural abundance covered by the evaluations
    /// found. Below 1.0 the remaining abundances are renormalized.
    pub abundance_coverage: f64,
    /// `A(share)` list, most abundant first, for the CSV audit trail.
    pub nuclides: String,
    /// Library the legacy rounded-mass hint would have picked.
    pub legacy_library: String,
    /// Mass number the legacy rounded-mass hint would have picked.
    pub legacy_mass_number: Option<u32>,
    pub legacy_file: String,
    /// True when the unified resolver picks a different nuclide than the old
    /// rounded-mass hint did. Every remaining case is the legacy hint landing
    /// on a radioactive or minor isotope (Ni-59, Pb-207, Tl-204, Zr-91).
    pub paths_disagree: bool,
}

/// Resolve provenance for the given materials.
///
/// `material_ids` empty means "every material in the compendium".
pub fn material_provenance(
    repo: &Path,
    material_ids: &[u16],
    selection: LibrarySelection,
) -> Result<Vec<ProvenanceRow>> {
    let compendium_dir = repo.join("data/compendium");
    let (materials, elements) = load_compendium(
        &compendium_dir.join("materials.csv"),
        &compendium_dir.join("material_elements.csv"),
    )
    .context("loading compendium")?;
    let catalog = EndfCatalog::for_selection(repo, selection);

    let wanted: Vec<&CompendiumMaterial> = if material_ids.is_empty() {
        materials.iter().collect()
    } else {
        material_ids
            .iter()
            .filter_map(|id| materials.iter().find(|m| m.id == *id))
            .collect()
    };

    let mut rows = Vec::new();
    for material in wanted {
        let fractions: Vec<&ElementFraction> = elements
            .iter()
            .filter(|e| e.material_id == material.id)
            .collect();
        for element in fractions {
            let natural_mass = element_atomic_mass(element.z);
            let hint = natural_mass.round() as u32;
            for folder in SUBLIBRARIES {
                // Unified resolver: what every stack uses now.
                let mg = describe_element(&catalog, folder, element.z);
                // Legacy behaviour, kept for audit: rounded-mass hint.
                let pw = describe(&catalog, folder, element.z, hint);
                let paths_disagree = match (mg.mass_number, pw.mass_number) {
                    (Some(a), Some(b)) => a != b,
                    _ => false,
                };
                rows.push(ProvenanceRow {
                    material_id: material.id,
                    material_name: material.name.clone(),
                    element: element_symbol(element.z).to_string(),
                    z: element.z,
                    atom_fraction: element.atom_fraction,
                    weight_fraction: element.weight_fraction,
                    sublibrary: folder.to_string(),
                    natural_mass,
                    resolved_library: mg.library,
                    resolved_mass_number: mg.mass_number,
                    resolved_file: mg.file,
                    n_nuclides: mg.n_nuclides,
                    abundance_coverage: mg.coverage,
                    nuclides: mg.nuclides,
                    legacy_library: pw.library,
                    legacy_mass_number: pw.mass_number,
                    legacy_file: pw.file,
                    paths_disagree,
                });
            }
        }
    }
    Ok(rows)
}

struct Resolved {
    library: String,
    mass_number: Option<u32>,
    file: String,
    n_nuclides: usize,
    coverage: f64,
    nuclides: String,
}

/// Describe what the unified [`EndfCatalog::resolve_element`] returns. Reports
/// the first (most abundant) share; once Phase 2 returns full mixtures this
/// becomes the leading nuclide of the mixture.
fn describe_element(catalog: &EndfCatalog, folder: &str, z: u32) -> Resolved {
    match catalog.resolve_element(folder, z) {
        Ok(shares) if !shares.is_empty() => {
            let share = &shares[0];
            // Coverage: the resolver renormalizes atom shares over the isotopes
            // it found, so recover the pre-normalization total from the natural
            // composition rather than summing the (already-1.0) shares.
            let composition = crate::isotopes::natural_composition(z);
            let coverage = if share.a == 0 {
                1.0
            } else {
                composition
                    .iter()
                    .filter(|n| shares.iter().any(|s| s.a == n.a))
                    .map(|n| n.abundance)
                    .sum()
            };
            let nuclides = shares
                .iter()
                .map(|s| format!("{}({:.4})", s.a, s.atom_share))
                .collect::<Vec<_>>()
                .join(" ");
            Resolved {
                library: share.library.clone(),
                mass_number: Some(share.a),
                file: share
                    .path
                    .file_name()
                    .map(|f| f.to_string_lossy().into_owned())
                    .unwrap_or_default(),
                n_nuclides: shares.len(),
                coverage,
                nuclides,
            }
        }
        _ => Resolved {
            library: "MISSING".to_string(),
            mass_number: None,
            file: "MISSING".to_string(),
            n_nuclides: 0,
            coverage: 0.0,
            nuclides: String::new(),
        },
    }
}

/// Resolve one (folder, Z, A) request and describe what the catalog returned.
/// A request that resolves to nothing is reported rather than skipped — a
/// missing evaluation silently lowers the macroscopic cross section today.
fn describe(catalog: &EndfCatalog, folder: &str, z: u32, mass_number: u32) -> Resolved {
    match catalog.resolve_zip(folder, z, mass_number) {
        Ok(path) => {
            let file = path
                .file_name()
                .map(|f| f.to_string_lossy().into_owned())
                .unwrap_or_default();
            // Path layout is <root>/<library>/<folder>/<file>.zip.
            let library = path
                .parent()
                .and_then(|p| p.parent())
                .and_then(|p| p.file_name())
                .map(|f| f.to_string_lossy().into_owned())
                .unwrap_or_default();
            let mass_number = crate::endf_catalog::parse_mass_number(&file.to_ascii_lowercase());
            Resolved {
                library,
                mass_number,
                file,
                n_nuclides: 1,
                coverage: 1.0,
                nuclides: String::new(),
            }
        }
        Err(_) => Resolved {
            library: "MISSING".to_string(),
            mass_number: None,
            file: "MISSING".to_string(),
            n_nuclides: 0,
            coverage: 0.0,
            nuclides: String::new(),
        },
    }
}

/// Write the provenance rows as CSV.
pub fn write_csv(rows: &[ProvenanceRow], path: &Path) -> Result<()> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent)
            .with_context(|| format!("creating {}", parent.display()))?;
    }
    let mut w =
        csv::Writer::from_path(path).with_context(|| format!("opening {}", path.display()))?;
    w.write_record([
        "material_id",
        "material_name",
        "element",
        "z",
        "atom_fraction",
        "weight_fraction",
        "sublibrary",
        "natural_mass_g_mol",
        "resolved_library",
        "resolved_mass_number",
        "resolved_file",
        "n_nuclides",
        "abundance_coverage",
        "nuclides",
        "legacy_library",
        "legacy_mass_number",
        "legacy_file",
        "paths_disagree",
    ])?;
    for r in rows {
        w.write_record([
            r.material_id.to_string(),
            r.material_name.clone(),
            r.element.clone(),
            r.z.to_string(),
            format!("{:.6}", r.atom_fraction),
            format!("{:.6}", r.weight_fraction),
            r.sublibrary.clone(),
            format!("{:.4}", r.natural_mass),
            r.resolved_library.clone(),
            r.resolved_mass_number
                .map(|a| a.to_string())
                .unwrap_or_default(),
            r.resolved_file.clone(),
            r.n_nuclides.to_string(),
            format!("{:.6}", r.abundance_coverage),
            r.nuclides.clone(),
            r.legacy_library.clone(),
            r.legacy_mass_number
                .map(|a| a.to_string())
                .unwrap_or_default(),
            r.legacy_file.clone(),
            r.paths_disagree.to_string(),
        ])?;
    }
    w.flush()?;
    Ok(())
}

/// Human-readable summary: one line per distinct element, showing what each
/// path resolves to. Collapses the per-material repetition so the underlying
/// element-level defect is legible.
pub fn summarize(rows: &[ProvenanceRow]) -> String {
    use std::collections::BTreeMap;

    let mut by_key: BTreeMap<(String, u32), &ProvenanceRow> = BTreeMap::new();
    for r in rows {
        by_key.entry((r.sublibrary.clone(), r.z)).or_insert(r);
    }

    let mut out = String::new();
    for folder in SUBLIBRARIES {
        let entries: Vec<&&ProvenanceRow> = by_key
            .iter()
            .filter(|((f, _), _)| f == folder)
            .map(|(_, r)| r)
            .collect();
        if entries.is_empty() {
            continue;
        }
        let disagree = entries.iter().filter(|r| r.paths_disagree).count();
        let missing = entries
            .iter()
            .filter(|r| r.resolved_file == "MISSING")
            .count();
        out.push_str(&format!(
            "\n=== sublibrary {folder}: {} elements, {disagree} where the unified resolver differs from the legacy mass hint, {missing} missing\n",
            entries.len()
        ));
        out.push_str(&format!(
            "{:4} {:>8}  {:>10}  {:>4}  {:>9}  {}\n",
            "El", "A_nat", "resolved", "n", "coverage", "library"
        ));
        for r in entries {
            let mark = if r.paths_disagree {
                "  <== differs"
            } else {
                ""
            };
            out.push_str(&format!(
                "{:4} {:8.3}  {:>10}  {:>4}  {:>8.2}%  {}{}\n",
                r.element,
                r.natural_mass,
                r.resolved_mass_number
                    .map(|a| a.to_string())
                    .unwrap_or_else(|| "-".into()),
                r.n_nuclides,
                r.abundance_coverage * 100.0,
                r.resolved_library,
                mark
            ));
        }
    }
    out
}
