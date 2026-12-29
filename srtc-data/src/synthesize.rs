//! Shared helpers for the pointwise library builds: the `data/xs_sample` seed
//! readers (4-point placeholder tables used only by the `cargo build` /
//! manifest path in `crate::pipeline` and by tests), material labels, nominal
//! channel products, and the merge rules for stopping / photon / reaction rows.

use anyhow::{Context, Result};
use std::collections::{BTreeSet, HashMap};
use std::path::Path;

use crate::compendium::material_by_alias;
use crate::types::CompendiumMaterial;
use crate::types::{
    CompendiumMaterial as MaterialRow, FragmentationModel, PhotonRow, ProductRow, ReactionRow,
    StoppingRow,
};

const SAMPLE_ALIASES: &[(&str, &str)] = &[
    ("Al", "Al"),
    ("Si", "Si"),
    ("SS", "StainlessSteel"),
    ("PE", "Polyethylene"),
    ("Fe", "Iron"),
    ("W", "Tungsten"),
    ("Water", "Water"),
];

pub fn load_xs_sample(
    repo: &Path,
) -> Result<(
    Vec<StoppingRow>,
    Vec<PhotonRow>,
    Vec<ReactionRow>,
    Vec<ProductRow>,
)> {
    let sample = repo.join("data/xs_sample");
    Ok((
        read_stopping_csv(&sample.join("stopping_power.csv"))?,
        read_photon_csv(&sample.join("photon_interactions.csv"))?,
        read_reactions_csv(&sample.join("reactions.csv"))?,
        read_products_csv(&sample.join("channel_products.csv"))?,
    ))
}

/// Seed neutron kerma rows (`particle` = `neutron_kerma`, MeV cm²/g): five
/// points per seed material, read off the JENDL-5 kerma
/// (`crate::kerma`) at 0.1, 1, 10, 100 and 1000 MeV. The runtime refuses a
/// material without kerma, so the seed library carries these as fixtures
/// beside its 4-point reaction placeholders. Not physics.
pub fn load_xs_sample_kerma(repo: &Path) -> Result<Vec<StoppingRow>> {
    read_stopping_csv(&repo.join("data/xs_sample/neutron_kerma.csv"))
}

fn read_stopping_csv(path: &Path) -> Result<Vec<StoppingRow>> {
    let mut reader =
        csv::Reader::from_path(path).with_context(|| format!("opening {}", path.display()))?;
    let mut rows = Vec::new();
    for row in reader.records() {
        let row = row?;
        let material_name = row.get(1).unwrap_or_default();
        let material_id = sample_material_id(material_name);
        rows.push(StoppingRow {
            material_id,
            particle: row.get(0).unwrap_or("proton").to_string(),
            energy_mev: row.get(2).unwrap_or("0").parse()?,
            dedx_mev_cm2_g: row.get(3).unwrap_or("0").parse()?,
        });
    }
    Ok(rows)
}

fn read_photon_csv(path: &Path) -> Result<Vec<PhotonRow>> {
    let mut reader =
        csv::Reader::from_path(path).with_context(|| format!("opening {}", path.display()))?;
    let mut rows = Vec::new();
    for row in reader.records() {
        let row = row?;
        rows.push(PhotonRow {
            material_id: sample_material_id(row.get(0).unwrap_or("Al")),
            energy_mev: row.get(1).unwrap_or("0").parse()?,
            photoelectric_cm2_g: row.get(2).unwrap_or("0").parse()?,
            compton_cm2_g: row.get(3).unwrap_or("0").parse()?,
            pair_cm2_g: row.get(4).unwrap_or("0").parse()?,
            total_cm2_g: row.get(5).unwrap_or("0").parse()?,
        });
    }
    Ok(rows)
}

fn read_reactions_csv(path: &Path) -> Result<Vec<ReactionRow>> {
    let mut reader =
        csv::Reader::from_path(path).with_context(|| format!("opening {}", path.display()))?;
    let mut rows = Vec::new();
    for row in reader.records() {
        let row = row?;
        rows.push(ReactionRow {
            projectile: row.get(0).unwrap_or("proton").to_string(),
            target_id: sample_material_id(row.get(1).unwrap_or("Al")),
            energy_mev: row.get(2).unwrap_or("0").parse()?,
            channel: row.get(3).unwrap_or_default().to_string(),
            sigma_barn: row.get(4).unwrap_or("0").parse()?,
        });
    }
    Ok(rows)
}

fn read_products_csv(path: &Path) -> Result<Vec<ProductRow>> {
    let mut reader =
        csv::Reader::from_path(path).with_context(|| format!("opening {}", path.display()))?;
    let mut rows = Vec::new();
    for row in reader.records() {
        let row = row?;
        rows.push(ProductRow {
            channel: row.get(0).unwrap_or_default().to_string(),
            product: row.get(1).unwrap_or("proton").to_string(),
            multiplicity: row.get(2).unwrap_or("1").parse()?,
            energy_fraction: row.get(3).unwrap_or("0.5").parse()?,
        });
    }
    Ok(rows)
}

/// Compendium id for an `xs_sample` material name. Unknown names fall back to
/// aluminium (182): only ever applied to the seed fixture files.
fn sample_material_id(name: &str) -> u16 {
    match name {
        "Al" => 182,
        "Si" => 88,
        "SS" => 176,
        "PE" => 235,
        "Fe" => 271,
        "W" => 269,
        "Water" => 11,
        _ => 182,
    }
}

/// The short label channel names carry (`proton_Al_misc`, `proton_Al_g4he`):
/// the historical seed alias where one matches, otherwise the compendium slug.
/// The compendium material each short label belongs to. Exactly one per label.
const LABEL_SLUGS: &[(&str, &str)] = &[
    ("Al", "aluminum"),
    ("Si", "silicon"),
    ("PE", "polyethylene_non_borated"),
    ("Fe", "iron"),
    ("W", "tungsten"),
    ("Water", "water_liquid"),
];

/// The label a material's hadronic channels are named with (`proton_<label>_...`).
///
/// It must be unique per material: the products, MF6 yields and emission spectra
/// in `hadronic.h5` are keyed by channel name alone, so two materials sharing a
/// label share -- and stack -- each other's secondaries. Until 2026-12-09 this
/// matched aliases by SUBSTRING (`slug.contains("al")`), so every slug containing
/// "al" (each aluminium alloy, Boral, salt water, crystals...) was labelled `Al`
/// and every one containing "si" `Si`. A library holding only Al and Si never
/// showed it; the 79-material standard library put 18 materials' aluminium
/// channels on pure aluminium and read the README's 1D dose behind 1 g/cm2 Al
/// 24% high (neutron dose x17). The short labels now go to one material each;
/// every other material is labelled by its slug, which is unique.
pub fn material_label(material: &CompendiumMaterial) -> String {
    for (alias, slug) in LABEL_SLUGS {
        if material.slug == *slug {
            return (*alias).to_string();
        }
    }
    for (alias, name) in SAMPLE_ALIASES {
        if material.name.eq_ignore_ascii_case(name) {
            return (*alias).to_string();
        }
    }
    material.slug.clone()
}

pub fn resolve_material_id(materials: &[MaterialRow], name: &str) -> Option<u16> {
    material_by_alias(materials, name).map(|m| m.id)
}

/// Placeholder contents for `fragmentation.h5`. The file is still written (the
/// library file set and provenance list include it) but no transport code
/// reads it: 1D ion reactions come from the `_g4ion` channels
/// (`crate::ion_frag`), and the analytic fallback in the main crate does not
/// use these numbers. Do not treat them as data.
pub fn build_fragmentation_models() -> Vec<FragmentationModel> {
    let mut models = Vec::new();
    for name in ["tripathi", "epax", "nucfrg"] {
        models.push(FragmentationModel {
            name: name.to_string(),
            projectile_z: vec![6, 8, 26],
            projectile_a: vec![12, 16, 56],
            target_z: vec![13, 26, 82],
            target_a: vec![27, 56, 208],
            energy_per_nucleon_mev: vec![50.0, 200.0, 500.0, 1000.0],
            fragment_yield: vec![0.75, 0.70, 0.65, 0.60],
            energy_fraction: vec![0.80, 0.75, 0.70, 0.65],
            fragment_z: vec![6, 2, 1],
            fragment_a: vec![12, 4, 1],
        });
    }
    models
}

/// Nominal (multiplicity, energy-fraction) products for every channel that does
/// not write its own: one row set per distinct channel name, inferred from the
/// channel's name. The energy fractions are rough engineering values, used by
/// the runtime only where no MF6 yield/spectrum rows exist for that product.
pub fn default_products_for_channels(reactions: &[ReactionRow]) -> Vec<ProductRow> {
    let mut seen = BTreeSet::new();
    let mut rows = Vec::new();
    for reaction in reactions {
        if !seen.insert(reaction.channel.clone()) {
            continue;
        }
        let channel = &reaction.channel;
        let proj = reaction.projectile.as_str();

        if channel.ends_with("_g4he") || channel.ends_with("_g4ion") {
            // Geant4-table channels: products are written explicitly with
            // yields and spectra by `crate::hadron_he` / `crate::ion_frag`.
        } else if channel.contains("_elastic") {
            // Projectile scatters elastically — exits with slightly less energy
            rows.push(ProductRow {
                channel: channel.clone(),
                product: proj.to_string(),
                multiplicity: 1.0,
                energy_fraction: 0.9,
            });
        } else if channel.contains("_inelastic") {
            // (n,n'γ) or (p,p'γ): one projectile exits, nucleus de-excites via gamma (not tracked)
            rows.push(ProductRow {
                channel: channel.clone(),
                product: proj.to_string(),
                multiplicity: 1.0,
                energy_fraction: 0.55,
            });
        } else if channel.contains("_capture") {
            // Neutron captured into compound nucleus — no charged secondary
        } else if channel.contains("_alpha_prod") {
            rows.push(ProductRow {
                channel: channel.clone(),
                product: "alpha".to_string(),
                multiplicity: 1.0,
                energy_fraction: 0.55,
            });
        } else if channel.contains("_p_prod") {
            rows.push(ProductRow {
                channel: channel.clone(),
                product: "proton".to_string(),
                multiplicity: 1.0,
                energy_fraction: 0.55,
            });
        } else if channel.contains("_d_prod") {
            rows.push(ProductRow {
                channel: channel.clone(),
                product: "deuteron".to_string(),
                multiplicity: 1.0,
                energy_fraction: 0.55,
            });
        } else if channel.contains("_t_prod") {
            rows.push(ProductRow {
                channel: channel.clone(),
                product: "triton".to_string(),
                multiplicity: 1.0,
                energy_fraction: 0.55,
            });
        } else if channel.contains("_he3_prod") {
            rows.push(ProductRow {
                channel: channel.clone(),
                product: "he3".to_string(),
                multiplicity: 1.0,
                energy_fraction: 0.55,
            });
        } else if channel.contains("_misc") {
            // MT=5 lumped non-elastic: the projectile row. For protons and
            // neutrons the MF6 MT5 yields and spectra (`evaluated.rs`, mixed
            // over every nuclide) give this row its multiplicity and energy and
            // add the other nucleon's row; no secondary is assumed here. (Until 2026-12 a neutron at 0.18·E,
            // a fraction read off aluminium's tables, was added for every
            // material.)
            rows.push(ProductRow {
                channel: channel.clone(),
                product: proj.to_string(),
                multiplicity: 1.0,
                energy_fraction: 0.55,
            });
        } else {
            // The light ejectile of a level-resolved (x,p)/(x,d)/(x,t)/(x,³He)/
            // (x,α) partial, by ENDF MT range: 600–649 p, 650–699 d,
            // 700–749 t, 750–799 ³He, 800–849 α. (Until 2026-12 the ranges
            // were off by one block: 650–699 emitted a proton, 700–749 a
            // deuteron and 750–799 the projectile.) `build_hadronic_rows`
            // keeps these only where the file has no summary MT103–107.
            let product = channel
                .rsplit("_mt")
                .next()
                .and_then(|s| s.parse::<u32>().ok())
                .map(|mt| match mt {
                    600..=649 => "proton",
                    650..=699 => "deuteron",
                    700..=749 => "triton",
                    750..=799 => "he3",
                    800..=849 => "alpha",
                    // Charged particles only: the projectile does not come
                    // back out ((x,2α), (x,3α); (x,2p), (x,pα), (x,pd), (x,pt);
                    // (x,t2α); (x,d2α), (x,dα)). Until 2026-12 it did.
                    108 | 109 => "alpha",
                    111 | 112 | 115 | 116 => "proton",
                    113 => "triton",
                    114 | 117 => "deuteron",
                    _ => proj,
                })
                .unwrap_or(proj);
            rows.push(ProductRow {
                channel: channel.clone(),
                product: product.to_string(),
                multiplicity: 1.0,
                energy_fraction: 0.55,
            });
        }
    }
    rows
}

pub fn merge_stopping(base: &mut Vec<StoppingRow>, parsed: Vec<StoppingRow>) {
    let mut replaced: HashMap<(u16, String), ()> = HashMap::new();
    for row in &parsed {
        replaced.insert((row.material_id, row.particle.clone()), ());
    }
    if !replaced.is_empty() {
        base.retain(|row| !replaced.contains_key(&(row.material_id, row.particle.clone())));
    }
    base.extend(parsed);
}

pub fn merge_photons(base: &mut Vec<PhotonRow>, parsed: Vec<PhotonRow>) {
    let replaced: BTreeSet<u16> = parsed.iter().map(|row| row.material_id).collect();
    if !replaced.is_empty() {
        base.retain(|row| !replaced.contains(&row.material_id));
    }
    base.extend(parsed);
}

/// Replace EVERY existing row for each (material, projectile) pair present in
/// `parsed` — all channels, not just matching ones. Use `extend` to add channels
/// alongside existing ones (as `evaluated.rs` does for `_g4he` / `_g4ion`).
pub fn merge_reactions(base: &mut Vec<ReactionRow>, parsed: Vec<ReactionRow>) {
    let mut replaced: BTreeSet<(u16, String)> = BTreeSet::new();
    for row in &parsed {
        replaced.insert((row.target_id, row.projectile.clone()));
    }
    if !replaced.is_empty() {
        base.retain(|row| !replaced.contains(&(row.target_id, row.projectile.clone())));
    }
    base.extend(parsed);
}

#[cfg(test)]
mod label_tests {
    use super::*;

    fn mat(id: u16, name: &str, slug: &str) -> CompendiumMaterial {
        CompendiumMaterial {
            id,
            name: name.to_string(),
            slug: slug.to_string(),
            density_g_cm3: 1.0,
            atomic_mass_g_mol: 1.0,
            effective_z: 1.0,
            aliases: String::new(),
        }
    }

    #[test]
    fn material_labels_are_unique_per_material() {
        assert_eq!(material_label(&mat(1, "Aluminum", "aluminum")), "Al");
        assert_eq!(material_label(&mat(2, "Silicon", "silicon")), "Si");
        assert_eq!(
            material_label(&mat(3, "Water, Liquid", "water_liquid")),
            "Water"
        );
        // These all used to be labelled Al / Si / Water by substring.
        for (name, slug) in [
            ("Aluminum Alloy 6061-O", "aluminum_alloy_6061_o"),
            ("Aluminum Oxide", "aluminum_oxide"),
            ("Salt Water", "salt_water_t_20_c"),
            ("Silicon Dioxide", "silicon_dioxide_silica"),
            ("Water, Vapor", "water_vapor"),
            ("Glass, Borosilicate", "glass_borosilicate_pyrex_glass"),
        ] {
            assert_eq!(material_label(&mat(9, name, slug)), slug, "{name}");
        }
    }
}
