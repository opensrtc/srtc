//! The manifest-driven pointwise build — what `build.rs` runs on `cargo build`
//! (`data/manifests/build.toml`, no sources enabled): `data/xs_sample` seed
//! tables for photons and reactions plus the stopping database, with any
//! enabled manifest sources (NIST, XCOM, TENDL/JENDL Al) merged on top. With no
//! sources enabled the result is an engineering fixture, not physics, and
//! `pointwise_provider.toml` says so. Real libraries come from
//! `crate::evaluated` (`srtc data process-run`), which does not use this path
//! (and so the `_g4he` / `_g4ion` channels are absent here).
//!
//! Also: `build_all` (pointwise + multigroup from one manifest) and the
//! provider-stamp writers.

use anyhow::Result;
use std::path::Path;

use crate::compendium::load_compendium;
use crate::endf::parse_mf6_text;
use crate::manifest::{DataManifest, SourceKind};
use crate::nist::parse_nist_text;
use crate::synthesize::{
    build_fragmentation_models, default_products_for_channels, load_xs_sample, material_label,
    merge_photons, merge_reactions, merge_stopping, resolve_material_id,
};
use crate::tendl::{process_jendl_neutron_file, process_tendl_file};
use crate::types::{Mf6LawRow, PhotonRow, PhysicsBundle, StoppingRow};
use crate::xcom::parse_xcom_text;

/// The stopping-power table for every compendium material, from the database
/// in `data/reference/stopping` (see [`crate::stopping_db`]). `manifest` is no
/// longer read: the NIST sources it names are what that database reproduces.
pub fn collect_stopping_table(repo: &Path, _manifest: &DataManifest) -> Result<Vec<StoppingRow>> {
    let compendium_dir = repo.join("data/compendium");
    let (materials, elements) = load_compendium(
        &compendium_dir.join("materials.csv"),
        &compendium_dir.join("material_elements.csv"),
    )?;
    crate::stopping_db::stopping_rows(repo, &materials, &elements)
}

/// Stopping rows for every compendium material, always from the database
/// (never a previously built `em_stopping.h5`, which could predate it).
/// `_processed_dir` is unused and kept for the call signature.
pub fn load_stopping_table(
    repo: &Path,
    _processed_dir: &Path,
    manifest_path: &Path,
) -> Result<Vec<StoppingRow>> {
    let manifest = DataManifest::load(manifest_path)?;
    collect_stopping_table(repo, &manifest)
}

pub fn process_manifest(repo: &Path, manifest: &DataManifest) -> Result<PhysicsBundle> {
    let compendium_dir = repo.join("data/compendium");
    let (materials, elements) = load_compendium(
        &compendium_dir.join("materials.csv"),
        &compendium_dir.join("material_elements.csv"),
    )?;

    let mut photons = Vec::new();
    let mut reactions = Vec::new();
    let mut products = Vec::new();
    let mut mf6 = Vec::new();

    // Seed photon and reaction rows (4-point placeholders: this library is the
    // `cargo build` stand-in, not physics). Stopping comes from the database.
    let (_, sample_photons, sample_reactions, sample_products) = load_xs_sample(repo)?;
    let mut stopping = crate::stopping_db::stopping_rows(repo, &materials, &elements)?;
    stopping.extend(crate::synthesize::load_xs_sample_kerma(repo)?);
    photons.extend(sample_photons);
    reactions.extend(sample_reactions);
    products.extend(sample_products);

    let manifest_dir = repo.join("data/manifests");
    for source in manifest.enabled_sources() {
        if let Err(err) = crate::download::fetch_source(source, &manifest_dir) {
            eprintln!("warning: fetch {} failed: {err:#}", source.name);
            continue;
        }
        match source.kind {
            SourceKind::NistStopping => {
                let particle = if source.name.to_ascii_lowercase().contains("estar") {
                    "electron"
                } else if source.name.to_ascii_lowercase().contains("astar") {
                    "alpha"
                } else {
                    "proton"
                };
                let material_name = material_from_source_name(&source.name);
                let Some(material_id) = resolve_material_id(&materials, material_name) else {
                    continue;
                };
                let parsed = parse_nist_text(&source.cache_file, particle, material_name)?;
                merge_stopping(
                    &mut stopping,
                    parsed
                        .into_iter()
                        .map(|row| StoppingRow {
                            material_id,
                            particle: row.particle,
                            energy_mev: row.energy_mev,
                            dedx_mev_cm2_g: row.total_mev_cm2_g,
                        })
                        .collect(),
                );
            }
            SourceKind::XcomPhoton => {
                let material_name = material_from_source_name(&source.name);
                let Some(material_id) = resolve_material_id(&materials, material_name) else {
                    continue;
                };
                let parsed = parse_xcom_text(&source.cache_file, material_name)?;
                merge_photons(
                    &mut photons,
                    parsed
                        .into_iter()
                        .map(|row| PhotonRow {
                            material_id,
                            energy_mev: row.energy_mev,
                            photoelectric_cm2_g: row.photoelectric_cm2_g,
                            compton_cm2_g: row.compton_cm2_g,
                            pair_cm2_g: row.pair_cm2_g,
                            total_cm2_g: row.total_cm2_g,
                        })
                        .collect(),
                );
            }
            SourceKind::TendlEndf => {
                let target_id = resolve_material_id(&materials, "Al").unwrap_or(182);
                let label = material_label(
                    materials
                        .iter()
                        .find(|m| m.id == target_id)
                        .expect("aluminium"),
                );
                merge_reactions(
                    &mut reactions,
                    process_tendl_file(&source.cache_file, "proton", target_id, &label)?,
                );
                if source.cache_file.is_file() {
                    let text = std::fs::read_to_string(&source.cache_file)?;
                    mf6.extend(parse_mf6_to_rows(&text, "proton_Al_inelastic"));
                }
            }
            SourceKind::JendlEndf => {
                let target_id = resolve_material_id(&materials, "Al").unwrap_or(182);
                let label = material_label(
                    materials
                        .iter()
                        .find(|m| m.id == target_id)
                        .expect("aluminium"),
                );
                merge_reactions(
                    &mut reactions,
                    process_jendl_neutron_file(&source.cache_file, target_id, &label)?,
                );
            }
        }
    }

    // Always fill in defaults for channels that have no explicit products (e.g. JENDL
    // channels added by enabled manifest sources after xs_sample was loaded).
    if products.is_empty() {
        products = default_products_for_channels(&reactions);
    } else {
        products.extend(default_products_for_channels(&reactions));
    }

    // No material is filled in from another: a material without photon or
    // reaction rows of its own has none, and the transport refuses it.

    Ok(PhysicsBundle {
        materials,
        elements,
        stopping,
        photons,
        electron_scatter: Vec::new(),
        reactions,
        products,
        mf6,
        mf6_spectra: Vec::new(),
        fragmentation: build_fragmentation_models(),
    })
}

/// Map a manifest source name to a seed material by substring. Crude, and only
/// for the seed/manifest path: anything unrecognised is treated as Al, and the
/// substring tests can misfire (e.g. "pe" matches any name containing it).
fn material_from_source_name(name: &str) -> &str {
    let lower = name.to_ascii_lowercase();
    if lower.contains("water") || lower.contains("h2o") {
        "Water"
    } else if lower.contains("pe") || lower.contains("polyethylene") {
        "Polyethylene"
    } else if lower.contains("steel") || lower.contains("ss") {
        "StainlessSteel"
    } else if lower.contains("fe") || lower.contains("iron") {
        "Iron"
    } else if lower.contains("tungsten") || lower.contains("-w") || lower.ends_with('w') {
        "Tungsten"
    } else if lower.contains("si") {
        "Si"
    } else {
        "Al"
    }
}

fn parse_mf6_to_rows(text: &str, default_channel: &str) -> Vec<Mf6LawRow> {
    parse_mf6_text(text, default_channel)
        .into_iter()
        .map(|row| Mf6LawRow {
            channel: default_channel.to_string(),
            product: row.product,
            law: row.law,
            energy_mev: row.energy_mev,
            value: row.value,
        })
        .collect()
}

pub fn build_all(repo: &Path, manifest_path: &Path) -> Result<()> {
    let manifest = DataManifest::load(manifest_path)?;
    let out = processed_output_dir(repo, &manifest);
    write_libraries_from_manifest(repo, &manifest, &out)?;

    let material_names: Vec<&str> = manifest
        .selection
        .materials
        .iter()
        .filter(|m| m.as_str() != "all" && !m.is_empty())
        .map(String::as_str)
        .collect();
    if !material_names.is_empty() {
        let material_ids = crate::resolve_run_material_ids(repo, &material_names)?;
        let cfg = crate::MultigroupBuildConfig {
            out: out.clone(),
            ..crate::MultigroupBuildConfig::default()
        };
        let mg_path = out.join("multigroup_coupled.h5");
        if !crate::multigroup_covers_materials(&mg_path, &material_ids, &cfg).unwrap_or(false) {
            crate::build_multigroup(repo, &material_ids, &cfg)?;
        }
    }
    Ok(())
}

pub fn write_libraries_from_manifest(
    repo: &Path,
    manifest: &DataManifest,
    out: &Path,
) -> Result<()> {
    let bundle = process_manifest(repo, manifest)?;
    crate::hdf5::write_libraries(out, &bundle)?;
    write_pointwise_provider(out, manifest);
    eprintln!(
        "srtc-data: wrote {} materials to {}",
        bundle.materials.len(),
        out.display()
    );
    Ok(())
}

/// File name recording where a library's pointwise tables actually came from.
pub const POINTWISE_PROVIDER_FILE: &str = "pointwise_provider.toml";

/// The value written when nothing but `data/xs_sample/` fed the build.
pub const PROVIDER_SEED: &str = "xs_sample_seed";

/// Record whether this library's pointwise tables came from evaluated data.
///
/// `process_manifest` ALWAYS starts from the `data/xs_sample/` CSV seeds and then
/// merges whatever manifest sources are enabled on top. With none enabled --
/// which is exactly `data/manifests/build.toml`, the manifest `build.rs` uses --
/// the result is pure engineering fixture: structurally a valid library, and not
/// physics. Nothing downstream could previously tell the two apart, so a fresh
/// clone transported on seed tables and said nothing about it.
///
/// Diagnostic only: a write failure must never fail a build.
fn write_pointwise_provider(out: &Path, manifest: &DataManifest) {
    let names: Vec<&str> = manifest
        .enabled_sources()
        .map(|s| s.name.as_str())
        .collect();
    if names.is_empty() {
        write_pointwise_provider_raw(out, PROVIDER_SEED, "none (data/xs_sample only)");
    } else {
        write_pointwise_provider_raw(out, "manifest", &names.join(", "));
    }
}

/// Record that a library's pointwise tables were evaluated from a real ENDF store.
///
/// Called by the `srtc data process-run` path, which never goes through a
/// manifest. Without this, a real library would carry no provider file and be
/// reported as unknown -- i.e. warned about exactly like a seed build.
pub fn write_pointwise_provider_evaluated(out: &Path, library_label: &str, neutrons: bool) {
    write_pointwise_provider_raw(out, "evaluated", library_label);
    let path = out.join(POINTWISE_PROVIDER_FILE);
    if let Ok(mut body) = std::fs::read_to_string(&path) {
        body.push_str(&format!(
            "# \"evaluated\": neutrons are transported on evaluated data. \"omitted\": a\n\
             # charged-particle library -- neutrons are produced but not transported, so\n\
             # their dose is not counted, and neutron sources are refused.\n\
             {NEUTRON_DATA_KEY} = \"{}\"\n",
            if neutrons { "evaluated" } else { "omitted" }
        ));
        let _ = std::fs::write(&path, body);
    }
}

/// Key in [`POINTWISE_PROVIDER_FILE`] recording whether the library carries
/// neutron data. Absent (any library built before it existed) means evaluated.
pub const NEUTRON_DATA_KEY: &str = "neutron_data";

/// Whether the library in `dir` was built WITHOUT neutron data. Absent provider
/// file or key reads as false: every library before this existed had neutrons.
pub fn library_omits_neutrons(dir: &Path) -> bool {
    std::fs::read_to_string(dir.join(POINTWISE_PROVIDER_FILE))
        .ok()
        .and_then(|body| {
            body.lines().find_map(|l| {
                let (k, v) = l.split_once('=')?;
                (k.trim() == NEUTRON_DATA_KEY).then(|| v.trim().trim_matches('"') == "omitted")
            })
        })
        .unwrap_or(false)
}

fn write_pointwise_provider_raw(out: &Path, provider: &str, detail: &str) {
    let body = format!(
        "# Written by srtc-data; read by `srtc`, which warns before transporting on\n\
         # seed tables. An ABSENT file is reported as an unknown provider and warns\n\
         # the same way, so do not delete it -- rebuild the layer instead.\n\
         #\n\
         #   evaluated      -- synthesized from an evaluated nuclear data store\n\
         #   manifest       -- xs_sample seeds plus the manifest sources below\n\
         #   {PROVIDER_SEED} -- data/xs_sample ONLY: an engineering fixture, not physics\n\
         pointwise_provider = \"{provider}\"\n\
         pointwise_source = \"{detail}\"\n"
    );
    // Name the evaluation's own citation, and every evaluation taken from
    // another library, so a built library says exactly what it is made of.
    let mut body = body;
    if provider == "evaluated" {
        let citation = if detail.to_ascii_lowercase().contains("jendl") {
            crate::endf_catalog::JENDL5_CITATION.to_string()
        } else {
            format!("see THIRD_PARTY.md for {detail}")
        };
        let fallbacks = crate::endf_catalog::fallback_evaluations();
        body.push_str(&format!(
            "# Cite the evaluation in any publication that uses results from this library.\n\
             nuclear_data_citation = \"{}\"\n\
             # Evaluations not in {detail}, taken from the next library in the cascade.\n\
             fallback_evaluations = [{}]\n",
            citation.replace('"', "\\\""),
            fallbacks
                .iter()
                .map(|f| format!("\"{f}\""))
                .collect::<Vec<_>>()
                .join(", ")
        ));
    }
    let _ = std::fs::create_dir_all(out);
    let _ = std::fs::write(out.join(POINTWISE_PROVIDER_FILE), body);
}

fn processed_output_dir(repo: &Path, manifest: &DataManifest) -> PathBuf {
    if manifest.processed_dir.is_absolute() {
        manifest.processed_dir.clone()
    } else {
        repo.join(&manifest.processed_dir)
    }
}

use std::path::PathBuf;

#[cfg(test)]
mod neutron_data_key_tests {
    use super::*;

    #[test]
    fn provider_file_records_whether_neutrons_were_omitted() {
        let dir = std::env::temp_dir().join(format!("srtc-provider-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        // No provider file: every library before the key existed had neutrons.
        assert!(!library_omits_neutrons(&dir));
        write_pointwise_provider_evaluated(&dir, "JENDL-5", false);
        assert!(library_omits_neutrons(&dir));
        write_pointwise_provider_evaluated(&dir, "JENDL-5", true);
        assert!(!library_omits_neutrons(&dir));
        // A provider file without the key (an older library) reads as full.
        std::fs::write(
            dir.join(POINTWISE_PROVIDER_FILE),
            "pointwise_provider = \"evaluated\"\npointwise_source = \"JENDL-5\"\n",
        )
        .unwrap();
        assert!(!library_omits_neutrons(&dir));
        let _ = std::fs::remove_dir_all(&dir);
    }
}
