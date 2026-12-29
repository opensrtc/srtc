//! The evaluated pointwise library (`srtc data process-run`): `hadronic.h5`,
//! `em_*.h5`, `materials.h5` for the 1D engine, built per run material.
//!
//! Sources, per material:
//! - stopping: `crate::stopping_db` (Geant4 database; Bragg additivity over its
//!   element tables for a user material) — for every compendium material, not
//!   only the run set;
//! - photon (MF23) and electron (MF26/MF27) data from the evaluated store;
//! - proton/neutron reactions from the evaluated store (MF3 σ, MF6 MT5 yields and
//!   spectra) up to the evaluation's top, 200 MeV for JENDL-5;
//! - proton/neutron above 200 MeV: `<projectile>_<label>_g4he` channels from
//!   `crate::hadron_he`;
//! - light and heavy ions: `<projectile>_<label>_g4ion` channels from
//!   `crate::ion_frag`.
//!
//! Mixing over a material's elements: photon and electron mass cross sections
//! [cm²/g] by weight fraction; hadronic σ, which stays in barn per atom (the
//! runtime multiplies by atom density), and per-collision quantities (μ̄, yields)
//! by atom fraction. No material borrows another's data: a material outside the
//! run set carries stopping only.

use anyhow::{Context, Result};
use std::collections::{BTreeMap, BTreeSet};

use crate::compendium::load_compendium;
use crate::electron_endf::parse_electron_endf;
use crate::endf6::{
    barn_to_cm2_g, energy_ev_to_mev, parse_mf23_photon_sections, parse_mf3_sections,
    read_dat_from_zip, thin_tab1_keeping_steps, XsTable, STORED_TAB1_POINTS,
};
use crate::endf_catalog::{projectile_folder, EndfCatalog, LibrarySelection};
use crate::endf_mf6::{parse_mf6_spectra, parse_mf6_yields};
use crate::synthesize::{
    default_products_for_channels, material_label, merge_photons, merge_reactions,
};
use crate::tendl::mt_to_channel;
use crate::types::{
    CompendiumMaterial, ElectronScatterRow, ElementFraction, Mf6LawRow, Mf6SpectrumRow, PhotonRow,
    PhysicsBundle, ProductRow, ReactionRow,
};

/// ENDF MT for the lumped non-elastic channel (proton evaluations route the
/// (p,xn)/(p,xp) cascade through MT5, and JENDL-5 neutron evaluations do the
/// same above ~20 MeV; its MF6 carries the secondary yields).
const MT_NONELASTIC: u32 = 5;
/// Product ZA for the neutron and proton secondaries.
const ZAP_NEUTRON: i64 = 1;
const ZAP_PROTON: i64 = 1001;

const EVALUATED_PROJECTILES: &[&str] = &["proton", "neutron", "photon"];

pub fn process_run_libraries(
    repo: &std::path::Path,
    material_ids: &[u16],
    out: &std::path::Path,
) -> Result<()> {
    process_run_libraries_with_selection(repo, material_ids, out, LibrarySelection::default(), true)
}

pub fn process_run_libraries_with_selection(
    repo: &std::path::Path,
    material_ids: &[u16],
    out: &std::path::Path,
    library: LibrarySelection,
    neutrons: bool,
) -> Result<()> {
    let compendium_dir = repo.join("data/compendium");
    let (materials, elements) = load_compendium(
        &compendium_dir.join("materials.csv"),
        &compendium_dir.join("material_elements.csv"),
    )?;
    let catalog = EndfCatalog::for_selection(repo, library).with_neutrons(neutrons);
    eprintln!(
        "srtc-data: using nuclear data library: {}{}",
        library.label(),
        if neutrons {
            ""
        } else {
            " (charged particles only: neutron data omitted)"
        }
    );

    // Stopping for every compendium material (and any user material asked for)
    // from the database; see `crate::stopping_db`.
    let mut stopping = crate::stopping_db::stopping_rows(repo, &materials, &elements)?;
    let extra: Vec<u16> = material_ids
        .iter()
        .copied()
        .filter(|id| !materials.iter().any(|m| m.id == *id))
        .collect();
    if !extra.is_empty() {
        stopping.extend(crate::stopping_db::stopping_rows_for_ids(
            repo, &materials, &elements, &extra,
        )?);
    }
    let mut photons = Vec::new();
    let mut electron_scatter = Vec::new();
    let mut reactions = Vec::new();
    let mut products = Vec::new();
    let mut mf6 = Vec::new();
    let mut mf6_spectra = Vec::new();
    // Channels whose products come from MF6 (no nominal product added).
    let mut evaluated_channels: BTreeSet<String> = BTreeSet::new();
    // Proton and neutron data above the evaluated 200 MeV top (Geant4 tables);
    // see `crate::hadron_he`. Required: without it the runtime would fall back
    // to the heavy-ion model there.
    let high_energy = crate::hadron_he::HadronHe::load(repo)?;
    // Light-ion and heavy-ion reactions (Geant4 tables); see `crate::ion_frag`.
    let ions = crate::ion_frag::IonFrag::load(repo)?;

    // No seed rows: `data/xs_sample` holds 4-point placeholders. Photon and
    // hadronic data below come from the evaluated (ENDF) files for each run
    // material and nothing else.

    // Each material's rows depend only on its own composition and the shared,
    // read-only inputs, so they are computed in parallel and then applied in
    // input order: the merge below is exactly the serial loop's, so the
    // library is byte-for-byte what a serial build writes. Serial, the 1D
    // layer took 42 min for the 79-material standard library (~4 h for all
    // 411), which is what made adding one material cost tens of minutes.
    let ion_projectiles = ions.projectiles();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(pointwise_jobs())
        .build()
        .context("building the thread pool for the pointwise build")?;
    let per_material: Vec<Option<Vec<MaterialOp>>> = pool.install(|| {
        use rayon::prelude::*;
        material_ids
            .par_iter()
            .map(|&material_id| -> Result<Option<Vec<MaterialOp>>> {
                let Some(material) = materials.iter().find(|row| row.id == material_id) else {
                    return Ok(None);
                };
                let fractions: Vec<_> = elements
                    .iter()
                    .filter(|row| row.material_id == material_id)
                    .collect();
                let label = material_label(material);
                let mut ops = Vec::new();
                for projectile in EVALUATED_PROJECTILES {
                    if *projectile == "photon" {
                        ops.push(MaterialOp::Photons(build_photon_rows(
                            &catalog, material, &fractions,
                        )?));
                        continue;
                    }
                    ops.push(MaterialOp::Hadronic(hadronic_projectile_rows(
                        &catalog,
                        material,
                        &fractions,
                        &label,
                        projectile,
                        &high_energy,
                    )?));
                }
                ops.push(MaterialOp::Kerma(build_neutron_kerma_rows(
                    &catalog,
                    material,
                    &fractions,
                    &label,
                    &high_energy,
                )?));
                for projectile in &ion_projectiles {
                    ops.push(MaterialOp::Ion(ions.material_rows(
                        projectile,
                        material.id,
                        &label,
                        &fractions,
                    )));
                }
                ops.push(MaterialOp::ElectronScatter(
                    material.id,
                    build_electron_scatter_rows(&catalog, material, &fractions),
                ));
                Ok(Some(ops))
            })
            .collect::<Result<Vec<_>>>()
    })?;

    for op in per_material.into_iter().flatten().flatten() {
        match op {
            MaterialOp::Photons(rows) => merge_photons(&mut photons, rows),
            MaterialOp::Hadronic(r) => {
                merge_reactions(&mut reactions, r.evaluated_reactions);
                // Appended, not merged: merge_reactions replaces every row of this
                // (material, projectile) pair, which would drop the evaluated channels.
                reactions.extend(r.high_energy_reactions);
                products.extend(r.products);
                mf6.extend(r.yields);
                mf6_spectra.extend(r.spectra);
                evaluated_channels.extend(r.evaluated_channels);
            }
            MaterialOp::Kerma(rows) => stopping.extend(rows),
            MaterialOp::Ion(r) => {
                reactions.extend(r.reactions);
                products.extend(r.products);
                mf6.extend(r.yields);
                mf6_spectra.extend(r.spectra);
            }
            MaterialOp::ElectronScatter(_, Ok(rows)) => electron_scatter.extend(rows),
            MaterialOp::ElectronScatter(id, Err(err)) => eprintln!(
                "srtc-data: electron transport data unavailable for material {id} ({err:#})"
            ),
        }
    }

    // Nominal products for the evaluated channels without MF6 product data;
    // `_g4he` / `_g4ion` channels are skipped there, and the MF6 channels
    // here, because their products were written explicitly above.
    products.extend(
        default_products_for_channels(&reactions)
            .into_iter()
            .filter(|row| !evaluated_channels.contains(&row.channel)),
    );

    // No material is filled in from another (aluminium scaled by Z/A, as this
    // used to): a material outside the run set has stopping only, and the
    // transport refuses to use it for anything that needs photon or hadronic data.

    let bundle = PhysicsBundle {
        materials,
        elements,
        stopping,
        photons,
        electron_scatter,
        reactions,
        products,
        mf6,
        mf6_spectra,
        fragmentation: crate::synthesize::build_fragmentation_models(),
    };
    crate::hdf5::write_libraries(out, &bundle)?;
    crate::pipeline::write_pointwise_provider_evaluated(out, library.label(), neutrons);
    write_run_materials_marker(out, material_ids)?;
    eprintln!(
        "srtc-data: wrote evaluated pointwise library for {} run material(s) to {}",
        material_ids.len(),
        out.display()
    );
    Ok(())
}

/// One material's contribution to the pointwise library, in the order the
/// serial build applied it.
enum MaterialOp {
    Photons(Vec<PhotonRow>),
    Hadronic(HadronicProjectileRows),
    Kerma(Vec<crate::types::StoppingRow>),
    Ion(crate::hadron_he::MaterialRows),
    ElectronScatter(u16, Result<Vec<ElectronScatterRow>>),
}

/// Worker threads for the pointwise build: `SRTC_DATA_JOBS`, else every core
/// up to 32. Each in-flight material holds its own evaluations and rows, so
/// the cap keeps a many-core host's peak memory near a laptop's.
fn pointwise_jobs() -> usize {
    std::env::var("SRTC_DATA_JOBS")
        .ok()
        .and_then(|v| v.parse::<usize>().ok())
        .filter(|&n| n > 0)
        .unwrap_or_else(|| {
            std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(1)
                .min(32)
        })
}

/// Path of the sidecar recording which material ids were built from real ENDF.
fn run_materials_marker_path(out: &std::path::Path) -> std::path::PathBuf {
    out.join("run_materials.txt")
}

/// Record the explicitly-built (real-ENDF) material ids so [`ensure_run_libraries_for_ids`]
/// can tell whether a later simulation's materials are already covered.
fn write_run_materials_marker(out: &std::path::Path, material_ids: &[u16]) -> Result<()> {
    let line = material_ids
        .iter()
        .map(|id| id.to_string())
        .collect::<Vec<_>>()
        .join(",");
    std::fs::write(run_materials_marker_path(out), line)
        .with_context(|| format!("writing {}", run_materials_marker_path(out).display()))?;
    Ok(())
}

/// Material ids previously built from real ENDF (empty if no marker / unreadable).
fn read_run_materials_marker(out: &std::path::Path) -> Vec<u16> {
    std::fs::read_to_string(run_materials_marker_path(out))
        .ok()
        .map(|text| {
            text.split(',')
                .filter_map(|tok| tok.trim().parse::<u16>().ok())
                .collect()
        })
        .unwrap_or_default()
}

/// Convert a photon-channel `BTreeMap<key=energy_mev*1e6, cm2_g>` (already sorted
/// by key) into a sorted `(energy_mev, cm2_g)` curve for interpolation.
fn btree_to_curve(map: &BTreeMap<i64, f64>) -> Vec<(f64, f64)> {
    map.iter()
        .map(|(&key, &value)| (key as f64 / 1_000_000.0, value))
        .collect()
}

/// Neutron kerma factor [MeV·cm²/g] of one material as `neutron_kerma` rows of
/// `em_stopping.h5` (`<id>/neutron_kerma`), read by every neutron dose
/// response: the 1D detector, the 3D adjoint's detector response and the
/// deterministic raytrace.
///
/// Up to the evaluations' top it is the atom-share sum over every nuclide of
/// every element of that nuclide's pointwise kerma (`crate::kerma`), averaged
/// in ln E over 50 bins per decade. Above it, from the Geant4 tables
/// (`crate::hadron_he`): `σ_inel(E)·Σ y_k⟨E′_k⟩` over the charged light
/// products (p, d, t, ³He, α); the tables carry neither the heavy residual
/// nor elastic recoil, so the factor there is a lower bound.
fn build_neutron_kerma_rows(
    catalog: &EndfCatalog,
    material: &CompendiumMaterial,
    fractions: &[&ElementFraction],
    label: &str,
    high_energy: &crate::hadron_he::HadronHe,
) -> Result<Vec<crate::types::StoppingRow>> {
    use crate::kerma::{bin_average_log, kerma_edges_ev, nuclide_kerma_pointwise};
    const NEUTRON_MASS_U: f64 = 1.008_664_915_88;
    let per_gram = 1.0e-24 * 6.022_140_76e23 / material.atomic_mass_g_mol.max(1e-9);

    let mut parts: Vec<(f64, String, Vec<(f64, f64)>)> = Vec::new();
    for element in fractions {
        if element.atom_fraction <= 0.0 {
            continue;
        }
        let shares = catalog.resolve_element("n", element.z)?;
        for share in shares {
            let text = read_dat_from_zip(&share.path)?;
            let (curve, notes) = nuclide_kerma_pointwise(&text, share.mass / NEUTRON_MASS_U)?;
            let name = format!("{}-{} ({})", element.element, share.a, share.library);
            if !notes.equal_split.is_empty() {
                eprintln!(
                    "srtc-data: kerma: {name} MT {:?} (neutrons + charged, no MF6) take an \
                     equal-share split of the available energy",
                    notes.equal_split
                );
            }
            if !notes.unclassified.is_empty() {
                eprintln!(
                    "srtc-data: kerma: {name} MT {:?} unclassified; counted as the CM-motion \
                     recoil only",
                    notes.unclassified
                );
            }
            if notes.fission_without_efr {
                eprintln!(
                    "srtc-data: kerma: {name} fission has no MF1 MT458 fragment energy; omitted"
                );
            }
            parts.push((element.atom_fraction * share.atom_share, name, curve));
        }
    }
    let top_ev = parts
        .iter()
        .filter_map(|(_, _, c)| c.last().map(|p| p.0))
        .fold(0.0_f64, f64::max);
    if top_ev <= 0.0 {
        return Ok(Vec::new());
    }
    for (_, name, c) in &parts {
        if let Some(&(last, _)) = c.last() {
            if last < 0.999 * top_ev {
                eprintln!(
                    "srtc-data: kerma: {name} is evaluated to {:.0} MeV, below the {:.0} MeV of \
                     the rest of material {label}; it contributes nothing in between",
                    last / 1e6,
                    top_ev / 1e6
                );
            }
        }
    }
    let edges = kerma_edges_ev(top_ev);
    let mut kerma = vec![0.0; edges.len() - 1];
    for (atoms, _, curve) in &parts {
        for (k, v) in kerma.iter_mut().zip(bin_average_log(curve, &edges)) {
            *k += atoms * v;
        }
    }
    let mut rows: Vec<crate::types::StoppingRow> = edges
        .windows(2)
        .zip(kerma)
        .map(|(w, k_ev_barn)| crate::types::StoppingRow {
            material_id: material.id,
            particle: "neutron_kerma".to_string(),
            energy_mev: (w[0] * w[1]).sqrt() / 1.0e6,
            dedx_mev_cm2_g: k_ev_barn / 1.0e6 * per_gram,
        })
        .collect();

    // Above the evaluations: Geant4 inelastic, charged light products.
    let top_mev = top_ev / 1.0e6;
    let he = high_energy.material_rows("neutron", material.id, label, fractions);
    let mean_by_product = |product: &str, e: f64| -> f64 {
        let rows: Vec<&Mf6SpectrumRow> =
            he.spectra.iter().filter(|r| r.product == product).collect();
        let Some(nearest) = rows
            .iter()
            .map(|r| r.incident_mev)
            .min_by(|a, b| (a - e).abs().total_cmp(&(b - e).abs()))
        else {
            return 0.0;
        };
        let mut pts: Vec<(f64, f64)> = rows
            .iter()
            .filter(|r| r.incident_mev == nearest)
            .map(|r| (r.secondary_mev, r.density))
            .collect();
        pts.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (mut num, mut den) = (0.0, 0.0);
        for w in pts.windows(2) {
            let ((x0, f0), (x1, f1)) = (w[0], w[1]);
            let dx = x1 - x0;
            den += 0.5 * (f0 + f1) * dx;
            num += dx * (f0 * (2.0 * x0 + x1) + f1 * (x0 + 2.0 * x1)) / 6.0;
        }
        if den > 0.0 {
            num / den
        } else {
            0.0
        }
    };
    let mut energies: Vec<f64> = he
        .reactions
        .iter()
        .map(|r| r.energy_mev)
        .filter(|&e| e > top_mev)
        .collect();
    energies.sort_by(f64::total_cmp);
    energies.dedup();
    for e in energies {
        let sigma: f64 = he
            .reactions
            .iter()
            .filter(|r| r.energy_mev == e)
            .map(|r| r.sigma_barn)
            .sum();
        let deposited: f64 = ["proton", "deuteron", "triton", "he3", "alpha"]
            .iter()
            .map(|p| {
                let mut ys: Vec<(f64, f64)> = he
                    .yields
                    .iter()
                    .filter(|r| r.product == *p)
                    .map(|r| (r.energy_mev, r.value))
                    .collect();
                ys.sort_by(|a, b| a.0.total_cmp(&b.0));
                interp_curve(&ys, e) * mean_by_product(p, e)
            })
            .sum();
        rows.push(crate::types::StoppingRow {
            material_id: material.id,
            particle: "neutron_kerma".to_string(),
            energy_mev: e,
            dedx_mev_cm2_g: sigma * deposited * per_gram,
        });
    }
    Ok(rows)
}

/// Linear interpolation of a sorted `(energy, value)` curve, clamped to ends.
fn interp_curve(curve: &[(f64, f64)], x: f64) -> f64 {
    if curve.is_empty() {
        return 0.0;
    }
    if x <= curve[0].0 {
        return curve[0].1;
    }
    for w in curve.windows(2) {
        let (x0, y0) = w[0];
        let (x1, y1) = w[1];
        if x <= x1 {
            return if x1 == x0 {
                y0
            } else {
                y0 + (y1 - y0) * (x - x0) / (x1 - x0)
            };
        }
    }
    curve[curve.len() - 1].1
}

/// One nuclide's data for one single-MT reaction channel (MT5 non-elastic,
/// MT16 (n,2n), …) of one projectile (proton or neutron), as one constituent
/// of a material: what the material's channel (`<projectile>_<label>_misc`,
/// `_mt16`, …) is the sum of.
struct NonelasticNuclide {
    /// `Fe-56 (jendl-5)`, for reports.
    name: String,
    /// Atoms of this nuclide per atom of the material (element atom fraction ×
    /// the nuclide's atom share of the element).
    atoms: f64,
    /// σ_MT(E) as `(MeV, barn)`.
    sigma: Vec<(f64, f64)>,
    /// MF6 multiplicity `(MeV, y)` per product ZA, for the products whose
    /// LAW carries an emission spectrum (1 or 7). Empty when the evaluation
    /// carries no MF6 for this MT at all.
    yields: Vec<(i64, Vec<(f64, f64)>)>,
    /// The MF6 LAW of each product in `yields`.
    laws: Vec<(i64, i64)>,
    /// MF6 angle-integrated emission spectra per product ZA: for each
    /// incident energy [MeV], the secondary density over E' [MeV], normalised
    /// to unit area.
    spectra: Vec<(i64, Vec<(f64, Vec<(f64, f64)>)>)>,
}

impl NonelasticNuclide {
    fn yield_curve(&self, zap: i64) -> Option<&[(f64, f64)]> {
        self.yields
            .iter()
            .find(|(z, _)| *z == zap)
            .map(|(_, c)| c.as_slice())
    }

    /// How much of its channel's reactions this nuclide carries: its atoms
    /// times ∫σ dE.
    fn reaction_weight(&self) -> f64 {
        let area: f64 = self
            .sigma
            .windows(2)
            .map(|w| 0.5 * (w[0].1 + w[1].1) * (w[1].0 - w[0].0))
            .sum();
        self.atoms * area
    }

    fn spectrum(&self, zap: i64) -> Option<&[(f64, Vec<(f64, f64)>)]> {
        self.spectra
            .iter()
            .find(|(z, _)| *z == zap)
            .map(|(_, s)| s.as_slice())
    }

    /// Emission rate of `zap` per atom of the material, `n_i · σ_i(E) · y_i(E)`
    /// [barn]: the weight this nuclide's spectrum carries in the mixture.
    fn emission_barn(&self, zap: i64, energy_mev: f64) -> f64 {
        let Some(y) = self.yield_curve(zap) else {
            return 0.0;
        };
        self.atoms * interp_in_range(&self.sigma, energy_mev) * interp_curve(y, energy_mev)
    }
}

/// Linear interpolation of a sorted curve, ZERO outside its first..last point
/// (a cross section below threshold or past the evaluation's top), unlike the
/// clamping [`interp_curve`].
fn interp_in_range(curve: &[(f64, f64)], x: f64) -> f64 {
    match (curve.first(), curve.last()) {
        (Some(first), Some(last)) if x >= first.0 && x <= last.0 => interp_curve(curve, x),
        _ => 0.0,
    }
}

/// Unit-area version of a `(E', density)` table (trapezoid), or `None` when it
/// has no area.
fn normalised_density(points: &[(f64, f64)]) -> Option<Vec<(f64, f64)>> {
    let area: f64 = points
        .windows(2)
        .map(|w| 0.5 * (w[0].1 + w[1].1) * (w[1].0 - w[0].0))
        .sum();
    (area > 0.0 && area.is_finite()).then(|| points.iter().map(|&(e, d)| (e, d / area)).collect())
}

/// MF6 laws whose products carry an emission spectrum `parse_mf6_spectra`
/// reads (lab angle-energy, continuum energy-angle).
const SPECTRUM_LAWS: [i64; 2] = [7, 1];

/// Whether `mt` is sampled as a channel of its own whose products can come
/// from MF6: not elastic, not the discrete levels MT50–90 (which share the
/// `inelastic` channel and are two-body, LAW 2), not a redundant sum.
fn single_mt_channel(mt: u32, present: &BTreeSet<u32>) -> bool {
    !matches!(mt, 2 | 50..=90) && !redundant_mf3_section(mt, present)
}

/// Every MT (of the single-MT channels, [`single_mt_channel`]) that carries
/// MF6 product data in at least one nuclide of the material, with every
/// nuclide behind that channel: each element's full natural mixture
/// (`EndfCatalog::resolve_element`), each nuclide's own σ_MT, MF6 yields and
/// spectra for `zaps`. For MT5 a nuclide with σ_MT but no MF6 for it counts
/// in the channel's σ and emits nothing (reported); any other MT is kept when
/// nuclides with product data (MF6, or MF5 with the MT's own multiplicity)
/// carry at least [`CHANNEL_COVERAGE_MIN`] of its reactions. An element with no
/// evaluation for `projectile` is reported by [`build_hadronic_rows`] and
/// skipped here. Each file is read once.
fn load_channel_nuclides(
    catalog: &EndfCatalog,
    projectile: &str,
    fractions: &[&ElementFraction],
    zaps: &[i64],
) -> Result<BTreeMap<u32, Vec<NonelasticNuclide>>> {
    let folder = projectile_folder(projectile).context("unsupported projectile")?;
    let mut by_mt: BTreeMap<u32, Vec<NonelasticNuclide>> = BTreeMap::new();
    for element in fractions {
        if element.atom_fraction <= 0.0 {
            continue;
        }
        let Ok(shares) = catalog.resolve_element(folder, element.z) else {
            continue;
        };
        for share in shares {
            let text = read_dat_from_zip(&share.path)?;
            let sections = parse_mf3_sections(&text);
            let present: BTreeSet<u32> = sections.iter().map(|s| s.mt).collect();
            let mf6_mts = mf6_sections(&text);
            let name = format!("{}-{} ({})", element.element, share.a, share.library);
            for section in sections {
                let mt = section.mt;
                if !single_mt_channel(mt, &present) {
                    continue;
                }
                let sigma: Vec<(f64, f64)> = section
                    .points
                    .iter()
                    .map(|&(e, s)| (energy_ev_to_mev(e), s))
                    .filter(|&(e, _)| e > 0.0)
                    .collect();
                let (yields, laws, spectra) = if mf6_mts.contains(&mt) {
                    nuclide_mf6_products(&text, mt, zaps)
                } else {
                    nuclide_mf5_products(&text, mt, zaps, share.mass, section.qi, &sigma)
                };
                if mt == MT_NONELASTIC && !mf6_mts.contains(&mt) {
                    eprintln!(
                        "srtc-data: {name} has a {projectile} non-elastic cross section but \
                         no MF6 product data; its non-elastic reactions emit no light ejectile"
                    );
                }
                by_mt.entry(mt).or_default().push(NonelasticNuclide {
                    name: name.clone(),
                    atoms: element.atom_fraction * share.atom_share,
                    sigma,
                    yields,
                    laws,
                    spectra,
                });
            }
        }
    }
    // A channel keeps its nominal products unless the evaluations say what it
    // emits. MT5 (as it always has) takes over as soon as one nuclide's does: a
    // nuclide without product data there is reported above and emits nothing.
    // Any other MT takes over when the nuclides with product data carry most
    // of its reactions; the mixture is then over those alone, so the rest
    // emits as they do. (Until 2026-12 one trace nuclide without data turned
    // the whole channel nominal, and MF5 was not read, so oxygen, carbon,
    // nitrogen, magnesium and sulphur always did; issue #33.)
    by_mt.retain(|&mt, nuclides| {
        let with = nuclides.iter().filter(|n| !n.yields.is_empty()).count();
        if mt == MT_NONELASTIC || with == nuclides.len() {
            return with > 0;
        }
        if with == 0 {
            return false;
        }
        let covered: f64 = nuclides
            .iter()
            .filter(|n| !n.yields.is_empty())
            .map(NonelasticNuclide::reaction_weight)
            .sum();
        let all: f64 = nuclides.iter().map(NonelasticNuclide::reaction_weight).sum();
        let keep = all > 0.0 && covered >= CHANNEL_COVERAGE_MIN * all;
        let without: Vec<&str> = nuclides
            .iter()
            .filter(|n| n.yields.is_empty())
            .map(|n| n.name.as_str())
            .collect();
        eprintln!(
            "srtc-data: {projectile} MT{mt}: {} carry no neutron/proton product data; {}",
            without.join(", "),
            if keep {
                format!(
                    "the channel's products are those of its other nuclides ({:.1}% of its reactions)",
                    100.0 * covered / all
                )
            } else {
                "the channel keeps its nominal products".to_string()
            }
        );
        if keep {
            nuclides.retain(|n| !n.yields.is_empty());
        }
        keep
    });
    Ok(by_mt)
}

/// Smallest share of a channel's reactions, ∫σ dE summed over its nuclides,
/// that must come from nuclides with product data for the channel to use it.
const CHANNEL_COVERAGE_MIN: f64 = 0.95;

/// One nuclide's products for a continuum reaction the file gives without
/// MF6: the neutrons from MF5 (`crate::endf_mf5`), as many as the MT says, and
/// protons sharing the available energy by phase space, since no such file says
/// anything about them. Empty when the reaction emits neutrons and MF5 does
/// not describe them, or emits neither species.
#[allow(clippy::type_complexity)]
fn nuclide_mf5_products(
    text: &str,
    mt: u32,
    zaps: &[i64],
    mass_u: f64,
    q_ev: f64,
    sigma: &[(f64, f64)],
) -> (
    Vec<(i64, Vec<(f64, f64)>)>,
    Vec<(i64, i64)>,
    Vec<(i64, Vec<(f64, Vec<(f64, f64)>)>)>,
) {
    use crate::endf_mf5::{emitted_light, parse_mf5_spectra, phase_space_spectrum};
    const NEUTRON_MASS_U: f64 = 1.008_664_915_88;
    /// Incident energies per decade of the phase-space tables.
    const PER_DECADE: f64 = 40.0;
    let none = || (Vec::new(), Vec::new(), Vec::new());
    let Some((neutrons, protons, light)) = emitted_light(mt) else {
        return none();
    };
    let open: Vec<f64> = sigma.iter().filter(|p| p.1 > 0.0).map(|p| p.0).collect();
    let (Some(&first), Some(&top)) = (open.first(), open.last()) else {
        return none();
    };
    let mut products: Vec<(i64, u32, Vec<(f64, Vec<(f64, f64)>)>)> = Vec::new();
    if neutrons > 0 {
        let Some(tables) = parse_mf5_spectra(text, mt) else {
            return none();
        };
        let tables = tables
            .into_iter()
            .filter_map(|(e, t)| {
                let t: Vec<(f64, f64)> = t.iter().map(|&(x, d)| (energy_ev_to_mev(x), d)).collect();
                normalised_density(&t).map(|t| (energy_ev_to_mev(e), t))
            })
            .collect();
        products.push((ZAP_NEUTRON, neutrons, tables));
    }
    if protons > 0 {
        let a = mass_u / NEUTRON_MASS_U;
        let available = |e_mev: f64| a / (a + 1.0) * e_mev * 1.0e6 + q_ev;
        // From just above threshold (the open range can start at it).
        let lo = first.max(-q_ev / 1.0e6 * (a + 1.0) / a * 1.002);
        let n = ((top / lo).log10() * PER_DECADE).ceil().max(1.0) as usize;
        let tables = (0..=n)
            .filter_map(|i| {
                let e = lo * (top / lo).powf(i as f64 / n as f64);
                let t: Vec<(f64, f64)> = phase_space_spectrum(available(e), light)
                    .into_iter()
                    .map(|(x, d)| (energy_ev_to_mev(x), d))
                    .collect();
                normalised_density(&t).map(|t| (e, t))
            })
            .collect();
        products.push((ZAP_PROTON, protons, tables));
    }
    products.retain(|(zap, _, t)| zaps.contains(zap) && !t.is_empty());
    let yields = products
        .iter()
        .map(|&(zap, k, _)| (zap, vec![(first, k as f64), (top, k as f64)]))
        .collect();
    let laws = products.iter().map(|&(zap, _, _)| (zap, 1)).collect();
    let spectra = products.into_iter().map(|(zap, _, t)| (zap, t)).collect();
    (yields, laws, spectra)
}

/// The MTs with an MF6 section in an evaluation.
fn mf6_sections(text: &str) -> BTreeSet<u32> {
    text.lines()
        .filter(|l| l.len() >= 75 && l[70..72].trim() == "6")
        .filter_map(|l| l[72..75].trim().parse::<u32>().ok())
        .filter(|&mt| mt > 0)
        .collect()
}

/// One nuclide's MF6 yields, laws and unit-area emission spectra for `mt`,
/// restricted to the `zaps` whose LAW carries a spectrum.
#[allow(clippy::type_complexity)]
fn nuclide_mf6_products(
    text: &str,
    mt: u32,
    zaps: &[i64],
) -> (
    Vec<(i64, Vec<(f64, f64)>)>,
    Vec<(i64, i64)>,
    Vec<(i64, Vec<(f64, Vec<(f64, f64)>)>)>,
) {
    let mut yields = Vec::new();
    let mut laws = Vec::new();
    for y in parse_mf6_yields(text, mt) {
        if !zaps.contains(&y.zap) || !SPECTRUM_LAWS.contains(&y.law) {
            continue;
        }
        let curve = y
            .yield_pairs
            .iter()
            .map(|&(e, v)| (energy_ev_to_mev(e), v))
            .filter(|&(e, _)| e > 0.0)
            .collect::<Vec<_>>();
        if !curve.is_empty() {
            laws.push((y.zap, y.law));
            yields.push((y.zap, curve));
        }
    }
    let spectra = parse_mf6_spectra(text, mt, zaps)
        .into_iter()
        .map(|ps| {
            let tables = ps
                .incident
                .iter()
                .filter_map(|inc| {
                    let e_in = energy_ev_to_mev(inc.incident_ev);
                    let pts: Vec<(f64, f64)> = inc
                        .secondary
                        .iter()
                        .map(|&(e, d)| (energy_ev_to_mev(e), d))
                        .filter(|&(e, d)| e >= 0.0 && d >= 0.0)
                        .collect();
                    (e_in > 0.0)
                        .then(|| normalised_density(&pts))
                        .flatten()
                        .map(|d| (e_in, d))
                })
                .collect::<Vec<_>>();
            (ps.zap, tables)
        })
        .filter(|(_, t)| !t.is_empty())
        .collect();
    (yields, laws, spectra)
}

/// The material's `projectile`→`product` multiplicity per reaction of channel
/// `mt`, as `Mf6LawRow`s on the union of the nuclides' yield and σ grids
/// (where the channel is open):
///
/// ```text
/// y(E) = Σ_i n_i σ_i(E) y_i(E) / Σ_i n_i σ_i(E)
/// ```
///
/// The runtime multiplies this by the material's channel σ = Σ n_i σ_i, so the
/// product rate is exactly Σ n_i σ_i y_i: each nuclide's reactions emit at that
/// nuclide's own multiplicity. (Until 2026-12 the yield was the leading isotope
/// of each element, mixed by atom fraction alone, which over-weights an element
/// whose non-elastic cross section is small.) A nuclide with σ_MT but no MF6
/// for it counts in the denominator and emits nothing; [`load_channel_nuclides`]
/// reports it for MT5.
fn mixed_yield_rows(
    nuclides: &[NonelasticNuclide],
    projectile: &str,
    label: &str,
    mt: u32,
    zap: i64,
    product: &str,
) -> Vec<Mf6LawRow> {
    let yield_points: Vec<f64> = nuclides
        .iter()
        .filter_map(|n| n.yield_curve(zap))
        .flat_map(|c| c.iter().map(|p| p.0))
        .collect();
    if yield_points.is_empty() {
        return Vec::new();
    }
    // The yield grid AND every nuclide's σ grid: a yield TAB1 is often just
    // (threshold, 20 MeV, 200 MeV), where σ is zero at both ends, so on the
    // yield grid alone the mixture is 0/0 at most of its points.
    let mut grid: Vec<f64> = yield_points
        .into_iter()
        .chain(nuclides.iter().flat_map(|n| n.sigma.iter().map(|p| p.0)))
        .collect();
    grid.sort_by(|a, b| a.total_cmp(b));
    grid.dedup();
    let channel = mt_to_channel(projectile, label, mt);
    let law = nuclides
        .iter()
        .find_map(|n| n.laws.iter().find(|(z, _)| *z == zap).map(|(_, l)| *l))
        .unwrap_or(7) as u8;
    grid.into_iter()
        .filter_map(|energy_mev| {
            let den: f64 = nuclides
                .iter()
                .map(|n| n.atoms * interp_in_range(&n.sigma, energy_mev))
                .sum();
            let num: f64 = nuclides
                .iter()
                .map(|n| n.emission_barn(zap, energy_mev))
                .sum();
            // Where no nuclide reacts the multiplicity is undefined, not 0: a
            // 0 there was interpolated into the open range (MT91 read 0.75
            // neutrons per reaction at 15 MeV for iron's 1).
            (den > 0.0).then(|| Mf6LawRow {
                channel: channel.clone(),
                product: product.to_string(),
                law,
                energy_mev,
                value: num / den,
            })
        })
        .collect()
}

/// Incident energies closer than this (relative) to the previous kept one are
/// merged when the nuclides' incident grids are unioned.
const SPECTRUM_INCIDENT_MERGE: f64 = 0.02;
/// A mixed emission density keeps a point unless linear interpolation between
/// its kept neighbours reproduces it to this fraction of its own value.
const SPECTRUM_THIN_TOLERANCE: f64 = 1.0e-2;
/// Densities below this fraction of the peak are matched to that floor
/// instead (they carry nothing the sampler can resolve).
const SPECTRUM_THIN_FLOOR: f64 = 1.0e-6;

/// Douglas–Peucker thinning of a piecewise-linear density: keeps both
/// endpoints and every point whose removal would move the curve by more than
/// `tolerance` of its own value (floored at `SPECTRUM_THIN_FLOOR` × peak).
/// The error is relative, not a fraction of the peak, because a (p,xn)
/// spectrum's long high-energy tail sits orders of magnitude below its
/// evaporation peak yet carries much of the mean energy (W at 190 MeV). Unlike `subsample_tab1` (index decimation, for
/// cross sections at the storage boundary) it cannot drop an edge or a peak:
/// O-16's (p,xn) quasi-elastic peak at the top of its 200 MeV table is the
/// case that showed it.
fn thin_density(points: &[(f64, f64)], tolerance: f64) -> Vec<(f64, f64)> {
    if points.len() <= 2 {
        return points.to_vec();
    }
    let peak = points.iter().map(|p| p.1).fold(0.0_f64, f64::max);
    let floor = SPECTRUM_THIN_FLOOR * peak;
    let mut keep = vec![false; points.len()];
    keep[0] = true;
    keep[points.len() - 1] = true;
    let mut stack = vec![(0usize, points.len() - 1)];
    while let Some((a, b)) = stack.pop() {
        if b <= a + 1 {
            continue;
        }
        let (xa, ya) = points[a];
        let (xb, yb) = points[b];
        let (mut worst, mut at) = (0.0, a);
        for (i, &(x, y)) in points.iter().enumerate().take(b).skip(a + 1) {
            let line = if xb > xa {
                ya + (yb - ya) * (x - xa) / (xb - xa)
            } else {
                ya
            };
            let err = (y - line).abs() / y.max(floor).max(f64::MIN_POSITIVE);
            if err > worst {
                worst = err;
                at = i;
            }
        }
        if worst > tolerance {
            keep[at] = true;
            stack.push((a, at));
            stack.push((at, b));
        }
    }
    points
        .iter()
        .zip(keep)
        .filter_map(|(p, k)| k.then_some(*p))
        .collect()
}

/// One nuclide's unit-area emission density at incident `e_mev`, linear in
/// incident energy between its two bracketing tables (clamped to its first /
/// last table), evaluated at `e_prime`. Zero outside a table's support.
fn nuclide_density_at(tables: &[(f64, Vec<(f64, f64)>)], e_mev: f64, e_prime: f64) -> f64 {
    let at = |t: &[(f64, f64)]| interp_in_range(t, e_prime);
    let (first, last) = (&tables[0], &tables[tables.len() - 1]);
    if e_mev <= first.0 {
        return at(&first.1);
    }
    if e_mev >= last.0 {
        return at(&last.1);
    }
    let hi = tables.partition_point(|(e, _)| *e < e_mev);
    let (e0, t0) = &tables[hi - 1];
    let (e1, t1) = &tables[hi];
    let f = (e_mev - e0) / (e1 - e0);
    (1.0 - f) * at(t0) + f * at(t1)
}

/// The material's `projectile`→`product` emission spectra (MF6 LAW=7, angle
/// integrated) for the non-elastic channel, as `Mf6SpectrumRow`s:
///
/// ```text
/// p(E'|E) = Σ_i n_i σ_i(E) y_i(E) p_i(E'|E) / Σ_i n_i σ_i(E) y_i(E)
/// ```
///
/// over every nuclide of every element, on the union of their incident grids
/// (merged within 2%). Each nuclide's density is interpolated linearly in
/// incident energy between its own tables, and the mixture is thinned to 0.5%
/// of its peak ([`thin_density`]). Until 2026-12 this was the spectrum of the
/// most abundant isotope of the material's most abundant element alone.
fn mixed_spectrum_rows(
    nuclides: &[NonelasticNuclide],
    projectile: &str,
    label: &str,
    mt: u32,
    zap: i64,
    product: &str,
) -> Result<Option<Vec<Mf6SpectrumRow>>> {
    let emitters: Vec<&NonelasticNuclide> = nuclides
        .iter()
        .filter(|n| n.yield_curve(zap).is_some())
        .collect();
    if emitters.is_empty() {
        return Ok(None);
    }
    let with_spectrum: Vec<&NonelasticNuclide> = emitters
        .iter()
        .copied()
        .filter(|n| n.spectrum(zap).is_some())
        .collect();
    if with_spectrum.is_empty() {
        anyhow::bail!(
            "material {label}: {projectile} MT{mt} {product} yields exist but no \
             nuclide carries an emission spectrum for them"
        );
    }
    for n in emitters.iter().filter(|n| n.spectrum(zap).is_none()) {
        eprintln!(
            "srtc-data: {} has a {projectile} MT{mt} →{product} yield but no emission \
             spectrum; material {label}'s {product} spectrum is that of its other nuclides",
            n.name
        );
    }

    let mut incident: Vec<f64> = with_spectrum
        .iter()
        .filter_map(|n| n.spectrum(zap))
        .flat_map(|t| t.iter().map(|(e, _)| *e))
        .collect();
    incident.sort_by(|a, b| a.total_cmp(b));
    let mut kept: Vec<f64> = Vec::with_capacity(incident.len());
    for e in incident {
        match kept.last() {
            Some(&prev) if e <= prev * (1.0 + SPECTRUM_INCIDENT_MERGE) => {}
            _ => kept.push(e),
        }
    }

    let channel = mt_to_channel(projectile, label, mt);
    let mut rows = Vec::new();
    for &e_in in &kept {
        let parts: Vec<(f64, &[(f64, Vec<(f64, f64)>)])> = with_spectrum
            .iter()
            .filter_map(|n| {
                let w = n.emission_barn(zap, e_in);
                (w > 0.0).then(|| (w, n.spectrum(zap).expect("filtered")))
            })
            .collect();
        let total: f64 = parts.iter().map(|(w, _)| w).sum();
        if total <= 0.0 {
            continue;
        }
        // E' grid: every point of every table that contributes at e_in.
        let mut e_prime: Vec<f64> = parts
            .iter()
            .flat_map(|(_, tables)| {
                let hi = tables
                    .partition_point(|(e, _)| *e < e_in)
                    .min(tables.len() - 1);
                let lo = hi.saturating_sub(1);
                tables[lo..=hi]
                    .iter()
                    .flat_map(|(_, t)| t.iter().map(|p| p.0))
                    .collect::<Vec<_>>()
            })
            .collect();
        e_prime.sort_by(|a, b| a.total_cmp(b));
        e_prime.dedup();
        let mixed: Vec<(f64, f64)> = e_prime
            .iter()
            .map(|&ep| {
                let d: f64 = parts
                    .iter()
                    .map(|(w, tables)| w * nuclide_density_at(tables, e_in, ep))
                    .sum();
                (ep, d / total)
            })
            .collect();
        for (secondary_mev, density) in thin_density(&mixed, SPECTRUM_THIN_TOLERANCE) {
            rows.push(Mf6SpectrumRow {
                channel: channel.clone(),
                product: product.to_string(),
                incident_mev: e_in,
                secondary_mev,
                density,
            });
        }
    }
    Ok(Some(rows))
}

/// Incident energies per decade of the neutron two-body ratio spectra.
const TWO_BODY_PER_DECADE: f64 = 40.0;
/// Lowest incident energy [MeV] of those spectra; below it the runtime uses
/// the first table (keyed at keV resolution, so no finer grid there).
const TWO_BODY_E_MIN_MEV: f64 = 0.1;
/// Coarsest cosine table per constituent: 2/N wide steps.
const TWO_BODY_MU_POINTS: usize = 32;

/// One nuclide's elastic (MT2) or discrete inelastic level (MT50–90) as a
/// constituent of a material's `neutron_<label>_elastic` / `_inelastic`
/// channel.
struct TwoBodyPart {
    atoms: f64,
    /// Target-to-neutron mass ratio (ENDF AWR).
    awr: f64,
    /// Reaction Q [MeV]: 0 for elastic, −(level energy) for a level.
    q_mev: f64,
    sigma: Vec<(f64, f64)>,
    /// Centre-of-mass mean cosine vs incident energy, from MF4 (isotropic
    /// where the file gives none).
    mu: crate::endf_mf4::AngularMoments,
}

/// Cosine `κ` of the maximum-entropy distribution `f(μ) ∝ exp(κμ)` on
/// [−1, 1] whose mean is `mean` — the mean of the piecewise-linear table
/// [`cosine_points`] actually stores, so the stored mean is exact rather
/// than that of the continuous `coth κ − 1/κ` less the chords' error.
fn kappa_for_mean_cosine(mean: f64) -> f64 {
    let m = mean.clamp(-0.995, 0.995);
    if m.abs() < 1e-6 {
        return 0.0;
    }
    let table_mean = |k: f64| {
        let pts = cosine_points(k, TWO_BODY_MU_POINTS);
        let (mut a, mut first) = (0.0, 0.0);
        for w in pts.windows(2) {
            let ((x0, f0), (x1, f1)) = (w[0], w[1]);
            a += 0.5 * (f0 + f1) * (x1 - x0);
            first += (x1 - x0) * (f0 * (2.0 * x0 + x1) + f1 * (x0 + 2.0 * x1)) / 6.0;
        }
        first / a
    };
    let (mut lo, mut hi) = if m > 0.0 {
        (1e-9, 2.0e3)
    } else {
        (-2.0e3, -1e-9)
    };
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if table_mean(mid) < m {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// `(μ, f(μ))` of `f(μ) ∝ exp(κμ)` on [−1, 1], ascending: from the peak
/// outwards in steps over which the density falls by at most e^{−1/2} (so
/// a chord is within ~1% of the curve), no coarser than 2/`n`, out to where
/// it has fallen by e^{−15}; then the far end.
fn cosine_points(kappa: f64, n: usize) -> Vec<(f64, f64)> {
    if kappa.abs() < 1e-6 {
        return vec![(-1.0, 0.5), (1.0, 0.5)];
    }
    let k = kappa.abs();
    let step = (0.5 / k).min(2.0 / n as f64);
    // Shape relative to the peak at μ = 1 (callers normalise).
    let mut pts: Vec<(f64, f64)> = Vec::new();
    let mut j = 0usize;
    loop {
        let mu = 1.0 - j as f64 * step;
        if mu <= -1.0 || k * (1.0 - mu) > 15.0 {
            break;
        }
        pts.push((mu, (k * (mu - 1.0)).exp()));
        j += 1;
    }
    pts.push((-1.0, (-2.0 * k).exp()));
    pts.reverse();
    if kappa > 0.0 {
        pts
    } else {
        pts.into_iter().rev().map(|(mu, f)| (-mu, f)).collect()
    }
}

impl TwoBodyPart {
    /// Unit-area density of x = E'/E for this constituent at incident `e_mev`,
    /// or `None` below its threshold. Two-body kinematics with the
    /// centre-of-mass cosine distributed as `exp(κμ)` with the evaluated mean:
    ///
    /// ```text
    /// x(μ) = (1 + A²β² + 2Aβμ) / (A+1)²,   β² = 1 + (A+1)Q / (A·E)
    /// ```
    fn ratio_density(&self, e_mev: f64) -> Option<Vec<(f64, f64)>> {
        let a = self.awr;
        let beta2 = 1.0 + (a + 1.0) * self.q_mev / (a * e_mev);
        if beta2 <= 0.0 {
            return None;
        }
        let beta = beta2.sqrt();
        let scale = (a + 1.0) * (a + 1.0);
        let dx_dmu = 2.0 * a * beta / scale;
        let mean = self.mu.mu_at(e_mev * 1.0e6);
        let pts: Vec<(f64, f64)> = cosine_points(kappa_for_mean_cosine(mean), TWO_BODY_MU_POINTS)
            .into_iter()
            .map(|(mu, f)| {
                (
                    (1.0 + a * a * beta2 + 2.0 * a * beta * mu) / scale,
                    f / dx_dmu,
                )
            })
            .collect();
        normalised_density(&pts)
    }
}

/// Outgoing-neutron spectra of a material's neutron elastic and discrete
/// inelastic channels, as RATIOS x = E'/E (the runtime treats `_elastic` /
/// `_inelastic` spectra as ratio tables, like the `_g4ion` ones, so the
/// nearest tabulated incident energy does not shift E').
///
/// Each nuclide's MT2 and each of its levels MT50–90 is a two-body reaction:
/// the outgoing energy follows from the target mass, the level's Q and the
/// centre-of-mass cosine, whose mean is the evaluation's MF4 (isotropic for
/// a level the file gives no MF4 for — JENDL-5 Fe-56's levels carry their
/// angles in MF6 LAW 2). The mixture weights each by its σ, on a log grid of
/// incident energies. Until 2026-12 these channels re-emitted the neutron at
/// 0.9·E (elastic) and 0.55·E (inelastic, continuum included): for iron the
/// evaluated mean elastic E'/E is 0.963 at 0.5 MeV and above 0.99 from 5 MeV.
fn neutron_two_body_spectra(
    catalog: &EndfCatalog,
    fractions: &[&ElementFraction],
    label: &str,
) -> Result<Vec<Mf6SpectrumRow>> {
    const NEUTRON_MASS_U: f64 = 1.008_664_915_88;
    let folder = projectile_folder("neutron").context("neutron folder")?;
    let mut parts: BTreeMap<u32, Vec<TwoBodyPart>> = BTreeMap::new(); // 2 or 51
    for element in fractions {
        if element.atom_fraction <= 0.0 {
            continue;
        }
        let Ok(shares) = catalog.resolve_element(folder, element.z) else {
            continue;
        };
        for share in shares {
            let text = read_dat_from_zip(&share.path)?;
            let awr = share.mass / NEUTRON_MASS_U;
            for section in neutron_mf3_with_resonances(&text, element.z, share.a) {
                let (key, q_mev) = match section.mt {
                    2 => (2, 0.0),
                    50..=90 => (51, section.qi / 1.0e6),
                    _ => continue,
                };
                if key == 51 && q_mev > 0.0 {
                    continue; // not a level of the target
                }
                let mu = crate::endf_mf4::parse_mf4_moments(&text, section.mt);
                if mu.lab_frame {
                    eprintln!(
                        "srtc-data: {}-{} MF4 MT{} is given in the lab frame; its mean \
                         cosine is used as the centre-of-mass one",
                        element.element, share.a, section.mt
                    );
                }
                parts.entry(key).or_default().push(TwoBodyPart {
                    atoms: element.atom_fraction * share.atom_share,
                    awr,
                    q_mev,
                    sigma: section
                        .points
                        .iter()
                        .map(|&(e, s)| (energy_ev_to_mev(e), s))
                        .filter(|&(e, _)| e > 0.0)
                        .collect(),
                    mu,
                });
            }
        }
    }
    let mut rows = Vec::new();
    for (mt, parts) in &parts {
        let channel = mt_to_channel("neutron", label, *mt);
        let top = parts
            .iter()
            .filter_map(|p| p.sigma.last().map(|s| s.0))
            .fold(0.0_f64, f64::max);
        if top <= TWO_BODY_E_MIN_MEV {
            continue;
        }
        let n = ((top / TWO_BODY_E_MIN_MEV).log10() * TWO_BODY_PER_DECADE).ceil() as usize;
        for i in 0..=n {
            let e_in = (TWO_BODY_E_MIN_MEV * 10f64.powf(i as f64 / TWO_BODY_PER_DECADE)).min(top);
            let weighted: Vec<(f64, Vec<(f64, f64)>)> = parts
                .iter()
                .filter_map(|p| {
                    let w = p.atoms * interp_in_range(&p.sigma, e_in);
                    if w <= 0.0 {
                        return None;
                    }
                    p.ratio_density(e_in).map(|d| (w, d))
                })
                .collect();
            let total: f64 = weighted.iter().map(|(w, _)| w).sum();
            if total <= 0.0 {
                continue;
            }
            let mut grid: Vec<f64> = weighted
                .iter()
                .flat_map(|(_, d)| d.iter().map(|p| p.0))
                .collect();
            grid.sort_by(|a, b| a.total_cmp(b));
            grid.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
            let mixed: Vec<(f64, f64)> = grid
                .iter()
                .map(|&x| {
                    let d: f64 = weighted
                        .iter()
                        .map(|(w, d)| w * interp_in_range(d, x))
                        .sum();
                    (x, d / total)
                })
                .collect();
            for (x, density) in thin_density(&mixed, SPECTRUM_THIN_TOLERANCE) {
                rows.push(Mf6SpectrumRow {
                    channel: channel.clone(),
                    product: "neutron".to_string(),
                    incident_mev: e_in,
                    secondary_mev: x,
                    density,
                });
            }
        }
    }
    Ok(rows)
}

/// One projectile's hadronic rows for one material, exactly as the pointwise
/// library stores them: the evaluated MF3 channels, the Geant4-table channels
/// above the evaluated top, the MF6 products / yields / spectra of every
/// single-MT channel, and (neutrons) the two-body elastic and discrete-level
/// ratio spectra. The multigroup neutron block collapses these same rows
/// (`crate::multigroup::neutron_channels`), so the 1D and 3D engines share one
/// definition of what a neutron reaction emits.
///
/// Nominal products (`synthesize::default_products_for_channels`) for the
/// channels NOT in `evaluated_channels` are left to the caller.
pub struct HadronicProjectileRows {
    pub evaluated_reactions: Vec<ReactionRow>,
    pub high_energy_reactions: Vec<ReactionRow>,
    pub products: Vec<ProductRow>,
    pub yields: Vec<Mf6LawRow>,
    pub spectra: Vec<Mf6SpectrumRow>,
    pub evaluated_channels: BTreeSet<String>,
}

pub fn hadronic_projectile_rows(
    catalog: &EndfCatalog,
    material: &CompendiumMaterial,
    fractions: &[&ElementFraction],
    label: &str,
    projectile: &str,
    high_energy: &crate::hadron_he::HadronHe,
) -> Result<HadronicProjectileRows> {
    let evaluated_reactions = build_hadronic_rows(catalog, material, fractions, label, projectile)?;
    // The `_g4he` channel is zero up to 200 MeV, so it cannot overlap an
    // evaluation that stops at or below 200 MeV (JENDL-5's cap). An
    // evaluation that stops lower leaves a gap; one that ran higher would be
    // double-counted — nothing here checks either.
    let he = high_energy.material_rows(projectile, material.id, label, fractions);
    let mut products = he.products;
    let mut yields_out = he.yields;
    let mut spectra_out = he.spectra;
    let mut evaluated_channels = BTreeSet::new();

    // Secondary yields and emission spectra from MF6 for the transported light
    // ejectiles (neutron, proton) of every reaction channel that is one MT —
    // MT5's (p,xn) / (n,xn) cascade, (n,2n), (n,np), MT91's continuum
    // inelastic, … — mixed over every nuclide of the material. Such a
    // channel's products are exactly these rows (`evaluated_channels` keeps
    // the nominal ones off it), and a product row exists only where evaluated
    // data does. Until 2026-12 this ran for MT5 of protons only: a neutron's
    // non-elastic reaction (all of n+Fe between 20 and 200 MeV) re-emitted one
    // neutron at 0.55·E and no proton, where JENDL-5 Fe-56 has 2.5 neutrons
    // and 1.2 protons at 100 MeV, and (n,2n) emitted one neutron.
    let zaps = [ZAP_NEUTRON, ZAP_PROTON];
    let by_mt = load_channel_nuclides(catalog, projectile, fractions, &zaps)?;
    for (&mt, nuclides) in &by_mt {
        let channel = mt_to_channel(projectile, label, mt);
        for &(zap, product) in &[(ZAP_NEUTRON, "neutron"), (ZAP_PROTON, "proton")] {
            let yields = mixed_yield_rows(nuclides, projectile, label, mt, zap, product);
            if yields.is_empty() {
                continue;
            }
            let Some(spectra) = mixed_spectrum_rows(nuclides, projectile, label, mt, zap, product)?
            else {
                continue;
            };
            products.push(ProductRow {
                channel: channel.clone(),
                product: product.to_string(),
                multiplicity: 1.0,
                // Never read: the channel carries this product's emission
                // spectrum, which `spawn_products` samples.
                energy_fraction: 0.0,
            });
            evaluated_channels.insert(channel.clone());
            yields_out.extend(yields);
            spectra_out.extend(spectra);
        }
    }
    if projectile == "neutron" {
        // Neutron elastic / discrete-inelastic outgoing energies from two-body
        // kinematics (ratio spectra; see `neutron_two_body_spectra`).
        spectra_out.extend(neutron_two_body_spectra(catalog, fractions, label)?);
    }
    Ok(HadronicProjectileRows {
        evaluated_reactions,
        high_energy_reactions: he.reactions,
        products,
        yields: yields_out,
        spectra: spectra_out,
        evaluated_channels,
    })
}

/// Evaluated MF3 reaction channels for one material and projectile, σ in barn
/// per atom of the mixture: the sum over every nuclide of every element of
/// (element atom fraction × nuclide atom share) × that nuclide's σ. Until
/// 2026-12 each element was its most abundant isotope alone (W-184 for all
/// tungsten, Cd-114 for all cadmium).
///
/// Each element's curve is interpolated onto the UNION of every contributing
/// element's energy points before summing (linear in E inside that element's
/// own tabulated range, zero outside it — below a threshold, or past the top of
/// its evaluation), as `build_photon_rows` does. Until 2026-11-28 the shares
/// were summed only at each element's own keys, so in a multi-element material
/// a key tabulated by one element carried only that element's share: stainless
/// steel's proton non-elastic channel alternated between ~1050 mb and 2–14 mb
/// on neighbouring points, and water's neutron elastic between ~230 and
/// ~540 mb. Single-element materials are unchanged.
fn build_hadronic_rows(
    catalog: &EndfCatalog,
    material: &CompendiumMaterial,
    fractions: &[&ElementFraction],
    label: &str,
    projectile: &str,
) -> Result<Vec<ReactionRow>> {
    let folder = projectile_folder(projectile).context("unsupported projectile")?;
    // channel → [(atom fraction, that element's points keyed by µeV-resolution
    // energy)], mixed onto a union grid after every element is read.
    let mut by_channel: BTreeMap<String, Vec<(f64, BTreeMap<i64, f64>)>> = BTreeMap::new();

    for element in fractions {
        // With TENDL-2025 closing the library cascade every element of the
        // compendium resolves (tests/xs_provenance.rs). A store without it
        // (the CI mirror) can still lack one; its channels are dropped, loudly.
        let shares = match catalog.resolve_element(folder, element.z) {
            Ok(shares) => shares,
            Err(err) => {
                eprintln!(
                    "srtc-data: no {label} {projectile} reaction data for {} (Z={}) in material {} — skipping this element ({err:#})",
                    element.element, element.z, material.id
                );
                continue;
            }
        };
        for share in shares {
            let atoms = element.atom_fraction * share.atom_share;
            let text = read_dat_from_zip(&share.path)?;
            let sections = if projectile == "neutron" {
                neutron_mf3_with_resonances(&text, element.z, share.a)
            } else {
                parse_mf3_sections(&text)
            };
            let present: BTreeSet<u32> = sections.iter().map(|s| s.mt).collect();
            for section in sections {
                if redundant_mf3_section(section.mt, &present) {
                    continue;
                }
                let channel = mt_to_channel(projectile, label, section.mt);
                // Duplicate energies encode steps ((20 MeV, σ) then (20 MeV, 0));
                // the thinning below moves the lower side 2 eV down, so both
                // sides keep a key of their own. What still collides is within
                // 1 eV, and the last value wins.
                let mut element_points: BTreeMap<i64, f64> = BTreeMap::new();
                // Storage boundary: these points become rows in `hadronic.h5`.
                // Parsing is faithful now, so the thinning happens here instead —
                // same function, same budget, so the library is unchanged.
                for (energy_ev, sigma_barn) in
                    thin_tab1_keeping_steps(&section.points, STORED_TAB1_POINTS)
                {
                    let energy_mev = energy_ev_to_mev(energy_ev);
                    if energy_mev <= 0.0 {
                        continue;
                    }
                    let key = (energy_mev * 1_000_000.0) as i64;
                    element_points.insert(key, sigma_barn);
                }
                if !element_points.is_empty() {
                    by_channel
                        .entry(channel)
                        .or_default()
                        .push((atoms, element_points));
                }
            }
        }
    }

    let mut rows = Vec::new();
    for (channel, parts) in by_channel {
        for (key, sigma_barn) in mix_on_union_grid(&parts) {
            rows.push(ReactionRow {
                projectile: projectile.to_string(),
                target_id: material.id,
                energy_mev: key as f64 / 1_000_000.0,
                channel: channel.clone(),
                sigma_barn,
            });
        }
    }
    Ok(rows)
}

/// A neutron evaluation's MF3 sections, with elastic (MT2) and capture
/// (MT102) inside the resolved resonance range reconstructed from MF2 and
/// added to the MF3 background (`crate::endf_mf2`, as the multigroup build
/// does). In that range MF3 is only the background: Si-28's MT2 is zero below
/// 1.78 MeV, so the stored `neutron_si_elastic` read zero there, and with no
/// other channel open the neutron total too. A range that cannot be
/// reconstructed keeps the MF3 background, reported.
fn neutron_mf3_with_resonances(text: &str, z: u32, a: u32) -> Vec<crate::endf6::Tab1Section> {
    let mut sections = parse_mf3_sections(text);
    let get = |mt: u32| {
        sections
            .iter()
            .find(|s| s.mt == mt)
            .map(|s| s.table())
            .unwrap_or_default()
    };
    let ranges = crate::endf_mf2::parse_mf2(text);
    if ranges.is_empty() {
        return sections;
    }
    let Some((_, elastic, capture)) =
        crate::endf_mf2::augment_with_resonances(&ranges, &get(1), &get(2), &get(102))
    else {
        if ranges.iter().any(|r| r.lru == 1 && !r.is_supported()) {
            eprintln!(
                "srtc-data: Z={z} A={a}: resolved resonances not reconstructable; the stored \
                 elastic and capture are the MF3 background there"
            );
        }
        return sections;
    };
    for section in sections.iter_mut() {
        match section.mt {
            2 => {
                section.points = elastic.points.clone();
                section.interp = elastic.interp.clone();
            }
            102 => {
                section.points = capture.points.clone();
                section.interp = capture.interp.clone();
            }
            _ => {}
        }
    }
    sections
}

/// Whether MF3 `mt` repeats reactions that other sections of the same file
/// (`present`) already carry, so sampling both would count them twice:
///
/// - MT1 (total), MT3 (non-elastic) and MT203–207 (particle production):
///   always sums.
/// - MT4 (inelastic): the sum of the levels MT50–91 when the file gives them
///   (which share its channel); kept when it does not.
/// - MT18 (fission): the sum of MT19/20/21/38 when given; MT27 (absorption)
///   and MT101 (disappearance): sums of the capture-type MT102–117 (and
///   fission) when any of those is given.
/// - MT600–849, the (n,p)/(n,d)/(n,t)/(n,³He)/(n,α) partials by residual
///   level: dropped when the file gives their summary MT103–107, which is
///   kept. The two carry the same σ (Fe-56 at 14 MeV: MT103 0.128 b = Σ
///   MT600–649) and, here, the same nominal product, and until 2026-12 both
///   were sampled — every (n,p) … (n,α) reaction counted twice.
fn redundant_mf3_section(mt: u32, present: &BTreeSet<u32>) -> bool {
    let any = |lo: u32, hi: u32| present.range(lo..=hi).next().is_some();
    match mt {
        1 | 3 | 203..=207 => true,
        4 => any(50, 91),
        18 => [19, 20, 21, 38].iter().any(|m| present.contains(m)),
        27 => any(18, 21) || present.contains(&38) || any(102, 117),
        101 => any(102, 117),
        600..=649 => present.contains(&103),
        650..=699 => present.contains(&104),
        700..=749 => present.contains(&105),
        750..=799 => present.contains(&106),
        800..=849 => present.contains(&107),
        _ => false,
    }
}

/// Atom-fraction sum of several elements' σ(E) curves on the union of their
/// energy keys. Each curve is linear in E between its own points and zero
/// outside its own first..last key, so a threshold reaction contributes
/// nothing below its threshold and an element whose evaluation ends earlier
/// contributes nothing past its end.
fn mix_on_union_grid(parts: &[(f64, BTreeMap<i64, f64>)]) -> BTreeMap<i64, f64> {
    let mut keys: Vec<i64> = parts.iter().flat_map(|(_, m)| m.keys().copied()).collect();
    keys.sort_unstable();
    keys.dedup();
    let at = |m: &BTreeMap<i64, f64>, k: i64| -> f64 {
        let (Some((&k0, _)), Some((&k1, _))) = (m.first_key_value(), m.last_key_value()) else {
            return 0.0;
        };
        if k < k0 || k > k1 {
            return 0.0;
        }
        if let Some(v) = m.get(&k) {
            return *v;
        }
        let (&a, &ya) = m.range(..k).next_back().expect("k > first key");
        let (&b, &yb) = m.range(k..).next().expect("k < last key");
        ya + (yb - ya) * (k - a) as f64 / (b - a) as f64
    };
    keys.into_iter()
        .map(|k| (k, parts.iter().map(|(f, m)| f * at(m, k)).sum()))
        .collect()
}

fn build_photon_rows(
    catalog: &EndfCatalog,
    material: &CompendiumMaterial,
    fractions: &[&ElementFraction],
) -> Result<Vec<PhotonRow>> {
    // Per channel, each element's mass cross section [cm²/g] on its own grid,
    // with the element's WEIGHT fraction. A compound's mass attenuation is
    // Σ w_i (σ_i N_A / A_i) — mass fractions, because each term is already per
    // gram of that element. Weighting by atom fraction instead counted hydrogen
    // in polyethylene at 2/3 of the mass rather than 0.14, which put the 1D
    // stack's PE total 1.4-1.5x over NIST XCOM above 50 keV.
    let mut pe_parts: Vec<(f64, Vec<(f64, f64)>)> = Vec::new();
    let mut compton_parts: Vec<(f64, Vec<(f64, f64)>)> = Vec::new();
    let mut pair_parts: Vec<(f64, Vec<(f64, f64)>)> = Vec::new();

    for element in fractions {
        let shares = catalog.resolve_element("photo", element.z)?;
        let share = &shares[0];
        let text = read_dat_from_zip(&share.path)?;
        let sections = parse_mf23_photon_sections(&text);
        // Storage boundary, as in `build_hadronic_rows`: these become rows in
        // `em_photon.h5`.
        let thin = |t: &XsTable| thin_tab1_keeping_steps(&t.points, STORED_TAB1_POINTS);
        let w = element.weight_fraction;
        pe_parts.push((
            w,
            element_photon_curve(&thin(&sections.photoelectric_barn), element),
        ));
        compton_parts.push((
            w,
            element_photon_curve(&thin(&sections.compton_barn), element),
        ));
        pair_parts.push((w, element_photon_curve(&thin(&sections.pair_barn), element)));
    }

    // Each element is tabulated on its OWN energy grid, so the elements are
    // interpolated onto the union of their grids before summing — the same
    // disjoint-grid trap as the channels below. Summing raw points into one map
    // left every key holding only the element tabulated there, so a compound's
    // curve zig-zagged between "carbon only" and "hydrogen only" and PE's
    // photoelectric interpolated to ~0 above 30 keV (hydrogen's is ~1000x
    // smaller). A single-element material is unchanged by either fix.
    let pe = mix_element_curves(&pe_parts);
    let compton = mix_element_curves(&compton_parts);
    let pair = mix_element_curves(&pair_parts);

    // photoelectric (MT522), Compton (MT504) and pair (MT516) are each tabulated
    // on their *own* energy grid. Build the unified grid as the union, then
    // INTERPOLATE every channel onto it — using `get(...).unwrap_or(0.0)` here
    // instead would leave each row holding only the channel that happens to sit at
    // that exact energy, so `total` would zig-zag between single channels and any
    // interpolation of it collapses between the disjoint grids (e.g. Compton, which
    // dominates 0.1-10 MeV, would read ~0 at photoelectric-grid energies).
    let pe_curve = btree_to_curve(&pe);
    let compton_curve = btree_to_curve(&compton);
    let pair_curve = btree_to_curve(&pair);

    let mut energies: BTreeSet<i64> = BTreeSet::new();
    energies.extend(pe.keys().copied());
    energies.extend(compton.keys().copied());
    energies.extend(pair.keys().copied());

    let mut rows = Vec::new();
    for key in energies {
        let energy_mev = key as f64 / 1_000_000.0;
        let photoelectric = interp_curve(&pe_curve, energy_mev);
        let compton_val = interp_curve(&compton_curve, energy_mev);
        // Pair production is zero below the 2·m_e threshold; don't let the clamp
        // to the first tabulated point leak a spurious value below it.
        let pair_val = if energy_mev >= 1.022 {
            interp_curve(&pair_curve, energy_mev)
        } else {
            0.0
        };
        rows.push(PhotonRow {
            material_id: material.id,
            energy_mev,
            photoelectric_cm2_g: photoelectric,
            compton_cm2_g: compton_val,
            pair_cm2_g: pair_val,
            total_cm2_g: photoelectric + compton_val + pair_val,
        });
    }
    Ok(rows)
}

/// Number of energy points on the shared electron transport grid (~200 lepton
/// groups, matching Shield2Dose's lepton group count).
const ELECTRON_GRID_POINTS: usize = 200;
const ELECTRON_E_MIN_MEV: f64 = 1.0e-3;
const ELECTRON_E_MAX_MEV: f64 = 1.0e4;

/// Build the macroscopic elastic transport cross section curve for a material
/// by mixing per-element JENDL electro-atomic data (MF23 MT525 + MF26 MT525).
fn build_electron_scatter_rows(
    catalog: &EndfCatalog,
    material: &CompendiumMaterial,
    fractions: &[&ElementFraction],
) -> Result<Vec<ElectronScatterRow>> {
    if fractions.is_empty() {
        return Ok(Vec::new());
    }

    // Per-element parsed transport (barn) and mean cosine vs energy [eV].
    let mut element_data = Vec::new();
    for element in fractions {
        let shares = catalog.resolve_element("e", element.z)?;
        let share = &shares[0];
        let text = read_dat_from_zip(&share.path)?;
        let parsed = parse_electron_endf(&text);
        if parsed.transport_barn.is_empty() {
            continue;
        }
        element_data.push((
            element.weight_fraction,
            element.atom_fraction,
            element_atomic_mass(element.z),
            parsed,
        ));
    }
    if element_data.is_empty() {
        return Ok(Vec::new());
    }

    let log_min = ELECTRON_E_MIN_MEV.ln();
    let log_max = ELECTRON_E_MAX_MEV.ln();
    let mut rows = Vec::with_capacity(ELECTRON_GRID_POINTS);
    for i in 0..ELECTRON_GRID_POINTS {
        let t = i as f64 / (ELECTRON_GRID_POINTS - 1) as f64;
        let energy_mev = (log_min + t * (log_max - log_min)).exp();
        let energy_ev = energy_mev * 1.0e6;

        let mut transport_cm2_g = 0.0;
        let mut mu_bar_acc = 0.0;
        let mut atom_weight = 0.0;
        for (weight_fraction, atom_fraction, atomic_mass, parsed) in &element_data {
            let sigma_tr_barn = interp_loglin(&parsed.transport_barn, energy_ev);
            transport_cm2_g += weight_fraction * barn_to_cm2_g(sigma_tr_barn, *atomic_mass);
            let mu = interp_loglin(&parsed.mu_bar, energy_ev);
            mu_bar_acc += atom_fraction * mu;
            atom_weight += atom_fraction;
        }
        let mu_bar = if atom_weight > 0.0 {
            mu_bar_acc / atom_weight
        } else {
            0.0
        };
        rows.push(ElectronScatterRow {
            material_id: material.id,
            energy_mev,
            transport_cm2_g: transport_cm2_g.max(0.0),
            mu_bar,
        });
    }
    Ok(rows)
}

/// Log-energy / linear-value interpolation over a sorted (x, y) table.
fn interp_loglin(points: &[(f64, f64)], x: f64) -> f64 {
    if points.is_empty() {
        return 0.0;
    }
    if x <= points[0].0 {
        return points[0].1;
    }
    let last = points.len() - 1;
    if x >= points[last].0 {
        return points[last].1;
    }
    for window in points.windows(2) {
        let (x0, y0) = window[0];
        let (x1, y1) = window[1];
        if x0 <= x && x <= x1 {
            if x0 <= 0.0 || x1 <= 0.0 {
                let frac = (x - x0) / (x1 - x0);
                return y0 + frac * (y1 - y0);
            }
            let frac = (x.ln() - x0.ln()) / (x1.ln() - x0.ln());
            return y0 + frac * (y1 - y0);
        }
    }
    points[last].1
}

/// One element's photon cross section as a mass cross section [cm²/g of that
/// element] vs energy [MeV], dropping non-positive energies.
fn element_photon_curve(points: &[(f64, f64)], element: &ElementFraction) -> Vec<(f64, f64)> {
    let atomic_mass = element_atomic_mass(element.z);
    let mut curve: Vec<(f64, f64)> = points
        .iter()
        .map(|(energy_ev, sigma_barn)| {
            (
                energy_ev_to_mev(*energy_ev),
                barn_to_cm2_g(*sigma_barn, atomic_mass),
            )
        })
        .filter(|(energy_mev, _)| *energy_mev > 0.0)
        .collect();
    curve.sort_by(|a, b| a.0.total_cmp(&b.0));
    curve
}

/// Log-log interpolation of a sorted `(energy, value)` curve, clamped to the
/// ends. Photon cross sections are power laws between tabulated points (the
/// photoelectric falls ~E⁻³), so a linear interpolation across a sparse stretch
/// overshoots by an order of magnitude; a zero or negative endpoint falls back
/// to linear.
fn interp_loglog(curve: &[(f64, f64)], x: f64) -> f64 {
    if curve.is_empty() {
        return 0.0;
    }
    if x <= curve[0].0 {
        return curve[0].1;
    }
    for w in curve.windows(2) {
        let (x0, y0) = w[0];
        let (x1, y1) = w[1];
        if x <= x1 {
            if x1 == x0 {
                return y0;
            }
            if x0 > 0.0 && y0 > 0.0 && y1 > 0.0 {
                let t = (x / x0).ln() / (x1 / x0).ln();
                return y0 * (y1 / y0).powf(t);
            }
            return y0 + (y1 - y0) * (x - x0) / (x1 - x0);
        }
    }
    curve[curve.len() - 1].1
}

/// Σ wᵢ · curveᵢ(E) on the union of the elements' grids (keyed by integer eV,
/// as every photon map here is), each element interpolated log-log.
fn mix_element_curves(parts: &[(f64, Vec<(f64, f64)>)]) -> BTreeMap<i64, f64> {
    let keys: BTreeSet<i64> = parts
        .iter()
        .flat_map(|(_, c)| c.iter().map(|(e, _)| (e * 1_000_000.0) as i64))
        .collect();
    keys.into_iter()
        .map(|key| {
            let energy_mev = key as f64 / 1_000_000.0;
            let value = parts
                .iter()
                .filter(|(_, c)| !c.is_empty())
                .map(|(w, c)| w * interp_loglog(c, energy_mev))
                .sum();
            (key, value)
        })
        .collect()
}

/// Standard atomic weights [g/mol], indexed by Z (CIAAW abridged; conventional
/// values for elements without stable isotopes).
///
/// This is the **single** atomic-mass table for the whole workspace — the
/// multigroup path used to carry its own nine-element copy with a `2·Z`
/// fallback, which biased every macroscopic cross section outside those nine
/// elements. It feeds `barn_to_cm2_g`, so an error here scales σ [cm²/g]
/// directly.
///
/// It no longer selects evaluations: nuclide choice comes from
/// [`crate::isotopes`] via `EndfCatalog::resolve_element`. Consistency between
/// the two is enforced by `isotopes::validate`, which requires the
/// abundance-weighted mass to reproduce each entry here to within 0.1%.
pub fn element_atomic_mass(z: u32) -> f64 {
    static MASSES: [f64; 99] = [
        0.0, 1.008, 4.0026, 6.94, 9.0122, 10.81, 12.011, 14.007, 15.999, 18.998, 20.180, 22.990,
        24.305, 26.982, 28.085, 30.974, 32.06, 35.45, 39.95, 39.098, 40.078, 44.956, 47.867,
        50.942, 51.996, 54.938, 55.845, 58.933, 58.693, 63.546, 65.38, 69.723, 72.630, 74.922,
        78.971, 79.904, 83.798, 85.468, 87.62, 88.906, 91.224, 92.906, 95.95, 97.0, 101.07, 102.91,
        106.42, 107.87, 112.41, 114.82, 118.71, 121.76, 127.60, 126.90, 131.29, 132.91, 137.33,
        138.91, 140.12, 140.91, 144.24, 145.0, 150.36, 151.96, 157.25, 158.93, 162.50, 164.93,
        167.26, 168.93, 173.05, 174.97, 178.49, 180.95, 183.84, 186.21, 190.23, 192.22, 195.08,
        196.97, 200.59, 204.38, 207.2, 208.98, 209.0, 210.0, 222.0, 223.0, 226.0, 227.0, 232.04,
        231.04, 238.03, 237.0, 244.0, 243.0, 247.0, 247.0, 251.0,
    ];
    MASSES
        .get(z as usize)
        .copied()
        .filter(|m| *m > 0.0)
        // Beyond the table: A/Z ≈ 2.5 is a far better isotope hint than a constant.
        .unwrap_or(2.5 * z as f64)
}

pub fn resolve_run_material_ids(
    repo: &std::path::Path,
    material_names: &[&str],
) -> Result<Vec<u16>> {
    let compendium_dir = repo.join("data/compendium");
    let (materials, _) = load_compendium(
        &compendium_dir.join("materials.csv"),
        &compendium_dir.join("material_elements.csv"),
    )?;
    let mut ids = Vec::new();
    for name in material_names {
        let id = crate::synthesize::resolve_material_id(&materials, name)
            .with_context(|| format!("unknown run material {name}"))?;
        if !ids.contains(&id) {
            ids.push(id);
        }
    }
    Ok(ids)
}

/// True when the raw nuclear-data inputs needed to *synthesize* run / multigroup
/// libraries are present under `repo` (a source checkout). In a deployed runtime only
/// the pre-built HDF5 in the data dir exists — `repo` (`CARGO_MANIFEST_DIR`) doesn't —
/// so on-demand synthesis is impossible and a material the libraries lack is refused.
pub fn synthesis_inputs_available(repo: &std::path::Path) -> bool {
    repo.join("data/compendium/materials.csv").is_file()
}

pub fn ensure_run_libraries(
    repo: &std::path::Path,
    material_names: &[&str],
    out: &std::path::Path,
) -> Result<()> {
    let material_ids = resolve_run_material_ids(repo, material_names)?;
    ensure_run_libraries_for_ids(repo, &material_ids, out)
}

pub fn ensure_run_libraries_for_ids(
    repo: &std::path::Path,
    material_ids: &[u16],
    out: &std::path::Path,
) -> Result<()> {
    if out.join("hadronic.h5").is_file() && out.join("materials.h5").is_file() {
        // Rebuild when the existing library does not cover a requested material
        // (e.g. a simulation introduces a non-Al/Si shield). The rebuild spans
        // the union of previously-built and newly-requested materials so earlier
        // coverage is preserved; each material's real ENDF (any isotope) and MF6
        // yields are built via `process_run_libraries`.
        let built = read_run_materials_marker(out);
        let missing: Vec<u16> = material_ids
            .iter()
            .copied()
            .filter(|id| !built.contains(id))
            .collect();
        if missing.is_empty() {
            eprintln!(
                "srtc: pointwise cross-section library ready at {}",
                out.display()
            );
            return Ok(());
        }
        // A requested material isn't in the pre-built library. In a source checkout we
        // synthesize it on demand; in a deployed runtime the raw nuclear data isn't
        // present, so skip synthesis and let the analytic fallback cover it (the forward
        // dose model uses elemental stopping/attenuation for any compendium material).
        if !synthesis_inputs_available(repo) {
            anyhow::bail!(
                "the pointwise library at {} has no data for material(s) {:?}, and the \
                 evaluated nuclear data needed to build them is not available here (a deployed \
                 install). Rebuild the library with those materials on a source checkout; SRTC \
                 does not substitute another material's data",
                out.display(),
                missing
            );
        }
        let mut union = built;
        union.extend_from_slice(material_ids);
        union.sort_unstable();
        union.dedup();
        eprintln!(
            "srtc: pointwise library at {} missing material(s) {:?}; rebuilding for {} materials",
            out.display(),
            missing,
            union.len()
        );
        return process_run_libraries(repo, &union, out);
    }
    if !synthesis_inputs_available(repo) {
        anyhow::bail!(
            "no pre-built pointwise library at {} and the evaluated nuclear data needed to \
             build one is not available here; SRTC has no built-in substitute",
            out.display()
        );
    }
    process_run_libraries(repo, material_ids, out)
}

#[cfg(test)]
mod hadronic_mixing_tests {
    use super::*;

    #[test]
    fn every_element_is_interpolated_onto_the_union_grid() {
        // Element A tabulated at 10/30 MeV, B at 20/40 MeV: at every key both
        // contribute (A interpolated at 20, B at 30), and each is zero outside
        // its own range (B at 10, A at 40).
        let a: BTreeMap<i64, f64> = [(10_000_000, 1.0), (30_000_000, 3.0)].into_iter().collect();
        let b: BTreeMap<i64, f64> = [(20_000_000, 10.0), (40_000_000, 20.0)]
            .into_iter()
            .collect();
        let mix = mix_on_union_grid(&[(0.5, a), (0.5, b)]);
        let v = |mev: i64| mix[&(mev * 1_000_000)];
        assert!((v(10) - 0.5).abs() < 1e-12);
        assert!((v(20) - (0.5 * 2.0 + 0.5 * 10.0)).abs() < 1e-12);
        assert!((v(30) - (0.5 * 3.0 + 0.5 * 15.0)).abs() < 1e-12);
        assert!((v(40) - 10.0).abs() < 1e-12);
    }
}

#[cfg(test)]
mod redundant_mf3_tests {
    use super::*;

    #[test]
    fn summaries_and_partials_are_never_both_sampled() {
        // Fe-56 (JENDL-5) carries both MT103 and MT600–649, MT4 and MT51–91.
        let fe56: BTreeSet<u32> = [1, 2, 3, 4, 5, 16, 51, 52, 91, 102, 103, 104, 107]
            .into_iter()
            .chain(600..=649)
            .chain(650..=699)
            .chain(800..=849)
            .collect();
        for mt in [1, 3, 4, 600, 649, 650, 699, 800, 849] {
            assert!(redundant_mf3_section(mt, &fe56), "MT{mt} is a duplicate");
        }
        for mt in [2, 5, 16, 51, 91, 102, 103, 104, 107] {
            assert!(!redundant_mf3_section(mt, &fe56), "MT{mt} is sampled");
        }
        // Without its components a summary is the only carrier: kept.
        let sparse: BTreeSet<u32> = [1, 2, 4, 102, 600, 601].into_iter().collect();
        assert!(!redundant_mf3_section(4, &sparse));
        assert!(!redundant_mf3_section(600, &sparse));
    }
}

#[cfg(test)]
mod photon_mixing_tests {
    use super::*;

    fn element(z: u32, weight_fraction: f64, atom_fraction: f64) -> ElementFraction {
        ElementFraction {
            material_id: 0,
            element: String::new(),
            z,
            weight_fraction,
            atom_fraction,
            atom_density_atoms_b_cm: 0.0,
        }
    }

    /// Two elements tabulated on disjoint grids must BOTH contribute at every
    /// point of the union — the regression was each key holding only the
    /// element tabulated exactly there.
    #[test]
    fn elements_on_disjoint_grids_are_interpolated_before_summing() {
        let a = vec![(1.0, 8.0), (4.0, 0.125)]; // 8 E⁻³: a straight log-log line
        let b = vec![(2.0, 1.0), (3.0, 1.0)]; // flat 1
        let mixed = mix_element_curves(&[(0.5, a), (0.5, b)]);
        assert_eq!(mixed.len(), 4, "the union of both grids");
        for (key, value) in mixed {
            let e = key as f64 / 1.0e6;
            // a is exact on its power law at b's points (2 and 3 MeV) — a linear
            // interpolation would read 5.4 at 2 MeV against the true 1.0.
            let want = 0.5 * 8.0 / e.powi(3) + 0.5 * 1.0;
            assert!(
                (value - want).abs() < 1e-9 * want.max(1.0),
                "E={e}: {value} != {want}"
            );
        }
    }

    /// The weights are MASS fractions. Polyethylene (CH2): carbon is 0.857 of
    /// the mass but 1/3 of the atoms, and each element's curve is already per
    /// gram of that element, so the compound is 0.857·C + 0.143·H.
    #[test]
    fn compound_mass_attenuation_uses_weight_fractions() {
        let (c, h) = (element(6, 0.857, 1.0 / 3.0), element(1, 0.143, 2.0 / 3.0));
        // Same σ per atom for both, so per gram they differ by 1/A only.
        let pts = vec![(1.0e6, 1.0), (2.0e6, 1.0)];
        let (cc, hc) = (
            element_photon_curve(&pts, &c),
            element_photon_curve(&pts, &h),
        );
        let mixed = mix_element_curves(&[
            (c.weight_fraction, cc.clone()),
            (h.weight_fraction, hc.clone()),
        ]);
        let at_1mev = mixed[&1_000_000];
        let want = 0.857 * cc[0].1 + 0.143 * hc[0].1;
        assert!((at_1mev - want).abs() < 1e-12 * want, "{at_1mev} != {want}");
        let atom_weighted = cc[0].1 / 3.0 + 2.0 * hc[0].1 / 3.0;
        assert!(
            atom_weighted / at_1mev > 1.4,
            "the atom-fraction form should read high"
        );
    }
}

#[cfg(test)]
mod neutron_nonelastic_tests {
    use super::*;

    fn repo() -> &'static std::path::Path {
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .expect("workspace root")
    }

    fn iron() -> ElementFraction {
        ElementFraction {
            material_id: 0,
            element: "Fe".to_string(),
            z: 26,
            weight_fraction: 1.0,
            atom_fraction: 1.0,
            atom_density_atoms_b_cm: 0.0,
        }
    }

    /// Natural iron's nuclides behind `neutron_fe_misc`, or `None` (test
    /// skipped) without the JENDL-5 neutron store on disk.
    fn iron_neutron_nuclides() -> Option<Vec<NonelasticNuclide>> {
        if !repo().join("data/reference/endf/jendl-5/n").is_dir() {
            eprintln!("no JENDL-5 neutron store on disk; skipping");
            return None;
        }
        let catalog = EndfCatalog::for_selection(repo(), LibrarySelection::Jendl5);
        let fe = iron();
        let mut by_mt =
            load_channel_nuclides(&catalog, "neutron", &[&fe], &[ZAP_NEUTRON, ZAP_PROTON])
                .expect("iron neutron MF6 channels");
        Some(by_mt.remove(&MT_NONELASTIC).expect("iron neutron MT5"))
    }

    fn at(rows: &[Mf6LawRow], e: f64) -> f64 {
        let curve: Vec<(f64, f64)> = rows.iter().map(|r| (r.energy_mev, r.value)).collect();
        interp_curve(&curve, e)
    }

    /// The neutron non-elastic channel carries JENDL-5's own MF6 MT5 product
    /// multiplicities. Reference values read from `n_026-Fe-56_2631.dat`
    /// (MF6 MT5 yield TAB1s, ZAP 1 and 1001) by an independent reader:
    /// neutrons 1.8087 / 2.5093 and protons 0.7383 / 1.2088 at 50 / 100 MeV.
    /// Until 2026-12 this channel had no MF6 rows at all for neutrons and
    /// emitted one neutron at 0.55·E.
    #[test]
    fn iron_neutron_mt5_yields_match_jendl() {
        let Some(nuclides) = iron_neutron_nuclides() else {
            return;
        };
        let fe56 = nuclides
            .iter()
            .find(|n| n.name.starts_with("Fe-56"))
            .expect("Fe-56 carries neutron MT5");
        for (zap, e, want) in [
            (ZAP_NEUTRON, 50.0, 1.8087),
            (ZAP_NEUTRON, 100.0, 2.5093),
            (ZAP_PROTON, 50.0, 0.7383),
            (ZAP_PROTON, 100.0, 1.2088),
        ] {
            let got = interp_curve(fe56.yield_curve(zap).expect("yield"), e);
            assert!(
                (got / want - 1.0).abs() < 2e-3,
                "Fe-56 zap {zap} at {e} MeV: {got} vs JENDL {want}"
            );
        }

        // Natural iron (92% Fe-56) mixed by σ_MT5: within a few percent of Fe-56.
        let n = mixed_yield_rows(&nuclides, "neutron", "fe", 5, ZAP_NEUTRON, "neutron");
        let p = mixed_yield_rows(&nuclides, "neutron", "fe", 5, ZAP_PROTON, "proton");
        assert!(n.iter().all(|r| r.channel == "neutron_fe_misc"));
        assert!(p.iter().all(|r| r.channel == "neutron_fe_misc"));
        for (rows, e, want) in [
            (&n, 50.0, 1.8087),
            (&n, 100.0, 2.5093),
            (&p, 50.0, 0.7383),
            (&p, 100.0, 1.2088),
        ] {
            let got = at(rows, e);
            assert!(
                (got / want - 1.0).abs() < 0.05,
                "natural Fe {} at {e} MeV: {got} vs Fe-56 {want}",
                rows[0].product
            );
        }
    }

    /// The neutron channel's emission spectra are JENDL-5's angle-integrated
    /// ones: at 100 MeV, Fe-56 emits 29.4% of its MT5 neutrons above 10 MeV
    /// (mean 14.0 MeV) and 38.1% of its protons (mean 16.2 MeV), integrating
    /// f(μ, E') over the file's cosine grid by trapezoid (independent reader).
    #[test]
    fn iron_neutron_mt5_spectra_match_jendl() {
        let Some(nuclides) = iron_neutron_nuclides() else {
            return;
        };
        for (zap, product, frac_want, mean_want) in [
            (ZAP_NEUTRON, "neutron", 0.294, 14.03),
            (ZAP_PROTON, "proton", 0.381, 16.17),
        ] {
            let rows = mixed_spectrum_rows(&nuclides, "neutron", "fe", 5, zap, product)
                .expect("spectra")
                .expect("emitters");
            let e_in = rows
                .iter()
                .map(|r| r.incident_mev)
                .min_by(|a, b| (a - 100.0).abs().total_cmp(&(b - 100.0).abs()))
                .unwrap();
            assert!(
                (e_in - 100.0).abs() < 1.0,
                "{product}: nearest table {e_in}"
            );
            let pts: Vec<(f64, f64)> = rows
                .iter()
                .filter(|r| r.incident_mev == e_in)
                .map(|r| (r.secondary_mev, r.density))
                .collect();
            let (mut area, mut above, mut first) = (0.0, 0.0, 0.0);
            for w in pts.windows(2) {
                let ((x0, f0), (x1, f1)) = (w[0], w[1]);
                let a = 0.5 * (f0 + f1) * (x1 - x0);
                area += a;
                first += (x1 - x0) * (f0 * (2.0 * x0 + x1) + f1 * (x0 + 2.0 * x1)) / 6.0;
                if x0 >= 10.0 {
                    above += a;
                }
            }
            let (frac, mean) = (above / area, first / area);
            // Natural iron is 92% Fe-56; the thinned mixture keeps 1%.
            assert!(
                (frac - frac_want).abs() < 0.03,
                "{product}: {frac:.3} above 10 MeV vs Fe-56 {frac_want}"
            );
            assert!(
                (mean / mean_want - 1.0).abs() < 0.08,
                "{product}: mean {mean:.2} MeV vs Fe-56 {mean_want}"
            );
        }
    }

    fn mean_of(pts: &[(f64, f64)]) -> f64 {
        let (mut a, mut m) = (0.0, 0.0);
        for w in pts.windows(2) {
            let ((x0, f0), (x1, f1)) = (w[0], w[1]);
            a += 0.5 * (f0 + f1) * (x1 - x0);
            m += (x1 - x0) * (f0 * (2.0 * x0 + x1) + f1 * (x0 + 2.0 * x1)) / 6.0;
        }
        m / a
    }

    /// The cosine distribution exp(κμ) reproduces the mean it was solved for,
    /// isotropic through strongly forward.
    #[test]
    fn cosine_distribution_keeps_its_mean() {
        for want in [-0.4, 0.0, 0.08, 0.35, 0.7, 0.84, 0.95, 0.99] {
            let pts = cosine_points(kappa_for_mean_cosine(want), TWO_BODY_MU_POINTS);
            let got = mean_of(&pts);
            assert!((got - want).abs() < 1e-4, "mean cosine {got} for {want}");
        }
    }

    /// Iron elastic: the stored E'/E has the two-body mean
    /// (1 + A² + 2A⟨μ⟩)/(A+1)² with Fe-56's MF4 ⟨μ⟩_CM — 0.0773 at 1 MeV,
    /// 0.707 at 5 MeV, 0.834 at 14 MeV (independent reader) — i.e. E'/E =
    /// 0.968 / 0.990 / 0.994, not the 0.9 it was.
    #[test]
    fn iron_elastic_ratio_is_two_body() {
        if !repo().join("data/reference/endf/jendl-5/n").is_dir() {
            return;
        }
        let catalog = EndfCatalog::for_selection(repo(), LibrarySelection::Jendl5);
        let fe = iron();
        let rows = neutron_two_body_spectra(&catalog, &[&fe], "fe").expect("two-body");
        let at = |channel: &str, e: f64| -> (f64, Vec<(f64, f64)>) {
            let e_in = rows
                .iter()
                .filter(|r| r.channel == channel)
                .map(|r| r.incident_mev)
                .min_by(|a, b| (a - e).abs().total_cmp(&(b - e).abs()))
                .unwrap();
            let pts = rows
                .iter()
                .filter(|r| r.channel == channel && r.incident_mev == e_in)
                .map(|r| (r.secondary_mev, r.density))
                .collect();
            (e_in, pts)
        };
        let a = 55.454_f64; // Fe-56 AWR
        for (e, mu) in [(1.0, 0.0773), (5.0, 0.707), (14.0, 0.834)] {
            let (e_in, pts) = at("neutron_fe_elastic", e);
            assert!((e_in / e - 1.0).abs() < 0.03);
            let want = (1.0 + a * a + 2.0 * a * mu) / ((a + 1.0) * (a + 1.0));
            let got = mean_of(&pts);
            // Natural iron: Fe-54/57/58 (8%) have their own ⟨μ⟩ and mass.
            assert!(
                (got - want).abs() < 2e-3,
                "elastic E'/E at {e} MeV: {got} vs {want}"
            );
            assert!(
                pts.iter().all(|p| p.0 <= 1.0 + 1e-9),
                "elastic gains energy"
            );
        }
        // Discrete inelastic at 14 MeV: every level loses at least the first
        // level's 0.847 MeV, and none more than the incident energy.
        let (_, pts) = at("neutron_fe_inelastic", 14.0);
        let x = mean_of(&pts);
        assert!(
            x < 1.0 - 0.8 / 14.0 && x > 0.3,
            "inelastic E'/E at 14 MeV: {x}"
        );
    }

    /// The other single-MT channels take their products from MF6 too:
    /// (n,2n) emits two neutrons, (n,np) a neutron and a proton, MT91 one
    /// neutron — on every energy where the channel is open (a yield TAB1 of
    /// just threshold / 20 / 200 MeV, with σ zero at both ends, once read
    /// 0.75 for MT91 at 15 MeV).
    #[test]
    fn iron_neutron_single_mt_channels_carry_mf6_multiplicities() {
        if !repo().join("data/reference/endf/jendl-5/n").is_dir() {
            return;
        }
        let catalog = EndfCatalog::for_selection(repo(), LibrarySelection::Jendl5);
        let fe = iron();
        let by_mt = load_channel_nuclides(&catalog, "neutron", &[&fe], &[ZAP_NEUTRON, ZAP_PROTON])
            .expect("iron neutron MF6 channels");
        for (mt, zap, product, want) in [
            (16, ZAP_NEUTRON, "neutron", 2.0),
            (28, ZAP_NEUTRON, "neutron", 1.0),
            (28, ZAP_PROTON, "proton", 1.0),
            (91, ZAP_NEUTRON, "neutron", 1.0),
        ] {
            let nuclides = by_mt.get(&mt).unwrap_or_else(|| panic!("MT{mt} has MF6"));
            let rows = mixed_yield_rows(nuclides, "neutron", "fe", mt, zap, product);
            assert!(!rows.is_empty());
            for r in &rows {
                assert!(
                    (r.value - want).abs() < 1e-6,
                    "MT{mt} {product} yield {} at {} MeV",
                    r.value,
                    r.energy_mev
                );
            }
        }
    }

    /// Inside the resolved range the stored neutron elastic is MF2 + MF3, not
    /// the MF3 background alone (zero for Si-28 below 1.78 MeV).
    #[test]
    fn silicon_elastic_includes_resolved_resonances() {
        if !repo().join("data/reference/endf/jendl-5/n").is_dir() {
            return;
        }
        let catalog = EndfCatalog::for_selection(repo(), LibrarySelection::Jendl5);
        let share = catalog
            .resolve_element("n", 14)
            .expect("Si")
            .into_iter()
            .find(|s| s.a == 28)
            .expect("Si-28");
        let text = read_dat_from_zip(&share.path).expect("Si-28");
        let mean = |pts: &[(f64, f64)]| {
            let sel: Vec<f64> = pts
                .iter()
                .filter(|p| (0.2e6..0.45e6).contains(&p.0))
                .map(|p| p.1)
                .collect();
            sel.iter().sum::<f64>() / sel.len().max(1) as f64
        };
        let mf3 = parse_mf3_sections(&text)
            .into_iter()
            .find(|s| s.mt == 2)
            .unwrap();
        let full = neutron_mf3_with_resonances(&text, 14, 28)
            .into_iter()
            .find(|s| s.mt == 2)
            .unwrap();
        assert!(
            mean(&mf3.points) < 0.1,
            "MF3 background {}",
            mean(&mf3.points)
        );
        assert!(
            mean(&full.points) > 1.0,
            "reconstructed {}",
            mean(&full.points)
        );
    }

    /// Both nucleon spectra exist for the neutron channel, are unit-area at
    /// every incident energy, and emit (almost) nothing above E.
    #[test]
    fn iron_neutron_mt5_spectra_are_normalised() {
        let Some(nuclides) = iron_neutron_nuclides() else {
            return;
        };
        for (zap, product) in [(ZAP_NEUTRON, "neutron"), (ZAP_PROTON, "proton")] {
            let rows = mixed_spectrum_rows(&nuclides, "neutron", "fe", 5, zap, product)
                .expect("spectra")
                .expect("emitters");
            let mut incident: Vec<f64> = rows.iter().map(|r| r.incident_mev).collect();
            incident.dedup();
            assert!(
                incident.len() > 10,
                "{product}: {} incident energies",
                incident.len()
            );
            for e_in in incident {
                let pts: Vec<(f64, f64)> = rows
                    .iter()
                    .filter(|r| r.incident_mev == e_in)
                    .map(|r| (r.secondary_mev, r.density))
                    .collect();
                let area: f64 = pts
                    .windows(2)
                    .map(|w| 0.5 * (w[0].1 + w[1].1) * (w[1].0 - w[0].0))
                    .sum();
                assert!(
                    (area - 1.0).abs() < 0.02,
                    "{product} at {e_in} MeV: area {area}"
                );
                // Between two of a nuclide's tables the density is interpolated
                // linearly in E, so a little of the upper table's reach shows
                // above E; nothing more.
                let above: f64 = pts
                    .windows(2)
                    .filter(|w| w[0].0 >= e_in * 1.01 + 1.0)
                    .map(|w| 0.5 * (w[0].1 + w[1].1) * (w[1].0 - w[0].0))
                    .sum();
                assert!(
                    above < 0.02,
                    "{product} at {e_in} MeV: {above} of the area above E"
                );
            }
        }
    }
}
