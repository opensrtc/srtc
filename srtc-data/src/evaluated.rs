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
    read_dat_from_zip, subsample_tab1, XsTable, STORED_TAB1_POINTS,
};
use crate::endf_catalog::{projectile_folder, EndfCatalog, LibrarySelection};
use crate::endf_mf6::{parse_mf6_spectra, parse_mf6_yields};
use crate::synthesize::{
    default_products_for_channels, material_label, merge_photons, merge_reactions,
};
use crate::tendl::mt_to_channel;
use crate::types::{
    CompendiumMaterial, ElectronScatterRow, ElementFraction, Mf6LawRow, Mf6SpectrumRow, PhotonRow,
    PhysicsBundle, ReactionRow,
};

/// ENDF MT for the lumped non-elastic channel (proton evaluations route the
/// (p,xn)/(p,xp) cascade through MT5; its MF6 carries the secondary yields).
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
    process_run_libraries_with_selection(repo, material_ids, out, LibrarySelection::default())
}

pub fn process_run_libraries_with_selection(
    repo: &std::path::Path,
    material_ids: &[u16],
    out: &std::path::Path,
    library: LibrarySelection,
) -> Result<()> {
    let compendium_dir = repo.join("data/compendium");
    let (materials, elements) = load_compendium(
        &compendium_dir.join("materials.csv"),
        &compendium_dir.join("material_elements.csv"),
    )?;
    let catalog = EndfCatalog::for_selection(repo, library);
    eprintln!("srtc-data: using nuclear data library: {}", library.label());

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
    // Proton and neutron data above the evaluated 200 MeV top (Geant4 tables);
    // see `crate::hadron_he`. Required: without it the runtime would fall back
    // to the heavy-ion model there.
    let high_energy = crate::hadron_he::HadronHe::load(repo)?;
    // Light-ion and heavy-ion reactions (Geant4 tables); see `crate::ion_frag`.
    let ions = crate::ion_frag::IonFrag::load(repo)?;

    // No seed rows: `data/xs_sample` holds 4-point placeholders. Photon and
    // hadronic data below come from the evaluated (ENDF) files for each run
    // material and nothing else.

    for &material_id in material_ids {
        let Some(material) = materials.iter().find(|row| row.id == material_id) else {
            continue;
        };
        let fractions: Vec<_> = elements
            .iter()
            .filter(|row| row.material_id == material_id)
            .collect();
        let label = material_label(material);
        for projectile in EVALUATED_PROJECTILES {
            if *projectile == "photon" {
                let rows = build_photon_rows(&catalog, material, &fractions)?;
                merge_photons(&mut photons, rows);
                continue;
            }
            let rows = build_hadronic_rows(&catalog, material, &fractions, &label, projectile)?;
            merge_reactions(&mut reactions, rows);
            // Appended, not merged: merge_reactions replaces every row of this
            // (material, projectile) pair, which would drop the evaluated channels.
            // The `_g4he` channel is zero up to 200 MeV, so it cannot overlap an
            // evaluation that stops at or below 200 MeV (JENDL-5's cap). An
            // evaluation that stops lower leaves a gap; one that ran higher
            // would be double-counted — nothing here checks either.
            let he = high_energy.material_rows(projectile, material.id, &label, &fractions);
            reactions.extend(he.reactions);
            products.extend(he.products);
            mf6.extend(he.yields);
            mf6_spectra.extend(he.spectra);

            // Energy-dependent secondary yields from MF6 (currently the
            // proton→neutron production rate from the non-elastic MT5 channel).
            if *projectile == "proton" {
                // Secondary yields + emission spectra for the transported light
                // ejectiles: neutron (p,xn) and the secondary-proton (p,xp) cascade.
                for &(zap, product) in &[(ZAP_NEUTRON, "neutron"), (ZAP_PROTON, "proton")] {
                    match build_mf6_yield_rows(&catalog, &fractions, &label, zap, product) {
                        Ok(rows) => mf6.extend(rows),
                        Err(err) => eprintln!(
                            "srtc-data: MF6 proton→{product} yields unavailable for material {} ({err:#})",
                            material.id
                        ),
                    }
                    match build_mf6_spectrum_rows(&catalog, &fractions, &label, zap, product) {
                        Ok(rows) => mf6_spectra.extend(rows),
                        Err(err) => eprintln!(
                            "srtc-data: MF6 proton→{product} spectra unavailable for material {} ({err:#})",
                            material.id
                        ),
                    }
                }
            }
        }
        for projectile in ions.projectiles() {
            let r = ions.material_rows(&projectile, material.id, &label, &fractions);
            reactions.extend(r.reactions);
            products.extend(r.products);
            mf6.extend(r.yields);
            mf6_spectra.extend(r.spectra);
        }
        match build_electron_scatter_rows(&catalog, material, &fractions) {
            Ok(rows) => electron_scatter.extend(rows),
            Err(err) => eprintln!(
                "srtc-data: electron transport data unavailable for material {} ({err:#})",
                material.id
            ),
        }
    }

    // Nominal products for the evaluated channels; `_g4he` / `_g4ion` channels
    // are skipped there because their products were written explicitly above.
    if products.is_empty() {
        products = default_products_for_channels(&reactions);
    } else {
        products.extend(default_products_for_channels(&reactions));
    }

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
    crate::pipeline::write_pointwise_provider_evaluated(out, library.label());
    write_run_materials_marker(out, material_ids)?;
    eprintln!(
        "srtc-data: wrote evaluated pointwise library for {} run material(s) to {}",
        material_ids.len(),
        out.display()
    );
    Ok(())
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

/// Read the proton→`zap` yield curve `y(E)` [(MeV, multiplicity)] for a single
/// element from its proton MF6 MT5 evaluation, using the dominant stable isotope.
/// Returns `None` when no proton evaluation / requested product exists.
fn element_yield_curve(catalog: &EndfCatalog, z: u32, zap: i64) -> Option<Vec<(f64, f64)>> {
    let folder = projectile_folder("proton")?;
    // Leading (most abundant) share. Phase 2 follow-up: average the yield over
    // the natural mixture rather than taking the dominant nuclide's curve.
    let shares = catalog.resolve_element(folder, z).ok()?;
    let share = shares.first()?;
    let text = read_dat_from_zip(&share.path).ok()?;
    let yields = parse_mf6_yields(&text, MT_NONELASTIC);
    let product = yields.iter().find(|p| p.zap == zap)?;
    let curve: Vec<(f64, f64)> = product
        .yield_pairs
        .iter()
        .filter_map(|&(e_ev, y)| {
            let e = energy_ev_to_mev(e_ev);
            (e > 0.0).then_some((e, y))
        })
        .collect();
    (!curve.is_empty()).then_some(curve)
}

/// Build the proton→`product` (ZA `zap`) yield curve for a material's
/// non-elastic ("misc") channel from ENDF MF6 MT5, as `Mf6LawRow`s feeding the
/// runtime energy-dependent secondary multiplicity (e.g. neutron and the (p,xp)
/// secondary-proton cascade).
///
/// Works for **any material / isotope**: each constituent element contributes
/// its own evaluation (dominant stable isotope via the ENDF catalog), combined
/// on a shared energy grid weighted by atom fraction. Single-element materials
/// (Al, Si) reduce to that element's curve exactly; alloys/compounds (Fe, W,
/// stainless, polyethylene, …) get a representative atom-fraction-weighted yield.
/// Elements lacking a proton evaluation are skipped.
fn build_mf6_yield_rows(
    catalog: &EndfCatalog,
    fractions: &[&ElementFraction],
    label: &str,
    zap: i64,
    product: &str,
) -> Result<Vec<Mf6LawRow>> {
    // Per-element (atom_fraction, yield curve).
    let mut elem_curves: Vec<(f64, Vec<(f64, f64)>)> = Vec::new();
    for element in fractions {
        if element.atom_fraction <= 0.0 {
            continue;
        }
        if let Some(curve) = element_yield_curve(catalog, element.z, zap) {
            elem_curves.push((element.atom_fraction, curve));
        }
    }
    if elem_curves.is_empty() {
        return Ok(Vec::new());
    }

    // Shared energy grid = union of all elements' grid points.
    let mut grid: Vec<f64> = elem_curves
        .iter()
        .flat_map(|(_, c)| c.iter().map(|p| p.0))
        .collect();
    grid.sort_by(|a, b| a.total_cmp(b));
    grid.dedup();

    let total_w: f64 = elem_curves.iter().map(|(w, _)| *w).sum();
    let channel = mt_to_channel("proton", label, MT_NONELASTIC);
    let mut rows = Vec::with_capacity(grid.len());
    for &energy_mev in &grid {
        let y = elem_curves
            .iter()
            .map(|(w, c)| w * interp_curve(c, energy_mev))
            .sum::<f64>()
            / total_w.max(f64::MIN_POSITIVE);
        rows.push(Mf6LawRow {
            channel: channel.clone(),
            product: product.to_string(),
            law: 7,
            energy_mev,
            value: y,
        });
    }
    Ok(rows)
}

/// Build the proton→`product` (ZA `zap`) emission spectra (MF6 LAW=7) for a
/// material's non-elastic channel as `Mf6SpectrumRow`s. Uses the dominant
/// element's evaluation (representative secondary-energy shape; exact for
/// single-element run materials). The runtime samples a secondary energy from
/// these distributions instead of the crude `energy_fraction`.
fn build_mf6_spectrum_rows(
    catalog: &EndfCatalog,
    fractions: &[&ElementFraction],
    label: &str,
    zap: i64,
    product: &str,
) -> Result<Vec<Mf6SpectrumRow>> {
    let Some(dominant) = fractions.iter().max_by(|a, b| {
        a.atom_fraction
            .partial_cmp(&b.atom_fraction)
            .unwrap_or(std::cmp::Ordering::Equal)
    }) else {
        return Ok(Vec::new());
    };
    let folder = projectile_folder("proton").context("proton folder")?;
    // Leading share of the dominant element; see element_yield_curve.
    let shares = catalog.resolve_element(folder, dominant.z)?;
    let Some(share) = shares.first() else {
        return Ok(Vec::new());
    };
    let text = read_dat_from_zip(&share.path)?;
    let spectra = parse_mf6_spectra(&text, MT_NONELASTIC, &[zap]);
    let Some(found) = spectra.iter().find(|p| p.zap == zap) else {
        return Ok(Vec::new());
    };
    let channel = mt_to_channel("proton", label, MT_NONELASTIC);
    let mut rows = Vec::new();
    for inc in &found.incident {
        let incident_mev = energy_ev_to_mev(inc.incident_ev);
        if incident_mev <= 0.0 {
            continue;
        }
        for &(e_prime_ev, density) in &inc.secondary {
            let secondary_mev = energy_ev_to_mev(e_prime_ev);
            if secondary_mev < 0.0 || density < 0.0 {
                continue;
            }
            rows.push(Mf6SpectrumRow {
                channel: channel.clone(),
                product: product.to_string(),
                incident_mev,
                secondary_mev,
                density,
            });
        }
    }
    Ok(rows)
}

/// Evaluated MF3 reaction channels for one material and projectile, σ in barn
/// per atom of the mixture (atom-fraction sum over elements; leading isotope of
/// each element only).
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
        // Charged-particle folders don't cover every element (e.g. no proton data
        // for S anywhere in JENDL-5/ENDF-B). Dropping a minor constituent's
        // reaction channels beats failing the whole material build — stopping
        // power (which dominates dose) still covers the full composition.
        let zip = match catalog
            .resolve_element(folder, element.z)
            .map(|s| s[0].path.clone())
        {
            Ok(zip) => zip,
            Err(err) => {
                eprintln!(
                    "srtc-data: no {label} {projectile} reaction data for {} (Z={}) in material {} — skipping this element ({err:#})",
                    element.element, element.z, material.id
                );
                continue;
            }
        };
        let text = read_dat_from_zip(&zip)?;
        let sections = parse_mf3_sections(&text);
        for section in sections {
            // Redundant sum channels: sampling them double-counts real reactions.
            // MT=1: total = elastic + all reactions
            // MT=3: non-elastic total = MT=1 - MT=2
            // MT=4: inelastic total = sum of discrete levels MT=51-91 + MT=91
            // MT=203-207: particle-production sum cross-sections
            if matches!(section.mt, 1 | 3 | 4 | 203 | 204 | 205 | 206 | 207) {
                continue;
            }
            let channel = mt_to_channel(projectile, label, section.mt);
            // Within a single element's ENDF section, duplicate energies encode
            // step functions: e.g. (20 MeV, σ) then (20 MeV, 0) means σ→0 at 20
            // MeV. Use insert (last-value-wins) per element, then scale and sum
            // into the cross-element channel_map.
            let mut element_points: BTreeMap<i64, f64> = BTreeMap::new();
            // Storage boundary: these points become rows in `hadronic.h5`.
            // Parsing is faithful now, so the thinning happens here instead —
            // same function, same budget, so the library is unchanged.
            for (energy_ev, sigma_barn) in subsample_tab1(&section.points, STORED_TAB1_POINTS) {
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
                    .push((element.atom_fraction, element_points));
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
        let thin = |t: &XsTable| subsample_tab1(&t.points, STORED_TAB1_POINTS);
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
