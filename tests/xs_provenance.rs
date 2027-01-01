//! Cross-section provenance: which nuclide evaluation backs each material.
//!
//! All three transport stacks now resolve nuclides through the single
//! `EndfCatalog::resolve_element` seam, so they cannot disagree about which
//! nuclide an element means. These tests pin that resolution so Phase 2 (full
//! natural mixtures) produces a visible, reviewed diff rather than a silent
//! shift in every transport result.
//!
//! What they guard against, historically: the multigroup build asked for
//! `A = 0` ("the natural element"), and because no such evaluation exists in
//! the `n` / `p` sublibraries the catalog fell through to the lowest mass
//! number on disk — Al-26, Fe-54, W-178. The pointwise build asked for the
//! rounded natural atomic mass, which lands on radioactive or minor isotopes
//! for ~20 elements.

use srtc_data::LibrarySelection;
use std::path::Path;

fn repo() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR"))
}

/// Skip when the raw ENDF tree is absent (CI fast tier, deployed runtime).
fn endf_available() -> bool {
    repo().join("data/reference/endf/jendl-5/n").is_dir()
}

fn rows_for(materials: &[&str]) -> Vec<srtc_data::provenance::ProvenanceRow> {
    let ids = srtc_data::resolve_run_material_ids(repo(), materials).expect("resolving materials");
    srtc_data::material_provenance(repo(), &ids, LibrarySelection::default())
        .expect("resolving provenance")
}

fn nuclide(
    rows: &[srtc_data::provenance::ProvenanceRow],
    element: &str,
    sublibrary: &str,
) -> Option<u32> {
    rows.iter()
        .find(|r| r.element == element && r.sublibrary == sublibrary)
        .and_then(|r| r.resolved_mass_number)
}

/// The electron and photon sublibraries genuinely ship natural-element (A=0)
/// evaluations, so both build paths agree there and always will. This is the
/// control: it must stay true through every later phase.
#[test]
fn electron_and_photon_evaluations_are_elemental() {
    if !endf_available() {
        srtc_rs::testsupport::note_skip("no ENDF tree on disk; skipping");
        return;
    }
    let rows = rows_for(&["Al", "Si", "Fe", "W"]);
    for sublibrary in ["e", "photo"] {
        for element in ["Al", "Si", "Fe", "W"] {
            assert_eq!(
                nuclide(&rows, element, sublibrary),
                Some(0),
                "{element} in sublibrary {sublibrary} should be the natural-element (A=0) evaluation"
            );
        }
    }
}

/// Natural aluminium is monoisotopic Al-27. The multigroup neutron block used
/// to be built from Al-26 — a cosmogenic radionuclide (t½ 717 kyr) that does
/// not occur in bulk matter — in the most heavily validated material in the
/// codebase, because the catalog fell through to the lowest mass number on disk
/// when asked for the natural element.
#[test]
fn aluminium_neutron_evaluation_is_al_27() {
    if !endf_available() {
        srtc_rs::testsupport::note_skip("no ENDF tree on disk; skipping");
        return;
    }
    let rows = rows_for(&["Al"]);
    assert_eq!(nuclide(&rows, "Al", "n"), Some(27));
    assert_eq!(nuclide(&rows, "Al", "p"), Some(27));
}

/// Iron and tungsten are the materials where the substitution was largest, and
/// where the Geant4 dose-depth references live.
#[test]
fn iron_and_tungsten_resolve_their_dominant_natural_isotopes() {
    if !endf_available() {
        srtc_rs::testsupport::note_skip("no ENDF tree on disk; skipping");
        return;
    }
    let rows = rows_for(&["Fe", "W"]);
    for sublibrary in ["n", "p"] {
        // Was Fe-54 (5.85% abundant) on both sides.
        assert_eq!(
            nuclide(&rows, "Fe", sublibrary),
            Some(56),
            "Fe in {sublibrary}"
        );
        // Was W-178 (not natural) for n and W-180 (0.12%) for p.
        assert_eq!(
            nuclide(&rows, "W", sublibrary),
            Some(184),
            "W in {sublibrary}"
        );
    }
}

/// The nuclide an element resolves to first is its most abundant natural isotope
/// (IUPAC), in both hadron sublibraries: not the rounded atomic mass the old hint
/// used (Ni-59, Pb-207, Tl-204, Zr-91) nor the lowest mass on disk.
///
/// Over every element of the compendium that the store on disk covers in full:
/// what a store leaves out depends on which materials it was fetched for. Until
/// 2026-12-31 this pinned the NUMBER of elements on which the two rules differ,
/// behind a check for a JEFF-4.0 store the cascade never reads, so it ran
/// nowhere; the number (22 neutron then, 14 on a fetched store) counts files on
/// disk.
#[test]
fn elements_resolve_to_their_most_abundant_isotope() {
    const DOMINANT: [(&str, u32); 20] = [
        ("B", 11),
        ("S", 32),
        ("Ti", 48),
        ("Cr", 52),
        ("Ni", 58),
        ("Cu", 63),
        ("Zn", 64),
        ("Ge", 74),
        ("Zr", 90),
        ("Mo", 98),
        ("Ag", 107),
        ("Cd", 114),
        ("Sn", 120),
        ("Te", 130),
        ("Ba", 138),
        ("Gd", 158),
        ("Pt", 195),
        ("Tl", 205),
        ("Pb", 208),
        ("U", 238),
    ];
    if !endf_available() {
        srtc_rs::testsupport::note_skip("no ENDF tree on disk; skipping");
        return;
    }
    let rows = srtc_data::material_provenance(repo(), &[], LibrarySelection::default())
        .expect("resolving provenance");
    let mut wrong = std::collections::BTreeSet::new();
    let mut checked = std::collections::BTreeSet::new();
    for r in &rows {
        let Some(&(element, a)) = DOMINANT.iter().find(|(e, _)| *e == r.element) else {
            continue;
        };
        if !["n", "p"].contains(&r.sublibrary.as_str()) || r.abundance_coverage < 1.0 - 1e-9 {
            continue;
        }
        checked.insert((r.sublibrary.clone(), element));
        if r.resolved_mass_number != Some(a) {
            wrong.insert(format!(
                "{} {element}: {:?}, not {a}",
                r.sublibrary, r.resolved_mass_number
            ));
        }
    }
    eprintln!("{} element / sublibrary pairs checked", checked.len());
    assert!(wrong.is_empty(), "{wrong:?}");
    assert!(!checked.is_empty(), "no element of the list resolves");
}

/// Every element of every material in the built library resolves to its COMPLETE
/// natural isotopic mixture in every sublibrary: nothing dropped, nothing
/// renormalized.
///
/// Until 2026-12 the default cascade (JENDL-5, ENDF/B-VIII.1) had no proton
/// evaluation for Ce, Eu, Gd, La, Lu, Ne, Pt, S, Th or Tl, so those elements
/// were left out of the hadron data of 114 materials (sulfur alone 83, SS304
/// among them), and B, Cd, Ba and Te were renormalized over 20-59% of their
/// natural abundance. TENDL-2025, now the last resort of every cascade,
/// evaluates every stable nuclide.
///
/// The library's materials, not the compendium's: a store holds the files of the
/// materials it was fetched for, and the rest of the compendium resolves to
/// MISSING on it.
#[test]
fn every_element_resolves_its_full_natural_mixture() {
    if !endf_available() {
        srtc_rs::testsupport::note_skip("no ENDF tree on disk; skipping");
        return;
    }
    let list = repo().join("data/processed/jendl-5/run_materials.txt");
    let Ok(text) = std::fs::read_to_string(&list) else {
        srtc_rs::testsupport::note_skip(&format!("{} unavailable", list.display()));
        return;
    };
    let ids: Vec<u16> = text
        .split(',')
        .filter_map(|t| t.trim().parse().ok())
        .collect();
    assert!(!ids.is_empty(), "no material in {}", list.display());
    let rows = srtc_data::material_provenance(repo(), &ids, LibrarySelection::default())
        .expect("resolving provenance");
    let mut incomplete = std::collections::BTreeSet::new();
    for r in &rows {
        if r.resolved_file == "MISSING" || r.abundance_coverage < 1.0 - 1e-9 {
            incomplete.insert(format!(
                "{} {} ({:.4})",
                r.sublibrary, r.element, r.abundance_coverage
            ));
        }
    }
    eprintln!("{} materials, {} rows", ids.len(), rows.len());
    assert!(
        incomplete.is_empty(),
        "elements resolved without their full natural mixture: {incomplete:?}"
    );
}
