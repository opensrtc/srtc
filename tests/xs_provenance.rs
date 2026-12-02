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

/// The two whole-compendium pins below count over every element in the
/// compendium across the full four-library cascade (JENDL-5, then ENDF/B-VIII.1,
/// JEFF-4.0, TENDL-2025). The hosted physics job fetches only the minimal JENDL-5
/// subset (scripts/ci_fetch_endf_minimal.sh), on which every other element
/// resolves to MISSING and the counts mean nothing, so those pins need the whole
/// store. A plain skip, not `note_skip`: SRTC_REQUIRE_DATA guarantees the built
/// physics library, not the ~32 GB raw ENDF store.
fn full_endf_store() -> bool {
    let root = repo().join("data/reference/endf");
    let present = ["jendl-5", "endf-b-viii.1", "jeff-4.0", "tendl-2025"]
        .iter()
        .all(|lib| root.join(lib).join("n").is_dir());
    if !present {
        eprintln!("skip: full four-library ENDF store not on disk (minimal subset only)");
    }
    present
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

/// Pins how far the unified resolver departs from the legacy rounded-mass hint
/// across the whole compendium. Every one of these is the legacy hint landing on
/// a radioactive or minor isotope while the resolver takes the dominant natural
/// one — Ni-58 not Ni-59, Pb-208 not Pb-207, Tl-205 not Tl-204, Zr-90 not Zr-91.
/// The count is pinned so a regression in the abundance table shows up here.
#[test]
fn pinned_unified_resolver_departs_from_the_legacy_hint() {
    if !endf_available() {
        srtc_rs::testsupport::note_skip("no ENDF tree on disk; skipping");
        return;
    }
    if !full_endf_store() {
        return;
    }
    let rows = srtc_data::material_provenance(repo(), &[], LibrarySelection::default())
        .expect("resolving provenance");

    for (sublibrary, expected) in [("n", 22usize), ("p", 11)] {
        let mut seen = std::collections::BTreeSet::new();
        let mut differ = std::collections::BTreeSet::new();
        for r in rows.iter().filter(|r| r.sublibrary == sublibrary) {
            seen.insert(r.z);
            if r.paths_disagree {
                differ.insert(r.z);
            }
        }
        assert_eq!(
            differ.len(),
            expected,
            "sublibrary {sublibrary}: {} of {} elements resolve differently from the legacy \
             rounded-mass hint (pinned at {expected}). Re-pin deliberately.",
            differ.len(),
            seen.len()
        );
    }
}

/// Pins the silently-dropped elements. `charged_hadron_group_xs` skips an
/// element whose evaluation cannot be resolved, which lowers the macroscopic
/// cross section with no diagnostic. Ten elements have no proton evaluation in
/// any of the four libraries; sulfur alone appears in 83 compendium materials.
#[test]
fn pinned_elements_without_proton_evaluations() {
    if !endf_available() {
        srtc_rs::testsupport::note_skip("no ENDF tree on disk; skipping");
        return;
    }
    if !full_endf_store() {
        return;
    }
    let rows = srtc_data::material_provenance(repo(), &[], LibrarySelection::default())
        .expect("resolving provenance");

    let missing: std::collections::BTreeSet<&str> = rows
        .iter()
        .filter(|r| r.sublibrary == "p" && r.resolved_file == "MISSING")
        .map(|r| r.element.as_str())
        .collect();

    let expected: std::collections::BTreeSet<&str> =
        ["Ce", "Eu", "Gd", "La", "Lu", "Ne", "Pt", "S", "Th", "Tl"]
            .into_iter()
            .collect();

    assert_eq!(
        missing, expected,
        "elements with no proton evaluation in the JENDL-5 cascade changed; these are dropped \
         silently from the hadron block today (Defect 6 in docs/XS_LIBRARY_PLAN.md)"
    );
}
