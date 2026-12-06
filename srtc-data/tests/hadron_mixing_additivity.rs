//! Hadron-block mixing: a compound's macroscopic cross sections must equal the
//! weight-fraction sum of its constituent elements'.
//!
//! ## Why this test is separate from the photon one
//!
//! Phase 1.5 (`docs/XS_LIBRARY_PLAN.md`) changed the photon **and** hadron
//! blocks from atom- to weight-fraction mixing. The photon half is pinned two
//! ways in `tests/nist_photon_attenuation.rs` — against NIST XCOM, and against
//! exact Bragg additivity. Neither transfers to hadrons:
//!
//! - There is no NIST-equivalent external table for group-collapsed proton and
//!   neutron cross sections.
//! - The additivity invariant cannot be asserted on the *library* (`sigma_total`
//!   in the hadron groups), because that is dominated by the continuous
//!   slowing-down term, which `generate.rs` fills per material from NIST
//!   stopping rather than mixing from elements. Measured additivity error in
//!   `sigma_total` for water: photon 0.0, electron ~3%, hadron ~78% mean — the
//!   hadron block is not additive there even when the mixing is correct.
//!
//! So the assertion is made one level down, on what
//! [`proton_group_xs`] / [`neutron_group_xs`] actually return. At that point
//! `csda` is still zero (filled in later), so the remaining quantities are
//! directly mixed and additivity holds to machine epsilon — with one exception.
//!
//! `elastic`, `capture` and *proton* `inelastic` are mixed directly and are
//! exact. **Neutron `inelastic` is derived** as `max(total - elastic, 0)`; the
//! clamp is non-linear, so 12 of 100 groups cannot reconstruct exactly no
//! matter how the mixing is done. The remaining 88 are asserted exact, which
//! keeps the check sensitive: a mixing-convention regression deviates in
//! *every* group, so the exact count collapses rather than drifting.
//!
//! Without this, the hadron half of Phase 1.5 has **no** coverage: every other
//! test touching the hadron block uses a pure element (Al, Si, Fe, W), where
//! atom and weight fractions coincide (`a = w = 1`) and the two conventions are
//! indistinguishable by construction.

use std::path::Path;

use srtc_data::endf_catalog::{EndfCatalog, LibrarySelection};
use srtc_data::multigroup::groups::GroupStructure;
use srtc_data::multigroup::mixing::{
    neutron_group_xs, neutron_group_xs_shielded_by, proton_group_xs,
};
use srtc_data::types::ElementFraction;

fn repo() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap()
}

fn endf_available() -> bool {
    repo().join("data/reference/endf/jendl-5/n").is_dir()
}

fn frac(z: u32, element: &str, weight_fraction: f64, atom_fraction: f64) -> ElementFraction {
    ElementFraction {
        material_id: 0,
        element: element.to_string(),
        z,
        weight_fraction,
        atom_fraction,
        atom_density_atoms_b_cm: 0.0,
    }
}

/// Water, as weight/atom fractions.
fn water() -> (Vec<ElementFraction>, Vec<f64>) {
    const A_H: f64 = 1.008;
    const A_O: f64 = 15.999;
    let a_bar = 2.0 * A_H + A_O;
    let w_h = 2.0 * A_H / a_bar;
    let w_o = A_O / a_bar;
    (
        vec![frac(1, "H", w_h, 2.0 / 3.0), frac(8, "O", w_o, 1.0 / 3.0)],
        vec![w_h, w_o],
    )
}

/// A pure element carries the whole material.
fn pure(z: u32, element: &str) -> Vec<ElementFraction> {
    vec![frac(z, element, 1.0, 1.0)]
}

fn assert_additive(label: &str, compound: &[f64], parts: &[(f64, Vec<f64>)]) {
    assert!(
        !compound.is_empty(),
        "{label}: empty compound cross section"
    );
    let mut worst = 0.0f64;
    let mut nonzero = 0usize;
    for g in 0..compound.len() {
        let mixed: f64 = parts.iter().map(|(w, v)| w * v[g]).sum();
        if mixed.abs() < 1e-30 {
            continue;
        }
        nonzero += 1;
        worst = worst.max((compound[g] / mixed - 1.0).abs());
    }
    eprintln!("{label:28} worst relative additivity error: {worst:.3e} over {nonzero} groups");
    assert!(
        nonzero > 0,
        "{label}: every group mixed to zero — the test asserted nothing"
    );
    assert!(
        worst < 1.0e-12,
        "{label}: deviates from weight-fraction additivity by {worst:.3e}. A macroscopic mass \
         cross section is a linear mixture by WEIGHT fraction — feeding atom fractions instead \
         over-weights hydrogen ~6x in water. See mixing.rs::collapse_macroscopic_weight."
    );
}

/// Proton cross sections for water reconstruct from pure H and pure O.
#[test]
fn proton_cross_sections_are_weight_additive_for_water() {
    if !endf_available() {
        eprintln!("no ENDF tree on disk; skipping");
        return;
    }
    let catalog = EndfCatalog::for_selection(repo(), LibrarySelection::default());
    let gs = GroupStructure::make_log_structure(1.0e3, 2.0e9, 100);

    let (comp, weights) = water();
    let comp_refs: Vec<&ElementFraction> = comp.iter().collect();
    let mixed = proton_group_xs(&catalog, &comp_refs, &gs).expect("water proton xs");

    let h = pure(1, "H");
    let o = pure(8, "O");
    let h_xs = proton_group_xs(&catalog, &h.iter().collect::<Vec<_>>(), &gs).expect("H proton xs");
    let o_xs = proton_group_xs(&catalog, &o.iter().collect::<Vec<_>>(), &gs).expect("O proton xs");

    assert_additive(
        "water proton elastic",
        &mixed.elastic,
        &[(weights[0], h_xs.elastic), (weights[1], o_xs.elastic)],
    );
    assert_additive(
        "water proton inelastic",
        &mixed.inelastic,
        &[(weights[0], h_xs.inelastic), (weights[1], o_xs.inelastic)],
    );
}

/// Neutron cross sections for water reconstruct from pure H and pure O.
///
/// This is the arm Phase 2 changes most: the neutron sublibrary is isotopic, so
/// natural-abundance mixtures land here first.
///
/// Since 2026-12 neutron groups are self-shielded by each material's own Σ_t
/// (`1/(E·Σ_t)` weight), so water's group average is NOT the sum of pure H's
/// and pure O's, each shielded by itself — a resonance is shielded by the
/// mixture it sits in. With every part collapsed under WATER's weight
/// (`neutron_group_xs_shielded_by`) the mixing is linear again and additivity
/// is exact, so the weight-fraction convention stays pinned to machine
/// precision.
#[test]
fn neutron_cross_sections_are_weight_additive_for_water() {
    if !endf_available() {
        eprintln!("no ENDF tree on disk; skipping");
        return;
    }
    let catalog = EndfCatalog::for_selection(repo(), LibrarySelection::default());
    let gs = GroupStructure::make_log_structure(1.0e3, 2.0e9, 100);

    let (comp, weights) = water();
    let comp_refs: Vec<&ElementFraction> = comp.iter().collect();
    let mixed = neutron_group_xs(&catalog, &comp_refs, &gs).expect("water neutron xs");

    let h = pure(1, "H");
    let o = pure(8, "O");
    // Every part shielded by WATER's Σ_t (see the doc comment).
    let h_xs =
        neutron_group_xs_shielded_by(&catalog, &h.iter().collect::<Vec<_>>(), &comp_refs, &gs)
            .expect("H neutron xs");
    let o_xs =
        neutron_group_xs_shielded_by(&catalog, &o.iter().collect::<Vec<_>>(), &comp_refs, &gs)
            .expect("O neutron xs");

    assert_additive(
        "water neutron elastic",
        &mixed.elastic,
        &[(weights[0], h_xs.elastic), (weights[1], o_xs.elastic)],
    );
    // `inelastic` is derived — no JENDL-5 neutron evaluation carries MT3 — but
    // it is now built per nuclide as `max(MT1 - MT2, 0)` on the union of those
    // two tables' own energy grids, so it mixes linearly like every other
    // channel and additivity is exact.
    //
    // It was previously a post-collapse subtraction, which put the clamp at
    // group level where it is non-linear: 12 of 100 groups could not
    // reconstruct. Honouring the ENDF interpolation laws made that worse (33),
    // because MT1 and MT2 declare different laws over different regions and
    // ENDF only guarantees their consistency at the tabulated points.
    assert_additive(
        "water neutron inelastic",
        &mixed.inelastic,
        &[(weights[0], h_xs.inelastic), (weights[1], o_xs.inelastic)],
    );
    assert_additive(
        "water neutron capture",
        &mixed.capture,
        &[(weights[0], h_xs.capture), (weights[1], o_xs.capture)],
    );
}

/// The negative control: mixing water by **atom** fraction — the pre-Phase-1.5
/// convention — must visibly fail the same invariant. Without this, a future
/// change that silently reverts the convention could still satisfy the tests
/// above if they were weakened.
#[test]
fn atom_fraction_mixing_would_break_additivity() {
    if !endf_available() {
        eprintln!("no ENDF tree on disk; skipping");
        return;
    }
    let catalog = EndfCatalog::for_selection(repo(), LibrarySelection::default());
    let gs = GroupStructure::make_log_structure(1.0e3, 2.0e9, 100);

    // Same material, but with the weight fractions replaced by atom fractions —
    // exactly what the old code fed the macroscopic sum.
    let bad = [
        frac(1, "H", 2.0 / 3.0, 2.0 / 3.0),
        frac(8, "O", 1.0 / 3.0, 1.0 / 3.0),
    ];
    let bad_refs: Vec<&ElementFraction> = bad.iter().collect();
    let bad_xs = neutron_group_xs(&catalog, &bad_refs, &gs).expect("bad-mix neutron xs");

    let (_, weights) = water();
    let h = pure(1, "H");
    let o = pure(8, "O");
    // Shielded by the (bad) mixture itself, like `bad_xs`.
    let h_xs =
        neutron_group_xs_shielded_by(&catalog, &h.iter().collect::<Vec<_>>(), &bad_refs, &gs)
            .expect("H neutron xs");
    let o_xs =
        neutron_group_xs_shielded_by(&catalog, &o.iter().collect::<Vec<_>>(), &bad_refs, &gs)
            .expect("O neutron xs");

    let mut worst = 0.0f64;
    for g in 0..bad_xs.elastic.len() {
        let correct = weights[0] * h_xs.elastic[g] + weights[1] * o_xs.elastic[g];
        if correct.abs() < 1e-30 {
            continue;
        }
        worst = worst.max((bad_xs.elastic[g] / correct - 1.0).abs());
    }
    eprintln!("atom-fraction mixing departs from additivity by {worst:.2} (relative)");
    assert!(
        worst > 1.0,
        "atom-fraction mixing should be off by more than 100% for water (hydrogen is 2/3 of the \
         atoms but 11% of the mass); measured {worst:.3}. If this is small, the invariant above \
         is not actually sensitive to the mixing convention."
    );
}
