//! Natural isotopic composition of the elements.
//!
//! The `n` and `p` ENDF sublibraries are evaluated **per nuclide** — there are
//! no natural-element (A=0) files — while `e` and `photo` ship elemental
//! evaluations. Turning an element into the nuclides that represent it is
//! therefore a prerequisite for reading the isotopic sublibraries correctly,
//! and this module is the single source of that mapping for every transport
//! stack (1D pointwise, 3D multigroup forward, 3D adjoint).
//!
//! Data lives in `data/reference/isotopes.csv` (CIAAW 2021 abridged abundances,
//! AME2020 nuclidic masses) and is embedded at compile time so a deployed
//! runtime does not need the file. Keeping it as CSV rather than a Rust literal
//! is deliberate: it stays auditable and diffable against the published tables.
//!
//! ## Self-check
//!
//! Transcribing ~220 abundances by hand is error-prone, so the table validates
//! itself against an independent quantity: for every element,
//! `Σ abundance = 1` and `Σ abundance × mass` must reproduce the CIAAW standard
//! atomic weight already tabulated in [`crate::evaluated::element_atomic_mass`]
//! to within 0.1%. A typo in either an abundance or a mass breaks the weighted
//! sum. See [`validate`] and the tests below.
//!
//! ## Elements without a natural composition
//!
//! Tc, Pm and the transuranics have no stable or characteristic natural
//! isotopic composition, so they carry a single **representative** nuclide at
//! abundance 1.0: Pu-239 and Am-241 — the isotopes actually meant when a deck
//! says "plutonium" or "americium", and the ones that have transport
//! evaluations.
//!
//! Note this deliberately departs from the CIAAW *conventional atomic weight*
//! (Pu-244, Am-243), which exists to give the element a mass, not to describe a
//! material. Using it here would have meant resolving Pu-244 / Am-243, and the
//! proton sublibrary has neither. Because these elements have no natural
//! composition to reproduce, [`validate`] exempts them from the atomic-weight
//! cross-check and [`EndfCatalog::resolve_element`] uses the nuclide's own mass
//! rather than the element's conventional weight.
//!
//! An actual isotopic vector (reactor-grade Pu, depleted U) must be stated
//! explicitly through an isotopic override rather than relying on this default.

use anyhow::{bail, Result};
use std::collections::BTreeMap;
use std::sync::OnceLock;

/// One naturally occurring nuclide of an element.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Nuclide {
    pub z: u32,
    pub a: u32,
    /// Natural atom fraction within the element (sums to 1 per element).
    pub abundance: f64,
    /// Nuclidic mass [g/mol] (AME2020).
    pub mass: f64,
}

const ISOTOPES_CSV: &str = include_str!("../../data/reference/isotopes.csv");

fn table() -> &'static BTreeMap<u32, Vec<Nuclide>> {
    static TABLE: OnceLock<BTreeMap<u32, Vec<Nuclide>>> = OnceLock::new();
    TABLE.get_or_init(|| parse(ISOTOPES_CSV).expect("embedded isotopes.csv is malformed"))
}

fn parse(text: &str) -> Result<BTreeMap<u32, Vec<Nuclide>>> {
    let mut out: BTreeMap<u32, Vec<Nuclide>> = BTreeMap::new();
    for (lineno, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') || line.starts_with("z,") {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        if f.len() != 5 {
            bail!(
                "isotopes.csv line {}: expected 5 fields, got {}",
                lineno + 1,
                f.len()
            );
        }
        let z: u32 = f[0].parse()?;
        let a: u32 = f[2].parse()?;
        let abundance: f64 = f[3].parse()?;
        let mass: f64 = f[4].parse()?;
        out.entry(z).or_default().push(Nuclide {
            z,
            a,
            abundance,
            mass,
        });
    }
    // Most abundant first, so `dominant` is just the head and Phase-1
    // single-nuclide selection is deterministic.
    for nuclides in out.values_mut() {
        nuclides.sort_by(|x, y| {
            y.abundance
                .total_cmp(&x.abundance)
                .then_with(|| x.a.cmp(&y.a))
        });
    }
    Ok(out)
}

/// Naturally occurring nuclides of element `z`, most abundant first.
/// Empty when the element is not tabulated.
pub fn natural_composition(z: u32) -> &'static [Nuclide] {
    table().get(&z).map(|v| v.as_slice()).unwrap_or(&[])
}

/// The most abundant natural nuclide of element `z`.
pub fn dominant(z: u32) -> Option<Nuclide> {
    natural_composition(z).first().copied()
}

/// Every element present in the table.
pub fn tabulated_elements() -> Vec<u32> {
    table().keys().copied().collect()
}

/// True when the element has no natural isotopic composition and is represented
/// by a single conventional nuclide (Tc, Pm, transuranics). Such an element has
/// no standard atomic weight to reproduce, so mass-consistency checks and
/// element-mass conventions do not apply to it.
pub fn is_representative_only(z: u32) -> bool {
    matches!(z, 43 | 61) || z >= 93
}

/// Abundance-weighted atomic mass derived from the table [g/mol].
pub fn derived_atomic_mass(z: u32) -> Option<f64> {
    let nuclides = natural_composition(z);
    if nuclides.is_empty() {
        return None;
    }
    Some(nuclides.iter().map(|n| n.abundance * n.mass).sum())
}

/// Validate the embedded table. Returns the list of problems found; empty means
/// the table is internally consistent and agrees with the CIAAW standard atomic
/// weights to within `tol_percent`.
pub fn validate(tol_percent: f64) -> Vec<String> {
    let mut problems = Vec::new();
    for z in tabulated_elements() {
        let nuclides = natural_composition(z);
        let sum: f64 = nuclides.iter().map(|n| n.abundance).sum();
        if (sum - 1.0).abs() > 1.0e-6 {
            problems.push(format!("Z={z}: abundances sum to {sum:.8}, expected 1"));
        }
        if is_representative_only(z) {
            // No natural composition exists, so there is no standard atomic
            // weight for the table to reproduce.
            continue;
        }
        let derived = nuclides.iter().map(|n| n.abundance * n.mass).sum::<f64>();
        let reference = crate::evaluated::element_atomic_mass(z);
        let deviation = (derived - reference).abs() / reference * 100.0;
        if deviation > tol_percent {
            problems.push(format!(
                "Z={z}: abundance-weighted mass {derived:.4} disagrees with the CIAAW standard \
                 atomic weight {reference:.4} by {deviation:.3}%"
            ));
        }
    }
    problems
}

/// # Test category: nuclear data table integrity
///
/// Invariants tested:
/// - Every element's abundances sum to unity.
/// - The abundance-weighted mass reproduces the independent CIAAW standard
///   atomic weight, which is what catches a mistyped abundance or mass.
/// - Specific compositions that the transport results are sensitive to.
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn table_is_self_consistent() {
        let problems = validate(0.1);
        assert!(
            problems.is_empty(),
            "isotopes.csv failed validation:\n{}",
            problems.join("\n")
        );
    }

    #[test]
    fn covers_every_compendium_element() {
        // The compendium spans 67 distinct elements between Z=1 and Z=95.
        let elements = tabulated_elements();
        assert_eq!(elements.len(), 67, "expected the 67 compendium elements");
        for z in [1, 13, 14, 26, 74, 82, 92] {
            assert!(!natural_composition(z).is_empty(), "Z={z} missing");
        }
    }

    #[test]
    fn aluminium_is_monoisotopic_al_27() {
        // The defect this whole effort starts from: the multigroup build was
        // reading Al-26, which does not occur in bulk matter.
        let al = natural_composition(13);
        assert_eq!(al.len(), 1);
        assert_eq!(al[0].a, 27);
        assert_eq!(dominant(13).unwrap().a, 27);
    }

    #[test]
    fn iron_is_dominated_by_fe_56_not_fe_54() {
        let dom = dominant(26).unwrap();
        assert_eq!(dom.a, 56);
        assert!((dom.abundance - 0.91754).abs() < 1e-6);
        // Fe-54, which the multigroup build was using, is a minor isotope.
        let fe54 = natural_composition(26)
            .iter()
            .find(|n| n.a == 54)
            .copied()
            .unwrap();
        assert!(fe54.abundance < 0.06);
    }

    #[test]
    fn boron_retains_the_b10_absorber_fraction() {
        // B-10 is ~20% of natural boron and carries essentially all of its
        // thermal absorption; a dominant-isotope-only model discards it.
        let b10 = natural_composition(5)
            .iter()
            .find(|n| n.a == 10)
            .copied()
            .expect("B-10 present");
        assert!((b10.abundance - 0.199).abs() < 1e-9);
        assert_eq!(dominant(5).unwrap().a, 11);
    }

    #[test]
    fn tungsten_dominant_is_w_184_not_w_178() {
        assert_eq!(dominant(74).unwrap().a, 184);
        assert!(natural_composition(74).iter().all(|n| n.a >= 180));
    }
}
