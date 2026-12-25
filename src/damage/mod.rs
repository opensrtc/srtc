//! Displacement-damage dose (DDD) via the NIEL flux-multiplier.
//!
//! Space parts (Si/GaAs/Ge/GaN semiconductors) degrade through *displacement
//! damage* — atoms knocked out of the lattice by transported protons and
//! electrons. Under the NIEL scaling hypothesis the damage is proportional to the
//! particle's Non-Ionizing Energy Loss, so the displacement-damage dose is the
//! transported fluence spectrum folded with an energy-dependent NIEL curve:
//!
//! ```text
//! DDD [MeV/g] = Σ over energy of  fluence(E) [#/cm²] · NIEL(E) [MeV·cm²/g]
//! ```
//!
//! NIEL(E) is the energy-dependent *flux multiplier*. This module provides the
//! curves ([`NielCurve`], [`MaterialNiel`]), the compound-from-elements combiner
//! ([`combine_by_mass_fraction`], the FASTRAD-style composite formula), and the
//! fold over a transported spectrum ([`displacement_damage_dose`]).
//!
//! See `data/niel/README.md` for data provenance and accuracy caveats.

pub mod multiplier;
pub mod neutron_niel;
pub mod niel;
pub mod niel_calc;
pub mod response;

pub use multiplier::{
    bio_dose_curve, fold_multiplier, Multiplier, MultiplierResult, MultiplierSpec, ResponseSource,
    BIO_DOSE_REFERENCE_WARNING,
};
pub use niel::{
    add_proton_nuclear_term, combine_by_mass_fraction, displacement_damage_dose,
    displacement_damage_dose_capped, neutron_niel_curve, proton_nuclear_niel_element, DddResult,
    Material, MaterialNiel, NielCurve, BUILTIN_REFERENCE_WARNING,
};
pub use response::{cell_niel_response, niel_group_response, resolve_damage_cell, DamageCell};
