//! 1-D geometry models for particle transmission through shield layers.
//!
//! Each sub-module contains a self-contained description of one geometry and
//! exports two clean entry points:
//!
//! - `electron_transmission(energy_mev, layers, tables) -> f64`
//! - `photon_transmission(layers) -> f64`
//!
//! The dispatch functions `electron_transmission` and `photon_transmission`
//! in this module call the correct sub-module based on the requested geometry.
//!
//! # Available geometries
//!
//! | Variant         | Module            | Description |
//! |-----------------|-------------------|-------------|
//! | `StraightAhead` | `straight_ahead`  | Normal incidence only — no angular correction |
//! | `InfiniteSlab`  | `infinite_slab`   | Cosine-weighted hemispherical average |
//! | `Spherical4Pi`  | `spherical_4pi`   | Isotropic shell with blended correction |
pub mod common;
pub mod infinite_slab;
pub mod spherical_4pi;
pub mod straight_ahead;

mod raytrace_tests;

use crate::io::{ShieldLayer, TransportGeometry};
use crate::physics::PhysicsTables;
use rand::Rng;

/// Dispatch: electron transmission through `layers` for the given geometry.
pub fn electron_transmission(
    geometry: TransportGeometry,
    energy_mev: f64,
    layers: &[ShieldLayer],
    tables: &PhysicsTables,
) -> f64 {
    match geometry {
        TransportGeometry::StraightAhead => {
            straight_ahead::electron_transmission(energy_mev, layers, tables)
        }
        TransportGeometry::InfiniteSlab => {
            infinite_slab::electron_transmission(energy_mev, layers, tables)
        }
        TransportGeometry::Spherical4Pi => {
            spherical_4pi::electron_transmission(energy_mev, layers, tables)
        }
    }
}

/// Dispatch: secondary-photon transmission weight for the given geometry.
pub fn photon_transmission(geometry: TransportGeometry, layers: &[ShieldLayer]) -> f64 {
    match geometry {
        TransportGeometry::StraightAhead => straight_ahead::photon_transmission(layers),
        TransportGeometry::InfiniteSlab => infinite_slab::photon_transmission(layers),
        TransportGeometry::Spherical4Pi => spherical_4pi::photon_transmission(layers),
    }
}

/// Sample cosθ for the incident direction relative to the shield normal.
///
/// Returns 1.0 for straight-ahead (normal incidence) and for spherical-4π
/// (sphere-centre dose: every path to the centre is radial). Only infinite-slab
/// draws μ from the cosine-weighted hemisphere p(μ) = 2μ (μ = √U), the
/// angular distribution an isotropic environment presents to a plane.
pub fn sample_incidence_cosine<R: Rng>(geometry: TransportGeometry, rng: &mut R) -> f64 {
    match geometry {
        TransportGeometry::StraightAhead => 1.0,
        TransportGeometry::InfiniteSlab => rng.gen::<f64>().sqrt().max(1e-6),
        TransportGeometry::Spherical4Pi => {
            // Dose at the CENTRE of a solid sphere (ShieldDose2 "Spherical4pi",
            // OLTARIS "solid Al"): every path from the surface to the centre is
            // radial, so the shield is exactly X g/cm² with NO obliquity. The
            // omnidirectional flux is captured by fluence_scale = 1.0 (full 4π),
            // not by a path-length correction — applying slab obliquity here (the
            // old cosθ = 0.25 + 0.75√U, ⟨1/cosθ⟩ ≈ 1.43) double-counted the angular
            // spread and under-predicted sphere-centre dose by ~20-40%.
            1.0
        }
    }
}
