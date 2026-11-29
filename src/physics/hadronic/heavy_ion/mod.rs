//! Analytic heavy-ion reaction parameterisations behind
//! [`crate::physics::hadronic::analytic::fallback`].
//!
//! Only reached when no Geant4 `_g4ion` / `_g4he` or evaluated table covers the
//! projectile (see the `hadronic` module docs); production ion transport for
//! d, t, ³He, α and Z = 3–28 reads tables. The formulas here are simplified,
//! uncalibrated stand-ins — see [`cross_section`] and [`fragmentation`].

/// Selects the transparency term in [`total_reaction_cross_section_barn`].
/// Only `Tripathi` is used by the fallback.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TotalReactionModel {
    Tripathi,
    Kox,
}

/// A nucleus by charge `z` and mass number `a`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Ion {
    pub z: u8,
    pub a: u16,
}

impl Ion {
    /// `A^(1/3)`; multiply by r₀ for a nuclear radius in fm.
    pub fn radius_parameter(self) -> f64 {
        (self.a as f64).cbrt()
    }
}

pub mod cross_section;
pub mod fragmentation;

pub use cross_section::total_reaction_cross_section_barn;
pub use fragmentation::{
    approximate_fragment_yields, evaporation_light_secondaries, Fragment, LightSecondary,
};
