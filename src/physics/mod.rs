//! Continuous-energy physics for the 1D forward Monte Carlo (and the per-ray
//! deterministic raytrace engine, which takes expectations over the same
//! samplers).
//!
//! Everything is read from the pointwise library in `data/processed/<lib>/`
//! (`em_stopping.h5`, `em_photon.h5`, `hadronic.h5`, `materials.h5`) through
//! [`PhysicsTables`]; nothing here reads the multigroup file the 3D stack uses.
//!
//! * [`tables`] — stopping powers [MeV·cm²/g], cached CSDA range tables
//!   [g/cm²], photon partials [cm²/g] and the hadronic reaction tables.
//! * [`hadronic`] — reaction channels: JENDL-5 below 200 MeV, Geant4
//!   `_g4he` (p, n above 200 MeV) and `_g4ion` (d, t, ³He, α and Z = 3–28)
//!   channels, and an analytic last-resort model for projectiles with no table.
//! * [`interaction`] — per-collision samplers (hadronic, photon, electron).
//! * [`lepton`] — photon and bremsstrahlung mechanisms.
//! * [`geometry`] — 1D angular / range transmission corrections.
//! * [`cuts`] — tracking thresholds, including the per-nucleon ion cut.
//!
//! Units throughout: energy in MeV (total kinetic energy, not per nucleon,
//! unless a name says `_per_nucleon`/`_per_n`), depth in g/cm², microscopic
//! cross sections in barn, macroscopic in cm²/g.

pub mod cuts;
pub mod geometry;
pub mod hadronic;
pub mod interaction;
pub mod interpolate;
pub mod ion;
pub mod lepton;
pub mod materials;
pub mod secondaries;
pub mod tables;
pub mod types;

pub use cuts::ParticleCuts;
pub use interaction::Secondary;
pub use interpolate::{interpolate_logx_linear_y, interpolate_logx_linear_y_sorted};
pub use lepton::PhotonProcess;
pub use tables::PhysicsTables;
pub use types::{
    deserialize_material, deserialize_particle, MaterialKind, ParticleKind, ProductRow,
    ReactionRow, StoppingPowerRow,
};

#[cfg(test)]
mod tests {
    use super::*;
    use std::str::FromStr;

    #[test]
    fn parses_iron_tungsten_and_water() {
        assert_eq!(MaterialKind::from_str("iron").unwrap(), MaterialKind::Iron);
        assert_eq!(MaterialKind::from_str("Fe").unwrap(), MaterialKind::Iron);
        assert_eq!(
            MaterialKind::from_str("tungsten").unwrap(),
            MaterialKind::Tungsten
        );
        assert_eq!(
            MaterialKind::from_str("water").unwrap(),
            MaterialKind::Water
        );
        assert_eq!(MaterialKind::from_str("H2O").unwrap(), MaterialKind::Water);
    }

    #[test]
    fn parses_photon_without_gamma_alias() {
        assert_eq!(
            ParticleKind::from_str("photon").unwrap(),
            ParticleKind::Photon
        );
        assert!(ParticleKind::from_str("gamma").is_err());
    }

    #[test]
    fn water_has_its_density_and_mean_atomic_mass() {
        assert!((MaterialKind::Water.density_g_cm3() - 0.997).abs() < 1e-12);
        // 18.015 g/mol over three atoms.
        assert!((MaterialKind::Water.atomic_mass_g_mol() - 18.015 / 3.0).abs() < 1e-3);
        assert!(MaterialKind::Water.effective_z() < MaterialKind::Al.effective_z());
        assert!(MaterialKind::Tungsten.effective_z() > MaterialKind::Al.effective_z());
    }

    #[test]
    fn parses_compendium_material_names() {
        assert_eq!(
            MaterialKind::from_str("Steel, Stainless 304").unwrap(),
            MaterialKind::StainlessSteel
        );
        assert_eq!(
            MaterialKind::from_str("aluminum_alloy_6061_o")
                .unwrap()
                .name(),
            "Aluminum, alloy 6061-O"
        );
        assert_eq!(materials::material_count(), 411);
    }
}
