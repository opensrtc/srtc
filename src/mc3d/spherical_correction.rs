//! Spherical 4π exit correction for 3D transport through a shell.
//!
//! Mirrors the 1D forward [`crate::physics::geometry::spherical_4pi`] penalty
//! for electrons and photons crossing the inner Al shell face:
//!
//! - **Adjoint:** void/detector → shield (importance leaving the cavity).
//! - **Forward:** shield → void/detector (primary entering the detector side).

use crate::io::ShieldLayer;
use crate::physics::geometry::spherical_4pi;
use crate::physics::{MaterialKind, ParticleKind, PhysicsTables};

/// Region ids and shield description for a spherical Al shell layout.
#[derive(Debug, Clone)]
pub struct SphericalExitCorrection {
    /// Region inside the shell (central void or detector volume).
    pub void_region: usize,
    pub shield_region: usize,
    pub shield_layers: Vec<ShieldLayer>,
    pub tables: PhysicsTables,
}

impl SphericalExitCorrection {
    /// Build for a uniform Al shell of radial thickness [cm].
    pub fn al_shell_mm(
        shield_mm: f64,
        void_region: usize,
        shield_region: usize,
        tables: PhysicsTables,
    ) -> Self {
        Self::shell_mm(
            MaterialKind::Al,
            shield_mm,
            void_region,
            shield_region,
            tables,
        )
    }

    /// Build for a uniform shell of any material, radial thickness [mm].
    pub fn shell_mm(
        material: MaterialKind,
        shield_mm: f64,
        void_region: usize,
        shield_region: usize,
        tables: PhysicsTables,
    ) -> Self {
        let thickness_g_cm2 = shield_mm * material.density_g_cm3() / 10.0;
        Self {
            void_region,
            shield_region,
            shield_layers: vec![ShieldLayer {
                order: 1,
                material,
                thickness_g_cm2,
            }],
            tables,
        }
    }

    /// Multiplicative weight for a particle leaving the shield into the source void.
    pub fn transmission(&self, particle_type: ParticleKind, energy_mev: f64) -> f64 {
        match particle_type {
            ParticleKind::Electron => {
                spherical_4pi::electron_transmission(energy_mev, &self.shield_layers, &self.tables)
            }
            ParticleKind::Photon => spherical_4pi::photon_transmission(&self.shield_layers),
            _ => 1.0,
        }
    }

    /// Adjoint: inner cavity → shield (outward through the inner shell face).
    pub fn applies_on_adjoint_crossing(&self, from_region: usize, to_region: usize) -> bool {
        from_region == self.void_region && to_region == self.shield_region
    }

    /// Forward: shield → inner cavity/detector (inward through the inner shell face).
    ///
    /// Reciprocal to adjoint [`Self::applies_on_adjoint_crossing`]; matches 1-D
    /// `apply_geometry_exit_correction` when a primary reaches the detector.
    pub fn applies_on_forward_crossing(&self, from_region: usize, to_region: usize) -> bool {
        from_region == self.shield_region && to_region == self.void_region
    }

    /// Adjoint alias kept for existing call sites.
    pub fn applies_on_crossing(&self, from_region: usize, to_region: usize) -> bool {
        self.applies_on_adjoint_crossing(from_region, to_region)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn forward_and_adjoint_crossings_are_reciprocal() {
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        }
        let corr = SphericalExitCorrection {
            void_region: 0,
            shield_region: 1,
            shield_layers: Vec::new(),
            tables: PhysicsTables::load("data/processed/jendl-5").expect("tables"),
        };
        assert!(corr.applies_on_adjoint_crossing(0, 1));
        assert!(!corr.applies_on_adjoint_crossing(1, 0));
        assert!(corr.applies_on_forward_crossing(1, 0));
        assert!(!corr.applies_on_forward_crossing(0, 1));
    }

    #[test]
    fn electron_transmission_reduces_with_depth() {
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        }
        let tables = PhysicsTables::load("data/processed/jendl-5").expect("tables");
        let thin = SphericalExitCorrection::al_shell_mm(0.1, 0, 1, tables.clone());
        let thick = SphericalExitCorrection::al_shell_mm(10.0, 0, 1, tables);
        let t_thin = thin.transmission(ParticleKind::Electron, 1.0);
        let t_thick = thick.transmission(ParticleKind::Electron, 1.0);
        assert!(t_thin > t_thick, "thin={t_thin} thick={t_thick}");
        assert!(
            t_thick < 0.5,
            "thick shield should strongly attenuate at 1 MeV"
        );
    }
}
