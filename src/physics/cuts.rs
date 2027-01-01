use crate::io::TransportConfig;
use crate::physics::tables::PhysicsTables;
use crate::physics::types::{MaterialKind, ParticleKind};

/// Energy and range tracking thresholds for every species, during transport
/// and detector scoring (built from `TransportConfig`).
#[derive(Debug, Clone, Copy)]
pub struct ParticleCuts {
    /// Minimum total kinetic energy [MeV] for hadrons and other non-lepton species.
    pub min_energy_mev: f64,
    /// Heavy-ion tracking cut in kinetic energy **per nucleon** [MeV/u],
    /// applied to ions with A ≥ 2 on top of `min_energy_mev`.
    ///
    /// Below it an ion is not transported and not tallied. The point is range:
    /// Fe-56 at 10 MeV/u has a residual range of ~0.03 g/cm², so it cannot cross
    /// a shield or reach a sensitive volume — but LET rises as an ion slows, so
    /// without the cut those stopped-in-place tracks dominate the top of every
    /// LET spectrum. 10 MeV/u is the CREME96 convention.
    ///
    /// Protons are deliberately exempt (they use `min_energy_mev`): a 10 MeV cut
    /// on protons would throw away the bulk of shallow proton dose.
    pub ion_min_energy_mev_per_nucleon: f64,
    /// Electron energy cut [MeV].
    pub electron_energy_cut_mev: f64,
    /// Electron range cut [µm]: stop an electron whose CSDA range in the
    /// current material is shorter (converted to g/cm² with the material's
    /// density, [`Self::electron_range_cut_g_cm2`]).
    pub electron_range_cut_um: f64,
    /// Photon energy cut [MeV].
    pub photon_energy_cut_mev: f64,
}

impl ParticleCuts {
    pub fn from_transport(config: &TransportConfig) -> Self {
        Self {
            min_energy_mev: config.min_energy_mev,
            ion_min_energy_mev_per_nucleon: config.ion_min_energy_mev_per_nucleon,
            electron_energy_cut_mev: config.electron_energy_cut_mev,
            electron_range_cut_um: config.electron_range_cut_um,
            photon_energy_cut_mev: config.photon_energy_cut_mev,
        }
    }

    pub fn tracking_threshold_mev(&self, kind: ParticleKind) -> f64 {
        match kind {
            ParticleKind::Electron => self.electron_energy_cut_mev,
            ParticleKind::Photon => self.photon_energy_cut_mev,
            _ => self.min_energy_mev.max(self.ion_threshold_mev(kind)),
        }
    }

    /// The per-nucleon ion cut expressed as a TOTAL kinetic energy for `kind`
    /// (`cut × A`), or 0 for anything it does not apply to — protons, leptons,
    /// photons, neutrons.
    ///
    /// Neutrons are excluded because the cut is about a charged track's residual
    /// range and LET, neither of which a neutron has.
    pub fn ion_threshold_mev(&self, kind: ParticleKind) -> f64 {
        if !(self.ion_min_energy_mev_per_nucleon > 0.0) {
            return 0.0;
        }
        let ion = kind.to_ion();
        if ion.z < 1 || ion.a < 2 {
            return 0.0;
        }
        self.ion_min_energy_mev_per_nucleon * ion.a as f64
    }

    pub fn is_trackable(
        &self,
        tables: &PhysicsTables,
        kind: ParticleKind,
        material: MaterialKind,
        energy_mev: f64,
    ) -> bool {
        !self.is_cut(tables, kind, material, energy_mev)
    }

    pub fn is_cut(
        &self,
        tables: &PhysicsTables,
        kind: ParticleKind,
        material: MaterialKind,
        energy_mev: f64,
    ) -> bool {
        match kind {
            ParticleKind::Electron => self.is_electron_cut(tables, material, energy_mev),
            ParticleKind::Photon => energy_mev <= self.photon_energy_cut_mev,
            ParticleKind::Rustino => false,
            _ => energy_mev <= self.min_energy_mev.max(self.ion_threshold_mev(kind)),
        }
    }

    pub fn is_electron_cut(
        &self,
        tables: &PhysicsTables,
        material: MaterialKind,
        energy_mev: f64,
    ) -> bool {
        if energy_mev <= self.electron_energy_cut_mev {
            return true;
        }
        let range_cut_g_cm2 = self.electron_range_cut_g_cm2(material);
        if range_cut_g_cm2 <= 0.0 {
            return false;
        }
        let csda = tables
            .csda_range_g_cm2(ParticleKind::Electron, material, energy_mev)
            .unwrap_or(f64::INFINITY);
        csda < range_cut_g_cm2
    }

    pub fn electron_range_cut_g_cm2(&self, material: MaterialKind) -> f64 {
        if self.electron_range_cut_um <= 0.0 {
            return 0.0;
        }
        material.density_g_cm3() * self.electron_range_cut_um * 1e-4
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::TransportConfig;

    #[test]
    fn electron_range_cut_converts_um_to_areal_density() {
        let cuts = ParticleCuts::from_transport(&TransportConfig::default());
        let al = MaterialKind::Al;
        let expected = al.density_g_cm3() * 1.0 * 1e-4;
        assert!((cuts.electron_range_cut_g_cm2(al) - expected).abs() < 1e-12);
    }

    #[test]
    fn low_energy_electron_is_cut_by_energy() {
        let Ok(tables) = PhysicsTables::load("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        let cuts = ParticleCuts::from_transport(&TransportConfig::default());
        assert!(cuts.is_electron_cut(&tables, MaterialKind::Al, 5.0e-4));
    }

    /// The per-nucleon cut scales with A and applies only to ions with A ≥ 2.
    ///
    /// The proton exemption is the load-bearing part: protons are the dominant
    /// species in every dose calculation here, and a 10 MeV cut on them would
    /// silently discard the bulk of shallow proton dose.
    #[test]
    fn the_ion_cut_scales_with_mass_number_and_spares_protons() {
        let cuts = ParticleCuts::from_transport(&TransportConfig::default());
        assert_eq!(cuts.ion_min_energy_mev_per_nucleon, 10.0);

        // 10 MeV/u × A, per species.
        assert_eq!(
            cuts.ion_threshold_mev(ParticleKind::from_z_a(26, 56).unwrap()),
            560.0
        );
        assert_eq!(cuts.ion_threshold_mev(ParticleKind::Alpha), 40.0);
        assert_eq!(cuts.ion_threshold_mev(ParticleKind::Deuteron), 20.0);

        // Not ions in this sense: protons, leptons, photons, neutrons.
        for kind in [
            ParticleKind::Proton,
            ParticleKind::Electron,
            ParticleKind::Photon,
            ParticleKind::Neutron,
        ] {
            assert_eq!(cuts.ion_threshold_mev(kind), 0.0, "{kind:?} must be exempt");
        }
    }

    /// The cut is what stops an ion: `is_cut` must say so on both sides of it.
    #[test]
    fn ions_below_the_per_nucleon_cut_are_cut() {
        let Ok(tables) = PhysicsTables::load("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        let cuts = ParticleCuts::from_transport(&TransportConfig::default());
        let fe = ParticleKind::from_z_a(26, 56).unwrap();
        let al = MaterialKind::Al;
        assert!(
            cuts.is_cut(&tables, fe, al, 5.0 * 56.0),
            "5 MeV/u Fe must be cut"
        );
        assert!(
            !cuts.is_cut(&tables, fe, al, 50.0 * 56.0),
            "50 MeV/u Fe must survive"
        );
        // A 5 MeV proton is far above its own (0.1 MeV) floor and unaffected.
        assert!(!cuts.is_cut(&tables, ParticleKind::Proton, al, 5.0));
    }

    #[test]
    fn high_energy_electron_is_not_cut() {
        let Ok(tables) = PhysicsTables::load("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        let cuts = ParticleCuts::from_transport(&TransportConfig::default());
        assert!(!cuts.is_electron_cut(&tables, MaterialKind::Al, 1.0));
    }
}
