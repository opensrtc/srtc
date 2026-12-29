//! Multigroup coupled forward+adjoint transport data generation.
//!
//! This module builds 1D multigroup transfer matrices for the coupled
//! electron-photon block (with coarse hadron support) from analytic EM kernels
//! whose magnitudes are anchored to the ENDF MF3/MF23 cross sections already
//! parsed by the crate. Electron, proton and helium continuous slowing-down use
//! the stopping database (`crate::stopping_db`, the same curves the 1D library
//! carries), not the analytic models in `bragg`; the helium blocks
//! (`helium`) take their nuclear data from the Geant4 ion tables.
//! See submodule docs for details.

pub mod bragg;
pub mod energy_spec;
pub mod fluorescence;
pub mod g4_region;
pub mod generate;
pub mod groups;
pub mod helium;
pub mod kernels;
pub mod legendre;
pub mod matrices;
pub mod mixing;
pub mod moller;
pub mod neutron_channels;
pub mod stopping_lookup;

pub use energy_spec::{
    max_particle_energy_from_spectrum, parse_energy_group_line, EnergyGroupConfig, EnergyGroupSpec,
    ParticleGroupKind, ResolvedEnergyGroupConfig, SpectrumEnergyCaps,
};
pub use groups::{GroupStructure, HadronGroupStructure};
pub use matrices::{CoupledMatrices, TransferMatrix};
