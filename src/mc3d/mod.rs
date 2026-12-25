//! 3D Monte Carlo transport (Phase 2 structure, Phase 3 multigroup physics).
//!
//! This module tree layers Monte Carlo forward/adjoint transport, variance
//! reduction, detectors, and workflow orchestration on top of the CSG
//! [`geometry`] crate. It is entirely behind the default-off `geometry_3d`
//! cargo feature — with the feature off, none of this is compiled and the 1D
//! baseline behaves identically.
//!
//! # Physics status
//!
//! Multigroup collision/scatter physics is wired via [`mgxs::MultigroupXs`]
//! (coupled transfer matrices + density-scaled cross sections) and continuous
//! slowing in [`track::track_particle_3d`]. See [`PHYSICS_TRANSITION.md`](../../PHYSICS_TRANSITION.md)
//! and [`docs/mc3d-3d-transport.md`](../../docs/mc3d-3d-transport.md) for
//! program flow, validation commands, and remaining gaps.
//!
//! # Type reuse
//!
//! Per the spec we reuse the existing physics types via aliases rather than
//! duplicating them:
//! * [`XsDatabase`] = [`crate::physics::PhysicsTables`]
//! * [`ParticleType`] = [`crate::physics::ParticleKind`]
//!
//! The 3D [`particle::Particle`] is a *separate*, module-scoped type and does
//! not clash with the 1D [`crate::transport::Particle`].

pub mod adjoint_species;
pub mod brems_angle;
pub mod brems_mesh;
pub mod config;
pub mod coupled;
pub mod cube_run;
pub mod detector;
pub mod diagnostics;
pub mod electron_msc;
pub mod finite_detector;
pub mod forward_source;
pub mod importance;
pub mod light_ion_curve;
pub mod limits;
pub mod mesh_tally;
pub mod mgxs;
pub mod neutron_advice;
pub mod particle;
pub mod raytrace_dose;
pub mod run_options;
pub mod slab;
pub mod source;
pub mod spherical_correction;
pub mod spherical_forward_run;
pub mod spherical_run;
pub mod track;
pub mod vtk;
pub mod weight;
pub mod workflow;

/// Reuse the existing multigroup/cross-section tables. The 3D code only needs
/// read access to evaluate scatter/total cross sections and dose responses.
pub type XsDatabase = crate::physics::PhysicsTables;

/// Reuse the existing particle taxonomy (Proton, Neutron, Electron, Photon,
/// Alpha, Deuteron, Triton, He3, HeavyIon{z,a}).
pub type ParticleType = crate::physics::ParticleKind;

pub use particle::TransportMode;

/// Re-export the geometry vector type so downstream `mc3d` code has one source.
pub use geometry::DVec3;

/// Re-export the shared geometric tolerance (`1e-10`).
pub use geometry::EPSILON;
