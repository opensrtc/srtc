//! Coupled multigroup physics data shared by the 3D Monte Carlo transport.
//!
//! `data` loads the coupled transfer matrices, group sources, and the
//! dose-response detector from `multigroup_coupled.h5`. The 3D MC forward and
//! adjoint stacks read the same library; the adjoint operator is the transpose
//! of the forward one (`t_adjoint` vs `t_forward`).

pub mod data;

pub use data::MultigroupData;
