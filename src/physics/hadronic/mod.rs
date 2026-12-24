//! Nuclear reactions for the 1D engine (and the deterministic raytrace, which
//! averages over the same sampler).
//!
//! Data come from `hadronic.h5`, where each (projectile, material) pair carries
//! a set of named channels with σ(E) [barn per atom of the material's mean
//! composition], product rows, and optional absolute yields and emission
//! spectra:
//!
//! * **Evaluated channels** (JENDL-5 / ENDF, MT-named, e.g.
//!   `proton_Al_inelastic`) for n, p and light ions up to 200 MeV.
//! * **`<proj>_<material>_g4he`** — p and n above 200 MeV, from Geant4
//!   (FTFP_BERT) tables in `data/reference/hadron_he` (`srtc_data::hadron_he`).
//!   It starts just above the evaluated channels, so the two never overlap.
//! * **`<proj>_<material>_g4ion`** — d, t, ³He, α and the principal GCR
//!   isotope of each Z = 3–28, 10 MeV/n – 10 GeV/n (flat above), from Geant4
//!   tables in `data/reference/ion_frag` (`srtc_data::ion_frag`). An isotope
//!   without its own table reads the same-Z one at equal MeV/n
//!   ([`HadronicTables::resolve`]).
//! * **[`analytic::fallback`]** — a crude parameterised σ and fragmentation
//!   model, used only when the tables give zero σ: projectiles with no table
//!   (Z > 28 ions) and energies above a channel's top.
//!
//! Sampling: [`tabulated::sampling`] picks a channel in proportion to σ, and
//! [`tabulated::spawn_products`] turns its products into weighted secondaries.

pub mod analytic;
pub mod heavy_ion;
pub mod library;
pub mod tables;
pub mod tabulated;

pub use tables::HadronicTables;
