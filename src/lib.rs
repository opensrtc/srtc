pub mod adjoint;
pub mod charging;
pub mod damage;
pub mod data;
pub mod debug;
pub mod fxhash;
pub mod io;
pub mod kernel;
mod library_cache;
pub mod library_coverage;
pub mod parallel;
pub mod physics;
pub mod provenance;
pub mod raytrace;
// Test-time policy for missing physics data; see the module docs.
pub mod tally;
pub mod testsupport;
pub mod transport;
pub mod validation;
pub mod variance;

#[cfg(feature = "geometry_3d")]
pub mod cell_density;
#[cfg(feature = "geometry_3d")]
pub mod cell_materials;

/// Phase 2: 3D Monte Carlo transport (forward + adjoint) layered on the CSG
/// `geometry` crate. Entirely behind the default-off `geometry_3d` feature so
/// the 1D baseline is unaffected.
#[cfg(feature = "geometry_3d")]
pub mod mc3d;

/// Without `geometry_3d`, only the coupled-group block layout is compiled: the
/// adjoint data path (`adjoint::data`) needs it to find a species' block in the
/// multigroup library, and it depends on nothing 3D.
#[cfg(not(feature = "geometry_3d"))]
pub mod mc3d {
    pub type ParticleType = crate::physics::ParticleKind;
    #[path = "coupled.rs"]
    pub mod coupled;
}

/// Test helper: `true` when the built HDF5 physics libraries are present under
/// `data/processed`. Data-dependent unit tests skip when they are absent — the CI
/// "fast" tier builds no libraries (the full ENDF→HDF5 build needs data unavailable in
/// CI), so those tests run in local dev / the physics tier where the libraries exist.
#[cfg(test)]
pub(crate) fn processed_libraries_present() -> bool {
    std::path::Path::new("data/processed/em_stopping.h5").exists()
}

pub const MEV_TO_J: f64 = 1.602_176_634e-13;
/// Absorbed dose conversion: 1 J/kg = 1 Gy = 100 rad.
pub const J_PER_KG_TO_RAD: f64 = 100.0;
/// Elementary charge [C], exact by the SI definition. Numerically this is
/// `MEV_TO_J * 1e-6` — the same defining constant, which is why 1 eV = 1.602…e-19 J
/// and one electron carries 1.602…e-19 C. Kept as its own name because the two are
/// used for different things (energy deposition vs charge transport) and a reader
/// should not have to rederive that they coincide.
pub const ELEMENTARY_CHARGE_C: f64 = 1.602_176_634e-19;
/// Seconds in a day. SRTC's source spectra are per-day by convention, so anything
/// reported as a per-second rate (a charging current density, say) divides by this.
pub const SECONDS_PER_DAY: f64 = 86_400.0;
/// Legacy reference datasets (e.g. OLTARIS) are tabulated in mGy/day.
pub const MGY_TO_RAD: f64 = 0.1;
