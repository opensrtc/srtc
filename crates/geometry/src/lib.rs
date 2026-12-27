//! CSG geometry engine for 3D radiation transport.
//!
//! This crate is independent of the transport/physics crates: it knows only
//! about surfaces, boolean region trees, and the geometric placement of
//! detectors. The transport crate layers tallies/scoring on top of the
//! lightweight [`Detector`] descriptors parsed from `FC` cards here.
//!
//! All geometry math uses [`glam::DVec3`] (f64). Tolerance comparisons use the
//! single crate-wide [`EPSILON`].

pub(crate) mod accel;
pub mod bounds;
pub mod detector;
pub mod geometry;
pub mod mass;
pub mod mesh;
#[cfg(feature = "mesh_hdf5")]
pub mod mesh_io;
pub mod parser;
pub mod raytrace;
pub mod region;
pub mod roots;
pub mod surface;
pub mod surface_sample;
pub mod test_geometry;

pub use bounds::Aabb;
pub use detector::{Detector, DetectorKind};
pub use geometry::{
    walk_stats_enabled, BoundaryHit, Geometry, WALK_CAND_NS, WALK_PROBES, WALK_PROBE_NS,
    WALK_SEED_NS,
};
pub use mass::{MassReport, OverlapPair, RayMass, RegionMass, RegionVolume};
pub use mesh::{Containment, TriMesh};
pub use mesh::{CONTAIN_PARITY_NS, CONTAIN_WINDING_NS};
pub use parser::{
    cells_with_density_like_a_surface, parse_geometry, parse_geometry_file, resolve_mesh_refs,
    ParseError,
};
pub use raytrace::{fibonacci_hemisphere, fibonacci_sphere, RayPath, RaySegment};
pub use region::{CellDensity, Region, RegionNode, Sense};
pub use surface::Surface;
pub use surface_sample::{nudge_off_surface, SurfacePoint, SurfaceSampler, SURFACE_NUDGE};
pub use test_geometry::build_test_geometry;

pub use glam::DVec3;

/// Single tolerance used for every surface/region comparison in the crate.
pub const EPSILON: f64 = 1e-10;
