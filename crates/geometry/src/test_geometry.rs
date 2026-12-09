//! Reference spherical-shell benchmark geometry, built programmatically.
//!
//! Mirrors `test_case.mcnp`:
//!   * region 0 (cell 1): inner iron sphere, r < 5 cm, material 1
//!   * region 1 (cell 2): water shell, 5 < r < 10 cm, material 2
//!   * region 2 (cell 3): vacuum gap, 10 < r < 20 cm, void
//!   * region 3 (cell 4): outside world, r > 20 cm, world boundary (kill)
//!
//! Surfaces are stored 1-based (index = surface id); index 0 is a placeholder.

use glam::DVec3;

use crate::detector::Detector;
use crate::geometry::Geometry;
use crate::region::{Region, RegionNode, Sense};
use crate::surface::Surface;

fn neg(surface_id: usize) -> RegionNode {
    RegionNode::Halfspace {
        surface_id,
        sense: Sense::Negative,
    }
}

fn pos(surface_id: usize) -> RegionNode {
    RegionNode::Halfspace {
        surface_id,
        sense: Sense::Positive,
    }
}

/// Build the reference spherical-shell geometry.
pub fn build_test_geometry() -> Geometry {
    // Placeholder at index 0 so that surfaces[id] is a direct lookup.
    let surfaces = vec![
        Surface::Pz(f64::INFINITY), // index 0 placeholder (never referenced)
        Surface::So(5.0),           // surface 1
        Surface::So(10.0),          // surface 2
        Surface::So(20.0),          // surface 3
    ];

    let regions = vec![
        Region {
            id: 0,
            name: "inner iron sphere".to_string(),
            material_id: 1,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: neg(1),
        },
        Region {
            id: 1,
            name: "water shell".to_string(),
            material_id: 2,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: RegionNode::Intersection(vec![pos(1), neg(2)]),
        },
        Region {
            id: 2,
            name: "vacuum gap".to_string(),
            material_id: 0,
            density: None,
            importance: 1.0,
            is_void: true,
            is_world: false,
            tree: RegionNode::Intersection(vec![pos(2), neg(3)]),
        },
        Region {
            id: 3,
            name: "outside world".to_string(),
            material_id: 0,
            density: None,
            importance: 0.0,
            is_void: false,
            is_world: true,
            tree: pos(3),
        },
    ];

    let detectors = vec![
        Detector::point(1, "FC1", DVec3::ZERO),
        Detector::surface(2, "FC2", 2),
        Detector::volume(3, "FC3", 1),
    ];

    Geometry::new(surfaces, regions, detectors)
}
