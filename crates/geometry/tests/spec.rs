//! Part 1.6 acceptance tests for the geometry crate.

use geometry::{build_test_geometry, parse_geometry, DetectorKind, Geometry};
use glam::DVec3;

const DECK: &str = include_str!("../test_case.mcnp");

fn approx(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

// Test 1 — Point membership.
#[test]
fn test1_point_membership() {
    let g = build_test_geometry();
    assert_eq!(g.which_region(DVec3::new(0.0, 0.0, 0.0)), Some(0));
    assert_eq!(g.which_region(DVec3::new(0.0, 0.0, 7.5)), Some(1));
    assert_eq!(g.which_region(DVec3::new(0.0, 0.0, 15.0)), Some(2));
    assert_eq!(g.which_region(DVec3::new(0.0, 0.0, 25.0)), Some(3));
}

// Test 2 — Boundary crossing along the z-axis from the origin.
#[test]
fn test2_boundary_crossings() {
    let g = build_test_geometry();
    let dir = DVec3::Z;

    let hit = g.distance_to_boundary(DVec3::ZERO, dir, 0);
    assert!(
        approx(hit.distance, 5.0, 1e-6),
        "first hit {}",
        hit.distance
    );
    assert_eq!(hit.next_region_id, Some(1));
    assert_eq!(hit.surface_id, Some(1));

    let p1 = DVec3::ZERO + dir * hit.distance; // (0,0,5)
    let hit = g.distance_to_boundary(p1, dir, 1);
    assert!(approx(hit.distance, 5.0, 1e-6));
    assert_eq!(hit.next_region_id, Some(2));
    assert!(approx((p1 + dir * hit.distance).z, 10.0, 1e-6));

    let p2 = p1 + dir * hit.distance; // (0,0,10)
    let hit = g.distance_to_boundary(p2, dir, 2);
    assert!(approx(hit.distance, 10.0, 1e-6));
    assert_eq!(hit.next_region_id, Some(3));
    assert!(approx((p2 + dir * hit.distance).z, 20.0, 1e-6));
    assert!(g.is_kill_region(hit.next_region_id.unwrap()));
}

// Test 3 — Kill regions (world boundary only; void regions stream as vacuum).
#[test]
fn test3_kill_regions() {
    let g = build_test_geometry();
    assert!(!g.is_kill_region(2));
    assert!(g.is_kill_region(3));
    assert!(!g.is_kill_region(0));
    assert!(!g.is_kill_region(1));
}

// Test 4 — Parser round-trip reproduces the point checks.
#[test]
fn test4_parser_round_trip() {
    let g: Geometry = parse_geometry(DECK).expect("parse test_case.mcnp");
    assert_eq!(g.which_region(DVec3::new(0.0, 0.0, 0.0)), Some(0));
    assert_eq!(g.which_region(DVec3::new(0.0, 0.0, 7.5)), Some(1));
    assert_eq!(g.which_region(DVec3::new(0.0, 0.0, 15.0)), Some(2));
    assert_eq!(g.which_region(DVec3::new(0.0, 0.0, 25.0)), Some(3));

    // Region classification round-trips from the deck.
    assert_eq!(g.regions[0].material_id, 1);
    assert_eq!(g.regions[1].material_id, 2);
    assert!(g.regions[2].is_void);
    assert!(g.regions[3].is_world);
    assert!(!g.is_kill_region(2));
    assert!(g.is_kill_region(3));
}

// Test 5 — Normal vectors.
#[test]
fn test5_normals() {
    let g = build_test_geometry();
    let n1 = g.surfaces[1].normal(DVec3::new(5.0, 0.0, 0.0));
    assert!((n1 - DVec3::X).length() < 1e-6, "n1={n1:?}");
    let n2 = g.surfaces[2].normal(DVec3::new(0.0, 10.0, 0.0));
    assert!((n2 - DVec3::Y).length() < 1e-6, "n2={n2:?}");
}

// Test 6 — Detector parsing.
#[test]
fn test6_detector_parsing() {
    let g = parse_geometry(DECK).expect("parse test_case.mcnp");
    assert_eq!(g.detectors.len(), 3);

    match &g.detectors[0].kind {
        DetectorKind::Point { position } => {
            assert!((*position - DVec3::ZERO).length() < 1e-12);
        }
        other => panic!("detectors[0] should be Point, got {other:?}"),
    }
    match g.detectors[1].kind {
        DetectorKind::Surface { surface_id } => assert_eq!(surface_id, 2),
        ref other => panic!("detectors[1] should be Surface, got {other:?}"),
    }
    match g.detectors[2].kind {
        DetectorKind::Volume { region_id } => assert_eq!(region_id, 1),
        ref other => panic!("detectors[2] should be Volume, got {other:?}"),
    }
}
