//! Safety-radius invariant: `Geometry::safety_distance(p)` must NEVER exceed
//! the boundary distance along any direction — the MC stepper uses it to skip
//! boundary searches, so an overestimate would let particles tunnel through
//! surfaces. Checked on the analytic sphere fixture and on a mesh-cube scene
//! (the CAD-import case the optimization exists for).

use geometry::{build_test_geometry, fibonacci_sphere, DVec3};

fn check_safety_invariant(geometry: &geometry::Geometry, points: &[DVec3]) {
    let dirs = fibonacci_sphere(64);
    for &p in points {
        let region = geometry.which_region(p).expect("point in a region");
        let safety = geometry.safety_distance(p);
        assert!(
            safety.is_finite() && safety >= 0.0,
            "{p:?}: safety {safety}"
        );
        for &d in &dirs {
            let hit = geometry.distance_to_boundary(p, d, region);
            if hit.distance.is_finite() {
                assert!(
                    safety <= hit.distance + 1e-9,
                    "{p:?} dir {d:?}: safety {safety} exceeds boundary {}",
                    hit.distance
                );
            }
        }
    }
}

#[test]
fn safety_never_exceeds_boundary_distance_analytic() {
    // Iron core r<5, water shell 5<r<10, world beyond.
    let geometry = build_test_geometry();
    let points = [
        DVec3::ZERO,
        DVec3::new(2.0, 1.0, -0.5),
        DVec3::new(4.9, 0.0, 0.0),
        DVec3::new(6.5, 2.0, 1.0),
        DVec3::new(9.9, 0.1, 0.0),
        DVec3::new(12.0, -3.0, 4.0),
    ];
    check_safety_invariant(&geometry, &points);
    // Deep inside the core the safety must be useful, not merely valid.
    assert!(geometry.safety_distance(DVec3::ZERO) > 4.9);
}

#[test]
fn safety_is_exact_on_mesh_cube() {
    use geometry::{Region, RegionNode, Sense, Surface, TriMesh};
    use std::sync::Arc;
    let mut vertices = Vec::new();
    for z in [-1.0f64, 1.0] {
        for y in [-1.0, 1.0] {
            for x in [-1.0, 1.0] {
                vertices.push(DVec3::new(x, y, z));
            }
        }
    }
    let quads: [[u32; 4]; 6] = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    let mut triangles = Vec::new();
    for q in quads {
        triangles.push([q[0], q[1], q[2]]);
        triangles.push([q[0], q[2], q[3]]);
    }
    let mesh = TriMesh::new(vertices, triangles);
    let geometry = geometry::Geometry::new(
        vec![Surface::Mesh(Arc::new(mesh)), Surface::So(10.0)],
        vec![
            Region {
                id: 0,
                name: "cube".into(),
                material_id: 1,
                density: None,
                importance: 1.0,
                is_void: false,
                is_world: false,
                tree: RegionNode::Halfspace {
                    surface_id: 0,
                    sense: Sense::Negative,
                },
            },
            Region {
                id: 1,
                name: "world".into(),
                material_id: 0,
                density: None,
                importance: 0.0,
                is_void: true,
                is_world: true,
                tree: RegionNode::Halfspace {
                    surface_id: 0,
                    sense: Sense::Positive,
                },
            },
        ],
        Vec::new(),
    );
    // Exact distances to [-1, 1]³, inside and out, face, edge and corner.
    let cases = [
        (DVec3::ZERO, 1.0),
        (DVec3::new(0.95, 0.0, 0.0), 0.05),
        (DVec3::new(0.5, -0.3, 0.7), 0.3),
        (DVec3::new(0.9, 0.9, 0.9), 0.1),
        (DVec3::new(1.5, 0.2, -0.4), 0.5),
        (DVec3::new(-5.0, 2.0, 1.0), 17f64.sqrt()),
        (DVec3::new(2.0, 2.0, -2.0), 3f64.sqrt()),
    ];
    for (p, want) in cases {
        let s = geometry.safety_distance(p);
        assert!((s - want).abs() < 1e-9, "{p:?}: safety {s} != {want}");
    }
    check_safety_invariant(&geometry, &cases.map(|(p, _)| p));
}
