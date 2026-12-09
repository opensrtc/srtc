//! Mesh-solid tracking validation (STEP import Phase 2).
//!
//! A `Surface::Mesh` cube must track *identically* to its analytic `Rpp` twin
//! through the full `Geometry` boundary walk, and an icosphere must match a
//! `Sph` within tessellation tolerance. This is the geometry-level guarantee
//! that mc3d dose on an imported part equals dose on the equivalent CSG part.

use std::sync::Arc;

use geometry::{
    fibonacci_sphere, parse_geometry, DVec3, Geometry, Region, RegionNode, Sense, Surface, TriMesh,
};

/// Axis-aligned cube [-1,1]^3, 12 outward triangles.
fn cube_mesh() -> TriMesh {
    let mut vertices = Vec::new();
    for z in [-1.0, 1.0] {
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
    TriMesh::new(vertices, triangles)
}

/// Unit icosphere: subdivided icosahedron, vertices normalized to r = 1,
/// wound outward (enforced via signed volume).
fn icosphere(subdivisions: u32) -> TriMesh {
    let phi = (1.0 + 5.0f64.sqrt()) / 2.0;
    let mut vertices: Vec<DVec3> = [
        (-1.0, phi, 0.0),
        (1.0, phi, 0.0),
        (-1.0, -phi, 0.0),
        (1.0, -phi, 0.0),
        (0.0, -1.0, phi),
        (0.0, 1.0, phi),
        (0.0, -1.0, -phi),
        (0.0, 1.0, -phi),
        (phi, 0.0, -1.0),
        (phi, 0.0, 1.0),
        (-phi, 0.0, -1.0),
        (-phi, 0.0, 1.0),
    ]
    .iter()
    .map(|&(x, y, z)| DVec3::new(x, y, z).normalize())
    .collect();
    let mut triangles: Vec<[u32; 3]> = vec![
        [0, 11, 5],
        [0, 5, 1],
        [0, 1, 7],
        [0, 7, 10],
        [0, 10, 11],
        [1, 5, 9],
        [5, 11, 4],
        [11, 10, 2],
        [10, 7, 6],
        [7, 1, 8],
        [3, 9, 4],
        [3, 4, 2],
        [3, 2, 6],
        [3, 6, 8],
        [3, 8, 9],
        [4, 9, 5],
        [2, 4, 11],
        [6, 2, 10],
        [8, 6, 7],
        [9, 8, 1],
    ];

    use std::collections::HashMap;
    for _ in 0..subdivisions {
        let mut midpoint: HashMap<(u32, u32), u32> = HashMap::new();
        let mut mid = |a: u32, b: u32, vertices: &mut Vec<DVec3>| -> u32 {
            let key = (a.min(b), a.max(b));
            *midpoint.entry(key).or_insert_with(|| {
                let m = ((vertices[a as usize] + vertices[b as usize]) / 2.0).normalize();
                vertices.push(m);
                (vertices.len() - 1) as u32
            })
        };
        let mut next = Vec::with_capacity(triangles.len() * 4);
        for [a, b, c] in triangles {
            let ab = mid(a, b, &mut vertices);
            let bc = mid(b, c, &mut vertices);
            let ca = mid(c, a, &mut vertices);
            next.extend_from_slice(&[[a, ab, ca], [b, bc, ab], [c, ca, bc], [ab, bc, ca]]);
        }
        triangles = next;
    }

    // Enforce outward winding.
    let volume: f64 = triangles
        .iter()
        .map(|&[a, b, c]| {
            vertices[a as usize].dot(vertices[b as usize].cross(vertices[c as usize]))
        })
        .sum::<f64>()
        / 6.0;
    if volume < 0.0 {
        for t in &mut triangles {
            t.swap(1, 2);
        }
    }
    TriMesh::new(vertices, triangles)
}

/// Three-region geometry: solid (surface id 1) inside a vacuum gap inside a
/// world sphere of radius 10 (surface id 2).
fn geometry_with_solid(solid: Surface) -> Geometry {
    // Index-0 placeholder must stay finite: serde_json maps f64::INFINITY to
    // null, which would break the roundtrip test.
    let surfaces = vec![Surface::Pz(1.0e30), solid, Surface::So(10.0)];
    let regions = vec![
        Region {
            id: 0,
            name: "part".into(),
            material_id: 1,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: RegionNode::Halfspace {
                surface_id: 1,
                sense: Sense::Negative,
            },
        },
        Region {
            id: 1,
            name: "gap".into(),
            material_id: 0,
            density: None,
            importance: 1.0,
            is_void: true,
            is_world: false,
            tree: RegionNode::Intersection(vec![
                RegionNode::Halfspace {
                    surface_id: 1,
                    sense: Sense::Positive,
                },
                RegionNode::Halfspace {
                    surface_id: 2,
                    sense: Sense::Negative,
                },
            ]),
        },
        Region {
            id: 2,
            name: "world".into(),
            material_id: 0,
            density: None,
            importance: 0.0,
            is_void: false,
            is_world: true,
            tree: RegionNode::Halfspace {
                surface_id: 2,
                sense: Sense::Positive,
            },
        },
    ];
    Geometry::new(surfaces, regions, Vec::new())
}

/// Total path length spent in region 0 walking the ray to the world boundary.
fn chord_in_part(g: &Geometry, origin: DVec3, dir: DVec3) -> f64 {
    let mut region = g.which_region(origin).expect("ray origin inside geometry");
    let mut pos = origin;
    let mut total = 0.0;
    for _ in 0..64 {
        let hit = g.distance_to_boundary(pos, dir, region);
        if !hit.distance.is_finite() {
            break;
        }
        if region == 0 {
            total += hit.distance;
        }
        pos += dir * hit.distance;
        match hit.next_region_id {
            Some(next) if !g.regions[next].is_world => region = next,
            _ => break,
        }
    }
    total
}

#[test]
fn mesh_cube_tracks_identically_to_rpp() {
    let mesh_geom = geometry_with_solid(Surface::Mesh(Arc::new(cube_mesh())));
    let csg_geom = geometry_with_solid(Surface::Rpp {
        xmin: -1.0,
        xmax: 1.0,
        ymin: -1.0,
        ymax: 1.0,
        zmin: -1.0,
        zmax: 1.0,
    });

    let mut hits = 0;
    for dir in fibonacci_sphere(200) {
        // Rays aimed through the cube center from just inside the world sphere.
        let origin = -dir * 5.0;
        let mesh_chord = chord_in_part(&mesh_geom, origin, dir);
        let csg_chord = chord_in_part(&csg_geom, origin, dir);
        assert!(
            (mesh_chord - csg_chord).abs() < 1e-9,
            "dir {dir:?}: mesh {mesh_chord} vs csg {csg_chord}"
        );
        if csg_chord > 0.0 {
            hits += 1;
        }
    }
    assert_eq!(hits, 200, "center-aimed rays must all cross the cube");
}

#[test]
fn mesh_icosphere_matches_analytic_sphere_within_tolerance() {
    let mesh = icosphere(3); // 1280 triangles
    let mesh_geom = geometry_with_solid(Surface::Mesh(Arc::new(mesh)));

    for dir in fibonacci_sphere(100) {
        // Offset each ray slightly off dead-center: the icosahedron has whole
        // edge rings lying exactly in symmetry planes (e.g. z = 0), and a ray
        // *in* such a plane grazes shared edges degenerately. Real transport
        // rays are MC-sampled and never sit on these measure-zero planes;
        // robust handling of exact grazes is the Phase-4 tolerant-tracking
        // work item.
        let perp = dir.cross(DVec3::new(0.377, 0.577, 0.727)).normalize() * 1e-3;
        let origin = -dir * 5.0 + perp;
        let chord = chord_in_part(&mesh_geom, origin, dir);
        // Analytic chord ~2r = 2 (minus the 1e-3 offset, ~1e-6). The
        // tessellated sphere is inscribed, so chords come up short by at most
        // the level-3 icosphere's planarity defect (< 1%).
        assert!(
            chord <= 2.0 + 1e-9 && chord > 2.0 * 0.99,
            "dir {dir:?}: chord {chord}"
        );
    }
}

#[test]
fn mesh_region_point_membership() {
    let g = geometry_with_solid(Surface::Mesh(Arc::new(cube_mesh())));
    assert_eq!(g.which_region(DVec3::ZERO), Some(0));
    assert_eq!(g.which_region(DVec3::new(0.9, 0.9, -0.9)), Some(0));
    assert_eq!(g.which_region(DVec3::new(2.0, 0.0, 0.0)), Some(1));
    assert_eq!(g.which_region(DVec3::new(11.0, 0.0, 0.0)), Some(2));
}

#[test]
fn mesh_boundary_normal_is_face_normal() {
    let g = geometry_with_solid(Surface::Mesh(Arc::new(cube_mesh())));
    // From inside the cube toward +X: boundary at x = 1 with outward normal +X.
    let hit = g.distance_to_boundary(DVec3::new(0.0, 0.1, 0.2), DVec3::X, 0);
    assert!((hit.distance - 1.0).abs() < 1e-9);
    assert!((hit.surface_normal - DVec3::X).length() < 1e-9);
    assert_eq!(hit.next_region_id, Some(1));
}

#[test]
fn parser_accepts_mesh_card() {
    let deck = "\
1 1 -2.7 -10 imp:p=1
2 0 10 imp:p=0
c
10 MESH file=part.geo/geometry.h5 part=p0000 scale=2.0 offset=1,-2,0.5
";
    let g = parse_geometry(deck).expect("parse");
    match &g.surfaces[10] {
        Surface::MeshRef {
            file,
            part,
            instance,
            scale,
            rotate,
            offset,
        } => {
            assert_eq!(file, "part.geo/geometry.h5");
            assert_eq!(part.as_deref(), Some("p0000"));
            assert_eq!(*instance, None);
            assert_eq!(*scale, 2.0);
            assert_eq!(*offset, [1.0, -2.0, 0.5]);
            assert_eq!(*rotate, None, "a card without rotate= carries no rotation");
        }
        other => panic!("expected MeshRef, got {other:?}"),
    }
}

#[test]
fn parser_accepts_mesh_rotate() {
    let deck = "\
1 1 -2.7 -10 imp:p=1
2 0 10 imp:p=0
c
10 MESH file=part.geo/geometry.h5 part=p0000 rotate=0,0,90 offset=1,2,3
";
    let g = parse_geometry(deck).expect("parse");
    let Surface::MeshRef { rotate, offset, .. } = &g.surfaces[10] else {
        panic!("expected MeshRef");
    };
    assert_eq!(*rotate, Some([0.0, 0.0, 90.0]));
    assert_eq!(*offset, [1.0, 2.0, 3.0]);
}

/// An all-zero rotation must normalise to `None`, so a card that round-trips
/// through the emitter does not accumulate a redundant `rotate=0,0,0`.
#[test]
fn zero_rotation_is_not_a_rotation() {
    let deck = "\
1 1 -2.7 -10 imp:p=1
2 0 10 imp:p=0
c
10 MESH file=part.geo/geometry.h5 rotate=0,0,0
";
    let g = parse_geometry(deck).expect("parse");
    let Surface::MeshRef { rotate, .. } = &g.surfaces[10] else {
        panic!("expected MeshRef");
    };
    assert_eq!(*rotate, None);
}

#[test]
fn malformed_rotate_is_rejected() {
    let deck = "\
1 1 -2.7 -10 imp:p=1
2 0 10 imp:p=0
c
10 MESH file=part.geo/geometry.h5 rotate=0,90
";
    let err = parse_geometry(deck).expect_err("two-component rotate must not parse");
    assert!(
        err.to_string().contains("rotate expects rx,ry,rz"),
        "unhelpful error: {err}"
    );
}

#[test]
fn geometry_with_mesh_serde_roundtrips() {
    let g = geometry_with_solid(Surface::Mesh(Arc::new(cube_mesh())));
    let json = serde_json::to_string(&g).expect("serialize");
    let g2: Geometry = serde_json::from_str(&json).expect("deserialize");
    for dir in fibonacci_sphere(20) {
        let origin = -dir * 5.0;
        assert!((chord_in_part(&g, origin, dir) - chord_in_part(&g2, origin, dir)).abs() < 1e-12);
    }
}

// ── geometry.h5 loading (mesh_hdf5 feature) ─────────────────────────────────

#[cfg(feature = "mesh_hdf5")]
mod hdf5_loading {
    use super::*;
    use std::str::FromStr;

    /// Write a minimal schema-v1 artifact holding the [-1,1]^3 cube as p0000.
    fn write_cube_artifact(path: &std::path::Path) {
        use hdf5::types::VarLenUnicode;
        let file = hdf5::File::create(path).unwrap();
        let schema_attr = file.new_attr::<VarLenUnicode>().create("schema").unwrap();
        schema_attr
            .write_scalar(&VarLenUnicode::from_str("srtc-cad-geometry").unwrap())
            .unwrap();
        let parts = file.create_group("parts").unwrap();
        let g = parts.create_group("p0000").unwrap();
        let name_attr = g.new_attr::<VarLenUnicode>().create("name").unwrap();
        name_attr
            .write_scalar(&VarLenUnicode::from_str("cube").unwrap())
            .unwrap();

        let mesh = cube_mesh();
        let flat_v: Vec<f64> = mesh
            .vertices()
            .iter()
            .flat_map(|v| [v.x, v.y, v.z])
            .collect();
        let flat_t: Vec<u32> = mesh.triangles().iter().flatten().copied().collect();
        g.new_dataset_builder()
            .with_data(
                &ndarray::Array2::from_shape_vec((mesh.vertices().len(), 3), flat_v).unwrap(),
            )
            .create("vertices")
            .unwrap();
        g.new_dataset_builder()
            .with_data(
                &ndarray::Array2::from_shape_vec((mesh.triangles().len(), 3), flat_t).unwrap(),
            )
            .create("triangles")
            .unwrap();
    }

    #[test]
    fn deck_with_mesh_card_loads_and_tracks() {
        let dir = tempfile::tempdir().unwrap();
        write_cube_artifact(&dir.path().join("geometry.h5"));
        let deck_path = dir.path().join("cube.mcnp");
        std::fs::write(
            &deck_path,
            "\
1 1 -2.7 -10 imp:p=1
2 0 10 -20 imp:p=1
3 0 20 imp:p=0
c
10 MESH file=geometry.h5 part=cube
20 SO 10
",
        )
        .unwrap();

        let g = geometry::parse_geometry_file(&deck_path).expect("load deck + mesh");
        assert!(matches!(g.surfaces[10], Surface::Mesh(_)));
        assert_eq!(g.which_region(DVec3::ZERO), Some(0));
        let hit = g.distance_to_boundary(DVec3::new(-5.0, 0.1, 0.2), DVec3::X, 1);
        assert!((hit.distance - 4.0).abs() < 1e-9, "{hit:?}");
        assert_eq!(hit.next_region_id, Some(0));
    }

    /// `rotate=` must actually rotate the loaded geometry, about the parent
    /// frame's origin and BEFORE `offset` — the rigid-placement order a CAD
    /// assembly level uses, so a viewer group and a MESH card compose alike.
    ///
    /// `cube_mesh` spans [-1, 1] on each axis (side 2), centred on its own origin,
    /// so rotating it about Z leaves its centre fixed and `offset` then places it —
    /// the placed centre must be identical rotated or not. The rotation reaching
    /// the vertices is proven separately by the 45° widening below.
    #[test]
    fn mesh_rotate_applies_before_offset() {
        let dir = tempfile::tempdir().unwrap();
        let h5 = dir.path().join("geometry.h5");
        write_cube_artifact(&h5);

        let plain = geometry::mesh_io::load_trimesh(&h5, None, None, 1.0, None, [10.0, 0.0, 0.0])
            .expect("load unrotated");
        let spun = geometry::mesh_io::load_trimesh(
            &h5,
            None,
            None,
            1.0,
            Some([0.0, 0.0, 90.0]),
            [10.0, 0.0, 0.0],
        )
        .expect("load rotated");

        let centre = |m: &geometry::TriMesh| {
            let vs = m.vertices();
            let mut lo = DVec3::splat(f64::INFINITY);
            let mut hi = DVec3::splat(f64::NEG_INFINITY);
            for v in vs {
                lo = lo.min(*v);
                hi = hi.max(*v);
            }
            (lo + hi) * 0.5
        };
        let (a, b) = (centre(&plain), centre(&spun));
        assert!(
            (a - DVec3::new(10.0, 0.0, 0.0)).length() < 1e-9,
            "unrotated at {a}"
        );
        assert!(
            (b - DVec3::new(10.0, 0.0, 0.0)).length() < 1e-9,
            "offset is applied in the WORLD frame after the rotation, so the \
             placed centre should not move: {b}"
        );

        // The rotation is visible in the part's own extent: a cube is symmetric,
        // so prove the rotation reached the vertices by rotating something with a
        // distinguishable axis — 45° leaves the AABB wider than the cube's side.
        let tilted =
            geometry::mesh_io::load_trimesh(&h5, None, None, 1.0, Some([0.0, 0.0, 45.0]), [0.0; 3])
                .expect("load tilted");
        let vs = tilted.vertices();
        let mut lo = DVec3::splat(f64::INFINITY);
        let mut hi = DVec3::splat(f64::NEG_INFINITY);
        for v in vs {
            lo = lo.min(*v);
            hi = hi.max(*v);
        }
        let width = hi.x - lo.x;
        let expected = 2.0 * std::f64::consts::SQRT_2; // side 2, rotated 45° about Z
        assert!(
            (width - expected).abs() < 1e-9,
            "45° about Z should widen the side-2 cube to 2√2 = {expected}, got {width}"
        );
    }

    #[test]
    fn selecting_missing_part_lists_available() {
        let dir = tempfile::tempdir().unwrap();
        let h5 = dir.path().join("geometry.h5");
        write_cube_artifact(&h5);
        let err = geometry::mesh_io::load_trimesh(&h5, Some("nope"), None, 1.0, None, [0.0; 3])
            .unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("nope") && msg.contains("p0000"), "{msg}");
    }

    /// Extend the cube artifact with a v2 `/instances` table: instance 0 is
    /// identity, instance 1 rotates 90° about +Z and translates by (5, 0, 1).
    fn write_instances(path: &std::path::Path) {
        use hdf5::types::VarLenUnicode;
        let file = hdf5::File::open_rw(path).unwrap();
        let gi = file.create_group("instances").unwrap();
        gi.new_dataset_builder()
            .with_data(&ndarray::arr1(&[0u32, 0u32]))
            .create("prototype")
            .unwrap();
        #[rustfmt::skip]
        let transforms = ndarray::Array2::from_shape_vec((2, 12), vec![
            1.0, 0.0, 0.0, 0.0,   0.0, 1.0, 0.0, 0.0,   0.0, 0.0, 1.0, 0.0,
            0.0, -1.0, 0.0, 5.0,  1.0, 0.0, 0.0, 0.0,   0.0, 0.0, 1.0, 1.0,
        ]).unwrap();
        gi.new_dataset_builder()
            .with_data(&transforms)
            .create("transform")
            .unwrap();
        let paths: Vec<VarLenUnicode> = ["asm/cube_a", "asm/cube_b"]
            .iter()
            .map(|s| VarLenUnicode::from_str(s).unwrap())
            .collect();
        gi.new_dataset_builder()
            .with_data(&ndarray::arr1(&paths))
            .create("path")
            .unwrap();
    }

    #[test]
    fn instance_selector_applies_stored_transform() {
        let dir = tempfile::tempdir().unwrap();
        let h5 = dir.path().join("geometry.h5");
        write_cube_artifact(&h5);
        write_instances(&h5);

        // By index: rotation 90° about Z then translate (5, 0, 1). The cube
        // spans [-1,1]^3, so the placed copy spans [4,6]×[-1,1]×[0,2].
        let by_index =
            geometry::mesh_io::load_trimesh(&h5, None, Some("1"), 1.0, None, [0.0; 3]).unwrap();
        let (lo, hi) = by_index.aabb();
        assert!((lo - DVec3::new(4.0, -1.0, 0.0)).length() < 1e-12, "{lo:?}");
        assert!((hi - DVec3::new(6.0, 1.0, 2.0)).length() < 1e-12, "{hi:?}");
        assert!(by_index.contains(DVec3::new(5.0, 0.0, 1.0)));
        assert!(!by_index.contains(DVec3::ZERO));

        // By occurrence path: same placement.
        let by_path =
            geometry::mesh_io::load_trimesh(&h5, None, Some("asm/cube_b"), 1.0, None, [0.0; 3])
                .unwrap();
        assert_eq!(by_index.vertices(), by_path.vertices());

        // Identity instance equals the plain part load.
        let ident =
            geometry::mesh_io::load_trimesh(&h5, None, Some("0"), 1.0, None, [0.0; 3]).unwrap();
        let plain =
            geometry::mesh_io::load_trimesh(&h5, Some("p0000"), None, 1.0, None, [0.0; 3]).unwrap();
        assert_eq!(ident.vertices(), plain.vertices());

        // The MESH deck card path: instance= and offset= compose (offset last).
        let deck_path = dir.path().join("scene.mcnp");
        std::fs::write(
            &deck_path,
            "\
1 1 -2.7 -10 imp:p=1
2 0 10 imp:p=0
c
10 MESH file=geometry.h5 instance=1 offset=0,0,-1
",
        )
        .unwrap();
        let g = geometry::parse_geometry_file(&deck_path).unwrap();
        assert_eq!(g.which_region(DVec3::new(5.0, 0.0, 0.0)), Some(0));
        assert_eq!(g.which_region(DVec3::ZERO), Some(1));

        // Errors carry hints.
        let err = geometry::mesh_io::load_trimesh(&h5, None, Some("99"), 1.0, None, [0.0; 3])
            .unwrap_err();
        assert!(err.to_string().contains("out of range"), "{err}");
    }
}
