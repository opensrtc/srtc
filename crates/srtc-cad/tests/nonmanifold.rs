//! A part whose bodies touch is closed but not manifold. The importer now calls
//! such a mesh watertight, which makes the runtime use strict ray-parity
//! containment on it — so that containment has to be right there.

use geometry::{DVec3, TriMesh};
use srtc_cad::mesh::{audit, weld, IndexedMesh};
use srtc_cad::repair::{remove_duplicate_triangles, unify_orientation};

/// A unit cube at `origin`, four vertices per face (as a mesher emits it).
fn cube(origin: [f64; 3], verts: &mut Vec<f64>, tris: &mut Vec<u32>) {
    for (axis, sign) in [(0, 0.0), (0, 1.0), (1, 0.0), (1, 1.0), (2, 0.0), (2, 1.0)] {
        let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
        let base = (verts.len() / 3) as u32;
        for (du, dv) in [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)] {
            let mut p = origin;
            p[axis] += sign;
            p[u] += du;
            p[v] += dv;
            verts.extend_from_slice(&p);
        }
        if sign > 0.5 {
            tris.extend_from_slice(&[base, base + 1, base + 2, base, base + 2, base + 3]);
        } else {
            tris.extend_from_slice(&[base, base + 2, base + 1, base, base + 3, base + 2]);
        }
    }
}

fn repaired(origins: &[[f64; 3]]) -> IndexedMesh {
    let (mut v, mut t) = (Vec::new(), Vec::new());
    for o in origins {
        cube(*o, &mut v, &mut t);
    }
    let mut m = weld(&v, &t, 1.0, 1e-9);
    remove_duplicate_triangles(&mut m);
    unify_orientation(&mut m);
    m
}

fn runtime(m: &IndexedMesh) -> TriMesh {
    let verts = m
        .vertices
        .iter()
        .map(|p| DVec3::new(p[0], p[1], p[2]))
        .collect();
    TriMesh::new(verts, m.triangles.clone())
}

/// Deterministic points in the box [lo, hi).
fn points(lo: [f64; 3], hi: [f64; 3], n: usize) -> Vec<DVec3> {
    let mut s = 0x2545_f491_4f6c_dd1d_u64;
    let mut next = move || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 11) as f64 / (1u64 << 53) as f64
    };
    (0..n)
        .map(|_| {
            DVec3::new(
                lo[0] + (hi[0] - lo[0]) * next(),
                lo[1] + (hi[1] - lo[1]) * next(),
                lo[2] + (hi[2] - lo[2]) * next(),
            )
        })
        .collect()
}

fn check(origins: &[[f64; 3]], expect_nonmanifold: usize) {
    let mut m = repaired(origins);
    let a = audit(&mut m);
    assert!(a.watertight, "{a:?}");
    assert_eq!(a.nonmanifold_edges, expect_nonmanifold);
    assert!((a.volume_cm3 - origins.len() as f64).abs() < 1e-9);

    let mesh = runtime(&m);
    let inside = |p: DVec3| {
        origins.iter().any(|o| {
            (0..3).all(|k| {
                let x = [p.x, p.y, p.z][k] - o[k];
                x > 0.0 && x < 1.0
            })
        })
    };
    let mut n_in = 0;
    for p in points([-0.5, -0.5, -0.5], [2.5, 2.5, 1.5], 20_000) {
        assert_eq!(mesh.contains(p), inside(p), "{p:?}");
        n_in += usize::from(inside(p));
    }
    assert!(n_in > 1000, "the sample must reach inside ({n_in})");
}

#[test]
fn two_bodies_sharing_a_face_become_one_closed_solid() {
    check(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], 0);
}

#[test]
fn two_bodies_touching_along_an_edge_are_contained_correctly() {
    check(&[[0.0, 0.0, 0.0], [1.0, 1.0, 0.0]], 1);
}
