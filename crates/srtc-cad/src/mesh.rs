//! Indexed triangle meshes: vertex welding, manifold audit, integral
//! properties. Pure geometry — no OCCT types cross into this module.

use std::collections::HashMap;

/// Shared-vertex triangle mesh. Positions in cm.
#[derive(Debug, Clone)]
pub struct IndexedMesh {
    pub vertices: Vec<[f64; 3]>,
    pub triangles: Vec<[u32; 3]>,
}

/// Result of the manifold/orientation audit.
#[derive(Debug, Clone)]
pub struct MeshAudit {
    /// Undirected edges with exactly one incident triangle.
    pub boundary_edges: usize,
    /// Undirected edges with more than two incident triangles.
    pub nonmanifold_edges: usize,
    /// Edges with two incident triangles winding the same way.
    pub misoriented_edges: usize,
    /// Closed, 2-manifold, consistently outward-oriented.
    pub watertight: bool,
    /// All windings were flipped because the signed volume came out negative.
    pub flipped_winding: bool,
    /// Signed divergence-theorem volume (only meaningful when watertight).
    pub volume_cm3: f64,
    pub area_cm2: f64,
    pub bbox_min: [f64; 3],
    pub bbox_max: [f64; 3],
}

/// Weld raw per-face tessellation (as produced by the OCCT shim, xyz
/// interleaved) into a shared-vertex mesh. `scale` converts source units to cm
/// (0.1 for STEP mm). Vertices within `tol_cm` of each other merge; degenerate
/// triangles are dropped.
///
/// OCCT triangulates each B-rep face independently, so nodes along shared
/// edges are duplicated — welding is what closes the mesh.
pub fn weld(vertices_flat: &[f64], triangles_flat: &[u32], scale: f64, tol_cm: f64) -> IndexedMesh {
    assert_eq!(vertices_flat.len() % 3, 0);
    assert_eq!(triangles_flat.len() % 3, 0);
    let n_in = vertices_flat.len() / 3;
    let inv = 1.0 / tol_cm;
    let tol2 = tol_cm * tol_cm;

    // Spatial hash on a tol-sized grid; a point may match a neighbour cell, so
    // probe all 27.
    let mut grid: HashMap<[i64; 3], Vec<u32>> = HashMap::new();
    let mut vertices: Vec<[f64; 3]> = Vec::new();
    let mut remap: Vec<u32> = Vec::with_capacity(n_in);

    for i in 0..n_in {
        let p = [
            vertices_flat[3 * i] * scale,
            vertices_flat[3 * i + 1] * scale,
            vertices_flat[3 * i + 2] * scale,
        ];
        let cell = [
            (p[0] * inv).floor() as i64,
            (p[1] * inv).floor() as i64,
            (p[2] * inv).floor() as i64,
        ];
        let mut found: Option<u32> = None;
        'search: for dx in -1..=1i64 {
            for dy in -1..=1i64 {
                for dz in -1..=1i64 {
                    let key = [cell[0] + dx, cell[1] + dy, cell[2] + dz];
                    let Some(candidates) = grid.get(&key) else {
                        continue;
                    };
                    for &j in candidates {
                        let q = vertices[j as usize];
                        let d2 =
                            (p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2);
                        if d2 <= tol2 {
                            found = Some(j);
                            break 'search;
                        }
                    }
                }
            }
        }
        let idx = match found {
            Some(j) => j,
            None => {
                let j = vertices.len() as u32;
                vertices.push(p);
                grid.entry(cell).or_default().push(j);
                j
            }
        };
        remap.push(idx);
    }

    let mut triangles = Vec::with_capacity(triangles_flat.len() / 3);
    for t in triangles_flat.chunks_exact(3) {
        let (a, b, c) = (
            remap[t[0] as usize],
            remap[t[1] as usize],
            remap[t[2] as usize],
        );
        if a == b || b == c || a == c {
            continue;
        }
        triangles.push([a, b, c]);
    }

    IndexedMesh {
        vertices,
        triangles,
    }
}

/// Audit edge topology and orientation. If the mesh is watertight but wound
/// inward (negative signed volume), all triangle windings are flipped in place
/// so that stored meshes are always outward-oriented.
pub fn audit(mesh: &mut IndexedMesh) -> MeshAudit {
    // Per undirected edge (lo, hi): [count of (lo→hi) uses, count of (hi→lo)].
    let mut edges: HashMap<(u32, u32), [u32; 2]> = HashMap::new();
    for t in &mesh.triangles {
        for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            let (key, slot) = if a < b { ((a, b), 0) } else { ((b, a), 1) };
            edges.entry(key).or_insert([0, 0])[slot] += 1;
        }
    }

    // A surface is CLOSED when every edge is traversed as often one way as the
    // other: then it has no rim, the divergence-theorem volume is exact and a ray
    // crosses it an even number of times from outside. Two triangles per edge is
    // the usual case, but not the only one: where two bodies of a part touch
    // along an edge, or one body touches itself, four (or six) triangles share
    // it, two each way. That is non-manifold and still closed, so it counts as
    // watertight; `nonmanifold_edges` still reports how many there are. Only an
    // UNBALANCED non-manifold edge (three one way, one the other) is a defect.
    let (mut boundary, mut nonmanifold, mut misoriented) = (0usize, 0usize, 0usize);
    let mut unbalanced = 0usize;
    for &[fwd, rev] in edges.values() {
        let total = fwd + rev;
        if total == 1 {
            boundary += 1;
        } else if total > 2 {
            nonmanifold += 1;
            if fwd != rev {
                unbalanced += 1;
            }
        } else if fwd != 1 {
            // Two triangles share the edge in the same direction: one is
            // wound inside-out relative to the other.
            misoriented += 1;
        }
    }
    let watertight =
        !mesh.triangles.is_empty() && boundary == 0 && unbalanced == 0 && misoriented == 0;

    let mut volume = signed_volume(mesh);
    let mut flipped = false;
    if watertight && volume < 0.0 {
        for t in &mut mesh.triangles {
            t.swap(1, 2);
        }
        volume = -volume;
        flipped = true;
    }

    let mut area = 0.0;
    for t in &mesh.triangles {
        let (v0, v1, v2) = (
            mesh.vertices[t[0] as usize],
            mesh.vertices[t[1] as usize],
            mesh.vertices[t[2] as usize],
        );
        let e1 = sub(v1, v0);
        let e2 = sub(v2, v0);
        area += 0.5 * norm(cross(e1, e2));
    }

    let mut bbox_min = [f64::INFINITY; 3];
    let mut bbox_max = [f64::NEG_INFINITY; 3];
    for v in &mesh.vertices {
        for k in 0..3 {
            bbox_min[k] = bbox_min[k].min(v[k]);
            bbox_max[k] = bbox_max[k].max(v[k]);
        }
    }

    MeshAudit {
        boundary_edges: boundary,
        nonmanifold_edges: nonmanifold,
        misoriented_edges: misoriented,
        watertight,
        flipped_winding: flipped,
        volume_cm3: volume,
        area_cm2: area,
        bbox_min,
        bbox_max,
    }
}

/// Divergence-theorem signed volume: V = Σ det(v0, v1, v2) / 6.
fn signed_volume(mesh: &IndexedMesh) -> f64 {
    let mut v6 = 0.0;
    for t in &mesh.triangles {
        let (v0, v1, v2) = (
            mesh.vertices[t[0] as usize],
            mesh.vertices[t[1] as usize],
            mesh.vertices[t[2] as usize],
        );
        v6 += dot(v0, cross(v1, v2));
    }
    v6 / 6.0
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A unit cube tessellated per-face (24 vertices, duplicated at corners),
    /// wound outward — mimics what the OCCT shim emits.
    fn raw_cube() -> (Vec<f64>, Vec<u32>) {
        let mut verts = Vec::new();
        let mut tris = Vec::new();
        // (axis, sign): face at axis=sign, spanned by the other two axes.
        for (axis, sign) in [(0, 0.0), (0, 1.0), (1, 0.0), (1, 1.0), (2, 0.0), (2, 1.0)] {
            let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
            let base = (verts.len() / 3) as u32;
            for (du, dv) in [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)] {
                let mut p = [0.0f64; 3];
                p[axis] = sign;
                p[u] = du;
                p[v] = dv;
                verts.extend_from_slice(&p);
            }
            // CCW when viewed from outside: flip for the sign=0 faces.
            if sign > 0.5 {
                tris.extend_from_slice(&[base, base + 1, base + 2, base, base + 2, base + 3]);
            } else {
                tris.extend_from_slice(&[base, base + 2, base + 1, base, base + 3, base + 2]);
            }
        }
        (verts, tris)
    }

    #[test]
    fn weld_and_audit_cube() {
        let (verts, tris) = raw_cube();
        let mut mesh = weld(&verts, &tris, 1.0, 1e-6);
        assert_eq!(mesh.vertices.len(), 8, "cube corners must weld 24 → 8");
        assert_eq!(mesh.triangles.len(), 12);
        let audit = audit(&mut mesh);
        assert!(audit.watertight, "{audit:?}");
        assert!(!audit.flipped_winding);
        assert!((audit.volume_cm3 - 1.0).abs() < 1e-12);
        assert!((audit.area_cm2 - 6.0).abs() < 1e-12);
    }

    #[test]
    fn inward_cube_gets_flipped() {
        let (verts, mut tris) = raw_cube();
        for t in tris.chunks_exact_mut(3) {
            t.swap(1, 2);
        }
        let mut mesh = weld(&verts, &tris, 1.0, 1e-6);
        let audit = audit(&mut mesh);
        assert!(audit.watertight);
        assert!(audit.flipped_winding);
        assert!((audit.volume_cm3 - 1.0).abs() < 1e-12);
    }

    #[test]
    fn open_mesh_is_not_watertight() {
        let (verts, tris) = raw_cube();
        let mut mesh = weld(&verts, &tris[..tris.len() - 6], 1.0, 1e-6);
        let audit = audit(&mut mesh);
        assert!(!audit.watertight);
        assert_eq!(
            audit.boundary_edges, 4,
            "one missing quad → 4 boundary edges"
        );
    }

    #[test]
    fn degenerate_triangles_dropped() {
        let verts = vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0];
        let tris = vec![0, 1, 2, 0, 1, 1];
        let mesh = weld(&verts, &tris, 1.0, 1e-6);
        assert_eq!(mesh.triangles.len(), 1);
    }
}
