//! Mesh-level repair (docs/STEP_IMPORT_PLAN.md §4, rung 2): fixes applied
//! after welding when the B-rep ladder wasn't enough.
//!
//! - **Orientation unification**: BFS across manifold edges flips triangles
//!   until every component winds consistently, then flips whole components
//!   that end up inside-out (negative signed volume). Repairs the
//!   `misoriented_edges` class of defect.
//! - **Hole filling**: boundary-edge loops with perimeter below a threshold
//!   are triangulated by ear clipping in their best-fit plane, wound to
//!   oppose the surrounding triangles. Repairs the `boundary_edges` class.
//!
//! Both are conservative: they never move vertices and never touch
//! non-manifold edges (>2 incident triangles), which have no safe local fix.

use std::collections::HashMap;

use crate::mesh::IndexedMesh;

#[derive(Debug, Clone, Copy, Default)]
pub struct RepairStats {
    /// Triangles flipped by orientation unification.
    pub triangles_reoriented: usize,
    /// Boundary loops closed.
    pub holes_filled: usize,
    /// Triangles added by hole filling.
    pub fill_triangles: usize,
    /// Boundary loops left open (perimeter above threshold or degenerate).
    pub holes_left_open: usize,
}

/// Undirected edge key.
fn ekey(a: u32, b: u32) -> (u32, u32) {
    if a < b {
        (a, b)
    } else {
        (b, a)
    }
}

/// Make triangle windings consistent per connected component (across manifold
/// edges), then orient each closed-ish component outward via signed volume.
pub fn unify_orientation(mesh: &mut IndexedMesh) -> usize {
    let n = mesh.triangles.len();
    // Edge → incident triangles (manifold edges only get traversed).
    let mut edge_tris: HashMap<(u32, u32), Vec<u32>> = HashMap::new();
    for (t, tri) in mesh.triangles.iter().enumerate() {
        for (a, b) in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
            edge_tris.entry(ekey(a, b)).or_default().push(t as u32);
        }
    }

    let directed = |tri: &[u32; 3], a: u32, b: u32| -> bool {
        // True if the triangle traverses the edge as a→b.
        (tri[0] == a && tri[1] == b) || (tri[1] == a && tri[2] == b) || (tri[2] == a && tri[0] == b)
    };

    let mut visited = vec![false; n];
    let mut component = vec![usize::MAX; n];
    let mut flipped = vec![false; n];
    let mut n_components = 0usize;
    let mut total_flipped = 0usize;

    for seed in 0..n {
        if visited[seed] {
            continue;
        }
        let comp = n_components;
        n_components += 1;
        let mut stack = vec![seed];
        visited[seed] = true;
        component[seed] = comp;
        while let Some(t) = stack.pop() {
            let tri = mesh.triangles[t];
            for (a, b) in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
                let incident = &edge_tris[&ekey(a, b)];
                if incident.len() != 2 {
                    continue; // boundary or non-manifold: no orientation info
                }
                for &other in incident {
                    let o = other as usize;
                    if o == t || visited[o] {
                        continue;
                    }
                    // Consistent orientation ⇒ the neighbour traverses the
                    // shared edge in the opposite direction (b→a).
                    if directed(&mesh.triangles[o], a, b) {
                        mesh.triangles[o].swap(1, 2);
                        flipped[o] = true;
                        total_flipped += 1;
                    }
                    visited[o] = true;
                    component[o] = comp;
                    stack.push(o);
                }
            }
        }
    }

    // Outward orientation per component. A component here is a patch connected
    // across manifold edges, so it is CLOSED only if none of its triangles has a
    // boundary or non-manifold edge.
    //
    // - Closed: flip it when its signed volume is negative.
    // - Open: its "volume" depends on where the origin is, so it says nothing.
    //   (Using it anyway was a bug: where two bodies of one part touch, the
    //   shared edges are non-manifold, the surface falls into open patches, and
    //   each was flipped by a coin toss — which turned closed, correctly wound
    //   input into unbalanced edges.) Keep the orientation the mesher gave the
    //   majority of the patch instead: the BFS above may have flipped everything
    //   to agree with a seed that was itself the odd one out.
    let mut comp_open = vec![false; n_components];
    for (t, tri) in mesh.triangles.iter().enumerate() {
        for (a, b) in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
            if edge_tris[&ekey(a, b)].len() != 2 {
                comp_open[component[t]] = true;
            }
        }
    }
    let mut comp_vol = vec![0.0f64; n_components];
    let mut comp_size = vec![0usize; n_components];
    let mut comp_flipped = vec![0usize; n_components];
    for (t, tri) in mesh.triangles.iter().enumerate() {
        let (a, b, c) = (
            mesh.vertices[tri[0] as usize],
            mesh.vertices[tri[1] as usize],
            mesh.vertices[tri[2] as usize],
        );
        comp_vol[component[t]] += det3(a, b, c);
        comp_size[component[t]] += 1;
        comp_flipped[component[t]] += usize::from(flipped[t]);
    }
    for t in 0..n {
        let c = component[t];
        let invert = if comp_open[c] {
            2 * comp_flipped[c] > comp_size[c]
        } else {
            comp_vol[c] < -1e-30
        };
        if invert {
            mesh.triangles[t].swap(1, 2);
            if flipped[t] {
                total_flipped -= 1; // net-unflipped
                flipped[t] = false;
            } else {
                total_flipped += 1;
            }
        }
    }
    total_flipped
}

/// Triangles removed by [`remove_duplicate_triangles`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct DuplicateStats {
    /// Extra copies of a triangle wound the same way (the same face twice).
    pub same_winding: usize,
    /// Triangles removed in opposite-wound pairs (the wall between two bodies
    /// that share a face: zero thickness, no material on either side of it).
    pub cancelled: usize,
}

/// Remove coincident triangles (the same three vertices).
///
/// After welding, two bodies of one part that share a face each contribute that
/// face, wound opposite ways: an interior wall of zero thickness. A pair like
/// that is removed, which joins the bodies into one closed surface. Copies wound
/// the SAME way are one face listed twice; one is kept. Neither changes what is
/// inside the part, and both otherwise leave every edge of the face shared by
/// four triangles.
pub fn remove_duplicate_triangles(mesh: &mut IndexedMesh) -> DuplicateStats {
    // Sorted vertex triple -> (copies wound as an even permutation of it, odd).
    let mut groups: HashMap<[u32; 3], [u32; 2]> = HashMap::new();
    let key_and_parity = |t: &[u32; 3]| -> ([u32; 3], usize) {
        let mut k = *t;
        k.sort_unstable();
        // Rotations of the sorted triple are even, the rest odd.
        let even = (t[0] == k[0] && t[1] == k[1])
            || (t[0] == k[1] && t[1] == k[2])
            || (t[0] == k[2] && t[1] == k[0]);
        (k, usize::from(!even))
    };
    for t in &mesh.triangles {
        let (k, parity) = key_and_parity(t);
        groups.entry(k).or_insert([0, 0])[parity] += 1;
    }
    if groups.len() == mesh.triangles.len() {
        return DuplicateStats::default();
    }
    let mut stats = DuplicateStats::default();
    // How many of each winding survive: opposite pairs cancel, and what is left
    // (all one winding) collapses to a single triangle.
    let mut keep: HashMap<[u32; 3], [u32; 2]> = HashMap::with_capacity(groups.len());
    for (k, [even, odd]) in groups {
        let pairs = even.min(odd);
        let (rest_even, rest_odd) = (even - pairs, odd - pairs);
        stats.cancelled += 2 * pairs as usize;
        stats.same_winding += (rest_even + rest_odd).saturating_sub(1) as usize;
        keep.insert(k, [rest_even.min(1), rest_odd.min(1)]);
    }
    mesh.triangles.retain(|t| {
        let (k, parity) = key_and_parity(t);
        let slot = &mut keep.get_mut(&k).expect("every triangle was grouped")[parity];
        if *slot > 0 {
            *slot -= 1;
            true
        } else {
            false
        }
    });
    stats
}

fn det3(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}

/// Close boundary loops whose perimeter is at most `max_perimeter_cm`.
/// Loops are triangulated by ear clipping in their Newell-normal plane and
/// wound opposite to the surrounding triangles' boundary direction.
pub fn fill_holes(mesh: &mut IndexedMesh, max_perimeter_cm: f64) -> RepairStats {
    let mut stats = RepairStats::default();

    // Directed boundary edges: appear exactly once and only forward.
    let mut edges: HashMap<(u32, u32), [u32; 2]> = HashMap::new();
    for tri in &mesh.triangles {
        for (a, b) in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
            let (key, slot) = if a < b { ((a, b), 0) } else { ((b, a), 1) };
            edges.entry(key).or_insert([0, 0])[slot] += 1;
        }
    }
    // next[a] = b for each directed boundary edge a→b (as traversed by the
    // existing triangle that owns it).
    let mut next: HashMap<u32, u32> = HashMap::new();
    for (&(lo, hi), &[fwd, rev]) in &edges {
        if fwd + rev != 1 {
            continue;
        }
        let (a, b) = if fwd == 1 { (lo, hi) } else { (hi, lo) };
        if next.insert(a, b).is_some() {
            // Vertex on more than one boundary loop (pinch point): bail on
            // filling anything through it by marking it invalid.
            next.insert(a, u32::MAX);
        }
    }

    // Walk loops.
    let mut consumed: std::collections::HashSet<u32> = std::collections::HashSet::new();
    let starts: Vec<u32> = next.keys().copied().collect();
    for start in starts {
        if consumed.contains(&start) {
            continue;
        }
        let mut loop_verts = vec![start];
        let mut cur = start;
        let closed = loop {
            match next.get(&cur) {
                Some(&n) if n != u32::MAX => {
                    if n == start {
                        break true;
                    }
                    if loop_verts.len() > 100_000 || loop_verts.contains(&n) {
                        break false; // non-simple; give up on this loop
                    }
                    loop_verts.push(n);
                    cur = n;
                }
                _ => break false,
            }
        };
        for &v in &loop_verts {
            consumed.insert(v);
        }
        if !closed || loop_verts.len() < 3 {
            stats.holes_left_open += usize::from(!closed && loop_verts.len() >= 2);
            continue;
        }

        let perimeter: f64 = loop_verts
            .iter()
            .zip(loop_verts.iter().cycle().skip(1))
            .map(|(&a, &b)| dist(mesh.vertices[a as usize], mesh.vertices[b as usize]))
            .sum();
        if perimeter > max_perimeter_cm {
            stats.holes_left_open += 1;
            continue;
        }

        // The loop follows the existing triangles' directed edges; fill
        // triangles must oppose them, so triangulate the reversed loop.
        loop_verts.reverse();
        let added = ear_clip(mesh, &loop_verts);
        if added > 0 {
            stats.holes_filled += 1;
            stats.fill_triangles += added;
        } else {
            stats.holes_left_open += 1;
        }
    }
    stats
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// Ear-clip the polygon `loop_verts` (already wound for the fill side) in its
/// Newell-plane projection; appends triangles to the mesh. Returns the number
/// of triangles added (0 on failure, mesh untouched).
fn ear_clip(mesh: &mut IndexedMesh, loop_verts: &[u32]) -> usize {
    let pts: Vec<[f64; 3]> = loop_verts
        .iter()
        .map(|&v| mesh.vertices[v as usize])
        .collect();

    // Newell normal → dominant-axis 2D projection.
    let mut normal = [0.0f64; 3];
    for i in 0..pts.len() {
        let p = pts[i];
        let q = pts[(i + 1) % pts.len()];
        normal[0] += (p[1] - q[1]) * (p[2] + q[2]);
        normal[1] += (p[2] - q[2]) * (p[0] + q[0]);
        normal[2] += (p[0] - q[0]) * (p[1] + q[1]);
    }
    let dominant = (0..3)
        .max_by(|&i, &j| normal[i].abs().partial_cmp(&normal[j].abs()).unwrap())
        .unwrap();
    let (u, v) = ((dominant + 1) % 3, (dominant + 2) % 3);
    // Keep the projected polygon CCW so the ear tests below are consistent.
    let flip_uv = normal[dominant] < 0.0;
    let proj: Vec<[f64; 2]> = pts
        .iter()
        .map(|p| if flip_uv { [p[v], p[u]] } else { [p[u], p[v]] })
        .collect();

    let cross2 = |o: [f64; 2], a: [f64; 2], b: [f64; 2]| -> f64 {
        (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    };
    let in_tri = |p: [f64; 2], a: [f64; 2], b: [f64; 2], c: [f64; 2]| -> bool {
        let d1 = cross2(a, b, p);
        let d2 = cross2(b, c, p);
        let d3 = cross2(c, a, p);
        (d1 >= 0.0 && d2 >= 0.0 && d3 >= 0.0) || (d1 <= 0.0 && d2 <= 0.0 && d3 <= 0.0)
    };

    let mut idx: Vec<usize> = (0..loop_verts.len()).collect();
    let mut out: Vec<[u32; 3]> = Vec::with_capacity(loop_verts.len() - 2);
    let mut guard = 0usize;
    while idx.len() > 3 {
        guard += 1;
        if guard > loop_verts.len() * loop_verts.len() {
            return 0; // non-simple polygon; refuse rather than emit garbage
        }
        let mut clipped = false;
        for i in 0..idx.len() {
            let (ia, ib, ic) = (
                idx[(i + idx.len() - 1) % idx.len()],
                idx[i],
                idx[(i + 1) % idx.len()],
            );
            if cross2(proj[ia], proj[ib], proj[ic]) <= 0.0 {
                continue; // reflex
            }
            let ear_ok = idx
                .iter()
                .filter(|&&j| j != ia && j != ib && j != ic)
                .all(|&j| !in_tri(proj[j], proj[ia], proj[ib], proj[ic]));
            if ear_ok {
                out.push([loop_verts[ia], loop_verts[ib], loop_verts[ic]]);
                idx.remove(i);
                clipped = true;
                break;
            }
        }
        if !clipped {
            return 0;
        }
    }
    out.push([loop_verts[idx[0]], loop_verts[idx[1]], loop_verts[idx[2]]]);
    let added = out.len();
    mesh.triangles.extend(out);
    added
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::{audit, weld};

    fn cube_raw() -> (Vec<f64>, Vec<u32>) {
        let mut verts = Vec::new();
        let mut tris = Vec::new();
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
            if sign > 0.5 {
                tris.extend_from_slice(&[base, base + 1, base + 2, base, base + 2, base + 3]);
            } else {
                tris.extend_from_slice(&[base, base + 2, base + 1, base, base + 3, base + 2]);
            }
        }
        (verts, tris)
    }

    /// Two unit cubes sharing the face x = 1, as two bodies of one part: after
    /// welding, that face is there twice, wound opposite ways.
    fn two_cubes_sharing_a_face() -> IndexedMesh {
        let (v, t) = cube_raw();
        let mut verts = v.clone();
        for c in v.chunks(3) {
            verts.extend([c[0] + 1.0, c[1], c[2]]);
        }
        let mut tris = t.clone();
        tris.extend(t.iter().map(|i| i + 24));
        weld(&verts, &tris, 1.0, 1e-9)
    }

    #[test]
    fn a_shared_face_between_two_bodies_is_removed() {
        let mut m = two_cubes_sharing_a_face();
        assert_eq!(m.triangles.len(), 24);
        assert!(!audit(&mut m.clone()).watertight || audit(&mut m.clone()).nonmanifold_edges > 0);
        let stats = remove_duplicate_triangles(&mut m);
        assert_eq!(
            stats,
            DuplicateStats {
                same_winding: 0,
                cancelled: 4
            }
        );
        assert_eq!(m.triangles.len(), 20);
        unify_orientation(&mut m);
        let a = audit(&mut m);
        assert!(a.watertight, "{a:?}");
        assert_eq!(a.nonmanifold_edges, 0);
        assert!((a.volume_cm3 - 2.0).abs() < 1e-12, "{}", a.volume_cm3);
    }

    #[test]
    fn a_face_listed_twice_keeps_one_copy() {
        let (v, mut t) = cube_raw();
        t.extend_from_slice(&[t[0], t[1], t[2]]);
        // A rotation of the same triangle is the same winding.
        t.extend_from_slice(&[t[4], t[5], t[3]]);
        let mut m = weld(&v, &t, 1.0, 1e-9);
        let stats = remove_duplicate_triangles(&mut m);
        assert_eq!(
            stats,
            DuplicateStats {
                same_winding: 2,
                cancelled: 0
            }
        );
        assert_eq!(m.triangles.len(), 12);
        assert!(audit(&mut m).watertight);
        // And a clean mesh is left alone.
        assert_eq!(
            remove_duplicate_triangles(&mut m),
            DuplicateStats::default()
        );
    }

    /// Two cubes touching along ONE EDGE: four triangles share it, two each way.
    /// Closed (exact volume, even ray crossings) though not manifold, and the
    /// orientation pass must not disturb it. It used to flip the patches by the
    /// sign of an open patch's "volume".
    #[test]
    fn bodies_touching_along_an_edge_stay_closed() {
        let (v, t) = cube_raw();
        let mut verts = v.clone();
        for c in v.chunks(3) {
            verts.extend([c[0] + 1.0, c[1] + 1.0, c[2]]);
        }
        let mut tris = t.clone();
        tris.extend(t.iter().map(|i| i + 24));
        // Far from the origin, where an open patch's signed volume is garbage.
        for c in verts.chunks_mut(3) {
            c[0] -= 40.0;
            c[1] += 17.0;
            c[2] -= 5.0;
        }
        let mut m = weld(&verts, &tris, 1.0, 1e-9);
        assert_eq!(
            remove_duplicate_triangles(&mut m),
            DuplicateStats::default()
        );
        assert_eq!(unify_orientation(&mut m), 0);
        let a = audit(&mut m);
        assert_eq!(a.nonmanifold_edges, 1);
        assert!(a.watertight, "{a:?}");
        assert!((a.volume_cm3 - 2.0).abs() < 1e-9, "{}", a.volume_cm3);
    }

    /// An unbalanced non-manifold edge (a fin: a third sheet hanging off a
    /// closed body's edge) is still a defect.
    #[test]
    fn a_fin_on_a_closed_body_is_not_watertight() {
        let (mut v, mut t) = cube_raw();
        v.extend([0.5, 0.5, 3.0]);
        t.extend_from_slice(&[0, 1, 24]);
        let mut m = weld(&v, &t, 1.0, 1e-9);
        let a = audit(&mut m);
        assert!(a.nonmanifold_edges >= 1);
        assert!(!a.watertight);
    }

    /// The same defect with no free edge to give it away: a wall inside a closed
    /// body, listed once instead of once from each side.
    #[test]
    fn a_wall_listed_once_is_not_watertight() {
        let mut m = two_cubes_sharing_a_face();
        // Each cube has two triangles on x = 1; drop the second cube's.
        let on_wall = |m: &IndexedMesh, t: &[u32; 3]| {
            t.iter()
                .all(|&i| (m.vertices[i as usize][0] - 1.0).abs() < 1e-9)
        };
        let second: Vec<[u32; 3]> = m.triangles.split_off(12);
        let kept: Vec<[u32; 3]> = second.into_iter().filter(|t| !on_wall(&m, t)).collect();
        m.triangles.extend(kept);
        assert_eq!(m.triangles.len(), 22);
        let a = audit(&mut m);
        assert_eq!(a.boundary_edges, 0, "{a:?}");
        assert!(!a.watertight, "{a:?}");
    }

    #[test]
    fn flipped_triangle_gets_reoriented() {
        let (verts, tris) = cube_raw();
        let mut mesh = weld(&verts, &tris, 1.0, 1e-6);
        mesh.triangles[4].swap(1, 2); // sabotage one triangle
        assert!(audit(&mut mesh.clone()).misoriented_edges > 0);

        let flipped = unify_orientation(&mut mesh);
        assert_eq!(flipped, 1);
        let a = audit(&mut mesh);
        assert!(a.watertight, "{a:?}");
        assert!((a.volume_cm3 - 1.0).abs() < 1e-12);
    }

    #[test]
    fn fully_inverted_mesh_gets_flipped_outward() {
        let (verts, mut tris) = cube_raw();
        for t in tris.chunks_exact_mut(3) {
            t.swap(1, 2);
        }
        let mut mesh = weld(&verts, &tris, 1.0, 1e-6);
        unify_orientation(&mut mesh);
        let a = audit(&mut mesh);
        assert!(a.watertight && !a.flipped_winding, "{a:?}");
        assert!(a.volume_cm3 > 0.0);
    }

    #[test]
    fn missing_triangle_hole_gets_filled() {
        let (verts, tris) = cube_raw();
        let mut mesh = weld(&verts, &tris, 1.0, 1e-6);
        mesh.triangles.remove(7);
        assert_eq!(audit(&mut mesh.clone()).boundary_edges, 3);

        let stats = fill_holes(&mut mesh, 10.0);
        assert_eq!(stats.holes_filled, 1);
        assert_eq!(stats.fill_triangles, 1);
        let a = audit(&mut mesh);
        assert!(a.watertight, "{a:?}");
        assert!((a.volume_cm3 - 1.0).abs() < 1e-12);
    }

    #[test]
    fn missing_face_quad_hole_gets_filled() {
        let (verts, tris) = cube_raw();
        let mut mesh = weld(&verts, &tris, 1.0, 1e-6);
        // Remove both triangles of the z=1 face → square hole, perimeter 4.
        mesh.triangles.remove(3);
        mesh.triangles.remove(2);
        assert_eq!(audit(&mut mesh.clone()).boundary_edges, 4);

        let stats = fill_holes(&mut mesh, 10.0);
        assert_eq!(stats.holes_filled, 1);
        assert_eq!(stats.fill_triangles, 2);
        let a = audit(&mut mesh);
        assert!(a.watertight, "{a:?}");
        assert!((a.volume_cm3 - 1.0).abs() < 1e-12);
    }

    #[test]
    fn big_holes_respect_the_perimeter_threshold() {
        let (verts, tris) = cube_raw();
        let mut mesh = weld(&verts, &tris, 1.0, 1e-6);
        mesh.triangles.remove(3);
        mesh.triangles.remove(2);
        let stats = fill_holes(&mut mesh, 1.0); // perimeter 4 > 1
        assert_eq!(stats.holes_filled, 0);
        assert_eq!(stats.holes_left_open, 1);
        assert!(!audit(&mut mesh).watertight);
    }
}
