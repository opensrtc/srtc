//! Turn a CSG region into something the browser can draw, keeping the picture
//! faithful to the transport geometry.
//!
//! Two render paths:
//! - **Primitive** — a region that is a single solid macrobody (`RPP`/`RCC`/`SPH`)
//!   or plain sphere (`SO`/`S`) is sent as exact parameters so the frontend draws a
//!   crisp Three.js box/cylinder/sphere.
//! - **Mesh** — any other region (shells, unions, complements, hollow subtracts) is
//!   meshed by sampling `region.contains()` on a grid inside the region's AABB and
//!   emitting the boundary faces. This matches transport truth at the grid
//!   resolution (blocky; can be refined to marching cubes later). Hollow/subtract
//!   shells come out correct for free because membership already encodes them.

use geometry::region::{RegionNode, Sense};
use geometry::{Aabb, Geometry, Surface};
use glam::DVec3;
use serde::Serialize;

/// Default voxel samples per axis for the mesh path.
pub const DEFAULT_GRID: usize = 56;

/// Exact primitive parameters (world coordinates, centimetres).
#[derive(Debug, Clone, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Primitive {
    /// Axis-aligned box.
    Box {
        center: [f64; 3],
        half: [f64; 3],
    },
    /// Cylinder: base-centre `base`, axis vector `axis` (length = height), `radius`.
    Cylinder {
        base: [f64; 3],
        axis: [f64; 3],
        radius: f64,
    },
    Sphere {
        center: [f64; 3],
        radius: f64,
    },
}

/// How the frontend should draw a region.
#[derive(Debug, Clone, Serialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum RenderShape {
    Primitive {
        primitive: Primitive,
    },
    /// Flat-shaded triangle soup: `positions`/`normals` are xyz-triples, `indices`
    /// are triangle vertex indices.
    Mesh {
        positions: Vec<f32>,
        normals: Vec<f32>,
        indices: Vec<u32>,
    },
    /// One placed occurrence of a shared prototype mesh: `proto` indexes the
    /// scene's `mesh_protos`, `transform` is world-from-part (row-major 3×4,
    /// cm). Assemblies place hundreds of instances of a few dozen prototypes —
    /// sending each one as baked triangle soup was the viewer's biggest cost.
    MeshInstance {
        proto: usize,
        transform: [f64; 12],
    },
    /// Region could not be bounded/meshed (e.g. the infinite world cell).
    None,
}

/// A shared prototype mesh, indexed and display-decimated. No normals: the
/// frontend flat-shades with derivative normals.
#[derive(Debug, Clone, Serialize)]
pub struct MeshProtoRender {
    pub positions: Vec<f32>,
    pub indices: Vec<u32>,
    /// Source triangle count before display decimation.
    pub source_triangles: usize,
}

/// Display triangle budget per prototype. Transport always uses the full
/// mesh; this only bounds what the browser has to draw.
const PROTO_TRI_BUDGET: usize = 10_000;

/// Indexed, budgeted display mesh for one prototype. Meshes over budget are
/// reduced by vertex clustering on successively coarser grids — crude but
/// fast, and fine for a display proxy (transport still sees exact triangles).
pub fn proto_render(mesh: &geometry::TriMesh) -> MeshProtoRender {
    let verts = mesh.vertices();
    let tris = mesh.triangles();
    let indexed = |vs: &[DVec3], ts: &[[u32; 3]]| MeshProtoRender {
        positions: vs
            .iter()
            .flat_map(|p| [p.x as f32, p.y as f32, p.z as f32])
            .collect(),
        indices: ts.iter().flat_map(|t| [t[0], t[1], t[2]]).collect(),
        source_triangles: tris.len(),
    };
    if tris.len() <= PROTO_TRI_BUDGET {
        return indexed(verts, tris);
    }
    let (mut lo, mut hi) = (DVec3::splat(f64::INFINITY), DVec3::splat(f64::NEG_INFINITY));
    for v in verts {
        lo = lo.min(*v);
        hi = hi.max(*v);
    }
    let extent = (hi - lo).max_element().max(1e-9);
    let mut best: Option<(Vec<DVec3>, Vec<[u32; 3]>)> = None;
    for grid in [192usize, 128, 96, 64, 48, 32, 24, 16, 12, 8] {
        let cell = extent / grid as f64;
        let mut cell_index: std::collections::HashMap<(i32, i32, i32), u32> =
            std::collections::HashMap::new();
        let mut sums: Vec<(DVec3, u32)> = Vec::new();
        let mut vert_cell: Vec<u32> = Vec::with_capacity(verts.len());
        for v in verts {
            let k = (
                ((v.x - lo.x) / cell) as i32,
                ((v.y - lo.y) / cell) as i32,
                ((v.z - lo.z) / cell) as i32,
            );
            let idx = *cell_index.entry(k).or_insert_with(|| {
                sums.push((DVec3::ZERO, 0));
                (sums.len() - 1) as u32
            });
            sums[idx as usize].0 += *v;
            sums[idx as usize].1 += 1;
            vert_cell.push(idx);
        }
        let mut faces: Vec<[u32; 3]> = Vec::new();
        for t in tris {
            let (a, b, c) = (
                vert_cell[t[0] as usize],
                vert_cell[t[1] as usize],
                vert_cell[t[2] as usize],
            );
            if a != b && b != c && a != c {
                faces.push([a, b, c]);
            }
        }
        let vs: Vec<DVec3> = sums.iter().map(|(s, n)| *s / *n as f64).collect();
        let under = faces.len() <= PROTO_TRI_BUDGET;
        best = Some((vs, faces));
        if under {
            break;
        }
    }
    let (vs, faces) = best.expect("cluster ladder is non-empty");
    indexed(&vs, &faces)
}

/// Build the render shape for `region_id`. `scene` clamps unbounded region AABBs.
pub fn region_render(
    geometry: &Geometry,
    region_id: usize,
    scene: Aabb,
    grid: usize,
) -> RenderShape {
    let region = &geometry.regions[region_id];
    if region.is_world {
        return RenderShape::None;
    }
    if let Some(prim) = lone_primitive(&region.tree, &geometry.surfaces) {
        return RenderShape::Primitive { primitive: prim };
    }
    // A region that is exactly the inside of one STEP-imported mesh renders
    // its actual triangles (exact, and far cheaper than voxel sampling a
    // potentially large tessellation). Mesh surfaces in *compound* trees
    // still go through the voxel path below, which is correct because
    // membership queries see the resolved mesh.
    if let Some(mesh) = lone_mesh(&region.tree, &geometry.surfaces) {
        return trimesh_render(mesh);
    }
    // A solid rotated box (`BOX` macrobody) renders its exact 12 triangles;
    // hollow ones fall through to the voxel path like other shells.
    if let Some((v, a1, a2, a3)) = lone_box_mb(&region.tree, &geometry.surfaces) {
        return box_mb_render(v, a1, a2, a3);
    }
    mesh_region(geometry, region_id, scene, grid)
}

/// Recognise a region that is exactly `-surf` of one `Surface::BoxMb`.
fn lone_box_mb(
    tree: &RegionNode,
    surfaces: &[Surface],
) -> Option<([f64; 3], [f64; 3], [f64; 3], [f64; 3])> {
    let node = match tree {
        RegionNode::Intersection(children) | RegionNode::Union(children) if children.len() == 1 => {
            &children[0]
        }
        other => other,
    };
    let RegionNode::Halfspace {
        surface_id,
        sense: Sense::Negative,
    } = node
    else {
        return None;
    };
    match surfaces.get(*surface_id) {
        Some(Surface::BoxMb { v, a1, a2, a3 }) => Some((*v, *a1, *a2, *a3)),
        _ => None,
    }
}

/// Exact flat-shaded triangles for a BOX macrobody: 6 faces × 2 tris.
fn box_mb_render(v: [f64; 3], a1: [f64; 3], a2: [f64; 3], a3: [f64; 3]) -> RenderShape {
    let v = DVec3::from_array(v);
    let e = [
        DVec3::from_array(a1),
        DVec3::from_array(a2),
        DVec3::from_array(a3),
    ];
    let mut positions: Vec<f32> = Vec::with_capacity(6 * 4 * 3);
    let mut normals: Vec<f32> = Vec::with_capacity(6 * 4 * 3);
    let mut indices: Vec<u32> = Vec::with_capacity(6 * 6);
    for i in 0..3 {
        let (ax, u, w) = (e[i], e[(i + 1) % 3], e[(i + 2) % 3]);
        let n_hat = ax.normalize_or_zero();
        // (low corner, outward normal, quad edge order chosen so the winding
        // matches the outward normal for a right-handed edge triple)
        for (base, n, q1, q2) in [(v, -n_hat, w, u), (v + ax, n_hat, u, w)] {
            let start = (positions.len() / 3) as u32;
            for corner in [base, base + q1, base + q1 + q2, base + q2] {
                positions.extend([corner.x as f32, corner.y as f32, corner.z as f32]);
                normals.extend([n.x as f32, n.y as f32, n.z as f32]);
            }
            indices.extend([start, start + 1, start + 2, start, start + 2, start + 3]);
        }
    }
    RenderShape::Mesh {
        positions,
        normals,
        indices,
    }
}

/// Surface id of a region that is exactly `-surf` of one `Surface::Mesh`
/// (the shape STEP-imported parts take) — for the shared-prototype fast path.
pub fn lone_mesh_surface_id(tree: &RegionNode, surfaces: &[Surface]) -> Option<usize> {
    let node = match tree {
        RegionNode::Intersection(children) | RegionNode::Union(children) if children.len() == 1 => {
            &children[0]
        }
        other => other,
    };
    let RegionNode::Halfspace {
        surface_id,
        sense: Sense::Negative,
    } = node
    else {
        return None;
    };
    matches!(surfaces.get(*surface_id), Some(Surface::Mesh(_))).then_some(*surface_id)
}

/// Recognise a region that is exactly `-surf` of one `Surface::Mesh`.
fn lone_mesh<'g>(tree: &RegionNode, surfaces: &'g [Surface]) -> Option<&'g geometry::TriMesh> {
    let node = match tree {
        RegionNode::Intersection(children) | RegionNode::Union(children) if children.len() == 1 => {
            &children[0]
        }
        other => other,
    };
    let RegionNode::Halfspace {
        surface_id,
        sense: Sense::Negative,
    } = node
    else {
        return None;
    };
    match surfaces.get(*surface_id) {
        Some(Surface::Mesh(m)) => Some(m),
        _ => None,
    }
}

/// Flat-shaded triangle soup straight from the imported mesh.
fn trimesh_render(mesh: &geometry::TriMesh) -> RenderShape {
    let verts = mesh.vertices();
    let tris = mesh.triangles();
    let mut positions = Vec::with_capacity(tris.len() * 9);
    let mut normals = Vec::with_capacity(tris.len() * 9);
    let mut indices = Vec::with_capacity(tris.len() * 3);
    for t in tris {
        let (a, b, c) = (
            verts[t[0] as usize],
            verts[t[1] as usize],
            verts[t[2] as usize],
        );
        let n = (b - a).cross(c - a).normalize_or_zero();
        for p in [a, b, c] {
            indices.push(positions.len() as u32 / 3);
            positions.extend_from_slice(&[p.x as f32, p.y as f32, p.z as f32]);
            normals.extend_from_slice(&[n.x as f32, n.y as f32, n.z as f32]);
        }
    }
    RenderShape::Mesh {
        positions,
        normals,
        indices,
    }
}

/// Recognise a region that is exactly the inside of one solid macrobody/sphere.
fn lone_primitive(tree: &RegionNode, surfaces: &[Surface]) -> Option<Primitive> {
    // Accept `-surf` (Negative halfspace), possibly wrapped in a 1-element
    // Intersection/Union produced by the parser.
    let node = match tree {
        RegionNode::Intersection(children) | RegionNode::Union(children) if children.len() == 1 => {
            &children[0]
        }
        other => other,
    };
    let RegionNode::Halfspace { surface_id, sense } = node else {
        return None;
    };
    if *sense != Sense::Negative {
        return None;
    }
    match surfaces.get(*surface_id)? {
        Surface::Rpp {
            xmin,
            xmax,
            ymin,
            ymax,
            zmin,
            zmax,
        } => Some(Primitive::Box {
            center: [
                (xmin + xmax) * 0.5,
                (ymin + ymax) * 0.5,
                (zmin + zmax) * 0.5,
            ],
            half: [
                (xmax - xmin).abs() * 0.5,
                (ymax - ymin).abs() * 0.5,
                (zmax - zmin).abs() * 0.5,
            ],
        }),
        Surface::Rcc {
            vx,
            vy,
            vz,
            hx,
            hy,
            hz,
            r,
        } => Some(Primitive::Cylinder {
            base: [*vx, *vy, *vz],
            axis: [*hx, *hy, *hz],
            radius: *r,
        }),
        Surface::So(r) => Some(Primitive::Sphere {
            center: [0.0, 0.0, 0.0],
            radius: *r,
        }),
        Surface::S { cx, cy, cz, r } | Surface::Sph { cx, cy, cz, r } => Some(Primitive::Sphere {
            center: [*cx, *cy, *cz],
            radius: *r,
        }),
        _ => None,
    }
}

/// Voxel boundary-face mesh of `region_id` over its (clamped) AABB.
fn mesh_region(geometry: &Geometry, region_id: usize, scene: Aabb, grid: usize) -> RenderShape {
    let region = &geometry.regions[region_id];
    let aabb = match geometry.region_aabb(region_id) {
        Some(a) if a.is_valid() => clamp_aabb(a, scene),
        _ => scene,
    };
    if !aabb.is_valid() || !finite_aabb(&aabb) {
        return RenderShape::None;
    }

    // Pad slightly so surface-touching faces are captured.
    let (mut lo, mut hi) = (DVec3::from(aabb.min), DVec3::from(aabb.max));
    let pad = (hi - lo) * 0.02 + DVec3::splat(1e-6);
    lo -= pad;
    hi += pad;

    let n = grid.max(2);
    let cell = (hi - lo) / n as f64;
    if cell.min_element() <= 0.0 {
        return RenderShape::None;
    }

    let idx = |i: usize, j: usize, k: usize| i + n * (j + n * k);
    let mut inside = vec![false; n * n * n];
    for k in 0..n {
        for j in 0..n {
            for i in 0..n {
                let center = lo
                    + DVec3::new(
                        (i as f64 + 0.5) * cell.x,
                        (j as f64 + 0.5) * cell.y,
                        (k as f64 + 0.5) * cell.z,
                    );
                inside[idx(i, j, k)] = region.tree.contains(center, &geometry.surfaces);
            }
        }
    }

    let mut positions: Vec<f32> = Vec::new();
    let mut normals: Vec<f32> = Vec::new();
    let mut indices: Vec<u32> = Vec::new();

    // For each inside voxel, emit any face whose neighbour is outside.
    // Faces: (-x,+x,-y,+y,-z,+z).
    let faces: [(i64, i64, i64); 6] = [
        (-1, 0, 0),
        (1, 0, 0),
        (0, -1, 0),
        (0, 1, 0),
        (0, 0, -1),
        (0, 0, 1),
    ];
    for k in 0..n {
        for j in 0..n {
            for i in 0..n {
                if !inside[idx(i, j, k)] {
                    continue;
                }
                for (di, dj, dk) in faces {
                    let (ni, nj, nk) = (i as i64 + di, j as i64 + dj, k as i64 + dk);
                    let neighbour_inside = ni >= 0
                        && nj >= 0
                        && nk >= 0
                        && (ni as usize) < n
                        && (nj as usize) < n
                        && (nk as usize) < n
                        && inside[idx(ni as usize, nj as usize, nk as usize)];
                    if neighbour_inside {
                        continue;
                    }
                    emit_face(
                        &mut positions,
                        &mut normals,
                        &mut indices,
                        lo,
                        cell,
                        (i, j, k),
                        (di, dj, dk),
                    );
                }
            }
        }
    }

    if indices.is_empty() {
        return RenderShape::None;
    }
    RenderShape::Mesh {
        positions,
        normals,
        indices,
    }
}

/// Emit the two triangles of one voxel face with an outward normal.
fn emit_face(
    positions: &mut Vec<f32>,
    normals: &mut Vec<f32>,
    indices: &mut Vec<u32>,
    lo: DVec3,
    cell: DVec3,
    (i, j, k): (usize, usize, usize),
    (di, dj, dk): (i64, i64, i64),
) {
    let corner = lo + DVec3::new(i as f64 * cell.x, j as f64 * cell.y, k as f64 * cell.z);
    let (ex, ey, ez) = (
        DVec3::new(cell.x, 0.0, 0.0),
        DVec3::new(0.0, cell.y, 0.0),
        DVec3::new(0.0, 0.0, cell.z),
    );
    let normal = DVec3::new(di as f64, dj as f64, dk as f64);

    // Pick the face origin and its two in-plane edge vectors so that
    // (edge_a × edge_b) points along `normal` (outward, CCW winding).
    let (origin, ea, eb) = match (di, dj, dk) {
        (1, 0, 0) => (corner + ex, ey, ez),
        (-1, 0, 0) => (corner, ez, ey),
        (0, 1, 0) => (corner + ey, ez, ex),
        (0, -1, 0) => (corner, ex, ez),
        (0, 0, 1) => (corner + ez, ex, ey),
        _ /* (0,0,-1) */ => (corner, ey, ex),
    };

    let base = (positions.len() / 3) as u32;
    let quad = [origin, origin + ea, origin + ea + eb, origin + eb];
    for v in quad {
        positions.extend_from_slice(&[v.x as f32, v.y as f32, v.z as f32]);
        normals.extend_from_slice(&[normal.x as f32, normal.y as f32, normal.z as f32]);
    }
    indices.extend_from_slice(&[base, base + 1, base + 2, base, base + 2, base + 3]);
}

fn clamp_aabb(a: Aabb, scene: Aabb) -> Aabb {
    Aabb {
        min: [
            a.min[0].max(scene.min[0]),
            a.min[1].max(scene.min[1]),
            a.min[2].max(scene.min[2]),
        ],
        max: [
            a.max[0].min(scene.max[0]),
            a.max[1].min(scene.max[1]),
            a.max[2].min(scene.max[2]),
        ],
    }
}

fn finite_aabb(a: &Aabb) -> bool {
    a.min.iter().chain(a.max.iter()).all(|v| v.is_finite())
}

#[cfg(test)]
mod tests {
    use super::*;
    use geometry::parse_geometry;

    const CONCENTRIC: &str = "\
1 SO 5
2 SO 10
10 1 -1.0 -1 imp=1.0
20 1 -1.0 1 -2 imp=1.0
30 0 2 imp=0.0
";

    fn scene() -> Aabb {
        Aabb {
            min: [-12.0; 3],
            max: [12.0; 3],
        }
    }

    #[test]
    fn solid_sphere_is_primitive() {
        let g = parse_geometry(CONCENTRIC).unwrap();
        // region 0 = `-1` solid sphere.
        match region_render(&g, 0, scene(), 24) {
            RenderShape::Primitive {
                primitive: Primitive::Sphere { radius, .. },
            } => assert!((radius - 5.0).abs() < 1e-9),
            other => panic!("expected sphere primitive, got {other:?}"),
        }
    }

    #[test]
    fn shell_is_meshed() {
        let g = parse_geometry(CONCENTRIC).unwrap();
        // region 1 = `1 -2` shell → mesh, non-empty.
        match region_render(&g, 1, scene(), 32) {
            RenderShape::Mesh {
                indices, positions, ..
            } => {
                assert!(!indices.is_empty());
                assert_eq!(positions.len() % 3, 0);
                // Both faces, as voxels: the cavity at 5 cm and the outside at 10 cm.
                let voxel_diagonal = 20.0 / 32.0 * 3f64.sqrt();
                let near = |want: f64| {
                    positions
                        .chunks(3)
                        .filter(|p| {
                            let r = p.iter().map(|&x| (x as f64).powi(2)).sum::<f64>().sqrt();
                            (r - want).abs() < voxel_diagonal
                        })
                        .count()
                };
                assert!(
                    near(5.0) > 50 && near(10.0) > 50,
                    "{} {}",
                    near(5.0),
                    near(10.0)
                );
                assert_eq!(near(5.0) + near(10.0), positions.len() / 3);
            }
            other => panic!("expected mesh, got {other:?}"),
        }
    }

    #[test]
    fn world_region_is_none() {
        let g = parse_geometry(CONCENTRIC).unwrap();
        assert!(matches!(
            region_render(&g, 2, scene(), 16),
            RenderShape::None
        ));
    }

    #[test]
    fn rpp_box_is_primitive() {
        let deck = "1 RPP -1 1 -2 2 -3 3\n10 1 -1.0 -1 imp=1.0\n20 0 1 imp=0.0\n";
        let g = parse_geometry(deck).unwrap();
        match region_render(&g, 0, scene(), 16) {
            RenderShape::Primitive {
                primitive: Primitive::Box { center, half },
            } => {
                assert_eq!(center, [0.0, 0.0, 0.0]);
                assert_eq!(half, [1.0, 2.0, 3.0]);
            }
            other => panic!("expected box primitive, got {other:?}"),
        }
    }
}
