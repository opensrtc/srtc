//! Uniform-by-area sampling on a **closed** surface.
//!
//! Two things need a point on a part's boundary: a forward source that emits
//! from a surface, and an adjoint source born on one. Both previously handled
//! spheres and fell back to `(origin, +z)` for everything else — a box or a
//! STEP part emitted every particle from the same point in the wrong direction,
//! silently (`mc3d::detector::sample_surface_point`, and the `AtSurfaceDetector`
//! TODO in `mc3d::source`).
//!
//! Only closed surfaces are sampled here, because only they have a finite area
//! to be uniform over: spheres, `RPP`/`BOX`, `RCC`, and `MESH` solids. An
//! infinite surface (a plane, an unbounded cylinder or cone) returns `None` and
//! the caller must bound it — [`crate::Surface::Px`] and friends have no area
//! for a probability to be defined against.
//!
//! Sampling takes three uniform deviates rather than an RNG so this crate stays
//! free of a `rand` dependency, and so the mapping from deviates to points is
//! directly testable.

use std::sync::Arc;

use glam::DVec3;

use crate::mesh::TriMesh;
use crate::surface::Surface;

/// A point on a surface, with the **outward** unit normal there.
///
/// "Outward" means the direction of increasing `Surface::evaluate` — the same
/// sense the region trees use, so a negative-sense (inside) region lies along
/// `-normal`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfacePoint {
    pub position: DVec3,
    pub normal: DVec3,
}

/// A prepared sampler for one closed surface.
///
/// Built once per surface and reused: a mesh sampler carries the per-triangle
/// area CDF, which is O(triangles) to build and would otherwise be rebuilt on
/// every history.
#[derive(Debug, Clone)]
pub enum SurfaceSampler {
    Sphere {
        centre: DVec3,
        radius: f64,
    },
    /// Axis-aligned box, as `RPP`.
    Rpp {
        min: DVec3,
        max: DVec3,
    },
    /// Arbitrarily-oriented box: corner `v` plus three orthogonal edge vectors.
    BoxMb {
        v: DVec3,
        a: [DVec3; 3],
    },
    /// Right circular cylinder: base centre `base`, axis `axis` (length = height).
    Rcc {
        base: DVec3,
        axis: DVec3,
        radius: f64,
    },
    Mesh {
        mesh: Arc<TriMesh>,
        /// Cumulative triangle area, normalised to end at 1. `cdf[i]` is the
        /// probability of landing on triangle `<= i`.
        cdf: Vec<f64>,
        area: f64,
    },
}

impl SurfaceSampler {
    /// Prepare a sampler, or `None` when `surface` is not closed.
    ///
    /// A `MeshRef` is deliberately rejected: it is an unresolved deck card with
    /// no geometry behind it yet, and sampling one would quietly emit from
    /// nowhere. Resolve the mesh first (`parse_geometry_file`, or
    /// `resolve_mesh_refs`).
    pub fn new(surface: &Surface) -> Option<Self> {
        match surface {
            Surface::So(r) if *r > 0.0 => Some(Self::Sphere {
                centre: DVec3::ZERO,
                radius: *r,
            }),
            Surface::S { cx, cy, cz, r } | Surface::Sph { cx, cy, cz, r } if *r > 0.0 => {
                Some(Self::Sphere {
                    centre: DVec3::new(*cx, *cy, *cz),
                    radius: *r,
                })
            }
            Surface::Rpp {
                xmin,
                xmax,
                ymin,
                ymax,
                zmin,
                zmax,
            } if xmax > xmin && ymax > ymin && zmax > zmin => Some(Self::Rpp {
                min: DVec3::new(*xmin, *ymin, *zmin),
                max: DVec3::new(*xmax, *ymax, *zmax),
            }),
            Surface::BoxMb { v, a1, a2, a3 } => {
                let a = [
                    DVec3::from_array(*a1),
                    DVec3::from_array(*a2),
                    DVec3::from_array(*a3),
                ];
                if a.iter().any(|e| e.length_squared() <= 0.0) {
                    return None;
                }
                Some(Self::BoxMb {
                    v: DVec3::from_array(*v),
                    a,
                })
            }
            Surface::Rcc {
                vx,
                vy,
                vz,
                hx,
                hy,
                hz,
                r,
            } if *r > 0.0 => {
                let axis = DVec3::new(*hx, *hy, *hz);
                if axis.length_squared() <= 0.0 {
                    return None;
                }
                Some(Self::Rcc {
                    base: DVec3::new(*vx, *vy, *vz),
                    axis,
                    radius: *r,
                })
            }
            Surface::Mesh(mesh) => {
                let verts = mesh.vertices();
                let tris = mesh.triangles();
                let mut cdf = Vec::with_capacity(tris.len());
                let mut running = 0.0f64;
                for t in tris {
                    running += triangle_area(verts, t);
                    cdf.push(running);
                }
                if !(running > 0.0) {
                    return None;
                }
                for c in &mut cdf {
                    *c /= running;
                }
                Some(Self::Mesh {
                    mesh: mesh.clone(),
                    cdf,
                    area: running,
                })
            }
            _ => None,
        }
    }

    /// Total surface area [cm²].
    ///
    /// The normalization a surface tally needs: crossings divided by this are
    /// a current per unit area; a fluence additionally weights each crossing
    /// by `1/|cos θ|` (MCNP F1 vs F2).
    pub fn area(&self) -> f64 {
        match self {
            Self::Sphere { radius, .. } => 4.0 * std::f64::consts::PI * radius * radius,
            Self::Rpp { min, max } => {
                let d = *max - *min;
                2.0 * (d.x * d.y + d.y * d.z + d.z * d.x)
            }
            Self::BoxMb { a, .. } => {
                2.0 * (a[0].cross(a[1]).length()
                    + a[1].cross(a[2]).length()
                    + a[2].cross(a[0]).length())
            }
            Self::Rcc { axis, radius, .. } => {
                let h = axis.length();
                2.0 * std::f64::consts::PI * radius * (radius + h)
            }
            Self::Mesh { area, .. } => *area,
        }
    }

    /// Sample a point uniformly by area. `u` are three independent uniform
    /// deviates in `[0, 1)`.
    pub fn sample(&self, u: [f64; 3]) -> SurfacePoint {
        match self {
            Self::Sphere { centre, radius } => {
                let dir = unit_from(u[0], u[1]);
                SurfacePoint {
                    position: *centre + dir * *radius,
                    normal: dir,
                }
            }
            Self::Rpp { min, max } => {
                let d = *max - *min;
                // Pick a face with probability proportional to its area, then a
                // uniform point on it. Picking a face uniformly instead would
                // over-sample the small faces of a thin plate — exactly the
                // shape a spacecraft panel has.
                let faces = [
                    d.y * d.z,
                    d.y * d.z,
                    d.z * d.x,
                    d.z * d.x,
                    d.x * d.y,
                    d.x * d.y,
                ];
                let (face, v) = pick_weighted(&faces, u[0]);
                let (s, t) = (v, u[1]);
                let (position, normal) = match face {
                    0 => (
                        DVec3::new(min.x, min.y + s * d.y, min.z + t * d.z),
                        -DVec3::X,
                    ),
                    1 => (
                        DVec3::new(max.x, min.y + s * d.y, min.z + t * d.z),
                        DVec3::X,
                    ),
                    2 => (
                        DVec3::new(min.x + t * d.x, min.y, min.z + s * d.z),
                        -DVec3::Y,
                    ),
                    3 => (
                        DVec3::new(min.x + t * d.x, max.y, min.z + s * d.z),
                        DVec3::Y,
                    ),
                    4 => (
                        DVec3::new(min.x + s * d.x, min.y + t * d.y, min.z),
                        -DVec3::Z,
                    ),
                    _ => (
                        DVec3::new(min.x + s * d.x, min.y + t * d.y, max.z),
                        DVec3::Z,
                    ),
                };
                SurfacePoint { position, normal }
            }
            Self::BoxMb { v, a } => {
                // Same face-by-area pick as RPP, in the box's own frame: face
                // pairs are spanned by (a0,a1), (a1,a2), (a2,a0).
                let pairs = [(0usize, 1usize), (1, 2), (2, 0)];
                let areas: Vec<f64> = pairs
                    .iter()
                    .flat_map(|&(i, j)| {
                        let ar = a[i].cross(a[j]).length();
                        [ar, ar]
                    })
                    .collect();
                let (face, s) = pick_weighted(&areas, u[0]);
                let (i, j) = pairs[face / 2];
                let k = 3 - i - j; // the edge the face is offset along
                let base = *v + a[i] * s + a[j] * u[1];
                let outward = a[i].cross(a[j]).normalize();
                // Orient outward: the far face is offset by a[k], and the box
                // interior lies on the +a[k] side of the near face.
                let (position, normal) = if face % 2 == 0 {
                    (
                        base,
                        if outward.dot(a[k]) > 0.0 {
                            -outward
                        } else {
                            outward
                        },
                    )
                } else {
                    (
                        base + a[k],
                        if outward.dot(a[k]) > 0.0 {
                            outward
                        } else {
                            -outward
                        },
                    )
                };
                SurfacePoint { position, normal }
            }
            Self::Rcc { base, axis, radius } => {
                let h = axis.length();
                let w = *axis / h;
                let (uax, vax) = orthonormal_basis(w);
                let cap = std::f64::consts::PI * radius * radius;
                let side = 2.0 * std::f64::consts::PI * radius * h;
                let (part, s) = pick_weighted(&[side, cap, cap], u[0]);
                let phi = u[1] * std::f64::consts::TAU;
                let (cos, sin) = (phi.cos(), phi.sin());
                let radial = uax * cos + vax * sin;
                match part {
                    0 => SurfacePoint {
                        position: *base + *axis * s + radial * *radius,
                        normal: radial,
                    },
                    // Caps: sqrt keeps the disc uniform by area rather than
                    // bunching samples at the axis.
                    1 => SurfacePoint {
                        position: *base + radial * (*radius * s.sqrt()),
                        normal: -w,
                    },
                    _ => SurfacePoint {
                        position: *base + *axis + radial * (*radius * s.sqrt()),
                        normal: w,
                    },
                }
            }
            Self::Mesh { mesh, cdf, .. } => {
                let verts = mesh.vertices();
                let tris = mesh.triangles();
                // Binary search the area CDF: a STEP part is routinely 10^4–10^6
                // triangles, and a linear scan per history would dominate the run.
                let idx = match cdf
                    .binary_search_by(|c| c.partial_cmp(&u[0]).unwrap_or(std::cmp::Ordering::Equal))
                {
                    Ok(i) => i,
                    Err(i) => i.min(tris.len().saturating_sub(1)),
                };
                let t = tris[idx];
                let (v0, v1, v2) = (
                    verts[t[0] as usize],
                    verts[t[1] as usize],
                    verts[t[2] as usize],
                );
                // Uniform barycentric coordinates (folded square → triangle).
                let (mut s, mut q) = (u[1], u[2]);
                if s + q > 1.0 {
                    s = 1.0 - s;
                    q = 1.0 - q;
                }
                let position = v0 + (v1 - v0) * s + (v2 - v0) * q;
                let normal = (v1 - v0).cross(v2 - v0).normalize_or_zero();
                SurfacePoint {
                    position,
                    // Winding is outward-consistent after srtc-cad's repair pass;
                    // a degenerate triangle would give a zero normal, so fall
                    // back to something unit rather than propagate a NaN.
                    normal: if normal == DVec3::ZERO {
                        DVec3::Z
                    } else {
                        normal
                    },
                }
            }
        }
    }
}

/// Offset a birth point off the surface it was sampled on.
///
/// A point *exactly* on a surface belongs to no region: `RegionNode::contains`
/// tests `f < 0` / `f > 0`, so `f == 0` fails both senses and the particle is
/// killed at birth before taking a step (`mc3d::track`, `born_outside_geometry`).
/// Every surface-sourced history hit this — it is why the shipped Workflow-B
/// demo scored exactly zero.
///
/// `into_inside` picks the side: `true` steps along `-normal` (into the body the
/// surface bounds), `false` along `+normal`.
pub fn nudge_off_surface(p: SurfacePoint, into_inside: bool) -> DVec3 {
    let sign = if into_inside { -1.0 } else { 1.0 };
    // Scaled to the point's own magnitude: a fixed absolute epsilon is either
    // too small to clear the boundary on a part 10^4 cm from the origin, or
    // large enough to matter on a millimetre feature.
    let scale = 1.0 + p.position.length();
    p.position + p.normal * (sign * SURFACE_NUDGE * scale)
}

/// Relative offset used by [`nudge_off_surface`]. Comfortably above f64
/// round-off on the surface evaluation, far below any physical feature size.
pub const SURFACE_NUDGE: f64 = 1.0e-9;

fn triangle_area(verts: &[DVec3], t: &[u32; 3]) -> f64 {
    let (v0, v1, v2) = (
        verts[t[0] as usize],
        verts[t[1] as usize],
        verts[t[2] as usize],
    );
    0.5 * (v1 - v0).cross(v2 - v0).length()
}

/// Pick an index with probability proportional to `weights`, returning the index
/// and a fresh uniform deviate recovered from the leftover of `u` (so one
/// deviate does double duty as the choice and one coordinate).
fn pick_weighted(weights: &[f64], u: f64) -> (usize, f64) {
    let total: f64 = weights.iter().sum();
    if !(total > 0.0) {
        return (0, u);
    }
    let target = u * total;
    let mut acc = 0.0;
    for (i, &w) in weights.iter().enumerate() {
        if target < acc + w {
            let local = if w > 0.0 { (target - acc) / w } else { 0.0 };
            return (i, local.clamp(0.0, 1.0 - f64::EPSILON));
        }
        acc += w;
    }
    (weights.len() - 1, 0.0)
}

fn unit_from(u0: f64, u1: f64) -> DVec3 {
    let z = 2.0 * u0 - 1.0;
    let phi = u1 * std::f64::consts::TAU;
    let r = (1.0 - z * z).max(0.0).sqrt();
    DVec3::new(r * phi.cos(), r * phi.sin(), z)
}

/// Any two unit vectors completing `w` into a right-handed orthonormal frame.
fn orthonormal_basis(w: DVec3) -> (DVec3, DVec3) {
    let helper = if w.x.abs() < 0.9 { DVec3::X } else { DVec3::Y };
    let u = w.cross(helper).normalize();
    (u, w.cross(u))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic low-discrepancy-ish deviates: enough coverage to check a
    /// sampler lands on the surface everywhere, without pulling in `rand`.
    fn deviates(n: usize) -> Vec<[f64; 3]> {
        (0..n)
            .map(|i| {
                let f = |base: u32| {
                    // van der Corput radical inverse.
                    let (mut x, mut denom, mut out) = (i as u64 + 1, 1.0, 0.0);
                    while x > 0 {
                        denom *= base as f64;
                        out += (x % base as u64) as f64 / denom;
                        x /= base as u64;
                    }
                    out
                };
                [f(2), f(3), f(5)]
            })
            .collect()
    }

    /// Box centred on the origin as an outward-wound triangle mesh.
    fn box_mesh(size: [f64; 3]) -> std::sync::Arc<crate::mesh::TriMesh> {
        let h = DVec3::from_array(size) * 0.5;
        // Vertex index: bit 0 = +x, bit 1 = +y, bit 2 = +z.
        let vertices = (0..8)
            .map(|i| {
                let side = |bit: u32| if i >> bit & 1 == 1 { 1.0 } else { -1.0 };
                DVec3::new(side(0), side(1), side(2)) * h
            })
            .collect();
        let quads: [[u32; 4]; 6] = [
            [0, 2, 3, 1],
            [4, 5, 7, 6],
            [0, 1, 5, 4],
            [2, 6, 7, 3],
            [0, 4, 6, 2],
            [1, 3, 7, 5],
        ];
        let triangles = quads
            .iter()
            .flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]])
            .collect();
        std::sync::Arc::new(crate::mesh::TriMesh::new(vertices, triangles))
    }

    #[test]
    fn sphere_samples_land_on_the_sphere() {
        let s = Surface::S {
            cx: 1.0,
            cy: -2.0,
            cz: 3.0,
            r: 4.0,
        };
        let sampler = SurfaceSampler::new(&s).unwrap();
        assert!((sampler.area() - 4.0 * std::f64::consts::PI * 16.0).abs() < 1e-9);
        for u in deviates(200) {
            let p = sampler.sample(u);
            assert!(s.evaluate(p.position).abs() < 1e-9, "off the sphere: {p:?}");
            // Outward normal points away from the centre.
            assert!(p.normal.dot(p.position - DVec3::new(1.0, -2.0, 3.0)) > 0.0);
        }
    }

    /// Every sampler must put the point ON its surface (`f == 0`) and orient the
    /// normal so `f` increases along it. Region senses are defined by the sign of
    /// `f`, so a normal pointing the wrong way sends the source into the body it
    /// was meant to leave — the failure is a silent factor-of-nothing, not a crash.
    #[test]
    fn every_closed_surface_samples_on_itself_with_an_outward_normal() {
        let cases: Vec<(&str, Surface)> = vec![
            ("so", Surface::So(3.0)),
            (
                "rpp",
                Surface::Rpp {
                    xmin: -1.0,
                    xmax: 2.0,
                    ymin: -3.0,
                    ymax: 1.0,
                    zmin: 0.0,
                    zmax: 5.0,
                },
            ),
            (
                "box",
                Surface::BoxMb {
                    v: [0.0, 0.0, 0.0],
                    a1: [2.0, 0.0, 0.0],
                    a2: [0.0, 3.0, 0.0],
                    a3: [0.0, 0.0, 4.0],
                },
            ),
            (
                "rcc",
                Surface::Rcc {
                    vx: 0.0,
                    vy: 0.0,
                    vz: -2.0,
                    hx: 0.0,
                    hy: 0.0,
                    hz: 6.0,
                    r: 1.5,
                },
            ),
            ("mesh", Surface::Mesh(box_mesh([2.0, 3.0, 4.0]))),
        ];
        for (name, s) in cases {
            // A mesh evaluates to ±1 by side, so its distance is asked for.
            let off = |p: DVec3| match &s {
                Surface::Mesh(m) => m.distance_to_surface(p),
                _ => s.evaluate(p).abs(),
            };
            let sampler = SurfaceSampler::new(&s).unwrap_or_else(|| panic!("{name}: no sampler"));
            for u in deviates(300) {
                let p = sampler.sample(u);
                assert!(
                    off(p.position) < 1e-9,
                    "{name}: sample is not on the surface ({:?}, off by {:e})",
                    p.position,
                    off(p.position),
                );
                assert!(
                    (p.normal.length() - 1.0).abs() < 1e-9,
                    "{name}: normal is not a unit vector"
                );
                // Stepping along the normal must increase f (leave the body).
                let out = p.position + p.normal * 1e-4;
                assert!(
                    s.evaluate(out) > 0.0,
                    "{name}: normal points inward at {:?}",
                    p.position
                );
            }
        }
    }

    /// A thin plate's big faces must collect nearly all the samples. Picking a
    /// face uniformly instead would put a third of the source on the edges.
    #[test]
    fn box_faces_are_sampled_in_proportion_to_area() {
        let plate = Surface::Rpp {
            xmin: -10.0,
            xmax: 10.0,
            ymin: -10.0,
            ymax: 10.0,
            zmin: -0.1,
            zmax: 0.1,
        };
        for s in [plate, Surface::Mesh(box_mesh([20.0, 20.0, 0.2]))] {
            let sampler = SurfaceSampler::new(&s).unwrap();
            assert!((sampler.area() - 816.0).abs() < 1e-9);
            let n = 4000;
            let normals: Vec<DVec3> = deviates(n)
                .into_iter()
                .map(|u| sampler.sample(u).normal)
                .collect();
            // 2·(20·20) of 2·(20·20 + 20·0.2 + 0.2·20) = 800/816 ≈ 0.980, half
            // of it on each side. Deterministic van der Corput points; the
            // binomial-equivalent σ are 0.0022 and 0.0079, bands ≈4σ.
            let share = |f: &dyn Fn(&DVec3) -> bool| {
                normals.iter().filter(|v| f(v)).count() as f64 / n as f64
            };
            let (big, top) = (share(&|v| v.z.abs() > 0.5), share(&|v| v.z > 0.5));
            assert!(
                (big - 800.0 / 816.0).abs() < 0.009,
                "{s:?}: big faces {big:.3}"
            );
            assert!(
                (top - 400.0 / 816.0).abs() < 0.032,
                "{s:?}: top face {top:.3}"
            );
        }
    }

    #[test]
    fn infinite_surfaces_have_no_area_sampler() {
        for s in [
            Surface::Pz(1.0),
            Surface::Cz(2.0),
            Surface::Kz { apex: 0.0, t: 1.0 },
        ] {
            assert!(
                SurfaceSampler::new(&s).is_none(),
                "{s:?} is unbounded and must not claim a uniform sampler"
            );
        }
    }

    /// The nudge exists to move a birth point off `f == 0`, where no region
    /// claims it. Both directions must land strictly inside a sense.
    #[test]
    fn nudge_moves_the_point_clear_of_the_surface() {
        let s = Surface::So(5.0);
        let sampler = SurfaceSampler::new(&s).unwrap();
        for u in deviates(100) {
            let p = sampler.sample(u);
            assert!(
                s.evaluate(nudge_off_surface(p, true)) < 0.0,
                "inward nudge stayed on/outside"
            );
            assert!(
                s.evaluate(nudge_off_surface(p, false)) > 0.0,
                "outward nudge stayed on/inside"
            );
        }
    }
}
