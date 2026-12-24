//! Implicit surfaces and ray/surface intersection.
//!
//! Every surface defines an implicit function `f(x,y,z)`. The sign of `f` is the
//! *sense*: negative = inside, positive = outside. Conventions follow the MCNP6
//! surface card subset, with the departures noted on each variant (cones take
//! the slope `t`, not MCNP's `t²`, and have both sheets; tori are centred on
//! the origin). Lengths are in the deck's unit (cm).
//!
//! `dir` passed to [`Surface::intersect`] is expected to be a unit vector; the
//! returned `t` values are then distances along the ray.

use std::sync::Arc;

use glam::DVec3;
use serde::{Deserialize, Serialize};
use smallvec::SmallVec;

use crate::mesh::TriMesh;
use crate::roots::{solve_quadratic, solve_quartic};
use crate::EPSILON;

/// Axis used by axis-aligned cones/torii.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Axis {
    X,
    Y,
    Z,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum Surface {
    /// `f = x - d`
    Px(f64),
    /// `f = y - d`
    Py(f64),
    /// `f = z - d`
    Pz(f64),
    /// General plane `f = a x + b y + c z - d`.
    P { a: f64, b: f64, c: f64, d: f64 },
    /// Sphere at origin `f = x^2 + y^2 + z^2 - r^2`.
    So(f64),
    /// General sphere `f = (x-cx)^2 + (y-cy)^2 + (z-cz)^2 - r^2`.
    S { cx: f64, cy: f64, cz: f64, r: f64 },
    /// Infinite cylinder about the x-axis `f = y^2 + z^2 - r^2`.
    Cx(f64),
    /// Infinite cylinder about the y-axis `f = x^2 + z^2 - r^2`.
    Cy(f64),
    /// Infinite cylinder about the z-axis `f = x^2 + y^2 - r^2`.
    Cz(f64),
    /// Cone about the x-axis `f = y^2 + z^2 - t^2 (x-apex)^2`: `t` is the
    /// slope (tan of the half-angle) and is squared here, unlike the MCNP `KX`
    /// card, whose second entry is already `t²`. Both sheets, no MCNP ±1
    /// sheet selector.
    Kx { apex: f64, t: f64 },
    /// Cone about the y-axis.
    Ky { apex: f64, t: f64 },
    /// Cone about the z-axis.
    Kz { apex: f64, t: f64 },
    /// General quadric
    /// `f = A x^2 + B y^2 + C z^2 + D xy + E yz + F xz + G x + H y + J z + K`.
    Gq {
        a: f64,
        b: f64,
        c: f64,
        d: f64,
        e: f64,
        f: f64,
        g: f64,
        h: f64,
        j: f64,
        k: f64,
    },
    /// Torus about the x-axis: `f = (sqrt(y^2+z^2) - R)^2 + x^2 - r^2`, centred
    /// on the origin with a circular tube (MCNP's `TX` takes a centre and an
    /// elliptical A, B, C; only the centred circular case is supported).
    Tx { major: f64, minor: f64 },
    /// Torus about the y-axis: `f = (sqrt(x^2+z^2) - R)^2 + y^2 - r^2`.
    Ty { major: f64, minor: f64 },
    /// Torus about the z-axis: `f = (sqrt(x^2+y^2) - R)^2 + z^2 - r^2`.
    Tz { major: f64, minor: f64 },
    /// Rectangular parallelepiped macrobody. Inside = intersection of the six
    /// negative halfspaces; `f` is the max of the six signed plane distances.
    Rpp {
        xmin: f64,
        xmax: f64,
        ymin: f64,
        ymax: f64,
        zmin: f64,
        zmax: f64,
    },
    /// Right circular cylinder macrobody: base center `v`, axis vector `h`,
    /// radius `r`.
    Rcc {
        vx: f64,
        vy: f64,
        vz: f64,
        hx: f64,
        hy: f64,
        hz: f64,
        r: f64,
    },
    /// Sphere macrobody (identical geometry to [`Surface::S`], named separately).
    Sph { cx: f64, cy: f64, cz: f64, r: f64 },
    /// `BOX` macrobody: corner `v` plus three mutually-orthogonal edge vectors
    /// `a1..a3` (an arbitrarily-oriented rectangular prism). All queries reduce
    /// to the RPP math in the box's local orthonormal frame.
    BoxMb {
        v: [f64; 3],
        a1: [f64; 3],
        a2: [f64; 3],
        a3: [f64; 3],
    },
    /// Closed triangle-mesh solid (STEP import). Inside = negative sense, by
    /// the mesh's [`crate::mesh::Containment`] mode (ray parity or winding
    /// number); `evaluate` returns only ±1, not a distance. See [`TriMesh`].
    Mesh(Arc<TriMesh>),
    /// Unresolved `MESH` deck card. Inert (always "outside", no intersections)
    /// until replaced by [`Surface::Mesh`] via mesh resolution
    /// (`parse_geometry_file` with the `mesh_hdf5` feature).
    MeshRef {
        file: String,
        part: Option<String>,
        /// Assembly instance to place: an index into the artifact's
        /// `/instances` table or an occurrence path (e.g.
        /// `as1/rod-assembly/nut`). Applies that instance's stored rigid
        /// transform (rotation + translation) and implies its prototype, so
        /// `part` may be omitted.
        instance: Option<String>,
        scale: f64,
        /// Rotation applied to the placed part, Euler degrees about the fixed
        /// world axes in X → Y → Z order — the same convention the `BOX`
        /// macrobody uses for its rotation, so one mental model covers both.
        ///
        /// Applied about the parent frame's origin, BEFORE `offset`, which makes
        /// (`rotate`, `offset`) an ordinary rigid placement `p = R·p_part + t`.
        /// That is exactly the form each level of a CAD assembly chain takes, so
        /// a viewer group and a MESH card compose identically.
        rotate: Option<[f64; 3]>,
        /// Rigid translation applied last, cm.
        offset: [f64; 3],
    },
}

impl Surface {
    /// Implicit value `f(p)`. Sign gives the sense (negative = inside).
    pub fn evaluate(&self, p: DVec3) -> f64 {
        match *self {
            Surface::Px(d) => p.x - d,
            Surface::Py(d) => p.y - d,
            Surface::Pz(d) => p.z - d,
            Surface::P { a, b, c, d } => a * p.x + b * p.y + c * p.z - d,
            Surface::So(r) => p.x * p.x + p.y * p.y + p.z * p.z - r * r,
            Surface::S { cx, cy, cz, r } | Surface::Sph { cx, cy, cz, r } => {
                let (dx, dy, dz) = (p.x - cx, p.y - cy, p.z - cz);
                dx * dx + dy * dy + dz * dz - r * r
            }
            Surface::Cx(r) => p.y * p.y + p.z * p.z - r * r,
            Surface::Cy(r) => p.x * p.x + p.z * p.z - r * r,
            Surface::Cz(r) => p.x * p.x + p.y * p.y - r * r,
            Surface::Kx { apex, t } => p.y * p.y + p.z * p.z - t * t * (p.x - apex).powi(2),
            Surface::Ky { apex, t } => p.x * p.x + p.z * p.z - t * t * (p.y - apex).powi(2),
            Surface::Kz { apex, t } => p.x * p.x + p.y * p.y - t * t * (p.z - apex).powi(2),
            Surface::Gq {
                a,
                b,
                c,
                d,
                e,
                f,
                g,
                h,
                j,
                k,
            } => {
                a * p.x * p.x
                    + b * p.y * p.y
                    + c * p.z * p.z
                    + d * p.x * p.y
                    + e * p.y * p.z
                    + f * p.x * p.z
                    + g * p.x
                    + h * p.y
                    + j * p.z
                    + k
            }
            Surface::Tx { major, minor } => torus_eval(p.y, p.z, p.x, major, minor),
            Surface::Ty { major, minor } => torus_eval(p.x, p.z, p.y, major, minor),
            Surface::Tz { major, minor } => torus_eval(p.x, p.y, p.z, major, minor),
            Surface::Rpp {
                xmin,
                xmax,
                ymin,
                ymax,
                zmin,
                zmax,
            } => [
                xmin - p.x,
                p.x - xmax,
                ymin - p.y,
                p.y - ymax,
                zmin - p.z,
                p.z - zmax,
            ]
            .into_iter()
            .fold(f64::NEG_INFINITY, f64::max),
            Surface::Rcc {
                vx,
                vy,
                vz,
                hx,
                hy,
                hz,
                r,
            } => {
                let base = DVec3::new(vx, vy, vz);
                let axis = DVec3::new(hx, hy, hz);
                let h = axis.length();
                let axis_hat = axis / h;
                let rel = p - base;
                let s = rel.dot(axis_hat);
                let radial = (rel - axis_hat * s).length() - r;
                radial.max((-s).max(s - h))
            }
            Surface::BoxMb { v, a1, a2, a3 } => match box_frame(a1, a2, a3) {
                Some((axes, l)) => {
                    let u = box_local_point(p, v, &axes);
                    [-u.x, u.x - l[0], -u.y, u.y - l[1], -u.z, u.z - l[2]]
                        .into_iter()
                        .fold(f64::NEG_INFINITY, f64::max)
                }
                None => 1.0, // degenerate edge vector: always outside
            },
            Surface::Mesh(ref m) => {
                if m.contains(p) {
                    -1.0
                } else {
                    1.0
                }
            }
            Surface::MeshRef { .. } => 1.0,
        }
    }

    /// All real `t` with `origin + t*dir` on the surface, ascending.
    ///
    /// Only forward intersections (`t > EPSILON`) are returned; tangent hits
    /// collapse to a single value and origin-on-surface roots are dropped.
    pub fn intersect(&self, origin: DVec3, dir: DVec3) -> SmallVec<[f64; 4]> {
        let raw = self.intersect_raw(origin, dir);
        finalize(raw)
    }

    fn intersect_raw(&self, o: DVec3, d: DVec3) -> SmallVec<[f64; 4]> {
        match *self {
            Surface::Px(p) => plane_intersect(DVec3::X, p, o, d),
            Surface::Py(p) => plane_intersect(DVec3::Y, p, o, d),
            Surface::Pz(p) => plane_intersect(DVec3::Z, p, o, d),
            Surface::P { a, b, c, d: dd } => plane_intersect(DVec3::new(a, b, c), dd, o, d),
            Surface::So(r) => sphere_intersect(DVec3::ZERO, r, o, d),
            Surface::S { cx, cy, cz, r } | Surface::Sph { cx, cy, cz, r } => {
                sphere_intersect(DVec3::new(cx, cy, cz), r, o, d)
            }
            Surface::Cx(r) => cyl_axis_intersect(Axis::X, r, o, d),
            Surface::Cy(r) => cyl_axis_intersect(Axis::Y, r, o, d),
            Surface::Cz(r) => cyl_axis_intersect(Axis::Z, r, o, d),
            Surface::Kx { apex, t } => cone_intersect(Axis::X, apex, t, o, d),
            Surface::Ky { apex, t } => cone_intersect(Axis::Y, apex, t, o, d),
            Surface::Kz { apex, t } => cone_intersect(Axis::Z, apex, t, o, d),
            Surface::Gq {
                a,
                b,
                c,
                d: dd,
                e,
                f,
                g,
                h,
                j,
                k,
            } => gq_intersect([a, b, c, dd, e, f, g, h, j, k], o, d),
            Surface::Tx { major, minor }
            | Surface::Ty { major, minor }
            | Surface::Tz { major, minor } => self.torus_intersect(major, minor, o, d),
            Surface::Rpp {
                xmin,
                xmax,
                ymin,
                ymax,
                zmin,
                zmax,
            } => rpp_intersect([xmin, xmax, ymin, ymax, zmin, zmax], o, d),
            Surface::Rcc {
                vx,
                vy,
                vz,
                hx,
                hy,
                hz,
                r,
            } => rcc_intersect(DVec3::new(vx, vy, vz), DVec3::new(hx, hy, hz), r, o, d),
            Surface::BoxMb { v, a1, a2, a3 } => match box_frame(a1, a2, a3) {
                // Orthonormal frame preserves t along the ray, so the RPP
                // slab test applies verbatim in local coordinates.
                Some((axes, l)) => rpp_intersect(
                    [0.0, l[0], 0.0, l[1], 0.0, l[2]],
                    box_local_point(o, v, &axes),
                    box_local_dir(d, &axes),
                ),
                None => SmallVec::new(),
            },
            Surface::Mesh(ref m) => m.intersect_all(o, d),
            Surface::MeshRef { .. } => SmallVec::new(),
        }
    }

    fn torus_intersect(&self, major: f64, minor: f64, o: DVec3, d: DVec3) -> SmallVec<[f64; 4]> {
        // Solve in the surface's natural frame (local "c" is the symmetry
        // axis): (|x|² + R² − r²)² = 4R²(a² + b²) is quartic in t. The
        // squaring step introduces spurious roots and the quartic solver is
        // only approximately accurate, so keep roots whose true implicit value
        // (units of length²) is within 1e-6·(R + r)² of zero.
        let (oa, ob, oc, da, db, dc) = match self {
            Surface::Tx { .. } => (o.y, o.z, o.x, d.y, d.z, d.x),
            Surface::Ty { .. } => (o.x, o.z, o.y, d.x, d.z, d.y),
            _ => (o.x, o.y, o.z, d.x, d.y, d.z), // Tz
        };
        let alpha = da * da + db * db;
        let beta = 2.0 * (oa * da + ob * db);
        let gamma = oa * oa + ob * ob;
        let p2 = alpha + dc * dc;
        let p1 = beta + 2.0 * oc * dc;
        let p0 = gamma + oc * oc + major * major - minor * minor;
        let fourr = 4.0 * major * major;
        let c4 = p2 * p2;
        let c3 = 2.0 * p2 * p1;
        let c2 = p1 * p1 + 2.0 * p2 * p0 - fourr * alpha;
        let c1 = 2.0 * p1 * p0 - fourr * beta;
        let c0 = p0 * p0 - fourr * gamma;
        let candidates = solve_quartic(c4, c3, c2, c1, c0);
        let mut out: SmallVec<[f64; 4]> = SmallVec::new();
        let scale = (major + minor).max(1.0);
        for t in candidates {
            let p = o + d * t;
            if self.evaluate(p).abs() <= 1e-6 * scale * scale {
                out.push(t);
            }
        }
        out
    }

    /// Nearest crossing with `t_min < t < t_max`, or `None`. Meshes use an
    /// ordered early-out BVH descent; analytic surfaces filter their (few)
    /// roots. The cheap query the boundary walk seeds itself with.
    pub fn intersect_first(
        &self,
        origin: DVec3,
        dir: DVec3,
        t_min: f64,
        t_max: f64,
    ) -> Option<f64> {
        if let Surface::Mesh(ref m) = *self {
            return m.intersect_first(origin, dir, t_min, t_max);
        }
        self.intersect(origin, dir)
            .into_iter()
            .filter(|&t| t > t_min && t < t_max)
            .fold(None, |best: Option<f64>, t| {
                Some(best.map_or(t, |b| b.min(t)))
            })
    }

    /// [`safety_distance`](Self::safety_distance) when it is below `limit`;
    /// otherwise some value not below `limit`. Only meshes gain from knowing
    /// the limit; every other surface is a closed form.
    pub fn safety_distance_within(&self, p: DVec3, limit: f64) -> f64 {
        match self {
            Surface::Mesh(m) => m.distance_to_surface_within(p, limit),
            s => s.safety_distance(p),
        }
    }

    /// Conservative lower bound on the distance from `p` to this surface —
    /// the "safety" radius within which the surface cannot be crossed in ANY
    /// direction. Exact for planes, spheres, axis cylinders, boxes, RCC and
    /// meshes; `0` for types without a cheap bound (cones, torus, GQ), which
    /// simply disables safety-skipping near them.
    pub fn safety_distance(&self, p: DVec3) -> f64 {
        match *self {
            Surface::Px(d) => (p.x - d).abs(),
            Surface::Py(d) => (p.y - d).abs(),
            Surface::Pz(d) => (p.z - d).abs(),
            Surface::P { a, b, c, d } => {
                let n = (a * a + b * b + c * c).sqrt();
                if n > 0.0 {
                    (a * p.x + b * p.y + c * p.z - d).abs() / n
                } else {
                    0.0
                }
            }
            Surface::So(r) => (p.length() - r).abs(),
            Surface::S { cx, cy, cz, r } | Surface::Sph { cx, cy, cz, r } => {
                ((p - DVec3::new(cx, cy, cz)).length() - r).abs()
            }
            Surface::Cx(r) => ((p.y * p.y + p.z * p.z).sqrt() - r).abs(),
            Surface::Cy(r) => ((p.x * p.x + p.z * p.z).sqrt() - r).abs(),
            Surface::Cz(r) => ((p.x * p.x + p.y * p.y).sqrt() - r).abs(),
            Surface::Rpp {
                xmin,
                xmax,
                ymin,
                ymax,
                zmin,
                zmax,
            } => {
                // Distance to the box SURFACE (not the solid): outside it is
                // the distance to the box; inside, the distance to the nearest
                // face.
                let lo = DVec3::new(xmin, ymin, zmin);
                let hi = DVec3::new(xmax, ymax, zmax);
                let outside = (lo - p).max(p - hi).max(DVec3::ZERO);
                let d_out = outside.length();
                if d_out > 0.0 {
                    d_out
                } else {
                    let inside = (p - lo).min(hi - p);
                    inside.x.min(inside.y).min(inside.z).max(0.0)
                }
            }
            Surface::BoxMb { v, a1, a2, a3 } => match box_frame(a1, a2, a3) {
                // Rotation preserves distances: the RPP surface-distance
                // formula is exact in the box's local frame.
                Some((axes, l)) => {
                    let u = box_local_point(p, v, &axes);
                    let lo = DVec3::ZERO;
                    let hi = DVec3::new(l[0], l[1], l[2]);
                    let outside = (lo - u).max(u - hi).max(DVec3::ZERO);
                    let d_out = outside.length();
                    if d_out > 0.0 {
                        d_out
                    } else {
                        let inside = (u - lo).min(hi - u);
                        inside.x.min(inside.y).min(inside.z).max(0.0)
                    }
                }
                None => 0.0,
            },
            Surface::Rcc {
                vx,
                vy,
                vz,
                hx,
                hy,
                hz,
                r,
            } => {
                let base = DVec3::new(vx, vy, vz);
                let axis = DVec3::new(hx, hy, hz);
                let h = axis.length();
                if h <= 0.0 {
                    return 0.0;
                }
                let axis_hat = axis / h;
                let rel = p - base;
                let s = rel.dot(axis_hat);
                let radial = (rel - axis_hat * s).length();
                // Signed distances to the three boundary pieces; the surface
                // distance is the |max| of the SDF-ish components, computed as
                // exact distance to a capped cylinder's boundary.
                let d_rad = radial - r;
                let d_ax = (-s).max(s - h);
                if d_rad <= 0.0 && d_ax <= 0.0 {
                    // Inside: nearest of wall or caps.
                    (-d_rad).min(-d_ax)
                } else {
                    // Outside: distance to the capped-cylinder solid == the
                    // boundary since we're outside it.
                    let dr = d_rad.max(0.0);
                    let da = d_ax.max(0.0);
                    (dr * dr + da * da).sqrt()
                }
            }
            Surface::Mesh(ref m) => m.distance_to_surface(p),
            Surface::Kx { .. }
            | Surface::Ky { .. }
            | Surface::Kz { .. }
            | Surface::Gq { .. }
            | Surface::Tx { .. }
            | Surface::Ty { .. }
            | Surface::Tz { .. }
            | Surface::MeshRef { .. } => 0.0,
        }
    }

    /// Outward unit normal at point `p` on the surface (normalized gradient of
    /// `f`; for macrobodies, the face nearest `p`). Zero where the gradient
    /// vanishes (e.g. a cone apex).
    pub fn normal(&self, p: DVec3) -> DVec3 {
        let g = match *self {
            Surface::Px(_) => DVec3::X,
            Surface::Py(_) => DVec3::Y,
            Surface::Pz(_) => DVec3::Z,
            Surface::P { a, b, c, .. } => DVec3::new(a, b, c),
            Surface::So(_) => p,
            Surface::S { cx, cy, cz, .. } | Surface::Sph { cx, cy, cz, .. } => {
                p - DVec3::new(cx, cy, cz)
            }
            Surface::Cx(_) => DVec3::new(0.0, p.y, p.z),
            Surface::Cy(_) => DVec3::new(p.x, 0.0, p.z),
            Surface::Cz(_) => DVec3::new(p.x, p.y, 0.0),
            Surface::Kx { apex, t } => DVec3::new(-t * t * (p.x - apex), p.y, p.z),
            Surface::Ky { apex, t } => DVec3::new(p.x, -t * t * (p.y - apex), p.z),
            Surface::Kz { apex, t } => DVec3::new(p.x, p.y, -t * t * (p.z - apex)),
            Surface::Gq {
                a,
                b,
                c,
                d,
                e,
                f,
                g,
                h,
                j,
                ..
            } => DVec3::new(
                2.0 * a * p.x + d * p.y + f * p.z + g,
                2.0 * b * p.y + d * p.x + e * p.z + h,
                2.0 * c * p.z + e * p.y + f * p.x + j,
            ),
            Surface::Tx { major, .. } => torus_grad(p.y, p.z, p.x, major, Axis::X),
            Surface::Ty { major, .. } => torus_grad(p.x, p.z, p.y, major, Axis::Y),
            Surface::Tz { major, .. } => torus_grad(p.x, p.y, p.z, major, Axis::Z),
            Surface::Rpp {
                xmin,
                xmax,
                ymin,
                ymax,
                zmin,
                zmax,
            } => rpp_normal(p, [xmin, xmax, ymin, ymax, zmin, zmax]),
            Surface::Rcc {
                vx,
                vy,
                vz,
                hx,
                hy,
                hz,
                r,
            } => rcc_normal(p, DVec3::new(vx, vy, vz), DVec3::new(hx, hy, hz), r),
            Surface::BoxMb { v, a1, a2, a3 } => match box_frame(a1, a2, a3) {
                Some((axes, l)) => {
                    let u = box_local_point(p, v, &axes);
                    let n = rpp_normal(u, [0.0, l[0], 0.0, l[1], 0.0, l[2]]);
                    axes[0] * n.x + axes[1] * n.y + axes[2] * n.z
                }
                None => DVec3::ZERO,
            },
            Surface::Mesh(ref m) => m.normal_at(p),
            Surface::MeshRef { .. } => DVec3::ZERO,
        };
        let len = g.length();
        if len < EPSILON {
            DVec3::ZERO
        } else {
            g / len
        }
    }
}

fn torus_eval(a: f64, b: f64, axis: f64, major: f64, minor: f64) -> f64 {
    let rho = (a * a + b * b).sqrt();
    (rho - major).powi(2) + axis * axis - minor * minor
}

fn torus_grad(a: f64, b: f64, axis: f64, major: f64, which: Axis) -> DVec3 {
    let rho = (a * a + b * b).sqrt();
    let scale = if rho < EPSILON {
        0.0
    } else {
        2.0 * (1.0 - major / rho)
    };
    // gradient in (a, b, axis) local coords:
    let ga = scale * a;
    let gb = scale * b;
    let gaxis = 2.0 * axis;
    match which {
        Axis::X => DVec3::new(gaxis, ga, gb), // local (a,b,axis)=(y,z,x)
        Axis::Y => DVec3::new(ga, gaxis, gb), // (x,z,y)
        Axis::Z => DVec3::new(ga, gb, gaxis), // (x,y,z)
    }
}

fn plane_intersect(n: DVec3, d: f64, o: DVec3, dir: DVec3) -> SmallVec<[f64; 4]> {
    let mut out = SmallVec::new();
    let denom = n.dot(dir);
    if denom.abs() < EPSILON {
        return out; // parallel
    }
    out.push((d - n.dot(o)) / denom);
    out
}

fn sphere_intersect(center: DVec3, r: f64, o: DVec3, d: DVec3) -> SmallVec<[f64; 4]> {
    let oc = o - center;
    let a = d.dot(d);
    let b = 2.0 * oc.dot(d);
    let c = oc.dot(oc) - r * r;
    solve_quadratic(a, b, c)
}

fn axis_components(axis: Axis, v: DVec3) -> (f64, f64, f64) {
    // returns (perp1, perp2, along)
    match axis {
        Axis::X => (v.y, v.z, v.x),
        Axis::Y => (v.x, v.z, v.y),
        Axis::Z => (v.x, v.y, v.z),
    }
}

fn cyl_axis_intersect(axis: Axis, r: f64, o: DVec3, d: DVec3) -> SmallVec<[f64; 4]> {
    let (op1, op2, _) = axis_components(axis, o);
    let (dp1, dp2, _) = axis_components(axis, d);
    let a = dp1 * dp1 + dp2 * dp2;
    let b = 2.0 * (op1 * dp1 + op2 * dp2);
    let c = op1 * op1 + op2 * op2 - r * r;
    solve_quadratic(a, b, c)
}

fn cone_intersect(axis: Axis, apex: f64, t: f64, o: DVec3, d: DVec3) -> SmallVec<[f64; 4]> {
    let (op1, op2, oa) = axis_components(axis, o);
    let (dp1, dp2, da) = axis_components(axis, d);
    let k2 = t * t;
    let oa = oa - apex;
    let a = dp1 * dp1 + dp2 * dp2 - k2 * da * da;
    let b = 2.0 * (op1 * dp1 + op2 * dp2 - k2 * oa * da);
    let c = op1 * op1 + op2 * op2 - k2 * oa * oa;
    solve_quadratic(a, b, c)
}

fn gq_intersect(coef: [f64; 10], o: DVec3, d: DVec3) -> SmallVec<[f64; 4]> {
    let [a, b, c, dd, e, f, g, h, j, _k] = coef;
    let k = coef[9];
    let a2 = a * d.x * d.x
        + b * d.y * d.y
        + c * d.z * d.z
        + dd * d.x * d.y
        + e * d.y * d.z
        + f * d.x * d.z;
    let a1 = 2.0 * a * o.x * d.x
        + 2.0 * b * o.y * d.y
        + 2.0 * c * o.z * d.z
        + dd * (o.x * d.y + o.y * d.x)
        + e * (o.y * d.z + o.z * d.y)
        + f * (o.x * d.z + o.z * d.x)
        + g * d.x
        + h * d.y
        + j * d.z;
    let a0 = a * o.x * o.x
        + b * o.y * o.y
        + c * o.z * o.z
        + dd * o.x * o.y
        + e * o.y * o.z
        + f * o.x * o.z
        + g * o.x
        + h * o.y
        + j * o.z
        + k;
    solve_quadratic(a2, a1, a0)
}

/// Orthonormal frame of a BOX macrobody: unit edge axes + edge lengths.
/// `None` when an edge vector is degenerate. Edge vectors are documented as
/// mutually orthogonal (MCNP BOX); near-orthogonality is not re-checked here.
fn box_frame(a1: [f64; 3], a2: [f64; 3], a3: [f64; 3]) -> Option<([DVec3; 3], [f64; 3])> {
    let e = [
        DVec3::from_array(a1),
        DVec3::from_array(a2),
        DVec3::from_array(a3),
    ];
    let l = [e[0].length(), e[1].length(), e[2].length()];
    if l.iter().any(|&x| x < EPSILON) {
        return None;
    }
    Some(([e[0] / l[0], e[1] / l[1], e[2] / l[2]], l))
}

/// World point → BOX local coordinates (corner at the origin).
fn box_local_point(p: DVec3, v: [f64; 3], axes: &[DVec3; 3]) -> DVec3 {
    let rel = p - DVec3::from_array(v);
    DVec3::new(rel.dot(axes[0]), rel.dot(axes[1]), rel.dot(axes[2]))
}

/// World direction → BOX local frame (no translation).
fn box_local_dir(d: DVec3, axes: &[DVec3; 3]) -> DVec3 {
    DVec3::new(d.dot(axes[0]), d.dot(axes[1]), d.dot(axes[2]))
}

fn rpp_intersect(bounds: [f64; 6], o: DVec3, d: DVec3) -> SmallVec<[f64; 4]> {
    let [xmin, xmax, ymin, ymax, zmin, zmax] = bounds;
    let mut out: SmallVec<[f64; 4]> = SmallVec::new();
    let tol = EPSILON;
    // Six face planes; keep crossings whose hit point lies within the face rect.
    let mut try_face = |axis: usize, val: f64| {
        let (oc, dc) = match axis {
            0 => (o.x, d.x),
            1 => (o.y, d.y),
            _ => (o.z, d.z),
        };
        if dc.abs() < EPSILON {
            return;
        }
        let t = (val - oc) / dc;
        let p = o + d * t;
        let inside = (p.x >= xmin - tol && p.x <= xmax + tol)
            && (p.y >= ymin - tol && p.y <= ymax + tol)
            && (p.z >= zmin - tol && p.z <= zmax + tol);
        if inside {
            out.push(t);
        }
    };
    try_face(0, xmin);
    try_face(0, xmax);
    try_face(1, ymin);
    try_face(1, ymax);
    try_face(2, zmin);
    try_face(2, zmax);
    out
}

fn rcc_intersect(base: DVec3, axis: DVec3, r: f64, o: DVec3, d: DVec3) -> SmallVec<[f64; 4]> {
    let h = axis.length();
    if h < EPSILON {
        return SmallVec::new();
    }
    let axis_hat = axis / h;
    let mut out: SmallVec<[f64; 4]> = SmallVec::new();
    let tol = EPSILON;

    // Side: infinite cylinder around the axis, then clamp axial coordinate.
    let oc = o - base;
    let oc_perp = oc - axis_hat * oc.dot(axis_hat);
    let d_perp = d - axis_hat * d.dot(axis_hat);
    let a = d_perp.dot(d_perp);
    let b = 2.0 * oc_perp.dot(d_perp);
    let c = oc_perp.dot(oc_perp) - r * r;
    for t in solve_quadratic(a, b, c) {
        let p = o + d * t;
        let s = (p - base).dot(axis_hat);
        if s >= -tol && s <= h + tol {
            out.push(t);
        }
    }

    // Caps at s = 0 and s = h.
    let mut try_cap = |plane_point: DVec3| {
        let denom = axis_hat.dot(d);
        if denom.abs() < EPSILON {
            return;
        }
        let t = axis_hat.dot(plane_point - o) / denom;
        let p = o + d * t;
        if (p - plane_point).length() <= r + tol {
            out.push(t);
        }
    };
    try_cap(base);
    try_cap(base + axis_hat * h);
    out
}

fn rpp_normal(p: DVec3, bounds: [f64; 6]) -> DVec3 {
    let [xmin, xmax, ymin, ymax, zmin, zmax] = bounds;
    let candidates = [
        ((p.x - xmin).abs(), DVec3::new(-1.0, 0.0, 0.0)),
        ((p.x - xmax).abs(), DVec3::new(1.0, 0.0, 0.0)),
        ((p.y - ymin).abs(), DVec3::new(0.0, -1.0, 0.0)),
        ((p.y - ymax).abs(), DVec3::new(0.0, 1.0, 0.0)),
        ((p.z - zmin).abs(), DVec3::new(0.0, 0.0, -1.0)),
        ((p.z - zmax).abs(), DVec3::new(0.0, 0.0, 1.0)),
    ];
    candidates
        .into_iter()
        .min_by(|a, b| a.0.partial_cmp(&b.0).unwrap())
        .map(|(_, n)| n)
        .unwrap_or(DVec3::X)
}

fn rcc_normal(p: DVec3, base: DVec3, axis: DVec3, r: f64) -> DVec3 {
    let h = axis.length();
    let axis_hat = axis / h.max(EPSILON);
    let rel = p - base;
    let s = rel.dot(axis_hat);
    let radial = rel - axis_hat * s;
    let radial_dist = (radial.length() - r).abs();
    let bottom = s.abs();
    let top = (s - h).abs();
    if radial_dist <= bottom && radial_dist <= top {
        let rl = radial.length();
        if rl < EPSILON {
            axis_hat
        } else {
            radial / rl
        }
    } else if bottom <= top {
        -axis_hat
    } else {
        axis_hat
    }
}

/// Filter, sort, and dedupe raw intersection parameters: keep `t > EPSILON`,
/// drop origin-on-surface roots, and collapse tangent duplicates.
fn finalize(mut raw: SmallVec<[f64; 4]>) -> SmallVec<[f64; 4]> {
    raw.retain(|t| t.is_finite() && *t > EPSILON);
    raw.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let mut out: SmallVec<[f64; 4]> = SmallVec::new();
    for t in raw {
        if out.last().is_none_or(|last| (t - last).abs() > EPSILON) {
            out.push(t);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    const Z: DVec3 = DVec3::ZERO;

    #[test]
    fn sphere_evaluate_sign() {
        let s = Surface::So(5.0);
        assert!(s.evaluate(Z) < 0.0); // inside
        assert!(s.evaluate(DVec3::new(5.0, 0.0, 0.0)).abs() < EPSILON); // on
        assert!(s.evaluate(DVec3::new(6.0, 0.0, 0.0)) > 0.0); // outside
    }

    #[test]
    fn sphere_intersect_two_points() {
        let s = Surface::So(5.0);
        let ts = s.intersect(Z, DVec3::Z);
        assert_eq!(ts.len(), 1); // origin inside -> only forward hit at t=5
        assert!((ts[0] - 5.0).abs() < 1e-9);

        let ts = s.intersect(DVec3::new(0.0, 0.0, -10.0), DVec3::Z);
        assert_eq!(ts.len(), 2);
        assert!((ts[0] - 5.0).abs() < 1e-9);
        assert!((ts[1] - 15.0).abs() < 1e-9);
    }

    #[test]
    fn sphere_tangent_single_root() {
        // Ray grazing sphere of radius 5 at x=5.
        let s = Surface::So(5.0);
        let ts = s.intersect(DVec3::new(5.0, 0.0, -10.0), DVec3::Z);
        assert_eq!(ts.len(), 1);
        assert!((ts[0] - 10.0).abs() < 1e-5);
    }

    #[test]
    fn plane_parallel_returns_empty() {
        let s = Surface::Pz(3.0);
        let ts = s.intersect(Z, DVec3::X);
        assert!(ts.is_empty());
        let ts = s.intersect(Z, DVec3::Z);
        assert_eq!(ts.len(), 1);
        assert!((ts[0] - 3.0).abs() < 1e-12);
    }

    #[test]
    fn normals_are_unit_and_outward() {
        let s = Surface::So(5.0);
        let n = s.normal(DVec3::new(5.0, 0.0, 0.0));
        assert!((n - DVec3::X).length() < 1e-9);
        let s = Surface::So(10.0);
        let n = s.normal(DVec3::new(0.0, 10.0, 0.0));
        assert!((n - DVec3::Y).length() < 1e-9);
    }

    #[test]
    fn cylinder_z_intersect() {
        let s = Surface::Cz(2.0);
        let ts = s.intersect(DVec3::new(-5.0, 0.0, 0.0), DVec3::X);
        assert_eq!(ts.len(), 2);
        assert!((ts[0] - 3.0).abs() < 1e-9);
        assert!((ts[1] - 7.0).abs() < 1e-9);
        // Ray parallel to axis never hits the infinite cylinder.
        assert!(s.intersect(DVec3::new(5.0, 0.0, 0.0), DVec3::Z).is_empty());
    }

    #[test]
    fn torus_intersect_known() {
        // Tz major=4 minor=1: tube spans rho in [3,5] in z=0 plane.
        let s = Surface::Tz {
            major: 4.0,
            minor: 1.0,
        };
        let ts = s.intersect(DVec3::new(-10.0, 0.0, 0.0), DVec3::X);
        // Crossings at x = -5,-3,3,5.
        assert_eq!(ts.len(), 4);
        let expected = [5.0, 7.0, 13.0, 15.0];
        for (a, b) in ts.iter().zip(expected) {
            assert!((a - b).abs() < 1e-4, "{a} vs {b}");
        }
    }

    #[test]
    fn rpp_evaluate_and_intersect() {
        let s = Surface::Rpp {
            xmin: -1.0,
            xmax: 1.0,
            ymin: -1.0,
            ymax: 1.0,
            zmin: -1.0,
            zmax: 1.0,
        };
        assert!(s.evaluate(Z) < 0.0);
        assert!(s.evaluate(DVec3::new(2.0, 0.0, 0.0)) > 0.0);
        let ts = s.intersect(DVec3::new(-5.0, 0.0, 0.0), DVec3::X);
        assert_eq!(ts.len(), 2);
        assert!((ts[0] - 4.0).abs() < 1e-9);
        assert!((ts[1] - 6.0).abs() < 1e-9);
    }

    #[test]
    fn rcc_intersect_side_and_caps() {
        // Cylinder base at origin, axis +z height 4, radius 2.
        let s = Surface::Rcc {
            vx: 0.0,
            vy: 0.0,
            vz: 0.0,
            hx: 0.0,
            hy: 0.0,
            hz: 4.0,
            r: 2.0,
        };
        // Side crossing along x at z=2.
        let ts = s.intersect(DVec3::new(-5.0, 0.0, 2.0), DVec3::X);
        assert_eq!(ts.len(), 2);
        assert!((ts[0] - 3.0).abs() < 1e-9);
        assert!((ts[1] - 7.0).abs() < 1e-9);
        // Axial crossing hits both caps.
        let ts = s.intersect(DVec3::new(0.0, 0.0, -3.0), DVec3::Z);
        assert_eq!(ts.len(), 2);
        assert!((ts[0] - 3.0).abs() < 1e-9);
        assert!((ts[1] - 7.0).abs() < 1e-9);
    }

    #[test]
    fn box_mb_axis_aligned_matches_rpp() {
        // Unrotated BOX ≡ RPP over the same extents.
        let bx = Surface::BoxMb {
            v: [-1.0, -2.0, -3.0],
            a1: [2.0, 0.0, 0.0],
            a2: [0.0, 4.0, 0.0],
            a3: [0.0, 0.0, 6.0],
        };
        let rpp = Surface::Rpp {
            xmin: -1.0,
            xmax: 1.0,
            ymin: -2.0,
            ymax: 2.0,
            zmin: -3.0,
            zmax: 3.0,
        };
        for p in [
            DVec3::ZERO,
            DVec3::new(0.9, -1.9, 2.9),
            DVec3::new(1.5, 0.0, 0.0),
            DVec3::new(0.0, 0.0, -4.0),
        ] {
            assert_eq!(bx.evaluate(p) < 0.0, rpp.evaluate(p) < 0.0, "{p:?}");
            assert!((bx.safety_distance(p) - rpp.safety_distance(p)).abs() < 1e-12);
        }
        let ts = bx.intersect(DVec3::new(-5.0, 0.0, 0.0), DVec3::X);
        assert_eq!(ts.len(), 2);
        assert!((ts[0] - 4.0).abs() < 1e-9);
        assert!((ts[1] - 6.0).abs() < 1e-9);
        assert_eq!(bx.normal(DVec3::new(1.0, 0.0, 0.0)), DVec3::X);
    }

    #[test]
    fn box_mb_rotated_45_deg() {
        // 2×2×2 box centred at the origin, rotated 45° about z: the corners
        // land at (±√2, 0) / (0, ±√2) in the xy-plane.
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let bx = Surface::BoxMb {
            v: [0.0, -2.0 * s, -1.0], // corner: center - (a1+a2+a3)/2
            a1: [2.0 * s, 2.0 * s, 0.0],
            a2: [-2.0 * s, 2.0 * s, 0.0],
            a3: [0.0, 0.0, 2.0],
        };
        assert!(bx.evaluate(DVec3::ZERO) < 0.0);
        // The unrotated corner (1,1,0) is outside the rotated box…
        assert!(bx.evaluate(DVec3::new(1.1, 1.1, 0.0)) > 0.0);
        // …while the rotated corner (√2,0,0) is (just) on it; nudge inward.
        assert!(bx.evaluate(DVec3::new(1.35, 0.0, 0.0)) < 0.0);
        // Ray along x crosses the two 45° faces at x = ±√2.
        let ts = bx.intersect(DVec3::new(-5.0, 0.0, 0.0), DVec3::X);
        assert_eq!(ts.len(), 2);
        let r2 = std::f64::consts::SQRT_2;
        assert!((ts[0] - (5.0 - r2)).abs() < 1e-9, "{ts:?}");
        assert!((ts[1] - (5.0 + r2)).abs() < 1e-9, "{ts:?}");
        // Outward normal on the +x face is the rotated +a1 direction at that face.
        let n = bx.normal(DVec3::new(r2 / 2.0 + 0.5, -(r2 / 2.0 - 0.5), 0.0));
        assert!((n - DVec3::new(s, -s, 0.0)).length() < 1e-9, "{n:?}");
    }
}
