//! Geometric ray tracing for sectoring / slant-depth dose methods.
//!
//! From a detector point, shoot rays over 4π and walk each one through the CSG
//! geometry, accumulating areal density (g/cm²) per material. The transport side
//! can then feed each ray's per-material slant depth into the existing 1D
//! dose-vs-depth response and average over solid angle. This is a strong
//! independent validator for proton / CSDA-dominated dose, and weaker for
//! electrons and scattered photons (which are not straight-line transported).
//!
//! This module is dependency-clean: it knows nothing about materials, densities,
//! or physics. The caller supplies a `density(material_id) -> g/cm³` closure, so
//! material data can live transport-side. We intentionally do **not** depend on
//! `rand`: [`fibonacci_sphere`] gives a deterministic, reproducible 4π
//! quadrature. If random isotropic sampling is wanted, the caller can generate
//! directions and pass them to [`Geometry::slant_depths_from_point`].
//!
//! The physics side lives in the main crate, which needs the physics tables:
//! `src/raytrace/` (the sectoring/raytrace dose engine, via
//! [`Geometry::trace_ray`]) and `src/mc3d/raytrace_dose.rs` (via
//! [`Geometry::slant_depths_from_point`]).

use glam::DVec3;

use crate::geometry::Geometry;
use crate::region::Region;
use crate::EPSILON;

/// One region traversal along a ray.
#[derive(Debug, Clone, PartialEq)]
pub struct RaySegment {
    pub region_id: usize,
    pub material_id: usize,
    pub geometric_length: f64,
    /// `geometric_length * density(material_id)` (void/world contribute 0).
    pub areal_density_g_cm2: f64,
}

/// The full traversal of one ray through the geometry.
#[derive(Debug, Clone)]
pub struct RayPath {
    pub origin: DVec3,
    pub direction: DVec3,
    pub segments: Vec<RaySegment>,
    /// True if the walk ended by reaching the world boundary or leaving the
    /// geometry (i.e. the ray escaped to the source side).
    pub terminated_at_world: bool,
}

impl RayPath {
    fn empty(origin: DVec3, direction: DVec3) -> Self {
        Self {
            origin,
            direction,
            segments: Vec::new(),
            terminated_at_world: false,
        }
    }

    /// Total slant areal density along the ray [g/cm²].
    pub fn total_areal_density_g_cm2(&self) -> f64 {
        self.segments.iter().map(|s| s.areal_density_g_cm2).sum()
    }

    /// Slant areal density contributed by a single material [g/cm²].
    pub fn total_areal_density_for_material(&self, material_id: usize) -> f64 {
        self.segments
            .iter()
            .filter(|s| s.material_id == material_id)
            .map(|s| s.areal_density_g_cm2)
            .sum()
    }

    /// Total geometric path length traversed inside the geometry [cm].
    pub fn total_geometric_length(&self) -> f64 {
        self.segments.iter().map(|s| s.geometric_length).sum()
    }

    /// Radial mass moment `∫ρ(r) r² dr` along this ray, with `r` measured as path
    /// length from the ray origin [g]. Summing this over a 4π Fibonacci sphere and
    /// scaling by the per-ray solid angle recovers the enclosed mass
    /// (`dV = r² dr dΩ`); see [`Geometry::estimate_mass_raytrace`]. Requires the
    /// origin to lie inside the model. Void segments (zero areal density)
    /// contribute nothing.
    pub fn radial_mass_moment(&self) -> f64 {
        let mut r0 = 0.0;
        let mut acc = 0.0;
        for s in &self.segments {
            let r1 = r0 + s.geometric_length;
            if s.geometric_length > EPSILON {
                let density = s.areal_density_g_cm2 / s.geometric_length;
                acc += density * (r1 * r1 * r1 - r0 * r0 * r0) / 3.0;
            }
            r0 = r1;
        }
        acc
    }
}

/// Deterministic near-uniform set of `n` unit directions over the full sphere,
/// using the Fibonacci (golden-angle) spiral. This is the default reproducible
/// quadrature for validation runs.
pub fn fibonacci_sphere(n: usize) -> Vec<DVec3> {
    if n == 0 {
        return Vec::new();
    }
    let golden_angle = std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
    (0..n)
        .map(|i| {
            let y = 1.0 - 2.0 * (i as f64 + 0.5) / n as f64;
            let r = (1.0 - y * y).max(0.0).sqrt();
            let theta = golden_angle * i as f64;
            DVec3::new(theta.cos() * r, y, theta.sin() * r).normalize()
        })
        .collect()
}

/// Deterministic near-uniform set of `n` unit directions over the **hemisphere**
/// about `axis` — the 2π half-space an (infinite) slab detector sees. Uses the
/// same Fibonacci golden-angle spiral as [`fibonacci_sphere`] but restricted to
/// `{ d : d·axis ≥ 0 }`, so a slab is illuminated by a 2π isotropic field while a
/// sphere uses the full 4π [`fibonacci_sphere`].
///
/// `axis` is normalized internally; a near-zero `axis` falls back to +Y.
pub fn fibonacci_hemisphere(n: usize, axis: DVec3) -> Vec<DVec3> {
    if n == 0 {
        return Vec::new();
    }
    let axis = if axis.length() < EPSILON {
        DVec3::Y
    } else {
        axis.normalize()
    };
    // Orthonormal basis (u, v) spanning the plane perpendicular to `axis`.
    let seed = if axis.x.abs() < 0.9 {
        DVec3::X
    } else {
        DVec3::Y
    };
    let u = axis.cross(seed).normalize();
    let v = axis.cross(u); // unit by construction (axis ⟂ u, both unit)
    let golden_angle = std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
    (0..n)
        .map(|i| {
            // cosθ ∈ (0, 1): uniform over the hemisphere's solid angle.
            let cos_theta = 1.0 - (i as f64 + 0.5) / n as f64;
            let r = (1.0 - cos_theta * cos_theta).max(0.0).sqrt();
            let phi = golden_angle * i as f64;
            (axis * cos_theta + u * (phi.cos() * r) + v * (phi.sin() * r)).normalize()
        })
        .collect()
}

impl Geometry {
    /// Walk a ray from `origin` along (unit) `dir`, region by region, recording a
    /// [`RaySegment`] for every region traversed.
    ///
    /// Void AND world regions are traversed with zero density (so slant depth
    /// integrates straight through gaps — including the world gap BETWEEN
    /// detached parts: a ray leaving one part continues and accumulates any
    /// further parts it intersects). The walk terminates (`terminated_at_world
    /// = true`) when it leaves all regions (crosses the world's outer boundary
    /// or no surface lies ahead), or when the traversed length exceeds the
    /// bounding sphere of the finite geometry (safety cap); it also stops at
    /// `max_segments`. If `origin` is not inside any region, an empty,
    /// non-world-terminated path is returned. Never panics and never
    /// infinite-loops.
    ///
    /// `density(material_id)` gives one density per material, so it cannot see
    /// a cell card's own density: use [`Self::trace_ray_by_region`] for a mass
    /// depth. (This form also serves callers that pass a cross section.)
    pub fn trace_ray(
        &self,
        origin: DVec3,
        dir: DVec3,
        density: &impl Fn(usize) -> f64,
        max_segments: usize,
    ) -> RayPath {
        self.trace_ray_by_region(
            origin,
            dir,
            &|r: &Region| density(r.material_id),
            max_segments,
        )
    }

    /// [`Self::trace_ray`] with the density resolved per region, so each cell
    /// is traced at its own density ([`Region::density`]).
    pub fn trace_ray_by_region(
        &self,
        origin: DVec3,
        dir: DVec3,
        density: &impl Fn(&Region) -> f64,
        max_segments: usize,
    ) -> RayPath {
        let len = dir.length();
        if len < EPSILON {
            return RayPath::empty(origin, dir);
        }
        let dir = dir / len;

        // A ray origin EXACTLY on a surface (e.g. a detector placed on a thin
        // solar cell's face — z = 0 on the cell's top plane) is degenerate:
        // containment excludes the boundary and the t = 0 intersection is
        // epsilon-rejected, so every such ray reported ZERO mass and the run
        // gates flagged "no shielding". Nudge the start point along the ray so
        // each direction lands unambiguously on its own side of the surface
        // (down-rays enter the material, up-rays leave) — the physical
        // interface convention.
        let origin_eps = origin + dir * EPSILON;

        let mut region: Option<usize> = self.which_region(origin_eps);

        let mut path = RayPath {
            origin,
            direction: dir,
            segments: Vec::new(),
            terminated_at_world: false,
        };
        let mut pos = origin_eps;
        // Safety cap for the gap walk: no part can lie beyond the finite
        // geometry's bounding sphere about the ray origin.
        let bound = self.bounding_radius_about(origin);
        let mut traversed = 0.0f64;

        while path.segments.len() < max_segments {
            match region {
                Some(r) => {
                    let in_world = self.regions[r].is_world;
                    if in_world && traversed > bound {
                        // Past every finite part: nothing further can be entered.
                        path.terminated_at_world = true;
                        break;
                    }
                    let hit = self.distance_to_boundary(pos, dir, r);
                    if !hit.distance.is_finite() {
                        // No surface ahead. From the (unbounded) world that means
                        // the ray has left the geometry for good; from a non-world
                        // region it is an open geometry — keep the legacy stop.
                        if in_world {
                            path.terminated_at_world = true;
                        }
                        break;
                    }

                    let material_id = self.regions[r].material_id;
                    let density_g_cm3 = if self.regions[r].is_void || in_world {
                        0.0
                    } else {
                        density(&self.regions[r])
                    };
                    let geometric_length = hit.distance;
                    path.segments.push(RaySegment {
                        region_id: r,
                        material_id,
                        geometric_length,
                        areal_density_g_cm2: geometric_length * density_g_cm3,
                    });
                    traversed += geometric_length;

                    // Advance just past the boundary to land unambiguously in the
                    // next region (or into region-less ambient space).
                    pos += dir * (hit.distance + EPSILON);
                    // Entering the world region — or region-less space (decks
                    // without a world cell) — is NOT the end of the ray: detached
                    // parts may lie beyond the gap. Keep walking; gaps carry zero
                    // density.
                    region = hit.next_region_id;
                }
                None => {
                    // Region-less ambient gap (no world cell in the deck). Find
                    // the next entry into any region; terminate when nothing lies
                    // ahead within the finite geometry's bound. A path that never
                    // entered any region keeps the legacy "empty, not world-
                    // terminated" contract (origin outside the geometry, miss).
                    if traversed > bound {
                        path.terminated_at_world = !path.segments.is_empty();
                        break;
                    }
                    let hit = self.distance_to_entry(pos, dir);
                    if !hit.distance.is_finite() {
                        path.terminated_at_world = !path.segments.is_empty();
                        break;
                    }
                    path.segments.push(RaySegment {
                        region_id: usize::MAX, // synthetic ambient-gap segment
                        material_id: 0,
                        geometric_length: hit.distance,
                        areal_density_g_cm2: 0.0,
                    });
                    traversed += hit.distance;
                    pos += dir * (hit.distance + EPSILON);
                    region = hit.next_region_id;
                }
            }
        }

        // Compatibility: an origin outside every region with nothing ahead stays
        // an empty, non-world-terminated path (the pre-existing contract).
        if path.segments.is_empty()
            && self.which_region(origin).is_none()
            && !path.terminated_at_world
        {
            return RayPath::empty(origin, dir);
        }

        path
    }

    /// Radius about `origin` enclosing every finite (AABB-bounded) region —
    /// the "world sphere" a ray must reach before the walk can safely stop.
    fn bounding_radius_about(&self, origin: DVec3) -> f64 {
        let mut r: f64 = 0.0;
        for id in 0..self.regions.len() {
            if self.regions[id].is_world {
                continue;
            }
            if let Some(aabb) = self.region_aabb(id) {
                if !aabb.is_valid() {
                    continue;
                }
                let (lo, hi) = (aabb.min, aabb.max);
                for ix in 0..8usize {
                    let corner = DVec3::new(
                        if ix & 1 == 0 { lo[0] } else { hi[0] },
                        if ix & 2 == 0 { lo[1] } else { hi[1] },
                        if ix & 4 == 0 { lo[2] } else { hi[2] },
                    );
                    if corner.is_finite() {
                        r = r.max((corner - origin).length());
                    }
                }
            }
        }
        // Fall back to a generous constant when nothing is bounded.
        if r > 0.0 {
            r * 1.001 + 1.0
        } else {
            1.0e6
        }
    }

    /// Trace one [`RayPath`] per supplied direction from `detector`.
    /// Rays are independent, so the fan runs data-parallel (the geometry and
    /// its lazily built accel are shared read-only).
    pub fn slant_depths_from_point(
        &self,
        detector: DVec3,
        directions: &[DVec3],
        density: &(impl Fn(usize) -> f64 + Sync),
        max_segments: usize,
    ) -> Vec<RayPath> {
        use rayon::prelude::*;
        // Touch the accel once up front so worker threads don't race to build it.
        let _ = self.which_region(detector);
        directions
            .par_iter()
            .map(|&dir| self.trace_ray(detector, dir, density, max_segments))
            .collect()
    }

    /// [`Self::slant_depths_from_point`] with the density resolved per region.
    pub fn slant_depths_from_point_by_region(
        &self,
        detector: DVec3,
        directions: &[DVec3],
        density: &(impl Fn(&Region) -> f64 + Sync),
        max_segments: usize,
    ) -> Vec<RayPath> {
        use rayon::prelude::*;
        let _ = self.which_region(detector);
        directions
            .par_iter()
            .map(|&dir| self.trace_ray_by_region(detector, dir, density, max_segments))
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::build_test_geometry;
    use crate::region::{Region, RegionNode, Sense};
    use crate::surface::Surface;

    fn density(material_id: usize) -> f64 {
        match material_id {
            1 => 7.874, // iron
            2 => 1.0,   // water
            _ => 0.0,
        }
    }

    #[test]
    fn plus_z_ray_through_shell() {
        let g = build_test_geometry();
        let path = g.trace_ray(DVec3::ZERO, DVec3::Z, &density, 64);

        assert_eq!(path.segments.len(), 3);
        assert!(path.terminated_at_world);

        let lengths = [5.0, 5.0, 10.0];
        let materials = [1usize, 2, 0];
        for (seg, (len, mat)) in path.segments.iter().zip(lengths.iter().zip(materials)) {
            assert!(
                (seg.geometric_length - len).abs() < 1e-6,
                "len {} vs {len}",
                seg.geometric_length
            );
            assert_eq!(seg.material_id, mat);
        }

        let expected = 5.0 * 7.874 + 5.0 * 1.0; // 40.37; vacuum contributes 0
        assert!(
            (path.total_areal_density_g_cm2() - expected).abs() < 1e-6,
            "total {} vs {expected}",
            path.total_areal_density_g_cm2()
        );
        assert!((path.total_areal_density_for_material(1) - 5.0 * 7.874).abs() < 1e-6);
        assert!((path.total_areal_density_for_material(2) - 5.0).abs() < 1e-6);
        assert!((path.total_geometric_length() - 20.0).abs() < 1e-6);
    }

    #[test]
    fn fibonacci_sphere_returns_unit_vectors() {
        let dirs = fibonacci_sphere(256);
        assert_eq!(dirs.len(), 256);
        for d in &dirs {
            assert!((d.length() - 1.0).abs() < 1e-12, "len {}", d.length());
        }
        assert!(fibonacci_sphere(0).is_empty());
    }

    #[test]
    fn fibonacci_hemisphere_returns_unit_vectors_in_half_space() {
        let axis = DVec3::Z;
        let dirs = fibonacci_hemisphere(256, axis);
        assert_eq!(dirs.len(), 256);
        for d in &dirs {
            assert!((d.length() - 1.0).abs() < 1e-12, "len {}", d.length());
            assert!(
                d.dot(axis) >= -1e-12,
                "direction {d:?} must lie in the +axis hemisphere (d·axis={})",
                d.dot(axis)
            );
        }
        assert!(fibonacci_hemisphere(0, axis).is_empty());
    }

    #[test]
    fn fibonacci_hemisphere_respects_arbitrary_axis() {
        let axis = DVec3::new(1.0, 2.0, -3.0).normalize();
        for d in fibonacci_hemisphere(128, axis) {
            assert!((d.length() - 1.0).abs() < 1e-12);
            assert!(d.dot(axis) >= -1e-12, "d·axis={}", d.dot(axis));
        }
    }

    #[test]
    fn hemisphere_rays_through_shell_equal() {
        // Spherical shell is isotropic, so every hemisphere ray sees the same
        // slant depth as a full-sphere ray.
        let g = build_test_geometry();
        let dirs = fibonacci_hemisphere(100, DVec3::Z);
        let paths = g.slant_depths_from_point(DVec3::ZERO, &dirs, &density, 64);
        let expected = 5.0 * 7.874 + 5.0 * 1.0;
        for p in &paths {
            assert_eq!(p.segments.len(), 3);
            assert!(p.terminated_at_world);
            assert!(
                (p.total_areal_density_g_cm2() - expected).abs() < 1e-6,
                "ray {:?} total {} vs {expected}",
                p.direction,
                p.total_areal_density_g_cm2()
            );
        }
    }

    #[test]
    fn spherical_symmetry_all_rays_equal() {
        let g = build_test_geometry();
        let dirs = fibonacci_sphere(200);
        let paths = g.slant_depths_from_point(DVec3::ZERO, &dirs, &density, 64);
        let expected = 5.0 * 7.874 + 5.0 * 1.0;
        for p in &paths {
            assert_eq!(p.segments.len(), 3);
            assert!(p.terminated_at_world);
            assert!(
                (p.total_areal_density_g_cm2() - expected).abs() < 1e-6,
                "ray {:?} total {} vs {expected}",
                p.direction,
                p.total_areal_density_g_cm2()
            );
        }
    }

    #[test]
    fn origin_outside_all_regions_returns_empty_path() {
        // Bounded geometry: a single solid sphere, no world cell, so points
        // outside it are in no region at all.
        let surfaces = vec![Surface::Pz(f64::INFINITY), Surface::So(5.0)];
        let regions = vec![Region {
            id: 0,
            name: "ball".to_string(),
            material_id: 1,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: RegionNode::Halfspace {
                surface_id: 1,
                sense: Sense::Negative,
            },
        }];
        let g = Geometry::new(surfaces, regions, Vec::new());

        let path = g.trace_ray(DVec3::new(100.0, 100.0, 100.0), DVec3::X, &density, 64);
        assert!(path.segments.is_empty());
        assert!(!path.terminated_at_world);
    }

    #[test]
    fn zero_direction_does_not_panic() {
        let g = build_test_geometry();
        let path = g.trace_ray(DVec3::ZERO, DVec3::ZERO, &density, 64);
        assert!(path.segments.is_empty());
        assert!(!path.terminated_at_world);
    }
}

#[cfg(test)]
mod detached_part_tests {

    use crate::detector::Detector;
    use crate::geometry::Geometry;
    use crate::region::{Region, RegionNode, Sense};
    use crate::surface::Surface;
    use glam::DVec3;

    fn hs(surface_id: usize, sense: Sense) -> RegionNode {
        RegionNode::Halfspace { surface_id, sense }
    }

    /// Detector inside a water cube; a DETACHED iron sphere further along +x;
    /// everything inside a big world sphere. Rays must traverse the world gap
    /// and accumulate the detached sphere (the reported bug: they stopped at
    /// the cube surface).
    fn detached_geometry() -> Geometry {
        let surfaces = vec![
            Surface::Pz(f64::INFINITY), // placeholder
            Surface::S {
                cx: 0.0,
                cy: 0.0,
                cz: 0.0,
                r: 5.0,
            }, // 1: "cube" (sphere r=5 for simplicity)
            Surface::S {
                cx: 20.0,
                cy: 0.0,
                cz: 0.0,
                r: 3.0,
            }, // 2: detached iron sphere
            Surface::So(100.0),         // 3: world sphere
        ];
        let regions = vec![
            Region {
                id: 0,
                name: "water part".into(),
                material_id: 2,
                density: None,
                importance: 1.0,
                is_void: false,
                is_world: false,
                tree: hs(1, Sense::Negative),
            },
            Region {
                id: 1,
                name: "detached iron sphere".into(),
                material_id: 1,
                density: None,
                importance: 1.0,
                is_void: false,
                is_world: false,
                tree: hs(2, Sense::Negative),
            },
            Region {
                id: 2,
                name: "world".into(),
                material_id: 0,
                density: None,
                importance: 0.0,
                is_void: false,
                is_world: true,
                tree: RegionNode::Intersection(vec![
                    hs(1, Sense::Positive),
                    hs(2, Sense::Positive),
                    hs(3, Sense::Negative),
                ]),
            },
        ];
        Geometry::new(
            surfaces,
            regions,
            vec![Detector::point(1, "D", DVec3::ZERO)],
        )
    }

    fn density(material_id: usize) -> f64 {
        match material_id {
            1 => 7.874,
            2 => 1.0,
            _ => 0.0,
        }
    }

    #[test]
    fn ray_traverses_world_gap_into_detached_part() {
        let g = detached_geometry();
        let path = g.trace_ray(DVec3::ZERO, DVec3::X, &density, 64);
        assert!(path.terminated_at_world, "ray must end at the world sphere");
        // part (0..5) + gap (5..17) + sphere (17..23) + gap (23..100)
        let lens: Vec<f64> = path.segments.iter().map(|s| s.geometric_length).collect();
        let mats: Vec<usize> = path.segments.iter().map(|s| s.material_id).collect();
        assert_eq!(path.segments.len(), 4, "segments {lens:?} mats {mats:?}");
        for (got, want) in lens.iter().zip([5.0, 12.0, 6.0, 77.0]) {
            assert!((got - want).abs() < 1e-6, "lengths {lens:?} vs [5,12,6,77]");
        }
        // Areal density: 5 cm water + 6 cm iron; the world gap contributes zero.
        let total = path.total_areal_density_g_cm2();
        let want = 5.0 * 1.0 + 6.0 * 7.874;
        assert!((total - want).abs() < 1e-6, "areal {total} vs {want}");
        assert!(
            (path.total_areal_density_for_material(1) - 6.0 * 7.874).abs() < 1e-6,
            "iron-only slant depth"
        );
    }

    #[test]
    fn ray_missing_the_detached_part_reaches_the_world_sphere() {
        let g = detached_geometry();
        let path = g.trace_ray(DVec3::ZERO, -DVec3::X, &density, 64);
        assert!(path.terminated_at_world);
        // part (0..5) + world gap (5..100): full geometric extent, water-only depth.
        assert_eq!(path.segments.len(), 2);
        assert!((path.total_geometric_length() - 100.0).abs() < 1e-6);
        assert!((path.total_areal_density_g_cm2() - 5.0).abs() < 1e-6);
    }
}
