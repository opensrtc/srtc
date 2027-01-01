//! Model mass estimation and CSG/mesh overlap detection.
//!
//! Two independent mass estimators, primarily for verifying geometry imports
//! (STEP/mesh parts) against a known part mass:
//!
//!  - [`Geometry::estimate_mass_volumetric`]: Monte-Carlo point-in-region over the
//!    model bounding box. **Overlap-aware** — each sample is assigned to exactly
//!    one owning region (by a caller-supplied priority), so overlapping bodies
//!    never double-count in the total. The same pass reports every overlapping
//!    region pair with an estimate of the shared volume.
//!  - [`Geometry::estimate_mass_raytrace`]: 4π point-source ray cast with radial
//!    (r²) weighting, `mass = (4π/N) · Σ ∫ρ(r) r² dr` — the exact spherical mass
//!    integral (`dV = r² dr dΩ`). Independent of the volumetric method and
//!    sensitive to mesh watertightness (a leaky mesh skews the per-octant spread).
//!    The origin must lie inside the model.
//!
//! Sampling is deterministic (a 3D Halton sequence + the Fibonacci sphere from
//! [`crate::raytrace`]) so reports are reproducible; like that module, this one
//! takes no `rand` dependency.

use std::collections::HashMap;

use glam::DVec3;
use smallvec::SmallVec;

use crate::bounds::Aabb;
use crate::geometry::Geometry;
use crate::raytrace::fibonacci_sphere;
use crate::region::Region;
use crate::EPSILON;

/// Overlap-resolved mass of a single region.
#[derive(Debug, Clone, PartialEq)]
pub struct RegionMass {
    pub region_id: usize,
    pub material_id: usize,
    pub density_g_cm3: f64,
    /// Exclusive volume owned by this region after overlap resolution [cm³].
    pub volume_cm3: f64,
    pub mass_g: f64,
}

/// Monte-Carlo volume of one region, with the estimator's own uncertainty.
///
/// `rel_err` is the binomial standard error on the hit fraction. A tally
/// normalized by a volume with a large `rel_err` is only as good as that
/// number, so it travels with the volume rather than being discarded.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RegionVolume {
    pub region_id: usize,
    pub volume_cm3: f64,
    /// Relative standard error of `volume_cm3` (binomial, 1σ).
    pub rel_err: f64,
    pub samples: usize,
    /// Samples that landed in — and were owned by — this region.
    pub hits: usize,
}

/// Two regions that share volume (a double-count if summed naively).
#[derive(Debug, Clone, PartialEq)]
pub struct OverlapPair {
    pub region_a: usize,
    pub region_b: usize,
    pub overlap_volume_cm3: f64,
}

/// Result of [`Geometry::estimate_mass_volumetric`].
#[derive(Debug, Clone)]
pub struct MassReport {
    pub regions: Vec<RegionMass>,
    pub total_mass_g: f64,
    /// Volume of the sampled bounding box [cm³] (MC normalization).
    pub sample_aabb_vol_cm3: f64,
    pub samples: usize,
    /// Overlapping region pairs, sorted by shared volume descending.
    pub overlaps: Vec<OverlapPair>,
}

/// Result of [`Geometry::estimate_mass_raytrace`].
#[derive(Debug, Clone)]
pub struct RayMass {
    pub mass_g: f64,
    pub n_rays: usize,
    /// Partial mass attributed to rays in each octant (bit0=x≥0, bit1=y≥0,
    /// bit2=z≥0). For a symmetric model each ≈ `mass/8`; large spread flags an
    /// asymmetric model or a mesh leak. Entries sum to `mass_g`.
    pub per_octant_g: [f64; 8],
    pub origin: [f64; 3],
}

/// Radical-inverse (van der Corput) value of `i` in `base` — the building block
/// of a Halton sequence. Deterministic, low-discrepancy over `[0, 1)`.
fn halton(mut i: usize, base: usize) -> f64 {
    let mut f = 1.0;
    let mut r = 0.0;
    while i > 0 {
        f /= base as f64;
        r += f * (i % base) as f64;
        i /= base;
    }
    r
}

fn octant_index(d: DVec3) -> usize {
    (d.x >= 0.0) as usize | ((d.y >= 0.0) as usize) << 1 | ((d.z >= 0.0) as usize) << 2
}

/// Full-traversal radial mass moment `∫ρ(r) r² dr` along one ray from `origin`,
/// with `r` the path length from the origin.
///
/// Steps region to region with [`Geometry::distance_to_boundary`] to the
/// outer boundary, so bodies that occlude one another along the same
/// direction are all counted. Void/world regions contribute nothing. Unlike
/// [`Geometry::trace_ray`] (and so [`RayPath::radial_mass_moment`]), it stops
/// on entering region-less space (`next_region_id == None`), so decks without
/// a world cell need one for this estimator to see detached parts.
fn ray_radial_moment(
    geom: &Geometry,
    origin: DVec3,
    dir: DVec3,
    density: &impl Fn(&Region) -> f64,
    max_steps: usize,
) -> f64 {
    let len = dir.length();
    if len < EPSILON {
        return 0.0;
    }
    let dir = dir / len;
    let Some(mut region) = geom.which_region(origin) else {
        return 0.0;
    };
    let mut pos = origin;
    let mut r0 = 0.0;
    let mut acc = 0.0;
    for _ in 0..max_steps {
        let hit = geom.distance_to_boundary(pos, dir, region);
        if !hit.distance.is_finite() {
            break;
        }
        let reg = &geom.regions[region];
        if !(reg.is_void || reg.is_world) {
            let rho = density(reg);
            if rho != 0.0 {
                let r1 = r0 + hit.distance;
                acc += rho * (r1 * r1 * r1 - r0 * r0 * r0) / 3.0;
            }
        }
        r0 += hit.distance;
        pos += dir * (hit.distance + EPSILON);
        match hit.next_region_id {
            None => break,
            Some(next) => region = next,
        }
    }
    acc
}

impl Geometry {
    /// All region ids whose CSG tree contains `p` (does not filter world/void —
    /// the caller decides). Order follows region index.
    pub fn regions_containing(&self, p: DVec3) -> SmallVec<[usize; 4]> {
        let mut out = SmallVec::new();
        for (id, region) in self.regions.iter().enumerate() {
            if region.tree.contains(p, &self.surfaces) {
                out.push(id);
            }
        }
        out
    }

    /// Union of the finite AABBs of all non-world regions — the box MC sampling
    /// is confined to. `None` when no region has derivable finite bounds.
    fn model_bounds(&self) -> Option<Aabb> {
        let mut acc: Option<Aabb> = None;
        for id in 0..self.regions.len() {
            if self.regions[id].is_world {
                continue;
            }
            let Some(a) = self.region_aabb(id) else {
                continue;
            };
            if !a.is_valid() || !a.min.iter().chain(a.max.iter()).all(|v| v.is_finite()) {
                continue;
            }
            acc = Some(match acc {
                None => a,
                Some(b) => Aabb {
                    min: [
                        a.min[0].min(b.min[0]),
                        a.min[1].min(b.min[1]),
                        a.min[2].min(b.min[2]),
                    ],
                    max: [
                        a.max[0].max(b.max[0]),
                        a.max[1].max(b.max[1]),
                        a.max[2].max(b.max[2]),
                    ],
                },
            });
        }
        acc
    }

    /// Monte-Carlo, overlap-aware per-region and total mass.
    ///
    /// `density(material_id) -> g/cm³` supplies material densities (void/world
    /// regions are skipped regardless). `samples` Halton points are cast into the
    /// model bounding box; each point that lands in ≥1 material region is credited
    /// to a single **owner** — the containing region earliest in `priority` (a
    /// list of region ids, highest priority first). Regions absent from
    /// `priority` fall back to their index order. This makes the total count every
    /// overlap exactly once; overlapping pairs are reported separately.
    pub fn estimate_mass_volumetric(
        &self,
        density: &impl Fn(usize) -> f64,
        samples: usize,
        priority: &[usize],
    ) -> MassReport {
        self.estimate_mass_volumetric_by_region(
            &|r: &Region| density(r.material_id),
            samples,
            priority,
        )
    }

    /// [`Self::estimate_mass_volumetric`] with the density resolved per region,
    /// so each cell is weighed at its own density ([`Region::density`]).
    pub fn estimate_mass_volumetric_by_region(
        &self,
        density: &impl Fn(&Region) -> f64,
        samples: usize,
        priority: &[usize],
    ) -> MassReport {
        let empty = MassReport {
            regions: Vec::new(),
            total_mass_g: 0.0,
            sample_aabb_vol_cm3: 0.0,
            samples: 0,
            overlaps: Vec::new(),
        };
        let Some(bounds) = self.model_bounds() else {
            return empty;
        };
        let ext = [
            bounds.max[0] - bounds.min[0],
            bounds.max[1] - bounds.min[1],
            bounds.max[2] - bounds.min[2],
        ];
        let aabb_vol = ext[0] * ext[1] * ext[2];
        if !(aabb_vol > 0.0) || samples == 0 {
            return empty;
        }

        // Priority rank per region (lower = wins the overlap). Unlisted regions
        // sort after all listed ones, by their own id.
        let n_reg = self.regions.len();
        let mut rank = vec![usize::MAX; n_reg];
        for (r, &rid) in priority.iter().enumerate() {
            if rid < n_reg {
                rank[rid] = r;
            }
        }
        for id in 0..n_reg {
            if rank[id] == usize::MAX {
                rank[id] = priority.len() + id;
            }
        }

        let mut owned_counts = vec![0usize; n_reg];
        let mut pair_counts: HashMap<(usize, usize), usize> = HashMap::new();

        for i in 1..=samples {
            let p = DVec3::new(
                bounds.min[0] + halton(i, 2) * ext[0],
                bounds.min[1] + halton(i, 3) * ext[1],
                bounds.min[2] + halton(i, 5) * ext[2],
            );
            let mut hits: SmallVec<[usize; 4]> = SmallVec::new();
            for (id, region) in self.regions.iter().enumerate() {
                if region.is_world || region.is_void {
                    continue;
                }
                if region.tree.contains(p, &self.surfaces) {
                    hits.push(id);
                }
            }
            if hits.is_empty() {
                continue;
            }
            let owner = *hits.iter().min_by_key(|&&id| rank[id]).unwrap();
            owned_counts[owner] += 1;
            for a in 0..hits.len() {
                for b in (a + 1)..hits.len() {
                    let key = (hits[a].min(hits[b]), hits[a].max(hits[b]));
                    *pair_counts.entry(key).or_insert(0) += 1;
                }
            }
        }

        let cell_vol = aabb_vol / samples as f64;
        let mut regions = Vec::new();
        let mut total = 0.0;
        for id in 0..n_reg {
            if owned_counts[id] == 0 {
                continue;
            }
            let material_id = self.regions[id].material_id;
            let volume = owned_counts[id] as f64 * cell_vol;
            let dens = density(&self.regions[id]);
            let mass = volume * dens;
            total += mass;
            regions.push(RegionMass {
                region_id: id,
                material_id,
                density_g_cm3: dens,
                volume_cm3: volume,
                mass_g: mass,
            });
        }
        let mut overlaps: Vec<OverlapPair> = pair_counts
            .into_iter()
            .map(|((a, b), c)| OverlapPair {
                region_a: a,
                region_b: b,
                overlap_volume_cm3: c as f64 * cell_vol,
            })
            .collect();
        overlaps.sort_by(|x, y| {
            y.overlap_volume_cm3
                .total_cmp(&x.overlap_volume_cm3)
                .then(x.region_a.cmp(&y.region_a))
                .then(x.region_b.cmp(&y.region_b))
        });

        MassReport {
            regions,
            total_mass_g: total,
            sample_aabb_vol_cm3: aabb_vol,
            samples,
            overlaps,
        }
    }

    /// Volume of a **single** region [cm³], sampled inside that region's own
    /// AABB.
    ///
    /// [`Self::estimate_mass_volumetric`] samples the whole-model box, which is
    /// hopeless for a small scoring cell: a 1 cm³ detector inside a 100 cm model
    /// gets roughly one sample in a million. Confining the box to
    /// [`Self::region_aabb`] makes the estimate depend on the region's own
    /// shape-fill fraction instead of on how big the rest of the model is.
    ///
    /// Overlap is resolved the same way [`Self::which_region`] resolves it — the
    /// lowest region id owns a shared point — so a detector cell carved out of a
    /// shield does not double-count the shield's volume.
    ///
    /// Returns `None` when the region has no derivable finite bounds (a
    /// half-space or the world cell). Deterministic: the same Halton sequence as
    /// the model-wide estimator, so repeated calls agree exactly.
    pub fn region_volume(&self, region_id: usize, samples: usize) -> Option<RegionVolume> {
        let bounds = self.region_aabb(region_id)?;
        let ext = [
            bounds.max[0] - bounds.min[0],
            bounds.max[1] - bounds.min[1],
            bounds.max[2] - bounds.min[2],
        ];
        if !ext.iter().all(|e| e.is_finite() && *e >= 0.0) || samples == 0 {
            return None;
        }
        let aabb_vol = ext[0] * ext[1] * ext[2];
        if aabb_vol <= 0.0 {
            // A degenerate (zero-thickness) AABB has no volume to estimate.
            return Some(RegionVolume {
                region_id,
                volume_cm3: 0.0,
                rel_err: 0.0,
                samples,
                hits: 0,
            });
        }

        let mut hits = 0usize;
        for i in 1..=samples {
            let p = DVec3::new(
                bounds.min[0] + halton(i, 2) * ext[0],
                bounds.min[1] + halton(i, 3) * ext[1],
                bounds.min[2] + halton(i, 5) * ext[2],
            );
            // Lowest containing id wins, matching which_region's tie-break.
            if self
                .regions_containing(p)
                .first()
                .is_some_and(|&owner| owner == region_id)
            {
                hits += 1;
            }
        }

        let frac = hits as f64 / samples as f64;
        // Binomial standard error on the hit fraction, relative to the fraction.
        let rel_err = if hits > 0 {
            ((1.0 - frac) / hits as f64).sqrt()
        } else {
            f64::INFINITY
        };
        Some(RegionVolume {
            region_id,
            volume_cm3: aabb_vol * frac,
            rel_err,
            samples,
            hits,
        })
    }

    /// 4π point-source mass estimate with radial weighting, in grams.
    ///
    /// Casts `n_rays` Fibonacci-sphere rays from `origin` and integrates the
    /// r²-weighted density along each: `mass = (4π/N) · Σ ∫ρ(r) r² dr`. `origin`
    /// must be inside the model (rays measure radius as path length from it).
    /// Independent of [`Self::estimate_mass_volumetric`]; the two should agree.
    pub fn estimate_mass_raytrace(
        &self,
        origin: DVec3,
        n_rays: usize,
        density: &impl Fn(usize) -> f64,
    ) -> RayMass {
        self.estimate_mass_raytrace_by_region(origin, n_rays, &|r: &Region| density(r.material_id))
    }

    /// [`Self::estimate_mass_raytrace`] with the density resolved per region.
    pub fn estimate_mass_raytrace_by_region(
        &self,
        origin: DVec3,
        n_rays: usize,
        density: &impl Fn(&Region) -> f64,
    ) -> RayMass {
        let n = n_rays.max(1);
        let dirs = fibonacci_sphere(n);
        let d_omega = 4.0 * std::f64::consts::PI / n as f64;
        let mut mass = 0.0;
        let mut per_octant = [0.0f64; 8];
        for d in &dirs {
            let contrib = ray_radial_moment(self, origin, *d, density, 8192) * d_omega;
            mass += contrib;
            per_octant[octant_index(*d)] += contrib;
        }
        RayMass {
            mass_g: mass,
            n_rays: n,
            per_octant_g: per_octant,
            origin: [origin.x, origin.y, origin.z],
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::build_test_geometry;
    use crate::region::{Region, RegionNode, Sense};
    use crate::surface::Surface;

    // build_test_geometry: iron core r<5 (mat 1), water shell 5<r<10 (mat 2),
    // then world/void beyond. Matches raytrace.rs's density map.
    fn density(material_id: usize) -> f64 {
        match material_id {
            1 => 7.874,
            2 => 1.0,
            _ => 0.0,
        }
    }

    fn shell_mass_analytic() -> f64 {
        let v_core = 4.0 / 3.0 * std::f64::consts::PI * 5.0f64.powi(3);
        let v_shell = 4.0 / 3.0 * std::f64::consts::PI * (10.0f64.powi(3) - 5.0f64.powi(3));
        v_core * 7.874 + v_shell * 1.0
    }

    #[test]
    fn raytrace_mass_matches_analytic_sphere() {
        let g = build_test_geometry();
        let m = g.estimate_mass_raytrace(DVec3::ZERO, 4000, &density);
        let expected = shell_mass_analytic();
        let rel = (m.mass_g - expected).abs() / expected;
        // Deterministic (Fibonacci rays). Concentric shells about the origin give
        // every ray the same path, so this is exact to round-off (measured 2e-11,
        // 2026-11-28); the octants differ by ≤0.2% from ray-placement asymmetry.
        assert!(
            rel < 1e-6,
            "raytrace mass {} vs {expected} (rel {rel})",
            m.mass_g
        );
        // Isotropic model: octants roughly equal.
        let per = m.per_octant_g;
        let mean = m.mass_g / 8.0;
        for o in per {
            assert!((o - mean).abs() / mean < 0.01, "octant {o} vs mean {mean}");
        }
    }

    #[test]
    fn volumetric_mass_matches_analytic_sphere() {
        let g = build_test_geometry();
        let m = g.estimate_mass_volumetric(&density, 200_000, &[]);
        let expected = shell_mass_analytic();
        let rel = (m.total_mass_g - expected).abs() / expected;
        assert!(
            rel < 0.03,
            "volumetric mass {} vs {expected} (rel {rel})",
            m.total_mass_g
        );
        assert!(
            m.overlaps.is_empty(),
            "no overlaps expected, got {:?}",
            m.overlaps
        );
    }

    // Two axis-aligned unit-ish boxes (as CSG intersections of slabs) that share
    // a corner region, to exercise overlap detection + resolution.
    fn overlapping_boxes() -> Geometry {
        // Box A: [0,2]^3 ; Box B: [1,3]^3 ; overlap [1,2]^3 (volume 1).
        let surfaces = vec![
            Surface::Px(0.0), // 0
            Surface::Px(2.0), // 1
            Surface::Py(0.0), // 2
            Surface::Py(2.0), // 3
            Surface::Pz(0.0), // 4
            Surface::Pz(2.0), // 5
            Surface::Px(1.0), // 6
            Surface::Px(3.0), // 7
            Surface::Py(1.0), // 8
            Surface::Py(3.0), // 9
            Surface::Pz(1.0), // 10
            Surface::Pz(3.0), // 11
        ];
        let slab = |lo: usize, hi: usize| {
            vec![
                RegionNode::Halfspace {
                    surface_id: lo,
                    sense: Sense::Positive,
                },
                RegionNode::Halfspace {
                    surface_id: hi,
                    sense: Sense::Negative,
                },
            ]
        };
        let mut a = slab(0, 1);
        a.extend(slab(2, 3));
        a.extend(slab(4, 5));
        let mut b = slab(6, 7);
        b.extend(slab(8, 9));
        b.extend(slab(10, 11));
        let regions = vec![
            Region {
                id: 0,
                name: "A".into(),
                material_id: 1,
                density: None,
                importance: 1.0,
                is_void: false,
                is_world: false,
                tree: RegionNode::Intersection(a),
            },
            Region {
                id: 1,
                name: "B".into(),
                material_id: 2,
                density: None,
                importance: 1.0,
                is_void: false,
                is_world: false,
                tree: RegionNode::Intersection(b),
            },
        ];
        Geometry::new(surfaces, regions, Vec::new())
    }

    #[test]
    fn detects_overlap_and_avoids_double_count() {
        let g = overlapping_boxes();
        // Each box volume 8; overlap 1; union 15.
        let m = g.estimate_mass_volumetric(&density, 400_000, &[]);
        assert_eq!(m.overlaps.len(), 1, "one overlapping pair");
        let ov = &m.overlaps[0];
        // Halton points, deterministic; binomial-equivalent σ for a 1/27 cell
        // at 400k points is 0.8%. Measured 1.000215 (2026-11-28). 0.04 ≈ 4σ.
        assert!(
            (ov.overlap_volume_cm3 - 1.0).abs() < 0.04,
            "overlap volume {} vs 1.0",
            ov.overlap_volume_cm3
        );
        // Owner = region 0 (default priority). Total mass = 8*rho1 + 7*rho2,
        // NOT 8*rho1 + 8*rho2 (overlap counted once, to region 0).
        let expected = 8.0 * 7.874 + 7.0 * 1.0;
        let rel = (m.total_mass_g - expected).abs() / expected;
        // Binomial-equivalent σ ≈ 0.24% (box A fills 8/27 of the AABB);
        // measured 4e-5 (2026-11-28). 0.01 ≈ 4σ.
        assert!(
            rel < 0.01,
            "overlap-resolved total {} vs {expected}",
            m.total_mass_g
        );
    }

    // ---- Off-center / multi-body raytrace-mass validation --------------------

    use crate::mesh::TriMesh;
    use std::sync::Arc;

    const SPHERE_VOL_FACTOR: f64 = 4.0 / 3.0 * std::f64::consts::PI;

    /// Axis-aligned box as an outward-wound triangle mesh (stands in for a STEP
    /// import). Volume = product of side lengths.
    fn box_mesh(min: DVec3, max: DVec3) -> TriMesh {
        let mut vertices = Vec::new();
        for z in [min.z, max.z] {
            for y in [min.y, max.y] {
                for x in [min.x, max.x] {
                    vertices.push(DVec3::new(x, y, z)); // index bit0=x, bit1=y, bit2=z
                }
            }
        }
        let quads: [[u32; 4]; 6] = [
            [0, 2, 3, 1], // -Z
            [4, 5, 7, 6], // +Z
            [0, 1, 5, 4], // -Y
            [2, 6, 7, 3], // +Y
            [0, 4, 6, 2], // -X
            [1, 3, 7, 5], // +X
        ];
        let mut tris = Vec::new();
        for q in quads {
            tris.push([q[0], q[1], q[2]]);
            tris.push([q[0], q[2], q[3]]);
        }
        TriMesh::new(vertices, tris)
    }

    fn body(id: usize, mat: usize, is_void: bool, node: RegionNode) -> Region {
        Region {
            id,
            name: format!("r{id}"),
            material_id: mat,
            density: None,
            importance: 1.0,
            is_void,
            is_world: false,
            tree: node,
        }
    }

    fn inside(surface_id: usize) -> RegionNode {
        RegionNode::Halfspace {
            surface_id,
            sense: Sense::Negative,
        }
    }

    fn container_rpp(half: f64) -> Surface {
        Surface::Rpp {
            xmin: -half,
            xmax: half,
            ymin: -half,
            ymax: half,
            zmin: -half,
            zmax: half,
        }
    }

    // Density map used by the multi-body scenes.
    fn dens(mat: usize) -> f64 {
        match mat {
            1 => 5.0,
            2 => 2.0,
            3 => 1.0,
            4 => 3.0,
            _ => 0.0,
        }
    }

    /// Three bodies at different distances/directions around O=(0,0,0), each a
    /// different kind (CSG box, CSG sphere, imported mesh), all inside a void
    /// container. Returns the geometry and the exact analytic total mass.
    fn multi_body_scene() -> (Geometry, f64) {
        // A: CSG box, x∈[8,12] 4×4×4 (vol 64) ρ=5  → 320 g, ~10 cm away (+x)
        // B: CSG sphere, center (0,-12,0) r=4 (vol 268.08) ρ=2 → 536 g, 12 cm (-y)
        // C: mesh box, z∈[13,19] 6×6×6 (vol 216) ρ=1 → 216 g, ~16 cm (+z)
        let mesh = Arc::new(box_mesh(
            DVec3::new(-3.0, -3.0, 13.0),
            DVec3::new(3.0, 3.0, 19.0),
        ));
        let surfaces = vec![
            Surface::Rpp {
                xmin: 8.0,
                xmax: 12.0,
                ymin: -2.0,
                ymax: 2.0,
                zmin: -2.0,
                zmax: 2.0,
            },
            Surface::S {
                cx: 0.0,
                cy: -12.0,
                cz: 0.0,
                r: 4.0,
            },
            Surface::Mesh(mesh),
            container_rpp(20.0),
        ];
        let regions = vec![
            body(0, 1, false, inside(0)),
            body(1, 2, false, inside(1)),
            body(2, 3, false, inside(2)),
            body(3, 0, true, inside(3)),
        ];
        let g = Geometry::new(surfaces, regions, Vec::new());
        let expected = 64.0 * 5.0 + (SPHERE_VOL_FACTOR * 64.0) * 2.0 + 216.0 * 1.0;
        (g, expected)
    }

    #[test]
    fn raytrace_mass_offcenter_single_body() {
        // Sphere sitting off to the side of the detector point; r² weighting must
        // recover its mass regardless of the offset.
        let surfaces = vec![
            Surface::S {
                cx: 15.0,
                cy: 0.0,
                cz: 0.0,
                r: 5.0,
            },
            container_rpp(40.0),
        ];
        let regions = vec![body(0, 1, false, inside(0)), body(1, 0, true, inside(1))];
        let g = Geometry::new(surfaces, regions, Vec::new());
        let expected = SPHERE_VOL_FACTOR * 125.0 * 5.0; // ρ=5
        let m = g.estimate_mass_raytrace(DVec3::ZERO, 40_000, &dens);
        let rel = (m.mass_g - expected).abs() / expected;
        // Deterministic Fibonacci-ray quadrature: measured 4.4e-4 (2026-11-28).
        assert!(
            rel < 0.005,
            "off-center ray mass {} vs {expected} (rel {rel})",
            m.mass_g
        );
    }

    #[test]
    fn raytrace_mass_multi_body_scene_matches_sum() {
        let (g, expected) = multi_body_scene();
        let m = g.estimate_mass_raytrace(DVec3::ZERO, 60_000, &dens);
        let rel = (m.mass_g - expected).abs() / expected;
        // Deterministic quadrature: measured 8e-6 (2026-11-28).
        assert!(
            rel < 0.005,
            "multi-body ray mass {} vs {expected} (rel {rel})",
            m.mass_g
        );
        // The volumetric method must agree on the same scene.
        let v = g.estimate_mass_volumetric(&dens, 2_000_000, &[]);
        let relv = (v.total_mass_g - expected).abs() / expected;
        println!("rays {rel:.1e}, volume points {relv:.1e}");
        // The bodies take 0.1 / 0.4 / 0.3% of the 40 cm container's points:
        // binomial-equivalent σ 0.9% of the mass, band 4σ.
        assert!(
            relv < 0.036,
            "multi-body volumetric {} vs {expected} (rel {relv})",
            v.total_mass_g
        );
        assert!(
            v.overlaps.is_empty(),
            "disjoint bodies: no overlaps, got {:?}",
            v.overlaps
        );
    }

    #[test]
    fn raytrace_mass_counts_occluded_body() {
        // Two equal boxes colinear along +x from O: the far one lies entirely in
        // the near one's shadow. A ray walk that stops at the first escape to the
        // container would miss it; the full traversal must count both.
        let surfaces = vec![
            Surface::Rpp {
                xmin: 8.0,
                xmax: 12.0,
                ymin: -2.0,
                ymax: 2.0,
                zmin: -2.0,
                zmax: 2.0,
            },
            Surface::Rpp {
                xmin: 18.0,
                xmax: 22.0,
                ymin: -2.0,
                ymax: 2.0,
                zmin: -2.0,
                zmax: 2.0,
            },
            container_rpp(40.0),
        ];
        let regions = vec![
            body(0, 4, false, inside(0)),
            body(1, 4, false, inside(1)),
            body(2, 0, true, inside(2)),
        ];
        let g = Geometry::new(surfaces, regions, Vec::new());
        let one = 64.0 * 3.0;
        let expected = 2.0 * one;
        let m = g.estimate_mass_raytrace(DVec3::ZERO, 60_000, &dens);
        let rel = (m.mass_g - expected).abs() / expected;
        // Deterministic quadrature: measured 9e-5 (2026-11-28).
        assert!(
            rel < 0.005,
            "occluded ray mass {} vs {expected} (rel {rel})",
            m.mass_g
        );
        // Guard against a regression to the "stops at first body" behavior, which
        // would land near a single box's mass.
        assert!(
            m.mass_g > 1.5 * one,
            "occluded far body not counted: {} ≈ one box {one}",
            m.mass_g
        );
    }

    #[test]
    fn raytrace_mass_converges_with_ray_count() {
        let (g, expected) = multi_body_scene();
        let err = |n: usize| {
            (g.estimate_mass_raytrace(DVec3::ZERO, n, &dens).mass_g - expected).abs() / expected
        };
        let coarse = err(500);
        let fine = err(40_000);
        assert!(
            fine < coarse,
            "error must shrink with rays: {fine} !< {coarse}"
        );
        // Deterministic quadrature: measured 1.7e-4 at 40k rays (2026-11-28).
        assert!(fine < 0.002, "fine ray mass off by {fine} (> 0.2%)");
    }

    #[test]
    fn imported_mesh_mass_matches_raytrace() {
        // A "STEP-imported" mesh box: exact signed-volume mass and the raytrace
        // mass must converge to the same value.
        let mesh = box_mesh(DVec3::new(5.0, -2.0, -3.0), DVec3::new(9.0, 2.0, 3.0)); // 4×4×6 = 96
        let import_vol = mesh.signed_volume().abs();
        assert!(
            (import_vol - 96.0).abs() < 1e-9,
            "signed volume {import_vol} vs 96"
        );
        let rho = 2.5;
        let import_mass = import_vol * rho;

        let surfaces = vec![Surface::Mesh(Arc::new(mesh)), container_rpp(40.0)];
        let regions = vec![body(0, 1, false, inside(0)), body(1, 0, true, inside(1))];
        let g = Geometry::new(surfaces, regions, Vec::new());
        let density = |m: usize| if m == 1 { rho } else { 0.0 };

        let coarse = g.estimate_mass_raytrace(DVec3::ZERO, 800, &density).mass_g;
        let fine = g
            .estimate_mass_raytrace(DVec3::ZERO, 50_000, &density)
            .mass_g;
        assert!(
            (fine - import_mass).abs() < (coarse - import_mass).abs() + 1e-9,
            "ray mass should converge toward the import mass: fine {fine}, coarse {coarse}, import {import_mass}"
        );
        let rel = (fine - import_mass).abs() / import_mass;
        // Deterministic quadrature: measured 4e-6 (2026-11-28).
        assert!(
            rel < 0.005,
            "imported vs ray mass disagree: {fine} vs {import_mass} (rel {rel})"
        );
    }

    // ── region_volume ────────────────────────────────────────────────────────

    /// A sphere fills π/6 ≈ 52% of its own AABB, so a region-local estimate
    /// converges fast and its reported rel_err must bound the real error.
    #[test]
    fn region_volume_matches_the_analytic_sphere() {
        let r = 3.0;
        let surfaces = vec![Surface::So(r), container_rpp(50.0)];
        let regions = vec![body(0, 1, false, inside(0)), body(1, 0, true, inside(1))];
        let g = Geometry::new(surfaces, regions, Vec::new());

        let exact = 4.0 / 3.0 * std::f64::consts::PI * r * r * r;
        let v = g.region_volume(0, 200_000).expect("bounded region");
        let rel = (v.volume_cm3 - exact).abs() / exact;
        assert!(rel < 0.01, "volume {} vs {exact} (rel {rel})", v.volume_cm3);
        assert!(
            rel < 5.0 * v.rel_err,
            "reported rel_err {} does not bound the real error {rel}",
            v.rel_err
        );
        assert!(v.hits > 0 && v.hits < v.samples);
    }

    /// The whole point of sampling the region's own AABB: a small cell inside a
    /// large model must not lose accuracy as the model grows. The model-wide
    /// estimator would put ~1 sample in 10^5 here.
    #[test]
    fn region_volume_is_independent_of_model_extent() {
        let r = 0.5;
        let exact = 4.0 / 3.0 * std::f64::consts::PI * r * r * r;
        for half in [5.0, 500.0] {
            let surfaces = vec![Surface::So(r), container_rpp(half)];
            let regions = vec![body(0, 1, false, inside(0)), body(1, 0, true, inside(1))];
            let g = Geometry::new(surfaces, regions, Vec::new());
            let v = g.region_volume(0, 100_000).expect("bounded region");
            let rel = (v.volume_cm3 - exact).abs() / exact;
            assert!(
                rel < 0.02,
                "half={half}: volume {} vs {exact}",
                v.volume_cm3
            );
        }
    }

    /// Overlap resolves to the lowest region id, matching `which_region`, so a
    /// shell around a detector reports only the shell's own volume.
    #[test]
    fn region_volume_excludes_volume_owned_by_a_lower_id() {
        // Region 0: inner sphere r=1. Region 1: sphere r=2 (which geometrically
        // contains region 0). Region 1 must report the SHELL, not the ball.
        let surfaces = vec![Surface::So(1.0), Surface::So(2.0), container_rpp(50.0)];
        let regions = vec![
            body(0, 1, false, inside(0)),
            body(1, 2, false, inside(1)),
            body(2, 0, true, inside(2)),
        ];
        let g = Geometry::new(surfaces, regions, Vec::new());

        let ball = 4.0 / 3.0 * std::f64::consts::PI;
        let shell = 4.0 / 3.0 * std::f64::consts::PI * 8.0 - ball;

        // Halton, deterministic. Binomial-equivalent σ at 200k points is 0.21%
        // (ball) / 0.24% (shell); measured 2.7e-4 / 2.8e-4 (2026-11-28). 1% ≈ 4σ.
        let v0 = g.region_volume(0, 200_000).expect("region 0");
        assert!(
            (v0.volume_cm3 - ball).abs() / ball < 0.01,
            "inner {}",
            v0.volume_cm3
        );

        let v1 = g.region_volume(1, 200_000).expect("region 1");
        assert!(
            (v1.volume_cm3 - shell).abs() / shell < 0.01,
            "outer reported {} but the shell is {shell} (did it double-count the inner ball?)",
            v1.volume_cm3
        );
    }

    /// The reading the mc3d detector setup refuses to normalize against.
    ///
    /// A detector cell emitted AFTER the shape enclosing it loses the
    /// first-match containment test everywhere, so it owns no points at all.
    /// That must come back as a measured zero (0 of N samples), not as a small
    /// volume or a `None` that a caller might paper over with a placeholder.
    #[test]
    fn region_volume_is_zero_for_a_region_a_lower_id_shadows_completely() {
        // Region 0: the r=0.4 shield ball. Region 1: the r=0.1 detector inside
        // it, with no exclusion between them — the deck that scored 0.0 dose.
        let surfaces = vec![Surface::So(0.4), Surface::So(0.1), container_rpp(50.0)];
        let regions = vec![
            body(0, 1, false, inside(0)),
            body(1, 2, false, inside(1)),
            body(2, 0, true, inside(2)),
        ];
        let g = Geometry::new(surfaces, regions, Vec::new());

        let v = g
            .region_volume(1, 200_000)
            .expect("the detector AABB is finite");
        assert_eq!(v.hits, 0, "the shadowed detector must own no sample points");
        assert_eq!(v.volume_cm3, 0.0, "reported volume {}", v.volume_cm3);

        // And with the exclusion the deck emitter now writes, it measures up.
        let cut = vec![
            Region {
                id: 0,
                name: "shield".into(),
                material_id: 1,
                density: None,
                importance: 1.0,
                is_void: false,
                is_world: false,
                tree: RegionNode::Intersection(vec![
                    inside(0),
                    RegionNode::Complement(Box::new(inside(1))),
                ]),
            },
            body(1, 2, false, inside(1)),
            body(2, 0, true, inside(2)),
        ];
        let g = Geometry::new(
            vec![Surface::So(0.4), Surface::So(0.1), container_rpp(50.0)],
            cut,
            Vec::new(),
        );
        let exact = 4.0 / 3.0 * std::f64::consts::PI * 0.1 * 0.1 * 0.1;
        let v = g
            .region_volume(1, 200_000)
            .expect("the detector AABB is finite");
        assert!(
            // Binomial-equivalent σ 0.21%; measured 2.7e-4 (2026-11-28).
            (v.volume_cm3 - exact).abs() / exact < 0.01,
            "cut out of the shield the detector measures {}, not {exact}",
            v.volume_cm3
        );
    }

    #[test]
    fn region_volume_is_deterministic_and_declines_unbounded_regions() {
        let surfaces = vec![Surface::So(2.0), container_rpp(20.0)];
        let regions = vec![
            body(0, 1, false, inside(0)),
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
        ];
        let g = Geometry::new(surfaces, regions, Vec::new());

        assert_eq!(g.region_volume(0, 10_000), g.region_volume(0, 10_000));
        // The world cell is the outside of a sphere — no finite AABB.
        assert!(g.region_volume(1, 10_000).is_none());
        assert!(g.region_volume(99, 10_000).is_none());
    }
}
