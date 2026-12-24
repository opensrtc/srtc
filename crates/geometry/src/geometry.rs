//! The assembled geometry: surfaces, regions, and detector descriptors, plus
//! point-location and ray-tracking queries.

use std::sync::OnceLock;

use glam::DVec3;
use serde::{Deserialize, Serialize};
use smallvec::SmallVec;

use crate::accel::Accel;
use crate::detector::{Detector, DetectorKind};
use crate::region::Region;
use crate::surface::Surface;
use crate::EPSILON;

/// A complete CSG geometry.
///
/// `surfaces` is indexed by surface id (the MCNP surface number; index 0 is a
/// placeholder so that `surfaces[id]` is a direct lookup). `regions` is indexed
/// by 0-based region id.
///
/// Point/ray queries run through a lazily built TLAS over region AABBs
/// ([`crate::accel`]). It is built on first query; **after mutating
/// `surfaces`/`regions`, call [`Geometry::invalidate_accel`]** (the in-crate
/// mutators do).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Geometry {
    pub surfaces: Vec<Surface>,
    pub regions: Vec<Region>,
    pub detectors: Vec<Detector>,
    #[serde(skip)]
    accel: OnceLock<Accel>,
}

/// Result of a ray cast to the next region boundary.
#[derive(Debug, Clone, Copy)]
pub struct BoundaryHit {
    /// Distance along the (unit) direction to the crossing, cm; `INFINITY`
    /// on a miss.
    pub distance: f64,
    /// Surface crossed (index into `Geometry::surfaces`).
    pub surface_id: Option<usize>,
    /// Region just beyond the crossing (probed at `distance + EPSILON`);
    /// `None` for region-less space.
    pub next_region_id: Option<usize>,
    /// Unit outward normal of that surface at the hit point (its own `f > 0`
    /// side, not necessarily the side the ray exits to).
    pub surface_normal: DVec3,
}

/// Cost-breakdown counters for `distance_to_boundary` (diagnostic; relaxed).
pub static WALK_CAND_NS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static WALK_SEED_NS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static WALK_PROBE_NS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static WALK_PROBES: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// Whether the `WALK_*` / `GEOM_STATS_*` counters are being collected
/// (`SRTC_GEOM_STATS` set), read once per process. Off, a boundary query takes
/// no clock readings and touches no shared atomics: the three `Instant` pairs
/// here plus the two in the tracker were ~8% of a two-sphere forward run, and
/// the atomics are one cache line shared by every worker thread.
#[inline]
pub fn walk_stats_enabled() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("SRTC_GEOM_STATS").is_some())
}

impl BoundaryHit {
    /// No surface ahead (infinite distance). Public so steppers can synthesize
    /// a guaranteed-miss when a safety bound proves no boundary is reachable.
    pub fn miss() -> Self {
        Self {
            distance: f64::INFINITY,
            surface_id: None,
            next_region_id: None,
            surface_normal: DVec3::ZERO,
        }
    }
}

impl Geometry {
    pub fn new(surfaces: Vec<Surface>, regions: Vec<Region>, detectors: Vec<Detector>) -> Self {
        Self {
            surfaces,
            regions,
            detectors,
            accel: OnceLock::new(),
        }
    }

    fn accel(&self) -> &Accel {
        self.accel.get_or_init(|| Accel::build(self))
    }

    /// Drop the acceleration structure; it rebuilds on the next query. Must be
    /// called after mutating `surfaces` or `regions`.
    pub fn invalidate_accel(&mut self) {
        self.accel = OnceLock::new();
    }

    /// Index of the region containing `p`, if any. (Overlapping regions
    /// resolve to the lowest region id, matching the historical linear scan.)
    pub fn which_region(&self, p: DVec3) -> Option<usize> {
        let accel = self.accel();
        let mut candidates: SmallVec<[u32; 16]> = SmallVec::new();
        accel.regions.point_candidates(p, &mut candidates);
        candidates.extend_from_slice(&accel.unbounded);
        candidates.sort_unstable();
        candidates
            .iter()
            .find(|&&id| {
                // Ascending scan ⇒ every lower-id region is already proven
                // non-containing (tested candidate, or AABB-excluded), so a
                // region whose tree is `residual ∩ #lower-cells` needs only
                // its residual — this is what makes an assembly's interior
                // void (which complements EVERY part) O(1) to test instead of
                // a containment cascade over the whole model.
                match &accel.region_residual[id as usize] {
                    Some(residual) => residual.contains(p, &self.surfaces),
                    None => self.regions[id as usize].tree.contains(p, &self.surfaces),
                }
            })
            .map(|&id| id as usize)
    }

    /// The region a flight from `p` along `dir` is in once it is clear of the
    /// surface tolerance: `which_region(p + 2·EPSILON·dir)`.
    ///
    /// A tracker calls this after stepping onto the far side of a boundary, to
    /// confirm the region [`Self::distance_to_boundary`] reported is one the
    /// particle will still be in a tolerance later. It is not when the chord
    /// through that region is shorter than `EPSILON` — a near-tangent clip of
    /// a small sphere, or a direction change applied at the crossing. The exit
    /// root then lies inside the `t > EPSILON` filter every surface applies to
    /// its own intersections, so the next boundary search never sees it, and a
    /// particle carrying the clipped region's label flies on through whatever
    /// lies beyond as if it were that region. Measured: an adjoint electron
    /// labelled "central void" crossed 2 mm of tungsten without slowing, one
    /// history in 30 000, each worth 10⁴× the rest of the tally.
    pub fn region_ahead(&self, p: DVec3, dir: DVec3) -> Option<usize> {
        self.which_region(p + dir * (2.0 * EPSILON))
    }

    /// Reference implementation of [`Self::which_region`] (linear scan), kept
    /// for the equivalence tests.
    #[doc(hidden)]
    pub fn which_region_linear(&self, p: DVec3) -> Option<usize> {
        self.regions
            .iter()
            .position(|region| region.tree.contains(p, &self.surfaces))
    }

    /// Conservative "safety" radius about `p`: no surface — and therefore no
    /// region boundary — lies within this distance in ANY direction. Monte
    /// Carlo steppers use it to skip boundary searches for physics-capped
    /// substeps deep inside a region (Geant4's safety). Mesh surfaces answer
    /// via a BVH closest-point query (AABB-pruned against the running best);
    /// surface types without a cheap bound contribute 0, disabling the
    /// optimization near them only.
    pub fn safety_distance(&self, p: DVec3) -> f64 {
        // This is the dominant geometry cost on CAD scenes — measured at 38.6 us
        // per call over 512 parts against 5.7 us for `distance_to_boundary` —
        // because the scan below touches every surface, with only meshes
        // getting an AABB reject.
        //
        // Small scenes keep that scan: measured, the BVH costs more than it
        // saves below ~128 surfaces (at 8 surfaces 4.5 -> 6.0 us, at 64
        // 10.6 -> 13.3 us) because a tight loop with an AABB reject is hard to
        // beat when there is nothing to prune. It pays from a few hundred
        // surfaces up, which is where imported assemblies live: 512 parts goes
        // 38.6 -> 13.2 us.
        const BVH_MIN_SURFACES: usize = 128;
        if self.surfaces.len() < BVH_MIN_SURFACES {
            let mut best = f64::INFINITY;
            for surface in &self.surfaces {
                if best <= 0.0 {
                    return 0.0;
                }
                if let Surface::Mesh(m) = surface {
                    let (lo, hi) = m.aabb();
                    let outside = (lo - p).max(p - hi).max(DVec3::ZERO);
                    if outside.length_squared() >= best * best {
                        continue;
                    }
                }
                best = best.min(surface.safety_distance_within(p, best));
            }
            return best.max(0.0);
        }

        // Only surfaces some region references are indexed, which is what makes
        // this a *boundary* safety radius: a surface no region mentions cannot
        // bound a region, so it cannot be the boundary this distance protects.
        let accel = self.accel();
        let mut best = f64::INFINITY;
        // No box to prune with, so these are always evaluated.
        for &sid in &accel.unbounded_surfaces {
            best = best.min(self.surfaces[sid as usize].safety_distance(p));
            if best <= 0.0 {
                return 0.0;
            }
        }
        accel
            .surfaces
            .nearest_first(p, &mut best, &mut |sid, best| {
                let d = self.surfaces[sid as usize].safety_distance_within(p, *best);
                if d < *best {
                    *best = d;
                }
            });
        best.max(0.0)
    }

    /// Cast from `origin` along (unit) `dir` to the next boundary that changes
    /// the containing region away from `current_region`. A crossing that leaves
    /// the region unchanged (an internal surface of a union) is skipped.
    pub fn distance_to_boundary(
        &self,
        origin: DVec3,
        dir: DVec3,
        current_region: usize,
    ) -> BoundaryHit {
        // The region assignment can only change at a boundary surface of the
        // current region (leaving it) or of a region whose AABB the ray
        // passes through (entering it) — so those surfaces are the only
        // intersection candidates.
        let tc0 = walk_stats_enabled().then(std::time::Instant::now);
        let accel = self.accel();
        // Candidates come from the *surface* BVH, not from the union of the
        // candidate regions' surface lists. Both are sound — a ray can only
        // cross a surface whose AABB it enters — but the region-union form is
        // badly over-broad on assemblies: the vacuum region complements every
        // part, so its surface list covers all N of them and any
        // query from inside it pulled the whole model back in regardless of
        // what the region BVH had just pruned. Measured on a fixed 55 296
        // triangle budget, candidate collection went 94 ns at 1 part to
        // 4825 ns at 216 (`crates/geometry/tests/mesh_query_cost.rs`).
        let mut surface_ids: SmallVec<[u32; 32]> = SmallVec::new();
        accel.surfaces.ray_candidates(origin, dir, &mut surface_ids);
        surface_ids.extend_from_slice(&accel.unbounded_surfaces);
        surface_ids.sort_unstable();
        surface_ids.dedup();
        if let Some(t0) = tc0 {
            WALK_CAND_NS.fetch_add(
                t0.elapsed().as_nanos() as u64,
                std::sync::atomic::Ordering::Relaxed,
            );
        }

        self.walk_crossings(origin, dir, &surface_ids, |region_after| {
            region_after != Some(current_region)
        })
    }

    /// Nearest-first crossing walk shared by `distance_to_boundary` and
    /// `distance_to_entry`: yield the first candidate crossing whose behind-
    /// the-surface probe satisfies `accept`.
    ///
    /// The expensive parts on CAD scenes are (a) enumerating every triangle
    /// crossing of every candidate mesh and (b) the `which_region` probe per
    /// crossing. So: seed one FIRST hit per surface (ordered early-out BVH
    /// query, bounded by the running best so far surfaces prune cheaply),
    /// probe in ascending order, and only on a probe failure lazily re-seed
    /// the bound-pruned surfaces and expand the failed surface's remaining
    /// crossings. Same distance and next region as the exhaustive sort — the
    /// accel fuzz gates hold. On an exact tie in `t` between two surfaces
    /// (coincident faces) the one seeded first wins, so `surface_id` and the
    /// normal can differ from the linear scan, which keeps the lower id.
    fn walk_crossings(
        &self,
        origin: DVec3,
        dir: DVec3,
        surface_ids: &[u32],
        accept: impl Fn(Option<usize>) -> bool,
    ) -> BoundaryHit {
        use std::cmp::Reverse;
        use std::collections::BinaryHeap;
        let ts0 = walk_stats_enabled().then(std::time::Instant::now);

        // Positive finite f64s order identically to their IEEE bit patterns,
        // so (t.to_bits(), sid) reproduces the (total_cmp, sid) tie order.
        let key = |t: f64, sid: u32| Reverse((t.to_bits(), sid));
        let mut heap: BinaryHeap<Reverse<(u64, u32)>> = BinaryHeap::new();
        let mut pruned: SmallVec<[u32; 16]> = SmallVec::new();

        // Seed nearest-AABB-first so the running bound collapses after the
        // closest mesh: a complement-heavy region (an assembly's interior
        // void) lists every part surface, and seeding those in id order paid
        // an unbounded BVH descent per mesh. Surfaces whose AABB entry is
        // already past the bound skip their descent entirely (they go to
        // `pruned`, which the failure path re-seeds exactly).
        let inv = DVec3::new(1.0 / dir.x, 1.0 / dir.y, 1.0 / dir.z);
        let mut order: SmallVec<[(f64, u32); 32]> = SmallVec::new();
        for &sid in surface_ids {
            let entry = match &self.surfaces[sid as usize] {
                Surface::Mesh(m) => {
                    let (lo, hi) = m.aabb();
                    let t0 = (lo - origin) * inv;
                    let t1 = (hi - origin) * inv;
                    let tmin = t0.min(t1);
                    let tmax = t0.max(t1);
                    let enter = tmin.x.max(tmin.y).max(tmin.z).max(0.0);
                    let exit = tmax.x.min(tmax.y).min(tmax.z);
                    if exit < enter {
                        // The ray misses this surface entirely: zero roots, so
                        // it can never gate the first-crossing shortcut.
                        pruned.push(sid);
                        continue;
                    }
                    enter
                }
                _ => 0.0,
            };
            order.push((entry, sid));
        }
        order.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));

        let mut bound = f64::INFINITY;
        for &(entry, sid) in &order {
            if entry >= bound {
                pruned.push(sid);
                continue;
            }
            match self.surfaces[sid as usize].intersect_first(origin, dir, EPSILON, bound) {
                Some(t) => {
                    heap.push(key(t, sid));
                    bound = t;
                }
                None => pruned.push(sid),
            }
        }
        if let Some(t0) = ts0 {
            WALK_SEED_NS.fetch_add(
                t0.elapsed().as_nanos() as u64,
                std::sync::atomic::Ordering::Relaxed,
            );
        }

        let mut expanded: SmallVec<[u32; 8]> = SmallVec::new();
        let mut reseeded = false;
        while let Some(Reverse((bits, sid))) = heap.pop() {
            let t = f64::from_bits(bits);
            let p_after = origin + dir * (t + EPSILON);
            let tp0 = walk_stats_enabled().then(std::time::Instant::now);
            let region_after = self.which_region(p_after);
            if let Some(t0) = tp0 {
                WALK_PROBE_NS.fetch_add(
                    t0.elapsed().as_nanos() as u64,
                    std::sync::atomic::Ordering::Relaxed,
                );
            }
            if walk_stats_enabled() {
                WALK_PROBES.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            }
            if accept(region_after) {
                let hit_point = origin + dir * t;
                return BoundaryHit {
                    distance: t,
                    surface_id: Some(sid as usize),
                    next_region_id: region_after,
                    surface_normal: self.surfaces[sid as usize].normal(hit_point),
                };
            }
            // Probe failed: crossings beyond `t` are now in play. Surfaces
            // pruned by the seeding bound re-enter with their true first hit
            // (≥ the bound they were pruned under, so ordering is preserved),
            // and this surface's later crossings join the queue.
            if !reseeded {
                reseeded = true;
                for &p in &pruned {
                    if let Some(tp) = self.surfaces[p as usize].intersect_first(
                        origin,
                        dir,
                        EPSILON,
                        f64::INFINITY,
                    ) {
                        heap.push(key(tp, p));
                    }
                }
            }
            if !expanded.contains(&sid) {
                expanded.push(sid);
                for t_next in self.surfaces[sid as usize].intersect(origin, dir) {
                    if t_next > t {
                        heap.push(key(t_next, sid));
                    }
                }
            }
        }
        BoundaryHit::miss()
    }

    /// Nearest distance along `dir` at which the ray ENTERS any region, from a
    /// point that is currently outside all regions (region-less "ambient" space
    /// — decks without an explicit world cell). Miss when nothing lies ahead.
    pub fn distance_to_entry(&self, origin: DVec3, dir: DVec3) -> BoundaryHit {
        let accel = self.accel();
        // Surface-level candidates, as in `distance_to_boundary`.
        let mut surface_ids: SmallVec<[u32; 32]> = SmallVec::new();
        accel.surfaces.ray_candidates(origin, dir, &mut surface_ids);
        surface_ids.extend_from_slice(&accel.unbounded_surfaces);
        surface_ids.sort_unstable();
        surface_ids.dedup();

        // Nearest-first walk with early exit, mirroring `distance_to_boundary`.
        self.walk_crossings(origin, dir, &surface_ids, |region_after| {
            region_after.is_some()
        })
    }

    /// Reference implementation of [`Self::distance_to_boundary`] (full
    /// surface scan), kept for the equivalence tests.
    #[doc(hidden)]
    pub fn distance_to_boundary_linear(
        &self,
        origin: DVec3,
        dir: DVec3,
        current_region: usize,
    ) -> BoundaryHit {
        let mut best = BoundaryHit::miss();
        for (surface_id, surface) in self.surfaces.iter().enumerate() {
            for t in surface.intersect(origin, dir) {
                if t <= EPSILON || t >= best.distance {
                    continue;
                }
                let p_after = origin + dir * (t + EPSILON);
                let region_after = self.which_region_linear(p_after);
                if region_after != Some(current_region) {
                    let hit_point = origin + dir * t;
                    best = BoundaryHit {
                        distance: t,
                        surface_id: Some(surface_id),
                        next_region_id: region_after,
                        surface_normal: surface.normal(hit_point),
                    };
                }
            }
        }
        best
    }

    /// True if entering this region kills the particle (outside/world boundary).
    /// Void regions (`is_void`) are vacuum — particles stream through with Σ_t=0.
    pub fn is_kill_region(&self, region_id: usize) -> bool {
        self.regions[region_id].is_world
    }

    /// Detector ids whose surface coincides with `surface_id` (the surface just
    /// crossed). Called at every boundary crossing in the tracking loop.
    pub fn check_detector_crossings(
        &self,
        _origin: DVec3,
        _dir: DVec3,
        _distance: f64,
        surface_id: Option<usize>,
    ) -> Vec<usize> {
        let Some(sid) = surface_id else {
            return Vec::new();
        };
        self.detectors
            .iter()
            .filter_map(|d| match d.kind {
                DetectorKind::Surface { surface_id } if surface_id == sid => Some(d.id),
                _ => None,
            })
            .collect()
    }

    /// Detector ids of volumetric detectors whose region contains `p`.
    pub fn point_in_detector(&self, p: DVec3) -> Vec<usize> {
        let region = self.which_region(p);
        self.detectors
            .iter()
            .filter_map(|d| match d.kind {
                DetectorKind::Volume { region_id } if Some(region_id) == region => Some(d.id),
                _ => None,
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use crate::build_test_geometry;
    use glam::DVec3;

    #[test]
    fn point_membership() {
        let g = build_test_geometry();
        assert_eq!(g.which_region(DVec3::ZERO), Some(0));
        assert_eq!(g.which_region(DVec3::new(0.0, 0.0, 7.5)), Some(1));
        assert_eq!(g.which_region(DVec3::new(0.0, 0.0, 15.0)), Some(2));
        assert_eq!(g.which_region(DVec3::new(0.0, 0.0, 25.0)), Some(3));
    }

    /// A particle labelled with a region it leaves within the surface
    /// tolerance: the boundary search cannot see that exit (it is inside every
    /// surface's `t > EPSILON` filter) and reports the NEXT boundary instead,
    /// skipping the region in between. `region_ahead` is what tells a tracker
    /// the label is already stale.
    #[test]
    fn region_ahead_catches_a_sub_tolerance_exit() {
        let g = build_test_geometry();
        // 1e-12 cm inside the r = 5 sphere, heading straight out.
        let p = DVec3::new(5.0 - 1.0e-12, 0.0, 0.0);
        assert_eq!(g.which_region(p), Some(0));
        let hit = g.distance_to_boundary(p, DVec3::X, 0);
        assert!(
            (hit.distance - 5.0).abs() < 1.0e-6 && hit.next_region_id == Some(2),
            "the hazard this guards: the shell (region 1) is skipped — got {} → {:?}",
            hit.distance,
            hit.next_region_id
        );
        assert_eq!(g.region_ahead(p, DVec3::X), Some(1));
        // Well inside, it agrees with the label.
        assert_eq!(g.region_ahead(DVec3::new(1.0, 0.0, 0.0), DVec3::X), Some(0));
    }

    #[test]
    fn kill_regions() {
        let g = build_test_geometry();
        assert!(!g.is_kill_region(2)); // vacuum gap: stream, not kill
        assert!(g.is_kill_region(3)); // outside world
        assert!(!g.is_kill_region(0));
        assert!(!g.is_kill_region(1));
    }
}
