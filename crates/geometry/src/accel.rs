//! Global acceleration structure (TLAS) over region AABBs.
//!
//! `Geometry::which_region` and `Geometry::distance_to_boundary` were
//! brute-force over every region/surface — O(regions × surfaces) per tracking
//! step, fatal for imported spacecraft assemblies. This BVH over conservative
//! region bounds prunes both:
//!
//! - point queries visit only regions whose AABB contains the point;
//! - ray queries gather only the surfaces referenced by regions whose AABB
//!   the ray passes through (the region assignment can only change inside
//!   some region's AABB, so its boundary surfaces are the only candidates).
//!
//! Regions without a finite AABB (world, bare complements/positive
//! halfspaces) are kept in an always-checked list, so results are *exactly*
//! those of the linear scans — verified by the equivalence fuzz tests.
//! Mesh solids keep their own triangle BVH (`TriMesh`); this structure is the
//! top level of that two-level scheme.

use glam::DVec3;
use smallvec::SmallVec;

use crate::region::RegionNode;
use crate::Geometry;

/// Absolute inflation applied to region boxes so EPSILON-nudged boundary
/// points (1e-10 in the tracking loop) never fall just outside a box.
const INFLATE: f64 = 1e-9;

const LEAF_SIZE: usize = 4;

#[derive(Debug, Clone, Copy)]
struct Node {
    min: DVec3,
    max: DVec3,
    /// Leaf: `start..start+count` into `order`. Internal: `count == 0`.
    start: u32,
    count: u32,
    left: u32,
    right: u32,
}

/// A BVH over labelled AABBs. Used twice: once over region bounds, once over
/// surface bounds.
#[derive(Debug, Clone, Default)]
pub(crate) struct Bvh {
    nodes: Vec<Node>,
    /// Payload ids ordered by BVH leaves.
    order: Vec<u32>,
}

#[derive(Debug, Clone, Default)]
pub(crate) struct Accel {
    /// BVH over region AABBs.
    pub(crate) regions: Bvh,
    /// BVH over *surface* AABBs.
    ///
    /// Regions alone are not enough: an assembly's vacuum region complements
    /// every part, so its surface list covers all N of them and any
    /// query from inside it dragged the whole model back in — candidate
    /// collection measured 94 ns at 1 part and 4825 ns at 216
    /// (`crates/geometry/tests/mesh_query_cost.rs`). A ray can only cross a
    /// surface whose AABB it hits, so indexing surfaces directly prunes that
    /// to the ones actually reachable.
    pub(crate) surfaces: Bvh,
    /// Surface ids with no finite AABB (planes, infinite cylinders), ascending
    /// — always candidates, exactly like `unbounded` regions.
    pub(crate) unbounded_surfaces: Vec<u32>,
    /// Region ids with no finite AABB, ascending — always candidates.
    pub(crate) unbounded: Vec<u32>,
    /// Precedence-aware residual tree per region, for regions of the form
    /// `positive-terms ∩ #cell_a ∩ #cell_b ∩ …` where every complemented cell
    /// is a lower-id region (an assembly's "interior void" excludes every
    /// part this way). `which_region` scans ids ascending, so when it reaches
    /// such a region every complemented cell is already proven non-containing
    /// — evaluating the residual alone is exact and skips a containment
    /// cascade over the whole assembly.
    pub(crate) region_residual: Vec<Option<RegionNode>>,
}

fn collect_surfaces(node: &RegionNode, out: &mut Vec<u32>) {
    match node {
        RegionNode::Halfspace { surface_id, .. } => out.push(*surface_id as u32),
        RegionNode::Intersection(children) | RegionNode::Union(children) => {
            for c in children {
                collect_surfaces(c, out);
            }
        }
        RegionNode::Complement(child) => collect_surfaces(child, out),
    }
}

/// Structural equality of two region trees (RegionNode has no PartialEq to
/// keep serde derives lean; the accel only needs it at build time).
fn trees_equal(a: &RegionNode, b: &RegionNode) -> bool {
    match (a, b) {
        (
            RegionNode::Halfspace {
                surface_id: sa,
                sense: na,
            },
            RegionNode::Halfspace {
                surface_id: sb,
                sense: nb,
            },
        ) => sa == sb && na == nb,
        (RegionNode::Intersection(ca), RegionNode::Intersection(cb))
        | (RegionNode::Union(ca), RegionNode::Union(cb)) => {
            ca.len() == cb.len() && ca.iter().zip(cb).all(|(x, y)| trees_equal(x, y))
        }
        (RegionNode::Complement(ca), RegionNode::Complement(cb)) => trees_equal(ca, cb),
        _ => false,
    }
}

/// Residual of `region r`'s top-level intersection after dropping complement
/// terms that are exactly some lower-id region's tree. `None` when nothing
/// was dropped (evaluate the full tree as before).
fn residual_tree(regions: &[crate::region::Region], r: usize) -> Option<RegionNode> {
    let RegionNode::Intersection(children) = &regions[r].tree else {
        return None;
    };
    let mut residual: Vec<RegionNode> = Vec::new();
    let mut dropped = 0usize;
    for child in children {
        if let RegionNode::Complement(inner) = child {
            if regions[..r].iter().any(|j| trees_equal(&j.tree, inner)) {
                dropped += 1;
                continue;
            }
        }
        residual.push(child.clone());
    }
    (dropped > 0).then_some(RegionNode::Intersection(residual))
}

impl Bvh {
    /// Build over `(id, min, max)` triples.
    fn build(boxes: &[(u32, DVec3, DVec3)]) -> Bvh {
        let mut bvh = Bvh {
            nodes: Vec::new(),
            order: boxes.iter().map(|(id, _, _)| *id).collect(),
        };
        if !boxes.is_empty() {
            let mut order: Vec<u32> = (0..boxes.len() as u32).collect();
            bvh.build_node(&mut order, 0, boxes.len(), boxes);
            bvh.order = order.iter().map(|&i| boxes[i as usize].0).collect();
        }
        bvh
    }
}

impl Accel {
    pub(crate) fn build(geometry: &Geometry) -> Accel {
        // Per-region surface lists are only needed to work out which surfaces are
        // referenced at all; queries go through the surface BVH, so this is scratch
        // rather than stored state.
        let mut region_surfaces = Vec::with_capacity(geometry.regions.len());
        for region in &geometry.regions {
            let mut ids = Vec::new();
            collect_surfaces(&region.tree, &mut ids);
            ids.sort_unstable();
            ids.dedup();
            region_surfaces.push(ids);
        }
        let region_residual: Vec<Option<RegionNode>> = (0..geometry.regions.len())
            .map(|r| residual_tree(&geometry.regions, r))
            .collect();

        let mut boxes: Vec<(u32, DVec3, DVec3)> = Vec::new();
        let mut unbounded = Vec::new();
        for id in 0..geometry.regions.len() {
            let finite = geometry.region_aabb(id).filter(|a| {
                a.is_valid() && a.min.iter().chain(a.max.iter()).all(|v| v.is_finite())
            });
            match finite {
                Some(a) => boxes.push((
                    id as u32,
                    DVec3::from_array(a.min) - INFLATE,
                    DVec3::from_array(a.max) + INFLATE,
                )),
                None => unbounded.push(id as u32),
            }
        }

        // Surface-level bounds. The negative-sense halfspace box of a closed
        // surface is that surface's own extent; anything unbounded there
        // (planes, infinite cylinders) joins the always-checked list.
        //
        // Only surfaces some region's tree actually references are indexed. A
        // surface no region mentions can never change the region assignment, so
        // a crossing of it is always rejected by the probe — and index 0 is a
        // placeholder that exists purely so `surfaces[id]` is a direct lookup,
        // so leaving it in put a guaranteed-useless candidate in every query.
        let mut referenced = vec![false; geometry.surfaces.len()];
        for ids in &region_surfaces {
            for &sid in ids {
                if let Some(slot) = referenced.get_mut(sid as usize) {
                    *slot = true;
                }
            }
        }
        let mut surface_boxes: Vec<(u32, DVec3, DVec3)> = Vec::new();
        let mut unbounded_surfaces = Vec::new();
        for (sid, surface) in geometry.surfaces.iter().enumerate() {
            if !referenced[sid] {
                continue;
            }
            let a = crate::bounds::halfspace_aabb(surface, crate::region::Sense::Negative);
            if a.is_valid() && a.min.iter().chain(a.max.iter()).all(|v| v.is_finite()) {
                surface_boxes.push((
                    sid as u32,
                    DVec3::from_array(a.min) - INFLATE,
                    DVec3::from_array(a.max) + INFLATE,
                ));
            } else {
                unbounded_surfaces.push(sid as u32);
            }
        }

        Accel {
            regions: Bvh::build(&boxes),
            surfaces: Bvh::build(&surface_boxes),
            unbounded_surfaces,
            unbounded,
            region_residual,
        }
    }
}

impl Bvh {
    fn bounds_of(
        order: &[u32],
        start: usize,
        end: usize,
        boxes: &[(u32, DVec3, DVec3)],
    ) -> (DVec3, DVec3) {
        let mut lo = DVec3::splat(f64::INFINITY);
        let mut hi = DVec3::splat(f64::NEG_INFINITY);
        for &i in &order[start..end] {
            lo = lo.min(boxes[i as usize].1);
            hi = hi.max(boxes[i as usize].2);
        }
        (lo, hi)
    }

    fn build_node(
        &mut self,
        order: &mut [u32],
        start: usize,
        end: usize,
        boxes: &[(u32, DVec3, DVec3)],
    ) -> u32 {
        let (lo, hi) = Self::bounds_of(order, start, end, boxes);
        let id = self.nodes.len() as u32;
        self.nodes.push(Node {
            min: lo,
            max: hi,
            start: start as u32,
            count: (end - start) as u32,
            left: 0,
            right: 0,
        });
        if end - start <= LEAF_SIZE {
            return id;
        }
        // Median split along the widest axis of box centres.
        let centre = |i: u32| (boxes[i as usize].1 + boxes[i as usize].2) * 0.5;
        let mut clo = DVec3::splat(f64::INFINITY);
        let mut chi = DVec3::splat(f64::NEG_INFINITY);
        for &i in &order[start..end] {
            clo = clo.min(centre(i));
            chi = chi.max(centre(i));
        }
        let extent = chi - clo;
        let axis = if extent.x >= extent.y && extent.x >= extent.z {
            0
        } else if extent.y >= extent.z {
            1
        } else {
            2
        };
        if extent[axis] <= 0.0 {
            return id; // coincident centres: stay a leaf
        }
        let mid = (start + end) / 2;
        order[start..end].select_nth_unstable_by(mid - start, |&a, &b| {
            centre(a)[axis]
                .partial_cmp(&centre(b)[axis])
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        let left = self.build_node(order, start, mid, boxes);
        let right = self.build_node(order, mid, end, boxes);
        let node = &mut self.nodes[id as usize];
        node.count = 0;
        node.left = left;
        node.right = right;
        id
    }

    /// Region ids whose (inflated) AABB contains `p`, appended to `out`.
    pub(crate) fn point_candidates<A: smallvec::Array<Item = u32>>(
        &self,
        p: DVec3,
        out: &mut SmallVec<A>,
    ) {
        if self.nodes.is_empty() {
            return;
        }
        let mut stack: SmallVec<[u32; 32]> = SmallVec::new();
        stack.push(0);
        while let Some(id) = stack.pop() {
            let n = &self.nodes[id as usize];
            if p.cmplt(n.min).any() || p.cmpgt(n.max).any() {
                continue;
            }
            if n.count > 0 {
                for i in n.start..n.start + n.count {
                    out.push(self.order[i as usize]);
                }
            } else {
                stack.push(n.left);
                stack.push(n.right);
            }
        }
    }

    /// Squared distance from `p` to a box (0 when inside). A lower bound on the
    /// squared distance to anything the box contains, so it is sound to prune
    /// with — and squared, so the traversal costs no square roots.
    fn box_distance_sq(p: DVec3, min: DVec3, max: DVec3) -> f64 {
        ((min - p).max(p - max).max(DVec3::ZERO)).length_squared()
    }

    /// Visit payloads nearest-box-first, letting the visitor shrink `best` and
    /// pruning subtrees that cannot beat it. Used for closest-surface queries,
    /// where a linear scan is the wrong shape.
    pub(crate) fn nearest_first<F>(&self, p: DVec3, best: &mut f64, visit: &mut F)
    where
        F: FnMut(u32, &mut f64),
    {
        if self.nodes.is_empty() {
            return;
        }
        let root = &self.nodes[0];
        let mut stack: SmallVec<[(u32, f64); 32]> = SmallVec::new();
        stack.push((0, Self::box_distance_sq(p, root.min, root.max)));
        while let Some((id, d2)) = stack.pop() {
            if !(d2 < *best * *best) {
                continue;
            }
            let n = &self.nodes[id as usize];
            if n.count > 0 {
                for i in n.start..n.start + n.count {
                    visit(self.order[i as usize], best);
                    if *best <= 0.0 {
                        return;
                    }
                }
            } else {
                let l = &self.nodes[n.left as usize];
                let r = &self.nodes[n.right as usize];
                let dl = Self::box_distance_sq(p, l.min, l.max);
                let dr = Self::box_distance_sq(p, r.min, r.max);
                // Farther child pushed first so the nearer one pops first and
                // tightens `best` before its sibling is considered.
                if dl <= dr {
                    stack.push((n.right, dr));
                    stack.push((n.left, dl));
                } else {
                    stack.push((n.left, dl));
                    stack.push((n.right, dr));
                }
            }
        }
    }

    /// Region ids whose AABB the ray `origin + t·dir` (t ≥ 0) intersects.
    pub(crate) fn ray_candidates<A: smallvec::Array<Item = u32>>(
        &self,
        origin: DVec3,
        dir: DVec3,
        out: &mut SmallVec<A>,
    ) {
        if self.nodes.is_empty() {
            return;
        }
        let inv = DVec3::new(1.0 / dir.x, 1.0 / dir.y, 1.0 / dir.z);
        let mut stack: SmallVec<[u32; 32]> = SmallVec::new();
        stack.push(0);
        while let Some(id) = stack.pop() {
            let n = &self.nodes[id as usize];
            let t0 = (n.min - origin) * inv;
            let t1 = (n.max - origin) * inv;
            let tmin = t0.min(t1);
            let tmax = t0.max(t1);
            let enter = tmin.x.max(tmin.y).max(tmin.z);
            let exit = tmax.x.min(tmax.y).min(tmax.z);
            if exit < enter.max(0.0) {
                continue;
            }
            if n.count > 0 {
                for i in n.start..n.start + n.count {
                    out.push(self.order[i as usize]);
                }
            } else {
                stack.push(n.left);
                stack.push(n.right);
            }
        }
    }
}
