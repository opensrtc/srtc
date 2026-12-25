//! Watertight triangle-mesh solids with a BVH, usable as CSG surfaces.
//!
//! A [`TriMesh`] is a closed, outward-oriented triangle mesh (as produced by
//! `srtc-cad import`; vertices in the geometry's length unit, cm). It behaves
//! like any other implicit surface: ray intersections come from a median-split
//! BVH, and *inside* (`f < 0`) is decided by the mesh's [`Containment`] mode:
//!
//! - **Parity** (default, watertight meshes): count crossings of one fixed ray.
//!   A 32³ voxel grid answers most points in O(1); its non-boundary cells are
//!   labelled by exact parity casts, so they agree with parity exactly.
//! - **Winding** (parts the import flagged non-watertight): generalized winding
//!   number ≥ 0.5, from exact Van Oosterom–Strackee solid angles at BVH leaves
//!   and a dipole far-field for distant subtrees (Barill et al. 2018). A 16³
//!   voxel grid answers only cells with an unambiguous margin, and a small
//!   per-thread memo returns repeated exact answers for the same point.
//!
//! Parity on a non-watertight mesh is unreliable near its defects — check the
//! srtc-cad import report before relying on one.

use glam::DVec3;
use serde::{Deserialize, Serialize};
use smallvec::SmallVec;

use crate::EPSILON;

/// Leaf size below which BVH recursion stops.
const LEAF_SIZE: usize = 8;

/// Candidate cut positions per axis when building the triangle tree.
const SPLIT_BINS: usize = 16;

/// Fixed parity-ray direction: irrational-ish components make an exact
/// edge/vertex graze vanishingly unlikely for real meshes.
const PARITY_DIR: DVec3 = DVec3::new(0.5406408174555976, 0.6603912351123753, 0.5209107254516523);

#[derive(Debug, Clone, Copy)]
struct BvhNode {
    min: DVec3,
    max: DVec3,
    /// Leaf: `start..start + count` into `tri_order`. Internal: `count == 0`,
    /// children at `left` and `left + …` (`right`).
    start: u32,
    count: u32,
    left: u32,
    right: u32,
}

/// How point membership is decided.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Containment {
    /// Ray-parity: fast, requires a closed, consistently oriented mesh.
    #[default]
    Parity,
    /// Generalized winding number (Jacobson et al. 2013): robust to cracks,
    /// overlaps, and small holes. Costlier than parity (a hierarchical
    /// solid-angle sum per query outside the voxel fast path). The automatic
    /// choice for parts an srtc-cad import flagged non-watertight.
    Winding,
}

/// Per-BVH-node dipole moment for the fast generalized winding number
/// (Barill et al. 2018): a far subtree's triangles act like one dipole of
/// strength `area_normal` at `centroid`. `radius` bounds the subtree about
/// that centroid; queries farther than `WN_BETA · radius` take the dipole,
/// closer ones recurse (exact at leaves).
#[derive(Debug, Clone, Copy, Default)]
struct WindingMoment {
    centroid: DVec3,
    /// Σ area vectors (½ Σ (b−a)×(c−a)) over the subtree.
    area_normal: DVec3,
    radius: f64,
}

/// Coarse voxel classification of the mesh AABB for O(1) parity containment:
/// each cell is `Outside`/`Inside` when the surface provably does not touch it
/// (conservative triangle-AABB rasterization marks `Boundary` cells; a
/// face-adjacency flood from the grid border labels exterior cells; enclosed
/// components — solid interiors AND cavities — are labelled by one exact
/// parity cast each). Every non-boundary answer is therefore EXACTLY the
/// parity answer.
#[derive(Debug, Clone)]
struct VoxelGrid {
    lo: DVec3,
    inv_cell: DVec3,
    /// Cells per axis.
    n: usize,
    /// `n³` cells, values from `VoxelClass` (`Boundary` doubles as "unusable").
    class: Vec<u8>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum VoxelClass {
    Outside,
    Inside,
    Boundary,
}

const VOX_N: usize = 32;

/// Memo key: (mesh address, bit patterns of p.x, p.y, p.z). Bit equality, so a
/// hit is exactly the point that was evaluated.
type WindingKey = (usize, u64, u64, u64);

/// The last few exact winding-containment answers on this thread (see
/// `TriMesh::contains`). Small and scanned linearly: a region lookup repeats a
/// query within a handful of evaluations or not at all.
#[derive(Clone, Copy)]
struct WindingMemo {
    entries: [(WindingKey, bool); 8],
    next: usize,
}

thread_local! {
    static WINDING_MEMO: std::cell::Cell<WindingMemo> = const {
        std::cell::Cell::new(WindingMemo { entries: [((0, 0, 0, 0), false); 8], next: 0 })
    };
}

// Containment cost counters [ns] (diagnostic; relaxed; accumulated only when
// `walk_stats_enabled()`, i.e. under SRTC_GEOM_STATS). `CONTAIN_VOXEL` is not
// currently incremented anywhere.
pub static CONTAIN_PARITY_NS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static CONTAIN_WINDING_NS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static CONTAIN_VOXEL: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

impl VoxelGrid {
    fn empty() -> Self {
        VoxelGrid {
            lo: DVec3::ZERO,
            inv_cell: DVec3::ZERO,
            n: 0,
            class: Vec::new(),
        }
    }

    #[inline]
    fn classify(&self, p: DVec3) -> VoxelClass {
        if self.class.is_empty() {
            return VoxelClass::Boundary;
        }
        let f = (p - self.lo) * self.inv_cell;
        let ix = (f.x as usize).min(self.n - 1);
        let iy = (f.y as usize).min(self.n - 1);
        let iz = (f.z as usize).min(self.n - 1);
        match self.class[(iz * self.n + iy) * self.n + ix] {
            0 => VoxelClass::Outside,
            1 => VoxelClass::Inside,
            _ => VoxelClass::Boundary,
        }
    }
}

/// Dipole acceptance factor: use the far-field approximation when
/// `dist > WN_BETA · radius`. An order-1 dipole at β = 2.5 carries ~1% winding
/// error — negligible against the 0.5 containment threshold, and queries near
/// the surface recurse to exact leaf sums anyway.
const WN_BETA: f64 = 2.5;

/// Indexed triangle mesh + BVH. Construct with [`TriMesh::new`]; the BVH is
/// rebuilt on deserialization (only vertices/triangles/containment persist).
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(from = "TriMeshData", into = "TriMeshData")]
pub struct TriMesh {
    vertices: Vec<DVec3>,
    triangles: Vec<[u32; 3]>,
    containment: Containment,
    nodes: Vec<BvhNodeStore>,
    tri_order: Vec<u32>,
    wn_moments: Vec<WindingMoment>,
    voxels: VoxelGrid,
    aabb_min: DVec3,
    aabb_max: DVec3,
}

// Serialized form: geometry only, BVH rebuilt on load.
#[derive(Serialize, Deserialize)]
struct TriMeshData {
    vertices: Vec<DVec3>,
    triangles: Vec<[u32; 3]>,
    #[serde(default)]
    containment: Containment,
}

impl From<TriMeshData> for TriMesh {
    fn from(d: TriMeshData) -> Self {
        TriMesh::new(d.vertices, d.triangles).with_containment(d.containment)
    }
}

impl From<TriMesh> for TriMeshData {
    fn from(m: TriMesh) -> Self {
        TriMeshData {
            vertices: m.vertices,
            triangles: m.triangles,
            containment: m.containment,
        }
    }
}

impl PartialEq for TriMesh {
    fn eq(&self, other: &Self) -> bool {
        self.vertices == other.vertices && self.triangles == other.triangles
    }
}

// Internal store mirrors BvhNode; kept separate so Serialize/Deserialize on
// TriMesh (via TriMeshData) never touches it.
type BvhNodeStore = BvhNode;

impl TriMesh {
    /// Build a mesh solid and its BVH. Triangles must reference valid vertex
    /// indices and be wound outward for correct inside/outside sense.
    pub fn new(vertices: Vec<DVec3>, triangles: Vec<[u32; 3]>) -> Self {
        let mut mesh = TriMesh {
            vertices,
            triangles,
            containment: Containment::Parity,
            nodes: Vec::new(),
            tri_order: Vec::new(),
            wn_moments: Vec::new(),
            voxels: VoxelGrid::empty(),
            aabb_min: DVec3::splat(f64::INFINITY),
            aabb_max: DVec3::splat(f64::NEG_INFINITY),
        };
        mesh.build_bvh();
        mesh.build_winding_moments();
        mesh.build_voxel_grid();
        mesh
    }

    pub fn with_containment(mut self, containment: Containment) -> Self {
        self.containment = containment;
        if containment == Containment::Winding {
            self.build_winding_voxel_grid();
        }
        self
    }

    pub fn containment(&self) -> Containment {
        self.containment
    }

    pub fn vertices(&self) -> &[DVec3] {
        &self.vertices
    }

    pub fn triangles(&self) -> &[[u32; 3]] {
        &self.triangles
    }

    /// Mesh AABB as `(min, max)`.
    pub fn aabb(&self) -> (DVec3, DVec3) {
        (self.aabb_min, self.aabb_max)
    }

    /// Signed volume enclosed by the mesh, via the divergence theorem
    /// (`Σ v0·(v1×v2) / 6`). Positive when triangles are wound outward (the
    /// convention [`TriMesh::new`] expects); take the absolute value for an
    /// import mass reference. Exact for a closed watertight mesh — an independent
    /// cross-check on the Monte-Carlo volume estimate.
    pub fn signed_volume(&self) -> f64 {
        let mut v6 = 0.0;
        for t in &self.triangles {
            let a = self.vertices[t[0] as usize];
            let b = self.vertices[t[1] as usize];
            let c = self.vertices[t[2] as usize];
            v6 += a.dot(b.cross(c));
        }
        v6 / 6.0
    }

    fn tri_verts(&self, t: usize) -> (DVec3, DVec3, DVec3) {
        let [a, b, c] = self.triangles[t];
        (
            self.vertices[a as usize],
            self.vertices[b as usize],
            self.vertices[c as usize],
        )
    }

    fn build_bvh(&mut self) {
        let n = self.triangles.len();
        self.tri_order = (0..n as u32).collect();
        self.nodes.clear();
        if n == 0 {
            return;
        }
        let centroids: Vec<DVec3> = (0..n)
            .map(|t| {
                let (a, b, c) = self.tri_verts(t);
                (a + b + c) / 3.0
            })
            .collect();
        let mut order = std::mem::take(&mut self.tri_order);
        self.build_node(&mut order, 0, n, &centroids);
        self.tri_order = order;
        self.aabb_min = self.nodes[0].min;
        self.aabb_max = self.nodes[0].max;
    }

    fn tri_bounds(&self, order: &[u32], start: usize, end: usize) -> (DVec3, DVec3) {
        let mut lo = DVec3::splat(f64::INFINITY);
        let mut hi = DVec3::splat(f64::NEG_INFINITY);
        for &t in &order[start..end] {
            let (a, b, c) = self.tri_verts(t as usize);
            lo = lo.min(a).min(b).min(c);
            hi = hi.max(a).max(b).max(c);
        }
        (lo, hi)
    }

    /// Recursively build the subtree over `order[start..end]`; returns node id.
    fn build_node(
        &mut self,
        order: &mut [u32],
        start: usize,
        end: usize,
        centroids: &[DVec3],
    ) -> u32 {
        let (lo, hi) = self.tri_bounds(order, start, end);
        let id = self.nodes.len() as u32;
        self.nodes.push(BvhNode {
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

        let Some(mid) = self.split(&mut order[start..end], centroids) else {
            return id; // coincident centroids: keep as (large) leaf
        };
        let mid = start + mid;

        let left = self.build_node(order, start, mid, centroids);
        let right = self.build_node(order, mid, end, centroids);
        let node = &mut self.nodes[id as usize];
        node.count = 0;
        node.left = left;
        node.right = right;
        id
    }

    /// Partition `order` in two and return where the second part starts, or
    /// `None` when every centroid coincides.
    ///
    /// The cut is the one, among [`SPLIT_BINS`] slabs along each axis, with the
    /// least total of (box area × triangles): what a query pays on average for
    /// the two boxes. Halving the triangle count instead, as this did, puts
    /// a CAD part's few large faces and its dense fillets in the same boxes.
    fn split(&self, order: &mut [u32], centroids: &[DVec3]) -> Option<usize> {
        type Slab = (DVec3, DVec3, usize);
        const EMPTY: Slab = (
            DVec3::splat(f64::INFINITY),
            DVec3::splat(f64::NEG_INFINITY),
            0,
        );
        let join = |a: Slab, b: Slab| (a.0.min(b.0), a.1.max(b.1), a.2 + b.2);
        let cost = |(lo, hi, n): Slab| {
            let d = hi - lo;
            (d.x * d.y + d.y * d.z + d.z * d.x) * n as f64
        };

        let mut clo = DVec3::splat(f64::INFINITY);
        let mut chi = DVec3::splat(f64::NEG_INFINITY);
        for &t in order.iter() {
            clo = clo.min(centroids[t as usize]);
            chi = chi.max(centroids[t as usize]);
        }
        let extent = chi - clo;
        let slab = |t: u32, axis: usize| {
            let f = (centroids[t as usize][axis] - clo[axis]) / extent[axis];
            ((f * SPLIT_BINS as f64) as usize).min(SPLIT_BINS - 1)
        };

        let mut best: Option<(f64, usize, usize)> = None;
        for axis in 0..3 {
            if extent[axis] < EPSILON {
                continue;
            }
            let mut slabs = [EMPTY; SPLIT_BINS];
            for &t in order.iter() {
                let (a, b, c) = self.tri_verts(t as usize);
                let s = &mut slabs[slab(t, axis)];
                *s = join(*s, (a.min(b).min(c), a.max(b).max(c), 1));
            }
            // `above[k]`: everything in slabs k and up.
            let mut above = slabs;
            for k in (0..SPLIT_BINS - 1).rev() {
                above[k] = join(above[k], above[k + 1]);
            }
            let mut below = EMPTY;
            for k in 1..SPLIT_BINS {
                below = join(below, slabs[k - 1]);
                if below.2 == 0 || above[k].2 == 0 {
                    continue;
                }
                let c = cost(below) + cost(above[k]);
                if best.is_none_or(|(least, ..)| c < least) {
                    best = Some((c, axis, k));
                }
            }
        }
        let (_, axis, k) = best?;
        order.sort_by_key(|&t| slab(t, axis) >= k);
        Some(order.partition_point(|&t| slab(t, axis) < k))
    }

    /// Every forward crossing `t > 0` of the ray with the mesh (unsorted; may
    /// contain duplicates where the ray grazes a shared edge — callers dedupe).
    pub fn intersect_all(&self, origin: DVec3, dir: DVec3) -> SmallVec<[f64; 4]> {
        let mut out = SmallVec::new();
        if self.nodes.is_empty() {
            return out;
        }
        let inv = DVec3::new(1.0 / dir.x, 1.0 / dir.y, 1.0 / dir.z);
        let mut stack: SmallVec<[u32; 32]> = SmallVec::new();
        stack.push(0);
        while let Some(id) = stack.pop() {
            let node = &self.nodes[id as usize];
            if !ray_aabb(origin, inv, node.min, node.max) {
                continue;
            }
            if node.count > 0 {
                for i in node.start..node.start + node.count {
                    let t = self.tri_order[i as usize] as usize;
                    let (a, b, c) = self.tri_verts(t);
                    if let Some(hit_t) = ray_triangle(origin, dir, a, b, c) {
                        if hit_t > 0.0 {
                            out.push(hit_t);
                        }
                    }
                }
            } else {
                stack.push(node.left);
                stack.push(node.right);
            }
        }
        out
    }

    /// Nearest forward crossing `t_min < t < t_max`, or `None`. Ordered BVH
    /// descent (near child first, nodes entered beyond the running best are
    /// pruned) — the cheap query `distance_to_boundary` wants, instead of
    /// enumerating every crossing of a large CAD shell.
    pub fn intersect_first(
        &self,
        origin: DVec3,
        dir: DVec3,
        t_min: f64,
        t_max: f64,
    ) -> Option<f64> {
        if self.nodes.is_empty() {
            return None;
        }
        let inv = DVec3::new(1.0 / dir.x, 1.0 / dir.y, 1.0 / dir.z);
        let mut best = t_max;
        let mut found = false;
        let mut stack: SmallVec<[u32; 32]> = SmallVec::new();
        stack.push(0);
        while let Some(id) = stack.pop() {
            let node = &self.nodes[id as usize];
            let Some(enter) = ray_aabb_enter(origin, inv, node.min, node.max) else {
                continue;
            };
            if enter >= best {
                continue;
            }
            if node.count > 0 {
                for i in node.start..node.start + node.count {
                    let t = self.tri_order[i as usize] as usize;
                    let (a, b, c) = self.tri_verts(t);
                    if let Some(hit_t) = ray_triangle(origin, dir, a, b, c) {
                        if hit_t > t_min && hit_t < best {
                            best = hit_t;
                            found = true;
                        }
                    }
                }
            } else {
                // Near child last onto the stack → popped first.
                let el = ray_aabb_enter(
                    origin,
                    inv,
                    self.nodes[node.left as usize].min,
                    self.nodes[node.left as usize].max,
                );
                let er = ray_aabb_enter(
                    origin,
                    inv,
                    self.nodes[node.right as usize].min,
                    self.nodes[node.right as usize].max,
                );
                match (el, er) {
                    (Some(l), Some(r)) if l <= r => {
                        stack.push(node.right);
                        stack.push(node.left);
                    }
                    (Some(_), Some(_)) => {
                        stack.push(node.left);
                        stack.push(node.right);
                    }
                    (Some(_), None) => stack.push(node.left),
                    (None, Some(_)) => stack.push(node.right),
                    (None, None) => {}
                }
            }
        }
        found.then_some(best)
    }

    /// Point membership using the mesh's [`Containment`] mode.
    pub fn contains(&self, p: DVec3) -> bool {
        if self.nodes.is_empty() {
            return false;
        }
        // Cheap reject: outside the root AABB. (Also sound for winding: the
        // generalized winding number of any outside point is < 0.5.)
        if p.cmplt(self.aabb_min).any() || p.cmpgt(self.aabb_max).any() {
            return false;
        }
        match self.containment {
            Containment::Parity => {
                // O(1) answer for points in voxels the surface provably does
                // not touch (the common case when a big AABB overlaps a probe
                // point far from the actual sheet metal); exact parity cast
                // only inside surface-touching voxels.
                match self.voxels.classify(p) {
                    VoxelClass::Inside => true,
                    VoxelClass::Outside => false,
                    VoxelClass::Boundary => {
                        // Timed only under SRTC_GEOM_STATS: two clock reads and a
                        // process-global atomic per exact test is a cache line
                        // shared by every transport thread.
                        let t0 =
                            crate::geometry::walk_stats_enabled().then(std::time::Instant::now);
                        let r = self.contains_parity(p);
                        if let Some(t0) = t0 {
                            CONTAIN_PARITY_NS.fetch_add(
                                t0.elapsed().as_nanos() as u64,
                                std::sync::atomic::Ordering::Relaxed,
                            );
                        }
                        r
                    }
                }
            }
            Containment::Winding => match self.voxels.classify(p) {
                VoxelClass::Inside => true,
                VoxelClass::Outside => false,
                VoxelClass::Boundary => {
                    // One region lookup asks the same (mesh, point) question more
                    // than once — "inside part N?" for the part's own cell, then
                    // again when the vacuum cell checks the point is outside
                    // every part — and each exact answer is a hierarchical
                    // winding-number sum. Remember the last few per thread; the
                    // key is the exact bit pattern, so a hit returns exactly what
                    // the evaluation would. The key uses the mesh's address,
                    // which a later mesh could reuse after this one is dropped;
                    // with only 8 entries that needs the same point bits too.
                    let key = (
                        self as *const Self as usize,
                        p.x.to_bits(),
                        p.y.to_bits(),
                        p.z.to_bits(),
                    );
                    let memo = WINDING_MEMO.with(|m| m.get());
                    if let Some(e) = memo.entries.iter().find(|e| e.0 == key) {
                        return e.1;
                    }
                    let t0 = crate::geometry::walk_stats_enabled().then(std::time::Instant::now);
                    let r = self.winding_number(p) >= 0.5;
                    WINDING_MEMO.with(|m| {
                        let mut v = m.get();
                        v.entries[v.next] = (key, r);
                        v.next = (v.next + 1) % v.entries.len();
                        m.set(v);
                    });
                    if let Some(t0) = t0 {
                        CONTAIN_WINDING_NS.fetch_add(
                            t0.elapsed().as_nanos() as u64,
                            std::sync::atomic::Ordering::Relaxed,
                        );
                    }
                    r
                }
            },
        }
    }

    fn contains_parity(&self, p: DVec3) -> bool {
        let mut ts = self.intersect_all(p, PARITY_DIR);
        ts.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        // Collapse duplicate hits from shared edges/vertices before counting.
        let mut crossings = 0usize;
        let mut last = f64::NEG_INFINITY;
        for t in ts {
            if t - last > EPSILON {
                crossings += 1;
                last = t;
            }
        }
        crossings % 2 == 1
    }

    /// Generalized winding number of `p` (total solid angle subtended by the
    /// mesh, normalized by 4π): ~1 inside a closed outward mesh, ~0 outside,
    /// and a smoothly interpolated value near defects — which is what makes it
    /// the tolerant-containment choice for degraded imports. Evaluated
    /// hierarchically ([`Self::winding_solid_angle`]): exact near `p`, dipole
    /// far-field for distant subtrees.
    pub fn winding_number(&self, p: DVec3) -> f64 {
        if self.nodes.is_empty() {
            return 0.0;
        }
        self.winding_solid_angle(0, p) / (4.0 * std::f64::consts::PI)
    }

    /// Exact signed solid angle of triangle `t` seen from `p` (Van Oosterom &
    /// Strackee 1983): `tan(Ω/2) = a·(b×c) / (|a||b||c| + (a·b)|c| + (b·c)|a|
    /// + (c·a)|b|)` with a, b, c the vertices relative to `p`. Positive when
    /// `p` sees the triangle's back (inside an outward-wound mesh).
    fn tri_solid_angle(&self, t: usize, p: DVec3) -> f64 {
        let [i, j, k] = self.triangles[t];
        let a = self.vertices[i as usize] - p;
        let b = self.vertices[j as usize] - p;
        let c = self.vertices[k as usize] - p;
        let (la, lb, lc) = (a.length(), b.length(), c.length());
        let num = a.dot(b.cross(c));
        let den = la * lb * lc + a.dot(b) * lc + b.dot(c) * la + c.dot(a) * lb;
        2.0 * num.atan2(den)
    }

    /// Van Oosterom–Strackee numerator and denominator for triangle `t` at `p`:
    /// its solid angle is `2·atan2(num, den)`.
    #[inline]
    fn tri_solid_angle_parts(&self, t: usize, p: DVec3) -> (f64, f64) {
        let [i, j, k] = self.triangles[t];
        let a = self.vertices[i as usize] - p;
        let b = self.vertices[j as usize] - p;
        let c = self.vertices[k as usize] - p;
        let (la, lb, lc) = (a.length(), b.length(), c.length());
        let num = a.dot(b.cross(c));
        let den = la * lb * lc + a.dot(b) * lc + b.dot(c) * la + c.dot(a) * lb;
        (num, den)
    }

    /// Summed solid angle of a leaf's triangles with ONE `atan2`.
    ///
    /// `Σ atan2(num_i, den_i)` is the argument of `Π (den_i + i·num_i)`, so the
    /// product is accumulated and its argument taken once, counting each time
    /// the running angle passes ±π (two angles of the same sign whose sum
    /// leaves (−π, π] show up as a sign flip of the product's imaginary part).
    /// The per-triangle `atan2` was ~40% of a winding evaluation. Anything
    /// degenerate — a zero numerator (the point in a triangle's plane), a
    /// non-finite or vanishing product — takes the plain per-triangle sum.
    fn leaf_solid_angle(&self, tris: &[u32], p: DVec3) -> f64 {
        let (mut re, mut im) = (1.0_f64, 0.0_f64);
        let mut wraps = 0.0_f64;
        let mut ok = true;
        for &t in tris {
            let (num, den) = self.tri_solid_angle_parts(t as usize, p);
            if num == 0.0 {
                ok = false;
                break;
            }
            let nre = re * den - im * num;
            let nim = re * num + im * den;
            // Running angle (sign of `im`) and this angle (sign of `num`) on the
            // same side, product on the other: the sum crossed ±π.
            if im > 0.0 && num > 0.0 && nim < 0.0 {
                wraps += 1.0;
            } else if im < 0.0 && num < 0.0 && nim > 0.0 {
                wraps -= 1.0;
            }
            if nim == 0.0 || !(nre.is_finite() && nim.is_finite()) {
                ok = false;
                break;
            }
            let mag = nre.abs().max(nim.abs());
            if !(1.0e-150..=1.0e150).contains(&mag) {
                // Rescale (argument unchanged) before the product leaves range.
                re = nre / mag;
                im = nim / mag;
            } else {
                re = nre;
                im = nim;
            }
        }
        if !ok {
            return tris
                .iter()
                .map(|&t| self.tri_solid_angle(t as usize, p))
                .sum();
        }
        2.0 * (im.atan2(re) + wraps * std::f64::consts::TAU)
    }

    /// Solid angle of BVH subtree `id` at `p`: dipole approximation for far
    /// subtrees, recursion for near ones, exact leaf sums — roughly O(log T)
    /// per query away from the surface instead of the brute O(T) sum.
    ///
    /// Far field: a surface patch of total area vector `A` at centroid `c`
    /// subtends `Ω ≈ A·(c − p) / |c − p|³` (the order-1 term of the expansion).
    fn winding_solid_angle(&self, id: usize, p: DVec3) -> f64 {
        let node = &self.nodes[id];
        let m = &self.wn_moments[id];
        let d = m.centroid - p;
        let dist2 = d.length_squared();
        let accept = WN_BETA * m.radius;
        if dist2 > accept * accept {
            let dist = dist2.sqrt();
            return m.area_normal.dot(d) / (dist2 * dist);
        }
        if node.count > 0 {
            let (s, e) = (node.start as usize, (node.start + node.count) as usize);
            self.leaf_solid_angle(&self.tri_order[s..e], p)
        } else {
            self.winding_solid_angle(node.left as usize, p)
                + self.winding_solid_angle(node.right as usize, p)
        }
    }

    /// Build the coarse containment voxel grid (parity meshes only — open
    /// meshes use winding, where flood-fill reasoning does not hold).
    fn build_voxel_grid(&mut self) {
        self.voxels = VoxelGrid::empty();
        if self.triangles.is_empty() {
            return;
        }
        let extent = self.aabb_max - self.aabb_min;
        if !(extent.min_element() > 0.0) || !extent.is_finite() {
            return; // degenerate/flat: everything would be boundary anyway
        }
        let n = VOX_N;
        let cell = extent / n as f64;
        let inv_cell = DVec3::new(1.0 / cell.x, 1.0 / cell.y, 1.0 / cell.z);
        const UNSET: u8 = 3;
        let mut class = vec![UNSET; n * n * n];
        let idx = |ix: usize, iy: usize, iz: usize| (iz * n + iy) * n + ix;

        // Conservative boundary marking: every cell overlapping a triangle's
        // AABB (a superset of the cells the triangle actually touches).
        for t in 0..self.triangles.len() {
            let (a, b, c) = self.tri_verts(t);
            let lo = a.min(b).min(c);
            let hi = a.max(b).max(c);
            let f0 = (lo - self.aabb_min) * inv_cell;
            let f1 = (hi - self.aabb_min) * inv_cell;
            let (x0, x1) = ((f0.x as usize).min(n - 1), (f1.x as usize).min(n - 1));
            let (y0, y1) = ((f0.y as usize).min(n - 1), (f1.y as usize).min(n - 1));
            let (z0, z1) = ((f0.z as usize).min(n - 1), (f1.z as usize).min(n - 1));
            for iz in z0..=z1 {
                for iy in y0..=y1 {
                    for ix in x0..=x1 {
                        class[idx(ix, iy, iz)] = 2;
                    }
                }
            }
        }

        // Face-adjacency flood: unset cells on the grid border touch the AABB
        // face, which is on/outside the surface hull → Outside; everything
        // reachable from them without crossing a boundary cell shares that.
        let mut queue: std::collections::VecDeque<(usize, usize, usize)> =
            std::collections::VecDeque::new();
        for iz in 0..n {
            for iy in 0..n {
                for ix in 0..n {
                    let border =
                        ix == 0 || iy == 0 || iz == 0 || ix == n - 1 || iy == n - 1 || iz == n - 1;
                    if border && class[idx(ix, iy, iz)] == UNSET {
                        class[idx(ix, iy, iz)] = 0;
                        queue.push_back((ix, iy, iz));
                    }
                }
            }
        }
        let flood = |seed_class: u8,
                     queue: &mut std::collections::VecDeque<(usize, usize, usize)>,
                     class: &mut Vec<u8>| {
            while let Some((ix, iy, iz)) = queue.pop_front() {
                let mut push = |jx: usize, jy: usize, jz: usize| {
                    let k = idx(jx, jy, jz);
                    if class[k] == UNSET {
                        class[k] = seed_class;
                        queue.push_back((jx, jy, jz));
                    }
                };
                if ix > 0 {
                    push(ix - 1, iy, iz);
                }
                if ix < n - 1 {
                    push(ix + 1, iy, iz);
                }
                if iy > 0 {
                    push(ix, iy - 1, iz);
                }
                if iy < n - 1 {
                    push(ix, iy + 1, iz);
                }
                if iz > 0 {
                    push(ix, iy, iz - 1);
                }
                if iz < n - 1 {
                    push(ix, iy, iz + 1);
                }
            }
        };
        flood(0, &mut queue, &mut class);

        // Enclosed components (solid interiors and cavities): one exact
        // parity cast at the component's first cell centre labels it all.
        for iz in 0..n {
            for iy in 0..n {
                for ix in 0..n {
                    if class[idx(ix, iy, iz)] != UNSET {
                        continue;
                    }
                    let centre = self.aabb_min
                        + DVec3::new(
                            (ix as f64 + 0.5) * cell.x,
                            (iy as f64 + 0.5) * cell.y,
                            (iz as f64 + 0.5) * cell.z,
                        );
                    let inside = self.contains_parity(centre);
                    let label = if inside { 1 } else { 0 };
                    class[idx(ix, iy, iz)] = label;
                    queue.push_back((ix, iy, iz));
                    flood(label, &mut queue, &mut class);
                }
            }
        }

        self.voxels = VoxelGrid {
            lo: self.aabb_min,
            inv_cell,
            n,
            class,
        };
    }

    /// Voxel accelerator for WINDING containment (open/degraded meshes).
    ///
    /// Unlike the parity grid this is a guarded approximation, because an open
    /// surface's w = 0.5 isoline can pass through triangle-free space (holes):
    /// a cell answers O(1) only when it is triangle-free AND its own centre
    /// and all six neighbour centres agree on the side with a wide margin
    /// (|w − 0.5| ≥ 0.25). Anything else falls back to the exact evaluation.
    /// Degraded parts' containment is already a modelling approximation; this
    /// only accelerates its unambiguous bulk.
    fn build_winding_voxel_grid(&mut self) {
        const WN_VOX_N: usize = 16;
        const MARGIN: f64 = 0.25;
        self.voxels = VoxelGrid::empty();
        if self.triangles.is_empty() {
            return;
        }
        let extent = self.aabb_max - self.aabb_min;
        if !(extent.min_element() > 0.0) || !extent.is_finite() {
            return;
        }
        let n = WN_VOX_N;
        let cell = extent / n as f64;
        let inv_cell = DVec3::new(1.0 / cell.x, 1.0 / cell.y, 1.0 / cell.z);
        let idx = |ix: usize, iy: usize, iz: usize| (iz * n + iy) * n + ix;

        // Triangle-touched cells are boundary (conservative AABB rasterization).
        let mut touched = vec![false; n * n * n];
        for t in 0..self.triangles.len() {
            let (a, b, c) = self.tri_verts(t);
            let lo = a.min(b).min(c);
            let hi = a.max(b).max(c);
            let f0 = (lo - self.aabb_min) * inv_cell;
            let f1 = (hi - self.aabb_min) * inv_cell;
            let (x0, x1) = ((f0.x as usize).min(n - 1), (f1.x as usize).min(n - 1));
            let (y0, y1) = ((f0.y as usize).min(n - 1), (f1.y as usize).min(n - 1));
            let (z0, z1) = ((f0.z as usize).min(n - 1), (f1.z as usize).min(n - 1));
            for iz in z0..=z1 {
                for iy in y0..=y1 {
                    for ix in x0..=x1 {
                        touched[idx(ix, iy, iz)] = true;
                    }
                }
            }
        }

        // Winding at every cell centre (hierarchical eval — this is the build
        // cost: n³ evaluations).
        // Cells are independent, and one large part can hold most of an
        // assembly's triangles, so they are evaluated in parallel here as well
        // as part by part in the parser.
        let w: Vec<f64> = {
            use rayon::prelude::*;
            (0..n * n * n)
                .into_par_iter()
                .with_min_len(n)
                .map(|k| {
                    let (ix, iy, iz) = (k % n, k / n % n, k / (n * n));
                    let centre = self.aabb_min
                        + DVec3::new(
                            (ix as f64 + 0.5) * cell.x,
                            (iy as f64 + 0.5) * cell.y,
                            (iz as f64 + 0.5) * cell.z,
                        );
                    self.winding_number(centre)
                })
                .collect()
        };

        let side = |v: f64| v >= 0.5;
        let strong = |v: f64| (v - 0.5).abs() >= MARGIN;
        let mut class = vec![2u8; n * n * n];
        for iz in 1..n - 1 {
            for iy in 1..n - 1 {
                for ix in 1..n - 1 {
                    let k = idx(ix, iy, iz);
                    if touched[k] || !strong(w[k]) {
                        continue;
                    }
                    let s = side(w[k]);
                    let neighbours = [
                        idx(ix - 1, iy, iz),
                        idx(ix + 1, iy, iz),
                        idx(ix, iy - 1, iz),
                        idx(ix, iy + 1, iz),
                        idx(ix, iy, iz - 1),
                        idx(ix, iy, iz + 1),
                    ];
                    if neighbours
                        .iter()
                        .all(|&nk| strong(w[nk]) && side(w[nk]) == s)
                    {
                        class[k] = s as u8;
                    }
                }
            }
        }
        self.voxels = VoxelGrid {
            lo: self.aabb_min,
            inv_cell,
            n,
            class,
        };
    }

    /// Bottom-up dipole moments per BVH node (children always have larger
    /// indices than their parent, so a reverse pass sees children first).
    fn build_winding_moments(&mut self) {
        let n = self.nodes.len();
        // (area-vector sum, area-weighted centroid sum, area sum) per node.
        let mut raw: Vec<(DVec3, DVec3, f64)> = vec![(DVec3::ZERO, DVec3::ZERO, 0.0); n];
        self.wn_moments = vec![WindingMoment::default(); n];
        for id in (0..n).rev() {
            let node = self.nodes[id];
            let (an, wc, area) = if node.count > 0 {
                let (s, e) = (node.start as usize, (node.start + node.count) as usize);
                let mut an = DVec3::ZERO;
                let mut wc = DVec3::ZERO;
                let mut area = 0.0;
                for &t in &self.tri_order[s..e] {
                    let (a, b, c) = self.tri_verts(t as usize);
                    let n2 = (b - a).cross(c - a);
                    let tri_area = 0.5 * n2.length();
                    an += 0.5 * n2;
                    wc += tri_area * (a + b + c) / 3.0;
                    area += tri_area;
                }
                (an, wc, area)
            } else {
                let l = raw[node.left as usize];
                let r = raw[node.right as usize];
                (l.0 + r.0, l.1 + r.1, l.2 + r.2)
            };
            raw[id] = (an, wc, area);
            let centroid = if area > 1e-30 {
                wc / area
            } else {
                0.5 * (node.min + node.max)
            };
            // Conservative subtree bound: farthest AABB corner from the centroid.
            let mut radius: f64 = 0.0;
            for ix in 0..8usize {
                let corner = DVec3::new(
                    if ix & 1 == 0 { node.min.x } else { node.max.x },
                    if ix & 2 == 0 { node.min.y } else { node.max.y },
                    if ix & 4 == 0 { node.min.z } else { node.max.z },
                );
                radius = radius.max((corner - centroid).length());
            }
            self.wn_moments[id] = WindingMoment {
                centroid,
                area_normal: an,
                radius,
            };
        }
    }

    /// Outward geometric normal of the triangle nearest to `p` (which is
    /// expected to lie on/near the surface, e.g. a [`Self::intersect_all`] hit).
    pub fn normal_at(&self, p: DVec3) -> DVec3 {
        let Some(t) = self.nearest_triangle(p) else {
            return DVec3::ZERO;
        };
        let (a, b, c) = self.tri_verts(t);
        let n = (b - a).cross(c - a);
        let len = n.length();
        if len < EPSILON {
            DVec3::ZERO
        } else {
            n / len
        }
    }

    fn nearest_triangle(&self, p: DVec3) -> Option<usize> {
        if self.nodes.is_empty() {
            return None;
        }
        let mut best: Option<(f64, usize)> = None;
        let mut stack: SmallVec<[u32; 32]> = SmallVec::new();
        stack.push(0);
        while let Some(id) = stack.pop() {
            let node = &self.nodes[id as usize];
            let d2 = point_aabb_dist2(p, node.min, node.max);
            if let Some((best_d2, _)) = best {
                if d2 >= best_d2 {
                    continue;
                }
            }
            if node.count > 0 {
                for i in node.start..node.start + node.count {
                    let t = self.tri_order[i as usize] as usize;
                    let (a, b, c) = self.tri_verts(t);
                    let d2 = point_triangle_dist2(p, a, b, c);
                    if best.is_none_or(|(bd2, _)| d2 < bd2) {
                        best = Some((d2, t));
                    }
                }
            } else {
                // Visit the nearer child first for better pruning.
                let dl = point_aabb_dist2(
                    p,
                    self.nodes[node.left as usize].min,
                    self.nodes[node.left as usize].max,
                );
                let dr = point_aabb_dist2(
                    p,
                    self.nodes[node.right as usize].min,
                    self.nodes[node.right as usize].max,
                );
                if dl <= dr {
                    stack.push(node.right);
                    stack.push(node.left);
                } else {
                    stack.push(node.left);
                    stack.push(node.right);
                }
            }
        }
        best.map(|(_, t)| t)
    }

    /// Exact distance from `p` to the mesh surface (BVH closest-point query,
    /// nearer-child-first with AABB pruning). Infinite for an empty mesh.
    pub fn distance_to_surface(&self, p: DVec3) -> f64 {
        self.distance_to_surface_within(p, f64::INFINITY)
    }

    /// [`distance_to_surface`](Self::distance_to_surface) when it is below
    /// `limit`; otherwise some value not below `limit`. A caller holding a
    /// nearer surface already passes that distance and skips every triangle
    /// that could not beat it.
    pub fn distance_to_surface_within(&self, p: DVec3, limit: f64) -> f64 {
        if self.nodes.is_empty() {
            return f64::INFINITY;
        }
        // The margin keeps a distance one rounding error below `limit`.
        let mut best = limit * limit * (1.0 + 1e-12);
        let mut stack: SmallVec<[u32; 32]> = SmallVec::new();
        stack.push(0);
        while let Some(id) = stack.pop() {
            let node = &self.nodes[id as usize];
            if point_aabb_dist2(p, node.min, node.max) >= best {
                continue;
            }
            if node.count > 0 {
                for i in node.start..node.start + node.count {
                    let t = self.tri_order[i as usize] as usize;
                    let (a, b, c) = self.tri_verts(t);
                    best = best.min(point_triangle_dist2(p, a, b, c));
                }
            } else {
                let dl = point_aabb_dist2(
                    p,
                    self.nodes[node.left as usize].min,
                    self.nodes[node.left as usize].max,
                );
                let dr = point_aabb_dist2(
                    p,
                    self.nodes[node.right as usize].min,
                    self.nodes[node.right as usize].max,
                );
                if dl <= dr {
                    stack.push(node.right);
                    stack.push(node.left);
                } else {
                    stack.push(node.left);
                    stack.push(node.right);
                }
            }
        }
        best.sqrt()
    }
}

/// Entry parameter of the ray into the AABB (`max(enter, 0)`), or `None` on a
/// miss — the ordering key for near-first BVH descent.
fn ray_aabb_enter(origin: DVec3, inv_dir: DVec3, lo: DVec3, hi: DVec3) -> Option<f64> {
    let t0 = (lo - origin) * inv_dir;
    let t1 = (hi - origin) * inv_dir;
    let tmin = t0.min(t1);
    let tmax = t0.max(t1);
    let enter = tmin.x.max(tmin.y).max(tmin.z).max(0.0);
    let exit = tmax.x.min(tmax.y).min(tmax.z);
    (exit >= enter).then_some(enter)
}

/// Slab test for `origin + t * dir` vs the AABB over `t ∈ [0, ∞)`.
/// `inv_dir` is `1/dir` per component (±∞ for an axis-parallel ray).
fn ray_aabb(origin: DVec3, inv_dir: DVec3, lo: DVec3, hi: DVec3) -> bool {
    let t0 = (lo - origin) * inv_dir;
    let t1 = (hi - origin) * inv_dir;
    let tmin = t0.min(t1);
    let tmax = t0.max(t1);
    let enter = tmin.x.max(tmin.y).max(tmin.z);
    let exit = tmax.x.min(tmax.y).min(tmax.z);
    exit >= enter.max(0.0)
}

/// Möller–Trumbore, double-sided. Returns `t` or None if parallel/outside.
/// The parallel cut `|det| < 1e-14` is absolute, so it scales with
/// |dir|·|e1|·|e2|: for a unit `dir` it rejects triangles with edge products
/// below ~1e-14 cm² as well as near-grazing rays.
fn ray_triangle(origin: DVec3, dir: DVec3, a: DVec3, b: DVec3, c: DVec3) -> Option<f64> {
    let e1 = b - a;
    let e2 = c - a;
    let pvec = dir.cross(e2);
    let det = e1.dot(pvec);
    if det.abs() < 1e-14 {
        return None;
    }
    let inv_det = 1.0 / det;
    let tvec = origin - a;
    let u = tvec.dot(pvec) * inv_det;
    if !(0.0..=1.0).contains(&u) {
        return None;
    }
    let qvec = tvec.cross(e1);
    let v = dir.dot(qvec) * inv_det;
    if v < 0.0 || u + v > 1.0 {
        return None;
    }
    Some(e2.dot(qvec) * inv_det)
}

fn point_aabb_dist2(p: DVec3, lo: DVec3, hi: DVec3) -> f64 {
    let d = (lo - p).max(DVec3::ZERO).max(p - hi);
    d.dot(d)
}

/// Squared distance from `p` to triangle `abc` (Ericson, Real-Time Collision
/// Detection §5.1.5).
fn point_triangle_dist2(p: DVec3, a: DVec3, b: DVec3, c: DVec3) -> f64 {
    let ab = b - a;
    let ac = c - a;
    let ap = p - a;
    let d1 = ab.dot(ap);
    let d2 = ac.dot(ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return ap.dot(ap);
    }
    let bp = p - b;
    let d3 = ab.dot(bp);
    let d4 = ac.dot(bp);
    if d3 >= 0.0 && d4 <= d3 {
        return bp.dot(bp);
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        let q = a + ab * v - p;
        return q.dot(q);
    }
    let cp = p - c;
    let d5 = ab.dot(cp);
    let d6 = ac.dot(cp);
    if d6 >= 0.0 && d5 <= d6 {
        return cp.dot(cp);
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        let q = a + ac * w - p;
        return q.dot(q);
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        let q = b + (c - b) * w - p;
        return q.dot(q);
    }
    let denom = 1.0 / (va + vb + vc);
    let v = vb * denom;
    let w = vc * denom;
    let q = a + ab * v + ac * w - p;
    q.dot(q)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Axis-aligned cube [-1,1]^3, 12 outward-wound triangles.
    pub(crate) fn cube() -> TriMesh {
        let mut vertices = Vec::new();
        for z in [-1.0, 1.0] {
            for y in [-1.0, 1.0] {
                for x in [-1.0, 1.0] {
                    vertices.push(DVec3::new(x, y, z));
                }
            }
        }
        // Index layout: bit0=x, bit1=y, bit2=z.
        let quads: [[u32; 4]; 6] = [
            [0, 2, 3, 1], // z = -1, outward -Z
            [4, 5, 7, 6], // z = +1, outward +Z
            [0, 1, 5, 4], // y = -1, outward -Y
            [2, 6, 7, 3], // y = +1, outward +Y
            [0, 4, 6, 2], // x = -1, outward -X
            [1, 3, 7, 5], // x = +1, outward +X
        ];
        let mut triangles = Vec::new();
        for q in quads {
            triangles.push([q[0], q[1], q[2]]);
            triangles.push([q[0], q[2], q[3]]);
        }
        TriMesh::new(vertices, triangles)
    }

    #[test]
    fn cube_containment() {
        let m = cube();
        assert!(m.contains(DVec3::ZERO));
        assert!(m.contains(DVec3::new(0.9, -0.9, 0.5)));
        assert!(!m.contains(DVec3::new(1.1, 0.0, 0.0)));
        assert!(!m.contains(DVec3::new(5.0, 5.0, 5.0)));
    }

    /// Below the limit the bounded query is the exact distance to the last bit;
    /// at or above it, it only has to say "not nearer".
    #[test]
    fn bounded_distance_matches_the_full_query() {
        let m = cube();
        let mut below = 0;
        for i in 0..4000u32 {
            // Scattered points in [-3, 3]^3, without a random generator.
            let c = |k: f64| ((i as f64 * k).fract() - 0.5) * 6.0;
            let p = DVec3::new(c(0.618_034), c(0.754_878), c(0.569_840));
            let full = m.distance_to_surface(p);
            for limit in [0.25 * full, full, full.next_up(), 1.5 * full, f64::INFINITY] {
                let d = m.distance_to_surface_within(p, limit);
                if full < limit {
                    assert_eq!(d, full, "at {p:?} within {limit}");
                    below += 1;
                } else {
                    assert!(d >= limit, "at {p:?}: {d} < {limit}");
                }
            }
        }
        assert!(below > 10_000);
    }

    #[test]
    fn cube_ray_crossings() {
        let m = cube();
        let mut ts = m.intersect_all(DVec3::new(-5.0, 0.1, 0.2), DVec3::X);
        ts.sort_by(|a, b| a.partial_cmp(b).unwrap());
        assert_eq!(ts.len(), 2, "{ts:?}");
        assert!((ts[0] - 4.0).abs() < 1e-12);
        assert!((ts[1] - 6.0).abs() < 1e-12);
    }

    #[test]
    fn cube_normals_point_outward() {
        let m = cube();
        let n = m.normal_at(DVec3::new(1.0, 0.2, 0.3));
        assert!((n - DVec3::X).length() < 1e-12, "{n:?}");
        let n = m.normal_at(DVec3::new(0.1, -1.0, 0.3));
        assert!((n - DVec3::NEG_Y).length() < 1e-12, "{n:?}");
    }

    #[test]
    fn signed_volume_of_cube() {
        // [-1,1]^3 wound outward → +8 (side 2). Magnitude is the import reference.
        let v = cube().signed_volume();
        assert!((v - 8.0).abs() < 1e-12, "signed volume {v} vs 8");
    }

    #[test]
    fn serde_roundtrip_rebuilds_bvh() {
        let m = cube();
        let json = serde_json::to_string(&m).unwrap();
        let m2: TriMesh = serde_json::from_str(&json).unwrap();
        assert_eq!(m, m2);
        assert!(m2.contains(DVec3::ZERO));
        // Off-center ray: on-diagonal rays hit both face triangles (duplicate
        // t's that Surface::finalize dedupes).
        assert_eq!(
            m2.intersect_all(DVec3::new(-5.0, 0.1, 0.2), DVec3::X).len(),
            2
        );
    }

    #[test]
    fn aabb_is_tight() {
        let (lo, hi) = cube().aabb();
        assert!((lo - DVec3::splat(-1.0)).length() < 1e-12);
        assert!((hi - DVec3::splat(1.0)).length() < 1e-12);
    }

    #[test]
    fn fast_winding_matches_brute_force_on_deep_bvh() {
        // Lat-long sphere with thousands of triangles: queries take the
        // dipole path for most subtrees. The hierarchical result must match
        // the brute O(T) sum well inside the 0.5 containment margin.
        let (nu, nv) = (48usize, 24usize);
        let mut vertices = Vec::new();
        for iv in 0..=nv {
            let theta = std::f64::consts::PI * iv as f64 / nv as f64;
            for iu in 0..nu {
                let phi = 2.0 * std::f64::consts::PI * iu as f64 / nu as f64;
                vertices.push(DVec3::new(
                    theta.sin() * phi.cos(),
                    theta.sin() * phi.sin(),
                    theta.cos(),
                ));
            }
        }
        let idx = |iu: usize, iv: usize| (iv * nu + iu % nu) as u32;
        let mut triangles = Vec::new();
        for iv in 0..nv {
            for iu in 0..nu {
                triangles.push([idx(iu, iv), idx(iu, iv + 1), idx(iu + 1, iv + 1)]);
                triangles.push([idx(iu, iv), idx(iu + 1, iv + 1), idx(iu + 1, iv)]);
            }
        }
        let m = TriMesh::new(vertices, triangles).with_containment(Containment::Winding);

        let brute = |p: DVec3| -> f64 {
            let mut sa = 0.0;
            for t in m.triangles() {
                let a = m.vertices()[t[0] as usize] - p;
                let b = m.vertices()[t[1] as usize] - p;
                let c = m.vertices()[t[2] as usize] - p;
                let (la, lb, lc) = (a.length(), b.length(), c.length());
                let num = a.dot(b.cross(c));
                let den = la * lb * lc + a.dot(b) * lc + b.dot(c) * la + c.dot(a) * lb;
                sa += 2.0 * num.atan2(den);
            }
            sa / (4.0 * std::f64::consts::PI)
        };

        for p in [
            DVec3::ZERO,
            DVec3::new(0.5, 0.2, -0.6),
            DVec3::new(0.95, 0.0, 0.0),
            DVec3::new(1.05, 0.0, 0.0),
            DVec3::new(2.0, -1.0, 0.4),
            DVec3::new(-4.0, 3.0, 2.0),
            DVec3::new(0.0, 0.0, 0.999),
        ] {
            let fast = m.winding_number(p);
            let slow = brute(p);
            // Order-1 dipole tolerance: what matters is staying far inside the
            // 0.5 containment margin (near-surface queries recurse to exact).
            assert!(
                (fast - slow).abs() < 2e-2,
                "{p:?}: fast {fast} vs brute {slow}"
            );
            // Containment agrees with the analytic unit sphere.
            assert_eq!(m.contains(p), p.length() < 1.0, "{p:?}");
        }
    }

    #[test]
    fn voxel_containment_matches_parity_everywhere() {
        // The voxel classifier must be a pure accelerator: contains() ==
        // raw parity for a dense deterministic point sweep spilling past the
        // AABB, on both a blocky mesh and a fine tessellated sphere (whose
        // interior/exterior components exercise the flood + parity seeding).
        let (nu, nv) = (32usize, 16usize);
        let mut vertices = Vec::new();
        for iv in 0..=nv {
            let theta = std::f64::consts::PI * iv as f64 / nv as f64;
            for iu in 0..nu {
                let phi = 2.0 * std::f64::consts::PI * iu as f64 / nu as f64;
                vertices.push(DVec3::new(
                    theta.sin() * phi.cos(),
                    theta.sin() * phi.sin(),
                    theta.cos(),
                ));
            }
        }
        let idx = |iu: usize, iv: usize| (iv * nu + iu % nu) as u32;
        let mut triangles = Vec::new();
        for iv in 0..nv {
            for iu in 0..nu {
                triangles.push([idx(iu, iv), idx(iu, iv + 1), idx(iu + 1, iv + 1)]);
                triangles.push([idx(iu, iv), idx(iu + 1, iv + 1), idx(iu + 1, iv)]);
            }
        }
        let sphere = TriMesh::new(vertices, triangles);
        for m in [cube(), sphere] {
            let mut k = 0u64;
            for iz in 0..12 {
                for iy in 0..12 {
                    for ix in 0..12 {
                        // Deterministic jitter so points don't sit on lattice planes.
                        k = k
                            .wrapping_mul(6364136223846793005)
                            .wrapping_add(1442695040888963407);
                        let j = (k >> 40) as f64 / (1u64 << 24) as f64;
                        let p = DVec3::new(
                            -1.3 + 2.6 * (ix as f64 + 0.3 + 0.4 * j) / 12.0,
                            -1.3 + 2.6 * (iy as f64 + 0.5) / 12.0,
                            -1.3 + 2.6 * (iz as f64 + 0.7) / 12.0,
                        );
                        let raw = if p.cmplt(m.aabb_min).any() || p.cmpgt(m.aabb_max).any() {
                            false
                        } else {
                            m.contains_parity(p)
                        };
                        assert_eq!(m.contains(p), raw, "{p:?}");
                    }
                }
            }
        }
    }

    /// The one-`atan2` leaf sum against the plain per-triangle sum it replaced:
    /// every triangle subset of a cube, from points inside, outside, a hair
    /// either side of each face (where one angle is ~±π and the sum wraps),
    /// and in a face's plane (the degenerate fallback).
    #[test]
    fn leaf_solid_angle_matches_the_per_triangle_sum() {
        let m = cube();
        let n = m.triangles.len() as u32;
        let all: Vec<u32> = (0..n).collect();
        let mut points = vec![
            DVec3::ZERO,
            DVec3::new(0.3, -0.2, 0.7),
            DVec3::new(2.5, 0.1, -0.4),
            DVec3::new(-7.0, 3.0, 1.0),
            DVec3::new(1.0, 0.25, -0.5), // in a face's plane
        ];
        for axis in 0..3 {
            for side in [-1.0, 1.0] {
                for off in [1.0e-10, -1.0e-10, 1.0e-4, -1.0e-4] {
                    let mut v = [0.31, -0.17, 0.53];
                    v[axis] = side * (1.0 + off);
                    points.push(DVec3::new(v[0], v[1], v[2]));
                }
            }
        }
        let mut worst = 0.0_f64;
        for p in &points {
            for start in 0..all.len() {
                for len in 1..=(all.len() - start) {
                    let tris = &all[start..start + len];
                    let plain: f64 = tris
                        .iter()
                        .map(|&t| m.tri_solid_angle(t as usize, *p))
                        .sum();
                    let fast = m.leaf_solid_angle(tris, *p);
                    worst = worst.max((fast - plain).abs());
                    assert!(
                        (fast - plain).abs() < 1e-9,
                        "{p:?} tris {start}+{len}: product {fast} vs sum {plain}"
                    );
                }
            }
        }
        assert!(worst < 1e-9);
    }

    #[test]
    fn winding_number_matches_parity_on_closed_mesh() {
        let m = cube();
        for p in [
            DVec3::ZERO,
            DVec3::new(0.9, -0.7, 0.3),
            DVec3::new(1.2, 0.0, 0.0),
            DVec3::new(-3.0, 2.0, 0.5),
        ] {
            let wn = m.winding_number(p);
            let expected = if m.contains(p) { 1.0 } else { 0.0 };
            // Not exact: a group of triangles far from `p` counts as one dipole
            // (~1%, see `WN_BETA`), and which groups are far depends on the tree.
            assert!((wn - expected).abs() < 1e-2, "{p:?}: wn {wn}");
        }
    }

    #[test]
    fn winding_containment_survives_a_hole() {
        let mut m = cube();
        // Rip one triangle out: parity through the hole region is unreliable,
        // winding stays correct everywhere that matters.
        m.triangles.pop();
        let holed = TriMesh::new(m.vertices.clone(), m.triangles.clone())
            .with_containment(Containment::Winding);
        assert!(holed.contains(DVec3::ZERO));
        assert!(holed.contains(DVec3::new(-0.9, -0.9, -0.9)));
        assert!(!holed.contains(DVec3::new(1.5, 0.0, 0.0)));
        assert!(!holed.contains(DVec3::new(0.0, 0.0, 2.0)));
        // The winding number degrades gracefully: near-1 deep inside.
        assert!(holed.winding_number(DVec3::ZERO) > 0.9);
    }

    #[test]
    fn containment_mode_survives_serde() {
        let m = cube().with_containment(Containment::Winding);
        let m2: TriMesh = serde_json::from_str(&serde_json::to_string(&m).unwrap()).unwrap();
        assert_eq!(m2.containment(), Containment::Winding);
    }
}
