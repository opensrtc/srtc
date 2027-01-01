//! Per-query cost of mesh tracking vs the analytic CSG twin.
//!
//! Adjoint electron transport on a STEP-imported scene measured >50x slower
//! than on CSG, and the cause was not established — an earlier write-up blamed
//! O(triangles) winding evaluation, but the hierarchical approximation for that
//! already exists. Total runtime is (queries per history) x (cost per query),
//! and the two are separable: this measures the second in isolation, on the
//! *same* shape in both representations, with no physics in the loop.
//!
//! Run it for numbers rather than pass/fail — **serially**, because the phase
//! counters below are process-global statics and parallel tests pollute each
//! other's readings (a parallel run reported 3.6 probes/query where the true
//! figure is 1.00):
//!
//! ```text
//! cargo test -p geometry --release --test mesh_query_cost -- --include-ignored --nocapture --test-threads=1
//! ```
//!
//! Only the growth with triangle count is asserted; the other tables are
//! diagnostics and are `#[ignore]`d.

use std::sync::Arc;
use std::time::Instant;

use geometry::{DVec3, Geometry, Region, RegionNode, Sense, Surface, TriMesh};

const RADIUS: f64 = 20.0;
const WORLD: f64 = 25.0;

/// Closed lat-long sphere of `RADIUS`, ~2*nu*nv triangles.
fn sphere_mesh(nu: usize, nv: usize) -> TriMesh {
    let mut vertices = Vec::new();
    for iv in 0..=nv {
        let theta = std::f64::consts::PI * iv as f64 / nv as f64;
        for iu in 0..nu {
            let phi = 2.0 * std::f64::consts::PI * iu as f64 / nu as f64;
            vertices.push(
                DVec3::new(
                    theta.sin() * phi.cos(),
                    theta.sin() * phi.sin(),
                    theta.cos(),
                ) * RADIUS,
            );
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
    TriMesh::new(vertices, triangles)
}

/// Solid sphere inside a vacuum world — identical region structure either way,
/// so only the surface representation differs.
fn geometry_with_solid(solid: Surface) -> Geometry {
    let surfaces = vec![Surface::Pz(1.0e30), solid, Surface::So(WORLD)];
    let regions = vec![
        Region {
            id: 0,
            name: "part".into(),
            material_id: 1,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: RegionNode::Halfspace {
                surface_id: 1,
                sense: Sense::Negative,
            },
        },
        Region {
            id: 1,
            name: "gap".into(),
            material_id: 0,
            density: None,
            importance: 1.0,
            is_void: true,
            is_world: false,
            tree: RegionNode::Intersection(vec![
                RegionNode::Halfspace {
                    surface_id: 1,
                    sense: Sense::Positive,
                },
                RegionNode::Halfspace {
                    surface_id: 2,
                    sense: Sense::Negative,
                },
            ]),
        },
        Region {
            id: 2,
            name: "world".into(),
            material_id: 0,
            density: None,
            importance: 0.0,
            is_world: true,
            is_void: false,
            tree: RegionNode::Halfspace {
                surface_id: 2,
                sense: Sense::Positive,
            },
        },
    ];
    Geometry::new(surfaces, regions, Vec::new())
}

/// Deterministic 32-bit PRNG — the query stream must be identical across
/// representations or the comparison is meaningless.
struct Lcg(u64);
impl Lcg {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 33) as u32) as f64 / (u32::MAX as f64)
    }
}

/// Query stream shaped like transport: a point and a direction, reused for both
/// `which_region` and `distance_to_boundary`. Points are spread through the
/// solid and the surrounding gap, so the surface-touching voxels that force the
/// exact path get exercised rather than avoided.
fn stream(n: usize) -> Vec<(DVec3, DVec3)> {
    let mut rng = Lcg(0xBEEF_1234);
    (0..n)
        .map(|_| {
            let r = RADIUS * 1.2 * rng.unit().cbrt();
            let ct = 2.0 * rng.unit() - 1.0;
            let st = (1.0 - ct * ct).max(0.0).sqrt();
            let ph = 2.0 * std::f64::consts::PI * rng.unit();
            let p = DVec3::new(st * ph.cos(), st * ph.sin(), ct) * r;
            let dct = 2.0 * rng.unit() - 1.0;
            let dst = (1.0 - dct * dct).max(0.0).sqrt();
            let dph = 2.0 * std::f64::consts::PI * rng.unit();
            (p, DVec3::new(dst * dph.cos(), dst * dph.sin(), dct))
        })
        .collect()
}

/// (ns per which_region, ns per distance_to_boundary)
fn measure(g: &Geometry, s: &[(DVec3, DVec3)]) -> (f64, f64) {
    // Warm the lazily built acceleration structures out of the timed section.
    for (p, _) in s.iter().take(64) {
        std::hint::black_box(g.which_region(*p));
    }

    let t0 = Instant::now();
    let mut regions = Vec::with_capacity(s.len());
    for (p, _) in s {
        regions.push(std::hint::black_box(g.which_region(*p)));
    }
    let which_ns = t0.elapsed().as_nanos() as f64 / s.len() as f64;

    let t1 = Instant::now();
    let mut hits = 0usize;
    for ((p, d), r) in s.iter().zip(&regions) {
        if let Some(r) = r {
            let h = g.distance_to_boundary(*p, *d, *r);
            if h.distance.is_finite() {
                hits += 1;
            }
        }
    }
    let dist_ns = t1.elapsed().as_nanos() as f64 / s.len() as f64;
    std::hint::black_box(hits);
    (which_ns, dist_ns)
}

#[test]
fn mesh_query_cost_against_csg_and_triangle_count() {
    let s = stream(20_000);

    let csg = geometry_with_solid(Surface::So(RADIUS));
    let (c_which, c_dist) = measure(&csg, &s);

    println!(
        "\nper-query cost, solid sphere r={RADIUS}, {} queries",
        s.len()
    );
    println!(
        "{:<22} {:>10} {:>14} {:>10}",
        "representation", "which_region", "dist_to_bound", "vs CSG"
    );
    println!(
        "{:<22} {:>9.0}ns {:>13.0}ns {:>10}",
        "CSG (So)", c_which, c_dist, "1.0x"
    );

    let mut results = Vec::new();
    for (nu, nv) in [(16, 8), (48, 24), (96, 48), (192, 96)] {
        let mesh = sphere_mesh(nu, nv);
        let tris = mesh.triangles().len();
        let g = geometry_with_solid(Surface::Mesh(Arc::new(mesh)));
        let (m_which, m_dist) = measure(&g, &s);
        println!(
            "{:<22} {:>9.0}ns {:>13.0}ns {:>9.1}x",
            format!("mesh {tris} tris"),
            m_which,
            m_dist,
            (m_which + m_dist) / (c_which + c_dist)
        );
        results.push((tris, m_which, m_dist));
    }

    // Growth from the smallest to the largest mesh, at 144x the triangles.
    let (t_lo, w_lo, d_lo) = results[0];
    let (t_hi, w_hi, d_hi) = results[results.len() - 1];
    let growth = (w_hi + d_hi) / (w_lo + d_lo);
    println!(
        "\n{}x triangles ({t_lo} -> {t_hi}) costs {growth:.2}x per query\n",
        t_hi / t_lo
    );

    // Sanity only — the table is the point, and absolute timings vary with load.
    assert!(
        c_which > 0.0 && c_dist > 0.0,
        "CSG timing collapsed to zero"
    );
    assert!(
        growth < 20.0,
        "per-query cost grew {growth:.2}x for {}x the triangles — far more than a \
         BVH's logarithm, so it is not being used on this path",
        t_hi / t_lo
    );
}

/// Small sphere of `r` centred at `c`, ~2*nu*nv triangles.
fn sphere_at(c: DVec3, r: f64, nu: usize, nv: usize) -> TriMesh {
    let mut vertices = Vec::new();
    for iv in 0..=nv {
        let theta = std::f64::consts::PI * iv as f64 / nv as f64;
        for iu in 0..nu {
            let phi = 2.0 * std::f64::consts::PI * iu as f64 / nu as f64;
            vertices.push(
                c + DVec3::new(
                    theta.sin() * phi.cos(),
                    theta.sin() * phi.sin(),
                    theta.cos(),
                ) * r,
            );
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
    TriMesh::new(vertices, triangles)
}

/// `n_parts` separate mesh regions on a lattice, plus a vacuum region that
/// complements every one of them — the exact shape `srtc-cad emit-deck`
/// produces (`561 0 1 2 … 560 -561` on the Scania truck).
fn scene_with_parts(n_parts: usize, nu: usize, nv: usize) -> Geometry {
    let per_side = (n_parts as f64).cbrt().ceil() as usize;
    let spacing = 5.0;
    let offset = spacing * (per_side.saturating_sub(1)) as f64 * 0.5;

    let mut surfaces = vec![Surface::Pz(1.0e30)];
    for i in 0..n_parts {
        let (ix, iy, iz) = (
            i % per_side,
            (i / per_side) % per_side,
            i / (per_side * per_side),
        );
        let c = DVec3::new(
            ix as f64 * spacing - offset,
            iy as f64 * spacing - offset,
            iz as f64 * spacing - offset,
        );
        surfaces.push(Surface::Mesh(Arc::new(sphere_at(c, 1.5, nu, nv))));
    }
    let world_sid = surfaces.len() as u32;
    surfaces.push(Surface::So(WORLD * 2.0));

    let mut regions: Vec<Region> = (0..n_parts)
        .map(|i| Region {
            id: i,
            name: format!("part{i}"),
            material_id: 1,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: RegionNode::Halfspace {
                surface_id: i + 1,
                sense: Sense::Negative,
            },
        })
        .collect();
    // Vacuum between parts: outside every part, inside the world.
    let mut gap: Vec<RegionNode> = (0..n_parts)
        .map(|i| RegionNode::Halfspace {
            surface_id: i + 1,
            sense: Sense::Positive,
        })
        .collect();
    gap.push(RegionNode::Halfspace {
        surface_id: world_sid as usize,
        sense: Sense::Negative,
    });
    regions.push(Region {
        id: n_parts,
        name: "gap".into(),
        material_id: 0,
        density: None,
        importance: 1.0,
        is_void: true,
        is_world: false,
        tree: RegionNode::Intersection(gap),
    });
    regions.push(Region {
        id: n_parts + 1,
        name: "world".into(),
        material_id: 0,
        density: None,
        importance: 0.0,
        is_void: false,
        is_world: true,
        tree: RegionNode::Halfspace {
            surface_id: world_sid as usize,
            sense: Sense::Positive,
        },
    });
    Geometry::new(surfaces, regions, Vec::new())
}

/// Scene-complexity term: how query cost scales with the *number of placed
/// parts*, the second contributor the tessellation sweep above does not isolate.
/// The truck costs more than its triangle count alone predicts (>1040 s at
/// 2.1 M triangles vs ~200 s at 66 k), and it carries 560 regions.
#[test]
#[ignore = "diagnostic: prints timings, asserts nothing"]
fn query_cost_against_part_count() {
    let s = stream(20_000);
    let (nu, nv) = (16, 8); // 256 triangles per part

    println!("\nper-query cost vs part count (256 tris each, gap complements all)");
    println!(
        "{:<10} {:>10} {:>12} {:>14} {:>10}",
        "parts", "tris", "which_region", "dist_to_bound", "vs 1 part"
    );
    let mut base = 0.0;
    for (i, n) in [1usize, 8, 64, 216, 512].into_iter().enumerate() {
        let g = scene_with_parts(n, nu, nv);
        let (w, d) = measure(&g, &s);
        if i == 0 {
            base = w + d;
        }
        println!(
            "{:<10} {:>10} {:>11.0}ns {:>13.0}ns {:>9.1}x",
            n,
            n * 2 * nu * nv,
            w,
            d,
            (w + d) / base
        );
    }
    println!();
}

/// `n_parts` spheres on a lattice spanning a fixed extent, with the tessellation
/// budget *split* between them so the total triangle count stays constant.
fn scene_fixed_budget(n_parts: usize, nu: usize, nv: usize) -> Geometry {
    let per_side = (n_parts as f64).cbrt().round() as usize;
    // Fixed occupied extent (~28 cm across) regardless of how it is subdivided.
    let radius = 28.0 / (2.2 * per_side as f64);
    let spacing = 2.2 * radius;
    let offset = spacing * (per_side.saturating_sub(1)) as f64 * 0.5;

    let mut surfaces = vec![Surface::Pz(1.0e30)];
    for i in 0..n_parts {
        let (ix, iy, iz) = (
            i % per_side,
            (i / per_side) % per_side,
            i / (per_side * per_side),
        );
        let c = DVec3::new(
            ix as f64 * spacing - offset,
            iy as f64 * spacing - offset,
            iz as f64 * spacing - offset,
        );
        surfaces.push(Surface::Mesh(Arc::new(sphere_at(c, radius, nu, nv))));
    }
    let world_sid = surfaces.len() as u32;
    surfaces.push(Surface::So(WORLD * 2.0));

    let mut regions: Vec<Region> = (0..n_parts)
        .map(|i| Region {
            id: i,
            name: format!("part{i}"),
            material_id: 1,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: RegionNode::Halfspace {
                surface_id: i + 1,
                sense: Sense::Negative,
            },
        })
        .collect();
    let mut gap: Vec<RegionNode> = (0..n_parts)
        .map(|i| RegionNode::Halfspace {
            surface_id: i + 1,
            sense: Sense::Positive,
        })
        .collect();
    gap.push(RegionNode::Halfspace {
        surface_id: world_sid as usize,
        sense: Sense::Negative,
    });
    regions.push(Region {
        id: n_parts,
        name: "gap".into(),
        material_id: 0,
        density: None,
        importance: 1.0,
        is_void: true,
        is_world: false,
        tree: RegionNode::Intersection(gap),
    });
    regions.push(Region {
        id: n_parts + 1,
        name: "world".into(),
        material_id: 0,
        density: None,
        importance: 0.0,
        is_void: false,
        is_world: true,
        tree: RegionNode::Halfspace {
            surface_id: world_sid as usize,
            sense: Sense::Positive,
        },
    });
    Geometry::new(surfaces, regions, Vec::new())
}

/// The decisive isolation: **constant triangle budget, constant occupied volume,
/// only the number of regions varies.** The sweep above grows parts and
/// triangles together and so cannot separate them.
#[test]
#[ignore = "diagnostic: prints timings, asserts nothing"]
fn query_cost_against_part_count_at_fixed_triangle_budget() {
    let s = stream(20_000);
    // (parts, nu, nv) chosen so 2*nu*nv*parts == 55 296 throughout.
    let cases = [
        (1usize, 192usize, 144usize),
        (8, 72, 48),
        (64, 24, 18),
        (216, 16, 8),
    ];

    println!("\nper-query cost vs part count at a FIXED 55 296-triangle budget");
    println!(
        "{:<8} {:>12} {:>10} {:>12} {:>14} {:>10}",
        "parts", "tris/part", "total", "which_region", "dist_to_bound", "vs 1 part"
    );
    let mut base = 0.0;
    let mut last = 0.0;
    for (i, (n, nu, nv)) in cases.into_iter().enumerate() {
        let g = scene_fixed_budget(n, nu, nv);
        let (w, d) = measure(&g, &s);
        if i == 0 {
            base = w + d;
        }
        last = w + d;
        println!(
            "{:<8} {:>12} {:>10} {:>11.0}ns {:>13.0}ns {:>9.1}x",
            n,
            2 * nu * nv,
            2 * nu * nv * n,
            w,
            d,
            (w + d) / base
        );
    }
    println!(
        "\n216x the regions, same triangles: {:.1}x per-query cost\n",
        last / base
    );
}

/// Where the region-count cost actually goes, using the in-tree counters.
/// Constant triangle budget as above, so only region count varies.
///
/// `WALK_*` are process-global: run with `--test-threads=1` or the other tests
/// in this file will inflate every column.
#[test]
#[ignore = "diagnostic: prints timings, asserts nothing"]
fn region_cost_breakdown_by_phase() {
    use std::sync::atomic::Ordering::Relaxed;
    let s = stream(20_000);
    let cases = [
        (1usize, 192usize, 144usize),
        (8, 72, 48),
        (64, 24, 18),
        (216, 16, 8),
    ];

    println!("\ndistance_to_boundary breakdown vs part count (fixed 55 296 triangles)");
    println!(
        "{:<8} {:>12} {:>12} {:>12} {:>12} {:>10}",
        "parts", "candidates", "seeding", "probes", "probe time", "probes/q"
    );
    for (n, nu, nv) in cases {
        let g = scene_fixed_budget(n, nu, nv);
        for (p, _) in s.iter().take(64) {
            std::hint::black_box(g.which_region(*p));
        }
        let regions: Vec<_> = s.iter().map(|(p, _)| g.which_region(*p)).collect();

        geometry::WALK_CAND_NS.store(0, Relaxed);
        geometry::WALK_SEED_NS.store(0, Relaxed);
        geometry::WALK_PROBE_NS.store(0, Relaxed);
        geometry::WALK_PROBES.store(0, Relaxed);
        for ((p, d), r) in s.iter().zip(&regions) {
            if let Some(r) = r {
                std::hint::black_box(g.distance_to_boundary(*p, *d, *r));
            }
        }
        let per = |v: u64| v as f64 / s.len() as f64;
        println!(
            "{:<8} {:>10.0}ns {:>10.0}ns {:>12} {:>10.0}ns {:>10.2}",
            n,
            per(geometry::WALK_CAND_NS.load(Relaxed)),
            per(geometry::WALK_SEED_NS.load(Relaxed)),
            geometry::WALK_PROBES.load(Relaxed),
            per(geometry::WALK_PROBE_NS.load(Relaxed)),
            per(geometry::WALK_PROBES.load(Relaxed)),
        );
    }
    println!();
}

/// Phase breakdown for the *tessellation* term, the counterpart to
/// `region_cost_breakdown_by_phase`. One part, triangle count varying, so any
/// growth is ray-vs-triangle work rather than scene structure.
///
/// `WALK_*` are process-global: run with `--test-threads=1`.
#[test]
#[ignore = "diagnostic: prints timings, asserts nothing"]
fn tessellation_cost_breakdown_by_phase() {
    use std::sync::atomic::Ordering::Relaxed;
    let s = stream(20_000);

    println!("\ndistance_to_boundary breakdown vs triangle count (one part)");
    println!(
        "{:<14} {:>12} {:>12} {:>12} {:>10} {:>14}",
        "representation", "candidates", "seeding", "probe time", "probes/q", "of which parity"
    );
    let run = |label: String, g: Geometry| {
        for (p, _) in s.iter().take(64) {
            std::hint::black_box(g.which_region(*p));
        }
        let regions: Vec<_> = s.iter().map(|(p, _)| g.which_region(*p)).collect();
        geometry::WALK_CAND_NS.store(0, Relaxed);
        geometry::WALK_SEED_NS.store(0, Relaxed);
        geometry::WALK_PROBE_NS.store(0, Relaxed);
        geometry::WALK_PROBES.store(0, Relaxed);
        geometry::CONTAIN_PARITY_NS.store(0, Relaxed);
        for ((p, d), r) in s.iter().zip(&regions) {
            if let Some(r) = r {
                std::hint::black_box(g.distance_to_boundary(*p, *d, *r));
            }
        }
        let per = |v: u64| v as f64 / s.len() as f64;
        println!(
            "{:<14} {:>10.0}ns {:>10.0}ns {:>10.0}ns {:>10.2} {:>12.0}ns",
            label,
            per(geometry::WALK_CAND_NS.load(Relaxed)),
            per(geometry::WALK_SEED_NS.load(Relaxed)),
            per(geometry::WALK_PROBE_NS.load(Relaxed)),
            per(geometry::WALK_PROBES.load(Relaxed)),
            per(geometry::CONTAIN_PARITY_NS.load(Relaxed)),
        );
    };
    run("CSG".into(), geometry_with_solid(Surface::So(RADIUS)));
    for (nu, nv) in [(16, 8), (48, 24), (96, 48), (192, 96)] {
        let mesh = sphere_mesh(nu, nv);
        let tris = mesh.triangles().len();
        run(
            format!("mesh {tris}"),
            geometry_with_solid(Surface::Mesh(Arc::new(mesh))),
        );
    }
    println!();
}

/// `safety_distance` — the third geometry query on the transport hot path
/// (`src/mc3d/track.rs`), and the one the sweeps above miss.
///
/// It scans **every** surface linearly, with only a per-mesh AABB early reject.
/// A controlled A/B showed a 2.3x `distance_to_boundary` win buying just 3.5%
/// of electron transport wall time, which puts boundary queries at ~6% of
/// runtime and means the mesh penalty lives somewhere else. This is the
/// candidate.
#[test]
#[ignore = "diagnostic: prints timings, asserts nothing"]
fn safety_distance_cost_against_part_count() {
    let s = stream(4_000);
    println!("\nsafety_distance vs part count (256 tris each)");
    println!(
        "{:<10} {:>12} {:>14} {:>10}",
        "parts", "tris", "per call", "vs 1 part"
    );
    let mut base = 0.0;
    for (i, n) in [1usize, 8, 64, 216, 512].into_iter().enumerate() {
        let g = scene_with_parts(n, 16, 8);
        for (p, _) in s.iter().take(32) {
            std::hint::black_box(g.safety_distance(*p));
        }
        let t0 = Instant::now();
        for (p, _) in &s {
            std::hint::black_box(g.safety_distance(*p));
        }
        let ns = t0.elapsed().as_nanos() as f64 / s.len() as f64;
        if i == 0 {
            base = ns;
        }
        println!(
            "{:<10} {:>12} {:>12.0}ns {:>9.1}x",
            n,
            n * 256,
            ns,
            ns / base
        );
    }
    println!();
}
