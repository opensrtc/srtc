// Seeds are written as `0x5eed_<n>` -- readable as "seed n", which is the point.
// Clippy would regroup them into `0x0005_eed1` and lose that.
#![allow(clippy::unusual_byte_groupings)]

//! TLAS equivalence fuzzing: the accelerated `which_region` /
//! `distance_to_boundary` must return *exactly* what the linear reference
//! scans return, on randomized geometries mixing bounded primitives,
//! unbounded/complement regions, and mesh solids.

use std::sync::Arc;

use geometry::{DVec3, Geometry, Region, RegionNode, Sense, Surface, TriMesh};

/// Deterministic LCG so failures reproduce.
struct Rng(u64);
impl Rng {
    fn next_f64(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 11) as f64) / ((1u64 << 53) as f64)
    }
    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next_f64()
    }
    fn unit_vec(&mut self) -> DVec3 {
        loop {
            let v = DVec3::new(
                self.range(-1.0, 1.0),
                self.range(-1.0, 1.0),
                self.range(-1.0, 1.0),
            );
            let l = v.length();
            if l > 1e-3 && l <= 1.0 {
                return v / l;
            }
        }
    }
}

fn cube_mesh(center: DVec3, half: f64) -> TriMesh {
    let mut vertices = Vec::new();
    for z in [-half, half] {
        for y in [-half, half] {
            for x in [-half, half] {
                vertices.push(center + DVec3::new(x, y, z));
            }
        }
    }
    let quads: [[u32; 4]; 6] = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    let mut triangles = Vec::new();
    for q in quads {
        triangles.push([q[0], q[1], q[2]]);
        triangles.push([q[0], q[2], q[3]]);
    }
    TriMesh::new(vertices, triangles)
}

fn region(id: usize, name: &str, tree: RegionNode, is_world: bool) -> Region {
    Region {
        id,
        name: name.into(),
        material_id: if is_world { 0 } else { 1 },
        density: None,
        importance: if is_world { 0.0 } else { 1.0 },
        is_void: false,
        is_world,
        tree,
    }
}

fn neg(surface_id: usize) -> RegionNode {
    RegionNode::Halfspace {
        surface_id,
        sense: Sense::Negative,
    }
}

/// Randomized scene: `n` primitive solids (spheres/boxes/mesh cubes, possibly
/// overlapping — id-order resolution is part of what we're testing), one
/// hollow region with a complement, a vacuum gap, and a world sphere.
fn random_geometry(rng: &mut Rng, n: usize) -> Geometry {
    let mut surfaces = vec![Surface::Pz(1.0e30)]; // index-0 placeholder
    let mut regions = Vec::new();

    for i in 0..n {
        let c = DVec3::new(
            rng.range(-8.0, 8.0),
            rng.range(-8.0, 8.0),
            rng.range(-8.0, 8.0),
        );
        let r = rng.range(0.4, 1.6);
        let kind = (rng.next_f64() * 3.0) as usize;
        let sid = surfaces.len();
        surfaces.push(match kind {
            0 => Surface::Sph {
                cx: c.x,
                cy: c.y,
                cz: c.z,
                r,
            },
            1 => Surface::Rpp {
                xmin: c.x - r,
                xmax: c.x + r,
                ymin: c.y - r,
                ymax: c.y + r,
                zmin: c.z - r,
                zmax: c.z + r,
            },
            _ => Surface::Mesh(Arc::new(cube_mesh(c, r * 0.8))),
        });
        regions.push(region(
            regions.len(),
            &format!("solid_{i}"),
            neg(sid),
            false,
        ));
    }

    // Hollow shell via complement: inside outer sphere AND NOT inside inner.
    let outer = surfaces.len();
    surfaces.push(Surface::Sph {
        cx: 0.0,
        cy: 0.0,
        cz: 0.0,
        r: 11.0,
    });
    let inner = surfaces.len();
    surfaces.push(Surface::Sph {
        cx: 0.0,
        cy: 0.0,
        cz: 0.0,
        r: 10.5,
    });
    regions.push(region(
        regions.len(),
        "shell",
        RegionNode::Intersection(vec![
            neg(outer),
            RegionNode::Complement(Box::new(neg(inner))),
        ]),
        false,
    ));

    // Vacuum gap: inside inner sphere, outside everything solid — expressed as
    // just `-inner` and relying on lower-id regions winning overlaps (which
    // exercises the ordering semantics).
    regions.push(region(regions.len(), "gap", neg(inner), false));

    // World: outside the outer sphere (unbounded region → always-check list).
    regions.push(region(
        regions.len(),
        "world",
        RegionNode::Halfspace {
            surface_id: outer,
            sense: Sense::Positive,
        },
        true,
    ));

    Geometry::new(surfaces, regions, Vec::new())
}

#[test]
fn which_region_matches_linear_reference() {
    let mut rng = Rng(0x5eed_1);
    for scene in 0..6 {
        let g = random_geometry(&mut rng, 3 + scene * 7);
        for _ in 0..2000 {
            let p = DVec3::new(
                rng.range(-12.0, 12.0),
                rng.range(-12.0, 12.0),
                rng.range(-12.0, 12.0),
            );
            assert_eq!(
                g.which_region(p),
                g.which_region_linear(p),
                "scene {scene}, point {p:?}"
            );
        }
    }
}

#[test]
fn distance_to_boundary_matches_linear_reference() {
    let mut rng = Rng(0x5eed_2);
    for scene in 0..6 {
        let g = random_geometry(&mut rng, 3 + scene * 7);
        for _ in 0..400 {
            let p = DVec3::new(
                rng.range(-9.0, 9.0),
                rng.range(-9.0, 9.0),
                rng.range(-9.0, 9.0),
            );
            let dir = rng.unit_vec();
            let Some(start) = g.which_region(p) else {
                continue;
            };
            let a = g.distance_to_boundary(p, dir, start);
            let b = g.distance_to_boundary_linear(p, dir, start);
            assert_eq!(
                a.distance.to_bits(),
                b.distance.to_bits(),
                "scene {scene}, {p:?} {dir:?}"
            );
            assert_eq!(a.surface_id, b.surface_id, "scene {scene}, {p:?} {dir:?}");
            assert_eq!(
                a.next_region_id, b.next_region_id,
                "scene {scene}, {p:?} {dir:?}"
            );
            assert_eq!(a.surface_normal, b.surface_normal, "scene {scene}");
        }
    }
}

#[test]
fn full_boundary_walks_match_linear_reference() {
    let mut rng = Rng(0x5eed_3);
    let g = random_geometry(&mut rng, 25);
    for _ in 0..200 {
        let dir = rng.unit_vec();
        let mut pos = -dir * rng.range(9.0, 10.0);
        let Some(mut region) = g.which_region(pos) else {
            continue;
        };
        for _step in 0..64 {
            let fast = g.distance_to_boundary(pos, dir, region);
            let slow = g.distance_to_boundary_linear(pos, dir, region);
            assert_eq!(fast.distance.to_bits(), slow.distance.to_bits());
            assert_eq!(fast.next_region_id, slow.next_region_id);
            if !fast.distance.is_finite() {
                break;
            }
            pos += dir * fast.distance;
            match fast.next_region_id {
                Some(next) if !g.regions[next].is_world => region = next,
                _ => break,
            }
        }
    }
}

/// Scaling smoke test (not a correctness gate): run with
/// `cargo test -p geometry --release --test accel_equivalence -- --ignored --nocapture`.
#[test]
#[ignore]
fn bench_boundary_walks_at_scale() {
    let mut rng = Rng(0x5eed_b);
    for n in [50usize, 500, 2000] {
        let g = random_geometry(&mut rng, n);
        let rays: Vec<(DVec3, DVec3)> = (0..500)
            .map(|_| {
                let d = rng.unit_vec();
                (-d * 9.5, d)
            })
            .collect();
        let walk = |fast: bool| {
            let start = std::time::Instant::now();
            let mut crossings = 0usize;
            for &(mut pos, dir) in &rays {
                let Some(mut region) = g.which_region(pos) else {
                    continue;
                };
                for _ in 0..64 {
                    let hit = if fast {
                        g.distance_to_boundary(pos, dir, region)
                    } else {
                        g.distance_to_boundary_linear(pos, dir, region)
                    };
                    if !hit.distance.is_finite() {
                        break;
                    }
                    crossings += 1;
                    pos += dir * hit.distance;
                    match hit.next_region_id {
                        Some(next) if !g.regions[next].is_world => region = next,
                        _ => break,
                    }
                }
            }
            (start.elapsed(), crossings)
        };
        let (t_fast, c_fast) = walk(true);
        let (t_slow, c_slow) = walk(false);
        assert_eq!(c_fast, c_slow);
        println!(
            "{n:>5} regions: accel {:>10.2?}  linear {:>10.2?}  speedup {:>6.1}x  ({c_fast} crossings)",
            t_fast,
            t_slow,
            t_slow.as_secs_f64() / t_fast.as_secs_f64()
        );
    }
}

#[test]
fn invalidate_accel_picks_up_mutations() {
    let mut rng = Rng(0x5eed_4);
    let mut g = random_geometry(&mut rng, 4);
    let p = DVec3::new(20.0, 0.0, 0.0); // outside the world sphere? no — world is unbounded positive halfspace
    assert_eq!(g.which_region(p), g.which_region_linear(p));

    // Graft a new solid where the gap was and re-query.
    let sid = g.surfaces.len();
    g.surfaces.push(Surface::Sph {
        cx: 0.0,
        cy: 0.0,
        cz: 9.0,
        r: 0.9,
    });
    let id = g.regions.len();
    g.regions.insert(0, region(id, "grafted", neg(sid), false));
    g.invalidate_accel();
    let q = DVec3::new(0.0, 0.0, 9.0);
    assert_eq!(
        g.which_region(q),
        Some(0),
        "grafted region must win at its centre"
    );
    assert_eq!(g.which_region(q), g.which_region_linear(q));
}
