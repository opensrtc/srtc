//! CSG-vs-STEP ray-trace parity.
//!
//! For spheres and cubes (solid and shells of varying wall thickness) this
//! generates a *real* STEP file via the OCCT shim, imports it through the full
//! srtc-cad pipeline to a mesh, and casts a structured **180 polar × 360
//! azimuthal** ray fan from the centre outward. The per-ray traversed-thickness
//! distribution through the imported mesh must match the analytic CSG twin
//! (`Sph`/`Rpp`), so an imported part shields identically to the equivalent CSG
//! part.
//!
//! Heavy: builds a static OpenCASCADE on first compile. Nothing depends on
//! srtc-cad, so ordinary `cargo build`/CI never touch it — run explicitly:
//!
//! ```text
//! cargo test -p srtc-cad --release --test raytrace_csg_vs_step
//! ```

use std::sync::Arc;

use geometry::{DVec3, Geometry, Region, RegionNode, Sense, Surface, TriMesh};
use srtc_cad::artifact::read_geometry_h5;
use srtc_cad::ffi;
use srtc_cad::importer::{import, ImportOptions};

const N_POLAR: usize = 180;
const N_AZIMUTH: usize = 360;

// ── ray fan ────────────────────────────────────────────────────────────────

/// A structured polar×azimuth direction fan. Bin *centres* are used so no ray
/// lands on a pole (θ=0/π) or the φ=0 seam, avoiding degenerate grazes of mesh
/// triangle edges that sit in symmetry planes.
fn structured_dirs(n_polar: usize, n_azimuth: usize) -> Vec<DVec3> {
    let mut dirs = Vec::with_capacity(n_polar * n_azimuth);
    for i in 0..n_polar {
        let theta = std::f64::consts::PI * (i as f64 + 0.5) / n_polar as f64;
        let (st, ct) = theta.sin_cos();
        for j in 0..n_azimuth {
            let phi = 2.0 * std::f64::consts::PI * (j as f64 + 0.5) / n_azimuth as f64;
            let (sp, cp) = phi.sin_cos();
            dirs.push(DVec3::new(st * cp, st * sp, ct));
        }
    }
    dirs
}

/// Geometric path length spent in the part (region 0) walking from `origin`
/// along `dir` to the world boundary — i.e. the material thickness that ray
/// traverses. Mirrors the boundary walk used by the transport engines.
fn chord_in_part(g: &Geometry, origin: DVec3, dir: DVec3) -> f64 {
    let mut region = match g.which_region(origin) {
        Some(r) => r,
        None => return 0.0,
    };
    let mut pos = origin;
    let mut total = 0.0;
    for _ in 0..128 {
        let hit = g.distance_to_boundary(pos, dir, region);
        if !hit.distance.is_finite() {
            break;
        }
        if region == 0 {
            total += hit.distance;
        }
        pos += dir * hit.distance;
        match hit.next_region_id {
            Some(next) if !g.regions[next].is_world => region = next,
            _ => break,
        }
    }
    total
}

// ── geometry assembly ──────────────────────────────────────────────────────

/// Wrap a part (its surfaces + region-0 CSG node) in a vacuum gap and a world
/// sphere of radius `world_r`. The gap is the *complement* of the part inside
/// the world, so the three regions tile space exactly for any part shape
/// (solid or hollow shell).
fn wrap_part(mut part_surfaces: Vec<Surface>, part_node: RegionNode, world_r: f64) -> Geometry {
    // Surface 0 is a finite placeholder (index-0 convention; must stay finite so
    // serde/round-trips don't choke). Part surfaces occupy ids 1.., world last.
    let mut surfaces = vec![Surface::Pz(1.0e30)];
    surfaces.append(&mut part_surfaces);
    let world_id = surfaces.len();
    surfaces.push(Surface::So(world_r));

    let inside_world = RegionNode::Halfspace {
        surface_id: world_id,
        sense: Sense::Negative,
    };
    let regions = vec![
        Region {
            id: 0,
            name: "part".into(),
            material_id: 1,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: part_node.clone(),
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
                inside_world,
                RegionNode::Complement(Box::new(part_node)),
            ]),
        },
        Region {
            id: 2,
            name: "world".into(),
            material_id: 0,
            density: None,
            importance: 0.0,
            is_void: false,
            is_world: true,
            tree: RegionNode::Halfspace {
                surface_id: world_id,
                sense: Sense::Positive,
            },
        },
    ];
    Geometry::new(surfaces, regions, Vec::new())
}

fn inside(id: usize) -> RegionNode {
    RegionNode::Halfspace {
        surface_id: id,
        sense: Sense::Negative,
    }
}
fn outside(id: usize) -> RegionNode {
    RegionNode::Halfspace {
        surface_id: id,
        sense: Sense::Positive,
    }
}

/// Analytic CSG twin: solid (thickness 0) or concentric shell of `kind`
/// ("sphere"|"cube") with outer size `outer` and wall `thickness` (cm).
fn csg_geometry(kind: &str, outer: f64, thickness: f64, world_r: f64) -> Geometry {
    let outer_surf = |size: f64| -> Surface {
        match kind {
            "sphere" => Surface::Sph {
                cx: 0.0,
                cy: 0.0,
                cz: 0.0,
                r: size,
            },
            "cube" => Surface::Rpp {
                xmin: -size,
                xmax: size,
                ymin: -size,
                ymax: size,
                zmin: -size,
                zmax: size,
            },
            _ => panic!("unknown kind {kind}"),
        }
    };
    if thickness <= 0.0 {
        wrap_part(vec![outer_surf(outer)], inside(1), world_r)
    } else {
        // region 0 = inside(outer) ∧ outside(inner)
        let node = RegionNode::Intersection(vec![inside(1), outside(2)]);
        wrap_part(
            vec![outer_surf(outer), outer_surf(outer - thickness)],
            node,
            world_r,
        )
    }
}

/// Real STEP → imported mesh geometry for the same shape. Sizes are cm; STEP is
/// authored in mm (native).
fn step_mesh_geometry(
    kind: &str,
    outer: f64,
    thickness: f64,
    world_r: f64,
    opts: &ImportOptions,
) -> Geometry {
    let dir = tempfile::tempdir().unwrap();
    let step = dir.path().join("part.step");
    ffi::write_primitive_step(step.to_str().unwrap(), kind, outer * 10.0, thickness * 10.0)
        .expect("write STEP");
    let out = dir.path().join("out");
    let report = import(&step, &out, opts).expect("import STEP");
    assert_eq!(report.totals.parts, 1, "expected a single imported part");

    let parts = read_geometry_h5(&out.join("geometry.h5")).expect("read artifact");
    assert_eq!(parts.len(), 1);
    let (_id, _name, m) = &parts[0];
    // Importer emits cm; convert to geometry::TriMesh.
    let verts: Vec<DVec3> = m
        .vertices
        .iter()
        .map(|v| DVec3::new(v[0], v[1], v[2]))
        .collect();
    let mesh = TriMesh::new(verts, m.triangles.clone());
    wrap_part(vec![Surface::Mesh(Arc::new(mesh))], inside(1), world_r)
}

// ── distribution stats ─────────────────────────────────────────────────────

struct Dist {
    mean: f64,
    min: f64,
    max: f64,
    /// Sorted samples, for percentile comparison.
    sorted: Vec<f64>,
}

fn distribution(g: &Geometry, dirs: &[DVec3]) -> Dist {
    let mut v: Vec<f64> = dirs
        .iter()
        .map(|&d| chord_in_part(g, DVec3::ZERO, d))
        .collect();
    let mean = v.iter().sum::<f64>() / v.len() as f64;
    v.sort_by(f64::total_cmp);
    Dist {
        mean,
        min: *v.first().unwrap(),
        max: *v.last().unwrap(),
        sorted: v,
    }
}

fn percentile(sorted: &[f64], q: f64) -> f64 {
    let idx = ((sorted.len() as f64 - 1.0) * q).round() as usize;
    sorted[idx.min(sorted.len() - 1)]
}

// ── the parity assertion ───────────────────────────────────────────────────

/// Import a STEP `kind` at `outer`/`thickness` (cm) and assert its 180×360
/// thickness distribution matches the CSG twin within `tol` (relative, on the
/// mean and matched percentiles).
fn assert_parity(kind: &str, outer: f64, thickness: f64, tol: f64, opts: &ImportOptions) {
    let world_r = outer * 2.0 + 1.0;
    let dirs = structured_dirs(N_POLAR, N_AZIMUTH);

    let csg = distribution(&csg_geometry(kind, outer, thickness, world_r), &dirs);
    let step = distribution(
        &step_mesh_geometry(kind, outer, thickness, world_r, opts),
        &dirs,
    );

    let label = format!(
        "{kind} outer={outer} thickness={thickness} ({}x{} rays)",
        N_POLAR, N_AZIMUTH
    );

    // Non-trivial distribution: every centred ray must traverse material.
    assert!(csg.min > 0.0, "{label}: CSG min thickness is zero");
    assert!(
        step.min > 0.0,
        "{label}: STEP min thickness is zero (mesh leak/crack?)"
    );

    let rel = |a: f64, b: f64| (a - b).abs() / b.max(1e-12);
    assert!(
        rel(step.mean, csg.mean) < tol,
        "{label}: mean STEP {:.5} vs CSG {:.5} (rel {:.3e} > {tol:.0e})",
        step.mean,
        csg.mean,
        rel(step.mean, csg.mean),
    );
    for q in [0.01, 0.10, 0.50, 0.90, 0.99] {
        let (a, b) = (percentile(&step.sorted, q), percentile(&csg.sorted, q));
        assert!(
            rel(a, b) < tol,
            "{label}: p{:.0} STEP {:.5} vs CSG {:.5} (rel {:.3e} > {tol:.0e})",
            q * 100.0,
            a,
            b,
            rel(a, b),
        );
    }
    // Tessellated mesh is inscribed in the analytic surface, so it can only come
    // up short, never overshoot (beyond a tiny numerical margin).
    assert!(
        step.max <= csg.max * (1.0 + 1e-6),
        "{label}: STEP max {:.5} exceeds CSG max {:.5}",
        step.max,
        csg.max,
    );

    eprintln!(
        "{label}: CSG mean/min/max = {:.4}/{:.4}/{:.4} · STEP = {:.4}/{:.4}/{:.4}",
        csg.mean, csg.min, csg.max, step.mean, step.min, step.max
    );
}

// Fine tessellation so the inscribed-mesh sphere tracks the analytic surface
// tightly. Cubes have planar faces and mesh essentially exactly regardless.
fn fine_opts() -> ImportOptions {
    ImportOptions {
        lin_defl_mm: 0.02,
        ang_defl_deg: 3.0,
        ..Default::default()
    }
}

// ── cubes: planar faces mesh (near-)exactly ────────────────────────────────

#[test]
fn cube_solid_thickness_distribution_matches_csg() {
    assert_parity("cube", 1.0, 0.0, 1e-3, &fine_opts());
}

#[test]
fn cube_shells_thickness_distribution_matches_csg() {
    let opts = fine_opts();
    for thickness in [0.2, 0.5] {
        assert_parity("cube", 1.0, thickness, 1e-3, &opts);
    }
}

// ── spheres: inscribed tessellation, ~sub-% at fine deflection ─────────────

#[test]
fn sphere_solid_thickness_distribution_matches_csg() {
    assert_parity("sphere", 1.0, 0.0, 0.01, &fine_opts());
}

#[test]
fn sphere_shells_thickness_distribution_matches_csg() {
    let opts = fine_opts();
    for thickness in [0.2, 0.5] {
        assert_parity("sphere", 1.0, thickness, 0.02, &opts);
    }
}
