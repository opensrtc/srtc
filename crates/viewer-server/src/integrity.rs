//! Geometry integrity checks for the GUI: model mass estimation and CSG/mesh
//! overlap detection.
//!
//! Both numbers help verify an import (a STEP part or a hand-built deck):
//!  - **Volumetric mass** — Monte-Carlo point-in-region, overlap-aware: a shared
//!    volume counts once, for the region [`crate::shapes::overlap_order`] gives it
//!    to, which is also the region a run transports there.
//!  - **Raytrace mass** — an independent 4π r²-weighted cross-check; agrees with the
//!    volumetric total when the model is clean/watertight.

use std::path::Path;

use anyhow::Result;
use geometry::{Aabb, DVec3, DetectorKind, Geometry, RegionNode, Surface};
use serde::Serialize;

use crate::scene::scene_bounds;
use crate::shapes::UserShape;

/// One overlapping region pair, with names resolved for display.
#[derive(Debug, Clone, Serialize)]
pub struct OverlapView {
    pub region_a: usize,
    pub region_b: usize,
    pub name_a: String,
    pub name_b: String,
    pub overlap_cm3: f64,
    /// The region that keeps the shared volume (`region_a` or `region_b`).
    pub owner: usize,
    /// Position of each region in the request's `shapes`; `None` for a cell of
    /// the base deck. The user can choose the owner only between two shapes.
    pub shape_a: Option<usize>,
    pub shape_b: Option<usize>,
    /// Same material at the same density, so the choice cannot change a dose.
    pub same_material: bool,
}

/// Per-region overlap-resolved mass row.
#[derive(Debug, Clone, Serialize)]
pub struct RegionMassView {
    pub region_id: usize,
    pub name: String,
    pub material_id: usize,
    pub material_name: String,
    pub density_g_cm3: f64,
    pub volume_cm3: f64,
    pub mass_g: f64,
    /// For STEP/mesh regions: the exact analytic mesh volume [cm³] (signed-volume
    /// of the imported triangles), independent of the voxel sampling in
    /// `volume_cm3`. Lets the UI cross-check the mesh mass representation against
    /// the sampled/raytraced mass, the way CSG volumes are exact. `None` for CSG.
    pub mesh_volume_cm3: Option<f64>,
}

/// Full integrity report returned to the browser.
#[derive(Debug, Clone, Serialize)]
pub struct IntegrityModel {
    pub regions: Vec<RegionMassView>,
    pub total_mass_g: f64,
    pub samples: usize,
    pub overlaps: Vec<OverlapView>,
    pub has_overlaps: bool,
    /// Independent 4π raytrace mass cross-check [g].
    pub raytrace_mass_g: f64,
    pub raytrace_n_rays: usize,
    pub raytrace_origin: [f64; 3],
    /// Partial mass per octant (symmetry / mesh-leak indicator); sums to the mass.
    pub raytrace_per_octant_g: [f64; 8],
}

/// Compute masses + overlaps for a base deck plus GUI shapes.
///
/// `origin` seeds the raytrace estimator (defaults to the first point detector,
/// else the model centre — it must be inside the model). `samples` / `n_rays`
/// trade accuracy for time.
pub fn check_integrity(
    base_text: Option<&str>,
    base_dir: Option<&Path>,
    shapes: &[UserShape],
    origin: Option<[f64; 3]>,
    samples: usize,
    n_rays: usize,
) -> Result<IntegrityModel> {
    let build = crate::scene::cached_geometry_build(base_text, base_dir, shapes)?;
    let (geometry, metas) = (&build.geometry, &build.metas);

    // Each region at its own density [g/cm³]: two cells of one material may
    // differ (a solid part and a foam).
    let density = |region: &geometry::Region| metas.get(region.id).map_or(0.0, |m| m.density);

    let n_base = geometry.regions.len() - shapes.len().min(geometry.regions.len());
    let order = crate::shapes::overlap_order(geometry.regions.len(), shapes);
    let mut rank = vec![0usize; order.len()];
    for (r, &id) in order.iter().enumerate() {
        rank[id] = r;
    }

    let samples = samples.clamp(20_000, 4_000_000);
    let report = geometry.estimate_mass_volumetric_by_region(&density, samples, &order);

    let region_name = |id: usize| -> String {
        geometry
            .regions
            .get(id)
            .map(|r| r.name.clone())
            .unwrap_or_else(|| format!("region {id}"))
    };
    let material_name = |id: usize| -> String {
        metas
            .get(id)
            .map(|m| m.material_name.clone())
            .unwrap_or_default()
    };

    let regions: Vec<RegionMassView> = report
        .regions
        .iter()
        .map(|r| RegionMassView {
            region_id: r.region_id,
            name: region_name(r.region_id),
            material_id: r.material_id,
            material_name: material_name(r.region_id),
            density_g_cm3: r.density_g_cm3,
            volume_cm3: r.volume_cm3,
            mass_g: r.mass_g,
            mesh_volume_cm3: region_mesh_volume_cm3(geometry, r.region_id),
        })
        .collect();

    let overlaps: Vec<OverlapView> = report
        .overlaps
        .iter()
        .map(|o| OverlapView {
            region_a: o.region_a,
            region_b: o.region_b,
            name_a: region_name(o.region_a),
            name_b: region_name(o.region_b),
            overlap_cm3: o.overlap_volume_cm3,
            owner: if rank[o.region_a] < rank[o.region_b] {
                o.region_a
            } else {
                o.region_b
            },
            shape_a: o.region_a.checked_sub(n_base),
            shape_b: o.region_b.checked_sub(n_base),
            same_material: {
                let (a, b) = (&geometry.regions[o.region_a], &geometry.regions[o.region_b]);
                a.material_id == b.material_id && density(a) == density(b)
            },
        })
        .collect();

    // Raytrace cross-check from an interior origin.
    let bounds = scene_bounds(geometry);
    let ray_origin = origin
        .map(|o| DVec3::new(o[0], o[1], o[2]))
        .or_else(|| first_point_detector(geometry))
        .unwrap_or_else(|| aabb_center(&bounds));
    let n_rays = n_rays.clamp(200, 200_000);
    // The ray walk takes the first matching region, so trace a copy listed in
    // overlap order: both estimates then weigh the same model.
    let mut ordered = geometry.clone();
    crate::shapes::reorder_by_overlap(&mut ordered, shapes);
    let ordered_density =
        |region: &geometry::Region| metas.get(order[region.id]).map_or(0.0, |m| m.density);
    let ray = ordered.estimate_mass_raytrace_by_region(ray_origin, n_rays, &ordered_density);

    Ok(IntegrityModel {
        has_overlaps: !overlaps.is_empty(),
        regions,
        total_mass_g: report.total_mass_g,
        samples: report.samples,
        overlaps,
        raytrace_mass_g: ray.mass_g,
        raytrace_n_rays: ray.n_rays,
        raytrace_origin: ray.origin,
        raytrace_per_octant_g: ray.per_octant_g,
    })
}

fn first_point_detector(geometry: &Geometry) -> Option<DVec3> {
    geometry.detectors.iter().find_map(|d| match d.kind {
        DetectorKind::Point { position } => Some(position),
        _ => None,
    })
}

/// Exact analytic volume [cm³] of a mesh region — the `|signed volume|` of the
/// first `Surface::Mesh` referenced in the region's CSG tree. `None` for regions
/// built only from analytic surfaces (their `volume_cm3` is already exact).
fn region_mesh_volume_cm3(geometry: &Geometry, region_id: usize) -> Option<f64> {
    let region = geometry.regions.get(region_id)?;
    let mut out = None;
    find_mesh_volume(&region.tree, geometry, &mut out);
    out
}

fn find_mesh_volume(node: &RegionNode, geometry: &Geometry, out: &mut Option<f64>) {
    if out.is_some() {
        return;
    }
    match node {
        RegionNode::Halfspace { surface_id, .. } => {
            if let Some(Surface::Mesh(m)) = geometry.surfaces.get(*surface_id) {
                *out = Some(m.signed_volume().abs());
            }
        }
        RegionNode::Intersection(children) | RegionNode::Union(children) => {
            for c in children {
                find_mesh_volume(c, geometry, out);
            }
        }
        RegionNode::Complement(c) => find_mesh_volume(c, geometry, out),
    }
}

fn aabb_center(a: &Aabb) -> DVec3 {
    DVec3::new(
        0.5 * (a.min[0] + a.max[0]),
        0.5 * (a.min[1] + a.max[1]),
        0.5 * (a.min[2] + a.max[2]),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    // Iron core r<5 (m1), water shell 5<r<10 (m3), void beyond.
    const DECK: &str = "\
1 SO 5
2 SO 10
10 1 -7.874 -1 imp=1.0
20 3 -1.0 1 -2 imp=1.0
30 0 2 imp=0.0
";

    #[test]
    fn shell_deck_mass_no_overlap() {
        let m =
            check_integrity(Some(DECK), None, &[], Some([0.0, 0.0, 0.0]), 200_000, 4000).unwrap();
        assert!(
            !m.has_overlaps,
            "clean shell has no overlaps: {:?}",
            m.overlaps
        );
        let v_core = 4.0 / 3.0 * std::f64::consts::PI * 125.0;
        let v_shell = 4.0 / 3.0 * std::f64::consts::PI * (1000.0 - 125.0);
        let expected = v_core * 7.874 + v_shell * 1.0;
        let rel = (m.total_mass_g - expected).abs() / expected;
        assert!(
            rel < 0.03,
            "volumetric total {} vs {expected}",
            m.total_mass_g
        );
        // Independent raytrace method should agree.
        let rel_ray = (m.raytrace_mass_g - expected).abs() / expected;
        assert!(
            rel_ray < 0.03,
            "raytrace total {} vs {expected}",
            m.raytrace_mass_g
        );
    }

    #[test]
    fn overlapping_shape_is_flagged_and_not_double_counted() {
        // Add a dense box overlapping the core; expect an overlap + a corrected
        // total (the shape, higher priority, owns the shared volume).
        let shapes = vec![UserShape::Box {
            center: [0.0, 0.0, 0.0],
            size: [4.0, 4.0, 4.0],
            rotation: None,
            thickness: 0.0,
            material_id: 9,
            density: 3.0,
            name: Some("addshield".into()),
            overlap_priority: 0,
            void: false,
        }];
        let m = check_integrity(
            Some(DECK),
            None,
            &shapes,
            Some([0.0, 0.0, 0.0]),
            300_000,
            2000,
        )
        .unwrap();
        assert!(m.has_overlaps, "box inside core must overlap");
        assert!(
            m.overlaps
                .iter()
                .any(|o| (o.overlap_cm3 - 64.0).abs() < 4.0),
            "the 4 cm cube lies wholly inside the core: {:?}",
            m.overlaps
        );
        // Core less the cube, shell, cube: 7476 g. Counting the cube's volume
        // twice would give 7980 g.
        let ball = |r: f64| 4.0 / 3.0 * std::f64::consts::PI * r.powi(3);
        let want = (ball(5.0) - 64.0) * 7.874 + (ball(10.0) - ball(5.0)) + 64.0 * 3.0;
        assert!(
            (m.total_mass_g / want - 1.0).abs() < 0.03,
            "mass {} g, expected {want}",
            m.total_mass_g
        );
    }

    /// The mass check, the ray preview and the run deck must agree on who keeps
    /// a shared volume, whichever way the user chose.
    #[test]
    fn mass_rays_and_run_deck_agree_on_the_owner() {
        let ball = |x: f64, density: f64, overlap_priority: i32| UserShape::Sphere {
            center: [x, 0.0, 0.0],
            radius: 2.0,
            thickness: 0.0,
            material_id: 9,
            density,
            name: None,
            overlap_priority,
            void: false,
        };
        // Iron core, water shell, void, world. The balls sit in the core, so a
        // base cell takes part as well.
        const DECK: &str = "1 SO 5\n2 SO 10\n3 SO 12\n10 1 -7.874 -1 imp=1.0\n\
                            20 3 -1.0 1 -2 imp=1.0\n30 0 2 -3 imp=1.0\n40 0 3 imp=0.0\n";
        for (pa, pb, owner_shape) in [(0, 0, 0), (0, 1, 1), (2, 1, 0)] {
            let shapes = [ball(-1.0, 2.0, pa), ball(1.0, 5.0, pb)];
            let m =
                check_integrity(Some(DECK), None, &shapes, Some([0.0; 3]), 200_000, 4000).unwrap();
            let pair = m
                .overlaps
                .iter()
                .find(|o| o.shape_a == Some(0) && o.shape_b == Some(1))
                .expect("the balls overlap");
            assert_eq!(pair.owner, 4 + owner_shape);
            assert!(!pair.same_material, "same material, two densities");
            // A shape always replaces the deck cell under it.
            for o in m.overlaps.iter().filter(|o| o.shape_a.is_none()) {
                assert!(o.shape_b.is_some() && o.owner == o.region_b);
            }
            let rel = (m.raytrace_mass_g - m.total_mass_g).abs() / m.total_mass_g;
            assert!(rel < 0.03, "raytrace mass off by {rel}");

            let along_x = |g: &Geometry, density: fn(&geometry::Region) -> f64| {
                let dirs = [DVec3::new(1.0, 0.0, 0.0)];
                g.slant_depths_from_point_by_region(DVec3::ZERO, &dirs, &density, 256)[0]
                    .total_areal_density_g_cm2()
            };
            // From the centre along +x: 1 cm shared, 2 cm of ball b, 2 cm of
            // iron, 5 cm of water.
            let shared = if owner_shape == 0 { 2.0 } else { 5.0 };
            let expected = shared + 2.0 * 5.0 + 2.0 * 7.874 + 5.0;
            let deck = crate::deck::emit_deck(Some(DECK), &shapes).unwrap();
            let run = geometry::parse_geometry(&deck).unwrap();
            let got = along_x(&run, |r| match r.density {
                Some(geometry::CellDensity::Mass(d)) => d,
                _ => 0.0,
            });
            assert!(
                (got - expected).abs() < 1e-6,
                "run deck {got} vs {expected}\n{deck}"
            );
            let rays =
                crate::rays::trace_rays(Some(DECK), None, &shapes, Some([0.0; 3]), 20_000, None)
                    .unwrap();
            let px = rays
                .rays
                .iter()
                .min_by(|a, b| (a.dir[0] - 1.0).abs().total_cmp(&(b.dir[0] - 1.0).abs()))
                .unwrap();
            assert!(
                (px.total_g_cm2 - expected).abs() < 0.02,
                "ray preview {} vs {expected}",
                px.total_g_cm2
            );
        }
    }
}
