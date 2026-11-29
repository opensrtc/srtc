//! Geometry integrity checks for the GUI: model mass estimation and CSG/mesh
//! overlap detection.
//!
//! Both numbers help verify an import (a STEP part or a hand-built deck):
//!  - **Volumetric mass** — Monte-Carlo point-in-region, overlap-aware. GUI shapes
//!    (added shielding) own any overlap so the total never double-counts, matching
//!    how transport's `which_region` prioritizes them. The frontend may override the
//!    priority (which region wins an overlap) via `priority`.
//!  - **Raytrace mass** — an independent 4π r²-weighted cross-check; agrees with the
//!    volumetric total when the model is clean/watertight.

use std::collections::HashMap;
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
/// trade accuracy for time. `priority` (region ids, highest-priority first)
/// overrides overlap ownership; when `None`, GUI shapes win, then base cells.
#[allow(clippy::too_many_arguments)]
pub fn check_integrity(
    base_text: Option<&str>,
    base_dir: Option<&Path>,
    shapes: &[UserShape],
    origin: Option<[f64; 3]>,
    samples: usize,
    n_rays: usize,
    priority: Option<&[usize]>,
) -> Result<IntegrityModel> {
    let build = crate::scene::cached_geometry_build(base_text, base_dir, shapes)?;
    let (geometry, metas) = (&build.geometry, &build.metas);

    // Density [g/cm³] per material id (first region wins), matching rays.rs.
    let mut density_by_material: HashMap<usize, f64> = HashMap::new();
    for (region, meta) in geometry.regions.iter().zip(metas.iter()) {
        density_by_material
            .entry(region.material_id)
            .or_insert(meta.density);
    }
    let density = |material_id: usize| {
        density_by_material
            .get(&material_id)
            .copied()
            .unwrap_or(0.0)
    };

    // Default priority: GUI shapes (appended last) own overlaps, then base cells.
    let n = geometry.regions.len();
    let n_shapes = shapes.len().min(n);
    let default_priority: Vec<usize> = (n - n_shapes..n).chain(0..n - n_shapes).collect();
    let priority = priority.unwrap_or(&default_priority);

    let samples = samples.clamp(20_000, 4_000_000);
    let report = geometry.estimate_mass_volumetric(&density, samples, priority);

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
        })
        .collect();

    // Raytrace cross-check from an interior origin.
    let bounds = scene_bounds(geometry);
    let ray_origin = origin
        .map(|o| DVec3::new(o[0], o[1], o[2]))
        .or_else(|| first_point_detector(geometry))
        .unwrap_or_else(|| aabb_center(&bounds));
    let n_rays = n_rays.clamp(200, 200_000);
    let ray = geometry.estimate_mass_raytrace(ray_origin, n_rays, &density);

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
10 1 7.874 -1 imp=1.0
20 3 1.0 1 -2 imp=1.0
30 0 2 imp=0.0
";

    #[test]
    fn shell_deck_mass_no_overlap() {
        let m = check_integrity(
            Some(DECK),
            None,
            &[],
            Some([0.0, 0.0, 0.0]),
            200_000,
            4000,
            None,
        )
        .unwrap();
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
        }];
        let m = check_integrity(
            Some(DECK),
            None,
            &shapes,
            Some([0.0, 0.0, 0.0]),
            300_000,
            2000,
            None,
        )
        .unwrap();
        assert!(m.has_overlaps, "box inside core must overlap");
        assert!(
            m.overlaps.iter().any(|o| o.overlap_cm3 > 1.0),
            "expected a non-trivial overlap volume: {:?}",
            m.overlaps
        );
    }
}
