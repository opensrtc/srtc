//! MCNP CSG geometry integration for ray-trace path depth.
//!
//! Wraps the standalone [`geometry`] crate (surfaces, cells, ray walking) and
//! maps region segments onto [`RayPathDepth`] for the dose/spectrum estimators.

use anyhow::{Context, Result};
use glam::DVec3;

use crate::cell_density::cell_density_g_cm3;
use crate::io::{GeometryConfig, McnpGeometryConfig};
use crate::physics::MaterialKind;

use super::path::{standoff, MaterialSegment, RayPathDepth};

/// Parsed MCNP geometry ready for ray-trace queries.
#[derive(Debug, Clone)]
pub struct McnpRaytraceModel {
    pub geometry: geometry::Geometry,
    pub material_map: std::collections::HashMap<usize, MaterialKind>,
}

impl McnpRaytraceModel {
    pub fn from_config(
        config: &McnpGeometryConfig,
        deck_dir: Option<&std::path::Path>,
    ) -> Result<Self> {
        let text = config
            .resolved_text(deck_dir)
            .context("MCNP geometry text is empty (set MCNP_GEOMETRY FILE= or BEGIN/END block)")?;
        let mut geometry = geometry::parse_geometry(&text)
            .map_err(|e| anyhow::anyhow!("MCNP geometry parse error: {e}"))?;
        // MESH cards reference srtc-cad geometry.h5 artifacts relative to the
        // deck directory (same convention as MCNP_GEOMETRY FILE=).
        let base_dir = deck_dir.unwrap_or_else(|| std::path::Path::new("."));
        geometry::resolve_mesh_refs(&mut geometry, base_dir)
            .map_err(|e| anyhow::anyhow!("MCNP geometry mesh load error: {e}"))?;
        let model = Self {
            geometry,
            material_map: config.material_map.clone(),
        };
        // An unknown material would be traced as empty space.
        crate::cell_materials::require_cell_materials(&model.geometry, |id| {
            model.material_map.contains_key(&id)
        })?;
        crate::cell_materials::require_written_densities(&text, &model.geometry, |id| {
            model.resolve_material(id)
        })?;
        // An atom density needs its material's composition: find out now, not
        // on the first ray.
        for region in &model.geometry.regions {
            if let Some(material) = model.resolve_material(region.material_id) {
                cell_density_g_cm3(region.density, material, material.density_g_cm3())
                    .with_context(|| region.name.replace('_', " "))?;
            }
        }
        Ok(model)
    }

    /// True if point `p` lies inside the 0-based region index `region_id`.
    pub fn point_in_region(&self, p: DVec3, region_id: usize) -> bool {
        self.geometry
            .regions
            .get(region_id)
            .is_some_and(|r| r.tree.contains(p, &self.geometry.surfaces))
    }

    /// Slant areal depth along a ray from `origin` in direction `dir`.
    pub fn path_depth(
        &self,
        origin: DVec3,
        dir: DVec3,
        geometry_config: &GeometryConfig,
    ) -> RayPathDepth {
        // The cell card's density, else the material's (compendium, or a
        // `MATERIAL … DENSITY_G_CM3=` card).
        let density = |region: &geometry::Region| -> f64 {
            let Some(material) = self.resolve_material(region.material_id) else {
                return 0.0;
            };
            let material_rho = geometry_config.density_g_cm3(&material.to_string(), material);
            cell_density_g_cm3(region.density, material, material_rho).unwrap_or(material_rho)
        };

        let path = self
            .geometry
            .trace_ray_by_region(origin, dir, &density, 256);

        let standoff = standoff(
            path.segments
                .iter()
                .map(|s| (s.geometric_length, s.areal_density_g_cm2)),
        );
        let mut segments = Vec::new();
        for seg in &path.segments {
            if seg.areal_density_g_cm2 <= 0.0 {
                continue;
            }
            let Some(material) = self.resolve_material(seg.material_id) else {
                continue;
            };
            segments.push(MaterialSegment {
                material,
                thickness_g_cm2: seg.areal_density_g_cm2,
            });
        }
        RayPathDepth::from_segments(segments).with_standoff(standoff)
    }

    fn resolve_material(&self, material_id: usize) -> Option<MaterialKind> {
        if material_id == 0 {
            return None;
        }
        if let Some(kind) = self.material_map.get(&material_id) {
            return Some(*kind);
        }
        // `from_config` has refused any other number that does not resolve.
        u16::try_from(material_id)
            .ok()
            .and_then(|id| MaterialKind::from_id(id).ok())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::McnpGeometryConfig;
    use crate::raytrace::analytic::{
        cube_face_normal_thickness_g_cm2, cube_slant_thickness_from_direction,
    };
    use std::str::FromStr;

    const CUBE_DECK: &str = r#"
1  182 -2.6989  -1           imp:n=1   $ Al cube (material id = Al)
2  0          1           imp:n=0   $ outside world
c
1  RPP -0.5 0.5 -0.5 0.5 -0.5 0.5
"#;

    const LAYERED_DECK: &str = r#"
1  182 -2.6989  -1 -2        imp:n=1   $ Al z < 0
2  27  -8.96   -1  2        imp:n=1   $ Cu z > 0
3  0          1           imp:n=0   $ outside
c
1  RPP -0.5 0.5 -0.5 0.5 -0.5 0.5
2  PZ 0.0
"#;

    fn al_geom() -> GeometryConfig {
        GeometryConfig {
            shield_material: MaterialKind::Al,
            detector_material: MaterialKind::Si,
            detector_thickness_cm: 0.01,
            layers: vec![],
            material_densities: Default::default(),
            detector_material_name: "SI".into(),
        }
    }

    fn model(deck: &str) -> McnpRaytraceModel {
        let cfg = McnpGeometryConfig {
            inline_text: deck.to_string(),
            file: None,
            material_map: Default::default(),
        };
        McnpRaytraceModel::from_config(&cfg, None).unwrap()
    }

    #[test]
    fn rpp_cube_matches_analytic_center() {
        let m = model(CUBE_DECK);
        let rho = MaterialKind::Al.density_g_cm3();
        let half = 0.5;
        let dir = DVec3::new(0.3, 0.4, (1.0 - 0.3_f64.powi(2) - 0.4_f64.powi(2)).sqrt());
        let analytic = cube_slant_thickness_from_direction(dir, half, rho);
        let path = m.path_depth(DVec3::ZERO, dir, &al_geom());
        assert!(
            (path.total_g_cm2 - analytic).abs() < 1e-9,
            "mcnp {:.6} vs analytic {analytic:.6}",
            path.total_g_cm2
        );
        assert_eq!(path.segments.len(), 1);
        assert_eq!(path.segments[0].material, MaterialKind::Al);
    }

    #[test]
    fn rpp_cube_face_normal_matches_analytic() {
        let m = model(CUBE_DECK);
        let rho = MaterialKind::Al.density_g_cm3();
        let tau_face = cube_face_normal_thickness_g_cm2(0.5, rho);
        let path = m.path_depth(DVec3::ZERO, DVec3::Z, &al_geom());
        assert!((path.total_g_cm2 - tau_face).abs() < 1e-9);
    }

    #[test]
    fn offset_detector_changes_path() {
        let m = model(CUBE_DECK);
        let rho = MaterialKind::Al.density_g_cm3();
        let center = m.path_depth(DVec3::ZERO, DVec3::X, &al_geom());
        let offset = m.path_depth(DVec3::new(0.2, 0.0, 0.0), DVec3::X, &al_geom());
        let half = 0.5;
        let expected_offset = cube_slant_thickness_from_direction(DVec3::X, half, rho) - 0.2 * rho; // shorter chord along +x from x=0.2
        assert!((offset.total_g_cm2 - expected_offset).abs() < 1e-6);
        assert!(offset.total_g_cm2 < center.total_g_cm2);
    }

    #[test]
    fn layered_al_cu_along_z() {
        let m = model(LAYERED_DECK);
        let geom = al_geom();
        // Start just below the z=0 interface so the origin lies in the Al cell.
        let path = m.path_depth(DVec3::new(0.0, 0.0, -0.01), DVec3::Z, &geom);
        assert_eq!(path.segments.len(), 2);
        assert_eq!(path.segments[0].material, MaterialKind::Al);
        assert_eq!(
            path.segments[1].material,
            MaterialKind::from_str("copper").unwrap()
        );
        let al_rho = MaterialKind::Al.density_g_cm3();
        let cu_rho = MaterialKind::from_str("copper").unwrap().density_g_cm3();
        let expected_al = 0.01 * al_rho;
        let expected_cu = 0.5 * cu_rho;
        assert!((path.segments[0].thickness_g_cm2 - expected_al).abs() < 1e-6);
        assert!((path.segments[1].thickness_g_cm2 - expected_cu).abs() < 1e-6);
    }
}
