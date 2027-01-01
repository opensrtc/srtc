//! MCNP CSG ray-trace: RPP cube parity and multi-cell layered stack.

#![cfg(feature = "geometry_3d")]

use std::str::FromStr;

use glam::DVec3;
use srtc_rs::io::{
    parse_novice_deck, GeometryConfig, McnpGeometryConfig, RaytraceGeometry, ShieldLayer,
};
use srtc_rs::physics::MaterialKind;
use srtc_rs::raytrace::{DoseDepthCurve, McnpRaytraceModel, RaytraceRunner};

const CUBE_DECK: &str = r#"
SPECTRUM PARTICLE=PROTON
  100.0 1.0
END_SPECTRUM
SHIELD MATERIAL=AL THICKNESS_G_CM2=1.3495
DETECTOR MATERIAL=SI THICKNESS_CM=0.01
MCNP_GEOMETRY BEGIN
1  182 -2.6989  -1           imp:n=1
2  0          1           imp:n=0
c
1  RPP -0.5 0.5 -0.5 0.5 -0.5 0.5
END
RAYTRACE N_AZIMUTH=72 N_POLAR=36 GEOMETRY=MCNP
"#;

const LAYERED_DECK: &str = r#"
SPECTRUM PARTICLE=PROTON
  100.0 1.0
END_SPECTRUM
SHIELD MATERIAL=AL THICKNESS_G_CM2=1.0
DETECTOR MATERIAL=SI THICKNESS_CM=0.01
SURFACES
1  RPP -0.5 0.5 -0.5 0.5 -0.5 0.5
2  PZ 0.0
END
CELLS
1  182 -2.6989  -1 -2
2  27  -8.96   -1  2
3  0          1
END
RAYTRACE GEOMETRY=MCNP
"#;

fn al_geom() -> GeometryConfig {
    GeometryConfig {
        shield_material: MaterialKind::Al,
        detector_material: MaterialKind::Si,
        detector_thickness_cm: 0.01,
        layers: vec![ShieldLayer {
            order: 1,
            material: MaterialKind::Al,
            thickness_g_cm2: 1.3495,
        }],
        material_densities: Default::default(),
        detector_material_name: "SI".into(),
    }
}

#[test]
fn parses_mcnp_geometry_from_deck() {
    let cfg = parse_novice_deck(CUBE_DECK).unwrap();
    let mcnp = cfg.mcnp_geometry.as_ref().unwrap();
    assert!(mcnp.inline_text.contains("RPP"));
    assert_eq!(
        cfg.raytrace.as_ref().unwrap().geometry,
        RaytraceGeometry::Mcnp
    );
}

#[test]
fn mcnp_rpp_cube_matches_analytic_runner() {
    let cfg = parse_novice_deck(CUBE_DECK).unwrap();
    let rt = cfg.raytrace.as_ref().unwrap();
    let curve = DoseDepthCurve::linear_identity();
    let runner = RaytraceRunner::from_config(
        rt,
        &cfg.geometry,
        &cfg.geometry.layers,
        Some(&curve),
        cfg.mcnp_geometry.as_ref(),
        None,
    )
    .unwrap();
    let result = runner.run().unwrap();

    // Every traced chord against the closed form, h/max|nᵢ|, which shares no
    // code with the tracer. The tracer's surface nudge leaves ~3e-10 g/cm².
    let rho = MaterialKind::Al.density_g_cm3();
    let model = McnpRaytraceModel::from_config(cfg.mcnp_geometry.as_ref().unwrap(), None).unwrap();
    let rays = runner.grid.weighted_directions();
    assert_eq!(rays.len(), 72 * 36);
    let (mut weight, mut sum) = (0.0, 0.0);
    for ray in &rays {
        let n = ray.direction.abs();
        let expected = 0.5 * rho / n.x.max(n.y).max(n.z);
        let traced = model
            .path_depth(DVec3::ZERO, ray.direction, &cfg.geometry)
            .total_g_cm2;
        assert!(
            (traced - expected).abs() < 1e-8,
            "direction {n}: traced {traced} g/cm², chord {expected}"
        );
        weight += ray.solid_angle_weight;
        sum += ray.solid_angle_weight * expected;
    }
    assert!(
        (result.mean_depth_g_cm2 - sum / weight).abs() < 1e-8,
        "runner mean {} g/cm², {} from the chords",
        result.mean_depth_g_cm2,
        sum / weight
    );
}

#[test]
fn mcnp_offset_detector_shorter_path() {
    let mcnp = McnpGeometryConfig {
        inline_text: r#"
1  182 -2.6989  -1 imp:n=1
2  0          1 imp:n=0
c
1  RPP -0.5 0.5 -0.5 0.5 -0.5 0.5
"#
        .into(),
        file: None,
        material_map: Default::default(),
    };
    let model = McnpRaytraceModel::from_config(&mcnp, None).unwrap();
    let geom = al_geom();
    let center = model.path_depth(DVec3::ZERO, DVec3::X, &geom);
    let offset = model.path_depth(DVec3::new(0.2, 0.0, 0.0), DVec3::X, &geom);
    // Exact chords: 0.5 cm and 0.3 cm of Al. Measured 2026-11-28 both 2.7e-10
    // g/cm² short (the tracker's surface nudge); was a bare `offset < center`.
    let rho = MaterialKind::Al.density_g_cm3();
    assert!(
        (center.total_g_cm2 - 0.5 * rho).abs() < 1e-8,
        "{}",
        center.total_g_cm2
    );
    assert!(
        (offset.total_g_cm2 - 0.3 * rho).abs() < 1e-8,
        "{}",
        offset.total_g_cm2
    );
}

#[test]
fn mcnp_layered_al_cu_two_segments() {
    let cfg = parse_novice_deck(LAYERED_DECK).unwrap();
    let model = McnpRaytraceModel::from_config(cfg.mcnp_geometry.as_ref().unwrap(), None).unwrap();
    let path = model.path_depth(DVec3::new(0.0, 0.0, -0.01), DVec3::Z, &cfg.geometry);
    assert_eq!(path.segments.len(), 2);
    assert_eq!(path.segments[0].material, MaterialKind::Al);
    assert_eq!(
        path.segments[1].material,
        MaterialKind::from_str("copper").unwrap()
    );
    // Hand calculation along +z from z = −0.01: 0.01 cm of Al to the PZ 0
    // plane, then 0.5 cm of Cu to the RPP face. The cell cards carry the
    // compendium densities; `mcnp_cell_density_overrides_the_compendium` has
    // one that does not.
    let rho = |m: MaterialKind| cfg.geometry.density_g_cm3(&m.to_string(), m);
    let copper = MaterialKind::from_str("copper").unwrap();
    let (al, cu) = (0.01 * rho(MaterialKind::Al), 0.5 * rho(copper));
    assert!(
        (path.segments[0].thickness_g_cm2 / al - 1.0).abs() < 1e-6,
        "Al segment {} g/cm², expected {al}",
        path.segments[0].thickness_g_cm2
    );
    assert!(
        (path.segments[1].thickness_g_cm2 / cu - 1.0).abs() < 1e-6,
        "Cu segment {} g/cm², expected {cu}",
        path.segments[1].thickness_g_cm2
    );
    assert!((path.total_g_cm2 / (al + cu) - 1.0).abs() < 1e-6);
}

/// An MCNP cell's own density card sets that cell's areal density, over the
/// material's (compendium, or a `MATERIAL … DENSITY_G_CM3=` card): a 1.0 g/cm³
/// aluminium foam cell is traced at 1.0, not 2.70 (#39).
#[test]
fn mcnp_cell_density_overrides_the_compendium() {
    let deck = LAYERED_DECK.replace("1  182 -2.6989  -1 -2", "1  182 -1.0  -1 -2");
    let cfg = parse_novice_deck(&deck).unwrap();
    let model = McnpRaytraceModel::from_config(cfg.mcnp_geometry.as_ref().unwrap(), None).unwrap();
    let path = model.path_depth(DVec3::new(0.0, 0.0, -0.01), DVec3::Z, &cfg.geometry);
    let al = path.segments[0].thickness_g_cm2;
    assert!(
        (al / 0.01 - 1.0).abs() < 1e-6,
        "0.01 cm of a 1.0 g/cm³ cell traced as {al} g/cm² ({:.4} g/cm³)",
        al / 0.01
    );
}
