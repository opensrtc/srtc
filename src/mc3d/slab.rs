//! CSG benchmark geometries for 1-D-equivalent Shield2Dose / OLTARIS comparisons.
//!
//! * [`build_shield_slab_geometry`] — slab stack along **+z** (void → Al → Si).
//! * [`build_spherical_al_shell_geometry`] — concentric Al shell around a central
//!   point detector with an external (4π) source region outside the shell.
//! * [`build_spherical_si_al_geometry`] — central Si sphere + Al shell + external
//!   source void (3D forward analogue of the 1-D Spherical4π stack).

use std::sync::Arc;

use geometry::{
    DVec3, Detector as GeoDetector, Geometry, Region, RegionNode, Sense, Surface, TriMesh,
};

/// Default lattice of small Si spheres for 3D forward shield comparisons.
#[derive(Debug, Clone, Copy)]
pub struct SiClusterParams {
    /// Radius of each silicon micro-sphere [cm].
    pub sphere_radius_cm: f64,
    /// Number of spheres along each Cartesian axis (`n³` total).
    pub lattice_n: usize,
    /// Center-to-center spacing of the cubic lattice [cm].
    pub lattice_pitch_cm: f64,
}

impl Default for SiClusterParams {
    fn default() -> Self {
        Self {
            sphere_radius_cm: 0.001,
            lattice_n: 5,
            lattice_pitch_cm: 0.003,
        }
    }
}

use crate::physics::MaterialKind;

/// How the silicon detector is represented in the slab CSG stack.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SiDetectorMode {
    /// 1D parity: point response at the Al exit face; no Si transport slab (void cavity).
    #[default]
    Thin,
    /// Legacy: 0.01 cm Si slab behind Al; adjoint births traverse Si before Al.
    Transport,
}

/// Region ids for the four-slab layout.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SlabLayout {
    pub source_region: usize,
    pub shield_region: usize,
    pub detector_region: usize,
    pub world_region: usize,
    /// Al shield exit plane (`Pz` between shield and downstream region).
    pub exit_surface_id: usize,
    /// Point at the centre of the silicon detector slab [cm].
    pub detector_position: DVec3,
}

fn neg(surface_id: usize) -> RegionNode {
    RegionNode::Halfspace {
        surface_id,
        sense: Sense::Negative,
    }
}

fn pos(surface_id: usize) -> RegionNode {
    RegionNode::Halfspace {
        surface_id,
        sense: Sense::Positive,
    }
}

/// Build a laterally infinite slab stack: source void, Al shield, Si detector, world.
///
/// * `shield_thickness_cm` — aluminum areal depth along +z [cm]
/// * `detector_thickness_cm` — silicon detector slab thickness [cm]
/// * `source_extent_cm` — extent of the source void behind the shield front (z ∈ (−extent, 0))
/// Build a laterally infinite slab stack with configurable Si detector geometry.
pub fn build_shield_slab_geometry_with_mode(
    shield_thickness_cm: f64,
    detector_thickness_cm: f64,
    source_extent_cm: f64,
    si_mode: SiDetectorMode,
) -> (Geometry, SlabLayout) {
    build_shield_slab_geometry_with_material(
        shield_thickness_cm,
        detector_thickness_cm,
        source_extent_cm,
        si_mode,
        MaterialKind::Al,
    )
}

/// [`build_shield_slab_geometry_with_mode`] with shield material **behind** the
/// detector as well as in front of it.
///
/// The plain slab ends at the detector: everything past it is the world, with
/// `importance: 0.0`, so a particle that leaves through the far face is killed.
/// For a forward calculation that is right — nothing comes back out of vacuum.
/// For an **adjoint** one it is a measurement artifact. A reverse history that
/// turns around and crosses the detector plane is gone, whereas in the geometry
/// production actually uses — a point detector at the centre of a solid sphere —
/// that same excursion passes through the centre, keeps scattering in material
/// on the other side, and can still work its way back to the source. Geant4's
/// sphere behaves the same way.
///
/// That difference showed up as 117 of 150 adjoint electrons at 0.3 MeV dying at
/// the detector plane (`docs/ADJOINT_ELECTRON_SINGLE_TRACK.md`), which left the
/// sub-MeV escape deficit unattributable: part physics, part harness, no way to
/// tell which. `backing_cm` closes that by putting the same shield material
/// behind the detector, so the only thing left to explain is transport.
///
/// `backing_cm <= 0` is exactly [`build_shield_slab_geometry_with_material`].
pub fn build_shield_slab_geometry_backed(
    shield_thickness_cm: f64,
    detector_thickness_cm: f64,
    source_extent_cm: f64,
    backing_cm: f64,
    shield_material: MaterialKind,
) -> (Geometry, SlabLayout) {
    if !(backing_cm > 0.0) {
        return build_shield_slab_geometry_with_material(
            shield_thickness_cm,
            detector_thickness_cm,
            source_extent_cm,
            SiDetectorMode::Thin,
            shield_material,
        );
    }
    let z_src = -source_extent_cm.abs().max(1.0);
    let z_detector_front = shield_thickness_cm;
    let void_eps = 1e-4_f64;
    let z_void_back = z_detector_front + void_eps;
    let z_backing_back = z_void_back + backing_cm;
    let surfaces = vec![
        Surface::Pz(z_src),
        Surface::Pz(0.0),
        Surface::Pz(z_detector_front),
        Surface::Pz(z_void_back),
        Surface::Pz(z_backing_back),
    ];
    let regions = vec![
        Region {
            id: 0,
            name: "source".into(),
            material_id: 0,
            density: None,
            importance: 1.0,
            is_void: true,
            is_world: false,
            tree: RegionNode::Intersection(vec![pos(0), neg(1)]),
        },
        Region {
            id: 1,
            name: "shield".into(),
            material_id: shield_material.id() as usize,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: RegionNode::Intersection(vec![pos(1), neg(2)]),
        },
        Region {
            id: 2,
            name: "detector_void".into(),
            material_id: 0,
            density: None,
            importance: 1.0,
            is_void: true,
            is_world: false,
            tree: RegionNode::Intersection(vec![pos(2), neg(3)]),
        },
        Region {
            id: 3,
            name: "backing".into(),
            material_id: shield_material.id() as usize,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: RegionNode::Intersection(vec![pos(3), neg(4)]),
        },
        Region {
            id: 4,
            name: "world".into(),
            material_id: 0,
            density: None,
            importance: 0.0,
            is_void: false,
            is_world: true,
            tree: pos(4),
        },
    ];
    let exit_surface_id = 2;
    let layout = SlabLayout {
        source_region: 0,
        shield_region: 1,
        detector_region: 2,
        world_region: 4,
        exit_surface_id,
        detector_position: DVec3::new(0.0, 0.0, z_detector_front + void_eps * 0.5),
    };
    let detectors = vec![GeoDetector::surface(1, "al_exit", exit_surface_id)];
    let _ = detector_thickness_cm; // Thin mode: the detector is the void cavity.
    (Geometry::new(surfaces, regions, detectors), layout)
}

/// [`build_shield_slab_geometry_with_mode`] with a selectable shield material
/// (Fe/W γ-tail validation — the multigroup library must contain it).
pub fn build_shield_slab_geometry_with_material(
    shield_thickness_cm: f64,
    detector_thickness_cm: f64,
    source_extent_cm: f64,
    si_mode: SiDetectorMode,
    shield_material: MaterialKind,
) -> (Geometry, SlabLayout) {
    let z_src = -source_extent_cm.abs().max(1.0);
    let z_shield_front = 0.0;
    let z_detector_front = shield_thickness_cm;

    match si_mode {
        SiDetectorMode::Thin => {
            // Point detector at Al exit: void cavity (no Si transport). Matches 1D thin-detector
            // response at the shield exit (`si_detector_response` areal only).
            let void_eps = 1e-4_f64;
            let z_void_back = z_detector_front + void_eps;
            let surfaces = vec![
                Surface::Pz(z_src),
                Surface::Pz(z_shield_front),
                Surface::Pz(z_detector_front),
                Surface::Pz(z_void_back),
            ];
            let regions = vec![
                Region {
                    id: 0,
                    name: "source".into(),
                    material_id: 0,
                    density: None,
                    importance: 1.0,
                    is_void: true,
                    is_world: false,
                    tree: RegionNode::Intersection(vec![pos(0), neg(1)]),
                },
                Region {
                    id: 1,
                    name: "shield".into(),
                    material_id: shield_material.id() as usize,
                    density: None,
                    importance: 1.0,
                    is_void: false,
                    is_world: false,
                    tree: RegionNode::Intersection(vec![pos(1), neg(2)]),
                },
                Region {
                    id: 2,
                    name: "detector_void".into(),
                    material_id: 0,
                    density: None,
                    importance: 1.0,
                    is_void: true,
                    is_world: false,
                    tree: RegionNode::Intersection(vec![pos(2), neg(3)]),
                },
                Region {
                    id: 3,
                    name: "world".into(),
                    material_id: 0,
                    density: None,
                    importance: 0.0,
                    is_void: false,
                    is_world: true,
                    tree: pos(3),
                },
            ];
            let exit_surface_id = 2;
            let layout = SlabLayout {
                source_region: 0,
                shield_region: 1,
                detector_region: 2,
                world_region: 3,
                exit_surface_id,
                detector_position: DVec3::new(0.0, 0.0, z_detector_front + void_eps * 0.5),
            };
            let detectors = vec![GeoDetector::surface(1, "al_exit", exit_surface_id)];
            (Geometry::new(surfaces, regions, detectors), layout)
        }
        SiDetectorMode::Transport => {
            let z_detector_back = shield_thickness_cm + detector_thickness_cm;
            let surfaces = vec![
                Surface::Pz(z_src),
                Surface::Pz(z_shield_front),
                Surface::Pz(z_detector_front),
                Surface::Pz(z_detector_back),
            ];
            let regions = vec![
                Region {
                    id: 0,
                    name: "source".into(),
                    material_id: 0,
                    density: None,
                    importance: 1.0,
                    is_void: true,
                    is_world: false,
                    tree: RegionNode::Intersection(vec![pos(0), neg(1)]),
                },
                Region {
                    id: 1,
                    name: "shield".into(),
                    material_id: shield_material.id() as usize,
                    density: None,
                    importance: 1.0,
                    is_void: false,
                    is_world: false,
                    tree: RegionNode::Intersection(vec![pos(1), neg(2)]),
                },
                Region {
                    id: 2,
                    name: "detector".into(),
                    material_id: MaterialKind::Si.id() as usize,
                    density: None,
                    importance: 1.0,
                    is_void: false,
                    is_world: false,
                    tree: RegionNode::Intersection(vec![pos(2), neg(3)]),
                },
                Region {
                    id: 3,
                    name: "world".into(),
                    material_id: 0,
                    density: None,
                    importance: 0.0,
                    is_void: false,
                    is_world: true,
                    tree: pos(3),
                },
            ];
            let exit_surface_id = 2;
            let layout = SlabLayout {
                source_region: 0,
                shield_region: 1,
                detector_region: 2,
                world_region: 3,
                exit_surface_id,
                detector_position: DVec3::new(
                    0.0,
                    0.0,
                    z_detector_front + detector_thickness_cm * 0.5,
                ),
            };
            let detectors = vec![GeoDetector::surface(1, "al_exit", exit_surface_id)];
            (Geometry::new(surfaces, regions, detectors), layout)
        }
    }
}

/// [`build_shield_slab_geometry_with_material`] in `SiDetectorMode::Transport`,
/// cut off laterally at `|x|, |y| ≤ lateral_half_width_cm` — the Geant4 `box`
/// slab (`SLAB_LATERAL_MM`, 200 mm wide by default) instead of an infinite one.
///
/// The cut matters for the track length of isotropic secondaries in the thin Si
/// layer: a particle crossing it at grazing angle `μ` scores `d/μ`, so in an
/// infinite layer the integral over `μ` is cut off only by the particle's own
/// interaction length, in Geant4's by the slab edge.
pub fn build_finite_shield_slab_geometry(
    shield_thickness_cm: f64,
    detector_thickness_cm: f64,
    lateral_half_width_cm: f64,
    shield_material: MaterialKind,
) -> (Geometry, SlabLayout) {
    let l = lateral_half_width_cm.abs();
    let z_detector_front = shield_thickness_cm;
    let z_detector_back = shield_thickness_cm + detector_thickness_cm;
    let surfaces = vec![
        Surface::Pz(-1.0),
        Surface::Pz(0.0),
        Surface::Pz(z_detector_front),
        Surface::Pz(z_detector_back),
        Surface::Px(-l),
        Surface::Px(l),
        Surface::Py(-l),
        Surface::Py(l),
    ];
    let lateral = || vec![pos(4), neg(5), pos(6), neg(7)];
    let slab = |lo: usize, hi: usize| {
        let mut v = lateral();
        v.push(pos(lo));
        v.push(neg(hi));
        RegionNode::Intersection(v)
    };
    let inside = slab(0, 3);
    let regions = vec![
        Region {
            id: 0,
            name: "source".into(),
            material_id: 0,
            density: None,
            importance: 1.0,
            is_void: true,
            is_world: false,
            tree: slab(0, 1),
        },
        Region {
            id: 1,
            name: "shield".into(),
            material_id: shield_material.id() as usize,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: slab(1, 2),
        },
        Region {
            id: 2,
            name: "detector".into(),
            material_id: MaterialKind::Si.id() as usize,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: slab(2, 3),
        },
        Region {
            id: 3,
            name: "world".into(),
            material_id: 0,
            density: None,
            importance: 0.0,
            is_void: false,
            is_world: true,
            tree: RegionNode::Complement(Box::new(inside)),
        },
    ];
    let exit_surface_id = 2;
    let layout = SlabLayout {
        source_region: 0,
        shield_region: 1,
        detector_region: 2,
        world_region: 3,
        exit_surface_id,
        detector_position: DVec3::new(0.0, 0.0, z_detector_front + detector_thickness_cm * 0.5),
    };
    let detectors = vec![GeoDetector::surface(1, "al_exit", exit_surface_id)];
    (Geometry::new(surfaces, regions, detectors), layout)
}

/// Slab stack with **transport** Si detector (legacy default for forward MC tests).
pub fn build_shield_slab_geometry(
    shield_thickness_cm: f64,
    detector_thickness_cm: f64,
    source_extent_cm: f64,
) -> (Geometry, SlabLayout) {
    build_shield_slab_geometry_with_mode(
        shield_thickness_cm,
        detector_thickness_cm,
        source_extent_cm,
        SiDetectorMode::Transport,
    )
}

/// Region layout for a spherical aluminum shell around a central point detector.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SphericalLayout {
    /// Tiny void cavity at the origin (point detector).
    pub void_region: usize,
    /// Solid aluminum shell.
    pub shield_region: usize,
    /// External void/source region outside the shell (4π environment).
    pub source_region: usize,
    /// Outer kill boundary.
    pub world_region: usize,
    pub detector_position: DVec3,
}

/// Build a 4π spherical geometry: central void + Al shell + external source void.
///
/// `thickness_cm` is the radial Al thickness [cm]. `source_extent_cm` sets the
/// outer kill radius (`r_outer + extent`).
pub fn build_spherical_al_shell_geometry(
    thickness_cm: f64,
    source_extent_cm: f64,
) -> (Geometry, SphericalLayout) {
    let r_inner = 1e-4_f64;
    let r_outer = r_inner + thickness_cm.max(1e-6);
    let r_kill = r_outer + source_extent_cm.abs().max(10.0);

    let surfaces = vec![
        Surface::So(r_inner),
        Surface::So(r_outer),
        Surface::So(r_kill),
    ];

    let regions = vec![
        Region {
            id: 0,
            name: "void_center".into(),
            material_id: 0,
            density: None,
            importance: 1.0,
            is_void: true,
            is_world: false,
            tree: neg(0),
        },
        Region {
            id: 1,
            name: "al_shell".into(),
            material_id: MaterialKind::Al.id() as usize,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: RegionNode::Intersection(vec![pos(0), neg(1)]),
        },
        Region {
            id: 2,
            name: "source_void".into(),
            material_id: 0,
            density: None,
            importance: 1.0,
            is_void: true,
            is_world: false,
            tree: RegionNode::Intersection(vec![pos(1), neg(2)]),
        },
        Region {
            id: 3,
            name: "world".into(),
            material_id: 0,
            density: None,
            importance: 0.0,
            is_void: false,
            is_world: true,
            tree: pos(2),
        },
    ];

    let layout = SphericalLayout {
        void_region: 0,
        shield_region: 1,
        source_region: 2,
        world_region: 3,
        detector_position: DVec3::ZERO,
    };

    (Geometry::new(surfaces, regions, Vec::new()), layout)
}

/// A solid sphere of `material` cut into concentric shells by depth below its
/// outer surface, for tallying the electron flux against depth
/// (`spherical_forward_run::shell_flux_forward`). Same radii as
/// [`build_spherical_shell_geometry`]: a 1e-4 cm void at the centre and outer
/// radius `1e-4 + thickness_cm`. `depth_edges_cm` ascends from 0 to
/// `thickness_cm`. Returns the geometry, the shell region ids ordered from the
/// outermost (shallowest) inward, the source-void region id and the outer radius.
pub fn build_spherical_depth_shells_geometry(
    material: MaterialKind,
    thickness_cm: f64,
    depth_edges_cm: &[f64],
    source_extent_cm: f64,
) -> (Geometry, Vec<usize>, usize, f64) {
    let r_inner = 1e-4_f64;
    let r_outer = r_inner + thickness_cm.max(1e-6);
    let r_kill = r_outer + source_extent_cm.abs().max(10.0);
    let n = depth_edges_cm.len().saturating_sub(1);
    // Surfaces by ascending radius: centre void, then the shell boundaries from
    // the deepest edge outward, the outer surface, the kill sphere.
    let mut radii: Vec<f64> = vec![r_inner];
    for d in depth_edges_cm[1..n.max(1)].iter().rev() {
        radii.push(r_outer - d);
    }
    radii.push(r_outer);
    let n_shell_surfaces = radii.len();
    let mut surfaces: Vec<Surface> = radii.iter().map(|r| Surface::So(*r)).collect();
    surfaces.push(Surface::So(r_kill));

    let mut regions = vec![Region {
        id: 0,
        name: "void_center".into(),
        material_id: 0,
        density: None,
        importance: 1.0,
        is_void: true,
        is_world: false,
        tree: neg(0),
    }];
    // Shell between surface j and j+1, innermost first.
    for j in 0..n_shell_surfaces - 1 {
        regions.push(Region {
            id: regions.len(),
            name: format!("shell_{j}"),
            material_id: material.id() as usize,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: RegionNode::Intersection(vec![pos(j), neg(j + 1)]),
        });
    }
    // Outermost (shallowest) first, to match `depth_edges_cm`.
    let shell_regions: Vec<usize> = (1..regions.len()).rev().collect();
    let source_region = regions.len();
    regions.push(Region {
        id: source_region,
        name: "source_void".into(),
        material_id: 0,
        density: None,
        importance: 1.0,
        is_void: true,
        is_world: false,
        tree: RegionNode::Intersection(vec![pos(n_shell_surfaces - 1), neg(n_shell_surfaces)]),
    });
    regions.push(Region {
        id: source_region + 1,
        name: "world".into(),
        material_id: 0,
        density: None,
        importance: 0.0,
        is_void: false,
        is_world: true,
        tree: pos(n_shell_surfaces),
    });
    (
        Geometry::new(surfaces, regions, Vec::new()),
        shell_regions,
        source_region,
        r_outer,
    )
}

/// Material-generic version of [`build_spherical_al_shell_geometry`].
///
/// Identical geometry (void center + shell + source void) but with an arbitrary
/// shield material. Use for Fe, W, or any material present in the multigroup HDF5.
pub fn build_spherical_shell_geometry(
    material: MaterialKind,
    thickness_cm: f64,
    source_extent_cm: f64,
) -> (Geometry, SphericalLayout) {
    build_spherical_shell_geometry_with_core(material, thickness_cm, None, source_extent_cm)
}

/// [`build_spherical_shell_geometry`] with an optional solid CORE in place of
/// the 1 µm void: `core = Some((material, radius_cm))` puts a ball of that
/// material at the centre and the full `thickness_cm` of shield outside it.
///
/// This is the Geant4 shell-convention reference geometry (a Si detector ball
/// of radius `det_mm` inside R of shield). The core is region 0
/// (`layout.void_region`, which then names the core, not a void), so a
/// volumetric detector on it gives the ball-averaged dose that reference
/// tallies. It is NOT the dose at a point behind R: a chord that reaches the
/// ball off-axis crosses more than R of shield (0.59 mm to graze a 0.1 mm ball
/// behind 0.5 mm), and where the dose falls steeply with depth — range-end
/// electrons behind high-Z — the ball average reads well below the centre
/// point (Fe 0.5 mm, 1 MeV: ~3×; ELECTRON_ADJOINT_CHMS_LOG.md M17).
pub fn build_spherical_shell_geometry_with_core(
    material: MaterialKind,
    thickness_cm: f64,
    core: Option<(MaterialKind, f64)>,
    source_extent_cm: f64,
) -> (Geometry, SphericalLayout) {
    let (core_material_id, core_is_void, r_inner) = match core {
        Some((m, r)) if r > 0.0 => (m.id() as usize, false, r),
        _ => (0, true, 1e-4_f64),
    };
    let r_outer = r_inner + thickness_cm.max(1e-6);
    let r_kill = r_outer + source_extent_cm.abs().max(10.0);
    let surfaces = vec![
        Surface::So(r_inner),
        Surface::So(r_outer),
        Surface::So(r_kill),
    ];
    let regions = vec![
        Region {
            id: 0,
            name: if core_is_void {
                "void_center"
            } else {
                "detector_core"
            }
            .into(),
            material_id: core_material_id,
            density: None,
            importance: 1.0,
            is_void: core_is_void,
            is_world: false,
            tree: neg(0),
        },
        Region {
            id: 1,
            name: "shield_shell".into(),
            material_id: material.id() as usize,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: RegionNode::Intersection(vec![pos(0), neg(1)]),
        },
        Region {
            id: 2,
            name: "source_void".into(),
            material_id: 0,
            density: None,
            importance: 1.0,
            is_void: true,
            is_world: false,
            tree: RegionNode::Intersection(vec![pos(1), neg(2)]),
        },
        Region {
            id: 3,
            name: "world".into(),
            material_id: 0,
            density: None,
            importance: 0.0,
            is_void: false,
            is_world: true,
            tree: pos(2),
        },
    ];
    let layout = SphericalLayout {
        void_region: 0,
        shield_region: 1,
        source_region: 2,
        world_region: 3,
        detector_position: DVec3::ZERO,
    };
    (Geometry::new(surfaces, regions, Vec::new()), layout)
}

/// Concentric multi-material spherical shells around a central point detector.
///
/// `layers` are listed inner → outer (the first layer faces the detector).
/// Same region layout contract as [`build_spherical_shell_geometry`]:
/// `shield_region` is the innermost shell, `source_region` the external void.
pub fn build_spherical_multilayer_geometry(
    layers: &[(MaterialKind, f64)],
    source_extent_cm: f64,
) -> (Geometry, SphericalLayout) {
    assert!(
        !layers.is_empty(),
        "multilayer shell needs at least one layer"
    );
    let r_inner = 1e-4_f64;
    let mut radii = vec![r_inner];
    for (_, thickness_cm) in layers {
        radii.push(radii.last().unwrap() + thickness_cm.max(1e-6));
    }
    let r_kill = radii.last().unwrap() + source_extent_cm.abs().max(10.0);

    let mut surfaces: Vec<Surface> = radii.iter().map(|&r| Surface::So(r)).collect();
    surfaces.push(Surface::So(r_kill));
    let n_shells = layers.len();

    let mut regions = vec![Region {
        id: 0,
        name: "void_center".into(),
        material_id: 0,
        density: None,
        importance: 1.0,
        is_void: true,
        is_world: false,
        tree: neg(0),
    }];
    for (i, (material, _)) in layers.iter().enumerate() {
        regions.push(Region {
            id: 1 + i,
            name: format!("shell_{i}_{material:?}"),
            material_id: material.id() as usize,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: RegionNode::Intersection(vec![pos(i), neg(i + 1)]),
        });
    }
    regions.push(Region {
        id: 1 + n_shells,
        name: "source_void".into(),
        material_id: 0,
        density: None,
        importance: 1.0,
        is_void: true,
        is_world: false,
        tree: RegionNode::Intersection(vec![pos(n_shells), neg(n_shells + 1)]),
    });
    regions.push(Region {
        id: 2 + n_shells,
        name: "world".into(),
        material_id: 0,
        density: None,
        importance: 0.0,
        is_void: false,
        is_world: true,
        tree: pos(n_shells + 1),
    });

    let layout = SphericalLayout {
        void_region: 0,
        shield_region: 1,
        source_region: 1 + n_shells,
        world_region: 2 + n_shells,
        detector_position: DVec3::ZERO,
    };
    (Geometry::new(surfaces, regions, Vec::new()), layout)
}

/// Layout for a solid sphere (filled shield) + exterior void/world.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolidSphereLayout {
    pub sphere_region: usize,
    pub outer_surface_id: usize,
    pub world_region: usize,
    pub radius_cm: f64,
}

/// Solid sphere of `material` (or rustino void when `rustino_void`) + exterior void.
pub fn build_solid_sphere_geometry(
    radius_cm: f64,
    material: MaterialKind,
    rustino_void: bool,
) -> (Geometry, SolidSphereLayout) {
    let r = radius_cm.max(1e-6);
    let r_kill = r + 50.0;
    let surfaces = vec![Surface::So(r), Surface::So(r_kill)];
    let material_id = if rustino_void {
        0usize
    } else {
        material.id() as usize
    };
    let regions = vec![
        Region {
            id: 0,
            name: if rustino_void {
                "rustino_sphere".into()
            } else {
                format!("{material}_sphere")
            },
            material_id,
            density: None,
            importance: 1.0,
            is_void: rustino_void,
            is_world: false,
            tree: neg(0),
        },
        Region {
            id: 1,
            name: "exterior_void".into(),
            material_id: 0,
            density: None,
            importance: 1.0,
            is_void: true,
            is_world: false,
            tree: RegionNode::Intersection(vec![pos(0), neg(1)]),
        },
        Region {
            id: 2,
            name: "world".into(),
            material_id: 0,
            density: None,
            importance: 0.0,
            is_void: false,
            is_world: true,
            tree: pos(1),
        },
    ];
    let outer_surface_id = 0usize;
    let detectors = vec![geometry::Detector::surface(
        0,
        "sphere_exit",
        outer_surface_id,
    )];
    let layout = SolidSphereLayout {
        sphere_region: 0,
        outer_surface_id,
        world_region: 2,
        radius_cm: r,
    };
    (Geometry::new(surfaces, regions, detectors), layout)
}

/// Region layout for a cubic aluminum block around a central point detector.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CubeLayout {
    /// Tiny void cavity at the origin (point detector).
    pub void_region: usize,
    /// Solid aluminum cube (outer box minus inner void).
    pub shield_region: usize,
    /// External void/source region outside the cube (4π environment).
    pub source_region: usize,
    /// Outer kill boundary.
    pub world_region: usize,
    pub detector_position: DVec3,
    /// Half side length of the Al cube [cm].
    pub half_side_cm: f64,
}

fn axis_aligned_box(
    x_neg: usize,
    x_pos: usize,
    y_neg: usize,
    y_pos: usize,
    z_neg: usize,
    z_pos: usize,
) -> RegionNode {
    RegionNode::Intersection(vec![
        pos(x_neg),
        neg(x_pos),
        pos(y_neg),
        neg(y_pos),
        pos(z_neg),
        neg(z_pos),
    ])
}

/// Build a 4π cubic geometry: central void + Al cube + external source void.
///
/// `half_side_cm` is the distance from the detector to each Al face [cm].
/// `source_extent_cm` sets the outer kill radius (`√3 × half + extent`).
pub fn build_al_cube_geometry(half_side_cm: f64, source_extent_cm: f64) -> (Geometry, CubeLayout) {
    let h = half_side_cm.max(1e-6);
    let r_inner = 1e-4_f64;
    let r_kill = (3.0_f64.sqrt() * h) + source_extent_cm.abs().max(10.0);

    let surfaces = vec![
        Surface::Px(-h),
        Surface::Px(h),
        Surface::Py(-h),
        Surface::Py(h),
        Surface::Pz(-h),
        Surface::Pz(h),
        Surface::Px(-r_inner),
        Surface::Px(r_inner),
        Surface::Py(-r_inner),
        Surface::Py(r_inner),
        Surface::Pz(-r_inner),
        Surface::Pz(r_inner),
        Surface::So(r_kill),
    ];

    let outer_box = axis_aligned_box(0, 1, 2, 3, 4, 5);
    let inner_box = axis_aligned_box(6, 7, 8, 9, 10, 11);
    let al_tree = RegionNode::Intersection(vec![
        outer_box.clone(),
        RegionNode::Complement(Box::new(inner_box.clone())),
    ]);
    let source_tree =
        RegionNode::Intersection(vec![neg(12), RegionNode::Complement(Box::new(outer_box))]);

    let regions = vec![
        Region {
            id: 0,
            name: "void_center".into(),
            material_id: 0,
            density: None,
            importance: 1.0,
            is_void: true,
            is_world: false,
            tree: inner_box,
        },
        Region {
            id: 1,
            name: "al_cube".into(),
            material_id: MaterialKind::Al.id() as usize,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: al_tree,
        },
        Region {
            id: 2,
            name: "source_void".into(),
            material_id: 0,
            density: None,
            importance: 1.0,
            is_void: true,
            is_world: false,
            tree: source_tree,
        },
        Region {
            id: 3,
            name: "world".into(),
            material_id: 0,
            density: None,
            importance: 0.0,
            is_void: false,
            is_world: true,
            tree: pos(12),
        },
    ];

    let layout = CubeLayout {
        void_region: 0,
        shield_region: 1,
        source_region: 2,
        world_region: 3,
        detector_position: DVec3::ZERO,
        half_side_cm: h,
    };

    (Geometry::new(surfaces, regions, Vec::new()), layout)
}

/// Region layout for a central Si sphere with an Al shell and external source void.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SiSphericalLayout {
    /// Silicon detector sphere at the origin.
    pub detector_region: usize,
    /// Solid aluminum shell surrounding the Si sphere.
    pub shield_region: usize,
    /// External void/source region outside the shell (4π environment).
    pub source_region: usize,
    /// Outer kill boundary.
    pub world_region: usize,
    pub detector_position: DVec3,
    /// Radius of the central Si sphere [cm].
    pub si_radius_cm: f64,
    /// Outer radius of the Al shell [cm] — isotropic exterior source samples here.
    pub al_outer_radius_cm: f64,
}

/// Build a 4π spherical geometry: Si sphere + Al shell + external source void.
///
/// `si_radius_cm` sets the detector sphere radius; `al_thickness_cm` is the radial
/// Al thickness outside the Si surface. `source_extent_cm` sets the outer kill
/// radius (`r_outer + extent`).
pub fn build_spherical_si_al_geometry(
    si_radius_cm: f64,
    al_thickness_cm: f64,
    source_extent_cm: f64,
) -> (Geometry, SiSphericalLayout) {
    let r_si = si_radius_cm.max(1e-6);
    let r_outer = r_si + al_thickness_cm.max(1e-6);
    let r_kill = r_outer + source_extent_cm.abs().max(10.0);

    let surfaces = vec![Surface::So(r_si), Surface::So(r_outer), Surface::So(r_kill)];

    let regions = vec![
        Region {
            id: 0,
            name: "si_sphere".into(),
            material_id: MaterialKind::Si.id() as usize,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: neg(0),
        },
        Region {
            id: 1,
            name: "al_shell".into(),
            material_id: MaterialKind::Al.id() as usize,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: RegionNode::Intersection(vec![pos(0), neg(1)]),
        },
        Region {
            id: 2,
            name: "source_void".into(),
            material_id: 0,
            density: None,
            importance: 1.0,
            is_void: true,
            is_world: false,
            tree: RegionNode::Intersection(vec![pos(1), neg(2)]),
        },
        Region {
            id: 3,
            name: "world".into(),
            material_id: 0,
            density: None,
            importance: 0.0,
            is_void: false,
            is_world: true,
            tree: pos(2),
        },
    ];

    let layout = SiSphericalLayout {
        detector_region: 0,
        shield_region: 1,
        source_region: 2,
        world_region: 3,
        detector_position: DVec3::ZERO,
        si_radius_cm: r_si,
        al_outer_radius_cm: r_outer,
    };

    (Geometry::new(surfaces, regions, Vec::new()), layout)
}

/// Same layout as [`build_spherical_si_al_geometry`], but the **outer Al
/// boundary is a STEP-imported mesh** (a solid Al sphere of radius
/// `al_outer_radius_cm`) instead of the analytic `So(r_outer)`. The central Si
/// detector stays analytic (`So(r_si)`), matching the Geant4 solid-sphere
/// reference geometry. Returns the identical [`SiSphericalLayout`], so the
/// source / detector / exit-correction physics is reused verbatim — this
/// isolates "imported mesh vs analytic surface" for dose parity studies.
pub fn build_spherical_si_al_geometry_meshed(
    si_radius_cm: f64,
    al_mesh: Arc<TriMesh>,
    al_outer_radius_cm: f64,
    source_extent_cm: f64,
) -> (Geometry, SiSphericalLayout) {
    let r_si = si_radius_cm.max(1e-6);
    let r_outer = al_outer_radius_cm.max(r_si + 1e-6);
    let r_kill = r_outer + source_extent_cm.abs().max(10.0);

    // 0 = Al solid-sphere mesh (STEP import); 1 = Si boundary; 2 = kill sphere.
    let surfaces = vec![
        Surface::Mesh(al_mesh),
        Surface::So(r_si),
        Surface::So(r_kill),
    ];

    let regions = vec![
        Region {
            id: 0,
            name: "si_sphere".into(),
            material_id: MaterialKind::Si.id() as usize,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: neg(1),
        },
        Region {
            id: 1,
            name: "al_shell".into(),
            material_id: MaterialKind::Al.id() as usize,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            // inside the Al mesh AND outside the Si sphere
            tree: RegionNode::Intersection(vec![neg(0), pos(1)]),
        },
        Region {
            id: 2,
            name: "source_void".into(),
            material_id: 0,
            density: None,
            importance: 1.0,
            is_void: true,
            is_world: false,
            // outside the Al mesh AND inside the kill sphere
            tree: RegionNode::Intersection(vec![pos(0), neg(2)]),
        },
        Region {
            id: 3,
            name: "world".into(),
            material_id: 0,
            density: None,
            importance: 0.0,
            is_void: false,
            is_world: true,
            tree: pos(2),
        },
    ];

    let layout = SiSphericalLayout {
        detector_region: 0,
        shield_region: 1,
        source_region: 2,
        world_region: 3,
        detector_position: DVec3::ZERO,
        si_radius_cm: r_si,
        al_outer_radius_cm: r_outer,
    };

    (Geometry::new(surfaces, regions, Vec::new()), layout)
}

/// Volume [cm³] and mass [kg] of a sphere with radius `r_cm`.
pub fn sphere_volume_and_mass(r_cm: f64, density_g_cm3: f64) -> (f64, f64) {
    let volume_cm3 = (4.0 / 3.0) * std::f64::consts::PI * r_cm.powi(3);
    let mass_kg = volume_cm3 * density_g_cm3 / 1.0e3;
    (volume_cm3, mass_kg)
}

/// Radius [cm] of a sphere matching the volume of a slab `face_area_cm2 × thickness_cm`.
pub fn si_sphere_radius_from_slab_thickness(thickness_cm: f64, face_area_cm2: f64) -> f64 {
    let vol = face_area_cm2.max(1e-12) * thickness_cm.max(1e-12);
    (3.0 * vol / (4.0 * std::f64::consts::PI)).cbrt()
}

/// Layout for a cluster of Si micro-spheres inside an Al shell.
#[derive(Debug, Clone)]
pub struct SiClusterLayout {
    pub detector_region: usize,
    pub shield_region: usize,
    pub source_region: usize,
    pub world_region: usize,
    pub detector_position: DVec3,
    pub pack_radius_cm: f64,
    pub al_outer_radius_cm: f64,
    pub exterior_source_radius_cm: f64,
    pub n_spheres: usize,
    pub total_si_volume_cm3: f64,
}

/// Build a compact cluster of small Si spheres surrounded by an Al shell.
///
/// The cluster sits near the origin; the exterior 4π source is sampled on the
/// Al outer surface (`exterior_source_radius_cm`).
pub fn build_spherical_si_cluster_geometry(
    cluster: &SiClusterParams,
    al_thickness_cm: f64,
    source_extent_cm: f64,
) -> (Geometry, SiClusterLayout) {
    let r_s = cluster.sphere_radius_cm.max(1e-6);
    let pitch = cluster.lattice_pitch_cm.max(2.01 * r_s);
    let n = cluster.lattice_n.max(1);
    let half = (n as i32 - 1) / 2;

    let mut centers = Vec::new();
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                centers.push(DVec3::new(
                    (ix as i32 - half) as f64 * pitch,
                    (iy as i32 - half) as f64 * pitch,
                    (iz as i32 - half) as f64 * pitch,
                ));
            }
        }
    }

    let pack_radius = centers
        .iter()
        .map(|c| (c.length() + r_s + 0.002).max(r_s + 0.002))
        .fold(r_s + 0.002, f64::max);
    let al_outer = pack_radius + al_thickness_cm.max(1e-6);
    let kill_radius = al_outer + source_extent_cm.abs().max(1.0);

    let mut surfaces = vec![
        Surface::So(pack_radius),
        Surface::So(al_outer),
        Surface::So(kill_radius),
    ];
    let mut si_terms = Vec::with_capacity(centers.len());
    for c in &centers {
        let sid = surfaces.len();
        surfaces.push(Surface::S {
            cx: c.x,
            cy: c.y,
            cz: c.z,
            r: r_s,
        });
        si_terms.push(neg(sid));
    }

    let si_union = if si_terms.len() == 1 {
        si_terms[0].clone()
    } else {
        RegionNode::Union(si_terms)
    };

    let al_outside_pack = RegionNode::Intersection(vec![pos(0), neg(1)]);
    let mut al_inside_pack = vec![neg(0)];
    for sid in 3..surfaces.len() {
        al_inside_pack.push(pos(sid));
    }
    let al_tree = RegionNode::Union(vec![
        RegionNode::Intersection(al_inside_pack),
        al_outside_pack,
    ]);

    let regions = vec![
        Region {
            id: 0,
            name: "si_cluster".into(),
            material_id: MaterialKind::Si.id() as usize,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: si_union,
        },
        Region {
            id: 1,
            name: "al_shell".into(),
            material_id: MaterialKind::Al.id() as usize,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: al_tree,
        },
        Region {
            id: 2,
            name: "source_void".into(),
            material_id: 0,
            density: None,
            importance: 1.0,
            is_void: true,
            is_world: false,
            tree: RegionNode::Intersection(vec![pos(1), neg(2)]),
        },
        Region {
            id: 3,
            name: "world".into(),
            material_id: 0,
            density: None,
            importance: 0.0,
            is_void: false,
            is_world: true,
            tree: pos(2),
        },
    ];

    let (one_vol, _) = sphere_volume_and_mass(r_s, MaterialKind::Si.density_g_cm3());
    let layout = SiClusterLayout {
        detector_region: 0,
        shield_region: 1,
        source_region: 2,
        world_region: 3,
        detector_position: DVec3::ZERO,
        pack_radius_cm: pack_radius,
        al_outer_radius_cm: al_outer,
        exterior_source_radius_cm: al_outer,
        n_spheres: centers.len(),
        total_si_volume_cm3: one_vol * centers.len() as f64,
    };

    (Geometry::new(surfaces, regions, Vec::new()), layout)
}

/// Layout for a void slab along +z (laterally infinite, for angular tallies).
#[derive(Debug, Clone, Copy)]
pub struct VoidZSlabLayout {
    pub void_region: usize,
    pub world_region: usize,
    pub length_cm: f64,
    pub exit_surface_id: usize,
}

/// Build a vacuum slab `0 < z < length_cm` with no lateral boundaries.
pub fn build_void_z_slab_geometry(length_cm: f64) -> (Geometry, VoidZSlabLayout) {
    let l = length_cm.max(1e-6);
    let surfaces = vec![Surface::Pz(0.0), Surface::Pz(l)];
    let regions = vec![
        Region {
            id: 0,
            name: "void_slab".into(),
            material_id: 0,
            density: None,
            importance: 1.0,
            is_void: true,
            is_world: false,
            tree: RegionNode::Intersection(vec![pos(0), neg(1)]),
        },
        Region {
            id: 1,
            name: "world".into(),
            material_id: 0,
            density: None,
            importance: 0.0,
            is_void: false,
            is_world: true,
            tree: pos(1),
        },
    ];
    let detectors = vec![geometry::Detector::surface(1, "exit_z", 1)];
    let layout = VoidZSlabLayout {
        void_region: 0,
        world_region: 1,
        length_cm: l,
        exit_surface_id: 1,
    };
    (Geometry::new(surfaces, regions, detectors), layout)
}

/// Layout for a cubic void test box (vacuum, no collisions).
#[derive(Debug, Clone, Copy)]
pub struct VoidBoxLayout {
    pub void_region: usize,
    pub world_region: usize,
    pub side_cm: f64,
    /// Surface id of the +z face (`Pz(side)`).
    pub exit_surface_id: usize,
}

/// Build a `side_cm`³ vacuum box. The +z face (`exit_surface_id`) is instrumented
/// for surface-current tallies in transport tests.
pub fn build_void_box_geometry(side_cm: f64) -> (Geometry, VoidBoxLayout) {
    let l = side_cm.max(1e-6);
    let surfaces = vec![
        Surface::Px(0.0),
        Surface::Px(l),
        Surface::Py(0.0),
        Surface::Py(l),
        Surface::Pz(0.0),
        Surface::Pz(l),
    ];
    let void_tree = RegionNode::Intersection(vec![pos(0), neg(1), pos(2), neg(3), pos(4), neg(5)]);
    let world_tree = RegionNode::Union(vec![neg(0), pos(1), neg(2), pos(3), neg(4), pos(5)]);
    let regions = vec![
        Region {
            id: 0,
            name: "void_box".into(),
            material_id: 0,
            density: None,
            importance: 1.0,
            is_void: true,
            is_world: false,
            tree: void_tree,
        },
        Region {
            id: 1,
            name: "world".into(),
            material_id: 0,
            density: None,
            importance: 0.0,
            is_void: false,
            is_world: true,
            tree: world_tree,
        },
    ];
    let detectors = vec![geometry::Detector::surface(1, "exit_z", 5)];
    let layout = VoidBoxLayout {
        void_region: 0,
        world_region: 1,
        side_cm: l,
        exit_surface_id: 5,
    };
    (Geometry::new(surfaces, regions, detectors), layout)
}

/// Geometric Al shell thickness [cm] along a ray from the detector center.
///
/// Walks `direction` from `layout.detector_position` and integrates the portion
/// of the Al region between the cluster pack radius and the Al outer radius.
pub fn radial_al_shell_thickness_cm(
    geometry: &Geometry,
    layout: &SiClusterLayout,
    direction: DVec3,
) -> f64 {
    let dir = direction.normalize();
    let origin = layout.detector_position + dir * 1e-8;
    let al_id = MaterialKind::Al.id() as usize;
    let si_id = MaterialKind::Si.id() as usize;
    let path = geometry.trace_ray(
        origin,
        dir,
        &|material_id| match material_id {
            id if id == al_id => MaterialKind::Al.density_g_cm3(),
            id if id == si_id => MaterialKind::Si.density_g_cm3(),
            _ => 0.0,
        },
        128,
    );
    let shell_start = layout.pack_radius_cm;
    let shell_end = layout.al_outer_radius_cm;
    let mut dist = 0.0_f64;
    let mut shell_len = 0.0_f64;
    for seg in &path.segments {
        if seg.material_id == al_id {
            let seg_start = dist;
            let seg_end = dist + seg.geometric_length;
            let overlap_start = seg_start.max(shell_start);
            let overlap_end = seg_end.min(shell_end);
            if overlap_end > overlap_start {
                shell_len += overlap_end - overlap_start;
            }
        }
        dist += seg.geometric_length;
    }
    shell_len
}

/// Check radial Al shell thickness along the six axis directions from the center.
pub fn verify_radial_al_shell_thickness(
    geometry: &Geometry,
    layout: &SiClusterLayout,
    expected_al_thickness_cm: f64,
    rtol: f64,
) -> bool {
    const AXES: [DVec3; 6] = [
        DVec3::X,
        DVec3::NEG_X,
        DVec3::Y,
        DVec3::NEG_Y,
        DVec3::Z,
        DVec3::NEG_Z,
    ];
    AXES.iter().all(|axis| {
        let measured = radial_al_shell_thickness_cm(geometry, layout, *axis);
        approx_eq(measured, expected_al_thickness_cm, rtol)
    })
}

fn approx_eq(a: f64, b: f64, rtol: f64) -> bool {
    (a - b).abs() <= rtol * b.abs().max(1.0e-12)
}

/// Convert an aluminum areal depth [g/cm²] to a radial shell thickness [cm].
pub fn thickness_cm_from_g_cm2(depth_g_cm2: f64) -> f64 {
    depth_g_cm2 / MaterialKind::Al.density_g_cm3()
}

/// Convert Shield2Dose Al depth [mm] to radial shell thickness [cm].
pub fn thickness_cm_from_mm(shield_mm: f64) -> f64 {
    shield_mm / 10.0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn thin_si_detector_at_al_exit() {
        let (geom, layout) =
            build_shield_slab_geometry_with_mode(1.0, 0.01, 10.0, SiDetectorMode::Thin);
        assert_eq!(
            geom.which_region(DVec3::new(0.0, 0.0, 0.5)),
            Some(layout.shield_region)
        );
        assert_eq!(
            geom.which_region(DVec3::new(0.0, 0.0, 1.00005)),
            Some(layout.detector_region)
        );
        assert!(geom.regions[layout.detector_region].is_void);
        assert!((layout.detector_position.z - 1.0).abs() < 0.001);
    }

    #[test]
    fn slab_regions_are_contiguous_along_z() {
        let (geom, layout) = build_shield_slab_geometry(1.0, 0.01, 10.0);
        assert_eq!(
            geom.which_region(DVec3::new(0.0, 0.0, -5.0)),
            Some(layout.source_region)
        );
        assert_eq!(
            geom.which_region(DVec3::new(0.0, 0.0, 0.5)),
            Some(layout.shield_region)
        );
        assert_eq!(
            geom.which_region(DVec3::new(0.0, 0.0, 1.005)),
            Some(layout.detector_region)
        );
        assert!(geom.is_kill_region(layout.world_region));
    }

    #[test]
    fn spherical_shell_regions() {
        let (geom, layout) = build_spherical_al_shell_geometry(0.1, 50.0);
        assert_eq!(geom.which_region(DVec3::ZERO), Some(layout.void_region));
        assert_eq!(
            geom.which_region(DVec3::new(0.05, 0.0, 0.0)),
            Some(layout.shield_region)
        );
        assert_eq!(
            geom.which_region(DVec3::new(0.25, 0.0, 0.0)),
            Some(layout.source_region)
        );
    }

    #[test]
    fn si_cluster_regions() {
        let cluster = SiClusterParams::default();
        let al_t = 0.05;
        let (geom, layout) = build_spherical_si_cluster_geometry(&cluster, al_t, 2.0);
        assert_eq!(geom.which_region(DVec3::ZERO), Some(layout.detector_region));
        assert_eq!(
            geom.which_region(DVec3::new(layout.pack_radius_cm + al_t * 0.5, 0.0, 0.0)),
            Some(layout.shield_region)
        );
        assert_eq!(
            geom.which_region(DVec3::new(layout.al_outer_radius_cm + 0.5, 0.0, 0.0)),
            Some(layout.source_region)
        );
        assert!(layout.n_spheres >= 27);
        assert!(layout.total_si_volume_cm3 > 0.0);
    }

    #[test]
    fn si_cluster_al_thickness_matches_raytrace_from_center() {
        let cluster = SiClusterParams::default();
        for al_t in [0.01, 0.05, 0.1, 1.0] {
            let (geom, layout) = build_spherical_si_cluster_geometry(&cluster, al_t, 2.0);
            for axis in [DVec3::X, DVec3::Y, DVec3::Z] {
                let measured = radial_al_shell_thickness_cm(&geom, &layout, axis);
                assert!(
                    approx_eq(measured, al_t, 1.0e-4),
                    "axis {axis:?}: measured {measured} cm, expected {al_t} cm \
                     (pack {:.6}, outer {:.6})",
                    layout.pack_radius_cm,
                    layout.al_outer_radius_cm,
                );
            }
        }
    }

    #[test]
    fn void_z_slab_has_no_lateral_walls() {
        let (geom, layout) = build_void_z_slab_geometry(1.0);
        assert_eq!(
            geom.which_region(DVec3::new(100.0, -50.0, 0.5)),
            Some(layout.void_region)
        );
        assert_eq!(
            geom.which_region(DVec3::new(0.0, 0.0, 1.5)),
            Some(layout.world_region)
        );
    }

    #[test]
    fn void_box_is_one_cubic_centimeter() {
        let (geom, layout) = build_void_box_geometry(1.0);
        assert_eq!(layout.side_cm, 1.0);
        assert_eq!(
            geom.which_region(DVec3::new(0.5, 0.5, 0.5)),
            Some(layout.void_region)
        );
        assert_eq!(
            geom.which_region(DVec3::new(1.5, 0.5, 0.5)),
            Some(layout.world_region)
        );
        assert_eq!(layout.exit_surface_id, 5);
    }

    /// The backing is there so an adjoint history that turns around and crosses
    /// the detector meets material instead of a kill region. Assert that
    /// directly: a point just past the detector is shield material with a live
    /// importance, where the unbacked slab has the world.
    #[test]
    fn backing_puts_material_behind_the_detector_instead_of_the_world() {
        let just_past = DVec3::new(0.0, 0.0, 0.30);
        let (plain, plain_layout) = build_shield_slab_geometry_with_material(
            0.2,
            1e-3,
            5.0,
            SiDetectorMode::Thin,
            MaterialKind::Al,
        );
        let region = plain
            .which_region(just_past)
            .expect("a region past the detector");
        assert_eq!(
            region, plain_layout.world_region,
            "unbacked: past the detector is the world"
        );
        assert_eq!(plain.regions[region].importance, 0.0, "and the world kills");

        let (backed, backed_layout) =
            build_shield_slab_geometry_backed(0.2, 1e-3, 5.0, 0.2, MaterialKind::Al);
        let region = backed
            .which_region(just_past)
            .expect("a region past the detector");
        assert_ne!(
            region, backed_layout.world_region,
            "backed: past the detector is not the world"
        );
        assert!(
            backed.regions[region].importance > 0.0,
            "and it does not kill"
        );
        assert_eq!(
            backed.regions[region].material_id,
            MaterialKind::Al.id() as usize,
            "the backing is the same material as the shield"
        );
        // The measurement the harness reports still keys off the source side.
        assert_eq!(backed_layout.source_region, plain_layout.source_region);
        assert_eq!(backed_layout.shield_region, plain_layout.shield_region);
        assert_eq!(backed_layout.exit_surface_id, plain_layout.exit_surface_id);
    }

    /// Zero backing must be the original geometry, so every measurement taken
    /// before this existed stays comparable.
    #[test]
    fn zero_backing_is_the_unbacked_slab() {
        let (plain, a) = build_shield_slab_geometry_with_material(
            0.2,
            1e-3,
            5.0,
            SiDetectorMode::Thin,
            MaterialKind::Al,
        );
        let (backed, b) = build_shield_slab_geometry_backed(0.2, 1e-3, 5.0, 0.0, MaterialKind::Al);
        assert_eq!(a, b);
        assert_eq!(plain.regions.len(), backed.regions.len());
        assert_eq!(plain.surfaces.len(), backed.surfaces.len());
    }
}
