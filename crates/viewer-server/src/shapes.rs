//! User-authored primitives added from the GUI.
//!
//! Each shape becomes new `geometry` surfaces + a region so it renders (and later
//! saves) exactly like deck geometry. A non-zero `thickness` makes the shape hollow
//! by subtracting an inner macrobody — the region becomes `inside(outer) AND
//! outside(inner)`, which the voxel mesher renders as a correct shell.

use geometry::region::{CellDensity, Region, RegionNode, Sense};
use geometry::{Geometry, Surface};
use serde::Deserialize;

/// A primitive requested by the GUI. Coordinates are world centimetres.
///
/// `overlap_priority` settles which shape keeps a volume two shapes share: the
/// higher one, and between equals the one listed first (see [`overlap_order`]).
#[derive(Debug, Clone, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum UserShape {
    /// Axis-aligned rectangular prism (`RPP`). `size` is the full extent per axis.
    Box {
        center: [f64; 3],
        size: [f64; 3],
        /// Euler rotation in degrees, applied about the fixed world axes in
        /// X → Y → Z order. Zero/absent keeps the axis-aligned `RPP` card; any
        /// non-zero component switches to a `BOX` macrobody.
        #[serde(default)]
        rotation: Option<[f64; 3]>,
        #[serde(default)]
        thickness: f64,
        material_id: usize,
        #[serde(default)]
        density: f64,
        #[serde(default)]
        name: Option<String>,
        #[serde(default)]
        overlap_priority: i32,
        #[serde(default)]
        void: bool,
    },
    /// Right circular cylinder / disc (`RCC`): base centre + axis vector + radius.
    /// Hollow reduces the radius (a tube).
    Cylinder {
        base: [f64; 3],
        axis: [f64; 3],
        radius: f64,
        #[serde(default)]
        thickness: f64,
        material_id: usize,
        #[serde(default)]
        density: f64,
        #[serde(default)]
        name: Option<String>,
        #[serde(default)]
        overlap_priority: i32,
        #[serde(default)]
        void: bool,
    },
    /// Sphere (`SPH`). Hollow makes a spherical shell.
    Sphere {
        center: [f64; 3],
        radius: f64,
        #[serde(default)]
        thickness: f64,
        material_id: usize,
        #[serde(default)]
        density: f64,
        #[serde(default)]
        name: Option<String>,
        #[serde(default)]
        overlap_priority: i32,
        #[serde(default)]
        void: bool,
    },
    /// STEP-imported mesh part: one prototype from an srtc-cad `geometry.h5`
    /// artifact (saved as a `MESH` surface card). `file` should be an absolute
    /// server path (the upload/import endpoints return absolute paths).
    MeshPart {
        file: String,
        #[serde(default)]
        part: Option<String>,
        /// Assembly instance selector (index or occurrence path): places the
        /// prototype with its stored rigid transform.
        #[serde(default)]
        instance: Option<String>,
        #[serde(default = "default_scale")]
        scale: f64,
        /// Placement rotation, Euler degrees about the fixed world axes (X → Y → Z)
        /// — same convention as `Box::rotation`. Applied about the parent frame's
        /// origin, before `offset`, so (rotation, offset) is one rigid placement.
        #[serde(default)]
        rotation: Option<[f64; 3]>,
        /// Placement translation (cm) — how GUI group moves reposition a part.
        #[serde(default)]
        offset: [f64; 3],
        material_id: usize,
        #[serde(default)]
        density: f64,
        #[serde(default)]
        name: Option<String>,
        #[serde(default)]
        overlap_priority: i32,
        #[serde(default)]
        void: bool,
    },
}

fn default_scale() -> f64 {
    1.0
}

/// Refuse shapes that cannot be the solid the user meant, naming the shape and
/// the field. None of this was checked: a negative radius reached the deck as a
/// surface card and was transported as a solid ball, a zero-size box gave the
/// unshielded dose, and a density of -2.7 a negative mass, each as an ordinary
/// result. A material with a density of 0 fails later as an MCNP card error
/// ("bad density '-0'") about a deck the user never wrote.
///
/// A shape with `material_id` 0 has no density to check: it is empty space, or
/// has no material yet.
///
/// `for_run` also refuses the second of those, a shape with neither a material
/// nor `void`, and a density of exactly 0 on a shape with a material. The scene
/// view accepts both (the shape is drawn while it is still being described), but
/// a run would cross the one as empty space and has no density for the other.
pub fn validate(shapes: &[UserShape], for_run: bool) -> Result<(), String> {
    for (i, shape) in shapes.iter().enumerate() {
        let label = match shape.name() {
            Some(n) => format!("shape '{n}'"),
            None => format!("shape {} ({})", i + 1, shape.kind()),
        };
        let bad = |what: String| Err(format!("{label}: {what}"));
        let finite = |v: &[f64]| v.iter().all(|x| x.is_finite());
        // A wall as thick as the shape or thicker is a solid (see `surfaces`);
        // only a negative or non-finite one has no meaning.
        let wall = |thickness: f64| -> Result<(), String> {
            if !thickness.is_finite() || thickness < 0.0 {
                return Err(format!(
                    "wall thickness must be 0 (solid) or positive, got {thickness} cm"
                ));
            }
            Ok(())
        };
        match shape {
            UserShape::Box {
                center,
                size,
                rotation,
                thickness,
                ..
            } => {
                if !finite(center) || !finite(size) || !rotation.is_none_or(|r| finite(&r)) {
                    return bad("position, size and rotation must be finite numbers".into());
                }
                if size.iter().any(|&v| v <= 0.0) {
                    return bad(format!("every size must be positive, got {size:?} cm"));
                }
                if let Err(e) = wall(*thickness) {
                    return bad(e);
                }
            }
            UserShape::Cylinder {
                base,
                axis,
                radius,
                thickness,
                ..
            } => {
                if !finite(base) || !finite(axis) || !radius.is_finite() {
                    return bad("position, axis and radius must be finite numbers".into());
                }
                if *radius <= 0.0 {
                    return bad(format!("radius must be positive, got {radius} cm"));
                }
                if axis.iter().map(|v| v * v).sum::<f64>() <= 0.0 {
                    return bad("the axis has zero length".into());
                }
                if let Err(e) = wall(*thickness) {
                    return bad(e);
                }
            }
            UserShape::Sphere {
                center,
                radius,
                thickness,
                ..
            } => {
                if !finite(center) || !radius.is_finite() {
                    return bad("position and radius must be finite numbers".into());
                }
                if *radius <= 0.0 {
                    return bad(format!("radius must be positive, got {radius} cm"));
                }
                if let Err(e) = wall(*thickness) {
                    return bad(e);
                }
            }
            UserShape::MeshPart {
                scale,
                offset,
                rotation,
                ..
            } => {
                if !finite(offset) || !rotation.is_none_or(|r| finite(&r)) {
                    return bad("offset and rotation must be finite numbers".into());
                }
                if !scale.is_finite() || *scale <= 0.0 {
                    return bad(format!("scale must be positive, got {scale}"));
                }
            }
        }
        let density = shape.density();
        if for_run && shape.material_id() == 0 && !shape.void() {
            return bad(
                "has no material; assign one, or make it void if it is empty space, before running"
                    .into(),
            );
        }
        if shape.material_id() != 0 {
            if !density.is_finite() || density < 0.0 {
                return bad(format!("density must be positive, got {density} g/cm³"));
            }
            if for_run && density == 0.0 {
                return bad(
                    "has a material but a density of 0; set its density before running".into(),
                );
            }
        }
    }
    Ok(())
}

/// Per-appended-region metadata for the scene/info panel.
pub struct ShapeMeta {
    pub material_id: usize,
    pub density: f64,
}

impl UserShape {
    pub fn material_id(&self) -> usize {
        match self {
            UserShape::Box { material_id, .. }
            | UserShape::Cylinder { material_id, .. }
            | UserShape::Sphere { material_id, .. }
            | UserShape::MeshPart { material_id, .. } => *material_id,
        }
    }
    /// Whether the user made this part empty space. Material 0 without it is a
    /// part nobody has given a material.
    fn void(&self) -> bool {
        match self {
            UserShape::Box { void, .. }
            | UserShape::Cylinder { void, .. }
            | UserShape::Sphere { void, .. }
            | UserShape::MeshPart { void, .. } => *void,
        }
    }
    fn density(&self) -> f64 {
        match self {
            UserShape::Box { density, .. }
            | UserShape::Cylinder { density, .. }
            | UserShape::Sphere { density, .. }
            | UserShape::MeshPart { density, .. } => *density,
        }
    }
    fn kind(&self) -> &'static str {
        match self {
            UserShape::Box { .. } => "box",
            UserShape::Cylinder { .. } => "cylinder",
            UserShape::Sphere { .. } => "sphere",
            UserShape::MeshPart { .. } => "imported part",
        }
    }
    pub fn name(&self) -> Option<&str> {
        match self {
            UserShape::Box { name, .. }
            | UserShape::Cylinder { name, .. }
            | UserShape::Sphere { name, .. }
            | UserShape::MeshPart { name, .. } => name.as_deref(),
        }
    }
    pub(crate) fn overlap_priority(&self) -> i32 {
        match self {
            UserShape::Box {
                overlap_priority, ..
            }
            | UserShape::Cylinder {
                overlap_priority, ..
            }
            | UserShape::Sphere {
                overlap_priority, ..
            }
            | UserShape::MeshPart {
                overlap_priority, ..
            } => *overlap_priority,
        }
    }
    /// (outer surface, optional inner surface) for the hollow subtract.
    fn surfaces(&self) -> (Surface, Option<Surface>) {
        match self {
            UserShape::Box {
                center,
                size,
                rotation,
                thickness,
                ..
            } => {
                let rot = rotation.filter(|r| r.iter().any(|a| *a != 0.0));
                let mk = |sz: [f64; 3]| match rot {
                    Some(r) => rotated_box_surface(*center, sz, r),
                    None => box_surface(*center, sz),
                };
                let outer = mk(*size);
                let inner = if *thickness > 0.0 {
                    let inner_size = [
                        size[0] - 2.0 * thickness,
                        size[1] - 2.0 * thickness,
                        size[2] - 2.0 * thickness,
                    ];
                    if inner_size.iter().all(|d| *d > 0.0) {
                        Some(mk(inner_size))
                    } else {
                        None
                    }
                } else {
                    None
                };
                (outer, inner)
            }
            UserShape::Cylinder {
                base,
                axis,
                radius,
                thickness,
                ..
            } => {
                let outer = Surface::Rcc {
                    vx: base[0],
                    vy: base[1],
                    vz: base[2],
                    hx: axis[0],
                    hy: axis[1],
                    hz: axis[2],
                    r: *radius,
                };
                let inner = if *thickness > 0.0 && radius - thickness > 0.0 {
                    Some(Surface::Rcc {
                        vx: base[0],
                        vy: base[1],
                        vz: base[2],
                        hx: axis[0],
                        hy: axis[1],
                        hz: axis[2],
                        r: radius - thickness,
                    })
                } else {
                    None
                };
                (outer, inner)
            }
            UserShape::Sphere {
                center,
                radius,
                thickness,
                ..
            } => {
                let outer = Surface::Sph {
                    cx: center[0],
                    cy: center[1],
                    cz: center[2],
                    r: *radius,
                };
                let inner = if *thickness > 0.0 && radius - thickness > 0.0 {
                    Some(Surface::Sph {
                        cx: center[0],
                        cy: center[1],
                        cz: center[2],
                        r: radius - thickness,
                    })
                } else {
                    None
                };
                (outer, inner)
            }
            UserShape::MeshPart {
                file,
                part,
                instance,
                scale,
                rotation,
                offset,
                ..
            } => (
                // Unresolved reference; scene/deck builders resolve it via
                // geometry::resolve_mesh_refs (needs the step-import feature).
                Surface::MeshRef {
                    file: file.clone(),
                    part: part.clone(),
                    instance: instance.clone(),
                    scale: *scale,
                    rotate: *rotation,
                    offset: *offset,
                },
                None,
            ),
        }
    }
}

fn box_surface(center: [f64; 3], size: [f64; 3]) -> Surface {
    Surface::Rpp {
        xmin: center[0] - size[0] / 2.0,
        xmax: center[0] + size[0] / 2.0,
        ymin: center[1] - size[1] / 2.0,
        ymax: center[1] + size[1] / 2.0,
        zmin: center[2] - size[2] / 2.0,
        zmax: center[2] + size[2] / 2.0,
    }
}

/// Rotated box → `BOX` macrobody: rotate the three edge vectors by the Euler
/// angles (degrees, fixed world axes, X → Y → Z order) and anchor the corner
/// so the box stays centred on `center`.
fn rotated_box_surface(center: [f64; 3], size: [f64; 3], rot_deg: [f64; 3]) -> Surface {
    let (sx, cx) = rot_deg[0].to_radians().sin_cos();
    let (sy, cy) = rot_deg[1].to_radians().sin_cos();
    let (sz, cz) = rot_deg[2].to_radians().sin_cos();
    // R = Rz · Ry · Rx (row-major rows).
    let r = [
        [cz * cy, cz * sy * sx - sz * cx, cz * sy * cx + sz * sx],
        [sz * cy, sz * sy * sx + cz * cx, sz * sy * cx - cz * sx],
        [-sy, cy * sx, cy * cx],
    ];
    let col = |j: usize, len: f64| [r[0][j] * len, r[1][j] * len, r[2][j] * len];
    let a1 = col(0, size[0]);
    let a2 = col(1, size[1]);
    let a3 = col(2, size[2]);
    let v = [
        center[0] - (a1[0] + a2[0] + a3[0]) / 2.0,
        center[1] - (a1[1] + a2[1] + a3[1]) / 2.0,
        center[2] - (a1[2] + a2[2] + a3[2]) / 2.0,
    ];
    Surface::BoxMb { v, a1, a2, a3 }
}

/// Append `shapes` to `geometry` as new surfaces + regions. Returns one
/// [`ShapeMeta`] per appended region, aligned to the new region ids.
pub fn append_shapes(geometry: &mut Geometry, shapes: &[UserShape]) -> Vec<ShapeMeta> {
    let mut metas = Vec::with_capacity(shapes.len());
    for (i, shape) in shapes.iter().enumerate() {
        let (outer, inner) = shape.surfaces();

        let outer_id = geometry.surfaces.len();
        geometry.surfaces.push(outer);

        let tree = if let Some(inner) = inner {
            let inner_id = geometry.surfaces.len();
            geometry.surfaces.push(inner);
            RegionNode::Intersection(vec![
                RegionNode::Halfspace {
                    surface_id: outer_id,
                    sense: Sense::Negative,
                },
                RegionNode::Halfspace {
                    surface_id: inner_id,
                    sense: Sense::Positive,
                },
            ])
        } else {
            RegionNode::Halfspace {
                surface_id: outer_id,
                sense: Sense::Negative,
            }
        };

        let region_id = geometry.regions.len();
        let name = shape
            .name()
            .map(|s| s.to_string())
            .unwrap_or_else(|| format!("shape_{}", i + 1));
        geometry.regions.push(Region {
            id: region_id,
            name,
            material_id: shape.material_id(),
            density: (shape.material_id() != 0 && shape.density() > 0.0)
                .then(|| CellDensity::Mass(shape.density())),
            importance: 1.0,
            is_void: shape.material_id() == 0,
            is_world: false,
            tree,
        });
        metas.push(ShapeMeta {
            material_id: shape.material_id(),
            density: shape.density(),
        });
    }
    // Surfaces/regions changed: the TLAS must rebuild before the next query.
    geometry.invalidate_accel();
    metas
}

/// Region ids in the order that decides who keeps an overlap, first wins: GUI
/// shapes by descending `overlap_priority` (list order between equals), then the
/// base deck's cells in deck order. `n_regions` counts both.
///
/// The one statement of the rule. The mass check, the ray preview and the
/// emitted run deck ([`crate::deck`]) all resolve overlaps from it, so what the
/// GUI reports is what a run transports.
pub fn overlap_order(n_regions: usize, shapes: &[UserShape]) -> Vec<usize> {
    let base = n_regions - shapes.len().min(n_regions);
    let mut order: Vec<usize> = (base..n_regions).collect();
    // Stable sort: list order survives between equal priorities.
    order.sort_by_key(|&id| std::cmp::Reverse(shapes[id - base].overlap_priority()));
    order.extend(0..base);
    order
}

/// Reorder the regions into [`overlap_order`], so `which_region` (first match)
/// resolves every overlap by that rule. Region ids are renumbered; returns the
/// original id of each region in the new order.
pub fn reorder_by_overlap(geometry: &mut Geometry, shapes: &[UserShape]) -> Vec<usize> {
    let order = overlap_order(geometry.regions.len(), shapes);
    let mut old: Vec<Option<Region>> = std::mem::take(&mut geometry.regions)
        .into_iter()
        .map(Some)
        .collect();
    geometry.regions = order
        .iter()
        .enumerate()
        .map(|(new_id, &old_id)| {
            let mut region = old[old_id].take().expect("each region is listed once");
            region.id = new_id;
            region
        })
        .collect();
    geometry.invalidate_accel();
    order
}

/// An empty geometry to append shapes onto when there is no base deck. Surface
/// index 0 is a placeholder (matches the parser's 1-indexed surface convention).
pub fn empty_geometry() -> Geometry {
    Geometry::new(vec![Surface::Pz(f64::INFINITY)], vec![], vec![])
}

#[cfg(test)]
mod tests {
    use super::*;
    use glam::DVec3;

    fn sphere(radius: f64, thickness: f64, material_id: usize, density: f64) -> UserShape {
        UserShape::Sphere {
            center: [0.0; 3],
            radius,
            thickness,
            material_id,
            density,
            name: None,
            overlap_priority: 0,
            void: false,
        }
    }

    #[test]
    fn validate_refuses_shapes_that_are_not_solids() {
        assert!(validate(&[sphere(5.0, 0.5, 182, 2.7)], true).is_ok());
        // Thicker than the radius is a solid, as `surfaces` builds it.
        assert!(validate(&[sphere(5.0, 9.0, 182, 2.7)], true).is_ok());
        let err = |s: UserShape| validate(&[s], true).unwrap_err();
        // No material: fine to draw, not to run.
        assert!(validate(&[sphere(5.0, 0.0, 0, 0.0)], false).is_ok());
        assert!(err(sphere(5.0, 0.0, 0, 0.0)).contains("has no material"));
        // Void on purpose: density is not read.
        let hole: UserShape = serde_json::from_str(
            r#"{"kind":"sphere","center":[0,0,0],"radius":5,"material_id":0,"void":true}"#,
        )
        .unwrap();
        assert!(validate(&[hole], true).is_ok());
        assert!(err(sphere(-5.0, 0.5, 182, 2.7)).contains("radius must be positive"));
        assert!(err(sphere(0.0, 0.0, 182, 2.7)).contains("radius must be positive"));
        assert!(err(sphere(5.0, -1.0, 182, 2.7)).contains("wall thickness"));
        assert!(err(sphere(5.0, 0.0, 182, 0.0)).contains("density of 0"));
        // Drawing a shape whose density is not typed yet is fine; running it is not.
        assert!(validate(&[sphere(5.0, 0.0, 182, 0.0)], false).is_ok());
        assert!(validate(&[sphere(5.0, 0.0, 182, -2.7)], false).is_err());
        assert!(err(sphere(5.0, 0.0, 182, -2.7)).contains("density must be positive"));
        assert!(err(sphere(f64::NAN, 0.0, 182, 2.7)).contains("finite"));
        let flat = UserShape::Box {
            center: [0.0; 3],
            size: [0.0, 10.0, -3.0],
            rotation: None,
            thickness: 0.0,
            material_id: 182,
            density: 2.7,
            name: Some("lid".into()),
            overlap_priority: 0,
            void: false,
        };
        let e = err(flat);
        assert!(
            e.starts_with("shape 'lid':") && e.contains("every size must be positive"),
            "{e}"
        );
        let stub = UserShape::Cylinder {
            base: [0.0; 3],
            axis: [0.0; 3],
            radius: 1.0,
            thickness: 0.0,
            material_id: 182,
            density: 2.7,
            name: None,
            overlap_priority: 0,
            void: false,
        };
        // The second shape is the bad one, and the message says which.
        let e = validate(&[sphere(1.0, 0.0, 0, 0.0), stub], false).unwrap_err();
        assert!(
            e.starts_with("shape 2 (cylinder):") && e.contains("zero length"),
            "{e}"
        );
    }

    #[test]
    fn solid_sphere_shape_appends_region() {
        let mut g = empty_geometry();
        let metas = append_shapes(
            &mut g,
            &[UserShape::Sphere {
                center: [0.0, 0.0, 0.0],
                radius: 5.0,
                thickness: 0.0,
                material_id: 1,
                density: 2.7,
                name: None,
                overlap_priority: 0,
                void: false,
            }],
        );
        assert_eq!(metas.len(), 1);
        assert_eq!(g.regions.len(), 1);
        let r = &g.regions[0];
        assert!(r.tree.contains(DVec3::ZERO, &g.surfaces));
        assert!(!r.tree.contains(DVec3::new(6.0, 0.0, 0.0), &g.surfaces));
    }

    #[test]
    fn hollow_sphere_is_a_shell() {
        let mut g = empty_geometry();
        append_shapes(
            &mut g,
            &[UserShape::Sphere {
                center: [0.0, 0.0, 0.0],
                radius: 5.0,
                thickness: 1.0,
                material_id: 1,
                density: 2.7,
                name: Some("shell".into()),
                overlap_priority: 0,
                void: false,
            }],
        );
        let r = &g.regions[0];
        // Centre is hollow (outside inner r=4).
        assert!(!r.tree.contains(DVec3::ZERO, &g.surfaces));
        // Wall between r=4 and r=5.
        assert!(r.tree.contains(DVec3::new(4.5, 0.0, 0.0), &g.surfaces));
        // Outside r=5.
        assert!(!r.tree.contains(DVec3::new(5.5, 0.0, 0.0), &g.surfaces));
        assert_eq!(r.name, "shell");
    }

    #[test]
    fn hollow_box_wall() {
        let mut g = empty_geometry();
        append_shapes(
            &mut g,
            &[UserShape::Box {
                center: [0.0, 0.0, 0.0],
                size: [10.0, 10.0, 10.0],
                rotation: None,
                thickness: 1.0,
                material_id: 2,
                density: 1.0,
                name: None,
                overlap_priority: 0,
                void: false,
            }],
        );
        let r = &g.regions[0];
        assert!(!r.tree.contains(DVec3::ZERO, &g.surfaces)); // hollow interior
        assert!(r.tree.contains(DVec3::new(4.5, 0.0, 0.0), &g.surfaces)); // wall
        assert!(!r.tree.contains(DVec3::new(6.0, 0.0, 0.0), &g.surfaces)); // outside
    }

    #[test]
    fn rotated_box_45_deg_containment() {
        // 4×4×4 box at the origin rotated 45° about z: xy cross-section is a
        // diamond with vertices at (±2√2, 0) and (0, ±2√2).
        let mut g = empty_geometry();
        append_shapes(
            &mut g,
            &[UserShape::Box {
                center: [0.0, 0.0, 0.0],
                size: [4.0, 4.0, 4.0],
                rotation: Some([0.0, 0.0, 45.0]),
                thickness: 0.0,
                material_id: 1,
                density: 2.7,
                name: None,
                overlap_priority: 0,
                void: false,
            }],
        );
        let r = &g.regions[0];
        assert!(r.tree.contains(DVec3::ZERO, &g.surfaces));
        // The unrotated corner region (2.2, 2.2) is outside the diamond…
        assert!(!r.tree.contains(DVec3::new(2.2, 2.2, 0.0), &g.surfaces));
        // …while (2.5, 0) is inside it (|x|+|y| < 2√2 ≈ 2.83).
        assert!(r.tree.contains(DVec3::new(2.5, 0.0, 0.0), &g.surfaces));
        assert!(!r.tree.contains(DVec3::new(3.0, 0.0, 0.0), &g.surfaces));
    }
}
