//! Areal-depth segments along a ray through layered shield materials.

use crate::physics::MaterialKind;
use glam::DVec3;

use super::analytic;

/// One contiguous material interval along a ray, in areal density [g/cm²].
#[derive(Debug, Clone, PartialEq)]
pub struct MaterialSegment {
    pub material: MaterialKind,
    pub thickness_g_cm2: f64,
}

/// Shield path depth: per-material segments and total areal density.
#[derive(Debug, Clone, PartialEq)]
pub struct RayPathDepth {
    pub segments: Vec<MaterialSegment>,
    pub total_g_cm2: f64,
}

impl RayPathDepth {
    pub fn single(material: MaterialKind, thickness_g_cm2: f64) -> Self {
        Self {
            segments: vec![MaterialSegment {
                material,
                thickness_g_cm2,
            }],
            total_g_cm2: thickness_g_cm2,
        }
    }

    pub fn from_segments(segments: Vec<MaterialSegment>) -> Self {
        let total_g_cm2 = segments.iter().map(|s| s.thickness_g_cm2).sum();
        Self {
            segments,
            total_g_cm2,
        }
    }
}

/// Layer input: material and face-normal areal thickness [g/cm²].
pub type LayerTau = (MaterialKind, f64);

/// Slant areal depth through a 1-D layer stack (normal = +z).
pub fn slab_stack_path(dir: DVec3, layers: &[LayerTau]) -> RayPathDepth {
    let mu = dir.z.abs().max(1e-9);
    let path_scale = 1.0 / mu;
    let segments = layers
        .iter()
        .map(|(material, tau)| MaterialSegment {
            material: *material,
            thickness_g_cm2: tau * path_scale,
        })
        .collect();
    RayPathDepth::from_segments(segments)
}

/// Constant total depth for a concentric shell (detector at centre).
pub fn spherical_shell_path(layers: &[LayerTau]) -> RayPathDepth {
    let segments = layers
        .iter()
        .map(|(material, tau)| MaterialSegment {
            material: *material,
            thickness_g_cm2: *tau,
        })
        .collect();
    RayPathDepth::from_segments(segments)
}

/// Slant areal depth through a uniform cube centered on the detector.
pub fn cube_uniform_path(
    dir: DVec3,
    half_width_cm: f64,
    density_g_cm3: f64,
    material: MaterialKind,
) -> RayPathDepth {
    let total = analytic::cube_slant_thickness_from_direction(dir, half_width_cm, density_g_cm3);
    RayPathDepth::single(material, total)
}

/// Slant areal depth through a z-stacked cubic block (equal half-width on all axes).
///
/// Layers are ordered from the detector outward along ±z; lateral exit uses the
/// analytic cube path length `t = min(h/|n̂_x|, h/|n̂_y|, h/|n̂_z|)` with
/// `h = Σ τ_i/ρ_i`. Areal depth along the ray is allocated to layers in z order
/// up to `|n̂_z| · t`, then any remaining path length uses the last layer's density.
pub fn cube_layered_z_path(
    dir: DVec3,
    layers: &[LayerTau],
    fallback_material: MaterialKind,
) -> RayPathDepth {
    if layers.is_empty() {
        return RayPathDepth::from_segments(vec![]);
    }
    if layers.len() == 1 {
        let (material, tau_face) = layers[0];
        let rho = material.density_g_cm3();
        let half_width = tau_face / rho;
        return cube_uniform_path(dir, half_width, rho, material);
    }

    let half_width_cm: f64 = layers.iter().map(|(m, tau)| tau / m.density_g_cm3()).sum();
    let u = dir.normalize();
    let inv_max = analytic::inv_abs_or_inf(u.x)
        .min(analytic::inv_abs_or_inf(u.y))
        .min(analytic::inv_abs_or_inf(u.z));
    let t_cm = half_width_cm * inv_max;
    let z_travel_cm = u.z.abs() * t_cm;

    let mut segments = Vec::with_capacity(layers.len());
    let mut remaining_z = z_travel_cm;
    for (material, tau_face) in layers {
        let rho = material.density_g_cm3();
        let phys = tau_face / rho;
        let in_layer = remaining_z.min(phys);
        if in_layer > 0.0 {
            segments.push(MaterialSegment {
                material: *material,
                thickness_g_cm2: in_layer * rho,
            });
            remaining_z -= in_layer;
        }
        if remaining_z <= 1e-15 {
            break;
        }
    }
    // Oblique rays whose exit face is ±x/±y still traverse `t_cm` of material;
    // assign the non-z portion to the outermost layer.
    let z_areal: f64 = segments.iter().map(|s| s.thickness_g_cm2).sum();
    let total = t_cm
        * layers
            .last()
            .map(|(m, _)| m.density_g_cm3())
            .unwrap_or(fallback_material.density_g_cm3());
    if total > z_areal + 1e-12 {
        if let Some(last) = segments.last_mut() {
            last.thickness_g_cm2 += total - z_areal;
        } else {
            segments.push(MaterialSegment {
                material: fallback_material,
                thickness_g_cm2: total,
            });
        }
    }
    RayPathDepth::from_segments(segments)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::physics::MaterialKind;
    use std::str::FromStr;

    #[test]
    fn two_layer_slab_stack_hand_calc() {
        let al = MaterialKind::Al;
        let cu = MaterialKind::from_str("copper").unwrap();
        let layers = [(al, 0.1), (cu, 0.2)];
        // μ = 0.5 → scale 2.0
        let dir = DVec3::new(0.0, (3.0_f64).sqrt() / 2.0, 0.5);
        let path = slab_stack_path(dir, &layers);
        assert!((path.total_g_cm2 - 0.6).abs() < 1e-12);
        assert_eq!(path.segments.len(), 2);
        assert!((path.segments[0].thickness_g_cm2 - 0.2).abs() < 1e-12);
        assert!((path.segments[1].thickness_g_cm2 - 0.4).abs() < 1e-12);
        assert_eq!(path.segments[0].material, al);
        assert_eq!(path.segments[1].material, cu);
    }

    #[test]
    fn sphere_sums_layers() {
        let al = MaterialKind::Al;
        let cu = MaterialKind::from_str("copper").unwrap();
        let path = spherical_shell_path(&[(al, 0.1), (cu, 0.2)]);
        assert!((path.total_g_cm2 - 0.3).abs() < 1e-12);
    }
}
