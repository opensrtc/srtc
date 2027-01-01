//! Ray-trace the CSG from a point over 4π and report per-ray traversed areal
//! density, so the viewer can show where radiation reaches the detector through the
//! least material (i.e. where most dose comes from).

use std::collections::HashMap;

use anyhow::Result;
use geometry::raytrace::fibonacci_sphere;
use geometry::{Aabb, DetectorKind, Geometry};
use glam::DVec3;
use serde::Serialize;

use crate::scene::{build_geometry_and_meta, scene_bounds};
use crate::shapes::UserShape;

/// One traced ray: unit `dir`, total traversed areal density, and the geometric
/// length to the world boundary (for drawing the segment).
#[derive(Debug, Clone, Serialize)]
pub struct RayOut {
    pub dir: [f64; 3],
    pub total_g_cm2: f64,
    pub length_cm: f64,
    /// Dose this direction contributes [rad/day / 4π-average terms], present
    /// when a dose-depth curve was supplied: curve(total_g_cm2).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dose_rad_day: Option<f64>,
}

/// Ray-trace result with the origin and the distribution range used for filtering.
#[derive(Debug, Clone, Serialize)]
pub struct RaysModel {
    pub origin: [f64; 3],
    pub rays: Vec<RayOut>,
    pub min_g_cm2: f64,
    pub max_g_cm2: f64,
    /// 10th-percentile areal density — the default max-thickness threshold that
    /// shows the 10% of rays traversing the least material.
    pub p10_g_cm2: f64,
    /// Model mass [g] from the same 4π cast (r²-weighted radial integral), so the
    /// dose-entry trace doubles as a mass estimate.
    pub mass_g: f64,
    /// 4π-averaged raytrace dose [rad/day] when a curve was supplied
    /// (mean over rays of curve(total) — the raytrace point-dose estimator).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub total_dose_rad_day: Option<f64>,
}

/// Minimal dose-depth curve for the rays overlay: mirrors
/// `srtc::raytrace::curve` semantics (units header `depth (mm <Material>),
/// dose (rad/day)` or g/cm² columns; clamped log-log interpolation when
/// positive). viewer-server deliberately does not depend on srtc-rs.
#[derive(Debug, Clone)]
pub struct RayDoseCurve {
    depths_g_cm2: Vec<f64>,
    doses_rad_day: Vec<f64>,
    /// The electrons' and photons' part of each dose: all of it where the file does
    /// not split it by particle.
    light: Vec<f64>,
    /// The dose column's own label, e.g. `dose (rad/day)`; `dose` without a header.
    pub dose_label: String,
}

impl RayDoseCurve {
    /// `density_of` gives a material's density [g/cm³] by the name in the units
    /// header: depths in mm mean nothing without the right one.
    pub fn from_csv_text(text: &str, density_of: &dyn Fn(&str) -> Option<f64>) -> Result<Self> {
        let mut dose_label = "dose".to_string();
        let mut depth_scale = 1.0; // multiplier converting column-1 into g/cm²
        let mut depths = Vec::new();
        let mut doses = Vec::new();
        let mut light = Vec::new();
        let mut light_cols: Option<Vec<usize>> = None;
        for line in text.lines().map(str::trim) {
            // A comment after the first depth opens an appended section (spectra,
            // heavy ions, LET), whose rows are not depths and doses.
            if line.starts_with('#') && !depths.is_empty() {
                break;
            }
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = line.split(',').map(str::trim).collect();
            if cols.len() < 2 {
                continue;
            }
            if cols[0]
                .chars()
                .next()
                .is_some_and(|c| c.is_alphabetic() || c == '"')
            {
                // Units header, e.g. `depth (mm Iron), dose (rad/day)`.
                dose_label = cols[1].to_string();
                if cols.len() > 2 {
                    light_cols = Some(
                        (2..cols.len())
                            .filter(|&i| {
                                let c = cols[i].to_ascii_lowercase();
                                c.starts_with("electron") || c.starts_with("photon")
                            })
                            .collect(),
                    );
                }
                let lower = cols[0].to_ascii_lowercase();
                if lower.contains("mm") {
                    let name = cols[0]
                        .split_once("mm")
                        .map_or("", |(_, rest)| rest)
                        .trim_matches(|c: char| !c.is_alphanumeric());
                    // `depth (mm)` and `depth_mm` name no material: aluminium.
                    let name = if name.is_empty() { "aluminum" } else { name };
                    let rho = density_of(name).ok_or_else(|| {
                        anyhow::anyhow!(
                            "its depths are in mm of '{name}', which is not a known material"
                        )
                    })?;
                    depth_scale = rho / 10.0; // mm → g/cm²
                }
                continue;
            }
            let (Ok(d), Ok(v)) = (cols[0].parse::<f64>(), cols[1].parse::<f64>()) else {
                continue;
            };
            depths.push(d * depth_scale);
            doses.push(v);
            light.push(match &light_cols {
                Some(at) => at
                    .iter()
                    .filter_map(|&i| cols.get(i)?.parse::<f64>().ok())
                    .sum::<f64>()
                    .min(v),
                None => v,
            });
        }
        if depths.len() < 2 {
            anyhow::bail!("dose curve needs at least two numeric rows");
        }
        Ok(Self {
            depths_g_cm2: depths,
            doses_rad_day: doses,
            light,
            dose_label,
        })
    }

    /// Clamped interpolation; log-log when the bracketing points allow it
    /// (mirrors `DoseDepthCurve::dose_at`).
    pub fn dose_at(&self, depth_g_cm2: f64) -> f64 {
        self.value_at(&self.doses_rad_day, depth_g_cm2)
    }

    fn value_at(&self, y: &[f64], depth_g_cm2: f64) -> f64 {
        let d = &self.depths_g_cm2;
        if depth_g_cm2 <= d[0] {
            return y[0];
        }
        if depth_g_cm2 >= *d.last().unwrap() {
            return *y.last().unwrap();
        }
        let idx = d.partition_point(|&x| x < depth_g_cm2).saturating_sub(1);
        let (x0, x1, y0, y1) = (d[idx], d[idx + 1], y[idx], y[idx + 1]);
        if x0 > 0.0 && x1 > 0.0 && y0 > 0.0 && y1 > 0.0 {
            let t = (depth_g_cm2.ln() - x0.ln()) / (x1.ln() - x0.ln());
            (y0.ln() + t * (y1.ln() - y0.ln())).exp()
        } else {
            let t = (depth_g_cm2 - x0) / (x1 - x0);
            y0 + t * (y1 - y0)
        }
    }

    /// The shallowest depth [g/cm²] at which `y` has fallen to `value`: the inverse
    /// of [`Self::value_at`], clamped to the curve's ends.
    fn depth_for(&self, y: &[f64], value: f64) -> f64 {
        let d = &self.depths_g_cm2;
        let Some(i) = y.iter().position(|&v| v <= value) else {
            return *d.last().unwrap();
        };
        if i == 0 {
            return d[0];
        }
        let (x0, x1, y0, y1) = (d[i - 1], d[i], y[i - 1], y[i]);
        if y0 <= y1 {
            return x1;
        }
        if x0 > 0.0 && y1 > 0.0 {
            let t = (value.ln() - y0.ln()) / (y1.ln() - y0.ln());
            (x0.ln() + t * (x1.ln() - x0.ln())).exp()
        } else {
            x0 + (value - y0) / (y1 - y0) * (x1 - x0)
        }
    }
}

/// One ray's shield: (material id, areal density [g/cm²]), detector outwards.
pub type RayStack = Vec<(usize, f64)>;

/// A dose built from one curve per material.
pub struct LayeredDose {
    pub dose: f64,
    /// The part of it from rays on which the electrons have run out of range. There
    /// the dose hangs on the last few percent of range, then on where the
    /// bremsstrahlung was made, and equal doses no longer mean equal spectra.
    pub doubtful_share: f64,
}

/// Electron dose left, as a fraction of the bare detector's, below which layers do
/// not combine. Against 1D runs through the layers under AE9: 0.99-1.16 above
/// 8e-4, 0.43-5.6 below 1.1e-4.
const ELECTRONS_SPENT: f64 = 3e-4;

/// Dose behind layered rays from one curve per material, all of one environment.
///
/// Going inwards, each layer continues on its own material's curve from the depth
/// at which that curve already gives the dose so far. Electrons (with the photons
/// they make) and protons and ions are carried separately: the same total can be
/// a different mix behind a different material. For one material this is the curve
/// itself. `None` when a material on some ray has no curve.
pub fn layered_dose(
    rays: &[RayStack],
    curves: &HashMap<usize, &RayDoseCurve>,
) -> Option<LayeredDose> {
    let any = curves.values().next()?;
    // (light, heavy) dose columns of every curve.
    let parts: HashMap<usize, [Vec<f64>; 2]> = curves
        .iter()
        .map(|(id, c)| {
            let heavy = c.doses_rad_day.iter().zip(&c.light).map(|(d, l)| d - l);
            (*id, [c.light.clone(), heavy.collect()])
        })
        .collect();
    let (mut dose, mut doubtful) = (0.0, 0.0);
    for ray in rays {
        if let [(material, areal)] = ray[..] {
            dose += curves.get(&material)?.dose_at(areal);
            continue;
        }
        if ray.is_empty() {
            dose += any.dose_at(0.0);
            continue;
        }
        for part in 0..2 {
            let mut at = None;
            for (material, areal) in ray.iter().rev() {
                let (curve, y) = (curves.get(material)?, &parts[material][part]);
                let start = at.map_or(0.0, |v| curve.depth_for(y, v));
                at = Some(curve.value_at(y, start + areal));
            }
            let value = at.unwrap_or(0.0);
            dose += value;
            let bare = curves[&ray[0].0].value_at(&parts[&ray[0].0][part], 0.0);
            if part == 0 && value < ELECTRONS_SPENT * bare {
                doubtful += value;
            }
        }
    }
    Some(LayeredDose {
        dose: dose / rays.len().max(1) as f64,
        doubtful_share: if dose > 0.0 { doubtful / dose } else { 0.0 },
    })
}

/// What each ray of a finished `srtc raytrace` crossed [g/cm²], from the geometry
/// and the ray grid in its run folder. All rays carry the same solid angle, so a
/// curve's dose at the detector is its plain mean over these. Tracing again is
/// cheap (no transport), and the run keeps only a 200-bin histogram, too coarse
/// for electrons.
pub fn run_ray_stacks(run_dir: &std::path::Path) -> Result<Vec<RayStack>> {
    let deck = std::fs::read_to_string(run_dir.join("raytrace.deck"))?;
    let card = deck
        .lines()
        .find(|l| l.starts_with("RAYTRACE "))
        .ok_or_else(|| anyhow::anyhow!("the run's deck has no RAYTRACE card"))?;
    let field = |key: &str| -> Result<f64> {
        card.split_whitespace()
            .find_map(|w| w.strip_prefix(key)?.strip_prefix('=')?.parse().ok())
            .ok_or_else(|| anyhow::anyhow!("the run's RAYTRACE card has no {key}"))
    };
    let origin = DVec3::new(
        field("DETECTOR_X")?,
        field("DETECTOR_Y")?,
        field("DETECTOR_Z")?,
    );
    let text = std::fs::read_to_string(run_dir.join("geometry.mcnp"))?;
    let scene = RayScene::build(Some(&text), Some(run_dir), &[])?;
    let density =
        |region: &geometry::Region| scene.densities.get(region.id).copied().unwrap_or(0.0);
    let dirs = engine_ray_grid(field("N_AZIMUTH")? as usize, field("N_POLAR")? as usize);
    Ok(scene
        .geometry
        .slant_depths_from_point_by_region(origin, &dirs, &density, 256)
        .iter()
        .map(|p| {
            let mut stack: RayStack = Vec::new();
            for s in p.segments.iter().filter(|s| s.areal_density_g_cm2 > 0.0) {
                match stack.last_mut() {
                    Some((m, t)) if *m == s.material_id => *t += s.areal_density_g_cm2,
                    _ => stack.push((s.material_id, s.areal_density_g_cm2)),
                }
            }
            stack
        })
        .collect())
}

/// The engine's ray grid (`srtc::raytrace::RayGrid`): midpoints uniform in cos θ
/// and in azimuth.
fn engine_ray_grid(n_azimuth: usize, n_polar: usize) -> Vec<DVec3> {
    let mut dirs = Vec::with_capacity(n_azimuth * n_polar);
    for i in 0..n_polar {
        let mu = -1.0 + (i as f64 + 0.5) * 2.0 / n_polar as f64;
        let sin_theta = (1.0 - mu * mu).max(0.0).sqrt();
        for j in 0..n_azimuth {
            let phi = (j as f64 + 0.5) * std::f64::consts::TAU / n_azimuth as f64;
            dirs.push(DVec3::new(sin_theta * phi.cos(), sin_theta * phi.sin(), mu));
        }
    }
    dirs
}

/// Cast `n_rays` over a Fibonacci 4π sphere from `origin` (or the first point
/// detector, or the scene centre).
pub fn trace_rays(
    base_text: Option<&str>,
    base_dir: Option<&std::path::Path>,
    shapes: &[UserShape],
    origin: Option<[f64; 3]>,
    n_rays: usize,
    curve: Option<&RayDoseCurve>,
) -> Result<RaysModel> {
    let scene = RayScene::build(base_text, base_dir, shapes)?;
    Ok(scene.cast(origin, n_rays, curve))
}

/// [`trace_rays`] from each of several origins, building the geometry once.
///
/// The viewer traces every point detector at once so the user can step between
/// them without a request per click; on a large CAD scene the geometry build is
/// most of a trace's cost, so one build per origin would multiply it.
pub fn trace_rays_many(
    base_text: Option<&str>,
    base_dir: Option<&std::path::Path>,
    shapes: &[UserShape],
    origins: &[[f64; 3]],
    n_rays: usize,
    curve: Option<&RayDoseCurve>,
) -> Result<Vec<RaysModel>> {
    let scene = RayScene::build(base_text, base_dir, shapes)?;
    Ok(origins
        .iter()
        .map(|o| scene.cast(Some(*o), n_rays, curve))
        .collect())
}

/// The geometry a ray fan is cast through, built once and reused per origin.
struct RayScene {
    geometry: Geometry,
    densities: Vec<f64>,
    bounds: Aabb,
}

impl RayScene {
    fn build(
        base_text: Option<&str>,
        base_dir: Option<&std::path::Path>,
        shapes: &[UserShape],
    ) -> Result<Self> {
        let (mut geometry, metas, _mesh_display) =
            build_geometry_and_meta(base_text, base_dir, shapes)?;

        // `which_region` returns the first matching region, so list the regions
        // in the order that settles overlaps, the one a run deck is written by.
        let order = crate::shapes::reorder_by_overlap(&mut geometry, shapes);
        // Each region at its own density [g/cm³]: two cells of one material may
        // differ (a solid part and a foam). Indexed by region id after the reorder.
        let densities = order.iter().map(|&id| metas[id].density).collect();
        let bounds = scene_bounds(&geometry);
        Ok(Self {
            geometry,
            densities,
            bounds,
        })
    }

    fn cast(
        &self,
        origin: Option<[f64; 3]>,
        n_rays: usize,
        curve: Option<&RayDoseCurve>,
    ) -> RaysModel {
        let geometry = &self.geometry;
        let bounds = self.bounds;
        let density =
            |region: &geometry::Region| self.densities.get(region.id).copied().unwrap_or(0.0);
        let origin = origin
            .map(|o| DVec3::new(o[0], o[1], o[2]))
            .or_else(|| first_point_detector(geometry))
            .unwrap_or_else(|| aabb_center(&bounds));

        let n = n_rays.clamp(16, 20_000);
        let dirs = fibonacci_sphere(n);
        let paths = geometry.slant_depths_from_point_by_region(origin, &dirs, &density, 256);

        // Same 4π fan, r²-weighted, gives the model mass for free — reuse the
        // traced paths instead of casting a second full fan.
        let d_omega = 4.0 * std::f64::consts::PI / paths.len().max(1) as f64;
        let mass_g: f64 = paths.iter().map(|p| p.radial_mass_moment() * d_omega).sum();

        let fallback_len = aabb_diagonal(&bounds);
        // Simulation boundary for the visualization: every ray is drawn out to the
        // scene's bounding sphere about the origin, so rays visibly travel through
        // world gaps (zero density) to a common boundary regardless of which parts
        // they hit. Thickness/color still encodes the traversed areal density.
        let boundary_len = {
            let mut r: f64 = 0.0;
            let (lo, hi) = (bounds.min, bounds.max);
            for ix in 0..8usize {
                let corner = DVec3::new(
                    if ix & 1 == 0 { lo[0] } else { hi[0] },
                    if ix & 2 == 0 { lo[1] } else { hi[1] },
                    if ix & 4 == 0 { lo[2] } else { hi[2] },
                );
                if corner.is_finite() {
                    r = r.max((corner - origin).length());
                }
            }
            if r > 0.0 {
                r * 1.02
            } else {
                fallback_len
            }
        };
        let mut rays = Vec::with_capacity(paths.len());
        let mut totals = Vec::with_capacity(paths.len());
        for p in &paths {
            let total = p.total_areal_density_g_cm2();
            let len = {
                let l = p.total_geometric_length();
                if l.is_finite() && l > 1e-6 {
                    l.max(boundary_len)
                } else {
                    boundary_len
                }
            };
            rays.push(RayOut {
                dir: [p.direction.x, p.direction.y, p.direction.z],
                total_g_cm2: total,
                length_cm: len,
                dose_rad_day: curve.map(|c| c.dose_at(total)),
            });
            totals.push(total);
        }

        totals.sort_by(f64::total_cmp);
        let total_dose_rad_day = curve.map(|c| {
            let _ = c;
            let n = rays.len().max(1) as f64;
            rays.iter().filter_map(|r| r.dose_rad_day).sum::<f64>() / n
        });
        RaysModel {
            origin: [origin.x, origin.y, origin.z],
            rays,
            min_g_cm2: totals.first().copied().unwrap_or(0.0),
            max_g_cm2: totals.last().copied().unwrap_or(0.0),
            p10_g_cm2: percentile(&totals, 0.10),
            mass_g,
            total_dose_rad_day,
        }
    }
}

fn first_point_detector(geometry: &Geometry) -> Option<DVec3> {
    geometry.detectors.iter().find_map(|d| match d.kind {
        DetectorKind::Point { position } => Some(position),
        _ => None,
    })
}

fn aabb_center(a: &Aabb) -> DVec3 {
    DVec3::new(
        0.5 * (a.min[0] + a.max[0]),
        0.5 * (a.min[1] + a.max[1]),
        0.5 * (a.min[2] + a.max[2]),
    )
}

fn aabb_diagonal(a: &Aabb) -> f64 {
    let dx = a.max[0] - a.min[0];
    let dy = a.max[1] - a.min[1];
    let dz = a.max[2] - a.min[2];
    (dx * dx + dy * dy + dz * dz).sqrt().max(1.0)
}

/// Value at quantile `q` in `[0,1]` of an ascending-sorted slice.
fn percentile(sorted: &[f64], q: f64) -> f64 {
    if sorted.is_empty() {
        return 0.0;
    }
    let idx = ((sorted.len() as f64 - 1.0) * q).round() as usize;
    sorted[idx.min(sorted.len() - 1)]
}

#[cfg(test)]
mod tests {
    use super::*;

    const DECK: &str = "\
1 SO 5
2 SO 10
10 1 -2.0 -1 imp=1.0
20 3 -1.0 1 -2 imp=1.0
30 0 2 imp=0.0
";

    #[test]
    fn rays_from_centre_have_expected_depth() {
        // From the centre through a 5-cm core (rho 2) and a 5-cm shell (rho 1):
        // total areal density = 5*2 + 5*1 = 15 g/cm² for every direction.
        let model = trace_rays(Some(DECK), None, &[], Some([0.0, 0.0, 0.0]), 200, None).unwrap();
        assert_eq!(model.rays.len(), 200);
        for r in &model.rays {
            assert!((r.total_g_cm2 - 15.0).abs() < 1e-6, "got {}", r.total_g_cm2);
            assert!(r.length_cm > 9.9); // reaches the r=10 boundary
        }
        assert!((model.p10_g_cm2 - 15.0).abs() < 1e-6);
    }

    /// Two cells of ONE material at different densities (a solid core inside a
    /// foam of the same material) are each traced at their own density.
    #[test]
    fn cells_of_one_material_keep_their_own_densities() {
        let deck =
            "1 SO 5\n2 SO 10\n10 1 -2.0 -1 imp=1.0\n20 1 -0.5 1 -2 imp=1.0\n30 0 2 imp=0.0\n";
        let model = trace_rays(Some(deck), None, &[], Some([0.0, 0.0, 0.0]), 50, None).unwrap();
        for r in &model.rays {
            assert!((r.total_g_cm2 - 12.5).abs() < 1e-6, "got {}", r.total_g_cm2);
        }
    }

    #[test]
    fn thinner_direction_has_less_material() {
        // A hollow box window: add a solid slab only on +x so that side is thicker.
        let shapes = vec![UserShape::Box {
            center: [8.0, 0.0, 0.0],
            size: [2.0, 20.0, 20.0],
            rotation: None,
            thickness: 0.0,
            material_id: 5,
            density: 10.0,
            name: None,
            overlap_priority: 0,
            void: false,
        }];
        let model =
            trace_rays(Some(DECK), None, &shapes, Some([0.0, 0.0, 0.0]), 400, None).unwrap();
        assert!(model.max_g_cm2 > model.min_g_cm2);
        // +x ray passes through the extra slab; -x ray does not.
        let plus_x = model
            .rays
            .iter()
            .min_by(|a, b| (a.dir[0] - 1.0).abs().total_cmp(&(b.dir[0] - 1.0).abs()))
            .unwrap();
        let minus_x = model
            .rays
            .iter()
            .min_by(|a, b| (a.dir[0] + 1.0).abs().total_cmp(&(b.dir[0] + 1.0).abs()))
            .unwrap();
        assert!(plus_x.total_g_cm2 > minus_x.total_g_cm2);
    }
}

#[cfg(test)]
mod detached_part_rays_tests {
    use super::*;

    /// Deck: detector cube (as a small dense sphere region here) + world only —
    /// the DETACHED part comes in as a GUI shape with its own material/density,
    /// exactly the reported scenario (detector in one part, separate part
    /// elsewhere). Rays crossing the detached part must pull ITS material
    /// (density 7.874) on top of the local part's, and every drawn ray must
    /// extend to the common simulation boundary.
    const DECK: &str = "\
1 SO 5
2 SO 100
10 1 -1.0 -1 imp=1.0
20 0 1 -2 imp=1.0
30 0 2 imp=0.0
";

    #[test]
    fn rays_accumulate_detached_part_material_and_reach_boundary() {
        let shapes = vec![UserShape::Sphere {
            center: [20.0, 0.0, 0.0],
            radius: 3.0,
            thickness: 0.0,
            material_id: 7,
            density: 7.874,
            name: None,
            overlap_priority: 0,
            void: false,
        }];
        let model =
            trace_rays(Some(DECK), None, &shapes, Some([0.0, 0.0, 0.0]), 2000, None).unwrap();

        let plus_x = model
            .rays
            .iter()
            .min_by(|a, b| (a.dir[0] - 1.0).abs().total_cmp(&(b.dir[0] - 1.0).abs()))
            .unwrap();
        let minus_x = model
            .rays
            .iter()
            .min_by(|a, b| (a.dir[0] + 1.0).abs().total_cmp(&(b.dir[0] + 1.0).abs()))
            .unwrap();
        // -x: local part only (5 cm × ρ1). +x: local part + ~6 cm of the
        // detached iron-density sphere (the nearest Fibonacci direction is a
        // near-diametral chord).
        // Measured 2026-11-28: −x 4.9999999999 (origin nudge only; was ±0.2).
        assert!(
            (minus_x.total_g_cm2 - 5.0).abs() < 1e-6,
            "-x should carry the local part only: {}",
            minus_x.total_g_cm2
        );
        // 5 cm of water, then this ray's own chord through the ball at x = 20.
        let along = 20.0 * plus_x.dir[0];
        let chord = 2.0 * (9.0 - (400.0 - along * along)).sqrt();
        let want = 5.0 + 7.874 * chord;
        assert!(
            chord > 5.0,
            "the nearest ray should be near-diametral: {chord}"
        );
        assert!(
            (plus_x.total_g_cm2 / want - 1.0).abs() < 1e-6,
            "+x: {} g/cm², expected {want}",
            plus_x.total_g_cm2
        );
        // Visualization contract: every ray reaches the simulation boundary.
        for r in &model.rays {
            assert!(
                r.length_cm >= 20.0,
                "ray must extend to the scene boundary, got {}",
                r.length_cm
            );
        }
    }
}

#[cfg(test)]
mod user_deck_regression {
    use super::*;

    /// The exact reported deck (examples/raytrace/viewer_geometry.mcnp): two
    /// overlapping r=3 spheres at the origin (first region wins) + a DETACHED
    /// r=3 sphere at z=7, detector at the origin, and — crucially — NO world
    /// cell, so the space between parts is region-less. All rays used to read
    /// a uniform 3·0.7899 ≈ 2.37 g/cm²; +z rays must also accumulate the
    /// detached sphere's ~6 cm chord.
    #[test]
    fn viewer_geometry_example_sees_the_detached_sphere() {
        let deck = std::fs::read_to_string(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../examples/raytrace/viewer_geometry.mcnp"
        ))
        .expect("example deck");
        let model = trace_rays(Some(&deck), None, &[], None, 4000, None).unwrap();

        let local = 3.0 * 0.7899;
        let with_detached = local + 6.0 * 0.7899;
        // Distribution must NOT be uniform any more.
        // Measured 2026-11-28: min 2.3696999999 (8e-11 off; was ±0.05), best
        // +z ray 7.0969 vs the diametral 7.1091 (1.2e-2 short — the nearest
        // of 4000 Fibonacci directions is not exactly +z; was ±0.3).
        assert!(
            (model.min_g_cm2 - local).abs() < 1e-6,
            "min should be the local sphere only: {}",
            model.min_g_cm2
        );
        assert!(
            model.max_g_cm2 > local + 3.0 * 0.7899,
            "max must include the detached sphere: {}",
            model.max_g_cm2
        );
        // The best +z ray carries close to the full diametral chord.
        let plus_z = model
            .rays
            .iter()
            .min_by(|a, b| (a.dir[2] - 1.0).abs().total_cmp(&(b.dir[2] - 1.0).abs()))
            .unwrap();
        assert!(
            (plus_z.total_g_cm2 - with_detached).abs() < 0.05,
            "+z ray should traverse both spheres: {} vs {}",
            plus_z.total_g_cm2,
            with_detached
        );
    }
}

#[cfg(test)]
mod ray_dose_curve_tests {
    use super::*;

    fn density_of(name: &str) -> Option<f64> {
        match name.to_ascii_lowercase().as_str() {
            "aluminum" => Some(2.699),
            "copper" => Some(8.96),
            _ => None,
        }
    }

    /// Depths in mm are converted at the shield's own density. A curve in copper was
    /// read at aluminium's, 3.3 times too shallow.
    #[test]
    fn mm_depths_take_the_named_materials_density() {
        let read =
            |h: &str| RayDoseCurve::from_csv_text(&format!("{h}\n1,50\n2,20\n"), &density_of);
        let cu = read("depth (mm Copper), dose (rad/day)").unwrap();
        assert!((cu.dose_at(0.896) - 50.0).abs() < 1e-9);
        assert_eq!(cu.dose_label, "dose (rad/day)");
        let bare = read("depth (mm), dose (Gy)").unwrap();
        assert!((bare.dose_at(0.2699) - 50.0).abs() < 1e-9);
        let err = read("depth (mm Unobtainium), dose (rad)").unwrap_err();
        assert!(err.to_string().contains("Unobtainium"), "{err}");
    }

    /// A curve made with heavy ions carries LET tables after the doses. Read on, they
    /// halved the dose at 1 mm.
    #[test]
    fn appended_sections_are_not_read_as_doses() {
        let doses = "depth (mm Aluminum), dose (rad/day)\n# made up\n0.5,100\n1,50\n2,20\n";
        let plain = RayDoseCurve::from_csv_text(doses, &density_of).unwrap();
        let with_let =
            format!("{doses}\n# LET depth_g_cm2,let_low,let_high\n0.1,0.2,0.3\n0.4,9e9,1\n");
        let with_let = RayDoseCurve::from_csv_text(&with_let, &density_of).unwrap();
        for depth in [0.1, 0.2699, 0.3, 5.0] {
            assert_eq!(plain.dose_at(depth), with_let.dose_at(depth));
        }
        assert!((plain.dose_at(0.2699) - 50.0).abs() < 1e-9);
    }

    /// Where every material attenuates exponentially the combined dose is known:
    /// exp(-Σ μ t), whatever the order. One material is its own curve, however it is
    /// cut; a material without a curve gives no answer rather than a wrong one.
    #[test]
    fn layers_combine_through_equal_dose() {
        let curve = |mu: f64| {
            let rows: String = (0..60)
                .map(|i| 0.01 * 1.15f64.powi(i))
                .map(|x| format!("{x},{}\n", 100.0 * (-mu * x).exp()))
                .collect();
            let text = format!("depth (g/cm2), dose (rad/day)\n0,100\n{rows}");
            RayDoseCurve::from_csv_text(&text, &density_of).unwrap()
        };
        let (a, b) = (curve(1.0), curve(3.0));
        let curves = HashMap::from([(1, &a), (2, &b)]);
        let dose = |rays: &[RayStack]| layered_dose(rays, &curves).map(|d| d.dose);
        let want = 100.0 * (-(0.5 + 3.0 * 0.2f64)).exp();
        for stack in [vec![(1, 0.5), (2, 0.2)], vec![(2, 0.2), (1, 0.5)]] {
            let got = dose(std::slice::from_ref(&stack)).unwrap();
            assert!(
                (got / want - 1.0).abs() < 0.01,
                "{stack:?}: {got} vs {want}"
            );
        }
        assert_eq!(dose(&[vec![(1, 0.7)]]).unwrap(), a.dose_at(0.7));
        let cut = dose(&[vec![(1, 0.3), (1, 0.4)]]).unwrap();
        assert!((cut / a.dose_at(0.7) - 1.0).abs() < 1e-9);
        // An open direction sees the bare detector; rays average.
        let half = dose(&[vec![], vec![(1, 0.7)]]).unwrap();
        assert!((half - 0.5 * (100.0 + a.dose_at(0.7))).abs() < 1e-9);
        assert!(dose(&[vec![(1, 0.5), (9, 0.2)]]).is_none());
    }

    /// Against 1D Monte Carlo runs through the real layers (`fixtures/layered_1d`:
    /// solid spheres, silicon detector, AE9 electrons and AP9 protons). The point of
    /// combining is the last column: one aluminium curve read at the same g/cm² is
    /// far worse behind tungsten.
    #[test]
    fn layered_curves_match_1d_runs_through_the_layers() {
        let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/layered_1d");
        let density = |name: &str| match name.to_ascii_lowercase().as_str() {
            "aluminum" => Some(2.6989),
            "tungsten" => Some(19.3),
            "copper" => Some(8.96),
            "iron" => Some(7.874),
            n if n.starts_with("polyethylene") => Some(0.93),
            _ => None,
        };
        let read = |tag: &str, p: &str| {
            let text = std::fs::read_to_string(format!("{dir}/{tag}_{p}.csv")).unwrap();
            RayDoseCurve::from_csv_text(&text, &density).unwrap()
        };
        let tags = ["AL", "W", "PE", "FE", "CU"];
        let rho = [2.6989, 19.3, 0.93, 7.874, 8.96];
        let id = |tag: &str| tags.iter().position(|t| *t == tag).unwrap();
        let runs = std::fs::read_to_string(format!("{dir}/runs.csv")).unwrap();
        let mut compared = 0;
        for particle in ["electron", "proton"] {
            let curves: Vec<_> = tags.iter().map(|t| read(t, particle)).collect();
            let by_id: HashMap<usize, &RayDoseCurve> = curves.iter().enumerate().collect();
            for line in runs.lines().filter(|l| l.starts_with(particle)) {
                let c: Vec<&str> = line.split(',').collect();
                let reference: f64 = c[2].parse().unwrap();
                // Written outside in; a ray stack goes from the detector outwards.
                let stack: RayStack = c[1]
                    .split('+')
                    .rev()
                    .map(|l| {
                        let (tag, mm) = l.trim().split_once(' ').unwrap();
                        let k = id(tag);
                        (k, mm.parse::<f64>().unwrap() * rho[k] / 10.0)
                    })
                    .collect();
                let total: f64 = stack.iter().map(|(_, t)| t).sum();
                let got = layered_dose(&[stack], &by_id).unwrap();
                let ratio = got.dose / reference;
                let single = curves[0].dose_at(total) / reference;
                println!(
                    "{particle} {}: layered {ratio:.2} (doubtful {:.0}%), Al alone {single:.2}",
                    c[1],
                    100.0 * got.doubtful_share
                );
                if got.doubtful_share > 0.0 {
                    // Known not to combine; the viewer says so.
                    assert!(particle == "electron" && c[1].contains("W 0.5"), "{line}");
                } else {
                    assert!((0.90..1.22).contains(&ratio), "{line}: {ratio}");
                    let worse = (single.ln()).abs() + 0.04 >= (ratio.ln()).abs();
                    assert!(worse, "{line}: {ratio} no better than aluminium's {single}");
                }
                compared += 1;
            }
        }
        assert_eq!(compared, 18, "rows compared");
    }

    /// Protons and electrons keep their own equivalent thickness: a mixed curve
    /// combines to the sum of the two, which its total alone would not give.
    #[test]
    fn a_mixed_environment_combines_particle_by_particle() {
        let curve = |mu_e: f64, mu_p: f64, only: Option<bool>| {
            let rows: String = std::iter::once(0.0)
                .chain((0..60).map(|i| 0.01 * 1.15f64.powi(i)))
                .map(|x| {
                    let e = if only == Some(false) {
                        0.0
                    } else {
                        1000.0 * (-mu_e * x).exp()
                    };
                    let p = if only == Some(true) {
                        0.0
                    } else {
                        10.0 * (-mu_p * x).exp()
                    };
                    format!("{x},{},{p},{e}\n", p + e)
                })
                .collect();
            let head = "depth (g/cm2), dose (rad/day), proton (rad/day), electron (rad/day)";
            RayDoseCurve::from_csv_text(&format!("{head}\n{rows}"), &density_of).unwrap()
        };
        let ray: RayStack = vec![(1, 0.6), (2, 0.4)];
        let dose = |only| {
            let (a, b) = (curve(3.0, 0.1, only), curve(8.0, 0.3, only));
            layered_dose(
                std::slice::from_ref(&ray),
                &HashMap::from([(1, &a), (2, &b)]),
            )
            .unwrap()
            .dose
        };
        let (mixed, electrons, protons) = (dose(None), dose(Some(true)), dose(Some(false)));
        assert!((mixed / (electrons + protons) - 1.0).abs() < 1e-9);
        let want = 1000.0 * (-(1.8 + 3.2f64)).exp() + 10.0 * (-(0.06 + 0.12f64)).exp();
        assert!((mixed / want - 1.0).abs() < 0.01, "{mixed} vs {want}");
    }

    /// Rays along the engine's own grid, through the run's own geometry: a slab
    /// covering half the sky, so the depths depend on direction.
    #[test]
    fn a_finished_runs_rays_are_traced_again_from_its_folder() {
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(
            dir.path().join("geometry.mcnp"),
            "c slab above the detector\n1 RPP -500 500 -500 500 1 2\n2 SO 2000\n\
             10 182 -2.0 -1 imp=1.0\n20 0 1 -2 imp=1.0\n30 0 2 imp=0.0\n",
        )
        .unwrap();
        std::fs::write(
            dir.path().join("raytrace.deck"),
            "RAYTRACE N_AZIMUTH=8 N_POLAR=4 GEOMETRY=MCNP DETECTOR_X=0 DETECTOR_Y=0 DETECTOR_Z=0 DETERMINISTIC=1\n",
        )
        .unwrap();
        let stacks = run_ray_stacks(dir.path()).unwrap();
        assert_eq!(stacks.len(), 32);
        let depths: Vec<f64> = stacks
            .iter()
            .map(|s| s.iter().map(|(_, t)| t).sum())
            .collect();
        // cos θ = -0.75, -0.25, 0.25, 0.75: nothing below, 2 g/cm² / cos θ above.
        for (i, d) in depths.iter().enumerate() {
            let want = [0.0, 0.0, 8.0, 2.0 / 0.75][i / 8];
            assert!((d - want).abs() < 1e-5, "ray {i}: {d} vs {want}");
        }
    }

    #[test]
    fn curve_parses_mm_header_and_interpolates() {
        // dose-depth-curve output format: mm depths with a material units header.
        let csv = "depth (mm Aluminum), dose (rad/day)\n0.5,100.0\n1,50\n2,20\n5,5\n10,1\n";
        let c = RayDoseCurve::from_csv_text(csv, &density_of).unwrap();
        // 1 mm Al = 0.2699 g/cm²; clamped ends; log-log interior.
        assert!((c.dose_at(0.2699) - 50.0).abs() < 1e-9);
        assert!((c.dose_at(0.0) - 100.0).abs() < 1e-9);
        assert!((c.dose_at(99.0) - 1.0).abs() < 1e-9);
        // 1.5 mm between 50 and 20: 50·1.5^(ln 0.4/ln 2) = 29.25 (linear gives 35).
        let mid = c.dose_at(0.5 * (0.2699 + 0.5398));
        let want = 50.0 * 1.5f64.powf(0.4f64.ln() / 2.0f64.ln());
        assert!(
            (mid - want).abs() < 1e-6,
            "log-log interior: {mid} vs {want}"
        );
    }

    #[test]
    fn rays_carry_per_ray_dose_and_band_signal() {
        // Fixture deck (detached sphere at +z): with a monotone curve, the thick
        // +z rays must carry LESS dose per ray than thin rays, and totals exist.
        let deck = std::fs::read_to_string(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../examples/raytrace/viewer_geometry.mcnp"
        ))
        .unwrap();
        let csv = "depth_g_cm2,dose_rad_day\n0.1,100\n1,50\n3,10\n8,1\n20,0.01\n";
        let curve = RayDoseCurve::from_csv_text(csv, &density_of).unwrap();
        let model = trace_rays(Some(&deck), None, &[], None, 1000, Some(&curve)).unwrap();
        // The dose at the point is the mean over equal solid angles.
        let mean = model
            .rays
            .iter()
            .map(|r| r.dose_rad_day.unwrap())
            .sum::<f64>()
            / model.rays.len() as f64;
        let total = model.total_dose_rad_day.unwrap();
        assert!((total / mean - 1.0).abs() < 1e-9, "{total} vs mean {mean}");
        let plus_z = model
            .rays
            .iter()
            .min_by(|a, b| (a.dir[2] - 1.0).abs().total_cmp(&(b.dir[2] - 1.0).abs()))
            .unwrap();
        let minus_z = model
            .rays
            .iter()
            .min_by(|a, b| (a.dir[2] + 1.0).abs().total_cmp(&(b.dir[2] + 1.0).abs()))
            .unwrap();
        assert!(
            plus_z.dose_rad_day.unwrap() < minus_z.dose_rad_day.unwrap(),
            "thicker (+z through the detached sphere) must contribute less dose"
        );
    }

    /// One build, several origins: each fan must be exactly what a single-origin
    /// call from that point returns, in request order.
    #[test]
    fn many_origins_match_one_at_a_time() {
        let deck = std::fs::read_to_string(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../examples/raytrace/viewer_geometry.mcnp"
        ))
        .unwrap();
        let csv = "depth_g_cm2,dose_rad_day\n0.1,100\n1,50\n3,10\n8,1\n20,0.01\n";
        let curve = RayDoseCurve::from_csv_text(csv, &density_of).unwrap();
        let origins = [[0.0, 0.0, 0.0], [0.5, -0.3, 0.2], [0.0, 0.0, -0.4]];
        let many = trace_rays_many(Some(&deck), None, &[], &origins, 300, Some(&curve)).unwrap();
        assert_eq!(many.len(), origins.len());
        for (o, m) in origins.iter().zip(&many) {
            let one = trace_rays(Some(&deck), None, &[], Some(*o), 300, Some(&curve)).unwrap();
            assert_eq!(m.origin, *o);
            assert_eq!(
                serde_json::to_string(m).unwrap(),
                serde_json::to_string(&one).unwrap(),
                "origin {o:?}"
            );
        }
        // Distinct origins see distinct shielding.
        assert_ne!(many[0].mass_g.to_bits(), 0);
        assert!(
            many.windows(2)
                .any(|w| w[0].total_dose_rad_day != w[1].total_dose_rad_day),
            "every origin read the same dose"
        );
    }
}

#[cfg(test)]
mod thin_slab_tests {
    use super::*;

    /// viewer_geometry-2.mcnp: a 10 µm Si slab with the point detector sitting
    /// ON the slab's top face (z = 0 is both the detector position and the RPP
    /// boundary) — the thin-solar-cell case. A boundary-exact ray origin used
    /// to be degenerate (containment excludes the boundary + the t = 0 hit is
    /// epsilon-rejected), so every ray read ZERO mass and the run gates
    /// hard-blocked with "no shielding mass". The per-ray origin nudge in
    /// `trace_ray` fixes it: down-going rays enter the cell, up-going rays see
    /// open space (→ the not-fully-enclosed warning, which is correct for a
    /// bare cell).
    #[test]
    fn thin_slab_detector_on_surface() {
        let deck = std::fs::read_to_string(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../examples/raytrace/viewer_geometry-2.mcnp"
        ))
        .expect("example deck");
        let model = trace_rays(Some(&deck), None, &[], None, 2000, None).unwrap();
        // Downward hemisphere must see the slab: max > straight-down thickness.
        let straight_down = 0.001 * 2.33; // 10 µm Si
        assert!(
            model.max_g_cm2 > straight_down,
            "on-surface detector must see the slab below (max {})",
            model.max_g_cm2
        );
        // Upward hemisphere is open space: min = 0 (warning, not a block).
        assert!(
            model.min_g_cm2.abs() < 1e-12,
            "up-rays are unshielded: {}",
            model.min_g_cm2
        );

        // Thin slabs have NO minimum thickness: a 2 µm cell traces exactly.
        let deck_2um = deck
            .replace("-0.001 0", "-0.0002 0")
            .replace("FC1 TYPE POINT 0 0 0", "FC1 TYPE POINT 0 0 -0.0001");
        let m3 = trace_rays(Some(&deck_2um), None, &[], None, 800, None).unwrap();
        // 1 µm above the mid-cell detector. Measured 2026-11-28: 2.3315e-4 vs
        // 2.33e-4 (6.5e-4 relative: the most vertical of 800 rays is slightly
        // oblique). Was 20%.
        let expect_min = 0.0001 * 2.33;
        assert!(
            (m3.min_g_cm2 - expect_min).abs() < 3e-3 * expect_min,
            "2 µm cell: min should be the 1 µm overburden ({} vs {expect_min})",
            m3.min_g_cm2
        );
    }
}
