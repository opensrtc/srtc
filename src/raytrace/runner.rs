//! Solid-angle-averaged ray-trace dose and spectrum estimators.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use glam::DVec3;

use super::curve::{default_curve_density, from_csv_with_header, CurveLoadOptions, DoseDepthCurve};
use super::deterministic::{hollow_weight, ArrivingField, DeterministicEngine, RayResult, Species};
use super::grid::{RayGrid, WeightedDirection};
use super::path::{
    cube_layered_z_path, cube_uniform_path, slab_stack_path, spherical_shell_path, MaterialSegment,
    RayPathDepth,
};
use super::spectrum::{SpectrumAtDetector, SpectrumDepthTable};
use crate::io::{
    GeometryConfig, McnpGeometryConfig, RaytraceConfig, RaytraceGeometry, RaytraceMode, ShieldLayer,
};
use crate::physics::geometry::common::is_mixed_shield;
use crate::physics::MaterialKind;

/// Emit `[raytrace] ray i/n (p%)` progress about every 2% of the fan —
/// parsed by the viewer's job log for the progress bar.
#[cfg(feature = "geometry_3d")]
fn ray_progress(done: &std::sync::atomic::AtomicUsize, n: usize) {
    let i = done.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1;
    let step = (n / 50).max(1);
    if i.is_multiple_of(step) || i == n {
        eprintln!("[raytrace] ray {i}/{n} ({}%)", i * 100 / n.max(1));
    }
}

/// Result of a ray-trace dose estimate.
#[derive(Debug, Clone, PartialEq)]
pub struct RaytraceResult {
    pub dose: f64,
    pub n_rays: usize,
    pub mean_depth_g_cm2: f64,
    pub min_depth_g_cm2: f64,
    pub max_depth_g_cm2: f64,
}

/// Ray-trace dose runner.
pub struct RaytraceRunner<'a> {
    pub grid: RayGrid,
    pub geometry: RaytraceGeometry,
    pub detector: DVec3,
    /// Normal of a FLAT detector layer (`RAYTRACE DETECTOR_NORMAL_*`); `None`
    /// for the compact detector, one thickness in every direction. Read by
    /// [`Self::run_deterministic`] only.
    pub detector_normal: Option<DVec3>,
    /// Dose-depth curve; optional when only the deterministic transport runs.
    pub curve: Option<&'a DoseDepthCurve>,
    pub layers: &'a [ShieldLayer],
    pub geometry_config: &'a GeometryConfig,
    /// Outer source extent for CSG sphere builds [cm].
    pub source_extent_cm: f64,
    /// Parsed MCNP geometry when `geometry == Mcnp`.
    #[cfg(feature = "geometry_3d")]
    pub mcnp_model: Option<super::mcnp::McnpRaytraceModel>,
}

/// Ray-trace spectrum runner (proton / neutron adjoint spectra vs depth).
pub struct RaytraceSpectrumRunner<'a> {
    pub grid: RayGrid,
    pub geometry: RaytraceGeometry,
    pub detector: DVec3,
    pub table: &'a SpectrumDepthTable,
    pub layers: &'a [ShieldLayer],
    pub geometry_config: &'a GeometryConfig,
    pub source_extent_cm: f64,
    #[cfg(feature = "geometry_3d")]
    pub mcnp_model: Option<super::mcnp::McnpRaytraceModel>,
}

impl<'a> RaytraceRunner<'a> {
    pub fn from_config(
        config: &RaytraceConfig,
        deck_geometry: &'a GeometryConfig,
        layers: &'a [ShieldLayer],
        curve: Option<&'a DoseDepthCurve>,
        mcnp_geometry: Option<&'a McnpGeometryConfig>,
        deck_dir: Option<&Path>,
    ) -> Result<Self> {
        let detector = detector_from_config(config);
        #[cfg(not(feature = "geometry_3d"))]
        let _ = (mcnp_geometry, deck_dir);
        #[cfg(feature = "geometry_3d")]
        let mcnp_model = if config.geometry == RaytraceGeometry::Mcnp {
            let cfg = mcnp_geometry.context(
                "RAYTRACE GEOMETRY=MCNP requires MCNP_GEOMETRY FILE= or BEGIN/END block",
            )?;
            Some(super::mcnp::McnpRaytraceModel::from_config(cfg, deck_dir)?)
        } else {
            None
        };
        Ok(Self {
            grid: RayGrid::new(config.n_azimuth, config.n_polar),
            geometry: config.geometry,
            detector,
            detector_normal: config.detector_normal.map(DVec3::from_array),
            curve,
            layers,
            geometry_config: deck_geometry,
            source_extent_cm: config.source_extent_cm,
            #[cfg(feature = "geometry_3d")]
            mcnp_model,
        })
    }

    fn curve(&self) -> Result<&DoseDepthCurve> {
        self.curve
            .context("RAYTRACE dose mode requires DOSE_CURVE=path or CURVE=name")
    }

    pub fn run(&self) -> Result<RaytraceResult> {
        let rays = self.grid.weighted_directions();
        if rays.is_empty() {
            bail!("ray grid has zero rays (check N_AZIMUTH and N_POLAR)");
        }

        #[cfg(feature = "geometry_3d")]
        if self.geometry == RaytraceGeometry::Csg {
            return self.run_csg(&rays);
        }

        #[cfg(feature = "geometry_3d")]
        if self.geometry == RaytraceGeometry::Mcnp {
            return self.run_mcnp(&rays);
        }

        let curve = self.curve()?;
        let mut weighted_dose = 0.0;
        let mut weighted_depth = 0.0;
        let mut min_depth = f64::INFINITY;
        let mut max_depth = f64::NEG_INFINITY;
        let mut total_weight = 0.0;

        for ray in &rays {
            let path = self.path_depth_along_ray(ray)?;
            let depth = path.total_g_cm2;
            let w = ray.solid_angle_weight;
            weighted_dose += w * curve.dose_at(depth);
            weighted_depth += w * depth;
            min_depth = min_depth.min(depth);
            max_depth = max_depth.max(depth);
            total_weight += w;
        }

        Ok(RaytraceResult {
            dose: weighted_dose / total_weight,
            n_rays: rays.len(),
            mean_depth_g_cm2: weighted_depth / total_weight,
            min_depth_g_cm2: min_depth,
            max_depth_g_cm2: max_depth,
        })
    }

    /// Per-ray path depth including per-material segments.
    pub fn path_depth_along_ray(&self, ray: &WeightedDirection) -> Result<RayPathDepth> {
        #[cfg(feature = "geometry_3d")]
        if self.geometry == RaytraceGeometry::Mcnp {
            let model = self
                .mcnp_model
                .as_ref()
                .context("MCNP geometry model is missing")?;
            return Ok(model.path_depth(self.detector, ray.direction, self.geometry_config));
        }
        path_depth_for_geometry(
            self.geometry,
            self.detector,
            ray.direction,
            self.layers,
            self.geometry_config,
        )
    }

    #[cfg(feature = "geometry_3d")]
    fn run_mcnp(&self, rays: &[WeightedDirection]) -> Result<RaytraceResult> {
        let model = self
            .mcnp_model
            .as_ref()
            .context("MCNP geometry model is missing")?;

        let curve = self.curve()?;
        // Ray tracing dominates; run the fan in parallel and fold the cheap
        // per-ray statistics sequentially after.
        use rayon::prelude::*;
        let done = std::sync::atomic::AtomicUsize::new(0);
        let n = rays.len();
        let depths: Vec<f64> = rays
            .par_iter()
            .map(|ray| {
                let path = model.path_depth(self.detector, ray.direction, self.geometry_config);
                ray_progress(&done, n);
                path.total_g_cm2
            })
            .collect();

        let mut weighted_dose = 0.0;
        let mut weighted_depth = 0.0;
        let mut min_depth = f64::INFINITY;
        let mut max_depth = f64::NEG_INFINITY;
        let mut total_weight = 0.0;

        for (ray, &depth) in rays.iter().zip(&depths) {
            let w = ray.solid_angle_weight;
            weighted_dose += w * curve.dose_at(depth);
            weighted_depth += w * depth;
            min_depth = min_depth.min(depth);
            max_depth = max_depth.max(depth);
            total_weight += w;
        }

        Ok(RaytraceResult {
            dose: weighted_dose / total_weight,
            n_rays: rays.len(),
            mean_depth_g_cm2: weighted_depth / total_weight,
            min_depth_g_cm2: min_depth,
            max_depth_g_cm2: max_depth,
        })
    }

    #[cfg(feature = "geometry_3d")]
    fn run_csg(&self, rays: &[WeightedDirection]) -> Result<RaytraceResult> {
        use crate::mc3d::slab::build_spherical_al_shell_geometry;

        let curve = self.curve()?;
        let thickness_cm: f64 = self
            .layers
            .iter()
            .map(|l| {
                let rho = self
                    .geometry_config
                    .density_g_cm3(&l.material.to_string(), l.material);
                l.thickness_g_cm2 / rho
            })
            .sum();
        let (geom, _layout) =
            build_spherical_al_shell_geometry(thickness_cm, self.source_extent_cm);

        let density = |material_id: usize| -> f64 {
            if material_id == 0 {
                0.0
            } else {
                MaterialKind::from_id(material_id as u16)
                    .map(|m| m.density_g_cm3())
                    .unwrap_or(0.0)
            }
        };

        let mut weighted_dose = 0.0;
        let mut weighted_depth = 0.0;
        let mut min_depth = f64::INFINITY;
        let mut max_depth = f64::NEG_INFINITY;
        let mut total_weight = 0.0;

        for ray in rays {
            let path = geom.trace_ray(self.detector, ray.direction, &density, 256);
            let depth = path.total_areal_density_g_cm2();
            let w = ray.solid_angle_weight;
            weighted_dose += w * curve.dose_at(depth);
            weighted_depth += w * depth;
            min_depth = min_depth.min(depth);
            max_depth = max_depth.max(depth);
            total_weight += w;
        }

        Ok(RaytraceResult {
            dose: weighted_dose / total_weight,
            n_rays: rays.len(),
            mean_depth_g_cm2: weighted_depth / total_weight,
            min_depth_g_cm2: min_depth,
            max_depth_g_cm2: max_depth,
        })
    }

    /// Materials the deterministic engine must have tables for: deck layers,
    /// shield/detector materials, and every resolvable MCNP region material.
    pub fn scene_materials(&self) -> Vec<MaterialKind> {
        let mut materials: Vec<MaterialKind> = Vec::new();
        let mut push = |m: MaterialKind| {
            if !materials.contains(&m) {
                materials.push(m);
            }
        };
        for layer in self.layers {
            push(layer.material);
        }
        push(self.geometry_config.shield_material);
        push(self.geometry_config.detector_material);
        #[cfg(feature = "geometry_3d")]
        if let Some(model) = &self.mcnp_model {
            for kind in model.material_map.values() {
                push(*kind);
            }
            for region in &model.geometry.regions {
                if region.material_id == 0 {
                    continue;
                }
                if let Some(kind) = model
                    .material_map
                    .get(&region.material_id)
                    .copied()
                    .or_else(|| MaterialKind::from_id(region.material_id as u16).ok())
                {
                    push(kind);
                }
            }
        }
        materials
    }

    /// Deterministic spectrum-transport fan: trace every ray's material
    /// segments, propagate the source spectra along each distinct path with
    /// [`DeterministicEngine`], and solid-angle average. When a dose-depth
    /// curve is also loaded, the classic curve dose is computed from the same
    /// traced paths as a free cross-check.
    pub fn run_deterministic(
        &self,
        engine: &DeterministicEngine,
    ) -> Result<DeterministicFanResult> {
        let rays = self.grid.weighted_directions();
        if rays.is_empty() {
            bail!("ray grid has zero rays (check N_AZIMUTH and N_POLAR)");
        }

        // Trace the fan (parallel on MCNP scenes, where geometry dominates).
        let paths: Vec<RayPathDepth> = match self.geometry {
            #[cfg(feature = "geometry_3d")]
            RaytraceGeometry::Mcnp => {
                use rayon::prelude::*;
                let model = self
                    .mcnp_model
                    .as_ref()
                    .context("MCNP geometry model is missing")?;
                let done = std::sync::atomic::AtomicUsize::new(0);
                let n = rays.len();
                rays.par_iter()
                    .map(|ray| {
                        let path =
                            model.path_depth(self.detector, ray.direction, self.geometry_config);
                        ray_progress(&done, n);
                        path
                    })
                    .collect()
            }
            RaytraceGeometry::Csg => {
                bail!("deterministic raytrace supports GEOMETRY=SPHERE/SLAB_STACK/CUBE/MCNP (not CSG)")
            }
            _ => rays
                .iter()
                .map(|ray| self.path_depth_along_ray(ray))
                .collect::<Result<_>>()?,
        };

        // Collapse the fan to distinct material stacks (0.25% areal-density
        // quantisation) so shells cost one propagation and CAD scenes reuse
        // repeated stacks. The electron correction also depends on the standoff,
        // which is quantised by its effect on it.
        let mut key_of_ray = Vec::with_capacity(paths.len());
        let mut unique: HashMap<(Vec<(u16, i32)>, i32), usize> = HashMap::new();
        let mut reps: Vec<(Vec<MaterialSegment>, f64)> = Vec::new();
        for path in &paths {
            let merged = merge_adjacent_segments(&path.segments);
            let key: Vec<(u16, i32)> = merged
                .iter()
                .map(|s| {
                    (
                        s.material.id(),
                        (s.thickness_g_cm2.max(1e-12).ln() * 400.0).round() as i32,
                    )
                })
                .collect();
            let hollow = (hollow_weight(path.standoff) * 50.0).round() as i32;
            let idx = *unique.entry((key, hollow)).or_insert_with(|| {
                reps.push((merged, path.standoff));
                reps.len() - 1
            });
            key_of_ray.push(idx);
        }

        // Propagate each distinct path.
        let results: Vec<(RayResult, ArrivingField)> = {
            #[cfg(feature = "geometry_3d")]
            {
                use rayon::prelude::*;
                let done = std::sync::atomic::AtomicUsize::new(0);
                let n = reps.len();
                reps.par_iter()
                    .map(|(segments, standoff)| {
                        let r = engine.propagate_field(segments, *standoff);
                        let i = done.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1;
                        let step = (n / 20).max(1);
                        if i.is_multiple_of(step) || i == n {
                            eprintln!("[raytrace] transport {i}/{n} ({}%)", i * 100 / n.max(1));
                        }
                        r
                    })
                    .collect::<Result<_>>()?
            }
            #[cfg(not(feature = "geometry_3d"))]
            {
                reps.iter()
                    .map(|(segments, standoff)| engine.propagate_field(segments, *standoff))
                    .collect::<Result<_>>()?
            }
        };

        // Solid-angle-weighted fold.
        let mut averaged = engine.zero_result();
        let flat_normal = self.detector_normal.map(|n| n.normalize());
        let mut flat_dose =
            flat_normal.map(|_| ([0.0f64; 4], vec![0.0f64; averaged.dose_by_ion.len()]));
        let mut curve_dose = self.curve.map(|_| 0.0);
        let mut weighted_depth = 0.0;
        let mut min_depth = f64::INFINITY;
        let mut max_depth = f64::NEG_INFINITY;
        let mut total_weight = 0.0;
        let electron = Species::Electron.index();
        let mut mixed_electron_dose = 0.0;
        let mixed: Vec<bool> = reps
            .iter()
            .map(|(segments, _)| {
                is_mixed_shield(segments.iter().map(|s| (s.material, s.thickness_g_cm2)))
            })
            .collect();
        for (ray, (path, &key)) in rays.iter().zip(paths.iter().zip(&key_of_ray)) {
            let w = ray.solid_angle_weight;
            averaged.add_scaled(&results[key].0, w);
            if mixed[key] {
                mixed_electron_dose += w * results[key].0.dose_by_species[electron];
            }
            // Flat detector: this ray crosses thickness / |cos| of it.
            if let (Some(normal), Some((by_species, by_ion))) = (flat_normal, flat_dose.as_mut()) {
                let cosine = ray.direction.dot(normal).abs().max(1.0e-6);
                let (species, ions) = engine.dose_at_chord_scale(&results[key].1, 1.0 / cosine);
                for (acc, d) in by_species.iter_mut().zip(species) {
                    *acc += w * d;
                }
                for (acc, d) in by_ion.iter_mut().zip(ions) {
                    *acc += w * d;
                }
            }
            let depth = path.total_g_cm2;
            if let (Some(acc), Some(curve)) = (curve_dose.as_mut(), self.curve) {
                *acc += w * curve.dose_at(depth);
            }
            weighted_depth += w * depth;
            min_depth = min_depth.min(depth);
            max_depth = max_depth.max(depth);
            total_weight += w;
        }
        let scale = 1.0 / total_weight;
        averaged.scale(scale);
        let mixed_shield_dose_share = if averaged.dose_rad_day > 0.0 {
            mixed_electron_dose * scale / averaged.dose_rad_day
        } else {
            0.0
        };
        if let Some((by_species, by_ion)) = flat_dose {
            averaged.dose_by_species = by_species.map(|d| d * scale);
            averaged.dose_by_ion = by_ion.iter().map(|d| d * scale).collect();
            averaged.dose_rad_day = averaged.dose_by_species.iter().sum::<f64>()
                + averaged.dose_by_ion.iter().sum::<f64>();
        }

        Ok(DeterministicFanResult {
            averaged,
            curve_dose_rad_day: curve_dose.map(|d| d * scale),
            n_rays: rays.len(),
            unique_paths: reps.len(),
            mixed_shield_dose_share,
            mean_depth_g_cm2: weighted_depth * scale,
            min_depth_g_cm2: min_depth,
            max_depth_g_cm2: max_depth,
        })
    }
}

/// Merge contiguous same-material segments (identical physics, fewer marches).
fn merge_adjacent_segments(segments: &[MaterialSegment]) -> Vec<MaterialSegment> {
    let mut merged: Vec<MaterialSegment> = Vec::with_capacity(segments.len());
    for seg in segments {
        if seg.thickness_g_cm2 <= 0.0 {
            continue;
        }
        match merged.last_mut() {
            Some(last) if last.material == seg.material => {
                last.thickness_g_cm2 += seg.thickness_g_cm2;
            }
            _ => merged.push(seg.clone()),
        }
    }
    merged
}

/// Result of the deterministic spectrum-transport fan.
pub struct DeterministicFanResult {
    /// Solid-angle-averaged transmitted spectra + dose at the detector.
    pub averaged: RayResult,
    /// Classic curve-lookup dose from the same traced paths (when a curve was loaded).
    pub curve_dose_rad_day: Option<f64>,
    pub n_rays: usize,
    /// Distinct material stacks actually propagated.
    pub unique_paths: usize,
    /// Share of the dose that electrons deliver along rays through a mixed shield
    /// ([`is_mixed_shield`]), where the electron correction is unreliable.
    pub mixed_shield_dose_share: f64,
    pub mean_depth_g_cm2: f64,
    pub min_depth_g_cm2: f64,
    pub max_depth_g_cm2: f64,
}

impl<'a> RaytraceSpectrumRunner<'a> {
    pub fn from_config(
        config: &RaytraceConfig,
        deck_geometry: &'a GeometryConfig,
        layers: &'a [ShieldLayer],
        table: &'a SpectrumDepthTable,
        mcnp_geometry: Option<&'a McnpGeometryConfig>,
        deck_dir: Option<&Path>,
    ) -> Result<Self> {
        let detector = detector_from_config(config);
        #[cfg(not(feature = "geometry_3d"))]
        let _ = (mcnp_geometry, deck_dir);
        #[cfg(feature = "geometry_3d")]
        let mcnp_model = if config.geometry == RaytraceGeometry::Mcnp {
            let cfg = mcnp_geometry.context(
                "RAYTRACE GEOMETRY=MCNP requires MCNP_GEOMETRY FILE= or BEGIN/END block",
            )?;
            Some(super::mcnp::McnpRaytraceModel::from_config(cfg, deck_dir)?)
        } else {
            None
        };
        Ok(Self {
            grid: RayGrid::new(config.n_azimuth, config.n_polar),
            geometry: config.geometry,
            detector,
            table,
            layers,
            geometry_config: deck_geometry,
            source_extent_cm: config.source_extent_cm,
            #[cfg(feature = "geometry_3d")]
            mcnp_model,
        })
    }

    /// Solid-angle average: S(E) = Σᵢ wᵢ Sᵢ(E) with wᵢ = solid-angle weight.
    pub fn run(&self) -> Result<SpectrumAtDetector> {
        let rays = self.grid.weighted_directions();
        if rays.is_empty() {
            bail!("ray grid has zero rays (check N_AZIMUTH and N_POLAR)");
        }

        let n_bins = self.table.n_bins();

        // Trace the fan in parallel for the MCNP (CSG/mesh) geometry — the
        // dominant cost on real CAD scenes; analytic geometries stay on the
        // cheap sequential path.
        #[cfg(feature = "geometry_3d")]
        let mcnp_depths: Option<Vec<f64>> = if self.geometry == RaytraceGeometry::Mcnp {
            use rayon::prelude::*;
            let model = self
                .mcnp_model
                .as_ref()
                .context("MCNP geometry model is missing")?;
            let done = std::sync::atomic::AtomicUsize::new(0);
            let n = rays.len();
            Some(
                rays.par_iter()
                    .map(|ray| {
                        let d = model
                            .path_depth(self.detector, ray.direction, self.geometry_config)
                            .total_g_cm2;
                        ray_progress(&done, n);
                        d
                    })
                    .collect(),
            )
        } else {
            None
        };

        let mut weighted = vec![0.0; n_bins];
        let mut weighted_depth = 0.0;
        let mut min_depth = f64::INFINITY;
        let mut max_depth = f64::NEG_INFINITY;
        let mut total_weight = 0.0;

        #[cfg_attr(not(feature = "geometry_3d"), allow(unused_variables))]
        for (ri, ray) in rays.iter().enumerate() {
            let depth = if self.geometry == RaytraceGeometry::Mcnp {
                #[cfg(not(feature = "geometry_3d"))]
                bail!("RAYTRACE GEOMETRY=MCNP requires the geometry_3d feature");
                #[cfg(feature = "geometry_3d")]
                {
                    mcnp_depths.as_ref().expect("depths traced above")[ri]
                }
            } else {
                path_depth_for_geometry(
                    self.geometry,
                    self.detector,
                    ray.direction,
                    self.layers,
                    self.geometry_config,
                )?
                .total_g_cm2
            };
            let spectrum = self.table.spectrum_at(depth);
            let w = ray.solid_angle_weight;
            for (acc, &val) in weighted.iter_mut().zip(spectrum.iter()) {
                *acc += w * val;
            }
            weighted_depth += w * depth;
            min_depth = min_depth.min(depth);
            max_depth = max_depth.max(depth);
            total_weight += w;
        }

        for v in &mut weighted {
            *v /= total_weight;
        }

        Ok(SpectrumAtDetector {
            particle: self.table.particle,
            fluence: weighted,
            n_rays: rays.len(),
            mean_depth_g_cm2: weighted_depth / total_weight,
            min_depth_g_cm2: min_depth,
            max_depth_g_cm2: max_depth,
            bin_low_mev: self.table.bin_low_mev.clone(),
            bin_high_mev: self.table.bin_high_mev.clone(),
        })
    }
}

fn detector_from_config(config: &RaytraceConfig) -> DVec3 {
    DVec3::new(
        config.detector_position_cm[0],
        config.detector_position_cm[1],
        config.detector_position_cm[2],
    )
}

fn layer_taus(layers: &[ShieldLayer]) -> Vec<(MaterialKind, f64)> {
    layers
        .iter()
        .map(|l| (l.material, l.thickness_g_cm2))
        .collect()
}

fn path_depth_for_geometry(
    geometry: RaytraceGeometry,
    _detector: DVec3,
    dir: DVec3,
    layers: &[ShieldLayer],
    geometry_config: &GeometryConfig,
) -> Result<RayPathDepth> {
    let taus = layer_taus(layers);
    match geometry {
        RaytraceGeometry::Sphere => Ok(spherical_shell_path(&taus)),
        RaytraceGeometry::SlabStack | RaytraceGeometry::LayeredStack => {
            Ok(slab_stack_path(dir, &taus))
        }
        RaytraceGeometry::Cube => {
            if layers.len() <= 1 {
                let (material, tau_face) = layers
                    .first()
                    .map(|l| (l.material, l.thickness_g_cm2))
                    .unwrap_or((geometry_config.shield_material, 0.0));
                let rho = geometry_config.density_g_cm3(&material.to_string(), material);
                let half_width = if rho > 0.0 { tau_face / rho } else { 0.0 };
                Ok(cube_uniform_path(dir, half_width, rho, material))
            } else {
                Ok(cube_layered_z_path(
                    dir,
                    &taus,
                    geometry_config.shield_material,
                ))
            }
        }
        RaytraceGeometry::Csg => {
            #[cfg(not(feature = "geometry_3d"))]
            bail!("RAYTRACE GEOMETRY=CSG requires the geometry_3d feature");
            #[cfg(feature = "geometry_3d")]
            bail!("CSG spectrum raytrace is not implemented; use SPHERE or SLAB_STACK");
        }
        RaytraceGeometry::Mcnp => {
            #[cfg(not(feature = "geometry_3d"))]
            bail!("RAYTRACE GEOMETRY=MCNP requires the geometry_3d feature");
            #[cfg(feature = "geometry_3d")]
            {
                let _ = _detector;
                bail!("MCNP path depth requires RaytraceRunner::from_config with MCNP geometry");
            }
        }
    }
}

/// Resolve the dose-depth curve file referenced by a deck `RAYTRACE` card.
pub fn resolve_curve_path(
    config: &RaytraceConfig,
    curves: &HashMap<String, PathBuf>,
) -> Result<PathBuf> {
    if let Some(name) = config.curve_name.as_deref() {
        curves
            .get(&name.to_ascii_uppercase())
            .cloned()
            .with_context(|| {
                format!(
                    "RAYTRACE CURVE={name} not found (define RAYTRACE_CURVE NAME={name} FILE=...)"
                )
            })
    } else if let Some(path) = config.dose_curve.as_ref() {
        Ok(path.clone())
    } else if config.mode == RaytraceMode::Dose {
        bail!("RAYTRACE requires DOSE_CURVE=path or CURVE=name");
    } else {
        bail!("RAYTRACE MODE=SPECTRUM requires SPECTRUM_CURVE=path or SPECTRUM=name");
    }
}

/// Resolve the spectrum-depth table file referenced by a deck `RAYTRACE` card.
pub fn resolve_spectrum_path(
    config: &RaytraceConfig,
    spectra: &HashMap<String, PathBuf>,
) -> Result<PathBuf> {
    if let Some(name) = config.spectrum_curve_name.as_deref() {
        spectra
            .get(&name.to_ascii_uppercase())
            .cloned()
            .with_context(|| {
                format!(
                "RAYTRACE SPECTRUM={name} not found (define RAYTRACE_SPECTRUM NAME={name} FILE=...)"
            )
            })
    } else if let Some(path) = config.spectrum_curve.as_ref() {
        Ok(path.clone())
    } else {
        bail!("RAYTRACE MODE=SPECTRUM requires SPECTRUM_CURVE=path or SPECTRUM=name");
    }
}

/// Load the dose-depth curve referenced by a deck `RAYTRACE` card.
pub fn load_curve_for_config(
    config: &RaytraceConfig,
    curves: &HashMap<String, PathBuf>,
    geometry: &GeometryConfig,
) -> Result<DoseDepthCurve> {
    let path = resolve_curve_path(config, curves)?;
    let options = CurveLoadOptions {
        depth_is_mm: config.depth_in_mm,
        log_log: config.log_log_interpolation,
        default_density_g_cm3: default_curve_density(geometry),
    };
    from_csv_with_header(&path, &options)
}

/// Load a spectrum-depth table (directory of per-depth CSVs or a single-depth CSV).
pub fn load_spectrum_for_config(
    config: &RaytraceConfig,
    spectra: &HashMap<String, PathBuf>,
) -> Result<SpectrumDepthTable> {
    use super::spectrum::{
        depth_from_proton_filename, dir_has_spectrum_files, load_proton_spectrum_depth_files,
        load_spectrum_depth_dir, parse_irene_proton_csv, SpectrumDepthSlice,
    };

    let path = resolve_spectrum_path(config, spectra)?;
    let particle = config
        .spectrum_particle
        .unwrap_or(crate::physics::ParticleKind::Proton);

    if path.is_dir() {
        // Prefer the generated `<particle>_<d>gcm2.csv` tables (any particle).
        if dir_has_spectrum_files(&path, particle) {
            return load_spectrum_depth_dir(&path, particle);
        }
        // Legacy IRENE `..._proton_<d>gcm2.csv` files (proton only).
        if !matches!(particle, crate::physics::ParticleKind::Proton) {
            bail!(
                "no {:?} spectrum-vs-depth files (<particle>_<d>gcm2.csv) in {}",
                particle,
                path.display()
            );
        }
        let mut entries: Vec<(f64, PathBuf)> = Vec::new();
        for entry in std::fs::read_dir(&path)? {
            let entry = entry?;
            let name = entry.file_name();
            let name = name.to_string_lossy();
            if let Some(depth) = depth_from_proton_filename(&name) {
                entries.push((depth, entry.path()));
            }
        }
        if entries.is_empty() {
            bail!("no *_proton_*gcm2.csv files found in {}", path.display());
        }
        entries.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
        return load_proton_spectrum_depth_files(&entries);
    }

    let (energies, values) = parse_irene_proton_csv(&path)?;
    let mut bin_low = Vec::new();
    let mut bin_high = Vec::new();
    for w in energies.windows(2) {
        bin_low.push(w[0]);
        bin_high.push(w[1]);
    }
    if energies.len() >= 2 {
        let last = *energies.last().unwrap();
        let step = energies[1] - energies[0];
        bin_low.push(last);
        bin_high.push(last + step.max(last * 0.1));
    }
    let depth = config.spectrum_reference_depth_g_cm2.unwrap_or(0.0);
    SpectrumDepthTable::from_slices(
        particle,
        vec![SpectrumDepthSlice {
            depth_g_cm2: depth,
            fluence: values,
        }],
        bin_low,
        bin_high,
        config.log_log_interpolation,
    )
}

/// Legacy loader when only a direct path is available (paths should already be resolved).
pub fn load_curve_at_path(
    path: &Path,
    config: &RaytraceConfig,
    geometry: &GeometryConfig,
) -> Result<DoseDepthCurve> {
    let options = CurveLoadOptions {
        depth_is_mm: config.depth_in_mm,
        log_log: config.log_log_interpolation,
        default_density_g_cm3: default_curve_density(geometry),
    };
    from_csv_with_header(path, &options)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::RaytraceGeometry;
    use crate::raytrace::analytic::{
        cube_corner_thickness_g_cm2, cube_face_normal_thickness_g_cm2,
    };
    use std::str::FromStr;

    fn al_layer(thickness_g_cm2: f64) -> ShieldLayer {
        ShieldLayer {
            order: 1,
            material: MaterialKind::Al,
            thickness_g_cm2,
        }
    }

    fn cu_layer(thickness_g_cm2: f64) -> ShieldLayer {
        ShieldLayer {
            order: 2,
            material: MaterialKind::from_str("copper").unwrap(),
            thickness_g_cm2,
        }
    }

    fn test_geometry_config() -> GeometryConfig {
        GeometryConfig {
            shield_material: MaterialKind::Al,
            detector_material: MaterialKind::Si,
            detector_thickness_cm: 0.01,
            layers: vec![],
            material_densities: Default::default(),
            detector_material_name: "SI".into(),
        }
    }

    #[test]
    fn spherical_shell_path_length_constant() {
        let depth = 0.27;
        let runner = RaytraceRunner {
            grid: RayGrid::new(36, 18),
            geometry: RaytraceGeometry::Sphere,
            detector: DVec3::ZERO,
            detector_normal: None,
            curve: Some(&DoseDepthCurve::linear_identity()),
            layers: &[al_layer(depth)],
            geometry_config: &test_geometry_config(),
            source_extent_cm: 50.0,
            #[cfg(feature = "geometry_3d")]
            mcnp_model: None,
        };
        let result = runner.run().unwrap();
        assert!(
            (result.mean_depth_g_cm2 - depth).abs() < 1e-12,
            "mean depth {} vs {depth}",
            result.mean_depth_g_cm2
        );
        assert!((result.min_depth_g_cm2 - depth).abs() < 1e-12);
        assert!((result.max_depth_g_cm2 - depth).abs() < 1e-12);
    }

    #[test]
    fn slab_stack_oblique_depth_scales_with_mu() {
        let depth = 0.27;
        let runner = RaytraceRunner {
            grid: RayGrid::new(1, 2),
            geometry: RaytraceGeometry::SlabStack,
            detector: DVec3::ZERO,
            detector_normal: None,
            curve: Some(&DoseDepthCurve::linear_identity()),
            layers: &[al_layer(depth)],
            geometry_config: &test_geometry_config(),
            source_extent_cm: 50.0,
            #[cfg(feature = "geometry_3d")]
            mcnp_model: None,
        };
        let result = runner.run().unwrap();
        assert!((result.mean_depth_g_cm2 - 2.0 * depth).abs() < 1e-12);
    }

    #[test]
    fn two_layer_stack_matches_hand_calculation() {
        let runner = RaytraceRunner {
            grid: RayGrid::new(1, 2),
            geometry: RaytraceGeometry::LayeredStack,
            detector: DVec3::ZERO,
            detector_normal: None,
            curve: Some(&DoseDepthCurve::linear_identity()),
            layers: &[al_layer(0.1), cu_layer(0.2)],
            geometry_config: &test_geometry_config(),
            source_extent_cm: 50.0,
            #[cfg(feature = "geometry_3d")]
            mcnp_model: None,
        };
        let rays = runner.grid.weighted_directions();
        let path = runner.path_depth_along_ray(&rays[0]).unwrap();
        assert!((path.total_g_cm2 - 0.6).abs() < 1e-12);
        assert_eq!(path.segments.len(), 2);
    }

    #[test]
    fn cube_slant_depth_brackets_face_and_corner() {
        let rho = MaterialKind::Al.density_g_cm3();
        let half_width = 0.5;
        let normal = half_width * rho;
        let runner = RaytraceRunner {
            grid: RayGrid::new(1, 1),
            geometry: RaytraceGeometry::Cube,
            detector: DVec3::ZERO,
            detector_normal: None,
            curve: Some(&DoseDepthCurve::linear_identity()),
            layers: &[al_layer(normal)],
            geometry_config: &test_geometry_config(),
            source_extent_cm: 50.0,
            #[cfg(feature = "geometry_3d")]
            mcnp_model: None,
        };
        let face = runner.run().unwrap();
        assert!((face.mean_depth_g_cm2 - normal).abs() < 1e-10);

        let wide = RaytraceRunner {
            grid: RayGrid::new(180, 90),
            ..runner
        };
        let wide_result = wide.run().unwrap();
        // 180×90 grid quantisation (deterministic, measured 2026-11-28): face
        // ray 2.1e-4 long, corner ray 0.9043% short. Were 1e-3 and 2%.
        assert!(
            (wide_result.min_depth_g_cm2 - cube_face_normal_thickness_g_cm2(half_width, rho)).abs()
                / normal
                < 5e-4
        );
        assert!(wide_result.max_depth_g_cm2 > cube_corner_thickness_g_cm2(half_width, rho) * 0.988);
    }

    #[test]
    fn uniform_depth_sphere_spectrum_parity() {
        let depth = 2.0;
        let table = SpectrumDepthTable::linear_depth_test(
            crate::physics::ParticleKind::Proton,
            &[depth],
            3,
        );
        let runner = RaytraceSpectrumRunner {
            grid: RayGrid::new(36, 18),
            geometry: RaytraceGeometry::Sphere,
            detector: DVec3::ZERO,
            table: &table,
            layers: &[al_layer(depth)],
            geometry_config: &test_geometry_config(),
            source_extent_cm: 50.0,
            #[cfg(feature = "geometry_3d")]
            mcnp_model: None,
        };
        let result = runner.run().unwrap();
        let expected = table.spectrum_at(depth);
        for (got, exp) in result.fluence.iter().zip(expected.iter()) {
            assert!((got - exp).abs() < 1e-12, "bin mismatch {got} vs {exp}");
        }
    }

    #[cfg(feature = "geometry_3d")]
    #[test]
    fn csg_sphere_matches_analytic_shell_depth() {
        let rho = MaterialKind::Al.density_g_cm3();
        let thickness_cm = 0.1;
        let depth = thickness_cm * rho;
        let runner = RaytraceRunner {
            grid: RayGrid::new(72, 36),
            geometry: RaytraceGeometry::Csg,
            detector: DVec3::ZERO,
            detector_normal: None,
            curve: Some(&DoseDepthCurve::linear_identity()),
            layers: &[al_layer(depth)],
            geometry_config: &test_geometry_config(),
            source_extent_cm: 50.0,
            #[cfg(feature = "geometry_3d")]
            mcnp_model: None,
        };
        let result = runner.run().unwrap();
        // Tracker surface nudge only: measured 2.7e-10 g/cm² (2026-11-28).
        // Was 1e-4.
        assert!(
            (result.mean_depth_g_cm2 - depth).abs() < 1e-9,
            "CSG mean depth {} vs {depth}",
            result.mean_depth_g_cm2
        );
    }
}
