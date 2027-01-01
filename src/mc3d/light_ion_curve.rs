//! Light-ion (α, ³He, d, t) dose for 3D ADJOINT runs, by 1D dose-depth curve
//! and sector analysis.
//!
//! The 3D adjoint no longer transports light ions. They are a small share of
//! spacecraft dose and flux, and they barely straggle laterally, so a 1D
//! transport curve read along a 4π ray fan answers for them at a fraction of
//! the cost and variance of an adjoint light-ion operator. In every adjoint
//! route (`srtc mc3d` pure adjoint, the full-species passes, surface coupling,
//! the sphere harness in [`super::spherical_run`]) the light-ion environments
//! are taken out of the adjoint source and the adjoint light-ion operator stays
//! off (`MultigroupXs::light_ions_live` false). Their dose is computed here
//! instead:
//!
//! 1. For each light-ion environment, a dose-depth curve from the 1D forward
//!    MC ([`crate::transport::TransportEngine`]) in `Spherical4Pi` geometry:
//!    Al shield, a thin detector of the run's detector-response material and
//!    areal density, on a log-spaced depth ladder ([`CurveSettings`]).
//! 2. For each scored detector, a Fibonacci 4π ray fan through the mc3d
//!    [`Geometry`] gives each ray's TOTAL areal density Σρℓ [g/cm²] to the
//!    world boundary; the detector's light-ion dose is the solid-angle mean of
//!    `curve.dose_at(Σρℓ)` ([`super::raytrace_dose::raytrace_point_dose`]).
//!    A volume detector is averaged over points sampled uniformly inside its
//!    region ([`region_sample_points`]).
//!
//! # Limitations (documented, deliberate)
//!
//! * **Al-equivalent.** Every ray is read as aluminium of the same total
//!   g/cm², exactly like the raytrace's `curve_dose_rad_day` cross-check. For
//!   light ions in low-Z structure that is a few-percent effect on range; in
//!   high-Z shielding it overstates the stopping per g/cm² less than it would
//!   for electrons, but it is not material-aware.
//! * **Products** of light-ion reactions are in the curve only as far as the
//!   1D engine transports them (its secondary protons / neutrons / light ions
//!   in the 1D geometry); none is transported through the 3D geometry.
//! * **No flux or spectra** for light ions in the adjoint result — dose only.
//! * Light ions made BY protons (p → α / ³He / d / t) are, as before, absent
//!   from every adjoint (`mgxs::p_to_light_ion_in`); the forward 3D includes
//!   them.
//!
//! # Units
//!
//! The 3D adjoint folds the environment as `SourceSpectrum::from_irene_fluence`
//! builds it: `current[g]` = ∫_g φ(E) dE of the IRENE differential fluence
//! φ [#/cm²/MeV per unit time, omnidirectional] × `fluence_scale`, and reports
//! `mean adjoint score × MEV_TO_J·1e3·J_PER_KG_TO_RAD` — rad per the
//! spectrum's time unit (rad/day for an IRENE per-day file). With no shielding
//! that is Σ_g J_g·R_g·conv, the scalar fluence times the thin-detector
//! response R = S(E) (capped at E/areal).
//!
//! The 1D curve is built from the SAME fluence points (× the same
//! `fluence_scale`) in `Spherical4Pi`, whose `TransportGeometry::fluence_scale`
//! is 1.0 — the configuration [`crate::validation::shield2dose::shield2dose_config`]
//! uses and that `validation::spherical_4pi_compare` sets beside
//! `spherical_adjoint_dose_mm` on the same IRENE file against the same
//! rad/day reference. Its `RunResult::dose_rad_day` is Σ(history weight ×
//! deposited MeV)/detector mass, the weights summing to ∫φ dE, i.e. rad per the
//! spectrum's time unit again. So the curve value is added to the adjoint dose
//! with NO conversion factor. `tests/light_ion_curve_adjoint.rs` pins this at
//! zero shielding: the curve reads Σ_g J_g·R_g·conv for the same alpha line.

use std::sync::OnceLock;

use anyhow::{Context, Result};
use geometry::{DVec3, Geometry};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use crate::io::{
    GeometryConfig, HistorySamplingMode, PhysicsConfig, ScoringConfig, ShieldLayer,
    SimulationConfig, SourceConfig, SpectrumPoint, TransportConfig as Transport1d,
    TransportGeometry,
};
use crate::mc3d::ParticleType;
use crate::physics::MaterialKind;
use crate::raytrace::DoseDepthCurve;
use crate::transport::{RunRequest, TransportEngine};

/// Tag written next to every light-ion dose this module produces, so nobody
/// mistakes it for transported 3D dose.
pub const METHOD: &str = "1d_curve_sector";

/// Diagnostic escape hatch: `SRTC_ADJ_LIGHT_IONS_3D=1` restores the old
/// behaviour — light-ion environments in the adjoint source, the adjoint
/// light-ion operator live — and skips the curve path. Not for production.
pub fn adjoint_transports_light_ions() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| std::env::var("SRTC_ADJ_LIGHT_IONS_3D").as_deref() == Ok("1"))
}

/// True when `p` is a light ion whose ADJOINT dose goes through the curve path
/// rather than 3D transport (every light ion, unless the diagnostic flag is set).
pub fn uses_curve_in_adjoint(p: ParticleType) -> bool {
    crate::mc3d::coupled::is_light_ion(p) && !adjoint_transports_light_ions()
}

/// The light-ion groups `[alpha_base, triton_end)` of the coupled layout
/// (empty on a library without the blocks).
pub fn light_ion_groups(m: &srtc_data::MultigroupMatrices) -> std::ops::Range<usize> {
    m.alpha_base()..m.triton_end().max(m.alpha_base())
}

/// Zero the light-ion groups of a coupled-group vector (an adjoint source
/// current or detector response). Returns the sum that was removed.
pub fn strip_light_ion_groups(m: &srtc_data::MultigroupMatrices, v: &mut [f64]) -> f64 {
    let r = light_ion_groups(m);
    let hi = r.end.min(v.len());
    let lo = r.start.min(hi);
    let removed = v[lo..hi].iter().sum();
    v[lo..hi].iter_mut().for_each(|x| *x = 0.0);
    removed
}

/// Dose-column key for a light-ion species (`dose_by_species` naming).
pub fn species_key(p: ParticleType) -> &'static str {
    match p {
        ParticleType::Alpha => "alpha",
        ParticleType::He3 => "he3",
        ParticleType::Deuteron => "deuteron",
        ParticleType::Triton => "triton",
        _ => "other",
    }
}

fn env_or<T: std::str::FromStr>(key: &str, default: T) -> T {
    std::env::var(key)
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(default)
}

/// Knobs of the curve + sector computation.
#[derive(Debug, Clone)]
pub struct CurveSettings {
    /// 1D ion tracking cut [MeV/nucleon] (`TRANSPORT ION_EMIN_MEV_PER_NUCLEON`,
    /// 10 by default in the 1D engine — the CREME96 LET convention, which
    /// would drop SPE alphas behind thin shields and the Bragg peak).
    pub ion_emin_mev_per_nucleon: f64,
    /// 1D histories per spectrum bin per depth (FixedPerBin sampling, so the
    /// high-energy tail that dominates behind thick shields is sampled).
    pub histories_per_bin: u64,
    /// Depth ladder [g/cm² Al], strictly increasing.
    pub depths_g_cm2: Vec<f64>,
    /// Rays in the 4π Fibonacci fan per detector point.
    pub n_rays: usize,
    /// Points sampled inside a volume detector's region.
    pub volume_points: usize,
}

impl Default for CurveSettings {
    fn default() -> Self {
        Self {
            ion_emin_mev_per_nucleon: 1.0,
            histories_per_bin: 200,
            depths_g_cm2: log_depths(0.01, 100.0, 6),
            n_rays: 1024,
            volume_points: 32,
        }
    }
}

impl CurveSettings {
    /// Defaults overridden by `SRTC_LIGHT_ION_CURVE_EMIN` [MeV/n],
    /// `SRTC_LIGHT_ION_CURVE_HISTORIES` [per bin per depth],
    /// `SRTC_LIGHT_ION_CURVE_PER_DECADE` [ladder points per decade, 0.01–100
    /// g/cm²], `SRTC_LIGHT_ION_CURVE_RAYS`, `SRTC_LIGHT_ION_CURVE_VOLUME_POINTS`.
    pub fn from_env() -> Self {
        let d = Self::default();
        let per_decade: usize = env_or("SRTC_LIGHT_ION_CURVE_PER_DECADE", 6);
        Self {
            ion_emin_mev_per_nucleon: env_or(
                "SRTC_LIGHT_ION_CURVE_EMIN",
                d.ion_emin_mev_per_nucleon,
            ),
            histories_per_bin: env_or("SRTC_LIGHT_ION_CURVE_HISTORIES", d.histories_per_bin).max(1),
            depths_g_cm2: log_depths(0.01, 100.0, per_decade.max(1)),
            n_rays: env_or("SRTC_LIGHT_ION_CURVE_RAYS", d.n_rays).max(1),
            volume_points: env_or("SRTC_LIGHT_ION_CURVE_VOLUME_POINTS", d.volume_points).max(1),
        }
    }

    pub fn to_json(&self) -> serde_json::Value {
        serde_json::json!({
            "ion_emin_mev_per_nucleon": self.ion_emin_mev_per_nucleon,
            "histories_per_bin": self.histories_per_bin,
            "depths_g_cm2": self.depths_g_cm2,
            "n_rays": self.n_rays,
            "volume_points": self.volume_points,
        })
    }
}

/// Log-spaced depths from `lo` to `hi` [g/cm²], `per_decade` points per
/// decade, both ends included.
pub fn log_depths(lo: f64, hi: f64, per_decade: usize) -> Vec<f64> {
    let decades = (hi / lo).log10();
    let n = ((decades * per_decade as f64).round() as usize).max(1);
    (0..=n)
        .map(|i| lo * 10f64.powf(decades * i as f64 / n as f64))
        .collect()
}

/// One light-ion environment: species and differential fluence, already
/// multiplied by the run's `fluence_scale` (the same points the 3D source
/// would have been built from).
#[derive(Debug, Clone)]
pub struct LightIonSource {
    pub particle: ParticleType,
    pub fluence: Vec<SpectrumPoint>,
}

/// The 1D forward configuration for one light-ion environment: `Spherical4Pi`
/// (fluence scale 1.0), Al shield, a thin detector of `detector` with areal
/// density `detector_areal_g_cm2` (the thin-detector response the 3D adjoint
/// folds), ion cut lowered to `settings.ion_emin_mev_per_nucleon`. Mirrors
/// [`crate::validation::shield2dose::shield2dose_config`] otherwise.
pub fn simulation_config(
    source: &LightIonSource,
    data_dir: &std::path::Path,
    detector: MaterialKind,
    detector_areal_g_cm2: f64,
    settings: &CurveSettings,
) -> SimulationConfig {
    let rho = detector.density_g_cm3().max(1e-12);
    debug_assert_eq!(TransportGeometry::Spherical4Pi.fluence_scale(), 1.0);
    SimulationConfig {
        source: SourceConfig {
            particle: source.particle,
            spectrum_csv: "inline".to_string(),
            spectrum_unit: "per_cm2_mev_interval".to_string(),
            spectrum_form: "differential".to_string(),
            spectrum_interpolation: "log_linear".to_string(),
            inline_spectrum: source.fluence.clone(),
            spectra: Vec::new(),
        },
        geometry: GeometryConfig {
            shield_material: MaterialKind::Al,
            detector_material: detector,
            detector_thickness_cm: detector_areal_g_cm2.max(1e-9) / rho,
            layers: Vec::<ShieldLayer>::new(),
            material_densities: std::collections::HashMap::new(),
            detector_material_name: String::new(),
        },
        scoring: ScoringConfig {
            detector_area_cm2: 1.0,
            detector_mass_kg: None,
            ..Default::default()
        },
        physics: PhysicsConfig {
            data_dir: data_dir.to_string_lossy().to_string(),
            provider: "jendl".to_string(),
            stopping_mode: "total".to_string(),
            allow_effective_charge_scaling: false,
        },
        transport: Transport1d {
            geometry: TransportGeometry::Spherical4Pi,
            ion_min_energy_mev_per_nucleon: settings.ion_emin_mev_per_nucleon,
            separate_hi_secondary_tally: false,
            ..Transport1d::default()
        },
        energy_groups: Default::default(),
        raytrace: None,
        raytrace_curves: Default::default(),
        raytrace_spectra: Default::default(),
        mcnp_geometry: None,
    }
}

/// A light-ion species' dose-depth curve [rad per the spectrum's time unit,
/// see the module Units note] vs Al depth [g/cm²].
#[derive(Debug, Clone)]
pub struct SpeciesCurve {
    pub particle: ParticleType,
    pub curve: DoseDepthCurve,
}

/// Run the 1D engine over `settings.depths_g_cm2` for one environment.
pub fn compute_curve(
    source: &LightIonSource,
    data_dir: &std::path::Path,
    detector: MaterialKind,
    detector_areal_g_cm2: f64,
    settings: &CurveSettings,
    seed: u64,
) -> Result<SpeciesCurve> {
    let config = simulation_config(source, data_dir, detector, detector_areal_g_cm2, settings);
    let engine = TransportEngine::new(config)
        .with_context(|| format!("1D engine for the {} light-ion curve", source.particle))?;
    let mut doses = Vec::with_capacity(settings.depths_g_cm2.len());
    for (i, &depth) in settings.depths_g_cm2.iter().enumerate() {
        let r = engine.run(RunRequest::new(
            depth,
            settings.histories_per_bin,
            HistorySamplingMode::FixedPerBin,
            seed.wrapping_add(i as u64),
        ))?;
        doses.push(r.dose_rad_day.max(0.0));
    }
    let curve = DoseDepthCurve::from_tabulation(settings.depths_g_cm2.clone(), doses, true)?;
    Ok(SpeciesCurve {
        particle: source.particle,
        curve,
    })
}

/// Where a detector's light-ion dose is read.
#[derive(Debug, Clone, Copy)]
pub enum DetectorSite {
    /// A point detector: one ray fan from the point.
    Point(DVec3),
    /// A volume detector: ray fans from points sampled uniformly in the region,
    /// averaged (the volume-averaged dose, as the F6-style tally reports).
    Region(usize),
}

/// `n` points uniformly distributed inside `region_id` (rejection sampling in
/// the region's bounding box, `which_region` tie-break), seeded. Falls back to
/// the box centre when the region has no finite box or no sample lands in it.
pub fn region_sample_points(
    geometry: &Geometry,
    region_id: usize,
    n: usize,
    seed: u64,
) -> Vec<DVec3> {
    let Some(b) = geometry.region_aabb(region_id) else {
        return Vec::new();
    };
    let finite = (0..3).all(|i| b.min[i].is_finite() && b.max[i].is_finite());
    if !finite || !b.is_valid() {
        return Vec::new();
    }
    let lo = DVec3::new(b.min[0], b.min[1], b.min[2]);
    let ext = DVec3::new(b.max[0], b.max[1], b.max[2]) - lo;
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut out = Vec::with_capacity(n);
    let max_tries = n.saturating_mul(1000).max(1000);
    for _ in 0..max_tries {
        if out.len() >= n {
            break;
        }
        let p = lo + ext * DVec3::new(rng.gen::<f64>(), rng.gen::<f64>(), rng.gen::<f64>());
        if geometry.which_region(p) == Some(region_id) {
            out.push(p);
        }
    }
    if out.is_empty() {
        out.push(lo + ext * 0.5);
    }
    out
}

/// Solid-angle-mean curve dose at one point: Σ_rays curve(Σρℓ) / n_rays.
pub fn sector_dose_at_point(
    geometry: &Geometry,
    point: DVec3,
    n_rays: usize,
    density: &(impl Fn(usize) -> f64 + Sync),
    curve: &DoseDepthCurve,
) -> f64 {
    super::raytrace_dose::raytrace_point_dose(geometry, point, n_rays, density, &|t| {
        curve.dose_at(t)
    })
}

/// Light-ion dose at one detector, by species.
#[derive(Debug, Clone)]
pub struct DetectorLightIonDose {
    pub detector_id: usize,
    pub by_species: Vec<(ParticleType, f64)>,
    pub n_points: usize,
    pub n_rays: usize,
}

impl DetectorLightIonDose {
    pub fn total(&self) -> f64 {
        self.by_species.iter().map(|(_, d)| d).sum()
    }

    pub fn to_json(&self) -> serde_json::Value {
        let mut by = serde_json::Map::new();
        for (p, d) in &self.by_species {
            let k = species_key(*p);
            let prev = by.get(k).and_then(|v| v.as_f64()).unwrap_or(0.0);
            by.insert(k.to_string(), serde_json::json!(prev + d));
        }
        serde_json::json!({
            "detector_id": self.detector_id,
            "method": METHOD,
            "by_species": by,
            "total": self.total(),
            "points": self.n_points,
            "rays_per_point": self.n_rays,
        })
    }
}

/// Fold every species curve at one detector site.
pub fn detector_dose(
    geometry: &Geometry,
    detector_id: usize,
    site: DetectorSite,
    curves: &[SpeciesCurve],
    density: &(impl Fn(usize) -> f64 + Sync),
    settings: &CurveSettings,
    seed: u64,
) -> DetectorLightIonDose {
    let points = match site {
        DetectorSite::Point(p) => vec![p],
        DetectorSite::Region(r) => region_sample_points(
            geometry,
            r,
            settings.volume_points,
            seed ^ detector_id as u64,
        ),
    };
    // Each point's ray fan gives every ray's total depth once; fold all
    // curves against the same fan.
    let dirs = geometry::fibonacci_sphere(settings.n_rays);
    let mut sums = vec![0.0; curves.len()];
    for &p in &points {
        let paths = geometry.slant_depths_from_point(p, &dirs, density, 256);
        for (s, c) in sums.iter_mut().zip(curves) {
            let mean = paths
                .iter()
                .map(|r| c.curve.dose_at(r.total_areal_density_g_cm2()))
                .sum::<f64>()
                / paths.len().max(1) as f64;
            *s += mean;
        }
    }
    let np = points.len().max(1) as f64;
    DetectorLightIonDose {
        detector_id,
        by_species: curves
            .iter()
            .zip(sums)
            .map(|(c, s)| (c.particle, s / np))
            .collect(),
        n_points: points.len(),
        n_rays: settings.n_rays,
    }
}

/// The run-level JSON block (`light_ion_dose` in tally.json).
pub fn report_json(
    settings: &CurveSettings,
    curves: &[SpeciesCurve],
    detectors: &[DetectorLightIonDose],
) -> serde_json::Value {
    serde_json::json!({
        "method": METHOD,
        "note": "Light ions (alpha, He-3, d, t) are NOT transported in the 3D adjoint. \
                 Their dose is a 1D Spherical4Pi forward-MC dose-depth curve (Al shield, \
                 thin detector of the response material) read at each ray's total areal \
                 density over a 4pi ray fan (Al-equivalent). No light-ion flux or spectra \
                 are reported.",
        "settings": settings.to_json(),
        "curves": curves.iter().map(|c| serde_json::json!({
            "particle": species_key(c.particle),
            "depths_g_cm2": c.curve.depths(),
            "dose": c.curve.doses(),
        })).collect::<Vec<_>>(),
        "detectors": detectors.iter().map(DetectorLightIonDose::to_json).collect::<Vec<_>>(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use geometry::build_test_geometry;

    fn density(material_id: usize) -> f64 {
        match material_id {
            1 => 7.874,
            2 => 1.0,
            _ => 0.0,
        }
    }

    #[test]
    fn depth_ladder_spans_the_requested_decades() {
        let d = log_depths(0.01, 100.0, 6);
        assert_eq!(d.len(), 25);
        assert!((d[0] - 0.01).abs() < 1e-12);
        assert!((d[24] - 100.0).abs() < 1e-9);
        assert!(d.windows(2).all(|w| w[1] > w[0]));
    }

    #[test]
    fn sector_fold_reads_each_ray_at_its_total_depth() {
        // From the centre of the test geometry every ray crosses 5 cm iron +
        // 5 cm water: a linear curve must return exactly that depth.
        let g = build_test_geometry();
        let t = 5.0 * 7.874 + 5.0;
        let curve =
            DoseDepthCurve::from_tabulation(vec![0.0, 1000.0], vec![0.0, 1000.0], false).unwrap();
        let d = sector_dose_at_point(&g, DVec3::ZERO, 256, &density, &curve);
        assert!((d - t).abs() < 1e-6, "{d} vs {t}");

        let curves = vec![
            SpeciesCurve {
                particle: ParticleType::Alpha,
                curve: curve.clone(),
            },
            SpeciesCurve {
                particle: ParticleType::Triton,
                curve: DoseDepthCurve::from_tabulation(vec![0.0, 1000.0], vec![2.0, 2.0], false)
                    .unwrap(),
            },
        ];
        let settings = CurveSettings {
            n_rays: 128,
            ..CurveSettings::default()
        };
        let det = detector_dose(
            &g,
            7,
            DetectorSite::Point(DVec3::ZERO),
            &curves,
            &density,
            &settings,
            1,
        );
        assert_eq!(det.detector_id, 7);
        assert!((det.by_species[0].1 - t).abs() < 1e-6);
        assert!((det.by_species[1].1 - 2.0).abs() < 1e-12);
        assert!((det.total() - (t + 2.0)).abs() < 1e-6);
        let j = det.to_json();
        assert_eq!(j["method"], METHOD);
        assert!((j["by_species"]["triton"].as_f64().unwrap() - 2.0).abs() < 1e-12);
    }

    /// Points fill the centre region, a 5 cm sphere, uniformly: zero mean and
    /// ⟨r²⟩ = 3/5·R².
    #[test]
    fn volume_points_fill_the_region_uniformly() {
        let g = build_test_geometry();
        let r = g.which_region(DVec3::ZERO).expect("centre region");
        let n = 20_000;
        let pts = region_sample_points(&g, r, n, 3);
        assert_eq!(pts.len(), n);
        let mean = pts.iter().sum::<DVec3>() / n as f64;
        // σ per axis = R/√5/√n = 0.0158.
        assert!(mean.abs().max_element() < 0.07, "mean {mean}");
        let r2 = pts.iter().map(|p| p.length_squared()).sum::<f64>() / n as f64;
        // σ = R²·√(3/7 − 9/25)/√n = 0.046.
        assert!((r2 - 15.0).abs() < 0.21, "⟨r²⟩ {r2}");
        // Deterministic for a fixed seed.
        assert_eq!(pts, region_sample_points(&g, r, n, 3));
    }

    #[test]
    fn only_light_ions_take_the_curve_path() {
        for p in [
            ParticleType::Alpha,
            ParticleType::He3,
            ParticleType::Deuteron,
            ParticleType::Triton,
        ] {
            assert_eq!(uses_curve_in_adjoint(p), !adjoint_transports_light_ions());
        }
        for p in [
            ParticleType::Proton,
            ParticleType::Electron,
            ParticleType::Photon,
            ParticleType::Neutron,
        ] {
            assert!(!uses_curve_in_adjoint(p));
        }
    }

    #[test]
    fn curve_config_is_spherical_4pi_with_the_lowered_ion_cut() {
        let src = LightIonSource {
            particle: ParticleType::Alpha,
            fluence: vec![
                SpectrumPoint {
                    energy_mev: 10.0,
                    value: 3.0,
                },
                SpectrumPoint {
                    energy_mev: 100.0,
                    value: 1.0,
                },
            ],
        };
        let s = CurveSettings::default();
        let c = simulation_config(&src, std::path::Path::new("d"), MaterialKind::Si, 1e-3, &s);
        assert_eq!(c.transport.geometry, TransportGeometry::Spherical4Pi);
        assert_eq!(c.transport.geometry.fluence_scale(), 1.0);
        assert_eq!(c.transport.ion_min_energy_mev_per_nucleon, 1.0);
        // The fluence goes in unscaled: the caller already applied fluence_scale.
        assert_eq!(c.source.inline_spectrum[0].value, 3.0);
        let rho = MaterialKind::Si.density_g_cm3();
        assert!((c.geometry.detector_thickness_cm * rho - 1e-3).abs() < 1e-15);
    }
}
