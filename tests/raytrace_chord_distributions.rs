//! Ray-traced chord lengths of spheres and cubes against their closed forms.
//!
//! `raytrace_cube_analytic` checks single rays from the CENTRE of a cube. Here:
//!
//!   * a detector away from the centre, ray by ray and as a distribution;
//!   * the thickness distribution seen from a cube's centre, against a formula that
//!     shares neither the ray grid nor the chord function with the engine;
//!   * chords through the whole body in an isotropic field: the distribution, the
//!     mean (Cauchy: 4V/S for any convex body) and the fourth moment (12 V²/(πS)).
//!
//! Every chord is traced through a CSG deck (`McnpRaytraceModel`, what `srtc raytrace`
//! uses on a real geometry). No physics library, no random numbers.

#![cfg(feature = "geometry_3d")]

use std::f64::consts::{PI, SQRT_2};

use glam::DVec3;
use srtc_rs::io::{GeometryConfig, McnpGeometryConfig, RaytraceGeometry};
use srtc_rs::physics::MaterialKind;
use srtc_rs::raytrace::{DoseDepthCurve, McnpRaytraceModel, RayGrid, RaytraceRunner};

/// Sphere radius and cube half-width [cm].
const SIZE: f64 = 2.0;
const RHO: f64 = 2.6989;
const SPHERE: &str = "SO 2";
const CUBE: &str = "RPP -2 2 -2 2 -2 2";
/// Off centre in all three axes, 1.3 cm out.
const OFF_CENTRE: DVec3 = DVec3::new(0.4, -1.2, 0.3);

/// The body in aluminium, inside an empty world.
fn model(surface: &str) -> McnpRaytraceModel {
    let cfg = McnpGeometryConfig {
        inline_text: format!(
            "1 182 -{RHO} -1 imp=1\n2 0 1 -2 imp=1\n3 0 2 imp=0\nc\n1 {surface}\n2 SO 20\n"
        ),
        file: None,
        material_map: Default::default(),
    };
    McnpRaytraceModel::from_config(&cfg, None).expect("deck")
}

fn config() -> GeometryConfig {
    GeometryConfig {
        shield_material: MaterialKind::Al,
        detector_material: MaterialKind::Si,
        detector_thickness_cm: 0.01,
        layers: Vec::new(),
        material_densities: Default::default(),
        detector_material_name: "SI".into(),
    }
}

/// Distance from `p` inside the sphere to its surface along `u`.
fn sphere_exit(p: DVec3, u: DVec3) -> f64 {
    let b = p.dot(u);
    -b + (SIZE * SIZE - p.length_squared() + b * b).sqrt()
}

/// Distance from `p` inside the cube to its surface along `u`.
fn cube_exit(p: DVec3, u: DVec3) -> f64 {
    (0..3)
        .map(|i| (SIZE * u[i].signum() - p[i]) / u[i])
        .fold(f64::INFINITY, f64::min)
}

/// Chords [cm] from `p` over the production ray grid, in grid order.
fn chords_from(surface: &str, p: DVec3, grid: RayGrid) -> Vec<f64> {
    let (model, cfg) = (model(surface), config());
    grid.weighted_directions()
        .iter()
        .map(|r| model.path_depth(p, r.direction, &cfg).total_g_cm2 / RHO)
        .collect()
}

/// Largest distance between the distribution of `chords` and `cdf`.
fn distance(mut chords: Vec<f64>, cdf: impl Fn(f64) -> f64) -> f64 {
    chords.sort_by(f64::total_cmp);
    let n = chords.len() as f64;
    chords.iter().enumerate().fold(0.0, |d: f64, (i, &l)| {
        let f = cdf(l);
        d.max((f - i as f64 / n).abs())
            .max(((i + 1) as f64 / n - f).abs())
    })
}

fn mean(x: &[f64], power: i32) -> f64 {
    x.iter().map(|l| l.powi(power)).sum::<f64>() / x.len() as f64
}

/// The share of the sky from a cube's centre with less than `l` in the way.
/// A direction sees less than `l` when it is within acos(h/l) of a face normal:
/// six caps, which overlap in pairs once l > √2 h and never three at a time.
fn cube_centre_cdf(l: f64) -> f64 {
    let c = (SIZE / l).min(1.0);
    let overlap = if l <= SQRT_2 * SIZE {
        0.0
    } else {
        // Two caps of half-angle acos(c), 90 degrees apart [sr].
        let s2 = 1.0 - c * c;
        2.0 * (PI - (-c * c / s2).max(-1.0).acos() - 2.0 * c * (c / s2.sqrt()).min(1.0).acos())
    };
    3.0 * (1.0 - c) - 12.0 * overlap / (4.0 * PI)
}

#[test]
fn off_centre_chords_match_the_exit_distance_ray_by_ray() {
    let grid = RayGrid::new(72, 36);
    for (name, surface, exit) in [
        ("sphere", SPHERE, sphere_exit as fn(DVec3, DVec3) -> f64),
        ("cube", CUBE, cube_exit),
    ] {
        let traced = chords_from(surface, OFF_CENTRE, grid);
        let (mut worst, mut sum) = (0.0_f64, 0.0);
        for (ray, l) in grid.weighted_directions().iter().zip(&traced) {
            let exact = exit(OFF_CENTRE, ray.direction);
            worst = worst.max((l / exact - 1.0).abs());
            sum += exact;
        }
        println!("{name}: worst ray off by {worst:.1e}");
        assert!(worst < 1e-9, "{name}: a chord is off by {worst:.1e}");

        // The same through the runner, as `srtc raytrace` averages it.
        let (curve, cfg) = (DoseDepthCurve::linear_identity(), config());
        let runner = RaytraceRunner {
            grid,
            geometry: RaytraceGeometry::Mcnp,
            detector: OFF_CENTRE,
            detector_normal: None,
            curve: Some(&curve),
            layers: &[],
            geometry_config: &cfg,
            source_extent_cm: 20.0,
            mcnp_model: Some(model(surface)),
        };
        let got = runner.run().expect("raytrace").mean_depth_g_cm2;
        let want = RHO * sum / grid.n_rays() as f64;
        assert!(
            (got / want - 1.0).abs() < 1e-9,
            "{name}: runner mean {got} g/cm², chords {want}"
        );
    }
}

/// From a point a distance d off centre, μ = (R² − d² − l²)/(2dl) is the cosine at
/// which the surface is l away, and directions are uniform in μ.
#[test]
fn off_centre_sphere_distribution_matches_the_closed_form() {
    let d = OFF_CENTRE.length();
    let chords = chords_from(SPHERE, OFF_CENTRE, RayGrid::new(180, 90));
    let gap = SIZE * SIZE - d * d;
    let exact = SIZE / 2.0 + gap / (4.0 * d) * ((SIZE + d) / (SIZE - d)).ln();
    let got = mean(&chords, 1);
    let off = distance(chords, |l| {
        0.5 * (1.0 - ((gap - l * l) / (2.0 * d * l)).clamp(-1.0, 1.0))
    });
    println!("mean {got:.6} cm, closed form {exact:.6}; distribution within {off:.1e}");
    assert!(
        (got / exact - 1.0).abs() < MEAN_TOL,
        "mean {got} vs {exact}"
    );
    assert!(off < CDF_TOL, "distribution off by {off}");
}

#[test]
fn cube_centre_distribution_matches_the_closed_form() {
    // The formula itself: nothing below the face, all of it below the corner.
    assert!(cube_centre_cdf(SIZE).abs() < 1e-12);
    assert!((cube_centre_cdf(3.0_f64.sqrt() * SIZE) - 1.0).abs() < 1e-7);
    // Every ray of a polar ring meets the top face at one distance, so the traced
    // distribution climbs in steps of the two rings at ±μ, 2/n_polar of the sky: it
    // must close in on the formula as the grid is refined, and stay within a step.
    for n_polar in [45, 90, 180, 360] {
        let chords = chords_from(CUBE, DVec3::ZERO, RayGrid::new(2 * n_polar, n_polar));
        let off = distance(chords, cube_centre_cdf);
        let step = 2.0 / n_polar as f64;
        println!(
            "{n_polar} rings: within {off:.1e}, {:.2} of a step",
            off / step
        );
        assert!(
            off < 0.75 * step,
            "distribution off by {off}, grid step {step}"
        );
    }
}

/// Point `i` of a four-dimensional Kronecker sequence: evenly spread, no seed.
fn even(i: usize) -> [f64; 4] {
    // The root of x⁵ = x + 1.
    const G: f64 = 1.167_303_978_261_418_7;
    std::array::from_fn(|k| (0.5 + (i + 1) as f64 * G.powi(-(k as i32) - 1)).fract())
}

/// Chords of `n` rays of an isotropic field that hit the body: entry points even
/// over the surface, directions cosine-weighted. Each ray starts outside, so the
/// tracer also has to find the body across empty space.
fn field_chords(surface: &str, n: usize, entry: impl Fn(f64, f64) -> (DVec3, DVec3)) -> Vec<f64> {
    let (model, cfg) = (model(surface), config());
    (0..n)
        .map(|i| {
            let [a, b, c, d] = even(i);
            let (p, inward) = entry(a, b);
            let (t1, t2) = inward.any_orthonormal_pair();
            let (s, phi) = (c.sqrt(), 2.0 * PI * d);
            let u = t1 * (s * phi.cos()) + t2 * (s * phi.sin()) + inward * (1.0 - c).sqrt();
            model.path_depth(p - 3.0 * u, u, &cfg).total_g_cm2 / RHO
        })
        .collect()
}

const FIELD_RAYS: usize = 60_000;
const MEAN_TOL: f64 = 2e-3;
const CDF_TOL: f64 = 1e-2;

/// A sphere's chords: P(< l) = (l / 2R)², mean 4R/3.
#[test]
fn sphere_chords_in_an_isotropic_field_match_the_closed_form() {
    let chords = field_chords(SPHERE, FIELD_RAYS, |a, b| {
        let (mu, phi) = (2.0 * a - 1.0, 2.0 * PI * b);
        let s = (1.0 - mu * mu).sqrt();
        let n = DVec3::new(s * phi.cos(), s * phi.sin(), mu);
        (SIZE * n, -n)
    });
    let (volume, area) = (4.0 / 3.0 * PI * SIZE.powi(3), 4.0 * PI * SIZE * SIZE);
    check_field("sphere", &chords, volume, area, 2.0 * SIZE, |l| {
        (l / (2.0 * SIZE)).powi(2)
    });
}

/// A cube's chords. Up to one edge a, P(< l) = (8x − 1.5x²)/(3π) with x = l/a, from
/// the second derivative of the cube's mean overlap with itself shifted by l
/// (1 − 3x/2 + 2x²/π − x³/4π). Longer chords are held by the fourth moment.
#[test]
fn cube_chords_in_an_isotropic_field_match_the_closed_form() {
    let edge = 2.0 * SIZE;
    let chords = field_chords(CUBE, FIELD_RAYS, |a, b| {
        let face = (6.0 * a).floor();
        let (axis, sign) = (
            face as usize / 2,
            if (face as usize).is_multiple_of(2) {
                1.0
            } else {
                -1.0
            },
        );
        let mut p = DVec3::ZERO;
        p[axis] = sign * SIZE;
        p[(axis + 1) % 3] = SIZE * (2.0 * (6.0 * a - face) - 1.0);
        p[(axis + 2) % 3] = SIZE * (2.0 * b - 1.0);
        let mut inward = DVec3::ZERO;
        inward[axis] = -sign;
        (p, inward)
    });
    check_field(
        "cube",
        &chords,
        edge.powi(3),
        6.0 * edge * edge,
        edge,
        |l| {
            let x = l / edge;
            (8.0 * x - 1.5 * x * x) / (3.0 * PI)
        },
    );
}

/// Mean and fourth moment of any convex body, and the distribution up to `l_max`.
fn check_field(
    name: &str,
    chords: &[f64],
    volume: f64,
    area: f64,
    l_max: f64,
    cdf: impl Fn(f64) -> f64,
) {
    let (m1, m4) = (4.0 * volume / area, 12.0 * volume * volume / (PI * area));
    let (r1, r4) = (mean(chords, 1) / m1, mean(chords, 4) / m4);
    let n = chords.len() as f64;
    let off = (1..=40).fold(0.0_f64, |d, k| {
        let l = l_max * k as f64 / 40.0 - 1e-9;
        let below = chords.iter().filter(|&&c| c <= l).count() as f64 / n;
        d.max((below - cdf(l)).abs())
    });
    println!("{name}: mean / (4V/S) {r1:.5}, 4th moment {r4:.5}, distribution within {off:.1e}");
    assert!(
        (r1 - 1.0).abs() < MEAN_TOL,
        "{name}: mean chord {r1} of 4V/S"
    );
    assert!((r4 - 1.0).abs() < 2.0 * MEAN_TOL, "{name}: 4th moment {r4}");
    assert!(off < CDF_TOL, "{name}: distribution off by {off}");
}
