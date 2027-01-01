//! Convergence and consistency checks for surface-coupled adjoint transport.
//!
//! **Category: PRODUCTION-HELPER** — see `docs/TEST_AUDIT.md`.
//!
//! These call the real track loop (`track_particle_3d`) and the real adjoint
//! source samplers with analytic cross sections ([`AnalyticXs`]) rather than the
//! HDF5 multigroup libraries, so they run in the fast tier and isolate
//! *estimator* behaviour from ENDF/MG physics.
//!
//! The anchor is a self-consistency statement that has to hold whatever the
//! cross sections are: a volume detector averages the adjoint response over its
//! region, so as the region shrinks onto a point the volume answer must converge
//! to the point answer at that location. Nothing about the transport can make
//! that false, which is what makes it a good check on the sampling — a volume
//! source that clusters, sits at the centroid, or leaks outside its region all
//! break it.

#![cfg(feature = "geometry_3d")]

use geometry::{DVec3, Geometry, Region, RegionNode, Sense, Surface};
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;

use srtc_rs::mc3d::config::WeightConfig;
use srtc_rs::mc3d::detector::DetectorBank;
use srtc_rs::mc3d::mgxs::AnalyticXs;
use srtc_rs::mc3d::source::{AdjointSource, SourceSpectrum};
use srtc_rs::mc3d::track::{track_particle_3d, TrackOptions};
use srtc_rs::mc3d::ParticleType;

fn neg(s: usize) -> RegionNode {
    RegionNode::Halfspace {
        surface_id: s,
        sense: Sense::Negative,
    }
}
fn pos(s: usize) -> RegionNode {
    RegionNode::Halfspace {
        surface_id: s,
        sense: Sense::Positive,
    }
}
fn both(a: RegionNode, b: RegionNode) -> RegionNode {
    RegionNode::Intersection(vec![a, b])
}

fn region(id: usize, name: &str, material_id: usize, tree: RegionNode, is_world: bool) -> Region {
    Region {
        id,
        name: name.into(),
        material_id,
        density: None,
        importance: if is_world { 0.0 } else { 1.0 },
        is_void: material_id == 0 && !is_world,
        is_world,
        tree,
    }
}

/// Shield of fixed outer radius with a concentric detector ball of radius
/// `det_r` carved out of it.
///
/// The detector ball is the **same material** as the shield around it. That is
/// the point of the fixture: shrinking `det_r` changes only which volume the
/// tally averages over, never the transport, so any drift in the answer is the
/// estimator and not the physics.
///
/// Regions: `0` detector ball, `1` shield, `2` source void, `3` world (kill).
/// Surfaces: `1` detector, `2` coupling surface, `3` shield outer, `4` world.
const SHIELD_R: f64 = 10.0;
const COUPLING_R: f64 = 6.0;
const SOURCE_R: f64 = 20.0;

fn shielded_detector(det_r: f64) -> Geometry {
    let surfaces = vec![
        Surface::Pz(f64::INFINITY), // index 0 placeholder
        Surface::So(det_r),         // 1: detector ball
        Surface::So(COUPLING_R),    // 2: coupling surface, inside the shield
        Surface::So(SHIELD_R),      // 3: shield outer
        Surface::So(SOURCE_R),      // 4: source void outer
    ];
    let regions = vec![
        region(0, "detector", 1, neg(1), false),
        region(1, "shield", 1, both(pos(1), neg(3)), false),
        region(2, "source", 0, both(pos(3), neg(4)), false),
        region(3, "world", 0, pos(4), true),
    ];
    Geometry::new(surfaces, regions, Vec::new())
}

const SOURCE_REGION: usize = 2;

fn analytic() -> AnalyticXs {
    // Absorbing enough that the shield matters (sigma_a = 0.2 /cm over a 10 cm
    // shield), scattering enough that the adjoint response varies smoothly over
    // the detector ball — a purely streaming medium would make the convergence
    // trivially exact and test nothing.
    AnalyticXs::single_group(0.5, 0.3)
}

fn weight_config() -> WeightConfig {
    WeightConfig {
        detector_response: vec![1.0],
        adjoint_source_weight: Some(1.0),
        ..WeightConfig::default()
    }
}

fn track_opts() -> TrackOptions {
    TrackOptions {
        record_tracks: false,
        max_track_points: 0,
        max_collisions: 256,
        ..Default::default()
    }
}

/// Mean adjoint score over `n` histories born from `source`.
fn adjoint_mean(geom: &Geometry, source: &AdjointSource, n: usize, seed: u64) -> f64 {
    adjoint_mean_sem(geom, source, n, seed).0
}

/// Mean and standard error of the mean.
fn adjoint_mean_sem(geom: &Geometry, source: &AdjointSource, n: usize, seed: u64) -> (f64, f64) {
    let xs = analytic();
    let wcfg = weight_config();
    let opts = track_opts();
    let src = SourceSpectrum::uniform_single_group(1.0, 1.0, Some(SOURCE_REGION));
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut sum = 0.0;
    let mut sum_sq = 0.0;
    for _ in 0..n {
        let mut p =
            source.sample_particle(0, &wcfg, geom, &xs, ParticleType::Photon, None, &mut rng);
        let mut bank = DetectorBank::new();
        let res = track_particle_3d(
            &mut p,
            geom,
            &xs,
            None,
            &wcfg,
            &mut bank,
            Some(&src),
            None,
            &opts,
            &mut rng,
        );
        sum += res.score;
        sum_sq += res.score * res.score;
    }
    let nf = n as f64;
    let mean = sum / nf;
    let var = (sum_sq / nf - mean * mean).max(0.0);
    (mean, (var / nf).sqrt())
}

/// The check Jeff asked for: score progressively smaller sphere detector volumes
/// inside a fixed shield, and watch the volume answer converge on the point
/// answer.
///
/// Physically the volume detector reports the adjoint response averaged over its
/// ball. The response falls off with radius (material further out is closer to
/// the source and so more important), so a large ball reads HIGH relative to its
/// centre, and the excess must shrink with the ball.
#[test]
fn volume_adjoint_converges_to_point_adjoint_as_the_detector_shrinks() {
    const N: usize = 60_000;
    // The point answer does not depend on the detector radius — the ball is the
    // same material as the shield — so one geometry serves as its home.
    let point_geom = shielded_detector(1.0);
    let point = adjoint_mean(
        &point_geom,
        &AdjointSource::AtPointDetector {
            detector_id: 1,
            position: DVec3::ZERO,
        },
        N,
        1,
    );
    assert!(
        point > 0.0,
        "point adjoint scored nothing; the fixture is wrong"
    );

    let radii = [4.0, 2.0, 1.0, 0.5];
    let mut ratios = Vec::new();
    for (i, &r) in radii.iter().enumerate() {
        let geom = shielded_detector(r);
        let vol = adjoint_mean(
            &geom,
            &AdjointSource::AtVolumetricDetector {
                detector_id: 2,
                region_id: 0,
            },
            N,
            100 + i as u64,
        );
        ratios.push(vol / point);
    }

    let report = radii
        .iter()
        .zip(&ratios)
        .map(|(r, q)| format!("r={r:.2}cm → {q:.4}"))
        .collect::<Vec<_>>()
        .join(", ");

    eprintln!("volume/point adjoint ratio by detector radius: {report}");

    // The 0.5 cm ball is 1/20 of the shield radius: its average response must sit
    // on the point value. The window is set by the Monte-Carlo error on N
    // histories, not by any physics tolerance.
    // Measured 2026-11-28 over 12 seeds: 0.5 cm ratio 1.012 ± 0.012 (sd), so
    // 0.04 was 2.4σ above the mean. 0.06 = |bias| + 4σ.
    let finest = *ratios.last().unwrap();
    let (lo, hi) = srtc_rs::testsupport::record_ratio(
        "0.5 cm detector ball vs point detector, adjoint response",
        finest,
        0.94,
        1.06,
    );
    assert!(
        lo < finest && finest < hi,
        "smallest detector ball does not agree with the point detector: {report} \
         (limits [{lo}, {hi}])"
    );

    // And it has to get there monotonically — a volume source that is merely
    // "roughly right" could hit 1.0 at one radius by luck. Compared on the excess
    // over the point value, which is what shrinking is supposed to remove.
    let excess: Vec<f64> = ratios.iter().map(|q| (q - 1.0).abs()).collect();
    for w in excess.windows(2) {
        assert!(
            w[1] <= w[0] + 0.02,
            "excess over the point answer grew as the ball shrank: {report}"
        );
    }
    assert!(
        excess[0] > excess[excess.len() - 1],
        "the largest and smallest balls agree equally well, so nothing was tested: {report}"
    );
}

/// A volume adjoint source must fill its region and stay inside it. Births
/// leaking into the shield would still score — the material is the same — so the
/// convergence test above cannot catch this on its own.
#[test]
fn volume_adjoint_births_stay_inside_the_detector_region() {
    let r = 2.0;
    let geom = shielded_detector(r);
    let xs = analytic();
    let wcfg = weight_config();
    let source = AdjointSource::AtVolumetricDetector {
        detector_id: 2,
        region_id: 0,
    };
    let mut rng = ChaCha8Rng::seed_from_u64(5);
    let mut max_radius: f64 = 0.0;
    let mut cube = 0.0;
    for _ in 0..5_000 {
        let p = source.sample_particle(0, &wcfg, &geom, &xs, ParticleType::Photon, None, &mut rng);
        assert_eq!(
            geom.which_region(p.position),
            Some(0),
            "birth at {:?} escaped the detector region",
            p.position
        );
        max_radius = max_radius.max(p.position.length());
        cube += (p.position.length() / r).powi(3) / 5_000.0;
    }
    // Uniform in volume: (ρ/r)³ is uniform on [0, 1], mean 1/2 with σ =
    // 1/√(12·5000) = 0.0041. Births uniform in radius give 1/4.
    let (lo, hi) = srtc_rs::testsupport::record_comparison(
        "volume births, mean cubed relative radius vs 1/2",
        cube,
        0.5,
        0.967,
        1.033,
    );
    assert!(
        lo < cube / 0.5 && cube / 0.5 < hi,
        "mean (ρ/r)³ = {cube:.4}, not 1/2 (limits on the ratio [{lo}, {hi}])"
    );
    // Fills the ball, rather than hugging the middle: 5000 uniform points reach
    // within a fraction of a percent of the boundary — P(max < 0.998 r) =
    // 0.998^15000 ≈ e^-30. Measured 0.9999 r (4 seeds, 2026-11-28).
    assert!(
        max_radius > 0.998 * r,
        "births reach only r = {max_radius:.4} of {r:.4} — the source is not filling the region"
    );
}

/// An adjoint source born on a surface must reach the environment and score.
/// This is stage 1 of the coupling in miniature: if surface births cannot fold
/// against the source region, the collected boundary flux is zero and the whole
/// two-step reports nothing.
#[test]
fn surface_adjoint_births_reach_the_environment() {
    let geom = shielded_detector(1.0);
    let mean = adjoint_mean(
        &geom,
        &AdjointSource::AtSurfaceDetector {
            detector_id: 3,
            surface_id: 2,
        },
        20_000,
        9,
    );
    assert!(
        mean > 0.0,
        "no adjoint history born on the coupling surface reached the source region"
    );

    // The coupling surface sits closer to the environment than the centre does,
    // so its boundary flux must exceed the response at the origin — the shield
    // between them is the whole difference.
    let point = adjoint_mean(
        &geom,
        &AdjointSource::AtPointDetector {
            detector_id: 1,
            position: DVec3::ZERO,
        },
        20_000,
        10,
    );
    assert!(
        mean > point,
        "surface at r = {COUPLING_R} scored {mean:.6e}, no more than the centre's {point:.6e}; \
         the surface source is not sampling where it claims to"
    );
}

/// Uniform-by-area on the coupling sphere, not clustered. A sampler that favours
/// the poles biases the boundary flux toward whatever the geometry happens to
/// put there.
#[test]
fn surface_adjoint_births_cover_the_surface() {
    let geom = shielded_detector(1.0);
    let xs = analytic();
    let wcfg = weight_config();
    let source = AdjointSource::AtSurfaceDetector {
        detector_id: 3,
        surface_id: 2,
    };
    let mut rng = ChaCha8Rng::seed_from_u64(13);
    // Split the sphere into equal-area z bands; uniform sampling fills them evenly.
    const BANDS: usize = 8;
    let mut counts = [0usize; BANDS];
    let n = 8_000;
    for _ in 0..n {
        let p = source.sample_particle(0, &wcfg, &geom, &xs, ParticleType::Photon, None, &mut rng);
        let cos = (p.position.z / p.position.length()).clamp(-1.0, 1.0);
        let band = (((cos + 1.0) * 0.5) * BANDS as f64) as usize;
        counts[band.min(BANDS - 1)] += 1;
    }
    let expect = n as f64 / BANDS as f64;
    for (i, &c) in counts.iter().enumerate() {
        let ratio = c as f64 / expect;
        let (lo, hi) = srtc_rs::testsupport::record_comparison(
            &format!("surface births in equal-area band {i} of {BANDS} vs uniform"),
            c as f64,
            expect,
            0.85,
            1.15,
        );
        assert!(
            lo < ratio && ratio < hi,
            "equal-area band {i} holds {c} of {n} births (expected ≈{expect:.0}, ratio \
             {ratio:.3}, limits [{lo}, {hi}]); surface births are not uniform by area"
        );
    }
}

/// The nudge has to put the birth on the side the particle is heading, on a
/// surface that separates two *different* regions. Landing on the wrong side is
/// invisible in a uniform medium, so this asserts it where it shows.
#[test]
fn surface_births_land_on_the_side_they_travel_into() {
    // Surface 3 (r = 10) separates the shield from the source void.
    let geom = shielded_detector(1.0);
    let xs = analytic();
    let wcfg = weight_config();
    let source = AdjointSource::AtSurfaceDetector {
        detector_id: 4,
        surface_id: 3,
    };
    let mut rng = ChaCha8Rng::seed_from_u64(21);
    for _ in 0..2_000 {
        let p = source.sample_particle(0, &wcfg, &geom, &xs, ParticleType::Photon, None, &mut rng);
        let outward = p.position.normalize();
        let going_out = p.direction.dot(outward) > 0.0;
        let region = geom.which_region(p.position);
        let expected = if going_out {
            Some(SOURCE_REGION)
        } else {
            Some(1)
        };
        assert_eq!(
            region,
            expected,
            "born at r = {:.12} travelling {} but landed in region {region:?}",
            p.position.length(),
            if going_out { "outward" } else { "inward" },
        );
    }
}

/// Sanity floor: the fixture must actually shield. If the source region were
/// reachable without attenuation the convergence test above would pass on a
/// geometry that proves nothing.
#[test]
fn the_fixture_shields() {
    let thin = adjoint_mean(
        &shielded_detector(1.0),
        &AdjointSource::AtSurfaceDetector {
            detector_id: 4,
            surface_id: 3,
        },
        20_000,
        31,
    );
    let deep = adjoint_mean(
        &shielded_detector(1.0),
        &AdjointSource::AtPointDetector {
            detector_id: 1,
            position: DVec3::ZERO,
        },
        20_000,
        32,
    );
    assert!(
        deep < 0.9 * thin,
        "the centre ({deep:.6e}) is barely attenuated relative to the shield's outer \
         surface ({thin:.6e}); the fixture is not a shield"
    );
}

/// Guard on an assumption the whole scheme rests on: `sample_particle` must not
/// fold the detector response into the birth weight when the caller has pinned
/// it. Stage 1 measures a flux, not a response-weighted dose, and a response
/// leaking in would scale the boundary flux by an arbitrary factor.
#[test]
fn pinned_adjoint_birth_weight_ignores_the_detector_response() {
    let geom = shielded_detector(1.0);
    let xs = analytic();
    let wcfg = WeightConfig {
        detector_response: vec![1234.0],
        adjoint_source_weight: Some(1.0),
        ..WeightConfig::default()
    };
    let source = AdjointSource::AtSurfaceDetector {
        detector_id: 3,
        surface_id: 2,
    };
    let mut rng = ChaCha8Rng::seed_from_u64(41);
    let p = source.sample_particle(0, &wcfg, &geom, &xs, ParticleType::Photon, None, &mut rng);
    assert!(
        (p.weight - 1.0).abs() < 1e-12,
        "birth weight {} is not the pinned 1.0 — the detector response leaked in",
        p.weight
    );
}

// ---------------------------------------------------------------------------
// End-to-end coupling: the two checks that a converging estimator cannot make
// ---------------------------------------------------------------------------
//
// The convergence suite above establishes that the volume and point estimators
// agree with each other. Neither of the following follows from that:
//
//   * the answer must not depend on WHERE the coupling surface is put, and
//   * the two-step must reproduce the one-step calculation, absolutely.
//
// The first catches anything that scales with the surface (its area, the
// emission cosine, the nudge direction); the second is the only one that
// catches a constant factor, which is how the stage-2 normalization was wrong
// by the forward history count and still looked like a plausible dose.

use srtc_rs::mc3d::config::{TransportConfig, WorkflowMode};
use srtc_rs::mc3d::detector::{SurfaceDetector, SurfaceSource, VolumetricDetector};
use srtc_rs::mc3d::mgxs::CrossSections;
use srtc_rs::mc3d::workflow::WorkflowResult;
use srtc_rs::mc3d::TransportMode;
use std::path::PathBuf;

/// Concentric fixture with TWO candidate coupling surfaces around the scoring
/// ball, both inside the same uniform medium.
///
/// Regions: `0` detector ball, `1` medium, `2` source void, `3` world.
/// Surfaces: `1` ball, `2` inner coupling, `3` outer coupling, `4` medium outer,
/// `5` source outer.
fn two_surface_fixture(det_r: f64) -> Geometry {
    let surfaces = vec![
        Surface::Pz(f64::INFINITY),
        Surface::So(det_r), // 1
        Surface::So(3.0),   // 2 inner coupling
        Surface::So(6.0),   // 3 outer coupling
        Surface::So(10.0),  // 4 medium outer
        Surface::So(20.0),  // 5 source outer
    ];
    // The medium is split into shells by BOTH coupling surfaces, all of the same
    // material. A surface that no cell references is geometrically inert — the
    // region walker never intersects it, so nothing that depends on *crossing*
    // it works, and the black-boundary restart silently does not happen. Same
    // material throughout means the split changes nothing physical.
    let regions = vec![
        region(0, "detector", 1, neg(1), false),
        region(1, "medium_a", 1, both(pos(1), neg(2)), false),
        region(2, "medium_b", 1, both(pos(2), neg(3)), false),
        region(3, "medium_c", 1, both(pos(3), neg(4)), false),
        region(4, "source", 0, both(pos(4), neg(5)), false),
        region(5, "world", 0, pos(5), true),
    ];
    Geometry::new(surfaces, regions, Vec::new())
}

const TWO_SURF_SOURCE_REGION: usize = 4;
const SURF_DET_INNER: usize = 20;
const SURF_DET_OUTER: usize = 30;
/// A surface detector on the SCORING BALL's own boundary (surface 1).
const SURF_DET_SELF: usize = 50;
const VOL_DET: usize = 40;

fn coupling_bank(geom: &Geometry, det_r: f64) -> DetectorBank {
    let mut bank = DetectorBank::new();
    bank.surface_detectors
        .push(SurfaceDetector::new(SURF_DET_INNER, "s_inner", 2, 1));
    bank.surface_detectors
        .push(SurfaceDetector::new(SURF_DET_OUTER, "s_outer", 3, 1));
    bank.surface_detectors
        .push(SurfaceDetector::new(SURF_DET_SELF, "s_self", 1, 1));
    let mut vol = VolumetricDetector::new(VOL_DET, "ball", 0, 1);
    // The flux tally divides by this; left at its 1.0 default the "flux" would
    // be a raw track-length sum and nothing below would compare.
    let v = geom
        .region_volume(0, 200_000)
        .expect("detector region has no volume");
    vol.region_volume = v.volume_cm3;
    vol.region_mass = v.volume_cm3;
    let analytic_v = 4.0 / 3.0 * std::f64::consts::PI * det_r.powi(3);
    // Halton, deterministic: measured ≤ 3e-4 for every radius used; binomial-
    // equivalent σ at 200k points is 0.2%, so 1% ≈ 4σ (2026-11-28).
    assert!(
        (vol.region_volume - analytic_v).abs() / analytic_v < 0.01,
        "region volume {:.5} disagrees with the analytic ball {analytic_v:.5}",
        vol.region_volume
    );
    bank.volumetric_detectors.push(vol);
    bank
}

fn coupling_config(workflow: WorkflowMode, n_histories: usize) -> TransportConfig {
    TransportConfig {
        mode: TransportMode::Adjoint,
        workflow,
        weight: WeightConfig {
            // FLAT unit response. With it the pure-adjoint volume estimate is the
            // volume-averaged scalar flux — the very quantity the coupled forward
            // track-length tally reports — so the two are directly comparable
            // without reconciling a dose response against stopping power.
            detector_response: vec![1.0],
            adjoint_source_weight: Some(1.0),
            weight_diagnostics: false,
            ..WeightConfig::default()
        },
        n_histories,
        output_path: PathBuf::from("/dev/null"),
        geometry_path: PathBuf::new(),
        xs_path: PathBuf::new(),
        source_path: PathBuf::new(),
        track_output: None,
        seed: Some(1),
        forward_source: None,
        source_sampling: srtc_rs::io::HistorySamplingMode::Population,
        mesh_tallies: Vec::new(),
        charging: Default::default(),
        displacement_damage: Default::default(),
    }
}

/// Source strength per unit group. Arbitrary but not 1, so a missing or spurious
/// factor of the source current cannot hide.
const SOURCE_J: f64 = 7.5;

fn run_coupled(det_r: f64, surface_detector_id: usize, n: usize, seed: u64) -> f64 {
    let geom = two_surface_fixture(det_r);
    let bank = coupling_bank(&geom, det_r);
    let tmp = tempfile::tempdir().expect("tempdir");
    let cfg = coupling_config(
        WorkflowMode::SurfaceCoupled {
            surface_detector_id,
            volume_detector_id: VOL_DET,
            surface_source_path: tmp.path().join("boundary_flux.h5"),
            forward_per_adjoint: 4,
            reuse_surface_source: false,
        },
        n,
    );
    let xs: Box<dyn CrossSections> = Box::new(analytic());
    let mut runner = srtc_rs::mc3d::workflow::WorkflowRunner::new(cfg, geom, xs, None, bank);
    runner.source_spectrum = Some(SourceSpectrum::uniform_single_group(
        SOURCE_J,
        1.0,
        Some(TWO_SURF_SOURCE_REGION),
    ));
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let res = runner.run(&mut rng);
    res.detector_results
        .iter()
        .find(|d| d.detector_id == VOL_DET)
        .map(|d| d.flux_total)
        .unwrap_or(0.0)
}

/// The one-step reference: births uniform in the scoring ball, reverse
/// transport all the way to the environment, fold. With a flat unit response
/// this is the volume-averaged scalar flux in the ball — the same quantity the
/// coupled run reports, reached without a coupling surface at all.
fn run_direct_adjoint(det_r: f64, n: usize, seed: u64) -> f64 {
    let geom = two_surface_fixture(det_r);
    let bank = coupling_bank(&geom, det_r);
    let mut cfg = coupling_config(WorkflowMode::PureAdjoint, n);
    cfg.weight.adjoint_volume_detector_id = Some(VOL_DET);
    let xs: Box<dyn CrossSections> = Box::new(analytic());
    let mut runner = srtc_rs::mc3d::workflow::WorkflowRunner::new(cfg, geom, xs, None, bank);
    runner.source_spectrum = Some(SourceSpectrum::uniform_single_group(
        SOURCE_J,
        1.0,
        Some(TWO_SURF_SOURCE_REGION),
    ));
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let res = runner.run(&mut rng);
    res.adjoint_spectrum.iter().sum::<f64>() / n as f64
}

/// A coupled run in the same fixture, collecting its boundary flux into `path`
/// or reusing the one there.
fn run_coupled_at(path: &std::path::Path, reuse: bool, n: usize, seed: u64) -> WorkflowResult {
    let det_r = 2.0;
    let geom = two_surface_fixture(det_r);
    let mut bank = DetectorBank::new();
    bank.surface_detectors
        .push(SurfaceDetector::new(SURF_DET_OUTER, "s_outer", 3, 1));
    let mut vol = VolumetricDetector::new(VOL_DET, "ball", 0, 1);
    vol.region_volume = 4.0 / 3.0 * std::f64::consts::PI * det_r.powi(3);
    vol.region_mass = vol.region_volume;
    bank.volumetric_detectors.push(vol);
    let cfg = coupling_config(
        WorkflowMode::SurfaceCoupled {
            surface_detector_id: SURF_DET_OUTER,
            volume_detector_id: VOL_DET,
            surface_source_path: path.to_path_buf(),
            forward_per_adjoint: 10,
            reuse_surface_source: reuse,
        },
        n,
    );
    let xs: Box<dyn CrossSections> = Box::new(analytic());
    let mut runner = srtc_rs::mc3d::workflow::WorkflowRunner::new(cfg, geom, xs, None, bank);
    runner.source_spectrum = Some(SourceSpectrum::uniform_single_group(
        SOURCE_J,
        1.0,
        Some(TWO_SURF_SOURCE_REGION),
    ));
    runner.run(&mut ChaCha8Rng::seed_from_u64(seed))
}

/// Flux in the ball and its stated error.
fn ball_flux(r: &WorkflowResult) -> (f64, f64) {
    let mut dets = r.detector_results.iter();
    let d = dets.find(|d| d.detector_id == VOL_DET).expect("ball");
    (d.flux_total, d.flux_total_unc)
}

/// The stated error has to be the scatter between runs that differ only in
/// seed (#169). Stage 1 dominates here: with stage 2's error alone the ratio
/// reads 0.47.
#[test]
fn the_stated_error_is_the_scatter_between_seeds() {
    const RUNS: usize = 400;
    let tmp = tempfile::tempdir().expect("tempdir");
    let runs: Vec<(f64, f64)> = (0..RUNS as u64)
        .map(|seed| {
            let path = tmp.path().join("boundary.h5");
            ball_flux(&run_coupled_at(&path, false, 400, 500 + seed))
        })
        .collect();
    let n = RUNS as f64;
    let mean = runs.iter().map(|r| r.0).sum::<f64>() / n;
    let scatter = (runs.iter().map(|r| (r.0 - mean).powi(2)).sum::<f64>() / (n - 1.0)).sqrt();
    let stated = (runs.iter().map(|r| r.1 * r.1).sum::<f64>() / n).sqrt();
    // 4σ of a standard deviation taken from 400 runs: 4/√(2·399) = 0.14.
    let ratio = stated / scatter;
    eprintln!(
        "stated {:.3}%, scatter {:.3}%, ratio {ratio:.3}",
        100.0 * stated / mean,
        100.0 * scatter / mean
    );
    assert!(
        (0.86..1.14).contains(&ratio),
        "stated error {stated:.4e} is {ratio:.2} of the scatter {scatter:.4e} over {RUNS} seeds"
    );
}

/// A reused boundary flux brings its error and its warning with it. A file from
/// before the error was kept still loads, and the result says it is unknown.
#[test]
fn a_reused_boundary_flux_keeps_its_error_or_says_it_is_unknown() {
    let tmp = tempfile::tempdir().expect("tempdir");
    let path = tmp.path().join("boundary.h5");
    // 10 cells, so 100 histories are half of what the run asks for.
    let fresh = run_coupled_at(&path, false, 100, 3);
    let collected = fresh.boundary_flux.as_ref().expect("boundary flux");
    let rel_err = collected.rel_err.expect("error of a fresh boundary flux");
    assert!(rel_err > 0.0 && !collected.reused);
    assert!(fresh.warnings.iter().any(|w| w.contains("undersampled")));

    let reused = run_coupled_at(&path, true, 100, 4);
    let b = reused.boundary_flux.as_ref().expect("boundary flux");
    assert!(b.reused);
    assert_eq!(b.rel_err, Some(rel_err));
    assert_eq!(reused.warnings, fresh.warnings);

    hdf5::File::open_rw(&path)
        .and_then(|f| f.unlink("rel_var"))
        .expect("strip the error");
    let old = run_coupled_at(&path, true, 100, 4);
    assert_eq!(old.boundary_flux.as_ref().expect("old").rel_err, None);
    assert!(old.warnings.iter().any(|w| w.contains("unknown")));
    let ((flux, unc), (old_flux, old_unc)) = (ball_flux(&reused), ball_flux(&old));
    assert_eq!(flux, old_flux, "the error must not change the answer");
    assert!(
        unc > old_unc,
        "{unc:.3e} leaves out stage 1 ({old_unc:.3e})"
    );

    let enough = run_coupled_at(&path, false, 200, 3);
    assert!(enough.warnings.is_empty(), "{:?}", enough.warnings);
}

/// Moving the coupling surface must not move the answer.
///
/// The two surfaces sit at r = 3 and r = 6 in the same uniform medium, so the
/// boundary flux on them differs — more of it, and harder, further out — and the
/// transport from each into the ball differs to match. The product cannot.
///
/// This is the check that catches anything scaling with the surface: its area,
/// the cosine emission law, which side the birth nudge lands on. A constant
/// factor survives it, which is what the reference test below is for.
#[test]
fn the_answer_does_not_depend_on_where_the_coupling_surface_is() {
    // 40k histories gave a ratio sd of 0.040 (12 seeds), 2.5σ inside the 10%
    // band; 160k gives 0.980 ± 0.020 (6 seeds, 2026-11-28), ~1 s more.
    const N: usize = 160_000;
    let inner = run_coupled(1.0, SURF_DET_INNER, N, 3);
    let outer = run_coupled(1.0, SURF_DET_OUTER, N, 4);
    assert!(
        inner > 0.0 && outer > 0.0,
        "a coupled run scored nothing: inner={inner:.6e}, outer={outer:.6e}"
    );
    let ratio = outer / inner;
    let (lo, hi) = srtc_rs::testsupport::record_comparison(
        "coupled flux in a 1 cm ball, coupling surface at 6 cm vs 3 cm",
        outer,
        inner,
        0.90,
        1.10,
    );
    assert!(
        lo < ratio && ratio < hi,
        "coupling at r=6 gives {outer:.6e} but at r=3 gives {inner:.6e} \
         (ratio {ratio:.4}, limits [{lo}, {hi}]); the answer must not depend on where the surface is"
    );
}

/// The two-step must reproduce the one-step calculation, absolutely.
///
/// There is no units convention between them and no fitted constant: both
/// report the volume-averaged scalar flux, so the ratio is 1. It took two
/// fixes to become 1 — the boundary flux was being read as an angular flux
/// (4pi) and stage 1's histories were diluting stage 2's per-history mean
/// (n2/(n1+n2)) — and their product, 4pi x 0.8 = 10.05, is the "convention
/// factor" of about 9.9 this test used to have to tolerate.
#[test]
fn coupled_transport_reproduces_the_direct_adjoint_answer() {
    // At 60k the r=0.8 ratio sd was 0.039 (12 seeds), 3σ inside the band. At
    // 180k (6 seeds, 2026-11-28): 0.981 ± 0.024, 0.990 ± 0.019, 0.979 ± 0.009
    // for r = 0.8 / 1.2 / 1.8. Coupled reads ~1.5% below direct on average.
    const N: usize = 180_000;
    for (i, &det_r) in [0.8_f64, 1.2, 1.8].iter().enumerate() {
        let direct = run_direct_adjoint(det_r, N, 200 + i as u64);
        let coupled = run_coupled(det_r, SURF_DET_OUTER, N, 300 + i as u64);
        assert!(
            direct > 0.0 && coupled > 0.0,
            "a run scored nothing at r={det_r}: direct={direct:.6e}, coupled={coupled:.6e}"
        );
        let ratio = coupled / direct;
        let (lo, hi) = srtc_rs::testsupport::record_comparison(
            &format!("flux in a {det_r} cm ball, coupled at 6 cm vs direct adjoint"),
            coupled,
            direct,
            0.88,
            1.12,
        );
        assert!(
            lo < ratio && ratio < hi,
            "at r={det_r} the coupled result is {coupled:.6e} against a direct adjoint \
             {direct:.6e} (ratio {ratio:.4}, limits [{lo}, {hi}]); the two-step must reproduce the one-step answer"
        );
    }
}

/// Absolute gate on stage 2, against a closed form rather than another Monte
/// Carlo estimator.
///
/// A sphere of radius R illuminated inward with a Lambertian (cosine) current I
/// produces a **uniform isotropic** interior field. By the mean-chord theorem
/// the total track length inside is `I·4V/A`, so the volume-averaged flux is
/// `4I/A = I/(pi R^2)` — everywhere inside, independent of where you measure it.
///
/// This pins everything stage 2 does: the surface area, the cosine emission law,
/// the per-history weight, the black boundary, and the track-length tally. It is
/// the check that catches a constant factor, which is how the normalization was
/// once wrong by the forward history count while every internal-consistency
/// comparison still passed.
#[test]
fn stage_two_reproduces_the_analytic_vacuum_flux() {
    const R: f64 = 6.0;
    const A_BALL: f64 = 2.0;
    const CURRENT: f64 = 137.0; // arbitrary and not 1, so a stray factor shows
    const N: usize = 200_000;

    // Vacuum everywhere inside R: material 0 so nothing interacts and the only
    // physics left is geometry.
    let surfaces = vec![
        Surface::Pz(f64::INFINITY),
        Surface::So(A_BALL), // 1
        Surface::So(R),      // 2 coupling surface
        Surface::So(R + 1.0),
    ];
    let regions = vec![
        region(0, "ball", 0, neg(1), false),
        region(1, "cavity", 0, both(pos(1), neg(2)), false),
        region(2, "outside", 0, both(pos(2), neg(3)), false),
        region(3, "world", 0, pos(3), true),
    ];
    let geom = Geometry::new(surfaces, regions, Vec::new());

    let mut bank = DetectorBank::new();
    bank.surface_detectors
        .push(SurfaceDetector::new(SURF_DET_INNER, "s", 2, 1));
    let mut vol = VolumetricDetector::new(VOL_DET, "ball", 0, 1);
    vol.region_volume = 4.0 / 3.0 * std::f64::consts::PI * A_BALL.powi(3);
    vol.region_mass = vol.region_volume;
    bank.volumetric_detectors.push(vol);

    // A Lambertian boundary source written straight to disk, so the run reuses
    // it and stage 1 never happens — this test is about stage 2 alone.
    let n_bins = srtc_rs::mc3d::detector::N_ANGLE_BINS;
    let mut spectrum = vec![vec![0.0; 1]; n_bins];
    for (a, row) in spectrum.iter_mut().enumerate() {
        let lo = a as f64 / n_bins as f64;
        let hi = (a + 1) as f64 / n_bins as f64;
        // Cosine law: the current in a polar band is proportional to mu^2's span.
        row[0] = hi * hi - lo * lo;
    }
    let norm: f64 = spectrum.iter().flatten().sum();
    for row in &mut spectrum {
        for v in row.iter_mut() {
            *v /= norm;
        }
    }
    let src = SurfaceSource {
        surface_id: 2,
        energy_groups: 1,
        angle_bins: n_bins,
        spectrum,
        total_weight: CURRENT,
        particle_type: ParticleType::Photon,
        emit_inward: true,
        stats: None,
    };
    let tmp = tempfile::tempdir().expect("tempdir");
    let path = tmp.path().join("boundary.h5");
    src.write_hdf5(&path).expect("write boundary source");

    let cfg = coupling_config(
        WorkflowMode::SurfaceCoupled {
            surface_detector_id: SURF_DET_INNER,
            volume_detector_id: VOL_DET,
            surface_source_path: path,
            forward_per_adjoint: 1,
            reuse_surface_source: true,
        },
        N,
    );
    let xs: Box<dyn CrossSections> = Box::new(AnalyticXs::single_group(0.0, 0.0));
    let mut runner = srtc_rs::mc3d::workflow::WorkflowRunner::new(cfg, geom, xs, None, bank);
    let mut rng = ChaCha8Rng::seed_from_u64(77);
    let res = runner.run(&mut rng);
    let got = res
        .detector_results
        .iter()
        .find(|d| d.detector_id == VOL_DET)
        .map(|d| d.flux_total)
        .unwrap_or(0.0);

    let expected = CURRENT / (std::f64::consts::PI * R * R);
    let ratio = got / expected;
    let (lo, hi) = srtc_rs::testsupport::record_comparison(
        "forward leg in vacuum vs I/(pi R^2)",
        got,
        expected,
        0.97,
        1.03,
    );
    assert!(
        lo < ratio && ratio < hi,
        "stage 2 gives {got:.6e} where a Lambertian sphere of radius {R} carrying \
         current {CURRENT} must give I/(pi R^2) = {expected:.6e} (ratio {ratio:.4}, \
         limits [{lo}, {hi}])"
    );
}

/// Absolute gate on stage 1: in a vacuum, the boundary flux collected on a
/// surface must be the environment itself.
///
/// With nothing between the coupling surface and the source region, every
/// adjoint history reaches the environment unattenuated, so the inward current
/// across the surface is fixed by geometry alone: for an isotropic scalar flux
/// `J`, a surface of area `A` carries `A·J/4`. The factor of 4 is the standard
/// scalar-flux-to-one-way-current conversion, and it is the whole content of the
/// test — it is what distinguishes an angular flux from a scalar one, and
/// getting it wrong scales every coupled answer by 4pi with nothing else
/// looking amiss.
///
/// This is the check the ratio-based tests structurally cannot make. Invariance
/// compares two placements of the surface and cancels any constant; the
/// coupled-vs-direct test compares two estimators and cancels their shared
/// convention. Only a known environment pins the absolute scale, and hand-
/// checking the example against its own source spectrum is what turned this up.
#[test]
fn stage_one_in_vacuum_recovers_the_environment() {
    const R: f64 = 4.0;
    const J: f64 = 31.0; // arbitrary, not 1
    const N: usize = 120_000;

    // Vacuum throughout, with a gap between the coupling surface and the source
    // void. The gap is not cosmetic: `adjoint_score_at_source` fires on ENTRY
    // into the source region, so a birth nudged straight into it never scores
    // and the whole collection comes back empty.
    let surfaces = vec![
        Surface::Pz(f64::INFINITY),
        Surface::So(1.0),  // 1 scoring ball
        Surface::So(R),    // 2 coupling surface
        Surface::So(10.0), // 3 gap outer
        Surface::So(30.0), // 4 source outer
    ];
    let regions = vec![
        region(0, "ball", 0, neg(1), false),
        region(1, "cavity", 0, both(pos(1), neg(2)), false),
        region(2, "gap", 0, both(pos(2), neg(3)), false),
        region(3, "source", 0, both(pos(3), neg(4)), false),
        region(4, "world", 0, pos(4), true),
    ];
    let geom = Geometry::new(surfaces, regions, Vec::new());

    let mut bank = DetectorBank::new();
    bank.surface_detectors
        .push(SurfaceDetector::new(SURF_DET_INNER, "s", 2, 1));
    let mut vol = VolumetricDetector::new(VOL_DET, "ball", 0, 1);
    vol.region_volume = 4.0 / 3.0 * std::f64::consts::PI;
    vol.region_mass = vol.region_volume;
    bank.volumetric_detectors.push(vol);

    let tmp = tempfile::tempdir().expect("tempdir");
    let path = tmp.path().join("boundary.h5");
    let cfg = coupling_config(
        WorkflowMode::SurfaceCoupled {
            surface_detector_id: SURF_DET_INNER,
            volume_detector_id: VOL_DET,
            surface_source_path: path.clone(),
            forward_per_adjoint: 1,
            reuse_surface_source: false,
        },
        N,
    );
    let xs: Box<dyn CrossSections> = Box::new(AnalyticXs::single_group(0.0, 0.0));
    let mut runner = srtc_rs::mc3d::workflow::WorkflowRunner::new(cfg, geom, xs, None, bank);
    runner.source_spectrum = Some(SourceSpectrum::uniform_single_group(J, 1.0, Some(3)));
    let mut rng = ChaCha8Rng::seed_from_u64(99);
    let _ = runner.run(&mut rng);

    let collected = SurfaceSource::from_hdf5(&path).expect("boundary flux was not written");
    let area = 4.0 * std::f64::consts::PI * R * R;
    let expected = area * J / 4.0;
    let ratio = collected.total_weight / expected;
    // Deterministic: in vacuum every history reaches the environment with its
    // fixed weight, so the sum is exact (1.0000000 for every seed, 2026-11-28).
    assert!(
        (ratio - 1.0).abs() < 1e-6,
        "vacuum boundary flux is {:.6e} where an isotropic environment J={J} across \
         A={area:.4} must give A·J/4 = {expected:.6e} (ratio {ratio:.4}). A ratio near \
         4pi means the angular flux and the scalar flux have been confused.",
        collected.total_weight,
    );
}

/// In a vacuum enclosed by an isotropic environment `J`, the scalar flux
/// everywhere inside is exactly `J`. Both paths report the volume-averaged
/// scalar flux, so both must return `J`.
///
/// This is the test that turned the "convention factor" from a measured number
/// into a derived one. Splitting it per stage — stage 1's collected current
/// against `A*J/4`, then the composed answer against `J` — is what showed the
/// two were individually exact and only their composition was wrong.
#[test]
fn both_paths_recover_the_vacuum_environment() {
    const R: f64 = 4.0;
    const J: f64 = 31.0;
    const N: usize = 120_000;

    let surfaces = vec![
        Surface::Pz(f64::INFINITY),
        Surface::So(1.0),
        Surface::So(R),
        Surface::So(10.0),
        Surface::So(30.0),
    ];
    let regions = vec![
        region(0, "ball", 0, neg(1), false),
        region(1, "cavity", 0, both(pos(1), neg(2)), false),
        region(2, "gap", 0, both(pos(2), neg(3)), false),
        region(3, "source", 0, both(pos(3), neg(4)), false),
        region(4, "world", 0, pos(4), true),
    ];
    let mk = || Geometry::new(surfaces.clone(), regions.clone(), Vec::new());
    let mk_bank = || {
        let mut bank = DetectorBank::new();
        bank.surface_detectors
            .push(SurfaceDetector::new(SURF_DET_INNER, "s", 2, 1));
        let mut vol = VolumetricDetector::new(VOL_DET, "ball", 0, 1);
        vol.region_volume = 4.0 / 3.0 * std::f64::consts::PI;
        vol.region_mass = vol.region_volume;
        bank.volumetric_detectors.push(vol);
        bank
    };

    // Direct adjoint.
    let mut cfg = coupling_config(WorkflowMode::PureAdjoint, N);
    cfg.weight.adjoint_volume_detector_id = Some(VOL_DET);
    let xs: Box<dyn CrossSections> = Box::new(AnalyticXs::single_group(0.0, 0.0));
    let mut runner = srtc_rs::mc3d::workflow::WorkflowRunner::new(cfg, mk(), xs, None, mk_bank());
    runner.source_spectrum = Some(SourceSpectrum::uniform_single_group(J, 1.0, Some(3)));
    let mut rng = ChaCha8Rng::seed_from_u64(123);
    let res = runner.run(&mut rng);
    let direct = res.adjoint_spectrum.iter().sum::<f64>() / N as f64;

    // Coupled.
    let tmp = tempfile::tempdir().expect("tempdir");
    let cfg2 = coupling_config(
        WorkflowMode::SurfaceCoupled {
            surface_detector_id: SURF_DET_INNER,
            volume_detector_id: VOL_DET,
            surface_source_path: tmp.path().join("b.h5"),
            forward_per_adjoint: 2,
            reuse_surface_source: false,
        },
        N,
    );
    let xs2: Box<dyn CrossSections> = Box::new(AnalyticXs::single_group(0.0, 0.0));
    let mut runner2 =
        srtc_rs::mc3d::workflow::WorkflowRunner::new(cfg2, mk(), xs2, None, mk_bank());
    runner2.source_spectrum = Some(SourceSpectrum::uniform_single_group(J, 1.0, Some(3)));
    let mut rng2 = ChaCha8Rng::seed_from_u64(124);
    let res2 = runner2.run(&mut rng2);
    let coupled = res2
        .detector_results
        .iter()
        .find(|d| d.detector_id == VOL_DET)
        .map(|d| d.flux_total)
        .unwrap_or(0.0);

    let collected = SurfaceSource::from_hdf5(tmp.path().join("b.h5")).expect("bf");
    let area = 4.0 * std::f64::consts::PI * R * R;
    eprintln!(
        "VACUUM PROBE  stage1 I={:.6e}  expected A*J/4={:.6e}  (x{:.4});  stage2 expected I/(pi R^2)={:.6e}",
        collected.total_weight,
        area * J / 4.0,
        collected.total_weight / (area * J / 4.0),
        collected.total_weight / (std::f64::consts::PI * R * R),
    );
    // Direct adjoint and stage 1 are deterministic in vacuum (exact for every
    // seed, 2026-11-28); the coupled path has stage-2 sampling noise,
    // 0.9995 ± 0.0074 over 12 seeds, so 4% ≈ 5σ.
    assert!(
        (direct / J - 1.0).abs() < 1e-6,
        "direct adjoint reads {direct:.6e} in a vacuum environment of J={J}"
    );
    assert!(
        (collected.total_weight / (area * J / 4.0) - 1.0).abs() < 1e-6,
        "stage 1 collected {:.6e} where A*J/4 = {:.6e}",
        collected.total_weight,
        area * J / 4.0,
    );
    let (lo, hi) = srtc_rs::testsupport::record_comparison(
        "coupled flux in vacuum vs the environment",
        coupled,
        J,
        0.96,
        1.04,
    );
    assert!(
        lo < coupled / J && coupled / J < hi,
        "coupled reads {coupled:.6e} in a vacuum environment of J={J} (x{:.4}, limits \
         [{lo}, {hi}]); \
         a ratio near n2/(n1+n2) means stage 1's histories are diluting stage 2's mean, \
         and one near 4pi means an angular flux has been read as a scalar one",
        coupled / J,
    );
}

/// Stage 2 against the analytic uniform interior field across a range of
/// scoring-ball sizes.
///
/// A small ball deep inside a large surface is reachable only from a narrow cone
/// of directions — at a/R = 1/8 only mu > 0.992 — so this is where an angular
/// discretization would show. It does not: emission samples the polar cosine
/// within its bin rather than at the midpoint, which makes the emitted
/// distribution exactly Lambertian however coarse the bins are.
#[test]
fn stage_two_is_exact_across_scoring_ball_sizes() {
    const R: f64 = 4.0;
    const CURRENT: f64 = 137.0;
    const N: usize = 300_000;
    for &a in &[3.5_f64, 3.0, 2.0, 1.333, 1.0, 0.5] {
        let surfaces = vec![
            Surface::Pz(f64::INFINITY),
            Surface::So(a),
            Surface::So(R),
            Surface::So(R + 1.0),
        ];
        let regions = vec![
            region(0, "ball", 0, neg(1), false),
            region(1, "cavity", 0, both(pos(1), neg(2)), false),
            region(2, "outside", 0, both(pos(2), neg(3)), false),
            region(3, "world", 0, pos(3), true),
        ];
        let geom = Geometry::new(surfaces, regions, Vec::new());
        let mut bank = DetectorBank::new();
        bank.surface_detectors
            .push(SurfaceDetector::new(SURF_DET_INNER, "s", 2, 1));
        let mut vol = VolumetricDetector::new(VOL_DET, "ball", 0, 1);
        vol.region_volume = 4.0 / 3.0 * std::f64::consts::PI * a.powi(3);
        vol.region_mass = vol.region_volume;
        bank.volumetric_detectors.push(vol);

        let n_bins = srtc_rs::mc3d::detector::N_ANGLE_BINS;
        let mut spectrum = vec![vec![0.0; 1]; n_bins];
        for (i, row) in spectrum.iter_mut().enumerate() {
            let lo = i as f64 / n_bins as f64;
            let hi = (i + 1) as f64 / n_bins as f64;
            row[0] = hi * hi - lo * lo;
        }
        let norm: f64 = spectrum.iter().flatten().sum();
        for row in &mut spectrum {
            for v in row.iter_mut() {
                *v /= norm;
            }
        }
        let src = SurfaceSource {
            surface_id: 2,
            energy_groups: 1,
            angle_bins: n_bins,
            spectrum,
            total_weight: CURRENT,
            particle_type: ParticleType::Photon,
            emit_inward: true,
            stats: None,
        };
        let tmp = tempfile::tempdir().unwrap();
        let path = tmp.path().join("b.h5");
        src.write_hdf5(&path).unwrap();
        let cfg = coupling_config(
            WorkflowMode::SurfaceCoupled {
                surface_detector_id: SURF_DET_INNER,
                volume_detector_id: VOL_DET,
                surface_source_path: path,
                forward_per_adjoint: 1,
                reuse_surface_source: true,
            },
            N,
        );
        let xs: Box<dyn CrossSections> = Box::new(AnalyticXs::single_group(0.0, 0.0));
        let mut runner = srtc_rs::mc3d::workflow::WorkflowRunner::new(cfg, geom, xs, None, bank);
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        let res = runner.run(&mut rng);
        let got = res
            .detector_results
            .iter()
            .find(|d| d.detector_id == VOL_DET)
            .map(|d| d.flux_total)
            .unwrap_or(0.0);
        let expected = CURRENT / (std::f64::consts::PI * R * R);
        let ratio = got / expected;
        // Only a fraction ~(a/R)² of the histories cross the ball, so the noise
        // grows as 1/a: 12 seeds (2026-11-28) give sd 0.017 / 0.0058 / 0.0039 /
        // 0.0029 / 0.0021 / 0.0014 for a = 0.5 / 1 / 1.333 / 2 / 3 / 3.5, means
        // within 0.4% of 1. A flat 3% was 1.7σ at a = 0.5 and 20σ at a = 3.5;
        // 0.035/a is ≈4σ at every size (floor 1%).
        let tol = (0.035 / a).max(0.01);
        let (lo, hi) = srtc_rs::testsupport::record_comparison(
            &format!("forward leg in vacuum vs I/(pi R^2), {a} cm ball in a 4 cm surface"),
            got,
            expected,
            1.0 - tol,
            1.0 + tol,
        );
        assert!(
            lo < ratio && ratio < hi,
            "at ball radius {a} (a/R={:.3}, reachable only above mu={:.4}) stage 2 gives \
             {got:.6e} against the analytic {expected:.6e} (ratio {ratio:.4}, \
             limits [{lo}, {hi}])",
            a / R,
            (1.0 - (a / R) * (a / R)).max(0.0).sqrt(),
        );
    }
}

/// A coupling surface placed directly against the environment must still work.
///
/// Stage-1 histories launch OUTWARD and are nudged to the far side of the
/// surface, so when the region there IS the source region every history is born
/// inside it. The fold fires on first *entry*, which never happens for a history
/// that starts inside — so the whole boundary flux came back zero, silently.
/// With nothing between the surface and the environment the collected current is
/// the unattenuated `A*J/4`.
#[test]
fn a_coupling_surface_against_the_environment_still_collects() {
    const R: f64 = 4.0;
    const J: f64 = 17.0;
    const N: usize = 60_000;

    // No gap: region 2 (the source void) begins exactly at the coupling surface.
    let surfaces = vec![
        Surface::Pz(f64::INFINITY),
        Surface::So(1.0),
        Surface::So(R),
        Surface::So(30.0),
    ];
    let regions = vec![
        region(0, "ball", 0, neg(1), false),
        region(1, "cavity", 0, both(pos(1), neg(2)), false),
        region(2, "source", 0, both(pos(2), neg(3)), false),
        region(3, "world", 0, pos(3), true),
    ];
    let geom = Geometry::new(surfaces, regions, Vec::new());

    let mut bank = DetectorBank::new();
    bank.surface_detectors
        .push(SurfaceDetector::new(SURF_DET_INNER, "s", 2, 1));
    let mut vol = VolumetricDetector::new(VOL_DET, "ball", 0, 1);
    vol.region_volume = 4.0 / 3.0 * std::f64::consts::PI;
    vol.region_mass = vol.region_volume;
    bank.volumetric_detectors.push(vol);

    let tmp = tempfile::tempdir().expect("tempdir");
    let path = tmp.path().join("boundary.h5");
    let cfg = coupling_config(
        WorkflowMode::SurfaceCoupled {
            surface_detector_id: SURF_DET_INNER,
            volume_detector_id: VOL_DET,
            surface_source_path: path.clone(),
            forward_per_adjoint: 1,
            reuse_surface_source: false,
        },
        N,
    );
    let xs: Box<dyn CrossSections> = Box::new(AnalyticXs::single_group(0.0, 0.0));
    let mut runner = srtc_rs::mc3d::workflow::WorkflowRunner::new(cfg, geom, xs, None, bank);
    runner.source_spectrum = Some(SourceSpectrum::uniform_single_group(J, 1.0, Some(2)));
    let mut rng = ChaCha8Rng::seed_from_u64(451);
    let _ = runner.run(&mut rng);

    let collected = SurfaceSource::from_hdf5(&path).expect("boundary flux was not written");
    let area = 4.0 * std::f64::consts::PI * R * R;
    let expected = area * J / 4.0;
    let ratio = collected.total_weight / expected;
    // Deterministic in vacuum: exact for every seed (2026-11-28).
    assert!(
        (ratio - 1.0).abs() < 1e-6,
        "a surface flush against the environment collected {:.6e} where A*J/4 = {expected:.6e} \
         (ratio {ratio:.4}); zero means adjoint births inside the source region are not scoring",
        collected.total_weight,
    );
}

/// Two environments in ONE run must give the sum of the two run separately.
///
/// Coupled multigroup source vectors are indexed by the coupled group and the
/// species blocks are disjoint, so environments merge by addition. This checks
/// the merge is actually additive rather than one species overwriting the other
/// or contaminating its block — the failure mode `source_particle` used to guard
/// against, now handled by `group_of_for_particle` mapping arrivals into their
/// own block.
#[test]
fn merged_environments_sum_rather_than_interfere() {
    use srtc_rs::io::SpectrumPoint;

    // A real coupled library is needed for this: the species blocks only exist
    // in the multigroup layout, and AnalyticXs is a single group with no blocks.
    let dir = std::path::Path::new("data/processed/jendl-5");
    if !dir.join("multigroup_coupled.h5").is_file() {
        eprintln!("skipping: no multigroup library at {}", dir.display());
        return;
    }
    let mgd = srtc_rs::adjoint::MultigroupData::load(dir).expect("load multigroup");
    let m = mgd
        .material(srtc_rs::physics::MaterialKind::Al.id())
        .expect("Al multigroup data");

    let protons: Vec<SpectrumPoint> = (0..8)
        .map(|i| SpectrumPoint {
            energy_mev: 10.0 * (i + 1) as f64,
            value: 1.0e5 / (i + 1) as f64,
        })
        .collect();
    let electrons: Vec<SpectrumPoint> = (0..8)
        .map(|i| SpectrumPoint {
            energy_mev: 0.5 * (i + 1) as f64,
            value: 2.0e4 / (i + 1) as f64,
        })
        .collect();

    let p_only =
        SourceSpectrum::from_irene_fluence(m, &protons, ParticleType::Proton, Some(0), 1.0);
    let e_only =
        SourceSpectrum::from_irene_fluence(m, &electrons, ParticleType::Electron, Some(0), 1.0);

    let mut merged = p_only.clone();
    merged.add_species(m, &electrons, ParticleType::Electron, 1.0);

    let sum_p: f64 = p_only.current.iter().sum();
    let sum_e: f64 = e_only.current.iter().sum();
    let sum_m: f64 = merged.current.iter().sum();
    assert!(
        sum_p > 0.0 && sum_e > 0.0,
        "a single-species source is empty"
    );
    assert!(
        ((sum_m - (sum_p + sum_e)) / (sum_p + sum_e)).abs() < 1e-9,
        "merged source total {sum_m:.6e} is not the sum of {sum_p:.6e} + {sum_e:.6e}"
    );

    // Blocks stay disjoint: every group is exactly one species' contribution.
    for (g, v) in merged.current.iter().enumerate() {
        let expect = p_only.current[g] + e_only.current[g];
        assert!(
            (v - expect).abs() <= 1e-12 * expect.abs().max(1.0),
            "group {g}: merged {v:.6e} != {expect:.6e}; the species blocks overlap"
        );
        if p_only.current[g] > 0.0 {
            assert_eq!(e_only.current[g], 0.0, "group {g} carries BOTH species");
        }
    }

    // The single-species filter has to be off, or arrivals of the second species
    // are discarded at the fold.
    assert!(
        merged.source_particle.is_none(),
        "a merged source still names one species, so the other cannot score"
    );
    // ...but block mapping must survive, since that is what replaces the filter.
    assert!(
        merged.layout.is_some(),
        "a merged source lost its group layout; arrivals would nearest-match across blocks"
    );

    // Merging a NEGLIGIBLE environment must not move the answer. This separates
    // "the merge machinery is exact" from "the second environment contributes":
    // end to end, adding a real electron environment raises the volume flux by
    // ~13% over the sum of two separate runs, and that excess is only meaningful
    // if merging on its own is a no-op. (It is: with the electron spectrum scaled
    // by 1e-4 the coupled run reproduces the proton-only one to five figures.)
    let mut negligible = p_only.clone();
    negligible.add_species(m, &electrons, ParticleType::Electron, 1.0e-12);
    for (g, v) in negligible.current.iter().enumerate() {
        let base = p_only.current[g];
        assert!(
            (v - base).abs() <= 1.0e-6 * base.abs().max(1.0),
            "group {g}: a negligible second environment moved the source from \
             {base:.6e} to {v:.6e}"
        );
    }
}

/// The operating mode the viewer actually drives: the coupling surface IS the
/// scoring volume's own boundary, so there is one part and one selection.
///
/// Adjoint particles leave that surface for the world sphere and are folded
/// against the environment there; the flux this yields is transported forward
/// back through the same volume. Nothing about the coupling requires the surface
/// to be a separate body, and this pins that — the answer still has to be the
/// direct adjoint's.
#[test]
fn coupling_on_the_scoring_volumes_own_surface_reproduces_the_direct_answer() {
    const N: usize = 60_000;
    for (i, &det_r) in [0.8_f64, 1.5].iter().enumerate() {
        let direct = run_direct_adjoint(det_r, N, 700 + i as u64);
        let coupled = run_coupled(det_r, SURF_DET_SELF, N, 800 + i as u64);
        assert!(
            direct > 0.0 && coupled > 0.0,
            "a run scored nothing at r={det_r}: direct={direct:.6e}, coupled={coupled:.6e}"
        );
        let ratio = coupled / direct;
        let (lo, hi) = srtc_rs::testsupport::record_comparison(
            &format!("flux in a {det_r} cm ball, coupled on its own surface vs direct adjoint"),
            coupled,
            direct,
            0.88,
            1.12,
        );
        assert!(
            lo < ratio && ratio < hi,
            "coupling on the scoring volume's own surface (r={det_r}) gives {coupled:.6e} \
             against a direct adjoint {direct:.6e} (ratio {ratio:.4}, limits [{lo}, {hi}])"
        );
    }
}

/// And it must agree with coupling on a surface further out, since the choice of
/// surface is not supposed to be physics. This is the invariance test restated
/// for the configuration the GUI produces: the volume's own skin versus a shell
/// three times its radius away, same answer.
#[test]
fn the_volumes_own_surface_agrees_with_a_distant_one() {
    // 60k gave sd 0.032 (12 seeds); 120k gives 0.995 ± 0.017 (6 seeds,
    // 2026-11-28), so the 12% band is |bias| + 7σ — kept as the GUI's gate.
    const N: usize = 120_000;
    let own = run_coupled(1.0, SURF_DET_SELF, N, 900);
    let distant = run_coupled(1.0, SURF_DET_INNER, N, 901);
    assert!(
        own > 0.0 && distant > 0.0,
        "own={own:.6e}, distant={distant:.6e}"
    );
    let ratio = distant / own;
    let (lo, hi) = srtc_rs::testsupport::record_comparison(
        "coupled flux in a 1 cm ball, coupling surface at 3 cm vs its own surface",
        distant,
        own,
        0.88,
        1.12,
    );
    assert!(
        lo < ratio && ratio < hi,
        "coupling on the volume's own surface gives {own:.6e} but on r=3 gives \
         {distant:.6e} (ratio {ratio:.4}, limits [{lo}, {hi}]); where the surface sits is not physics"
    );
}

/// Diagnostic: write the volume-vs-point convergence curve as CSV, for the
/// srtc.space plot. Run explicitly:
///
/// ```text
/// cargo test --release --features geometry_3d --test adjoint_surface_coupling \
///     -- --ignored diag_volume_point_convergence_curve
/// ```
///
/// The point value does not depend on the detector radius — the ball is the same
/// material as the shield around it — so it is one number, and the volume value
/// has to walk onto it. That is the whole content of the curve: what changes with
/// radius is only which volume the tally averages over, never the transport.
#[test]
#[ignore = "diagnostic: writes the convergence CSV for the site plot"]
fn diag_volume_point_convergence_curve() {
    const N: usize = 400_000;
    let out = std::env::var("SRTC_CONVERGENCE_CSV")
        .unwrap_or_else(|_| "tests/comparisons/adjoint_convergence/convergence.csv".into());
    if let Some(parent) = std::path::Path::new(&out).parent() {
        std::fs::create_dir_all(parent).expect("create output dir");
    }

    let point_geom = shielded_detector(1.0);
    let (point, point_sem) = adjoint_mean_sem(
        &point_geom,
        &AdjointSource::AtPointDetector {
            detector_id: 1,
            position: DVec3::ZERO,
        },
        N,
        1,
    );

    let mut rows = String::from("radius_cm,point,point_sem,volume,volume_sem,ratio,ratio_sem\n");
    let radii = [4.0_f64, 3.0, 2.0, 1.5, 1.0, 0.7, 0.5, 0.35, 0.25];
    for (i, &r) in radii.iter().enumerate() {
        let geom = shielded_detector(r);
        let (vol, vol_sem) = adjoint_mean_sem(
            &geom,
            &AdjointSource::AtVolumetricDetector {
                detector_id: 2,
                region_id: 0,
            },
            N,
            1000 + i as u64,
        );
        let ratio = vol / point;
        // Independent runs, so the relative errors add in quadrature.
        let ratio_sem = ratio * ((vol_sem / vol).powi(2) + (point_sem / point).powi(2)).sqrt();
        rows.push_str(&format!(
            "{r},{point:.6e},{point_sem:.6e},{vol:.6e},{vol_sem:.6e},{ratio:.6},{ratio_sem:.6}\n"
        ));
        eprintln!(
            "r={r:.2} cm  volume={vol:.4e} +/- {:.2}%   ratio={ratio:.4} +/- {:.4}",
            100.0 * vol_sem / vol,
            ratio_sem
        );
    }
    std::fs::write(&out, rows).expect("write convergence CSV");
    eprintln!(
        "point detector = {point:.4e} +/- {:.2}%  ->  {out}",
        100.0 * point_sem / point
    );
}
