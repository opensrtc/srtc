//! Analytic normalization gates for the 3D forward F4 (cell flux) tally.
//!
//! These run in a **void** so there is no physics to hide behind: the track
//! length through the scoring cell is exact geometry, and the F4 estimator
//! `Σ w·ℓ / V` must reproduce a closed-form answer per source particle.
//!
//! They exist because `VolumetricDetector::region_volume` defaulted to `1.0`
//! and the CLI never set it, so every `srtc mc3d` run reported raw sums (cm,
//! MeV) while looking exactly like a flux and a dose. A wrong normalization is
//! invisible in a lone number — only a closed form catches it. Nothing here
//! needs the physics libraries.

#![cfg(feature = "geometry_3d")]

use geometry::DVec3;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;

use srtc_rs::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
use srtc_rs::mc3d::detector::{DetectorBank, VolumetricDetector};
use srtc_rs::mc3d::forward_source::{IsotropicPointSource, PencilBeamSource};
use srtc_rs::mc3d::mesh_tally::{MeshScore, MeshTally, MeshTallySpec};
use srtc_rs::mc3d::mgxs::AnalyticXs;
use srtc_rs::mc3d::workflow::WorkflowRunner;
use srtc_rs::mc3d::{ParticleType, TransportMode};

const R: f64 = 10.0;
const HISTORIES: usize = 40_000;
const VOLUME_SAMPLES: usize = 200_000;

/// A void ball of radius `R` inside a bigger void, region 0 = the ball.
fn void_ball() -> geometry::Geometry {
    geometry::parse_geometry(&format!(
        "10 0 -1 imp=1.0\n20 0 1 -9 imp=1.0\n30 0 9 imp=0.0\nc\n1 so {R}\n9 so 60.0\n"
    ))
    .expect("parse void ball")
}

fn config(n_histories: usize) -> TransportConfig {
    TransportConfig {
        mesh_tallies: Vec::new(),
        charging: Default::default(),
        displacement_damage: Default::default(),
        mode: TransportMode::Forward,
        workflow: WorkflowMode::PureForward,
        weight: WeightConfig::default(),
        n_histories,
        output_path: "unused.h5".into(),
        geometry_path: "unused.mcnp".into(),
        xs_path: "unused".into(),
        source_path: "unused".into(),
        track_output: None,
        seed: None,
        forward_source: None,
        source_sampling: srtc_rs::io::HistorySamplingMode::Population,
    }
}

/// Build a runner whose only detector is the ball, normalized by its real
/// Monte-Carlo volume — the same call `run_mc3d_command` makes.
fn runner_with_ball_detector() -> (WorkflowRunner, f64) {
    let geometry = void_ball();
    let xs = AnalyticXs::single_group(0.0, 0.0);
    let n_groups = 1;

    let mut det = VolumetricDetector::new(1, "ball".to_string(), 0, n_groups);
    let v = geometry
        .region_volume(0, VOLUME_SAMPLES)
        .expect("region 0 is bounded");
    det.region_volume = v.volume_cm3;
    det.region_mass = v.volume_cm3; // density is irrelevant to the flux gate
    det.region_volume_rel_err = v.rel_err;
    let volume = v.volume_cm3;

    let mut bank = DetectorBank::new();
    bank.volumetric_detectors.push(det);

    let runner = WorkflowRunner::new(config(HISTORIES), geometry, Box::new(xs), None, bank);
    (runner, volume)
}

fn total_flux(runner: &WorkflowRunner) -> f64 {
    runner
        .detectors
        .volumetric_detectors
        .iter()
        .map(|d| d.flux.iter().sum::<f64>())
        .sum::<f64>()
        / HISTORIES as f64
}

/// The MC volume itself must match the analytic ball before any tally built on
/// it can be trusted.
#[test]
fn region_volume_matches_the_analytic_ball() {
    let exact = 4.0 / 3.0 * std::f64::consts::PI * R * R * R;
    let v = void_ball()
        .region_volume(0, VOLUME_SAMPLES)
        .expect("bounded");
    let rel = (v.volume_cm3 - exact).abs() / exact;
    assert!(
        rel < 0.005,
        "volume {} vs {exact} (rel {rel})",
        v.volume_cm3
    );
}

/// Isotropic point source at the centre of a void ball: every primary flies a
/// chord of exactly `R`, so the cell flux is `R/V = 3/(4πR²)` per source.
#[test]
fn isotropic_point_source_flux_matches_three_over_four_pi_r_squared() {
    let (mut runner, volume) = runner_with_ball_detector();
    runner.forward_isotropic_point = Some(IsotropicPointSource::new(
        DVec3::ZERO,
        100.0,
        1.0,
        ParticleType::Rustino,
    ));
    runner.particle_type = ParticleType::Rustino;

    let mut rng = ChaCha8Rng::seed_from_u64(1);
    runner.run(&mut rng);

    let flux = total_flux(&runner);
    let exact = R / volume;
    let analytic = 3.0 / (4.0 * std::f64::consts::PI * R * R);
    assert!(
        (analytic - exact).abs() / analytic < 0.01,
        "R/V and 3/(4πR²) should agree: {exact} vs {analytic}"
    );
    let rel = (flux - exact).abs() / exact;
    // Deterministic: every primary flies exactly R through a void, and `exact`
    // uses the same estimated volume as the tally, so this is round-off
    // (measured 7e-13, seed-independent, 2026-11-28). The volume estimate
    // itself is gated by `region_volume_matches_the_analytic_ball`.
    assert!(
        rel < 1e-9,
        "F4 flux {flux} vs analytic {exact} (rel {rel}). A ratio near {volume:.0} \
         means the volume divide was skipped."
    );
}

/// The rustino must be a straight ray **even where the material is opaque**.
///
/// Every other gate in this file runs in a void, so a scoring-only particle that
/// quietly picked up the surrounding block's cross sections would still pass
/// them. It did: the 3D multigroup library has no rustino block (the rustino
/// shares group indices with the hadron block), so a GUI rustino run transported
/// as a proton — it collided, spawned neutron secondaries, and tallied dose. Here
/// σ_t is large enough that a real particle would collide many times inside the
/// ball, and the answer must still be the exact chord.
#[test]
fn rustino_ignores_cross_sections_and_deposits_no_dose() {
    let geometry = void_ball();
    // Mean free path R/50: a genuinely interacting particle cannot cross.
    let xs = AnalyticXs::single_group(50.0 / R, 25.0 / R);

    let mut det = VolumetricDetector::new(1, "ball".to_string(), 0, 1);
    let v = geometry
        .region_volume(0, VOLUME_SAMPLES)
        .expect("region 0 is bounded");
    det.region_volume = v.volume_cm3;
    det.region_mass = v.volume_cm3;
    let volume = v.volume_cm3;
    let mut bank = DetectorBank::new();
    bank.volumetric_detectors.push(det);

    let mut runner = WorkflowRunner::new(config(HISTORIES), geometry, Box::new(xs), None, bank);
    runner.forward_pencil_beam = Some(PencilBeamSource::new(
        DVec3::new(0.0, 0.0, -2.0 * R),
        DVec3::Z,
        100.0,
        1.0,
        ParticleType::Rustino,
    ));
    runner.particle_type = ParticleType::Rustino;

    let mut rng = ChaCha8Rng::seed_from_u64(7);
    runner.run(&mut rng);

    let flux = total_flux(&runner);
    let exact = 2.0 * R / volume;
    let rel = (flux - exact).abs() / exact;
    assert!(
        rel < 1e-9,
        "rustino flux {flux} vs exact chord {exact} (rel {rel}) — a shortfall means          it is colliding on the hadron block's cross sections instead of streaming"
    );

    let dose: f64 = runner
        .detectors
        .volumetric_detectors
        .iter()
        .map(|d| d.dose.iter().sum::<f64>())
        .sum();
    assert_eq!(dose, 0.0, "the rustino must deposit nothing");
}

/// Pencil beam through the centre: the chord is the full diameter, so the cell
/// flux is `2R/V` per source. Independent of the isotropic case — it fixes the
/// track-length scale rather than the angular average.
#[test]
fn pencil_beam_through_centre_flux_matches_diameter_over_volume() {
    let (mut runner, volume) = runner_with_ball_detector();
    runner.forward_pencil_beam = Some(PencilBeamSource::new(
        DVec3::new(0.0, 0.0, -3.0 * R),
        DVec3::Z,
        100.0,
        1.0,
        ParticleType::Rustino,
    ));
    runner.particle_type = ParticleType::Rustino;

    let mut rng = ChaCha8Rng::seed_from_u64(7);
    runner.run(&mut rng);

    let flux = total_flux(&runner);
    let exact = 2.0 * R / volume;
    let rel = (flux - exact).abs() / exact;
    // Deterministic chord in a void: round-off only (measured 6e-12, 2026-11-28).
    assert!(
        rel < 1e-9,
        "F4 flux {flux} vs analytic 2R/V {exact} (rel {rel})"
    );
}

/// Flux is per **source particle**, so doubling the histories must not move it.
/// This is what separates a per-source tally from a per-run accumulation.
#[test]
fn flux_is_per_source_particle_not_per_run() {
    let run = |n: usize| -> f64 {
        let geometry = void_ball();
        let v = geometry.region_volume(0, VOLUME_SAMPLES).expect("bounded");
        let mut det = VolumetricDetector::new(1, "ball".to_string(), 0, 1);
        det.region_volume = v.volume_cm3;
        det.region_mass = v.volume_cm3;
        let mut bank = DetectorBank::new();
        bank.volumetric_detectors.push(det);
        let mut runner = WorkflowRunner::new(
            config(n),
            geometry,
            Box::new(AnalyticXs::single_group(0.0, 0.0)),
            None,
            bank,
        );
        runner.forward_pencil_beam = Some(PencilBeamSource::new(
            DVec3::new(0.0, 0.0, -3.0 * R),
            DVec3::Z,
            100.0,
            1.0,
            ParticleType::Rustino,
        ));
        runner.particle_type = ParticleType::Rustino;
        let mut rng = ChaCha8Rng::seed_from_u64(11);
        runner.run(&mut rng);
        runner
            .detectors
            .volumetric_detectors
            .iter()
            .map(|d| d.flux.iter().sum::<f64>())
            .sum::<f64>()
            / n as f64
    };
    let a = run(5_000);
    let b = run(10_000);
    // Deterministic pencil beam in a void: round-off only (measured 2e-13).
    assert!(
        (a - b).abs() / a < 1e-9,
        "per-source flux moved with history count: {a} vs {b}"
    );
}

/// A pencil beam through a Cartesian mesh gives a closed-form per-voxel flux:
/// each source particle lays exactly one voxel-edge `h` of track into each voxel
/// of the column it traverses, so `flux = h / h³ = 1/h²` per source.
///
/// This is the mesh analogue of the volumetric F4 gate and catches the same
/// class of bug — a missing voxel-volume divide, or a segment deposited whole
/// into one voxel instead of split across the column.
#[test]
fn mesh_pencil_beam_flux_matches_one_over_voxel_face_area() {
    let geometry = void_ball();
    let xs = AnalyticXs::single_group(0.0, 0.0);

    let h = 0.5_f64;
    let n = 8usize;
    let spec = MeshTallySpec {
        name: "m".into(),
        origin: [
            -(h * n as f64) / 2.0,
            -(h * n as f64) / 2.0,
            -(h * n as f64) / 2.0,
        ],
        size: [h * n as f64; 3],
        bins: [n, n, n],
        score: vec![MeshScore::Flux],
        particles: Vec::new(),
    };
    let mesh = MeshTally::new(&spec, &geometry, &xs).expect("mesh");

    let mut bank = DetectorBank::new();
    bank.mesh_tallies.push(mesh);

    let histories = 4_000;
    let mut runner = WorkflowRunner::new(
        config(histories),
        geometry,
        Box::new(AnalyticXs::single_group(0.0, 0.0)),
        None,
        bank,
    );
    // Aim down the centre of a voxel column so the beam does not ride a face.
    let off = h / 2.0;
    runner.forward_pencil_beam = Some(PencilBeamSource::new(
        DVec3::new(off, off, -3.0 * R),
        DVec3::Z,
        100.0,
        1.0,
        ParticleType::Rustino,
    ));
    runner.particle_type = ParticleType::Rustino;

    let mut rng = ChaCha8Rng::seed_from_u64(3);
    runner.run(&mut rng);

    let mesh = &mut runner.detectors.mesh_tallies[0];
    mesh.histories = histories as u64;
    let (flux, _) = mesh.per_source(MeshScore::Flux);

    let exact = 1.0 / (h * h);
    let peak = flux.iter().copied().fold(0.0_f64, f64::max);
    let rel = (peak - exact).abs() / exact;
    // Deterministic: exact (measured rel 0, 2026-11-28).
    assert!(
        rel < 1e-9,
        "peak mesh flux {peak} vs analytic 1/h² {exact} (rel {rel})"
    );

    // The beam occupies exactly one column, so exactly `n` voxels are lit.
    let lit = flux.iter().filter(|f| **f > 0.0).count();
    assert_eq!(
        lit, n,
        "a pencil beam should light one column of {n} voxels, lit {lit}"
    );
}

/// The parallel forward arm must hand back **every** tally, not just the
/// per-history statistics the adjoint merge carries.
///
/// A pencil beam through a void is deterministic — every history deposits the
/// same chord — so a run split over workers has to reproduce the sequential
/// tallies to rounding: the volumetric group flux, the score count, and the
/// mesh tally voxel by voxel. A merge that dropped one of them, or a worker
/// that started from a non-empty bank, shows up as a factor here rather than
/// as a statistical drift somewhere downstream.
#[test]
fn parallel_forward_reproduces_the_sequential_tallies() {
    let h = 0.5_f64;
    let n = 8usize;
    let histories = 4_001; // not a multiple of the chunk count
    let build = |jobs: usize| {
        let geometry = void_ball();
        let xs = AnalyticXs::single_group(0.0, 0.0);
        let mut det = VolumetricDetector::new(1, "ball".to_string(), 0, 1);
        let v = geometry.region_volume(0, VOLUME_SAMPLES).expect("bounded");
        det.region_volume = v.volume_cm3;
        det.region_mass = v.volume_cm3;
        let spec = MeshTallySpec {
            name: "m".into(),
            origin: [-(h * n as f64) / 2.0; 3],
            size: [h * n as f64; 3],
            bins: [n, n, n],
            score: vec![MeshScore::Flux],
            particles: Vec::new(),
        };
        let mut bank = DetectorBank::new();
        bank.mesh_tallies
            .push(MeshTally::new(&spec, &geometry, &xs).expect("mesh"));
        bank.volumetric_detectors.push(det);
        let mut runner = WorkflowRunner::new(
            config(histories),
            geometry,
            Box::new(AnalyticXs::single_group(0.0, 0.0)),
            None,
            bank,
        );
        runner.n_jobs = jobs;
        runner.forward_pencil_beam = Some(PencilBeamSource::new(
            DVec3::new(h / 2.0, h / 2.0, -3.0 * R),
            DVec3::Z,
            100.0,
            1.0,
            ParticleType::Rustino,
        ));
        runner.particle_type = ParticleType::Rustino;
        let mut rng = ChaCha8Rng::seed_from_u64(11);
        runner.run(&mut rng);
        runner
    };
    let seq = build(1);
    let par = build(6);

    let close = |a: f64, b: f64| (a - b).abs() <= 1.0e-9 * a.abs().max(b.abs());
    let (ds, dp) = (
        &seq.detectors.volumetric_detectors[0],
        &par.detectors.volumetric_detectors[0],
    );
    let (fs, fp): (f64, f64) = (ds.flux.iter().sum(), dp.flux.iter().sum());
    assert!(fs > 0.0, "sequential run scored nothing");
    assert!(
        close(fs, fp),
        "volumetric flux: sequential {fs} vs parallel {fp}"
    );
    assert_eq!(ds.n_scores, dp.n_scores, "score count");
    let (qs, qp): (f64, f64) = (ds.flux_sq.iter().sum(), dp.flux_sq.iter().sum());
    assert!(close(qs, qp), "flux²: sequential {qs} vs parallel {qp}");

    let (ms, mp) = (
        &seq.detectors.mesh_tallies[0],
        &par.detectors.mesh_tallies[0],
    );
    assert!(ms.flux.iter().any(|f| *f > 0.0), "mesh scored nothing");
    for (i, (a, b)) in ms.flux.iter().zip(&mp.flux).enumerate() {
        assert!(
            close(*a, *b),
            "mesh voxel {i}: sequential {a} vs parallel {b}"
        );
    }
}
