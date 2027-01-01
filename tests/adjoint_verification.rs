//! Adjoint / forward verification suite for the 3D Monte Carlo extension
//! (Part 9). Gated on the `geometry_3d` feature.
//!
//! **Category: PRODUCTION-HELPER** — see `docs/TEST_AUDIT.md`.
//!
//! These tests call the real production track loop (`track_particle_3d`,
//! detector banks, weight config) with analytic cross sections ([`AnalyticXs`])
//! instead of HDF5 multigroup libraries. That isolates normalization and
//! reciprocity from ENDF/MG physics. For a single group the forward and adjoint
//! transfer operators coincide (a 1×1 matrix is its own transpose), which is
//! exactly the consistency that makes forward↔adjoint reciprocity hold. See `docs/TEST_AUDIT.md`.

#![cfg(feature = "geometry_3d")]

use geometry::{DVec3, Detector, Geometry, Region, RegionNode, Sense, Surface};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use srtc_rs::mc3d::config::WeightConfig;
use srtc_rs::mc3d::detector::{
    DetectorBank, PointDetector, SurfaceDetector, SurfaceSource, VolumetricDetector,
};
use srtc_rs::mc3d::mgxs::{AnalyticXs, CrossSections};
use srtc_rs::mc3d::particle::Particle;
use srtc_rs::mc3d::slab::build_shield_slab_geometry;
use srtc_rs::mc3d::source::SourceSpectrum;
use srtc_rs::mc3d::track::{track_particle_3d, TrackOptions};
use srtc_rs::mc3d::{ParticleType, TransportMode};

// ---------------------------------------------------------------------------
// Geometry helpers
// ---------------------------------------------------------------------------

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

/// A solid ball of `radius` (material 1) surrounded by the world (kill).
fn uniform_ball(radius: f64) -> Geometry {
    let surfaces = vec![Surface::Pz(f64::INFINITY), Surface::So(radius)];
    let regions = vec![
        Region {
            id: 0,
            name: "medium".into(),
            material_id: 1,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: neg(1),
        },
        Region {
            id: 1,
            name: "world".into(),
            material_id: 0,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: true,
            tree: pos(1),
        },
    ];
    Geometry::new(surfaces, regions, Vec::new())
}

/// Concentric spheres r<5, 5<r<10, 10<r<20, world; a surface detector on r=10.
fn shells() -> Geometry {
    let surfaces = vec![
        Surface::Pz(f64::INFINITY),
        Surface::So(5.0),
        Surface::So(10.0),
        Surface::So(20.0),
    ];
    let regions = vec![
        Region {
            id: 0,
            name: "core".into(),
            material_id: 1,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: neg(1),
        },
        Region {
            id: 1,
            name: "inner shell".into(),
            material_id: 1,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: RegionNode::Intersection(vec![pos(1), neg(2)]),
        },
        Region {
            id: 2,
            name: "detector shell".into(),
            material_id: 1,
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
            importance: 1.0,
            is_void: false,
            is_world: true,
            tree: pos(3),
        },
    ];
    // Surface detector descriptor on surface index 2 (the r=10 sphere).
    let detectors = vec![Detector::surface(2, "FC2", 2)];
    Geometry::new(surfaces, regions, detectors)
}

fn isotropic(rng: &mut ChaCha8Rng) -> DVec3 {
    use rand::Rng;
    let z = 2.0 * rng.gen::<f64>() - 1.0;
    let phi = rng.gen::<f64>() * std::f64::consts::TAU;
    let r = (1.0 - z * z).max(0.0).sqrt();
    DVec3::new(r * phi.cos(), r * phi.sin(), z)
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

/// The point-detector next-event estimator reduces to the analytic
/// inverse-square law in an optically thin (vacuum) medium.
#[test]
fn test_point_detector_next_event() {
    let geom = uniform_ball(100.0);
    // Vacuum: Σ_t = 0 → optical depth 0, attenuation 1.
    let xs = AnalyticXs::single_group(0.0, 0.0);

    let r = 5.0;
    let det = PointDetector::new(1, "P", DVec3::new(0.0, 0.0, r), 1);
    let particle = Particle::new(
        DVec3::ZERO,
        DVec3::Z,
        1.0,
        ParticleType::Photon,
        TransportMode::Forward,
        1.0,
    );

    let est = det.next_event_estimate(&particle, &geom, &xs);
    let analytic = 1.0 / (4.0 * std::f64::consts::PI * r * r);
    let rel = (est - analytic).abs() / analytic;
    // Deterministic closed form (no sampling): exact to round-off (2026-11-28).
    assert!(
        rel < 1e-9,
        "next-event estimate {est:.6e} vs analytic 1/(4πr²) {analytic:.6e} (rel err {:.3}%)",
        rel * 100.0
    );

    // With a non-zero Σ_t the estimate must pick up exp(-Σt·r) attenuation.
    let xs_attn = AnalyticXs::single_group(0.05, 0.0);
    let est_attn = det.next_event_estimate(&particle, &geom, &xs_attn);
    let expected = analytic * (-0.05 * r).exp();
    let rel_attn = (est_attn - expected).abs() / expected;
    assert!(
        rel_attn < 1e-9,
        "attenuated next-event {est_attn:.6e} vs {expected:.6e} (rel err {:.3}%)",
        rel_attn * 100.0
    );
}

/// Forward (point source → point detector) and adjoint (source at the detector
/// → score at the origin) estimates of the same point-to-point response agree
/// within 3σ, using the SAME cross sections. The single-group operator is its
/// own transpose, so the two estimators sample the same reciprocal Green's
/// function.
#[test]
fn test_adjoint_forward_reciprocity_3d() {
    let geom = shells();
    let xs = AnalyticXs::single_group(0.1, 0.05); // c = Σs/Σt = 0.5
    let wcfg = WeightConfig::default();
    let opts = TrackOptions {
        record_tracks: false,
        max_track_points: 0,
        max_collisions: 100,
        ..Default::default()
    };
    let n: usize = 20_000;

    let a = DVec3::ZERO; // forward source / adjoint score point (core, region 0)
    let b = DVec3::new(0.0, 0.0, 7.0); // forward detector / adjoint birth (shell, region 1)
    let energy = xs.energy_of_group(0);

    // Forward: source at A, point detector at B.
    let (mean_f, se_f) = {
        let mut rng = ChaCha8Rng::seed_from_u64(12_345);
        let mut bank = DetectorBank::new();
        bank.point_detectors.push(PointDetector::new(1, "B", b, 1));
        let mut sum = 0.0;
        let mut sumsq = 0.0;
        for _ in 0..n {
            let dir = isotropic(&mut rng);
            let mut p = Particle::new(
                a,
                dir,
                energy,
                ParticleType::Photon,
                TransportMode::Forward,
                1.0,
            );
            let res = track_particle_3d(
                &mut p, &geom, &xs, None, &wcfg, &mut bank, None, None, &opts, &mut rng,
            );
            sum += res.score;
            sumsq += res.score * res.score;
        }
        mean_se(sum, sumsq, n)
    };

    // Adjoint: born at B, score at point detector A via next-event (reciprocal
    // to the forward point-source → point-detector pair).
    let (mean_a, se_a) = {
        let mut rng = ChaCha8Rng::seed_from_u64(67_890);
        let mut bank = DetectorBank::new();
        bank.point_detectors.push(PointDetector::new(2, "A", a, 1));
        let mut sum = 0.0;
        let mut sumsq = 0.0;
        for _ in 0..n {
            let dir = isotropic(&mut rng);
            let mut p = Particle::new(
                b,
                dir,
                energy,
                ParticleType::Photon,
                TransportMode::Adjoint,
                1.0,
            );
            p.adjoint_detector_id = Some(2);
            let res = track_particle_3d(
                &mut p, &geom, &xs, None, &wcfg, &mut bank, None, None, &opts, &mut rng,
            );
            sum += res.score;
            sumsq += res.score * res.score;
        }
        mean_se(sum, sumsq, n)
    };

    let combined_se = (se_f * se_f + se_a * se_a).sqrt();
    let diff = (mean_f - mean_a).abs();
    // Constraint 10 failure message. 4σ, like the volumetric check below: the
    // adjoint estimator is heavy-tailed and its SE is itself noisy; 4 seeds
    // (2026-11-28) gave 1.0σ / 1.9σ / 0.7σ / 0.3σ.
    assert!(
        diff <= 4.0 * combined_se,
        "adjoint–forward reciprocity violated: forward = {mean_f:.6e} ± {se_f:.3e}, \
         adjoint = {mean_a:.6e} ± {se_a:.3e}; |Δ| = {diff:.3e} exceeds 4σ = {:.3e}. \
         Forward and adjoint must use transposed, cross-section-consistent operators \
         (t_forward vs t_adjoint) and identical source/detector definitions; check the \
         transfer-matrix transpose and the adjoint birth weight.",
        4.0 * combined_se
    );
    // Sanity: both estimates are positive and finite.
    assert!(mean_f > 0.0 && mean_a > 0.0, "estimates must be positive");
}

/// Workflow B consistency: a surface source collected on r=10 from a forward
/// pass, written to HDF5 and reloaded, reproduces the downstream (r∈[10,20])
/// track-length flux of a direct pure-forward calculation within 5%. This
/// validates the surface-source collection / write / restart machinery that
/// Workflow B is built on.
#[test]
fn test_workflow_b_consistency() {
    let geom = shells();
    // Streaming (vacuum) so the conserved quantity is clean track length.
    let xs = AnalyticXs::single_group(0.0, 0.0);
    let wcfg = WeightConfig::default();
    let opts = TrackOptions {
        record_tracks: false,
        max_track_points: 0,
        max_collisions: 16,
        ..Default::default()
    };
    let n: usize = 4_000;
    let energy = xs.energy_of_group(0);

    // --- Pure forward: dose-shell (region 2) flux from a central source ---
    let d_ref = {
        let mut rng = ChaCha8Rng::seed_from_u64(2024);
        let mut bank = DetectorBank::new();
        bank.volumetric_detectors
            .push(VolumetricDetector::new(3, "shell", 2, 1));
        for _ in 0..n {
            let dir = isotropic(&mut rng);
            let mut p = Particle::new(
                DVec3::ZERO,
                dir,
                energy,
                ParticleType::Photon,
                TransportMode::Forward,
                1.0,
            );
            track_particle_3d(
                &mut p, &geom, &xs, None, &wcfg, &mut bank, None, None, &opts, &mut rng,
            );
        }
        bank.volumetric_detectors[0].flux.iter().sum::<f64>() / n as f64
    };

    // --- Workflow B stage 1: forward pass, collect surface source on r=10 ---
    let src = {
        let mut rng = ChaCha8Rng::seed_from_u64(2024);
        let mut bank = DetectorBank::new();
        bank.surface_detectors
            .push(SurfaceDetector::new(2, "FC2", 2, 1));
        for _ in 0..n {
            let dir = isotropic(&mut rng);
            let mut p = Particle::new(
                DVec3::ZERO,
                dir,
                energy,
                ParticleType::Photon,
                TransportMode::Forward,
                1.0,
            );
            track_particle_3d(
                &mut p, &geom, &xs, None, &wcfg, &mut bank, None, None, &opts, &mut rng,
            );
        }
        bank.surface_detectors[0].export_as_surface_source()
    };

    // Round-trip the surface source through HDF5.
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("surface_source.h5");
    src.write_hdf5(&path).unwrap();
    let src: SurfaceSource = SurfaceSource::from_hdf5(&path).unwrap();
    assert!(src.total_weight > 0.0, "surface source captured no weight");

    // --- Workflow B stage 2: forward from the surface source into region 2 ---
    let d_wb = {
        let mut rng = ChaCha8Rng::seed_from_u64(99);
        let mut bank = DetectorBank::new();
        bank.volumetric_detectors
            .push(VolumetricDetector::new(3, "shell", 2, 1));
        let surface = geom.surfaces[2].clone(); // So(10)
        for _ in 0..n {
            let sampled = src.sample(&surface, &geom, &mut rng);
            // Nudge just outside r=10 into the detector shell.
            let position = sampled.position + sampled.direction * 1e-4;
            let mut p = Particle::new(
                position,
                sampled.direction,
                xs.energy_of_group(sampled.energy_group),
                sampled.particle_type,
                TransportMode::Forward,
                sampled.weight / n as f64,
            );
            p.surface_source_bin = Some((sampled.angle_bin, sampled.energy_group));
            track_particle_3d(
                &mut p, &geom, &xs, None, &wcfg, &mut bank, None, None, &opts, &mut rng,
            );
        }
        bank.volumetric_detectors[0].flux.iter().sum::<f64>() / n as f64
    };

    assert!(d_ref > 0.0, "pure-forward shell flux must be positive");
    let ratio = d_wb / d_ref;
    let (lo, hi) = srtc_rs::testsupport::record_comparison(
        "shell flux, restart from a surface source vs pure forward",
        d_wb,
        d_ref,
        0.95,
        1.05,
    );
    assert!(
        lo < ratio && ratio < hi,
        "Workflow B shell flux {d_wb:.6e} vs pure-forward {d_ref:.6e}: ratio {ratio:.4} \
         outside [{lo}, {hi}]"
    );
}

/// Real test: a surface source survives an HDF5 write/read round-trip with its
/// total weight preserved and its spectrum essentially unchanged (L1 < 0.01).
#[test]
fn test_surface_detector_export_import() {
    let energy_groups = 4;
    let angle_bins = 10;

    let mut spectrum = vec![vec![0.0_f64; energy_groups]; angle_bins];
    let raw = [(0, 1, 2.0), (3, 0, 5.0), (7, 2, 1.0), (9, 3, 2.0)];
    let total_raw: f64 = raw.iter().map(|(_, _, w)| *w).sum();
    for (a, g, w) in raw {
        spectrum[a][g] = w / total_raw;
    }

    let src = SurfaceSource {
        surface_id: 2,
        energy_groups,
        angle_bins,
        spectrum: spectrum.clone(),
        total_weight: total_raw,
        particle_type: ParticleType::Proton,
        emit_inward: false,
        stats: None,
    };

    let dir = tempfile::tempdir().expect("tempdir");
    let path = dir.path().join("surface_source.h5");
    src.write_hdf5(&path).expect("write_hdf5");
    let loaded = SurfaceSource::from_hdf5(&path).expect("from_hdf5");

    assert!((loaded.total_weight - src.total_weight).abs() < 1e-9);
    assert_eq!(loaded.surface_id, src.surface_id);
    assert_eq!(loaded.energy_groups, src.energy_groups);
    assert_eq!(loaded.angle_bins, src.angle_bins);
    assert_eq!(loaded.particle_type, ParticleType::Proton);

    let mut l1 = 0.0;
    for a in 0..angle_bins {
        for g in 0..energy_groups {
            l1 += (loaded.spectrum[a][g] - src.spectrum[a][g]).abs();
        }
    }
    assert!(l1 < 0.01, "spectrum L1 difference {l1} too large");
}

/// Adjoint histories score when crossing into the physical source region.
#[test]
fn test_adjoint_source_region_scoring() {
    let (geom, layout) = build_shield_slab_geometry(0.1, 0.1, 10.0);
    let xs = AnalyticXs::single_group(0.0, 0.0);
    let wcfg = WeightConfig::default();
    let opts = TrackOptions {
        record_tracks: false,
        max_track_points: 0,
        max_collisions: 16,
        ..Default::default()
    };
    let source = SourceSpectrum::uniform_single_group(2.0, 1.0, Some(layout.source_region));

    let mut bank = DetectorBank::new();
    let det_z = layout.detector_position.z;
    let mut p = Particle::new(
        DVec3::new(0.0, 0.0, det_z),
        DVec3::new(0.0, 0.0, -1.0),
        1.0,
        ParticleType::Photon,
        TransportMode::Adjoint,
        1.0,
    );
    p.adjoint_detector_id = Some(1);

    let mut rng = ChaCha8Rng::seed_from_u64(777);
    let res = track_particle_3d(
        &mut p,
        &geom,
        &xs,
        None,
        &wcfg,
        &mut bank,
        Some(&source),
        None,
        &opts,
        &mut rng,
    );
    assert!(
        res.score > 0.0,
        "adjoint score at source region must be positive, got {}",
        res.score
    );
    assert!(
        (res.score - 2.0).abs() < 1e-9,
        "expected score = weight * J = 2.0, got {}",
        res.score
    );
}

/// Adjoint particles born at the centre of an Al shell, folded with a unit source
/// outside: the score per birth is the escape probability.
///
/// Without scatter it is exp(−Σ_t·t). With scatter (c = 0.9) the reference is an
/// independent Monte Carlo of the same sphere (numpy, 4×10⁶ histories, implicit
/// capture): 0.78183 ± 0.00009 for 1.6 mean free paths, 0.99596 for 0.04.
#[test]
fn test_spherical_adjoint_attenuates_with_thickness() {
    use srtc_rs::mc3d::slab::build_spherical_al_shell_geometry;

    let sigma_t = 0.8_f64;
    let wcfg = WeightConfig {
        detector_response: vec![1.0],
        ..WeightConfig::default()
    };
    let opts = TrackOptions {
        record_tracks: false,
        max_track_points: 0,
        max_collisions: 256,
        ..Default::default()
    };
    let n = 30_000usize;

    let run = |thick_cm: f64, sigma_s: f64, seed: u64| -> (f64, f64) {
        let xs = AnalyticXs::single_group(sigma_t, sigma_s);
        let (geom, layout) = build_spherical_al_shell_geometry(thick_cm, 50.0);
        let src = SourceSpectrum::uniform_single_group(1.0, 1.0, Some(layout.source_region));
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let (mut sum, mut sumsq) = (0.0, 0.0);
        for _ in 0..n {
            let dir = isotropic(&mut rng);
            let mut p = Particle::new(
                DVec3::ZERO,
                dir,
                1.0,
                ParticleType::Photon,
                TransportMode::Adjoint,
                1.0,
            );
            p.adjoint_detector_id = Some(1);
            let mut bank = DetectorBank::new();
            let res = track_particle_3d(
                &mut p,
                &geom,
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
            sumsq += res.score * res.score;
        }
        mean_se(sum, sumsq, n)
    };

    for (thick_cm, sigma_s, expected, seed) in [
        (0.05, 0.0, (-sigma_t * 0.05_f64).exp(), 11),
        (2.0, 0.0, (-sigma_t * 2.0_f64).exp(), 22),
        (0.05, 0.72, 0.99596, 33),
        (2.0, 0.72, 0.78183, 44),
    ] {
        let (score, se) = run(thick_cm, sigma_s, seed);
        eprintln!(
            "shell {thick_cm} cm, Σ_s {sigma_s}: {score:.5} ± {se:.5}, expected {expected:.5}"
        );
        assert!(
            (score - expected).abs() <= 4.0 * se && se < 0.02 * expected,
            "shell {thick_cm} cm, Σ_s {sigma_s}: score {score:.5} ± {se:.5}, expected {expected:.5}"
        );
    }
}

/// Sample mean and standard error of the mean from running sums.
fn mean_se(sum: f64, sumsq: f64, n: usize) -> (f64, f64) {
    let nf = n as f64;
    let mean = sum / nf;
    let var = (sumsq / nf - mean * mean).max(0.0);
    (mean, (var / nf).sqrt())
}

/// STABLE multi-group forward↔adjoint reciprocity: 2-group AnalyticXs with volumetric
/// (track-length) tallies + uniform isotropic region sources — no 1/r² point-flux
/// singularity, so the mean is well-behaved. Forward: uniform group-0 source in the
/// core, read the group-1 track length in the shell (0→1 downscatter). Adjoint: uniform
/// group-1 source in the shell, read the group-0 track length in the core (1→0 via the
/// transposed matrix). By reciprocity (T_fwd/N)·V_core == (T_adj/N)·V_shell. If this
/// holds, the core MC multi-group transpose is correct and the electron break is
/// MultigroupXs-specific; if not, the MC multi-group transpose is the bug.
///
/// RESULT: holds to ~0.2% — the multi-group MC transpose is correct, so the electron
/// adjoint over-prediction is a MultigroupXs (transport-correction / t_adjoint) issue,
/// not the core MC. Multi-group companion to `test_adjoint_forward_reciprocity_3d`.
#[test]
fn test_reciprocity_multigroup_volumetric() {
    check_volumetric_reciprocity("equal totals", [1.0, 1.0], [[0.3, 0.4], [0.0, 0.5]]);
}

/// The same with the within-group correction of `sigma_transport` applied (μ̄ =
/// 0.9 taken off σ_t and the within-group scatter alike): the two groups have
/// different σ_t, so dividing by the other group's fails here.
#[test]
fn test_reciprocity_multigroup_volumetric_unequal_totals() {
    check_volumetric_reciprocity("unequal totals", [0.73, 0.55], [[0.03, 0.4], [0.0, 0.05]]);
}

fn check_volumetric_reciprocity(label: &str, sigma_t: [f64; 2], scatter: [[f64; 2]; 2]) {
    use std::f64::consts::PI;
    let geom = shells();
    let xs = AnalyticXs {
        sigma_t: sigma_t.to_vec(),
        scatter: scatter.iter().map(|r| r.to_vec()).collect(),
        group_energies: vec![10.0, 1.0],
    };
    let wcfg = WeightConfig::default();
    let opts = TrackOptions {
        max_collisions: 500,
        ..Default::default()
    };
    let n: usize = 800_000;
    let v_core = 4.0 / 3.0 * PI * 5.0f64.powi(3);
    let v_shell = 4.0 / 3.0 * PI * (10.0f64.powi(3) - 5.0f64.powi(3));

    // Uniform point in a spherical shell [r_in, r_out].
    fn sample_shell(r_in: f64, r_out: f64, rng: &mut ChaCha8Rng) -> DVec3 {
        let u: f64 = rng.gen();
        let r = (r_in.powi(3) + u * (r_out.powi(3) - r_in.powi(3))).cbrt();
        isotropic(rng) * r
    }

    // Forward: uniform g0 source in core (region 0), volumetric tally in shell (region 1).
    let (t_fwd, tsq_fwd) = {
        let mut rng = ChaCha8Rng::seed_from_u64(11);
        let mut bank = DetectorBank::new();
        let mut vol = VolumetricDetector::new(1, "shell", 1, 2);
        vol.region_volume = 1.0;
        vol.region_mass = 1.0;
        bank.volumetric_detectors.push(vol);
        for _ in 0..n {
            let pos = sample_shell(0.0, 5.0, &mut rng);
            let dir = isotropic(&mut rng);
            let mut p = Particle::new(
                pos,
                dir,
                10.0,
                ParticleType::Photon,
                TransportMode::Forward,
                1.0,
            );
            track_particle_3d(
                &mut p, &geom, &xs, None, &wcfg, &mut bank, None, None, &opts, &mut rng,
            );
        }
        let d = &bank.volumetric_detectors[0];
        (d.flux[1], d.flux_sq[1])
    };

    // Adjoint: uniform g1 source in shell (region 1), volumetric tally in core (region 0).
    let (t_adj, tsq_adj) = {
        let mut rng = ChaCha8Rng::seed_from_u64(22);
        let mut bank = DetectorBank::new();
        let mut vol = VolumetricDetector::new(2, "core", 0, 2);
        vol.region_volume = 1.0;
        vol.region_mass = 1.0;
        bank.volumetric_detectors.push(vol);
        for _ in 0..n {
            let pos = sample_shell(5.0, 10.0, &mut rng);
            let dir = isotropic(&mut rng);
            let mut p = Particle::new(
                pos,
                dir,
                1.0,
                ParticleType::Photon,
                TransportMode::Adjoint,
                1.0,
            );
            track_particle_3d(
                &mut p, &geom, &xs, None, &wcfg, &mut bank, None, None, &opts, &mut rng,
            );
        }
        let d = &bank.volumetric_detectors[0];
        (d.flux[0], d.flux_sq[0])
    };

    let (mf, sf) = mean_se(t_fwd, tsq_fwd, n);
    let (ma, sa) = mean_se(t_adj, tsq_adj, n);
    let fwd = mf * v_core;
    let adj = ma * v_shell;
    let se_f = sf * v_core;
    let se_a = sa * v_shell;
    let ratio = fwd / adj;
    let sigmas = (fwd - adj).abs() / (se_f * se_f + se_a * se_a).sqrt().max(1e-30);
    eprintln!(
        "volumetric 2-group reciprocity: fwd={fwd:.5e}±{se_f:.2e}  adj={adj:.5e}±{se_a:.2e}  ratio={ratio:.4}  ({sigmas:.1}σ)"
    );
    // The ratio's own σ is ≈0.55% (printed ± values); 4 seeds (2026-11-28) gave
    // 0.998–1.002. 2.5% ≈ 4.5σ, matching the `sigmas` test written as a
    // ratio; 5% was 9σ.
    let (lo, hi) = srtc_rs::testsupport::record_comparison(
        &format!("two-group volume reciprocity, forward vs adjoint, {label}"),
        fwd,
        adj,
        0.975,
        1.025,
    );
    assert!(
        sigmas <= 4.0 && lo < ratio && ratio < hi,
        "multi-group MC transpose reciprocity violated: fwd={fwd:.5e} adj={adj:.5e} \
         ratio={ratio:.4} (limits [{lo}, {hi}]), {sigmas:.1}σ (limit 4)"
    );
}

/// Diagnostic (prints, asserts nothing): does the multi-group reciprocity error ACCUMULATE with group count?
/// An N-group downscatter cascade (g→g and g→g+1), forward source g0 in core → read
/// group-(N-1) flux in shell; adjoint source g(N-1) in shell → read group-0 flux in
/// core. If the 2-group ~0.2% error grows to the electron's ~30% at large N, the break
/// is many-group accumulation of a small per-group transpose error; if it stays small,
/// the electron break is a specific real-XS feature (stopping-power CSDA / group mesh).
#[test]
#[ignore = "diagnostic: run explicitly"]
fn diag_reciprocity_ngroup_cascade() {
    use std::f64::consts::PI;
    let geom = shells();
    let v_core = 4.0 / 3.0 * PI * 5.0f64.powi(3);
    let v_shell = 4.0 / 3.0 * PI * (10.0f64.powi(3) - 5.0f64.powi(3));
    let sample_shell = |r_in: f64, r_out: f64, rng: &mut ChaCha8Rng| -> DVec3 {
        let u: f64 = rng.gen();
        isotropic(rng) * (r_in.powi(3) + u * (r_out.powi(3) - r_in.powi(3))).cbrt()
    };
    for &ng in &[2usize, 5, 10, 20] {
        // Downscatter cascade: within 0.3, down 0.4 (abs 0.3); last group within 0.5 (abs 0.5).
        let mut scatter = vec![vec![0.0; ng]; ng];
        for g in 0..ng {
            if g + 1 < ng {
                scatter[g][g] = 0.3;
                scatter[g][g + 1] = 0.4;
            } else {
                scatter[g][g] = 0.5;
            }
        }
        let xs = AnalyticXs {
            sigma_t: vec![1.0; ng],
            scatter,
            group_energies: (0..ng)
                .map(|g| 10.0 - 9.0 * g as f64 / (ng - 1) as f64)
                .collect(),
        };
        let wcfg = WeightConfig::default();
        let opts = TrackOptions {
            max_collisions: 2000,
            ..Default::default()
        };
        let n: usize = 1_500_000;
        let run = |src: (f64, f64),
                   det_region: usize,
                   read_g: usize,
                   e0: f64,
                   mode: TransportMode,
                   seed: u64| {
            let mut rng = ChaCha8Rng::seed_from_u64(seed);
            let mut bank = DetectorBank::new();
            let mut vol = VolumetricDetector::new(1, "d", det_region, ng);
            vol.region_volume = 1.0;
            vol.region_mass = 1.0;
            bank.volumetric_detectors.push(vol);
            for _ in 0..n {
                let pos = sample_shell(src.0, src.1, &mut rng);
                let dir = isotropic(&mut rng);
                let mut p = Particle::new(pos, dir, e0, ParticleType::Photon, mode, 1.0);
                if mode == TransportMode::Adjoint {
                    p.adjoint_detector_id = Some(1);
                }
                track_particle_3d(
                    &mut p, &geom, &xs, None, &wcfg, &mut bank, None, None, &opts, &mut rng,
                );
            }
            bank.volumetric_detectors[0].flux[read_g] / n as f64
        };
        let e_lo = xs.energy_of_group(ng - 1);
        let fwd = run((0.0, 5.0), 1, ng - 1, 10.0, TransportMode::Forward, 11) * v_core;
        let adj = run((5.0, 10.0), 0, 0, e_lo, TransportMode::Adjoint, 22) * v_shell;
        eprintln!(
            "cascade N={ng:2}: fwd={fwd:.4e} adj={adj:.4e} ratio={:.4}",
            fwd / adj
        );
    }
}
