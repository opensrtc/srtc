//! Rustino (zero-σ) adjoint conservation and 1D/3D normalization checks.
//!
//! Part of the adjoint validation ladder — see `docs/adjoint-validation-strategy.md`
//! and `docs/TEST_AUDIT.md`. Exercises production `track_particle_3d`, slab/cube
//! geometry builders, and validation compare harnesses with `AnalyticXs` (σ=0).
//! Gated on `geometry_3d`; skips gracefully when multigroup HDF5 is absent.

#![cfg(feature = "geometry_3d")]

use geometry::DVec3;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use srtc_data::multigroup::legendre::gauss_legendre;
use srtc_rs::io::TransportGeometry;
use srtc_rs::mc3d::config::WeightConfig;
use srtc_rs::mc3d::detector::DetectorBank;
use srtc_rs::mc3d::mgxs::AnalyticXs;
use srtc_rs::mc3d::particle::Particle;
use srtc_rs::mc3d::slab::{build_al_cube_geometry, build_shield_slab_geometry};
use srtc_rs::mc3d::track::{track_particle_3d, TrackOptions};
use srtc_rs::mc3d::TransportMode;
use srtc_rs::physics::ParticleKind;

/// Zero-σ transport: the 1D and 3D adjoints differ only by sampling. Measured
/// 2026-11-28 over 4 seeds × 3 depths × {rustino, electron} × {10k, 8k
/// histories}: Δ = −0.11% ± 0.04% (sd), range −0.18% … 0.00%. 0.5% is |bias| +
/// 4σ with margin; 5% was ~100σ.
const TIGHT_ADJOINT_REL_TOL_PCT: f64 = 0.5;

fn skip_without_data() -> bool {
    let data = std::path::Path::new("data/processed/jendl-5");
    if !data.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!(
            "skip adjoint_rustino_conservation: missing {}",
            data.display()
        ));
        true
    } else {
        false
    }
}

/// Track a zero-σ particle and assert weight/energy are unchanged at every waypoint.
fn assert_zero_sigma_weight_conserved(
    start: DVec3,
    direction: DVec3,
    geometry: &geometry::Geometry,
    mode: TransportMode,
    particle: ParticleKind,
) {
    let xs = AnalyticXs::single_group(0.0, 0.0);
    let energy = 100.0;
    // Arbitrary non-unit weight: the assertions compare against this symbol, so
    // the value only has to be != 1 (and not near e, which clippy reads as a typo).
    let weight = 2.75;
    let mut particle_state = Particle::new(start, direction, energy, particle, mode, weight);
    let mut rng = ChaCha8Rng::seed_from_u64(17);
    let mut detectors = DetectorBank::new();
    let opts = TrackOptions {
        record_tracks: true,
        ..Default::default()
    };
    let result = track_particle_3d(
        &mut particle_state,
        geometry,
        &xs,
        None,
        &WeightConfig::default(),
        &mut detectors,
        None,
        None,
        &opts,
        &mut rng,
    );

    assert!(
        result
            .waypoints
            .iter()
            .all(|wp| !matches!(wp.event, srtc_rs::mc3d::track::TrackEvent::Collision)),
        "{particle} must not collide: {:?}",
        result.waypoints,
    );
    for wp in &result.waypoints {
        assert!(
            (wp.energy - energy).abs() < 1e-12,
            "energy changed at {:?}",
            wp.event
        );
        assert!(
            (wp.weight - weight).abs() < 1e-12,
            "weight changed at {:?} (got {})",
            wp.event,
            wp.weight
        );
    }
}

#[test]
fn rustino_adjoint_weight_conserved_through_slab() {
    let (geometry, layout) = build_shield_slab_geometry(0.1, 0.01, 0.5);
    // Born near detector, travel toward exterior source void (adjoint direction).
    let start = layout.detector_position + DVec3::new(0.0, 0.0, 0.001);
    assert_zero_sigma_weight_conserved(
        start,
        DVec3::NEG_Z,
        &geometry,
        TransportMode::Adjoint,
        ParticleKind::Rustino,
    );
}

#[test]
fn electron_adjoint_weight_conserved_through_slab() {
    let (geometry, layout) = build_shield_slab_geometry(0.1, 0.01, 0.5);
    let start = layout.detector_position + DVec3::new(0.0, 0.0, 0.001);
    assert_zero_sigma_weight_conserved(
        start,
        DVec3::NEG_Z,
        &geometry,
        TransportMode::Adjoint,
        ParticleKind::Electron,
    );
}

#[test]
fn electron_adjoint_weight_conserved_through_cube() {
    let (geometry, layout) = build_al_cube_geometry(0.05, 1.0);
    let start = layout.detector_position + DVec3::new(0.001, 0.0, 0.0);
    assert_zero_sigma_weight_conserved(
        start,
        DVec3::X,
        &geometry,
        TransportMode::Adjoint,
        ParticleKind::Electron,
    );
}

#[test]
fn rustino_adjoint_weight_conserved_through_cube() {
    let (geometry, layout) = build_al_cube_geometry(0.05, 1.0);
    let start = layout.detector_position + DVec3::new(0.001, 0.0, 0.0);
    // Toward +x face (outward from cube centre).
    assert_zero_sigma_weight_conserved(
        start,
        DVec3::X,
        &geometry,
        TransportMode::Adjoint,
        ParticleKind::Rustino,
    );
}

#[test]
fn sn_gauss_legendre_mu_weights_sum_to_two() {
    for order in [4usize, 8, 16, 32] {
        let (_, weights) = gauss_legendre(order);
        let sum: f64 = weights.iter().sum();
        assert!(
            (sum - 2.0).abs() < 1e-10,
            "S_N order {order}: μ weights sum {sum}, expected 2"
        );
    }
}

#[test]
fn sn_azimuth_integrated_angular_weights_sum_four_pi() {
    // Slab S_N integrates ∫_{-1}^{1} dμ with GL weights (sum = 2). Azimuth is
    // integrated analytically: dΩ = 2π dμ ⇒ ∫_{S²} dΩ = 2π ∫_{-1}^{1} dμ = 4π.
    let order = 8usize;
    let (_, weights) = gauss_legendre(order);
    let solid_angle_sum: f64 = weights.iter().map(|w| 2.0 * std::f64::consts::PI * w).sum();
    assert!(
        (solid_angle_sum - 4.0 * std::f64::consts::PI).abs() < 1e-8,
        "discrete solid-angle weights sum {solid_angle_sum}"
    );
}

#[test]
fn isotropic_mu_sampling_second_moment() {
    use rand::Rng;
    let mut rng = ChaCha8Rng::seed_from_u64(42);
    let n = 50_000usize;
    let mut sum_mu2 = 0.0;
    for _ in 0..n {
        let mu = 2.0 * rng.gen::<f64>() - 1.0;
        sum_mu2 += mu * mu;
    }
    let mean_mu2 = sum_mu2 / n as f64;
    // Uniform μ ∈ [-1,1] ⇒ E[μ²] = 1/3 (isotropic scatter cosine).
    // σ = √((1/5 − 1/9)/n) = 0.0013 at n = 50k; measured |Δ| ≤ 0.0017 over
    // 4 seeds (2026-11-28). 0.006 ≈ 4.5σ.
    assert!(
        (mean_mu2 - 1.0 / 3.0).abs() < 0.006,
        "E[μ²] = {mean_mu2}, expected 1/3"
    );
}

#[test]
fn rustino_adjoint_1d_vs_3d_tight_at_thin_depths() {
    if skip_without_data() {
        return;
    }
    let data = std::path::Path::new("data/processed/jendl-5");
    let mut config = srtc_rs::validation::rustino_gate::RustinoGateConfig::adjoint(
        data,
        data,
        100.0,
        0.01,
        &[0.1, 1.0, 10.0],
        10_000,
        42,
        TransportGeometry::StraightAhead,
    );
    config.tol_adjoint_rel_pct = TIGHT_ADJOINT_REL_TOL_PCT;
    config.histories_1d = 5_000;

    let report =
        srtc_rs::validation::rustino_gate::run_rustino_weighting_check(&config).expect("gate");
    report.print_summary();

    for d in &report.depths {
        eprintln!(
            "rustino adjoint Al {:.1} mm: 1D={:.4e} 3D={:.4e} Δ={:+.2}%",
            d.shield_mm, d.adj_1d_ref_rad, d.adj_3d_rad, d.rel_adjoint_3d_vs_1d_pct
        );
    }

    assert!(
        report.passed,
        "rustino 1D vs 3D adjoint should agree within ±{TIGHT_ADJOINT_REL_TOL_PCT}%: {:?}",
        report.failures
    );
}

#[test]
fn rustino_adjoint_1d_vs_3d_per_depth_table() {
    if skip_without_data() {
        return;
    }
    let data = std::path::Path::new("data/processed/jendl-5");
    let config = srtc_rs::validation::rustino_gate::RustinoGateConfig::adjoint(
        data,
        data,
        100.0,
        0.01,
        &[0.1, 1.0, 10.0],
        8_000,
        99,
        TransportGeometry::StraightAhead,
    );
    let report =
        srtc_rs::validation::rustino_gate::run_rustino_weighting_check(&config).expect("gate");

    for d in &report.depths {
        assert!(d.adj_1d_ref_rad.is_finite() && d.adj_1d_ref_rad > 0.0);
        assert!(d.adj_3d_rad.is_finite() && d.adj_3d_rad > 0.0);
        assert!(
            d.rel_adjoint_3d_vs_1d_pct.abs() < TIGHT_ADJOINT_REL_TOL_PCT,
            "Al {:.1} mm: Δ={:+.2}% exceeds ±{TIGHT_ADJOINT_REL_TOL_PCT}%",
            d.shield_mm,
            d.rel_adjoint_3d_vs_1d_pct
        );
    }
}

#[test]
fn electron_adjoint_1d_vs_3d_tight_at_thin_depths() {
    if skip_without_data() {
        return;
    }
    let data = std::path::Path::new("data/processed/jendl-5");
    let mut config = srtc_rs::validation::rustino_gate::RustinoGateConfig::adjoint(
        data,
        data,
        10.0,
        0.01,
        &[0.1, 1.0, 10.0],
        10_000,
        42,
        TransportGeometry::StraightAhead,
    );
    config.particle = ParticleKind::Electron;
    config.tol_adjoint_rel_pct = TIGHT_ADJOINT_REL_TOL_PCT;
    config.histories_1d = 5_000;

    let report =
        srtc_rs::validation::rustino_gate::run_rustino_weighting_check(&config).expect("gate");
    report.print_summary();

    for d in &report.depths {
        eprintln!(
            "electron adjoint Al {:.1} mm: 1D={:.4e} 3D={:.4e} Δ={:+.2}%",
            d.shield_mm, d.adj_1d_ref_rad, d.adj_3d_rad, d.rel_adjoint_3d_vs_1d_pct
        );
    }

    assert!(
        report.passed,
        "electron 1D vs 3D adjoint should agree within ±{TIGHT_ADJOINT_REL_TOL_PCT}%: {:?}",
        report.failures
    );
}

#[test]
fn electron_adjoint_1d_vs_3d_per_depth_table() {
    if skip_without_data() {
        return;
    }
    let data = std::path::Path::new("data/processed/jendl-5");
    let mut config = srtc_rs::validation::rustino_gate::RustinoGateConfig::adjoint(
        data,
        data,
        10.0,
        0.01,
        &[0.1, 1.0, 10.0],
        8_000,
        99,
        TransportGeometry::StraightAhead,
    );
    config.particle = ParticleKind::Electron;
    let report =
        srtc_rs::validation::rustino_gate::run_rustino_weighting_check(&config).expect("gate");

    for d in &report.depths {
        assert!(d.adj_1d_ref_rad.is_finite() && d.adj_1d_ref_rad > 0.0);
        assert!(d.adj_3d_rad.is_finite() && d.adj_3d_rad > 0.0);
        assert!(
            d.rel_adjoint_3d_vs_1d_pct.abs() < TIGHT_ADJOINT_REL_TOL_PCT,
            "Al {:.1} mm: Δ={:+.2}% exceeds ±{TIGHT_ADJOINT_REL_TOL_PCT}%",
            d.shield_mm,
            d.rel_adjoint_3d_vs_1d_pct
        );
    }
}
