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
use srtc_rs::mc3d::mgxs::{AnalyticXs, CrossSections};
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

/// Track a zero-σ particle and assert that it crosses the shield to the source
/// region with weight and energy unchanged at every waypoint.
fn assert_zero_sigma_weight_conserved(
    start: DVec3,
    direction: DVec3,
    geometry: &geometry::Geometry,
    mode: TransportMode,
    particle: ParticleKind,
    source_region: usize,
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
    assert!(
        result
            .waypoints
            .iter()
            .any(|wp| wp.region_id == source_region),
        "{particle} never reached the source region {source_region}: {:?}",
        result.waypoints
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
        layout.source_region,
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
        layout.source_region,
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
        layout.source_region,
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
        layout.source_region,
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

/// The tracker's isotropic scatter cosine: E[μ] = 0 and E[μ²] = 1/3.
#[test]
fn isotropic_scatter_cosine_has_the_isotropic_moments() {
    let xs = AnalyticXs::single_group(1.0, 1.0);
    let mut rng = ChaCha8Rng::seed_from_u64(42);
    let n = 50_000usize;
    let (mut sum_mu, mut sum_mu2) = (0.0, 0.0);
    for _ in 0..n {
        let mu = xs
            .sample_collision(0, 1, TransportMode::Adjoint, &mut rng)
            .mu;
        sum_mu += mu;
        sum_mu2 += mu * mu;
    }
    let (m1, m2) = (sum_mu / n as f64, sum_mu2 / n as f64);
    // σ = √(1/3/n) = 0.0026 and √((1/5 − 1/9)/n) = 0.0013: 4.5σ.
    assert!(m1.abs() < 0.0117, "E[μ] = {m1}, expected 0");
    let (lo, hi) = srtc_rs::testsupport::record_comparison(
        "isotropic scatter, mean squared cosine vs 1/3",
        m2,
        1.0 / 3.0,
        0.982,
        1.018,
    );
    let r = m2 * 3.0;
    assert!(
        lo < r && r < hi,
        "E[μ²] = {m2}, expected 1/3 (ratio {r:.4}, limits [{lo}, {hi}])"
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

    let mut limits = Vec::new();
    for d in &report.depths {
        eprintln!(
            "rustino adjoint Al {:.1} mm: 1D={:.4e} 3D={:.4e} Δ={:+.2}%",
            d.shield_mm, d.adj_1d_ref_rad, d.adj_3d_rad, d.rel_adjoint_3d_vs_1d_pct
        );
        let (lo, hi) = srtc_rs::testsupport::record_comparison(
            &format!(
                "100 MeV rustino adjoint dose, {} mm Al, 3D vs 1D",
                d.shield_mm
            ),
            d.adj_3d_rad,
            d.adj_1d_ref_rad,
            1.0 - TIGHT_ADJOINT_REL_TOL_PCT / 100.0,
            1.0 + TIGHT_ADJOINT_REL_TOL_PCT / 100.0,
        );
        limits.push((d, lo, hi));
    }

    assert!(
        report.passed,
        "rustino 1D vs 3D adjoint should agree within ±{TIGHT_ADJOINT_REL_TOL_PCT}%: {:?}",
        report.failures
    );
    for (d, lo, hi) in limits {
        let ratio = d.adj_3d_rad / d.adj_1d_ref_rad;
        assert!(
            (lo..=hi).contains(&ratio),
            "Al {} mm: 3D adjoint {:.4e} vs 1D {:.4e} (ratio {ratio:.5}, limits [{lo}, {hi}])",
            d.shield_mm,
            d.adj_3d_rad,
            d.adj_1d_ref_rad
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

    let mut limits = Vec::new();
    for d in &report.depths {
        eprintln!(
            "electron adjoint Al {:.1} mm: 1D={:.4e} 3D={:.4e} Δ={:+.2}%",
            d.shield_mm, d.adj_1d_ref_rad, d.adj_3d_rad, d.rel_adjoint_3d_vs_1d_pct
        );
        let (lo, hi) = srtc_rs::testsupport::record_comparison(
            &format!(
                "10 MeV electron adjoint dose, {} mm Al, 3D vs 1D",
                d.shield_mm
            ),
            d.adj_3d_rad,
            d.adj_1d_ref_rad,
            1.0 - TIGHT_ADJOINT_REL_TOL_PCT / 100.0,
            1.0 + TIGHT_ADJOINT_REL_TOL_PCT / 100.0,
        );
        limits.push((d, lo, hi));
    }

    assert!(
        report.passed,
        "electron 1D vs 3D adjoint should agree within ±{TIGHT_ADJOINT_REL_TOL_PCT}%: {:?}",
        report.failures
    );
    for (d, lo, hi) in limits {
        let ratio = d.adj_3d_rad / d.adj_1d_ref_rad;
        assert!(
            (lo..=hi).contains(&ratio),
            "Al {} mm: 3D adjoint {:.4e} vs 1D {:.4e} (ratio {ratio:.5}, limits [{lo}, {hi}])",
            d.shield_mm,
            d.adj_3d_rad,
            d.adj_1d_ref_rad
        );
    }
}
