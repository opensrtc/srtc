//! Rustino preflight gate integration tests.
//!
//! **Category: PRODUCTION-HELPER** — see `docs/TEST_AUDIT.md`.
//! Wraps `validation::rustino_gate` (same path as CLI preflight checks).
//!
//! Calls production validation harness `validation::rustino_gate::run_rustino_weighting_check`
//! (1D `TransportEngine` + 3D MC) at minimal history counts. See `docs/TEST_AUDIT.md`.

#[cfg(feature = "geometry_3d")]
#[test]
fn rustino_forward_preflight_passes_slab_geometry() {
    use std::path::Path;

    let data = Path::new("data/processed/jendl-5");
    if !data.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!(
            "skip rustino_gate forward: missing {}",
            data.display()
        ));
        return;
    }

    let config = srtc_rs::validation::rustino_gate::RustinoGateConfig::forward(
        data,
        data,
        100.0,
        0.01,
        &[0.1, 1.0, 10.0],
        2_000,
        2_000,
        42,
    );
    let report = srtc_rs::validation::rustino_gate::run_rustino_weighting_check(&config)
        .expect("rustino forward gate");
    report.print_summary();
    assert!(
        report.passed,
        "rustino forward preflight should pass: {:?}",
        report.failures
    );
    assert!(report.depths.iter().all(|d| d.fluence_1d_corrected > 0.99));
    assert!(report.depths.iter().all(|d| d.track_length_3d > 0.0));
}

#[cfg(feature = "geometry_3d")]
#[test]
fn rustino_adjoint_preflight_passes_slab_geometry() {
    use std::path::Path;

    let data = Path::new("data/processed/jendl-5");
    if !data.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!(
            "skip rustino_gate adjoint: missing {}",
            data.display()
        ));
        return;
    }

    let config = srtc_rs::validation::rustino_gate::RustinoGateConfig::adjoint(
        data,
        data,
        100.0,
        0.01,
        &[0.1, 1.0],
        5_000,
        42,
        srtc_rs::io::TransportGeometry::StraightAhead,
    );
    let report = srtc_rs::validation::rustino_gate::run_rustino_weighting_check(&config)
        .expect("rustino adjoint gate");
    report.print_summary();
    assert!(
        report
            .depths
            .iter()
            .any(|d| d.adj_1d_ref_rad.is_finite() && d.adj_1d_ref_rad > 0.0),
        "expected positive 1D adjoint reference"
    );
    assert!(
        report
            .depths
            .iter()
            .any(|d| d.adj_3d_rad.is_finite() && d.adj_3d_rad > 0.0),
        "expected positive 3D adjoint score"
    );
    // The harness's own criterion: 3D adjoint within its tolerance of the 1D
    // reference at every depth. It was computed and printed but never enforced.
    assert!(
        report.passed,
        "rustino adjoint preflight failed: {:?}",
        report.failures
    );
}

/// Sequencing check: `enforce_rustino_preflight` returns Ok on this geometry and
/// the mono comparison then runs to completion. It asserts nothing about the
/// comparison's numbers — `mono_forward_1d_3d` gates 1D against 3D.
#[cfg(feature = "geometry_3d")]
#[test]
fn mono_forward_runs_after_rustino_preflight() {
    use std::path::Path;

    let data = Path::new("data/processed/jendl-5");
    if !data.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!(
            "skip mono_forward after gate: missing {}",
            data.display()
        ));
        return;
    }

    srtc_rs::validation::rustino_gate::enforce_rustino_preflight(
        &srtc_rs::validation::rustino_gate::RustinoGateConfig::forward(
            data,
            data,
            100.0,
            0.01,
            &[0.1, 1.0],
            1_000,
            1_000,
            42,
        ),
    )
    .expect("rustino preflight");

    let out = tempfile::tempdir().expect("tempdir");
    srtc_rs::validation::mono_forward_1d_3d_compare::compare_mono_forward_1d_3d(
        data,
        data,
        out.path(),
        srtc_rs::physics::ParticleKind::Proton,
        100.0,
        0.01,
        1_000,
        1_000,
        42,
        &[0.1, 1.0],
        None,
        true,
    )
    .expect("mono forward after rustino gate");
}
