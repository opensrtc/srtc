//! Rustino preflight gate integration tests.
//!
//! **Category: PRODUCTION-HELPER** — see `docs/TEST_AUDIT.md`.
//! Wraps `validation::rustino_gate` (same path as CLI preflight checks).
//!
//! Calls production validation harness `validation::rustino_gate::run_rustino_weighting_check`
//! (1D `TransportEngine` + 3D MC) at minimal history counts. See `docs/TEST_AUDIT.md`.

#[cfg(feature = "geometry_3d")]
#[test]
fn rustino_forward_preflight_passes_sphere_geometry() {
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
        200_000,
        42,
    );
    let report = srtc_rs::validation::rustino_gate::run_rustino_weighting_check(&config)
        .expect("rustino forward gate");
    report.print_summary();
    // The harness allows 0.5% too; recorded before its verdict is asserted.
    let limits: Vec<_> = report
        .depths
        .iter()
        .map(|d| {
            srtc_rs::testsupport::record_ratio(
                &format!(
                    "forward preflight, {} mm Al: 1D transmission / 1",
                    d.shield_mm
                ),
                d.fluence_1d_corrected,
                0.995,
                1.005,
            )
        })
        .collect();
    assert!(
        report.passed,
        "rustino forward preflight should pass: {:?}",
        report.failures
    );
    // The gate's limit is a number of standard errors, so also hold the error
    // itself: ~20% at 10 mm with the 2,000 histories this used to run.
    assert_eq!(report.depths.len(), 3);
    for (d, (lo, hi)) in report.depths.iter().zip(limits) {
        assert!(
            (lo..=hi).contains(&d.fluence_1d_corrected),
            "{} mm: 1D transmission {} outside [{lo}, {hi}]",
            d.shield_mm,
            d.fluence_1d_corrected
        );
        assert!(
            d.transmission_3d_sigma < 0.025,
            "{} mm: track length only known to {:.1}%",
            d.shield_mm,
            100.0 * d.transmission_3d_sigma
        );
    }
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
    // The harness allows 0.5% too; recorded before its verdict is asserted.
    let limits: Vec<_> = report
        .depths
        .iter()
        .map(|d| {
            srtc_rs::testsupport::record_comparison(
                &format!(
                    "adjoint preflight, {} mm Al slab: 3D adjoint / 1D reference",
                    d.shield_mm
                ),
                d.adj_3d_rad,
                d.adj_1d_ref_rad,
                0.995,
                1.005,
            )
        })
        .collect();
    // The harness's own criterion: 3D adjoint within its tolerance of the 1D
    // reference at every depth.
    assert!(
        report.passed,
        "rustino adjoint preflight failed: {:?}",
        report.failures
    );
    assert_eq!(report.depths.len(), 2);
    for (d, (lo, hi)) in report.depths.iter().zip(limits) {
        let ratio = d.adj_3d_rad / d.adj_1d_ref_rad;
        assert!(
            (lo..=hi).contains(&ratio),
            "{} mm: 3D adjoint / 1D reference {ratio} outside [{lo}, {hi}]",
            d.shield_mm
        );
    }
}

/// `srtc compare-mono-forward-1d-3d` runs the preflight first and must stop on a
/// failure. A zero tolerance makes the 3D track length, which is never exactly
/// its mean, fail.
#[cfg(feature = "geometry_3d")]
#[test]
fn a_failed_preflight_is_an_error() {
    use std::path::Path;

    let data = Path::new("data/processed/jendl-5");
    if !data.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("rustino_gate: missing {}", data.display()));
        return;
    }
    let mut config = srtc_rs::validation::rustino_gate::RustinoGateConfig::forward(
        data,
        data,
        100.0,
        0.01,
        &[1.0],
        2_000,
        1_000,
        42,
    );
    srtc_rs::validation::rustino_gate::enforce_rustino_preflight(&config).expect("passes as is");
    config.tol_track_sigmas = 0.0;
    let err = srtc_rs::validation::rustino_gate::enforce_rustino_preflight(&config)
        .expect_err("a track length outside its limit must stop the command");
    assert!(err.to_string().contains("1 issue"), "{err:#}");
}
