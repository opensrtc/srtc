//! Rustino (zero-σ) power-law spectra through the production 1D and 3D transport.
//!
//! Nothing interacts, so every energy group has a closed form: the adjoint score
//! and the 3D forward fluence are the source's group integral J, and the 1D tally is
//! the source's bin integral. Groups are
//! compared one by one and absolutely. See `docs/TEST_AUDIT.md`.
//!
//! At another seed this can lose exactly one history: a particle launched within about
//! 1e-7 of parallel to a flat face can be lost by the tracker, roughly one in 1e7 launches.

#![cfg(feature = "geometry_3d")]

use std::path::Path;

use srtc_rs::validation::rustino_power_law::{
    max_group_rel_err, run_electron_power_law_checks, run_rustino_power_law_checks,
    PowerLawSpectrumConfig, RustinoPowerLawReport,
};

fn data() -> Option<&'static Path> {
    let data = Path::new("data/processed/jendl-5");
    if data.join("multigroup_coupled.h5").is_file() {
        return Some(data);
    }
    srtc_rs::testsupport::note_skip(&format!("missing {}", data.display()));
    None
}

fn check(name: &str, report: &RustinoPowerLawReport) {
    eprintln!(
        "{name}: worst group error, adjoint flat {:.2e}, adjoint power law {:.2e}, \
         forward 3D {:.2e}, forward 1D {:?}",
        report.adjoint_flat_rel_err,
        report.adjoint_power_law_rel_err,
        report.forward_3d_rel_err,
        report.forward_1d_rel_err
    );
    assert!(report.passed, "{name}: {:?}", report.failures);
}

#[test]
fn rustino_power_law_spectrum_suite() {
    let Some(data) = data() else { return };
    let spec = PowerLawSpectrumConfig::default();
    let report = run_rustino_power_law_checks(data, &spec, 1.0, 0.01, 100, 10_000, 42)
        .expect("power-law checks");
    assert!(report.forward_1d_rel_err.is_some());
    check("hadron block", &report);
}

#[test]
fn electron_power_law_spectrum_suite() {
    let Some(data) = data() else { return };
    let spec = PowerLawSpectrumConfig::default();
    let report = run_electron_power_law_checks(data, &spec, 1.0, 0.01, 100, 77)
        .expect("electron power-law checks");
    check("electron block", &report);
}

/// The comparison the suites rest on must see a lost group and a wrong scale.
#[test]
fn the_group_comparison_sees_lost_groups_and_wrong_scales() {
    let expected = [4.0, 2.0, 1.0, 0.0];
    assert_eq!(max_group_rel_err(&expected, &expected), 0.0);
    assert_eq!(max_group_rel_err(&[4.0, 0.0, 1.0, 0.0], &expected), 1.0);
    assert_eq!(max_group_rel_err(&[8.0, 4.0, 2.0, 0.0], &expected), 1.0);
    for bad in [
        &[4.0, 2.0, 1.0, 0.1][..],
        &[4.0, f64::NAN, 1.0, 0.0],
        &[4.0],
    ] {
        assert_eq!(max_group_rel_err(bad, &expected), f64::INFINITY, "{bad:?}");
    }
    assert_eq!(max_group_rel_err(&[0.0; 4], &[0.0; 4]), f64::INFINITY);
}
