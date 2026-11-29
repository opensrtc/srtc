//! Smoke tests that call documented production transport entry points.
//!
//! Each test here must invoke code on the production path listed in
//! `docs/TEST_AUDIT.md` — not standalone reimplementations of transport math.

#![cfg(feature = "geometry_3d")]

use srtc_rs::io::{HistorySamplingMode, TransportGeometry};
use srtc_rs::physics::ParticleKind;
use srtc_rs::transport::{RunRequest, TransportEngine};
use srtc_rs::validation::mono_forward_1d_3d_compare::mono_spherical4pi_config;

fn skip_without_data() -> bool {
    let data = std::path::Path::new("data/processed/jendl-5");
    if !data.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!(
            "skip production_transport_entrypoints: missing {}",
            data.display()
        ));
        true
    } else {
        false
    }
}

/// `TransportEngine::run` — continuous 1D forward MC (separate from MG adjoint path).
#[test]
fn transport_engine_continuous_forward_smoke() {
    if skip_without_data() {
        return;
    }
    let data = std::path::Path::new("data/processed/jendl-5");
    let mut config = mono_spherical4pi_config(ParticleKind::Proton, 100.0, data, 0.01);
    config.transport.geometry = TransportGeometry::StraightAhead;

    let engine = TransportEngine::new(config).expect("TransportEngine::new");
    let run = engine
        .run(RunRequest::new(
            0.27, // 1 mm Al areal
            500,
            HistorySamplingMode::Population,
            1,
        ))
        .expect("TransportEngine::run");

    assert!(run.dose_rad_day.is_finite() && run.dose_rad_day > 0.0);
}
