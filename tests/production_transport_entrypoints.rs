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
            "production_transport_entrypoints: missing {}",
            data.display()
        ));
        true
    } else {
        false
    }
}

/// `TransportEngine::run` — continuous 1D forward MC (separate from MG adjoint path).
#[test]
fn transport_engine_dose_is_stopping_power_times_fluence() {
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
            50_000,
            HistorySamplingMode::Population,
            1,
        ))
        .expect("TransportEngine::run");

    // One 100 MeV proton per cm² leaves 1 mm of Al (5.68 MeV cm²/g) with 98.5 MeV,
    // where PSTAR gives silicon 5.90 MeV cm²/g: 5.90 × 1.602e-8 rad. Secondaries
    // add about 1%.
    let expected = 5.90 * 1.602_177e-8;
    let ratio = run.dose_rad_day / expected;
    println!(
        "dose {:.4e} rad, {ratio:.4} of S × fluence",
        run.dose_rad_day
    );
    let (lo, hi) = srtc_rs::testsupport::record_ratio(
        "1D 100 MeV protons through 1 mm Al: Si dose / (S x fluence)",
        ratio,
        0.95,
        1.05,
    );
    assert!(
        (lo..=hi).contains(&ratio),
        "{ratio:.4} outside [{lo}, {hi}]"
    );
}
