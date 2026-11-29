//! Sphere exit brems diagnostics (5 MeV e- in Al).

#![cfg(feature = "geometry_3d")]

use srtc_rs::mc3d::ParticleType;
use srtc_rs::validation::sphere_exit_spectrum_compare;

fn skip_without_data() -> bool {
    let data = std::path::Path::new("data/processed/jendl-5");
    if !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip electron_sphere_brems: missing {}", data.display());
        true
    } else {
        false
    }
}

#[test]
#[ignore = "slow uncapped e-/γ cascade; run with --ignored"]
fn sphere_electron_brems_off_reduces_photon_escape() {
    if skip_without_data() {
        return;
    }
    let mg_dir = std::path::Path::new("data/processed/jendl-5");
    let tables = srtc_rs::physics::PhysicsTables::load(mg_dir).expect("tables");
    let mg = srtc_rs::adjoint::MultigroupData::load(mg_dir).expect("mg");

    let esc_on = sphere_exit_spectrum_compare::srtc_escape_fraction(
        1.0,
        false,
        5.0,
        ParticleType::Electron,
        150,
        42,
        &mg,
        &tables,
        false,
        srtc_rs::physics::MaterialKind::Al,
    )
    .expect("brems on");

    let esc_off = sphere_exit_spectrum_compare::srtc_escape_fraction(
        1.0,
        false,
        5.0,
        ParticleType::Electron,
        150,
        42,
        &mg,
        &tables,
        true,
        srtc_rs::physics::MaterialKind::Al,
    )
    .expect("brems off");

    eprintln!("R=1cm escape: brems_on={esc_on:.4}, brems_off={esc_off:.4}");
    assert!(
        esc_off < esc_on,
        "brems-off escape {esc_off} should be below brems-on {esc_on}"
    );
    assert!(
        esc_off < 0.01,
        "brems-off escape {esc_off} should be small without γ production"
    );
}
