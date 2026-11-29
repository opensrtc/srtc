//! Electron multigroup coupling diagnostics (bremsstrahlung / cross-species production).

#![cfg(feature = "geometry_3d")]

use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use srtc_rs::mc3d::mgxs::{CollisionKind, CrossSections, MultigroupXs};
use srtc_rs::mc3d::TransportMode;
use srtc_rs::physics::MaterialKind;

fn skip_without_data() -> bool {
    let data = std::path::Path::new("data/processed/jendl-5");
    if !data.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!(
            "skip electron_coupling: missing {}",
            data.display()
        ));
        true
    } else {
        false
    }
}

fn al_electron_xs() -> MultigroupXs {
    let mg = srtc_rs::adjoint::MultigroupData::load(std::path::Path::new("data/processed/jendl-5"))
        .expect("multigroup data");
    MultigroupXs::for_species(&mg, srtc_rs::physics::ParticleKind::Electron).expect("electron xs")
}

#[test]
fn electron_transport_produces_cross_species_collisions() {
    if skip_without_data() {
        return;
    }
    let xs = al_electron_xs();
    let m = xs.matrices_ref();
    let material_id = MaterialKind::Al.id() as usize;
    let mut rng = ChaCha8Rng::seed_from_u64(11);
    let mut cross = 0usize;
    let mut same = 0usize;
    let n_per_group = 2_000;
    for g in 0..m.n_e() {
        if xs.sigma_scatter(g, material_id, TransportMode::Forward) <= 0.0 {
            continue;
        }
        for _ in 0..n_per_group {
            let sample = xs.sample_collision(g, material_id, TransportMode::Forward, &mut rng);
            match sample.kind {
                CollisionKind::CrossSpeciesProduction => cross += 1,
                CollisionKind::SameBlockScatter => same += 1,
            }
        }
    }
    eprintln!("electron collision kinds: cross={cross} same={same}");
    assert!(
        cross > 0,
        "expected CrossSpeciesProduction (e→γ brems) in Al electron transport"
    );
}
