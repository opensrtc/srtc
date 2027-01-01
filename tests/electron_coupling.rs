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

/// Bremsstrahlung in the electron block of Al. Production rate: the photon
/// energy the library's e → γ row emits per g/cm² is the ESTAR radiative
/// stopping power (the row reads 1–5% high at 0.1–10 MeV; 8% allowed). Sampling:
/// the share of collisions that make a photon is the row's share, per group.
#[test]
fn electron_bremsstrahlung_rate_matches_estar_and_is_sampled() {
    if skip_without_data() {
        return;
    }
    let mg = srtc_rs::adjoint::MultigroupData::load(std::path::Path::new("data/processed/jendl-5"))
        .expect("multigroup data");
    let xs = MultigroupXs::for_species(&mg, srtc_rs::physics::ParticleKind::Electron)
        .expect("electron xs");
    let m = mg.material(MaterialKind::Al.id()).expect("Al");
    let material_id = MaterialKind::Al.id() as usize;
    let mid = |b: &[f64], g: usize| (b[g] * b[g + 1]).sqrt() / 1.0e6;
    let photons = m.photon_base()..m.hadron_base();

    let estar: Vec<(f64, f64)> =
        std::fs::read_to_string("data/fixtures/estar_electron_stopping.csv")
            .expect("ESTAR fixture")
            .lines()
            .filter(|l| l.starts_with("Al,"))
            .map(|l| {
                let f: Vec<f64> = l.split(',').skip(1).map(|x| x.parse().unwrap()).collect();
                (f[0], f[2])
            })
            .collect();
    for e in [0.1, 0.5, 1.0, 2.0, 5.0, 10.0] {
        let g = xs.group_of_energy_for(e, srtc_rs::physics::ParticleKind::Electron);
        let e_g = mid(&m.group_bounds_e, g);
        let row: f64 = photons
            .clone()
            .map(|to| m.forward(0, g, to) * mid(&m.group_bounds_g, to - m.photon_base()))
            .sum();
        let i = estar.iter().position(|r| r.0 >= e_g).expect("ESTAR range");
        let ((e0, s0), (e1, s1)) = (estar[i - 1], estar[i]);
        let t = (e_g / e0).ln() / (e1 / e0).ln();
        let s_rad = (s0.ln() + t * (s1 / s0).ln()).exp();
        let ratio = row / s_rad;
        eprintln!("Al {e_g:.3} MeV: library radiative loss / ESTAR {ratio:.3}");
        assert!(
            (ratio - 1.0).abs() < 0.08,
            "Al {e_g:.3} MeV: e → γ row emits {row:.4e} MeV cm²/g, ESTAR {s_rad:.4e}"
        );
    }

    let mut rng = ChaCha8Rng::seed_from_u64(11);
    let n = 2_000usize;
    let mut z2 = 0.0;
    let mut groups = 0usize;
    for g in 0..m.n_e() {
        let cross: f64 = photons.clone().map(|to| m.forward(0, g, to)).sum();
        let delta = (m.sigma_total[g] - m.sigma_transport[g]).max(0.0);
        let same: f64 = (0..m.n_e())
            .map(|to| m.forward(0, g, to) - if to == g { delta } else { 0.0 })
            .map(|v| v.max(0.0))
            .sum();
        let p = cross / (same + cross);
        // Too few expected on either side for a normal error bar.
        if !(p * n as f64 >= 10.0 && (1.0 - p) * n as f64 >= 10.0) {
            continue;
        }
        let made = (0..n)
            .filter(|_| {
                xs.sample_collision(g, material_id, TransportMode::Forward, &mut rng)
                    .kind
                    == CollisionKind::CrossSpeciesProduction
            })
            .count();
        let z = (made as f64 / n as f64 - p) / (p * (1.0 - p) / n as f64).sqrt();
        assert!(z.abs() < 5.0, "g{g}: photon share off by {z:.1}σ of {p:.4}");
        z2 += z * z;
        groups += 1;
    }
    assert!(groups > 50, "only {groups} groups checked");
    let chi2 = z2 / groups as f64;
    eprintln!("photon share of collisions: {groups} groups, mean z² {chi2:.2}");
    assert!(
        (chi2 - 1.0).abs() < 5.0 * (2.0 / groups as f64).sqrt(),
        "photon share of collisions: mean z² {chi2:.2} over {groups} groups"
    );
}
