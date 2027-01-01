//! Scattering-angle checks of production [`MultigroupXs`] against real HDF5.
//!
//! The adjoint hadron collision samples the library's Legendre moments (until
//! PR #106 it was isotropic), and forward photon and neutron scatter is not
//! isotropic. The value of the forward cosines is gated in
//! `forward_3d_angular_distributions`.

#![cfg(feature = "geometry_3d")]

use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use srtc_rs::adjoint::MultigroupData;
use srtc_rs::mc3d::mgxs::{CrossSections, MultigroupXs};
use srtc_rs::mc3d::TransportMode;
use srtc_rs::physics::{MaterialKind, ParticleKind};

fn skip_without_data() -> bool {
    let data = std::path::Path::new("data/processed/jendl-5");
    if !data.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!(
            "skip scatter_angular_validation: missing {}",
            data.display()
        ));
        true
    } else {
        false
    }
}

/// Adjoint proton collisions at reaction energies scatter through the angles of
/// the transposed transfers: the sampled mean cosine is Σ T1 / Σ T0 over the
/// forward column. The within-group and slowing-down neighbour elements, which
/// production carries continuously, are left out (at 1.4 MeV the neighbour is
/// 99.999% of the column). Isotropic gives 0, straight ahead 1.
#[test]
fn adjoint_hadron_cosines_follow_the_forward_columns() {
    if skip_without_data() {
        return;
    }
    let mg = MultigroupData::load(std::path::Path::new("data/processed/jendl-5")).expect("mg");
    let xs = MultigroupXs::for_species(&mg, ParticleKind::Proton).expect("proton xs");
    for (kind, e_mev) in [
        (MaterialKind::Al, 30.0),
        (MaterialKind::Al, 100.0),
        (MaterialKind::Tungsten, 50.0),
    ] {
        let id = kind.id() as usize;
        let m = mg.material(kind.id()).expect("material");
        let g = xs.group_of_energy_for(e_mev, ParticleKind::Proton);
        let (mut t0, mut t1) = (0.0, 0.0);
        for from in m.hadron_base()..g - 1 {
            let s = m.forward(0, from, g);
            if s > 0.0 {
                t0 += s;
                t1 += m.forward(1, from, g);
            }
        }
        let want = t1 / t0;
        let mut rng = ChaCha8Rng::seed_from_u64(55);
        let n = 40_000;
        let (mut sum, mut sum2) = (0.0, 0.0);
        for _ in 0..n {
            let to = xs
                .sample_same_block_out_group_except(
                    g,
                    &[g - 1, g],
                    id,
                    TransportMode::Adjoint,
                    &mut rng,
                )
                .expect("a reaction column");
            let mu = xs.sample_transfer_mu(g, to, id, TransportMode::Adjoint, &mut rng);
            assert!((-1.0..=1.0).contains(&mu));
            sum += mu;
            sum2 += mu * mu;
        }
        let mean = sum / n as f64;
        let sem = ((sum2 / n as f64 - mean * mean) / n as f64).sqrt();
        eprintln!("adjoint p {kind:?} {e_mev} MeV: ⟨μ⟩ {mean:.4} ± {sem:.4}, library {want:.4}");
        assert!(
            (mean - want).abs() < 0.01 + 4.0 * sem,
            "adjoint p {kind:?} {e_mev} MeV: sampled ⟨μ⟩ {mean:.4} ± {sem:.4}, library {want:.4}"
        );
        assert!(
            want > 0.1 && want < 0.95,
            "{kind:?} {e_mev} MeV: library mean {want:.3} cannot tell the sampling modes apart"
        );
    }
}

/// Forward-mode photon and neutron scattering must NOT be isotropic.
///
/// Both were, and both for reasons that had stopped being true:
///
/// * **Photons** — `sample_mu_from_transfer` returned `sample_mu_isotropic` for
///   every transfer out of the photon block, justified by "the multigroup model
///   omits photoelectric absorption". It does not: the photon block adds
///   photoelectric and pair to `sigma_total` but only Compton to
///   `sigma_scatter`, so photon weight already falls at every collision. The
///   override was discarding the Klein–Nishina moments the library stores.
/// * **Neutrons** — the elastic *downscatter* transfer was deposited with μ = 0
///   (isotropic moments) at build time, so there was nothing for the runtime
///   Legendre sampler to find, whatever MF4 said.
///
/// Measured as ⟨μ⟩ over sampled collisions. Isotropic gives 0 to within
/// sampling error; these thresholds are deliberately well clear of it.
#[test]
fn forward_photon_and_neutron_scatter_are_anisotropic() {
    if skip_without_data() {
        return;
    }
    // The A/B override would make this test measure the other path.
    assert!(
        std::env::var("SRTC_PHOTON_ISO_SCATTER").is_err(),
        "unset SRTC_PHOTON_ISO_SCATTER to run this test"
    );
    let data = MultigroupData::load(std::path::Path::new("data/processed/jendl-5"))
        .expect("load multigroup library");
    let mat = MaterialKind::Al.id() as usize;

    for (species, e_mev, floor) in [
        (ParticleKind::Photon, 5.0, 0.15),
        (ParticleKind::Neutron, 20.0, 0.03),
    ] {
        let xs = MultigroupXs::for_species(&data, species).expect("build species operator");
        let group = xs.group_of_energy_for(e_mev, species);
        let mut rng = ChaCha8Rng::seed_from_u64(20260808);
        let n = 20_000;
        let mut sum = 0.0;
        for _ in 0..n {
            sum += xs
                .sample_collision(group, mat, TransportMode::Forward, &mut rng)
                .mu;
        }
        let mean_mu = sum / n as f64;
        assert!(
            mean_mu > floor,
            "{species:?} at {e_mev} MeV: ⟨μ⟩ = {mean_mu:.4}, expected > {floor}. \
             A value near zero means forward scattering has gone back to isotropic."
        );
    }
}
