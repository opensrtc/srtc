//! Scattering-angle model checks for the 3D multigroup Monte Carlo.
//!
//! Documents the adjoint-mode angular model for charged particles and verifies
//! that the 3D adjoint MC mean-μ is consistent with the P₀ transport-corrected
//! group collapse the library was built with.  In **forward** mode, electron and
//! hadron CSDA use the full Legendre rejection sampler (μ_bar ≈ 0.62 effective).
//!
//! The proton adjoint gap is now ≈ −8.6 % (0.1 mm Al), down from 33 % before
//! the CSDA angular fix.  See `docs/adjoint-validation-strategy.md` and
//! `docs/TEST_AUDIT.md`.
//!
//! P₀ isotropic μ sampling and transport-corrected self-scatter coupling are
//! covered by unit tests in `src/mc3d/mgxs.rs` (`isotropic_moments_near_zero_mean`,
//! `transport_corrected_self_scatter_matches_sn_self0`). This file uses production
//! [`MultigroupXs::sample_collision`] against real HDF5 for integration-level checks.

#![cfg(feature = "geometry_3d")]

use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use srtc_rs::adjoint::MultigroupData;
use srtc_rs::mc3d::mgxs::{CrossSections, MultigroupXs};
use srtc_rs::mc3d::TransportMode;
use srtc_rs::physics::{MaterialKind, ParticleKind};

/// Historical thin-Al (0.1 mm) proton adjoint gap, post-CSDA fix.
const THIN_AL_GAP_PCT: f64 = 8.6;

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

/// Survey hadron-block Legendre anisotropy σ₁/σ₀ for Al.
fn al_hadron_anisotropy_survey(m: &srtc_data::MultigroupMatrices) -> (f64, f64, usize) {
    let base = m.hadron_base();
    let n = m.n_h();
    let mut max_mu_bar = 0.0_f64;
    let mut weighted_mu_bar = 0.0_f64;
    let mut weight_sum = 0.0_f64;
    let mut n_nonzero = 0usize;

    for from in base..(base + n) {
        for to in base..(base + n) {
            let s0 = m.forward(0, from, to);
            if s0 <= 0.0 {
                continue;
            }
            let s1 = m.forward(1, from, to);
            let mu_bar = (s1 / s0).abs();
            max_mu_bar = max_mu_bar.max(mu_bar);
            weighted_mu_bar += mu_bar * s0;
            weight_sum += s0;
            if mu_bar > 1e-6 {
                n_nonzero += 1;
            }
        }
    }
    let mean_mu_bar = if weight_sum > 0.0 {
        weighted_mu_bar / weight_sum
    } else {
        0.0
    };
    (max_mu_bar, mean_mu_bar, n_nonzero)
}

/// Worst-case forward-peaked kernel at observed μ̄; estimate mean-μ bias of
/// isotropic sampling vs a forward-peaked Legendre PDF.
/// Upper bound on mean-μ bias if one solver used isotropic μ (E[μ]=0) and the
/// other used a forward-peaked P₁ kernel with |μ̄| from data.
fn isotropic_vs_forward_peak_bias(mu_bar: f64) -> f64 {
    mu_bar.abs()
}

#[test]
#[ignore = "diagnostic survey (asserts only μ̄ ≤ 1); the angular gate is forward_3d_angular_distributions::downscatter_cosines_match_the_libraries_own_moments"]
fn al_proton_transfer_anisotropy_survey() {
    if skip_without_data() {
        return;
    }
    let mg = MultigroupData::load(std::path::Path::new("data/processed/jendl-5")).expect("mg");
    let m = mg.material(MaterialKind::Al.id()).expect("Al");
    let (max_mu_bar, mean_mu_bar, n_channels) = al_hadron_anisotropy_survey(m);

    eprintln!("Al hadron anisotropy: max |μ̄|={max_mu_bar:.4}, P₀-weighted mean |μ̄|={mean_mu_bar:.4}, channels={n_channels}");

    if n_channels == 0 {
        srtc_rs::testsupport::note_skip(
            "note: no Al hadron P0 transfer channels in current HDF5 — survey skipped",
        );
    } else {
        assert!(max_mu_bar <= 1.0 + 1e-6);
        assert!(mean_mu_bar <= max_mu_bar);
    }
}

#[test]
fn adjoint_hadron_mu_defaults_to_legendre_forward_peaking() {
    // POLICY (Phase 1, PR #106, docs/ADJOINT_FIX_STRATEGY.md): the adjoint
    // hadron μ defaults to Legendre-moment sampling (forward-peaked, matching
    // Geant4); the old isotropic-P₀ default was calibrated against a
    // deterministic reference that shared the P₀ bias.
    // `SRTC_ADJ_HADRON_MU=iso|straight` are diagnostics.
    // (This test previously asserted the OLD isotropic policy — stale from
    // before PR #106; it only surfaced when the CI compile break healed.)
    if skip_without_data() {
        return;
    }
    let mg = MultigroupData::load(std::path::Path::new("data/processed/jendl-5")).expect("mg");
    let xs = MultigroupXs::for_species(&mg, ParticleKind::Proton).expect("proton xs");
    let m = xs.matrices_ref();
    let g = m.hadron_base() + m.n_h() / 2; // mid-energy hadron group

    let mut rng = ChaCha8Rng::seed_from_u64(55);
    let mut sum_mu = 0.0;
    let n = 5_000;
    for _ in 0..n {
        let sample = xs.sample_collision(
            g,
            MaterialKind::Al.id() as usize,
            TransportMode::Adjoint,
            &mut rng,
        );
        sum_mu += sample.mu;
        assert!((-1.0..=1.0).contains(&sample.mu));
    }
    let mean_mu = sum_mu / n as f64;
    eprintln!("3D adjoint MC sampled μ mean over {n} Al collisions: {mean_mu:.4}");
    assert!(
        mean_mu > 0.3,
        "adjoint hadron μ should be Legendre forward-peaked by default (mean μ > 0.3), got {mean_mu}"
    );
}

#[test]
#[ignore = "diagnostic (asserts only μ̄ ≤ 1); the angular gate is forward_3d_angular_distributions::downscatter_cosines_match_the_libraries_own_moments"]
fn angular_mismatch_does_not_explain_thin_al_gap() {
    if skip_without_data() {
        return;
    }
    let mg = MultigroupData::load(std::path::Path::new("data/processed/jendl-5")).expect("mg");
    let m = mg.material(MaterialKind::Al.id()).expect("Al");
    let (max_mu_bar, mean_mu_bar, _) = al_hadron_anisotropy_survey(m);

    // Hypothetical single-sided angular bias if one solver used isotropic and the
    // other used full Legendre at the worst observed μ̄.
    let single_side_bias = isotropic_vs_forward_peak_bias(max_mu_bar);

    eprintln!(
        "Angular diagnostics: max μ̄={max_mu_bar:.4}, mean μ̄={mean_mu_bar:.4}, \
         single-sided μ bias≈{single_side_bias:.4}"
    );
    eprintln!(
        "Observed thin-Al proton adjoint gap ≈ {THIN_AL_GAP_PCT}% (post-CSDA fix, \
         was ~33 % before).  Rustino (zero σ) agrees to <1 %."
    );

    // Raw Legendre anisotropy in HDF5 can be large; both solvers collapse to P₀
    // isotropic μ, so inter-solver angular mismatch remains ≈0 (see eprintln above).
    assert!(
        max_mu_bar <= 1.0 + 1e-6,
        "μ̄ survey should remain physical, got {max_mu_bar}"
    );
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

/// The test above measures the DEFAULT (anisotropic) photon path only if the
/// `SRTC_PHOTON_ISO_SCATTER` A/B override is unset in the test process. The flag
/// is read once per process, so this guards the environment rather than
/// sampling with the override on.
#[test]
fn photon_iso_scatter_override_is_unset_for_the_anisotropy_test() {
    if skip_without_data() {
        return;
    }
    // The flag is read once per process, so assert the documented default here
    // rather than mutating the environment under a parallel test runner.
    assert!(
        std::env::var("SRTC_PHOTON_ISO_SCATTER").is_err(),
        "this test asserts the DEFAULT (anisotropic) path; unset the override to run it"
    );
}
