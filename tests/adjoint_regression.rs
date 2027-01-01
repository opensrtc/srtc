//! Adjoint regression guards — RUN THESE FIRST before any transport/multigroup change.
//!
//! Fast, asserting invariants distilled from the electron-adjoint investigation (see
//! `docs/ELECTRON_PHYSICS_HANDOFF.md`). They catch the specific classes of defect that
//! cost the most time to find:
//!   * an adjoint operator that is not the transpose of the forward matrix;
//!   * the forward/adjoint scatter-direction convention (out-scatter vs in-scatter);
//!   * a "mono" source that isn't actually mono (the `from_irene_fluence` single-point
//!     flat-source harness bug that mislabeled the whole reciprocity sweep);
//!   * a broken multi-group MC transpose (the volumetric reciprocity, cross-linked).
//!
//! Companion guards elsewhere: `test_reciprocity_multigroup_volumetric`
//! (`adjoint_verification.rs`, MC transpose) and `production_electron_backscatter_is_physical`
//! (`electron_backscatter.rs`, the operator-split-CSD energy/scatter coupling artifact).
//!
//!   cargo test --release --features geometry_3d --test adjoint_regression

#![cfg(feature = "geometry_3d")]

use std::path::Path;

use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use srtc_rs::adjoint::MultigroupData;
use srtc_rs::mc3d::mgxs::AnalyticXs;
use srtc_rs::mc3d::mgxs::{CrossSections, MultigroupXs};
use srtc_rs::mc3d::source::SourceSpectrum;
use srtc_rs::mc3d::{ParticleType, TransportMode};
use srtc_rs::physics::MaterialKind;

fn mg_dir() -> Option<MultigroupData> {
    let dir = Path::new("data/processed/jendl-5");
    if !dir.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("multigroup unavailable");
        return None;
    }
    Some(MultigroupData::load(dir).expect("mg"))
}

/// FUNDAMENTAL INVARIANT: the operator the adjoint tracker samples is the transpose of the
/// library's forward matrix. Per group, in every lepton and nucleon block: the adjoint
/// same-block and cross-block rates are the column sums of `t_forward` (the light-ion
/// columns are left out of every adjoint), and the sampled out-groups follow the column.
///
/// Comparing `t_adjoint` with `t_forward` would say nothing: the library stores only the
/// forward matrix and the reader derives the adjoint from it.
#[test]
fn adjoint_operator_is_the_transpose_of_the_forward_matrix() {
    let Some(mg) = mg_dir() else { return };
    let xs = MultigroupXs::for_coupled_all(&mg).expect("operator");
    for kind in [MaterialKind::Al, MaterialKind::Tungsten] {
        let id = kind.id() as usize;
        let m = mg.material(kind.id()).expect("material");
        let rho = xs.density_of(id);
        let end = m.alpha_base();
        let blocks = [
            (0, m.photon_base()),
            (m.photon_base(), m.hadron_base()),
            (m.hadron_base(), m.neutron_base()),
            (m.neutron_base(), end),
        ];
        // σ_t less the within-group transport correction, as the flight uses.
        let column = |from: usize, g: usize| -> f64 {
            let s = m.forward(0, from, g);
            if from == g {
                (s - (m.sigma_total[g] - m.sigma_transport[g]).max(0.0)).max(0.0)
            } else {
                s.max(0.0)
            }
        };
        let (mut rates, mut asymmetric) = (0usize, 0usize);
        for &(lo, hi) in &blocks {
            for g in lo..hi {
                let same: f64 = (lo..hi).map(|from| column(from, g)).sum();
                let all: f64 = (0..end).map(|from| column(from, g)).sum();
                let (got_same, got_cross) =
                    xs.reactive_macroscopic_cm1(g, id, TransportMode::Adjoint);
                let tol = 1e-9 * all.max(1e-12);
                assert!(
                    (got_same / rho - same).abs() < tol && (got_cross / rho - (all - same)).abs() < tol,
                    "{kind:?} g{g}: adjoint rates {:.6e} / {:.6e} vs forward column {same:.6e} / {:.6e}",
                    got_same / rho,
                    got_cross / rho,
                    all - same
                );
                let row: f64 = (lo..hi).map(|to| column(g, to)).sum();
                asymmetric += usize::from((row - same).abs() > 0.01 * same);
                rates += usize::from(all > 0.0);
            }
            // Sampled out-groups of a mid-block group against the column.
            let g = (lo + hi) / 2;
            let same: f64 = (lo..hi).map(|from| column(from, g)).sum();
            if same <= 0.0 {
                continue;
            }
            let n = 40_000usize;
            let mut seen = vec![0usize; m.n_total];
            let mut rng = ChaCha8Rng::seed_from_u64(g as u64);
            for _ in 0..n {
                seen[xs.sample_same_block_out_group(g, id, TransportMode::Adjoint, &mut rng)] += 1;
            }
            for (to, &k) in seen.iter().enumerate() {
                let p = if (lo..hi).contains(&to) {
                    column(to, g) / same
                } else {
                    0.0
                };
                let sd = (p * (1.0 - p) / n as f64).sqrt();
                assert!(
                    (k as f64 / n as f64 - p).abs() <= 5.0 * sd + 3.0 / n as f64,
                    "{kind:?} g{g}→{to}: sampled share {:.5}, column share {p:.5}",
                    k as f64 / n as f64
                );
            }
        }
        // Without these the loop could pass on empty blocks or a symmetric matrix.
        assert!(rates > 450, "{kind:?}: only {rates} groups with a rate");
        assert!(
            asymmetric > 100,
            "{kind:?}: rows and columns agree, a swap would pass"
        );
    }
}

/// CONVENTION GUARD: `sigma_scatter` is mode-aware — forward = OUT-scatter (row sum
/// `Σ_g' S[g→g']`), adjoint = IN-scatter (column sum `Σ_g' S[g'→g]`). Swapping these
/// silently transposes the survival biasing the wrong way. Checked on a known AnalyticXs.
#[test]
fn adjoint_scatter_is_in_scatter_forward_is_out_scatter() {
    // 3-group scatter matrix S[from][to]; asymmetric so row≠col sums.
    let scatter = vec![
        vec![0.1, 0.4, 0.0],
        vec![0.0, 0.2, 0.3],
        vec![0.05, 0.0, 0.25],
    ];
    let sigma_t = vec![1.0, 1.0, 1.0];
    let xs = AnalyticXs::new(sigma_t, scatter.clone(), vec![3.0, 2.0, 1.0]);
    for g in 0..3 {
        let out: f64 = (0..3).map(|to| scatter[g][to]).sum(); // row g
        let inn: f64 = (0..3).map(|from| scatter[from][g]).sum(); // column g
        let fwd = xs.sigma_scatter(g, 1, TransportMode::Forward);
        let adj = xs.sigma_scatter(g, 1, TransportMode::Adjoint);
        assert!(
            (fwd - out).abs() < 1e-12,
            "g{g}: forward σ_s {fwd} != out-scatter {out}"
        );
        assert!(
            (adj - inn).abs() < 1e-12,
            "g{g}: adjoint σ_s {adj} != in-scatter {inn}"
        );
    }
}

/// HARNESS-BUG GUARD: a "mono" source must populate exactly ONE energy group. The
/// `from_irene_fluence`-with-a-single-point path silently produced a FLAT 1 keV–100 MeV
/// source (its interpolator clamps to the point value at every energy), which mislabeled
/// the entire electron reciprocity sweep. `mono_per_history` must be a true line source.
#[test]
fn mono_per_history_is_truly_mono() {
    let Some(mg) = mg_dir() else { return };
    let al = mg.material(MaterialKind::Al.id()).expect("al");
    for &e0 in &[0.5f64, 1.0, 5.0] {
        let src = SourceSpectrum::mono_per_history(al, e0, ParticleType::Electron, None);
        let nonzero = src.current.iter().filter(|&&v| v > 0.0).count();
        assert_eq!(
            nonzero, 1,
            "mono {e0} MeV source populated {nonzero} groups (expected exactly 1 — is this the \
             flat-source harness bug?)"
        );
    }
}
