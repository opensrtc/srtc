//! Adjoint regression guards — RUN THESE FIRST before any transport/multigroup change.
//!
//! Fast, asserting invariants distilled from the electron-adjoint investigation (see
//! `docs/ELECTRON_PHYSICS_HANDOFF.md`). They catch the specific classes of defect that
//! cost the most time to find:
//!   * a non-exact `t_adjoint = t_forwardᵀ` matrix transpose;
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

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::mc3d::mgxs::AnalyticXs;
use srtc_rs::mc3d::mgxs::CrossSections;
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

/// FUNDAMENTAL INVARIANT: the built adjoint transfer matrix is the exact transpose of the
/// forward one — `t_adjoint[l,a,b] == t_forward[l,b,a]`. Any build change that breaks this
/// silently breaks every adjoint result. (Promoted from the ignored `diag_*`.)
#[test]
fn matrix_t_adjoint_is_exact_transpose() {
    let Some(mg) = mg_dir() else { return };
    let m = &mg.materials[0]; // Al
    let n = m.n_total.min(80);
    let mut worst = 0.0_f64;
    for l in 0..=m.l_max {
        for a in 0..n {
            for b in 0..n {
                worst = worst.max((m.adjoint(l, a, b) - m.forward(l, b, a)).abs());
            }
        }
    }
    eprintln!("t_adjoint==t_forwardᵀ worst |Δ| = {worst:.3e}");
    assert!(
        worst < 1e-9,
        "t_adjoint is NOT the exact transpose (worst |Δ|={worst:.3e})"
    );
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

/// KNOWN OPEN BUG (root cause C): the operator-split electron CSD breaks the adjoint
/// transpose — `electron_reciprocity` shape_ratio drifts to ~0.6 by 0.3 mm (adjoint dose
/// GROWS with depth). This target test asserts the FIXED behaviour (shape_ratio ≈ 1 across
/// depth); it is `#[ignore]`d until the transposed-continuous-CSD fix lands, at which point
/// un-ignore it so the fix is guarded. Docs: `docs/CSD_TRANSPOSE_PHASE0.md`.
#[test]
#[ignore = "OPEN: CSD transpose (root cause C) not yet fixed — un-ignore when it lands"]
fn electron_reciprocity_shape_ratio_is_flat() {
    use srtc_rs::physics::PhysicsTables;
    use srtc_rs::validation::electron_reciprocity::electron_reciprocity_sweep;
    let Some(mg) = mg_dir() else { return };
    let dir = Path::new("data/processed/jendl-5");
    let tables = PhysicsTables::load(dir).expect("tables");
    let rows =
        electron_reciprocity_sweep(&mg, &tables, dir, 1.0, &[0.1, 0.3, 0.5], 0.01, 20_000, 7, 5)
            .expect("sweep");
    for r in &rows {
        assert!(
            (0.85..=1.15).contains(&r.shape_ratio),
            "shape_ratio {:.3} at {} mm not flat ~1 (CSD transpose still broken)",
            r.shape_ratio,
            r.shield_mm
        );
    }
}
