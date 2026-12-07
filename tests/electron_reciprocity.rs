//! Forward↔adjoint electron dose-depth reciprocity smoke test.
//!
//! Runs the matched-geometry sweep and prints the table. The forward/adjoint
//! ratio should be ≈ constant across depth (reciprocity of the transpose);
//! a depth-dependent drift flags an adjoint problem. Run with:
//!   cargo test --release --features geometry_3d --test electron_reciprocity -- --nocapture

#![cfg(feature = "geometry_3d")]

use std::path::Path;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::physics::PhysicsTables;
use srtc_rs::validation::electron_reciprocity::{
    electron_reciprocity_sweep, format_reciprocity_table,
};

#[test]
#[ignore = "diagnostic: prints forward/adjoint ratios, asserts only dose > 0 (gate: adjoint_regression::electron_reciprocity_shape_ratio_is_flat)"]
fn electron_forward_adjoint_reciprocity_smoke() {
    let dir = Path::new("data/processed/jendl-5");
    if !dir.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: production multigroup unavailable");
        return;
    }
    let mut mg = MultigroupData::load(dir).expect("mg");
    // Diagnostic (SRTC_ZERO_BREMS=1): zero the electron→photon brems cross-block so the
    // electron stays a pure single-species multigroup. If reciprocity then holds
    // (shape_ratio→1), the electron adjoint over-prediction is the cross-species
    // (electron↔photon) transpose; if it still drifts, brems is not the cause.
    if std::env::var("SRTC_ZERO_BREMS")
        .map(|v| v == "1")
        .unwrap_or(false)
    {
        for m in mg.materials.iter_mut() {
            *m = std::sync::Arc::new(srtc_rs::mc3d::mgxs::zero_electron_brems(m));
        }
        eprintln!("[SRTC_ZERO_BREMS] electron→photon brems zeroed");
    }
    let tables = PhysicsTables::load(dir).expect("tables");

    let e0_mev = 1.0;
    let depths_mm = [0.1, 0.3, 0.5, 1.0, 2.0];
    let rows =
        electron_reciprocity_sweep(&mg, &tables, dir, e0_mev, &depths_mm, 0.01, 20_000, 7, 5)
            .expect("reciprocity sweep");

    eprintln!("\n{}", format_reciprocity_table(&rows, e0_mev));

    for r in &rows {
        assert!(
            r.fwd_si_mev.is_finite() && r.adj_rad.is_finite(),
            "non-finite dose at {} mm",
            r.shield_mm
        );
        assert!(r.fwd_si_mev > 0.0, "forward Si dose must be positive");
        assert!(r.adj_rad > 0.0, "adjoint dose must be positive");
    }
}
