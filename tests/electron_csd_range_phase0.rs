//! Phase 0 (CSD transpose, Option A): does the matrix-CSDA give the correct electron
//! range, and how does it depend on the electron group count?
//!
//! The per-group reciprocity diagnostic proved the matrix CSDA (CSD-off) is exactly
//! reciprocal; its only question is range fidelity. This drives the forward pencil-beam
//! range check for BOTH CSD modes so we can see, at a given library, whether the matrix
//! CSDA range ≈ ESTAR CSDA range (the Option-A gate). Point at a refined library with
//!   SRTC_MG_DIR=data/processed/jendl-5-e600 \
//!   cargo test --release --features geometry_3d --test electron_csd_range_phase0 -- --nocapture

#![cfg(feature = "geometry_3d")]

use std::path::Path;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::physics::PhysicsTables;
use srtc_rs::validation::electron_range_diag::{
    electron_range_in_al, slab_depth_dose_per_electron,
};

#[test]
#[ignore = "diagnostic: matrix-CSD (non-production) path vs ESTAR CSDA, printed only"]
fn electron_matrix_csd_range_vs_operator_split() {
    let dir_s = std::env::var("SRTC_MG_DIR").unwrap_or_else(|_| "data/processed/jendl-5".into());
    let dir = Path::new(&dir_s);
    if !dir.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: multigroup unavailable at {dir_s}");
        return;
    }
    let mg = MultigroupData::load(dir).expect("mg");
    let tables = PhysicsTables::load(dir).expect("tables");
    let n = 3000usize;

    eprintln!("\n# Electron CSDA range: matrix vs operator-split  [{dir_s}]");
    eprintln!(
        "{:>7} {:>12} | {:>18} {:>7} | {:>18} {:>7}",
        "E_MeV", "CSDA_mm", "op-split path_mm", "ratio", "matrix path_mm", "ratio"
    );
    for &e0 in &[0.5f64, 1.0, 2.0] {
        // al_cm generous vs CSDA range so stoppers are captured.
        let al_cm = 1.0;
        let op = electron_range_in_al(e0, false, n, al_cm, &mg, &tables).expect("op-split");
        let mx = electron_range_in_al(e0, true, n, al_cm, &mg, &tables).expect("matrix");
        let r_op = op.mean_stopped_path_mm / op.csda_range_mm;
        let r_mx = mx.mean_stopped_path_mm / mx.csda_range_mm;
        eprintln!(
            "{:>7.2} {:>12.4} | {:>18.4} {:>7.2} | {:>18.4} {:>7.2}",
            e0, op.csda_range_mm, op.mean_stopped_path_mm, r_op, mx.mean_stopped_path_mm, r_mx
        );
        assert!(op.csda_range_mm > 0.0);
    }
    eprintln!("(ratio → 1.0 means path matches ESTAR CSDA range. Gate: matrix ratio ≈ 1.)");

    // Forward dose-depth for both CSD modes (slab_depth_dose_per_electron reads the mode
    // from SRTC_DISABLE_E_CSD, so toggle it between calls). Gate: switching electrons to
    // matrix CSD must not regress the forward dose-depth shape.
    let e0 = 1.0f64;
    let depths_mm = [0.1f64, 0.3, 0.5, 1.0, 1.5];
    let nd = 4000usize;
    eprintln!("\n# Forward dose-depth (1 MeV e⁻, Al), per electron:");
    eprintln!(
        "{:>9} | {:>16} | {:>16} | {:>8}",
        "depth_mm", "op-split", "matrix", "mx/op"
    );
    for &d in &depths_mm {
        std::env::set_var("SRTC_DISABLE_E_CSD", "0");
        let op = slab_depth_dose_per_electron(e0, d / 10.0, 0.01, nd, &mg, &tables).unwrap();
        std::env::set_var("SRTC_DISABLE_E_CSD", "1");
        let mx = slab_depth_dose_per_electron(e0, d / 10.0, 0.01, nd, &mg, &tables).unwrap();
        std::env::remove_var("SRTC_DISABLE_E_CSD");
        let r = if op > 0.0 { mx / op } else { f64::NAN };
        eprintln!("{:>9.2} | {:>16.4e} | {:>16.4e} | {:>8.3}", d, op, mx, r);
    }
}
