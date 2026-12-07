//! Per-group electron forward↔adjoint reciprocity instrumentation.
//!
//! The scalar `electron_reciprocity` sweep shows the adjoint under-attenuates with depth
//! but not *which energies* break. This decomposes both legs by the detector/response
//! group and prints the per-group adjoint/forward dose ratio at each depth. Reciprocity
//! demands each cell == 1; the group whose ratio climbs with depth localizes the
//! real-electron-XS feature responsible for the over-prediction (see
//! docs/ELECTRON_ADJOINT_OVERPREDICTION.md — every clean AnalyticXs toy is reciprocal, so
//! the break is a real-XS band this instrumentation is meant to name).
//!
//!   cargo test --release --features geometry_3d --test electron_reciprocity_per_group -- --nocapture

#![cfg(feature = "geometry_3d")]

use std::path::Path;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::physics::PhysicsTables;
use srtc_rs::validation::electron_reciprocity::{
    electron_reciprocity_per_group, format_per_group_table,
};

#[test]
#[ignore = "diagnostic: prints per-group forward/adjoint ratios, asserts only shapes"]
fn electron_reciprocity_per_group_diagnostic() {
    let dir = Path::new("data/processed/jendl-5");
    if !dir.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: production multigroup unavailable");
        return;
    }
    let mg = MultigroupData::load(dir).expect("mg");
    let tables = PhysicsTables::load(dir).expect("tables");

    // Depths kept well inside the ~2 mm CSDA range of a 1 MeV e⁻ in Al, so the dose
    // stays measurable and the per-group ratios aren't noise from a collapsed signal.
    let e0_mev = 1.0;
    let depths_mm = [0.05, 0.1, 0.2, 0.35, 0.5];
    let histories: usize = std::env::var("SRTC_PG_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(8_000);
    let pg =
        electron_reciprocity_per_group(&mg, &tables, dir, e0_mev, &depths_mm, 0.01, histories, 7)
            .expect("per-group reciprocity");

    // Raw per-group dump (unfiltered) so the actual fwd/adj structure is visible.
    eprintln!("\n# RAW per-group fwd / adj contributions (group, E_mev, [fwd,adj] per depth)");
    eprint!("group  E_mev   ");
    for d in &pg.depths_mm {
        eprint!("| {d:>5.2}mm fwd     adj    ");
    }
    eprintln!();
    for g in 0..pg.energies_mev.len() {
        let any = pg
            .fwd
            .iter()
            .chain(pg.adj.iter())
            .any(|row| row.get(g).copied().unwrap_or(0.0) > 0.0);
        if !any {
            continue;
        }
        eprint!("{:>4}  {:>7.4} ", g, pg.energies_mev[g]);
        for d in 0..pg.depths_mm.len() {
            eprint!(
                "| {:>9.3e} {:>9.3e} ",
                pg.fwd[d].get(g).copied().unwrap_or(0.0),
                pg.adj[d].get(g).copied().unwrap_or(0.0)
            );
        }
        eprintln!();
    }
    eprintln!("\n{}", format_per_group_table(&pg, 0.02));

    // Sanity: at the shallowest depth the per-group ratio should already be near 1
    // (little attenuation), and the arrays are well-formed.
    assert_eq!(pg.fwd.len(), depths_mm.len());
    assert_eq!(pg.adj.len(), depths_mm.len());
    assert_eq!(pg.energies_mev.len(), pg.fwd[0].len());
    for row in pg.fwd.iter().chain(pg.adj.iter()) {
        for &c in row {
            assert!(
                c.is_finite() && c >= 0.0,
                "non-finite/negative contribution"
            );
        }
    }
}
