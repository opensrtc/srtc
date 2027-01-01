//! Pin the xs_sample electron stopping table to the committed NIST ESTAR
//! reference (`data/fixtures/estar_electron_stopping.csv`).
//!
//! xs_sample is an engineering fixture, not what production transports on:
//! the production libraries' stopping is checked in `xs_reference_nist`.
//!
//! Resolves the ESTAR cross-check queued in `docs/ADJOINT_FIX_STRATEGY.md`
//! (Phase 3h side finding): the table is NOT "~20% above NIST totals" — that
//! reading came from garbled reference values in the diagnostic probe. The
//! xs_sample rows are the NIST ESTAR **total** (collision + radiative)
//! stopping power to 4 digits for Al/Si/Fe/W at every tabulated energy.
//!
//! Total (not collision-only) is the intended semantic everywhere the table
//! is consumed:
//! - 1D forward MC: `split_continuous_loss` divides the total into collision
//!   and radiative shares; brems photons are emitted as *weighted* secondaries
//!   carrying the radiative budget, and the primary is never decremented at
//!   the emission itself.
//! - 3D multigroup: the CSD/slowdown channel is the only electron energy-loss
//!   channel (the brems block is production-only, `matrices.rs`), so it must
//!   carry the radiative share of the mean energy-loss rate as well.
//!
//! If anyone swaps this table to collision-only without simultaneously making
//! brems events decrement the primary, electron ranges go long by the
//! radiation-yield fraction (1.4% @1 MeV to 17% @10 MeV in Al, far more in W)
//! — this test makes that mistake loud.

use std::collections::HashMap;

const ESTAR: &str = "data/fixtures/estar_electron_stopping.csv";
const XS_SAMPLE: &str = "data/xs_sample/stopping_power.csv";

/// (material, energy_keV) → (collision, radiative, total). Energy is keyed in
/// integer keV to make exact-grid matching robust against float formatting.
fn load_estar() -> HashMap<(String, i64), (f64, f64, f64)> {
    let text = std::fs::read_to_string(ESTAR).expect("committed ESTAR reference");
    let mut out = HashMap::new();
    for line in text.lines() {
        if line.starts_with('#') || line.starts_with("material") || line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        assert!(f.len() >= 5, "malformed ESTAR row: {line}");
        let e_mev: f64 = f[1].parse().unwrap();
        out.insert(
            (f[0].to_string(), (e_mev * 1000.0).round() as i64),
            (
                f[2].parse().unwrap(),
                f[3].parse().unwrap(),
                f[4].parse().unwrap(),
            ),
        );
    }
    assert!(out.len() > 300, "ESTAR reference unexpectedly small");
    out
}

#[test]
fn xs_sample_electron_stopping_is_estar_total() {
    let estar = load_estar();
    let text = std::fs::read_to_string(XS_SAMPLE).expect("xs_sample stopping table");
    let mut checked = 0usize;
    let mut worst: (f64, String) = (0.0, String::new());
    for line in text.lines().skip(1) {
        let f: Vec<&str> = line.split(',').collect();
        if f.len() < 4 || f[0] != "electron" {
            continue;
        }
        let material = f[1];
        if !matches!(material, "Al" | "Si" | "Fe" | "W") {
            continue; // SS/PE/Water rows are coarse sample data, not ESTAR grid
        }
        let e_mev: f64 = f[2].parse().unwrap();
        let dedx: f64 = f[3].parse().unwrap();
        let key = (material.to_string(), (e_mev * 1000.0).round() as i64);
        let Some(&(col, _rad, total)) = estar.get(&key) else {
            panic!("xs_sample {material} {e_mev} MeV has no exact ESTAR grid match");
        };
        let ratio = dedx / total;
        if (ratio - 1.0).abs() > worst.0 {
            worst = ((ratio - 1.0).abs(), format!("{material} {e_mev} MeV"));
        }
        assert!(
            (ratio - 1.0).abs() < 5.0e-3,
            "{material} {e_mev} MeV: xs_sample {dedx} vs ESTAR total {total} (ratio {ratio:.4}) — \
             the table must stay pinned to ESTAR TOTAL stopping (see file docs)"
        );
        // Guard the semantic, not just the value: above ~2 MeV the radiative
        // share is large enough that total and collision are cleanly separated;
        // a collision-only regression would trip this even within loose bands.
        if e_mev >= 2.0 {
            assert!(
                dedx > col * 1.01,
                "{material} {e_mev} MeV: xs_sample {dedx} looks like COLLISION-only \
                 (ESTAR collision {col}, total {total}) — radiative share missing"
            );
        }
        checked += 1;
    }
    assert!(
        checked >= 90,
        "expected ≥90 electron rows checked across Al/Si/Fe/W, got {checked}"
    );
    eprintln!(
        "checked {checked} rows; worst |ratio-1| = {:.2e} at {}",
        worst.0, worst.1
    );
}

/// The proton rows of the same file are PSTAR-anchored (fixed in the proton
/// stopping campaign); spot-pin a few Al anchors so a bulk regeneration of the
/// CSV cannot silently regress them either.
#[test]
fn xs_sample_proton_al_anchors_hold() {
    let text = std::fs::read_to_string(XS_SAMPLE).expect("xs_sample stopping table");
    let mut rows: HashMap<i64, f64> = HashMap::new();
    for line in text.lines().skip(1) {
        let f: Vec<&str> = line.split(',').collect();
        if f.len() >= 4 && f[0] == "proton" && f[1] == "Al" {
            let e: f64 = f[2].parse().unwrap();
            rows.insert((e * 1000.0).round() as i64, f[3].parse().unwrap());
        }
    }
    // NIST PSTAR aluminum total stopping anchors [MeV cm²/g].
    for (kev, expect) in [(1000, 172.0), (10_000, 33.76), (100_000, 5.678)] {
        let got = rows
            .get(&kev)
            .unwrap_or_else(|| panic!("missing proton Al row at {kev} keV"));
        assert!(
            // The rows are PSTAR copied to four digits (exact today, 2026-11-28);
            // 0.5% matches the electron check above. The old 2% would let a
            // regenerated table drift by more than the PSTAR uncertainty.
            (got / expect - 1.0).abs() < 5.0e-3,
            "proton Al {kev} keV: {got} vs PSTAR {expect}"
        );
    }
}
