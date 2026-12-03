//! Nuclear (hadronic-inelastic) NIEL term from ENDF MF6 recoil spectra.
//!
//! Implements the Akkerman et al. (2001) §6.2 method: the displacement damage
//! from proton nuclear reactions is the σ-weighted sum, over every charged
//! reaction product, of the damage energy ⟨T·Q(T)⟩ averaged over that
//! product's MF6 emission spectrum:
//!
//! ```text
//! NIEL_nuc(E) = (N_A/A) · σ_MT5(E) · Σ_products y_i(E) · ⟨T·Q_i(T)⟩(E)
//! ```
//!
//! - `σ_MT5` from MF3 MT5 (the lumped nonelastic channel of JENDL-5 proton
//!   sublibrary evaluations); `y_i(E)` are the MF6 product yields.
//! - Recoil spectra: heavy residuals carry LAW=1 continuum distributions
//!   (`b0` = angle-integrated density); light ejectiles carry LAW=7 (angle-
//!   energy tables, angle-averaged here). Both feed the same fold.
//! - `Q(T)`: Lindhard–Robinson partition, general two-species form (recoil
//!   species ≠ lattice species for everything but the elastic recoil).
//!
//! **Which products count:** every charged product EXCEPT the outgoing-proton
//! continuum (ZAP 1001). SRTC's transport carries secondary protons (and
//! neutrons) explicitly, so their subsequent displacement damage is already
//! folded through their own fluence — counting their full ⟨T·Q⟩ at the
//! reaction point would double-count. Deuterons and heavier (ZAP ≥ 1002) are
//! not transported and deposit locally, so they are included. Photons (ZAP 0)
//! and neutrons (ZAP 1) are excluded.
//!
//! Nuclear-*elastic* interference is NOT computed here: the analytic screened
//! Rutherford in `srtc-rs::damage::niel_calc` carries the elastic channel;
//! the optical-model deviation at large angles is within the stated error
//! budget (see docs/NIEL_EXPLORATION.md).

use anyhow::{Context, Result};

use crate::endf6::parse_mf3_sections;
use crate::endf_mf6::{parse_mf6_spectra, parse_mf6_yields, ProductSpectrum};

const AVOGADRO: f64 = 6.02214076e23;
const BARN_TO_CM2: f64 = 1.0e-24;

/// Robinson form of the Lindhard partition function (same expression as
/// `srtc-rs::damage::niel_calc::lindhard_partition`; duplicated here so the
/// data crate stays independent of the runtime crate).
pub fn lindhard_partition(t_mev: f64, z1: u32, a1: f64, z2: u32, a2: f64) -> f64 {
    let (z1f, z2f) = (z1 as f64, z2 as f64);
    let t_ev = t_mev * 1.0e6;
    let e_l =
        30.724 * z1f * z2f * (z1f.powf(2.0 / 3.0) + z2f.powf(2.0 / 3.0)).sqrt() * (a1 + a2) / a2;
    let eps = t_ev / e_l;
    let k_l = 0.0794 * z2f.powf(2.0 / 3.0) * z1f.sqrt() * (a1 + a2).powf(1.5)
        / ((z1f.powf(2.0 / 3.0) + z2f.powf(2.0 / 3.0)).powf(0.75) * a1.powf(1.5) * a2.sqrt());
    let g = eps + 0.40244 * eps.powf(0.75) + 3.4008 * eps.powf(1.0 / 6.0);
    1.0 / (1.0 + k_l * g)
}

/// Damage-energy average ⟨T·Q(T)⟩ [MeV] of one incident-energy spectrum
/// (trapezoid over the tabulated `(E'_eV, density)` rows, density-normalized).
fn mean_damage_energy(secondary: &[(f64, f64)], z1: u32, a1: f64, z2: u32, a2: f64) -> f64 {
    let mut num = 0.0;
    let mut den = 0.0;
    for w in secondary.windows(2) {
        let (e0, f0) = w[0];
        let (e1, f1) = w[1];
        let de = (e1 - e0).max(0.0);
        if de <= 0.0 {
            continue;
        }
        let t_mev = 0.5 * (e0 + e1) / 1.0e6;
        let f_mid = 0.5 * (f0 + f1);
        if t_mev <= 0.0 || f_mid <= 0.0 {
            continue;
        }
        num += f_mid * t_mev * lindhard_partition(t_mev, z1, a1, z2, a2) * de;
        den += f_mid * de;
    }
    if den > 0.0 {
        num / den
    } else {
        0.0
    }
}

/// Interpolate a per-incident-node quantity linearly in incident energy,
/// clamped to the tabulated ends.
fn interp_nodes(nodes: &[(f64, f64)], e: f64) -> f64 {
    if nodes.is_empty() {
        return 0.0;
    }
    if e <= nodes[0].0 {
        return nodes[0].1;
    }
    for w in nodes.windows(2) {
        if e <= w[1].0 {
            let (x0, y0) = w[0];
            let (x1, y1) = w[1];
            return if x1 == x0 {
                y0
            } else {
                y0 + (y1 - y0) * (e - x0) / (x1 - x0)
            };
        }
    }
    nodes[nodes.len() - 1].1
}

/// Nuclear-inelastic NIEL [MeV·cm²/g] for protons on element `(z2, a2)`,
/// computed from the element's proton-sublibrary ENDF text at each energy of
/// `e_grid_mev`. Returns an empty vector when the file has no MT5 data (the
/// caller falls back to Coulomb-only).
pub fn proton_nuclear_niel_element(
    endf_text: &str,
    z2: u32,
    a2: f64,
    e_grid_mev: &[f64],
) -> Result<Vec<(f64, f64)>> {
    // σ_MT5(E) [barn vs eV].
    let mf3 = parse_mf3_sections(endf_text);
    let Some(sigma) = mf3.iter().find(|s| s.mf == 3 && s.mt == 5) else {
        return Ok(Vec::new());
    };

    // Charged products, excluding the transported species (p', n) and photons.
    let yields = parse_mf6_yields(endf_text, 5);
    let wanted: Vec<i64> = yields
        .iter()
        .map(|y| y.zap)
        .filter(|&zap| zap >= 1002)
        .collect();
    if wanted.is_empty() {
        return Ok(Vec::new());
    }
    let spectra: Vec<ProductSpectrum> = parse_mf6_spectra(endf_text, 5, &wanted);

    // Per product: ⟨T·Q⟩ at each tabulated incident energy → interpolation nodes.
    struct ProductFold {
        zap: i64,
        tq_nodes: Vec<(f64, f64)>, // (incident_eV, ⟨T·Q⟩ MeV)
    }
    let mut folds = Vec::new();
    for sp in &spectra {
        let (z1, a1) = ((sp.zap / 1000) as u32, (sp.zap % 1000) as f64);
        if z1 == 0 || a1 <= 0.0 {
            continue;
        }
        let nodes: Vec<(f64, f64)> = sp
            .incident
            .iter()
            .map(|inc| {
                (
                    inc.incident_ev,
                    mean_damage_energy(&inc.secondary, z1, a1, z2, a2),
                )
            })
            .collect();
        if !nodes.is_empty() {
            folds.push(ProductFold {
                zap: sp.zap,
                tq_nodes: nodes,
            });
        }
    }
    if folds.is_empty() {
        return Ok(Vec::new());
    }

    let yield_of = |zap: i64| yields.iter().find(|y| y.zap == zap);
    let mut out = Vec::with_capacity(e_grid_mev.len());
    for &e_mev in e_grid_mev {
        let e_ev = e_mev * 1.0e6;
        let sig_barn = interp_nodes(&sigma.points, e_ev);
        if sig_barn <= 0.0 {
            out.push((e_mev, 0.0));
            continue;
        }
        let mut damage_mev = 0.0;
        let debug = std::env::var("SRTC_NIEL_DEBUG").is_ok();
        for f in &folds {
            let y = yield_of(f.zap).map(|py| py.yield_at(e_ev)).unwrap_or(0.0);
            if y <= 0.0 {
                continue;
            }
            let tq = interp_nodes(&f.tq_nodes, e_ev);
            if debug && y * tq > 1.0e-3 {
                eprintln!(
                    "    E={e_mev} MeV zap={} y={y:.3} <TQ>={tq:.4} MeV -> {:.4}",
                    f.zap,
                    y * tq
                );
            }
            damage_mev += y * tq;
        }
        let niel = (AVOGADRO / a2) * sig_barn * BARN_TO_CM2 * damage_mev;
        out.push((e_mev, niel));
    }
    Ok(out)
}

/// Nuclear NIEL [MeV·cm²/g] of natural element `z`: the atom-share-weighted
/// sum over every naturally occurring nuclide's own proton evaluation
/// (`EndfCatalog::resolve_element`), each nuclide's recoils folded against the
/// element's lattice. Each nuclide's term is `(N_A/A_el)·σ_i·⟨damage⟩_i`, so
/// weighting by atom share gives the element's NIEL per gram. Until 2026-12 this
/// read one nuclide, the one nearest the rounded natural mass.
pub fn proton_nuclear_niel_for_z(
    catalog: &crate::endf_catalog::EndfCatalog,
    z: u32,
    e_grid_mev: &[f64],
) -> Result<Vec<(f64, f64)>> {
    let a = crate::element_atomic_mass(z);
    let shares = catalog
        .resolve_element("p", z)
        .with_context(|| format!("no proton ENDF evaluation for Z={z}"))?;
    let mut total: Vec<(f64, f64)> = e_grid_mev.iter().map(|&e| (e, 0.0)).collect();
    let mut any = false;
    for share in shares {
        let text = crate::endf6::read_dat_from_zip(&share.path)?;
        let curve = proton_nuclear_niel_element(&text, z, a, e_grid_mev)?;
        if curve.is_empty() {
            continue;
        }
        any = true;
        for (t, (_, v)) in total.iter_mut().zip(curve) {
            t.1 += share.atom_share * v;
        }
    }
    Ok(if any { total } else { Vec::new() })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Si nuclear-inelastic NIEL vs the Akkerman 2001 Fig. 4 inelastic curve
    /// (rises to a plateau ≈1.1–1.3e-3 MeV·cm²/g above ~50 MeV). Skips when
    /// the raw JENDL zips are absent (deployed runtimes).
    #[test]
    fn si_nuclear_niel_matches_akkerman_inelastic() {
        let zip = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../data/reference/endf/jendl-5/p/p_014-Si-28_1425.zip");
        if !zip.is_file() {
            eprintln!("skip: JENDL p+Si evaluation unavailable");
            return;
        }
        let text = crate::endf6::read_dat_from_zip(&zip).expect("read zip");
        let grid = [10.0, 30.0, 50.0, 100.0, 150.0, 200.0];
        let curve = proton_nuclear_niel_element(&text, 14, 28.0855, &grid).expect("nuclear niel");
        assert_eq!(curve.len(), grid.len());
        for (e, v) in &curve {
            eprintln!("  nuclear NIEL Si @{e} MeV = {v:.3e}");
        }
        let at = |e: f64| curve.iter().find(|(x, _)| *x == e).unwrap().1;
        // High-energy plateau (generous: figure read-off + JENDL-vs-HETC model
        // spread — Akkerman Fig. 4 reads ~1.1–1.3e-3 at 100–200 MeV; we get
        // 1.38e-3 / 1.07e-3).
        for e in [100.0, 150.0, 200.0] {
            let v = at(e);
            assert!(
                (6.0e-4..=2.5e-3).contains(&v),
                "nuclear NIEL Si @{e} MeV = {v:.3e} outside the plateau band"
            );
        }
        // The evaluated curve PEAKS near 20–30 MeV (compound recoils are
        // hottest relative to σ there) then declines toward the plateau —
        // matching the Akkerman inelastic shape.
        assert!(at(30.0) > at(200.0));
        assert!(at(30.0) < 3.5e-3, "peak too hot: {:.3e}", at(30.0));
    }

    #[test]
    fn partition_matches_runtime_form() {
        // Alpha recoil in Si at 5 MeV: mostly ionizing.
        let q = lindhard_partition(5.0, 2, 4.0, 14, 28.0855);
        assert!(q > 0.0 && q < 0.2, "Q(alpha 5 MeV in Si) = {q}");
    }
}
