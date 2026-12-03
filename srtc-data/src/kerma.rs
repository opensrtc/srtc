//! Neutron kerma factors from each nuclide's own evaluation.
//!
//! The kerma factor `k(E)` [MeV·cm²/g] is the energy a neutron of energy `E`
//! hands to charged particles (recoil nuclei, light ions) per unit fluence, per
//! gram: the quantity a thin-detector dose response needs. Per nuclide it is
//! `Σ_MT σ_MT(E)·ε_MT(E)`, with `ε_MT` the energy each reaction deposits
//! locally. A material's factor is the atom-share sum over every nuclide of
//! every element (`EndfCatalog::resolve_element`), converted per gram with the
//! material's mean atomic mass.
//!
//! What `ε_MT` is, by reaction class (energies in the lab, `A` = AWR):
//!
//! - **Two-body, neutron out** (MT2 elastic, MT51–90 discrete inelastic): the
//!   recoil's mean kinetic energy, exact for a CM angular distribution of mean
//!   cosine `μ̄` (MF4 of that MT; isotropic where the evaluation gives none):
//!   `E_R = a + b − 2μ̄√(ab)`, `a = A·E/(A+1)²` (the CM motion carried by the
//!   recoil), `b = E′_cm/(A+1)`, `E′_cm = A·E/(A+1) + Q_I`. Elastic reduces to
//!   `2A/(A+1)²·(1−μ̄)·E`. The level's de-excitation γ escapes, unless the
//!   residual breaks up (MF3 LR ≠ 0, e.g. C-12's levels above 7.65 MeV into
//!   3α): then the fragments get the excitation `−Q_I` less the breakup's
//!   cost, the QM of the reaction LR names (MT22 for (n,nα)), locally.
//! - **Capture** (MT102): the compound nucleus' recoil, `E/(A+1)`; the capture
//!   γ escape.
//! - **Charged particles only out** (MT103–107 when the evaluation gives no
//!   level breakdown, MT108–117, MT600–849): `E + Q_I`, everything charged. The
//!   residual's de-excitation γ escape for level reactions (Q_I includes the
//!   level); for a lumped MT103–107 Q_I is the ground-state Q, so that γ energy
//!   is counted as local (an overestimate of at most the residual's excitation).
//! - **Any reaction with MF6 product data** (MT5 above the discrete range, and
//!   most multi-particle reactions in JENDL-5 / TENDL-2025): `Σ y_k·⟨E′_k⟩` over
//!   every charged product and residual whose MF6 distribution is LAW 1 or 7.
//!   A residual given as LAW 4 (two-body recoil) is not counted.
//! - **Neutrons only out, no MF6** (MT16, 17, 37, 91, 875–891): the CM-motion
//!   share `A·E/(A+1)²` (the recoil from the emissions averages out for
//!   isotropic emission).
//! - **Neutrons and charged particles out, no MF6** (MT22–45 class): the
//!   available `E′_cm` shared equally per emitted particle, the charged share
//!   kept. A first cut, flagged where it is used.
//! - **Fission** (MT18–21, 38): the fission-fragment kinetic energy `EFR` from
//!   MF1 MT458.
//!
//! Redundant sums are skipped (MT1, 3, 4, 10, 27, 101, 201–207, and MT16 /
//! MT18 / MT103–107 when their partials are given). Each reaction contributes
//! only inside its own tabulated range; inside the resolved resonance region
//! elastic and capture are reconstructed from MF2 (`endf_mf2`).

use anyhow::Result;

use crate::endf6::{parse_mf3_sections, Tab1Section, XsTable};
use crate::endf_mf2::{augment_with_resonances, parse_mf2};
use crate::endf_mf4::{mu_lab_from_cm, parse_mf4_moments};
use crate::endf_mf6::{parse_mf6_spectra, parse_mf6_yields};

/// Bins per decade of the stored kerma curve. Each value is the ln-E average
/// of the pointwise factor over its bin, which is what a group or a broad
/// spectrum folds; resonance structure finer than a bin is averaged, not
/// sampled.
pub const KERMA_BINS_PER_DECADE: f64 = 50.0;
/// Lowest stored energy [eV] (the ENDF floor).
const KERMA_E_MIN_EV: f64 = 1.0e-5;

/// What a nuclide's kerma computation had to approximate, for the build log.
#[derive(Debug, Default, Clone)]
pub struct KermaNotes {
    /// MTs that used the equal-share split (neutrons + charged, no MF6).
    pub equal_split: Vec<u32>,
    /// MTs with no rule at all (counted as the CM-motion recoil only).
    pub unclassified: Vec<u32>,
    /// Fission MTs present without an MF1 MT458 fragment energy.
    pub fission_without_efr: bool,
}

/// Pointwise kerma factor of one nuclide, `(E [eV], k [eV·barn])` on the union
/// of its reactions' energies, and what had to be approximated.
pub fn nuclide_kerma_pointwise(text: &str, awr: f64) -> Result<(Vec<(f64, f64)>, KermaNotes)> {
    let a = awr.max(0.5);
    let sections = parse_mf3_sections(text);
    let has = |mt: u32| sections.iter().any(|s| s.mt == mt);
    let has_range = |lo: u32, hi: u32| sections.iter().any(|s| (lo..=hi).contains(&s.mt));
    let efr_ev = fission_fragment_energy_ev(text);
    let mut notes = KermaNotes::default();

    // Elastic and capture with the resolved resonances added back.
    let table = |mt: u32| {
        sections
            .iter()
            .find(|s| s.mt == mt)
            .map(Tab1Section::table)
            .unwrap_or_default()
    };
    let (mut elastic, mut capture) = (table(2), table(102));
    let ranges = parse_mf2(text);
    if let Some((_, e, c)) = augment_with_resonances(&ranges, &table(1), &elastic, &capture) {
        elastic = e;
        capture = c;
    }

    struct Term {
        sigma: XsTable,
        eps: Box<dyn Fn(f64) -> f64>,
    }
    let mut terms: Vec<Term> = Vec::new();
    let two_body = move |q_ev: f64, mu: crate::endf_mf4::AngularMoments| {
        move |e: f64| {
            let ecm = a / (a + 1.0) * e + q_ev;
            if ecm <= 0.0 {
                return 0.0;
            }
            let mu_bar = if mu.lab_frame {
                mu_cm_from_lab(mu.mu_at(e), a)
            } else {
                mu.mu_at(e)
            };
            let x = a * e / ((a + 1.0) * (a + 1.0));
            let y = ecm / (a + 1.0);
            (x + y - 2.0 * mu_bar * (x * y).sqrt()).max(0.0)
        }
    };

    if !elastic.is_empty() {
        terms.push(Term {
            sigma: elastic,
            eps: Box::new(two_body(0.0, parse_mf4_moments(text, 2))),
        });
    }
    if !capture.is_empty() {
        terms.push(Term {
            sigma: capture,
            eps: Box::new(move |e| e / (a + 1.0)),
        });
    }

    for s in &sections {
        let mt = s.mt;
        let qi = s.qi;
        let skip = matches!(mt, 1 | 2 | 3 | 4 | 10 | 27 | 101 | 102 | 201..=207 | 251..=253)
            || (851..875).contains(&mt)
            || mt > 891
            || (mt == 16 && has_range(875, 891))
            || (mt == 18 && (has(19) || has(20) || has(21) || has(38)))
            || (mt == 103 && has_range(600, 649))
            || (mt == 104 && has_range(650, 699))
            || (mt == 105 && has_range(700, 749))
            || (mt == 106 && has_range(750, 799))
            || (mt == 107 && has_range(800, 849));
        if skip {
            continue;
        }
        let sigma = s.table();
        // Breakup of the residual (LR != 0): the level's excitation −QI less
        // what the breakup costs goes to the charged fragments, locally. LR
        // names the reaction the breakup completes (22 = (n,nα), 23 = (n,n3α),
        // 28 = (n,np)), whose own MF3 QM is that cost (O-16: MT22, −7.162 MeV);
        // the level's own QM is 0 in JENDL-5. LR = 39 is internal conversion
        // (the electron takes it all), LR = 40 pair emission (less the two
        // annihilation photons, which escape).
        let breakup = match s.lr {
            0 => 0.0,
            39 => (-qi).max(0.0),
            40 => (-qi - 1.022e6).max(0.0),
            lr => match sections.iter().find(|x| x.mt == lr) {
                Some(target) => (-qi + target.qm).max(0.0),
                None if s.qm != 0.0 => (s.qm - qi).max(0.0),
                None => {
                    notes.unclassified.push(mt);
                    0.0
                }
            },
        };
        let eps: Box<dyn Fn(f64) -> f64> = if (51..=90).contains(&mt) {
            let recoil = two_body(qi, parse_mf4_moments(text, mt));
            Box::new(move |e| {
                let r = recoil(e);
                if r > 0.0 {
                    r + breakup
                } else {
                    0.0
                }
            })
        } else if (103..=117).contains(&mt) || (600..=849).contains(&mt) {
            Box::new(move |e| (e + qi).max(0.0))
        } else if matches!(mt, 18..=21 | 38) {
            match efr_ev {
                Some(efr) => Box::new(move |_| efr),
                None => {
                    notes.fission_without_efr = true;
                    continue;
                }
            }
        } else if let Some(mean) = mf6_charged_energy(text, mt) {
            Box::new(move |e| interp_clamped(&mean, e))
        } else if let Some((n_out, c_out)) = emitted(mt) {
            if c_out == 0 {
                Box::new(move |e| a * e / ((a + 1.0) * (a + 1.0)))
            } else {
                notes.equal_split.push(mt);
                let share = c_out as f64 / (n_out + c_out) as f64;
                Box::new(move |e| share * (a / (a + 1.0) * e + qi).max(0.0))
            }
        } else {
            notes.unclassified.push(mt);
            Box::new(move |e| a * e / ((a + 1.0) * (a + 1.0)))
        };
        terms.push(Term { sigma, eps });
    }

    let mut grid: Vec<f64> = terms
        .iter()
        .flat_map(|t| t.sigma.points.iter().map(|p| p.0))
        .filter(|e| *e > 0.0)
        .collect();
    grid.sort_by(f64::total_cmp);
    grid.dedup();
    let out = grid
        .into_iter()
        .map(|e| {
            let k: f64 = terms
                .iter()
                .filter(|t| {
                    let p = &t.sigma.points;
                    !p.is_empty() && e >= p[0].0 && e <= p[p.len() - 1].0
                })
                .map(|t| t.sigma.at(e).max(0.0) * (t.eps)(e))
                .sum();
            (e, k)
        })
        .collect();
    Ok((out, notes))
}

/// `(neutrons, charged particles)` emitted by an MF3 reaction, for the
/// reactions this module classifies by particle content.
fn emitted(mt: u32) -> Option<(u32, u32)> {
    Some(match mt {
        5 => return None,
        11 => (2, 1),
        16 | 875..=891 => (2, 0),
        17 => (3, 0),
        37 => (4, 0),
        91 => (1, 0),
        22 | 28 | 32 | 33 | 34 => (1, 1),
        23 | 35 | 36 => (1, 3),
        24 | 41 => (2, 1),
        25 | 42 => (3, 1),
        29 | 44 | 45 => (1, 2),
        30 => (2, 2),
        _ => return None,
    })
}

/// Mean energy carried by every charged product and residual of `mt`, per
/// reaction, `(E [eV], Σ y_k⟨E′_k⟩ [eV])` at the incident energies of the MF6
/// tables; `None` when the file has no MF6 for `mt`.
fn mf6_charged_energy(text: &str, mt: u32) -> Option<Vec<(f64, f64)>> {
    let yields = parse_mf6_yields(text, mt);
    if yields.is_empty() {
        return None;
    }
    let charged: Vec<i64> = yields
        .iter()
        .map(|y| y.zap)
        .filter(|&z| z >= 1001)
        .collect();
    let spectra = parse_mf6_spectra(text, mt, &charged);
    let mut incident: Vec<f64> = spectra
        .iter()
        .flat_map(|s| s.incident.iter().map(|i| i.incident_ev))
        .collect();
    incident.sort_by(f64::total_cmp);
    incident.dedup();
    if incident.is_empty() {
        return Some(Vec::new());
    }
    let means: Vec<(i64, Vec<(f64, f64)>)> = spectra
        .iter()
        .map(|s| {
            let m = s
                .incident
                .iter()
                .filter_map(|inc| mean_energy(&inc.secondary).map(|m| (inc.incident_ev, m)))
                .collect();
            (s.zap, m)
        })
        .collect();
    Some(
        incident
            .into_iter()
            .map(|e| {
                let total: f64 = means
                    .iter()
                    .filter(|(_, m)| !m.is_empty())
                    .map(|(zap, m)| {
                        // Right-hand limit: an evaluation that starts its MF6
                        // at 20 MeV writes the yield as a step there, (20 MeV,
                        // 0) then (20 MeV, y), and the table at 20 MeV is the
                        // one above the step (O-16, JENDL-5).
                        let y = yields
                            .iter()
                            .find(|y| y.zap == *zap)
                            .map_or(0.0, |y| y.yield_at(e * (1.0 + 1.0e-9)));
                        y * interp_clamped(m, e)
                    })
                    .sum();
                (e, total)
            })
            .collect(),
    )
}

/// Mean of a `(E′, density)` table (trapezoid); `None` without area.
fn mean_energy(points: &[(f64, f64)]) -> Option<f64> {
    let (mut num, mut den) = (0.0, 0.0);
    for w in points.windows(2) {
        let ((x0, f0), (x1, f1)) = (w[0], w[1]);
        let dx = x1 - x0;
        den += 0.5 * (f0 + f1) * dx;
        num += dx * (f0 * (2.0 * x0 + x1) + f1 * (x0 + 2.0 * x1)) / 6.0;
    }
    (den > 0.0).then(|| num / den)
}

fn interp_clamped(curve: &[(f64, f64)], x: f64) -> f64 {
    match curve {
        [] => 0.0,
        [only] => only.1,
        _ => {
            if x <= curve[0].0 {
                return curve[0].1;
            }
            if x >= curve[curve.len() - 1].0 {
                return curve[curve.len() - 1].1;
            }
            let i = curve.partition_point(|p| p.0 < x);
            let ((x0, y0), (x1, y1)) = (curve[i - 1], curve[i]);
            if x1 <= x0 {
                y1
            } else {
                y0 + (y1 - y0) * (x - x0) / (x1 - x0)
            }
        }
    }
}

/// CM mean cosine whose lab mean is `mu_lab` (bisection on `mu_lab_from_cm`,
/// which is monotone), for the rare evaluation that gives MF4 in the lab.
fn mu_cm_from_lab(mu_lab: f64, a: f64) -> f64 {
    let (mut lo, mut hi) = (-1.0_f64, 1.0_f64);
    for _ in 0..50 {
        let mid = 0.5 * (lo + hi);
        if mu_lab_from_cm(mid, a) < mu_lab {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Fission-fragment kinetic energy EFR [eV] from MF1 MT458 (the first value of
/// its LIST record), if the evaluation carries it.
fn fission_fragment_energy_ev(text: &str) -> Option<f64> {
    let mut seen = 0;
    for line in text.lines() {
        if line.len() < 75 {
            continue;
        }
        let (Ok(mf), Ok(mt)) = (
            line[70..72].trim().parse::<u32>(),
            line[72..75].trim().parse::<u32>(),
        ) else {
            continue;
        };
        if mf == 1 && mt == 458 {
            seen += 1;
            if seen == 3 {
                return crate::endf::parse_endf_float(&line[0..11]).ok();
            }
        }
    }
    None
}

/// ln-E bin average of a pointwise curve onto `edges` (ascending): for each
/// bin, `∫ k d(ln E) / Δ ln E`, by trapezoid over the curve's own points
/// inside the bin plus interpolated end values. Zero outside the curve.
pub fn bin_average_log(curve: &[(f64, f64)], edges: &[f64]) -> Vec<f64> {
    let at = |x: f64| -> f64 {
        if curve.is_empty() || x < curve[0].0 || x > curve[curve.len() - 1].0 {
            0.0
        } else {
            interp_clamped(curve, x)
        }
    };
    edges
        .windows(2)
        .map(|w| {
            let (lo, hi) = (w[0], w[1]);
            let mut xs = vec![lo];
            let start = curve.partition_point(|p| p.0 <= lo);
            xs.extend(curve[start..].iter().take_while(|p| p.0 < hi).map(|p| p.0));
            xs.push(hi);
            let mut acc = 0.0;
            for s in xs.windows(2) {
                let (x0, x1) = (s[0], s[1]);
                if x1 > x0 {
                    acc += 0.5 * (at(x0) + at(x1)) * (x1 / x0).ln();
                }
            }
            acc / (hi / lo).ln()
        })
        .collect()
}

/// Log-spaced bin edges [eV] from the ENDF floor to `top_ev`.
pub fn kerma_edges_ev(top_ev: f64) -> Vec<f64> {
    let decades = (top_ev / KERMA_E_MIN_EV).log10();
    let n = (decades * KERMA_BINS_PER_DECADE).ceil().max(1.0) as usize;
    (0..=n)
        .map(|i| KERMA_E_MIN_EV * (top_ev / KERMA_E_MIN_EV).powf(i as f64 / n as f64))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn two_body_recoil_reduces_to_the_elastic_formula() {
        // ε for elastic with μ̄ = 0.3 on A = 12 against 2A/(A+1)²·(1−μ̄)·E.
        let a = 12.0_f64;
        let e = 1.0e6_f64;
        let mu = 0.3;
        let x = a * e / ((a + 1.0) * (a + 1.0));
        let y = (a / (a + 1.0) * e) / (a + 1.0);
        let er = x + y - 2.0 * mu * (x * y).sqrt();
        let expect = 2.0 * a / ((a + 1.0) * (a + 1.0)) * (1.0 - mu) * e;
        assert!((er / expect - 1.0).abs() < 1e-12, "{er} vs {expect}");
    }

    /// H-1: elastic is essentially all of it below pion production, and n-p
    /// scattering is near-isotropic in the CM, so k = σ_el·E·2A/(A+1)² to a
    /// few percent (A = 0.99917: the factor is 0.49999). Measured 2026-12-02:
    /// within 1.5% at 0.1-20 MeV. Skips without the H-1 evaluation.
    #[test]
    fn hydrogen_kerma_is_half_the_elastic_energy() {
        let zip = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../data/reference/endf/jendl-5/n/n_001-H-1_0125.zip");
        if !zip.is_file() {
            eprintln!("skip: JENDL-5 n+H-1 evaluation unavailable");
            return;
        }
        let text = crate::endf6::read_dat_from_zip(&zip).expect("read H-1");
        let awr = 0.999167;
        let (curve, _) = nuclide_kerma_pointwise(&text, awr).expect("kerma");
        let elastic = parse_mf3_sections(&text)
            .into_iter()
            .find(|s| s.mt == 2)
            .expect("MT2");
        for e_mev in [0.1, 1.0, 5.0, 14.0, 20.0] {
            let e = e_mev * 1.0e6;
            let k = interp_clamped(&curve, e);
            let expect = elastic.eval(e) * e * 2.0 * awr / ((awr + 1.0) * (awr + 1.0));
            let ratio = k / expect;
            eprintln!("H-1 kerma @{e_mev} MeV: {ratio:.4} of sigma_el*E/2");
            assert!(
                (0.97..=1.03).contains(&ratio),
                "H-1 @{e_mev} MeV: {ratio:.4}"
            );
        }
    }

    #[test]
    fn bin_average_of_a_constant_is_the_constant() {
        let curve = vec![(1.0, 2.0), (10.0, 2.0), (100.0, 2.0)];
        let avg = bin_average_log(&curve, &[2.0, 5.0, 50.0]);
        assert!(avg.iter().all(|v| (v - 2.0).abs() < 1e-12), "{avg:?}");
    }
}
