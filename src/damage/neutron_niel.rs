//! Neutron displacement damage (NIEL) from evaluated neutron data.
//!
//! A neutron displaces atoms only through what it strikes, so its NIEL is the sum
//! over reactions of cross section times the damage energy of the charged products:
//!
//! ```text
//! NIEL(E) = (N_A/A) Σ_r σ_r(E) · ⟨ Σ_products T·Q(T) ⟩_r        [MeV·cm²/g]
//! ```
//!
//! with `Q` the Lindhard–Robinson partition and no damage from a recoil below the
//! displacement threshold, as for protons ([`super::niel_calc`]).
//!
//! - **Elastic, discrete inelastic, (n,p₀…), (n,α₀…):** two-body kinematics. The
//!   evaluation's mean cosine sets the angular shape (the smoothest one with that
//!   mean); isotropic in the centre of mass where it gives none.
//! - **Everything else below 20 MeV:** the recoil spectra of MF6. Where a reaction
//!   has none, the residual of an emission that leaves half its energy as excitation.
//! - **20–200 MeV:** MF6 MT5, every residual and light ion, by the proton routine.
//!
//! Left out: the recoil from capture gammas, which only matters below about a keV;
//! protons a neutron knocks out, which transport carries on; and hydrogen.
//!
//! Runs need no raw evaluations: `srtc data build-niel --neutron-table` writes the
//! per-element table that ships as `data/niel/neutron_elements.csv`. It lives here
//! and not in `srtc-data` because an edit there disowns every built physics library.

use anyhow::{Context, Result};
use srtc_data::endf6::{parse_mf3_sections, read_dat_from_zip, Tab1Section, XsTable};
use srtc_data::endf_catalog::EndfCatalog;
use srtc_data::endf_mf2::{augment_with_resonances, parse_mf2};
use srtc_data::endf_mf4::parse_mf4_moments;
use srtc_data::endf_mf6::{parse_mf6_spectra, parse_mf6_yields};

use super::niel_calc::{displacement_threshold_ev, lindhard_partition};

const AVOGADRO_BARN: f64 = 0.602_214_076;
/// Table range [MeV] and resolution. The evaluations end at 200 MeV.
const E_MIN_MEV: f64 = 1.0e-4;
const E_MAX_MEV: f64 = 200.0;
const BINS_PER_DECADE: usize = 20;

/// The lattice a recoil slows in: its element's charge, mass and threshold.
#[derive(Clone, Copy)]
struct Lattice {
    z: u32,
    a: f64,
    threshold_mev: f64,
}

impl Lattice {
    /// Damage energy [MeV] of a recoil `(z, a)` of `t` MeV.
    fn damage(&self, t: f64, z: u32, a: f64) -> f64 {
        if t < self.threshold_mev {
            return 0.0;
        }
        t * lindhard_partition(t, z.max(1), a.max(1.0), self.z, self.a)
    }
}

/// Table energies [MeV]: bin edges, then the bins' geometric centres.
pub fn energy_bins() -> (Vec<f64>, Vec<f64>) {
    let n = ((E_MAX_MEV / E_MIN_MEV).log10() * BINS_PER_DECADE as f64).round() as usize;
    let edge = |i: f64| E_MIN_MEV * (E_MAX_MEV / E_MIN_MEV).powf(i / n as f64);
    (
        (0..=n).map(|i| edge(i as f64)).collect(),
        (0..n).map(|i| edge(i as f64 + 0.5)).collect(),
    )
}

/// `λ` of the density ∝ exp(λμ) on [-1, 1] whose mean is `mean`.
fn cosine_slope(mean: f64) -> f64 {
    let m = mean.clamp(-0.995, 0.995);
    if m.abs() < 1.0e-4 {
        return 3.0 * m;
    }
    let mean_of = |l: f64| 1.0 / l.tanh() - 1.0 / l;
    let (mut lo, mut hi) = (1.0e-6, 400.0);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if mean_of(mid) < m.abs() {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi) * m.signum()
}

/// Mean damage of the residual of a two-body reaction on a nucleus of `target`
/// neutron masses, emitting `light` of them, over cosines of mean `mu_cm`.
/// `exit_mev` is the kinetic energy shared in the centre of mass.
#[allow(clippy::too_many_arguments)]
fn two_body(
    lat: Lattice,
    e_mev: f64,
    exit_mev: f64,
    target: f64,
    light: f64,
    z_res: u32,
    mu_cm: f64,
) -> f64 {
    if exit_mev <= 0.0 {
        return 0.0;
    }
    let residual = (target + 1.0 - light).max(1.0);
    let x = e_mev * residual / (target + 1.0).powi(2);
    let y = exit_mev * light / (target + 1.0);
    let slope = cosine_slope(mu_cm);
    const N: usize = 40;
    (0..N)
        .map(|i| {
            let u = (i as f64 + 0.5) / N as f64;
            let mu = if slope.abs() < 1.0e-6 {
                2.0 * u - 1.0
            } else {
                // Inverse of the cumulative of exp(λμ), written from the peak.
                let s = slope.abs();
                (1.0 + (u + (1.0 - u) * (-2.0 * s).exp()).ln() / s) * slope.signum()
            };
            let t = x + y - 2.0 * mu * (x * y).sqrt();
            lat.damage(t, z_res, residual)
        })
        .sum::<f64>()
        / N as f64
}

/// `(MF6 reference frame LCT)` of a reaction: 1 lab, 2 centre of mass, 3 light
/// products centre of mass and heavy ones lab.
fn mf6_frame(text: &str, mt: u32) -> u32 {
    let tail = format!(" 6{mt:>3}");
    text.lines()
        .find(|l| l.len() >= 75 && l[70..75] == tail)
        .and_then(|l| l[33..44].trim().parse().ok())
        .unwrap_or(1)
}

/// Yield-weighted damage of every charged product except protons, against
/// incident energy [eV], from a reaction's MF6 spectra; `None` without a residual.
fn mf6_damage(text: &str, mt: u32, lat: Lattice, target: f64) -> Option<Vec<(f64, f64)>> {
    let yields = parse_mf6_yields(text, mt);
    let zaps: Vec<i64> = yields.iter().map(|y| y.zap).filter(|z| *z > 1001).collect();
    let spectra = parse_mf6_spectra(text, mt, &zaps);
    if !spectra
        .iter()
        .any(|s| s.zap % 1000 > 4 && s.incident.iter().any(|i| i.secondary.len() > 1))
    {
        return None;
    }
    let frame = mf6_frame(text, mt);
    let mut nodes: Vec<f64> = spectra
        .iter()
        .flat_map(|s| s.incident.iter().map(|i| i.incident_ev))
        .collect();
    nodes.sort_by(f64::total_cmp);
    nodes.dedup();
    let mut total: Vec<(f64, f64)> = nodes.into_iter().map(|e| (e, 0.0)).collect();
    for s in &spectra {
        let (z, a) = ((s.zap / 1000) as u32, (s.zap % 1000) as f64);
        let in_cm = frame == 2 || (frame == 3 && a <= 4.0);
        let curve: Vec<(f64, f64)> = s
            .incident
            .iter()
            .filter(|i| i.secondary.len() > 1)
            .map(|i| {
                // A product given in the centre of mass also has that frame's motion.
                let boost = if in_cm {
                    i.incident_ev * 1.0e-6 * a / (target + 1.0).powi(2)
                } else {
                    0.0
                };
                let (mut sum, mut norm) = (0.0, 0.0);
                for w in i.secondary.windows(2) {
                    let ((e0, f0), (e1, f1)) = (w[0], w[1]);
                    let area = 0.5 * (f0 + f1) * (e1 - e0).max(0.0);
                    sum += area * lat.damage(0.5 * (e0 + e1) * 1.0e-6 + boost, z, a);
                    norm += area;
                }
                (i.incident_ev, if norm > 0.0 { sum / norm } else { 0.0 })
            })
            .collect();
        if curve.is_empty() {
            continue;
        }
        let y = yields.iter().find(|y| y.zap == s.zap);
        for t in total.iter_mut() {
            t.1 += y.map_or(1.0, |y| y.yield_at(t.0)) * interp(&curve, t.0);
        }
    }
    Some(total)
}

/// Linear interpolation, held at the ends.
fn interp(curve: &[(f64, f64)], x: f64) -> f64 {
    let i = curve.partition_point(|p| p.0 <= x);
    if i == 0 {
        return curve.first().map_or(0.0, |p| p.1);
    }
    if i == curve.len() {
        return curve[i - 1].1;
    }
    let ((x0, y0), (x1, y1)) = (curve[i - 1], curve[i]);
    y0 + (y1 - y0) * (x - x0) / (x1 - x0)
}

/// `(light mass, light charge)` of a two-body charged-particle reaction.
fn light_product(mt: u32) -> Option<(f64, u32)> {
    match mt {
        103 | 600..=649 => Some((1.0, 1)),
        104 | 650..=699 => Some((2.0, 1)),
        105 | 700..=749 => Some((3.0, 1)),
        106 | 750..=799 => Some((3.0, 2)),
        107 | 800..=849 => Some((4.0, 2)),
        _ => None,
    }
}

/// One reaction: its cross section [barn] and damage energy [MeV] per reaction.
type Channel<'a> = (XsTable, Box<dyn Fn(f64) -> f64 + 'a>);

/// Damage cross section [MeV·barn] of one nuclide, averaged over each bin of
/// `edges_mev` in ln E. `awr` is its mass in neutron masses.
fn nuclide_damage(text: &str, z: u32, awr: f64, lat: Lattice, edges_mev: &[f64]) -> Vec<f64> {
    let sections = parse_mf3_sections(text);
    let has = |r: std::ops::RangeInclusive<u32>| sections.iter().any(|s| r.contains(&s.mt));
    let table = |mt: u32| {
        sections
            .iter()
            .find(|s| s.mt == mt)
            .map(Tab1Section::table)
            .unwrap_or_default()
    };
    let (mut elastic, mut capture) = (table(2), table(102));
    if let Some((_, e, c)) =
        augment_with_resonances(&parse_mf2(text), &table(1), &elastic, &capture)
    {
        elastic = e;
        capture = c;
    }
    let cm_energy = move |e: f64, q: f64| awr / (awr + 1.0) * e + q;
    let mu_elastic = parse_mf4_moments(text, 2);
    let mut channels: Vec<Channel> = vec![
        (
            elastic,
            Box::new(move |e| {
                two_body(
                    lat,
                    e,
                    cm_energy(e, 0.0),
                    awr,
                    1.0,
                    z,
                    mu_elastic.mu_at(e * 1.0e6),
                )
            }),
        ),
        (
            capture,
            Box::new(move |e| lat.damage(e / (awr + 1.0), z, awr + 1.0)),
        ),
    ];
    for s in &sections {
        let mt = s.mt;
        let summed = (mt == 103 && has(600..=649))
            || (mt == 104 && has(650..=699))
            || (mt == 105 && has(700..=749))
            || (mt == 106 && has(750..=799))
            || (mt == 107 && has(800..=849))
            || (mt == 16 && has(875..=891));
        let partial = (11..=45).contains(&mt) && mt != 27
            || (51..=91).contains(&mt)
            || (103..=117).contains(&mt)
            || (600..=849).contains(&mt)
            || (875..=891).contains(&mt);
        if !partial || summed {
            continue;
        }
        let q = s.qi * 1.0e-6;
        let level = (51..=90).contains(&mt) || (light_product(mt).is_some() && mt % 50 != 49);
        let damage: Box<dyn Fn(f64) -> f64> = match mf6_damage(text, mt, lat, awr) {
            Some(curve) if !level => Box::new(move |e| interp(&curve, e * 1.0e6)),
            _ => match light_product(mt) {
                Some((a_l, z_l)) => Box::new(move |e| {
                    let exit = cm_energy(e, q);
                    let residual = awr + 1.0 - a_l;
                    let light_t = exit * residual / (awr + 1.0) + e * a_l / (awr + 1.0).powi(2);
                    let light = if z_l == 1 && a_l < 1.5 || exit <= 0.0 {
                        0.0
                    } else {
                        lat.damage(light_t, z_l, a_l)
                    };
                    two_body(lat, e, exit, awr, a_l, z.saturating_sub(z_l), 0.0) + light
                }),
                None => {
                    let mu = parse_mf4_moments(text, mt);
                    let share = if level { 1.0 } else { 0.5 };
                    Box::new(move |e| {
                        let exit = share * cm_energy(e, q);
                        two_body(lat, e, exit, awr, 1.0, z, mu.mu_at(e * 1.0e6))
                    })
                }
            },
        };
        channels.push((s.table(), damage));
    }

    let mut out = vec![0.0; edges_mev.len() - 1];
    for (sigma, damage) in &channels {
        let Some((first, last)) = sigma.points.first().zip(sigma.points.last()) else {
            continue;
        };
        for (w, o) in edges_mev.windows(2).zip(out.iter_mut()) {
            // The damage energy is smooth, the cross section resonant: few
            // points for the one, all the evaluation's for the other.
            let (lo, hi) = (w[0] * 1.0e6, w[1] * 1.0e6);
            if hi <= first.0 || lo >= last.0 {
                continue;
            }
            let nodes: Vec<(f64, f64)> = (0..=4)
                .map(|i| {
                    let e = lo * (hi / lo).powf(i as f64 / 4.0);
                    (e, damage(e * 1.0e-6))
                })
                .collect();
            let mut grid: Vec<f64> = (0..=32)
                .map(|i| lo * (hi / lo).powf(i as f64 / 32.0))
                .collect();
            grid.extend(
                sigma
                    .points
                    .iter()
                    .map(|p| p.0)
                    .filter(|e| *e > lo && *e < hi),
            );
            grid.sort_by(f64::total_cmp);
            let f = |e: f64| {
                if e < first.0 || e > last.0 {
                    0.0
                } else {
                    sigma.at(e).max(0.0) * interp(&nodes, e)
                }
            };
            let area: f64 = grid
                .windows(2)
                .map(|g| 0.5 * (f(g[0]) + f(g[1])) * (g[1] / g[0]).ln())
                .sum();
            *o += area / (hi / lo).ln();
        }
    }
    out
}

/// Neutron NIEL [MeV·cm²/g] of one element at the centres of [`energy_bins`], its
/// natural isotopes weighted by abundance.
pub fn neutron_niel_for_z(catalog: &EndfCatalog, z: u32) -> Result<Vec<f64>> {
    let a = srtc_data::element_atomic_mass(z);
    let lat = Lattice {
        z,
        a,
        threshold_mev: displacement_threshold_ev(z) * 1.0e-6,
    };
    let (edges, centres) = energy_bins();
    let mut total = vec![0.0; centres.len()];
    for share in catalog
        .resolve_element("n", z)
        .with_context(|| format!("no neutron evaluation for Z={z}"))?
    {
        let text = read_dat_from_zip(&share.path)?;
        let awr = share.mass / 1.008_665;
        let below = nuclide_damage(&text, z, awr, lat, &edges);
        // The lumped channel above 20 MeV, already per gram of the element.
        let above = srtc_data::niel_nuclear::proton_nuclear_niel_element(&text, z, a, &centres)?;
        for (i, t) in total.iter_mut().enumerate() {
            let mt5 = above.get(i).map_or(0.0, |p| p.1);
            *t += share.atom_share * (below[i] * AVOGADRO_BARN / a + mt5);
        }
    }
    Ok(total)
}
