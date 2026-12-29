//! ENDF-6 MF6 (product energy-angle distributions) parser.
//!
//! MF6 stores, for each secondary product of a reaction (MT), a yield TAB1
//! `y(E)` (the energy-dependent multiplicity) followed by a LAW-dependent
//! energy-angle distribution. This module extracts the per-product **yields** —
//! e.g. the proton→neutron production rate vs energy from the proton MF6 MT5
//! section — which feed the energy-dependent secondary-multiplicity model.
//!
//! Emission-spectrum extraction (the LAW=7 / LAW=1 distributions) is a planned
//! follow-on; for now the LAW blocks are walked precisely (so the parser reaches
//! every product's yield) but their distribution data is skipped.
//!
//! ENDF-6 record layout: each line carries six 11-character fields in columns
//! 1–66; columns 67–80 hold MAT/MF/MT/line-number control fields. Records are
//! line-aligned (a new record starts on a new line), so value blocks occupy
//! `ceil(n / 6)` lines.

use crate::endf::parse_endf_float;

/// Per-product yield extracted from an MF6 subsection.
#[derive(Debug, Clone)]
pub struct ProductYield {
    /// Product ZA (1 = neutron, 1001 = proton, 2004 = alpha, 0 = photon, …).
    pub zap: i64,
    /// ENDF distribution law (7 = lab angle-energy, 1 = continuum, …).
    pub law: i64,
    /// Yield curve as `(energy_eV, multiplicity)` pairs.
    pub yield_pairs: Vec<(f64, f64)>,
}

impl ProductYield {
    /// Linearly interpolate the yield at `energy_ev` (clamped to the endpoints).
    pub fn yield_at(&self, energy_ev: f64) -> f64 {
        let p = &self.yield_pairs;
        if p.is_empty() {
            return 0.0;
        }
        if energy_ev <= p[0].0 {
            return p[0].1;
        }
        for w in p.windows(2) {
            let (e0, y0) = w[0];
            let (e1, y1) = w[1];
            if energy_ev <= e1 {
                if e1 == e0 {
                    return y0;
                }
                return y0 + (y1 - y0) * (energy_ev - e0) / (e1 - e0);
            }
        }
        p[p.len() - 1].1
    }
}

/// Highest Legendre order kept for emission anisotropy. Matches the coupled
/// library's `l_max`, so every moment extracted here has somewhere to go.
pub const EMISSION_L_MAX: usize = 3;

/// Angle-integrated secondary-energy spectrum at one incident energy.
#[derive(Debug, Clone)]
pub struct IncidentSpectrum {
    /// Incident projectile energy [eV].
    pub incident_ev: f64,
    /// Secondary-energy distribution `(E'_eV, density)`, averaged over cosine
    /// (trapezoid over the LAW=7 μ grid, divided by its width). Not yet
    /// normalised.
    pub secondary: Vec<(f64, f64)>,
    /// Per secondary energy, the Legendre moments of the emission over cosine:
    /// `(E'_eV, [m_0 … m_EMISSION_L_MAX])` with
    /// `m_l = ∫ f(μ | E, E') P_l(μ) dμ`.
    ///
    /// This is the DOUBLE-DIFFERENTIAL content — how the emission angle depends
    /// on the secondary's energy — and it is the whole reason LAW=7 exists
    /// ("laboratory angle-energy"). It used to be discarded: `capture_law7_spectra`
    /// averaged over the μ grid and kept only the mean, so every hadronic
    /// secondary was deposited isotropically. Measured against PHITS for 1 GeV
    /// protons on lead, that put as many >100 MeV cascade neutrons at 135° as at
    /// 0°, where PHITS has none past 60°.
    ///
    /// Empty when the LAW carries no usable angular detail, in which case the
    /// caller should fall back to isotropic (`m_0` only).
    pub secondary_moments: Vec<(f64, Vec<f64>)>,
    /// LAW=1 discrete lines `(E'_eV, b0)`: the first ND rows of the LIST,
    /// where `b0` is the line's share of the emission (not a density). Empty
    /// for LAW=7 and for continuum-only LAW=1. Until 2026-12 these rows were
    /// read as points of the continuum density: a γ line given alone (Fe-56
    /// MT51's 0.847 MeV) has zero trapezoid area and vanished.
    pub discrete: Vec<(f64, f64)>,
}

/// Per-product LAW=7 emission spectra across incident energies.
#[derive(Debug, Clone)]
pub struct ProductSpectrum {
    pub zap: i64,
    pub incident: Vec<IncidentSpectrum>,
}

/// Linear interpolation of a sorted `(x, y)` curve, clamped to endpoints.
fn interp(curve: &[(f64, f64)], x: f64) -> f64 {
    if curve.is_empty() {
        return 0.0;
    }
    if x <= curve[0].0 {
        return curve[0].1;
    }
    for w in curve.windows(2) {
        let (x0, y0) = w[0];
        let (x1, y1) = w[1];
        if x <= x1 {
            return if x1 == x0 {
                y0
            } else {
                y0 + (y1 - y0) * (x - x0) / (x1 - x0)
            };
        }
    }
    curve[curve.len() - 1].1
}

/// Cursor over the MF/MT-filtered ENDF data lines (columns 1–66 only).
pub(crate) struct Cursor {
    pub(crate) lines: Vec<String>,
    pub(crate) pos: usize,
}

impl Cursor {
    fn field(line: &str, i: usize) -> &str {
        let start = i * 11;
        let end = start + 11;
        line.get(start..end).unwrap_or("")
    }

    fn val(line: &str, i: usize) -> f64 {
        parse_endf_float(Cursor::field(line, i).trim()).unwrap_or(0.0)
    }

    fn int(line: &str, i: usize) -> i64 {
        Cursor::field(line, i).trim().parse().unwrap_or(0)
    }

    /// Read a CONT record: `(C1, C2, L1, L2, N1, N2)`.
    pub(crate) fn cont(&mut self) -> Option<(f64, f64, i64, i64, i64, i64)> {
        let line = self.lines.get(self.pos)?.clone();
        self.pos += 1;
        Some((
            Cursor::val(&line, 0),
            Cursor::val(&line, 1),
            Cursor::int(&line, 2),
            Cursor::int(&line, 3),
            Cursor::int(&line, 4),
            Cursor::int(&line, 5),
        ))
    }

    /// Advance past `n` numeric values (6 per line).
    fn skip_values(&mut self, n: i64) {
        if n > 0 {
            self.pos += (n as usize).div_ceil(6);
        }
    }

    /// Read `n` raw numeric values (6 per line) starting on the next line.
    fn read_values(&mut self, n: i64) -> Vec<f64> {
        let need = n.max(0) as usize;
        let mut vals = Vec::with_capacity(need);
        while vals.len() < need {
            let Some(line) = self.lines.get(self.pos) else {
                break;
            };
            for i in 0..6 {
                let f = Cursor::field(line, i);
                if f.trim().is_empty() {
                    continue;
                }
                vals.push(parse_endf_float(f.trim()).unwrap_or(0.0));
                if vals.len() == need {
                    break;
                }
            }
            self.pos += 1;
        }
        vals
    }

    /// Read `np` `(x, y)` pairs that begin on the next line(s).
    fn read_pairs(&mut self, np: i64) -> Vec<(f64, f64)> {
        let mut vals = Vec::with_capacity(2 * np.max(0) as usize);
        let need = 2 * np.max(0) as usize;
        while vals.len() < need {
            let Some(line) = self.lines.get(self.pos) else {
                break;
            };
            for i in 0..6 {
                let f = Cursor::field(line, i);
                if f.trim().is_empty() {
                    continue;
                }
                vals.push(parse_endf_float(f.trim()).unwrap_or(0.0));
                if vals.len() == need {
                    break;
                }
            }
            self.pos += 1;
        }
        vals.chunks_exact(2).map(|c| (c[0], c[1])).collect()
    }

    /// Read a TAB1 record: CONT, then NR interpolation pairs, then NP `(x, y)`
    /// pairs. Returns `(C1, C2, L1, L2, pairs)`.
    pub(crate) fn tab1(&mut self) -> Option<(f64, f64, i64, i64, Vec<(f64, f64)>)> {
        let (c1, c2, l1, l2, nr, np) = self.cont()?;
        self.skip_values(2 * nr); // NBT/INT interpolation pairs
        let pairs = self.read_pairs(np);
        Some((c1, c2, l1, l2, pairs))
    }

    /// Read a TAB2 record header: CONT then NR interpolation pairs. Returns
    /// `(C2, NZ)` where C2 is the record's second scalar (incident energy for the
    /// outer LAW=7 TAB2, cosine for the inner) and NZ (= N2) the sub-record count.
    pub(crate) fn tab2(&mut self) -> Option<(f64, i64)> {
        let (_, c2, _, _, nr, nz) = self.cont()?;
        self.skip_values(2 * nr);
        Some((c2, nz))
    }

    /// Skip a LIST record (CONT then `NPL` values).
    fn skip_list(&mut self) -> Option<()> {
        let (_, _, _, _, npl, _) = self.cont()?;
        self.skip_values(npl);
        Some(())
    }
}

/// Extract the columns-1–66 payload of each line belonging to `(MF=6, MT=mt)`.
fn mf6_lines(text: &str, mt: u32) -> Vec<String> {
    mf_lines(text, 6, mt)
}

/// Extract the columns-1–66 payload of each line belonging to `(MF=mf, MT=mt)`.
pub(crate) fn mf_lines(text: &str, mf: u32, mt: u32) -> Vec<String> {
    let (mf, mt) = (mf.to_string(), mt.to_string());
    text.lines()
        .filter(|l| l.len() >= 75)
        .filter(|l| l[70..72].trim() == mf && l[72..75].trim() == mt)
        .map(|l| l[..66.min(l.len())].to_string())
        .collect()
}

/// Parse the per-product yields of an MF6 section `(MF=6, MT=mt)`.
///
/// Walks all `NK` products: reads each product's yield TAB1, then steps over its
/// LAW-dependent distribution block to reach the next product. Returns the yield
/// curve for every product.
pub fn parse_mf6_yields(text: &str, mt: u32) -> Vec<ProductYield> {
    let lines = mf6_lines(text, mt);
    if lines.is_empty() {
        return Vec::new();
    }
    let mut cur = Cursor { lines, pos: 0 };

    // HEAD record: ZA, AWR, JP, LCT, NK, 0.
    let Some((_, _, _, _, nk, _)) = cur.cont() else {
        return Vec::new();
    };

    let mut out = Vec::with_capacity(nk.max(0) as usize);
    for _ in 0..nk.max(0) {
        let Some((zap, _awp, _lip, law, pairs)) = cur.tab1() else {
            break;
        };
        out.push(ProductYield {
            zap: zap.round() as i64,
            law,
            yield_pairs: pairs,
        });
        if !skip_law_block(&mut cur, law) {
            break;
        }
    }
    out
}

/// Parse the LAW=7 emission spectra for the requested products `(MF=6, MT=mt)`.
///
/// For each wanted product, returns its angle-integrated secondary-energy
/// distribution at every incident energy (mean over the LAW=7 cosine grid).
/// Products with other LAWs or not in `wanted_zaps` are walked but not captured.
pub fn parse_mf6_spectra(text: &str, mt: u32, wanted_zaps: &[i64]) -> Vec<ProductSpectrum> {
    let lines = mf6_lines(text, mt);
    if lines.is_empty() {
        return Vec::new();
    }
    let mut cur = Cursor { lines, pos: 0 };
    let Some((_, _, _, _, nk, _)) = cur.cont() else {
        return Vec::new();
    };

    let mut out = Vec::new();
    for _ in 0..nk.max(0) {
        let Some((zap, _awp, _lip, law, _pairs)) = cur.tab1() else {
            break;
        };
        let zap = zap.round() as i64;
        if law == 7 && wanted_zaps.contains(&zap) {
            match capture_law7_spectra(&mut cur) {
                Some(incident) => out.push(ProductSpectrum { zap, incident }),
                None => break,
            }
        } else if law == 1 && wanted_zaps.contains(&zap) {
            match capture_law1_spectra(&mut cur) {
                Some(incident) => out.push(ProductSpectrum { zap, incident }),
                None => break,
            }
        } else if !skip_law_block(&mut cur, law) {
            break;
        }
    }
    out
}

/// Capture a LAW=7 block (TAB2 over incident E, each a TAB2 over μ, each a TAB1
/// over secondary E'), returning the angle-integrated spectrum per incident energy.
fn capture_law7_spectra(cur: &mut Cursor) -> Option<Vec<IncidentSpectrum>> {
    let (_, ne) = cur.tab2()?;
    let mut incident = Vec::with_capacity(ne.max(0) as usize);
    for _ in 0..ne.max(0) {
        let (e_in, nmu) = cur.tab2()?;
        let mut mus: Vec<f64> = Vec::with_capacity(nmu.max(0) as usize);
        let mut dists: Vec<Vec<(f64, f64)>> = Vec::with_capacity(nmu.max(0) as usize);
        for _ in 0..nmu.max(0) {
            // The TAB1's C2 is the cosine this sub-distribution belongs to. It
            // was being discarded, which is what made the emission isotropic.
            let (_c1, mu, _l1, _l2, sp) = cur.tab1()?;
            mus.push(mu);
            dists.push(sp);
        }
        incident.push(IncidentSpectrum {
            incident_ev: e_in,
            secondary: angle_integrate(&mus, &dists),
            secondary_moments: legendre_moments_over_mu(&mus, &dists),
            discrete: Vec::new(),
        });
    }
    Some(incident)
}

/// Legendre moments over the LAW=7 cosine grid, per secondary energy.
///
/// `dists[i]` is `f(E' | μ_i)` on its own E' grid, so the E' grids are unioned
/// first (as `angle_integrate` does) and each distribution interpolated onto it.
/// The μ integral is then a trapezoid over the evaluation's own cosine grid —
/// no assumption about how finely it is sampled.
fn legendre_moments_over_mu(mus: &[f64], dists: &[Vec<(f64, f64)>]) -> Vec<(f64, Vec<f64>)> {
    if mus.len() < 2 || mus.len() != dists.len() {
        return Vec::new();
    }
    // Union E' grid, ascending.
    let mut grid: Vec<f64> = dists.iter().flat_map(|d| d.iter().map(|p| p.0)).collect();
    grid.sort_by(|a, b| a.total_cmp(b));
    grid.dedup();
    if grid.is_empty() {
        return Vec::new();
    }
    // Sort the μ samples ascending so the trapezoid is well defined.
    let mut order: Vec<usize> = (0..mus.len()).collect();
    order.sort_by(|&a, &b| mus[a].total_cmp(&mus[b]));

    grid.into_iter()
        .map(|e_out| {
            let f: Vec<f64> = order.iter().map(|&i| interp(&dists[i], e_out)).collect();
            let mu: Vec<f64> = order.iter().map(|&i| mus[i]).collect();
            let mut moments = vec![0.0; EMISSION_L_MAX + 1];
            for (l, m) in moments.iter_mut().enumerate() {
                let mut acc = 0.0;
                for w in 0..mu.len().saturating_sub(1) {
                    let (m0, m1) = (mu[w], mu[w + 1]);
                    let dmu = m1 - m0;
                    if dmu <= 0.0 {
                        continue;
                    }
                    acc += 0.5 * (f[w] * legendre_p(l, m0) + f[w + 1] * legendre_p(l, m1)) * dmu;
                }
                *m = acc;
            }
            (e_out, moments)
        })
        .collect()
}

/// `P_l(x)` by the standard recurrence.
fn legendre_p(l: usize, x: f64) -> f64 {
    match l {
        0 => 1.0,
        1 => x,
        _ => {
            let (mut p0, mut p1) = (1.0, x);
            for n in 1..l {
                let p2 = (((2 * n + 1) as f64) * x * p1 - (n as f64) * p0) / ((n + 1) as f64);
                p0 = p1;
                p1 = p2;
            }
            p1
        }
    }
}

/// Capture a LAW=1 (continuum energy-angle) block, returning the
/// angle-integrated spectrum per incident energy. Each incident energy is a
/// LIST record `(0, E_in, ND, NA, NW, NEP)` whose values are NEP rows of
/// `NA+2` numbers `[E', b0, b1, …]`; `b0` is the total (angle-integrated)
/// emission density regardless of the angular representation (Legendre or
/// Kalbach–Mann), which is exactly what recoil-energy folds need.
fn capture_law1_spectra(cur: &mut Cursor) -> Option<Vec<IncidentSpectrum>> {
    let (_, ne) = cur.tab2()?;
    let mut incident = Vec::with_capacity(ne.max(0) as usize);
    for _ in 0..ne.max(0) {
        let (_c1, e_in, nd, na, nw, nep) = cur.cont()?;
        let vals = cur.read_values(nw);
        let stride = (na.max(0) as usize) + 2;
        let nd = nd.max(0) as usize;
        let mut secondary = Vec::with_capacity(nep.max(0) as usize);
        let mut discrete = Vec::with_capacity(nd);
        for row in 0..nep.max(0) as usize {
            let base = row * stride;
            if base + 1 >= vals.len() {
                break;
            }
            if row < nd {
                discrete.push((vals[base], vals[base + 1]));
            } else {
                secondary.push((vals[base], vals[base + 1]));
            }
        }
        incident.push(IncidentSpectrum {
            incident_ev: e_in,
            secondary,
            // LAW=1 carries its angular detail as LANG-dependent parameters
            // (Legendre a1..aNA for LANG=1, Kalbach–Mann for LANG=2) in the same
            // b array. Not yet extracted — those channels stay isotropic, which
            // is what they were before. See the audit doc.
            secondary_moments: Vec::new(),
            discrete,
        });
    }
    Some(incident)
}

/// Integrate per-μ secondary-energy distributions over cosine into one curve:
/// union E' grid, trapezoid over the evaluation's own cosine grid divided by
/// its width — the cosine AVERAGE `∫ f(μ, E') dμ / ∫ dμ`, so the scale is
/// that of the old plain mean for an isotropic emission.
///
/// Until 2026-12 this was the plain mean of the densities at the tabulated
/// cosines. JENDL-5 tabulates LAW=7 at equal ANGLE steps (μ = cos 0°, 10°,
/// …, plus extra forward points), so the cosines crowd at ±1 and the plain
/// mean over-weighted the forward, hard part of the emission: the mean energy
/// of the neutrons from p + Al-27 at 200 MeV read 47.4 MeV for the 29.2 MeV
/// of the evaluation, and of those from n + Fe-56 at 100 MeV 20.3 for 14.0.
fn angle_integrate(mus: &[f64], dists: &[Vec<(f64, f64)>]) -> Vec<(f64, f64)> {
    if dists.is_empty() || mus.len() != dists.len() {
        return Vec::new();
    }
    let mut grid: Vec<f64> = dists.iter().flat_map(|d| d.iter().map(|p| p.0)).collect();
    grid.sort_by(|a, b| a.total_cmp(b));
    grid.dedup();
    let mut order: Vec<usize> = (0..mus.len()).collect();
    order.sort_by(|&a, &b| mus[a].total_cmp(&mus[b]));
    let width = mus[order[order.len() - 1]] - mus[order[0]];
    grid.into_iter()
        .map(|e| {
            let f: Vec<f64> = order.iter().map(|&i| interp(&dists[i], e)).collect();
            if width <= 0.0 {
                // A single cosine (or a degenerate grid): its own density.
                return (e, f.iter().sum::<f64>() / f.len() as f64);
            }
            let integral: f64 = order
                .windows(2)
                .zip(f.windows(2))
                .map(|(m, v)| 0.5 * (v[0] + v[1]) * (mus[m[1]] - mus[m[0]]))
                .sum();
            (e, integral / width)
        })
        .collect()
}

/// Step the cursor past the LAW-dependent distribution that follows a product's
/// yield TAB1. Returns false if an unsupported LAW is hit (caller stops).
fn skip_law_block(cur: &mut Cursor, law: i64) -> bool {
    match law {
        // LAW 0 (yield only / unknown), 3 (isotropic two-body), 4 (recoil):
        // no distribution data follows the yield.
        0 | 3 | 4 => true,
        // LAW 1 (continuum E-angle), 2 (discrete two-body angular), 5 (charged
        // elastic): TAB2 over NE incident energies, each a LIST record.
        1 | 2 | 5 => {
            let Some((_, ne)) = cur.tab2() else {
                return false;
            };
            for _ in 0..ne.max(0) {
                if cur.skip_list().is_none() {
                    return false;
                }
            }
            true
        }
        // LAW 6 (phase space): a single CONT record.
        6 => cur.cont().is_some(),
        // LAW 7 (laboratory angle-energy): TAB2 over E, each a TAB2 over cosine,
        // each a TAB1 over secondary energy.
        7 => {
            let Some((_, ne)) = cur.tab2() else {
                return false;
            };
            for _ in 0..ne.max(0) {
                let Some((_, nmu)) = cur.tab2() else {
                    return false;
                };
                for _ in 0..nmu.max(0) {
                    if cur.tab1().is_none() {
                        return false;
                    }
                }
            }
            true
        }
        _ => false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::endf6::read_dat_from_zip;
    use std::path::PathBuf;

    /// Validate the proton→neutron yield curve against the values cross-checked
    /// against the raw JENDL-5 proton Al-27 MF6 MT5 evaluation.
    #[test]
    fn proton_al_neutron_yield_matches_jendl5() {
        let zip = PathBuf::from("../data/reference/endf/jendl-5/p/p_013-AL-27_1325.zip");
        if !zip.exists() {
            eprintln!("skip: {} not present", zip.display());
            return;
        }
        let text = read_dat_from_zip(&zip).expect("read proton Al zip");
        let yields = parse_mf6_yields(&text, 5);
        assert_eq!(yields.len(), 69, "expected NK=69 MF6 MT5 products");

        let neutron = yields
            .iter()
            .find(|p| p.zap == 1)
            .expect("neutron (ZAP=1) product");
        assert_eq!(neutron.law, 7, "neutron uses LAW=7 in this evaluation");

        // Cross-checked reference yields (MeV → multiplicity).
        for (e_mev, expected) in [(10.0, 0.164), (50.0, 0.954), (100.0, 1.566), (200.0, 1.828)] {
            let got = neutron.yield_at(e_mev * 1.0e6);
            assert!(
                (got - expected).abs() < 5.0e-3,
                "neutron yield at {e_mev} MeV: got {got:.3}, expected {expected:.3}"
            );
        }

        // First product after the neutron must be the secondary proton (ZAP=1001),
        // confirming the LAW=7 block was walked correctly.
        assert_eq!(
            yields[1].zap, 1001,
            "second product should be ZAP=1001 (proton)"
        );
    }

    /// Validate the LAW=7 neutron emission spectra: angle-integrated mean
    /// secondary energy 2.20 / 15.24 / 29.19 MeV at 10 / 100 / 200 MeV
    /// incident, from an independent reader integrating f(μ, E') over μ by
    /// trapezoid on the file's cosine grid. (The 21.6 / 47.4 MeV this test
    /// pinned until 2026-12 were the plain mean over the cosine points, which
    /// over-weights the forward-crowded grid.)
    #[test]
    fn proton_al_neutron_spectra_mean_energy() {
        let zip = PathBuf::from("../data/reference/endf/jendl-5/p/p_013-AL-27_1325.zip");
        if !zip.exists() {
            eprintln!("skip: {} not present", zip.display());
            return;
        }
        let text = read_dat_from_zip(&zip).expect("read proton Al zip");
        let spectra = parse_mf6_spectra(&text, 5, &[1]);
        let neutron = spectra
            .iter()
            .find(|p| p.zap == 1)
            .expect("neutron spectra");
        assert_eq!(
            neutron.incident.len(),
            37,
            "expected NE=37 incident energies"
        );

        let mean_at = |target_mev: f64| -> f64 {
            let inc = neutron
                .incident
                .iter()
                .min_by(|a, b| {
                    (a.incident_ev - target_mev * 1.0e6)
                        .abs()
                        .total_cmp(&(b.incident_ev - target_mev * 1.0e6).abs())
                })
                .unwrap();
            let s = &inc.secondary;
            let mut norm = 0.0;
            let mut mean = 0.0;
            for w in s.windows(2) {
                let (e0, f0) = w[0];
                let (e1, f1) = w[1];
                let de = e1 - e0;
                norm += 0.5 * (f0 + f1) * de;
                mean += 0.5 * (e0 * f0 + e1 * f1) * de;
            }
            if norm > 0.0 {
                mean / norm / 1.0e6
            } else {
                0.0
            }
        };
        for (e_in, expected) in [(10.0, 2.20), (100.0, 15.24), (200.0, 29.19)] {
            let got = mean_at(e_in);
            assert!(
                (got - expected).abs() < 0.1,
                "mean secondary E' at {e_in} MeV: got {got:.2}, expected {expected:.2}"
            );
        }
    }
}
