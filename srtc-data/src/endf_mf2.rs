//! ENDF **MF2 / MT151** resolved-resonance parameters, and reconstruction of
//! pointwise neutron cross sections from them.
//!
//! ## Why this exists
//!
//! Inside the resolved resonance region (RRR) an ENDF evaluation does **not**
//! tabulate the cross section in MF3. It gives resonance *parameters* in MF2,
//! and MF3 carries only a small background — often ~1e-4 barn, sometimes
//! negative. A pipeline that reads MF3 alone therefore produces a cross section
//! of essentially zero throughout the RRR.
//!
//! Measured before this module existed: aluminium's multigroup neutron cross
//! section was ~0 across 31 contiguous groups from 1 keV to 90 keV (Al-27 MF3
//! MT1 reads 1.4e-4 barn at 10 keV, against a true total of order 1-3 barn),
//! so epithermal neutrons streamed through aluminium unattenuated. Aluminium
//! showed it most starkly because it is monoisotopic — no sibling evaluations
//! to mask the gap.
//!
//! ## Coverage
//!
//! Surveyed over the 221 nuclides the resolver uses (JENDL-5 neutron
//! sublibrary), by the formalism of the first energy range:
//!
//! | LRU | LRF | Formalism | Nuclides |
//! |---|---|---|---|
//! | 1 | 2 | Multi-level Breit-Wigner | 151 |
//! | 1 | 3 | Reich-Moore | 43 |
//! | 0 | - | scattering radius only, no resonances | 22 |
//! | 1 | 7 | R-matrix limited | 3 |
//! | 2 | 2 | unresolved only | 2 |
//!
//! Implemented: LRF = 1 (SLBW), 2 (MLBW), 3 (Reich-Moore), and LRU = 0.
//! That is 216 of 221. LRF = 7 and ranges whose first region is unresolved are
//! reported and fall back to the MF3 background, which is what the code did
//! everywhere before.
//!
//! ## Approximations
//!
//! Stated plainly, because these matter for how far the result can be trusted:
//!
//! - **Elastic by subtraction.** Total and absorption are computed from the
//!   Breit-Wigner sums; elastic is `total - capture - fission`. This captures
//!   resonance-potential interference in the total (the `sin 2φ` term) but not
//!   the resonance-resonance interference that distinguishes MLBW from SLBW in
//!   the elastic channel proper. For group-collapsed transport over ~100 groups
//!   the difference is small; for a resonance-by-resonance elastic shape it is
//!   not.
//! - **Reich-Moore treated in Breit-Wigner form.** A proper Reich-Moore
//!   evaluation inverts a channel matrix per spin group. Here its widths are
//!   used in the same Breit-Wigner sum, with `GFA`/`GFB` summed into a fission
//!   width. For non-fissile nuclides — nearly all of the compendium — the two
//!   agree closely; for actinides near fission resonances they do not.
//! - **Unresolved resonance region is not reconstructed.** Above the RRR the
//!   MF3 tabulation is real, so that range is already correct; the URR sits
//!   between and is left to MF3.
//! - **No Doppler broadening.** Parameters are evaluated at 0 K. Group
//!   collapse over a 100-group log mesh averages over many resonances, which
//!   blunts but does not eliminate the error; it matters most for a thick
//!   shield where self-shielding is already an open item.

use std::f64::consts::PI;

use crate::endf6::XsTable;

/// One resonance in a spin sequence.
#[derive(Debug, Clone, Copy)]
pub struct Resonance {
    /// Resonance energy [eV]. May be negative (bound levels).
    pub er: f64,
    /// Total spin J.
    pub aj: f64,
    /// Total width [eV] (LRF 1/2; for Reich-Moore it is derived).
    pub gt: f64,
    /// Neutron width [eV] at `er`.
    pub gn: f64,
    /// Radiation (capture) width [eV].
    pub gg: f64,
    /// Fission width [eV] (LRF 1/2), or GFA+GFB for Reich-Moore.
    pub gf: f64,
}

/// All resonances sharing an orbital angular momentum `l`.
#[derive(Debug, Clone)]
pub struct LGroup {
    /// Target-to-neutron mass ratio for this sequence.
    pub awri: f64,
    /// l-dependent scattering radius [1e-12 cm]; 0 means "use the range's AP".
    pub apl: f64,
    pub l: u32,
    pub resonances: Vec<Resonance>,
}

/// One resolved-resonance energy range.
#[derive(Debug, Clone)]
pub struct ResonanceRange {
    /// Lower / upper bound of the range [eV].
    pub el: f64,
    pub eh: f64,
    /// 0 = scattering radius only, 1 = resolved, 2 = unresolved.
    pub lru: u32,
    /// Formalism: 1 SLBW, 2 MLBW, 3 Reich-Moore, 7 R-matrix limited.
    pub lrf: u32,
    /// Target spin I.
    pub spi: f64,
    /// Scattering radius [1e-12 cm].
    pub ap: f64,
    /// 0 = use the calculated channel radius for penetrability/shift,
    /// 1 = use `ap` for both.
    pub naps: u32,
    pub groups: Vec<LGroup>,
    /// Isotope abundance from the file (unused; we carry our own).
    pub abundance: f64,
}

/// Reconstructed cross sections at one energy [barn].
#[derive(Debug, Clone, Copy, Default)]
pub struct ResonanceXs {
    pub total: f64,
    pub elastic: f64,
    pub capture: f64,
    pub fission: f64,
}

impl ResonanceRange {
    /// True when this range carries resonances we can reconstruct.
    ///
    /// `LRU = 0` is deliberately **false**: it means the evaluation gives only a
    /// scattering radius and no resonances, so MF3 already holds the true cross
    /// section over that range and must not be overridden. Returning `true`
    /// here would substitute zero for a perfectly good tabulation — the exact
    /// failure this module exists to fix, inverted.
    pub fn is_supported(&self) -> bool {
        self.lru == 1 && matches!(self.lrf, 1..=3) && !self.groups.is_empty()
    }

    /// True when `e_ev` lies inside this range.
    pub fn contains(&self, e_ev: f64) -> bool {
        e_ev >= self.el && e_ev <= self.eh
    }

    /// Neutron wave number [1e-12 cm]^-1, so that `1/k^2` is in barns.
    fn wave_number(&self, awri: f64, e_ev: f64) -> f64 {
        const K_CONST: f64 = 2.196_771e-3;
        K_CONST * (awri / (awri + 1.0)) * e_ev.abs().sqrt()
    }

    /// Channel radius [1e-12 cm] used for penetrability and shift.
    fn channel_radius(&self, awri: f64, apl: f64) -> f64 {
        if self.naps == 1 {
            // Use the scattering radius for penetrability too.
            if apl > 0.0 {
                apl
            } else {
                self.ap
            }
        } else {
            0.123 * awri.powf(1.0 / 3.0) + 0.08
        }
    }

    /// Scattering radius [1e-12 cm] used for the hard-sphere phase shift.
    fn scattering_radius(&self, apl: f64) -> f64 {
        if apl > 0.0 {
            apl
        } else {
            self.ap
        }
    }

    /// Reconstruct total / elastic / capture / fission at `e_ev` [barn].
    ///
    /// Returns `None` for an unsupported formalism, so the caller can fall back
    /// to the MF3 background rather than silently substituting zero.
    pub fn cross_sections(&self, e_ev: f64) -> Option<ResonanceXs> {
        if !self.is_supported() || e_ev <= 0.0 {
            return None;
        }
        let mut xs = ResonanceXs::default();

        for g in &self.groups {
            let k = self.wave_number(g.awri, e_ev);
            if k <= 0.0 {
                continue;
            }
            let ac = self.channel_radius(g.awri, g.apl);
            let asc = self.scattering_radius(g.apl);
            let rho = k * ac;
            let rho_hat = k * asc;
            let (p_l, s_l) = penetrability_shift(g.l, rho);
            let phi = phase_shift(g.l, rho_hat);

            // Hard-sphere potential scattering, summed once per l.
            let stat_l = (2 * g.l + 1) as f64;
            xs.total += (4.0 * PI / (k * k)) * stat_l * phi.sin().powi(2);

            for r in &g.resonances {
                // Widths are quoted at |ER|; the neutron width scales with the
                // penetrability ratio, which is what makes a resonance's tail
                // fall off correctly away from its peak.
                let k_r = self.wave_number(g.awri, r.er);
                let rho_r = k_r * ac;
                let (p_r, s_r) = penetrability_shift(g.l, rho_r);
                if p_r <= 0.0 {
                    continue;
                }
                let gn_e = r.gn * p_l / p_r;

                // Level-shift correction to the resonance energy.
                let er_shifted = r.er + (s_r - s_l) * r.gn / (2.0 * p_r);

                let gf = r.gf.abs();
                let gamma = gn_e + r.gg + gf;
                if gamma <= 0.0 {
                    continue;
                }
                let g_j = statistical_factor(self.spi, r.aj);
                let de = e_ev - er_shifted;
                let denom = de * de + 0.25 * gamma * gamma;
                if denom <= 0.0 {
                    continue;
                }
                let pref = PI / (k * k) * g_j;

                // Total: resonance-potential interference included via the
                // cos(2φ) / sin(2φ) terms.
                xs.total +=
                    2.0 * pref * gn_e * (0.5 * gamma * (2.0 * phi).cos() + de * (2.0 * phi).sin())
                        / denom;
                xs.capture += pref * gn_e * r.gg / denom;
                if gf > 0.0 {
                    xs.fission += pref * gn_e * gf / denom;
                }
            }
        }

        // Elastic by subtraction — see the module note on approximations.
        xs.elastic = (xs.total - xs.capture - xs.fission).max(0.0);
        if !xs.total.is_finite() || xs.total < 0.0 {
            return None;
        }
        Some(xs)
    }
}

/// Statistical spin factor `g_J = (2J+1) / (2(2I+1))`.
fn statistical_factor(spi: f64, aj: f64) -> f64 {
    let denom = 2.0 * (2.0 * spi + 1.0);
    if denom <= 0.0 {
        return 0.0;
    }
    (2.0 * aj.abs() + 1.0) / denom
}

/// Hard-sphere penetrability `P_l` and shift `S_l` (ENDF-102 Table D.1).
fn penetrability_shift(l: u32, rho: f64) -> (f64, f64) {
    let r2 = rho * rho;
    match l {
        0 => (rho, 0.0),
        1 => {
            let d = 1.0 + r2;
            (rho * r2 / d, -1.0 / d)
        }
        2 => {
            let d = 9.0 + 3.0 * r2 + r2 * r2;
            (rho * r2 * r2 / d, -(18.0 + 3.0 * r2) / d)
        }
        3 => {
            let r4 = r2 * r2;
            let r6 = r4 * r2;
            let d = 225.0 + 45.0 * r2 + 6.0 * r4 + r6;
            (rho * r6 / d, -(675.0 + 90.0 * r2 + 6.0 * r4) / d)
        }
        _ => {
            // l >= 4 is vanishingly rare in the RRR; fall back to l = 3, which
            // is already strongly suppressed.
            penetrability_shift(3, rho)
        }
    }
}

/// Hard-sphere phase shift `φ_l` (ENDF-102 Table D.1).
fn phase_shift(l: u32, rho: f64) -> f64 {
    let r2 = rho * rho;
    match l {
        0 => rho,
        1 => rho - rho.atan(),
        2 => rho - (3.0 * rho / (3.0 - r2)).atan(),
        3 => rho - ((15.0 * rho - rho * r2) / (15.0 - 6.0 * r2)).atan(),
        _ => phase_shift(3, rho),
    }
}

// ---------------------------------------------------------------------------
// Parsing
// ---------------------------------------------------------------------------

/// An ENDF CONT-style record: six 11-character fields.
fn field(line: &str, i: usize) -> &str {
    let start = i * 11;
    let end = (start + 11).min(line.len());
    if start >= line.len() {
        ""
    } else {
        &line[start..end]
    }
}

/// Parse an ENDF float: `1.234567+5` means `1.234567e5`.
pub fn endf_float(s: &str) -> f64 {
    let t = s.trim();
    if t.is_empty() {
        return 0.0;
    }
    if let Ok(v) = t.parse::<f64>() {
        return v;
    }
    // Insert the missing 'e' before the last +/- that is not the leading sign.
    let bytes = t.as_bytes();
    for i in (1..bytes.len()).rev() {
        if bytes[i] == b'+' || bytes[i] == b'-' {
            let (m, e) = t.split_at(i);
            if let (Ok(mv), Ok(ev)) = (m.parse::<f64>(), e.parse::<i32>()) {
                return mv * 10f64.powi(ev);
            }
        }
    }
    0.0
}

fn endf_int(s: &str) -> i64 {
    s.trim().parse().unwrap_or(0)
}

/// Extract the MF2 / MT151 body lines from a full ENDF tape.
fn mf2_lines(text: &str) -> Vec<&str> {
    text.lines()
        .filter(|l| l.len() >= 75 && l[70..72].trim() == "2" && l[72..75].trim() == "151")
        .collect()
}

/// Parse the resolved-resonance ranges from an ENDF neutron evaluation.
///
/// Returns every range found, supported or not; callers check
/// [`ResonanceRange::is_supported`].
pub fn parse_mf2(text: &str) -> Vec<ResonanceRange> {
    let lines = mf2_lines(text);
    if lines.is_empty() {
        return Vec::new();
    }
    let mut out = Vec::new();
    let mut i = 0usize;

    // HEAD: ZA AWR 0 0 NIS 0
    let nis = endf_int(field(lines[i], 4)).max(0) as usize;
    i += 1;

    for _ in 0..nis {
        if i >= lines.len() {
            break;
        }
        // CONT: ZAI ABN 0 LFW NER 0
        let abn = endf_float(field(lines[i], 1));
        let ner = endf_int(field(lines[i], 4)).max(0) as usize;
        i += 1;

        for _ in 0..ner {
            if i >= lines.len() {
                break;
            }
            // CONT: EL EH LRU LRF NRO NAPS
            let el = endf_float(field(lines[i], 0));
            let eh = endf_float(field(lines[i], 1));
            let lru = endf_int(field(lines[i], 2)).max(0) as u32;
            let lrf = endf_int(field(lines[i], 3)).max(0) as u32;
            let nro = endf_int(field(lines[i], 4)).max(0) as u32;
            let naps = endf_int(field(lines[i], 5)).max(0) as u32;
            i += 1;

            let mut range = ResonanceRange {
                el,
                eh,
                lru,
                lrf,
                spi: 0.0,
                ap: 0.0,
                naps,
                groups: Vec::new(),
                abundance: abn,
            };

            // NRO != 0 means AP is energy-dependent, given as a TAB1 record we
            // do not consume. Mark unsupported rather than misparse.
            if nro != 0 {
                range.lru = 9;
                out.push(range);
                // Cannot reliably skip a TAB1 without parsing it; stop here.
                return out;
            }

            match (lru, lrf) {
                (0, _) => {
                    // CONT: SPI AP 0 0 NLS(=0) 0
                    if i < lines.len() {
                        range.spi = endf_float(field(lines[i], 0));
                        range.ap = endf_float(field(lines[i], 1));
                        i += 1;
                    }
                    out.push(range);
                }
                (1, 1) | (1, 2) | (1, 3) => {
                    if i >= lines.len() {
                        break;
                    }
                    // CONT: SPI AP (LAD) 0 NLS (NLSC)
                    range.spi = endf_float(field(lines[i], 0));
                    range.ap = endf_float(field(lines[i], 1));
                    let nls = endf_int(field(lines[i], 4)).max(0) as usize;
                    i += 1;

                    for _ in 0..nls {
                        if i >= lines.len() {
                            break;
                        }
                        // LIST: AWRI (QX|APL) L (LRX) 6*NRS NRS
                        let awri = endf_float(field(lines[i], 0));
                        let second = endf_float(field(lines[i], 1));
                        let l = endf_int(field(lines[i], 2)).max(0) as u32;
                        let nrs = endf_int(field(lines[i], 5)).max(0) as usize;
                        i += 1;

                        // For LRF=3 the second field is APL (an l-dependent
                        // scattering radius); for LRF=1/2 it is QX, which is a
                        // Q value and must not be read as a radius.
                        let apl = if lrf == 3 { second } else { 0.0 };

                        let mut resonances = Vec::with_capacity(nrs);
                        for _ in 0..nrs {
                            if i >= lines.len() {
                                break;
                            }
                            let line = lines[i];
                            let er = endf_float(field(line, 0));
                            let aj = endf_float(field(line, 1));
                            let (gt, gn, gg, gf) = if lrf == 3 {
                                // Reich-Moore: ER AJ GN GG GFA GFB
                                let gn = endf_float(field(line, 2));
                                let gg = endf_float(field(line, 3));
                                let gfa = endf_float(field(line, 4));
                                let gfb = endf_float(field(line, 5));
                                let gf = gfa.abs() + gfb.abs();
                                (gn + gg + gf, gn, gg, gf)
                            } else {
                                // SLBW / MLBW: ER AJ GT GN GG GF
                                (
                                    endf_float(field(line, 2)),
                                    endf_float(field(line, 3)),
                                    endf_float(field(line, 4)),
                                    endf_float(field(line, 5)),
                                )
                            };
                            resonances.push(Resonance {
                                er,
                                aj,
                                gt,
                                gn,
                                gg,
                                gf,
                            });
                            i += 1;
                        }
                        range.groups.push(LGroup {
                            awri,
                            apl,
                            l,
                            resonances,
                        });
                    }
                    out.push(range);
                }
                _ => {
                    // Unsupported formalism (LRF=7, unresolved). Record it so
                    // the caller can report, then stop: without consuming the
                    // body we cannot find the next range reliably.
                    out.push(range);
                    return out;
                }
            }
        }
    }
    out
}

/// # Test category: resonance parameter parsing and reconstruction
///
/// Invariants tested:
/// - ENDF float parsing handles the implicit-exponent form.
/// - Hard-sphere penetrability, shift and phase reduce correctly for l = 0.
/// - The statistical factor sums to 1 over a complete spin set.
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn endf_float_handles_implicit_exponent() {
        assert!((endf_float(" 1.302700+4") - 13027.0).abs() < 1e-6);
        assert!((endf_float(" 2.675000+1") - 26.75).abs() < 1e-9);
        assert!((endf_float(" 1.000000-5") - 1.0e-5).abs() < 1e-15);
        assert!((endf_float("-1.234000+2") + 123.4).abs() < 1e-9);
        assert!((endf_float("   ") - 0.0).abs() < 1e-15);
        // Already-explicit forms must still work.
        assert!((endf_float("1.5e3") - 1500.0).abs() < 1e-9);
    }

    #[test]
    fn s_wave_penetrability_is_rho_and_shift_is_zero() {
        let (p, s) = penetrability_shift(0, 0.37);
        assert!((p - 0.37).abs() < 1e-12);
        assert!(s.abs() < 1e-12);
        assert!((phase_shift(0, 0.37) - 0.37).abs() < 1e-12);
    }

    #[test]
    fn p_wave_penetrability_is_suppressed_at_low_rho() {
        // P1/P0 = rho^2/(1+rho^2) -> higher l is strongly suppressed as E -> 0,
        // which is what keeps low-energy transport s-wave dominated.
        let (p0, _) = penetrability_shift(0, 0.01);
        let (p1, _) = penetrability_shift(1, 0.01);
        assert!(p1 / p0 < 1.0e-3, "p1/p0 = {}", p1 / p0);
    }

    #[test]
    fn statistical_factors_sum_over_a_spin_set() {
        // For I = 0 the only J is 1/2 (s-wave) and g = 1.
        assert!((statistical_factor(0.0, 0.5) - 1.0).abs() < 1e-12);
        // For I = 5/2 (Al-27), J = 2 and 3 partition the s-wave weight.
        let g2 = statistical_factor(2.5, 2.0);
        let g3 = statistical_factor(2.5, 3.0);
        assert!((g2 + g3 - 1.0).abs() < 1e-12, "g2+g3 = {}", g2 + g3);
    }
}

// ---------------------------------------------------------------------------
// Integration with the MF3 tabulation
// ---------------------------------------------------------------------------

// The MF3 background tables are read as `XsTable`, so `XsTable::at` evaluates
// them under the file's own declared interpolation law. This module used to
// carry a private `interp` that guessed log-log-where-possible instead, because
// the law was not parsed at the time; `endf6::interp_tab1` now reads it.
//
// The guess mattered: Al-27's capture background is three points spanning eight
// decades — (1e-5, 5.4323), (0.0253, 0.108955), (1e3, 0.000309) — whose first
// segment has an ln-ln slope of -0.4989, i.e. the 1/v law to four figures.
// Interpolating that linearly put 0.86 barn just below thermal against a true
// 0.24 and inflated reconstructed Al-27 thermal capture by 18%.

/// Energy grid on which to evaluate the reconstruction inside a range.
///
/// Resonances are far narrower than a transport group, so a plain log grid
/// would step straight over most peaks and under-integrate the group average.
/// The grid therefore combines a log backbone with points placed on each
/// resonance and at multiples of its width.
fn reconstruction_grid(range: &ResonanceRange, mf3_energies: &[f64]) -> Vec<f64> {
    let mut grid: Vec<f64> = Vec::new();
    let (lo, hi) = (range.el.max(1.0e-5), range.eh);
    if !(hi > lo) {
        return grid;
    }

    // Log backbone: 40 points per decade.
    let decades = (hi / lo).log10();
    let n = ((decades * 40.0).ceil() as usize).clamp(64, 40_000);
    for i in 0..=n {
        grid.push(lo * (hi / lo).powf(i as f64 / n as f64));
    }

    // Resonance-resolved points.
    for g in &range.groups {
        for r in &g.resonances {
            if r.er <= 0.0 {
                continue;
            }
            let width = (r.gn + r.gg + r.gf.abs()).max(1.0e-6);
            for m in [0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0] {
                for sign in [-1.0, 1.0] {
                    let e = r.er + sign * m * width;
                    if e > lo && e < hi {
                        grid.push(e);
                    }
                }
            }
        }
    }

    // MF3 nodes inside the range, so the background is represented exactly.
    grid.extend(mf3_energies.iter().copied().filter(|&e| e > lo && e < hi));

    grid.push(lo);
    grid.push(hi);
    grid.sort_by(f64::total_cmp);
    grid.dedup_by(|a, b| (*a - *b).abs() <= f64::EPSILON * a.abs().max(1.0));
    grid
}

/// Cross sections reconstructed from MF2 and **added** to the MF3 background.
///
/// MF3 inside the resolved resonance region is a background correction, not the
/// cross section: it is small, and for some nuclides negative. Adding the two
/// reproduces the evaluation. Verified at thermal against literature values:
///
/// | Nuclide | reconstructed | MF3 background | sum | literature |
/// |---|---|---|---|---|
/// | Al-27 capture | 0.12205 | +0.10895 | 0.23100 | 0.231 barn |
/// | Fe-56 capture | 2.9746 | -0.37890 | 2.5957 | 2.59 barn |
///
/// Returns augmented `(total, elastic, capture)` tables, or `None` when no
/// range is reconstructable — in which case the caller keeps the MF3 tables it
/// already has.
pub fn augment_with_resonances(
    ranges: &[ResonanceRange],
    mf3_total: &XsTable,
    mf3_elastic: &XsTable,
    mf3_capture: &XsTable,
) -> Option<(XsTable, XsTable, XsTable)> {
    let usable: Vec<&ResonanceRange> = ranges.iter().filter(|r| r.is_supported()).collect();
    if usable.is_empty() {
        return None;
    }

    let mf3_energies: Vec<f64> = mf3_total.points.iter().map(|(e, _)| *e).collect();
    let mut total = Vec::new();
    let mut elastic = Vec::new();
    let mut capture = Vec::new();

    for range in &usable {
        for e in reconstruction_grid(range, &mf3_energies) {
            let Some(x) = range.cross_sections(e) else {
                continue;
            };
            // Background can be negative; clamp only the final sum.
            total.push((e, (x.total + mf3_total.at(e)).max(0.0)));
            elastic.push((e, (x.elastic + mf3_elastic.at(e)).max(0.0)));
            capture.push((e, (x.capture + mf3_capture.at(e)).max(0.0)));
        }
    }
    if total.is_empty() {
        return None;
    }

    // Outside every reconstructed range the MF3 tabulation is the real cross
    // section, so carry those points through unchanged.
    let outside = |e: f64| !usable.iter().any(|r| r.contains(e));
    // The reconstructed region is dense enough that the interpolation law
    // barely matters inside it; outside, the original MF3 points are carried
    // through unchanged, so the file's own law is kept for those segments.
    let merge = |mut recon: Vec<(f64, f64)>, mf3: &XsTable| -> XsTable {
        recon.extend(mf3.points.iter().copied().filter(|(e, _)| outside(*e)));
        recon.sort_by(|a, b| a.0.total_cmp(&b.0));
        recon.dedup_by(|a, b| a.0 == b.0);
        XsTable::new(recon, mf3.interp.clone())
    };
    Some((
        merge(total, mf3_total),
        merge(elastic, mf3_elastic),
        merge(capture, mf3_capture),
    ))
}
