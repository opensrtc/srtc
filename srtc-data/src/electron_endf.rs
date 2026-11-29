//! Parser for JENDL-5 electro-atomic interaction data (ENDF-6 MF23/MF26).
//!
//! The runtime transport collapses a 3D electron random walk onto a 1D depth
//! axis. The physically grounded scale for that collapse is the elastic
//! *transport* cross section
//!
//! ```text
//!     sigma_tr(E) = sigma_elastic(E) * (1 - mu_bar(E))
//! ```
//!
//! where `mu_bar(E)` is the mean scattering cosine from the MF26 MT525 angular
//! distribution and `sigma_elastic(E)` is the MF23 MT525 cross section. This
//! replaces the previous radiation-length Highland estimate plus hand-tuned
//! geometry constants with data-derived multiple-scattering strength.

use crate::endf::parse_endf_float;

/// Number of elastic angular Legendre moments `⟨P_l⟩` (l = 1..=N) extracted from
/// the MF26 MT525 distribution for the Goudsmit–Saunderson condensed-history
/// solve. The single-scattering DCS is sharply forward-peaked (μ̄ → 1), so its
/// moments fall off slowly and a high order is needed to resolve the
/// plural-scattering backscatter tail. `l = 0` is the norm (≡ 1).
pub const N_ANGULAR_MOMENTS: usize = 16;

/// Electron transport data extracted for a single nuclide/element.
#[derive(Debug, Clone, Default)]
pub struct ElectronEndf {
    /// Elastic transport cross section `sigma_el * (1 - mu_bar)` in barn, vs energy [eV].
    pub transport_barn: Vec<(f64, f64)>,
    /// Mean scattering cosine `mu_bar` vs energy [eV] (diagnostic / mixing).
    pub mu_bar: Vec<(f64, f64)>,
    /// Elastic angular Legendre moments `⟨P_l⟩`, `l = 1..=N_ANGULAR_MOMENTS`, vs
    /// energy [eV], from the MF26 MT525 single-scattering distribution.
    /// `moments[0] = ⟨P_1⟩ = mu_bar`. Drives the GS transport-XS series
    /// `G_l = N·σ_el·(1 − ⟨P_l⟩)`.
    pub angular_moments: Vec<(f64, Vec<f64>)>,
    /// Total elastic (MT525) cross section in barn, vs energy [eV].
    pub elastic_barn: Vec<(f64, f64)>,
    /// Bremsstrahlung (MT527) cross section in barn, vs energy [eV].
    pub bremsstrahlung_barn: Vec<(f64, f64)>,
    /// Bremsstrahlung PHOTON energy spectra from MF26 MT527 (LAW=1): per
    /// incident electron energy [eV], the normalized photon density
    /// `(E_γ [eV], p [1/eV])`. These are the evaluation's Seltzer–Berger-
    /// derived shapes (JENDL-5 verified: unit-normalized, ⟨E_γ⟩/E ≈ 2.6 % at
    /// 10 MeV in Al). Empty when the section is absent.
    pub brems_spectra: Vec<(f64, Vec<(f64, f64)>)>,
}

const MAX_POINTS: usize = 400;

/// Parse the MF23 elastic (MT525) cross section and MF26 MT525 angular
/// distribution, returning the elastic transport cross section and mean cosine.
pub fn parse_electron_endf(text: &str) -> ElectronEndf {
    let lines: Vec<String> = text.lines().map(|line| format!("{line:<80}")).collect();

    let elastic_barn = parse_mf23_mt(&lines, 525);
    let angular_moments = parse_mf26_mt525_moments(&lines, N_ANGULAR_MOMENTS);
    // mu_bar ≡ ⟨P_1⟩, the first moment, kept for the transport XS and diagnostics.
    let mu_bar: Vec<(f64, f64)> = angular_moments
        .iter()
        .filter_map(|(e, m)| m.first().map(|&p1| (*e, p1)))
        .collect();
    let bremsstrahlung_barn = parse_mf23_mt(&lines, 527);
    let brems_spectra = parse_mf26_mt527_photon_spectra(&lines);

    let transport_barn = elastic_transport(&elastic_barn, &mu_bar);

    ElectronEndf {
        transport_barn: subsample(&transport_barn),
        mu_bar: subsample(&mu_bar),
        angular_moments: subsample_moments(&angular_moments),
        elastic_barn: subsample(&elastic_barn),
        bremsstrahlung_barn: subsample(&bremsstrahlung_barn),
        brems_spectra,
    }
}

/// Read the MF26 MT527 LAW=1 spectra: the bremsstrahlung PHOTON energy
/// distributions `p(E_γ | E_inc)` (normalized per eV). Layout mirrors MT525:
/// HEAD, TAB1 multiplicity, TAB2 over incident energies, then per-E blocks of
/// `(E_γ, p)` pairs. (JENDL-5 labels the subsection ZAP=11, but the content is
/// the photon spectrum — verified by ⟨E'⟩/E ≪ 1 and the 1/k-falling shape; the
/// electron subsection is the later LAW=8 energy-loss table.)
fn parse_mf26_mt527_photon_spectra(lines: &[String]) -> Vec<(f64, Vec<(f64, f64)>)> {
    let Some(start) = find_section(lines, 26, 527) else {
        return Vec::new();
    };
    let (_mult, mut cursor) = read_tab1(lines, start + 1, 26, 527);
    if cursor >= lines.len() {
        return Vec::new();
    }
    let nr = field_usize(&lines[cursor], 4);
    let ne = field_usize(&lines[cursor], 5);
    cursor += 1;
    cursor += interp_lines(nr);

    let mut out = Vec::new();
    for _ in 0..ne {
        if cursor >= lines.len() || !in_section(&lines[cursor], 26, 527) {
            break;
        }
        let energy_ev = field_f64(&lines[cursor], 1);
        let np = field_usize(&lines[cursor], 5);
        cursor += 1;
        let mut pairs: Vec<(f64, f64)> = Vec::with_capacity(np);
        while pairs.len() < np && cursor < lines.len() {
            append_pairs(&lines[cursor], np - pairs.len(), &mut pairs);
            cursor += 1;
        }
        if pairs.len() >= 2 && energy_ev > 0.0 {
            out.push((energy_ev, pairs));
        }
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out
}

/// Elastic transport cross section on the elastic-xs energy grid (denser than
/// the angular grid); `mu_bar` is log-interpolated onto it.
fn elastic_transport(elastic_barn: &[(f64, f64)], mu_bar: &[(f64, f64)]) -> Vec<(f64, f64)> {
    if elastic_barn.is_empty() || mu_bar.is_empty() {
        return Vec::new();
    }
    elastic_barn
        .iter()
        .map(|&(energy_ev, sigma_barn)| {
            let mu = interp_loglin(mu_bar, energy_ev).clamp(-1.0, 1.0);
            (energy_ev, sigma_barn * (1.0 - mu).max(0.0))
        })
        .collect()
}

/// Read a generic MF23 TAB1 cross section (energy [eV], sigma [barn]).
fn parse_mf23_mt(lines: &[String], target_mt: u32) -> Vec<(f64, f64)> {
    let Some(start) = find_section(lines, 23, target_mt) else {
        return Vec::new();
    };
    // line[start] = HEAD; line[start+1] = TAB1 control.
    read_tab1(lines, start + 1, 23, target_mt).0
}

/// Read MF26 MT525 angular distribution -> Legendre moments `⟨P_l⟩(E_inc)`.
///
/// Returns, per incident energy, the vector `[⟨P_1⟩, …, ⟨P_l_max⟩]` of the
/// single-scattering elastic distribution (`⟨P_0⟩ ≡ 1` by normalization). These
/// are the inputs to the GS transport-XS series; the l=1 moment is `mu_bar`.
///
/// Layout (validated against JENDL-5 electro-atomic files):
///   HEAD            : ZA AWR .. NK
///   TAB1 (mult)     : ZAP AWP LIP LAW NR NP   (+ interp + data)  -- skipped
///   TAB2 (angular)  : C1 C2 L1 L2 NR NE       (+ interp)
///   per incident E  : CONT  C1 E_inc L1 L2 NW NP, then NP (mu,f) pairs
fn parse_mf26_mt525_moments(lines: &[String], l_max: usize) -> Vec<(f64, Vec<f64>)> {
    let Some(start) = find_section(lines, 26, 525) else {
        return Vec::new();
    };
    // Skip HEAD (start), then the multiplicity TAB1 at start+1.
    let (_mult, mut cursor) = read_tab1(lines, start + 1, 26, 525);
    if cursor >= lines.len() {
        return Vec::new();
    }
    // TAB2 control: NR in field 4, NE in field 5.
    let nr = field_usize(&lines[cursor], 4);
    let ne = field_usize(&lines[cursor], 5);
    cursor += 1;
    cursor += interp_lines(nr);

    let mut out = Vec::new();
    for _ in 0..ne {
        if cursor >= lines.len() {
            break;
        }
        if !in_section(&lines[cursor], 26, 525) {
            break;
        }
        let energy_ev = field_f64(&lines[cursor], 1);
        let np = field_usize(&lines[cursor], 5);
        cursor += 1;
        let mut pairs: Vec<(f64, f64)> = Vec::with_capacity(np);
        while pairs.len() < np && cursor < lines.len() {
            append_pairs(&lines[cursor], np - pairs.len(), &mut pairs);
            cursor += 1;
        }
        if pairs.len() >= 2 {
            if let Some(moments) = legendre_moments(&pairs, l_max) {
                out.push((energy_ev, moments));
            }
        }
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out
}

/// Legendre polynomial `P_l(x)` via the three-term recurrence.
fn legendre_p(l: usize, x: f64) -> f64 {
    if l == 0 {
        return 1.0;
    }
    let (mut p_prev, mut p_cur) = (1.0, x);
    for n in 1..l {
        let n_f = n as f64;
        let p_next = ((2.0 * n_f + 1.0) * x * p_cur - n_f * p_prev) / (n_f + 1.0);
        p_prev = p_cur;
        p_cur = p_next;
    }
    p_cur
}

/// Normalized Legendre moments `⟨P_l⟩ = ∫P_l(μ)f(μ)dμ / ∫f(μ)dμ`, `l = 1..=l_max`,
/// of a tabulated `(μ, f)` distribution.
///
/// `f` is linearly interpolated within each tabulated interval (ENDF LTT=2 style),
/// and each interval is sub-sampled so the oscillating `P_l` is integrated
/// accurately even on the coarse MF26 angular grid — the mean-cosine trapezoid is
/// too crude for `l > 1`.
fn legendre_moments(pairs: &[(f64, f64)], l_max: usize) -> Option<Vec<f64>> {
    const SUB: usize = 16;
    let mut norm = 0.0;
    let mut acc = vec![0.0f64; l_max + 1]; // acc[l] = ∫ P_l f dμ
    for w in pairs.windows(2) {
        let (mu0, f0) = w[0];
        let (mu1, f1) = w[1];
        let dmu = mu1 - mu0;
        if dmu <= 0.0 {
            continue;
        }
        // Composite trapezoid over SUB sub-nodes; f linear, P_l exact.
        for k in 0..=SUB {
            let t = k as f64 / SUB as f64;
            let mu = mu0 + t * dmu;
            let f = f0 + t * (f1 - f0);
            let wq = if k == 0 || k == SUB { 0.5 } else { 1.0 } * (dmu / SUB as f64);
            norm += wq * f;
            for l in 0..=l_max {
                acc[l] += wq * f * legendre_p(l, mu);
            }
        }
    }
    if norm <= 0.0 {
        return None;
    }
    // Return l = 1..=l_max (l=0 is the norm check ≡ 1).
    Some((1..=l_max).map(|l| acc[l] / norm).collect())
}

/// Read a TAB1 starting at `control_line` (the line holding NR in field 4 and
/// NP in field 5). Returns the (x, y) points and the index just past the data.
fn read_tab1(lines: &[String], control_line: usize, mf: u32, mt: u32) -> (Vec<(f64, f64)>, usize) {
    if control_line >= lines.len() {
        return (Vec::new(), control_line);
    }
    let nr = field_usize(&lines[control_line], 4);
    let np = field_usize(&lines[control_line], 5);
    let mut cursor = control_line + 1 + interp_lines(nr);
    let mut points: Vec<(f64, f64)> = Vec::with_capacity(np);
    while points.len() < np && cursor < lines.len() {
        if !in_section(&lines[cursor], mf, mt) {
            break;
        }
        append_pairs(&lines[cursor], np - points.len(), &mut points);
        cursor += 1;
    }
    (points, cursor)
}

/// Reference mean cosine (≡ `⟨P_1⟩`) kept as a cross-check for the general
/// [`legendre_moments`] integrator.
#[allow(dead_code)]
fn mean_cosine(pairs: &[(f64, f64)]) -> Option<f64> {
    let norm = trapz(pairs, |_mu, f| f);
    if norm <= 0.0 {
        return None;
    }
    let first = trapz(pairs, |mu, f| mu * f);
    Some(first / norm)
}

/// Trapezoidal integral of `weight(mu, f)` over the tabulated (mu, f) pairs.
#[allow(dead_code)]
fn trapz(pairs: &[(f64, f64)], weight: impl Fn(f64, f64) -> f64) -> f64 {
    let mut acc = 0.0;
    for window in pairs.windows(2) {
        let (mu0, f0) = window[0];
        let (mu1, f1) = window[1];
        let dmu = mu1 - mu0;
        acc += 0.5 * dmu * (weight(mu0, f0) + weight(mu1, f1));
    }
    acc
}

fn interp_loglin(points: &[(f64, f64)], x: f64) -> f64 {
    if points.is_empty() {
        return 0.0;
    }
    if x <= points[0].0 {
        return points[0].1;
    }
    if x >= points[points.len() - 1].0 {
        return points[points.len() - 1].1;
    }
    for window in points.windows(2) {
        let (x0, y0) = window[0];
        let (x1, y1) = window[1];
        if x0 <= x && x <= x1 {
            if x0 <= 0.0 || x1 <= 0.0 {
                let t = (x - x0) / (x1 - x0);
                return y0 + t * (y1 - y0);
            }
            let t = (x.ln() - x0.ln()) / (x1.ln() - x0.ln());
            return y0 + t * (y1 - y0);
        }
    }
    points[points.len() - 1].1
}

/// Append up to `needed` (and at most 3) `(x, y)` pairs from one ENDF data line.
fn append_pairs(line: &str, needed: usize, points: &mut Vec<(f64, f64)>) {
    for pair_index in 0..3 {
        // Every iteration that does not break pushes exactly one pair, so the
        // loop index IS the number appended so far.
        if pair_index >= needed {
            break;
        }
        let start = pair_index * 22;
        if start + 22 > line.len() {
            break;
        }
        let x = parse_endf_float(&line[start..start + 11]).unwrap_or(0.0);
        let y = parse_endf_float(&line[start + 11..start + 22]).unwrap_or(0.0);
        points.push((x, y));
    }
}

fn interp_lines(nr: usize) -> usize {
    // NR interpolation regions => 2*NR ints, 6 ints per line.
    nr.div_ceil(3)
}

fn field_f64(line: &str, field_index: usize) -> f64 {
    let start = field_index * 11;
    let end = start + 11;
    if end > line.len() {
        return 0.0;
    }
    parse_endf_float(&line[start..end]).unwrap_or(0.0)
}

fn field_usize(line: &str, field_index: usize) -> usize {
    let start = field_index * 11;
    let end = start + 11;
    if end > line.len() {
        return 0;
    }
    let token = line[start..end].trim();
    if token.is_empty() {
        return 0;
    }
    token.parse::<f64>().map(|v| v as usize).unwrap_or(0)
}

fn record_mf_mt(line: &str) -> Option<(u32, u32)> {
    if line.len() < 75 {
        return None;
    }
    let mf = line[70..72].trim().parse().ok()?;
    let mt = line[72..75].trim().parse().ok()?;
    Some((mf, mt))
}

fn in_section(line: &str, mf: u32, mt: u32) -> bool {
    record_mf_mt(line) == Some((mf, mt))
}

/// Index of the HEAD line of section (mf, mt).
fn find_section(lines: &[String], mf: u32, mt: u32) -> Option<usize> {
    lines.iter().position(|line| in_section(line, mf, mt))
}

fn subsample(points: &[(f64, f64)]) -> Vec<(f64, f64)> {
    let mut filtered: Vec<(f64, f64)> = points
        .iter()
        .copied()
        .filter(|(x, y)| *x > 0.0 && y.is_finite())
        .collect();
    filtered.sort_by(|a, b| a.0.total_cmp(&b.0));
    filtered.dedup_by(|a, b| (a.0 - b.0).abs() < 1e-9);
    if filtered.len() <= MAX_POINTS {
        return filtered;
    }
    let step = filtered.len() as f64 / MAX_POINTS as f64;
    let mut out = Vec::with_capacity(MAX_POINTS);
    let mut cursor = 0.0;
    while out.len() < MAX_POINTS {
        let index = (cursor as usize).min(filtered.len() - 1);
        out.push(filtered[index]);
        cursor += step;
    }
    out
}

/// Energy-grid decimation for the `(E, [⟨P_l⟩])` moment series (mirrors
/// [`subsample`], keeping the full moment vector at each retained energy).
fn subsample_moments(points: &[(f64, Vec<f64>)]) -> Vec<(f64, Vec<f64>)> {
    let mut filtered: Vec<(f64, Vec<f64>)> = points
        .iter()
        .filter(|(x, m)| *x > 0.0 && m.iter().all(|v| v.is_finite()))
        .cloned()
        .collect();
    filtered.sort_by(|a, b| a.0.total_cmp(&b.0));
    filtered.dedup_by(|a, b| (a.0 - b.0).abs() < 1e-9);
    if filtered.len() <= MAX_POINTS {
        return filtered;
    }
    let step = filtered.len() as f64 / MAX_POINTS as f64;
    let mut out = Vec::with_capacity(MAX_POINTS);
    let mut cursor = 0.0;
    while out.len() < MAX_POINTS {
        let index = (cursor as usize).min(filtered.len() - 1);
        out.push(filtered[index].clone());
        cursor += step;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::endf6::read_dat_from_zip;
    use std::path::PathBuf;

    fn al_electron_text() -> Option<String> {
        let zip = PathBuf::from("../data/reference/endf/jendl-5/e/e_013-Al-0_1300.zip");
        if !zip.exists() {
            return None;
        }
        read_dat_from_zip(&zip).ok()
    }

    /// Screened-Rutherford (Wentzel) single-scattering distribution moment
    /// `⟨P_l⟩` for screening parameter `eta`, integrated in the peak-resolving
    /// variable `u = 1 + 2η − μ` (weight `2η(1+η)/u²` concentrates at small u).
    fn sr_moment(eta: f64, l: usize) -> f64 {
        let (u_lo, u_hi) = (2.0 * eta, 2.0 + 2.0 * eta);
        let n = 200_000;
        let a = 2.0 * eta * (1.0 + eta); // normalization constant
        let (mut num, mut den) = (0.0, 0.0);
        let (ln_lo, ln_hi) = (u_lo.ln(), u_hi.ln());
        let mut prev_u = u_lo;
        for k in 1..=n {
            let u = (ln_lo + (ln_hi - ln_lo) * k as f64 / n as f64).exp();
            let du = u - prev_u;
            // midpoint of the log-step
            let um = 0.5 * (u + prev_u);
            let mu = (1.0 + 2.0 * eta - um).clamp(-1.0, 1.0);
            let p = a / (um * um);
            num += p * legendre_p(l, mu) * du;
            den += p * du;
            prev_u = u;
        }
        num / den
    }

    /// Bisect the SR screening parameter so `⟨P_1⟩_SR(η) = mu_bar`.
    fn sr_fit_eta(mu_bar: f64) -> f64 {
        let (mut lo, mut hi) = (1e-6, 5.0);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            // mu_bar rises toward 1 as eta -> 0.
            if sr_moment(mid, 1) < mu_bar {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        0.5 * (lo + hi)
    }

    fn at_energy(m: &[(f64, Vec<f64>)], e_ev: f64) -> &Vec<f64> {
        &m.iter()
            .min_by(|a, b| (a.0 - e_ev).abs().total_cmp(&(b.0 - e_ev).abs()))
            .unwrap()
            .1
    }

    #[test]
    fn moments_match_analytic() {
        // f(μ) = 1 + μ on a fine grid: analytic ⟨P_1⟩ = 1/3, ⟨P_2⟩ = 0.
        let pairs: Vec<(f64, f64)> = (0..=400)
            .map(|k| {
                let mu = -1.0 + 2.0 * k as f64 / 400.0;
                (mu, 1.0 + mu)
            })
            .collect();
        let m = legendre_moments(&pairs, 4).unwrap();
        assert!(
            (m[0] - 1.0 / 3.0).abs() < 1e-4,
            "⟨P_1⟩ = {} (want 1/3)",
            m[0]
        );
        assert!(m[1].abs() < 1e-4, "⟨P_2⟩ = {} (want 0)", m[1]);
        // On the same fine grid the integrator agrees with the trapezoid mean cosine.
        assert!((m[0] - mean_cosine(&pairs).unwrap()).abs() < 1e-4);
    }

    #[test]
    fn moments_forward_peaked_and_rise_with_energy() {
        let Some(text) = al_electron_text() else {
            return;
        };
        let data = parse_electron_endf(&text);
        assert!(!data.angular_moments.is_empty(), "expected angular moments");
        // Forward-peaked: 1 > ⟨P_1⟩ > ⟨P_2⟩ > … > 0 (moments of a peak near μ=1).
        let lo = at_energy(&data.angular_moments, 1.0e4);
        for w in lo.windows(2) {
            assert!(
                w[0] >= w[1] - 1e-6,
                "moments not monotone: {} < {}",
                w[0],
                w[1]
            );
        }
        assert!(lo[0] > 0.0 && lo[0] < 1.0, "⟨P_1⟩(10 keV) = {}", lo[0]);
        // ⟨P_1⟩ rises toward 1 with energy (sharper forward peak).
        let hi = at_energy(&data.angular_moments, 1.0e7);
        assert!(hi[0] > lo[0], "⟨P_1⟩ should rise: {} -> {}", lo[0], hi[0]);
        println!(
            "Al ⟨P_l⟩ @10keV: {:?}",
            lo.iter()
                .take(6)
                .map(|v| (v * 1000.0).round() / 1000.0)
                .collect::<Vec<_>>()
        );
    }

    #[test]
    fn screened_rutherford_crosscheck() {
        // Fit η to the extracted ⟨P_1⟩, then predict ⟨P_2⟩, ⟨P_3⟩ from SR and
        // compare to the extracted values. Close agreement means the DCS is
        // SR-like and the high-l analytic tail (Phase-1 risk mitigation) is valid.
        let Some(text) = al_electron_text() else {
            return;
        };
        let data = parse_electron_endf(&text);
        println!("\nscreened-Rutherford cross-check (Al):");
        println!("   E        <P1>    eta      <P2>data <P2>SR   <P3>data <P3>SR");
        for e in [1.0e4, 1.0e5, 1.0e6, 2.0e6] {
            let m = at_energy(&data.angular_moments, e);
            if m.len() < 3 {
                continue;
            }
            let eta = sr_fit_eta(m[0]);
            let (p2_sr, p3_sr) = (sr_moment(eta, 2), sr_moment(eta, 3));
            println!(
                "{:8.0}  {:.4}  {:.2e}  {:.4}   {:.4}   {:.4}   {:.4}",
                e, m[0], eta, m[1], p2_sr, m[2], p3_sr
            );
        }
    }

    #[test]
    fn gs_construction_first_moment_matches_exp_decay() {
        // GS multiple-scattering distribution after path s:
        //   f(μ,s) = Σ_l (2l+1)/2 · exp(-s·G_l) · P_l(μ),  G_l = (1 - ⟨P_l⟩)  [σ_el·N ≡ 1]
        // Its first moment must equal exp(-s·G_1) analytically. Validates the GS
        // construction from the extracted moments and reports the moments/step at
        // which f goes negative (the convergence limit for a given path).
        let Some(text) = al_electron_text() else {
            return;
        };
        let data = parse_electron_endf(&text);
        let m = at_energy(&data.angular_moments, 1.0e5).clone(); // 100 keV
        let l_max = m.len();
        let g: Vec<f64> = m.iter().map(|&p| 1.0 - p).collect(); // G_l (l=1..L), σ_el·N≡1

        let eval = |mu: f64, s: f64| -> f64 {
            // l=0 term: (1/2)·exp(0)·1 = 0.5 ; l>=1 use g[l-1]
            let mut f = 0.5;
            for l in 1..=l_max {
                let coef = (2.0 * l as f64 + 1.0) * 0.5;
                f += coef * (-s * g[l - 1]).exp() * legendre_p(l, mu);
            }
            f
        };
        for &s in &[0.1, 0.5, 1.0, 3.0] {
            // numeric first moment of the GS distribution
            let n = 40_000;
            let (mut num, mut den, mut min_f) = (0.0, 0.0, f64::INFINITY);
            for k in 0..=n {
                let mu = -1.0 + 2.0 * k as f64 / n as f64;
                let f = eval(mu, s);
                let w = if k == 0 || k == n { 0.5 } else { 1.0 } * (2.0 / n as f64);
                num += w * mu * f;
                den += w * f;
                min_f = min_f.min(f);
            }
            let mu_bar_ms = num / den;
            let expected = (-s * g[0]).exp();
            println!(
                "s={:.1}: <mu>_MS={:.5} exp(-s·G1)={:.5} (min f={:+.3}, {})",
                s,
                mu_bar_ms,
                expected,
                min_f,
                if min_f >= -1e-6 {
                    "non-neg"
                } else {
                    "NEG: need more moments"
                }
            );
            assert!(
                (mu_bar_ms - expected).abs() < 5e-3,
                "GS first moment {} != exp(-s·G1) {}",
                mu_bar_ms,
                expected
            );
        }
    }

    #[test]
    fn parses_aluminum_electron_transport() {
        let Some(text) = al_electron_text() else {
            return;
        };
        let data = parse_electron_endf(&text);
        assert!(!data.mu_bar.is_empty(), "expected mu_bar table");
        assert!(!data.transport_barn.is_empty(), "expected transport xs");

        // mu_bar is forward peaked and increases toward 1 with energy.
        let low = data
            .mu_bar
            .iter()
            .find(|(e, _)| *e >= 1.0e3)
            .map(|(_, m)| *m)
            .unwrap();
        let high = data
            .mu_bar
            .iter()
            .rev()
            .find(|(e, _)| *e <= 1.0e8)
            .map(|(_, m)| *m)
            .unwrap();
        assert!(low > 0.5 && low < 1.0, "low-energy mu_bar={low}");
        assert!(
            high > low,
            "mu_bar should rise with energy: {low} -> {high}"
        );

        // transport xs = sigma_el * (1 - mu_bar) > 0 and finite.
        assert!(data
            .transport_barn
            .iter()
            .all(|(_, s)| s.is_finite() && *s >= 0.0));
    }
}
