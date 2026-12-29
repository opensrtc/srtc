//! Screened-Rutherford condensed-history multiple scattering for forward electrons.
//!
//! The electron elastic mean free path is ~nm (σ_total / σ_transport ≈ 550× at
//! 2 MeV, μ̄ → 1), so analog single-scattering Monte Carlo is infeasible — see
//! `docs/CONDENSED_HISTORY_MS_SCOPE.md`. Instead we condense the walk.
//!
//! Phase 1 established that the JENDL-5 elastic distribution is
//! **screened-Rutherford** (Wentzel): a single screening parameter `η` fit from
//! the mean cosine μ̄ reproduces the higher Legendre moments to <1 %. So the whole
//! angular model is `η(μ̄)`, and μ̄ is already in the multigroup library — no new
//! data is needed.
//!
//! Wentzel single-scattering distribution (cos θ = μ):
//! ```text
//!     p(μ) = A / (1 − μ + 2η)²,   A = 2η(1+η)   (normalized on μ ∈ [−1, 1])
//! ```
//!
//! We use the Penelope-style **mixed (Class-II)** scheme: split at `μ_cut`.
//! * *Soft* (μ > μ_cut): many small forward deflections → one small-angle Gaussian
//!   per step, driven by the soft first transport cross section `G₁_soft`.
//! * *Hard* (μ ≤ μ_cut): rare large-angle single scatters sampled analog from the
//!   restricted Wentzel CDF — these carry the physical back-scatter tail. Because
//!   the distribution is forward-peaked, the hard rate `σ_hard` is small and the
//!   analog sampling is cheap.
//!
//! Inputs at runtime are μ̄ and the volumetric first transport cross section
//! `G₁ = N·σ_el·(1 − μ̄)` (the multigroup `σ_transport`).

use rand::Rng;
use rand::RngCore;

/// Split of the elastic scattering into soft (condensed) and hard (analog) parts.
#[derive(Debug, Clone, Copy)]
pub struct MscSplit {
    /// Wentzel screening parameter fit from μ̄.
    pub eta: f64,
    /// Hard-collision macroscopic cross section [1/cm] (μ ≤ μ_cut single scatters).
    pub sigma_hard_cm1: f64,
    /// Soft first transport cross section [1/cm] for the small-angle Gaussian.
    pub g1_soft_cm1: f64,
    /// The cutoff used.
    pub mu_cut: f64,
    /// Mean scattering cosine μ̄ the split was fit to (for the GS `G_l` series).
    pub mu_bar: f64,
    /// Full first transport cross section `G₁` [1/cm] (soft+hard) — the GS magnitude.
    pub g1_total_cm1: f64,
}

/// `⟨1 − μ⟩` of the full Wentzel distribution (closed form) — used to invert μ̄.
fn wentzel_one_minus_mubar(eta: f64) -> f64 {
    // 1 − μ̄ = 2η(1+η)·ln((1+η)/η) − 2η
    2.0 * eta * (1.0 + eta) * ((1.0 + eta) / eta).ln() - 2.0 * eta
}

/// Fit the Wentzel screening parameter η so the model mean cosine matches `mu_bar`.
/// `1 − μ̄` is monotonically **increasing** in η (more screening → less
/// forward-peaked → larger 1 − μ̄), so bisect accordingly.
pub fn sr_eta_from_mubar(mu_bar: f64) -> f64 {
    // The fit is a 90-step bisection with a `ln` per step, and the tracker asks
    // for it on every flight step with a μ̄ that takes one value per
    // (material, group). Memoised per thread on the exact bit pattern, so the
    // result is identical to solving it again — this was ~65% of proton
    // transport time (docs/EFFICIENCY_CAMPAIGN.md P2, finding 3).
    const SLOTS: usize = 1024;
    thread_local! {
        static MEMO: std::cell::RefCell<Vec<(u64, f64)>> =
            std::cell::RefCell::new(vec![(u64::MAX, 0.0); SLOTS]);
    }
    let bits = mu_bar.to_bits();
    let slot = (bits.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 54) as usize;
    MEMO.with(|m| {
        let mut m = m.borrow_mut();
        if m[slot].0 == bits {
            return m[slot].1;
        }
        let eta = sr_eta_solve(mu_bar);
        m[slot] = (bits, eta);
        eta
    })
}

fn sr_eta_solve(mu_bar: f64) -> f64 {
    let target = (1.0 - mu_bar).clamp(1.0e-9, 2.0);
    let (mut lo, mut hi) = (1.0e-12_f64, 50.0_f64);
    for _ in 0..90 {
        let mid = 0.5 * (lo + hi);
        if wentzel_one_minus_mubar(mid) < target {
            lo = mid; // need larger η to raise (1−μ̄)
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Soft/hard split built directly from the Molière-screened Wentzel law, summed
/// over the material's elements — the CH-MS default since 2026-11-23.
///
/// `elements` is `(Z, atom density [atoms / (b·cm)])` per constituent; the
/// screening parameter is Molière's,
/// `η = ¼ (α Z^{1/3} / 0.885)² (m c² / p c)² · [1.13 + 3.76 (αZ/β)²]`.
///
/// This replaces the Highland width `(13.6/βpc)²/X₀` as the CH-MS magnitude.
/// Highland is a thin-foil Gaussian-width fit, not a transport cross section:
/// against this form it is 12 % too strong in Al at 5 MeV and 42 % at 1 MeV,
/// and single-particle tracks stopped 8–9 % shallower than Geant4 at every
/// quantile with path length right (docs/ELECTRON_ADJOINT_CHMS_LOG.md, M8).
///
/// Per element, with `K = (r_e m c²)² Z(Z+1) / (β p c)²` and `u = 1 − μ + 2η`:
///
/// ```text
///   dσ/dμ      = 2πK / u²
///   σ_hard     = 2πK · (1/u_c − 1/u_back)                    (μ ≤ μ_cut)
///   σ_tr,soft  = 2πK · [ln(u_c/2η) − (1 − 2η/u_c)]           (μ > μ_cut)
/// ```
///
/// Both parts carry the first-order **Mott** correction (McKinley–Feshbach,
/// `R = 1 − β² x² + π α β Z · x(1 − x)`, `x = sin(θ/2)`), averaged analytically
/// over each part's own angular weight. It strengthens large-angle scattering
/// at high Z (W: hard tail ×~1.2) and slightly weakens it at low Z (Al: ×~0.9).
/// McKinley–Feshbach is first order in `αZ`; for W it under-states the true
/// Mott ratio, which is the documented residual (W stops ~5–10 % deep).
/// `mott = false` gives pure screened Rutherford.
///
/// Unlike [`msc_split`], nothing here depends on the library's tabulated μ̄,
/// whose `1 − μ̄` loses precision near μ̄ → 1 (6× off this form at 5 MeV in Al).
pub fn moliere_msc_split(
    elements: impl Iterator<Item = (f64, f64)>,
    e_mev: f64,
    mu_cut: f64,
    mott: bool,
) -> Option<MscSplit> {
    const RE_CM: f64 = 2.817_940_326_2e-13;
    const MC2: f64 = 0.510_998_95;
    const ALPHA: f64 = 1.0 / 137.035_999;
    let etot = e_mev + MC2;
    let pc2 = (etot * etot - MC2 * MC2).max(0.0);
    if pc2 <= 0.0 {
        return None;
    }
    let beta2 = pc2 / (etot * etot);
    let beta = beta2.sqrt();
    let xc = (0.5 * (1.0 - mu_cut)).max(1.0e-12).sqrt();
    // Hard-range averages of x(1−x) and x² under weight dx/x³ on [x_c, 1].
    let hard_den = 0.5 * (1.0 / (xc * xc) - 1.0);
    let hard_x1mx = ((1.0 / xc - 1.0) + xc.ln()) / hard_den;
    let hard_x2 = -xc.ln() / hard_den;

    let (mut sig_el, mut sig_hard, mut g1_soft, mut g1_tot) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    // Hard-rate-weighted screening parameter (numerator, weight sum).
    let (mut eta_w, mut w_sum) = (0.0f64, 0.0f64);
    for (z, n_b_cm) in elements {
        if z <= 0.0 || n_b_cm <= 0.0 {
            continue;
        }
        let eta = 0.25
            * (ALPHA * z.cbrt() / 0.885).powi(2)
            * (MC2 * MC2 / pc2)
            * (1.13 + 3.76 * (ALPHA * z).powi(2) / beta2);
        let two_pi_k_n =
            n_b_cm * 1.0e24 * std::f64::consts::TAU * (RE_CM * MC2).powi(2) * z * (z + 1.0)
                / (beta2 * pc2);
        let two_eta = 2.0 * eta;
        let uc = 1.0 - mu_cut + two_eta;
        let u_back = 2.0 + two_eta;
        let hard = 1.0 / uc - 1.0 / u_back;
        let soft_l = ((uc / two_eta).ln() - (1.0 - two_eta / uc)).max(1.0e-12);
        let hard_tr = ((1.0 + eta) / eta).ln() - 1.0 / (1.0 + eta) - soft_l;
        let (r_hard, r_soft) = if mott {
            let paz = std::f64::consts::PI * ALPHA * beta * z;
            (
                (1.0 + paz * hard_x1mx - beta2 * hard_x2).max(0.1),
                // Soft range under the transport weight 2 dx / x on [√η, x_c].
                (1.0 + (paz * (2.0 * xc - xc * xc) - beta2 * xc * xc) / soft_l).max(0.1),
            )
        } else {
            (1.0, 1.0)
        };
        sig_el += two_pi_k_n * (1.0 / two_eta - 1.0 / u_back);
        sig_hard += two_pi_k_n * hard * r_hard;
        g1_soft += two_pi_k_n * soft_l * r_soft;
        g1_tot += two_pi_k_n * (soft_l * r_soft + hard_tr.max(0.0) * r_hard);
        eta_w += two_pi_k_n * hard * eta;
        w_sum += two_pi_k_n * hard;
    }
    if !(sig_el > 0.0 && g1_tot > 0.0 && w_sum > 0.0) {
        return None;
    }
    Some(MscSplit {
        // Hard-rate-weighted screening parameter: only the hard-angle sampler
        // reads it, and that is insensitive to η (η ≪ 1 − μ_cut).
        eta: eta_w / w_sum,
        sigma_hard_cm1: sig_hard,
        g1_soft_cm1: g1_soft,
        mu_cut,
        mu_bar: 1.0 - g1_tot / sig_el,
        g1_total_cm1: g1_tot,
    })
}

/// [`moliere_msc_split`] with the soft/hard boundary set by the step: hard
/// scatters come about once per `soft_depth / G₁` of path (the length over
/// which the soft deflection is condensed), and never beyond `mu_cut_min`.
///
/// This is the usual rule of mixed simulation (PENELOPE's `λ_hard = C₁ λ₁`).
/// With one boundary for every energy, 26° until 2026-12-29, the rare single
/// scatters of 1–26° at tens of MeV went into the Gaussian and widened its
/// core: the hardest bremsstrahlung straight ahead of a 50 MeV beam in
/// aluminium read 0.8 of Geant4 and PHITS. `G₁` itself does not depend on the
/// boundary.
pub fn moliere_msc_split_per_step(
    elements: impl Iterator<Item = (f64, f64)> + Clone,
    e_mev: f64,
    mu_cut_min: f64,
    soft_depth: f64,
    mott: bool,
) -> Option<MscSplit> {
    let first = moliere_msc_split(elements.clone(), e_mev, mu_cut_min, mott)?;
    // σ_hard ≈ 2πK / (1 − μ_cut) for a boundary well above the screening angle.
    let widest = 1.0 - mu_cut_min;
    let cut = soft_depth * first.sigma_hard_cm1 * widest / first.g1_total_cm1;
    if !(cut > 0.0 && cut < widest) {
        return Some(first);
    }
    moliere_msc_split(elements, e_mev, 1.0 - cut, mott)
}

/// Build the soft/hard split from the mean cosine and the volumetric first
/// transport cross section `g1_total_cm1 = N·σ_el·(1 − μ̄)` (the `σ_transport`).
pub fn msc_split(mu_bar: f64, g1_total_cm1: f64, mu_cut: f64) -> MscSplit {
    let eta = sr_eta_from_mubar(mu_bar);
    let a = 2.0 * eta * (1.0 + eta); // Wentzel normalization
    let one_minus_mubar = (1.0 - mu_bar).max(1.0e-12);
    // N·σ_el (total elastic macroscopic) from G₁ = N·σ_el·(1 − μ̄).
    let n_sigma_el = g1_total_cm1 / one_minus_mubar;

    // u = 1 − μ + 2η ; μ = 1 → u = 2η, μ = μ_cut → u = uc, μ = −1 → u = 2 + 2η.
    let uc = (1.0 - mu_cut + 2.0 * eta).max(1.0e-30);
    let u_back = 2.0 + 2.0 * eta;
    let two_eta = 2.0 * eta;

    // Hard fraction  F_tail = ∫_{-1}^{μ_cut} p dμ = A(1/uc − 1/u_back).
    let f_tail = (a * (1.0 / uc - 1.0 / u_back)).clamp(0.0, 1.0);
    let sigma_hard_cm1 = (n_sigma_el * f_tail).max(0.0);

    // Soft transport integral  ∫_{μ_cut}^{1} (1−μ) p dμ
    //   = A[ ln(uc/2η) − (1 − 2η/uc) ].
    let soft_tr = a * ((uc / two_eta).ln() - (1.0 - two_eta / uc));
    let g1_soft_cm1 = (n_sigma_el * soft_tr).max(0.0);

    MscSplit {
        eta,
        sigma_hard_cm1,
        g1_soft_cm1,
        mu_cut,
        mu_bar,
        g1_total_cm1,
    }
}

/// Sample a hard-scatter cosine `μ ∈ [−1, μ_cut]` from the restricted Wentzel CDF.
/// CDF(μ) = [1/(1−μ+2η) − 1/u_back] / [1/uc − 1/u_back], invertible in closed form.
pub fn sample_hard_mu(split: &MscSplit, rng: &mut dyn RngCore) -> f64 {
    let eta = split.eta;
    let uc = (1.0 - split.mu_cut + 2.0 * eta).max(1.0e-30);
    let u_back = 2.0 + 2.0 * eta;
    let inv_uc = 1.0 / uc;
    let inv_back = 1.0 / u_back;
    let xi: f64 = rng.gen();
    // 1/(1−μ+2η) = inv_back + ξ(inv_uc − inv_back)
    let inv_u = inv_back + xi * (inv_uc - inv_back);
    let u = 1.0 / inv_u.max(1.0e-30);
    (1.0 + 2.0 * eta - u).clamp(-1.0, split.mu_cut)
}

/// Sample the net soft deflection cosine over a path `s_cm` from the small-angle
/// Gaussian with `⟨θ²⟩ = 2·G₁_soft·s` (Fermi–Eyges). Returns cos of the polar
/// deflection; azimuth is sampled by the caller's `rotate_direction`.
pub fn sample_soft_mu(split: &MscSplit, s_cm: f64, rng: &mut dyn RngCore) -> f64 {
    let var = (2.0 * split.g1_soft_cm1 * s_cm).max(0.0);
    if var <= 0.0 {
        return 1.0;
    }
    // Sample θ from a Rayleigh-like small-angle law: θ = sqrt(-var·ln ξ) matches
    // ⟨θ²⟩ = var for a 2D Gaussian deflection. Cap at π to stay physical.
    let xi: f64 = rng.gen::<f64>().max(1.0e-12);
    let theta = (-var * xi.ln()).sqrt().min(std::f64::consts::PI);
    theta.cos()
}

/// Sample the net deflection cosine over a path `s_cm` from the **full Wentzel**
/// (screened-Rutherford) distribution with the correct mean `μ̄ = 1 − G₁_soft·s`,
/// instead of the small-angle Gaussian. The Gaussian, accumulated over the range,
/// random-walks toward isotropic and over-produces backscatter (η≈0.5); the Wentzel
/// is the physical single-scatter shape (forward core + correct tail), so per-step
/// deflections compose toward the Goudsmit–Saunderson distribution and keep the
/// electron forward-peaked. Same first moment as the Gaussian; different (physical)
/// shape.
pub fn sample_soft_mu_wentzel(split: &MscSplit, s_cm: f64, rng: &mut dyn RngCore) -> f64 {
    // Mean 1−μ over this step = G₁_soft·s (the soft transport XS × path). Clamp so μ̄
    // stays a valid forward mean.
    let one_minus_mubar = (split.g1_soft_cm1 * s_cm).clamp(1.0e-9, 1.9);
    let mu_bar = 1.0 - one_minus_mubar;
    let eta = sr_eta_from_mubar(mu_bar);
    // Sample the full-range Wentzel by inverting the CDF over μ ∈ [−1, 1] (mu_cut = 1).
    let uc = 2.0 * eta; // 1 − μ + 2η at μ = 1
    let u_back = 2.0 + 2.0 * eta; // at μ = −1
    let (inv_uc, inv_back) = (1.0 / uc, 1.0 / u_back);
    let xi: f64 = rng.gen();
    let inv_u = inv_back + xi * (inv_uc - inv_back);
    let u = 1.0 / inv_u.max(1.0e-30);
    (1.0 + 2.0 * eta - u).clamp(-1.0, 1.0)
}

// ---- Goudsmit–Saunderson multiple-scattering distribution -------------------
//
// After a path `s`, the exact elastic MS angular distribution is
//   p(μ,s) = Σ_{l≥0} (2l+1)/2 · exp(−s·G_l) · P_l(μ),   G_0 = 0,
// where `G_l = N·σ_el·(1 − ⟨P_l⟩)` is the l-th elastic transport cross section
// (macroscopic, [1/cm]). KEY property: GS **composes exactly** — sampling GS(s₁) then
// GS(s₂) and composing the rotations yields GS(s₁+s₂), because the coefficients
// exp(−s·G_l) multiply. This is why per-step GS is correct where per-step Gaussian /
// full-Wentzel are not (they don't compose to GS and central-limit to isotropic).

/// Wentzel (screened-Rutherford) Legendre moments `⟨P_l⟩`, l = 1..=`l_max`, for a
/// distribution fit to mean cosine `mu_bar`. Used to synthesize the `G_l` series from
/// the single available first moment when the full parsed moments are not at hand:
/// `G_l = G_1 · (1 − ⟨P_l⟩) / (1 − μ̄)`.
pub fn wentzel_moments(mu_bar: f64, l_max: usize) -> Vec<f64> {
    let eta = sr_eta_from_mubar(mu_bar);
    // Integrate ⟨P_l⟩ = ∫ P_l(μ) p_W(μ) dμ with p_W ∝ 1/(1−μ+2η)². Substitute t = 1−μ
    // and integrate on a LOG-spaced t grid so the sharp forward peak (width ~2η, with
    // η→0 for μ̄→1) is resolved; normalize by the numeric integral (robust).
    const NG: usize = 6000;
    let (tmin, tmax) = ((2.0 * eta * 1.0e-4).max(1.0e-14), 2.0);
    let lr = (tmax / tmin).ln();
    let mut acc = vec![0.0f64; l_max + 1];
    let mut norm = 0.0f64;
    for i in 0..NG {
        let t = tmin * (lr * (i as f64 + 0.5) / NG as f64).exp();
        let dt = t * lr / NG as f64; // log-grid measure
        let mu = (1.0 - t).clamp(-1.0, 1.0);
        let w = dt / (t + 2.0 * eta).powi(2);
        norm += w;
        let (mut p_lm1, mut p_l) = (1.0f64, mu);
        for l in 1..=l_max {
            acc[l] += p_l * w;
            let p_next = ((2 * l + 1) as f64 * mu * p_l - l as f64 * p_lm1) / (l + 1) as f64;
            p_lm1 = p_l;
            p_l = p_next;
        }
    }
    let inv = 1.0 / norm.max(1.0e-300);
    acc[1..=l_max].iter().map(|x| x * inv).collect()
}

/// Sample a GS net-deflection cosine for a `MscSplit` over path `s_cm`: builds the
/// `G_l` series from the Wentzel-synthesized moments of the split's μ̄ scaled to its
/// full `G₁` (`G_l = G₁·(1−⟨P_l⟩)/(1−μ̄)`), then `sample_gs_mu`. This is the fallback
/// `G_l` source until the parsed `ElectronEndf.angular_moments` are in the h5.
pub fn sample_gs_from_split(split: &MscSplit, s_cm: f64, rng: &mut dyn RngCore) -> f64 {
    const L: usize = 8;
    let one_minus_mub = (1.0 - split.mu_bar).max(1.0e-12);
    let pl = wentzel_moments(split.mu_bar, L);
    let g_l: [f64; L] = std::array::from_fn(|i| split.g1_total_cm1 * (1.0 - pl[i]) / one_minus_mub);
    sample_gs_mu(&g_l, s_cm, rng)
}

/// Sample cos(net deflection) from the Goudsmit–Saunderson distribution for transport
/// moments `g_l[i] = G_{i+1}` [1/cm] (l = 1..L) over path `s_cm`. Tabulated
/// inverse-CDF on a μ grid; truncated-series (Gibbs) negatives are clipped. Intended
/// for a *large* step (`G_1·s = O(1)`) where the distribution is smooth and resolvable.
pub fn sample_gs_mu(g_l: &[f64], s_cm: f64, rng: &mut dyn RngCore) -> f64 {
    const NG: usize = 512;
    let dmu = 2.0 / NG as f64;
    // p(μ_i) and its cumulative integral.
    let mut cdf = vec![0.0f64; NG + 1];
    let mut prev_p = 0.0f64;
    for i in 0..=NG {
        let mu = (-1.0 + i as f64 * dmu).clamp(-1.0, 1.0);
        let (mut p_lm1, mut p_l) = (1.0f64, mu);
        let mut sum = 0.5; // l=0: (1/2)·P_0
        for (idx, &g) in g_l.iter().enumerate() {
            let l = idx + 1;
            let c = (-g * s_cm).exp();
            sum += (2 * l + 1) as f64 / 2.0 * c * p_l;
            let p_next = ((2 * l + 1) as f64 * mu * p_l - l as f64 * p_lm1) / (l + 1) as f64;
            p_lm1 = p_l;
            p_l = p_next;
        }
        let p = sum.max(0.0);
        if i > 0 {
            cdf[i] = cdf[i - 1] + 0.5 * (prev_p + p) * dmu;
        }
        prev_p = p;
    }
    let total = cdf[NG];
    if !(total > 0.0) {
        return 1.0;
    }
    let xi = rng.gen::<f64>() * total;
    // Binary search for the bin, then linear-interpolate μ within it.
    let (mut lo, mut hi) = (0usize, NG);
    while hi - lo > 1 {
        let mid = (lo + hi) / 2;
        if cdf[mid] <= xi {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let seg = (cdf[hi] - cdf[lo]).max(1.0e-30);
    let frac = (xi - cdf[lo]) / seg;
    (-1.0 + (lo as f64 + frac) * dmu).clamp(-1.0, 1.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    #[test]
    fn eta_round_trips_from_mubar() {
        for &eta in &[1.0e-4, 1.0e-3, 1.0e-2, 0.1, 0.5] {
            let mu_bar = 1.0 - wentzel_one_minus_mubar(eta);
            let fit = sr_eta_from_mubar(mu_bar);
            let rel = (fit - eta).abs() / eta;
            assert!(rel < 1e-3, "η {eta} -> μ̄ {mu_bar} -> η {fit} (rel {rel})");
        }
    }

    #[test]
    fn wentzel_moments_first_is_mubar() {
        for &mub in &[0.5f64, 0.9, 0.99] {
            let m = wentzel_moments(mub, 6);
            // Deterministic quadrature: measured |Δ| 6e-5 / 1e-5 / 1e-6 for
            // μ̄ = 0.5 / 0.9 / 0.99 (2026-11-28).
            assert!((m[0] - mub).abs() < 5e-4, "⟨P1⟩ {} vs μ̄ {mub}", m[0]);
            // moments must decrease in magnitude (forward-peaked, |⟨P_l⟩| ↓).
            assert!(m[1] < m[0] && m[1] > 0.0, "⟨P2⟩ {} out of range", m[1]);
        }
    }

    #[test]
    fn gs_sampler_reproduces_moments() {
        // GS: ⟨P_l⟩(s) = exp(−s·G_l). Sample and check ⟨μ⟩ = ⟨P_1⟩ and
        // ⟨P_2⟩ = (3μ²−1)/2 against the closed forms, in the smooth regime G_1·s≈0.5.
        let g_l = [1.0f64, 2.5, 4.5, 7.0]; // G_1..G_4 [1/cm]
        let s = 0.5; // cm → G_1·s = 0.5
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        let n = 400_000;
        let (mut s1, mut s2) = (0.0f64, 0.0f64);
        for _ in 0..n {
            let mu = sample_gs_mu(&g_l, s, &mut rng);
            s1 += mu;
            s2 += 0.5 * (3.0 * mu * mu - 1.0);
        }
        let (p1, p2) = (s1 / n as f64, s2 / n as f64);
        let (e1, e2) = ((-g_l[0] * s).exp(), (-g_l[1] * s).exp());
        // 5 seeds (2026-11-28): Δ⟨P1⟩ sd 0.0010, Δ⟨P2⟩ sd 0.0013, means within
        // 1σ of zero (no sampler bias). Bands are 4σ.
        assert!((p1 - e1).abs() < 0.004, "⟨P1⟩ {p1} vs exp(−G1 s) {e1}");
        assert!((p2 - e2).abs() < 0.005, "⟨P2⟩ {p2} vs exp(−G2 s) {e2}");
    }

    #[test]
    fn transport_xs_splits_consistently() {
        // The soft transport XS must be a positive fraction of the total, and for
        // a realistically forward-peaked electron group (μ̄ ≈ 0.99) the hard tail
        // is a small fraction of the elastic collisions → cheap analog sampling.
        let mu_bar = 0.99;
        let g1_total = 50.0; // 1/cm  (= N σ_el (1−μ̄))
        let split = msc_split(mu_bar, g1_total, 0.9);
        assert!(split.g1_soft_cm1 > 0.0 && split.g1_soft_cm1 < g1_total);
        assert!(split.sigma_hard_cm1 > 0.0);
        let n_sigma_el = g1_total / (1.0 - mu_bar);
        assert!(
            split.sigma_hard_cm1 < 0.05 * n_sigma_el,
            "hard fraction {} of elastic too large",
            split.sigma_hard_cm1 / n_sigma_el
        );
    }

    #[test]
    fn hard_mu_in_range_and_backward_tail() {
        let split = msc_split(0.90, 50.0, 0.9);
        let mut rng = ChaCha8Rng::seed_from_u64(1);
        let mut n_back = 0;
        let n = 20_000;
        for _ in 0..n {
            let mu = sample_hard_mu(&split, &mut rng);
            assert!(
                mu >= -1.0 - 1e-9 && mu <= split.mu_cut + 1e-9,
                "μ={mu} out of range"
            );
            if mu < 0.0 {
                n_back += 1;
            }
        }
        // The hard tail is the only source of backward scatter; it must produce some.
        assert!(n_back > 0, "hard tail produced no backward scatters");
    }

    #[test]
    fn soft_mu_mean_matches_exp_decay() {
        // ⟨μ⟩ over a soft step must approach exp(-G₁_soft·s) for small steps.
        let split = msc_split(0.95, 40.0, 0.9);
        let s = 0.3 / split.g1_soft_cm1; // G₁_soft·s = 0.3
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        let n = 200_000;
        let mut sum = 0.0;
        for _ in 0..n {
            sum += sample_soft_mu(&split, s, &mut rng);
        }
        let mean = sum / n as f64;
        let expected = (-split.g1_soft_cm1 * s).exp();
        assert!(
            (mean - expected).abs() < 0.02,
            "⟨μ⟩={mean} vs exp={expected}"
        );
    }
}
