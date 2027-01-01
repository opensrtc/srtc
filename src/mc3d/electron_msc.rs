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

const RE_CM: f64 = 2.817_940_326_2e-13;
const MC2: f64 = 0.510_998_95;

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
    /// The hard scatters' law; `None` is plain screened Rutherford.
    pub hard_law: Option<HardLaw>,
}

/// The large-angle part of the electron scattering law ([`sample_hard_mu`]).
#[derive(Debug, Clone, Copy)]
pub struct HardLaw {
    /// The nuclei's cross section over screened Rutherford at `RATIO_X`.
    pub ratio: [f64; RATIO_X.len()],
    /// Fraction of the hard scatters that are off an atomic electron, and the
    /// largest `1 − μ` of those.
    pub electron_share: f64,
    pub electron_max: f64,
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

/// `x = sin(θ/2)` of the ratio columns of the partial-wave table.
pub const RATIO_X: [f64; 13] = [
    0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 1.0,
];

/// Dirac partial-wave (ELSEPA) elastic scattering off each element's atom:
/// `geant4/elastic_tables/extract.py`.
const PARTIAL_WAVE: &str = include_str!("elastic_partial_wave.csv");

/// One element's nuclear scattering at one energy, in units of `2πK Z²`.
#[derive(Clone, Copy)]
struct PartialWave {
    ln_e: f64,
    /// `∫ (1 − μ) dσ`.
    transport: f64,
    /// Screening parameter with which Rutherford's law has that transport.
    ln_eta: f64,
    /// Cross section over that Rutherford law at `RATIO_X`, linear between.
    ratio: [f64; RATIO_X.len()],
    /// Scatters, and their transport, from each `RATIO_X` to 180°.
    beyond: [[f64; 2]; RATIO_X.len()],
}

impl PartialWave {
    /// `z` at `e_mev`, interpolated in ln E and held outside 7 keV – 85 MeV.
    fn at(z: f64, e_mev: f64) -> Self {
        static TABLE: std::sync::OnceLock<Vec<Vec<PartialWave>>> = std::sync::OnceLock::new();
        let table = TABLE.get_or_init(Self::read);
        let rows = &table[(z.round() as usize).clamp(1, table.len()) - 1];
        let x = e_mev.ln().clamp(rows[0].ln_e, rows[rows.len() - 1].ln_e);
        let i = rows
            .partition_point(|r| r.ln_e < x)
            .clamp(1, rows.len() - 1);
        let (a, b) = (&rows[i - 1], &rows[i]);
        let t = (x - a.ln_e) / (b.ln_e - a.ln_e);
        let mix = |a: f64, b: f64| a + t * (b - a);
        Self {
            ln_e: x,
            transport: mix(a.transport, b.transport),
            ln_eta: mix(a.ln_eta, b.ln_eta),
            ratio: std::array::from_fn(|k| mix(a.ratio[k], b.ratio[k])),
            beyond: std::array::from_fn(|k| {
                std::array::from_fn(|m| mix(a.beyond[k][m], b.beyond[k][m]))
            }),
        }
    }

    fn read() -> Vec<Vec<Self>> {
        let mut table: Vec<Vec<Self>> = Vec::new();
        for line in PARTIAL_WAVE.lines().skip(1) {
            let v: Vec<f64> = line.split(',').filter_map(|x| x.parse().ok()).collect();
            let mut row = Self {
                ln_e: v[1].ln(),
                transport: v[2],
                ln_eta: v[3].ln(),
                ratio: std::array::from_fn(|k| v[4 + k]),
                beyond: [[0.0; 2]; RATIO_X.len()],
            };
            for k in (0..RATIO_X.len() - 1).rev() {
                let part = row.between(RATIO_X[k], k + 1);
                row.beyond[k] = std::array::from_fn(|m| row.beyond[k + 1][m] + part[m]);
            }
            let z = v[0] as usize;
            if table.len() < z {
                table.push(Vec::new());
            }
            table[z - 1].push(row);
        }
        table
    }

    /// Scatters and their transport between `x` and `RATIO_X[k]`, with `x` in
    /// the interval below that point.
    fn between(&self, x: f64, k: usize) -> [f64; 2] {
        // ratio = p + q x there; below the first point it is held.
        let (p, q) = if k == 0 {
            (self.ratio[0], 0.0)
        } else {
            let q = (self.ratio[k] - self.ratio[k - 1]) / (RATIO_X[k] - RATIO_X[k - 1]);
            (self.ratio[k] - q * RATIO_X[k], q)
        };
        let eta = self.ln_eta.exp();
        // Antiderivatives of xⁿ / (x² + η)², n = 1..4. With 1 − μ = 2x² the
        // law is (p x + q x²) / (x² + η)² dx, its transport 2x² times that.
        let powers = |x: f64| {
            let (root, t) = (eta.sqrt(), x * x + eta);
            let angle = (x / root).atan();
            [
                -0.5 / t,
                0.5 * angle / root - 0.5 * x / t,
                0.5 * (t.ln() + eta / t),
                x - 1.5 * root * angle + 0.5 * eta * x / t,
            ]
        };
        let (hi, lo) = (powers(RATIO_X[k]), powers(x));
        let d: [f64; 4] = std::array::from_fn(|n| hi[n] - lo[n]);
        [p * d[0] + q * d[1], 2.0 * (p * d[2] + q * d[3])]
    }

    /// Scatters and their transport beyond `x`.
    fn beyond(&self, x: f64) -> [f64; 2] {
        let k = RATIO_X.partition_point(|&r| r < x).min(RATIO_X.len() - 1);
        let part = self.between(x, k);
        std::array::from_fn(|m| self.beyond[k][m] + part[m])
    }
}

/// Linear interpolation of the ratio at `x`, held below the first point.
fn ratio_at(ratio: &[f64; RATIO_X.len()], x: f64) -> f64 {
    let k = RATIO_X.partition_point(|&r| r < x).min(RATIO_X.len() - 1);
    if k == 0 {
        return ratio[0];
    }
    let t = (x - RATIO_X[k - 1]) / (RATIO_X[k] - RATIO_X[k - 1]);
    ratio[k - 1] + t * (ratio[k] - ratio[k - 1])
}

/// What scattering off an atomic electron lacks of scattering off a unit
/// charge that cannot recoil, in the same units: an electron is deflected by
/// at most ~45° by another (Møller, transfers up to half the energy). The
/// difference is all at large angles, so screening does not enter. Tabulated
/// once over 1 keV – 1 GeV.
fn recoil_transport_loss(e_mev: f64) -> f64 {
    const N: usize = 121;
    const LN_LO: f64 = -6.907_755_278_982_137;
    const LN_STEP: f64 = 13.815_510_557_964_274 / (N - 1) as f64;
    static TABLE: std::sync::OnceLock<Vec<f64>> = std::sync::OnceLock::new();
    let table = TABLE.get_or_init(|| {
        (0..N)
            .map(|i| moller_transport_loss((LN_LO + i as f64 * LN_STEP).exp()))
            .collect()
    });
    let x = ((e_mev.max(1.0e-9).ln() - LN_LO) / LN_STEP).clamp(0.0, (N - 1) as f64);
    let i = (x as usize).min(N - 2);
    table[i] + (x - i as f64) * (table[i + 1] - table[i])
}

fn moller_transport_loss(e_mev: f64) -> f64 {
    let tau = e_mev / MC2;
    let g2 = (tau + 1.0).powi(2);
    // Møller: dσ/dε = (2π r_e² mc² / β² E) · f(ε), ε the fraction transferred.
    // Over 2πK (Z = 1) = 2π (r_e mc²)² / (β pc)² that is a factor (τ + 2).
    let scale = tau + 2.0;
    const EPS_MIN: f64 = 1.0e-9;
    const STEPS: usize = 2000;
    let h = (0.5f64 / EPS_MIN).ln() / STEPS as f64;
    let mut moller = 0.0;
    for i in 0..STEPS {
        let eps = EPS_MIN * ((i as f64 + 0.5) * h).exp();
        let f = 1.0 / (eps * eps) + 1.0 / (1.0 - eps).powi(2) + tau * tau / g2
            - (2.0 * tau + 1.0) / (g2 * eps * (1.0 - eps));
        moller += scale * f * one_minus_cos(tau, eps) * eps * h;
    }
    // Unscreened Rutherford from the same smallest angle up to 180°.
    (2.0 / one_minus_cos(tau, EPS_MIN)).ln() - moller
}

/// `1 − cos θ` of an electron of kinetic energy `τ mc²` that gives another
/// the fraction `eps` of it.
fn one_minus_cos(tau: f64, eps: f64) -> f64 {
    // cos²θ = (1 − ε)(τ + 2) / ((1 − ε)τ + 2), kept exact for tiny ε.
    let sin2 = 2.0 * eps / ((1.0 - eps) * tau + 2.0);
    sin2 / (1.0 + (1.0 - sin2).sqrt())
}

/// Soft/hard split of electron elastic scattering, summed over the material's
/// elements — the CH-MS default. `elements` is `(Z, atom density
/// [atoms / (b·cm)])` per constituent.
///
/// The nuclei scatter by the Dirac partial-wave cross sections, strength and
/// angle both ([`PartialWave`]). The `Z` atomic electrons recoil: they scatter
/// by the same screened law up to the angle that leaves the Møller transport
/// cross section ([`recoil_transport_loss`]), 35–40°.
///
/// Until 2026-12-30 (issue #142) this was Molière's screened Rutherford law
/// with `Z(Z+1)` and a first-order Mott factor (McKinley–Feshbach) on the rate
/// of hard scatters but not on their angles. It turned 10% too many electrons
/// back in aluminium, and at tungsten's large angles gave half the scattering.
/// Highland's width, before that, is a thin-foil fit and 12–42% too strong in
/// aluminium (docs/ELECTRON_ADJOINT_CHMS_LOG.md, M8).
///
/// Unlike [`msc_split`], nothing here depends on the library's tabulated μ̄,
/// whose `1 − μ̄` loses precision near μ̄ → 1 (6× off this form at 5 MeV in Al).
pub fn moliere_msc_split(
    elements: impl Iterator<Item = (f64, f64)>,
    e_mev: f64,
    mu_cut: f64,
) -> Option<MscSplit> {
    let etot = e_mev + MC2;
    let pc2 = (etot * etot - MC2 * MC2).max(0.0);
    if pc2 <= 0.0 {
        return None;
    }
    let beta2 = pc2 / (etot * etot);
    let xc = (0.5 * (1.0 - mu_cut)).max(1.0e-12).sqrt();
    // Largest 1 − μ off an electron: truncating Rutherford there leaves out
    // exactly the transport that recoil does.
    let electron_max = 2.0 * (-recoil_transport_loss(e_mev)).exp();
    let cut = 1.0 - mu_cut;

    let (mut sig_el, mut g1_soft, mut g1_tot) = (0.0f64, 0.0f64, 0.0f64);
    let (mut hard_nuclei, mut hard_electrons) = (0.0f64, 0.0f64);
    // Hard-rate-weighted screening parameter and angular law.
    let mut eta_w = 0.0f64;
    let mut ratio_w = [0.0f64; RATIO_X.len()];
    for (z, n_b_cm) in elements {
        if z <= 0.0 || n_b_cm <= 0.0 {
            continue;
        }
        let nuclear = PartialWave::at(z, e_mev);
        let eta = nuclear.ln_eta.exp();
        // 2πK per unit charge squared.
        let unit = n_b_cm * 1.0e24 * std::f64::consts::TAU * (RE_CM * MC2).powi(2) / (beta2 * pc2);
        let two_eta = 2.0 * eta;
        let uc = cut + two_eta;
        let u_back = 2.0 + two_eta;
        // ∫ (1 − μ)/u² from 0 to `w`.
        let transport_to = |w: f64| {
            let u = w + two_eta;
            ((u / two_eta).ln() - (1.0 - two_eta / u)).max(1.0e-12)
        };

        let nucleus = unit * z * z;
        let [count, hard] = nuclear.beyond(xc);

        // The electrons.
        let electrons = unit * z;
        let electron_count = if cut < electron_max {
            1.0 / uc - 1.0 / (electron_max + two_eta)
        } else {
            0.0
        };

        sig_el += (nucleus + electrons) * (1.0 / two_eta - 1.0 / u_back);
        g1_soft += nucleus * (nuclear.transport - hard).max(0.0)
            + electrons * transport_to(cut.min(electron_max));
        g1_tot += nucleus * nuclear.transport + electrons * transport_to(electron_max);
        hard_nuclei += nucleus * count;
        hard_electrons += electrons * electron_count;
        eta_w += nucleus * count * eta;
        for (w, r) in ratio_w.iter_mut().zip(nuclear.ratio) {
            *w += nucleus * count * r;
        }
    }
    if !(sig_el > 0.0 && g1_tot > 0.0 && hard_nuclei > 0.0) {
        return None;
    }
    let sigma_hard_cm1 = hard_nuclei + hard_electrons;
    Some(MscSplit {
        // Only the hard-angle sampler reads it, and that is insensitive to η
        // (η ≪ 1 − μ_cut).
        eta: eta_w / hard_nuclei,
        sigma_hard_cm1,
        g1_soft_cm1: g1_soft,
        mu_cut,
        mu_bar: 1.0 - g1_tot / sig_el,
        g1_total_cm1: g1_tot,
        hard_law: Some(HardLaw {
            ratio: ratio_w.map(|w| w / hard_nuclei),
            electron_share: hard_electrons / sigma_hard_cm1,
            electron_max,
        }),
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
///
/// The law is the one at `e_mev`, the start of the step; [`strength_growth`]
/// carries it along the path.
pub fn moliere_msc_split_per_step(
    elements: impl Iterator<Item = (f64, f64)> + Clone,
    e_mev: f64,
    mu_cut_min: f64,
    soft_depth: f64,
) -> Option<MscSplit> {
    let first = moliere_msc_split(elements.clone(), e_mev, mu_cut_min)?;
    // σ_hard ≈ 2πK / (1 − μ_cut) for a boundary well above the screening angle.
    let widest = 1.0 - mu_cut_min;
    let cut = soft_depth * first.sigma_hard_cm1 * widest / first.g1_total_cm1;
    if !(cut > 0.0 && cut < widest) {
        return Some(first);
    }
    moliere_msc_split(elements, e_mev, 1.0 - cut)
}

/// Relative growth per cm of an electron's scattering strength along its path,
/// `d ln (1/βp)² / ds`, for an energy change of `gain_per_cm` (negative when
/// slowing down). The strength is taken as `exp(growth · s)` over the step.
/// Held at its starting value, aluminium scattered 2–3% too weakly at 1 MeV
/// (issue #142).
pub fn strength_growth(e_mev: f64, gain_per_cm: f64) -> f64 {
    let total = e_mev + MC2;
    let d_ln = 2.0 * total / (e_mev * (e_mev + 2.0 * MC2)) - 1.0 / total;
    -2.0 * d_ln * gain_per_cm
}

/// Mean over a path of `s` of `exp(growth · s)`.
pub fn mean_strength(growth: f64, s: f64) -> f64 {
    let x = (growth * s).min(30.0);
    if x.abs() < 1.0e-9 {
        1.0
    } else {
        x.exp_m1() / x
    }
}

/// Path on which a strength `rate · exp(growth · s)` adds up to `depth`;
/// infinite when it never does.
pub fn path_for_depth(depth: f64, rate: f64, growth: f64) -> f64 {
    if rate <= 0.0 {
        return f64::INFINITY;
    }
    let plain = depth / rate;
    let x = growth * plain;
    if x <= -1.0 {
        f64::INFINITY
    } else if x.abs() < 1.0e-9 {
        plain
    } else {
        x.ln_1p() / growth
    }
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
        hard_law: None,
    }
}

/// Sample a hard-scatter cosine `μ ≤ μ_cut` from the restricted Wentzel CDF
/// (`CDF(μ) = [1/u − 1/u_back] / [1/u_c − 1/u_back]`, `u = 1 − μ + 2η`), thinned
/// to the split's [`HardLaw`].
pub fn sample_hard_mu(split: &MscSplit, rng: &mut dyn RngCore) -> f64 {
    let two_eta = 2.0 * split.eta;
    let inv_uc = 1.0 / (1.0 - split.mu_cut + two_eta).max(1.0e-30);
    let mut draw = |widest: f64| {
        let inv_back = 1.0 / (widest + two_eta);
        let inv_u = inv_back + rng.gen::<f64>() * (inv_uc - inv_back);
        let mu = (1.0 + two_eta - 1.0 / inv_u.max(1.0e-30)).clamp(-1.0, split.mu_cut);
        (mu, rng.gen::<f64>())
    };
    let Some(law) = split.hard_law else {
        return draw(2.0).0;
    };
    if draw(2.0).1 < law.electron_share {
        return draw(law.electron_max).0;
    }
    let first = RATIO_X
        .partition_point(|&x| 2.0 * x * x < 1.0 - split.mu_cut)
        .clamp(1, RATIO_X.len() - 1);
    let most = law.ratio[first - 1..].iter().copied().fold(0.0, f64::max);
    loop {
        let (mu, pick) = draw(2.0);
        if pick * most <= ratio_at(&law.ratio, (0.5 * (1.0 - mu)).sqrt()) {
            return mu;
        }
    }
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

    /// The split against a direct integral of the screened-Rutherford law: the
    /// fitted screening returns the mean cosine, the hard rate is the law's
    /// share beyond the cut, and soft plus hard turn by G₁.
    #[test]
    fn transport_xs_splits_consistently() {
        for (mu_bar, g1_total, cut) in [(0.99, 50.0, 0.9), (0.9, 50.0, 0.9), (0.95, 40.0, 0.99)] {
            let split = msc_split(mu_bar, g1_total, cut);
            let eta = split.eta;
            let density = |x: f64| 2.0 * eta * (1.0 + eta) / (x + 2.0 * eta).powi(2);
            // ∫ xᵏ p dx over x = 1 − μ, in steps of log x.
            let integral = |k: i32, lo: f64, hi: f64| {
                let n = 200_000;
                let h = (hi / lo).ln() / n as f64;
                (0..n)
                    .map(|i| {
                        let x = lo * ((i as f64 + 0.5) * h).exp();
                        x.powi(k + 1) * density(x) * h
                    })
                    .sum::<f64>()
            };
            let (tiny, edge) = (1e-12, 1.0 - cut);
            let mean = integral(1, tiny, 2.0);
            assert!((mean / (1.0 - mu_bar) - 1.0).abs() < 1e-5, "1 − μ̄: {mean}");
            let n_sigma = g1_total / (1.0 - mu_bar);
            let hard = n_sigma * integral(0, edge, 2.0);
            let soft = n_sigma * integral(1, tiny, edge);
            assert!(
                (split.sigma_hard_cm1 / hard - 1.0).abs() < 1e-5,
                "hard rate {} vs {hard}",
                split.sigma_hard_cm1
            );
            assert!(
                (split.g1_soft_cm1 / soft - 1.0).abs() < 1e-5,
                "soft G1 {} vs {soft}",
                split.g1_soft_cm1
            );
            let turned = split.g1_soft_cm1 + n_sigma * integral(1, edge, 2.0);
            assert!(
                (turned / g1_total - 1.0).abs() < 1e-5,
                "{turned} of {g1_total}"
            );
        }
    }

    /// Hard scatters follow 1/(1 − μ + 2η)² below the cut: their backward
    /// share and mean against the closed forms.
    #[test]
    fn hard_mu_follows_screened_rutherford() {
        let split = msc_split(0.90, 50.0, 0.9);
        let mut rng = ChaCha8Rng::seed_from_u64(1);
        let n = 200_000;
        let (mut back, mut turned, mut sq) = (0, 0.0, 0.0);
        for _ in 0..n {
            let mu = sample_hard_mu(&split, &mut rng);
            assert!((-1.0..=split.mu_cut).contains(&mu), "μ={mu} out of range");
            back += usize::from(mu < 0.0);
            turned += 1.0 - mu;
            sq += (1.0 - mu).powi(2);
        }
        let two_eta = 2.0 * split.eta;
        let (u_cut, u_side, u_back) = (0.1 + two_eta, 1.0 + two_eta, 2.0 + two_eta);
        let norm = 1.0 / u_cut - 1.0 / u_back;
        // 0.0667 here.
        let share = (1.0 / u_side - 1.0 / u_back) / norm;
        let got = back as f64 / n as f64;
        let sigma = (share * (1.0 - share) / n as f64).sqrt();
        assert!(
            (got - share).abs() < 4.5 * sigma,
            "backward {got} vs {share}"
        );
        let mean = (u_back / u_cut).ln() / norm - two_eta;
        let got = turned / n as f64;
        let sigma = ((sq / n as f64 - got * got) / n as f64).sqrt();
        assert!((got - mean).abs() < 4.5 * sigma, "⟨1−μ⟩ {got} vs {mean}");
    }

    /// θ² is exponential with mean 2·G₁·s, so ⟨μ⟩ = ∫ e⁻ᵗ cos √(2G₁s·t) dt:
    /// the exact exp(−G₁s) for a short step and 1.7% below it at G₁s = 0.3.
    #[test]
    fn soft_mu_mean_is_the_gaussian_laws() {
        let split = msc_split(0.95, 40.0, 0.9);
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        for (g1s, exact_within) in [(0.3, 0.018), (0.01, 1e-4)] {
            let n = 1_000_000;
            let (mut sum, mut sq) = (0.0, 0.0);
            for _ in 0..n {
                let mu = sample_soft_mu(&split, g1s / split.g1_soft_cm1, &mut rng);
                sum += mu;
                sq += mu * mu;
            }
            let mean = sum / n as f64;
            let sigma = ((sq / n as f64 - mean * mean) / n as f64).sqrt();
            // Past t = 40 the weight is 4e-18.
            let steps = 400_000;
            let h = 40.0 / steps as f64;
            let law = (0..steps)
                .map(|i| {
                    let t = (i as f64 + 0.5) * h;
                    (-t).exp() * (2.0 * g1s * t).sqrt().min(std::f64::consts::PI).cos() * h
                })
                .sum::<f64>();
            assert!(
                (mean - law).abs() < 4.5 * sigma,
                "G₁s {g1s}: ⟨μ⟩ {mean} vs {law} ± {sigma}"
            );
            let exact = (-g1s).exp();
            assert!((law / exact - 1.0).abs() < exact_within, "{law} vs {exact}");
        }
    }

    /// First transport cross section per atom [b]: the published partial-wave
    /// integral for the nucleus plus a direct Møller integral for the electrons,
    /// the same wherever the soft/hard boundary lies.
    #[test]
    fn strength_is_partial_wave_nucleus_plus_recoiling_electrons() {
        for (z, e, want) in [
            (6.0, 0.02, 20528.0),
            (6.0, 0.1, 1175.6),
            (6.0, 0.3, 189.12),
            (6.0, 1.0, 29.519),
            (6.0, 5.0, 2.2371),
            (13.0, 0.02, 82188.0),
            (13.0, 0.1, 4826.3),
            (13.0, 0.3, 781.93),
            (13.0, 1.0, 123.08),
            (13.0, 5.0, 9.4219),
            (29.0, 0.02, 3.4414e5),
            (29.0, 0.1, 22119.0),
            (29.0, 0.3, 3671.3),
            (29.0, 1.0, 584.63),
            (29.0, 5.0, 44.88),
            (74.0, 0.02, 1.5253e6),
            (74.0, 0.1, 1.2904e5),
            (74.0, 0.3, 24008.0),
            (74.0, 1.0, 3995.7),
            (74.0, 5.0, 304.36),
        ] {
            for cut in [0.9, 0.99, 0.999] {
                let split = moliere_msc_split([(z, 1.0)].into_iter(), e, cut).unwrap();
                let ratio = split.g1_total_cm1 / want;
                // What the tracker applies: the soft part plus the sampled
                // hard scatters.
                let mut rng = rand::rngs::StdRng::seed_from_u64(1);
                let n = 1_000_000;
                let turned: f64 = (0..n).map(|_| 1.0 - sample_hard_mu(&split, &mut rng)).sum();
                let applied = split.g1_soft_cm1 + split.sigma_hard_cm1 * turned / n as f64;
                assert!(
                    (applied / split.g1_total_cm1 - 1.0).abs() < 0.015,
                    "Z {z} {e} MeV cut {cut}: applied {:.4} of G1",
                    applied / split.g1_total_cm1
                );
                assert!(
                    (ratio - 1.0).abs() < 0.015,
                    "Z {z} {e} MeV cut {cut}: {ratio:.4}"
                );
            }
        }
    }

    /// The growing strength against a direct sum of `(1/βp)²` along the path.
    #[test]
    fn strength_grows_as_the_electron_slows() {
        let strength = |e: f64| {
            let (p2, total) = (e * (e + 2.0 * MC2), e + MC2);
            (total / p2).powi(2)
        };
        for (e, gain) in [(1.0, -4.0), (1.0, 4.0), (50.0, -5.5), (50.0, 5.5)] {
            let growth = strength_growth(e, gain);
            // 10% of the energy.
            let s = 0.1 * e / f64::abs(gain);
            let n = 1000;
            let direct = (0..n)
                .map(|i| strength(e + gain * s * (i as f64 + 0.5) / n as f64) / strength(e))
                .sum::<f64>()
                / n as f64;
            let mean = mean_strength(growth, s);
            assert!(
                (mean / direct - 1.0).abs() < 0.01,
                "{e} {gain}: {mean} {direct}"
            );
            // The path for a depth is the inverse of the depth of a path.
            let back = path_for_depth(3.0 * mean * s, 3.0, growth);
            assert!((back / s - 1.0).abs() < 1.0e-9, "{back} {s}");
        }
        assert_eq!(path_for_depth(1.0, 1.0, -2.0), f64::INFINITY);
        assert_eq!(path_for_depth(1.0, 2.0, 0.0), 0.5);
    }

    /// Two electrons of the same mass: at most 45° at rest-energy speeds, and
    /// the transport they lose is a few units of the log, rising slowly.
    #[test]
    fn electron_recoil_limits_the_angle() {
        assert!((one_minus_cos(1.0e-6, 0.5) - (1.0 - 0.5f64.sqrt())).abs() < 1.0e-5);
        for e in [0.01, 0.1, 1.0, 10.0] {
            let loss = recoil_transport_loss(e);
            assert!((1.5..4.0).contains(&loss), "{e} MeV: {loss}");
        }
    }
}
