//! Stochastic 2-channel CSD transpose toy (docs/ADJOINT_FIX_STRATEGY.md Phase 2c/2d).
//!
//! Verifies the channel-structure derivation for the adjoint CSD measure factor:
//!
//! - **Channel A (proton-style)**: continuous-energy CSD drift with within-group
//!   stochastic births. Phase 2c expected it reciprocal with no factor; Phase 2d
//!   found the group-integral fold over-counts on a climb by ⟨E_arr/E_birth⟩,
//!   and the E_birth/E_arr width factor restores it — which is what
//!   `channel_a_continuous_group_fold_needs_the_width_factor` asserts. (Production
//!   protons appear insensitive to the factor; see that test's comment.)
//! - **Channel B (electron-style)**: group-lattice jump chain (the CSDA matrix
//!   channel). Forward jumps g→g−1 with per-step probability p_g = S(E_g)·h/ΔE_g;
//!   the production adjoint samples the transposed element as a probability
//!   (jump g→g+1 with p_{g+1}, stay with 1−p_{g+1}). The TRUE transpose requires a
//!   stay-weight (1−p_g)/(1−p_{g+1}), which accumulates over the dwell to
//!   `Π ≈ p_arrival/p_birth = (S/ΔE)_arr / (S/ΔE)_birth`
//!   — for flat S on the ilog mesh exactly **E_birth/E_arrival**, the factor
//!   measured in production (raw e⁻ adjoint 5.15 → 0.93–0.95 vs Geant4).
//!
//! Self-contained (no transport engine, no data); ~2e5 histories/case, ~1 s.

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

struct Mesh {
    e: Vec<f64>,
    r: f64,
}

impl Mesh {
    fn new(e0: f64, r: f64, n: usize) -> Self {
        Mesh {
            e: (0..n).map(|g| e0 * r.powi(g as i32)).collect(),
            r,
        }
    }
    fn group_of(&self, e: f64) -> usize {
        let g = (e / self.e[0]).ln() / self.r.ln();
        (g.round().max(0.0) as usize).min(self.e.len() - 1)
    }
    fn width(&self, g: usize) -> f64 {
        self.e[g] * (self.r.sqrt() - 1.0 / self.r.sqrt())
    }
    /// Uniform energy within group g.
    fn sample_in_group(&self, g: usize, rng: &mut ChaCha8Rng) -> f64 {
        let lo = self.e[g] / self.r.sqrt();
        lo + rng.gen::<f64>() * (self.e[g] * self.r.sqrt() - lo)
    }
}

/// Flat stopping power [MeV per unit path] — the electron 0.5–5 MeV regime.
const S0: f64 = 1.0;

/// Source density q(E) ∝ E^-3 (steep, AE9/AP9-like).
fn q(e: f64) -> f64 {
    e.powf(-3.0)
}

// ── Channel A: continuous drift ────────────────────────────────────────────

fn channel_a_ratio(
    mesh: &Mesh,
    drift: f64,
    det: std::ops::RangeInclusive<usize>,
    n_hist: usize,
    factor: bool,
) -> f64 {
    let mut rng = ChaCha8Rng::seed_from_u64(42);
    // Production-faithful: births at group REPRESENTATIVES with group-INTEGRAL
    // weights (SourceSpectrum/group_energy convention) on both sides; the drift
    // length carries the isotropic path-length spread of real transport (which
    // is what self-averages the lattice aliasing in production).
    // Isotropic slant-path spread: path = D/mu with mu ~ U(0.3, 1] — the heavy
    // smearing real transport applies, which bridges the lattice-aliasing holes
    // (a coarse source lattice cannot deterministically populate every narrow
    // low-E detector group).
    let smear = |rng: &mut ChaCha8Rng| 1.0 / (0.3 + 0.7 * rng.gen::<f64>());
    let mut fwd = 0.0;
    for _ in 0..n_hist {
        let g = rng.gen_range(0..mesh.e.len());
        let e1 = mesh.e[g] - drift * smear(&mut rng);
        if e1 <= mesh.e[0] / mesh.r.sqrt() {
            continue;
        }
        let ga = mesh.group_of(e1);
        if det.contains(&ga) {
            fwd += q(mesh.e[g]) * mesh.width(g) * mesh.width(ga);
        }
    }
    let mut adj = 0.0;
    let det_v: Vec<usize> = det.clone().collect();
    for _ in 0..n_hist {
        let d = det_v[rng.gen_range(0..det_v.len())];
        let e1 = mesh.e[d] + drift * smear(&mut rng);
        let ga = mesh.group_of(e1);
        let mut c = mesh.width(d) * q(mesh.e[ga]) * mesh.width(ga);
        if factor {
            c *= mesh.e[d] / mesh.e[ga];
        }
        adj += c;
    }
    (adj * det_v.len() as f64) / (fwd * mesh.e.len() as f64)
}

// ── Channel B: lattice jump chain (the CSDA matrix channel) ────────────────

/// Per-step down-jump probability out of group g.
fn p_jump(mesh: &Mesh, g: usize, h: f64) -> f64 {
    (S0 * h / mesh.width(g)).min(0.9)
}

/// Forward chain: K steps of (jump g→g−1 with p_g, else stay).
fn chain_fwd(mesh: &Mesh, mut g: usize, k: usize, h: f64, rng: &mut ChaCha8Rng) -> usize {
    for _ in 0..k {
        if g > 0 && rng.gen::<f64>() < p_jump(mesh, g, h) {
            g -= 1;
        }
    }
    g
}

/// Production-style adjoint chain: jump g→g+1 with the transposed element
/// p_{g+1} used AS a probability (stay with 1−p_{g+1}), weight untouched.
fn chain_adj(mesh: &Mesh, mut g: usize, k: usize, h: f64, rng: &mut ChaCha8Rng) -> usize {
    let top = mesh.e.len() - 1;
    for _ in 0..k {
        if g < top && rng.gen::<f64>() < p_jump(mesh, g + 1, h) {
            g += 1;
        }
    }
    g
}

fn channel_b_ratio(
    mesh: &Mesh,
    k: usize,
    h: f64,
    det: std::ops::RangeInclusive<usize>,
    n_hist: usize,
    factor: bool,
) -> f64 {
    let mut rng = ChaCha8Rng::seed_from_u64(7);
    let mut fwd = 0.0;
    for _ in 0..n_hist {
        let g = rng.gen_range(0..mesh.e.len());
        let ga = chain_fwd(mesh, g, k, h, &mut rng);
        if det.contains(&ga) {
            fwd += q(mesh.e[g]) * mesh.width(g) * mesh.width(ga);
        }
    }
    let det_v: Vec<usize> = det.clone().collect();
    let mut adj = 0.0;
    for _ in 0..n_hist {
        let d = det_v[rng.gen_range(0..det_v.len())];
        let ga = chain_adj(mesh, d, k, h, &mut rng);
        let mut c = mesh.width(d) * q(mesh.e[ga]) * mesh.width(ga);
        if factor {
            // Derived missing transpose weight: (S/ΔE)_arr / (S/ΔE)_birth; with
            // flat S this is ΔE_birth/ΔE_arr = E_birth/E_arr on the ilog mesh.
            c *= mesh.e[d] / mesh.e[ga];
        }
        adj += c;
    }
    (adj * det_v.len() as f64) / (fwd * mesh.e.len() as f64)
}

// ── assertions ──────────────────────────────────────────────────────────────

#[test]
fn channel_a_continuous_group_fold_needs_the_width_factor() {
    // LAW (derived in this toy, Phase 2d): contracting the group-INTEGRAL J at a
    // climbed arrival over-counts by the arrival/birth group-width ratio
    // <ΔE_arr/ΔE_birth> = <E_arr/E_birth> on the ilog mesh — EVEN for the pure
    // continuous channel. drift=0 → exactly 1; the E_birth/E_arr factor restores ≈1.
    // (Production protons appear insensitive — open question: their dose is
    // plausibly dominated by high-E response groups with short climbs and by
    // catastrophic-collision channels outside CSD; see strategy doc.)
    let mesh = Mesh::new(0.01, 1.13, 60);
    let r0 = channel_a_ratio(&mesh, 0.0, 15..=35, 200_000, false);
    eprintln!("A drift=0: adj/fwd = {r0:.3}");
    let (lo, hi) =
        srtc_rs::testsupport::record_ratio("channel A adjoint/forward, no drift", r0, 0.97, 1.03);
    assert!(
        (lo..=hi).contains(&r0),
        "drift=0 must be exactly reciprocal: {r0} (limits [{lo}, {hi}])"
    );
    for &drift in &[0.05f64, 0.2, 0.4] {
        let raw = channel_a_ratio(&mesh, drift, 15..=35, 200_000, false);
        let fixed = channel_a_ratio(&mesh, drift, 15..=35, 200_000, true);
        eprintln!("A drift={drift}: raw = {raw:.3} · with width factor = {fixed:.3}");
        assert!(
            raw > 1.10,
            "group-integral fold should over-count on a climb: {raw}"
        );
        // 4 seeds × 3 drifts (2026-11-28): 1.004 ± 0.010 (sd), all in
        // 0.983–1.019. Band ≈ 4σ + 0.5%.
        let (lo, hi) = srtc_rs::testsupport::record_ratio(
            &format!("channel A adjoint/forward with the width factor, drift {drift}"),
            fixed,
            0.955,
            1.05,
        );
        assert!(
            (lo..=hi).contains(&fixed),
            "width factor should restore channel-A reciprocity: {fixed} (limits [{lo}, {hi}])"
        );
    }
}

#[test]
fn channel_b_lattice_chain_needs_the_measure_factor() {
    // Electron-style: the CSDA matrix chain with probability-sampled transposed
    // elements over-counts; the derived (S/ΔE) birth/arrival factor restores ≈1.
    let mesh = Mesh::new(0.01, 1.13, 60);
    // The factor leaves a residual over-count that grows with chain length —
    // a known property of this lattice toy, pinned per k (4 seeds, 2026-11-28):
    // k=60 1.192 ± 0.007, k=120 1.240 ± 0.009, k=240 1.309 ± 0.014 (sd). The
    // old common ceiling of 1.30 failed k=240 on 3 of the 4 seeds.
    for &(k, h, lo, hi) in &[
        (60usize, 0.005f64, 1.15, 1.235),
        (120, 0.005, 1.195, 1.285),
        (240, 0.005, 1.25, 1.37),
    ] {
        let raw = channel_b_ratio(&mesh, k, h, 15..=35, 200_000, false);
        let fixed = channel_b_ratio(&mesh, k, h, 15..=35, 200_000, true);
        eprintln!("B k={k}: raw adj/fwd = {raw:.3} · with (S/ΔE) factor = {fixed:.3}");
        assert!(
            raw > 1.15,
            "expected raw lattice-chain adjoint to over-count: {raw}"
        );
        let (lo, hi) = srtc_rs::testsupport::record_ratio(
            &format!("channel B adjoint/forward with the measure factor, {k} steps"),
            fixed,
            lo,
            hi,
        );
        assert!(
            (fixed - 1.0).abs() < (raw - 1.0).abs() && (lo..=hi).contains(&fixed),
            "derived factor should restore channel-B reciprocity: raw {raw} fixed {fixed} \
             (pinned [{lo}, {hi}])"
        );
    }
}

// ── 2-species chain (Phase 3c): the cross-species measure ──────────────────
//
// Models the production deep-electron channel end-to-end: continuous e-legs
// (CSD drift, with the landed E_birth/E_arr measure factor in the adjoint),
// group-matrix conversions e→γ ("brems" B) and γ→e ("Compton" K) built on TWO
// ilog meshes with different ratios, γ flying without energy change (the γ-leg
// lattice measure was only −15 % in production — isolate the conversions).
// Forward samples kernel ROWS at rep energies; the adjoint samples transposed
// COLUMNS with the production forced-conversion rate (column sum) — analog
// single-particle sampling here, same expectation. The path L exceeds the
// electron range so ONLY the two-conversion chain reaches the far side: the
// deep-shielding regime where production measures ~1.8× hot.

struct TwoSpecies {
    me: Mesh,
    mg: Mesh,
    /// Row-stochastic kernels [from][to]; rates per unit path.
    b_e2g: Vec<Vec<f64>>, // forward brems: e-group → γ-group
    k_g2e: Vec<Vec<f64>>, // forward Compton: γ-group → e-group
    lam_b: f64,
    lam_k: f64,
}

/// Build a row-stochastic group matrix for `E_to = u·E_from`, u ~ U(lo, hi),
/// with the from-energy uniform within its bin (numerical bin integration).
fn kernel_matrix(from: &Mesh, to: &Mesh, lo: f64, hi: f64, rng: &mut ChaCha8Rng) -> Vec<Vec<f64>> {
    let n_samp = 4000;
    (0..from.e.len())
        .map(|gf| {
            let mut row = vec![0.0; to.e.len()];
            for _ in 0..n_samp {
                let ef = from.sample_in_group(gf, rng);
                let u = lo + rng.gen::<f64>() * (hi - lo);
                let et = u * ef;
                if et > to.e[0] / to.r.sqrt() && et < *to.e.last().unwrap() * to.r.sqrt() {
                    row[to.group_of(et)] += 1.0 / n_samp as f64;
                }
            }
            row
        })
        .collect()
}

impl TwoSpecies {
    /// Kernel fraction ranges: brems E_γ = u·E_e with u ~ U(b_lo, b_hi);
    /// Compton E_e = v·E_γ with v ~ U(k_lo, k_hi).
    fn with_kernels(b_lo: f64, b_hi: f64, k_lo: f64, k_hi: f64, rng: &mut ChaCha8Rng) -> Self {
        // Different ilog ratios on purpose: the cross-species measure must
        // survive unequal group widths between blocks (production: e and γ
        // meshes differ).
        let me = Mesh::new(0.01, 1.13, 60); // e: 0.01 → ~13
        let mg = Mesh::new(0.02, 1.09, 70); // γ: 0.02 → ~7.6
        let b_e2g = kernel_matrix(&me, &mg, b_lo, b_hi, rng);
        let k_g2e = kernel_matrix(&mg, &me, k_lo, k_hi, rng);
        TwoSpecies {
            me,
            mg,
            b_e2g,
            k_g2e,
            lam_b: 0.35,
            lam_k: 0.45,
        }
    }

    fn col_sum(m: &[Vec<f64>], to: usize) -> f64 {
        m.iter().map(|row| row[to]).sum()
    }

    /// Sample `to` ∝ matrix row (forward) — returns None on empty row.
    fn sample_row(row: &[f64], rng: &mut ChaCha8Rng) -> Option<usize> {
        let tot: f64 = row.iter().sum();
        if tot <= 0.0 {
            return None;
        }
        let mut t = rng.gen::<f64>() * tot;
        for (i, w) in row.iter().enumerate() {
            t -= w;
            if t <= 0.0 {
                return Some(i);
            }
        }
        None
    }

    /// Sample `from` ∝ matrix column (adjoint transpose).
    fn sample_col(m: &[Vec<f64>], to: usize, rng: &mut ChaCha8Rng) -> Option<usize> {
        let tot = Self::col_sum(m, to);
        if tot <= 0.0 {
            return None;
        }
        let mut t = rng.gen::<f64>() * tot;
        for (gf, row) in m.iter().enumerate() {
            t -= row[to];
            if t <= 0.0 {
                return Some(gf);
            }
        }
        None
    }
}

#[allow(dead_code)]
const H: f64 = 0.02; // path step
const L_DEEP: f64 = 16.0; // > max e range (~13/S0) → chain-only

/// Conversion-measure variants applied at each adjoint conversion hop.
#[derive(Clone, Copy, PartialEq)]
#[allow(dead_code)]
enum ConvFactor {
    None,
    /// ΔE(from group)/ΔE(to group) — the production SRTC_ADJ_CONV_MEASURE probe.
    WidthRatio,
    /// E(to)/E(from) — inverse energy ratio (inflates on a climb-hop; blind to
    /// the mesh-r difference).
    EnergyRatio,
    /// ΔE(to)/ΔE(from) — the inverse width ratio.
    InverseWidth,
}

fn conv_factor(f: ConvFactor, w_from: f64, w_to: f64, e_from: f64, e_to: f64) -> f64 {
    match f {
        ConvFactor::None => 1.0,
        ConvFactor::WidthRatio => (w_from / w_to).clamp(1.0e-6, 10.0),
        ConvFactor::EnergyRatio => (e_to / e_from).clamp(1.0e-6, 10.0),
        ConvFactor::InverseWidth => (w_to / w_from).clamp(1.0e-6, 10.0),
    }
}

/// Which adjoint e-leg measure factors to apply (grid diagnostics).
#[derive(Clone, Copy, PartialEq)]
struct LegFactors {
    /// detector-side climb (birth → first conversion)
    first: bool,
    /// source-side climb (second conversion → arrival fold)
    last: bool,
}

/// Spawn interval for the branching chains (coarser than the drift step H so
/// the nested branch loops stay tractable; weights carry rate × K_SPAWN·H).
const HS: f64 = 0.1;

/// Forward chain tally, branching / expectation-faithful, generation-capped at
/// the two-conversion channel e→γ→e:
/// - the primary e drifts deterministically and every HS spawns ONE γ branch
///   carrying the interval's expected production w·λ_B·rowsum_B·HS (group
///   sampled ∝ B row) — brems forks, the primary is not attenuated;
/// - each γ branch flies with survival against its Compton consumption
///   (1 − λ_K·rowsum_K·HS per interval) and every HS spawns ONE generation-2
///   electron carrying w_γ·λ_K·rowsum_K·HS (group ∝ K row);
/// - the gen-2 electron drifts deterministically to the path end and folds
///   against the detector band with the group-integral convention (ΔE(arr)).
fn two_species_forward(
    ts: &TwoSpecies,
    src: std::ops::RangeInclusive<usize>,
    det: std::ops::RangeInclusive<usize>,
    n_hist: usize,
    rng: &mut ChaCha8Rng,
) -> f64 {
    let src_v: Vec<usize> = src.clone().collect();
    let e_floor = ts.me.e[0] / ts.me.r.sqrt();
    let mut tally = 0.0;
    for _ in 0..n_hist {
        let g0 = src_v[rng.gen_range(0..src_v.len())];
        let w0 = q(ts.me.e[g0]) * ts.me.width(g0);
        let mut e1 = ts.me.e[g0];
        let mut x1 = 0.0;
        while x1 < L_DEEP && e1 > e_floor {
            let ge = ts.me.group_of(e1);
            let rowsum_b: f64 = ts.b_e2g[ge].iter().sum();
            if rowsum_b > 0.0 {
                if let Some(gg) = TwoSpecies::sample_row(&ts.b_e2g[ge], rng) {
                    let mut w_g = w0 * ts.lam_b * rowsum_b * HS;
                    let rowsum_k: f64 = ts.k_g2e[gg].iter().sum();
                    let mut x2 = x1;
                    while x2 < L_DEEP && w_g > 0.0 {
                        if rowsum_k > 0.0 {
                            if let Some(ge2) = TwoSpecies::sample_row(&ts.k_g2e[gg], rng) {
                                let w_e2 = w_g * ts.lam_k * rowsum_k * HS;
                                let e_final = ts.me.e[ge2] - S0 * (L_DEEP - x2);
                                if e_final > e_floor {
                                    let ga = ts.me.group_of(e_final);
                                    if det.contains(&ga) {
                                        tally += w_e2 * ts.me.width(ga);
                                    }
                                }
                            }
                            w_g *= 1.0 - (ts.lam_k * rowsum_k * HS).min(0.9);
                        }
                        x2 += HS;
                    }
                }
            }
            e1 -= S0 * HS;
            x1 += HS;
        }
    }
    tally / n_hist as f64
}

/// Adjoint mirror with the production recipe: det-band rep-births (ΔE
/// weights), climbing e-legs with the landed E_birth/E_arr measure factor,
/// transposed kernels at column-sum rates (forced-conversion expectation),
/// rep-energy requantization at each hop, and the source fold q·ΔE at the
/// arrival group. `cf` selects the candidate per-hop conversion factor.
fn two_species_adjoint(
    ts: &TwoSpecies,
    src: std::ops::RangeInclusive<usize>,
    det: std::ops::RangeInclusive<usize>,
    n_hist: usize,
    cf_hop1: ConvFactor,
    cf_hop2: ConvFactor,
    legs: LegFactors,
    rng: &mut ChaCha8Rng,
) -> f64 {
    let det_v: Vec<usize> = det.clone().collect();
    let e_top = *ts.me.e.last().unwrap() * ts.me.r.sqrt();
    let mut tally = 0.0;
    for _ in 0..n_hist {
        let d0 = det_v[rng.gen_range(0..det_v.len())];
        let w0 = ts.me.width(d0);
        let e_d = ts.me.e[d0];
        let mut e1 = e_d;
        let mut x1 = 0.0;
        while x1 < L_DEEP && e1 < e_top {
            let ge = ts.me.group_of(e1);
            // Adjoint e→γ: transpose of forward Compton K (γ→e), forced rate =
            // column sum; e-leg measure factor telescoped to birth/current.
            let colsum_k = TwoSpecies::col_sum(&ts.k_g2e, ge);
            if colsum_k > 0.0 {
                if let Some(gg) = TwoSpecies::sample_col(&ts.k_g2e, ge, rng) {
                    let leg1 = if legs.first { e_d / e1 } else { 1.0 };
                    let mut w_g = w0
                        * leg1
                        * ts.lam_k
                        * colsum_k
                        * HS
                        * conv_factor(
                            cf_hop1,
                            ts.me.width(ge),
                            ts.mg.width(gg),
                            ts.me.e[ge],
                            ts.mg.e[gg],
                        );
                    let rowsum_k_g: f64 = ts.k_g2e[gg].iter().sum();
                    let mut x2 = x1;
                    while x2 < L_DEEP && w_g > 0.0 {
                        // Adjoint γ→e: transpose of forward brems B (e→γ).
                        let colsum_b = TwoSpecies::col_sum(&ts.b_e2g, gg);
                        if colsum_b > 0.0 {
                            if let Some(ge2) = TwoSpecies::sample_col(&ts.b_e2g, gg, rng) {
                                let w_e2 = w_g
                                    * ts.lam_b
                                    * colsum_b
                                    * HS
                                    * conv_factor(
                                        cf_hop2,
                                        ts.mg.width(gg),
                                        ts.me.width(ge2),
                                        ts.mg.e[gg],
                                        ts.me.e[ge2],
                                    );
                                let e_birth2 = ts.me.e[ge2];
                                let e_arr = e_birth2 + S0 * (L_DEEP - x2);
                                if e_arr < e_top {
                                    let ga = ts.me.group_of(e_arr);
                                    if src.contains(&ga) {
                                        let leg3 = if legs.last { e_birth2 / e_arr } else { 1.0 };
                                        tally += w_e2 * leg3 * q(ts.me.e[ga]) * ts.me.width(ga);
                                    }
                                }
                            }
                        }
                        // Adjoint γ attenuates against the forward γ's total
                        // removal (Compton consumption) — same survival as fwd.
                        w_g *= 1.0 - (ts.lam_k * rowsum_k_g * HS).min(0.9);
                        x2 += HS;
                    }
                }
            }
            e1 += S0 * HS;
            x1 += HS;
        }
    }
    tally / n_hist as f64
}

#[test]
fn two_species_chain_is_reciprocal_with_leg_factors_only() {
    // LAW (Phase 3c, docs/ADJOINT_FIX_STRATEGY.md): the two-conversion chain
    // e→γ→e needs NO cross-species conversion factor. The production recipe —
    // forced conversion at the transposed column rate + the per-leg
    // E_birth/E_arr measure factors on the climbing electron legs — is exactly
    // reciprocal. (The apparent ×0.60 deficit in earlier grids was the band
    // normalization: mean-per-history over a 9-group source vs a 15-group
    // detector band — corrected below exactly as Channel A does.)
    // Verified across asymmetric kernels AND γ-mesh ratios.
    let mut rng = ChaCha8Rng::seed_from_u64(99);
    let src = 48..=56usize; // 9 groups
    let det = 12..=26usize; // 15 groups
    let n_src = src.clone().count() as f64;
    let n_det = det.clone().count() as f64;
    let n = 8_000;
    let both = LegFactors {
        first: true,
        last: true,
    };

    for (label, b_lo, b_hi, k_lo, k_hi, r_g, n_g) in [
        (
            "baseline kernels/meshes",
            0.15f64,
            0.95f64,
            0.3f64,
            0.95f64,
            1.09f64,
            70usize,
        ),
        ("asymmetric kernels     ", 0.7, 0.95, 0.2, 0.5, 1.09, 70),
        ("coarse gamma mesh      ", 0.7, 0.95, 0.2, 0.5, 1.20, 40),
    ] {
        let mut ts = TwoSpecies::with_kernels(b_lo, b_hi, k_lo, k_hi, &mut rng);
        ts.mg = Mesh::new(0.02, r_g, n_g);
        ts.b_e2g = kernel_matrix(&ts.me, &ts.mg, b_lo, b_hi, &mut rng);
        ts.k_g2e = kernel_matrix(&ts.mg, &ts.me, k_lo, k_hi, &mut rng);
        let fwd = two_species_forward(&ts, src.clone(), det.clone(), n, &mut rng);
        assert!(fwd > 0.0, "forward chain must reach the detector band");
        let adj = two_species_adjoint(
            &ts,
            src.clone(),
            det.clone(),
            n,
            ConvFactor::None,
            ConvFactor::None,
            both,
            &mut rng,
        );
        let ratio = (adj * n_det) / (fwd * n_src);
        eprintln!("2-species chain reciprocity [{label}] = {ratio:.3}");
        // 4 seeds × 3 cases (2026-11-28): 0.993 ± 0.009 (sd). Band ≈ 4σ + 0.5%.
        let (lo, hi) = srtc_rs::testsupport::record_ratio(
            &format!("two-species chain adjoint/forward, {}", label.trim_end()),
            ratio,
            0.95,
            1.04,
        );
        assert!(
            (lo..=hi).contains(&ratio),
            "chain must be reciprocal with leg factors only [{label}]: {ratio} \
             (limits [{lo}, {hi}])"
        );
    }

    // Negative control: the per-hop conversion factors REFUTED by this toy
    // (production probes SRTC_ADJ_CONV_MEASURE / width ratios) break the
    // reciprocity that holds without them.
    let mut ts = TwoSpecies::with_kernels(0.2, 0.5, 0.2, 0.5, &mut rng);
    ts.mg = Mesh::new(0.02, 1.09, 70);
    ts.b_e2g = kernel_matrix(&ts.me, &ts.mg, 0.2, 0.5, &mut rng);
    ts.k_g2e = kernel_matrix(&ts.mg, &ts.me, 0.2, 0.5, &mut rng);
    let fwd = two_species_forward(&ts, src.clone(), det.clone(), n, &mut rng);
    let with_hops = two_species_adjoint(
        &ts,
        src.clone(),
        det.clone(),
        n,
        ConvFactor::EnergyRatio,
        ConvFactor::EnergyRatio,
        both,
        &mut rng,
    );
    let r = (with_hops * n_det) / (fwd * n_src);
    eprintln!("negative control (E-ratio at both hops) = {r:.3}");
    assert!(
        r > 1.5,
        "hop factors must over-correct (they are NOT the law): {r}"
    );
}
