//! Phase-5 toy: discrete stochastic bremsstrahlung energy loss (radiative
//! straggling) and its adjoint transpose (docs/ADJOINT_FIX_STRATEGY.md,
//! "Proposed next phases" P5).
//!
//! Production today carries the electron's radiative loss deterministically in
//! the CSD channel (ESTAR *total* stopping — `tests/estar_stopping_check.rs`)
//! while brems forks are production-only. Geant4 loses radiative energy in
//! discrete stochastic quanta: survivors that radiated less penetrate deeper
//! and arrive harder (selection), which a deterministic mean-loss channel
//! cannot reproduce. Before production changes (campaign law: toy first),
//! this toy establishes:
//!
//! 1. **Motivation** (`straggling_hardens_survivors_and_extends_range`):
//!    with the same *mean* loss rate, the discrete-jump model has flux beyond
//!    the deterministic range and harder arrival ⟨E⟩ at depth.
//! 2. **Reciprocity recipe** (`discrete_jump_chain_is_reciprocal_with_leg_factors`):
//!    the adjoint of {collision-only drift + downward jump process} is
//!    {collision-only climb + transposed up-jump process}, with
//!    - the continuing adjoint walker attenuated by the FORWARD jump-out rate
//!      of its current group (the operator's diagonal loss term),
//!    - up-jump branches spawned at the transposed (column-sum) rate with
//!      expected weights (forced/branching form — analog transposed sampling
//!      self-attenuates asymmetrically, Phase-3c lesson),
//!    - the E_birth/E_arrival measure factor applied PER CONTINUOUS LEG,
//!      broken (requantized to the origin-group representative) at each jump —
//!      exactly the per-leg law Phase 3c proved for cross-species hops,
//!    - NO extra per-jump ΔE/E factor (negative control below).
//!
//! Self-contained (no engine, no data); ~1e5 histories/case.

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

// ── mesh (ilog), matching adjoint_csd_toy conventions ──────────────────────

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
    fn floor(&self) -> f64 {
        self.e[0] / self.r.sqrt()
    }
    fn top(&self) -> f64 {
        *self.e.last().unwrap() * self.r.sqrt()
    }
}

/// Collision (soft) stopping power [MeV per unit path] — flat, the electron
/// 0.5–5 MeV regime.
const S_COL: f64 = 1.0;

/// Discrete radiative jump process: rate LAM_J per unit path; each jump loses
/// a fraction `u ~ U(U_LO, U_HI)` of the current energy (brems-like k = u·E).
const LAM_J: f64 = 0.25;
const U_LO: f64 = 0.05;
const U_HI: f64 = 0.6;

/// Mean radiative loss rate at energy e: λ_J · ⟨u⟩ · e (∝ E, like real
/// radiative stopping).
fn s_rad_mean(e: f64) -> f64 {
    LAM_J * 0.5 * (U_LO + U_HI) * e
}

/// Source density q(E) ∝ E⁻³ (steep, AE9-like).
fn q(e: f64) -> f64 {
    e.powf(-3.0)
}

/// Path step.
const HS: f64 = 0.05;

// ── Part 1: physics motivation (forward only) ──────────────────────────────

/// Deterministic total-drift arrival energy (current production model):
/// dE/dx = −(S_COL + s_rad_mean(E)), integrated with small steps.
fn deterministic_arrival(mut e: f64, l: f64, floor: f64) -> Option<f64> {
    let mut x = 0.0;
    while x < l {
        e -= (S_COL + s_rad_mean(e)) * HS;
        if e <= floor {
            return None;
        }
        x += HS;
    }
    Some(e)
}

/// Discrete-model arrival energy: collision drift + stochastic jumps.
fn discrete_arrival(mut e: f64, l: f64, floor: f64, rng: &mut ChaCha8Rng) -> Option<f64> {
    let mut x = 0.0;
    while x < l {
        e -= S_COL * HS;
        if rng.gen::<f64>() < LAM_J * HS {
            e *= 1.0 - (U_LO + rng.gen::<f64>() * (U_HI - U_LO));
        }
        if e <= floor {
            return None;
        }
        x += HS;
    }
    Some(e)
}

#[test]
fn straggling_hardens_survivors_and_extends_range() {
    let mut rng = ChaCha8Rng::seed_from_u64(7);
    let e0 = 8.0;
    let floor = 0.05;

    // Deterministic range: where the total-drift model dies.
    let mut range = 0.0;
    let mut e = e0;
    while e > floor {
        e -= (S_COL + s_rad_mean(e)) * HS;
        range += HS;
    }

    // At 95% of the deterministic range the deterministic survivor is nearly
    // dead; count discrete survivors and their mean energy there, and the
    // discrete flux BEYOND the deterministic range.
    let l_near = 0.95 * range;
    let det_arrival = deterministic_arrival(e0, l_near, floor).expect("det survives at 0.95R");

    let n = 200_000;
    let mut sum_e = 0.0;
    let mut n_surv = 0u32;
    let mut n_beyond = 0u32;
    for _ in 0..n {
        if let Some(ea) = discrete_arrival(e0, l_near, floor, &mut rng) {
            sum_e += ea;
            n_surv += 1;
        }
        if discrete_arrival(e0, 1.05 * range, floor, &mut rng).is_some() {
            n_beyond += 1;
        }
    }
    let mean_e = sum_e / n_surv.max(1) as f64;
    eprintln!(
        "deterministic range {range:.2}; at 0.95R: det arrival {det_arrival:.3} vs discrete ⟨E⟩ {mean_e:.3} \
         ({n_surv}/{n} survive); discrete flux beyond 1.05R: {n_beyond}/{n}"
    );

    // Survivor selection: the discrete survivors arrive HARDER than the
    // deterministic prediction (they are the ones that radiated less), and
    // there is real flux beyond the deterministic range.
    assert!(
        mean_e > 2.0 * det_arrival,
        "discrete survivors should arrive well above the deterministic arrival \
         ({mean_e:.3} vs {det_arrival:.3})"
    );
    assert!(
        n_beyond > n / 200,
        "discrete model should have >0.5% flux beyond the deterministic range, got {n_beyond}/{n}"
    );
}

// ── Part 2: reciprocity of the discrete scheme ─────────────────────────────

/// Group-space jump kernel J[g][g']: probability (per jump out of g) of
/// landing in g', built by MC over the in-group energy spread — the same
/// construction production's multigroup matrices use.
fn jump_kernel(mesh: &Mesh, rng: &mut ChaCha8Rng) -> Vec<Vec<f64>> {
    let n_samp = 20_000;
    (0..mesh.e.len())
        .map(|g| {
            let mut row = vec![0.0; mesh.e.len()];
            for _ in 0..n_samp {
                let lo = mesh.e[g] / mesh.r.sqrt();
                let ef = lo + rng.gen::<f64>() * (mesh.e[g] * mesh.r.sqrt() - lo);
                let u = U_LO + rng.gen::<f64>() * (U_HI - U_LO);
                let et = ef * (1.0 - u);
                if et > mesh.floor() {
                    row[mesh.group_of(et)] += 1.0 / n_samp as f64;
                }
            }
            row
        })
        .collect()
}

fn rowsum(m: &[Vec<f64>], g: usize) -> f64 {
    m[g].iter().sum()
}

fn colsum(m: &[Vec<f64>], to: usize) -> f64 {
    m.iter().map(|row| row[to]).sum()
}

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

fn sample_col(m: &[Vec<f64>], to: usize, rng: &mut ChaCha8Rng) -> Option<usize> {
    let tot = colsum(m, to);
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

/// Isotropic slant-path spread: path = L/μ with μ ~ U(0.3, 1] — the smearing
/// real transport applies. Without it, rep-births on a lattice + fixed drift
/// alias against the group boundaries (the coarse source lattice cannot
/// deterministically populate every narrow low-E detector group) — the same
/// lesson `adjoint_csd_toy::channel_a_ratio` records. Applied identically on
/// both sides.
fn smear(rng: &mut ChaCha8Rng) -> f64 {
    1.0 / (0.3 + 0.7 * rng.gen::<f64>())
}

/// Forward: rep-births with q·ΔE weights (production SourceSpectrum
/// convention), collision drift + GROUP-QUANTIZED jumps (sample J row, land at
/// the destination representative — production forks land on the out-group
/// rep), fold ×ΔE at the arrival group.
fn forward_discrete(
    mesh: &Mesh,
    j: &[Vec<f64>],
    det: std::ops::RangeInclusive<usize>,
    l: f64,
    n_hist: usize,
    rng: &mut ChaCha8Rng,
) -> f64 {
    let mut tally = 0.0;
    for _ in 0..n_hist {
        let l = l * smear(rng);
        let g0 = rng.gen_range(0..mesh.e.len());
        let w = q(mesh.e[g0]) * mesh.width(g0);
        let mut e = mesh.e[g0];
        let mut x = 0.0;
        let mut alive = true;
        while x < l {
            e -= S_COL * HS;
            if e <= mesh.floor() {
                alive = false;
                break;
            }
            let g = mesh.group_of(e);
            if rng.gen::<f64>() < LAM_J * HS {
                // Jump: with probability (1 − rowsum) the jump lands below the
                // mesh floor (the kernel rows are floor-truncated) → death.
                // Otherwise land at the sampled destination representative
                // (production forks reset to the out-group rep with the
                // downward clamp).
                if rng.gen::<f64>() >= rowsum(j, g) {
                    alive = false;
                    break;
                }
                match sample_row(&j[g], rng) {
                    Some(gt) => e = mesh.e[gt].min(e),
                    None => {
                        alive = false;
                        break;
                    }
                }
                if e <= mesh.floor() {
                    alive = false;
                    break;
                }
            }
            x += HS;
        }
        if alive {
            let ga = mesh.group_of(e);
            if det.contains(&ga) {
                tally += w * mesh.width(ga);
            }
        }
    }
    tally / n_hist as f64
}

/// One adjoint walker: climb from the detector-band birth to the path end,
/// folding at arrival. Single walker (no branching): the transposed up-jump
/// is importance-sampled analog-with-weights, which carries the SAME
/// expectation as the forced/branching form —
///   value = (λ·colsum·HS)·V_jump + (1 − λ·rowsum·HS)·V_continue
/// realized as: jump with probability p = λ·colsum·HS at weight 1, else
/// continue with weight ×(1 − λ·rowsum·HS)/(1 − p). (Pure analog transposed
/// sampling WITHOUT the continue-weight is the Phase-3c self-attenuation
/// trap — the rowsum/colsum asymmetry is exactly what it drops.)
///
/// Recipe under test:
/// - the operator's diagonal loss is the FORWARD jump-out rate of the current
///   group (rowsum); the transposed gain rate is the column sum;
/// - up-jump origin sampled ∝ column, requantized to the origin-group
///   representative — which BREAKS the measure leg;
/// - each continuous leg carries E_leg_birth/E_leg_arrival (`leg_factors`);
/// - fold: q·ΔE at the arrival group × the final leg factor.
#[allow(clippy::too_many_arguments)]
fn adjoint_walk(
    mesh: &Mesh,
    j: &[Vec<f64>],
    src: &std::ops::RangeInclusive<usize>,
    mut e: f64,
    w0: f64,
    l: f64,
    leg_factors: bool,
    jump_extra_factor: bool,
    rng: &mut ChaCha8Rng,
) -> f64 {
    let mut e_leg_birth = e;
    let mut w = w0;
    let mut x = 0.0;
    while x < l {
        let g = mesh.group_of(e);
        let cs = colsum(j, g);
        let p = (LAM_J * cs * HS).min(0.5);
        if p > 0.0 && rng.gen::<f64>() < p {
            // Up-jump: weight (λ·cs·HS)/p = 1 by construction.
            if let Some(go) = sample_col(j, g, rng) {
                if jump_extra_factor {
                    // NEGATIVE CONTROL: per-jump energy-ratio factor
                    // (refuted for conversion hops in Phase 3c).
                    w *= mesh.e[g] / mesh.e[go];
                }
                if leg_factors {
                    // close the current leg at the hop point
                    w *= e_leg_birth / e;
                }
                e = mesh.e[go]; // requantize: new leg starts at origin rep
                e_leg_birth = e;
            } else {
                return 0.0;
            }
        } else {
            // Continue: the operator's diagonal loss is the FULL forward jump
            // rate λ (below-floor jumps are absorption, row deficit included),
            // reweighted for the non-jump probability (1 − p).
            w *= (1.0 - LAM_J * HS) / (1.0 - p);
        }
        e += S_COL * HS;
        if e >= mesh.top() {
            return 0.0; // climbed out of the mesh — cannot reach the source band
        }
        x += HS;
    }
    let ga = mesh.group_of(e);
    if src.contains(&ga) {
        let leg = if leg_factors { e_leg_birth / e } else { 1.0 };
        return w * leg * q(mesh.e[ga]) * mesh.width(ga);
    }
    0.0
}

/// Adjoint: rep-births in the detector band ×ΔE (production fold convention).
fn adjoint_discrete(
    mesh: &Mesh,
    j: &[Vec<f64>],
    src: std::ops::RangeInclusive<usize>,
    det: std::ops::RangeInclusive<usize>,
    l: f64,
    n_hist: usize,
    leg_factors: bool,
    jump_extra_factor: bool,
    rng: &mut ChaCha8Rng,
) -> f64 {
    let det_v: Vec<usize> = det.collect();
    let mut tally = 0.0;
    for _ in 0..n_hist {
        let l = l * smear(rng);
        let d0 = det_v[rng.gen_range(0..det_v.len())];
        tally += adjoint_walk(
            mesh,
            j,
            &src,
            mesh.e[d0],
            mesh.width(d0),
            l,
            leg_factors,
            jump_extra_factor,
            rng,
        );
    }
    // Normalize the uniform det-band birth sampling like the forward's uniform
    // src-group sampling: fwd averages over n_src groups, adj over n_det.
    tally * det_v.len() as f64 / (n_hist as f64 * mesh.e.len() as f64)
}

#[test]
fn discrete_jump_chain_is_reciprocal_with_leg_factors() {
    let mut rng = ChaCha8Rng::seed_from_u64(11);
    let mesh = Mesh::new(0.05, 1.13, 55); // 0.05 → ~36
    let j = jump_kernel(&mesh, &mut rng);
    let det = 4usize..=12usize; // low-energy detector band
    let l = 2.0; // λ_J·L = 0.5 expected jumps; collision drift 2.0

    let n = 800_000;
    let fwd = forward_discrete(&mesh, &j, det.clone(), l, n, &mut rng);
    let adj = adjoint_discrete(
        &mesh,
        &j,
        0..=(mesh.e.len() - 1),
        det.clone(),
        l,
        n,
        true,
        false,
        &mut rng,
    );
    let adj_bare = adjoint_discrete(
        &mesh,
        &j,
        0..=(mesh.e.len() - 1),
        det.clone(),
        l,
        n,
        false,
        false,
        &mut rng,
    );
    let adj_hopfac = adjoint_discrete(
        &mesh,
        &j,
        0..=(mesh.e.len() - 1),
        det.clone(),
        l,
        n,
        true,
        true,
        &mut rng,
    );

    let r = adj / fwd;
    let r_bare = adj_bare / fwd;
    let r_hop = adj_hopfac / fwd;
    eprintln!(
        "adj/fwd with per-leg factors = {r:.3}; bare (no factors) = {r_bare:.3}; \
         with per-jump energy factor (neg control) = {r_hop:.3}"
    );

    let (lo, hi) = srtc_rs::testsupport::record_ratio(
        "discrete-jump chain: adjoint with per-leg factors / forward",
        r,
        0.93,
        1.07,
    );
    assert!(
        (lo..=hi).contains(&r),
        "per-leg measure factors should make the discrete-jump chain reciprocal, got {r:.3}"
    );
    assert!(
        r_bare > 3.0,
        "bare adjoint should over-count grossly (else the factor test has no teeth), got {r_bare:.3}"
    );
    assert!(
        // Against the right adjoint, not the forward run, whose scatter both share.
        r_hop / r < 0.9,
        "a per-jump energy factor must show as a loss (Phase-3c law), got {r_hop:.3} vs {r:.3}"
    );
}
