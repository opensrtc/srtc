use rand::Rng;

use crate::physics::cuts::ParticleCuts;
use crate::physics::secondaries::Secondary;
use crate::physics::types::ParticleKind;

const ELECTRON_REST_MEV: f64 = 0.511;

/// Sample one Compton scatter of a photon of `energy_mev` [MeV] off a free
/// electron at rest: the scattered photon and recoil electron, each at the
/// parent `weight`, dropped when below their energy cuts.
///
/// The scattered-energy fraction ε = E'/E is drawn from the Klein–Nishina
/// distribution ([`sample_klein_nishina_epsilon`]), so the mean fraction handed
/// to the electron is [`mean_transfer_fraction`] (0.44 at 1 MeV). Until
/// 2026-11-28 cosθ was drawn uniformly on [−1, 1], which gave the electron
/// `1 − ln(1+2α)/(2α)` (0.59 at 1 MeV) — 1.3× too much — while the
/// expected-deposit path already used Klein–Nishina. Binding effects
/// (incoherent scattering function, Doppler broadening) are neglected; they
/// matter only below ~0.1 MeV, where photoelectric absorption dominates in
/// shielding materials. The deterministic raytrace's Compton kernel integrates
/// the same distribution ([`klein_nishina_pdf_epsilon`]).
pub fn interact<R: Rng>(
    energy_mev: f64,
    weight: f64,
    cuts: ParticleCuts,
    rng: &mut R,
    out: &mut Vec<Secondary>,
) {
    out.clear();
    if energy_mev <= cuts.photon_energy_cut_mev {
        return;
    }

    let alpha = energy_mev / ELECTRON_REST_MEV;
    let scattered_energy = energy_mev * sample_klein_nishina_epsilon(alpha, rng);
    let electron_energy = energy_mev - scattered_energy;

    if electron_energy > cuts.electron_energy_cut_mev {
        out.push(Secondary {
            kind: ParticleKind::Electron,
            energy_mev: electron_energy,
            weight,
            deposited_mev: 0.0,
        });
    }
    if scattered_energy > cuts.photon_energy_cut_mev {
        out.push(Secondary {
            kind: ParticleKind::Photon,
            energy_mev: scattered_energy,
            weight,
            deposited_mev: 0.0,
        });
    }
}

/// Klein–Nishina differential cross section in ε = E'/E, up to a constant:
///
/// `dσ/dε ∝ 1/ε + ε − sin²θ`,  with `cosθ = 1 − (1 − ε)/(α ε)`,
///
/// on ε ∈ [1/(1+2α), 1] (zero outside). α = E / m_e c².
pub fn klein_nishina_pdf_epsilon(alpha: f64, eps: f64) -> f64 {
    let eps0 = 1.0 / (1.0 + 2.0 * alpha);
    if alpha <= 0.0 || eps < eps0 || eps > 1.0 {
        return 0.0;
    }
    let one_minus_cos = (1.0 - eps) / (alpha * eps);
    let sin2 = (one_minus_cos * (2.0 - one_minus_cos)).max(0.0);
    1.0 / eps + eps - sin2
}

/// Exact antiderivative of [`klein_nishina_pdf_epsilon`] in ε (valid inside
/// [1/(1+2α), 1]): with u = (1/ε − 1)/α = 1 − cosθ, sin²θ = 2u − u², so
///
/// `F(ε) = ln ε + ε²/2 − 2(ln ε − ε)/α + (ε − 1/ε − 2 ln ε)/α²`.
///
/// `F(b) − F(a)` is the unnormalised probability of ε ∈ [a, b]; the
/// deterministic raytrace bins the scattered photon and recoil electron with it.
pub fn klein_nishina_antiderivative_epsilon(alpha: f64, eps: f64) -> f64 {
    let l = eps.ln();
    l + 0.5 * eps * eps - 2.0 * (l - eps) / alpha + (eps - 1.0 / eps - 2.0 * l) / (alpha * alpha)
}

/// Klein–Nishina probability that ε = E'/E lies in [lo, hi] (clamped to the
/// kinematic range [1/(1+2α), 1]).
pub fn klein_nishina_epsilon_probability(alpha: f64, lo: f64, hi: f64) -> f64 {
    if alpha <= 0.0 {
        return 0.0;
    }
    let eps0 = 1.0 / (1.0 + 2.0 * alpha);
    let (a, b) = (lo.max(eps0), hi.min(1.0));
    if b <= a {
        return 0.0;
    }
    let f = |e| klein_nishina_antiderivative_epsilon(alpha, e);
    ((f(b) - f(a)) / (f(1.0) - f(eps0))).clamp(0.0, 1.0)
}

/// Draw ε = E'/E from Klein–Nishina by the composition–rejection method of
/// Butcher & Messel (the one Geant4's `G4KleinNishinaCompton` uses): pick the
/// `1/ε` or the `ε` term in proportion to their integrals over [ε₀, 1], sample
/// it exactly, and accept with probability `1 − ε sin²θ / (1 + ε²)` (always
/// ≥ 1/2, so on average fewer than two tries).
pub fn sample_klein_nishina_epsilon<R: Rng>(alpha: f64, rng: &mut R) -> f64 {
    if alpha <= 0.0 {
        return 1.0;
    }
    let eps0 = 1.0 / (1.0 + 2.0 * alpha);
    let eps0_sq = eps0 * eps0;
    let a1 = -eps0.ln(); // ∫ 1/ε dε over [ε₀, 1]
    let a2 = 0.5 * (1.0 - eps0_sq); // ∫ ε dε over [ε₀, 1]
    loop {
        let eps = if a1 / (a1 + a2) > rng.gen::<f64>() {
            (-a1 * rng.gen::<f64>()).exp() // ε₀^u: density ∝ 1/ε
        } else {
            (eps0_sq + (1.0 - eps0_sq) * rng.gen::<f64>()).sqrt() // density ∝ ε
        };
        let one_minus_cos = (1.0 - eps) / (alpha * eps);
        let sin2 = (one_minus_cos * (2.0 - one_minus_cos)).max(0.0);
        if rng.gen::<f64>() <= 1.0 - eps * sin2 / (1.0 + eps * eps) {
            return eps;
        }
    }
}

pub fn expected_edep_mev(energy_mev: f64) -> f64 {
    (energy_mev * mean_transfer_fraction(energy_mev)).clamp(0.0, energy_mev)
}

/// Klein–Nishina mean fraction of the photon energy given to the recoil
/// electron, `σ_tr / σ = 1 − σ_s / σ` (σ_s the scattered-energy cross section).
///
/// Until 2026-11-24 this was `α / (1 + α)`, labelled "isotropic scattering". It
/// is not a small approximation: against Klein–Nishina it is 1.19× at 0.1 MeV,
/// 1.37× at 0.3 MeV, 1.50× at 1 MeV and 1.48× at 3 MeV — and every photon
/// dose response in the code (the adjoint and deterministic photon kerma, the
/// 1D photon deposit) is built on it across exactly that range.
pub fn mean_transfer_fraction(energy_mev: f64) -> f64 {
    let a = energy_mev / ELECTRON_REST_MEV;
    if a <= 0.0 {
        return 0.0;
    }
    if a < 0.2 {
        // The closed form below cancels catastrophically as α → 0 (the answer
        // is O(α), the terms O(1/α²)); here the integrand is smooth and an
        // 8-point Gauss–Legendre rule over μ is exact to rounding.
        const X: [f64; 4] = [
            0.183_434_642_495_649_8,
            0.525_532_409_916_329,
            0.796_666_477_413_626_7,
            0.960_289_856_497_536_3,
        ];
        const W: [f64; 4] = [
            0.362_683_783_378_362,
            0.313_706_645_877_887_3,
            0.222_381_034_453_374_5,
            0.101_228_536_290_376_3,
        ];
        let (mut num, mut den) = (0.0, 0.0);
        for i in 0..4 {
            for mu in [X[i], -X[i]] {
                let k = 1.0 / (1.0 + a * (1.0 - mu)); // E'/E
                let d = k * k * (k + 1.0 / k - (1.0 - mu * mu));
                num += W[i] * d * (1.0 - k);
                den += W[i] * d;
            }
        }
        return (num / den).clamp(0.0, 1.0);
    }
    let l = (1.0 + 2.0 * a).ln();
    let b = 1.0 + 2.0 * a;
    // Both in units of 2π r_e².
    let sigma = (1.0 + a) / (a * a) * (2.0 * (1.0 + a) / b - l / a) + l / (2.0 * a)
        - (1.0 + 3.0 * a) / (b * b);
    let sigma_s = 0.5
        * (l / a.powi(3)
            + 2.0 * (1.0 + a) * (2.0 * a * a - 2.0 * a - 1.0) / (a * a * b * b)
            + 8.0 * a * a / (3.0 * b.powi(3)));
    (1.0 - sigma_s / sigma).clamp(0.0, 1.0)
}

#[cfg(test)]
mod transfer_tests {
    use super::*;
    use rand::SeedableRng;

    /// The sampler's mean electron share equals the closed-form Klein–Nishina
    /// mean. 200 000 draws: the per-draw sd of (1 − ε) is ≤ 0.3, so the mean's
    /// sd is ≤ 7e-4 and 3e-3 is > 4σ. The old isotropic sampler gave 0.59 at
    /// 1 MeV against 0.44 and fails by 200σ.
    #[test]
    fn sampled_transfer_matches_klein_nishina_mean() {
        let mut rng = rand::rngs::StdRng::seed_from_u64(7);
        for e in [0.05, 0.3, 1.0, 3.0, 20.0] {
            let alpha = e / ELECTRON_REST_MEV;
            let eps0 = 1.0 / (1.0 + 2.0 * alpha);
            let n = 200_000;
            let mut sum = 0.0;
            for _ in 0..n {
                let eps = sample_klein_nishina_epsilon(alpha, &mut rng);
                assert!((eps0 - 1e-12..=1.0 + 1e-12).contains(&eps));
                sum += 1.0 - eps;
            }
            let got = sum / n as f64;
            let want = mean_transfer_fraction(e);
            assert!(
                (got - want).abs() < 3.0e-3,
                "{e} MeV: sampled {got} vs KN {want}"
            );
        }
    }

    /// The closed-form antiderivative differentiates back to the pdf, and the
    /// bin probabilities' electron-share mean equals `mean_transfer_fraction`.
    #[test]
    fn antiderivative_matches_pdf_and_mean() {
        for e in [0.05, 0.5, 2.0, 30.0] {
            let alpha = e / ELECTRON_REST_MEV;
            let eps0 = 1.0 / (1.0 + 2.0 * alpha);
            for k in 1..10 {
                let x = eps0 + (1.0 - eps0) * k as f64 / 10.0;
                let h = 1e-6 * x;
                let d = (klein_nishina_antiderivative_epsilon(alpha, x + h)
                    - klein_nishina_antiderivative_epsilon(alpha, x - h))
                    / (2.0 * h);
                let p = klein_nishina_pdf_epsilon(alpha, x);
                assert!(
                    (d - p).abs() < 1e-5 * p.max(1.0),
                    "{e} MeV ε={x}: {d} vs {p}"
                );
            }
            let n = 4000;
            let mut mean = 0.0;
            let mut total = 0.0;
            for k in 0..n {
                let lo = eps0 + (1.0 - eps0) * k as f64 / n as f64;
                let hi = eps0 + (1.0 - eps0) * (k + 1) as f64 / n as f64;
                let p = klein_nishina_epsilon_probability(alpha, lo, hi);
                mean += p * (1.0 - 0.5 * (lo + hi));
                total += p;
            }
            assert!((total - 1.0).abs() < 1e-9, "{e} MeV: total {total}");
            let want = mean_transfer_fraction(e);
            assert!((mean - want).abs() < 1e-4, "{e} MeV: {mean} vs {want}");
        }
    }

    /// The sampled ε histogram follows `klein_nishina_pdf_epsilon` bin by bin
    /// (1 MeV, 10 equal ε bins; each bin's count is binomial, held to 5σ).
    #[test]
    fn sampled_epsilon_follows_the_pdf() {
        let mut rng = rand::rngs::StdRng::seed_from_u64(11);
        let alpha = 1.0 / ELECTRON_REST_MEV;
        let eps0 = 1.0 / (1.0 + 2.0 * alpha);
        let nb = 10;
        let n = 400_000;
        let mut hist = vec![0usize; nb];
        for _ in 0..n {
            let eps = sample_klein_nishina_epsilon(alpha, &mut rng);
            let b = (((eps - eps0) / (1.0 - eps0)) * nb as f64) as usize;
            hist[b.min(nb - 1)] += 1;
        }
        // Midpoint-rule integral of the pdf per bin (fine sub-steps).
        let width = (1.0 - eps0) / nb as f64;
        let integ: Vec<f64> = (0..nb)
            .map(|b| {
                let m = 200;
                (0..m)
                    .map(|k| {
                        let e = eps0 + width * (b as f64 + (k as f64 + 0.5) / m as f64);
                        klein_nishina_pdf_epsilon(alpha, e)
                    })
                    .sum::<f64>()
            })
            .collect();
        let total: f64 = integ.iter().sum();
        for b in 0..nb {
            let p = integ[b] / total;
            let expect = p * n as f64;
            let sd = (n as f64 * p * (1.0 - p)).sqrt();
            let got = hist[b] as f64;
            assert!(
                (got - expect).abs() < 5.0 * sd,
                "bin {b}: {got} vs {expect:.0} ± {sd:.0}"
            );
        }
    }

    /// Against the tabulated Klein–Nishina mean recoil-energy fraction, and
    /// across the switch between the quadrature and the closed form.
    #[test]
    fn mean_transfer_fraction_is_klein_nishina() {
        for (e, want) in [
            (0.001, 0.00195),
            (0.01, 0.01876),
            (0.03, 0.05204),
            (0.1, 0.13800),
            (0.3, 0.26965),
            (1.0, 0.44004),
            (3.0, 0.57732),
            (10.0, 0.68356),
            (100.0, 0.79385),
        ] {
            let got = mean_transfer_fraction(e);
            assert!((got - want).abs() < 2.0e-4, "{e} MeV: {got} vs {want}");
        }
        let a = 0.2 * ELECTRON_REST_MEV;
        let (lo, hi) = (
            mean_transfer_fraction(a * (1.0 - 1.0e-9)),
            mean_transfer_fraction(a * (1.0 + 1.0e-9)),
        );
        assert!(
            (lo - hi).abs() < 1.0e-6,
            "discontinuous at α = 0.2: {lo} vs {hi}"
        );
    }
}
