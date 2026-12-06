//! Bremsstrahlung photon emission angle about the emitting electron.
//!
//! The multigroup e→γ block carries no usable angular moment (sampled, it is
//! isotropic: ⟨μ⟩ ≈ −0.01), and the tracker used to emit every bremsstrahlung
//! photon exactly ALONG its electron. Both are wrong at the energies a trapped-
//! electron environment is made of: a 100 keV electron radiates over tens of
//! degrees. In a shell geometry the electrons near the outer surface are
//! heading inward, so collinear emission beamed their photons at the detector:
//! the photon-carried dose behind 20 mm of polyethylene read 1.73× Geant4's
//! photon kerma, 1.31 / 1.19 / 1.26 behind Al 8 / Fe 10 / W 5 mm (issue #23).
//!
//! The polar angle is Geant4's default generator, G4ModifiedTsai: `u` from
//! `−ln(r₁r₂)/a` with `a = 1.6` (probability 0.25) or `1.6/3`, rejected above
//! `uMax = 2·E_total/mₑc²`, and `cos θ = 1 − 2u²/uMax²`. It depends on the
//! electron's energy only. `SRTC_BREMS_ANGLE=collinear` restores the old
//! along-the-electron emission (A/B diagnostic).

use rand::Rng;

const ELECTRON_MASS_MEV: f64 = 0.510_998_95;

/// Whether bremsstrahlung is emitted at the Tsai angle (default) rather than
/// collinear (`SRTC_BREMS_ANGLE=collinear`). Read once.
pub fn tsai_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("SRTC_BREMS_ANGLE").as_deref() != Ok("collinear"))
}

/// Sample `cos θ` between a bremsstrahlung photon and the electron of kinetic
/// energy `e_kin_mev` that emits it (G4ModifiedTsai).
pub fn sample_cos_theta(e_kin_mev: f64, rng: &mut impl Rng) -> f64 {
    let u_max = 2.0 * (e_kin_mev.max(0.0) + ELECTRON_MASS_MEV) / ELECTRON_MASS_MEV;
    let u = loop {
        let a = if rng.gen::<f64>() < 0.25 {
            1.6
        } else {
            1.6 / 3.0
        };
        let r = rng.gen::<f64>().max(f64::MIN_POSITIVE) * rng.gen::<f64>().max(f64::MIN_POSITIVE);
        let u = -r.ln() / a;
        if u <= u_max {
            break u;
        }
    };
    (1.0 - 2.0 * u * u / (u_max * u_max)).clamp(-1.0, 1.0)
}

/// Emission `cos θ` for the tracker: Tsai, or 1 (collinear) when disabled.
pub fn emission_cos_theta(e_kin_mev: f64, rng: &mut impl Rng) -> f64 {
    if tsai_on() {
        sample_cos_theta(e_kin_mev, rng)
    } else {
        1.0
    }
}

/// μ-bin transfer of emission about an electron of kinetic energy `e_mev`:
/// `t[i·n + j]` is the fraction of photons from an electron whose direction
/// cosine (to any fixed axis) lies in equal bin `i` of [−1, 1] that leave in
/// bin `j`. Sampled (`per_bin` per row, deterministic in `seed`); rows sum to 1.
pub fn mu_bin_transfer(e_mev: f64, n: usize, per_bin: usize, seed: u64) -> Vec<f64> {
    use rand::SeedableRng;
    let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(seed);
    let mut t = vec![0.0; n * n];
    let w = 1.0 / per_bin as f64;
    for i in 0..n {
        for _ in 0..per_bin {
            let mu_e = -1.0 + 2.0 * (i as f64 + rng.gen::<f64>()) / n as f64;
            let cos_t = sample_cos_theta(e_mev, &mut rng);
            let sin_t = (1.0 - cos_t * cos_t).max(0.0).sqrt();
            let phi = std::f64::consts::TAU * rng.gen::<f64>();
            let mu_g = (mu_e * cos_t + (1.0 - mu_e * mu_e).max(0.0).sqrt() * sin_t * phi.cos())
                .clamp(-1.0, 1.0);
            let j = (((mu_g + 1.0) * 0.5 * n as f64) as usize).min(n - 1);
            t[i * n + j] += w;
        }
    }
    t
}

/// `(⟨P₁(cos θ)⟩, ⟨P₂(cos θ)⟩)` of the Tsai emission angle at kinetic energy
/// `e_mev` — the factors an axially symmetric emission kernel multiplies a
/// spherical-harmonic expansion of the electron flux by, order by order
/// (Funk–Hecke). Deterministic sample of `n`.
pub fn legendre_moments(e_mev: f64, n: usize, seed: u64) -> (f64, f64) {
    use rand::SeedableRng;
    let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(seed);
    let (mut p1, mut p2) = (0.0, 0.0);
    for _ in 0..n {
        let c = sample_cos_theta(e_mev, &mut rng);
        p1 += c;
        p2 += 0.5 * (3.0 * c * c - 1.0);
    }
    (p1 / n as f64, p2 / n as f64)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::SeedableRng;

    /// The Tsai angle narrows as the electron gets harder: mean θ falls roughly
    /// as mₑc²/E_total. Pins the sampler against the formula's known scale.
    #[test]
    fn tsai_angle_narrows_with_energy() {
        let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(7);
        let mean_theta = |e: f64, rng: &mut rand_chacha::ChaCha8Rng| {
            let n = 200_000;
            (0..n).map(|_| sample_cos_theta(e, rng).acos()).sum::<f64>() / n as f64
        };
        let t01 = mean_theta(0.1, &mut rng);
        let t1 = mean_theta(1.0, &mut rng);
        let t10 = mean_theta(10.0, &mut rng);
        assert!(t01 > t1 && t1 > t10, "{t01} {t1} {t10}");
        // Small-angle regime: θ ≈ u·mₑc²/E_total with ⟨u⟩ = 0.25·(2/1.6) + 0.75·(2·3/1.6).
        let u_mean = 0.25 * 2.0 / 1.6 + 0.75 * 2.0 * 3.0 / 1.6;
        let expect = u_mean * ELECTRON_MASS_MEV / (10.0 + ELECTRON_MASS_MEV);
        assert!(
            (t10 / expect - 1.0).abs() < 0.05,
            "10 MeV ⟨θ⟩ {t10} vs {expect}"
        );
    }

    #[test]
    fn mu_transfer_rows_sum_to_one() {
        let t = mu_bin_transfer(0.3, 10, 2_000, 1);
        for i in 0..10 {
            let s: f64 = t[i * 10..(i + 1) * 10].iter().sum();
            assert!((s - 1.0).abs() < 1e-9, "row {i} sums to {s}");
        }
    }
}
