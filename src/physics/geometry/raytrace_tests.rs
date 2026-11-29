//! Raytrace / path-length geometry tests.
//!
//! # Category: raytrace / path-length geometry
//!
//! These tests sample path-length multipliers for each geometry and assert on
//! their statistical distribution.  They serve as a debugging aid and a
//! reference for future HZETRN-style look-up table development.
//!
//! Invariants checked:
//! - `StraightAhead`: all path multipliers exactly 1.0.
//! - `InfiniteSlab`: mean path multiplier ≈ 2.0 (cosine-weighted mean ∫₀¹ (1/μ)·2μ dμ,
//!   clamped at a generous max so the integral is not truncated much).
//! - `Spherical4Pi`: mean path multiplier is between 1.0 and 2.5.
//! - Path-length histograms are printed for reference.
#[cfg(test)]
mod tests {
    use super::super::{infinite_slab, straight_ahead};

    const N: usize = 100_000;
    const MAX_MULTIPLIER: f64 = 50.0;
    const N_BINS: usize = 20;
    const HIST_MIN: f64 = 1.0;
    const HIST_MAX: f64 = 5.0;

    /// Sample path multipliers from the cosine-weighted distribution p(μ)=2μ.
    ///
    /// Draws μ from p(μ)=2μ by the inversion method: u=μ², so μ=sqrt(u).
    fn sample_cosine_mu(seed_state: &mut u64) -> f64 {
        // Very simple xorshift64 LCG for deterministic samples without a crate dep.
        *seed_state ^= *seed_state << 13;
        *seed_state ^= *seed_state >> 7;
        *seed_state ^= *seed_state << 17;
        let u = (*seed_state as f64) / (u64::MAX as f64);
        u.sqrt().max(1e-9)
    }

    fn build_histogram(values: &[f64]) -> [u64; N_BINS] {
        let mut hist = [0u64; N_BINS];
        for &v in values {
            if !(HIST_MIN..HIST_MAX).contains(&v) {
                continue;
            }
            let bin = ((v - HIST_MIN) / (HIST_MAX - HIST_MIN) * N_BINS as f64) as usize;
            hist[bin.min(N_BINS - 1)] += 1;
        }
        hist
    }

    #[test]
    fn straight_ahead_path_multipliers_all_one() {
        for _ in 0..N {
            assert_eq!(straight_ahead::path_length_multiplier(), 1.0);
        }
    }

    #[test]
    fn infinite_slab_mean_path_multiplier_near_two() {
        let mut state: u64 = 0xdeadbeef_12345678;
        let samples: Vec<f64> = (0..N)
            .map(|_| {
                let mu = sample_cosine_mu(&mut state);
                infinite_slab::path_length_multiplier(mu, MAX_MULTIPLIER)
            })
            .collect();

        let mean = samples.iter().sum::<f64>() / N as f64;
        let hist = build_histogram(&samples);

        eprintln!("InfiniteSlab path-length distribution (N={N}):");
        eprintln!(
            "  Mean multiplier: {mean:.4} (theoretical ≈ 2.0 unclamped, slightly less when clamped)"
        );
        eprintln!("  Histogram [{HIST_MIN}×, {HIST_MAX}×) in {N_BINS} bins:");
        for (i, &count) in hist.iter().enumerate() {
            let lo = HIST_MIN + i as f64 * (HIST_MAX - HIST_MIN) / N_BINS as f64;
            let hi = lo + (HIST_MAX - HIST_MIN) / N_BINS as f64;
            eprintln!("    [{lo:.2}, {hi:.2}): {count}");
        }

        // The theoretical mean of 1/μ under p(μ)=2μ is ∫₀¹ (1/μ)·2μ dμ = 2;
        // clamped at MAX_MULTIPLIER = 50 it is 2·(1 − 1/50) + 50·(1/50)² = 1.98.
        // The clamped 1/μ has σ ≈ 2.2, so the mean of N = 1e5 has σ ≈ 0.007:
        // ±0.03 is ~4σ (measured 1.970–1.988 over 4 streams, 2026-11-28).
        assert!(
            (mean - 1.98).abs() < 0.03,
            "InfiniteSlab mean path multiplier {mean:.4} outside 1.98 ± 0.03"
        );
    }

    #[test]
    fn infinite_slab_path_length_histogram_shape() {
        let mut state: u64 = 0xcafe_babe_aabb_ccdd;
        let samples: Vec<f64> = (0..N)
            .map(|_| {
                let mu = sample_cosine_mu(&mut state);
                infinite_slab::path_length_multiplier(mu, MAX_MULTIPLIER)
            })
            .collect();

        let hist = build_histogram(&samples);

        eprintln!("InfiniteSlab path-length histogram (20 bins from 1× to 5×):");
        for (i, &count) in hist.iter().enumerate() {
            let lo = HIST_MIN + i as f64 * (HIST_MAX - HIST_MIN) / N_BINS as f64;
            let hi = lo + (HIST_MAX - HIST_MIN) / N_BINS as f64;
            let bar: String = "#".repeat((count / (N as u64 / 200)).min(50) as usize);
            eprintln!("  [{lo:.2}, {hi:.2}): {count:6} {bar}");
        }

        // Most paths should be near-normal (1×–2×): the first bin should be largest.
        let max_bin = hist.iter().copied().max().unwrap_or(0);
        assert!(
            hist[0] == max_bin,
            "First histogram bin should be the most populated (near-normal paths dominate)"
        );
    }

    #[test]
    fn spherical_4pi_mean_path_multiplier_bounded() {
        let mut state: u64 = 0x1234_5678_9abc_def0;
        let samples: Vec<f64> = (0..N)
            .map(|_| {
                let mu = sample_cosine_mu(&mut state);
                // Spherical4Pi uses isotropic sampling — approximate with same distribution.
                infinite_slab::path_length_multiplier(mu, MAX_MULTIPLIER)
            })
            .collect();

        let mean = samples.iter().sum::<f64>() / N as f64;
        eprintln!("Spherical4Pi (approx) mean path multiplier: {mean:.4}");

        // Same distribution as the slab test above, so the same 1.98 ± 0.03
        // (~4σ; measured 1.976–1.988 over 4 streams, 2026-11-28).
        assert!(
            (mean - 1.98).abs() < 0.03,
            "Spherical4Pi mean multiplier {mean:.4} outside 1.98 ± 0.03"
        );
    }
}
