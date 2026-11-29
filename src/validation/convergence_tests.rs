//! # Test category: quadrature and angular-average sanity checks
//!
//! Pure-math checks on the 8-point Gauss–Legendre rule (`GL8_NODES` /
//! `GL8_WEIGHTS` in `physics::geometry::common`) that the cosine-averaged
//! slab transmission is built on:
//!
//! 1. **GL8 quadrature accuracy** — integrates polynomials up to degree 15
//!    exactly on [0, 1].
//! 2. **Cosine-average sum rule** — the cosine-weighted density integrates to
//!    one, ∫₀¹ 2μ dμ = 1, so a transparent shield averages to T = 1.
//! 3. **Linear transmission** — T(μ) = μ averages to 2/3.
//!
//! All are data-free and always run.
#[cfg(test)]
mod tests {
    use crate::physics::geometry::common::{GL8_NODES, GL8_WEIGHTS};

    // -----------------------------------------------------------------------
    // Pure-math convergence properties (always run)
    // -----------------------------------------------------------------------

    /// GL8 integrates polynomials of degree ≤ 15 exactly on [0, 1].
    ///
    /// The 8-point GL rule is exact for degree ≤ 2·8−1 = 15 polynomials.
    /// We test ∫₀¹ xⁿ dx = 1/(n+1) for n = 0 … 15.
    #[test]
    fn gl8_integrates_polynomials_exactly_on_unit_interval() {
        for n in 0usize..=15 {
            let integral: f64 = GL8_NODES
                .iter()
                .zip(GL8_WEIGHTS.iter())
                .map(|(&x, &w)| w * x.powi(n as i32))
                .sum();
            let exact = 1.0 / (n as f64 + 1.0);
            let rel_err = (integral - exact).abs() / exact;
            assert!(
                rel_err < 1e-12,
                "GL8 error for ∫x^{n} dx: got {integral:.15}, expected {exact:.15} (rel err {rel_err:.2e})"
            );
        }
    }

    /// The cosine-weighted solid-angle density 2μ integrates to 1 over [0, 1].
    ///
    /// This is the normalisation condition: the total probability that a
    /// randomly chosen particle has cosθ ∈ [0, 1] must equal 1.
    #[test]
    fn cosine_weighted_density_integrates_to_one() {
        let integral: f64 = GL8_NODES
            .iter()
            .zip(GL8_WEIGHTS.iter())
            .map(|(&mu, &w)| w * 2.0 * mu)
            .sum();
        assert!(
            (integral - 1.0).abs() < 1e-12,
            "∫₀¹ 2μ dμ should equal 1, got {integral}"
        );
    }

    /// For a transparent shield (T = 1 for all angles), the cosine-averaged
    /// transmission must also equal 1.
    #[test]
    fn cosine_average_of_unit_transmission_is_one() {
        let t_avg: f64 = GL8_NODES
            .iter()
            .zip(GL8_WEIGHTS.iter())
            .map(|(&mu, &w)| w * 1.0 * 2.0 * mu)
            .sum();
        assert!(
            (t_avg - 1.0).abs() < 1e-12,
            "T_avg for transparent shield should be 1.0, got {t_avg}"
        );
    }

    /// For an opaque shield (T = 0 for all oblique angles, T = 1 only at μ = 1),
    /// the cosine-averaged transmission tends toward 0 as obliquity increases.
    /// A transmission that drops linearly from 1 at μ=1 to 0 at μ=0 gives
    /// T(μ) = μ, so T_avg = ∫₀¹ μ · 2μ dμ = 2/3.
    #[test]
    fn cosine_average_of_linear_transmission_is_two_thirds() {
        // T(ρx/μ) = μ (linear in μ), simulating heavier penalty for oblique paths
        let t_avg: f64 = GL8_NODES
            .iter()
            .zip(GL8_WEIGHTS.iter())
            .map(|(&mu, &w)| w * mu * 2.0 * mu)
            .sum();
        let exact = 2.0 / 3.0;
        assert!(
            (t_avg - exact).abs() < 1e-12,
            "T_avg for T(μ)=μ should be 2/3, got {t_avg} (exact {exact})"
        );
    }
}
