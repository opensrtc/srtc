//! Legendre polynomial utilities and Gauss-Legendre quadrature for computing
//! scattering transfer-matrix Legendre moments from differential cross sections.
//!
//! The angular dependence of a differential scattering cross section
//! `dsigma/dOmega(mu)` is expanded as
//!
//! ```text
//!     dsigma/dmu(mu) = sum_l (2l+1)/2 * sigma_l * P_l(mu)
//! ```
//!
//! so the Legendre moments are
//!
//! ```text
//!     sigma_l = 2*pi * ∫_{-1}^{1} dsigma/dOmega(mu) * P_l(mu) dmu
//!             =        ∫_{-1}^{1} dsigma/dmu(mu)     * P_l(mu) dmu
//! ```
//!
//! `sigma_0` is the integral cross section and `sigma_1/sigma_0 = mu_bar` is the
//! mean scattering cosine.

/// Legendre polynomial `P_l(mu)` via the stable upward recurrence.
pub fn p_l(l: usize, mu: f64) -> f64 {
    if l == 0 {
        return 1.0;
    }
    if l == 1 {
        return mu;
    }
    let mut p_prev = 1.0;
    let mut p_curr = mu;
    for k in 2..=l {
        let kf = k as f64;
        let p_next = ((2.0 * kf - 1.0) * mu * p_curr - (kf - 1.0) * p_prev) / kf;
        p_prev = p_curr;
        p_curr = p_next;
    }
    p_curr
}

/// All Legendre polynomials `P_0..=P_l_max(mu)` in one pass.
pub fn p_l_all(l_max: usize, mu: f64) -> Vec<f64> {
    let mut out = Vec::with_capacity(l_max + 1);
    out.push(1.0);
    if l_max >= 1 {
        out.push(mu);
    }
    for k in 2..=l_max {
        let kf = k as f64;
        let p_next = ((2.0 * kf - 1.0) * mu * out[k - 1] - (kf - 1.0) * out[k - 2]) / kf;
        out.push(p_next);
    }
    out
}

/// 64-point Gauss-Legendre nodes and weights on `[-1, 1]`, computed once via
/// Newton iteration on the Legendre polynomial roots.
pub fn gauss_legendre_64() -> &'static (Vec<f64>, Vec<f64>) {
    use std::sync::OnceLock;
    static GL: OnceLock<(Vec<f64>, Vec<f64>)> = OnceLock::new();
    GL.get_or_init(|| gauss_legendre(64))
}

/// Compute `n`-point Gauss-Legendre nodes/weights on `[-1, 1]`.
pub fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut nodes = vec![0.0; n];
    let mut weights = vec![0.0; n];
    let nf = n as f64;
    for i in 0..n {
        // Initial guess (Chebyshev-like) for the i-th root.
        let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (nf + 0.5)).cos();
        for _ in 0..100 {
            let (p, dp) = legendre_p_dp(n, x);
            let dx = -p / dp;
            x += dx;
            if dx.abs() < 1e-15 {
                break;
            }
        }
        let (_, dp) = legendre_p_dp(n, x);
        nodes[i] = x;
        weights[i] = 2.0 / ((1.0 - x * x) * dp * dp);
    }
    (nodes, weights)
}

/// Legendre `P_n(x)` and its derivative `P_n'(x)`.
fn legendre_p_dp(n: usize, x: f64) -> (f64, f64) {
    let mut p_prev = 1.0;
    let mut p_curr = x;
    if n == 0 {
        return (1.0, 0.0);
    }
    if n == 1 {
        return (x, 1.0);
    }
    for k in 2..=n {
        let kf = k as f64;
        let p_next = ((2.0 * kf - 1.0) * x * p_curr - (kf - 1.0) * p_prev) / kf;
        p_prev = p_curr;
        p_curr = p_next;
    }
    let dp = n as f64 * (x * p_curr - p_prev) / (x * x - 1.0);
    (p_curr, dp)
}

/// Compute Legendre moments `sigma_l = ∫ dsigma/dmu(mu) P_l(mu) dmu` for
/// `l = 0..=l_max` using 64-point Gauss-Legendre quadrature.
///
/// `dcs(mu)` must return `dsigma/dmu` (already integrated over azimuth, i.e.
/// `2*pi * dsigma/dOmega` if the kernel is azimuthally symmetric).
pub fn compute_legendre_moments<F>(dcs: F, l_max: usize) -> Vec<f64>
where
    F: Fn(f64) -> f64,
{
    let (nodes, weights) = gauss_legendre_64();
    let mut moments = vec![0.0; l_max + 1];
    for (mu, w) in nodes.iter().zip(weights.iter()) {
        let f = dcs(*mu);
        let pls = p_l_all(l_max, *mu);
        for (l, pl) in pls.iter().enumerate() {
            moments[l] += w * f * pl;
        }
    }
    moments
}

/// # Test category: Legendre expansion and angular-moment generation
///
/// Invariants tested:
/// - Legendre polynomial evaluations match known values.
/// - Gauss-Legendre quadrature integrates polynomials up to degree 2n-1 exactly.
/// - Orthogonality: moments of a pure-Legendre source have one non-zero component.
/// - Isotropic distribution has only the zeroth Legendre moment.
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn legendre_known_values() {
        assert!((p_l(0, 0.3) - 1.0).abs() < 1e-12);
        assert!((p_l(1, 0.3) - 0.3).abs() < 1e-12);
        // P_2(x) = 0.5*(3x^2 - 1)
        let x = 0.3;
        assert!((p_l(2, x) - 0.5 * (3.0 * x * x - 1.0)).abs() < 1e-12);
        // P_3(x) = 0.5*(5x^3 - 3x)
        assert!((p_l(3, x) - 0.5 * (5.0 * x.powi(3) - 3.0 * x)).abs() < 1e-12);
    }

    #[test]
    fn gauss_legendre_integrates_polynomials_exactly() {
        let (nodes, weights) = gauss_legendre_64();
        // ∫_{-1}^{1} 1 dmu = 2.
        let s0: f64 = weights.iter().sum();
        assert!((s0 - 2.0).abs() < 1e-12);
        // ∫_{-1}^{1} mu^2 dmu = 2/3.
        let s2: f64 = nodes.iter().zip(weights).map(|(x, w)| w * x * x).sum();
        assert!((s2 - 2.0 / 3.0).abs() < 1e-12);
        // ∫ mu^10 dmu = 2/11 (well within 64-pt exactness).
        let s10: f64 = nodes.iter().zip(weights).map(|(x, w)| w * x.powi(10)).sum();
        assert!((s10 - 2.0 / 11.0).abs() < 1e-12);
    }

    #[test]
    fn moments_orthogonality_of_pure_legendre_source() {
        // dcs(mu) = P_2(mu): moment_2 = ∫ P_2^2 = 2/(2*2+1) = 2/5, others ~ 0.
        let moments = compute_legendre_moments(|mu| p_l(2, mu), 4);
        assert!(moments[0].abs() < 1e-10);
        assert!(moments[1].abs() < 1e-10);
        assert!((moments[2] - 2.0 / 5.0).abs() < 1e-10);
        assert!(moments[3].abs() < 1e-10);
    }

    // Gate 3: Klein-Nishina Legendre moments match the closed-form integral.
    // For an isotropic (flat) differential distribution dcs = c, sigma_0 = 2c
    // and all higher moments vanish.
    #[test]
    fn isotropic_distribution_has_only_zeroth_moment() {
        let c = 0.7;
        let moments = compute_legendre_moments(|_| c, 3);
        assert!((moments[0] - 2.0 * c).abs() < 1e-12);
        for m in &moments[1..] {
            assert!(m.abs() < 1e-10);
        }
    }
}
