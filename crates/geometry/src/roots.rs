//! Real-root solvers for the low-degree polynomials produced by ray/surface
//! intersection. All solvers return only the real roots and never panic.

use smallvec::SmallVec;

use crate::EPSILON;

/// Real roots of `a*x^2 + b*x + c = 0`.
pub fn solve_quadratic(a: f64, b: f64, c: f64) -> SmallVec<[f64; 4]> {
    let mut out = SmallVec::new();
    if a.abs() < EPSILON {
        // Linear: b*x + c = 0.
        if b.abs() >= EPSILON {
            out.push(-c / b);
        }
        return out;
    }
    let disc = b * b - 4.0 * a * c;
    // `disc` has units [length]² while EPSILON has units [length]; use EPSILON²
    // so the tangent/no-intersection thresholds are dimensionally consistent.
    let eps2 = EPSILON * EPSILON;
    if disc < -eps2 {
        return out;
    }
    if disc <= eps2 {
        // Tangent / double root: return a single value.
        out.push(-b / (2.0 * a));
        return out;
    }
    let s = disc.sqrt();
    // Numerically stable quadratic formula.
    let q = -0.5 * (b + b.signum() * s);
    let r1 = q / a;
    out.push(r1);
    if q.abs() > EPSILON {
        out.push(c / q);
    }
    out
}

/// Real roots of `a*x^3 + b*x^2 + c*x + d = 0` (closed form: Cardano for one
/// real root, the trigonometric form for three). Used only to find the
/// quartic's critical points, so the absolute `EPSILON` cuts on the
/// discriminant (not scaled to the coefficients) only decide how a near-double
/// root is reported.
pub fn solve_cubic(a: f64, b: f64, c: f64, d: f64) -> SmallVec<[f64; 4]> {
    if a.abs() < EPSILON {
        return solve_quadratic(b, c, d);
    }
    let p = b / a;
    let q = c / a;
    let r = d / a;

    // Depressed cubic t^3 + Q t + R = 0 with x = t - p/3.
    let shift = p / 3.0;
    let big_q = q - p * p / 3.0;
    let big_r = 2.0 * p * p * p / 27.0 - p * q / 3.0 + r;

    let mut out: SmallVec<[f64; 4]> = SmallVec::new();
    let disc = (big_r / 2.0).powi(2) + (big_q / 3.0).powi(3);

    if disc > EPSILON {
        // One real root.
        let sqrt_disc = disc.sqrt();
        let u = cbrt(-big_r / 2.0 + sqrt_disc);
        let v = cbrt(-big_r / 2.0 - sqrt_disc);
        out.push(u + v - shift);
    } else if disc < -EPSILON {
        // Three distinct real roots (trigonometric form).
        let m = 2.0 * (-big_q / 3.0).sqrt();
        let theta = ((3.0 * big_r) / (big_q * m)).clamp(-1.0, 1.0).acos();
        for k in 0..3 {
            let t = m * (theta / 3.0 - 2.0 * std::f64::consts::PI * k as f64 / 3.0).cos();
            out.push(t - shift);
        }
    } else {
        // Repeated roots.
        if big_q.abs() < EPSILON {
            out.push(-shift);
        } else {
            let u = cbrt(-big_r / 2.0);
            out.push(2.0 * u - shift);
            out.push(-u - shift);
        }
    }
    out
}

fn cbrt(x: f64) -> f64 {
    x.cbrt()
}

/// Real roots of `a*x^4 + b*x^3 + c*x^2 + d*x + e = 0`.
///
/// Uses the critical points of the derivative (a cubic) to isolate sign-change
/// intervals, then bisection. Robust and panic-free; precision is more than
/// adequate for geometry tolerances.
///
/// A double root (a ray tangent to a torus) has no sign change, so it is
/// reported only when |f| at a bracket end is below 1e-12 in absolute terms;
/// otherwise it is missed. That is harmless for tracking — a tangent touch
/// does not change the sense — and the caller re-checks every root against
/// the implicit function anyway. Roots closer than 1e-7 are merged.
pub fn solve_quartic(a: f64, b: f64, c: f64, d: f64, e: f64) -> SmallVec<[f64; 4]> {
    if a.abs() < EPSILON {
        return solve_cubic(b, c, d, e);
    }

    let f = |x: f64| (((a * x + b) * x + c) * x + d) * x + e;

    // Cauchy bound on the magnitude of any real root.
    let bound = 1.0
        + [b, c, d, e]
            .iter()
            .map(|v| (v / a).abs())
            .fold(0.0_f64, f64::max);

    // Critical points: roots of the derivative 4a x^3 + 3b x^2 + 2c x + d.
    let mut crit = solve_cubic(4.0 * a, 3.0 * b, 2.0 * c, d);
    crit.retain(|x| x.is_finite() && x.abs() <= bound);
    let mut nodes: SmallVec<[f64; 8]> = SmallVec::new();
    nodes.push(-bound);
    for &x in &crit {
        nodes.push(x);
    }
    nodes.push(bound);
    nodes.sort_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));

    let mut out: SmallVec<[f64; 4]> = SmallVec::new();
    let push_unique = |roots: &mut SmallVec<[f64; 4]>, x: f64| {
        if roots.iter().all(|&r| (r - x).abs() > 1e-7) {
            roots.push(x);
        }
    };

    for w in nodes.windows(2) {
        let (mut lo, mut hi) = (w[0], w[1]);
        if (hi - lo).abs() < EPSILON {
            continue;
        }
        let (mut flo, fhi) = (f(lo), f(hi));
        if flo.abs() < 1e-12 {
            push_unique(&mut out, lo);
        }
        if fhi.abs() < 1e-12 {
            push_unique(&mut out, hi);
        }
        if flo * fhi < 0.0 {
            // Bisection within the bracket.
            for _ in 0..100 {
                let mid = 0.5 * (lo + hi);
                let fmid = f(mid);
                if fmid.abs() < 1e-14 || (hi - lo).abs() < 1e-13 {
                    push_unique(&mut out, mid);
                    break;
                }
                if flo * fmid < 0.0 {
                    hi = mid;
                } else {
                    lo = mid;
                    flo = fmid;
                }
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sorted(mut v: SmallVec<[f64; 4]>) -> Vec<f64> {
        v.sort_by(|a, b| a.partial_cmp(b).unwrap());
        v.into_iter().collect()
    }

    #[test]
    fn quadratic_two_roots() {
        let r = sorted(solve_quadratic(1.0, -3.0, 2.0)); // (x-1)(x-2)
        assert!((r[0] - 1.0).abs() < 1e-9);
        assert!((r[1] - 2.0).abs() < 1e-9);
    }

    #[test]
    fn quadratic_tangent_single_root() {
        let r = solve_quadratic(1.0, -2.0, 1.0); // (x-1)^2
        assert_eq!(r.len(), 1);
        assert!((r[0] - 1.0).abs() < 1e-6);
    }

    #[test]
    fn cubic_three_real_roots() {
        // (x+1)(x)(x-1) = x^3 - x
        let r = sorted(solve_cubic(1.0, 0.0, -1.0, 0.0));
        assert!((r[0] + 1.0).abs() < 1e-7);
        assert!(r[1].abs() < 1e-7);
        assert!((r[2] - 1.0).abs() < 1e-7);
    }

    #[test]
    fn cubic_one_real_root() {
        // x^3 + x + 1 has a single real root near -0.6823
        let r = solve_cubic(1.0, 0.0, 1.0, 1.0);
        assert_eq!(r.len(), 1);
        assert!((r[0] + 0.6823278).abs() < 1e-5);
    }

    #[test]
    fn quartic_four_real_roots() {
        // (x+2)(x+1)(x-1)(x-2) = x^4 -5x^2 +4
        let r = sorted(solve_quartic(1.0, 0.0, -5.0, 0.0, 4.0));
        let expected = [-2.0, -1.0, 1.0, 2.0];
        assert_eq!(r.len(), 4);
        for (a, b) in r.iter().zip(expected) {
            assert!((a - b).abs() < 1e-6, "root {a} vs {b}");
        }
    }

    #[test]
    fn quartic_two_real_roots() {
        // (x^2+1)(x-3)(x+3) = x^4 -8x^2 -9
        let r = sorted(solve_quartic(1.0, 0.0, -8.0, 0.0, -9.0));
        assert_eq!(r.len(), 2);
        assert!((r[0] + 3.0).abs() < 1e-6);
        assert!((r[1] - 3.0).abs() < 1e-6);
    }
}
