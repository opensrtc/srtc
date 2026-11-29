//! Lin-y / log-x interpolation of tabulated curves (stopping powers,
//! cross sections, transport cross sections).

/// [`interpolate_logx_linear_y_sorted`] on an unsorted copy of `points`.
pub fn interpolate_logx_linear_y(points: &[(f64, f64)], x: f64) -> Option<f64> {
    let mut sorted = points.to_vec();
    sorted.sort_by(|a, b| a.0.total_cmp(&b.0));
    interpolate_logx_linear_y_sorted(&sorted, x)
}

/// Interpolate `y` linearly in `ln x` on `points` sorted by `x`.
///
/// **Clamps outside the table:** below the first abscissa it returns the first
/// `y`, above the last the last `y` (constant extrapolation, not `None`).
/// Callers that must not extrapolate — reaction channels above their top
/// energy — check the range themselves. `None` only for an empty table or
/// `x ≤ 0`.
pub fn interpolate_logx_linear_y_sorted(points: &[(f64, f64)], x: f64) -> Option<f64> {
    if points.is_empty() || x <= 0.0 {
        return None;
    }
    if x <= points[0].0 {
        return Some(points[0].1);
    }
    if x >= points[points.len() - 1].0 {
        return Some(points[points.len() - 1].1);
    }
    // `points` is sorted, so the first window that can contain `x` is the one
    // ending at the first abscissa ≥ x; no earlier window's upper end reaches
    // it. Starting the scan there instead of at 0 selects the same window the
    // full scan did (this runs per CSD step in both engines).
    let start = points.partition_point(|p| p.0 < x).saturating_sub(1);
    for pair in points[start..].windows(2) {
        let (x0, y0) = pair[0];
        let (x1, y1) = pair[1];
        if x0 <= x && x <= x1 {
            // Skip windows where x0=0 (log(0)=-∞ gives NaN).  This naturally
            // handles ENDF threshold step-up encodings like (0 MeV, 0)→(20
            // MeV, σ): the loop continues to the next window (20 MeV, σ)→(22
            // MeV, σ') which interpolates correctly at and above the threshold.
            if x0 <= 0.0 {
                continue;
            }
            let t = (x.ln() - x0.ln()) / (x1.ln() - x0.ln());
            return Some(y0 + t * (y1 - y0));
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interpolates_between_log_energy_points() {
        let points = [(1.0, 10.0), (100.0, 30.0)];
        let y = interpolate_logx_linear_y(&points, 10.0).unwrap();
        assert!((y - 20.0).abs() < 1e-12);
    }

    /// The bracket search must pick the window the full scan picked — to the
    /// bit, including on a node, at a repeated abscissa and past a zero node.
    #[test]
    fn bracket_search_matches_the_full_scan() {
        fn full_scan(points: &[(f64, f64)], x: f64) -> Option<f64> {
            if points.is_empty() || x <= 0.0 {
                return None;
            }
            if x <= points[0].0 {
                return Some(points[0].1);
            }
            if x >= points[points.len() - 1].0 {
                return Some(points[points.len() - 1].1);
            }
            for pair in points.windows(2) {
                let ((x0, y0), (x1, y1)) = (pair[0], pair[1]);
                if x0 <= x && x <= x1 {
                    if x0 <= 0.0 {
                        continue;
                    }
                    let t = (x.ln() - x0.ln()) / (x1.ln() - x0.ln());
                    return Some(y0 + t * (y1 - y0));
                }
            }
            None
        }
        let points = [
            (0.0, 0.0),
            (0.01, 3.0),
            (0.1, 7.0),
            (0.1, 9.0),
            (1.0, 2.0),
            (20.0, 5.0),
            (20.0, 6.0),
            (300.0, 1.0),
        ];
        let mut x = 1.0e-4;
        while x < 1.0e3 {
            let (a, b) = (
                interpolate_logx_linear_y_sorted(&points, x),
                full_scan(&points, x),
            );
            assert_eq!(a.map(f64::to_bits), b.map(f64::to_bits), "x = {x}");
            x *= 1.0371;
        }
        for &(x, _) in &points {
            let (a, b) = (
                interpolate_logx_linear_y_sorted(&points, x),
                full_scan(&points, x),
            );
            assert_eq!(a.map(f64::to_bits), b.map(f64::to_bits), "node {x}");
        }
    }
}
