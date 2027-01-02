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

/// A curve for [`interpolate_logx_linear_y_sorted`] with the logarithm of every
/// abscissa stored beside it, `[x, ln x, y]`. The same answer to the last bit
/// for one logarithm a lookup instead of three, and none where the caller has
/// `ln x` already.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct LogCurve {
    nodes: Vec<[f64; 3]>,
}

impl LogCurve {
    /// `points` sorted by `x`.
    pub fn new(points: &[(f64, f64)]) -> Self {
        Self {
            nodes: points.iter().map(|&(x, y)| [x, x.ln(), y]).collect(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }

    pub fn first_x(&self) -> Option<f64> {
        self.nodes.first().map(|n| n[0])
    }

    pub fn last_x(&self) -> Option<f64> {
        self.nodes.last().map(|n| n[0])
    }

    #[inline]
    pub fn at(&self, x: f64) -> Option<f64> {
        interpolate_nodes(&self.nodes, x, || x.ln(), |n| n[2])
    }

    /// [`Self::at`] for a caller that looks the same `x` up in many curves.
    #[inline]
    pub fn at_ln(&self, x: f64, ln_x: f64) -> Option<f64> {
        interpolate_nodes(&self.nodes, x, || ln_x, |n| n[2])
    }
}

/// [`interpolate_logx_linear_y_sorted`] on rows that start `[x, ln x, ..]`, for
/// the column (or columns) that `y` reads.
#[inline]
pub(crate) fn interpolate_nodes<const N: usize, Y>(
    nodes: &[[f64; N]],
    x: f64,
    ln_x: impl FnOnce() -> f64,
    y: impl Fn(&[f64; N]) -> Y,
) -> Option<Y>
where
    Y: Lerp,
{
    let (first, last) = (nodes.first()?, nodes.last()?);
    if x <= 0.0 {
        return None;
    }
    if x <= first[0] {
        return Some(y(first));
    }
    if x >= last[0] {
        return Some(y(last));
    }
    // See `interpolate_logx_linear_y_sorted` for the window and the zero node.
    let start = nodes.partition_point(|n| n[0] < x).saturating_sub(1);
    let pair = nodes[start..]
        .windows(2)
        .find(|w| w[0][0] <= x && x <= w[1][0] && w[0][0] > 0.0)?;
    let t = (ln_x() - pair[0][1]) / (pair[1][1] - pair[0][1]);
    Some(Y::lerp(y(&pair[0]), y(&pair[1]), t))
}

pub(crate) trait Lerp {
    fn lerp(a: Self, b: Self, t: f64) -> Self;
}

impl Lerp for f64 {
    #[inline]
    fn lerp(a: f64, b: f64, t: f64) -> f64 {
        a + t * (b - a)
    }
}

impl<const M: usize> Lerp for [f64; M] {
    #[inline]
    fn lerp(a: Self, b: Self, t: f64) -> Self {
        std::array::from_fn(|i| f64::lerp(a[i], b[i], t))
    }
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
        let curve = LogCurve::new(&points);
        let mut x = 1.0e-4;
        while x < 1.0e3 {
            let (a, b) = (
                interpolate_logx_linear_y_sorted(&points, x),
                full_scan(&points, x),
            );
            assert_eq!(a.map(f64::to_bits), b.map(f64::to_bits), "x = {x}");
            let c = curve.at(x);
            assert_eq!(
                c.map(f64::to_bits),
                b.map(f64::to_bits),
                "stored ln, x = {x}"
            );
            x *= 1.0371;
        }
        for &(x, _) in &points {
            let (a, b) = (
                interpolate_logx_linear_y_sorted(&points, x),
                full_scan(&points, x),
            );
            assert_eq!(a.map(f64::to_bits), b.map(f64::to_bits), "node {x}");
            let c = curve.at_ln(x, x.ln());
            assert_eq!(
                c.map(f64::to_bits),
                b.map(f64::to_bits),
                "stored ln, node {x}"
            );
        }
    }
}
