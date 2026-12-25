//! History-batched Monte Carlo variance (mean ± SEM from per-history totals).

/// Accumulator for one tally vector: Σ x_h and Σ x_h² over histories.
#[derive(Debug, Clone, Default)]
pub struct HistoryBatchStats {
    pub n_histories: u64,
    pub sum: Vec<f64>,
    pub sum_sq: Vec<f64>,
    /// Σ over histories of (the history's total over all bins)². The per-bin
    /// `sum_sq` cannot give the variance of a bin-integrated quantity such as
    /// dose — it drops the covariance between bins within one history.
    pub total_sum_sq: f64,
}

impl HistoryBatchStats {
    pub fn new(n_bins: usize) -> Self {
        Self {
            n_histories: 0,
            sum: vec![0.0; n_bins],
            sum_sq: vec![0.0; n_bins],
            total_sum_sq: 0.0,
        }
    }

    pub fn reset(&mut self, n_bins: usize) {
        self.n_histories = 0;
        self.sum = vec![0.0; n_bins];
        self.sum_sq = vec![0.0; n_bins];
        self.total_sum_sq = 0.0;
    }

    /// Record one history contribution `delta` (per-bin vector for this history).
    pub fn record_history(&mut self, delta: &[f64]) {
        debug_assert_eq!(delta.len(), self.sum.len());
        self.n_histories += 1;
        let mut total = 0.0;
        for ((s, q), &d) in self.sum.iter_mut().zip(self.sum_sq.iter_mut()).zip(delta) {
            *s += d;
            *q += d * d;
            total += d;
        }
        self.total_sum_sq += total * total;
    }

    /// Record one history's contribution as the elementwise difference
    /// `current - snapshot`, folding it in place instead of materializing a
    /// delta `Vec` (this runs once per history per detector — the temporary
    /// was measurable allocator churn at production group counts). Returns
    /// the summed delta.
    pub fn record_history_delta(&mut self, current: &[f64], snapshot: &[f64]) -> f64 {
        debug_assert_eq!(current.len(), self.sum.len());
        debug_assert_eq!(snapshot.len(), self.sum.len());
        self.n_histories += 1;
        let mut total = 0.0;
        for i in 0..current.len() {
            let d = current[i] - snapshot[i];
            self.sum[i] += d;
            self.sum_sq[i] += d * d;
            total += d;
        }
        self.total_sum_sq += total * total;
        total
    }

    /// Standard error of the mean of the bin-integrated total (`None` before
    /// any history). One history scores in many bins as it slows down, so
    /// adding the bins' own errors in quadrature understates this (issue #119).
    pub fn total_sem(&self) -> Option<f64> {
        if self.n_histories == 0 {
            return None;
        }
        let n = self.n_histories as f64;
        let mean = self.sum.iter().sum::<f64>() / n;
        Some(((self.total_sum_sq / n - mean * mean).max(0.0) / n).sqrt())
    }

    pub fn merge(&mut self, other: &Self) {
        debug_assert_eq!(self.sum.len(), other.sum.len());
        self.n_histories += other.n_histories;
        for (s, o) in self.sum.iter_mut().zip(&other.sum) {
            *s += o;
        }
        for (q, o) in self.sum_sq.iter_mut().zip(&other.sum_sq) {
            *q += o;
        }
        self.total_sum_sq += other.total_sum_sq;
    }
}

/// Mean and standard error of the mean (1σ/√N) per bin from history batches.
pub fn mean_and_sem(sum: &[f64], sum_sq: &[f64], n_histories: u64) -> (Vec<f64>, Vec<f64>) {
    if n_histories == 0 {
        let z = vec![0.0; sum.len()];
        return (z.clone(), z);
    }
    let nf = n_histories as f64;
    let mut mean = Vec::with_capacity(sum.len());
    let mut sem = Vec::with_capacity(sum.len());
    for (s, q) in sum.iter().zip(sum_sq.iter()) {
        let m = s / nf;
        let var = (q / nf - m * m).max(0.0);
        mean.push(m);
        sem.push((var / nf).sqrt());
    }
    (mean, sem)
}

/// Quadrature sum of bin SEMs: right only when no history scores in two bins.
/// For a detector total use [`HistoryBatchStats::total_sem`].
pub fn combined_sem(sem: &[f64]) -> f64 {
    sem.iter().map(|u| u * u).sum::<f64>().sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn identical_histories_zero_sem() {
        let mut h = HistoryBatchStats::new(1);
        for _ in 0..100 {
            h.record_history(&[1.0]);
        }
        let (m, sem) = mean_and_sem(&h.sum, &h.sum_sq, h.n_histories);
        assert!((m[0] - 1.0).abs() < 1e-12);
        assert!(sem[0] < 1e-12);
    }

    #[test]
    fn variable_histories_positive_sem() {
        let mut h = HistoryBatchStats::new(1);
        for v in [0.0, 1.0, 0.0, 1.0] {
            h.record_history(&[v]);
        }
        let (m, sem) = mean_and_sem(&h.sum, &h.sum_sq, h.n_histories);
        assert!((m[0] - 0.5).abs() < 1e-12);
        assert!(sem[0] > 0.0);
    }

    /// Histories that each fill both bins: the total is 0 or 2, so its error is
    /// √2 times what the bins' own errors give in quadrature (issue #119).
    #[test]
    fn total_sem_keeps_the_covariance_between_bins() {
        let mut h = HistoryBatchStats::new(2);
        assert_eq!(h.total_sem(), None);
        for v in [0.0, 1.0, 0.0, 1.0] {
            h.record_history(&[v, v]);
        }
        let (_, sem) = mean_and_sem(&h.sum, &h.sum_sq, h.n_histories);
        let total = h.total_sem().unwrap();
        assert!((total - 0.5).abs() < 1e-12, "{total}");
        assert!((total / combined_sem(&sem) - 2f64.sqrt()).abs() < 1e-12);
    }

    /// `record_history_delta(cur, snap)` must be bit-identical to
    /// `record_history(&(cur - snap))` — it replaced the per-history
    /// temporary Vec in the detector hot path.
    #[test]
    fn record_history_delta_matches_record_history() {
        let cur = [3.5, -1.0, 0.0, 42.0];
        let snap = [1.25, -4.0, 0.0, 40.5];
        let delta: Vec<f64> = cur.iter().zip(&snap).map(|(c, s)| c - s).collect();

        let mut a = HistoryBatchStats::new(4);
        a.record_history(&delta);
        let mut b = HistoryBatchStats::new(4);
        let total = b.record_history_delta(&cur, &snap);

        assert_eq!(a.n_histories, b.n_histories);
        assert_eq!(a.sum, b.sum);
        assert_eq!(a.sum_sq, b.sum_sq);
        assert_eq!(total, delta.iter().sum::<f64>());
    }
}
