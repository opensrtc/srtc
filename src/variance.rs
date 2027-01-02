//! History-batched Monte Carlo variance (mean ± SEM from per-history totals).

/// The part of a tally's variance that comes from its SOURCE, when the source
/// strengths are themselves Monte Carlo estimates (surface coupling, issue #169).
///
/// Stage 1 estimates the current `I_c` of each source cell c (angle bin × energy
/// group) from histories born in that cell only, so the `I_c` are independent of
/// each other. Stage 2 samples its cells in proportion to the `I_c` and estimates
/// `T = Σ_c I_c h_c`, where `h_c` is what a unit of cell c scores. Then
///
/// ```text
/// Var(T) = E[Var(T | I)] + Var(Σ_c I_c h_c)
///        = (the usual error of stage 2) + Σ_c r_c T_c²,
/// ```
///
/// with `T_c = I_c h_c` and `r_c = Var(I_c)/I_c²` from stage 1's whole-history
/// scores. The groups need no covariance in stage 1, but an output bin or a
/// total sums over its histories' source cells, so `T_c` has to be formed from
/// whole stage 2 histories, per cell, before it is squared.
///
/// `T_c²` is estimated by the product over pairs of different histories,
/// `((Σ x)² − Σ x²) / (n(n−1))` over the cell's scores x. The plain square would
/// add stage 2's own noise once more for every cell.
#[derive(Debug, Clone, Default)]
struct SourceCells {
    rel_var: std::sync::Arc<[f64]>,
    /// Cell the current history was born in.
    cell: usize,
    /// Σ x per bin, for each cell that has scored.
    sum: std::collections::BTreeMap<usize, Vec<f64>>,
    /// Σ x of the bin-integrated score, per cell.
    total: std::collections::BTreeMap<usize, f64>,
    /// Σ r_c x² per bin and for the bin-integrated score.
    sq: Vec<f64>,
    total_sq: f64,
}

impl SourceCells {
    fn record(&mut self, delta: impl Iterator<Item = (usize, f64)>) {
        let r = self.rel_var.get(self.cell).copied().unwrap_or(0.0);
        if r <= 0.0 {
            return;
        }
        let n_bins = self.sq.len();
        let mut total = 0.0;
        for (i, d) in delta.filter(|&(_, d)| d != 0.0) {
            let sum = self.sum.entry(self.cell);
            sum.or_insert_with(|| vec![0.0; n_bins])[i] += d;
            self.sq[i] += r * d * d;
            total += d;
        }
        if total != 0.0 {
            *self.total.entry(self.cell).or_default() += total;
            self.total_sq += r * total * total;
        }
    }

    /// Variance of the mean over `n` histories, per bin.
    fn variance(&self, n: u64) -> Vec<f64> {
        let mut v: Vec<f64> = self.sq.iter().map(|q| -q).collect();
        for (&c, sums) in &self.sum {
            for (v, s) in v.iter_mut().zip(sums) {
                *v += self.rel_var[c] * s * s;
            }
        }
        v.iter().map(|&x| per_pair(x, n)).collect()
    }

    /// The same for the bin-integrated score.
    fn total_variance(&self, n: u64) -> f64 {
        let squares = self.total.iter().map(|(&c, s)| self.rel_var[c] * s * s);
        per_pair(squares.sum::<f64>() - self.total_sq, n)
    }
}

fn per_pair(sum: f64, n: u64) -> f64 {
    if n < 2 {
        return 0.0;
    }
    sum.max(0.0) / (n as f64 * (n - 1) as f64)
}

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
    /// Set while the source is a measured one; see [`SourceCells`].
    source: Option<Box<SourceCells>>,
}

impl HistoryBatchStats {
    pub fn new(n_bins: usize) -> Self {
        Self {
            n_histories: 0,
            sum: vec![0.0; n_bins],
            sum_sq: vec![0.0; n_bins],
            total_sum_sq: 0.0,
            source: None,
        }
    }

    /// From here on, add the variance of a measured source whose cells have
    /// relative variances `rel_var`. Name each history's cell with
    /// [`Self::set_source_cell`]. Not merged between workers.
    pub fn track_source(&mut self, rel_var: std::sync::Arc<[f64]>) {
        self.source = Some(Box::new(SourceCells {
            rel_var,
            sq: vec![0.0; self.sum.len()],
            ..Default::default()
        }));
    }

    pub fn set_source_cell(&mut self, cell: usize) {
        if let Some(s) = &mut self.source {
            s.cell = cell;
        }
    }

    /// Record one history from the bins it scored in, as `(bin, score)` in
    /// ascending bin order; returns the total. Bins left out scored zero, which
    /// adds nothing to any sum, so this is bit-identical to recording them all.
    pub(crate) fn record(&mut self, scores: impl Iterator<Item = (usize, f64)> + Clone) -> f64 {
        self.n_histories += 1;
        let mut total = 0.0;
        for (i, d) in scores.clone() {
            self.sum[i] += d;
            self.sum_sq[i] += d * d;
            total += d;
        }
        self.total_sum_sq += total * total;
        if let Some(src) = &mut self.source {
            src.record(scores);
        }
        total
    }

    /// Mean and standard error of the mean per bin.
    pub fn mean_and_sem(&self) -> (Vec<f64>, Vec<f64>) {
        let (mean, mut sem) = mean_and_sem(&self.sum, &self.sum_sq, self.n_histories);
        if let Some(src) = &self.source {
            for (s, v) in sem.iter_mut().zip(src.variance(self.n_histories)) {
                *s = (*s * *s + v).sqrt();
            }
        }
        (mean, sem)
    }

    pub fn reset(&mut self, n_bins: usize) {
        self.n_histories = 0;
        self.sum = vec![0.0; n_bins];
        self.sum_sq = vec![0.0; n_bins];
        self.total_sum_sq = 0.0;
        self.source = None;
    }

    /// Record one history contribution `delta` (per-bin vector for this history).
    pub fn record_history(&mut self, delta: &[f64]) {
        debug_assert_eq!(delta.len(), self.sum.len());
        self.record(delta.iter().copied().enumerate());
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
        let source = self.source.as_ref();
        let source = source.map_or(0.0, |s| s.total_variance(self.n_histories));
        Some(((self.total_sum_sq / n - mean * mean).max(0.0) / n + source).sqrt())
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

/// The bins one history has scored in, each with what the running tally held
/// before its first score there.
///
/// A history scores in a few bins of hundreds. Copying the whole tally at its
/// start and differencing every bin at its end cost the same for a history that
/// scored nothing, and pulled the tally through the cache each time.
#[derive(Debug, Clone)]
pub(crate) struct HistoryTouched<T> {
    history: u32,
    /// The history that last scored in each bin.
    last: Vec<u32>,
    touched: Vec<(u32, T)>,
}

impl<T: Copy> HistoryTouched<T> {
    pub fn new(n_bins: usize) -> Self {
        Self {
            history: 1,
            last: vec![0; n_bins],
            touched: Vec::new(),
        }
    }

    /// Start a history.
    pub fn begin(&mut self) {
        self.touched.clear();
        self.history = self.history.wrapping_add(1);
        if self.history == 0 {
            self.last.fill(0);
            self.history = 1;
        }
    }

    /// Call before every score in `bin`, with the running tally's value there.
    #[inline]
    pub fn note(&mut self, bin: usize, before: T) {
        if self.last[bin] != self.history {
            self.last[bin] = self.history;
            self.touched.push((bin as u32, before));
        }
    }

    /// The bins touched, ascending: the order the sums over bins are formed in.
    pub fn sorted(&mut self) -> &[(u32, T)] {
        self.touched.sort_unstable_by_key(|t| t.0);
        &self.touched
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

    /// Two source cells, each known to 20% and each giving half of a score of 2
    /// that never varies: the answer is known to 0.2·√2 in all, and a bin holding
    /// half of it to half that. One history of a cell is no pair, so adds nothing.
    #[test]
    fn a_measured_sources_error_reaches_bins_and_total() {
        let n = 10_000;
        let mut h = HistoryBatchStats::new(2);
        h.track_source(vec![0.04, 0.04, 1.0e6].into());
        for i in 0..n {
            h.set_source_cell(i % 2);
            h.record_history(&[1.0, 1.0]);
        }
        let want = 0.2 * 2.0f64.sqrt();
        let (mean, sem) = h.mean_and_sem();
        assert_eq!(mean, [1.0, 1.0]);
        // Pairs of different histories: (n/2 − 1)/(n − 1) is 1/2 to 1 in n.
        assert!((h.total_sem().unwrap() / want - 1.0).abs() < 2.0 / n as f64);
        assert!((sem[0] / (want / 2.0) - 1.0).abs() < 2.0 / n as f64);

        let before = h.total_sem().unwrap();
        h.set_source_cell(2);
        h.record_history(&[1.0, 1.0]);
        assert!((h.total_sem().unwrap() / before - 1.0).abs() < 2.0 / n as f64);

        h.reset(2);
        h.record_history(&[1.0, 1.0]);
        h.record_history(&[1.0, 1.0]);
        assert_eq!(h.total_sem(), Some(0.0), "reset drops the source");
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

    /// Recording only the touched bins must give the bits of copying the whole
    /// tally at the start of a history and differencing every bin at its end,
    /// source error included.
    #[test]
    fn touched_bins_match_a_full_snapshot() {
        const BINS: usize = 50;
        let mut lcg = 7u64;
        let mut next = move || {
            lcg = lcg
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (lcg >> 33) as usize
        };
        let mut dense = HistoryBatchStats::new(BINS);
        let mut sparse = HistoryBatchStats::new(BINS);
        for h in [&mut dense, &mut sparse] {
            h.track_source(vec![0.04, 0.0, 0.3].into());
        }
        let mut tally = vec![0.0f64; BINS];
        let mut touched = HistoryTouched::new(BINS);
        for h in 0..2000 {
            let snapshot = tally.clone();
            touched.begin();
            for _ in 0..next() % 9 {
                let bin = next() % BINS;
                touched.note(bin, tally[bin]);
                tally[bin] += next() as f64 * 1.0e-7;
            }
            dense.set_source_cell(h % 3);
            sparse.set_source_cell(h % 3);
            let all: Vec<f64> = tally.iter().zip(&snapshot).map(|(c, s)| c - s).collect();
            dense.record_history(&all);
            let bins = touched.sorted().iter();
            let total = sparse.record(bins.map(|&(i, s)| (i as usize, tally[i as usize] - s)));
            assert_eq!(
                total.to_bits(),
                all.iter().fold(0.0, |a, d| a + d).to_bits()
            );
        }
        let bits = |v: Vec<f64>| v.into_iter().map(f64::to_bits).collect::<Vec<_>>();
        assert_eq!(bits(dense.sum.clone()), bits(sparse.sum.clone()));
        assert_eq!(bits(dense.mean_and_sem().1), bits(sparse.mean_and_sem().1));
        assert_eq!(
            dense.total_sem().map(f64::to_bits),
            sparse.total_sem().map(f64::to_bits)
        );
    }
}
