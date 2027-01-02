use crate::physics::ParticleKind;
use crate::variance::{HistoryBatchStats, HistoryTouched};
use crate::{J_PER_KG_TO_RAD, MEV_TO_J};

#[derive(Debug, Clone)]
pub struct DoseTally {
    mass_kg: f64,
    deposited_mev: f64,
    current_history_mev: f64,
    sum_history_dose_rad: f64,
    sum_sq_history_dose_rad: f64,
    history_count: u64,
}

#[derive(Debug, Clone)]
pub struct ParticleDoseRow {
    pub particle: Option<ParticleKind>,
    pub dose_rad: f64,
    pub std_dev_rad: Option<f64>,
}

#[derive(Debug, Clone)]
pub struct ParticleDoseTallies {
    mass_kg: f64,
    total: DoseTally,
    per_particle: Vec<(ParticleKind, DoseTally)>,
}

impl ParticleDoseTallies {
    pub fn new(mass_kg: f64) -> Self {
        let particles = [
            ParticleKind::Proton,
            ParticleKind::Neutron,
            ParticleKind::Electron,
            ParticleKind::Photon,
        ];
        Self {
            mass_kg,
            total: DoseTally::new(mass_kg),
            per_particle: particles
                .into_iter()
                .map(|particle| (particle, DoseTally::new(mass_kg)))
                .collect(),
        }
    }

    pub fn deposit(&mut self, particle: ParticleKind, edep_mev: f64) {
        self.total.deposit(edep_mev);
        if let Some((_, tally)) = self
            .per_particle
            .iter_mut()
            .find(|(candidate, _)| *candidate == particle)
        {
            tally.deposit(edep_mev);
            return;
        }
        self.per_particle
            .push((particle, DoseTally::new(self.mass_kg)));
        self.per_particle
            .last_mut()
            .expect("just pushed")
            .1
            .deposit(edep_mev);
    }

    pub fn finish_history(&mut self, source_weight: f64) {
        self.total.finish_history(source_weight);
        for (_, tally) in &mut self.per_particle {
            tally.finish_history(source_weight);
        }
    }

    pub fn total_dose_rad(&self, source_weight: f64, histories: u64) -> f64 {
        self.total.dose_rad(source_weight, histories)
    }

    pub fn total_std_dev_rad(&self) -> Option<f64> {
        self.total.dose_std_dev_rad()
    }

    pub fn rows(&self, source_weight: f64, histories: u64) -> Vec<ParticleDoseRow> {
        let mut rows: Vec<_> = self
            .per_particle
            .iter()
            .map(|(particle, tally)| ParticleDoseRow {
                particle: Some(*particle),
                dose_rad: tally.dose_rad(source_weight, histories),
                std_dev_rad: tally.dose_std_dev_rad(),
            })
            .collect();
        rows.push(ParticleDoseRow {
            particle: None,
            dose_rad: self.total_dose_rad(source_weight, histories),
            std_dev_rad: self.total_std_dev_rad(),
        });
        rows
    }

    pub fn merge(&mut self, other: &Self) {
        self.total.merge(&other.total);
        for (particle, other_tally) in &other.per_particle {
            if let Some((_, tally)) = self
                .per_particle
                .iter_mut()
                .find(|(candidate, _)| *candidate == *particle)
            {
                tally.merge(other_tally);
            } else {
                self.per_particle.push((*particle, other_tally.clone()));
            }
        }
    }
}

impl DoseTally {
    pub fn new(mass_kg: f64) -> Self {
        Self {
            mass_kg,
            deposited_mev: 0.0,
            current_history_mev: 0.0,
            sum_history_dose_rad: 0.0,
            sum_sq_history_dose_rad: 0.0,
            history_count: 0,
        }
    }

    pub fn deposit(&mut self, edep_mev: f64) {
        if edep_mev.is_finite() && edep_mev > 0.0 {
            self.deposited_mev += edep_mev;
            self.current_history_mev += edep_mev;
        }
    }

    pub fn finish_history(&mut self, source_weight: f64) {
        if self.mass_kg <= 0.0 {
            self.current_history_mev = 0.0;
            return;
        }
        let history_dose_rad =
            self.current_history_mev * source_weight * MEV_TO_J / self.mass_kg * J_PER_KG_TO_RAD;
        self.sum_history_dose_rad += history_dose_rad;
        self.sum_sq_history_dose_rad += history_dose_rad * history_dose_rad;
        self.history_count += 1;
        self.current_history_mev = 0.0;
    }

    pub fn dose_rad(&self, source_weight: f64, histories: u64) -> f64 {
        if self.mass_kg <= 0.0 || histories == 0 {
            return 0.0;
        }
        let energy_j = self.deposited_mev * source_weight * MEV_TO_J / histories as f64;
        energy_j / self.mass_kg * J_PER_KG_TO_RAD
    }

    /// Standard deviation of the mean dose estimate (rad/day per history batch).
    pub fn dose_std_dev_rad(&self) -> Option<f64> {
        if self.history_count < 2 || self.mass_kg <= 0.0 {
            return None;
        }
        let n = self.history_count as f64;
        let mean = self.sum_history_dose_rad / n;
        let variance = (self.sum_sq_history_dose_rad / n - mean * mean).max(0.0);
        Some((variance / n).sqrt())
    }

    pub fn merge(&mut self, other: &Self) {
        self.deposited_mev += other.deposited_mev;
        self.sum_history_dose_rad += other.sum_history_dose_rad;
        self.sum_sq_history_dose_rad += other.sum_sq_history_dose_rad;
        self.history_count += other.history_count;
    }
}

#[derive(Debug, Clone)]
pub struct SpectrumTally {
    emin_mev: f64,
    emax_mev: f64,
    bins: usize,
    counts: Vec<f64>,
    history_counts: HistoryBatchStats,
    touched: HistoryTouched<f64>,
}

impl SpectrumTally {
    pub fn log_bins(emin_mev: f64, emax_mev: f64, bins: usize) -> Self {
        Self {
            emin_mev,
            emax_mev,
            bins,
            counts: vec![0.0; bins],
            history_counts: HistoryBatchStats::new(bins),
            touched: HistoryTouched::new(bins),
        }
    }

    pub fn begin_history(&mut self) {
        self.touched.begin();
    }

    pub fn finish_history(&mut self) {
        let counts = &self.counts;
        let touched = self.touched.sorted().iter();
        self.history_counts
            .record(touched.map(|&(i, before)| (i as usize, counts[i as usize] - before)));
    }

    pub fn score(&mut self, energy_mev: f64, weight: f64) {
        if energy_mev <= self.emin_mev || energy_mev >= self.emax_mev || weight <= 0.0 {
            return;
        }
        let f = (energy_mev / self.emin_mev).ln() / (self.emax_mev / self.emin_mev).ln();
        let index = (f * self.bins as f64).floor() as usize;
        if let Some(bin) = self.counts.get_mut(index) {
            self.touched.note(index, *bin);
            *bin += weight;
        }
    }

    pub fn peak_energy(&self) -> Option<f64> {
        let (idx, value) = self
            .counts
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.total_cmp(b.1))?;
        if *value <= 0.0 {
            return None;
        }
        let low = self.bin_edge(idx);
        let high = self.bin_edge(idx + 1);
        Some((low * high).sqrt())
    }

    pub fn rows(&self) -> Vec<(f64, f64, f64)> {
        (0..self.bins)
            .map(|i| (self.bin_edge(i), self.bin_edge(i + 1), self.counts[i]))
            .collect()
    }

    /// Standard error of the mean per bin (1σ/√N over histories).
    pub fn count_sem(&self) -> Vec<f64> {
        if self.history_counts.n_histories == 0 {
            return vec![0.0; self.bins];
        }
        crate::variance::mean_and_sem(
            &self.history_counts.sum,
            &self.history_counts.sum_sq,
            self.history_counts.n_histories,
        )
        .1
    }

    pub fn merge(&mut self, other: &Self) {
        assert_eq!(self.bins, other.bins);
        assert!((self.emin_mev - other.emin_mev).abs() < 1.0e-12);
        assert!((self.emax_mev - other.emax_mev).abs() < 1.0e-12);
        for (left, right) in self.counts.iter_mut().zip(&other.counts) {
            *left += *right;
        }
        self.history_counts.merge(&other.history_counts);
    }

    fn bin_edge(&self, i: usize) -> f64 {
        self.emin_mev * (self.emax_mev / self.emin_mev).powf(i as f64 / self.bins as f64)
    }
}

pub fn merge_spectrum_tallies(
    left: &mut [(ParticleKind, SpectrumTally)],
    right: &[(ParticleKind, SpectrumTally)],
) {
    for (particle, tally) in left {
        if let Some((_, other)) = right.iter().find(|(candidate, _)| *candidate == *particle) {
            tally.merge(other);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn converts_energy_deposition_to_dose() {
        let mut tally = DoseTally::new(1.0);
        tally.deposit(1.0 / MEV_TO_J);
        tally.finish_history(1.0);
        let dose = tally.dose_rad(1.0, 1);
        assert!((dose - 100.0).abs() < 1e-9);
    }

    #[test]
    fn std_dev_is_small_for_identical_histories() {
        let mut tally = DoseTally::new(1.0);
        for _ in 0..100 {
            tally.deposit(1.0 / MEV_TO_J);
            tally.finish_history(1.0);
        }
        let err = tally.dose_std_dev_rad().unwrap();
        assert!(err < 1e-12);
    }

    #[test]
    fn std_dev_is_the_standard_error_of_the_mean() {
        let mut tally = DoseTally::new(1.0);
        for edep in [0.0, 1.0 / MEV_TO_J, 0.0, 2.0 / MEV_TO_J] {
            tally.deposit(edep);
            tally.finish_history(1.0);
        }
        // 0, 100, 0, 200 rad: variance 50000/4 - 75² = 6875, over 4 histories.
        let err = tally.dose_std_dev_rad().unwrap();
        assert!((err - (6875.0_f64 / 4.0).sqrt()).abs() < 1e-9, "{err}");
    }

    #[test]
    fn spectrum_sem_is_per_bin_and_per_history() {
        let mut tally = SpectrumTally::log_bins(0.1, 100.0, 4);
        tally.begin_history();
        tally.score(0.2, 1.0);
        tally.finish_history();
        tally.begin_history();
        tally.score(5.0, 1.0);
        tally.finish_history();
        // One count in one of two histories, in bins 0 and 2 of the
        // log grid 0.1-0.56-3.2-18-100: sqrt(0.25 / 2).
        let sem = tally.count_sem();
        let one = 0.125_f64.sqrt();
        for (got, want) in sem.iter().zip([one, 0.0, one, 0.0]) {
            assert!((got - want).abs() < 1e-12, "{sem:?}");
        }
    }

    #[test]
    fn particle_doses_sum_to_total() {
        let mut tallies = ParticleDoseTallies::new(1.0);
        tallies.deposit(ParticleKind::Proton, 1.0 / MEV_TO_J);
        tallies.deposit(ParticleKind::Electron, 2.0 / MEV_TO_J);
        tallies.finish_history(1.0);
        let rows = tallies.rows(1.0, 1);
        let total = rows.iter().find(|row| row.particle.is_none()).unwrap();
        let particle_sum: f64 = rows
            .iter()
            .filter(|row| row.particle.is_some())
            .map(|row| row.dose_rad)
            .sum();
        assert!((particle_sum - total.dose_rad).abs() < 1e-9);
    }
}
