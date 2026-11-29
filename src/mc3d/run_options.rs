//! Runtime tuning for long 3D MC jobs (secondary caps, incremental tally dumps).

use std::path::PathBuf;

use super::limits;
use super::workflow::WorkflowRunner;
use crate::io::HistorySamplingMode;

/// Knobs applied to [`WorkflowRunner`] for cluster / compare harness runs.
#[derive(Debug, Clone, Default)]
pub struct Mc3dRuntimeOptions {
    /// Override the per-history coupled-secondary stack cap (`None` → unlimited).
    pub max_secondary_stack: Option<usize>,
    /// Override per-track secondary emission cap (`None` → unlimited).
    pub max_secondaries_per_track: Option<usize>,
    /// When set, write partial detector HDF5 snapshots during transport.
    pub tally_checkpoint_dir: Option<PathBuf>,
    /// Write a checkpoint every N completed histories (requires `tally_checkpoint_dir`).
    pub tally_checkpoint_interval: usize,
    /// Override forward multigroup source sampling (`None` → config / default).
    pub source_sampling: Option<HistorySamplingMode>,
}

impl Mc3dRuntimeOptions {
    pub fn with_max_secondary_stack(mut self, cap: usize) -> Self {
        self.max_secondary_stack = Some(cap);
        self
    }

    pub fn with_max_secondaries_per_track(mut self, cap: usize) -> Self {
        self.max_secondaries_per_track = Some(cap);
        self
    }

    /// Disable coupled-secondary caps for electron brems benchmarks.
    pub fn unlimited_coupled_secondaries(mut self) -> Self {
        self.max_secondary_stack = Some(limits::UNLIMITED_COUPLED_SECONDARIES);
        self.max_secondaries_per_track = Some(limits::UNLIMITED_COUPLED_SECONDARIES);
        self
    }

    pub fn with_tally_checkpoints(mut self, dir: PathBuf, interval: usize) -> Self {
        self.tally_checkpoint_dir = Some(dir);
        self.tally_checkpoint_interval = interval.max(1);
        self
    }

    pub fn with_source_sampling(mut self, mode: HistorySamplingMode) -> Self {
        self.source_sampling = Some(mode);
        self
    }

    pub fn apply_to_runner(&self, runner: &mut WorkflowRunner) {
        runner.max_secondary_stack = self
            .max_secondary_stack
            .unwrap_or(limits::DEFAULT_MAX_SECONDARY_STACK);
        runner.track_opts.max_secondaries_emitted = self
            .max_secondaries_per_track
            .unwrap_or(limits::DEFAULT_MAX_SECONDARIES_PER_TRACK);
        runner.tally_checkpoint_dir = self.tally_checkpoint_dir.clone();
        runner.tally_checkpoint_interval = self.tally_checkpoint_interval;
        if let Some(mode) = self.source_sampling {
            runner.config.source_sampling = mode;
        }
    }
}
