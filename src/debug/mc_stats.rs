use std::collections::HashMap;
use std::fs::File;
use std::io::Write;
use std::path::Path;

use anyhow::{Context, Result};

use crate::physics::ParticleKind;

pub const DEBUG_HISTORIES_PER_BIN: u64 = 100;

/// Per-history debug context threaded through transport when `--debug` is set.
pub struct HistoryDebug<'a> {
    pub primary: ParticleKind,
    pub bin: usize,
    pub stats: &'a mut McInteractionStats,
    /// Set only in single-history trace mode (`srtc debug-trace`); records every
    /// continuous step and reaction of the one history being followed.
    pub trace: Option<&'a mut super::event_trace::EventTrace>,
}

type StatKey = (ParticleKind, usize, String, String);

#[derive(Debug, Default, Clone)]
pub struct McInteractionStats {
    entries: HashMap<StatKey, (u64, f64)>,
}

impl HistoryDebug<'_> {
    pub fn record(&mut self, interaction: &str, physics_source: &str, weight: f64) {
        self.stats
            .record(self.primary, self.bin, interaction, physics_source, weight);
    }
}

impl McInteractionStats {
    pub fn record(
        &mut self,
        primary: ParticleKind,
        bin_index: usize,
        interaction: &str,
        physics_source: &str,
        weight: f64,
    ) {
        let key = (
            primary,
            bin_index,
            interaction.to_string(),
            physics_source.to_string(),
        );
        let slot = self.entries.entry(key).or_insert((0, 0.0));
        slot.0 += 1;
        slot.1 += weight;
    }

    pub fn merge(&mut self, other: &Self) {
        for (key, (count, weight)) in &other.entries {
            let slot = self.entries.entry(key.clone()).or_insert((0, 0.0));
            slot.0 += count;
            slot.1 += weight;
        }
    }

    pub fn write_reports(&self, debug_dir: &Path) -> Result<()> {
        let mc_dir = debug_dir.join("mc_interactions");
        std::fs::create_dir_all(&mc_dir)?;

        let mut by_file: HashMap<(ParticleKind, usize), Vec<((String, String), (u64, f64))>> =
            HashMap::new();
        for ((primary, bin, interaction, source), counts) in &self.entries {
            by_file
                .entry((*primary, *bin))
                .or_default()
                .push(((interaction.clone(), source.clone()), *counts));
        }

        for ((primary, bin), rows) in by_file {
            let path = mc_dir.join(format!("{}_bin{bin:04}.csv", primary));
            let mut file =
                File::create(&path).with_context(|| format!("creating {}", path.display()))?;
            writeln!(file, "interaction,physics_source,count,weight_sum")?;
            for ((interaction, source), (count, weight)) in rows {
                writeln!(file, "{interaction},{source},{count},{weight:.6e}")?;
            }
        }

        let summary = debug_dir.join("mc_interactions_summary.csv");
        let mut file = File::create(&summary)?;
        writeln!(
            file,
            "primary_particle,bin_index,interaction,physics_source,count,weight_sum"
        )?;
        for ((primary, bin, interaction, source), (count, weight)) in &self.entries {
            writeln!(
                file,
                "{primary},{bin},{interaction},{source},{count},{weight:.6e}"
            )?;
        }
        Ok(())
    }
}
