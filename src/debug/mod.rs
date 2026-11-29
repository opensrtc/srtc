//! Debug-mode artifacts for physics verification (`srtc --debug`).

mod event_trace;
mod mc_stats;
mod multigroup_dump;
mod physics_catalog;
mod spectrum_sample;

pub use event_trace::{EventTrace, TraceEvent};
pub use mc_stats::{HistoryDebug, McInteractionStats, DEBUG_HISTORIES_PER_BIN};
pub use multigroup_dump::write_multigroup_cross_sections;
pub use physics_catalog::write_physics_catalog;
pub use spectrum_sample::{write_external_spectra, SpectrumSampleStats};

use anyhow::Result;
use std::path::Path;

use crate::adjoint::MultigroupData;
use crate::io::SimulationConfig;
use crate::physics::PhysicsTables;

/// Write all debug artifacts under `debug_dir`.
pub fn write_debug_artifacts(
    cfg: &SimulationConfig,
    tables: &PhysicsTables,
    mg: &MultigroupData,
    material_ids: &[u16],
    mc_stats: Option<&McInteractionStats>,
    spectrum_samples: Option<&SpectrumSampleStats>,
    sampling: crate::io::HistorySamplingMode,
    history_count: u64,
    debug_dir: &Path,
) -> Result<()> {
    std::fs::create_dir_all(debug_dir)?;
    write_multigroup_cross_sections(mg, material_ids, debug_dir)?;
    write_physics_catalog(cfg, tables, material_ids, debug_dir)?;
    if let Some(stats) = mc_stats {
        stats.write_reports(debug_dir)?;
    }
    if let Some(samples) = spectrum_samples {
        samples.write_reports(cfg, sampling, history_count, debug_dir)?;
    } else {
        write_external_spectra(cfg, debug_dir)?;
    }
    eprintln!("srtc debug: wrote artifacts to {}", debug_dir.display());
    Ok(())
}

pub fn collect_run_material_ids(cfg: &SimulationConfig) -> Result<Vec<u16>> {
    let mut ids = vec![
        cfg.geometry.shield_material.id(),
        cfg.geometry.detector_material.id(),
    ];
    for layer in &cfg.geometry.layers {
        ids.push(layer.material.id());
    }
    ids.sort_unstable();
    ids.dedup();
    Ok(ids)
}
