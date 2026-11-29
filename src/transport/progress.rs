use std::io::{self, Write};
use std::sync::atomic::{AtomicU64, Ordering};

use crate::physics::ParticleKind;

pub fn progress_enabled() -> bool {
    std::env::var("SRTC_PROGRESS")
        .ok()
        .is_some_and(|value| value != "0" && !value.eq_ignore_ascii_case("false"))
}

pub struct HistoryProgress {
    enabled: bool,
    completed: AtomicU64,
    total: u64,
    shield_depth_g_cm2: f64,
}

impl HistoryProgress {
    pub fn new(total: u64, shield_depth_g_cm2: f64) -> Self {
        Self {
            enabled: progress_enabled(),
            completed: AtomicU64::new(0),
            total,
            shield_depth_g_cm2,
        }
    }

    pub fn note(&self, primary_kind: ParticleKind, bin_index: usize, energy_mev: f64) {
        if !self.enabled {
            return;
        }
        let completed = self.completed.fetch_add(1, Ordering::Relaxed) + 1;
        let mut stderr = io::stderr().lock();
        let _ = writeln!(
            stderr,
            "history {completed}/{} complete: {primary_kind} bin {bin_index} \
             E={energy_mev:.3} MeV shield={:.3} g/cm2",
            self.total, self.shield_depth_g_cm2
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // One test, not two: SRTC_PROGRESS is process-global state, and the two
    // former tests raced each other's set_var/remove_var on parallel test
    // threads (flaky CI failures).
    #[test]
    fn progress_respects_env_toggle() {
        std::env::remove_var("SRTC_PROGRESS");
        assert!(!progress_enabled());
        std::env::set_var("SRTC_PROGRESS", "1");
        assert!(progress_enabled());
        std::env::set_var("SRTC_PROGRESS", "0");
        assert!(!progress_enabled());
        std::env::set_var("SRTC_PROGRESS", "false");
        assert!(!progress_enabled());
        std::env::remove_var("SRTC_PROGRESS");
    }
}
