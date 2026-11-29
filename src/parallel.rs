/// Upper cap for default worker threads on large hosts (override via `SRTC_JOBS_MAX`).
pub const DEFAULT_MAX_JOBS: usize = 80;

/// Thread-count helpers shared by transport and validation runners.
pub fn available_jobs() -> usize {
    std::thread::available_parallelism()
        .map(|count| count.get())
        .unwrap_or(1)
}

fn max_default_jobs() -> usize {
    std::env::var("SRTC_JOBS_MAX")
        .ok()
        .and_then(|value| value.parse().ok())
        .unwrap_or(DEFAULT_MAX_JOBS)
        .max(1)
}

/// Resolve worker count from CLI override, `SRTC_JOBS`, or capped hardware threads.
pub fn resolve_jobs(requested: Option<usize>, task_count: usize) -> usize {
    let jobs = requested
        .or_else(|| {
            std::env::var("SRTC_JOBS")
                .ok()
                .and_then(|value| value.parse().ok())
        })
        .unwrap_or_else(default_jobs);
    jobs.max(1).min(task_count.max(1))
}

pub fn default_jobs() -> usize {
    available_jobs().min(max_default_jobs())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn resolve_jobs_caps_to_task_count() {
        assert_eq!(resolve_jobs(Some(8), 3), 3);
        assert_eq!(resolve_jobs(Some(0), 5), 1);
    }

    #[test]
    fn available_jobs_is_at_least_one() {
        assert!(available_jobs() >= 1);
    }
}
