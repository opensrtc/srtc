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

/// Run tasks `0..n` on at most `jobs` threads and hand every result to `merge`
/// in task order.
///
/// Threads take the next task as they come free, so uneven tasks do not leave
/// threads idle, and floating-point sums do not depend on which finished
/// first. Tasks start in order, so few results wait to be merged.
pub fn run_in_order<T: Send>(
    n: usize,
    jobs: usize,
    run: impl Fn(usize) -> T + Sync,
    merge: impl FnMut(T) + Send,
) {
    use rayon::prelude::*;
    use std::collections::BTreeMap;
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::Mutex;

    let next = AtomicUsize::new(0);
    let pending = Mutex::new((0usize, BTreeMap::new(), merge));
    (0..jobs.max(1).min(n))
        .into_par_iter()
        .with_max_len(1)
        .for_each(|_| loop {
            let i = next.fetch_add(1, Ordering::Relaxed);
            if i >= n {
                return;
            }
            let result = run(i);
            // Poisoned only by a panic, which rayon is already propagating.
            let mut held = pending.lock().unwrap_or_else(|e| e.into_inner());
            let (due, waiting, merge) = &mut *held;
            waiting.insert(i, result);
            while let Some(r) = waiting.remove(due) {
                merge(r);
                *due += 1;
            }
        });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn results_merge_in_order_on_no_more_than_the_asked_threads() {
        use std::sync::atomic::{AtomicUsize, Ordering};
        for jobs in [1, 3, 16] {
            let (now, most) = (AtomicUsize::new(0), AtomicUsize::new(0));
            let mut seen = Vec::new();
            run_in_order(
                200,
                jobs,
                |i| {
                    most.fetch_max(now.fetch_add(1, Ordering::SeqCst) + 1, Ordering::SeqCst);
                    // Early tasks are the slow ones, so results arrive shuffled.
                    std::thread::sleep(std::time::Duration::from_micros((200 - i as u64) * 5));
                    now.fetch_sub(1, Ordering::SeqCst);
                    i
                },
                |i| seen.push(i),
            );
            assert_eq!(seen, (0..200).collect::<Vec<_>>());
            assert!(most.load(Ordering::SeqCst) <= jobs);
        }
        run_in_order(0, 4, |i| i, |_| panic!("no tasks, nothing to merge"));
    }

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
