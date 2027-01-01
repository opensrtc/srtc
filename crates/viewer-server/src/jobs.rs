//! In-memory job registry that runs `srtc` as a subprocess, streams its output,
//! and parses a result on success. This is the process boundary that later becomes
//! a separate compute/worker container.

use std::collections::HashMap;
use std::path::PathBuf;
use std::process::Stdio;
use std::sync::{Arc, Mutex};
use std::time::{SystemTime, UNIX_EPOCH};

use serde_json::{json, Value};
use tokio::io::{AsyncBufReadExt, BufReader};
use tokio::process::Command;

const LOG_CAP: usize = 200_000;

/// How many *terminal* (done/failed) jobs the in-memory registry keeps before
/// evicting the oldest ones. Each retained job pins its `result` JSON and up to
/// `LOG_CAP` bytes of log for the life of the server, so the registry must not
/// grow without bound. Overridable via the `SRTC_JOB_HISTORY_CAP` env var
/// (read once at registry construction). Running jobs are never evicted and
/// don't count against the cap. Only the in-memory entry is dropped — job
/// working directories on disk are left alone.
const DEFAULT_JOB_HISTORY_CAP: usize = 50;

fn history_cap_from_env() -> usize {
    std::env::var("SRTC_JOB_HISTORY_CAP")
        .ok()
        .and_then(|s| s.trim().parse().ok())
        .unwrap_or(DEFAULT_JOB_HISTORY_CAP)
}

/// How many transport subprocesses may run at once (`SRTC_MAX_CONCURRENT_JOBS`).
///
/// Defaults to half the cores, at least one: `srtc` is itself parallel, so
/// letting as many runs as there are cores start at once makes every one of them
/// slower without finishing any sooner.
fn max_concurrent_from_env() -> usize {
    std::env::var("SRTC_MAX_CONCURRENT_JOBS")
        .ok()
        .and_then(|s| s.trim().parse::<usize>().ok())
        .filter(|n| *n > 0)
        .unwrap_or_else(|| {
            std::thread::available_parallelism()
                .map(|n| n.get() / 2)
                .unwrap_or(1)
                .max(1)
        })
}

struct Job {
    id: String,
    /// Opaque key for whoever started this job (`CurrentUser::owner_key`).
    ///
    /// Job ids are handed out from a per-process counter and are trivially
    /// guessable, so "is this yours?" has to be checked rather than assumed —
    /// otherwise `GET /api/jobs/raytrace-0003` is another user's run log,
    /// results and particle tracks.
    owner: String,
    kind: String,
    status: &'static str, // "running" | "done" | "failed"
    log: String,
    result: Option<Value>,
    error: Option<String>,
    created_unix: u64,
    /// Monotonically increasing insertion sequence (from the id counter);
    /// `created_unix` only has 1 s resolution, so eviction ordering uses this.
    seq: u64,
    /// Where this job's raw track dump lives on disk (path, default per-type cap),
    /// if it recorded one. Tracks are served on demand from this file (see
    /// `get_job_tracks` in main.rs) rather than embedded in `result` — the raw
    /// dump can be tens of MB, and unlike `result` (small, kept forever in this
    /// registry) that size must never end up resident in server or browser memory
    /// for the life of the process just because a run happened once.
    tracks: Option<TrackDump>,
    /// Where this job's `tally.json` lives on disk, if the run parser strips
    /// per-detector spectra (`flux`/`flux_unc`/`let_spectrum`) out of `result` —
    /// see `strip_detector_spectra` in main.rs. `GET /api/jobs/:id/spectrum` reads
    /// one detector's spectrum back out of this file on demand, the same reasoning
    /// as `tracks` above: with many detectors those arrays add up, and most are
    /// never looked at in a given session.
    spectra: Option<PathBuf>,
    /// The folder the job runs in. It outlives this in-memory entry (the run
    /// history reads it back off disk), which is why what the run was a run OF
    /// is written into it — see `POST /api/jobs/:id/basis`.
    dir: PathBuf,
    /// How many jobs its process runs: 1, or the size of its batch.
    batch: usize,
    /// Asks the job to stop ([`JobRegistry::cancel`]). Only a job started with
    /// [`RunOpts::stoppable`] listens.
    cancel: Arc<tokio::sync::Notify>,
    stoppable: bool,
}

/// How a single job's process is run, beyond the defaults every `srtc` run uses.
#[derive(Clone, Copy, Debug, Default)]
pub struct RunOpts {
    /// The job can be stopped with [`JobRegistry::cancel`], and its process runs
    /// in a process group of its own so that stopping it also stops whatever it
    /// started (a script's `srtc` runs).
    pub stoppable: bool,
    /// Stop the job after this long.
    pub timeout: Option<std::time::Duration>,
}

/// End a job's process group: ask first, then insist.
///
/// `kill(1)` and not a libc call, so this crate stays free of `unsafe`. The
/// group id is the child's pid because the child was started with
/// `process_group(0)`.
#[cfg(unix)]
async fn kill_group(pid: u32) {
    let group = format!("-{pid}");
    let signal = |sig: &'static str| {
        let group = group.clone();
        async move {
            let _ = Command::new("kill")
                .args([sig, "--", &group])
                .stdout(Stdio::null())
                .stderr(Stdio::null())
                .status()
                .await;
        }
    };
    signal("-TERM").await;
    tokio::time::sleep(std::time::Duration::from_secs(2)).await;
    signal("-KILL").await;
}

/// One job of a batch ([`JobRegistry::start_batch`]).
pub struct BatchMember {
    pub dir: PathBuf,
    pub parse: ResultParser,
}

/// `[mc3d-batch] run <k>/<n> <what>`, which `srtc mc3d-batch` prints on both its
/// output streams: `k` counted from 0, and whether the run is done (else begun).
fn batch_mark(line: &str) -> Option<(usize, bool)> {
    let mut words = line.strip_prefix("[mc3d-batch] run ")?.split(' ');
    let k: usize = words.next()?.split('/').next()?.parse().ok()?;
    let done = match words.next()? {
        "start" => false,
        "done" => true,
        _ => return None,
    };
    Some((k.checked_sub(1)?, done))
}

/// A job's raw track dump on disk, plus how to serve it.
#[derive(Clone, Debug)]
pub struct TrackDump {
    pub path: PathBuf,
    /// Default cap on tracks returned per species.
    pub per_type: usize,
    /// True for adjoint runs, where a track's `reached_source` flag is meaningful
    /// (the pseudo-particle got back to the source region and contributed dose).
    /// Forward runs record the same field but it is always false there, so it is
    /// dropped rather than handed to the viewer's "escaping only" filter — which
    /// would otherwise hide every forward track.
    pub adjoint: bool,
}

/// Result parser: reads output files from the job's working dir after a successful run.
pub type ResultParser = Box<dyn FnOnce() -> anyhow::Result<Value> + Send + 'static>;

#[derive(Clone)]
pub struct JobRegistry {
    jobs: Arc<Mutex<HashMap<String, Job>>>,
    counter: Arc<Mutex<u64>>,
    /// Caps how many transport subprocesses run at once.
    ///
    /// Every POST used to spawn one immediately with no queue. That is fine for
    /// one person at a keyboard and is a trivial way to bury the box once the
    /// server is shared — each `srtc` run is CPU-hungry and can last minutes.
    /// Jobs over the cap are accepted and reported as running; they simply wait
    /// here for a slot, which is what the browser's existing poll already
    /// tolerates.
    slots: Arc<tokio::sync::Semaphore>,
    /// Max number of terminal jobs retained in memory (see `DEFAULT_JOB_HISTORY_CAP`).
    history_cap: usize,
}

impl Default for JobRegistry {
    fn default() -> Self {
        Self::new()
    }
}

impl JobRegistry {
    pub fn new() -> Self {
        Self::with_history_cap(history_cap_from_env())
    }

    /// Registry with an explicit terminal-job history cap (tests; `new` reads
    /// `SRTC_JOB_HISTORY_CAP`).
    pub fn with_history_cap(history_cap: usize) -> Self {
        Self {
            jobs: Arc::default(),
            counter: Arc::default(),
            slots: Arc::new(tokio::sync::Semaphore::new(max_concurrent_from_env())),
            history_cap,
        }
    }

    fn next_id(&self, kind: &str) -> (String, u64) {
        let mut c = self.counter.lock().unwrap();
        *c += 1;
        // The counter alone restarts at 1 with the process, so ids were both
        // reused across restarts and guessable. The random suffix fixes both;
        // the counter is kept because eviction orders by it.
        let mut suffix = [0u8; 6];
        rand::RngCore::fill_bytes(&mut rand::rngs::OsRng, &mut suffix);
        let suffix: String = suffix.iter().map(|b| format!("{b:02x}")).collect();
        (format!("{kind}-{:04}-{suffix}", *c), *c)
    }

    /// Drop the oldest terminal (done/failed) jobs beyond `history_cap`.
    /// Running jobs are never evicted. A batch larger than the cap raises it, so
    /// its first results are still there when the client comes for them. Caller
    /// holds the lock.
    fn evict_terminal(jobs: &mut HashMap<String, Job>, cap: usize) {
        let cap = jobs.values().map(|j| j.batch).fold(cap, usize::max);
        let mut terminal: Vec<(u64, String)> = jobs
            .values()
            .filter(|j| j.status != "running")
            .map(|j| (j.seq, j.id.clone()))
            .collect();
        if terminal.len() <= cap {
            return;
        }
        terminal.sort_unstable(); // oldest (smallest seq) first
        let n_evict = terminal.len() - cap;
        for (_, id) in terminal.into_iter().take(n_evict) {
            jobs.remove(&id);
        }
    }

    /// JSON snapshot of one job, with the log truncated to the last `log_tail` bytes.
    pub fn snapshot(&self, id: &str, log_tail: usize, owner: &str) -> Option<Value> {
        let jobs = self.jobs.lock().unwrap();
        let j = jobs.get(id).filter(|j| j.owner == owner)?;
        // Cut on a character, not inside one: a script may print any text.
        let mut from = j.log.len().saturating_sub(log_tail);
        while !j.log.is_char_boundary(from) {
            from += 1;
        }
        let tail = &j.log[from..];
        Some(json!({
            "id": j.id,
            "kind": j.kind,
            "status": j.status,
            "log_tail": tail,
            "result": j.result,
            "error": j.error,
            "created_unix": j.created_unix,
            "stoppable": j.stoppable,
            "progress": (j.kind == "dose_depth_curve").then(|| curve_progress(&j.log)),
        }))
    }

    /// Record where a job's raw track dump lives, so `GET /api/jobs/:id/tracks`
    /// can serve it on demand later. Call once the job is known to have
    /// requested track recording.
    pub fn set_tracks(&self, id: &str, dump: TrackDump) {
        let mut jobs = self.jobs.lock().unwrap();
        if let Some(j) = jobs.get_mut(id) {
            j.tracks = Some(dump);
        }
    }

    /// Where a job's tracks live and how to read them, if it recorded any.
    pub fn tracks(&self, id: &str, owner: &str) -> Option<TrackDump> {
        let jobs = self.jobs.lock().unwrap();
        jobs.get(id).filter(|j| j.owner == owner)?.tracks.clone()
    }

    /// Record where a job's `tally.json` lives, so `GET /api/jobs/:id/spectrum` can
    /// read one detector's spectrum back out of it on demand later.
    pub fn set_spectra(&self, id: &str, path: PathBuf) {
        let mut jobs = self.jobs.lock().unwrap();
        if let Some(j) = jobs.get_mut(id) {
            j.spectra = Some(path);
        }
    }

    /// The `tally.json` path for a job, if it has one on disk.
    pub fn spectra(&self, id: &str, owner: &str) -> Option<PathBuf> {
        let jobs = self.jobs.lock().unwrap();
        jobs.get(id).filter(|j| j.owner == owner)?.spectra.clone()
    }

    /// The folder a job runs in, for its owner.
    pub fn dir(&self, id: &str, owner: &str) -> Option<PathBuf> {
        let jobs = self.jobs.lock().unwrap();
        Some(jobs.get(id).filter(|j| j.owner == owner)?.dir.clone())
    }

    /// Summary of all jobs (no logs), newest first.
    pub fn list(&self, owner: &str) -> Vec<Value> {
        let jobs = self.jobs.lock().unwrap();
        let mut out: Vec<(u64, Value)> = jobs
            .values()
            .filter(|j| j.owner == owner)
            .map(|j| {
                (
                    j.created_unix,
                    json!({ "id": j.id, "kind": j.kind, "status": j.status, "created_unix": j.created_unix }),
                )
            })
            .collect();
        out.sort_by_key(|(k, _)| std::cmp::Reverse(*k));
        out.into_iter().map(|(_, v)| v).collect()
    }

    /// Spawn `program args` in `cwd`, streaming output into the job log. On success
    /// `parse` produces the result JSON. Returns the new job id immediately.
    pub fn start(
        &self,
        owner: &str,
        kind: &str,
        program: PathBuf,
        args: Vec<String>,
        cwd: PathBuf,
        parse: ResultParser,
    ) -> String {
        self.start_with_env(owner, kind, program, args, Vec::new(), cwd, parse)
    }

    /// Like [`start`], but with extra environment variables for the child process
    /// (e.g. where a user's own materials are).
    pub fn start_with_env(
        &self,
        owner: &str,
        kind: &str,
        program: PathBuf,
        args: Vec<String>,
        env: Vec<(String, String)>,
        cwd: PathBuf,
        parse: ResultParser,
    ) -> String {
        self.start_with_opts(
            owner,
            kind,
            program,
            args,
            env,
            cwd,
            parse,
            RunOpts::default(),
        )
    }

    /// Like [`start_with_env`], with [`RunOpts`].
    #[allow(clippy::too_many_arguments)]
    pub fn start_with_opts(
        &self,
        owner: &str,
        kind: &str,
        program: PathBuf,
        args: Vec<String>,
        env: Vec<(String, String)>,
        cwd: PathBuf,
        parse: ResultParser,
        opts: RunOpts,
    ) -> String {
        let id = self.insert(owner, kind, cwd.clone(), 1);
        if opts.stoppable {
            if let Some(j) = self.jobs.lock().unwrap().get_mut(&id) {
                j.stoppable = true;
            }
        }
        let reg = self.clone();
        let id2 = id.clone();
        tokio::spawn(async move { reg.run(id2, program, args, env, cwd, parse, opts).await });
        id
    }

    /// Ask a running job to stop. `Err` says why it cannot be: not this owner's
    /// job (reported as unknown), already finished, or not a stoppable kind.
    pub fn cancel(&self, id: &str, owner: &str) -> Result<(), &'static str> {
        let jobs = self.jobs.lock().unwrap();
        let j = jobs
            .get(id)
            .filter(|j| j.owner == owner)
            .ok_or("no such job")?;
        if j.status != "running" {
            return Err("the job has already finished");
        }
        if !j.stoppable {
            return Err("this kind of job cannot be stopped");
        }
        // `notify_one` keeps a permit, so a job still waiting for a slot stops
        // as soon as it starts.
        j.cancel.notify_one();
        Ok(())
    }

    fn insert(&self, owner: &str, kind: &str, dir: PathBuf, batch: usize) -> String {
        let (id, seq) = self.next_id(kind);
        let mut jobs = self.jobs.lock().unwrap();
        jobs.insert(
            id.clone(),
            Job {
                id: id.clone(),
                owner: owner.to_string(),
                kind: kind.to_string(),
                status: "running",
                log: String::new(),
                result: None,
                error: None,
                created_unix: now_unix(),
                seq,
                tracks: None,
                spectra: None,
                dir,
                batch,
                cancel: Arc::default(),
                stoppable: false,
            },
        );
        Self::evict_terminal(&mut jobs, self.history_cap);
        id
    }

    /// Several jobs run by ONE process, `srtc mc3d-batch`, which takes them in
    /// order and shares what they have in common (reading a CAD model and the
    /// physics library is most of a short run). To a client each is a job like
    /// any other: its own log, result, folder and tracks, finishing as its turn
    /// ends. If one fails, those after it fail too. Returns the ids, in order.
    #[allow(clippy::too_many_arguments)]
    pub fn start_batch(
        &self,
        owner: &str,
        kind: &str,
        program: PathBuf,
        args: Vec<String>,
        env: Vec<(String, String)>,
        cwd: PathBuf,
        members: Vec<BatchMember>,
    ) -> Vec<String> {
        let n = members.len();
        let (mut ids, mut parsers) = (Vec::with_capacity(n), Vec::with_capacity(n));
        for m in members {
            ids.push(self.insert(owner, kind, m.dir, n));
            parsers.push(Some(m.parse));
        }
        let (reg, ids2) = (self.clone(), ids.clone());
        tokio::spawn(async move { reg.run_batch(ids2, program, args, env, cwd, parsers).await });
        ids
    }

    async fn run_batch(
        &self,
        ids: Vec<String>,
        program: PathBuf,
        args: Vec<String>,
        env: Vec<(String, String)>,
        cwd: PathBuf,
        mut parsers: Vec<Option<ResultParser>>,
    ) {
        let fail_all = |why: &str| ids.iter().for_each(|id| self.finish_fail(id, why));
        let _slot = match self.slots.clone().acquire_owned().await {
            Ok(permit) => permit,
            Err(_) => return fail_all("server is shutting down"),
        };
        let spawned = Command::new(&program)
            .args(&args)
            .envs(env)
            .current_dir(&cwd)
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .kill_on_drop(true)
            .spawn();
        let mut child = match spawned {
            Ok(c) => c,
            Err(e) => return fail_all(&format!("failed to spawn {}: {e}", program.display())),
        };

        // Each stream says for itself which run its lines belong to.
        let (reg, out_ids, stdout) = (self.clone(), ids.clone(), child.stdout.take());
        let out_task = tokio::spawn(async move {
            let Some(s) = stdout else { return };
            let mut lines = BufReader::new(s).lines();
            let mut now = 0;
            while let Ok(Some(line)) = lines.next_line().await {
                if let Some((k, _)) = batch_mark(&line) {
                    now = k.min(out_ids.len() - 1);
                }
                reg.append(&out_ids[now], &format!("{line}\n"));
            }
        });
        // Results are collected from here: a run's files are written before it is
        // marked done, and errors come out on this stream.
        let mut now = 0;
        if let Some(s) = child.stderr.take() {
            let mut lines = BufReader::new(s).lines();
            while let Ok(Some(line)) = lines.next_line().await {
                let mark = batch_mark(&line).filter(|(k, _)| *k < ids.len());
                if let Some((k, _)) = mark {
                    now = k;
                }
                self.append(&ids[now], &format!("{line}\n"));
                if let Some((k, true)) = mark {
                    match parsers[k].take().map(|parse| parse()) {
                        Some(Ok(v)) => self.finish_ok(&ids[k], v),
                        Some(Err(e)) => {
                            self.finish_fail(&ids[k], &format!("parsing result: {e:#}"))
                        }
                        None => {}
                    }
                }
            }
        }
        let status = child.wait().await;
        let _ = out_task.await;

        // Whatever has no result by now never will have.
        let left: Vec<&String> = ids
            .iter()
            .zip(&parsers)
            .filter_map(|(id, p)| p.is_some().then_some(id))
            .collect();
        let Some((failed, after)) = left.split_first() else {
            return;
        };
        let ended = match status {
            Ok(st) => format!("srtc exited early ({st})"),
            Err(e) => format!("waiting on srtc: {e}"),
        };
        let reason = self.last_error_lines(failed);
        let msg = if reason.is_empty() {
            ended
        } else {
            format!("{ended}: {reason}")
        };
        self.finish_fail(failed, &msg);
        for id in after {
            self.finish_fail(
                id,
                &format!("not run: an earlier run of the set failed: {msg}"),
            );
        }
    }

    async fn run(
        &self,
        id: String,
        program: PathBuf,
        args: Vec<String>,
        env: Vec<(String, String)>,
        cwd: PathBuf,
        parse: ResultParser,
        opts: RunOpts,
    ) {
        let cancel = self
            .jobs
            .lock()
            .unwrap()
            .get(&id)
            .map(|j| j.cancel.clone())
            .unwrap_or_default();
        // What the process is called in messages: `srtc`, `python3`.
        let name = program
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_else(|| "process".to_string());
        // Wait for a slot before spawning. The job is already visible as
        // "running", so a queued run shows up in the UI immediately rather than
        // looking like a lost request.
        let _slot = match self.slots.clone().acquire_owned().await {
            Ok(permit) => permit,
            Err(_) => {
                self.finish_fail(&id, "server is shutting down");
                return;
            }
        };
        self.append(
            &id,
            &format!("$ {} {}\n", program.display(), args.join(" ")),
        );
        let mut cmd = Command::new(&program);
        cmd.args(&args)
            .envs(env)
            .current_dir(&cwd)
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .kill_on_drop(true);
        #[cfg(unix)]
        if opts.stoppable {
            cmd.process_group(0);
        }

        let mut child = match cmd.spawn() {
            Ok(c) => c,
            Err(e) => {
                self.finish_fail(&id, &format!("failed to spawn {}: {e}", program.display()));
                return;
            }
        };

        let stdout = child.stdout.take();
        let stderr = child.stderr.take();
        let (r1, i1) = (self.clone(), id.clone());
        let out_task = tokio::spawn(async move {
            if let Some(s) = stdout {
                let mut lines = BufReader::new(s).lines();
                while let Ok(Some(line)) = lines.next_line().await {
                    r1.append(&i1, &format!("{line}\n"));
                }
            }
        });
        let (r2, i2) = (self.clone(), id.clone());
        let err_task = tokio::spawn(async move {
            if let Some(s) = stderr {
                let mut lines = BufReader::new(s).lines();
                while let Ok(Some(line)) = lines.next_line().await {
                    r2.append(&i2, &format!("{line}\n"));
                }
            }
        });

        let pid = child.id();
        let deadline = async {
            match opts.timeout {
                Some(t) => tokio::time::sleep(t).await,
                None => std::future::pending().await,
            }
        };
        let stopped = tokio::select! {
            _ = child.wait() => None,
            _ = cancel.notified(), if opts.stoppable => Some("stopped by the user".to_string()),
            _ = deadline => Some(format!(
                "stopped: it ran longer than the limit of {} s",
                opts.timeout.map(|t| t.as_secs()).unwrap_or(0)
            )),
        };
        if stopped.is_some() {
            #[cfg(unix)]
            if let (true, Some(pid)) = (opts.stoppable, pid) {
                kill_group(pid).await;
            }
            let _ = child.kill().await;
        }
        let _ = pid;
        let status = child.wait().await;
        if let Some(why) = stopped {
            // The readers end when every holder of the pipes has gone; a process
            // the job left behind in another group must not hold this job open.
            let _ = tokio::time::timeout(std::time::Duration::from_secs(5), async {
                let _ = tokio::join!(out_task, err_task);
            })
            .await;
            self.finish_fail(&id, &why);
            return;
        }
        let _ = tokio::join!(out_task, err_task);

        match status {
            Ok(st) if st.success() => match parse() {
                Ok(v) => self.finish_ok(&id, v),
                Err(e) => self.finish_fail(&id, &format!("parsing result: {e:#}")),
            },
            Ok(st) => {
                // The generic exit code is useless on its own — surface the tail of the
                // captured srtc output (stderr) so the real cause reaches the client.
                let reason = self.last_error_lines(&id);
                let msg = if reason.is_empty() {
                    format!("{name} exited unsuccessfully ({st})")
                } else {
                    format!("{name} exited unsuccessfully ({st}): {reason}")
                };
                self.finish_fail(&id, &msg);
            }
            Err(e) => self.finish_fail(&id, &format!("waiting on {name}: {e}")),
        }
    }

    fn append(&self, id: &str, s: &str) {
        let mut jobs = self.jobs.lock().unwrap();
        if let Some(j) = jobs.get_mut(id) {
            j.log.push_str(s);
            if j.log.len() > LOG_CAP {
                let mut cut = j.log.len() - LOG_CAP;
                while !j.log.is_char_boundary(cut) {
                    cut += 1;
                }
                j.log.drain(..cut);
            }
        }
    }

    /// The last few meaningful log lines — the actual srtc error message (anyhow prints
    /// `Error: <context>: <cause>` to stderr). Skips the command echo and the progress
    /// table so the reason isn't buried. Empty when there's nothing useful.
    fn last_error_lines(&self, id: &str) -> String {
        let jobs = self.jobs.lock().unwrap();
        let Some(j) = jobs.get(id) else {
            return String::new();
        };
        let mut lines: Vec<&str> = j
            .log
            .lines()
            .map(str::trim)
            .filter(|l| !l.is_empty() && !l.starts_with("$ "))
            .collect();
        // Prefer an explicit `Error:`/`panic` line if present.
        if let Some(pos) = lines.iter().rposition(|l| {
            l.starts_with("Error:") || l.contains("panicked") || l.starts_with("error:")
        }) {
            return lines[pos..].join(" ").chars().take(600).collect();
        }
        // Otherwise fall back to the last couple of lines.
        let start = lines.len().saturating_sub(2);
        lines.drain(..start);
        lines.join(" ").chars().take(600).collect()
    }

    fn finish_ok(&self, id: &str, v: Value) {
        let mut jobs = self.jobs.lock().unwrap();
        if let Some(j) = jobs.get_mut(id) {
            j.status = "done";
            j.result = Some(v);
        }
        Self::evict_terminal(&mut jobs, self.history_cap);
    }

    fn finish_fail(&self, id: &str, e: &str) {
        let mut jobs = self.jobs.lock().unwrap();
        if let Some(j) = jobs.get_mut(id) {
            j.status = "failed";
            j.error = Some(e.to_string());
            j.log.push_str(&format!("\n[error] {e}\n"));
        }
        Self::evict_terminal(&mut jobs, self.history_cap);
    }
}

/// How far a `srtc dose-depth-curve` run has got, read from what it prints:
/// `tables` physics-table loads begun (one per source, several seconds each, and
/// most of a short run), then `done` of `total` shield thicknesses. `total` is null
/// until the tables are in. Counted over the whole log rather than the tail the
/// client gets, which a long ladder overruns.
fn curve_progress(log: &str) -> Value {
    let mut tables = 0;
    let mut done = 0;
    let mut total = None;
    for line in log.lines() {
        if line.contains("cross-section library ready") {
            tables += 1;
        } else if line.starts_with("srtc dose-depth-curve:") {
            total = line
                .split(" depths in ")
                .next()
                .and_then(|head| head.rsplit(' ').next())
                .and_then(|n| n.parse::<u64>().ok());
        } else if line.contains(" g/cm²)  total ") {
            done += 1;
        }
    }
    json!({ "tables": tables, "done": done, "total": total })
}

fn now_unix() -> u64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Owner used by tests that are not about ownership.
    const OWNER: &str = "test-owner";

    #[test]
    fn curve_progress_counts_thicknesses_not_sources() {
        let mut log = String::from(
            "$ srtc --histories-per-bin 2000 dose-depth-curve --material aluminum\n\
             srtc: pointwise cross-section library ready at /data/jendl-5\n",
        );
        assert_eq!(
            curve_progress(&log),
            json!({ "tables": 1, "done": 0, "total": null })
        );
        log.push_str(
            "srtc: pointwise cross-section library ready at /data/jendl-5\n\
             srtc dose-depth-curve: 2 source(s) [proton+electron], 22 depths in ALUMINUM, 2000 histories/bin\n\
             \x20    0.00 mm    proton  6.6162e0 rad/day\n\
             \x20    0.00 mm  electron  2.5460e6 rad/day\n\
             \x20    0.00 mm  (0.000 g/cm²)  total 2.5460e6 rad/day\n\
             \x20    0.05 mm    proton  2.2770e0 rad/day\n",
        );
        assert_eq!(
            curve_progress(&log),
            json!({ "tables": 2, "done": 1, "total": 22 })
        );
    }

    /// `curve_progress` reads the engine's own messages; reword one there and the
    /// progress bar would silently stop moving.
    #[test]
    fn curve_progress_matches_what_the_engine_prints() {
        let main = include_str!("../../../src/main.rs");
        assert!(main.contains("\"srtc dose-depth-curve: {} source(s) [{}], {} depths in {mat}"));
        assert!(main.contains("({depth_g_cm2:.3} g/cm²)  total {total:.4e}"));
        let library = include_str!("../../../srtc-data/src/evaluated.rs");
        assert!(library.contains("cross-section library ready"));
    }

    /// Insert a running job directly (no subprocess), same shape as `start_with_env`.
    fn insert_running(reg: &JobRegistry, kind: &str) -> String {
        insert_running_for(reg, OWNER, kind)
    }

    fn insert_running_for(reg: &JobRegistry, owner: &str, kind: &str) -> String {
        let (id, seq) = reg.next_id(kind);
        let mut jobs = reg.jobs.lock().unwrap();
        jobs.insert(
            id.clone(),
            Job {
                id: id.clone(),
                owner: owner.to_string(),
                kind: kind.to_string(),
                status: "running",
                log: String::new(),
                result: None,
                error: None,
                created_unix: now_unix(),
                seq,
                tracks: None,
                spectra: None,
                dir: PathBuf::new(),
                batch: 1,
                cancel: Arc::default(),
                stoppable: false,
            },
        );
        JobRegistry::evict_terminal(&mut jobs, reg.history_cap);
        id
    }

    fn ids(reg: &JobRegistry) -> Vec<String> {
        let mut v: Vec<String> = reg.jobs.lock().unwrap().keys().cloned().collect();
        v.sort();
        v
    }

    #[test]
    fn terminal_jobs_beyond_cap_evicted_oldest_first() {
        let reg = JobRegistry::with_history_cap(3);
        let jobs: Vec<String> = (0..5).map(|_| insert_running(&reg, "run")).collect();
        for id in &jobs {
            reg.finish_ok(id, json!({"ok": true}));
        }
        // Cap 3: the two oldest terminal jobs are gone, three newest remain.
        // Compared against the ids actually issued rather than literals — ids
        // carry a random suffix so they cannot be guessed or reused.
        let mut expected = jobs[2..].to_vec();
        expected.sort();
        assert_eq!(ids(&reg), expected);
        assert!(reg.snapshot(&jobs[0], 0, OWNER).is_none());
        assert!(reg.snapshot(&jobs[4], 0, OWNER).is_some());
    }

    /// Job ids come from a per-process counter and are handed to the browser, so
    /// the only thing standing between one user and another user's run log,
    /// results and particle tracks is this ownership check.
    #[test]
    fn one_users_job_is_invisible_to_another() {
        let reg = JobRegistry::with_history_cap(10);
        let mine = insert_running_for(&reg, "alice", "run");
        let theirs = insert_running_for(&reg, "bob", "run");

        assert!(reg.snapshot(&mine, 0, "alice").is_some());
        assert!(
            reg.snapshot(&theirs, 0, "alice").is_none(),
            "bob's job leaked to alice"
        );
        // Everything a job can hold exists, for its owner only.
        reg.set_spectra(&theirs, PathBuf::from("/runs/bob/tally.json"));
        reg.set_tracks(
            &theirs,
            TrackDump {
                path: PathBuf::from("/runs/bob/tracks.h5"),
                per_type: 10,
                adjoint: true,
            },
        );
        assert!(reg.tracks(&theirs, "bob").is_some());
        assert!(reg.tracks(&theirs, "alice").is_none());
        assert!(reg.spectra(&theirs, "bob").is_some());
        assert!(reg.spectra(&theirs, "alice").is_none());
        assert!(reg.dir(&theirs, "bob").is_some());
        assert!(reg.dir(&theirs, "alice").is_none());
        assert_eq!(reg.cancel(&theirs, "alice"), Err("no such job"));

        let alice_ids: Vec<String> = reg
            .list("alice")
            .iter()
            .map(|j| j["id"].as_str().unwrap().to_string())
            .collect();
        assert_eq!(
            alice_ids,
            vec![mine],
            "listing must not show another user's jobs"
        );
    }

    /// Ids must not repeat across restarts: the counter alone starts again at 1,
    /// so a stale bookmark would resolve to somebody else's later run.
    #[test]
    fn ids_are_unguessable_and_do_not_repeat_across_registries() {
        let a = JobRegistry::with_history_cap(10);
        let b = JobRegistry::with_history_cap(10);
        let first_a = insert_running(&a, "run");
        let first_b = insert_running(&b, "run");
        assert_ne!(
            first_a, first_b,
            "a fresh registry must not reissue the same id"
        );
        // 6 random bytes: enough that an id cannot be guessed.
        let suffix = first_a.strip_prefix("run-0001-").expect("id prefix");
        assert_eq!(suffix.len(), 12, "{first_a}");
        assert!(suffix.chars().all(|c| c.is_ascii_hexdigit()), "{first_a}");
    }

    #[test]
    fn running_jobs_never_evicted_even_over_cap() {
        let reg = JobRegistry::with_history_cap(2);
        let running: Vec<String> = (0..5).map(|_| insert_running(&reg, "run")).collect();
        // No terminal jobs yet: nothing may be evicted despite being over cap.
        assert_eq!(ids(&reg).len(), 5);

        // Finish the three oldest; cap 2 evicts the oldest terminal one, but the
        // two still-running jobs are untouched.
        for id in &running[..3] {
            reg.finish_fail(id, "boom");
        }
        let remaining = ids(&reg);
        assert!(
            !remaining.contains(&running[0]),
            "oldest terminal must be evicted"
        );
        assert!(remaining.contains(&running[1]) && remaining.contains(&running[2]));
        assert!(
            remaining.contains(&running[3]) && remaining.contains(&running[4]),
            "running jobs must never be evicted"
        );
    }

    #[test]
    fn eviction_also_runs_on_insert() {
        let reg = JobRegistry::with_history_cap(1);
        let a = insert_running(&reg, "run");
        let b = insert_running(&reg, "run");
        // Ended without `finish_*`, which would already have trimmed them.
        for j in reg.jobs.lock().unwrap().values_mut() {
            j.status = "done";
        }
        assert_eq!(ids(&reg).len(), 2);
        let c = reg.insert(OWNER, "run", PathBuf::from("."), 1);
        assert!(reg.snapshot(&a, 0, OWNER).is_none());
        assert!(reg.snapshot(&b, 0, OWNER).is_some());
        assert!(reg.snapshot(&c, 0, OWNER).is_some());
        assert_eq!(ids(&reg).len(), 2);
    }

    #[test]
    fn batch_marks_are_read_and_nothing_else_is() {
        assert_eq!(batch_mark("[mc3d-batch] run 1/6 start"), Some((0, false)));
        assert_eq!(batch_mark("[mc3d-batch] run 6/6 done"), Some((5, true)));
        assert_eq!(batch_mark("[mc3d-batch] run 0/6 done"), None);
        assert_eq!(batch_mark("[mc3d] wrote tally"), None);
    }

    /// Run `script` as a three-run batch and wait for every job to end.
    async fn batch_of_three(script: &str) -> Vec<Value> {
        // A cap below the batch size: its results must survive all the same.
        let reg = JobRegistry::with_history_cap(1);
        let members = (0..3)
            .map(|k| BatchMember {
                dir: std::env::temp_dir(),
                parse: Box::new(move || Ok(json!({ "run": k }))),
            })
            .collect();
        let ids = reg.start_batch(
            "me",
            "adjoint_point",
            "/bin/sh".into(),
            vec!["-c".into(), script.into()],
            Vec::new(),
            std::env::temp_dir(),
            members,
        );
        for _ in 0..500 {
            let jobs: Vec<Value> = ids
                .iter()
                .map(|id| reg.snapshot(id, 4096, "me").expect("job kept"))
                .collect();
            if jobs.iter().all(|j| j["status"] != "running") {
                return jobs;
            }
            tokio::time::sleep(std::time::Duration::from_millis(10)).await;
        }
        panic!("batch did not finish");
    }

    #[tokio::test]
    async fn each_run_of_a_batch_is_its_own_job() {
        let jobs = batch_of_three(
            "for k in 1 2 3; do echo \"[mc3d-batch] run $k/3 start\" >&2; \
             echo \"group $k\" >&2; echo \"[mc3d-batch] run $k/3 done\" >&2; done",
        )
        .await;
        for (k, j) in jobs.iter().enumerate() {
            assert_eq!(j["status"], "done", "{j}");
            assert_eq!(j["result"]["run"], k);
            let log = j["log_tail"].as_str().unwrap();
            assert!(log.contains(&format!("group {}", k + 1)), "{log}");
            assert_eq!(log.matches("group").count(), 1, "{log}");
        }
    }

    #[tokio::test]
    async fn a_failed_run_keeps_the_results_before_it_and_fails_those_after() {
        let jobs = batch_of_three(
            "echo '[mc3d-batch] run 1/3 start' >&2; echo '[mc3d-batch] run 1/3 done' >&2; \
             echo '[mc3d-batch] run 2/3 start' >&2; echo 'Error: no such region' >&2; exit 1",
        )
        .await;
        assert_eq!(jobs[0]["status"], "done");
        for j in &jobs[1..] {
            assert_eq!(j["status"], "failed");
            assert!(j["error"].as_str().unwrap().contains("no such region"));
        }
        assert!(jobs[2]["error"].as_str().unwrap().starts_with("not run"));
    }

    #[test]
    fn history_cap_env_override() {
        // `new()` reads SRTC_JOB_HISTORY_CAP once at construction.
        std::env::set_var("SRTC_JOB_HISTORY_CAP", "2");
        let reg = JobRegistry::new();
        assert_eq!(reg.history_cap, 2);
        std::env::remove_var("SRTC_JOB_HISTORY_CAP");
        let reg = JobRegistry::new();
        assert_eq!(reg.history_cap, DEFAULT_JOB_HISTORY_CAP);
    }
}
