//! `srtc worker`: one process that runs many commands and loads each physics
//! library once.
//!
//! A run that starts as its own process reads its libraries before the first
//! history, about 4 s for a small adjoint model on the standard JENDL-5 library.
//! A script that makes hundreds of short runs (a sweep, repeated seeds, a
//! detector grid moved step by step) spends most of its time there. The worker
//! turns on the per-process library cache (`srtc_rs::library_cache`) and then
//! serves requests in turn, so only the first run that needs a library, or a
//! material of the multigroup file, pays for reading it.
//!
//! Protocol, one JSON object per line each way:
//!
//! ```text
//! -> {"args": ["detector-report", "--config", "config.toml"], "cwd": "/run/1",
//!     "stdout": "/run/1/stdout.txt", "stderr": "/run/1/stderr.txt"}
//! <- {"returncode": 0}
//! ```
//!
//! `args` is what follows `srtc` on a command line. `cwd` is the directory the
//! command runs in. `stdout` / `stderr` are files that receive what the command
//! prints; without one, that stream goes to the worker's standard error. The
//! answer is written when the command has finished, and `returncode` is the exit
//! status a separate `srtc <args>` would have had.
//!
//! What a caller must know:
//!
//! - Requests run one at a time. Start several workers to run several at once.
//! - A command that exits the process (a few of the `compare-*` harnesses do)
//!   ends the worker; the caller sees end-of-file instead of an answer.
//! - The material catalogue, including `SRTC_USER_MATERIALS_DIR`, is read once.
//!   Start a new worker after defining a material.
//! - A library that changes on disk is read again (the cache key holds every
//!   file's size and modification time), and the staleness and content checks
//!   run for every request, as they do for a separate process.
//! - A warning the engine prints once per process appears only in the output of
//!   the first request that raises it. Warnings carried in result files
//!   (`warnings` in the report and tally JSON) are written for every run.

use super::{missing_raw_data_hint, run_parsed, Cli, Command};
use anyhow::Result;

#[cfg(not(unix))]
pub(super) fn serve() -> Result<()> {
    anyhow::bail!("`srtc worker` needs a Unix system; run each command on its own instead")
}

#[cfg(unix)]
pub(super) fn serve() -> Result<()> {
    use anyhow::Context;
    use std::io::{BufRead, Write};
    use std::os::fd::FromRawFd;

    // Before anything loads: the cache reads this once.
    std::env::set_var("SRTC_LIBRARY_CACHE", "1");
    // Answers go to the stream this process was started with. Descriptor 1 is
    // then pointed at standard error, so nothing a command prints can land
    // among them.
    // SAFETY: `dup` and `dup2` on the process's own standard descriptors.
    let answers = unsafe { libc::dup(1) };
    anyhow::ensure!(answers >= 0, "duplicating standard output");
    anyhow::ensure!(
        unsafe { libc::dup2(2, 1) } >= 0,
        "redirecting standard output"
    );
    // SAFETY: `answers` was just created and is owned by nothing else.
    let mut answers = unsafe { std::fs::File::from_raw_fd(answers) };
    let home = std::env::current_dir().context("reading the working directory")?;
    let sticky = ["SRTC_PROGRESS", "SRTC_BUILD_MISSING"].map(|k| (k, std::env::var_os(k)));

    for line in std::io::stdin().lock().lines() {
        let line = line.context("reading a request")?;
        if line.trim().is_empty() {
            continue;
        }
        let returncode = match serde_json::from_str::<Request>(&line) {
            Ok(request) => run_request(&request),
            Err(err) => {
                eprintln!("srtc worker: not a request ({err}): {line}");
                2
            }
        };
        // Global options that a command turns into environment variables must
        // not carry over to the next request.
        for (key, before) in &sticky {
            match before {
                Some(value) => std::env::set_var(key, value),
                None => std::env::remove_var(key),
            }
        }
        std::env::set_current_dir(&home).ok();
        writeln!(
            answers,
            "{}",
            serde_json::json!({ "returncode": returncode })
        )
        .and_then(|()| answers.flush())
        .context("writing an answer")?;
    }
    Ok(())
}

#[cfg(unix)]
#[derive(serde::Deserialize)]
struct Request {
    args: Vec<String>,
    cwd: Option<std::path::PathBuf>,
    stdout: Option<std::path::PathBuf>,
    stderr: Option<std::path::PathBuf>,
}

/// Standard output and standard error pointed somewhere else until dropped.
#[cfg(unix)]
struct Redirected {
    saved: [(i32, i32); 2],
}

#[cfg(unix)]
impl Redirected {
    fn to(stdout: Option<&std::path::Path>, stderr: Option<&std::path::Path>) -> Result<Self> {
        use anyhow::Context;
        use std::os::fd::AsRawFd;
        let open = |path: Option<&std::path::Path>| -> Result<Option<std::fs::File>> {
            path.map(|p| {
                std::fs::File::create(p).with_context(|| format!("creating {}", p.display()))
            })
            .transpose()
        };
        let files = [(1, open(stdout)?), (2, open(stderr)?)];
        flush();
        let mut saved = [(-1, -1); 2];
        for (slot, (fd, file)) in saved.iter_mut().zip(&files) {
            if let Some(file) = file {
                // SAFETY: `fd` is a standard descriptor and `file` is open.
                let keep = unsafe { libc::dup(*fd) };
                anyhow::ensure!(keep >= 0, "duplicating descriptor {fd}");
                unsafe { libc::dup2(file.as_raw_fd(), *fd) };
                *slot = (*fd, keep);
            }
        }
        Ok(Self { saved })
    }
}

#[cfg(unix)]
impl Drop for Redirected {
    fn drop(&mut self) {
        flush();
        for (fd, keep) in self.saved {
            if keep >= 0 {
                // SAFETY: `keep` came from `dup` in `to` and is closed once.
                unsafe {
                    libc::dup2(keep, fd);
                    libc::close(keep);
                }
            }
        }
    }
}

#[cfg(unix)]
fn flush() {
    use std::io::Write;
    std::io::stdout().flush().ok();
    std::io::stderr().flush().ok();
}

/// Run one request and return the exit status a separate process would have had.
#[cfg(unix)]
fn run_request(request: &Request) -> i32 {
    use clap::Parser;
    let _streams = match Redirected::to(request.stdout.as_deref(), request.stderr.as_deref()) {
        Ok(streams) => streams,
        Err(err) => {
            eprintln!("srtc worker: {err:#}");
            return 2;
        }
    };
    if let Some(cwd) = &request.cwd {
        if let Err(err) = std::env::set_current_dir(cwd) {
            eprintln!("Error: cannot run in {}: {err}", cwd.display());
            return 1;
        }
    }
    let argv = std::iter::once("srtc").chain(request.args.iter().map(String::as_str));
    let cli = match Cli::try_parse_from(argv) {
        Ok(cli) => cli,
        Err(err) => {
            // Usage errors, and `--help` / `--version`, which clap reports the
            // same way with status 0.
            err.print().ok();
            return err.exit_code();
        }
    };
    if matches!(cli.command, Some(Command::Worker)) {
        eprintln!("Error: a worker does not start another worker");
        return 1;
    }
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| run_parsed(cli))) {
        Ok(Ok(())) => 0,
        Ok(Err(err)) => {
            if let Some(hint) = missing_raw_data_hint(&err) {
                eprintln!("{hint}");
            }
            // What `main` prints for a returned error.
            eprintln!("Error: {err:?}");
            1
        }
        // The panic message is already on standard error. 101 is Rust's own
        // status for a panic.
        Err(_) => 101,
    }
}
