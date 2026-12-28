//! `srtc worker` runs the commands it is sent and answers each with the exit
//! status a separate `srtc` would have had, with what the command printed in
//! the files the request names. Needs no physics library.

use std::io::{BufRead, BufReader, Write};
use std::path::Path;
use std::process::{Command, Stdio};

/// `srtc` without error backtraces: with `RUST_BACKTRACE` set, as hosted CI
/// sets it, an error prints the call stack, and the worker's has frames of its
/// own that a separate run's does not.
fn srtc() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_srtc"));
    command
        .env_remove("RUST_BACKTRACE")
        .env_remove("RUST_LIB_BACKTRACE");
    command
}

struct Worker {
    child: std::process::Child,
    answers: BufReader<std::process::ChildStdout>,
}

impl Worker {
    fn start() -> Self {
        let mut child = srtc()
            .arg("worker")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .expect("start srtc worker");
        let answers = BufReader::new(child.stdout.take().unwrap());
        Self { child, answers }
    }

    /// Send one line and return the returncode of the answer.
    fn send(&mut self, line: &str) -> i64 {
        let stdin = self.child.stdin.as_mut().unwrap();
        writeln!(stdin, "{line}").unwrap();
        stdin.flush().unwrap();
        let mut answer = String::new();
        self.answers.read_line(&mut answer).unwrap();
        let answer: serde_json::Value =
            serde_json::from_str(&answer).unwrap_or_else(|e| panic!("answer {answer:?}: {e}"));
        answer["returncode"].as_i64().expect("returncode")
    }

    fn run(&mut self, args: &[&str], dir: &Path, tag: &str) -> (i64, String, String) {
        let (out, err) = (
            dir.join(format!("{tag}.out")),
            dir.join(format!("{tag}.err")),
        );
        let request = serde_json::json!({
            "args": args, "cwd": dir, "stdout": out, "stderr": err,
        });
        let code = self.send(&request.to_string());
        let read = |p: &Path| std::fs::read_to_string(p).unwrap_or_default();
        (code, read(&out), read(&err))
    }
}

#[test]
fn worker_runs_each_request_as_a_separate_srtc_would() {
    let dir = tempfile::tempdir().expect("temp dir");
    let mut worker = Worker::start();

    // Standard output lands in the request's file, and only there.
    let (code, out, err) = worker.run(&["info", "--no-materials"], dir.path(), "info");
    assert_eq!(code, 0, "{err}");
    let info: serde_json::Value = serde_json::from_str(&out).expect("info JSON");
    assert_eq!(info["schema"], "srtc.info/1");

    // What a separate process prints is what the worker's request prints.
    let apart = srtc().args(["info", "--no-materials"]).output().unwrap();
    assert_eq!(String::from_utf8_lossy(&apart.stdout), out);

    // A command that fails: status 1 and the error text, and the worker lives.
    let (code, out, err) = worker.run(&["raytrace", "-i", "no/such/deck"], dir.path(), "bad");
    assert_eq!(code, 1);
    assert!(out.is_empty() && err.starts_with("Error: "), "{err}");
    let apart = srtc()
        .current_dir(dir.path())
        .args(["raytrace", "-i", "no/such/deck"])
        .output()
        .unwrap();
    assert_eq!(apart.status.code(), Some(1));
    assert_eq!(String::from_utf8_lossy(&apart.stderr), err);

    // A usage error is clap's status 2; a line that is no request is 2 as well.
    let (code, _, err) = worker.run(&["no-such-command"], dir.path(), "usage");
    assert_eq!(code, 2);
    assert!(err.contains("unrecognized subcommand"), "{err}");
    assert_eq!(worker.send("not json"), 2);
    let (code, _, err) = worker.run(&["worker"], dir.path(), "nested");
    assert_eq!(code, 1, "{err}");

    // A request is run in its own directory, and the next one is not left there.
    std::fs::write(dir.path().join("deck.txt"), "").unwrap();
    let (_, _, here) = worker.run(&["raytrace", "-i", "deck.txt"], dir.path(), "here");
    assert!(!here.contains("No such file"), "{here}");
    let other = tempfile::tempdir().unwrap();
    let (code, _, there) = worker.run(&["raytrace", "-i", "deck.txt"], other.path(), "there");
    assert_eq!(code, 1);
    assert!(there.contains("No such file"), "{there}");

    // Still answering after all of that; end of input ends it cleanly.
    let (code, again, _) = worker.run(&["info", "--no-materials"], dir.path(), "again");
    assert_eq!((code, again.as_str()), (0, out_of(&dir, "info").as_str()));
    drop(worker.child.stdin.take());
    assert!(worker.child.wait().unwrap().success());
}

fn out_of(dir: &tempfile::TempDir, tag: &str) -> String {
    std::fs::read_to_string(dir.path().join(format!("{tag}.out"))).unwrap()
}
