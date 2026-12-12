// Bakes provenance into the viewer binary: which commit built it, and when.
//
// `/api/health` reports both, the frontend displays them and watches `git_commit`
// across polls so a browser tab left open across a redeploy prompts for a reload
// instead of silently driving an older server. Without this a stale process and a
// fresh one are indistinguishable from the outside — which is exactly how a viewer
// ran for two days against a binary that had since been rebuilt.
//
// The image build cannot read git: `.dockerignore` excludes `.git/` from the build
// context. The Dockerfile therefore passes SRTC_GIT_COMMIT as a build arg, and the
// env override below takes precedence over the (absent) repository.
use std::process::Command;

fn main() {
    // Restamp when HEAD moves or a compiled source changes — not on the index,
    // which `git status` rewrites mid-build (see the main crate's `build.rs`).
    // Paths come from git, so a linked worktree (where `.git` is a file) works.
    let mut refs = vec!["HEAD".to_string(), "packed-refs".to_string()];
    if let Some(branch) = git(&["symbolic-ref", "-q", "HEAD"]) {
        refs.push(branch);
    }
    for name in &refs {
        if let Some(path) = git(&["rev-parse", "--path-format=absolute", "--git-path", name]) {
            if std::path::Path::new(&path).exists() {
                println!("cargo:rerun-if-changed={path}");
            }
        }
    }
    for src in STAMP_SOURCES {
        println!("cargo:rerun-if-changed={src}");
    }
    println!("cargo:rerun-if-env-changed=SRTC_GIT_COMMIT");

    println!("cargo:rustc-env=SRTC_GIT_COMMIT={}", git_commit());
    println!("cargo:rustc-env=SRTC_BUILT_AT={}", built_at());
    println!(
        "cargo:rustc-env=SRTC_XS_SOURCE_VERSION={}",
        xs_source_version()
    );
}

/// The cross-section source digest this server EXPECTS the mounted physics library
/// to carry. `srtc` stamps the libraries it writes with the same digest, computed by
/// the same script, so an old data volume under a new deployment is detectable
/// instead of silently producing wrong physics.
///
/// Unlike the main crate this cannot fall back to a repository at runtime — the
/// runtime image has no sources — so the value is fixed here at build time.
fn xs_source_version() -> String {
    println!("cargo:rerun-if-env-changed=SRTC_XS_SOURCE_VERSION");
    println!("cargo:rerun-if-changed=../../srtc-data/src");
    println!("cargo:rerun-if-changed=../../data/manifests");
    println!("cargo:rerun-if-changed=../../data/compendium");
    println!("cargo:rerun-if-changed=../../data/reference/isotopes.csv");
    println!("cargo:rerun-if-changed=../../data/reference/stopping");
    println!("cargo:rerun-if-changed=../../data/reference/hadron_he");
    println!("cargo:rerun-if-changed=../../data/reference/ion_frag");
    println!("cargo:rerun-if-changed=../../data/evaluations.json");

    if let Ok(explicit) = std::env::var("SRTC_XS_SOURCE_VERSION") {
        let explicit = explicit.trim();
        if !explicit.is_empty() {
            return explicit.to_string();
        }
    }
    let script =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../scripts/data_version.sh");
    Command::new("bash")
        .arg(script)
        .output()
        .ok()
        .filter(|out| out.status.success())
        .map(|out| String::from_utf8_lossy(&out.stdout).trim().to_string())
        .filter(|v| !v.is_empty())
        .unwrap_or_else(|| "unknown".to_string())
}

/// Short commit that produced this binary, `-dirty` when the tree had uncommitted
/// changes. Mirrors the main crate's `emit_git_commit` so the two binaries that
/// ship together (`srtc-viewer` and the `srtc` it subprocesses) stamp alike.
fn git_commit() -> String {
    if let Ok(explicit) = std::env::var("SRTC_GIT_COMMIT") {
        let explicit = explicit.trim();
        if !explicit.is_empty() {
            return explicit.to_string();
        }
    }

    let commit = match git(&["rev-parse", "--short=12", "HEAD"]) {
        Some(hash) if !hash.is_empty() => hash,
        _ => return "unknown".to_string(),
    };
    // `--no-optional-locks`: report without refreshing (rewriting) the index.
    let mut status = vec!["--no-optional-locks", "status", "--porcelain", "--"];
    status.extend(STAMP_SOURCES);
    let dirty = git(&status).map(|s| !s.is_empty()).unwrap_or(false);
    if dirty {
        format!("{commit}-dirty")
    } else {
        commit
    }
}

/// What compiles into the viewer (relative to this crate): the `-dirty` stamp is
/// about these, not about docs or test output.
const STAMP_SOURCES: [&str; 9] = [
    "src",
    "migrations",
    "build.rs",
    "Cargo.toml",
    "../geometry",
    "../../srtc-data",
    "../../Cargo.toml",
    "../../Cargo.lock",
    "../../rust-toolchain.toml",
];

/// UTC build time, ISO-8601. Falls back to epoch seconds where `date` is missing,
/// and to "unknown" rather than failing the build — provenance is diagnostic.
fn built_at() -> String {
    let iso = Command::new("date")
        .args(["-u", "+%Y-%m-%dT%H:%M:%SZ"])
        .output()
        .ok()
        .filter(|out| out.status.success())
        .map(|out| String::from_utf8_lossy(&out.stdout).trim().to_string())
        .filter(|s| !s.is_empty());
    if let Some(iso) = iso {
        return iso;
    }
    std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs().to_string())
        .unwrap_or_else(|_| "unknown".to_string())
}

fn git(args: &[&str]) -> Option<String> {
    let out = Command::new("git")
        .args(args)
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .output()
        .ok()?;
    if !out.status.success() {
        return None;
    }
    Some(String::from_utf8_lossy(&out.stdout).trim().to_string())
}
