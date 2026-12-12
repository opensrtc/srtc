use std::process::Command;

fn main() {
    emit_git_commit();
    emit_xs_source_version();

    println!("cargo:rerun-if-changed=data/manifests/build.toml");
    println!("cargo:rerun-if-changed=data/compendium");
    println!("cargo:rerun-if-changed=data/fixtures");
    println!("cargo:rerun-if-changed=data/xs_sample");
    println!("cargo:rerun-if-changed=data/reference/isotopes.csv");
    println!("cargo:rerun-if-changed=data/reference/stopping");
    println!("cargo:rerun-if-changed=data/reference/hadron_he");
    println!("cargo:rerun-if-changed=data/reference/ion_frag");
    println!("cargo:rerun-if-changed=data/evaluations.json");
    println!("cargo:rerun-if-changed=srtc-data");

    println!("cargo:rerun-if-env-changed=SRTC_REQUIRE_DATA");
    if std::env::var("SRTC_SKIP_DATA_BUILD").is_ok() {
        return;
    }

    let repo = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let manifest = repo.join("data/manifests/build.toml");
    if let Err(err) = srtc_data::build_all(repo, &manifest) {
        // The root library needs evaluated nuclear data (photon, hadronic) for
        // every material — none is borrowed or synthesized — and a fresh clone has
        // none until scripts/fetch_physics_data.sh fetches it. The binary does not
        // depend on this library, so failing the whole build here made a cold
        // `cargo build` impossible. Warn instead; SRTC_REQUIRE_DATA=1 (CI's
        // data-carrying jobs) keeps it fatal so a real library-build bug still fails.
        if std::env::var("SRTC_REQUIRE_DATA").is_ok_and(|v| v == "1") {
            panic!("physics library build failed: {err:#}");
        }
        println!("cargo:warning=root physics library (data/processed) not built: {err:#}");
        println!(
            "cargo:warning=the srtc binary is unaffected; build a real library with \
             ./scripts/fetch_physics_data.sh (the examples use data/processed/jendl-5)"
        );
    }
}

/// Bake the cross-section source digest into `SRTC_XS_SOURCE_VERSION`, so every
/// physics library this binary writes records the code that produced it (see
/// `provenance::write_data_stamp`) and any server reading that library can tell
/// whether it predates the cross-section code now in use.
///
/// `scripts/data_version.sh` owns the digest; both this crate and viewer-server call
/// it so the producer and the consumer cannot drift apart. "unknown" when it cannot
/// run — provenance is diagnostic and must not fail a build.
fn emit_xs_source_version() {
    println!("cargo:rerun-if-env-changed=SRTC_XS_SOURCE_VERSION");
    let version = std::env::var("SRTC_XS_SOURCE_VERSION")
        .ok()
        .map(|v| v.trim().to_string())
        .filter(|v| !v.is_empty())
        .or_else(|| {
            let repo = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
            let out = Command::new("bash")
                .arg(repo.join("scripts/data_version.sh"))
                .output()
                .ok()?;
            if !out.status.success() {
                return None;
            }
            let v = String::from_utf8_lossy(&out.stdout).trim().to_string();
            (!v.is_empty()).then_some(v)
        })
        .unwrap_or_else(|| "unknown".to_string());
    println!("cargo:rustc-env=SRTC_XS_SOURCE_VERSION={version}");
}

/// Bake the git commit that produced this binary into `SRTC_GIT_COMMIT` so every
/// comparison and run artifact can be tied back to the exact code state. Records a
/// `-dirty` suffix when a file that compiles into the binary ([`STAMP_SOURCES`])
/// has uncommitted changes, and falls back to `"unknown"` when git or the
/// repository is unavailable (CI tarballs, vendored builds).
fn emit_git_commit() {
    // Restamp when HEAD moves (checkout, commit, reset) or a compiled source
    // changes — never on the index. Until 2026-12-05 this watched `.git/index`,
    // and the `git status` below rewrites the index while the build runs, so
    // the next cargo call always found it newer than the build and recompiled
    // the whole crate (~30 s each; the physics tier makes ~40 such calls).
    // Any git command after a test wrote a tracked file did the same.
    //
    // Ask git where HEAD, the branch ref and packed-refs live: in a linked
    // worktree `.git` is a file, a literal `.git/HEAD` never exists, and cargo
    // reads a missing path as "always stale".
    let mut refs = vec!["HEAD".to_string(), "packed-refs".to_string()];
    if let Some(branch) = git_output(&["symbolic-ref", "-q", "HEAD"]) {
        refs.push(branch);
    }
    for name in &refs {
        if let Some(path) = git_output(&["rev-parse", "--path-format=absolute", "--git-path", name])
        {
            if std::path::Path::new(&path).exists() {
                println!("cargo:rerun-if-changed={path}");
            }
        }
    }
    for src in STAMP_SOURCES {
        println!("cargo:rerun-if-changed={src}");
    }
    println!("cargo:rerun-if-env-changed=SRTC_GIT_COMMIT");

    // Allow an explicit override (useful for reproducible/vendored builds).
    if let Ok(explicit) = std::env::var("SRTC_GIT_COMMIT") {
        if !explicit.trim().is_empty() {
            println!("cargo:rustc-env=SRTC_GIT_COMMIT={}", explicit.trim());
            return;
        }
    }

    let short = git_output(&["rev-parse", "--short=12", "HEAD"]);
    let commit = match short {
        Some(hash) if !hash.is_empty() => hash,
        _ => {
            println!("cargo:rustc-env=SRTC_GIT_COMMIT=unknown");
            return;
        }
    };

    // `--no-optional-locks`: report without refreshing (rewriting) the index.
    let mut status = vec!["--no-optional-locks", "status", "--porcelain", "--"];
    status.extend(STAMP_SOURCES);
    let dirty = git_output(&status).map(|s| !s.is_empty()).unwrap_or(false);

    let stamp = if dirty {
        format!("{commit}-dirty")
    } else {
        commit
    };
    println!("cargo:rustc-env=SRTC_GIT_COMMIT={stamp}");
}

/// What compiles into this crate's binaries: the `-dirty` stamp is about these,
/// not about docs, test output or the ledger.
const STAMP_SOURCES: [&str; 7] = [
    "src",
    "build.rs",
    "Cargo.toml",
    "Cargo.lock",
    "rust-toolchain.toml",
    "crates/geometry",
    "srtc-data",
];

fn git_output(args: &[&str]) -> Option<String> {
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
