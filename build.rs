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
/// `-dirty` suffix when the working tree has uncommitted changes, and falls back to
/// `"unknown"` when git or the repository is unavailable (CI tarballs, vendored builds).
fn emit_git_commit() {
    // Rebuild the stamp whenever HEAD moves or the index changes. Ask git where
    // they are: in a linked worktree `.git` is a file, and a literal
    // `.git/HEAD` never exists, which cargo reads as "always stale" — every
    // `cargo test --test X` then recompiled the crate (~30 s a suite).
    for name in ["HEAD", "index"] {
        if let Some(path) = git_output(&["rev-parse", "--path-format=absolute", "--git-path", name])
        {
            if std::path::Path::new(&path).exists() {
                println!("cargo:rerun-if-changed={path}");
            }
        }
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

    let dirty = git_output(&["status", "--porcelain"])
        .map(|s| !s.is_empty())
        .unwrap_or(false);

    let stamp = if dirty {
        format!("{commit}-dirty")
    } else {
        commit
    };
    println!("cargo:rustc-env=SRTC_GIT_COMMIT={stamp}");
}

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
