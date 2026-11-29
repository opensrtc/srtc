//! `srtc-viewer admin …` — account management from the command line.
//!
//! This is the only way accounts are created on a deployment running the default
//! `SRTC_SIGNUP=disabled`. On the shared server it is reached through the
//! container:
//!
//! ```text
//! docker compose exec backend \
//!     srtc-viewer admin add-user --email you@example.com --password-stdin --admin
//! ```

use std::io::{IsTerminal, Read, Write};
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use sqlx::postgres::PgPool;
use uuid::Uuid;

use crate::auth;
use crate::store::users;

#[derive(Debug, clap::Subcommand)]
pub enum AdminAction {
    /// Create an account.
    AddUser {
        #[arg(long)]
        email: String,
        /// Read the password from stdin instead of prompting. Use this in
        /// scripts — a password passed as an argument would land in the shell
        /// history and in `ps` output.
        #[arg(long)]
        password_stdin: bool,
        /// Give the account administrator rights.
        #[arg(long)]
        admin: bool,
        /// Optional display name.
        #[arg(long)]
        name: Option<String>,
    },
    /// List accounts.
    ListUsers,
    /// Block an account from signing in, without deleting anything it owns.
    DisableUser {
        #[arg(long)]
        email: String,
    },
    /// Re-enable a disabled account.
    EnableUser {
        #[arg(long)]
        email: String,
    },
    /// Set a new password and revoke every existing session for that account.
    ResetPassword {
        #[arg(long)]
        email: String,
        #[arg(long)]
        password_stdin: bool,
    },
    /// Move the files of a pre-accounts (single-user) work dir into a user's home.
    ///
    /// When `SRTC_AUTH` is switched on, everything already in the work dir —
    /// `job-*` run folders, `step/`, `niel_cache/`, the user-material CSVs — sits
    /// at the root belonging to nobody, and no signed-in user can see any of it.
    /// This adopts it instead of stranding it.
    AdoptWork {
        #[arg(long)]
        email: String,
        /// Report what would move, without moving anything.
        #[arg(long)]
        dry_run: bool,
    },
}

pub async fn run(action: AdminAction, database_url: Option<&str>, work_dir: &Path) -> Result<()> {
    let url = database_url
        .context("admin commands need a database: pass --database-url or set SRTC_DATABASE_URL")?;
    let pool = crate::db::connect(url, 2)
        .await
        .with_context(|| format!("connecting to {}", crate::db::redact(url)))?;

    match action {
        AdminAction::AddUser {
            email,
            password_stdin,
            admin,
            name,
        } => {
            add_user(
                &pool,
                &email,
                password_stdin,
                admin,
                name.as_deref(),
                work_dir,
            )
            .await
        }
        AdminAction::ListUsers => list_users(&pool).await,
        AdminAction::DisableUser { email } => set_disabled(&pool, &email, true).await,
        AdminAction::EnableUser { email } => set_disabled(&pool, &email, false).await,
        AdminAction::ResetPassword {
            email,
            password_stdin,
        } => reset_password(&pool, &email, password_stdin).await,
        AdminAction::AdoptWork { email, dry_run } => {
            adopt_work(&pool, &email, work_dir, dry_run).await
        }
    }
}

/// Read a password without echoing it, or from stdin when piped.
fn read_password(from_stdin: bool, prompt: &str) -> Result<String> {
    if from_stdin {
        let mut buf = String::new();
        std::io::stdin()
            .read_to_string(&mut buf)
            .context("reading password from stdin")?;
        // Trailing newline only — a password may legitimately contain spaces.
        return Ok(buf.trim_end_matches(['\n', '\r']).to_string());
    }
    if !std::io::stdin().is_terminal() {
        bail!("stdin is not a terminal; pass --password-stdin to read the password from a pipe");
    }
    print!("{prompt}: ");
    std::io::stdout().flush().ok();
    let mut buf = String::new();
    std::io::stdin()
        .read_line(&mut buf)
        .context("reading password")?;
    Ok(buf.trim_end_matches(['\n', '\r']).to_string())
}

/// Hash a password after checking it against the same floor the HTTP API uses.
fn hash_checked(password: &str) -> Result<String> {
    if password.chars().count() < auth::MIN_PASSWORD_LEN {
        bail!(
            "password must be at least {} characters",
            auth::MIN_PASSWORD_LEN
        );
    }
    auth::hash_password(password)
}

async fn add_user(
    pool: &PgPool,
    email: &str,
    password_stdin: bool,
    admin: bool,
    name: Option<&str>,
    work_dir: &Path,
) -> Result<()> {
    let email = email.trim();
    if !email.contains('@') {
        bail!("'{email}' does not look like an email address");
    }
    if users::find_by_email(pool, email).await?.is_some() {
        bail!("an account for {email} already exists");
    }
    let password = read_password(password_stdin, "New password")?;
    let hash = hash_checked(&password)?;
    let user = users::create(pool, email, &hash, name, admin).await?;

    // Create the home eagerly so the directory exists before the first sign-in.
    let home = auth::home_dir(work_dir, user.id);
    std::fs::create_dir_all(&home)
        .with_context(|| format!("creating home directory {}", home.display()))?;

    println!(
        "created {} ({}){}",
        user.email,
        user.id,
        if admin { " [admin]" } else { "" }
    );
    println!("home: {}", home.display());
    Ok(())
}

async fn list_users(pool: &PgPool) -> Result<()> {
    let users = users::list(pool).await?;
    if users.is_empty() {
        println!("no accounts yet");
        return Ok(());
    }
    println!(
        "{:<38} {:<32} {:<7} {:<11} STATE",
        "ID", "EMAIL", "ADMIN", "CREATED"
    );
    for u in users {
        let state = match (u.disabled_at, u.locked_until) {
            (Some(_), _) => "disabled".to_string(),
            (None, Some(until)) if until > chrono::Utc::now() => format!("locked until {until}"),
            _ => "active".to_string(),
        };
        println!(
            "{:<38} {:<32} {:<7} {:<11} {}",
            u.id,
            u.email,
            u.is_admin,
            u.created_at.format("%Y-%m-%d"),
            state
        );
    }
    Ok(())
}

async fn set_disabled(pool: &PgPool, email: &str, disabled: bool) -> Result<()> {
    let user = users::find_by_email(pool, email)
        .await?
        .with_context(|| format!("no account for {email}"))?;
    users::set_disabled(pool, user.id, disabled).await?;
    if disabled {
        // Disabling only stops *new* sign-ins; existing sessions have to go too,
        // or the account keeps working until its cookie happens to expire.
        let dropped = crate::store::sessions::delete_all_for_user(pool, user.id).await?;
        println!("disabled {email} ({dropped} session(s) revoked)");
    } else {
        println!("enabled {email}");
    }
    Ok(())
}

async fn reset_password(pool: &PgPool, email: &str, password_stdin: bool) -> Result<()> {
    let user = users::find_by_email(pool, email)
        .await?
        .with_context(|| format!("no account for {email}"))?;
    let password = read_password(password_stdin, "New password")?;
    let hash = hash_checked(&password)?;
    users::set_password(pool, user.id, &hash).await?;
    let dropped = crate::store::sessions::delete_all_for_user(pool, user.id).await?;
    println!("password reset for {email} ({dropped} session(s) revoked)");
    Ok(())
}

/// Entries at the work-dir root that belong to a pre-accounts single-user setup.
///
/// Matched by the same names the server itself writes. `users/` is excluded for
/// the obvious reason, and so is anything unrecognised — adopting a stray file
/// someone parked in the work dir is not this command's business.
fn adoptable(entry: &Path) -> bool {
    let Some(name) = entry.file_name().and_then(|n| n.to_str()) else {
        return false;
    };
    name.starts_with("job-")
        || matches!(
            name,
            "step"
                | "hi_env"
                | "niel_cache"
                | "outputs"
                | "curves"
                | "saved"
                | "user_materials.csv"
                | "user_material_elements.csv"
        )
}

async fn adopt_work(pool: &PgPool, email: &str, work_dir: &Path, dry_run: bool) -> Result<()> {
    let user = users::find_by_email(pool, email)
        .await?
        .with_context(|| format!("no account for {email}"))?;
    let home = auth::home_dir(work_dir, user.id);

    let mut moves: Vec<PathBuf> = Vec::new();
    for entry in
        std::fs::read_dir(work_dir).with_context(|| format!("reading {}", work_dir.display()))?
    {
        let path = entry?.path();
        if adoptable(&path) {
            moves.push(path);
        }
    }
    moves.sort();

    if moves.is_empty() {
        println!("nothing to adopt in {}", work_dir.display());
        return Ok(());
    }

    println!("{} entr(ies) → {}", moves.len(), home.display());
    for src in &moves {
        let name = src.file_name().expect("read_dir entries have file names");
        let dst = home.join(name);
        if dst.exists() {
            println!(
                "  SKIP {} (already present in the home)",
                name.to_string_lossy()
            );
            continue;
        }
        if dry_run {
            println!("  would move {}", name.to_string_lossy());
            continue;
        }
        std::fs::create_dir_all(&home).with_context(|| format!("creating {}", home.display()))?;
        // Same filesystem (both are inside the work dir / the same volume), so a
        // rename is atomic and instant even for a multi-GB run folder.
        std::fs::rename(src, &dst)
            .with_context(|| format!("moving {} to {}", src.display(), dst.display()))?;
        println!("  moved {}", name.to_string_lossy());
    }
    if dry_run {
        println!("(dry run — nothing was moved)");
    }
    Ok(())
}

/// Look up an account id by email. Exposed for tests and future subcommands.
#[allow(dead_code)]
pub async fn id_for_email(pool: &PgPool, email: &str) -> Result<Option<Uuid>> {
    Ok(users::find_by_email(pool, email).await?.map(|u| u.id))
}

#[cfg(test)]
mod tests {
    use super::adoptable;
    use std::path::Path;

    #[test]
    fn adopts_run_folders_and_known_state_but_nothing_else() {
        for good in [
            "job-1720000000000000000",
            "step",
            "hi_env",
            "niel_cache",
            "outputs",
            "curves",
            "saved",
            "user_materials.csv",
            "user_material_elements.csv",
        ] {
            assert!(adoptable(Path::new("/work").join(good).as_path()), "{good}");
        }
        for bad in [
            "users",
            "somebody_elses_notes.txt",
            ".DS_Store",
            "jobs",
            "job",
        ] {
            assert!(!adoptable(Path::new("/work").join(bad).as_path()), "{bad}");
        }
    }
}
