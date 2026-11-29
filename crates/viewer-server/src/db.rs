//! Postgres connection and schema migration.
//!
//! The pool is optional throughout the server: with `SRTC_AUTH=off` (the default
//! for native local runs) there is no database at all, and every request resolves
//! to the single implicit local user. Only the shared/hosted deployment needs
//! Postgres, which is why `scripts/restart_viewer.sh` keeps working with nothing
//! but a work dir.
//!
//! Queries live in `crate::store` and are built at runtime — see the note on the
//! `sqlx` dependency in Cargo.toml for why the compile-time `query!` macros are
//! deliberately not used.

use std::time::Duration;

use anyhow::{Context, Result};
use sqlx::postgres::{PgPool, PgPoolOptions};

/// Connect, verify the connection, and bring the schema up to date.
///
/// Migrations run here rather than in a separate entrypoint step so a fresh
/// `docker compose up` needs no manual bootstrap: the backend owns its schema,
/// and the compose healthcheck does not report ok until this has succeeded.
pub async fn connect(url: &str, max_connections: u32) -> Result<PgPool> {
    let pool = PgPoolOptions::new()
        .max_connections(max_connections)
        // A transport run can hold a request open for a long time, but a *database*
        // call in this app is always small and fast; a slow one means trouble.
        .acquire_timeout(Duration::from_secs(10))
        .connect(url)
        .await
        .with_context(|| format!("connecting to Postgres at {}", redact(url)))?;

    migrate(&pool).await?;
    Ok(pool)
}

/// Apply any pending migrations from `migrations/` (embedded at compile time).
pub async fn migrate(pool: &PgPool) -> Result<()> {
    sqlx::migrate!("./migrations")
        .run(pool)
        .await
        .context("applying database migrations")?;
    Ok(())
}

/// Is the database reachable right now? Used by `/api/health`.
pub async fn ping(pool: &PgPool) -> bool {
    sqlx::query("SELECT 1").execute(pool).await.is_ok()
}

/// Strip any password from a connection URL before it reaches a log line.
///
/// `SRTC_DATABASE_URL` carries the password, and connection failures are exactly
/// when the URL gets logged — so this is the path that would otherwise print the
/// credential to the container log on every failed start.
pub fn redact(url: &str) -> String {
    // postgres://user:password@host/db  →  postgres://user:***@host/db
    let Some((scheme, rest)) = url.split_once("://") else {
        return url.to_string();
    };
    // rsplit: the LAST '@' is the userinfo/host boundary, so a password that
    // itself contains '@' is still fully covered.
    let Some((authority, tail)) = rest.rsplit_once('@') else {
        return url.to_string();
    };
    match authority.split_once(':') {
        Some((user, _password)) => format!("{scheme}://{user}:***@{tail}"),
        None => url.to_string(),
    }
}

#[cfg(test)]
mod tests {
    use super::redact;

    #[test]
    fn redact_hides_the_password_and_leaves_everything_else() {
        assert_eq!(
            redact("postgres://srtc:hunter2@db:5432/srtc"),
            "postgres://srtc:***@db:5432/srtc"
        );
        // No password to hide.
        assert_eq!(redact("postgres://srtc@db/srtc"), "postgres://srtc@db/srtc");
        // Not a URL we recognise: return it unchanged rather than mangling it.
        assert_eq!(redact("nonsense"), "nonsense");
    }

    /// A password containing `@` must not leave a fragment behind. `split_once`
    /// on '@' takes the FIRST one, which is inside the password here.
    #[test]
    fn redact_handles_an_at_sign_in_the_password() {
        let out = redact("postgres://srtc:p@ss@db:5432/srtc");
        assert!(!out.contains("p@ss"), "password leaked: {out}");
        assert!(!out.contains("ss@db"), "password fragment leaked: {out}");
    }
}
