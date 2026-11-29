//! The `sessions` table.
//!
//! Only the SHA-256 of a session token is ever stored, so this table is not a
//! credential: someone holding a dump of it cannot mint a cookie from it. Token
//! generation and hashing live in `crate::auth`; this module takes a hash.

use anyhow::{Context, Result};
use chrono::{DateTime, Utc};
use sqlx::postgres::PgPool;
use uuid::Uuid;

/// A live session joined to the account it belongs to.
#[derive(Debug, Clone, sqlx::FromRow)]
pub struct SessionUser {
    pub user_id: Uuid,
    pub email: String,
    pub display_name: Option<String>,
    pub is_admin: bool,
}

pub async fn create(
    pool: &PgPool,
    token_hash: &[u8],
    user_id: Uuid,
    expires_at: DateTime<Utc>,
    user_agent: Option<&str>,
    ip: Option<&str>,
) -> Result<()> {
    sqlx::query(
        "INSERT INTO sessions (token_hash, user_id, expires_at, user_agent, ip)
         VALUES ($1, $2, $3, $4, $5)",
    )
    .bind(token_hash)
    .bind(user_id)
    .bind(expires_at)
    .bind(user_agent)
    .bind(ip)
    .execute(pool)
    .await
    .context("creating session")?;
    Ok(())
}

/// Resolve a token hash to its account, rejecting expired sessions and disabled
/// accounts in the same statement.
///
/// The expiry and the disabled check are in SQL rather than in the caller so
/// there is no window where a handler forgets one of them: an expired session or
/// a disabled account simply has no row to return.
pub async fn lookup(pool: &PgPool, token_hash: &[u8]) -> Result<Option<SessionUser>> {
    let found = sqlx::query_as::<_, SessionUser>(
        "SELECT s.user_id, u.email, u.display_name, u.is_admin
           FROM sessions s
           JOIN users u ON u.id = s.user_id
          WHERE s.token_hash = $1
            AND s.expires_at > now()
            AND u.disabled_at IS NULL",
    )
    .bind(token_hash)
    .fetch_optional(pool)
    .await
    .context("looking up session")?;
    Ok(found)
}

/// Slide the expiry forward on activity, capped at `created_at + max_lifetime`.
///
/// The cap is what makes "your login has expired" eventually true for a session
/// that is merely being kept warm — without it, a browser polling job status
/// would hold a session open indefinitely.
pub async fn touch(
    pool: &PgPool,
    token_hash: &[u8],
    new_expiry: DateTime<Utc>,
    max_lifetime: chrono::Duration,
) -> Result<()> {
    sqlx::query(
        "UPDATE sessions
            SET last_seen_at = now(),
                expires_at = least($2, created_at + $3)
          WHERE token_hash = $1",
    )
    .bind(token_hash)
    .bind(new_expiry)
    .bind(max_lifetime)
    .execute(pool)
    .await
    .context("refreshing session")?;
    Ok(())
}

pub async fn delete(pool: &PgPool, token_hash: &[u8]) -> Result<bool> {
    let res = sqlx::query("DELETE FROM sessions WHERE token_hash = $1")
        .bind(token_hash)
        .execute(pool)
        .await
        .context("deleting session")?;
    Ok(super::hit(res.rows_affected()))
}

/// Drop every session for a user — used on password change, so a changed
/// password actually evicts whoever else was signed in.
pub async fn delete_all_for_user(pool: &PgPool, user_id: Uuid) -> Result<u64> {
    let res = sqlx::query("DELETE FROM sessions WHERE user_id = $1")
        .bind(user_id)
        .execute(pool)
        .await
        .context("deleting user sessions")?;
    Ok(res.rows_affected())
}

/// Remove expired rows. Cheap, and called periodically rather than on every
/// request so a busy server does not pay for it in the hot path.
pub async fn purge_expired(pool: &PgPool) -> Result<u64> {
    let res = sqlx::query("DELETE FROM sessions WHERE expires_at <= now()")
        .execute(pool)
        .await
        .context("purging expired sessions")?;
    Ok(res.rows_affected())
}
