//! The `users` table.
//!
//! Password *hashing* is not here — this module stores and retrieves an opaque
//! PHC string, and `crate::auth` owns how it is produced and verified. Keeping
//! the split means a query in here can never accidentally handle a plaintext
//! password.

use anyhow::{Context, Result};
use chrono::{DateTime, Utc};
use sqlx::postgres::PgPool;
use uuid::Uuid;

#[derive(Debug, Clone, sqlx::FromRow)]
pub struct User {
    pub id: Uuid,
    pub email: String,
    pub password_hash: String,
    pub display_name: Option<String>,
    pub is_admin: bool,
    pub created_at: DateTime<Utc>,
    pub disabled_at: Option<DateTime<Utc>>,
    pub locked_until: Option<DateTime<Utc>>,
}

impl User {
    /// An account that exists but must not be allowed to sign in.
    pub fn is_disabled(&self) -> bool {
        self.disabled_at.is_some()
    }

    /// Is the account currently locked out by failed-login throttling?
    pub fn is_locked(&self, now: DateTime<Utc>) -> bool {
        self.locked_until.is_some_and(|until| until > now)
    }
}

const COLUMNS: &str = "id, email, password_hash, display_name, is_admin, created_at, \
                       disabled_at, locked_until";

pub async fn create(
    pool: &PgPool,
    email: &str,
    password_hash: &str,
    display_name: Option<&str>,
    is_admin: bool,
) -> Result<User> {
    let user = sqlx::query_as::<_, User>(&format!(
        "INSERT INTO users (id, email, password_hash, display_name, is_admin)
         VALUES ($1, $2, $3, $4, $5)
         RETURNING {COLUMNS}"
    ))
    .bind(Uuid::new_v4())
    .bind(email.trim())
    .bind(password_hash)
    .bind(display_name)
    .bind(is_admin)
    .fetch_one(pool)
    .await
    .context("creating user")?;
    Ok(user)
}

/// Look up by email, case-insensitively — matching the `lower(email)` unique
/// index, so "Jeff@x.com" and "jeff@x.com" are the same account rather than two
/// accounts one of which can never be created.
pub async fn find_by_email(pool: &PgPool, email: &str) -> Result<Option<User>> {
    let user = sqlx::query_as::<_, User>(&format!(
        "SELECT {COLUMNS} FROM users WHERE lower(email) = lower($1)"
    ))
    .bind(email.trim())
    .fetch_optional(pool)
    .await
    .context("looking up user by email")?;
    Ok(user)
}

pub async fn find_by_id(pool: &PgPool, id: Uuid) -> Result<Option<User>> {
    let user = sqlx::query_as::<_, User>(&format!("SELECT {COLUMNS} FROM users WHERE id = $1"))
        .bind(id)
        .fetch_optional(pool)
        .await
        .context("looking up user by id")?;
    Ok(user)
}

pub async fn list(pool: &PgPool) -> Result<Vec<User>> {
    let users =
        sqlx::query_as::<_, User>(&format!("SELECT {COLUMNS} FROM users ORDER BY created_at"))
            .fetch_all(pool)
            .await
            .context("listing users")?;
    Ok(users)
}

/// How many accounts exist. Drives the "no users yet" bootstrap hint at startup.
pub async fn count(pool: &PgPool) -> Result<i64> {
    let (n,): (i64,) = sqlx::query_as("SELECT count(*) FROM users")
        .fetch_one(pool)
        .await
        .context("counting users")?;
    Ok(n)
}

pub async fn set_password(pool: &PgPool, id: Uuid, password_hash: &str) -> Result<bool> {
    // Changing the password also clears any lockout — an admin resetting a
    // password for a locked-out user should not have to wait it out as well.
    let res = sqlx::query(
        "UPDATE users
            SET password_hash = $2, password_changed_at = now(), updated_at = now(),
                failed_attempts = 0, locked_until = NULL
          WHERE id = $1",
    )
    .bind(id)
    .bind(password_hash)
    .execute(pool)
    .await
    .context("setting password")?;
    Ok(super::hit(res.rows_affected()))
}

pub async fn set_disabled(pool: &PgPool, id: Uuid, disabled: bool) -> Result<bool> {
    let res = sqlx::query(
        "UPDATE users
            SET disabled_at = CASE WHEN $2 THEN coalesce(disabled_at, now()) ELSE NULL END,
                updated_at = now()
          WHERE id = $1",
    )
    .bind(id)
    .bind(disabled)
    .execute(pool)
    .await
    .context("setting disabled state")?;
    Ok(super::hit(res.rows_affected()))
}

/// Record a failed sign-in, locking the account once `max_attempts` is reached.
///
/// Returns the new attempt count. The lock is a fixed window rather than a
/// growing backoff: the point is to make online guessing pointless, and Argon2
/// already makes each attempt expensive.
pub async fn record_failed_login(
    pool: &PgPool,
    id: Uuid,
    max_attempts: i32,
    lock_for: chrono::Duration,
) -> Result<i32> {
    let (attempts,): (i32,) = sqlx::query_as(
        "UPDATE users
            SET failed_attempts = failed_attempts + 1,
                locked_until = CASE WHEN failed_attempts + 1 >= $2 THEN now() + $3 ELSE locked_until END,
                updated_at = now()
          WHERE id = $1
      RETURNING failed_attempts",
    )
    .bind(id)
    .bind(max_attempts)
    .bind(lock_for)
    .fetch_one(pool)
    .await
    .context("recording failed login")?;
    Ok(attempts)
}

pub async fn clear_failed_logins(pool: &PgPool, id: Uuid) -> Result<()> {
    sqlx::query(
        "UPDATE users SET failed_attempts = 0, locked_until = NULL WHERE id = $1
           AND (failed_attempts <> 0 OR locked_until IS NOT NULL)",
    )
    .bind(id)
    .execute(pool)
    .await
    .context("clearing failed logins")?;
    Ok(())
}
