//! Named, user-owned JSON records: saved projects and saved mission profiles.
//!
//! The two are the same shape — `(user, name) → JSON blob + timestamps` — and
//! differ only in their table and JSON column. One implementation parameterised
//! by [`Table`] rather than two near-identical modules, so a fix to the
//! ownership scoping cannot land in one and be forgotten in the other.
//!
//! The table and column names come from the `const`s below, never from a
//! request, so interpolating them into the SQL is safe; every value is bound.

use anyhow::{Context, Result};
use chrono::{DateTime, Utc};
use sqlx::postgres::PgPool;
use uuid::Uuid;

/// Which table a call operates on.
#[derive(Debug, Clone, Copy)]
pub struct Table {
    table: &'static str,
    json_column: &'static str,
}

impl Table {
    /// Short identifier for this table, used by the file-backed store to name
    /// its JSON file.
    pub fn name(self) -> &'static str {
        self.table
    }
}

/// Saved projects: the frontend's `SrtcProject` blob (geometry tree, detectors,
/// materials, spectra references).
pub const PROJECTS: Table = Table {
    table: "projects",
    json_column: "project_json",
};

/// Saved mission profiles: a named proton/electron/heavy-ion environment set
/// together with the analyses derived from it (dose-depth curve configuration,
/// internal charging, mission duration). Shape: `MissionProfile` in
/// `web/src/mission/missionTypes.ts`; contract: docs/MISSION_PROFILES.md.
pub const MISSION_PROFILES: Table = Table {
    table: "mission_profiles",
    json_column: "payload",
};

/// A record without its payload — what a listing needs.
///
/// Deliberately excludes the JSON: a user with fifty saved projects should not
/// download fifty geometry trees to render a dropdown.
#[derive(Debug, Clone, sqlx::FromRow, serde::Serialize)]
pub struct RecordSummary {
    pub id: Uuid,
    pub name: String,
    pub description: Option<String>,
    pub created_at: DateTime<Utc>,
    pub updated_at: DateTime<Utc>,
}

/// A record with its payload.
#[derive(Debug, Clone, sqlx::FromRow, serde::Serialize)]
pub struct Record {
    pub id: Uuid,
    pub name: String,
    pub description: Option<String>,
    pub created_at: DateTime<Utc>,
    pub updated_at: DateTime<Utc>,
    /// Aliased from the table's JSON column so one row type serves both tables.
    pub data: serde_json::Value,
}

pub async fn list(pool: &PgPool, t: Table, user_id: Uuid) -> Result<Vec<RecordSummary>> {
    let rows = sqlx::query_as::<_, RecordSummary>(&format!(
        "SELECT id, name, description, created_at, updated_at
           FROM {}
          WHERE user_id = $1
          ORDER BY updated_at DESC",
        t.table
    ))
    .bind(user_id)
    .fetch_all(pool)
    .await
    .with_context(|| format!("listing {}", t.table))?;
    Ok(rows)
}

/// Fetch one record **owned by this user**.
///
/// The `user_id` predicate is why a guessed id from another account returns
/// `None` rather than someone else's data.
pub async fn get(pool: &PgPool, t: Table, user_id: Uuid, id: Uuid) -> Result<Option<Record>> {
    let row = sqlx::query_as::<_, Record>(&format!(
        "SELECT id, name, description, created_at, updated_at, {} AS data
           FROM {}
          WHERE user_id = $1 AND id = $2",
        t.json_column, t.table
    ))
    .bind(user_id)
    .bind(id)
    .fetch_optional(pool)
    .await
    .with_context(|| format!("loading from {}", t.table))?;
    Ok(row)
}

/// Create the record, or overwrite the one this user already has under that name.
///
/// "Save" in the GUI means the same thing it means in a text editor — saving
/// twice under one name must not leave two records — so this is an upsert on
/// `(user_id, name)` rather than an insert that fails the second time.
pub async fn upsert(
    pool: &PgPool,
    t: Table,
    user_id: Uuid,
    name: &str,
    description: Option<&str>,
    data: &serde_json::Value,
) -> Result<Record> {
    let row = sqlx::query_as::<_, Record>(&format!(
        "INSERT INTO {table} (id, user_id, name, description, {json})
              VALUES ($1, $2, $3, $4, $5)
         ON CONFLICT (user_id, name) DO UPDATE
                 SET {json} = EXCLUDED.{json},
                     description = EXCLUDED.description,
                     updated_at = now()
           RETURNING id, name, description, created_at, updated_at, {json} AS data",
        table = t.table,
        json = t.json_column
    ))
    .bind(Uuid::new_v4())
    .bind(user_id)
    .bind(name.trim())
    .bind(description)
    .bind(data)
    .fetch_one(pool)
    .await
    .with_context(|| format!("saving to {}", t.table))?;
    Ok(row)
}

/// Rename. Returns `false` if the id is not this user's; the caller maps a
/// unique-violation to "that name is taken".
pub async fn rename(
    pool: &PgPool,
    t: Table,
    user_id: Uuid,
    id: Uuid,
    new_name: &str,
) -> Result<bool> {
    let res = sqlx::query(&format!(
        "UPDATE {} SET name = $3, updated_at = now() WHERE user_id = $1 AND id = $2",
        t.table
    ))
    .bind(user_id)
    .bind(id)
    .bind(new_name.trim())
    .execute(pool)
    .await
    .with_context(|| format!("renaming in {}", t.table))?;
    Ok(super::hit(res.rows_affected()))
}

pub async fn delete(pool: &PgPool, t: Table, user_id: Uuid, id: Uuid) -> Result<bool> {
    let res = sqlx::query(&format!(
        "DELETE FROM {} WHERE user_id = $1 AND id = $2",
        t.table
    ))
    .bind(user_id)
    .bind(id)
    .execute(pool)
    .await
    .with_context(|| format!("deleting from {}", t.table))?;
    Ok(super::hit(res.rows_affected()))
}

/// Is this error Postgres telling us the `(user_id, name)` pair already exists?
/// Lets a rename surface "name already taken" (409) instead of a 500.
pub fn is_unique_violation(err: &anyhow::Error) -> bool {
    err.chain()
        .filter_map(|e| e.downcast_ref::<sqlx::Error>())
        .any(|e| matches!(e, sqlx::Error::Database(db) if db.code().as_deref() == Some("23505")))
}
