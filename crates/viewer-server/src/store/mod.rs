//! Data access for accounts and per-user metadata.
//!
//! Every query in here is scoped by `user_id` in the WHERE clause rather than
//! filtered after the fact. That is deliberate: "user A must not see user B's
//! project" is enforced by the statement itself, so a handler that forgets a
//! check still cannot return another user's row — the query simply matches
//! nothing.
//!
//! Queries are built at runtime (`sqlx::query_as`, not the `query!` macros) so
//! the crate builds without a database present. See Cargo.toml.

pub mod records;
pub mod sessions;
pub mod users;

/// Did a statement actually match a row?
///
/// Distinguishes "deleted it" from "that was never yours" at the HTTP layer —
/// both are zero errors from Postgres' point of view, but only one is a 404.
pub(crate) fn hit(rows_affected: u64) -> bool {
    rows_affected > 0
}
