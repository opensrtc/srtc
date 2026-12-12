//! Saved projects, saved mission profiles, and the user's home directory.
//!
//! # Two backends, one API
//!
//! With accounts on, records live in Postgres (`crate::store::records`) where
//! they get real ownership, uniqueness and timestamps. With accounts off there is
//! no database at all, so the same operations are served from a small JSON file
//! in the user's home.
//!
//! The alternative was returning 501 for these routes in dev, which would have
//! meant the frontend growing a second code path for saving a project and none of
//! this being testable without a running Postgres. The file backend is perhaps
//! sixty lines and buys a uniform API in both modes.

use std::path::{Path, PathBuf};

use axum::extract::{Path as AxPath, Query, State};
use axum::http::StatusCode;
use axum::Json;
use serde::{Deserialize, Serialize};
use uuid::Uuid;

use crate::auth::CurrentUser;
use crate::store::records::{self, RecordSummary, Table};
use crate::{resolve_under, ApiError, AppState};

// ---------------------------------------------------------------------------
// Record payloads
// ---------------------------------------------------------------------------

#[derive(Debug, Deserialize)]
pub struct SaveRecordRequest {
    pub name: String,
    #[serde(default)]
    pub description: Option<String>,
    /// The record body. For a project this is the frontend's `SrtcProject`; for
    /// a mission profile it is the `MissionProfile` in
    /// `web/src/mission/missionTypes.ts` — the environment (proton/electron
    /// spectra, heavy-ion file, NIEL curves) plus the analyses derived from it
    /// (dose-depth setup, charging, mission duration) and optionally the last
    /// computed curve. Opaque here: the schema is the frontend's, versioned
    /// inside the payload. See docs/MISSION_PROFILES.md.
    pub data: serde_json::Value,
}

#[derive(Debug, Serialize)]
pub struct RecordBody {
    pub id: Uuid,
    pub name: String,
    pub description: Option<String>,
    pub updated_at: chrono::DateTime<chrono::Utc>,
    pub data: serde_json::Value,
}

#[derive(Debug, Deserialize)]
pub struct RenameRequest {
    pub name: String,
}

// ---------------------------------------------------------------------------
// File-backed store (accounts off)
// ---------------------------------------------------------------------------

/// One JSON file per table, holding every record for the single local user.
#[derive(Debug, Default, Serialize, Deserialize)]
struct FileStore {
    records: Vec<StoredRecord>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct StoredRecord {
    id: Uuid,
    name: String,
    description: Option<String>,
    created_at: chrono::DateTime<chrono::Utc>,
    updated_at: chrono::DateTime<chrono::Utc>,
    data: serde_json::Value,
}

/// Where the file backend keeps a table. Under a dot-directory so it does not
/// show up as clutter in the user's own file browser.
fn store_path(user: &CurrentUser, table: &str) -> PathBuf {
    user.home().join(".srtc").join(format!("{table}.json"))
}

/// A missing file is an empty store. One that exists and cannot be read is an
/// error, never an empty store: reading it as "no records" showed the user an
/// empty list, and their next save then overwrote every project or mission
/// profile the file still held.
fn load_file_store(path: &Path) -> Result<FileStore, ApiError> {
    let text = match std::fs::read_to_string(path) {
        Ok(t) => t,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(FileStore::default()),
        Err(e) => return Err(io_err("reading saved records")(e)),
    };
    serde_json::from_str(&text).map_err(|e| {
        let name = path
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or("records");
        ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!(
                "the saved-records file .srtc/{name} is damaged ({e}). It has been left as it \
                 is and nothing was saved; restore it from a backup or move it aside to start \
                 an empty list."
            ),
        )
    })
}

fn save_file_store(path: &Path, store: &FileStore) -> Result<(), ApiError> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent).map_err(io_err("creating the record directory"))?;
    }
    let text = serde_json::to_string_pretty(store)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("encoding: {e}")))?;
    std::fs::write(path, text).map_err(io_err("writing records"))
}

fn io_err(what: &'static str) -> impl Fn(std::io::Error) -> ApiError {
    move |e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("{what}: {e}"))
}

// ---------------------------------------------------------------------------
// Backend-agnostic operations
// ---------------------------------------------------------------------------

async fn list_records(
    state: &AppState,
    user: &CurrentUser,
    table: Table,
) -> Result<Vec<RecordSummary>, ApiError> {
    match (&state.db, user.account_id) {
        (Some(pool), Some(uid)) => records::list(pool, table, uid)
            .await
            .map_err(db_err("listing saved records")),
        _ => {
            let store = load_file_store(&store_path(user, table.name()))?;
            let mut out: Vec<RecordSummary> = store
                .records
                .iter()
                .map(|r| RecordSummary {
                    id: r.id,
                    name: r.name.clone(),
                    description: r.description.clone(),
                    created_at: r.created_at,
                    updated_at: r.updated_at,
                })
                .collect();
            out.sort_by_key(|r| std::cmp::Reverse(r.updated_at));
            Ok(out)
        }
    }
}

async fn get_record(
    state: &AppState,
    user: &CurrentUser,
    table: Table,
    id: Uuid,
) -> Result<Option<RecordBody>, ApiError> {
    match (&state.db, user.account_id) {
        (Some(pool), Some(uid)) => Ok(records::get(pool, table, uid, id)
            .await
            .map_err(db_err("loading the record"))?
            .map(|r| RecordBody {
                id: r.id,
                name: r.name,
                description: r.description,
                updated_at: r.updated_at,
                data: r.data,
            })),
        _ => {
            let store = load_file_store(&store_path(user, table.name()))?;
            Ok(store
                .records
                .into_iter()
                .find(|r| r.id == id)
                .map(|r| RecordBody {
                    id: r.id,
                    name: r.name,
                    description: r.description,
                    updated_at: r.updated_at,
                    data: r.data,
                }))
        }
    }
}

async fn save_record(
    state: &AppState,
    user: &CurrentUser,
    table: Table,
    req: SaveRecordRequest,
) -> Result<RecordBody, ApiError> {
    let name = req.name.trim();
    if name.is_empty() {
        return Err(ApiError(
            StatusCode::BAD_REQUEST,
            "a name is required".into(),
        ));
    }
    match (&state.db, user.account_id) {
        (Some(pool), Some(uid)) => {
            let r = records::upsert(
                pool,
                table,
                uid,
                name,
                req.description.as_deref(),
                &req.data,
            )
            .await
            .map_err(db_err("saving the record"))?;
            Ok(RecordBody {
                id: r.id,
                name: r.name,
                description: r.description,
                updated_at: r.updated_at,
                data: r.data,
            })
        }
        _ => {
            let path = store_path(user, table.name());
            let mut store = load_file_store(&path)?;
            // Saving twice under one name overwrites, matching the database's
            // upsert on (user, name) — "save" means what it means in an editor.
            let existing = store.records.iter().position(|r| r.name == name);
            let now = chrono::Utc::now();
            let rec = StoredRecord {
                id: existing
                    .map(|i| store.records[i].id)
                    .unwrap_or_else(Uuid::new_v4),
                name: name.to_string(),
                description: req.description.clone(),
                created_at: existing.map(|i| store.records[i].created_at).unwrap_or(now),
                updated_at: now,
                data: req.data,
            };
            match existing {
                Some(i) => store.records[i] = rec.clone(),
                None => store.records.push(rec.clone()),
            }
            save_file_store(&path, &store)?;
            Ok(RecordBody {
                id: rec.id,
                name: rec.name,
                description: rec.description,
                updated_at: rec.updated_at,
                data: rec.data,
            })
        }
    }
}

async fn delete_record(
    state: &AppState,
    user: &CurrentUser,
    table: Table,
    id: Uuid,
) -> Result<bool, ApiError> {
    match (&state.db, user.account_id) {
        (Some(pool), Some(uid)) => records::delete(pool, table, uid, id)
            .await
            .map_err(db_err("deleting the record")),
        _ => {
            let path = store_path(user, table.name());
            let mut store = load_file_store(&path)?;
            let before = store.records.len();
            store.records.retain(|r| r.id != id);
            if store.records.len() == before {
                return Ok(false);
            }
            save_file_store(&path, &store)?;
            Ok(true)
        }
    }
}

async fn rename_record(
    state: &AppState,
    user: &CurrentUser,
    table: Table,
    id: Uuid,
    new_name: &str,
) -> Result<bool, ApiError> {
    let new_name = new_name.trim();
    if new_name.is_empty() {
        return Err(ApiError(
            StatusCode::BAD_REQUEST,
            "a name is required".into(),
        ));
    }
    match (&state.db, user.account_id) {
        (Some(pool), Some(uid)) => match records::rename(pool, table, uid, id, new_name).await {
            Ok(hit) => Ok(hit),
            Err(e) if records::is_unique_violation(&e) => Err(ApiError(
                StatusCode::CONFLICT,
                format!("you already have something saved as '{new_name}'"),
            )),
            Err(e) => Err(db_err("renaming the record")(e)),
        },
        _ => {
            let path = store_path(user, table.name());
            let mut store = load_file_store(&path)?;
            if store
                .records
                .iter()
                .any(|r| r.name == new_name && r.id != id)
            {
                return Err(ApiError(
                    StatusCode::CONFLICT,
                    format!("you already have something saved as '{new_name}'"),
                ));
            }
            let Some(rec) = store.records.iter_mut().find(|r| r.id == id) else {
                return Ok(false);
            };
            rec.name = new_name.to_string();
            rec.updated_at = chrono::Utc::now();
            save_file_store(&path, &store)?;
            Ok(true)
        }
    }
}

fn db_err(what: &'static str) -> impl Fn(anyhow::Error) -> ApiError {
    move |e| {
        tracing::error!("{what}: {e:#}");
        ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("{what} failed"))
    }
}

fn not_found(kind: &str) -> ApiError {
    ApiError(StatusCode::NOT_FOUND, format!("no such {kind}"))
}

// ---------------------------------------------------------------------------
// Routes — projects
// ---------------------------------------------------------------------------

pub async fn list_projects(
    State(state): State<AppState>,
    user: CurrentUser,
) -> Result<Json<serde_json::Value>, ApiError> {
    let items = list_records(&state, &user, records::PROJECTS).await?;
    Ok(Json(serde_json::json!({ "projects": items })))
}

pub async fn save_project_record(
    State(state): State<AppState>,
    user: CurrentUser,
    Json(req): Json<SaveRecordRequest>,
) -> Result<Json<RecordBody>, ApiError> {
    Ok(Json(
        save_record(&state, &user, records::PROJECTS, req).await?,
    ))
}

pub async fn get_project_record(
    State(state): State<AppState>,
    user: CurrentUser,
    AxPath(id): AxPath<Uuid>,
) -> Result<Json<RecordBody>, ApiError> {
    get_record(&state, &user, records::PROJECTS, id)
        .await?
        .map(Json)
        .ok_or_else(|| not_found("project"))
}

pub async fn delete_project_record(
    State(state): State<AppState>,
    user: CurrentUser,
    AxPath(id): AxPath<Uuid>,
) -> Result<Json<serde_json::Value>, ApiError> {
    if delete_record(&state, &user, records::PROJECTS, id).await? {
        Ok(Json(serde_json::json!({ "deleted": true })))
    } else {
        Err(not_found("project"))
    }
}

pub async fn rename_project_record(
    State(state): State<AppState>,
    user: CurrentUser,
    AxPath(id): AxPath<Uuid>,
    Json(req): Json<RenameRequest>,
) -> Result<Json<serde_json::Value>, ApiError> {
    if rename_record(&state, &user, records::PROJECTS, id, &req.name).await? {
        Ok(Json(serde_json::json!({ "renamed": true })))
    } else {
        Err(not_found("project"))
    }
}

// ---------------------------------------------------------------------------
// Routes — mission profiles
// ---------------------------------------------------------------------------

pub async fn list_mission_profiles(
    State(state): State<AppState>,
    user: CurrentUser,
) -> Result<Json<serde_json::Value>, ApiError> {
    let items = list_records(&state, &user, records::MISSION_PROFILES).await?;
    Ok(Json(serde_json::json!({ "profiles": items })))
}

pub async fn save_mission_profile(
    State(state): State<AppState>,
    user: CurrentUser,
    Json(req): Json<SaveRecordRequest>,
) -> Result<Json<RecordBody>, ApiError> {
    Ok(Json(
        save_record(&state, &user, records::MISSION_PROFILES, req).await?,
    ))
}

pub async fn get_mission_profile(
    State(state): State<AppState>,
    user: CurrentUser,
    AxPath(id): AxPath<Uuid>,
) -> Result<Json<RecordBody>, ApiError> {
    get_record(&state, &user, records::MISSION_PROFILES, id)
        .await?
        .map(Json)
        .ok_or_else(|| not_found("mission profile"))
}

pub async fn delete_mission_profile(
    State(state): State<AppState>,
    user: CurrentUser,
    AxPath(id): AxPath<Uuid>,
) -> Result<Json<serde_json::Value>, ApiError> {
    if delete_record(&state, &user, records::MISSION_PROFILES, id).await? {
        Ok(Json(serde_json::json!({ "deleted": true })))
    } else {
        Err(not_found("mission profile"))
    }
}

pub async fn rename_mission_profile(
    State(state): State<AppState>,
    user: CurrentUser,
    AxPath(id): AxPath<Uuid>,
    Json(req): Json<RenameRequest>,
) -> Result<Json<serde_json::Value>, ApiError> {
    if rename_record(&state, &user, records::MISSION_PROFILES, id, &req.name).await? {
        Ok(Json(serde_json::json!({ "renamed": true })))
    } else {
        Err(not_found("mission profile"))
    }
}

// ---------------------------------------------------------------------------
// Routes — the user's home directory
// ---------------------------------------------------------------------------

#[derive(Debug, Deserialize)]
pub struct PathQuery {
    /// Path relative to the user's home. Empty or absent means the home itself.
    #[serde(default)]
    pub path: String,
}

#[derive(Debug, Serialize)]
pub struct DirEntry {
    pub name: String,
    /// Path relative to the home, ready to pass back to any of these routes.
    pub path: String,
    /// "dir" | "file"
    pub kind: &'static str,
    pub bytes: u64,
    pub modified_unix: u64,
}

/// Resolve a browse path, treating empty as the home root.
///
/// `resolve_under` rejects an empty string (it is a bad *save* target), but for
/// browsing it is the natural way to say "the top".
fn browse_path(user: &CurrentUser, requested: &str) -> Result<PathBuf, ApiError> {
    let requested = requested.trim().trim_start_matches("./");
    if requested.is_empty() || requested == "." {
        return Ok(user.home().to_path_buf());
    }
    resolve_under(user.home(), requested)
}

fn rel_to_home(user: &CurrentUser, path: &Path) -> String {
    path.strip_prefix(user.home())
        .unwrap_or(path)
        .to_string_lossy()
        .replace('\\', "/")
}

pub async fn list_files(
    user: CurrentUser,
    Query(q): Query<PathQuery>,
) -> Result<Json<serde_json::Value>, ApiError> {
    let dir = browse_path(&user, &q.path)?;
    // The home is created lazily at sign-in; a browse of a brand-new account
    // should show an empty directory rather than an error.
    if !dir.exists() {
        return Ok(Json(serde_json::json!({ "path": q.path, "entries": [] })));
    }
    if !dir.is_dir() {
        return Err(ApiError(
            StatusCode::BAD_REQUEST,
            format!("{} is not a directory", q.path),
        ));
    }

    let mut entries: Vec<DirEntry> = Vec::new();
    for e in std::fs::read_dir(&dir)
        .map_err(io_err("reading the directory"))?
        .flatten()
    {
        let Ok(meta) = e.metadata() else { continue };
        let name = e.file_name().to_string_lossy().into_owned();
        // The record store lives in `.srtc/`; it is an implementation detail of
        // the projects API, not one of the user's own files.
        if name == ".srtc" {
            continue;
        }
        entries.push(DirEntry {
            path: rel_to_home(&user, &e.path()),
            name,
            kind: if meta.is_dir() { "dir" } else { "file" },
            bytes: if meta.is_dir() { 0 } else { meta.len() },
            modified_unix: meta
                .modified()
                .ok()
                .and_then(|t| t.duration_since(std::time::UNIX_EPOCH).ok())
                .map(|d| d.as_secs())
                .unwrap_or(0),
        });
    }
    // Directories first, then by name — the ordering every file browser uses.
    entries.sort_by(|a, b| (a.kind != "dir", &a.name).cmp(&(b.kind != "dir", &b.name)));
    Ok(Json(
        serde_json::json!({ "path": q.path, "entries": entries }),
    ))
}

pub async fn download_file(
    user: CurrentUser,
    Query(q): Query<PathQuery>,
) -> Result<axum::response::Response, ApiError> {
    use axum::response::IntoResponse;

    let path = browse_path(&user, &q.path)?;
    if !path.is_file() {
        return Err(not_found("file"));
    }
    let bytes = tokio::fs::read(&path)
        .await
        .map_err(io_err("reading the file"))?;
    let name = path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    Ok((
        [
            (
                axum::http::header::CONTENT_TYPE,
                "application/octet-stream".to_string(),
            ),
            (
                axum::http::header::CONTENT_DISPOSITION,
                // The name is a real filename from disk, but it still ends up in
                // a header; quote it and drop anything that could break out.
                format!(
                    "attachment; filename=\"{}\"",
                    name.replace(['"', '\\', '\n', '\r'], "_")
                ),
            ),
        ],
        bytes,
    )
        .into_response())
}

pub async fn upload_file(
    user: CurrentUser,
    Query(q): Query<PathQuery>,
    body: axum::body::Bytes,
) -> Result<Json<serde_json::Value>, ApiError> {
    let path = resolve_under(user.home(), &q.path)?;
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent).map_err(io_err("creating the directory"))?;
    }
    tokio::fs::write(&path, &body)
        .await
        .map_err(io_err("writing the file"))?;
    Ok(Json(
        serde_json::json!({ "path": q.path.trim(), "bytes": body.len() }),
    ))
}

pub async fn make_directory(
    user: CurrentUser,
    Json(q): Json<PathQuery>,
) -> Result<Json<serde_json::Value>, ApiError> {
    let path = resolve_under(user.home(), &q.path)?;
    std::fs::create_dir_all(&path).map_err(io_err("creating the directory"))?;
    Ok(Json(serde_json::json!({ "path": q.path.trim() })))
}

pub async fn delete_path(
    user: CurrentUser,
    Query(q): Query<PathQuery>,
) -> Result<Json<serde_json::Value>, ApiError> {
    let path = resolve_under(user.home(), &q.path)?;
    if path == user.home() {
        return Err(ApiError(
            StatusCode::BAD_REQUEST,
            "cannot delete the home directory".into(),
        ));
    }
    if !path.exists() {
        return Err(not_found("file or directory"));
    }
    if path.is_dir() {
        std::fs::remove_dir_all(&path).map_err(io_err("deleting the directory"))?;
    } else {
        std::fs::remove_file(&path).map_err(io_err("deleting the file"))?;
    }
    Ok(Json(serde_json::json!({ "deleted": q.path.trim() })))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_damaged_store_is_an_error_not_an_empty_list() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("projects.json");
        assert!(load_file_store(&path).unwrap().records.is_empty());
        std::fs::write(&path, "garbage").unwrap();
        let e = load_file_store(&path).unwrap_err();
        assert!(e.1.contains(".srtc/projects.json is damaged"), "{}", e.1);
        // Left as it was, for the user to recover.
        assert_eq!(std::fs::read_to_string(&path).unwrap(), "garbage");
    }

    fn user(home: &Path) -> CurrentUser {
        CurrentUser::local(home)
    }

    #[test]
    fn browsing_treats_empty_as_the_home_and_still_refuses_escapes() {
        let tmp = tempfile::tempdir().unwrap();
        let u = user(tmp.path());

        assert_eq!(browse_path(&u, "").unwrap(), tmp.path());
        assert_eq!(browse_path(&u, "  ").unwrap(), tmp.path());
        assert_eq!(browse_path(&u, ".").unwrap(), tmp.path());

        std::fs::create_dir_all(tmp.path().join("sub")).unwrap();
        assert_eq!(browse_path(&u, "sub").unwrap(), tmp.path().join("sub"));
        assert_eq!(browse_path(&u, "./sub").unwrap(), tmp.path().join("sub"));

        // The whole point: browsing is confined to the home like everything else.
        assert!(browse_path(&u, "../elsewhere").is_err());
        assert!(browse_path(&u, "/etc/passwd").is_err());
    }

    #[tokio::test]
    async fn the_home_of_a_new_account_lists_as_empty_rather_than_failing() {
        let tmp = tempfile::tempdir().unwrap();
        let home = tmp.path().join("users/never-signed-in");
        let res = list_files(
            user(&home),
            Query(PathQuery {
                path: String::new(),
            }),
        )
        .await
        .unwrap();
        assert_eq!(res.0["entries"].as_array().unwrap().len(), 0);
    }

    #[tokio::test]
    async fn the_record_store_is_hidden_from_the_file_browser() {
        let tmp = tempfile::tempdir().unwrap();
        std::fs::create_dir_all(tmp.path().join(".srtc")).unwrap();
        std::fs::write(tmp.path().join("deck.mcnp"), "x").unwrap();

        let res = list_files(
            user(tmp.path()),
            Query(PathQuery {
                path: String::new(),
            }),
        )
        .await
        .unwrap();
        let names: Vec<String> = res.0["entries"]
            .as_array()
            .unwrap()
            .iter()
            .map(|e| e["name"].as_str().unwrap().to_string())
            .collect();
        assert_eq!(names, vec!["deck.mcnp"]);
    }

    #[tokio::test]
    async fn the_home_directory_itself_cannot_be_deleted() {
        let tmp = tempfile::tempdir().unwrap();
        let err = delete_path(user(tmp.path()), Query(PathQuery { path: ".".into() }))
            .await
            .unwrap_err();
        // "." resolves to the home, which resolve_under rejects outright.
        assert_eq!(err.0, StatusCode::BAD_REQUEST);
        assert!(tmp.path().exists());
    }
}
