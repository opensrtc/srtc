//! Accounts, sessions, and the identity every request resolves to.
//!
//! # One code path
//!
//! Auth is either on or off, but a handler never asks which. The middleware
//! always inserts a [`CurrentUser`] into the request: a real account when
//! `SRTC_AUTH=on`, or the single implicit local user when it is off. Handlers
//! just call [`CurrentUser::home`] to get the directory they may write to.
//!
//! That is what lets `scripts/restart_viewer.sh` keep working with no database
//! and no login screen while the shared deployment is fully multi-tenant, without
//! two versions of every handler.
//!
//! # Why server-side sessions rather than JWT
//!
//! Sessions are revocable. Changing a password evicts every other browser, and
//! disabling an account takes effect on the next request rather than whenever a
//! token happens to expire. Only the SHA-256 of a token is stored, so the
//! `sessions` table is not itself a credential.

use std::path::{Path, PathBuf};

use anyhow::{anyhow, Context, Result};
use argon2::Argon2;
use axum::extract::{Request, State};
use axum::http::{header, StatusCode};
use axum::middleware::Next;
use axum::response::{IntoResponse, Response};
use axum::Json;
use base64::Engine;
use chrono::{DateTime, Duration, Utc};
use password_hash::{PasswordHash, PasswordHasher, PasswordVerifier, SaltString};
use rand::rngs::OsRng;
use rand::RngCore;
use sha2::{Digest, Sha256};
use sqlx::postgres::PgPool;
use uuid::Uuid;

use crate::store::{sessions, users};
use crate::{ApiError, AppState};

/// Name of the session cookie.
pub const COOKIE_NAME: &str = "srtc_session";

/// Routes reachable without a session. Everything else under `/api` requires one.
///
/// `/api/health` stays public because the container healthcheck and
/// `scripts/deploy.sh` both poll it before any account exists. `register` is
/// public *by definition* — somebody with no account is exactly who calls it —
/// so the signup policy is enforced inside the handler, which is also what makes
/// the refusal say why rather than returning a bare 401.
const PUBLIC_PATHS: &[&str] = &[
    "/api/health",
    "/api/auth/login",
    "/api/auth/config",
    "/api/auth/register",
];

/// Whether accounts are enforced at all.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AuthMode {
    /// Single implicit local user; no database, no login screen. The default,
    /// so a native dev run needs nothing extra.
    Off,
    /// Real accounts, sessions and per-user homes. What the shared deployment runs.
    On,
}

impl std::str::FromStr for AuthMode {
    type Err = String;
    fn from_str(s: &str) -> std::result::Result<Self, Self::Err> {
        match s.trim().to_ascii_lowercase().as_str() {
            "on" | "true" | "1" | "yes" => Ok(AuthMode::On),
            "off" | "false" | "0" | "no" => Ok(AuthMode::Off),
            other => Err(format!("expected 'on' or 'off', got '{other}'")),
        }
    }
}

/// Who may create an account.
///
/// Only `disabled` and `open` exist. An invite-code mode would need an invites
/// table and a way to mint codes; it is deliberately absent rather than
/// half-present, so nothing here implies a gate that does not exist.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SignupMode {
    /// No public registration: accounts come from `srtc-viewer admin add-user`.
    Disabled,
    /// Anyone who can reach the page can register.
    Open,
}

impl SignupMode {
    pub fn as_str(self) -> &'static str {
        match self {
            SignupMode::Disabled => "disabled",
            SignupMode::Open => "open",
        }
    }
}

impl std::str::FromStr for SignupMode {
    type Err = String;
    fn from_str(s: &str) -> std::result::Result<Self, Self::Err> {
        match s.trim().to_ascii_lowercase().as_str() {
            "disabled" | "off" | "none" => Ok(SignupMode::Disabled),
            "open" => Ok(SignupMode::Open),
            other => Err(format!("expected 'disabled' or 'open', got '{other}'")),
        }
    }
}

/// Resolved auth settings, shared by every request.
#[derive(Debug)]
pub struct AuthConfig {
    pub mode: AuthMode,
    pub signup: SignupMode,
    /// Set the `Secure` flag on the session cookie.
    ///
    /// Off by default on purpose: the shared deployment is plain HTTP on the LAN
    /// today, and a hardcoded `Secure` would make login silently fail there —
    /// the browser would accept the response and drop the cookie. Turn it on
    /// wherever TLS terminates in front of the server.
    pub cookie_secure: bool,
    /// How far ahead a session's expiry is pushed on activity.
    pub session_ttl: Duration,
    /// Hard cap measured from session creation, regardless of activity.
    pub session_max_lifetime: Duration,
    /// Failed logins before the account is locked.
    pub max_login_attempts: i32,
    /// How long that lock lasts.
    pub lockout: Duration,
    /// Browser origins allowed to call the API cross-origin. Empty means
    /// same-origin only, which is what both real deployments are.
    pub allowed_origins: Vec<String>,
}

impl AuthConfig {
    pub fn enabled(&self) -> bool {
        self.mode == AuthMode::On
    }
}

/// The identity a handler acts on behalf of.
#[derive(Debug, Clone)]
pub struct CurrentUser {
    /// `None` for the implicit local user in auth-off mode.
    pub account_id: Option<Uuid>,
    pub email: String,
    pub display_name: Option<String>,
    pub is_admin: bool,
    /// Root directory this user may read and write. Every path a request names
    /// is resolved under it.
    home: PathBuf,
}

impl CurrentUser {
    /// The single user of an auth-off server. Its home is the work dir itself,
    /// so an existing `work/` keeps working exactly as it did.
    pub fn local(work_dir: &Path) -> Self {
        Self {
            account_id: None,
            email: "local".into(),
            display_name: Some("Local user".into()),
            is_admin: true,
            home: normalize_root(work_dir),
        }
    }

    /// A signed-in account, homed at `<work_dir>/users/<uuid>`.
    pub fn account(
        work_dir: &Path,
        id: Uuid,
        email: String,
        display_name: Option<String>,
        is_admin: bool,
    ) -> Self {
        Self {
            account_id: Some(id),
            email,
            display_name,
            is_admin,
            home: home_dir(work_dir, id),
        }
    }

    /// Root directory for this user's files.
    ///
    /// Every file a request touches is opened under this path, so it is checked
    /// here, at the one place it is read, as well as where it is built: a home
    /// that is not plain text or still holds a `..` is answered with a path that
    /// does not exist, and every operation under it then fails. The constructors
    /// normalise the path (`normalize_root`) and the server refuses to start on a
    /// work directory that cannot pass (`check_root`), so this branch is not
    /// reached in a running server.
    pub fn home(&self) -> &Path {
        let Some(text) = self.home.to_str() else {
            return Path::new(REFUSED_HOME);
        };
        if text.contains("..") {
            return Path::new(REFUSED_HOME);
        }
        // The home is also handed to helper programs as an argument (`--out
        // <home>/…`), so it must be exactly an absolute, normalised path: one
        // that starts at the root can never be read as an option.
        let normal = normalize_root(Path::new(text));
        let normal_text = normal.to_str().unwrap_or_default();
        if text != normal_text {
            return Path::new(REFUSED_HOME);
        }
        Path::new(text)
    }

    /// Opaque key identifying this user to things that only need to compare
    /// identities — currently the in-memory job registry, which has no reason to
    /// know about accounts or UUIDs.
    pub fn owner_key(&self) -> String {
        match self.account_id {
            Some(id) => id.to_string(),
            None => "local".to_string(),
        }
    }

    /// The account id, or an error for the local user.
    ///
    /// Used by the database-backed endpoints (projects, mission profiles), which
    /// have no meaning without an account.
    pub fn account_id(&self) -> Result<Uuid, ApiError> {
        self.account_id.ok_or_else(|| {
            ApiError(
                StatusCode::NOT_IMPLEMENTED,
                "this endpoint needs a user account; the server is running with SRTC_AUTH=off"
                    .into(),
            )
        })
    }
}

/// Create a user's home directory if it is not there yet.
pub fn ensure_home(user: &CurrentUser) -> Result<(), ApiError> {
    std::fs::create_dir_all(user.home()).map_err(|e| {
        ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!("creating home directory {}: {e}", user.home().display()),
        )
    })
}

/// Where a given account's files live.
pub fn home_dir(work_dir: &Path, id: Uuid) -> PathBuf {
    // The UUID's text form is hex and dashes only: nothing to escape, and it
    // cannot traverse out of `users/`.
    normalize_root(work_dir).join("users").join(id.to_string())
}

/// What `CurrentUser::home` answers for a home it will not hand out. Nothing is
/// ever created here, so reads and writes under it fail.
const REFUSED_HOME: &str = "/nonexistent/srtc-refused-home";

/// `path` made absolute with its `.` and `..` components resolved, without
/// touching the filesystem (the directory may not exist yet). `a/b/../c` becomes
/// `<cwd>/a/c`; a `..` at the root stays at the root.
pub fn normalize_root(path: &Path) -> PathBuf {
    use std::path::Component;
    let absolute = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()
            .map(|cwd| cwd.join(path))
            .unwrap_or_else(|_| path.to_path_buf())
    };
    let mut out = PathBuf::new();
    for comp in absolute.components() {
        match comp {
            Component::ParentDir => {
                out.pop();
            }
            Component::CurDir => {}
            other => out.push(other.as_os_str()),
        }
    }
    out
}

/// Refuse a work directory no user home can be built under: one whose path is
/// not valid UTF-8, or that still contains `..` once normalised (a directory
/// literally named with two dots in a row, such as `my..work`). Called at
/// startup so the operator gets the reason, not a server whose every file
/// request fails.
pub fn check_root(work_dir: &Path) -> anyhow::Result<PathBuf> {
    let root = normalize_root(work_dir);
    let Some(text) = root.to_str() else {
        anyhow::bail!(
            "work directory {} is not valid UTF-8; choose a path that is",
            root.display()
        );
    };
    if text.contains("..") {
        anyhow::bail!(
            "work directory {text} has `..` in a directory name; choose a path without it"
        );
    }
    Ok(root)
}

// --- passwords ---------------------------------------------------------------

/// Argon2id hash of `password` as a PHC string.
///
/// Synchronous and deliberately expensive (tens of milliseconds). Callers must
/// run it on `spawn_blocking` — on the async runtime it would stall every other
/// request in flight, which is also a denial-of-service lever on the login route.
pub fn hash_password(password: &str) -> Result<String> {
    let salt = SaltString::generate(&mut OsRng);
    Argon2::default()
        .hash_password(password.as_bytes(), &salt)
        .map(|h| h.to_string())
        .map_err(|e| anyhow!("hashing password: {e}"))
}

/// Check `password` against a stored PHC string. Same blocking caveat as above.
pub fn verify_password(stored_hash: &str, password: &str) -> bool {
    let Ok(parsed) = PasswordHash::new(stored_hash) else {
        return false;
    };
    Argon2::default()
        .verify_password(password.as_bytes(), &parsed)
        .is_ok()
}

/// A hash to verify against when the account does not exist.
///
/// Without this, "no such user" returns in microseconds while a real account
/// costs an Argon2 verification — a timing difference that tells an attacker
/// which email addresses are registered. Verifying against this constant makes
/// both paths do the same work.
const DUMMY_HASH: &str = "$argon2id$v=19$m=19456,t=2,p=1$c3J0Y3NydGNzcnRjc3J0Yw$\
                          Gp3EJ7CMTQFTZUuqxK4mQ8vLLpwZmfjmCmoTKPLWTfk";

/// Burn the same time a real verification would, and always fail.
fn verify_dummy(password: &str) {
    let _ = verify_password(DUMMY_HASH, password);
}

/// Reject passwords too short to be worth hashing.
///
/// A floor, not a policy: no composition rules, which push people toward
/// `Passw0rd!` rather than length.
pub const MIN_PASSWORD_LEN: usize = 12;

pub fn check_password_strength(password: &str) -> Result<(), ApiError> {
    if password.chars().count() < MIN_PASSWORD_LEN {
        return Err(ApiError(
            StatusCode::BAD_REQUEST,
            format!("password must be at least {MIN_PASSWORD_LEN} characters"),
        ));
    }
    Ok(())
}

// --- session tokens ----------------------------------------------------------

/// 256 bits from the OS CSPRNG, base64url-encoded — the cookie value.
fn new_token() -> String {
    let mut bytes = [0u8; 32];
    OsRng.fill_bytes(&mut bytes);
    base64::engine::general_purpose::URL_SAFE_NO_PAD.encode(bytes)
}

/// What actually goes in the database. The token itself never does.
fn token_hash(token: &str) -> Vec<u8> {
    Sha256::digest(token.as_bytes()).to_vec()
}

/// Mint a session for `user_id` and return the cookie value.
pub async fn start_session(
    pool: &PgPool,
    cfg: &AuthConfig,
    user_id: Uuid,
    user_agent: Option<&str>,
    ip: Option<&str>,
) -> Result<String> {
    let token = new_token();
    let expires_at: DateTime<Utc> = Utc::now() + cfg.session_ttl;
    sessions::create(
        pool,
        &token_hash(&token),
        user_id,
        expires_at,
        user_agent,
        ip,
    )
    .await
    .context("starting session")?;
    Ok(token)
}

/// `Set-Cookie` header value for a freshly minted session.
pub fn session_cookie(cfg: &AuthConfig, token: &str) -> String {
    // SameSite=Lax: the API is same-origin behind nginx (and behind the Vite dev
    // proxy), so Lax costs nothing and stops cross-site form posts from carrying
    // the session — which, together with the origin allowlist, is the CSRF story.
    let mut c = format!(
        "{COOKIE_NAME}={token}; HttpOnly; SameSite=Lax; Path=/; Max-Age={}",
        cfg.session_ttl.num_seconds().max(0)
    );
    if cfg.cookie_secure {
        c.push_str("; Secure");
    }
    c
}

/// `Set-Cookie` header value that clears the session cookie.
pub fn clear_cookie(cfg: &AuthConfig) -> String {
    let mut c = format!("{COOKIE_NAME}=; HttpOnly; SameSite=Lax; Path=/; Max-Age=0");
    if cfg.cookie_secure {
        c.push_str("; Secure");
    }
    c
}

/// Pull the session token out of a `Cookie` header.
fn token_from_cookies(header_value: &str) -> Option<&str> {
    header_value.split(';').find_map(|pair| {
        let (name, value) = pair.split_once('=')?;
        (name.trim() == COOKIE_NAME).then(|| value.trim())
    })
}

// --- middleware --------------------------------------------------------------

/// Resolve the caller and attach a [`CurrentUser`] to the request.
///
/// Runs for every `/api` route. Public routes still pass through it — they are
/// simply not required to produce a user — so there is exactly one place that
/// decides what is reachable without a session.
pub async fn resolve_user(State(state): State<AppState>, mut req: Request, next: Next) -> Response {
    let path = req.uri().path().to_string();
    let cfg = state.auth.clone();

    if !cfg.enabled() {
        req.extensions_mut()
            .insert(CurrentUser::local(&state.work_dir));
        return next.run(req).await;
    }

    let Some(pool) = state.db.clone() else {
        // Auth is on but there is no pool: refuse rather than fall back to the
        // local user, which would silently serve everyone the same home dir.
        return ApiError(
            StatusCode::SERVICE_UNAVAILABLE,
            "authentication is enabled but the database is unavailable".into(),
        )
        .into_response();
    };

    let token = req
        .headers()
        .get(header::COOKIE)
        .and_then(|v| v.to_str().ok())
        .and_then(token_from_cookies)
        .map(str::to_string);

    let resolved = match &token {
        Some(token) => match sessions::lookup(&pool, &token_hash(token)).await {
            Ok(found) => found,
            Err(e) => {
                tracing::error!("session lookup failed: {e:#}");
                return ApiError(
                    StatusCode::SERVICE_UNAVAILABLE,
                    "could not verify the session".into(),
                )
                .into_response();
            }
        },
        None => None,
    };

    if let Some(session) = resolved {
        // Slide the expiry forward so an active user is not logged out mid-run,
        // capped at the absolute lifetime by the UPDATE itself.
        let pool2 = pool.clone();
        let hash = token_hash(token.as_deref().unwrap_or_default());
        let new_expiry = Utc::now() + cfg.session_ttl;
        let max = cfg.session_max_lifetime;
        tokio::spawn(async move {
            if let Err(e) = sessions::touch(&pool2, &hash, new_expiry, max).await {
                tracing::warn!("refreshing session: {e:#}");
            }
        });

        req.extensions_mut().insert(CurrentUser::account(
            &state.work_dir,
            session.user_id,
            session.email,
            session.display_name,
            session.is_admin,
        ));
        return next.run(req).await;
    }

    if PUBLIC_PATHS.contains(&path.as_str()) {
        return next.run(req).await;
    }

    ApiError(StatusCode::UNAUTHORIZED, "sign in to continue".into()).into_response()
}

/// Extract the [`CurrentUser`] the middleware attached.
///
/// Infallible in practice — [`resolve_user`] runs on every `/api` route and
/// either attaches a user or short-circuits with 401. A 500 here means a route
/// was registered outside that layer, which is a wiring bug, not a client error.
pub fn current_user(req: &Request) -> Result<CurrentUser, ApiError> {
    req.extensions()
        .get::<CurrentUser>()
        .cloned()
        .ok_or_else(missing_identity)
}

fn missing_identity() -> ApiError {
    ApiError(
        StatusCode::INTERNAL_SERVER_ERROR,
        "no identity on this request (route registered outside the auth layer)".into(),
    )
}

/// Take `CurrentUser` as a handler argument.
///
/// Every handler that touches the filesystem asks for one and resolves paths
/// under [`CurrentUser::home`]. Making the identity a parameter rather than
/// something a handler may or may not remember to look up is what keeps a new
/// endpoint from silently defaulting to the shared work dir.
#[axum::async_trait]
impl<S: Send + Sync> axum::extract::FromRequestParts<S> for CurrentUser {
    type Rejection = ApiError;

    async fn from_request_parts(
        parts: &mut axum::http::request::Parts,
        _state: &S,
    ) -> std::result::Result<Self, Self::Rejection> {
        parts
            .extensions
            .get::<CurrentUser>()
            .cloned()
            .ok_or_else(missing_identity)
    }
}

// --- login / logout / me -----------------------------------------------------

#[derive(Debug, serde::Deserialize)]
pub struct LoginRequest {
    pub email: String,
    pub password: String,
}

#[derive(Debug, serde::Serialize)]
pub struct MeResponse {
    pub email: String,
    pub display_name: Option<String>,
    pub is_admin: bool,
    /// `false` when the server runs with `SRTC_AUTH=off`.
    pub authenticated: bool,
}

/// Hash on the blocking pool. Argon2 is CPU-bound by design.
async fn hash_blocking(password: String) -> Result<String, ApiError> {
    tokio::task::spawn_blocking(move || hash_password(&password))
        .await
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("hash task: {e}")))?
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("{e:#}")))
}

/// Verify on the blocking pool. `None` for "no such account", which still costs
/// a full verification so the timing does not reveal it.
async fn verify_blocking(stored: Option<String>, password: String) -> Result<bool, ApiError> {
    tokio::task::spawn_blocking(move || match stored {
        Some(hash) => verify_password(&hash, &password),
        None => {
            verify_dummy(&password);
            false
        }
    })
    .await
    .map_err(|e| {
        ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!("verify task: {e}"),
        )
    })
}

pub async fn login(
    state: &AppState,
    req: LoginRequest,
    headers: &axum::http::HeaderMap,
) -> Result<Response, ApiError> {
    let cfg = &state.auth;
    let pool = state.pool()?;
    let (user_agent, ip) = header_hints(headers);
    let (user_agent, ip) = (user_agent.as_deref(), ip.as_deref());

    let user = users::find_by_email(pool, &req.email)
        .await
        .map_err(internal("looking up the account"))?;

    // Deliberately uniform: a wrong password and an unknown address give the same
    // 401 and take the same time, so this route cannot be used to enumerate who
    // has an account.
    let invalid = || {
        ApiError(
            StatusCode::UNAUTHORIZED,
            "incorrect email or password".into(),
        )
    };

    let now = Utc::now();
    if let Some(u) = &user {
        if u.is_disabled() {
            return Err(ApiError(
                StatusCode::FORBIDDEN,
                "this account has been disabled".into(),
            ));
        }
        if u.is_locked(now) {
            return Err(ApiError(
                StatusCode::TOO_MANY_REQUESTS,
                "too many failed sign-in attempts; try again later".into(),
            ));
        }
    }

    let stored = user.as_ref().map(|u| u.password_hash.clone());
    if !verify_blocking(stored, req.password).await? {
        if let Some(u) = &user {
            let attempts =
                users::record_failed_login(pool, u.id, cfg.max_login_attempts, cfg.lockout)
                    .await
                    .map_err(internal("recording the failed sign-in"))?;
            tracing::warn!("failed sign-in for {} (attempt {attempts})", u.email);
        } else {
            tracing::warn!("failed sign-in for unknown address");
        }
        return Err(invalid());
    }

    let user = user.ok_or_else(invalid)?;
    users::clear_failed_logins(pool, user.id)
        .await
        .map_err(internal("clearing the failed-sign-in count"))?;

    // Derived through the same `CurrentUser` the middleware builds, so sign-in
    // and request handling cannot disagree about where a user's files live.
    // Created at sign-in rather than at account creation so an account made by
    // the CLI against a different work dir still lands in the right place, and
    // so a deleted home heals on the next login.
    let identity = CurrentUser::account(
        &state.work_dir,
        user.id,
        user.email.clone(),
        user.display_name.clone(),
        user.is_admin,
    );
    ensure_home(&identity)?;

    let token = start_session(pool, cfg, user.id, user_agent, ip)
        .await
        .map_err(internal("starting the session"))?;

    tracing::info!("signed in: {}", user.email);
    Ok((
        [(header::SET_COOKIE, session_cookie(cfg, &token))],
        Json(MeResponse {
            email: user.email,
            display_name: user.display_name,
            is_admin: user.is_admin,
            authenticated: true,
        }),
    )
        .into_response())
}

/// Pull the session token out of a request's headers.
pub fn token_from_headers(headers: &axum::http::HeaderMap) -> Option<String> {
    headers
        .get(header::COOKIE)
        .and_then(|v| v.to_str().ok())
        .and_then(token_from_cookies)
        .map(str::to_string)
}

/// Revoke one session.
pub async fn end_session(pool: &PgPool, token: &str) -> Result<bool> {
    sessions::delete(pool, &token_hash(token)).await
}

/// Change the caller's password.
///
/// Every other session is dropped, so a password change actually evicts anyone
/// else who was signed in — the usual reason for changing it. The caller's own
/// browser is then re-issued a fresh cookie rather than being signed out of the
/// tab it just used.
pub async fn change_password(
    state: &AppState,
    user_id: Uuid,
    current_password: &str,
    new_password: &str,
    headers: &axum::http::HeaderMap,
) -> Result<Response, ApiError> {
    let cfg = &state.auth;
    let pool = state.pool()?;
    check_password_strength(new_password)?;

    let user = users::find_by_id(pool, user_id)
        .await
        .map_err(internal("looking up the account"))?
        .ok_or_else(|| ApiError(StatusCode::UNAUTHORIZED, "sign in to continue".into()))?;

    if !verify_blocking(
        Some(user.password_hash.clone()),
        current_password.to_string(),
    )
    .await?
    {
        return Err(ApiError(
            StatusCode::FORBIDDEN,
            "the current password is not correct".into(),
        ));
    }

    let hash = hash_blocking(new_password.to_string()).await?;
    users::set_password(pool, user_id, &hash)
        .await
        .map_err(internal("saving the new password"))?;
    let dropped = sessions::delete_all_for_user(pool, user_id)
        .await
        .map_err(internal("revoking sessions"))?;
    tracing::info!(
        "password changed for {} ({dropped} session(s) revoked)",
        user.email
    );

    let (ua, ip) = header_hints(headers);
    let token = start_session(pool, cfg, user_id, ua.as_deref(), ip.as_deref())
        .await
        .map_err(internal("starting the replacement session"))?;

    Ok((
        [(header::SET_COOKIE, session_cookie(cfg, &token))],
        Json(serde_json::json!({ "ok": true, "sessions_revoked": dropped })),
    )
        .into_response())
}

/// Self-service registration, allowed only when `SRTC_SIGNUP=open`.
pub async fn register(
    state: &AppState,
    req: LoginRequest,
    headers: &axum::http::HeaderMap,
) -> Result<Response, ApiError> {
    let cfg = &state.auth;
    if !cfg.enabled() {
        return Err(ApiError(
            StatusCode::NOT_IMPLEMENTED,
            "this server runs without accounts (SRTC_AUTH=off)".into(),
        ));
    }
    if cfg.signup != SignupMode::Open {
        return Err(ApiError(
            StatusCode::FORBIDDEN,
            "this server does not allow self-service registration; ask an administrator \
             for an account"
                .into(),
        ));
    }
    let pool = state.pool()?;
    let email = req.email.trim().to_string();
    if !email.contains('@') || email.len() < 3 {
        return Err(ApiError(
            StatusCode::BAD_REQUEST,
            "enter a valid email address".into(),
        ));
    }
    check_password_strength(&req.password)?;

    if users::find_by_email(pool, &email)
        .await
        .map_err(internal("checking for an existing account"))?
        .is_some()
    {
        return Err(ApiError(
            StatusCode::CONFLICT,
            "an account with that email already exists".into(),
        ));
    }

    let hash = hash_blocking(req.password).await?;
    let user = users::create(pool, &email, &hash, None, false)
        .await
        .map_err(internal("creating the account"))?;

    ensure_home(&CurrentUser::account(
        &state.work_dir,
        user.id,
        user.email.clone(),
        user.display_name.clone(),
        user.is_admin,
    ))?;

    let (ua, ip) = header_hints(headers);
    let token = start_session(pool, cfg, user.id, ua.as_deref(), ip.as_deref())
        .await
        .map_err(internal("starting the session"))?;

    tracing::info!("registered: {}", user.email);
    Ok((
        StatusCode::CREATED,
        [(header::SET_COOKIE, session_cookie(cfg, &token))],
        Json(MeResponse {
            email: user.email,
            display_name: user.display_name,
            is_admin: user.is_admin,
            authenticated: true,
        }),
    )
        .into_response())
}

/// User-agent and best-effort client IP, for the session audit trail only.
fn header_hints(headers: &axum::http::HeaderMap) -> (Option<String>, Option<String>) {
    let ua = headers
        .get(header::USER_AGENT)
        .and_then(|v| v.to_str().ok())
        .map(|s| s.chars().take(400).collect());
    let ip = headers
        .get("x-forwarded-for")
        .or_else(|| headers.get("x-real-ip"))
        .and_then(|v| v.to_str().ok())
        .and_then(|s| s.split(',').next())
        .map(|s| s.trim().chars().take(64).collect());
    (ua, ip)
}

/// Map a store error to a 500 with context, without leaking the SQL to the client.
fn internal(what: &'static str) -> impl Fn(anyhow::Error) -> ApiError {
    move |e| {
        tracing::error!("{what}: {e:#}");
        ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("{what} failed"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A password made up at run time. The tests below need *a* password, not a
    /// particular one, and a literal in the source reads to a static analyser
    /// (and to a reader skimming for credentials) like a hard-coded secret.
    fn fresh_password() -> String {
        format!("{} {}", new_token(), new_token())
    }

    #[test]
    fn password_round_trips_and_rejects_the_wrong_one() {
        let password = fresh_password();
        let hash = hash_password(&password).unwrap();
        assert!(verify_password(&hash, &password));
        // One character different, and a different password altogether.
        let mut near = password.clone();
        near.push('x');
        assert!(!verify_password(&hash, &near));
        assert!(!verify_password(&hash, &password[1..]));
        assert!(!verify_password(&hash, &fresh_password()));
        let empty = String::new();
        assert!(!verify_password(&hash, &empty));
    }

    #[test]
    fn hashes_are_salted_so_equal_passwords_differ() {
        let password = fresh_password();
        let a = hash_password(&password).unwrap();
        let b = hash_password(&password).unwrap();
        assert_ne!(
            a, b,
            "identical passwords must not produce identical hashes"
        );
        assert!(verify_password(&a, &password));
        assert!(verify_password(&b, &password));
    }

    #[test]
    fn a_stored_hash_never_contains_the_password() {
        let password = fresh_password();
        let hash = hash_password(&password).unwrap();
        assert!(!hash.contains(&password));
        let first_word = password.split(' ').next().unwrap();
        assert!(!hash.contains(first_word));
        assert!(hash.starts_with("$argon2id$"));
    }

    /// The constant used to equalise timing for unknown accounts has to actually
    /// parse, or the "no such user" path would return early and be fast again.
    #[test]
    fn the_dummy_hash_is_a_valid_argon2_hash() {
        assert!(
            PasswordHash::new(DUMMY_HASH).is_ok(),
            "DUMMY_HASH must parse"
        );
        assert!(!verify_password(DUMMY_HASH, &fresh_password()));
    }

    #[test]
    fn tokens_are_unique_and_long() {
        let a = new_token();
        let b = new_token();
        assert_ne!(a, b);
        // 32 bytes base64url-encoded, unpadded.
        assert_eq!(a.len(), 43);
        assert!(!a.contains('+') && !a.contains('/') && !a.contains('='));
    }

    #[test]
    fn the_stored_hash_is_not_the_token() {
        let token = new_token();
        let hash = token_hash(&token);
        assert_eq!(hash.len(), 32);
        assert_ne!(hash, token.as_bytes());
        // Same token always hashes the same way, or lookup could never match.
        assert_eq!(hash, token_hash(&token));
    }

    #[test]
    fn cookies_are_parsed_out_of_a_crowded_header() {
        assert_eq!(token_from_cookies("srtc_session=abc123"), Some("abc123"));
        assert_eq!(
            token_from_cookies("theme=dark; srtc_session=abc123; other=1"),
            Some("abc123")
        );
        assert_eq!(token_from_cookies("theme=dark"), None);
        assert_eq!(token_from_cookies(""), None);
        // A cookie whose *name ends with* ours must not match.
        assert_eq!(token_from_cookies("not_srtc_session=abc"), None);
    }

    #[test]
    fn the_session_cookie_is_locked_down() {
        let cfg = AuthConfig {
            mode: AuthMode::On,
            signup: SignupMode::Disabled,
            cookie_secure: false,
            session_ttl: Duration::hours(12),
            session_max_lifetime: Duration::days(30),
            max_login_attempts: 10,
            lockout: Duration::minutes(15),
            allowed_origins: Vec::new(),
        };
        let c = session_cookie(&cfg, "tok");
        assert!(c.contains("HttpOnly"), "{c}");
        assert!(c.contains("SameSite=Lax"), "{c}");
        assert!(c.contains("Max-Age=43200"), "{c}");
        assert!(!c.contains("Secure"), "Secure must follow the config: {c}");

        let secure = AuthConfig {
            cookie_secure: true,
            ..cfg
        };
        assert!(session_cookie(&secure, "tok").contains("; Secure"));
        assert!(clear_cookie(&secure).contains("Max-Age=0"));
    }

    #[test]
    fn short_passwords_are_refused() {
        assert!(check_password_strength(&"a".repeat(MIN_PASSWORD_LEN / 2)).is_err());
        assert!(check_password_strength(&"a".repeat(MIN_PASSWORD_LEN - 1)).is_err());
        assert!(check_password_strength(&"a".repeat(MIN_PASSWORD_LEN)).is_ok());
    }

    #[test]
    fn a_local_user_is_homed_at_the_work_dir_and_an_account_is_not() {
        let work = Path::new("/srv/work");
        let local = CurrentUser::local(work);
        assert_eq!(local.home(), work);
        assert!(local.account_id.is_none());

        let id = Uuid::new_v4();
        let acct = CurrentUser::account(work, id, "a@b.com".into(), None, false);
        assert_eq!(acct.home(), work.join("users").join(id.to_string()));
        assert!(
            acct.home().starts_with(work),
            "a home must stay under the work dir"
        );
    }

    #[test]
    fn a_home_is_normalised_and_one_that_cannot_be_is_refused() {
        // `..` and `.` in the work dir are resolved before any home is built.
        let local = CurrentUser::local(Path::new("/srv/other/../work/."));
        assert_eq!(local.home(), Path::new("/srv/work"));
        let id = Uuid::new_v4();
        let acct = CurrentUser::account(
            Path::new("/srv/x/../work"),
            id,
            "a@b.com".into(),
            None,
            false,
        );
        assert_eq!(
            acct.home(),
            Path::new("/srv/work/users").join(id.to_string())
        );
        assert_eq!(normalize_root(Path::new("/../../etc")), Path::new("/etc"));

        // A directory NAME holding two dots survives normalisation; such a home is
        // not handed out, and the server refuses to start on it.
        let odd = CurrentUser::local(Path::new("/srv/my..work"));
        assert_eq!(odd.home(), Path::new(REFUSED_HOME));
        assert!(check_root(Path::new("/srv/my..work")).is_err());
        assert_eq!(
            check_root(Path::new("/srv/a/../work")).unwrap(),
            Path::new("/srv/work")
        );
    }

    #[test]
    fn auth_and_signup_modes_parse_forgivingly() {
        use std::str::FromStr;
        assert_eq!(AuthMode::from_str("ON").unwrap(), AuthMode::On);
        assert_eq!(AuthMode::from_str(" off ").unwrap(), AuthMode::Off);
        assert_eq!(AuthMode::from_str("1").unwrap(), AuthMode::On);
        assert!(AuthMode::from_str("maybe").is_err());

        assert_eq!(
            SignupMode::from_str("Disabled").unwrap(),
            SignupMode::Disabled
        );
        assert_eq!(SignupMode::from_str("open").unwrap(), SignupMode::Open);
        assert!(
            SignupMode::from_str("invite").is_err(),
            "invite mode is not built"
        );
    }
}
