//! SRTC 3D geometry viewer backend.
//!
//! Parses an MCNP-subset CSG deck into a renderable scene (geometry meshed to
//! transport truth + cell/material/density metadata) and serves it, plus the
//! built React frontend, to a browser.
//!
//! This is a library so the router can be exercised from integration tests
//! (`tower::ServiceExt::oneshot` against [`app`]) without binding a port. The
//! `srtc-viewer` binary in `main.rs` is a thin wrapper over [`Cli`] + [`run`].

mod admin;
mod auth;
mod db;
mod deck;
mod elements;
mod integrity;
mod jobs;
mod materials;
mod mesh;
mod rays;
mod results;
mod runspec;
mod scene;
mod script;
mod shapes;
mod spectra;
mod store;
mod user_api;

use std::collections::HashMap;
use std::net::SocketAddr;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use std::time::{SystemTime, UNIX_EPOCH};

use anyhow::{Context, Result};
use axum::{
    extract::{Path as AxPath, State},
    http::StatusCode,
    response::{IntoResponse, Json},
    routing::{delete, get, post},
    Router,
};
use clap::Parser;
use serde::Deserialize;
use tower_http::cors::CorsLayer;
use tower_http::services::ServeDir;
use tower_http::trace::TraceLayer;

use crate::jobs::{BatchMember, JobRegistry, ResultParser, TrackDump};
use crate::scene::SceneModel;

#[derive(Debug, Parser)]
#[command(
    name = "srtc-viewer",
    about = "Web backend for the SRTC 3D geometry viewer"
)]
pub struct Cli {
    /// Address to bind. Defaults to `0.0.0.0` so the viewer is reachable from other
    /// machines on the LAN; pass `--host 127.0.0.1` to restrict to this machine.
    #[arg(long, default_value = "0.0.0.0")]
    host: String,
    /// Port to listen on.
    #[arg(long, default_value_t = 8080)]
    port: u16,
    /// Directory of the built frontend (Vite `dist`) to serve at `/`.
    #[arg(long, env = "SRTC_WEB_DIR")]
    web_dir: Option<PathBuf>,
    /// Voxel samples per axis for meshed (non-primitive) regions.
    #[arg(long, default_value_t = mesh::DEFAULT_GRID)]
    grid: usize,
    /// Scratch/output directory for calculation jobs (a volume in containers).
    ///
    /// `global` so it can be given on either side of an `admin` subcommand —
    /// `admin add-user` needs it to create the new account's home directory.
    #[arg(long, env = "SRTC_WORK_DIR", default_value = "work", global = true)]
    work_dir: PathBuf,
    /// Path to the `srtc` binary (built with `--features geometry_3d`).
    #[arg(long, env = "SRTC_BIN", default_value = "target/release/srtc")]
    srtc_bin: PathBuf,
    /// Path to the `srtc-cad` binary (STEP import; `cargo build -p srtc-cad --release`).
    #[arg(long, env = "SRTC_CAD_BIN", default_value = "target/release/srtc-cad")]
    srtc_cad_bin: PathBuf,
    /// Physics data directory for adjoint MC (`xs_path`/`source_path`).
    #[arg(long, env = "SRTC_DATA_DIR", default_value = "data/processed/jendl-5")]
    data_dir: PathBuf,
    /// Directory of shipped dose-depth curves for raytrace.
    #[arg(
        long,
        env = "SRTC_CURVES_DIR",
        default_value = "examples/raytrace/curves"
    )]
    curves_dir: PathBuf,
    /// Directory named run-output folders (DetectorDose.txt / DetectorSpectrum.txt) are
    /// written under, from the Raytrace and Adjoint MC tabs' "save outputs" field.
    #[arg(long, env = "SRTC_OUTPUTS_DIR", default_value = "outputs")]
    outputs_dir: PathBuf,
    /// SRTC material registry CSV (id,name,slug,density,…).
    #[arg(
        long,
        env = "SRTC_MATERIALS_CSV",
        default_value = "data/compendium/materials.csv"
    )]
    materials_csv: PathBuf,
    /// Default proton source spectrum (AP9) for the Environment tab.
    #[arg(
        long,
        env = "SRTC_DEFAULT_PROTON_CSV",
        default_value = "test_spectrums/batch_example_proton.dat"
    )]
    default_proton_csv: PathBuf,
    /// Default electron source spectrum (AE9 IRENE export) for the Environment tab.
    #[arg(
        long,
        env = "SRTC_DEFAULT_ELECTRON_CSV",
        default_value = "test_spectrums/batch_example_electron.dat"
    )]
    default_electron_csv: PathBuf,
    /// Directory of heavy-ion environment files (OLTARIS BON2020 format) offered
    /// in the Environment tab's heavy-ion panel.
    #[arg(
        long,
        env = "SRTC_HI_ENV_DIR",
        default_value = "test_spectrums/oltaris_bon2020_hi/spectrums"
    )]
    hi_env_dir: PathBuf,
    /// Heavy-ion environment loaded by default in the Environment tab — a bare
    /// file name within `--hi-env-dir`. The BON2020 *boundary* flux is the free-space
    /// GCR spectrum, which is the sensible starting environment; the `hi_Flux_*gcm2`
    /// files in the same directory are already-transported spectra behind aluminium
    /// and would double-count shielding if used as a source.
    #[arg(
        long,
        env = "SRTC_DEFAULT_HI_ENV",
        default_value = "hi_flux_boundary.dat"
    )]
    default_hi_env: String,

    // --- script console -----------------------------------------------------
    /// Who may run Python scripts from the Script panel: `local` (a browser on
    /// this machine), `on` (any client that can reach the server) or `off`.
    ///
    /// A script runs as the user this server runs as. A server with accounts
    /// (`--auth on`) refuses scripts whatever this says.
    #[arg(long, env = "SRTC_SCRIPT_CONSOLE", default_value = "local")]
    script_console: script::ScriptConsole,
    /// The Python that runs scripts. It needs the `srtc` package, which a
    /// checkout's `python/src` supplies without installing.
    #[arg(long, env = "SRTC_PYTHON", default_value = "python3")]
    python: PathBuf,
    /// Stop a script after this many seconds (0: no limit).
    #[arg(long, env = "SRTC_SCRIPT_TIMEOUT_S", default_value_t = 86_400)]
    script_timeout_s: u64,

    // --- accounts -----------------------------------------------------------
    /// Require accounts (`on`) or run as a single local user (`off`).
    ///
    /// Off by default so a native `scripts/restart_viewer.sh` run needs no
    /// database and no login. The shared container deployment sets it to `on`.
    #[arg(long, env = "SRTC_AUTH", default_value = "off")]
    auth: auth::AuthMode,
    /// Postgres connection URL. Required when `--auth on`, and by every `admin`
    /// subcommand. `global` so it may be given on either side of the subcommand.
    #[arg(long, env = "SRTC_DATABASE_URL", global = true)]
    database_url: Option<String>,
    /// Maximum Postgres connections in the pool.
    #[arg(long, env = "SRTC_DB_MAX_CONNECTIONS", default_value_t = 10)]
    db_max_connections: u32,
    /// Who may create an account: `disabled` (admin CLI only) or `open`.
    #[arg(long, env = "SRTC_SIGNUP", default_value = "disabled")]
    signup: auth::SignupMode,
    /// Set `Secure` on the session cookie. Turn this on wherever TLS terminates
    /// in front of the server; leaving it off is what lets plain-HTTP LAN
    /// deployments log in at all.
    #[arg(
        long,
        env = "SRTC_COOKIE_SECURE",
        default_value = "false",
        num_args = 0..=1,
        default_missing_value = "true",
        value_parser = parse_bool_flag,
    )]
    cookie_secure: bool,
    /// Hours of inactivity before a session expires.
    #[arg(long, env = "SRTC_SESSION_TTL_HOURS", default_value_t = 12)]
    session_ttl_hours: i64,
    /// Absolute session lifetime in days, however active the user is.
    #[arg(long, env = "SRTC_SESSION_MAX_DAYS", default_value_t = 30)]
    session_max_days: i64,
    /// Failed sign-ins before an account is locked out.
    #[arg(long, env = "SRTC_MAX_LOGIN_ATTEMPTS", default_value_t = 10)]
    max_login_attempts: i32,
    /// Minutes an account stays locked out.
    #[arg(long, env = "SRTC_LOCKOUT_MINUTES", default_value_t = 15)]
    lockout_minutes: i64,
    /// Comma-separated browser origins allowed to call the API cross-origin.
    ///
    /// Empty by default, which is correct for both real deployments: nginx and
    /// the Vite dev server both proxy `/api`, so the browser sees one origin and
    /// no CORS is involved. Set this only for a split-origin setup.
    #[arg(long, env = "SRTC_ALLOWED_ORIGINS", value_delimiter = ',')]
    allowed_origins: Vec<String>,

    #[command(subcommand)]
    command: Option<Command>,
}

/// Parse a boolean flag that may also arrive through the environment.
///
/// clap's stock `bool` parser takes only `true`/`false`, but env-var booleans are
/// conventionally `1`/`0` — which is what the compose files and
/// `docs/AUTH_AND_USERS.md` document for `SRTC_COOKIE_SECURE`. Accept both
/// spellings so a documented value can never fail the process at startup.
fn parse_bool_flag(s: &str) -> Result<bool, String> {
    match s.trim().to_ascii_lowercase().as_str() {
        "1" | "true" | "yes" | "on" => Ok(true),
        "0" | "false" | "no" | "off" => Ok(false),
        other => Err(format!(
            "expected a boolean (1/0, true/false, yes/no, on/off), got {other:?}"
        )),
    }
}

impl Cli {
    fn auth_config(&self) -> auth::AuthConfig {
        auth::AuthConfig {
            mode: self.auth,
            signup: self.signup,
            cookie_secure: self.cookie_secure,
            session_ttl: chrono::Duration::hours(self.session_ttl_hours.max(1)),
            session_max_lifetime: chrono::Duration::days(self.session_max_days.max(1)),
            max_login_attempts: self.max_login_attempts.max(1),
            lockout: chrono::Duration::minutes(self.lockout_minutes.max(1)),
            allowed_origins: self.allowed_origins.clone(),
        }
    }
}

/// CORS policy for the API.
///
/// `CorsLayer::permissive()` used to be here. It cannot stay once the session
/// lives in a cookie: permissive answers every origin with `*`, and browsers
/// refuse to send credentials to a wildcard — so it is simultaneously too open
/// and non-functional. Both real deployments are same-origin (nginx proxies
/// `/api` in production, Vite proxies it in dev), so the default is to send no
/// cross-origin headers at all and only relax for explicitly named origins.
fn cors_layer(allowed_origins: &[String]) -> CorsLayer {
    use axum::http::{HeaderValue, Method};

    if allowed_origins.is_empty() {
        return CorsLayer::new();
    }
    let origins: Vec<HeaderValue> = allowed_origins
        .iter()
        .filter_map(|o| match o.trim().parse::<HeaderValue>() {
            Ok(v) => Some(v),
            Err(_) => {
                tracing::warn!("ignoring malformed allowed origin '{o}'");
                None
            }
        })
        .collect();
    tracing::info!("CORS: allowing {} cross-origin caller(s)", origins.len());
    CorsLayer::new()
        .allow_origin(origins)
        .allow_credentials(true)
        .allow_methods([
            Method::GET,
            Method::POST,
            Method::PUT,
            Method::DELETE,
            Method::OPTIONS,
        ])
        .allow_headers([axum::http::header::CONTENT_TYPE])
}

/// Optional subcommands. With none, the binary serves — so every existing
/// `srtc-viewer --port ...` invocation is unchanged.
#[derive(Debug, clap::Subcommand)]
enum Command {
    /// Manage accounts (requires `--database-url`).
    Admin {
        #[command(subcommand)]
        action: admin::AdminAction,
    },
}

#[derive(Clone)]
pub struct AppState {
    grid: usize,
    work_dir: PathBuf,
    srtc_bin: PathBuf,
    srtc_cad_bin: PathBuf,
    data_dir: PathBuf,
    curves_dir: PathBuf,
    outputs_dir: PathBuf,
    materials_csv: PathBuf,
    default_proton_csv: PathBuf,
    default_electron_csv: PathBuf,
    hi_env_dir: PathBuf,
    default_hi_env: String,
    script_console: script::ScriptConsole,
    python: PathBuf,
    script_timeout: Option<std::time::Duration>,
    /// Parsed heavy-ion environments, keyed by (path, mtime, with_let). The
    /// parse subprocesses `srtc hi-environment`, which the Environment tab hits
    /// on every selection; the result only changes when the file does.
    hi_env_cache: Arc<Mutex<HashMap<(PathBuf, std::time::SystemTime, bool), serde_json::Value>>>,
    jobs: JobRegistry,
    /// `None` when running with `SRTC_AUTH=off` — there is no database at all.
    db: Option<sqlx::postgres::PgPool>,
    auth: Arc<auth::AuthConfig>,
}

impl AppState {
    /// The connection pool, or a 503 explaining that this server has no database.
    pub(crate) fn pool(&self) -> Result<&sqlx::postgres::PgPool, ApiError> {
        self.db.as_ref().ok_or_else(|| {
            ApiError(
                StatusCode::SERVICE_UNAVAILABLE,
                "this server is running without a database (SRTC_AUTH=off)".into(),
            )
        })
    }

    /// Build the server state from parsed CLI/environment configuration.
    ///
    /// Resolves the work dir loudly. It defaults to the relative `work`, so a
    /// native launch from an unexpected CWD — or one whose work dir is owned by
    /// another user after a root-owned container run — otherwise fails later as
    /// a confusing EACCES on the first upload rather than here at startup.
    pub async fn from_cli(cli: &Cli) -> Result<Self> {
        let work_dir = auth::check_root(&cli.work_dir)
            .with_context(|| format!("resolving work dir {}", cli.work_dir.display()))?;
        std::fs::create_dir_all(&work_dir)
            .with_context(|| format!("creating work dir {}", work_dir.display()))?;
        tracing::info!("work dir: {}", work_dir.display());

        let auth_cfg = cli.auth_config();
        let db = if auth_cfg.enabled() {
            let url = cli.database_url.as_deref().ok_or_else(|| {
                anyhow::anyhow!(
                    "SRTC_AUTH=on requires SRTC_DATABASE_URL (a Postgres connection URL)"
                )
            })?;
            tracing::info!("database: {}", db::redact(url));
            let pool = db::connect(url, cli.db_max_connections).await?;
            // A server with accounts enabled and no accounts is unusable and the
            // reason is not obvious from the login screen, so say so at startup.
            match store::users::count(&pool).await {
                Ok(0) => tracing::warn!(
                    "no accounts exist yet — create one with: \
                     srtc-viewer admin add-user --email <you@example.com> --password-stdin --admin"
                ),
                Ok(n) => tracing::info!("{n} account(s)"),
                Err(e) => tracing::warn!("counting accounts: {e:#}"),
            }
            Some(pool)
        } else {
            tracing::info!(
                "authentication is OFF — single local user, home directory is the work dir"
            );
            None
        };

        Ok(Self {
            grid: cli.grid,
            work_dir,
            srtc_bin: cli.srtc_bin.clone(),
            srtc_cad_bin: cli.srtc_cad_bin.clone(),
            data_dir: cli.data_dir.clone(),
            curves_dir: cli.curves_dir.clone(),
            outputs_dir: cli.outputs_dir.clone(),
            materials_csv: cli.materials_csv.clone(),
            default_proton_csv: cli.default_proton_csv.clone(),
            default_electron_csv: cli.default_electron_csv.clone(),
            hi_env_dir: cli.hi_env_dir.clone(),
            default_hi_env: cli.default_hi_env.clone(),
            script_console: cli.script_console,
            python: cli.python.clone(),
            script_timeout: (cli.script_timeout_s > 0)
                .then(|| std::time::Duration::from_secs(cli.script_timeout_s)),
            hi_env_cache: Arc::new(Mutex::new(HashMap::new())),
            jobs: JobRegistry::new(),
            db,
            auth: Arc::new(auth_cfg),
        })
    }

    /// Env for srtc subprocesses so runtime user-defined materials resolve in the
    /// physics registry and data pipeline.
    ///
    /// Points at the *caller's* home, which is what makes per-user materials work
    /// end to end with no change to the `srtc` binary: the child reads the
    /// `user_materials.csv` pair belonging to whoever launched the run. In
    /// auth-off mode the home is the work dir, so this is unchanged from before
    /// accounts existed.
    fn user_materials_env(user: &auth::CurrentUser) -> Vec<(String, String)> {
        let mut env = Vec::new();
        if let Ok(dir) = abs(user.home()) {
            env.push((
                "SRTC_USER_MATERIALS_DIR".to_string(),
                dir.to_string_lossy().to_string(),
            ));
        }
        env
    }
}

/// Request body for `/api/geometry/load`: a base deck (raw text or a server path,
/// both optional so the GUI can start from scratch) plus any GUI-authored shapes.
#[derive(Debug, Deserialize)]
struct LoadRequest {
    #[serde(default)]
    deck_text: Option<String>,
    #[serde(default)]
    path: Option<String>,
    #[serde(default)]
    shapes: Vec<shapes::UserShape>,
    #[serde(default)]
    detectors: Vec<scene::PointDetector>,
    #[serde(default)]
    grid: Option<usize>,
    /// Drop point detectors parsed from the deck (the viewer owns them via `detectors`).
    #[serde(default)]
    omit_deck_point_detectors: bool,
    /// Geometry token from a previous response; when it still matches, the
    /// regions + mesh payloads are elided (`geometry_reused = true`).
    #[serde(default)]
    known_geometry_token: Option<String>,
    /// Prototype-set token from a previous response; when it still matches,
    /// just the mesh-prototype payload is elided (`mesh_protos_reused = true`).
    #[serde(default)]
    known_mesh_protos_token: Option<String>,
}

/// Initialise tracing from `RUST_LOG`. Called by the binary; tests skip it so
/// they don't fight over the process-global subscriber.
pub fn init_tracing() {
    tracing_subscriber::fmt()
        .with_env_filter(
            tracing_subscriber::EnvFilter::try_from_default_env()
                .unwrap_or_else(|_| "info,tower_http=info".into()),
        )
        .init();
}

/// Run whatever the command line asked for: a subcommand, or the server.
pub async fn dispatch(cli: Cli) -> Result<()> {
    match cli.command {
        Some(Command::Admin { action }) => {
            let work_dir = auth::check_root(&cli.work_dir)?;
            admin::run(action, cli.database_url.as_deref(), &work_dir).await
        }
        None => run(cli).await,
    }
}

/// Resolve configuration, build the router, and serve until shutdown.
pub async fn run(cli: Cli) -> Result<()> {
    // Announce the build up front so a log tail identifies the running code without
    // an /api/health round-trip.
    tracing::info!(
        "srtc-viewer {} (commit {}, built {})",
        env!("CARGO_PKG_VERSION"),
        env!("SRTC_GIT_COMMIT"),
        env!("SRTC_BUILT_AT"),
    );
    let state = AppState::from_cli(&cli).await?;

    // Expired sessions are already unusable — `sessions::lookup` filters on
    // `expires_at` — so this is housekeeping, not enforcement. Doing it on a
    // timer rather than per request keeps a DELETE off the hot path.
    if let Some(pool) = state.db.clone() {
        tokio::spawn(async move {
            let mut tick = tokio::time::interval(std::time::Duration::from_secs(3600));
            loop {
                tick.tick().await;
                match store::sessions::purge_expired(&pool).await {
                    Ok(0) => {}
                    Ok(n) => tracing::info!("purged {n} expired session(s)"),
                    Err(e) => tracing::warn!("purging expired sessions: {e:#}"),
                }
            }
        });
    }

    let app = app(state, cli.web_dir.as_deref());

    let addr: SocketAddr = format!("{}:{}", cli.host, cli.port)
        .parse()
        .with_context(|| format!("invalid bind address {}:{}", cli.host, cli.port))?;
    let listener = tokio::net::TcpListener::bind(addr)
        .await
        .with_context(|| format!("binding {addr}"))?;
    tracing::info!("SRTC viewer server listening on http://{addr}");
    if cli.host == "0.0.0.0" {
        // The address is not looked up: finding it portably means opening a socket
        // towards some outside host, and this server names no outside host.
        tracing::info!(
            "  reachable from other machines at this machine's address, port {} \
             (--host 127.0.0.1 keeps it local)",
            cli.port
        );
    }

    // The connection's address is what tells the script console a browser on
    // this machine from one elsewhere on the network.
    axum::serve(
        listener,
        app.into_make_service_with_connect_info::<SocketAddr>(),
    )
    .with_graceful_shutdown(shutdown_signal())
    .await
    .context("server error")?;
    Ok(())
}

/// Build the API router, serving the built frontend at `/` when `web_dir` is set.
///
/// Split out of [`run`] so integration tests can drive the real routes through
/// `tower::ServiceExt::oneshot` without binding a port.
pub fn app(state: AppState, web_dir: Option<&Path>) -> Router {
    let allowed_origins = state.auth.allowed_origins.clone();
    let mut app = Router::new()
        .route("/api/health", get(health))
        // Accounts. `/api/auth/config` and `/api/auth/login` are reachable
        // without a session (see auth::PUBLIC_PATHS); the rest are not.
        .route("/api/auth/config", get(auth_config))
        .route("/api/auth/login", post(auth_login))
        .route("/api/auth/logout", post(auth_logout))
        .route("/api/auth/me", get(auth_me))
        .route("/api/auth/change-password", post(auth_change_password))
        .route("/api/auth/register", post(auth_register))
        .route("/api/geometry/load", post(load_geometry))
        .route("/api/geometry/save", post(save_geometry))
        .route("/api/project/save", post(save_project))
        .route("/api/project/load", post(load_project))
        .route("/api/geometry/set_material", post(set_material))
        .route("/api/geometry/rays", post(trace_rays))
        .route("/api/geometry/rays/many", post(trace_rays_many))
        .route("/api/geometry/integrity", post(check_integrity))
        .route("/api/materials", get(list_materials).post(create_material))
        .route("/api/materials/:id", delete(delete_material))
        .route("/api/elements", get(list_elements))
        .route("/api/niel/:slug", get(get_niel_curves))
        .route(
            "/api/jobs/build_adjoint_data",
            post(start_build_adjoint_data),
        )
        .route("/api/jobs/build_material", post(start_build_material))
        .route("/api/data/status", get(get_data_status))
        .route("/api/data/rebuild", post(start_rebuild_data))
        .route("/api/forward-materials", get(list_forward_materials))
        .route("/api/curves", get(list_curves))
        // Query params (not path segments) so a nested curve name — e.g. a
        // curve saved under an output folder, `leo_600km/mission_1d.csv` —
        // doesn't need slash-in-a-path-segment encoding tricks.
        .route("/api/curves/detail", get(get_curve))
        .route("/api/curves/spectra", get(list_curve_spectra))
        .route("/api/curves/spectrum", get(get_curve_spectrum))
        .route("/api/curves/heavy-ions", get(get_curve_heavy_ions))
        .route("/api/default-spectra", get(default_spectra))
        .route("/api/hi-environments", get(list_hi_environments))
        .route("/api/hi-environment", get(get_hi_environment))
        .route("/api/hi-environment/upload", post(upload_hi_environment))
        .route("/api/hi-environment/raw", get(get_hi_environment_raw))
        .route("/api/jobs", get(list_jobs))
        .route("/api/jobs/:id", get(get_job))
        .route("/api/jobs/:id/cancel", post(script::cancel))
        .route("/api/jobs/script", post(script::start))
        .route("/api/script/status", get(script::status))
        .route("/api/script/api", get(script::package_api))
        .route("/api/jobs/:id/tracks", get(get_job_tracks))
        .route("/api/jobs/:id/spectrum", get(get_job_spectrum))
        .route("/api/jobs/:id/basis", post(put_job_basis))
        .route("/api/jobs/raytrace", post(start_raytrace))
        .route("/api/jobs/dose_depth_curve", post(start_dose_depth_curve))
        .route("/api/jobs/hi_depth_sweep", post(start_hi_depth_sweep))
        .route("/api/jobs/adjoint", post(start_adjoint))
        .route("/api/jobs/adjoint_point", post(start_adjoint_point))
        .route("/api/jobs/adjoint_set", post(start_adjoint_set))
        .route("/api/jobs/forward_3d", post(start_forward_3d))
        .route("/api/jobs/forward_tracks", post(start_forward_tracks))
        .route("/api/step/upload", post(upload_step))
        .route("/api/step/imports", get(list_step_imports))
        .route("/api/jobs/step_import", post(start_step_import))
        .route(
            "/api/export/detector-outputs",
            post(export_detector_outputs),
        )
        // Run history, read back off disk — see results.rs for why it is disk-backed
        // rather than served from the (capped, restart-wiped) job registry.
        // Saved projects and mission profiles (named records the user owns),
        // and their home directory.
        .route(
            "/api/projects",
            get(user_api::list_projects).post(user_api::save_project_record),
        )
        .route(
            "/api/projects/:id",
            get(user_api::get_project_record).delete(user_api::delete_project_record),
        )
        .route(
            "/api/projects/:id/rename",
            post(user_api::rename_project_record),
        )
        .route(
            "/api/mission-profiles",
            get(user_api::list_mission_profiles).post(user_api::save_mission_profile),
        )
        .route(
            "/api/mission-profiles/:id",
            get(user_api::get_mission_profile).delete(user_api::delete_mission_profile),
        )
        .route(
            "/api/mission-profiles/:id/rename",
            post(user_api::rename_mission_profile),
        )
        .route(
            "/api/files",
            get(user_api::list_files).delete(user_api::delete_path),
        )
        .route("/api/files/download", get(user_api::download_file))
        .route("/api/files/upload", post(user_api::upload_file))
        .route("/api/files/mkdir", post(user_api::make_directory))
        .route("/api/results", get(list_results))
        .route("/api/results/prune", post(prune_results))
        .route("/api/results/:id", get(get_result).delete(delete_result))
        .route("/api/results/:id/file", get(get_result_file))
        .route("/api/results/:id/result", get(get_result_parsed))
        .route("/api/results/:id/curve-doses", post(result_curve_doses))
        .route("/api/results/:id/spectrum", get(get_result_spectrum))
        // STEP uploads are large; the 2 MB axum default is far too small.
        .layer(axum::extract::DefaultBodyLimit::max(1 << 30))
        // One error format. A handler's own errors are `{"error": …}`, but a
        // rejected extractor (missing field, malformed JSON, bad query or id)
        // answered in plain text and 405 / 413 with nothing, each of which the
        // browser could only show as "HTTP 422".
        .layer(axum::middleware::from_fn(json_errors))
        // Identity resolution wraps every route above. Applied here — inside
        // CORS, outside the body limit — so a 401 still carries CORS headers and
        // an unauthenticated request is rejected before a gigabyte of upload is
        // streamed. Routes registered *after* this (the static frontend
        // fallback) are deliberately outside it: the SPA shell carries no data.
        .layer(axum::middleware::from_fn_with_state(
            state.clone(),
            auth::resolve_user,
        ))
        .layer(cors_layer(&allowed_origins))
        .layer(TraceLayer::new_for_http())
        .with_state(state);

    // Serve the built frontend when a web dir is provided (prod). In dev the Vite
    // server hosts the UI and proxies `/api` here.
    if let Some(dir) = web_dir {
        let serve = ServeDir::new(dir).append_index_html_on_directories(true);
        app = app.fallback_service(serve);
        tracing::info!("serving frontend from {}", dir.display());
    }
    app
}

// --- accounts ----------------------------------------------------------------

/// Public: what the login screen needs to know before anyone has signed in.
async fn auth_config(State(state): State<AppState>) -> impl IntoResponse {
    Json(serde_json::json!({
        "auth_enabled": state.auth.enabled(),
        "signup": state.auth.signup.as_str(),
        "min_password_length": auth::MIN_PASSWORD_LEN,
    }))
}

async fn auth_login(
    State(state): State<AppState>,
    headers: axum::http::HeaderMap,
    Json(req): Json<auth::LoginRequest>,
) -> Result<axum::response::Response, ApiError> {
    if !state.auth.enabled() {
        return Err(ApiError(
            StatusCode::NOT_IMPLEMENTED,
            "this server runs without accounts (SRTC_AUTH=off)".into(),
        ));
    }
    auth::login(&state, req, &headers).await
}

async fn auth_logout(
    State(state): State<AppState>,
    headers: axum::http::HeaderMap,
) -> Result<axum::response::Response, ApiError> {
    // Revoke server-side as well as clearing the cookie, so a copy of the cookie
    // taken before sign-out is dead too.
    if let (Some(pool), Some(token)) = (state.db.as_ref(), auth::token_from_headers(&headers)) {
        if let Err(e) = auth::end_session(pool, &token).await {
            tracing::warn!("revoking session: {e:#}");
        }
    }
    Ok((
        [(
            axum::http::header::SET_COOKIE,
            auth::clear_cookie(&state.auth),
        )],
        Json(serde_json::json!({ "ok": true })),
    )
        .into_response())
}

async fn auth_me(
    State(state): State<AppState>,
    req: axum::extract::Request,
) -> Result<Json<auth::MeResponse>, ApiError> {
    let user = auth::current_user(&req)?;
    Ok(Json(auth::MeResponse {
        email: user.email,
        display_name: user.display_name,
        is_admin: user.is_admin,
        authenticated: state.auth.enabled(),
    }))
}

#[derive(Debug, Deserialize)]
struct ChangePasswordRequest {
    current_password: String,
    new_password: String,
}

async fn auth_change_password(
    State(state): State<AppState>,
    req: axum::extract::Request,
) -> Result<axum::response::Response, ApiError> {
    let user = auth::current_user(&req)?;
    let user_id = user.account_id()?;
    let headers = req.headers().clone();
    let body: ChangePasswordRequest = read_json_body(req).await?;
    auth::change_password(
        &state,
        user_id,
        &body.current_password,
        &body.new_password,
        &headers,
    )
    .await
}

async fn auth_register(
    State(state): State<AppState>,
    headers: axum::http::HeaderMap,
    Json(req): Json<auth::LoginRequest>,
) -> Result<axum::response::Response, ApiError> {
    auth::register(&state, req, &headers).await
}

/// Rewrite a non-JSON error response from an `/api/` route as `{"error": …}`.
async fn json_errors(
    req: axum::extract::Request,
    next: axum::middleware::Next,
) -> axum::response::Response {
    let is_api = req.uri().path().starts_with("/api/");
    let res = next.run(req).await;
    let status = res.status();
    if !is_api || !(status.is_client_error() || status.is_server_error()) {
        return res;
    }
    let is_json = res
        .headers()
        .get(axum::http::header::CONTENT_TYPE)
        .and_then(|v| v.to_str().ok())
        .is_some_and(|v| v.starts_with("application/json"));
    if is_json {
        return res;
    }
    let (mut parts, body) = res.into_parts();
    let bytes = axum::body::to_bytes(body, 64 << 10)
        .await
        .unwrap_or_default();
    let message = plain_error_message(status, String::from_utf8_lossy(&bytes).trim());
    let json = Json(serde_json::json!({ "error": message })).into_response();
    let (json_parts, json_body) = json.into_parts();
    parts.headers.remove(axum::http::header::CONTENT_LENGTH);
    parts.headers.extend(json_parts.headers);
    axum::response::Response::from_parts(parts, json_body)
}

/// A sentence for an error the framework produced, from its status and its
/// plain-text body. Strips what only describes the server's internals (the
/// "target type", the byte position in the body) and keeps what the caller
/// got wrong.
fn plain_error_message(status: StatusCode, text: &str) -> String {
    let no_position = |t: &str| match t.rfind(" at line ") {
        Some(i) => t[..i].to_string(),
        None => t.to_string(),
    };
    for (prefix, lead) in [
        (
            "Failed to deserialize the JSON body into the target type: ",
            "invalid request: ",
        ),
        (
            "Failed to parse the request body as JSON: ",
            "request body is not valid JSON: ",
        ),
        ("Failed to deserialize query string: ", "invalid request: "),
        ("Failed to deserialize form body: ", "invalid request: "),
        ("Invalid URL: ", "invalid address: "),
    ] {
        if let Some(rest) = text.strip_prefix(prefix) {
            return format!("{lead}{}", no_position(rest));
        }
    }
    if !text.is_empty() {
        return text.to_string();
    }
    match status {
        StatusCode::METHOD_NOT_ALLOWED => "this address does not accept that request method".into(),
        StatusCode::PAYLOAD_TOO_LARGE => {
            "the upload is larger than the server accepts (1 GiB)".into()
        }
        StatusCode::NOT_FOUND => "no such API route".into(),
        other => other
            .canonical_reason()
            .unwrap_or("request failed")
            .to_lowercase(),
    }
}

/// Deserialize a JSON body from a request the handler already took apart.
///
/// Needed because `auth_change_password` reads the extensions (for the current
/// user) *and* the body, which the `Json` extractor cannot coexist with.
async fn read_json_body<T: serde::de::DeserializeOwned>(
    req: axum::extract::Request,
) -> Result<T, ApiError> {
    use axum::body::to_bytes;
    let bytes = to_bytes(req.into_body(), 1 << 20)
        .await
        .map_err(|e| ApiError(StatusCode::BAD_REQUEST, format!("reading body: {e}")))?;
    serde_json::from_slice(&bytes)
        .map_err(|e| ApiError(StatusCode::BAD_REQUEST, format!("invalid JSON body: {e}")))
}

async fn health(State(state): State<AppState>) -> impl IntoResponse {
    let data = data_state(&state.data_dir);

    // With accounts on, an unreachable database means nobody can sign in and
    // nothing is served — so it is a genuine health failure, and reporting it as
    // one is what makes `depends_on: service_healthy` and scripts/deploy.sh
    // notice. (Contrast `data_status`, which stays advisory: stale physics data
    // leaves geometry editing and STEP import perfectly usable, so failing the
    // healthcheck for it would take the whole GUI down to protect the physics.)
    let db_ok = match state.db.as_ref() {
        Some(pool) => db::ping(pool).await,
        None => true,
    };
    let status_code = if db_ok {
        StatusCode::OK
    } else {
        StatusCode::SERVICE_UNAVAILABLE
    };

    (
        status_code,
        Json(serde_json::json!({
            "status": if db_ok { "ok" } else { "degraded" },
            "service": "srtc-viewer",
            "auth": {
                "enabled": state.auth.enabled(),
                "signup": state.auth.signup.as_str(),
                "database": match (state.db.is_some(), db_ok) {
                    (false, _) => "none",
                    (true, true) => "ok",
                    (true, false) => "unreachable",
                },
            },
            // Provenance (see build.rs). The frontend shows these and re-polls for a
            // change in `git_commit`, which means the server was redeployed under a
            // tab holding older assets.
            "version": env!("CARGO_PKG_VERSION"),
            "git_commit": env!("SRTC_GIT_COMMIT"),
            "built_at": env!("SRTC_BUILT_AT"),
            // Physics-library provenance. `data_status: "stale"` means physics runs are
            // being refused; the UI surfaces it and scripts/deploy.sh fails on it.
            "data_status": data.label(),
            "data_version": data.found(),
            "data_version_expected": expected_xs_version(),
            // Per-layer, because the two halves go stale independently and they block
            // different run types: pointwise feeds 1D forward, multigroup feeds 3D.
            "data_layers": layers_json(&state.data_dir),
            // The default download is charged particles only; the run dialog
            // offers neutrons only when the library can transport them.
            "neutron_data": library_has_neutrons(&state.data_dir),
        })),
    )
}

/// Whether the mounted library carries neutron data. The same reading as
/// `srtc_data::library_omits_neutrons` (this crate does not link that one):
/// `neutron_data = "omitted"` in `pointwise_provider.toml` means it does not,
/// and a library from before the key existed does.
fn library_has_neutrons(data_dir: &std::path::Path) -> bool {
    !std::fs::read_to_string(data_dir.join("pointwise_provider.toml")).is_ok_and(|body| {
        body.lines().any(|l| {
            l.split_once('=').is_some_and(|(k, v)| {
                k.trim() == "neutron_data" && v.trim().trim_matches('"') == "omitted"
            })
        })
    })
}

/// How the mounted physics library relates to the cross-section code this server was
/// built from.
///
/// `srtc data build-multigroup` / `process-run` stamp every library they write with a
/// digest of the cross-section sources (`provenance::write_data_stamp`); this server
/// bakes in the digest it expects. Nothing else connects the two: `cargo build` writes
/// the `data/processed` root rather than the per-library subdir, and the data volume is
/// loaded independently of the image, so a `jendl-5` tree can outlive many
/// cross-section changes and still be mounted under new code.
#[derive(Debug, Clone, PartialEq, Eq)]
enum DataState {
    /// Stamp matches this build.
    Current { version: String },
    /// Stamped with a different version: these libraries were produced by other
    /// cross-section code. Physics runs are refused — the failure mode this guards is
    /// a plausible-looking dose computed from tables the code has since disowned.
    Stale { found: String, expected: String },
    /// No stamp: provenance unverifiable. Physics runs are REFUSED, same as
    /// `Stale`.
    ///
    /// This used to be allowed, on the grounds that libraries predating the stamp
    /// were unverifiable rather than known-wrong. In practice "unverifiable" is
    /// indistinguishable from "wrong" at the point of use, and it cost a real one:
    /// a deployment whose data volume was never reloaded ran against a library
    /// with no air and no hadron→photon block, and reported a dose for an air
    /// geometry that had actually been transported as aluminium. Reloading the
    /// volume also stamps it, so the fix is one command rather than a migration.
    Unstamped,
    /// This build has no expected version (built without the source tree), so there is
    /// nothing to compare against.
    Unknown,
}

impl DataState {
    fn label(&self) -> &'static str {
        match self {
            DataState::Current { .. } => "current",
            DataState::Stale { .. } => "stale",
            DataState::Unstamped => "unstamped",
            DataState::Unknown => "unknown",
        }
    }

    fn found(&self) -> Option<&str> {
        match self {
            DataState::Current { version } => Some(version),
            DataState::Stale { found, .. } => Some(found),
            _ => None,
        }
    }
}

/// Cross-section source digest this server expects (see `build.rs`).
fn expected_xs_version() -> Option<&'static str> {
    match env!("SRTC_XS_SOURCE_VERSION") {
        "unknown" | "" => None,
        v => Some(v),
    }
}

/// Read the stamp beside the physics library and compare it with this build.
///
/// Re-read per call rather than snapshotted at startup: the "Build adjoint data" job
/// rewrites the library in place, and that is the supported way to clear a stale
/// state without redeploying.
fn data_state(data_dir: &Path) -> DataState {
    let Some(expected) = expected_xs_version() else {
        return DataState::Unknown;
    };
    let Ok(text) = std::fs::read_to_string(data_dir.join("data_version.toml")) else {
        return DataState::Unstamped;
    };
    let found = text
        .parse::<toml::Value>()
        .ok()
        .and_then(|v| v.get("xs_source_version")?.as_str().map(str::to_string));
    match found {
        Some(found) if found == expected => DataState::Current { version: found },
        Some(found) => DataState::Stale {
            found,
            expected: expected.to_string(),
        },
        None => DataState::Unstamped,
    }
}

/// One independently-built half of a physics library.
///
/// Mirrors `srtc_rs::provenance::DataLayer`, which this crate cannot use: linking
/// srtc-rs would drag the build.rs data pipeline into a server that only ever reads
/// HDF5. The stamp file is the contract between them, and `srtc data status` is the
/// authoritative reading of it — this exists so the hot path (every job start) can
/// answer "which layer is behind" from two TOML keys instead of a subprocess.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum DataLayer {
    Pointwise,
    Multigroup,
}

impl DataLayer {
    const ALL: [DataLayer; 2] = [DataLayer::Pointwise, DataLayer::Multigroup];

    fn name(self) -> &'static str {
        match self {
            DataLayer::Pointwise => "pointwise",
            DataLayer::Multigroup => "multigroup",
        }
    }

    /// Stamp key recording this layer's version.
    fn key(self) -> &'static str {
        match self {
            DataLayer::Pointwise => "pointwise_version",
            DataLayer::Multigroup => "multigroup_version",
        }
    }

    /// A file whose presence means this layer exists in the directory.
    fn witness(self) -> &'static str {
        match self {
            DataLayer::Pointwise => "hadronic.h5",
            DataLayer::Multigroup => "multigroup_coupled.h5",
        }
    }

    /// Stamp key recording the digest of this layer's own bytes.
    fn digest_key(self) -> &'static str {
        match self {
            DataLayer::Pointwise => "pointwise_digest",
            DataLayer::Multigroup => "multigroup_digest",
        }
    }

    /// The library files this layer owns. Must stay in the same order, and hold
    /// the same names, as `srtc_rs::provenance::DataLayer::files` — the two
    /// compute one digest and compare it across a process boundary, so a
    /// divergence here reads as every library having drifted.
    fn files(self) -> &'static [&'static str] {
        match self {
            DataLayer::Pointwise => &[
                "materials.h5",
                "em_stopping.h5",
                "em_photon.h5",
                "em_electron_scatter.h5",
                "hadronic.h5",
                "fragmentation.h5",
            ],
            DataLayer::Multigroup => &["multigroup_coupled.h5"],
        }
    }

    /// The transport this layer feeds — i.e. what a stale one blocks.
    ///
    /// Pointwise names 3D as well, because a 3D run loads these tables for its
    /// volumetric dose and LET tallies even though it transports on the
    /// multigroup operator. Reading it as "1D only" understates what a stale
    /// pointwise layer costs, and this string is what the banner shows.
    fn read_by(self) -> &'static str {
        match self {
            DataLayer::Pointwise => {
                "1D forward MC (dose-depth curves, raytrace), and the dose/LET \
                 tallies of 3D forward + adjoint MC"
            }
            DataLayer::Multigroup => "3D forward MC and 3D adjoint MC",
        }
    }

    /// The `srtc data` subcommand that rebuilds this layer.
    ///
    /// `build-multigroup` merges by default and, against a stale stamp, rebuilds
    /// every material the stamp has disowned rather than reusing it — so a small
    /// `--materials` set recovers a whole disowned library.
    fn rebuild_command(self, out_dir: &Path) -> String {
        match self {
            DataLayer::Pointwise => format!(
                "srtc data process-run --materials Al,Si --out {}",
                out_dir.display()
            ),
            DataLayer::Multigroup => format!(
                "srtc data build-multigroup --materials Al,Si --out {}",
                out_dir.display()
            ),
        }
    }
}

/// Per-layer reading of the stamp beside a physics library.
///
/// The legacy fallback matters: a stamp written before per-layer keys existed carried
/// only `xs_source_version` and claimed to cover the whole directory, so that is what
/// it is read as — the same rule the writer applies.
fn data_layers(data_dir: &Path) -> Vec<(DataLayer, DataState)> {
    let body = std::fs::read_to_string(data_dir.join("data_version.toml")).unwrap_or_default();
    let parsed = body.parse::<toml::Value>().ok();
    let read_key =
        |key: &str| -> Option<String> { parsed.as_ref()?.get(key)?.as_str().map(str::to_string) };
    let legacy = read_key("xs_source_version");
    DataLayer::ALL
        .into_iter()
        .filter(|l| data_dir.join(l.witness()).is_file())
        .map(|layer| {
            let state = match expected_xs_version() {
                None => DataState::Unknown,
                Some(expected) => match read_key(layer.key()).or_else(|| legacy.clone()) {
                    Some(found) if found == expected => DataState::Current { version: found },
                    Some(found) => DataState::Stale {
                        found,
                        expected: expected.to_string(),
                    },
                    None => DataState::Unstamped,
                },
            };
            (layer, state)
        })
        .collect()
}

/// What the recorded digest says about a layer's bytes.
///
/// Mirrors `srtc_rs::provenance::ContentState`.
#[derive(Debug, Clone, PartialEq, Eq)]
enum ContentState {
    Match,
    Mismatch { recorded: String, found: String },
    NotRecorded,
    Absent,
}

impl ContentState {
    fn label(&self) -> &'static str {
        match self {
            ContentState::Match => "match",
            ContentState::Mismatch { .. } => "mismatch",
            ContentState::NotRecorded => "not_recorded",
            ContentState::Absent => "absent",
        }
    }
}

/// Memo for [`content_digest`], keyed by the layer's files' size and mtime.
///
/// `/api/health` carries the per-layer reading and the SPA re-polls it every 60 s
/// per open tab, so hashing 194 MB on each poll would burn real CPU to re-learn
/// something that only changes when a rebuild touches the files. Keyed globally
/// by absolute path rather than held in `AppState`: the digest is a pure function
/// of what is on disk, so it is the same answer for every user of this process.
#[allow(clippy::type_complexity)]
static DIGEST_MEMO: std::sync::OnceLock<
    Mutex<HashMap<(PathBuf, &'static str), (Vec<(u64, Option<std::time::SystemTime>)>, String)>>,
> = std::sync::OnceLock::new();

/// Digest of one layer's own bytes, as they sit in `dir` right now.
///
/// The version stamp says which cross-section code BUILT a library; it cannot say
/// whether these are still the bytes it built. A truncated HDF5 from an
/// interrupted rebuild, a file replaced under a volume mount, or a hand-edited
/// table all keep a version that still matches. This closes that half.
///
/// Must agree byte-for-byte with `srtc_rs::provenance::layer_content_digest`: the
/// stamp is written by `srtc` and read here, so the two are one algorithm spelled
/// twice — the same bargain this crate already makes for `DataLayer` itself.
fn content_digest(dir: &Path, layer: DataLayer) -> Option<String> {
    use sha2::{Digest, Sha256};

    // Cheap fingerprint first: size and mtime per file, in the layer's own order.
    let fingerprint: Vec<(u64, Option<std::time::SystemTime>)> = layer
        .files()
        .iter()
        .map(|name| match std::fs::metadata(dir.join(name)) {
            Ok(m) => (m.len(), m.modified().ok()),
            Err(_) => (0, None),
        })
        .collect();

    let memo = DIGEST_MEMO.get_or_init(|| Mutex::new(HashMap::new()));
    let key = (dir.to_path_buf(), layer.name());
    if let Ok(cache) = memo.lock() {
        if let Some((seen, digest)) = cache.get(&key) {
            if *seen == fingerprint {
                return Some(digest.clone());
            }
        }
    }

    let mut present = false;
    let mut outer = Sha256::new();
    for name in layer.files() {
        outer.update(name.as_bytes());
        outer.update([0u8]);
        match std::fs::read(dir.join(name)) {
            Ok(bytes) => {
                present = true;
                outer.update(Sha256::digest(&bytes));
            }
            Err(_) => outer.update(b"absent"),
        }
        outer.update([0u8]);
    }
    if !present {
        return None;
    }
    let digest = format!("{:x}", outer.finalize())[..16].to_string();
    if let Ok(mut cache) = memo.lock() {
        cache.insert(key, (fingerprint, digest.clone()));
    }
    Some(digest)
}

/// Re-derive `layer`'s digest and compare it against the one recorded beside it.
fn layer_content(dir: &Path, layer: DataLayer) -> ContentState {
    let Some(found) = content_digest(dir, layer) else {
        return ContentState::Absent;
    };
    let body = std::fs::read_to_string(dir.join("data_version.toml")).unwrap_or_default();
    let recorded = body
        .parse::<toml::Value>()
        .ok()
        .and_then(|v| v.get(layer.digest_key())?.as_str().map(str::to_string));
    match recorded {
        None => ContentState::NotRecorded,
        Some(r) if r == found => ContentState::Match,
        Some(r) => ContentState::Mismatch { recorded: r, found },
    }
}

/// Layers whose bytes no longer match the digest recorded beside them.
///
/// Separate from [`blocked_layers`] because it is a different question with a
/// different remedy: those layers were built by the wrong code, these were built
/// by the right code and then changed underneath it.
fn drifted_layers(data_dir: &Path) -> Vec<(DataLayer, ContentState)> {
    DataLayer::ALL
        .into_iter()
        .filter(|l| data_dir.join(l.witness()).is_file())
        .map(|l| (l, layer_content(data_dir, l)))
        .filter(|(_, st)| matches!(st, ContentState::Mismatch { .. }))
        .collect()
}

/// Layers present but not usable, with the command that would fix each.
fn blocked_layers(data_dir: &Path) -> Vec<(DataLayer, DataState)> {
    data_layers(data_dir)
        .into_iter()
        .filter(|(_, st)| !matches!(st, DataState::Current { .. } | DataState::Unknown))
        .collect()
}

/// Reject a physics run whose library was built by different cross-section code.
///
/// Deliberately not wired into `/api/health`: a stale volume leaves geometry editing,
/// STEP import and deck authoring perfectly usable, and failing the container's
/// healthcheck would also stop the frontend from starting (`depends_on:
/// service_healthy`) — taking the whole GUI down to protect the physics. Blocking at
/// the point of use is the narrower cut.
fn require_current_data(state: &AppState) -> Result<(), ApiError> {
    // The AGGREGATE decides, exactly as before. The per-layer read below only
    // explains the refusal — it must never widen what is allowed, and it would:
    // `data_layers` reports only layers whose files are present, so a directory
    // holding nothing but a stamp (or nothing at all) has no blocked layers and
    // would sail through a per-layer gate with no library to transport against.
    // The version reading and the content reading are independent, and a library
    // can pass one while failing the other: these files carry the digest of the
    // right cross-section code and are no longer the bytes that code produced.
    // Checked before the aggregate returns Ok, or a drifted-but-current library
    // would never be looked at.
    let drifted = drifted_layers(&state.data_dir);
    if !drifted.is_empty() {
        let detail = drifted
            .iter()
            .map(|(layer, st)| match st {
                ContentState::Mismatch { recorded, found } => format!(
                    "{} ({}) hashes to {found}, but {recorded} was recorded beside it \
                     — rebuild with `{}`",
                    layer.name(),
                    layer.read_by(),
                    layer.rebuild_command(&state.data_dir),
                ),
                _ => unreachable!("drifted_layers yields only mismatches"),
            })
            .collect::<Vec<_>>()
            .join("; ");
        return Err(ApiError(
            StatusCode::CONFLICT,
            format!(
                "physics data in {} changed after it was stamped, so the stamp \
                 describes data this directory no longer holds — a partial or \
                 interrupted rebuild leaves exactly this. {detail}. For a container \
                 deployment, reload the volume with `docker compose --profile init \
                 up data-init`.",
                state.data_dir.display(),
            ),
        ));
    }

    if matches!(
        data_state(&state.data_dir),
        DataState::Current { .. } | DataState::Unknown
    ) {
        return Ok(());
    }
    let blocked = blocked_layers(&state.data_dir);
    if blocked.is_empty() {
        return Err(ApiError(
            StatusCode::CONFLICT,
            format!(
                "no usable physics library in {}: neither {} (1D forward MC) nor {} \
                 (3D forward and adjoint MC) is present. Load one into the data \
                 directory — for a container deployment, `docker compose --profile \
                 init up data-init`.",
                state.data_dir.display(),
                DataLayer::Pointwise.witness(),
                DataLayer::Multigroup.witness(),
            ),
        ));
    }
    // Name the LAYER, not just the directory. The message used to say
    // "srtc data build-multigroup" whatever was wrong, which is the wrong command
    // for the half a 1D forward run actually reads: `hadronic.h5` and `em_*.h5`
    // come from `process-run`, and rebuilding multigroup would leave the run
    // blocked with no indication why.
    let detail = blocked
        .iter()
        .map(|(layer, st)| match st {
            DataState::Stale { found, .. } => format!(
                "{} ({}) was built from cross-section sources {found} — rebuild with `{}`",
                layer.name(),
                layer.read_by(),
                layer.rebuild_command(&state.data_dir),
            ),
            _ => format!(
                "{} ({}) carries no version stamp, so its provenance cannot be checked at \
                 all — rebuild with `{}`, which also stamps it",
                layer.name(),
                layer.read_by(),
                layer.rebuild_command(&state.data_dir),
            ),
        })
        .collect::<Vec<_>>()
        .join("; ");
    Err(ApiError(
        StatusCode::CONFLICT,
        format!(
            "physics data in {} does not match this server (which expects {}). Running \
             would transport against tables this build disowns. {detail}. If this server \
             cannot rebuild (a deployed image has the libraries but not the source tree \
             the synthesis reads), rebuild on the host and reload the volume with \
             `docker compose --profile init up data-init`.",
            state.data_dir.display(),
            expected_xs_version().unwrap_or("an unknown version"),
        ),
    ))
}

/// Error type that serialises to a JSON `{ "error": ... }` with a 4xx/5xx status.
#[derive(Debug)]
pub struct ApiError(pub(crate) StatusCode, pub(crate) String);

impl IntoResponse for ApiError {
    fn into_response(self) -> axum::response::Response {
        // `not_built_error` puts a whole object in the message, for the client's
        // build dialog; everything else is a sentence.
        if self.0 == StatusCode::CONFLICT {
            if let Ok(body) = serde_json::from_str::<serde_json::Value>(&self.1) {
                if body["code"] == NOT_BUILT {
                    return (self.0, Json(body)).into_response();
                }
            }
        }
        (self.0, Json(serde_json::json!({ "error": self.1 }))).into_response()
    }
}

async fn load_geometry(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    Json(req): Json<LoadRequest>,
) -> Result<Json<SceneModel>, ApiError> {
    // MESH cards in a path-loaded deck resolve relative to the deck's dir.
    check_shapes(&req.shapes)?;
    let (base_text, base_dir) = read_base_deck(&user, req.deck_text, req.path)?;
    let grid = req.grid.unwrap_or(state.grid);
    let scene = scene::build_scene_model_with_token(
        base_text.as_deref(),
        base_dir.as_deref(),
        &req.shapes,
        &req.detectors,
        grid,
        req.omit_deck_point_detectors,
        req.known_geometry_token.as_deref(),
        req.known_mesh_protos_token.as_deref(),
    )
    .map_err(|e| ApiError(StatusCode::UNPROCESSABLE_ENTITY, e.to_string()))?;
    Ok(Json(scene))
}

/// Request for `/api/geometry/save`: base deck (optional) + GUI shapes, plus an
/// optional server-side `out_path` to write to. The emitted deck is always returned
/// so the browser can offer a download.
#[derive(Debug, Deserialize)]
struct SaveRequest {
    #[serde(default)]
    deck_text: Option<String>,
    #[serde(default)]
    path: Option<String>,
    #[serde(default)]
    shapes: Vec<shapes::UserShape>,
    #[serde(default)]
    detectors: Vec<scene::PointDetector>,
    #[serde(default)]
    out_path: Option<String>,
    /// Drop point detectors parsed from the deck (the viewer owns them via `detectors`).
    #[serde(default)]
    omit_deck_point_detectors: bool,
}

#[derive(serde::Serialize)]
struct SaveResponse {
    deck_text: String,
    bytes: usize,
    written_path: Option<String>,
}

/// Reassign a base-deck cell's material; returns the rewritten deck text, which the GUI
/// adopts as its new base (source of truth) so scene, runs, and save all reflect it.
#[derive(Debug, Deserialize)]
struct SetMaterialRequest {
    #[serde(default)]
    deck_text: Option<String>,
    #[serde(default)]
    path: Option<String>,
    cell: usize,
    material_id: usize,
    #[serde(default)]
    density: f64,
}

async fn set_material(
    user: auth::CurrentUser,
    Json(req): Json<SetMaterialRequest>,
) -> Result<Json<serde_json::Value>, ApiError> {
    let base = read_base_deck(&user, req.deck_text, req.path)?
        .0
        .ok_or_else(|| ApiError(StatusCode::BAD_REQUEST, "no base deck to modify".into()))?;
    let deck = deck::set_cell_material(&base, req.cell, req.material_id, req.density);
    Ok(Json(serde_json::json!({ "deck_text": deck })))
}

async fn save_geometry(
    user: auth::CurrentUser,
    Json(req): Json<SaveRequest>,
) -> Result<Json<SaveResponse>, ApiError> {
    check_shapes(&req.shapes)?;
    let (base_text, _) = read_base_deck(&user, req.deck_text, req.path)?;

    let deck = deck::emit_deck_with_detectors(
        base_text.as_deref(),
        &req.shapes,
        &req.detectors,
        req.omit_deck_point_detectors,
    )
    .map_err(|e| ApiError(StatusCode::UNPROCESSABLE_ENTITY, e.to_string()))?;

    let written_path = match req.out_path {
        Some(requested) if !requested.trim().is_empty() => {
            let path = resolve_under(user.home(), &requested)?;
            if let Some(parent) = path.parent() {
                std::fs::create_dir_all(parent).map_err(|e| {
                    ApiError(
                        StatusCode::BAD_REQUEST,
                        format!("creating dir for {}: {e}", path.display()),
                    )
                })?;
            }
            std::fs::write(&path, &deck).map_err(|e| {
                ApiError(StatusCode::BAD_REQUEST, format!("writing {requested}: {e}"))
            })?;
            Some(requested.trim().to_string())
        }
        _ => None,
    };

    Ok(Json(SaveResponse {
        bytes: deck.len(),
        deck_text: deck,
        written_path,
    }))
}

/// Opaque project payload: the server never interprets `project_json` (the
/// `SrtcProject` schema — base deck, shapes, detectors, materials, colors,
/// spectra — is entirely a frontend concern); it only writes/reads bytes at a
/// server-side path, mirroring `save_geometry`'s server-write mode.
#[derive(Debug, Deserialize)]
struct ProjectSaveRequest {
    project_json: String,
    out_path: String,
}

#[derive(Debug, serde::Serialize)]
struct ProjectSaveResponse {
    written_path: String,
    bytes: usize,
}

async fn save_project(
    user: auth::CurrentUser,
    Json(req): Json<ProjectSaveRequest>,
) -> Result<Json<ProjectSaveResponse>, ApiError> {
    if req.out_path.trim().is_empty() {
        return Err(ApiError(
            StatusCode::BAD_REQUEST,
            "out_path is required".into(),
        ));
    }
    let path = resolve_under(user.home(), &req.out_path)?;
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent).map_err(|e| {
            ApiError(
                StatusCode::BAD_REQUEST,
                format!("creating dir for {}: {e}", path.display()),
            )
        })?;
    }
    std::fs::write(&path, &req.project_json).map_err(|e| {
        ApiError(
            StatusCode::BAD_REQUEST,
            format!("writing {}: {e}", req.out_path.trim()),
        )
    })?;
    Ok(Json(ProjectSaveResponse {
        bytes: req.project_json.len(),
        // The path as the client named it, not the absolute one. A per-user home
        // is `<work>/users/<uuid>/…`; echoing that back would put the server's
        // filesystem layout on screen and make the GUI's "saved to" line
        // unreadable, for no gain — the client cannot use an absolute path
        // anyway, since every route resolves relative to the home.
        written_path: req.out_path.trim().to_string(),
    }))
}

#[derive(Debug, Deserialize)]
struct ProjectLoadRequest {
    path: String,
}

#[derive(Debug, serde::Serialize)]
struct ProjectLoadResponse {
    project_json: String,
}

async fn load_project(
    user: auth::CurrentUser,
    Json(req): Json<ProjectLoadRequest>,
) -> Result<Json<ProjectLoadResponse>, ApiError> {
    let requested = req.path.trim();
    if requested.is_empty() {
        return Err(ApiError(StatusCode::BAD_REQUEST, "path is required".into()));
    }
    // Confined to the work dir, exactly like the `save_project` it is the
    // counterpart to. Without this the browser names any file the server process
    // can read — the save side has been guarded since it shipped, and only the
    // read side was left open.
    let path = resolve_under(user.home(), requested)?;
    let text = std::fs::read_to_string(&path)
        .map_err(|e| ApiError(StatusCode::BAD_REQUEST, format!("reading {requested}: {e}")))?;
    // Validate it's well-formed JSON (schema is a frontend concern) so a bad
    // path/corrupt file surfaces a clear error instead of an opaque parse
    // failure later in the browser.
    serde_json::from_str::<serde_json::Value>(&text).map_err(|e| {
        ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            format!("{requested} is not valid JSON: {e}"),
        )
    })?;
    Ok(Json(ProjectLoadResponse { project_json: text }))
}

/// Request for `/api/geometry/rays`: base deck + shapes, optional origin, ray count.
#[derive(Debug, Deserialize)]
struct RaysRequest {
    #[serde(default)]
    deck_text: Option<String>,
    #[serde(default)]
    path: Option<String>,
    #[serde(default)]
    shapes: Vec<shapes::UserShape>,
    #[serde(default)]
    origin: Option<[f64; 3]>,
    /// Optional dose-depth curve name (from `/api/curves`) — adds per-ray and
    /// total dose to the response for the banded thickness view.
    #[serde(default)]
    curve: Option<String>,
    #[serde(default)]
    n_rays: Option<usize>,
    /// `/api/geometry/rays/many` only: one fan per origin, in this order.
    #[serde(default)]
    origins: Vec<[f64; 3]>,
}

/// Most origins one `/api/geometry/rays/many` request may ask for: each is a
/// full fan, and the response carries every ray of every fan.
const MAX_RAY_ORIGINS: usize = 64;

async fn trace_rays(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    Json(req): Json<RaysRequest>,
) -> Result<Json<rays::RaysModel>, ApiError> {
    let curve = ray_curve(&state, &user, &req)?;
    // MESH cards in a path-loaded deck resolve relative to the deck's dir.
    check_shapes(&req.shapes)?;
    let (base_text, base_dir) = read_base_deck(&user, req.deck_text, req.path)?;
    let model = rays::trace_rays(
        base_text.as_deref(),
        base_dir.as_deref(),
        &req.shapes,
        req.origin,
        req.n_rays.unwrap_or(1000),
        curve.as_ref(),
    )
    .map_err(|e| ApiError(StatusCode::UNPROCESSABLE_ENTITY, e.to_string()))?;
    Ok(Json(model))
}

/// One ray fan per origin (`origins`), on one geometry build: the viewer traces
/// every point detector at once so stepping between detectors needs no request.
async fn trace_rays_many(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    Json(req): Json<RaysRequest>,
) -> Result<Json<serde_json::Value>, ApiError> {
    if req.origins.is_empty() {
        return Err(ApiError(
            StatusCode::BAD_REQUEST,
            "origins: give at least one point".into(),
        ));
    }
    if req.origins.len() > MAX_RAY_ORIGINS {
        return Err(ApiError(
            StatusCode::BAD_REQUEST,
            format!(
                "origins: {} points, at most {MAX_RAY_ORIGINS} per request",
                req.origins.len()
            ),
        ));
    }
    let curve = ray_curve(&state, &user, &req)?;
    check_shapes(&req.shapes)?;
    let (base_text, base_dir) = read_base_deck(&user, req.deck_text, req.path)?;
    let n_rays = req.n_rays.unwrap_or(1000);
    let (shapes, origins) = (req.shapes, req.origins);
    // A CAD scene's build plus several fans is seconds of CPU: keep it off the
    // async workers.
    let models = tokio::task::spawn_blocking(move || {
        rays::trace_rays_many(
            base_text.as_deref(),
            base_dir.as_deref(),
            &shapes,
            &origins,
            n_rays,
            curve.as_ref(),
        )
    })
    .await
    .map_err(|e| {
        ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!("ray trace task failed: {e}"),
        )
    })?
    .map_err(|e| ApiError(StatusCode::UNPROCESSABLE_ENTITY, e.to_string()))?;
    Ok(Json(serde_json::json!({ "models": models })))
}

/// The request's optional dose-depth curve, read from the user's curve store.
fn ray_curve(
    state: &AppState,
    user: &auth::CurrentUser,
    req: &RaysRequest,
) -> Result<Option<rays::RayDoseCurve>, ApiError> {
    match req.curve.as_deref().filter(|n| !n.is_empty()) {
        Some(name) => read_dose_curve(state, user, name, &curve_densities(state, user)?)
            .map(Some)
            .map_err(|e| ApiError(StatusCode::UNPROCESSABLE_ENTITY, e)),
        None => Ok(None),
    }
}

/// Density by material name or slug, as a curve's units header spells it.
fn curve_densities(
    state: &AppState,
    user: &auth::CurrentUser,
) -> Result<HashMap<String, f64>, ApiError> {
    let mut mats = materials::load_materials(&state.materials_csv)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?;
    mats.extend(materials::load_user_materials(user.home()));
    Ok(mats
        .iter()
        .flat_map(|m| [&m.name, &m.slug].map(|n| (material_key(n), m.density_g_cm3)))
        .collect())
}

/// Letters and digits only, lower case: `Water_liquid` and `water_liquid` agree.
fn material_key(name: &str) -> String {
    name.chars()
        .filter(|c| c.is_alphanumeric())
        .flat_map(char::to_lowercase)
        .collect()
}

/// A curve by the name `/api/curves` lists it under, folder included.
fn read_dose_curve(
    state: &AppState,
    user: &auth::CurrentUser,
    name: &str,
    densities: &HashMap<String, f64>,
) -> Result<rays::RayDoseCurve, String> {
    let path = resolve_curve_for_read(state, user, name).map_err(|e| e.1)?;
    let text = std::fs::read_to_string(path).map_err(|e| format!("reading curve {name}: {e}"))?;
    rays::RayDoseCurve::from_csv_text(&text, &|m| densities.get(&material_key(m)).copied())
        .map_err(|e| format!("curve {name}: {e}"))
}

#[derive(Debug, Deserialize)]
struct CurveDosesRequest {
    curves: Vec<String>,
    /// The run's own environment (its `environment_key`): with it, the curves made
    /// from the same sources are combined layer by layer, one per material.
    #[serde(default)]
    environment: Option<String>,
    /// Response materials the combined curves must score in; empty for any.
    #[serde(default)]
    detector_materials: Vec<String>,
}

/// Fold dose-depth curves through a finished raytrace: what each would give on that
/// run's own rays. Geometry only, so any number of curves costs one ray trace, and
/// a curve that cannot be read reports why instead of failing the rest.
async fn result_curve_doses(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    AxPath(id): AxPath<String>,
    Json(req): Json<CurveDosesRequest>,
) -> Result<Json<serde_json::Value>, ApiError> {
    // A run just finished is known by its job id, one reopened later by its folder.
    let dir = match state.jobs.dir(&id, &user.owner_key()) {
        Some(dir) => dir,
        None => results::find_file(user.home(), &id, "raytrace.deck")
            .map_err(results_err)?
            .and_then(|deck| deck.parent().map(PathBuf::from))
            .ok_or_else(|| {
                ApiError(
                    StatusCode::UNPROCESSABLE_ENTITY,
                    format!("run '{id}' is not a raytrace"),
                )
            })?,
    };
    let densities = curve_densities(&state, &user)?;
    let curves: Vec<_> = req
        .curves
        .iter()
        .take(500)
        .map(|name| {
            (
                name.clone(),
                read_dose_curve(&state, &user, name, &densities),
            )
        })
        .collect();
    let stacks = tokio::task::spawn_blocking(move || rays::run_ray_stacks(&dir))
        .await
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?
        .map_err(|e| ApiError(StatusCode::UNPROCESSABLE_ENTITY, e.to_string()))?;
    let depths: Vec<f64> = stacks
        .iter()
        .map(|s| s.iter().map(|(_, t)| t).sum())
        .collect();
    let n = depths.len().max(1) as f64;

    // What the rays cross, by share of the shielding, and the matching curve of each.
    let mut areal: HashMap<usize, f64> = HashMap::new();
    for (material, t) in stacks.iter().flatten() {
        *areal.entry(*material).or_default() += t;
    }
    let total: f64 = areal.values().sum();
    let mut mats = materials::load_materials(&state.materials_csv)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?;
    mats.extend(materials::load_user_materials(user.home()));
    let mut shield: Vec<(usize, f64)> = areal.into_iter().collect();
    shield.sort_by(|a, b| b.1.total_cmp(&a.1));
    let mut per_material: HashMap<usize, &rays::RayDoseCurve> = HashMap::new();
    let mut shield_json = Vec::new();
    for (id, t) in &shield {
        let entry = mats.iter().find(|m| m.id == *id);
        let slug = entry.map_or_else(|| format!("m{id}"), |m| m.slug.clone());
        let own = curves.iter().find_map(|(name, curve)| {
            let path = resolve_curve_for_read(&state, &user, name).ok()?;
            let r = read_curve_source(&path)?;
            let fits = Some(&r.environment) == req.environment.as_ref()
                && r.transport_geometry == "spherical_4pi"
                && material_key(&r.material) == material_key(&slug)
                && req
                    .detector_materials
                    .iter()
                    .all(|m| *m == r.detector_material);
            fits.then_some((name, curve.as_ref().ok()?))
        });
        if let Some((_, curve)) = own {
            per_material.insert(*id, curve);
        }
        shield_json.push(serde_json::json!({
            "slug": slug,
            "name": entry.map_or_else(|| format!("material {id}"), |m| m.name.clone()),
            "share": t / total,
            "curve": own.map(|(name, _)| name),
        }));
    }
    let layered = rays::layered_dose(&stacks, &per_material).map(|d| {
        serde_json::json!({
            "dose": d.dose,
            "doubtful_share": d.doubtful_share,
            "label": per_material.values().next().map(|c| c.dose_label.clone()),
        })
    });

    let doses: serde_json::Map<String, serde_json::Value> = curves
        .iter()
        .map(|(name, curve)| {
            let value = match curve {
                Ok(c) => serde_json::json!({
                    "dose": depths.iter().map(|d| c.dose_at(*d)).sum::<f64>() / n,
                    "label": c.dose_label,
                }),
                Err(e) => serde_json::json!({ "error": e }),
            };
            (name.clone(), value)
        })
        .collect();
    Ok(Json(serde_json::json!({
        "doses": doses,
        // Materials the rays cross, most first, each with its matching curve.
        "shield": shield_json,
        "layered": layered,
    })))
}

/// Request for `/api/geometry/integrity`: base deck + shapes, plus optional
/// raytrace origin and sample/ray budgets.
#[derive(Debug, Deserialize)]
struct IntegrityRequest {
    #[serde(default)]
    deck_text: Option<String>,
    #[serde(default)]
    path: Option<String>,
    #[serde(default)]
    shapes: Vec<shapes::UserShape>,
    #[serde(default)]
    origin: Option<[f64; 3]>,
    #[serde(default)]
    samples: Option<usize>,
    #[serde(default)]
    n_rays: Option<usize>,
}

async fn check_integrity(
    user: auth::CurrentUser,
    Json(req): Json<IntegrityRequest>,
) -> Result<Json<integrity::IntegrityModel>, ApiError> {
    // MESH cards in a path-loaded deck resolve relative to the deck's dir.
    check_shapes(&req.shapes)?;
    let (base_text, base_dir) = read_base_deck(&user, req.deck_text, req.path)?;
    let model = integrity::check_integrity(
        base_text.as_deref(),
        base_dir.as_deref(),
        &req.shapes,
        req.origin,
        req.samples.unwrap_or(200_000),
        req.n_rays.unwrap_or(4000),
    )
    .map_err(|e| ApiError(StatusCode::UNPROCESSABLE_ENTITY, e.to_string()))?;
    Ok(Json(model))
}

// ---------------------------------------------------------------------------
// Materials + curves
// ---------------------------------------------------------------------------

async fn list_materials(
    State(state): State<AppState>,
    user: auth::CurrentUser,
) -> Result<Json<serde_json::Value>, ApiError> {
    let mut mats = materials::load_materials(&state.materials_csv)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?;
    mats.extend(materials::load_user_materials(user.home()));
    materials::fill_fidelity_flags(&mut mats, &state.data_dir);
    // A user material's number may hold data built for another recipe, which only
    // `srtc` can tell; its badge must not say "built" then.
    let own: Vec<String> = mats
        .iter()
        .filter(|m| m.user)
        .map(|m| m.id.to_string())
        .collect();
    if !own.is_empty() {
        if let Ok(answer) = material_coverage(&state, &user, &own, false).await {
            for m in answer["missing"].as_array().into_iter().flatten() {
                let layer = |name: &str| {
                    m["layers"]
                        .as_array()
                        .is_some_and(|l| l.iter().any(|x| x == name))
                };
                for mat in mats.iter_mut().filter(|x| m["id"] == x.id) {
                    mat.prebuilt &= !layer("pointwise");
                    mat.adjoint_ready &= !layer("multigroup");
                }
            }
        }
    }
    materials::fill_no_proton_data(&mut mats, user.home());
    Ok(Json(serde_json::json!({ "materials": mats })))
}

#[derive(Debug, Deserialize)]
struct BuildAdjointDataRequest {
    material_id: usize,
}

/// One material or several, built in one pass.
#[derive(Debug, Deserialize)]
struct BuildMaterialRequest {
    #[serde(default)]
    material_id: Option<usize>,
    #[serde(default)]
    material_ids: Vec<usize>,
}

/// Create a user-defined material (atom-percent composition) in the work dir.
async fn create_material(
    user: auth::CurrentUser,
    Json(spec): Json<materials::UserMaterialSpec>,
) -> Result<Json<serde_json::Value>, ApiError> {
    let entry = materials::create_user_material(user.home(), &spec)
        .map_err(|e| ApiError(StatusCode::UNPROCESSABLE_ENTITY, e.to_string()))?;
    Ok(Json(serde_json::json!({ "material": entry })))
}

async fn delete_material(
    user: auth::CurrentUser,
    AxPath(id): AxPath<usize>,
) -> Result<Json<serde_json::Value>, ApiError> {
    materials::delete_user_material(user.home(), id)
        .map_err(|e| ApiError(StatusCode::UNPROCESSABLE_ENTITY, e.to_string()))?;
    Ok(Json(serde_json::json!({ "deleted": id })))
}

async fn list_elements() -> Json<serde_json::Value> {
    let elements: Vec<serde_json::Value> = elements::ELEMENTS
        .iter()
        .map(|e| {
            serde_json::json!({
                "z": e.z,
                "symbol": e.symbol,
                "name": e.name,
                "atomic_mass_g_mol": e.atomic_mass_g_mol,
                // Without nuclear data no material holding it can be built.
                "buildable": elements::buildable(e.z),
                "proton_data": elements::has_proton_data(e.z),
            })
        })
        .collect();
    Json(serde_json::json!({ "elements": elements }))
}

/// Per-layer provenance of the mounted physics library, plus whether THIS server is
/// able to rebuild it.
///
/// The capability answer is the one no message could give before, and it decides
/// whether the UI shows a rebuild button or a set of host instructions. It comes from
/// `srtc data status`, because only the `srtc` binary knows the source path baked into
/// it at compile time: a deployed runtime image carries the pre-built HDF5 but not the
/// checkout the synthesis reads, so a rebuild there fails on a missing
/// `data/compendium/materials.csv` no matter how it is invoked.
async fn get_data_status(
    State(state): State<AppState>,
    user: auth::CurrentUser,
) -> Result<Json<serde_json::Value>, ApiError> {
    let mut status = srtc_data_status(&state, &user).await?;
    status["data_dir_writable"] = serde_json::json!(data_dir_writable(&state.data_dir));
    Ok(Json(status))
}

/// Can this server write the physics library in place? A deployment mounts the
/// data volume read-only (`srtc-data:/data:ro`), where no build job could save
/// its output however it was invoked.
fn data_dir_writable(dir: &Path) -> bool {
    let probe = dir.join(".srtc_write_probe");
    let ok = std::fs::write(&probe, b"").is_ok();
    let _ = std::fs::remove_file(&probe);
    ok
}

/// `srtc data status` for this server's data dir, or this server's own reading
/// of the stamp when the binary is too old to have the subcommand.
async fn srtc_data_status(
    state: &AppState,
    user: &auth::CurrentUser,
) -> Result<serde_json::Value, ApiError> {
    let srtc = abs(&state.srtc_bin)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("srtc bin: {e}")))?;
    let mut cmd = std::process::Command::new(&srtc);
    cmd.arg("data")
        .arg("status")
        .arg("--data-dir")
        .arg(&state.data_dir);
    cmd.envs(AppState::user_materials_env(user));
    let out =
        run_helper_with_timeout(cmd, "data status", std::time::Duration::from_secs(30)).await?;
    if !out.status.success() {
        // An older `srtc` without the subcommand must not blank the panel: fall back
        // to what this server can read from the stamp itself.
        return Ok(serde_json::json!({
            "data_dir": state.data_dir.display().to_string(),
            "expected_version": expected_xs_version(),
            "status": data_state(&state.data_dir).label(),
            "can_rebuild": false,
            "layers": layers_json(&state.data_dir),
            "note": "this srtc binary has no `data status` subcommand; rebuild capability is unknown",
        }));
    }
    let parsed: serde_json::Value = serde_json::from_slice(&out.stdout).map_err(|e| {
        ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!("data status returned unparseable JSON: {e}"),
        )
    })?;
    Ok(parsed)
}

/// The stamp as this server reads it, in the same shape `srtc data status` emits.
fn layers_json(data_dir: &Path) -> serde_json::Value {
    serde_json::Value::Array(
        data_layers(data_dir)
            .into_iter()
            .map(|(layer, st)| {
                serde_json::json!({
                    "layer": layer.name(),
                    "status": st.label(),
                    "found_version": st.found(),
                    // The second, independent reading: `status` says which code
                    // built this layer, `content` whether these are still its bytes.
                    "content": layer_content(data_dir, layer).label(),
                    "digest": content_digest(data_dir, layer),
                    "read_by": layer.read_by(),
                    "rebuild_command": layer.rebuild_command(data_dir),
                })
            })
            .collect(),
    )
}

/// Rebuild the physics-library layers this server has disowned, in place.
///
/// Only a stale MULTIGROUP layer is rebuilt here. Both layers are built from the
/// raw ENDF/JENDL store (tens of GB, only in a source checkout), not from each
/// other; this job reruns `build-multigroup` over that store, and a stale pointwise
/// layer is refused with the host procedure rather than started and left to fail.
///
/// `--materials Al,Si` is not the scope of the rebuild: `build-multigroup` merges by
/// default, and against a stale stamp it declines to reuse the existing tables and
/// rebuilds every material the file holds. Passing the whole disowned list would be
/// redundant, and `run_materials.txt` is the wrong place to read it from — it records
/// the pointwise set, not the multigroup one.
async fn start_rebuild_data(
    State(state): State<AppState>,
    user: auth::CurrentUser,
) -> Result<Json<serde_json::Value>, ApiError> {
    let blocked = blocked_layers(&state.data_dir);
    if blocked.is_empty() {
        return Err(ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            "physics data already matches this server; nothing to rebuild".into(),
        ));
    }
    if blocked.iter().any(|(l, _)| *l == DataLayer::Pointwise) {
        return Err(ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            format!(
                "the pointwise layer ({}) is the one out of date, and it cannot be rebuilt \
                 here: it is evaluated from the raw ENDF/JENDL store, which only exists in \
                 a source checkout. On a machine with the checkout run `{}` (then \
                 `{}` if multigroup is behind too), and reload this deployment's volume \
                 with `docker compose --profile init up data-init`.",
                DataLayer::Pointwise.read_by(),
                DataLayer::Pointwise.rebuild_command(&state.data_dir),
                DataLayer::Multigroup.rebuild_command(&state.data_dir),
            ),
        ));
    }
    let dir = new_job_dir(user.home())?;
    let srtc = abs(&state.srtc_bin)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("srtc bin: {e}")))?;
    let data_dir = abs(&state.data_dir)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("data dir: {e}")))?;
    let args = vec![
        "data".to_string(),
        "build-multigroup".to_string(),
        "--materials".to_string(),
        "Al,Si".to_string(),
        "--merge".to_string(),
        "--out".to_string(),
        data_dir.to_string_lossy().to_string(),
    ];
    let check_dir = state.data_dir.clone();
    let parse: ResultParser = Box::new(move || {
        // Report the state the rebuild actually left behind, not that it exited 0.
        Ok(serde_json::json!({
            "layer": "multigroup",
            "data_status": data_state(&check_dir).label(),
            "layers": layers_json(&check_dir),
        }))
    });
    let id = state.jobs.start_with_env(
        &user.owner_key(),
        "rebuild_physics_data",
        srtc,
        args,
        AppState::user_materials_env(&user),
        dir,
        parse,
    );
    Ok(Json(serde_json::json!({ "job_id": id })))
}

/// Build multigroup adjoint data for one material into the data dir (merging
/// with the materials already present), so it becomes `adjoint_ready`. Needs a
/// source checkout with the raw nuclear-data inputs; the job log carries the
/// real error otherwise.
async fn start_build_adjoint_data(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    Json(req): Json<BuildAdjointDataRequest>,
) -> Result<Json<serde_json::Value>, ApiError> {
    let mut all = materials::load_materials(&state.materials_csv)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?;
    all.extend(materials::load_user_materials(user.home()));
    let mat = all
        .iter()
        .find(|m| m.id == req.material_id)
        .ok_or_else(|| {
            ApiError(
                StatusCode::UNPROCESSABLE_ENTITY,
                format!("unknown material id {}", req.material_id),
            )
        })?;
    let slug = mat.slug.clone();
    let dir = new_job_dir(user.home())?;
    let srtc = abs(&state.srtc_bin)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("srtc bin: {e}")))?;
    let data_dir = abs(&state.data_dir)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("data dir: {e}")))?;
    let args = vec![
        "data".to_string(),
        "build-multigroup".to_string(),
        "--materials".to_string(),
        slug.clone(),
        "--merge".to_string(),
        "--out".to_string(),
        data_dir.to_string_lossy().to_string(),
    ];
    let parse: ResultParser =
        Box::new(move || Ok(serde_json::json!({ "material": slug, "adjoint_ready": true })));
    let id = state.jobs.start_with_env(
        &user.owner_key(),
        "build_adjoint_data",
        srtc,
        args,
        AppState::user_materials_env(&user),
        dir,
        parse,
    );
    Ok(Json(serde_json::json!({ "job_id": id })))
}

/// Build one material into BOTH library layers (`srtc data build-material`:
/// pointwise for the 1D forward stack, then multigroup for the 3D forward and
/// adjoint), merging with what the library already holds.
///
/// Refuses up front, with the reason, where it cannot succeed: a read-only data
/// volume (every deployment mounts one), or a binary without the source checkout
/// and raw ENDF evaluations the build reads. Before this, compendium materials had
/// no build path in the GUI at all and the only job (multigroup, user materials)
/// failed late in the log.
async fn start_build_material(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    Json(req): Json<BuildMaterialRequest>,
) -> Result<Json<serde_json::Value>, ApiError> {
    let mut all = materials::load_materials(&state.materials_csv)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?;
    all.extend(materials::load_user_materials(user.home()));
    let mut slugs: Vec<String> = Vec::new();
    for id in req.material_ids.into_iter().chain(req.material_id) {
        let Some(m) = all.iter().find(|m| m.id == id) else {
            return Err(ApiError(
                StatusCode::UNPROCESSABLE_ENTITY,
                format!("unknown material id {id}"),
            ));
        };
        if !slugs.contains(&m.slug) {
            slugs.push(m.slug.clone());
        }
    }
    if slugs.is_empty() {
        return Err(ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            "no material to build was named".into(),
        ));
    }
    let slug = slugs.join(",");
    if !data_dir_writable(&state.data_dir) {
        return Err(ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            format!(
                "the physics library ({}) is read-only here, so no material can be added \
                 to it. In a Docker deployment the data volume is mounted read-only: build \
                 the material on a machine with the source checkout and the raw ENDF store \
                 (`srtc data build-material --materials {slug}`), then reload the volume \
                 with `docker compose --profile init up data-init`.",
                state.data_dir.display()
            ),
        ));
    }
    let status = srtc_data_status(&state, &user).await?;
    if status.get("can_rebuild").and_then(|v| v.as_bool()) != Some(true) {
        let why = status
            .get("cannot_rebuild_reason")
            .and_then(|v| v.as_str())
            .unwrap_or("this srtc binary cannot build physics libraries");
        return Err(ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            format!("cannot build {slug} here: {why}"),
        ));
    }
    let dir = new_job_dir(user.home())?;
    let srtc = abs(&state.srtc_bin)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("srtc bin: {e}")))?;
    let data_dir = abs(&state.data_dir)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("data dir: {e}")))?;
    let args = vec![
        "data".to_string(),
        "build-material".to_string(),
        "--materials".to_string(),
        slug.clone(),
        "--out".to_string(),
        data_dir.to_string_lossy().to_string(),
    ];
    let parse: ResultParser = Box::new(move || {
        Ok(serde_json::json!({ "materials": slugs, "prebuilt": true, "adjoint_ready": true }))
    });
    let id = state.jobs.start_with_env(
        &user.owner_key(),
        "build_material",
        srtc,
        args,
        AppState::user_materials_env(&user),
        dir,
        parse,
    );
    Ok(Json(serde_json::json!({ "job_id": id })))
}

/// Computed NIEL (displacement-damage) curves for a compendium material, via
/// `srtc data build-niel` (Coulomb-elastic calculator; proton curves are
/// quantitative below ~30 MeV — docs/NIEL_EXPLORATION.md). Results cached in
/// `<work_dir>/niel_cache/<slug>/`.
async fn get_niel_curves(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    AxPath(slug): AxPath<String>,
) -> Result<Json<serde_json::Value>, ApiError> {
    if !slug.chars().all(|c| c.is_ascii_alphanumeric() || c == '_') {
        return Err(ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            "bad material slug".into(),
        ));
    }
    // The slug must name a material this server knows (the compendium or one of
    // the caller's own). What goes on the helper's command line and into the cache
    // path below is that material's slug from the server's list, not the text of
    // the request.
    let mut known = materials::load_materials(&state.materials_csv)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?;
    known.extend(materials::load_user_materials(user.home()));
    let Some(slug) = known.into_iter().map(|m| m.slug).find(|s| *s == slug) else {
        return Err(ApiError(
            StatusCode::NOT_FOUND,
            format!("no material with slug '{slug}'"),
        ));
    };
    let cache = user.home().join("niel_cache").join(&slug);
    // `build-niel` names its files after ITS tag for the material, which is not
    // always the slug it was asked for: `silicon` writes `si_proton.csv` and
    // `gallium_arsenide` `gaas_proton.csv`. Looking for `<slug>_proton.csv`
    // returned empty curves for exactly those two, and rebuilt on every call.
    // The cache directory holds one material, so the suffix identifies the file.
    let find = |suffix: &str| -> Option<PathBuf> {
        std::fs::read_dir(&cache)
            .ok()?
            .flatten()
            .map(|e| e.path())
            .find(|p| {
                p.is_file()
                    && p.file_name()
                        .and_then(|n| n.to_str())
                        .is_some_and(|n| n.ends_with(suffix))
            })
    };
    if find("_proton.csv").is_none() || find("_electron.csv").is_none() {
        let srtc = abs(&state.srtc_bin)
            .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("srtc bin: {e}")))?;
        let mut cmd = std::process::Command::new(&srtc);
        cmd.args(["data", "build-niel", "--materials", &slug, "--out"])
            .arg(&cache)
            .envs(AppState::user_materials_env(&user));
        // Same deadline reasoning as `get_hi_environment`: a wedged helper must
        // surface as an error, not as a parked worker thread and a spinner.
        let out = run_helper_with_timeout(
            cmd,
            &format!("build-niel for '{slug}'"),
            std::time::Duration::from_secs(300),
        )
        .await?;
        if !out.status.success() {
            return Err(ApiError(
                StatusCode::UNPROCESSABLE_ENTITY,
                format!(
                    "build-niel failed for '{slug}': {}",
                    String::from_utf8_lossy(&out.stderr)
                        .lines()
                        .last()
                        .unwrap_or("unknown error")
                ),
            ));
        }
    }
    let parse = |path: &std::path::Path| -> Vec<serde_json::Value> {
        std::fs::read_to_string(path)
            .unwrap_or_default()
            .lines()
            .filter(|l| !l.starts_with('#') && !l.starts_with("energy"))
            .filter_map(|l| {
                let mut f = l.split(',');
                let e: f64 = f.next()?.trim().parse().ok()?;
                let v: f64 = f.next()?.trim().parse().ok()?;
                Some(serde_json::json!({"energy_mev": e, "value": v}))
            })
            .collect()
    };
    let (Some(p_csv), Some(e_csv)) = (find("_proton.csv"), find("_electron.csv")) else {
        return Err(ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            format!("build-niel wrote no NIEL curves for '{slug}'"),
        ));
    };
    Ok(Json(serde_json::json!({
        "material": slug,
        "proton": parse(&p_csv),
        "electron": parse(&e_csv),
        "caveat": "computed NIEL — see the CSV headers in the cache: proton curves include the JENDL-5 MF6 nuclear term when the raw ENDF store is present, else Coulomb-only (quantitative below ~30 MeV)",
    })))
}

/// Shield materials for dose-depth curves: the full compendium, each entry with
/// `prebuilt` (in the pointwise library's `run_materials.txt`). Nothing falls back to
/// analytic data any more: a run on a material outside the library builds it first
/// where the source checkout and raw ENDF store exist (`srtc run` does this on
/// demand), and is refused otherwise. Pre-built materials sort first.
async fn list_forward_materials(
    State(state): State<AppState>,
) -> Result<Json<serde_json::Value>, ApiError> {
    let all = materials::load_materials(&state.materials_csv)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?;
    // run_materials.txt is a comma-separated list of pre-built compendium ids.
    let prebuilt_ids: std::collections::HashSet<usize> =
        match std::fs::read_to_string(state.data_dir.join("run_materials.txt")) {
            Ok(text) => text
                .split(',')
                .filter_map(|s| s.trim().parse::<usize>().ok())
                .collect(),
            Err(_) => std::collections::HashSet::new(),
        };
    let mut mats: Vec<serde_json::Value> = all
        .into_iter()
        .map(|m| {
            let prebuilt = prebuilt_ids.contains(&m.id);
            serde_json::json!({
                "id": m.id,
                "name": m.name,
                "slug": m.slug,
                "density_g_cm3": m.density_g_cm3,
                "prebuilt": prebuilt,
            })
        })
        .collect();
    // Pre-built (high-fidelity) materials first, then the rest by name (already
    // name-sorted from load_materials, so a stable partition preserves that order).
    mats.sort_by_key(|m| !m.get("prebuilt").and_then(|v| v.as_bool()).unwrap_or(false));
    Ok(Json(serde_json::json!({ "materials": mats })))
}

/// Is this CSV text a dose-depth curve, rather than some other CSV that
/// happens to live under the curves directory?
///
/// A `--spectra` run writes its spectrum-vs-depth slots as
/// `spectra/<curve>/<particle>_<depth>gcm2.csv` beside the curves, ~40 files
/// per run, and the recursive listing offered every one of them as a curve —
/// tens of entries per mission, swamping the actual curves in the dropdown.
/// Worse, they are not inert: `RayDoseCurve::from_csv_text` skips any header
/// line it cannot read, so a spectrum file selected as a curve parses as
/// (bin_low, bin_high) pairs and yields a plausible-looking dose from energy
/// bins. Filtering the listing is what keeps that unreachable.
///
/// The curve writers always emit a `depth (...)` units header, so a header
/// naming anything else is not a curve. A headerless CSV is still accepted:
/// the reader takes one, and hand-written curves predate the header.
fn text_looks_like_dose_curve(text: &str) -> bool {
    for line in text.lines().map(str::trim) {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let first = line
            .split(',')
            .next()
            .unwrap_or("")
            .trim()
            .trim_matches('"');
        return match first.chars().next() {
            // A units header: it must be the depth column.
            Some(c) if c.is_alphabetic() => first.to_ascii_lowercase().starts_with("depth"),
            // Straight into numbers: headerless, and the reader accepts it.
            Some(_) => true,
            None => false,
        };
    }
    false
}

/// Recursively collect dose-depth curve `.csv` files under `dir`, returning
/// paths relative to `root` with forward slashes — so a curve saved under an
/// output folder (`leo_600km/mission_1d.csv`) still shows up, nested, in the
/// curve list. Non-curve CSVs under the tree are skipped (see
/// [`text_looks_like_dose_curve`]).
fn collect_curves_recursive(root: &std::path::Path, dir: &std::path::Path, out: &mut Vec<String>) {
    let Ok(entries) = std::fs::read_dir(dir) else {
        return;
    };
    for e in entries.flatten() {
        let p = e.path();
        if p.is_dir() {
            collect_curves_recursive(root, &p, out);
        } else if p.extension().and_then(|s| s.to_str()) == Some("csv") {
            // Only the header is needed, so read a bounded prefix rather than
            // whole curve files (a curve with an appended spectra section is
            // megabytes, and this runs over every file in the tree).
            let mut head = [0u8; 512];
            let n = std::fs::File::open(&p)
                .and_then(|mut f| std::io::Read::read(&mut f, &mut head))
                .unwrap_or(0);
            if !text_looks_like_dose_curve(&String::from_utf8_lossy(&head[..n])) {
                continue;
            }
            if let Ok(rel) = p.strip_prefix(root) {
                out.push(rel.to_string_lossy().replace('\\', "/"));
            }
        }
    }
}

/// Where a user's own generated dose-depth curves live.
///
/// Separate from `--curves-dir`, which holds the shipped set and is a *read-only
/// image path* in the container — writing generated curves there worked natively
/// and silently failed in production.
///
/// With accounts off there is one user and the configured `--curves-dir` is a
/// writable checkout path, so generated curves keep landing there exactly as
/// before. With accounts on they go to the user's home, which also fixes a
/// production bug: in the container `--curves-dir` is a **read-only image
/// path**, so generating a curve could never have worked there.
fn user_curves_dir(state: &AppState, user: &auth::CurrentUser) -> PathBuf {
    match user.account_id {
        None => state.curves_dir.clone(),
        Some(_) => user.home().join("curves"),
    }
}

/// Where a user's named export folders (DetectorDose.txt / DetectorSpectrum.txt)
/// land. Same rule as `user_curves_dir`: the configured global dir for the
/// single-user server, the user's home once there are accounts.
///
/// Note the per-account path is inside the work volume, where the old global
/// `outputs` dir was not mounted at all — so exports stop disappearing when the
/// container restarts.
fn user_outputs_dir(state: &AppState, user: &auth::CurrentUser) -> PathBuf {
    match user.account_id {
        None => state.outputs_dir.clone(),
        Some(_) => user.home().join("outputs"),
    }
}

/// The shipped curves plus this user's own, with the user's shadowing a shipped
/// curve of the same name (the same precedence uploaded heavy-ion environments
/// already have over shipped ones).
async fn list_curves(
    State(state): State<AppState>,
    user: auth::CurrentUser,
) -> Json<serde_json::Value> {
    let mut shared = Vec::new();
    collect_curves_recursive(&state.curves_dir, &state.curves_dir, &mut shared);
    let mut mine = Vec::new();
    let my_dir = user_curves_dir(&state, &user);
    collect_curves_recursive(&my_dir, &my_dir, &mut mine);

    let owned: std::collections::HashSet<&String> = mine.iter().collect();
    let mut curves: Vec<String> = shared
        .iter()
        .filter(|c| !owned.contains(c))
        .cloned()
        .chain(mine.iter().cloned())
        .collect();
    curves.sort();
    mine.sort();
    let sources: std::collections::BTreeMap<&String, CurveRecord> = curves
        .iter()
        .filter_map(|c| {
            let dir = if mine.contains(c) {
                &my_dir
            } else {
                &state.curves_dir
            };
            Some((c, read_curve_source(&dir.join(c))?))
        })
        .collect();
    Json(serde_json::json!({
        "curves": curves,
        // What each curve was made from, for those that record it.
        "sources": sources,
        // Which of them this user may overwrite or delete; the rest are shipped.
        "writable": mine,
    }))
}

/// What a generated curve was made from. A curve file itself holds depths and
/// doses only, so this sits beside it as `<curve>.csv.source.json`.
#[derive(Debug, Clone, PartialEq, serde::Serialize, Deserialize)]
struct CurveRecord {
    /// Fingerprint of the sources, and the same in words.
    environment: String,
    #[serde(default)]
    made_from: String,
    transport_geometry: String,
    material: String,
    detector_material: String,
}

/// [`CurveRecord`] as stored: with the size of the curve it describes, so a curve
/// replaced by other means is not credited with the old one's source.
#[derive(serde::Serialize, Deserialize)]
struct StoredCurveRecord {
    curve_bytes: u64,
    #[serde(flatten)]
    source: CurveRecord,
}

fn curve_source_path(curve: &std::path::Path) -> PathBuf {
    let mut name = curve.as_os_str().to_owned();
    name.push(".source.json");
    PathBuf::from(name)
}

/// Record what `curve` was made from; without a source, drop any older record.
/// Best effort: the curve is good either way, it is only not matched later.
fn write_curve_source(curve: &std::path::Path, source: Option<&CurveRecord>) {
    let path = curve_source_path(curve);
    let stored = source
        .zip(std::fs::metadata(curve).ok())
        .and_then(|(source, meta)| {
            serde_json::to_string(&StoredCurveRecord {
                curve_bytes: meta.len(),
                source: source.clone(),
            })
            .ok()
        });
    let _ = match stored {
        Some(text) => std::fs::write(&path, text),
        None => std::fs::remove_file(&path),
    };
}

fn read_curve_source(curve: &std::path::Path) -> Option<CurveRecord> {
    let text = std::fs::read_to_string(curve_source_path(curve)).ok()?;
    let stored: StoredCurveRecord = serde_json::from_str(&text).ok()?;
    (std::fs::metadata(curve).ok()?.len() == stored.curve_bytes).then_some(stored.source)
}

/// Resolve a curve for *reading*, preferring the user's own copy.
fn resolve_curve_for_read(
    state: &AppState,
    user: &auth::CurrentUser,
    name: &str,
) -> Result<PathBuf, ApiError> {
    let mine = resolve_curve_path(&user_curves_dir(state, user), name)?;
    if mine.is_file() {
        return Ok(mine);
    }
    resolve_curve_path(&state.curves_dir, name)
}

/// Resolve a curve name (a path relative to the curves dir, possibly nested
/// under an output folder — e.g. `leo_600km/mission_1d.csv`) safely: rejects
/// any `..`/absolute component so the request can't escape the curves dir.
fn resolve_curve_path(
    curves_dir: &std::path::Path,
    name: &str,
) -> Result<std::path::PathBuf, ApiError> {
    let rel = std::path::Path::new(name);
    if rel
        .components()
        .any(|c| !matches!(c, std::path::Component::Normal(_)))
    {
        return Err(ApiError(StatusCode::BAD_REQUEST, "bad curve name".into()));
    }
    Ok(curves_dir.join(rel))
}

/// A curve file's main dose-vs-depth table ends at the first blank line or a
/// line starting with `#` (the `# SPECTRA ...` section marker) after its first
/// row; comments between the header and the rows belong to it. Everything
/// from there on is the appended spectrum-vs-depth section, read separately.
fn curve_main_table(text: &str) -> &str {
    let mut offset = 0usize;
    let mut in_rows = false;
    for line in text.split_inclusive('\n') {
        let trimmed = line.trim_end_matches('\n').trim();
        in_rows |= trimmed.starts_with(|c: char| c.is_ascii_digit() || c == '.');
        if in_rows && (trimmed.is_empty() || trimmed.starts_with('#')) {
            return &text[..offset];
        }
        offset += line.len();
    }
    text
}

#[derive(Debug, Deserialize)]
struct CurveNameQuery {
    name: String,
}

/// Parse a dose-depth curve CSV (`depth (mm|g/cm² <Material>), dose (rad/day)`
/// units header then numeric rows — `src/main.rs`'s `dose-depth-curve`
/// subcommand format) into axis labels + plot points, for the Environment
/// tab's curve viewer. Reads only the main table (see `curve_main_table`); a
/// curve built with `--spectra` carries a second section, read separately by
/// `list_curve_spectra`/`get_curve_spectrum`.
/// Parse a dose-depth curve CSV into one series per dose column: column 1 is
/// always the total (`dose (rad/day)`); a curve built from >1 particle type
/// also carries one column per type (`proton (rad/day)`, `electron (rad/day)`,
/// …, from `dose_depth_curve` in `src/main.rs`) so the total stays its own
/// series alongside each particle's contribution.
async fn get_curve(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    axum::extract::Query(q): axum::extract::Query<CurveNameQuery>,
) -> Result<Json<serde_json::Value>, ApiError> {
    let path = resolve_curve_for_read(&state, &user, &q.name)?;
    let text = std::fs::read_to_string(&path).map_err(|e| {
        ApiError(
            StatusCode::NOT_FOUND,
            format!("reading curve {}: {e}", q.name),
        )
    })?;
    let table = curve_main_table(&text);
    let mut x_label = "depth".to_string();
    // A curve with no header does not say whether it is a rate. "dose" alone
    // keeps the viewer from multiplying it by the mission duration.
    let mut y_labels: Vec<String> = vec!["dose".to_string()];
    let mut series: Vec<Vec<[f64; 2]>> = Vec::new();
    for (i, line) in table.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split(',').map(str::trim).collect();
        if cols.len() < 2 {
            continue;
        }
        if i == 0 && cols[0].chars().next().is_some_and(|c| c.is_alphabetic()) {
            x_label = cols[0].to_string();
            y_labels = cols[1..].iter().map(|s| s.to_string()).collect();
            continue;
        }
        let Ok(x) = cols[0].parse::<f64>() else {
            continue;
        };
        if series.is_empty() {
            series = vec![Vec::new(); (cols.len() - 1).max(y_labels.len())];
        }
        for (j, col) in cols[1..].iter().enumerate() {
            if let Ok(y) = col.parse::<f64>() {
                if let Some(s) = series.get_mut(j) {
                    s.push([x, y]);
                }
            }
        }
    }
    if series.first().is_none_or(|s| s.is_empty()) {
        return Err(ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            format!("curve {} has no numeric rows", q.name),
        ));
    }
    let series_json: Vec<serde_json::Value> = y_labels
        .iter()
        .zip(series.iter())
        .map(|(label, points)| serde_json::json!({ "label": label, "points": points }))
        .collect();
    Ok(Json(serde_json::json!({
        "name": q.name,
        "x_label": x_label,
        "series": series_json,
    })))
}

/// Parse a curve file's appended `# SPECTRA
/// depth_g_cm2,particle,bin_low_MeV,bin_high_MeV,fluence` section (see
/// `dose_depth_curve` in src/main.rs) into rows. Empty for a curve generated
/// without `spectra`.
fn parse_curve_spectra_section(text: &str) -> Vec<(f64, String, f64, f64, f64)> {
    let mut rows = Vec::new();
    let mut in_section = false;
    for line in text.lines() {
        let line = line.trim();
        if line.starts_with("# SPECTRA") {
            in_section = true;
            continue;
        }
        // Any OTHER `#` marker ends the section. A curve built with heavy ions
        // carries `# HI` and `# LET` sections after this one, and their rows are
        // also 5+ comma columns of numbers — without this the `# HI` per-species
        // summary parsed as spectrum bins (species name as the particle, Z and A
        // as the bin edges).
        if line.starts_with('#') {
            in_section = false;
            continue;
        }
        if !in_section || line.is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split(',').map(str::trim).collect();
        if cols.len() < 5 {
            continue;
        }
        let (Ok(depth), Ok(lo), Ok(hi), Ok(fl)) = (
            cols[0].parse::<f64>(),
            cols[2].parse::<f64>(),
            cols[3].parse::<f64>(),
            cols[4].parse::<f64>(),
        ) else {
            continue;
        };
        rows.push((depth, cols[1].to_string(), lo, hi, fl));
    }
    rows
}

/// Rows of one `#`-marked section of a curve file, as comma-split string
/// columns. The section runs from its `# <MARKER>` header to the next `#` line
/// or EOF — `dose_depth_curve` writes `# SPECTRA`, `# HI_SOURCE`, `# HI` and
/// `# LET` sections into one file, and each has different columns.
fn curve_section_rows<'a>(text: &'a str, marker: &str) -> Vec<Vec<&'a str>> {
    let mut rows = Vec::new();
    let mut in_section = false;
    for line in text.lines() {
        let line = line.trim();
        if line.starts_with(marker) {
            in_section = true;
            continue;
        }
        if line.starts_with('#') {
            in_section = false;
            continue;
        }
        if !in_section || line.is_empty() {
            continue;
        }
        rows.push(line.split(',').map(str::trim).collect());
    }
    rows
}

/// The heavy-ion products of a curve built with `hi_environment`: the
/// per-(depth, species) summary from its `# HI` section and the silicon LET
/// spectrum vs depth from its `# LET` section. Empty for a curve generated
/// without heavy ions — the client shows the ion panel only when it isn't.
async fn get_curve_heavy_ions(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    axum::extract::Query(q): axum::extract::Query<CurveNameQuery>,
) -> Json<serde_json::Value> {
    let text = resolve_curve_for_read(&state, &user, &q.name)
        .ok()
        .and_then(|p| std::fs::read_to_string(p).ok())
        .unwrap_or_default();

    let num = |row: &[&str], i: usize| -> f64 {
        row.get(i)
            .and_then(|v| v.parse::<f64>().ok())
            .unwrap_or(0.0)
    };

    let species: Vec<serde_json::Value> = curve_section_rows(&text, "# HI ")
        .iter()
        .filter(|r| r.len() >= 7 && r[0].parse::<f64>().is_ok())
        .map(|r| {
            serde_json::json!({
                "depth_g_cm2": num(r, 0),
                "species": r[1],
                "z": num(r, 2) as u32,
                "a": num(r, 3) as u32,
                "integral_flux_per_cm2_day": num(r, 4),
                "dose_rad_day": num(r, 5),
                "mean_let_kev_um": num(r, 6),
            })
        })
        .collect();

    // LET rows are grouped by depth so the client plots one series per depth
    // rather than re-bucketing a flat list of a few thousand rows.
    let mut let_by_depth: std::collections::BTreeMap<i64, Vec<[f64; 4]>> = Default::default();
    for r in curve_section_rows(&text, "# LET") {
        if r.len() < 5 || r[0].parse::<f64>().is_err() {
            continue;
        }
        let depth = num(&r, 0);
        let_by_depth
            .entry((depth * 1e6).round() as i64)
            .or_default()
            .push([num(&r, 1), num(&r, 2), num(&r, 3), num(&r, 4)]);
    }
    let let_spectra: Vec<serde_json::Value> = let_by_depth
        .into_iter()
        .map(|(key, bins)| serde_json::json!({ "depth_g_cm2": key as f64 / 1e6, "bins": bins }))
        .collect();

    // The environment's unit convention, as the reader reported it — a CREME96
    // file carries a ~10² conversion, so the assumption is shown, not buried.
    let source = text
        .lines()
        .find(|l| l.trim().starts_with("# HI_SOURCE"))
        .map(|l| {
            l.trim()
                .trim_start_matches("# HI_SOURCE")
                .trim()
                .to_string()
        })
        .unwrap_or_default();

    Json(serde_json::json!({
        "name": q.name,
        "source": source,
        "species": species,
        "let_spectra": let_spectra,
    }))
}

/// Materialize a curve's appended `# SPECTRA` section into the on-disk
/// `<particle>_<depth>gcm2.csv` layout the `raytrace` CLI's
/// `load_spectrum_depth_dir` reader expects, writing into a directory scoped
/// to this raytrace job — works regardless of where/how the curve itself was
/// generated (single-file source of truth; this is just a derived view).
fn materialize_spectra_dir(
    curve_path: &std::path::Path,
    out_dir: &std::path::Path,
) -> Option<std::path::PathBuf> {
    let text = std::fs::read_to_string(curve_path).ok()?;
    let rows = parse_curve_spectra_section(&text);
    if rows.is_empty() {
        return None;
    }
    let mut by_slot: std::collections::BTreeMap<(String, i64), Vec<(f64, f64, f64)>> =
        std::collections::BTreeMap::new();
    for (depth, particle, lo, hi, fl) in rows {
        by_slot
            .entry((particle, (depth * 1e6).round() as i64))
            .or_default()
            .push((lo, hi, fl));
    }
    std::fs::create_dir_all(out_dir).ok()?;
    for ((particle, depth_key), bins) in by_slot {
        let depth_g_cm2 = depth_key as f64 / 1e6;
        let mut s = String::from("bin_low_MeV,bin_high_MeV,fluence\n");
        for (lo, hi, fl) in bins {
            s.push_str(&format!("{lo:.6e},{hi:.6e},{fl:.6e}\n"));
        }
        let path = out_dir.join(format!("{particle}_{depth_g_cm2:.4}gcm2.csv"));
        std::fs::write(&path, &s).ok()?;
    }
    Some(out_dir.to_path_buf())
}

/// Spectrum-vs-depth slots available in a curve's appended `# SPECTRA` section
/// — one (particle, depth) pair per slot — listed for the curve viewer's
/// depth/particle picker. Empty when the curve was generated without `spectra`.
async fn list_curve_spectra(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    axum::extract::Query(q): axum::extract::Query<CurveNameQuery>,
) -> Json<serde_json::Value> {
    let rows = resolve_curve_for_read(&state, &user, &q.name)
        .ok()
        .and_then(|p| std::fs::read_to_string(p).ok())
        .map(|text| parse_curve_spectra_section(&text))
        .unwrap_or_default();
    let mut seen: std::collections::BTreeSet<(String, i64)> = std::collections::BTreeSet::new();
    let mut files = Vec::new();
    for (depth, particle, ..) in &rows {
        // Round to de-dup floating-point depths into one (particle, depth) slot.
        let key = (particle.clone(), (depth * 1e6).round() as i64);
        if !seen.insert(key) {
            continue;
        }
        files.push(serde_json::json!({
            "particle": particle,
            "depth_g_cm2": depth,
            "file": format!("{particle}_{depth:.4}gcm2.csv"),
        }));
    }
    files.sort_by(|a, b| {
        let ap = a["particle"].as_str().unwrap_or("");
        let bp = b["particle"].as_str().unwrap_or("");
        ap.cmp(bp).then(
            a["depth_g_cm2"]
                .as_f64()
                .unwrap_or(0.0)
                .partial_cmp(&b["depth_g_cm2"].as_f64().unwrap_or(0.0))
                .unwrap_or(std::cmp::Ordering::Equal),
        )
    });
    Json(serde_json::json!({ "files": files }))
}

#[derive(Debug, Deserialize)]
struct CurveSpectrumQuery {
    name: String,
    file: String,
}

/// One spectrum-vs-depth slot's content (`bin_low_MeV,bin_high_MeV,fluence`
/// rows), for the curve viewer's per-depth spectrum plot. `file` is the
/// synthetic `<particle>_<depth>gcm2.csv` slot id from `list_curve_spectra`.
async fn get_curve_spectrum(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    axum::extract::Query(q): axum::extract::Query<CurveSpectrumQuery>,
) -> Result<Json<serde_json::Value>, ApiError> {
    let path = resolve_curve_for_read(&state, &user, &q.name)?;
    let text = std::fs::read_to_string(&path).map_err(|e| {
        ApiError(
            StatusCode::NOT_FOUND,
            format!("reading curve {}: {e}", q.name),
        )
    })?;
    let stem = q.file.strip_suffix(".csv").unwrap_or(&q.file);
    let (particle, depth_part) = stem
        .rsplit_once('_')
        .ok_or_else(|| ApiError(StatusCode::BAD_REQUEST, "bad spectrum slot".into()))?;
    let depth_str = depth_part
        .strip_suffix("gcm2")
        .ok_or_else(|| ApiError(StatusCode::BAD_REQUEST, "bad spectrum slot".into()))?;
    let depth_g_cm2: f64 = depth_str
        .parse()
        .map_err(|_| ApiError(StatusCode::BAD_REQUEST, "bad spectrum slot depth".into()))?;

    let (mut lo, mut hi, mut fl) = (Vec::new(), Vec::new(), Vec::new());
    for (depth, p, l, h, f) in parse_curve_spectra_section(&text) {
        if p != particle || (depth - depth_g_cm2).abs() > 1e-6 {
            continue;
        }
        lo.push(l);
        hi.push(h);
        fl.push(f);
    }
    Ok(Json(serde_json::json!({
        "bin_low_MeV": lo,
        "bin_high_MeV": hi,
        "fluence": fl,
    })))
}

#[derive(Debug, Deserialize)]
struct DetectorDoseRow {
    detector: String,
    #[serde(default)]
    particle: Option<String>,
    dose: f64,
    #[serde(default = "default_dose_unit")]
    unit: String,
    #[serde(default)]
    mean_depth_g_cm2: Option<f64>,
    #[serde(default)]
    n_rays: Option<u64>,
}

/// No unit rather than a guessed one: a row that does not say whether it is a
/// rate or a total must not be written out as "rad/day".
fn default_dose_unit() -> String {
    String::new()
}

#[derive(Debug, Deserialize)]
struct DetectorSpectrumRow {
    detector: String,
    particle: String,
    #[serde(rename = "bin_low_MeV")]
    bin_low_mev: f64,
    #[serde(rename = "bin_high_MeV")]
    bin_high_mev: f64,
    fluence: f64,
    /// `fluence` is a surface detector's count of crossings, not per cm².
    #[serde(default)]
    crossings: bool,
}

/// Request for `/api/export/detector-outputs`: the Raytrace or Adjoint MC tab's
/// just-completed per-detector results (dose and/or transported spectrum), plus a
/// user-chosen output folder name.
#[derive(Debug, Deserialize)]
struct ExportDetectorOutputsRequest {
    folder: String,
    #[serde(default)]
    dose: Vec<DetectorDoseRow>,
    #[serde(default)]
    spectrum: Vec<DetectorSpectrumRow>,
    /// What the doses are doses of: mission, environment files and how each was
    /// read, the mission time multiplier. Written as `#` lines above the table.
    #[serde(default)]
    notes: Vec<String>,
}

/// `#`-prefixed header for an exported results file. A note is one line: any
/// line break inside it would start an uncommented row in a tab-separated file.
fn export_header(notes: &[String]) -> String {
    notes
        .iter()
        .map(|n| format!("# {}\n", n.replace(['\r', '\n'], " ")))
        .collect()
}

/// The spectrum files of an export, name and text. A surface detector's rows
/// count particles, so they get a file and a column of their own rather than
/// being written as `PerCm2InBin` (#170).
fn spectrum_files(notes: &[String], rows: &[DetectorSpectrumRow]) -> Vec<(&'static str, String)> {
    let tables = [
        ("DetectorSpectrum.txt", "PerCm2InBin", false),
        ("SurfaceCrossings.txt", "CountInBin", true),
    ];
    let mut files = Vec::new();
    for (name, column, crossings) in tables {
        let mut rows = rows.iter().filter(|r| r.crossings == crossings).peekable();
        if rows.peek().is_none() {
            continue;
        }
        let mut s = export_header(notes);
        s.push_str(&format!(
            "Detector\tParticle\tBinLow_MeV\tBinHigh_MeV\t{column}\n"
        ));
        for r in rows {
            s.push_str(&format!(
                "{}\t{}\t{:.6e}\t{:.6e}\t{:.6e}\n",
                r.detector, r.particle, r.bin_low_mev, r.bin_high_mev, r.fluence,
            ));
        }
        files.push((name, s));
    }
    files
}

/// Writes a completed run's per-detector results into `<outputs_dir>/<folder>/`
/// under standardized filenames (`DetectorDose.txt` and those of [`spectrum_files`]) —
/// a persistent, script-friendly counterpart to the in-browser results table.
/// Returns the written paths so the GUI can show the user exactly where to find
/// them (the folder name is theirs to choose; the filenames inside it are not).
async fn export_detector_outputs(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    Json(req): Json<ExportDetectorOutputsRequest>,
) -> Result<Json<serde_json::Value>, ApiError> {
    let folder = req.folder.trim();
    if folder.is_empty() {
        return Err(ApiError(
            StatusCode::BAD_REQUEST,
            "output folder name is required".into(),
        ));
    }
    if req.dose.is_empty() && req.spectrum.is_empty() {
        return Err(ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            "no results to export".into(),
        ));
    }
    let safe: String = folder
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '-' || c == '_' {
                c
            } else {
                '_'
            }
        })
        .collect();
    let dir = user_outputs_dir(&state, &user).join(&safe);
    std::fs::create_dir_all(&dir).map_err(|e| {
        ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!("creating {}: {e}", dir.display()),
        )
    })?;
    let dir_abs = abs(&dir).map_err(|e| {
        ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!("output dir: {e}"),
        )
    })?;

    let mut files: Vec<String> = Vec::new();

    if !req.dose.is_empty() {
        let mut s = export_header(&req.notes);
        s.push_str("Detector\tParticle\tDose\tUnit\tMeanDepth_g_cm2\tNRays\n");
        for r in &req.dose {
            s.push_str(&format!(
                "{}\t{}\t{:.6e}\t{}\t{}\t{}\n",
                r.detector,
                r.particle.as_deref().unwrap_or(""),
                r.dose,
                r.unit,
                r.mean_depth_g_cm2
                    .map(|v| format!("{v:.6}"))
                    .unwrap_or_default(),
                r.n_rays.map(|v| v.to_string()).unwrap_or_default(),
            ));
        }
        let path = dir_abs.join("DetectorDose.txt");
        std::fs::write(&path, &s).map_err(|e| {
            ApiError(
                StatusCode::INTERNAL_SERVER_ERROR,
                format!("writing {}: {e}", path.display()),
            )
        })?;
        files.push(path.to_string_lossy().to_string());
    }

    for (name, s) in spectrum_files(&req.notes, &req.spectrum) {
        let path = dir_abs.join(name);
        std::fs::write(&path, &s).map_err(|e| {
            ApiError(
                StatusCode::INTERNAL_SERVER_ERROR,
                format!("writing {}: {e}", path.display()),
            )
        })?;
        files.push(path.to_string_lossy().to_string());
    }

    Ok(Json(serde_json::json!({
        "dir": dir_abs.to_string_lossy(),
        "files": files,
    })))
}

async fn default_spectra(State(state): State<AppState>) -> Json<serde_json::Value> {
    let proton = spectra::parse_auto(&state.default_proton_csv);
    let electron = spectra::parse_auto(&state.default_electron_csv);
    let name = |p: &std::path::Path| p.file_name().map(|n| n.to_string_lossy().into_owned());
    Json(serde_json::json!({
        "proton": proton,
        "electron": electron,
        "proton_file": name(&state.default_proton_csv),
        "electron_file": name(&state.default_electron_csv),
    }))
}

/// Where user-uploaded heavy-ion environments live. Kept in the work dir (a
/// volume in containers) rather than beside the shipped ones, which may be a
/// read-only image path.
fn hi_upload_dir(user: &auth::CurrentUser) -> PathBuf {
    user.home().join("hi_env").join("uploads")
}

/// Extensions a heavy-ion environment may carry: `.dat`/`.txt` for OLTARIS
/// BON2020 exports, `.flx` for CREME96's own output naming.
const HI_ENV_EXTENSIONS: [&str; 3] = [".dat", ".txt", ".flx"];

fn list_hi_dir(dir: &std::path::Path) -> Vec<String> {
    let mut files: Vec<String> = std::fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .filter(|e| e.path().is_file())
        .filter_map(|e| e.file_name().into_string().ok())
        .filter(|name| {
            HI_ENV_EXTENSIONS
                .iter()
                .any(|ext| name.to_ascii_lowercase().ends_with(ext))
        })
        .collect();
    files.sort();
    files
}

/// Heavy-ion environment files available to the Environment tab: the shipped set
/// plus anything uploaded, and which one to load on startup.
async fn list_hi_environments(
    State(state): State<AppState>,
    user: auth::CurrentUser,
) -> Json<serde_json::Value> {
    let shipped = list_hi_dir(&state.hi_env_dir);
    let uploaded = list_hi_dir(&hi_upload_dir(&user));
    // Only advertise a default the client can actually load.
    let default = if shipped.contains(&state.default_hi_env) {
        Some(state.default_hi_env.clone())
    } else {
        shipped.first().cloned()
    };
    Json(serde_json::json!({
        "dir": state.hi_env_dir.display().to_string(),
        "files": shipped,
        "uploaded": uploaded,
        "default": default,
    }))
}

/// Resolve a bare environment file name to a path, preferring uploads so a
/// user-supplied file shadows a shipped one of the same name.
fn resolve_hi_environment(
    state: &AppState,
    user: &auth::CurrentUser,
    file: &str,
) -> Result<PathBuf, ApiError> {
    // This turns a query-string value into a server-side path, so nothing but a
    // bare file name is acceptable.
    if file.is_empty() || file.contains('/') || file.contains('\\') || file.contains("..") {
        return Err(ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            "hi-environment file must be a bare file name".into(),
        ));
    }
    for dir in [hi_upload_dir(user), state.hi_env_dir.clone()] {
        let candidate = dir.join(file);
        if candidate.is_file() {
            return Ok(candidate);
        }
    }
    Err(ApiError(
        StatusCode::NOT_FOUND,
        format!("no heavy-ion environment '{file}'"),
    ))
}

/// Raw-body upload of a heavy-ion environment file into
/// `<work_dir>/hi_env/uploads/`, mirroring `/api/step/upload`.
///
/// Unlike the proton/electron spectra — two-column CSVs the browser parses itself —
/// a BON2020 file is a multi-species FORTRAN-ish table whose reader lives in
/// srtc-rs, so the bytes have to reach the server before anything can be shown.
async fn upload_hi_environment(
    user: auth::CurrentUser,
    axum::extract::Query(q): axum::extract::Query<UploadQuery>,
    body: axum::body::Bytes,
) -> Result<Json<serde_json::Value>, ApiError> {
    let name = sanitize_hi_env_name(&q.name)?;
    let dir = hi_upload_dir(&user);
    tokio::fs::create_dir_all(&dir).await.map_err(|e| {
        ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!("creating {}: {e}", dir.display()),
        )
    })?;
    let path = dir.join(&name);
    tokio::fs::write(&path, &body).await.map_err(|e| {
        ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!("writing {}: {e}", path.display()),
        )
    })?;
    Ok(Json(serde_json::json!({
        "file": name,
        "bytes": body.len(),
    })))
}

/// The bytes of a heavy-ion environment file, as text.
///
/// The parsed form (`/api/hi-environment`) is what the GUI plots, but a mission
/// profile has to carry the file itself: it is exported to another machine,
/// where the environment may not exist, and only the original bytes let the
/// server there re-read it. Capped because the payload is embedded in a JSON
/// document — a BON2020 table is ~114 KB and a CREME96 one a few kB, so
/// anything past this is not an environment file.
const HI_ENV_RAW_MAX_BYTES: u64 = 8 * 1024 * 1024;

async fn get_hi_environment_raw(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    axum::extract::Query(q): axum::extract::Query<HiEnvironmentRawQuery>,
) -> Result<Json<serde_json::Value>, ApiError> {
    let path = resolve_hi_environment(&state, &user, &q.file)?;
    let len = tokio::fs::metadata(&path)
        .await
        .map(|m| m.len())
        .map_err(|e| {
            ApiError(
                StatusCode::INTERNAL_SERVER_ERROR,
                format!("reading {}: {e}", path.display()),
            )
        })?;
    if len > HI_ENV_RAW_MAX_BYTES {
        return Err(ApiError(
            StatusCode::PAYLOAD_TOO_LARGE,
            format!(
                "'{}' is {len} bytes, past the {HI_ENV_RAW_MAX_BYTES} byte limit for embedding \
                 an environment in a mission profile",
                q.file
            ),
        ));
    }
    let text = tokio::fs::read_to_string(&path).await.map_err(|e| {
        ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!("reading {}: {e}", path.display()),
        )
    })?;
    Ok(Json(serde_json::json!({ "file": q.file, "text": text })))
}

#[derive(serde::Deserialize)]
struct HiEnvironmentRawQuery {
    file: String,
}

fn sanitize_hi_env_name(name: &str) -> Result<String, ApiError> {
    let name = name.trim();
    let lower = name.to_ascii_lowercase();
    if !HI_ENV_EXTENSIONS.iter().any(|ext| lower.ends_with(ext)) {
        return Err(ApiError(
            StatusCode::BAD_REQUEST,
            "expected a .dat, .txt or .flx heavy-ion environment file".into(),
        ));
    }
    let ok = name
        .chars()
        .all(|c| c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-'));
    if !ok || name.starts_with('.') || name.contains("..") {
        return Err(ApiError(
            StatusCode::BAD_REQUEST,
            format!("unacceptable file name '{name}' (use letters, digits, . _ -)"),
        ));
    }
    Ok(name.to_string())
}

#[derive(serde::Deserialize)]
struct HiEnvironmentQuery {
    file: String,
    /// Include silicon LET per point (slower: needs the physics libraries).
    ///
    /// Tolerant of `1`/`0`/`yes`/`no` as well as `true`/`false`: serde's bool
    /// deserializer rejects `with_let=1` with a 400, which is a trap for any
    /// caller hand-writing the query string.
    #[serde(default, deserialize_with = "de_lenient_bool")]
    with_let: bool,
}

fn de_lenient_bool<'de, D: serde::Deserializer<'de>>(d: D) -> Result<bool, D::Error> {
    let raw = String::deserialize(d)?;
    Ok(matches!(
        raw.trim().to_ascii_lowercase().as_str(),
        "1" | "true" | "yes" | "on"
    ))
}

/// Run a short-lived helper subprocess with a deadline, off the async executor.
///
/// Two hazards this closes, both of which present to the user as "the viewer
/// hung with a spinner and no error":
///
/// - `std::process::Command::output()` BLOCKS. Called straight from an async
///   handler it parks a tokio worker thread for the whole run, so several
///   concurrent calls can starve the runtime and stall unrelated requests.
/// - It has no timeout. A helper that never exits — a wedged HDF5 file lock
///   while a job holds the same libraries is the realistic case — parks that
///   worker *forever*, and the HTTP request never completes.
///
/// So: `spawn_blocking` for the thread, and a hard deadline after which the
/// child is killed and the caller gets a 504 it can show.
async fn run_helper_with_timeout(
    mut cmd: std::process::Command,
    what: &str,
    timeout: std::time::Duration,
) -> Result<std::process::Output, ApiError> {
    let label = what.to_string();
    let join = tokio::task::spawn_blocking(move || -> std::io::Result<std::process::Output> {
        use std::io::Read;

        let mut child = cmd
            .stdout(std::process::Stdio::piped())
            .stderr(std::process::Stdio::piped())
            .spawn()?;

        // Drain both pipes on their own threads for the whole run. Polling
        // `try_wait` while the pipes fill is a deadlock, not a timeout: a pipe
        // holds ~64KB, `hi-environment --with-let` emits ~190KB of JSON, and a
        // child blocked on write never exits — so the poll loop spins until the
        // deadline and kills a process that was only waiting to be read.
        // `Command::output()` gets this right; anything that replaces it has to
        // do the same.
        let mut stdout_pipe = child.stdout.take();
        let mut stderr_pipe = child.stderr.take();
        let stdout_reader = std::thread::spawn(move || {
            let mut buf = Vec::new();
            if let Some(pipe) = stdout_pipe.as_mut() {
                let _ = pipe.read_to_end(&mut buf);
            }
            buf
        });
        let stderr_reader = std::thread::spawn(move || {
            let mut buf = Vec::new();
            if let Some(pipe) = stderr_pipe.as_mut() {
                let _ = pipe.read_to_end(&mut buf);
            }
            buf
        });

        let start = std::time::Instant::now();
        let status = loop {
            if let Some(status) = child.try_wait()? {
                break status;
            }
            if start.elapsed() >= timeout {
                let _ = child.kill();
                let _ = child.wait();
                // The readers end when the killed child's pipes close.
                let _ = stdout_reader.join();
                let _ = stderr_reader.join();
                return Err(std::io::Error::new(
                    std::io::ErrorKind::TimedOut,
                    "helper exceeded its deadline",
                ));
            }
            std::thread::sleep(std::time::Duration::from_millis(20));
        };
        let stdout = stdout_reader.join().unwrap_or_default();
        let stderr = stderr_reader.join().unwrap_or_default();
        Ok(std::process::Output {
            status,
            stdout,
            stderr,
        })
    });
    match join.await {
        Ok(Ok(out)) => Ok(out),
        Ok(Err(e)) if e.kind() == std::io::ErrorKind::TimedOut => Err(ApiError(
            StatusCode::GATEWAY_TIMEOUT,
            format!(
                "{label} did not finish within {}s and was killed — the physics libraries \
                 may be locked by another run",
                timeout.as_secs()
            ),
        )),
        Ok(Err(e)) => Err(ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!("running {label}: {e}"),
        )),
        Err(e) => Err(ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!("running {label}: {e}"),
        )),
    }
}

/// Parse one heavy-ion environment file into per-species spectra, by subprocessing
/// `srtc hi-environment`.
///
/// The parse and the LET evaluation both live in srtc-rs, which this crate
/// deliberately does not link (it would pull in the build.rs data pipeline), so
/// this shells out exactly as `get_niel_curves` does for `data build-niel`. LET is
/// stopping power; there is one implementation of stopping power and the browser
/// is not going to be a second one.
async fn get_hi_environment(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    axum::extract::Query(q): axum::extract::Query<HiEnvironmentQuery>,
) -> Result<Json<serde_json::Value>, ApiError> {
    let path = resolve_hi_environment(&state, &user, &q.file)?;

    // Parsed environments are cached by (path, mtime, with_let). The panel
    // re-fetches on mount and on every file selection, and the answer only
    // changes when the file does — so the second look at an environment costs
    // nothing, and switching back and forth between two files is instant.
    let cache_key = std::fs::metadata(&path)
        .and_then(|m| m.modified())
        .ok()
        .map(|t| (path.clone(), t, q.with_let));
    if let Some(key) = &cache_key {
        if let Some(hit) = state
            .hi_env_cache
            .lock()
            .ok()
            .and_then(|c| c.get(key).cloned())
        {
            return Ok(Json(hit));
        }
    }

    let srtc = abs(&state.srtc_bin)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("srtc bin: {e}")))?;
    let mut cmd = std::process::Command::new(&srtc);
    cmd.arg("hi-environment").arg("--file").arg(&path);
    if q.with_let {
        cmd.arg("--with-let").arg("--data-dir").arg(&state.data_dir);
    }
    cmd.envs(AppState::user_materials_env(&user));
    // Parsing a 28-species BON2020 file with LET measures at ~0.7s; 60s is a
    // deadline for a wedged helper, not a performance budget.
    let out = run_helper_with_timeout(
        cmd,
        &format!("hi-environment for '{}'", q.file),
        std::time::Duration::from_secs(60),
    )
    .await?;
    if !out.status.success() {
        return Err(ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            format!(
                "hi-environment failed for '{}': {}",
                q.file,
                String::from_utf8_lossy(&out.stderr)
                    .lines()
                    .last()
                    .unwrap_or("unknown error")
            ),
        ));
    }
    let parsed: serde_json::Value = serde_json::from_slice(&out.stdout).map_err(|e| {
        ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!("hi-environment returned unparseable JSON: {e}"),
        )
    })?;
    if let Some(key) = cache_key {
        if let Ok(mut cache) = state.hi_env_cache.lock() {
            // A handful of environments is the realistic working set; the bound
            // only stops a long session from retaining every file ever opened.
            if cache.len() >= 8 {
                cache.clear();
            }
            cache.insert(key, parsed.clone());
        }
    }
    Ok(Json(parsed))
}

// ---------------------------------------------------------------------------
// Jobs
// ---------------------------------------------------------------------------

async fn list_jobs(
    State(state): State<AppState>,
    user: auth::CurrentUser,
) -> Json<serde_json::Value> {
    Json(serde_json::json!({ "jobs": state.jobs.list(&user.owner_key()) }))
}

#[derive(Deserialize)]
struct JobQuery {
    /// How many bytes of the end of the log to send (default 8000).
    log_tail: Option<usize>,
}

async fn get_job(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    AxPath(id): AxPath<String>,
    axum::extract::Query(q): axum::extract::Query<JobQuery>,
) -> Result<Json<serde_json::Value>, ApiError> {
    // A script's output is what its user came for, so the script console asks
    // for more of it than a run's progress view needs.
    let tail = q.log_tail.unwrap_or(8000).min(200_000);
    state
        .jobs
        .snapshot(&id, tail, &user.owner_key())
        .map(Json)
        .ok_or(ApiError(StatusCode::NOT_FOUND, format!("no job {id}")))
}

/// Elide per-detector spectrum arrays (`flux`, `flux_unc`, `let_spectrum`) from a parsed
/// tally result before it's stored (forever) in the job registry, replacing each with a
/// `spectrum_available` marker the client uses to decide whether it's worth fetching. A
/// single detector's flux is ~20-30KB of JSON (500-600 energy groups × 2 arrays); a
/// multi-detector run adds those up for every detector whether or not a client ever looks
/// at more than one. Spectra are fetched back on demand via `GET /api/jobs/:id/spectrum`
/// (`get_job_spectrum`) from the on-disk `tally.json`, the same reasoning as `tracks`
/// (see the `spectra` field doc comment on `Job` in jobs.rs).
fn strip_detector_spectra(result: &mut serde_json::Value) {
    let Some(detectors) = result.get_mut("detectors").and_then(|d| d.as_array_mut()) else {
        return;
    };
    for det in detectors {
        let Some(obj) = det.as_object_mut() else {
            continue;
        };
        let has_flux = obj
            .get("flux")
            .and_then(|f| f.as_array())
            .map(|a| !a.is_empty())
            .unwrap_or(false);
        obj.remove("flux");
        obj.remove("flux_unc");
        obj.remove("let_spectrum");
        obj.insert("spectrum_available".into(), serde_json::json!(has_flux));
    }
}

#[derive(Debug, Deserialize)]
struct TracksQuery {
    per_type: Option<usize>,
}

/// Fetch a job's recorded particle tracks on demand, decimated to at most
/// `per_type` per (species, reached-source) bucket. Tracks are deliberately
/// NOT embedded in the polled job snapshot (`GET /api/jobs/:id`, see
/// `get_job`): the raw dump can be tens of MB (an adjoint electron in real
/// geometry racks up thousands of scattering steps before decimation), and
/// the job registry keeps every job's `result` resident for the life of the
/// server — inlining tracks there meant every run's full track set stayed
/// live in both server and browser memory indefinitely. Reading from the
/// job's `tracks.json` dump file on demand, capped, keeps that data on disk
/// until a client actually asks to visualize it.
async fn get_job_tracks(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    AxPath(id): AxPath<String>,
    axum::extract::Query(q): axum::extract::Query<TracksQuery>,
) -> Result<Json<serde_json::Value>, ApiError> {
    let dump = state.jobs.tracks(&id, &user.owner_key()).ok_or_else(|| {
        ApiError(
            StatusCode::NOT_FOUND,
            format!("no tracks recorded for job {id}"),
        )
    })?;
    let per_type = q.per_type.unwrap_or(dump.per_type);
    let (path, adjoint) = (dump.path, dump.adjoint);
    // The dump can be tens of MB; keep the synchronous read+parse off the async
    // workers so it can't stall other requests.
    let tracks = tokio::task::spawn_blocking(move || parse_tracks(&path, per_type, adjoint))
        .await
        .map_err(|e| {
            ApiError(
                StatusCode::INTERNAL_SERVER_ERROR,
                format!("track parse task failed: {e}"),
            )
        })?;
    Ok(Json(serde_json::json!({ "tracks": tracks })))
}

#[derive(Debug, Deserialize)]
struct SpectrumQuery {
    detector: usize,
}

/// Fetch one detector's spectrum (`flux`/`flux_unc`/`let_spectrum`) on demand, re-reading
/// it from the job's `tally.json` on disk. Deliberately NOT embedded in the polled job
/// snapshot (`GET /api/jobs/:id`) — see `strip_detector_spectra` for why.
async fn get_job_spectrum(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    AxPath(id): AxPath<String>,
    axum::extract::Query(q): axum::extract::Query<SpectrumQuery>,
) -> Result<Json<serde_json::Value>, ApiError> {
    let path = state.jobs.spectra(&id, &user.owner_key()).ok_or_else(|| {
        ApiError(
            StatusCode::NOT_FOUND,
            format!("no spectra recorded for job {id}"),
        )
    })?;
    // tally.json can be large (per-detector spectra); keep the synchronous
    // read+parse off the async workers so it can't stall other requests.
    let tally: serde_json::Value = tokio::task::spawn_blocking(move || {
        let text = std::fs::read_to_string(&path).map_err(|e| {
            ApiError(
                StatusCode::INTERNAL_SERVER_ERROR,
                format!("reading {}: {e}", path.display()),
            )
        })?;
        serde_json::from_str(&text).map_err(|e| {
            ApiError(
                StatusCode::INTERNAL_SERVER_ERROR,
                format!("parsing {}: {e}", path.display()),
            )
        })
    })
    .await
    .map_err(|e| {
        ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!("tally parse task failed: {e}"),
        )
    })??;
    let det = tally
        .get("detectors")
        .and_then(|d| d.as_array())
        .and_then(|dets| {
            dets.iter()
                .find(|d| d.get("detector_id").and_then(|v| v.as_u64()) == Some(q.detector as u64))
        })
        .ok_or_else(|| {
            ApiError(
                StatusCode::NOT_FOUND,
                format!("no detector {} in job {id}", q.detector),
            )
        })?;
    Ok(Json(serde_json::json!({
        "detector_id": q.detector,
        "flux": det.get("flux").cloned().unwrap_or(serde_json::json!([])),
        "flux_unc": det.get("flux_unc").cloned().unwrap_or(serde_json::json!(null)),
        "let_spectrum": det.get("let_spectrum").cloned().unwrap_or(serde_json::json!(null)),
    })))
}

/// Common fields for a run request: base geometry + GUI shapes.
#[derive(Debug, Deserialize)]
struct RaytraceJobRequest {
    #[serde(default)]
    deck_text: Option<String>,
    #[serde(default)]
    path: Option<String>,
    #[serde(default)]
    shapes: Vec<shapes::UserShape>,
    #[serde(default)]
    detectors: Vec<scene::PointDetector>,
    #[serde(default = "default_particle")]
    particle: String,
    #[serde(default)]
    spectrum: Vec<runspec::SpectrumPoint>,
    /// Extra species transported in the same run — heavy ions from the
    /// Environment tab's heavy-ion panel, each with its own Z/A.
    #[serde(default)]
    extra_sources: Vec<runspec::RaytraceSource>,
    /// Dose-depth curve file name (under the curves dir).
    curve: String,
    detector: [f64; 3],
    #[serde(default)]
    detector_material: Option<String>,
    #[serde(default)]
    n_azimuth: Option<usize>,
    #[serde(default)]
    n_polar: Option<usize>,
    #[serde(default)]
    depth_in_mm: bool,
    #[serde(default)]
    omit_deck_point_detectors: bool,
    /// Deterministic per-ray spectrum transport (default on); the curve then
    /// becomes optional and rides along as a cross-check.
    #[serde(default = "default_deterministic_raytrace")]
    deterministic: bool,
    /// Heavy-ion tracking cut [MeV/nucleon] for `extra_sources` carrying Z/A.
    /// Server default 10 (CREME96); ions below it are neither transported nor
    /// scored into the LET spectrum.
    #[serde(default)]
    ion_min_energy_mev_per_nucleon: Option<f64>,
}

fn default_particle() -> String {
    "proton".to_string()
}

fn default_deterministic_raytrace() -> bool {
    true
}

/// One (particle, spectrum) contribution to a combined dose-depth curve.
#[derive(Debug, Deserialize)]
struct CurveSource {
    #[serde(default = "default_particle")]
    particle: String,
    #[serde(default)]
    spectrum: Vec<runspec::SpectrumPoint>,
}

/// Request for `/api/jobs/dose_depth_curve`: turn one or more (particle,
/// spectrum) sources into a single 1D forward dose-depth curve (doses summed)
/// saved in the curves dir.
#[derive(Debug, Deserialize)]
struct DoseDepthCurveRequest {
    #[serde(default)]
    sources: Vec<CurveSource>,
    /// Comma-separated depths in mm Al; defaults to the subcommand's sweep.
    #[serde(default)]
    depths_mm: Option<String>,
    /// Histories per spectrum bin (fewer = faster, noisier).
    #[serde(default)]
    histories: Option<u64>,
    /// Curve filename stem (default `mission_1d`).
    #[serde(default)]
    name: Option<String>,
    /// Also generate spectrum-vs-depth tables (proton→proton+neutron,
    /// electron→electron+photon) for charging / SEE.
    #[serde(default)]
    spectra: bool,
    /// g/cm² depths for the spectrum-vs-depth tables (used when `spectra`).
    #[serde(default)]
    depths_g_cm2: Option<String>,
    /// Shield material (compendium slug, e.g. `aluminum`, `iron`). Default aluminum.
    #[serde(default)]
    material: Option<String>,
    /// Shield density [g/cm³] for the mm↔g/cm² depth conversion. Omitted → the
    /// material's own, which the CLI looks up.
    #[serde(default)]
    density: Option<f64>,
    /// Detector material (compendium slug, e.g. `silicon`). Default silicon.
    #[serde(default)]
    detector_material: Option<String>,
    /// 1D transport geometry: straight_ahead (default) | infinite_slab | spherical_4pi.
    /// spherical_4pi matches the 3D adjoint point-detector's solid-sphere convention.
    #[serde(default)]
    transport_geometry: Option<String>,
    /// The client's fingerprint of the sources, kept beside the curve so it can
    /// later be matched to the environment it was made from ([`CurveRecord`]).
    #[serde(default)]
    environment_key: Option<String>,
    /// The same sources in words, shown wherever the curve is offered.
    #[serde(default)]
    made_from: Option<String>,
    /// Output subfolder under the curves dir (e.g. `leo_600km`), for organizing
    /// a mission's curve set. Sanitized; `..`/absolute segments are stripped.
    #[serde(default)]
    folder: Option<String>,
    /// Whether the combined source is a rate (flux) or already time-integrated
    /// (fluence) — controls the dose unit label (rad/day vs rad). Default true.
    #[serde(default = "default_dose_rate")]
    rate: bool,
    /// Also give the displacement damage at every depth, in a part of the detector
    /// material: `niel_*` columns in the same curve file.
    #[serde(default)]
    damage: bool,
    /// Thickness of that part [µm]; the engine's default when omitted.
    #[serde(default)]
    damage_thickness_um: Option<f64>,
    /// The user's own damage (NIEL) functions for the part, in place of the
    /// calculated ones. Either turns the damage columns on.
    #[serde(default)]
    niel_proton: Vec<runspec::SpectrumPoint>,
    #[serde(default)]
    niel_electron: Vec<runspec::SpectrumPoint>,
    /// Heavy-ion (GCR) environment file name, as listed by
    /// `/api/hi-environments`. When set, the same depth ladder is transported
    /// for the ion species too and the results land in the SAME curve file: a
    /// `heavy_ion` dose column inside the total, plus `# HI` and `# LET`
    /// sections. Without it the curve is proton/electron only, and a
    /// curve-mode raytrace silently carries no GCR dose.
    #[serde(default)]
    hi_environment: Option<String>,
    /// Ion species to transport; empty means every species in the file.
    #[serde(default)]
    hi_species: Vec<String>,
    /// Heavy-ion tally cut [MeV/nucleon]; server default 10, matching
    /// `hi-depth-sweep`.
    #[serde(default)]
    hi_min_energy_mev_per_nucleon: Option<f64>,
}

fn default_dose_rate() -> bool {
    true
}

/// Sanitize a user-supplied output folder into safe path segments (alnum/-/_
/// per segment; `..`/empty/absolute segments dropped), joined back with `/`.
/// Empty when the input has no usable segments.
fn sanitize_folder(folder: &str) -> String {
    folder
        .split('/')
        .map(|seg| {
            seg.chars()
                .map(|c| {
                    if c.is_ascii_alphanumeric() || c == '-' || c == '_' {
                        c
                    } else {
                        '_'
                    }
                })
                .collect::<String>()
        })
        .filter(|seg| !seg.is_empty() && seg != "." && seg != "..")
        .collect::<Vec<_>>()
        .join("/")
}

/// Pass a shield density on only when the request states one: left out, the CLI
/// uses the material's own. A default here was aluminium's for every material.
fn push_density(args: &mut Vec<String>, density: Option<f64>) {
    if let Some(d) = density {
        args.push("--density".to_string());
        args.push(d.to_string());
    }
}

/// Run `srtc dose-depth-curve` as a job, writing the CSV straight into the
/// curves dir so `/api/curves` (and the Raytrace tab) picks it up.
async fn start_dose_depth_curve(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    Json(req): Json<DoseDepthCurveRequest>,
) -> Result<Json<serde_json::Value>, ApiError> {
    require_current_data(&state)?;
    let sources: Vec<&CurveSource> = req
        .sources
        .iter()
        .filter(|s| !s.spectrum.is_empty())
        .collect();
    if sources.is_empty() {
        return Err(ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            "need at least one source with a spectrum (≥2 points) — add proton/electron sources"
                .into(),
        ));
    }
    for s in &sources {
        runspec::check_source_spectrum(&s.spectrum, &s.particle)
            .map_err(|e| ApiError(StatusCode::UNPROCESSABLE_ENTITY, e.to_string()))?;
    }
    let shield = req.material.as_deref().unwrap_or("aluminum");
    let detector = req.detector_material.as_deref().unwrap_or("silicon");
    require_built_materials(
        &state,
        &user,
        &Default::default(),
        &[shield, detector],
        true,
    )
    .await?;
    let dir = new_job_dir(user.home())?;
    let srtc = abs(&state.srtc_bin)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("srtc bin: {e}")))?;
    let data_dir = abs(&state.data_dir)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("data dir: {e}")))?;

    let histories = req.histories.unwrap_or(2000).to_string();
    let material = req
        .material
        .clone()
        .unwrap_or_else(|| "aluminum".to_string());
    let detector_material = req
        .detector_material
        .clone()
        .unwrap_or_else(|| "silicon".to_string());
    let mut args = vec![
        "--histories-per-bin".to_string(),
        histories,
        "dose-depth-curve".to_string(),
        "--material".to_string(),
        material,
        "--detector-material".to_string(),
        detector_material.clone(),
        "--data-dir".to_string(),
        data_dir.to_string_lossy().to_string(),
    ];
    push_density(&mut args, req.density);

    // One spectrum CSV + matching --particle per source; the subcommand sums them.
    for (i, src) in sources.iter().enumerate() {
        let mut csv = String::from("energy_MeV,flux\n");
        for p in &src.spectrum {
            csv.push_str(&format!("{:.6e},{:.6e}\n", p.energy_mev, p.value));
        }
        let path = dir.join(format!("spectrum_{i}.csv"));
        std::fs::write(&path, &csv).map_err(|e| {
            ApiError(
                StatusCode::INTERNAL_SERVER_ERROR,
                format!("writing spectrum {i}: {e}"),
            )
        })?;
        let path_abs = abs(&path).map_err(|e| {
            ApiError(
                StatusCode::INTERNAL_SERVER_ERROR,
                format!("spectrum path: {e}"),
            )
        })?;
        args.push("--spectrum-csv".to_string());
        args.push(path_abs.to_string_lossy().to_string());
        args.push("--particle".to_string());
        args.push(src.particle.to_lowercase());
    }

    // Sanitize the requested stem to a safe filename.
    let stem = req
        .name
        .as_deref()
        .map(|s| {
            s.chars()
                .map(|c| {
                    if c.is_ascii_alphanumeric() || c == '-' || c == '_' {
                        c
                    } else {
                        '_'
                    }
                })
                .collect::<String>()
        })
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| "mission_1d".to_string());
    // Output location: a curve is always a single file (dose table, plus a
    // spectra section when `spectra` is set) — an optional folder just nests
    // it under the curves dir so a mission's curve set can be organized/found
    // together; the curve identifier returned to the client is the relative
    // path (folder included), which every other curve endpoint accepts as-is.
    let folder = req
        .folder
        .as_deref()
        .map(sanitize_folder)
        .filter(|f| !f.is_empty());
    let curve_name = match &folder {
        Some(f) => format!("{f}/{stem}.csv"),
        None => format!("{stem}.csv"),
    };
    let out_path = user_curves_dir(&state, &user).join(&curve_name);
    if let Some(parent) = out_path.parent() {
        std::fs::create_dir_all(parent).ok();
    }
    let out_path = abs(&out_path).map_err(|e| {
        ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!("curve path: {e}"),
        )
    })?;
    args.push("--out".to_string());
    args.push(out_path.to_string_lossy().to_string());
    args.push("--rate".to_string());
    args.push(req.rate.to_string());

    if let Some(d) = req.depths_mm.as_deref().filter(|s| !s.trim().is_empty()) {
        args.push("--depths-mm".to_string());
        args.push(d.to_string());
    }
    // Depths in areal density (overrides --depths-mm in the CLI) — insensitive
    // to the material density, so the same ladder works for any shield.
    if let Some(g) = req.depths_g_cm2.as_deref().filter(|s| !s.trim().is_empty()) {
        args.push("--depths-g-cm2".to_string());
        args.push(g.to_string());
    }
    if let Some(g) = req
        .transport_geometry
        .as_deref()
        .filter(|s| !s.trim().is_empty())
    {
        args.push("--transport-geometry".to_string());
        args.push(g.to_string());
    }

    // Spectrum-vs-depth (SEE/charging) is appended as a second section in the
    // SAME output file — one file per curve, not a directory of small ones.
    if req.spectra {
        args.push("--spectra".to_string());
    }

    if req.damage {
        args.push("--damage-material".to_string());
        args.push(detector_material);
    }
    if let Some(um) = req.damage_thickness_um.filter(|um| *um > 0.0) {
        args.push("--damage-thickness-um".to_string());
        args.push(um.to_string());
    }
    // The user's damage (NIEL) functions — written to temp CSVs, the same way as
    // the source spectra above.
    let write_niel_csv = |points: &[runspec::SpectrumPoint],
                          file_name: &str|
     -> Result<Option<String>, ApiError> {
        if points.len() < 2 {
            return Ok(None);
        }
        let mut csv = String::from("energy_MeV,damage\n");
        for p in points {
            csv.push_str(&format!("{:.6e},{:.6e}\n", p.energy_mev, p.value));
        }
        let path = dir.join(file_name);
        std::fs::write(&path, &csv).map_err(|e| {
            ApiError(
                StatusCode::INTERNAL_SERVER_ERROR,
                format!("writing {file_name}: {e}"),
            )
        })?;
        let path_abs = abs(&path)
            .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("niel path: {e}")))?;
        Ok(Some(path_abs.to_string_lossy().to_string()))
    };
    if let Some(p) = write_niel_csv(&req.niel_proton, "niel_proton.csv")? {
        args.push("--niel-proton-csv".to_string());
        args.push(p);
    }
    if let Some(p) = write_niel_csv(&req.niel_electron, "niel_electron.csv")? {
        args.push("--niel-electron-csv".to_string());
        args.push(p);
    }

    // Heavy-ion leg: same subcommand, same ladder, one curve file out. Resolved
    // through the same uploads-shadow-shipped lookup `/api/hi-environment` uses,
    // so a bare file name is all the client ever sends.
    if let Some(env) = req
        .hi_environment
        .as_deref()
        .filter(|s| !s.trim().is_empty())
    {
        let env_path = abs(&resolve_hi_environment(&state, &user, env)?)
            .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("env path: {e}")))?;
        args.push("--hi-environment".to_string());
        args.push(env_path.to_string_lossy().to_string());
        if !req.hi_species.is_empty() {
            args.push("--hi-species".to_string());
            args.push(req.hi_species.join(","));
        }
        args.push("--hi-min-energy-mev-per-nucleon".to_string());
        args.push(
            req.hi_min_energy_mev_per_nucleon
                .unwrap_or(10.0)
                .to_string(),
        );
    }

    let returned = curve_name.clone();
    let out_disp = out_path.clone();
    let source = req.environment_key.clone().map(|environment| CurveRecord {
        environment,
        made_from: req.made_from.clone().unwrap_or_default(),
        transport_geometry: req
            .transport_geometry
            .clone()
            .unwrap_or_else(|| "straight_ahead".to_string()),
        material: req
            .material
            .clone()
            .unwrap_or_else(|| "aluminum".to_string()),
        detector_material: req
            .detector_material
            .clone()
            .unwrap_or_else(|| "silicon".to_string()),
    });
    let parse: ResultParser = Box::new(move || {
        write_curve_source(&out_disp, source.as_ref());
        Ok(serde_json::json!({
            "curve": returned,
            "path": out_disp.to_string_lossy(),
        }))
    });
    let id = state.jobs.start_with_env(
        &user.owner_key(),
        "dose_depth_curve",
        srtc,
        args,
        AppState::user_materials_env(&user),
        dir,
        parse,
    );
    Ok(Json(
        serde_json::json!({ "job_id": id, "curve": curve_name }),
    ))
}

#[derive(Debug, Deserialize)]
struct HiDepthSweepRequest {
    /// Environment file name, as listed by `/api/hi-environments`.
    environment: String,
    /// Species to transport; empty means every species in the file.
    #[serde(default)]
    species: Vec<String>,
    #[serde(default)]
    material: Option<String>,
    #[serde(default)]
    density: Option<f64>,
    /// Depth ladder, comma-separated. `depths_g_cm2` wins when both are given.
    #[serde(default)]
    depths_g_cm2: Option<String>,
    #[serde(default)]
    depths_mm: Option<String>,
    #[serde(default)]
    min_energy_mev_per_nucleon: Option<f64>,
    #[serde(default)]
    detector_material: Option<String>,
    /// Output subfolder under the outputs dir; defaults to the job dir.
    #[serde(default)]
    folder: Option<String>,
}

/// Heavy-ion flux + LET vs depth, as a registered job running `srtc hi-depth-sweep`.
///
/// Separate from `dose_depth_curve` on purpose: heavy ions contribute little dose
/// but are the whole point for LET, so the two products are selected and run
/// independently rather than one implying the other.
async fn start_hi_depth_sweep(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    Json(req): Json<HiDepthSweepRequest>,
) -> Result<Json<serde_json::Value>, ApiError> {
    require_current_data(&state)?;
    let env_path = abs(&resolve_hi_environment(&state, &user, &req.environment)?)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("env path: {e}")))?;
    let shield = req.material.as_deref().unwrap_or("aluminum");
    let detector = req.detector_material.as_deref().unwrap_or("silicon");
    require_built_materials(
        &state,
        &user,
        &Default::default(),
        &[shield, detector],
        true,
    )
    .await?;
    let dir = new_job_dir(user.home())?;
    let srtc = abs(&state.srtc_bin)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("srtc bin: {e}")))?;
    // Jobs run with cwd set to their own scratch dir, so every path handed to the
    // subprocess has to be absolute — a relative --data-dir resolves against the
    // job dir and fails to find the libraries.
    let data_dir = abs(&state.data_dir)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("data dir: {e}")))?;

    let out_dir = match req
        .folder
        .as_deref()
        .map(sanitize_folder)
        .filter(|f| !f.is_empty())
    {
        Some(f) => user_outputs_dir(&state, &user).join(f),
        None => dir.join("hi_depth_sweep"),
    };
    std::fs::create_dir_all(&out_dir).ok();
    let out_dir = abs(&out_dir)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("out dir: {e}")))?;

    let mut args = vec![
        "hi-depth-sweep".to_string(),
        "--environment".to_string(),
        env_path.to_string_lossy().to_string(),
        "--material".to_string(),
        req.material
            .clone()
            .unwrap_or_else(|| "aluminum".to_string()),
        "--detector-material".to_string(),
        req.detector_material
            .clone()
            .unwrap_or_else(|| "silicon".to_string()),
        "--min-energy-mev-per-nucleon".to_string(),
        req.min_energy_mev_per_nucleon.unwrap_or(10.0).to_string(),
        "--data-dir".to_string(),
        data_dir.to_string_lossy().to_string(),
        "--out".to_string(),
        out_dir.to_string_lossy().to_string(),
    ];
    push_density(&mut args, req.density);
    if !req.species.is_empty() {
        args.push("--species".to_string());
        args.push(req.species.join(","));
    }
    // g/cm² wins in the CLI too, so send only one.
    if let Some(g) = req.depths_g_cm2.as_deref().filter(|s| !s.trim().is_empty()) {
        args.push("--depths-g-cm2".to_string());
        args.push(g.to_string());
    } else if let Some(mm) = req.depths_mm.as_deref().filter(|s| !s.trim().is_empty()) {
        args.push("--depths-mm".to_string());
        args.push(mm.to_string());
    }

    let out_report = out_dir.clone();
    let parse: ResultParser = Box::new(move || {
        // Hand back the per-depth summary inline (small) and paths for the two
        // large files, which the client fetches or the user opens directly.
        let summary =
            std::fs::read_to_string(out_report.join("summary_vs_depth.csv")).unwrap_or_default();
        Ok(serde_json::json!({
            "dir": out_report.to_string_lossy(),
            "flux_vs_depth": out_report.join("flux_vs_depth.csv").to_string_lossy(),
            "let_vs_depth": out_report.join("let_vs_depth.csv").to_string_lossy(),
            "summary_csv": summary,
        }))
    });
    let id = state.jobs.start_with_env(
        &user.owner_key(),
        "hi_depth_sweep",
        srtc,
        args,
        AppState::user_materials_env(&user),
        dir,
        parse,
    );
    Ok(Json(serde_json::json!({ "job_id": id })))
}

async fn start_raytrace(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    Json(req): Json<RaytraceJobRequest>,
) -> Result<Json<serde_json::Value>, ApiError> {
    require_current_data(&state)?;
    check_shapes(&req.shapes)?;
    let base_text = read_base_deck(&user, req.deck_text, req.path)?.0;
    check_runnable_scene(base_text.as_deref(), &req.shapes)?;
    let scene = scene_materials(base_text.as_deref(), &req.shapes);
    let scored = [req.detector_material.as_deref().unwrap_or("silicon")];
    require_built_materials(&state, &user, &scene, &scored, true).await?;
    // The raytrace's dose is always the per-material transport (`srtc raytrace`
    // no longer has a curve-lookup dose); `deterministic` in an older client's
    // request is accepted and ignored.
    let _ = req.deterministic;
    runspec::check_source_spectrum(&req.spectrum, &req.particle).map_err(|e| {
        ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            format!("{e}; see the Environment tab"),
        )
    })?;
    let dir = new_job_dir(user.home())?;
    let srtc = abs(&state.srtc_bin)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("srtc bin: {e}")))?;
    let curve_path_resolved = if req.curve.is_empty() {
        None
    } else {
        Some(resolve_curve_for_read(&state, &user, &req.curve)?)
    };
    let curve_path = curve_path_resolved
        .as_ref()
        .map(|p| {
            abs(p)
                .map(|a| a.to_string_lossy().to_string())
                .map_err(|e| ApiError(StatusCode::BAD_REQUEST, format!("curve {}: {e}", req.curve)))
        })
        .transpose()?;
    let data_dir = abs(&state.data_dir)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("data dir: {e}")))?;

    // Auto-use spectrum-vs-depth data appended to this curve (the `# SPECTRA`
    // section) — materialized into the per-(particle, depth) file layout the
    // `raytrace` CLI's spectrum-depth-dir reader expects, scoped to this job.
    let spectra_dir = curve_path_resolved
        .as_ref()
        .and_then(|p| materialize_spectra_dir(p, &dir.join("spectra_extract")))
        .map(|d| d.to_string_lossy().to_string());

    let spec = runspec::RaytraceSpec {
        particle: req.particle,
        spectrum: req.spectrum,
        extra_sources: req.extra_sources,
        curve_path,
        detector: req.detector,
        detector_material: req.detector_material.unwrap_or_else(|| "SI".into()),
        n_azimuth: req.n_azimuth.unwrap_or(72),
        n_polar: req.n_polar.unwrap_or(36),
        depth_in_mm: req.depth_in_mm,
        spectra_dir,
        deterministic: true,
        data_dir: Some(data_dir.to_string_lossy().to_string()),
        ion_min_energy_mev_per_nucleon: req.ion_min_energy_mev_per_nucleon.unwrap_or(10.0),
    };
    runspec::build_raytrace_deck(
        &dir,
        base_text.as_deref(),
        &req.shapes,
        &req.detectors,
        &spec,
        req.omit_deck_point_detectors,
    )
    .map_err(|e| refuse_job(&dir, e))?;

    let out = dir.join("out.csv");
    let spectra_out = dir.join("out.spectra.csv");
    let parse: ResultParser = Box::new(move || {
        let mut row = parse_csv_row(&out)?;
        // Attach interpolated per-particle spectra when the companion file exists.
        if let Ok(spectra) = parse_raytrace_spectra(&spectra_out) {
            if let Some(obj) = row.as_object_mut() {
                obj.insert("spectra".into(), spectra);
            }
        }
        Ok(row)
    });
    let id = state.jobs.start_with_env(
        &user.owner_key(),
        "raytrace",
        srtc,
        vec![
            "raytrace".into(),
            "-i".into(),
            "raytrace.deck".into(),
            "-o".into(),
            "out.csv".into(),
        ],
        AppState::user_materials_env(&user),
        dir,
        parse,
    );
    Ok(Json(serde_json::json!({ "job_id": id })))
}

#[derive(Debug, Deserialize)]
struct AdjointJobRequest {
    /// Transport neutrons. Off unless the user ticked it before the run.
    #[serde(default)]
    neutrons: bool,
    #[serde(default)]
    deck_text: Option<String>,
    #[serde(default)]
    path: Option<String>,
    #[serde(default)]
    shapes: Vec<shapes::UserShape>,
    #[serde(default)]
    detectors: Vec<scene::PointDetector>,
    #[serde(default = "default_histories_req")]
    n_histories: usize,
    surface_detector_id: usize,
    volume_detector_id: usize,
    #[serde(default)]
    forward_per_adjoint: Option<usize>,
    /// Two-step surface coupling: the region to score in. Its own boundary is
    /// the coupling surface — there is nothing else to pick. Absent, the run
    /// falls back to the legacy point-sourced workflow.
    #[serde(default)]
    scoring_region_id: Option<usize>,
    /// Environments the reverse leg folds against (Environment tab spectra).
    /// Several may share one run — their coupled blocks are disjoint.
    #[serde(default)]
    environments: Vec<runspec::AdjointEnvironment>,
    #[serde(default)]
    source_region: Option<usize>,
    /// Record and return particle tracks (first `tracks_per_type` of each species).
    #[serde(default)]
    record_tracks: bool,
    #[serde(default)]
    tracks_per_type: Option<usize>,
    #[serde(default)]
    omit_deck_point_detectors: bool,
}

fn default_histories_req() -> usize {
    200
}

async fn start_adjoint(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    Json(req): Json<AdjointJobRequest>,
) -> Result<Json<serde_json::Value>, ApiError> {
    require_current_data(&state)?;
    check_shapes(&req.shapes)?;
    let base_text = read_base_deck(&user, req.deck_text, req.path)?.0;
    check_runnable_scene(base_text.as_deref(), &req.shapes)?;
    let scene = scene_materials(base_text.as_deref(), &req.shapes);
    require_built_materials(&state, &user, &scene, &[], false).await?;
    let dir = new_job_dir(user.home())?;
    let srtc = abs(&state.srtc_bin)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("srtc bin: {e}")))?;
    let data = abs(&state.data_dir)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("data dir: {e}")))?;

    let spec = runspec::AdjointSpec {
        neutrons: req.neutrons,
        n_histories: req.n_histories,
        surface_detector_id: req.surface_detector_id,
        volume_detector_id: req.volume_detector_id,
        forward_per_adjoint: req.forward_per_adjoint.unwrap_or(2),
        scoring_region_id: req.scoring_region_id,
        record_tracks: req.record_tracks,
        environments: req.environments.clone(),
        source_region: req.source_region,
    };
    runspec::build_adjoint_config(
        &dir,
        base_text.as_deref(),
        &req.shapes,
        &req.detectors,
        &data.to_string_lossy(),
        &spec,
        req.omit_deck_point_detectors,
    )
    .map_err(|e| refuse_job(&dir, e))?;

    let per_type = req.tracks_per_type.unwrap_or(100);
    let tally = dir.join("tally.json");
    let tally_for_spectra = tally.clone();
    let tracks_path = dir.join("tracks.json");
    let record_tracks = req.record_tracks;
    let parse: ResultParser = Box::new(move || {
        let text = std::fs::read_to_string(&tally)
            .with_context(|| format!("reading {}", tally.display()))?;
        let mut result: serde_json::Value = serde_json::from_str(&text)?;
        // Tracks themselves are fetched separately, on demand, via
        // GET /api/jobs/:id/tracks (see get_job_tracks) — not embedded here.
        result
            .as_object_mut()
            .map(|o| o.insert("tracks_available".into(), serde_json::json!(record_tracks)));
        // Per-detector spectra are likewise fetched on demand, via
        // GET /api/jobs/:id/spectrum (see get_job_spectrum) — not embedded here.
        strip_detector_spectra(&mut result);
        Ok(result)
    });

    let mut args = vec![
        "mc3d".to_string(),
        "--config".into(),
        "config.toml".into(),
        "--tally-output".into(),
        "tally.json".into(),
    ];
    if req.record_tracks {
        args.push("--track-output".into());
        args.push("tracks.json".into());
        args.push("--debug".into());
        args.push("--max-tracks".into());
        args.push((per_type * 5).max(64).to_string());
    }
    let id = state.jobs.start_with_env(
        &user.owner_key(),
        "adjoint",
        srtc,
        args,
        AppState::user_materials_env(&user),
        dir,
        parse,
    );
    if record_tracks {
        state.jobs.set_tracks(
            &id,
            TrackDump {
                path: tracks_path,
                per_type,
                adjoint: true,
            },
        );
    }
    state.jobs.set_spectra(&id, tally_for_spectra);
    Ok(Json(serde_json::json!({ "job_id": id })))
}

#[derive(Debug, Deserialize)]
struct ForwardTracksJobRequest {
    /// `false` for the spectrum pass of an adjoint run without neutrons.
    #[serde(default)]
    neutrons: Option<bool>,
    #[serde(default)]
    deck_text: Option<String>,
    #[serde(default)]
    path: Option<String>,
    #[serde(default)]
    shapes: Vec<shapes::UserShape>,
    #[serde(default = "default_particle")]
    particle: String,
    #[serde(default)]
    spectrum: Vec<runspec::SpectrumPoint>,
    #[serde(default)]
    region_id: Option<usize>,
    #[serde(default = "default_forward_histories_req")]
    n_histories: usize,
    #[serde(default)]
    tracks_per_type: Option<usize>,
    #[serde(default)]
    detectors: Vec<scene::PointDetector>,
    #[serde(default)]
    omit_deck_point_detectors: bool,
    /// Internal-charging analysis: lower energy cut [MeV] on the electron integral.
    /// Present ⇒ the run emits a per-detector `charging` block in the tally.
    #[serde(default)]
    charging_emin_mev: Option<f64>,
    /// Window the arriving fluence is averaged over [days] — 1.0 for a per-day flux
    /// source, the mission duration for a time-integrated fluence one.
    #[serde(default)]
    charging_averaging_days: Option<f64>,
}

fn default_forward_histories_req() -> usize {
    100
}

/// Launch primaries of one species into the geometry (`pure_forward`) and return their
/// tracks (plus secondaries — e.g. an electron run yields electron + bremsstrahlung
/// photon tracks), so the GUI can show proton/electron/photon paths.
async fn start_forward_tracks(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    Json(req): Json<ForwardTracksJobRequest>,
) -> Result<Json<serde_json::Value>, ApiError> {
    require_current_data(&state)?;
    check_shapes(&req.shapes)?;
    let base_text = read_base_deck(&user, req.deck_text, req.path)?.0;
    check_runnable_scene(base_text.as_deref(), &req.shapes)?;
    let scene = scene_materials(base_text.as_deref(), &req.shapes);
    require_built_materials(&state, &user, &scene, &[], false).await?;
    let dir = new_job_dir(user.home())?;
    let srtc = abs(&state.srtc_bin)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("srtc bin: {e}")))?;
    let data = abs(&state.data_dir)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("data dir: {e}")))?;
    let per_type = req.tracks_per_type.unwrap_or(100);

    let omit_deck_points = req.omit_deck_point_detectors;
    let spec = runspec::ForwardTracksSpec {
        neutrons: req.neutrons,
        particle: req.particle,
        spectrum: req.spectrum,
        region_id: req.region_id,
        n_histories: req.n_histories,
        detectors: req.detectors,
        charging_emin_mev: req.charging_emin_mev,
        charging_averaging_days: req.charging_averaging_days,
    };
    runspec::build_forward_config(
        &dir,
        base_text.as_deref(),
        &req.shapes,
        &data.to_string_lossy(),
        &spec,
        omit_deck_points,
    )
    .map_err(|e| refuse_job(&dir, e))?;

    let tracks_path = dir.join("tracks.json");
    let tally_path = dir.join("tally.json");
    let parse: ResultParser = Box::new(move || {
        // The forward run scores the point detector via a next-event estimator: its flux
        // spectrum (+ group structure) is the forward transported spectrum at the detector.
        // Tracks are fetched separately, on demand, via GET /api/jobs/:id/tracks.
        let tally = std::fs::read_to_string(&tally_path)
            .ok()
            .and_then(|s| serde_json::from_str::<serde_json::Value>(&s).ok())
            .unwrap_or_else(|| serde_json::json!({}));
        Ok(serde_json::json!({
            "tracks_available": true,
            "detectors": tally.get("detectors").cloned().unwrap_or_else(|| serde_json::json!([])),
            "groups": tally.get("groups").cloned(),
            "response": tally.get("response").cloned(),
            "forward_neutrons": tally.get("forward_neutrons").cloned(),
        }))
    });
    let args = vec![
        "mc3d".to_string(),
        "--config".into(),
        "config.toml".into(),
        "--track-output".into(),
        "tracks.json".into(),
        "--tally-output".into(),
        "tally.json".into(),
        "--debug".into(),
        "--max-tracks".into(),
        (per_type * 6).max(64).to_string(),
    ];
    let id = state.jobs.start_with_env(
        &user.owner_key(),
        "forward_tracks",
        srtc,
        args,
        AppState::user_materials_env(&user),
        dir,
        parse,
    );
    state.jobs.set_tracks(
        &id,
        TrackDump {
            path: tracks_path,
            per_type,
            adjoint: false,
        },
    );
    Ok(Json(serde_json::json!({ "job_id": id })))
}

#[derive(Debug, Deserialize)]
struct Forward3dJobRequest {
    #[serde(default)]
    deck_text: Option<String>,
    #[serde(default)]
    path: Option<String>,
    #[serde(default)]
    shapes: Vec<crate::shapes::UserShape>,
    /// Point detectors from the shared geometry state; carried through so the
    /// emitted deck matches every other run kind.
    #[serde(default)]
    detectors: Vec<crate::scene::PointDetector>,
    #[serde(default)]
    omit_deck_point_detectors: bool,
    /// Record a small subset of particle paths for the 3D overlay. Debug only —
    /// recording is on the serial transport path, so it is capped hard rather
    /// than scaled with the history count.
    #[serde(default)]
    record_tracks: bool,
    /// Number of primary histories to trace in full (primary + every secondary it
    /// spawns). `tracks_per_type` is the pre-history-tracing name for the same
    /// field and is still accepted so an older client keeps working.
    #[serde(default, alias = "tracks_per_type")]
    trace_histories: Option<usize>,
    #[serde(flatten)]
    spec: runspec::Forward3dSpec,
}

/// Start a Forward 3D run: beam/region source, volumetric F4/F6 detectors, and
/// an optional Cartesian mesh tally written as VTK for ParaView.
async fn start_forward_3d(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    Json(req): Json<Forward3dJobRequest>,
) -> Result<Json<serde_json::Value>, ApiError> {
    require_current_data(&state)?;
    check_shapes(&req.shapes)?;
    let base_text = read_base_deck(&user, req.deck_text, req.path)?.0;
    check_runnable_scene(base_text.as_deref(), &req.shapes)?;
    let scene = scene_materials(base_text.as_deref(), &req.shapes);
    require_built_materials(&state, &user, &scene, &[], false).await?;
    let dir = new_job_dir(user.home())?;
    let srtc = abs(&state.srtc_bin)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("srtc bin: {e}")))?;
    let data = abs(&state.data_dir)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("data dir: {e}")))?;

    runspec::build_forward_3d_config(
        &dir,
        base_text.as_deref(),
        &req.shapes,
        &req.detectors,
        &data.to_string_lossy(),
        &req.spec,
        req.omit_deck_point_detectors,
    )
    .map_err(|e| refuse_job(&dir, e))?;

    let tally_path = dir.join("tally.json");
    let tally_for_spectra = tally_path.clone();
    let summary_path = dir.join("forward_summary.csv");
    let job_dir = dir.clone();
    let tracks_path = dir.join("tracks.json");
    let record_tracks = req.record_tracks;
    let trace_histories = req.trace_histories.unwrap_or(40);
    let parse: ResultParser = Box::new(move || {
        let tally = std::fs::read_to_string(&tally_path)
            .ok()
            .and_then(|s| serde_json::from_str::<serde_json::Value>(&s).ok())
            .unwrap_or_else(|| serde_json::json!({}));
        // Per-detector flux arrays are 600 groups each; keep them out of the job
        // result and serve them on demand like every other run kind does.
        let mut result = serde_json::json!({
            "detectors": tally.get("detectors").cloned().unwrap_or_else(|| serde_json::json!([])),
            "groups": tally.get("groups").cloned(),
            "summary_csv": std::fs::read_to_string(&summary_path).ok(),
            "vtk_files": std::fs::read_dir(&job_dir)
                .map(|rd| {
                    let mut v: Vec<String> = rd
                        .filter_map(|e| e.ok())
                        .map(|e| e.file_name().to_string_lossy().to_string())
                        .filter(|n| n.ends_with(".vti"))
                        .collect();
                    v.sort();
                    v
                })
                .unwrap_or_default(),
        });
        // Tracks stay on disk and are fetched on demand via
        // GET /api/jobs/:id/tracks, like every other track-recording run kind.
        result
            .as_object_mut()
            .map(|o| o.insert("tracks_available".into(), serde_json::json!(record_tracks)));
        strip_detector_spectra(&mut result);
        Ok(result)
    });

    let mut args = vec![
        "mc3d".to_string(),
        "--config".into(),
        "forward3d.toml".into(),
        "--tally-output".into(),
        "tally.json".into(),
        "--vtk-dir".into(),
        ".".into(),
    ];
    if req.record_tracks {
        args.push("--track-output".into());
        args.push("tracks.json".into());
        // Trace whole primary histories: the requested count of primaries plus
        // every secondary they spawn. `--max-tracks` is only the memory backstop
        // for a cascade that turns out to be unusually branchy, so it has to sit
        // well above the primary count rather than define it.
        args.push("--trace-histories".into());
        args.push(trace_histories.to_string());
        args.push("--max-tracks".into());
        args.push((trace_histories * 20).max(256).to_string());
    }
    let id = state.jobs.start_with_env(
        &user.owner_key(),
        "forward_3d",
        srtc,
        args,
        AppState::user_materials_env(&user),
        dir,
        parse,
    );
    state.jobs.set_spectra(&id, tally_for_spectra);
    if req.record_tracks {
        state.jobs.set_tracks(
            &id,
            TrackDump {
                path: tracks_path,
                per_type: trace_histories,
                adjoint: false,
            },
        );
    }
    Ok(Json(serde_json::json!({ "job_id": id })))
}

#[derive(Debug, Deserialize)]
struct AdjointPointJobRequest {
    /// Transport neutrons. Off unless the user ticked it before the run.
    #[serde(default)]
    neutrons: bool,
    #[serde(default)]
    deck_text: Option<String>,
    #[serde(default)]
    path: Option<String>,
    #[serde(default)]
    shapes: Vec<shapes::UserShape>,
    #[serde(default)]
    detectors: Vec<scene::PointDetector>,
    #[serde(default = "default_particle")]
    particle: String,
    #[serde(default)]
    spectrum: Vec<runspec::SpectrumPoint>,
    /// Omitted → the server picks/creates the space region automatically.
    #[serde(default)]
    source_region: Option<usize>,
    #[serde(default = "default_response_material_req")]
    response_material: String,
    /// Detector areal density [g/cm²]. Omitted (what the GUI sends) → the
    /// shared detector: `runspec::DETECTOR_THICKNESS_CM` of the response
    /// material, the same slab the raytrace and 1D-curve decks score. An
    /// explicit value still overrides, for a caller modelling a specific part.
    #[serde(default)]
    detector_areal_g_cm2: Option<f64>,
    #[serde(default = "default_shield_mm_req")]
    shield_mm: f64,
    #[serde(default)]
    inner_region: usize,
    #[serde(default = "default_shield_region_req")]
    shield_region: usize,
    #[serde(default = "default_histories_req")]
    n_histories: usize,
    /// "srtc", the only engine, or left out. Anything else is refused: a request
    /// that names another engine must not get SRTC's answer under its name.
    #[serde(default)]
    transport_engine: Option<String>,
    /// Birth at this point-detector id (batch: one adjoint run per detector).
    #[serde(default)]
    point_detector_id: Option<usize>,
    /// Birth per particle type + energy bin (full response, coupled XS) for per-species dose.
    #[serde(default)]
    full_species: bool,
    /// Displacement-damage (NIEL) curves; see `runspec::PureAdjointSpec`.
    #[serde(default)]
    niel_proton: Vec<runspec::SpectrumPoint>,
    #[serde(default)]
    niel_electron: Vec<runspec::SpectrumPoint>,
    /// Record and return the adjoint pseudo-particle tracks (for visual debugging —
    /// e.g. adjoint electrons diffuse through gaps, protons are more line-of-sight).
    #[serde(default)]
    record_tracks: bool,
    #[serde(default)]
    tracks_per_type: Option<usize>,
    #[serde(default)]
    omit_deck_point_detectors: bool,
}

fn default_response_material_req() -> String {
    "silicon".to_string()
}
fn default_shield_mm_req() -> f64 {
    1.0
}
fn default_shield_region_req() -> usize {
    1
}

/// Pure-adjoint dose at a point detector: the environment enters from `source_region`,
/// is transported adjoint-wise to the point detector, and scored with a material dose
/// response. Returns the same `{detectors:[…dose…]}` shape as the adjoint job.
/// Density of an adjoint run's dose-response material, by compendium or user
/// slug. Falls back to silicon — the response material every deck writes and
/// the one `default_response_material_req` names — rather than failing a run
/// over a detector material that cannot be resolved.
fn response_material_density(state: &AppState, user: &auth::CurrentUser, slug: &str) -> f64 {
    let mut all = materials::load_materials(&state.materials_csv).unwrap_or_default();
    all.extend(materials::load_user_materials(user.home()));
    all.iter()
        .find(|m| m.slug.eq_ignore_ascii_case(slug))
        .map(|m| m.density_g_cm3)
        .unwrap_or(runspec::SILICON_DENSITY_G_CM3)
}

async fn start_adjoint_point(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    Json(req): Json<AdjointPointJobRequest>,
) -> Result<Json<serde_json::Value>, ApiError> {
    if let Some(other) = req.transport_engine.as_deref().filter(|e| *e != "srtc") {
        return Err(ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            format!("The viewer runs adjoint jobs with SRTC only; '{other}' is not available."),
        ));
    }
    require_current_data(&state)?;
    check_shapes(&req.shapes)?;
    let base_text = read_base_deck(&user, req.deck_text, req.path)?.0;
    check_runnable_scene(base_text.as_deref(), &req.shapes)?;
    let scene = scene_materials(base_text.as_deref(), &req.shapes);
    let scored = [req.response_material.as_str()];
    require_built_materials(&state, &user, &scene, &scored, false).await?;
    let dir = new_job_dir(user.home())?;

    // The detector, resolved once: the shared slab
    // (`runspec::DETECTOR_THICKNESS_CM` of the response material) unless the
    // caller states an areal density itself. Resolved here rather than defaulted
    // in the spec so SRTC and the raytrace deck score the same
    // detector — comparing an adjoint dose against a raytrace dose is the whole
    // point of having both, and they used to differ by 4.3× in thickness.
    let detector_areal_g_cm2 = match req.detector_areal_g_cm2 {
        Some(a) => a,
        None => runspec::detector_areal_g_cm2(response_material_density(
            &state,
            &user,
            &req.response_material,
        )),
    };

    let srtc = abs(&state.srtc_bin)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("srtc bin: {e}")))?;
    let data = abs(&state.data_dir)
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("data dir: {e}")))?;

    let spec = runspec::PureAdjointSpec {
        neutrons: req.neutrons,
        particle: req.particle,
        spectrum: req.spectrum,
        source_region: req.source_region,
        response_material: req.response_material,
        detector_areal_g_cm2,
        shield_mm: req.shield_mm,
        inner_region: req.inner_region,
        shield_region: req.shield_region,
        n_histories: req.n_histories,
        point_detector_id: req.point_detector_id,
        full_species: req.full_species,
        niel_proton: req.niel_proton,
        niel_electron: req.niel_electron,
    };
    // Writes the geometry deck, the IRENE fluence and config.toml into `dir`. It
    // used to return the shield it measured, to feed an electron-accuracy warning
    // attached to the result; that warning is gone and the accuracy numbers live
    // in docs/ELECTRON_ADJOINT_CAMPAIGN_STATUS.md instead.
    runspec::build_pure_adjoint_config(
        &dir,
        base_text.as_deref(),
        &req.shapes,
        &req.detectors,
        &data.to_string_lossy(),
        &spec,
        req.omit_deck_point_detectors,
    )
    .map_err(|e| refuse_job(&dir, e))?;

    let per_type = req.tracks_per_type.unwrap_or(100);
    let record_tracks = req.record_tracks;
    let run_dir = dir.clone();
    let parse = adjoint_point_parser(&dir, record_tracks);
    let mut args = vec![
        "mc3d".to_string(),
        "--config".into(),
        "config.toml".into(),
        "--tally-output".into(),
        "tally.json".into(),
    ];
    if req.record_tracks {
        args.push("--track-output".into());
        args.push("tracks.json".into());
        args.push("--debug".into());
        args.push("--max-tracks".into());
        // Record generously (primaries fill first): headroom for the secondary cascade,
        // then parse_tracks keeps `per_type` of each species.
        args.push((per_type * 20).max(256).to_string());
    }
    let id = state.jobs.start_with_env(
        &user.owner_key(),
        "adjoint_point",
        srtc,
        args,
        AppState::user_materials_env(&user),
        dir,
        parse,
    );
    serve_adjoint_point_files(&state, &id, &run_dir, record_tracks.then_some(per_type));
    Ok(Json(serde_json::json!({ "job_id": id })))
}

/// Reads one point-adjoint run's `tally.json` when it finishes.
fn adjoint_point_parser(dir: &std::path::Path, tracks: bool) -> ResultParser {
    let tally = dir.join("tally.json");
    Box::new(move || {
        let text = std::fs::read_to_string(&tally)
            .with_context(|| format!("reading {}", tally.display()))?;
        let mut result: serde_json::Value = serde_json::from_str(&text)?;
        // Tracks themselves are fetched separately, on demand, via
        // GET /api/jobs/:id/tracks (see get_job_tracks) — not embedded here.
        result
            .as_object_mut()
            .map(|o| o.insert("tracks_available".into(), serde_json::json!(tracks)));
        // Per-detector spectra are likewise fetched on demand, via
        // GET /api/jobs/:id/spectrum (see get_job_spectrum) — not embedded here.
        strip_detector_spectra(&mut result);
        Ok(result)
    })
}

/// Where a point-adjoint job's spectra are and, when it recorded tracks, those
/// (`tracks`: how many of each species to serve).
fn serve_adjoint_point_files(
    state: &AppState,
    id: &str,
    dir: &std::path::Path,
    tracks: Option<usize>,
) {
    state.jobs.set_spectra(id, dir.join("tally.json"));
    if let Some(per_type) = tracks {
        state.jobs.set_tracks(
            id,
            TrackDump {
                path: dir.join("tracks.json"),
                per_type,
                adjoint: true,
            },
        );
    }
}

/// One environment of an adjoint set.
#[derive(Debug, Deserialize)]
struct AdjointSetEnvironment {
    particle: String,
    spectrum: Vec<runspec::SpectrumPoint>,
}

/// One detector to score in an adjoint set.
#[derive(Debug, Deserialize)]
struct AdjointSetDetector {
    point_detector_id: usize,
    #[serde(default = "default_response_material_req")]
    response_material: String,
}

/// Every (detector, environment) pair of a point-adjoint run. `common` is what the
/// pairs share; its own `particle`, `spectrum`, `point_detector_id` and
/// `response_material` are not read.
#[derive(Debug, Deserialize)]
struct AdjointSetJobRequest {
    #[serde(flatten)]
    common: AdjointPointJobRequest,
    environments: Vec<AdjointSetEnvironment>,
    score: Vec<AdjointSetDetector>,
}

/// Most runs one adjoint set may ask for: each gets a folder and a job.
const MAX_ADJOINT_SET_RUNS: usize = 4096;

fn check_adjoint_set_size(detectors: usize, environments: usize) -> Result<(), ApiError> {
    match detectors.checked_mul(environments) {
        Some(runs) if runs <= MAX_ADJOINT_SET_RUNS => Ok(()),
        _ => Err(ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            format!(
                "{detectors} detectors x {environments} environments is more than the \
                 {MAX_ADJOINT_SET_RUNS} runs one launch may start; select fewer detectors"
            ),
        )),
    }
}

/// Start the runs `adjoint_point` would start one by one, in one engine process,
/// which reads the CAD model and the physics library once for all of them. Answers
/// `job_ids`: one job per pair, every environment of the first detector first.
async fn start_adjoint_set(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    Json(req): Json<AdjointSetJobRequest>,
) -> Result<Json<serde_json::Value>, ApiError> {
    let AdjointSetJobRequest {
        common,
        environments,
        score,
    } = req;
    require_current_data(&state)?;
    check_shapes(&common.shapes)?;
    if environments.is_empty() || score.is_empty() {
        return Err(ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            "an adjoint set needs at least one environment and one detector".into(),
        ));
    }
    check_adjoint_set_size(score.len(), environments.len())?;
    let base_text = read_base_deck(&user, common.deck_text, common.path)?.0;
    check_runnable_scene(base_text.as_deref(), &common.shapes)?;
    let scene = scene_materials(base_text.as_deref(), &common.shapes);
    let scored = [common.response_material.as_str()];
    require_built_materials(&state, &user, &scene, &scored, false).await?;
    let internal = |what: &str, e: std::io::Error| {
        ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("{what}: {e}"))
    };
    let srtc = abs(&state.srtc_bin).map_err(|e| internal("srtc bin", e))?;
    let data = abs(&state.data_dir).map_err(|e| internal("data dir", e))?;
    let home = abs(user.home()).map_err(|e| internal("work dir", e))?;
    let deck = runspec::AdjointDeck::new(
        base_text.as_deref(),
        &common.shapes,
        &common.detectors,
        common.omit_deck_point_detectors,
    )
    .map_err(|e| ApiError(StatusCode::UNPROCESSABLE_ENTITY, e.to_string()))?;

    let mut dirs: Vec<PathBuf> = Vec::new();
    for det in &score {
        // The shared detector slab: see `start_adjoint_point`.
        let areal = common.detector_areal_g_cm2.unwrap_or_else(|| {
            runspec::detector_areal_g_cm2(response_material_density(
                &state,
                &user,
                &det.response_material,
            ))
        });
        for env in &environments {
            let spec = runspec::PureAdjointSpec {
                neutrons: common.neutrons,
                particle: env.particle.clone(),
                spectrum: env.spectrum.clone(),
                source_region: common.source_region,
                response_material: det.response_material.clone(),
                detector_areal_g_cm2: areal,
                shield_mm: common.shield_mm,
                inner_region: common.inner_region,
                shield_region: common.shield_region,
                n_histories: common.n_histories,
                point_detector_id: Some(det.point_detector_id),
                full_species: common.full_species,
                niel_proton: common.niel_proton.clone(),
                niel_electron: common.niel_electron.clone(),
            };
            let written = new_job_dir(&home).and_then(|dir| {
                dirs.push(dir.clone());
                runspec::write_pure_adjoint_run(&dir, &deck, &data.to_string_lossy(), &spec)
                    .map_err(|e| ApiError(StatusCode::UNPROCESSABLE_ENTITY, e.to_string()))
            });
            if let Err(e) = written {
                // None of them will run: leave no empty runs in the history.
                for dir in &dirs {
                    let _ = std::fs::remove_dir_all(dir);
                }
                return Err(e);
            }
        }
    }

    let per_type = common.tracks_per_type.unwrap_or(100);
    let mut args = vec!["mc3d-batch".to_string()];
    if common.record_tracks {
        args.push("--tracks".into());
        args.push("--max-tracks".into());
        args.push((per_type * 20).max(256).to_string());
    }
    args.extend(dirs.iter().map(|d| d.to_string_lossy().into_owned()));
    let members = dirs
        .iter()
        .map(|dir| BatchMember {
            dir: dir.clone(),
            parse: adjoint_point_parser(dir, common.record_tracks),
        })
        .collect();
    let ids = state.jobs.start_batch(
        &user.owner_key(),
        "adjoint_point",
        srtc,
        args,
        AppState::user_materials_env(&user),
        home,
        members,
    );
    for (id, dir) in ids.iter().zip(&dirs) {
        serve_adjoint_point_files(&state, id, dir, common.record_tracks.then_some(per_type));
    }
    Ok(Json(serde_json::json!({ "job_ids": ids })))
}

// ── STEP import (Phase 5 of docs/STEP_IMPORT_PLAN.md) ───────────────────────

/// Keep uploaded filenames boring: stem chars restricted, extension checked
/// (STEP or IGES — `srtc-cad import` picks the reader from the extension).
fn sanitize_step_name(name: &str) -> Result<String, ApiError> {
    let name = name.trim();
    let lower = name.to_ascii_lowercase();
    if ![".step", ".stp", ".igs", ".iges"]
        .iter()
        .any(|ext| lower.ends_with(ext))
    {
        return Err(ApiError(
            StatusCode::BAD_REQUEST,
            "expected a .step, .stp, .igs or .iges file".into(),
        ));
    }
    let ok = name
        .chars()
        .all(|c| c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-'));
    if !ok || name.starts_with('.') || name.contains("..") {
        return Err(ApiError(
            StatusCode::BAD_REQUEST,
            format!("unacceptable file name '{name}' (use letters, digits, . _ -)"),
        ));
    }
    Ok(name.to_string())
}

#[derive(Debug, Deserialize)]
struct UploadQuery {
    name: String,
}

/// Raw-body upload of a STEP file into `<work_dir>/step/uploads/`.
///
/// Streamed straight to disk: real CAD assemblies run to hundreds of MB (the
/// Scania-8x4 test file is 294 MB), and buffering the whole body as `Bytes`
/// before writing costs that much resident memory per concurrent upload.
async fn upload_step(
    user: auth::CurrentUser,
    axum::extract::Query(q): axum::extract::Query<UploadQuery>,
    body: axum::body::Body,
) -> Result<Json<serde_json::Value>, ApiError> {
    use futures_util::StreamExt;
    use tokio::io::AsyncWriteExt;

    let name = sanitize_step_name(&q.name)?;
    let dir = user.home().join("step").join("uploads");
    tokio::fs::create_dir_all(&dir).await.map_err(|e| {
        ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!("creating {}: {e}", dir.display()),
        )
    })?;
    let path = abs(&dir.join(&name))
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?;

    let file = tokio::fs::File::create(&path).await.map_err(|e| {
        ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!("creating {}: {e}", path.display()),
        )
    })?;
    let mut writer = tokio::io::BufWriter::new(file);
    let mut stream = body.into_data_stream();
    let mut bytes: u64 = 0;
    while let Some(chunk) = stream.next().await {
        let chunk = chunk
            .map_err(|e| ApiError(StatusCode::BAD_REQUEST, format!("reading upload body: {e}")))?;
        bytes += chunk.len() as u64;
        writer.write_all(&chunk).await.map_err(|e| {
            ApiError(
                StatusCode::INTERNAL_SERVER_ERROR,
                format!("writing {}: {e}", path.display()),
            )
        })?;
    }
    writer.flush().await.map_err(|e| {
        ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!("writing {}: {e}", path.display()),
        )
    })?;

    Ok(Json(serde_json::json!({
        "path": path.to_string_lossy(),
        "bytes": bytes,
    })))
}

#[derive(Debug, Deserialize)]
struct StepImportRequest {
    /// Server path of the STEP file (as returned by `/api/step/upload`).
    path: String,
    #[serde(default)]
    lin_defl_mm: Option<f64>,
    #[serde(default)]
    ang_defl_deg: Option<f64>,
    #[serde(default)]
    max_hole_perimeter_mm: Option<f64>,
    /// keep | bbox | skip
    #[serde(default)]
    degraded: Option<String>,
    #[serde(default)]
    flat: Option<bool>,
}

/// Run `srtc-cad import` as a registered job; the result is the import report
/// plus the artifact dir the GUI references in `MeshPart` shapes.
async fn start_step_import(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    Json(req): Json<StepImportRequest>,
) -> Result<Json<serde_json::Value>, ApiError> {
    let src = abs(std::path::Path::new(&req.path))
        .map_err(|e| ApiError(StatusCode::BAD_REQUEST, e.to_string()))?;
    // The browser is handed this path by `/api/step/upload` and echoes it back,
    // so it is absolute by design — but it still arrives from the client, and
    // without this check any readable file on the host could be named as the
    // import source (and its parse spilled into the import report).
    if !is_under(user.home(), &src) {
        return Err(ApiError(
            StatusCode::BAD_REQUEST,
            "path is outside the server work directory; upload the STEP file via \
             /api/step/upload and pass the path it returns"
                .into(),
        ));
    }
    if !src.exists() {
        return Err(ApiError(
            StatusCode::BAD_REQUEST,
            format!("no such STEP file: {}", src.display()),
        ));
    }
    let cad = abs(&state.srtc_cad_bin).map_err(|e| {
        ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!("srtc-cad bin: {e}"),
        )
    })?;
    if !cad.exists() {
        return Err(ApiError(
            StatusCode::SERVICE_UNAVAILABLE,
            format!(
                "srtc-cad binary not found at {} — build it with `cargo build -p srtc-cad --release` or set SRTC_CAD_BIN",
                cad.display()
            ),
        ));
    }

    let stem = src
        .file_stem()
        .map(|s| s.to_string_lossy().to_string())
        .unwrap_or_else(|| "step".into());
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_nanos())
        .unwrap_or(0);
    // Under the user's home, not the work root: `list_step_imports` reads
    // `<home>/step/imports`, so an import written to the shared root converts
    // fine and then lists as nothing (with SRTC_AUTH on, home != work_dir).
    let out_dir = abs(&user
        .home()
        .join("step")
        .join("imports")
        .join(format!("{stem}-{nanos}.geo")))
    .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?;
    std::fs::create_dir_all(&out_dir).map_err(|e| {
        ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!("creating {}: {e}", out_dir.display()),
        )
    })?;

    let mut args = vec![
        "import".to_string(),
        src.to_string_lossy().to_string(),
        "--out".to_string(),
        out_dir.to_string_lossy().to_string(),
    ];
    if let Some(v) = req.lin_defl_mm {
        args.extend(["--lin-defl-mm".into(), v.to_string()]);
    }
    if let Some(v) = req.ang_defl_deg {
        args.extend(["--ang-defl-deg".into(), v.to_string()]);
    }
    if let Some(v) = req.max_hole_perimeter_mm {
        args.extend(["--max-hole-perimeter-mm".into(), v.to_string()]);
    }
    if let Some(v) = &req.degraded {
        if !matches!(v.as_str(), "keep" | "bbox" | "skip") {
            return Err(ApiError(
                StatusCode::BAD_REQUEST,
                format!("degraded must be keep|bbox|skip, got '{v}'"),
            ));
        }
        args.extend(["--degraded".into(), v.clone()]);
    }
    if req.flat.unwrap_or(false) {
        args.push("--flat".into());
    }

    let report_dir = out_dir.clone();
    let parse: ResultParser = Box::new(move || {
        let report = std::fs::read_to_string(report_dir.join("import_report.json"))?;
        let mut value: serde_json::Value = serde_json::from_str(&report)?;
        if let Some(obj) = value.as_object_mut() {
            obj.insert(
                "geo_dir".into(),
                serde_json::Value::String(report_dir.to_string_lossy().to_string()),
            );
        }
        Ok(value)
    });
    let cwd = std::env::current_dir()
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?;
    let id = state
        .jobs
        .start(&user.owner_key(), "step_import", cad, args, cwd, parse);
    Ok(Json(serde_json::json!({
        "job_id": id,
        "geo_dir": out_dir.to_string_lossy(),
    })))
}

/// Completed imports on disk (survives server restarts): per artifact dir, the
/// report summary the GUI needs to offer parts for placement.
async fn list_step_imports(user: auth::CurrentUser) -> Result<Json<serde_json::Value>, ApiError> {
    let dir = user.home().join("step").join("imports");
    let mut imports = Vec::new();
    if let Ok(entries) = std::fs::read_dir(&dir) {
        for entry in entries.flatten() {
            let report_path = entry.path().join("import_report.json");
            let Ok(text) = std::fs::read_to_string(&report_path) else {
                continue;
            };
            let Ok(report) = serde_json::from_str::<serde_json::Value>(&text) else {
                continue;
            };
            let geo_dir = abs(&entry.path())
                .map(|p| p.to_string_lossy().to_string())
                .unwrap_or_else(|_| entry.path().to_string_lossy().to_string());
            let parts: Vec<serde_json::Value> = report["parts"]
                .as_array()
                .map(|ps| {
                    ps.iter()
                        .map(|p| {
                            serde_json::json!({
                                "id": p["id"],
                                "name": p["name"],
                                "outcome": p["outcome"],
                                "triangles": p["mesh"]["triangles"],
                                "watertight": p["mesh"]["watertight"],
                                "volume_cm3": p["mesh"]["volume_cm3"],
                                "warnings": p["warnings"],
                            })
                        })
                        .collect()
                })
                .unwrap_or_default();
            // Occurrence list (path + prototype + assembly chain) so the GUI can
            // place a whole assembly with one click AND rebuild its sub-assembly
            // levels as real, movable groups. `chain` is empty for artifacts
            // imported before it was recorded; the GUI falls back to a flat
            // placement driven by `instance=` in that case.
            let instance_list: Vec<serde_json::Value> = report["assembly"]["instances"]
                .as_array()
                .map(|insts| {
                    insts
                        .iter()
                        .map(|i| {
                            serde_json::json!({
                                "path": i["path"],
                                "prototype": i["prototype"],
                                "chain": i["chain"],
                            })
                        })
                        .collect()
                })
                .unwrap_or_default();
            imports.push(serde_json::json!({
                "geo_dir": geo_dir,
                "source_file": report["source_file"],
                "created_unix": report["created_unix"],
                "totals": report["totals"],
                "parts": parts,
                "instances": instance_list.len(),
                "instance_list": instance_list,
            }));
        }
    }
    imports.sort_by_key(|v| std::cmp::Reverse(v["created_unix"].as_u64().unwrap_or(0)));
    Ok(Json(serde_json::json!({ "imports": imports })))
}

/// 422 with [`shapes::validate`]'s reason: called by every handler that builds
/// geometry from request shapes, before anything is read, written or started.
fn check_shapes(shapes: &[shapes::UserShape]) -> Result<(), ApiError> {
    shapes::validate(shapes, false).map_err(|e| ApiError(StatusCode::UNPROCESSABLE_ENTITY, e))
}

/// A run needs shapes it can write a deck for, and something to transport
/// through. With no deck and no shapes the
/// engines either reported the free-space dose as an ordinary result or failed
/// on a message about a deck's void region.
fn check_runnable_scene(
    base_text: Option<&str>,
    shapes: &[shapes::UserShape],
) -> Result<(), ApiError> {
    shapes::validate(shapes, true).map_err(|e| ApiError(StatusCode::UNPROCESSABLE_ENTITY, e))?;
    if shapes.is_empty() && base_text.is_none_or(|t| t.trim().is_empty()) {
        return Err(ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            "the scene is empty: add a shape (Insert → Shape) or load a deck before running".into(),
        ));
    }
    Ok(())
}

/// `code` of the refusal the client answers with its build dialog.
const NOT_BUILT: &str = "materials_not_built";

/// What `srtc data coverage` says about `materials` (names, slugs or ids).
async fn material_coverage(
    state: &AppState,
    user: &auth::CurrentUser,
    materials: &[String],
    pointwise_only: bool,
) -> Result<serde_json::Value, ApiError> {
    let internal = |e: String| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e);
    let srtc = abs(&state.srtc_bin).map_err(|e| internal(format!("srtc bin: {e}")))?;
    let mut cmd = std::process::Command::new(&srtc);
    cmd.args(["data", "coverage", "--materials", &materials.join(",")])
        .arg("--data-dir")
        .arg(&state.data_dir);
    if pointwise_only {
        cmd.arg("--pointwise-only");
    }
    cmd.envs(AppState::user_materials_env(user));
    let out =
        run_helper_with_timeout(cmd, "data coverage", std::time::Duration::from_secs(60)).await?;
    if !out.status.success() {
        return Err(ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            format!(
                "the materials of this run could not be checked: {}",
                String::from_utf8_lossy(&out.stderr).trim()
            ),
        ));
    }
    serde_json::from_slice(&out.stdout)
        .map_err(|e| internal(format!("data coverage returned unparseable JSON: {e}")))
}

/// The materials a scene is made of, each with the parts made of it: the base
/// deck's cells and the shapes added to it. Void is left out.
fn scene_materials(
    base_text: Option<&str>,
    shapes: &[shapes::UserShape],
) -> std::collections::BTreeMap<usize, Vec<String>> {
    let mut found: std::collections::BTreeMap<usize, Vec<String>> = Default::default();
    // A deck that does not parse is refused, with the reason, by what builds
    // the run from it.
    if let Some(geometry) = base_text.and_then(|t| geometry::parse_geometry(t).ok()) {
        for region in geometry.regions.iter().filter(|r| r.material_id != 0) {
            let parts = found.entry(region.material_id).or_default();
            parts.push(region.name.replace('_', " "));
        }
    }
    for (i, shape) in shapes.iter().enumerate() {
        if shape.material_id() != 0 {
            let name = shape.name().map(str::to_string);
            let parts = found.entry(shape.material_id()).or_default();
            parts.push(name.unwrap_or_else(|| format!("shape {}", i + 1)));
        }
    }
    found
}

/// Refuse a run on a material the physics library has not been built for: 409
/// with what is missing, which parts use it, and whether it can be built here.
/// The client offers the build and sends the run again; `srtc` would refuse it
/// too, but only as a failed job.
///
/// `scene` is transported through; `scored` holds materials that only score a
/// dose, which take the pointwise layer alone. `pointwise_only` is for the ray
/// trace and the 1D curve, which read no other.
async fn require_built_materials(
    state: &AppState,
    user: &auth::CurrentUser,
    scene: &std::collections::BTreeMap<usize, Vec<String>>,
    scored: &[&str],
    pointwise_only: bool,
) -> Result<(), ApiError> {
    let mut missing: Vec<serde_json::Value> = Vec::new();
    let mut can_build = serde_json::Value::Null;
    let mut reason = serde_json::Value::Null;
    let transported: Vec<String> = scene.keys().map(usize::to_string).collect();
    let scoring: Vec<String> = scored
        .iter()
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(str::to_string)
        .collect();
    for (materials, only) in [(&transported, pointwise_only), (&scoring, true)] {
        if materials.is_empty() {
            continue;
        }
        let answer = material_coverage(state, user, materials, only).await?;
        can_build = answer["can_build"].clone();
        reason = answer["cannot_build_reason"].clone();
        for m in answer["missing"].as_array().into_iter().flatten() {
            if missing.iter().any(|seen| seen["id"] == m["id"]) {
                continue;
            }
            let mut m = m.clone();
            let id = m["id"].as_u64().unwrap_or(0) as usize;
            m["used_by"] = match scene.get(&id) {
                Some(parts) => serde_json::json!(parts),
                None => serde_json::json!(["detector"]),
            };
            missing.push(m);
        }
    }
    if missing.is_empty() {
        return Ok(());
    }
    if can_build == true && !data_dir_writable(&state.data_dir) {
        can_build = serde_json::json!(false);
        reason = serde_json::json!(format!(
            "the physics library ({}) is read-only on this server",
            state.data_dir.display()
        ));
    }
    let text = |key: &str| -> Vec<String> {
        missing
            .iter()
            .filter_map(|m| m[key].as_str().map(str::to_string))
            .collect()
    };
    let error = format!(
        "no physics data has been built for: {}. Build it before running",
        text("name").join(", ")
    );
    let command = format!(
        "srtc data build-material --materials {}",
        text("slug").join(",")
    );
    Err(ApiError(
        StatusCode::CONFLICT,
        serde_json::json!({
            "code": NOT_BUILT,
            "error": error,
            "missing": missing,
            "can_build": can_build,
            "cannot_build_reason": reason,
            "command": command,
        })
        .to_string(),
    ))
}

/// A run refused while its inputs were being written: 422 with the reason, and
/// the job folder removed. The folder is created first because the inputs are
/// written into it, and one left behind is listed in run history as an empty run.
fn refuse_job(dir: &std::path::Path, e: anyhow::Error) -> ApiError {
    let _ = std::fs::remove_dir_all(dir);
    ApiError(StatusCode::UNPROCESSABLE_ENTITY, e.to_string())
}

/// Directories a base deck named by `path` may be read from, besides the
/// user's own home: the examples and test geometries shipped with the server.
/// Relative to the server's working directory, which is the repository root
/// for a native run and `/app` in the container image.
const SHIPPED_DECK_DIRS: [&str; 2] = ["examples", "test_geometry"];

/// Resolve a deck `path` from a request to a file the caller may read.
///
/// A deck path used to go straight to `read_to_string`, so a request could name
/// any file the server process can read and get its text back in the response
/// (`/api/geometry/save` echoes it as `deck_text`). It is now confined, with
/// symlinks followed, to the user's home (where uploads and saved decks live)
/// and the shipped example directories. A relative path is tried under the
/// home first, then under the server's working directory; an absolute path is
/// accepted when it lies inside one of those roots, because the server itself
/// hands such paths back (`written_path`, STEP imports).
fn resolve_deck_path(user: &auth::CurrentUser, requested: &str) -> Result<PathBuf, ApiError> {
    let requested = requested.trim();
    let refuse = || {
        ApiError(
            StatusCode::BAD_REQUEST,
            format!(
                "deck path '{requested}' is not under your work directory or the shipped \
                 examples; upload the deck, or give a path such as examples/step/as1_scene.mcnp"
            ),
        )
    };
    if requested.is_empty() {
        return Err(ApiError(
            StatusCode::BAD_REQUEST,
            "deck path is empty".into(),
        ));
    }
    let cwd = std::env::current_dir()
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?;
    let shipped: Vec<PathBuf> = SHIPPED_DECK_DIRS.iter().map(|d| cwd.join(d)).collect();
    let allowed = |p: &std::path::Path| {
        is_under(user.home(), p)
            || shipped
                .iter()
                .any(|root| root.is_dir() && is_under(root, p))
    };
    let rel = std::path::Path::new(requested);
    let candidates: Vec<PathBuf> = if rel.is_absolute() {
        vec![rel.to_path_buf()]
    } else {
        let home = abs(user.home())
            .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?;
        vec![home.join(rel), cwd.join(rel)]
    };
    let ok: Vec<&PathBuf> = candidates.iter().filter(|p| allowed(p)).collect();
    // Prefer a candidate that exists, so `examples/x.mcnp` finds the shipped
    // file when the user's home has none of that name.
    ok.iter()
        .find(|p| p.is_file())
        .or(ok.first())
        .map(|p| (*p).clone())
        .ok_or_else(refuse)
}

/// The base deck of a request: its inline `deck_text`, else the file at `path`,
/// else none (a scene built from GUI shapes alone). Also returns the directory
/// MESH cards in the deck resolve against, when `path` names a readable place.
fn read_base_deck(
    user: &auth::CurrentUser,
    deck_text: Option<String>,
    path: Option<String>,
) -> Result<(Option<String>, Option<PathBuf>), ApiError> {
    let path = path.filter(|p| !p.trim().is_empty());
    match (deck_text, path) {
        // The text came with the request; `path` only says where its MESH
        // files live. A path the caller may not read gives no such directory.
        (Some(text), path) => {
            let dir = path
                .and_then(|p| resolve_deck_path(user, &p).ok())
                .and_then(|p| p.parent().map(|d| d.to_path_buf()));
            Ok((Some(text), dir))
        }
        (None, Some(p)) => {
            let file = resolve_deck_path(user, &p)?;
            let text = std::fs::read_to_string(&file).map_err(|e| {
                let (code, why) = match e.kind() {
                    std::io::ErrorKind::NotFound => (StatusCode::NOT_FOUND, "no such file".into()),
                    _ => (StatusCode::BAD_REQUEST, e.to_string()),
                };
                ApiError(code, format!("reading deck '{}': {why}", p.trim()))
            })?;
            Ok((Some(text), file.parent().map(|d| d.to_path_buf())))
        }
        (None, None) => Ok((None, None)),
    }
}

/// ---------------------------------------------------------------- run history
///
/// Disk-backed, because the job registry is capped and cleared on restart while the
/// run folders survive — see results.rs. Every handler takes a run **id**, never a
/// path, so a request cannot reach `step/`, `niel_cache/` or the user material CSVs
/// that share the work dir.
fn results_err(e: String) -> ApiError {
    let code = if e.starts_with("no such") {
        StatusCode::NOT_FOUND
    } else {
        StatusCode::BAD_REQUEST
    };
    ApiError(code, e)
}

async fn list_results(user: auth::CurrentUser) -> Result<Json<serde_json::Value>, ApiError> {
    // Hundreds of folders: stat-only, and off the async workers.
    let work = user.home().to_path_buf();
    let runs = tokio::task::spawn_blocking(move || results::scan_runs(&work))
        .await
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?;
    let bytes: u64 = runs.iter().map(|r| r.bytes).sum();
    Ok(Json(
        serde_json::json!({ "runs": runs, "total_bytes": bytes }),
    ))
}

async fn get_result(
    user: auth::CurrentUser,
    AxPath(id): AxPath<String>,
) -> Result<Json<results::RunDetail>, ApiError> {
    let work = user.home().to_path_buf();
    let detail = tokio::task::spawn_blocking(move || results::detail(&work, &id))
        .await
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?
        .map_err(results_err)?;
    Ok(Json(detail))
}

/// Record what a job is a run of, in its folder (see `results::BASIS_FILE`).
///
/// A separate call rather than a field on every job request: the record is the
/// same shape for every run kind, and the folder is known only to the registry.
/// It is written as the client sent it and never read by the engine.
async fn put_job_basis(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    AxPath(id): AxPath<String>,
    Json(basis): Json<serde_json::Value>,
) -> Result<Json<serde_json::Value>, ApiError> {
    let dir = state
        .jobs
        .dir(&id, &user.owner_key())
        .ok_or(ApiError(StatusCode::NOT_FOUND, format!("no job {id}")))?;
    if !basis.is_object() {
        return Err(ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            "a run basis is a JSON object".into(),
        ));
    }
    let text = serde_json::to_string_pretty(&basis)
        .map_err(|e| ApiError(StatusCode::UNPROCESSABLE_ENTITY, e.to_string()))?;
    if text.len() > results::BASIS_MAX_BYTES {
        return Err(ApiError(
            StatusCode::PAYLOAD_TOO_LARGE,
            format!(
                "run basis is {} bytes; the limit is {}",
                text.len(),
                results::BASIS_MAX_BYTES
            ),
        ));
    }
    let path = dir.join(results::BASIS_FILE);
    std::fs::write(&path, text).map_err(|e| {
        ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!("writing {}: {e}", path.display()),
        )
    })?;
    Ok(Json(serde_json::json!({ "recorded": true })))
}

/// A past run's result, rebuilt from its folder in the shape the live job
/// returned — so the run history opens the same tables and plots a run does when
/// it finishes, rather than only listing files.
///
/// `result` is null for a kind with nothing to rebuild (a dose-depth run's output
/// is a curve file outside its folder) or a run that never wrote its output.
async fn get_result_parsed(
    user: auth::CurrentUser,
    AxPath(id): AxPath<String>,
) -> Result<Json<serde_json::Value>, ApiError> {
    let work = user.home().to_path_buf();
    let out = tokio::task::spawn_blocking(move || -> Result<serde_json::Value, String> {
        let kind = results::kind_of(&work, &id)?;
        let result = match kind {
            "raytrace" => match results::find_file(&work, &id, "out.csv")? {
                Some(csv) => {
                    let mut row = parse_csv_row(&csv).map_err(|e| e.to_string())?;
                    if let Some(sp) = results::find_file(&work, &id, "out.spectra.csv")? {
                        if let (Ok(spectra), Some(obj)) =
                            (parse_raytrace_spectra(&sp), row.as_object_mut())
                        {
                            obj.insert("spectra".into(), spectra);
                        }
                    }
                    row
                }
                None => serde_json::Value::Null,
            },
            "adjoint_mc" | "forward_3d" | "geant4_adjoint" => {
                match results::find_file(&work, &id, "tally.json")? {
                    Some(tally) => {
                        let text = std::fs::read_to_string(&tally)
                            .map_err(|e| format!("reading {}: {e}", tally.display()))?;
                        let mut v: serde_json::Value = serde_json::from_str(&text)
                            .map_err(|e| format!("parsing {}: {e}", tally.display()))?;
                        strip_detector_spectra(&mut v);
                        v
                    }
                    None => serde_json::Value::Null,
                }
            }
            _ => serde_json::Value::Null,
        };
        Ok(serde_json::json!({ "kind": kind, "result": result }))
    })
    .await
    .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?
    .map_err(results_err)?;
    Ok(Json(out))
}

/// One detector's spectrum from a past run's `tally.json`: the run-history twin
/// of `get_job_spectrum`, which only reaches jobs still in the registry.
async fn get_result_spectrum(
    user: auth::CurrentUser,
    AxPath(id): AxPath<String>,
    axum::extract::Query(q): axum::extract::Query<SpectrumQuery>,
) -> Result<Json<serde_json::Value>, ApiError> {
    let work = user.home().to_path_buf();
    let out = tokio::task::spawn_blocking(move || -> Result<serde_json::Value, String> {
        let tally = results::find_file(&work, &id, "tally.json")?
            .ok_or_else(|| format!("no such file: run '{id}' has no tally.json"))?;
        let text = std::fs::read_to_string(&tally)
            .map_err(|e| format!("reading {}: {e}", tally.display()))?;
        let v: serde_json::Value =
            serde_json::from_str(&text).map_err(|e| format!("parsing {}: {e}", tally.display()))?;
        let det = v
            .get("detectors")
            .and_then(|d| d.as_array())
            .and_then(|dets| {
                dets.iter().find(|d| {
                    d.get("detector_id").and_then(|x| x.as_u64()) == Some(q.detector as u64)
                })
            })
            .ok_or_else(|| format!("no such detector {} in run '{id}'", q.detector))?;
        Ok(serde_json::json!({
            "detector_id": q.detector,
            "flux": det.get("flux").cloned().unwrap_or(serde_json::json!([])),
            "flux_unc": det.get("flux_unc").cloned().unwrap_or(serde_json::json!(null)),
            "let_spectrum": det.get("let_spectrum").cloned().unwrap_or(serde_json::json!(null)),
        }))
    })
    .await
    .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?
    .map_err(results_err)?;
    Ok(Json(out))
}

#[derive(Deserialize)]
struct ResultFileQuery {
    path: String,
    /// Cap the bytes returned. The UI previews with a cap and omits it to download,
    /// so a 40 MB tracks.json is never inlined into the page by accident.
    max_bytes: Option<u64>,
}

async fn get_result_file(
    user: auth::CurrentUser,
    AxPath(id): AxPath<String>,
    axum::extract::Query(q): axum::extract::Query<ResultFileQuery>,
) -> Result<impl IntoResponse, ApiError> {
    let work = user.home().to_path_buf();
    let (bytes, truncated, total, name) = tokio::task::spawn_blocking(move || {
        let path = results::file_path(&work, &id, &q.path)?;
        let total = std::fs::metadata(&path).map(|m| m.len()).unwrap_or(0);
        let cap = q.max_bytes.unwrap_or(u64::MAX);
        let data = std::fs::read(&path).map_err(|e| format!("reading {}: {e}", path.display()))?;
        let truncated = (data.len() as u64) > cap;
        let data = if truncated {
            data[..cap as usize].to_vec()
        } else {
            data
        };
        let name = path
            .file_name()
            .unwrap_or_default()
            .to_string_lossy()
            .into_owned();
        Ok::<_, String>((data, truncated, total, name))
    })
    .await
    .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?
    .map_err(results_err)?;

    let ctype = if name.ends_with(".json") {
        "application/json"
    } else if name.ends_with(".csv") {
        "text/csv; charset=utf-8"
    } else if name.ends_with(".h5") || name.ends_with(".root") {
        "application/octet-stream"
    } else {
        "text/plain; charset=utf-8"
    };
    Ok((
        StatusCode::OK,
        [
            (axum::http::header::CONTENT_TYPE, ctype.to_string()),
            ("x-srtc-total-bytes".parse().unwrap(), total.to_string()),
            ("x-srtc-truncated".parse().unwrap(), truncated.to_string()),
        ],
        bytes,
    ))
}

async fn delete_result(
    user: auth::CurrentUser,
    AxPath(id): AxPath<String>,
) -> Result<Json<serde_json::Value>, ApiError> {
    let work = user.home().to_path_buf();
    let bytes = tokio::task::spawn_blocking(move || results::delete_run(&work, &id))
        .await
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?
        .map_err(results_err)?;
    Ok(Json(serde_json::json!({ "removed_bytes": bytes })))
}

async fn prune_results(
    user: auth::CurrentUser,
    Json(req): Json<results::PruneRequest>,
) -> Result<Json<results::PruneResponse>, ApiError> {
    // Refuse a prune that names no criterion: an empty body must not be able to mean
    // "everything".
    if req.ids.is_none() && req.older_than_days.is_none() && req.keep_latest_per_kind.is_none() {
        return Err(ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            "prune needs at least one of ids, older_than_days, keep_latest_per_kind".into(),
        ));
    }
    let work = user.home().to_path_buf();
    let now = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0);
    let res = tokio::task::spawn_blocking(move || results::prune(&work, &req, now))
        .await
        .map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?;
    Ok(Json(res))
}

fn new_job_dir(work_dir: &std::path::Path) -> Result<PathBuf, ApiError> {
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_nanos())
        .unwrap_or(0);
    let dir = work_dir.join(format!("job-{nanos}"));
    std::fs::create_dir_all(&dir).map_err(|e| {
        ApiError(
            StatusCode::INTERNAL_SERVER_ERROR,
            format!("creating {}: {e}", dir.display()),
        )
    })?;
    Ok(dir)
}

/// Absolute path (so subprocess `current_dir` doesn't break relative paths).
fn abs(p: &std::path::Path) -> std::io::Result<PathBuf> {
    if p.is_absolute() {
        Ok(p.to_path_buf())
    } else {
        Ok(std::env::current_dir()?.join(p))
    }
}

/// Resolve a client-supplied path *strictly underneath* `root`.
///
/// Client paths name a location inside the server's work area, never a location
/// on the machine running the server: a browser has no business picking absolute
/// host paths, and honouring them means a containerised backend writes onto a
/// bind-mounted host tree (see `docker-compose.yml`). Absolute paths, `..`
/// components, and Windows-style paths are rejected outright; symlinks that
/// point back out of `root` are caught by canonicalising the deepest existing
/// ancestor of the target.
fn resolve_under(root: &std::path::Path, requested: &str) -> Result<PathBuf, ApiError> {
    let requested = requested.trim();
    let reject = |why: &str| {
        Err(ApiError(
            StatusCode::BAD_REQUEST,
            format!("path '{requested}' {why}; give a path relative to the server work directory"),
        ))
    };
    if requested.is_empty() {
        return reject("is empty");
    }
    if requested.contains('\\') || requested.chars().nth(1) == Some(':') {
        return reject("looks like a Windows path");
    }
    let rel = std::path::Path::new(requested);
    if rel.is_absolute() {
        return reject("is absolute");
    }
    let mut out =
        abs(root).map_err(|e| ApiError(StatusCode::INTERNAL_SERVER_ERROR, e.to_string()))?;
    for comp in rel.components() {
        match comp {
            std::path::Component::Normal(part) => out.push(part),
            std::path::Component::CurDir => {}
            _ => return reject("escapes the work directory"),
        }
    }

    if !is_under(root, &out) {
        return reject("escapes the work directory");
    }
    Ok(out)
}

/// `resolve_under` for integration tests.
///
/// The containment rule is the whole of per-user isolation — every path a
/// request names goes through it with the caller's home as the root — so it is
/// worth pinning from outside the crate as well as in.
pub fn resolve_under_for_test(
    root: &std::path::Path,
    requested: &str,
) -> std::result::Result<PathBuf, ApiError> {
    resolve_under(root, requested)
}

/// Is `path` really inside `root`, following symlinks?
///
/// Canonicalises the deepest ancestor of `path` that exists — the target itself
/// often does not yet — and checks it against the canonical `root`. Splitting
/// this out of [`resolve_under`] lets callers that legitimately hold an absolute
/// path (a STEP upload location the server itself handed the browser) apply the
/// same containment rule without going through relative-path assembly.
///
/// Fails closed: if `root` cannot be resolved, nothing is considered under it.
fn is_under(root: &std::path::Path, path: &std::path::Path) -> bool {
    let Ok(root_real) = abs(root).and_then(|r| {
        std::fs::create_dir_all(&r)?;
        r.canonicalize()
    }) else {
        return false;
    };
    let Ok(path_abs) = abs(path) else {
        return false;
    };
    let mut probe = path_abs.as_path();
    loop {
        match probe.canonicalize() {
            Ok(real) => return real.starts_with(&root_real),
            Err(_) => match probe.parent() {
                Some(parent) => probe = parent,
                None => return false,
            },
        }
    }
}

/// Cap on points kept per track (see `decimate_points`).
const MAX_TRACK_POINTS: usize = 300;

/// Uniformly subsample `points` down to at most `max` entries, always keeping
/// the first and last (source and death/escape) — preserves the track's
/// overall shape for visualization without carrying every scattering step.
fn decimate_points(points: Vec<serde_json::Value>, max: usize) -> Vec<serde_json::Value> {
    if points.len() <= max || max < 2 {
        return points;
    }
    let stride = (points.len() - 1) as f64 / (max - 1) as f64;
    (0..max)
        .map(|i| {
            let idx = ((i as f64) * stride).round() as usize;
            points[idx.min(points.len() - 1)].clone()
        })
        .collect()
}

#[cfg(test)]
mod parse_tracks_tests {
    use super::*;

    fn dump(tracks: Vec<serde_json::Value>) -> tempfile::NamedTempFile {
        let f = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(
            f.path(),
            serde_json::json!({ "tracks": tracks }).to_string(),
        )
        .unwrap();
        f
    }

    fn track(detector: Option<u64>, ptype: &str, reached: bool) -> serde_json::Value {
        serde_json::json!({
            "particle_type": ptype,
            "adjoint_detector_id": detector,
            "reached_source": reached,
            "track_points": [{ "pos": [0.0, 0.0, 0.0] }, { "pos": [1.0, 0.0, 0.0] }],
        })
    }

    /// The per-species cap applies per detector: a run that births at two
    /// detectors keeps tracks of both, even when the first fills its quota.
    #[test]
    fn adjoint_cap_is_per_detector_and_tracks_carry_it() {
        let mut ts: Vec<_> = (0..10).map(|_| track(Some(0), "proton", true)).collect();
        ts.extend((0..10).map(|_| track(Some(3), "proton", true)));
        let f = dump(ts);
        let out = parse_tracks(f.path(), 4, true);
        let arr = out.as_array().unwrap();
        let of = |d: u64| arr.iter().filter(|t| t["detector_id"] == d).count();
        assert_eq!((of(0), of(3)), (4, 4), "{out}");
        assert!(arr.iter().all(|t| t["mode"] == "adjoint"));
    }

    /// Forward tracks belong to no detector.
    #[test]
    fn forward_tracks_have_no_detector() {
        let f = dump(vec![track(None, "proton", false)]);
        let out = parse_tracks(f.path(), 4, false);
        let t = &out.as_array().unwrap()[0];
        assert!(t["detector_id"].is_null());
        assert_eq!(t["mode"], "forward");
    }
}

#[cfg(test)]
mod decimate_tests {
    use super::*;

    #[test]
    fn short_tracks_pass_through_unchanged() {
        let pts: Vec<serde_json::Value> = (0..5).map(|i| serde_json::json!(i)).collect();
        assert_eq!(decimate_points(pts.clone(), 300), pts);
    }

    #[test]
    fn long_tracks_are_capped_and_keep_endpoints_in_order() {
        let pts: Vec<serde_json::Value> = (0..50_000).map(|i| serde_json::json!(i)).collect();
        let out = decimate_points(pts, 300);
        assert_eq!(out.len(), 300);
        assert_eq!(out.first().unwrap(), &serde_json::json!(0));
        assert_eq!(out.last().unwrap(), &serde_json::json!(49_999));
        let vals: Vec<i64> = out.iter().map(|v| v.as_i64().unwrap()).collect();
        assert!(
            vals.windows(2).all(|w| w[0] <= w[1]),
            "must stay in original order"
        );
    }
}

/// Hard backstop on tracks returned for a forward run, whose dump is already
/// bounded by `--trace-histories` / `--max-tracks` on the engine side. Sized to
/// the browser's own `MAX_RETAINED_TRACKS` (2000) with headroom.
const MAX_FORWARD_TRACKS_RETURNED: usize = 4000;

/// Parse mc3d `tracks.json` into polylines grouped by particle type.
///
/// **Adjoint** runs keep at most `per_type` tracks of each species PER DETECTOR:
/// adjoint pseudo-particles are born across all four coupled blocks in group
/// order, so a flat cap would return electrons only, and a run that births at
/// several detectors would let the first one take the whole budget and leave
/// nothing to show when the viewer switches to another. Each adjoint track
/// carries `detector_id` (the engine's `adjoint_detector_id`) so the viewer can
/// draw one detector's tracks at a time.
///
/// **Forward** runs return the dump whole (up to [`MAX_FORWARD_TRACKS_RETURNED`]).
/// The engine already recorded exactly the first N primary histories and their
/// full cascades; re-truncating per species here would cut secondaries away from
/// the primaries that made them and make the legend counts read as a quota
/// (`500 / 500 / …`) rather than as physics.
fn parse_tracks(path: &std::path::Path, per_type: usize, adjoint: bool) -> serde_json::Value {
    use std::collections::HashMap;
    let Ok(text) = std::fs::read_to_string(path) else {
        return serde_json::json!([]);
    };
    let Ok(root) = serde_json::from_str::<serde_json::Value>(&text) else {
        return serde_json::json!([]);
    };
    let empty = vec![];
    let tracks = root
        .get("tracks")
        .and_then(|t| t.as_array())
        .unwrap_or(&empty);
    // Keep up to `per_type` of each species in BOTH buckets (reached-source / not), so the
    // viewer's "escaping only" filter always has content and the escaping paths aren't
    // starved by the many absorbed ones. Escaping tracks are collected first.
    let per_type = if adjoint {
        per_type
    } else {
        MAX_FORWARD_TRACKS_RETURNED
    };
    let mut esc_counts: HashMap<(Option<u64>, String), usize> = HashMap::new();
    let mut non_counts: HashMap<(Option<u64>, String), usize> = HashMap::new();
    let mut out = Vec::new();
    for want_escaping in [true, false] {
        for tr in tracks {
            if out.len() >= MAX_FORWARD_TRACKS_RETURNED * 4 {
                break;
            }
            let reached = tr
                .get("reached_source")
                .and_then(|b| b.as_bool())
                .unwrap_or(false);
            if reached != want_escaping {
                continue;
            }
            let ptype = tr
                .get("particle_type")
                .and_then(|p| p.as_str())
                .unwrap_or("other")
                .to_string();
            let detector = tr.get("adjoint_detector_id").and_then(|v| v.as_u64());
            let counts = if reached {
                &mut esc_counts
            } else {
                &mut non_counts
            };
            let n = counts.entry((detector, ptype.clone())).or_insert(0);
            if *n >= per_type {
                continue;
            }
            let points: Vec<serde_json::Value> = tr
                .get("track_points")
                .and_then(|p| p.as_array())
                .map(|pts| pts.iter().filter_map(|tp| tp.get("pos").cloned()).collect())
                .unwrap_or_default();
            if points.len() < 2 {
                continue;
            }
            // The track-COUNT cap above (`per_type`) doesn't bound how many
            // scattering steps a single track carries — an adjoint electron in
            // complex geometry can rack up tens of thousands of them, each
            // already duplicated client-side into a line-segment vertex pair
            // (TracksView). Uniformly thin anything long; the path shape a
            // debug visualization needs survives fine at this resolution.
            let points = decimate_points(points, MAX_TRACK_POINTS);
            *n += 1;
            out.push(serde_json::json!({
                "particle_type": ptype,
                "points": points,
                // Forward runs always record `false` here — see TrackDump::adjoint.
                "reached_source": if adjoint { serde_json::json!(reached) } else { serde_json::Value::Null },
                // Which leg produced this track. A pure-adjoint or pure-forward
                // run is all one kind and the client could infer it from the run
                // type, but a surface-coupled run carries BOTH in one dump —
                // reverse transport out to the environment, then forward back
                // in — and without this they are indistinguishable.
                "mode": if detector.is_some() {
                    "adjoint"
                } else {
                    "forward"
                },
                // The detector this adjoint history was born at; absent on
                // forward tracks, which belong to no detector.
                "detector_id": detector,
            }));
        }
    }
    serde_json::json!(out)
}

/// Parse a 2-row CSV (header + values) into a JSON object.
fn parse_csv_row(path: &std::path::Path) -> anyhow::Result<serde_json::Value> {
    let text =
        std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap_or("").split(',').collect();
    let values: Vec<&str> = lines.next().unwrap_or("").split(',').collect();
    let mut obj = serde_json::Map::new();
    for (k, v) in header.iter().zip(values.iter()) {
        let key = k.trim().to_string();
        let val = v.trim();
        let json_val = val
            .parse::<f64>()
            .map(|f| serde_json::json!(f))
            .unwrap_or_else(|_| serde_json::json!(val));
        obj.insert(key, json_val);
    }
    Ok(serde_json::Value::Object(obj))
}

/// Parse the raytrace companion spectra CSV (`particle,bin_low_MeV,bin_high_MeV,
/// fluence`) into `[{particle, bin_low, bin_high, fluence}]` grouped by particle.
fn parse_raytrace_spectra(path: &std::path::Path) -> anyhow::Result<serde_json::Value> {
    let text = std::fs::read_to_string(path)?;
    // Preserve first-seen particle order.
    let mut order: Vec<String> = Vec::new();
    let mut by: std::collections::HashMap<String, (Vec<f64>, Vec<f64>, Vec<f64>)> =
        std::collections::HashMap::new();
    for line in text.lines().skip(1) {
        let p: Vec<&str> = line.split(',').collect();
        if p.len() < 4 {
            continue;
        }
        let (Ok(lo), Ok(hi), Ok(fl)) = (
            p[1].trim().parse::<f64>(),
            p[2].trim().parse::<f64>(),
            p[3].trim().parse::<f64>(),
        ) else {
            continue;
        };
        let particle = p[0].trim().to_string();
        let entry = by.entry(particle.clone()).or_insert_with(|| {
            order.push(particle.clone());
            (Vec::new(), Vec::new(), Vec::new())
        });
        entry.0.push(lo);
        entry.1.push(hi);
        entry.2.push(fl);
    }
    let arr: Vec<serde_json::Value> = order
        .iter()
        .map(|particle| {
            let (lo, hi, fl) = &by[particle];
            serde_json::json!({
                "particle": particle,
                "bin_low_MeV": lo,
                "bin_high_MeV": hi,
                "fluence": fl,
            })
        })
        .collect();
    Ok(serde_json::json!(arr))
}

async fn shutdown_signal() {
    let _ = tokio::signal::ctrl_c().await;
    tracing::info!("shutting down");
}

#[cfg(test)]
mod data_stamp_tests {
    use super::*;

    /// Writes a stamp file the way `provenance::write_data_stamp` does.
    fn stamp(dir: &std::path::Path, version: &str) {
        std::fs::write(
            dir.join("data_version.toml"),
            format!(
                "xs_source_version = \"{version}\"\nsrtc_commit = \"test\"\nwritten_unix = 1\n"
            ),
        )
        .unwrap();
    }

    #[test]
    fn matching_stamp_is_current() {
        let Some(expected) = expected_xs_version() else {
            return; // built without the source tree; nothing to compare against
        };
        let dir = tempfile::tempdir().unwrap();
        stamp(dir.path(), expected);
        assert_eq!(
            data_state(dir.path()),
            DataState::Current {
                version: expected.to_string()
            }
        );
    }

    #[test]
    fn different_stamp_is_stale() {
        let Some(expected) = expected_xs_version() else {
            return;
        };
        let dir = tempfile::tempdir().unwrap();
        stamp(dir.path(), "0000000000000000");
        assert_eq!(
            data_state(dir.path()),
            DataState::Stale {
                found: "0000000000000000".to_string(),
                expected: expected.to_string(),
            }
        );
    }

    /// Libraries built before stamping existed must keep working — treating "no
    /// stamp" as "wrong stamp" would refuse every physics run on every install that
    /// has not rebuilt its data.
    #[test]
    fn missing_stamp_is_unstamped_not_stale() {
        if expected_xs_version().is_none() {
            return;
        }
        let dir = tempfile::tempdir().unwrap();
        assert_eq!(data_state(dir.path()), DataState::Unstamped);
    }

    #[test]
    fn unparseable_stamp_is_unstamped() {
        if expected_xs_version().is_none() {
            return;
        }
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(dir.path().join("data_version.toml"), "not = = toml").unwrap();
        assert_eq!(data_state(dir.path()), DataState::Unstamped);
    }

    /// The refusal must name the layer that is actually behind and the command
    /// that rebuilds THAT layer.
    ///
    /// It used to say `srtc data build-multigroup` regardless — the wrong half for
    /// a 1D forward run, which reads `hadronic.h5` / `em_*.h5` from `process-run`.
    /// Following it would rebuild the layer that was fine and leave the run
    /// blocked with nothing to explain why.
    #[test]
    fn refusal_names_the_stale_layer_and_its_own_rebuild_command() {
        let Some(expected) = expected_xs_version() else {
            return;
        };
        let dir = tempfile::tempdir().unwrap();
        let mut state = super::project_tests::test_state(dir.path());
        state.data_dir = dir.path().to_path_buf();
        // Both layers present; only pointwise is behind.
        std::fs::write(dir.path().join("hadronic.h5"), b"").unwrap();
        std::fs::write(dir.path().join("multigroup_coupled.h5"), b"").unwrap();
        std::fs::write(
            dir.path().join("data_version.toml"),
            format!(
                "xs_source_version = \"0000000000000000\"\n\
                 pointwise_version = \"0000000000000000\"\n\
                 multigroup_version = \"{expected}\"\n"
            ),
        )
        .unwrap();

        let err = require_current_data(&state).expect_err("a stale layer must block");
        assert_eq!(err.0, StatusCode::CONFLICT);
        assert!(
            err.1.contains("pointwise"),
            "must name the layer: {}",
            err.1
        );
        assert!(
            err.1.contains("process-run"),
            "must give the command that rebuilds the pointwise layer: {}",
            err.1
        );
        assert!(
            !err.1.contains("build-multigroup"),
            "must not send the user to rebuild the layer that is current: {}",
            err.1
        );
    }

    /// A directory with a bad stamp but no library files must still be refused.
    ///
    /// The per-layer detail only reports layers whose files exist, so this is the
    /// case where a naive per-layer gate finds nothing wrong and lets the run
    /// through with no library at all.
    #[test]
    fn a_stamp_without_libraries_still_blocks() {
        if expected_xs_version().is_none() {
            return;
        }
        let dir = tempfile::tempdir().unwrap();
        let mut state = super::project_tests::test_state(dir.path());
        state.data_dir = dir.path().to_path_buf();
        stamp(dir.path(), "0000000000000000");
        assert!(
            blocked_layers(dir.path()).is_empty(),
            "no layer files are present"
        );
        let err = require_current_data(&state).expect_err("must still block");
        assert_eq!(err.0, StatusCode::CONFLICT);
        assert!(err.1.contains("no usable physics library"), "{}", err.1);
    }

    /// Both `Stale` and `Unstamped` block; only a matching stamp lets a physics
    /// run proceed.
    ///
    /// `Unstamped` used to be allowed. It stopped being allowed when an
    /// unreloaded data volume reported a dose for an air geometry that had
    /// actually been transported as aluminium — see `DataState::Unstamped`.
    #[test]
    fn stale_and_unstamped_block_physics_jobs() {
        let Some(expected) = expected_xs_version() else {
            return;
        };
        let dir = tempfile::tempdir().unwrap();
        let mut state = super::project_tests::test_state(dir.path());
        state.data_dir = dir.path().to_path_buf();

        let err = require_current_data(&state).expect_err("unstamped must block");
        assert_eq!(err.0, StatusCode::CONFLICT);
        stamp(dir.path(), expected);
        assert!(
            require_current_data(&state).is_ok(),
            "current must not block"
        );
        stamp(dir.path(), "0000000000000000");
        let err = require_current_data(&state).expect_err("stale must block");
        assert_eq!(err.0, StatusCode::CONFLICT);
    }
}

#[cfg(test)]
mod project_tests {
    #[test]
    fn export_notes_stay_comment_lines() {
        let notes = vec!["mission profile: GEO".to_string(), "a\nb\r\nc".to_string()];
        assert_eq!(
            super::export_header(&notes),
            "# mission profile: GEO\n# a b  c\n"
        );
        assert_eq!(super::export_header(&[]), "");
    }

    /// A surface detector counts crossings: never under a per-cm² column (#170).
    #[test]
    fn surface_crossings_are_not_exported_per_cm2() {
        let row = |detector: &str, extra: &str| -> super::DetectorSpectrumRow {
            serde_json::from_str(&format!(
                r#"{{"detector": "{detector}", "particle": "proton",
                    "bin_low_MeV": 1, "bin_high_MeV": 2, "fluence": 3{extra}}}"#
            ))
            .expect("row")
        };
        let rows = [
            row("chip", ""),
            row("chip_surface", r#", "crossings": true"#),
        ];
        let files = super::spectrum_files(&[], &rows);
        let names: Vec<_> = files.iter().map(|f| f.0).collect();
        assert_eq!(names, ["DetectorSpectrum.txt", "SurfaceCrossings.txt"]);
        let (fluence, count) = (&files[0].1, &files[1].1);
        assert!(fluence.contains("PerCm2InBin") && !fluence.contains("chip_surface"));
        assert!(count.contains("CountInBin") && count.contains("chip_surface"));
        assert!(!count.contains("PerCm2"));
        assert!(super::spectrum_files(&[], &[]).is_empty());
    }

    use super::*;

    /// Another engine's name must not get SRTC's answer, nor any other.
    #[tokio::test]
    async fn an_adjoint_request_for_another_engine_is_refused() {
        let dir = tempfile::tempdir().unwrap();
        let req = serde_json::json!({
            "particle": "electron",
            "spectrum": [],
            "transport_engine": "geant4",
        });
        let err = start_adjoint_point(
            State(test_state(dir.path())),
            test_user(dir.path()),
            Json(serde_json::from_value(req).unwrap()),
        )
        .await
        .expect_err("geant4 must be refused");
        assert_eq!(err.0, StatusCode::UNPROCESSABLE_ENTITY);
        assert!(err.1.contains("geant4"), "{}", err.1);
    }

    /// The single local user of an auth-off server, homed at `work_dir` — the
    /// identity every one of these path tests runs as.
    /// A server with accounts on. The pool is never connected: nothing below may
    /// need the database to refuse a stranger.
    fn accounts_on(work_dir: &std::path::Path, db: bool) -> AppState {
        let state = test_state(work_dir);
        AppState {
            auth: Arc::new(
                <Cli as clap::Parser>::parse_from(["srtc-viewer", "--auth", "on"]).auth_config(),
            ),
            db: db.then(|| {
                sqlx::postgres::PgPoolOptions::new()
                    .acquire_timeout(std::time::Duration::from_secs(1))
                    .connect_lazy("postgres://nobody@127.0.0.1:1/none")
                    .unwrap()
            }),
            ..state
        }
    }

    async fn status_of(state: &AppState, path: &str, cookie: Option<&str>) -> StatusCode {
        use tower::ServiceExt;
        let mut req = axum::http::Request::builder().uri(path);
        if let Some(c) = cookie {
            req = req.header("cookie", c);
        }
        app(state.clone(), None)
            .oneshot(req.body(axum::body::Body::empty()).unwrap())
            .await
            .unwrap()
            .status()
    }

    /// With accounts on, every route but the four public ones answers 401 to a
    /// request without a session. The routes are read from `app`'s own source, so
    /// a new one is covered the day it is added.
    #[tokio::test]
    async fn every_route_but_the_public_ones_needs_a_session() {
        let public = [
            "/api/health",
            "/api/auth/config",
            "/api/auth/login",
            "/api/auth/register",
        ];
        let source = include_str!("lib.rs");
        let body = &source[source.find("pub fn app(state").unwrap()..];
        let body = &body[..body.find("\n}\n").unwrap()];
        let routes: Vec<&str> = body.split('"').filter(|s| s.starts_with("/api/")).collect();
        assert!(routes.len() > 50, "only {} routes found", routes.len());

        let work = tempfile::tempdir().unwrap();
        let state = accounts_on(work.path(), true);
        for route in routes {
            let path: Vec<&str> = route
                .split('/')
                .map(|s| if s.starts_with([':', '*']) { "x" } else { s })
                .collect();
            let got = status_of(&state, &path.join("/"), None).await;
            if public.contains(&route) {
                assert_ne!(got, StatusCode::UNAUTHORIZED, "{route}");
            } else {
                assert_eq!(got, StatusCode::UNAUTHORIZED, "{route}");
            }
        }
    }

    /// Accounts on and no database, or one that cannot be asked about a session:
    /// refused, never served as the local user.
    #[tokio::test]
    async fn accounts_without_a_database_refuse_everyone() {
        let work = tempfile::tempdir().unwrap();
        let none = accounts_on(work.path(), false);
        assert_eq!(
            status_of(&none, "/api/materials", None).await,
            StatusCode::SERVICE_UNAVAILABLE
        );
        let down = accounts_on(work.path(), true);
        let cookie = auth::session_cookie(&down.auth, "some-token");
        assert_eq!(
            status_of(&down, "/api/materials", cookie.split(';').next()).await,
            StatusCode::SERVICE_UNAVAILABLE
        );
    }

    pub(super) fn test_user(work_dir: &std::path::Path) -> auth::CurrentUser {
        auth::CurrentUser::local(work_dir)
    }

    /// An `AppState` whose work dir is a fresh temp dir; everything else is a
    /// placeholder, since these tests only exercise path handling.
    pub(super) fn test_state(work_dir: &std::path::Path) -> AppState {
        AppState {
            grid: 64,
            work_dir: work_dir.to_path_buf(),
            srtc_bin: PathBuf::from("srtc"),
            srtc_cad_bin: PathBuf::from("srtc-cad"),
            data_dir: PathBuf::from("data"),
            curves_dir: PathBuf::from("curves"),
            outputs_dir: PathBuf::from("outputs"),
            materials_csv: PathBuf::from("materials.csv"),
            default_proton_csv: PathBuf::from("p.csv"),
            default_electron_csv: PathBuf::from("e.csv"),
            hi_env_dir: PathBuf::from("hi"),
            default_hi_env: String::new(),
            script_console: script::ScriptConsole::Local,
            python: PathBuf::from("python3"),
            script_timeout: None,
            jobs: JobRegistry::new(),
            hi_env_cache: Arc::new(Mutex::new(HashMap::new())),
            // Auth off: these path tests exercise the single-local-user shape,
            // which is also what a native dev run gets.
            db: None,
            auth: Arc::new(Cli::parse_from(["srtc-viewer"]).auth_config()),
        }
    }

    #[test]
    fn an_adjoint_set_has_a_size_limit() {
        assert!(check_adjoint_set_size(1024, 4).is_ok());
        assert!(check_adjoint_set_size(1025, 4).is_err());
        assert!(check_adjoint_set_size(usize::MAX, 2).is_err());
    }

    #[tokio::test]
    async fn project_round_trips_through_save_and_load() {
        let tmp = tempfile::tempdir().unwrap();
        let _state = test_state(tmp.path());
        let project_json = r#"{"version":1,"base":null,"tree":{"kind":"group"}}"#.to_string();

        let saved = save_project(
            test_user(tmp.path()),
            Json(ProjectSaveRequest {
                project_json: project_json.clone(),
                out_path: "scene.srtcproj.json".into(),
            }),
        )
        .await
        .unwrap()
        .0;
        // Landed under the user's home, and the response echoes the path the
        // client named rather than the absolute one (which would expose the
        // server's layout and, with accounts on, a `users/<uuid>` segment).
        assert!(tmp.path().join("scene.srtcproj.json").is_file());
        assert_eq!(saved.written_path, "scene.srtcproj.json");
        assert_eq!(saved.bytes, project_json.len());

        // Loaded back by the same work-dir-relative path the GUI's text field
        // holds — `written_path` is absolute and is only ever shown to the user.
        let loaded = load_project(
            test_user(tmp.path()),
            Json(ProjectLoadRequest {
                path: "scene.srtcproj.json".into(),
            }),
        )
        .await
        .unwrap()
        .0;
        assert_eq!(loaded.project_json, project_json);
    }

    #[tokio::test]
    async fn save_project_rejects_empty_out_path() {
        let tmp = tempfile::tempdir().unwrap();
        let err = save_project(
            test_user(tmp.path()),
            Json(ProjectSaveRequest {
                project_json: "{}".into(),
                out_path: "  ".into(),
            }),
        )
        .await
        .unwrap_err();
        assert_eq!(err.0, StatusCode::BAD_REQUEST);
    }

    /// The reported bug: a browser-supplied path must never name a location on
    /// the machine running the server.
    #[tokio::test]
    async fn save_project_refuses_paths_outside_the_work_dir() {
        let tmp = tempfile::tempdir().unwrap();
        let escape = tempfile::tempdir().unwrap();
        let victim = escape.path().join("leaked.json");

        for out_path in [
            victim.to_string_lossy().into_owned(), // absolute host path
            "../leaked.json".into(),               // parent traversal
            "a/b/../../../leaked.json".into(),     // traversal via subdirs
            r"C:\Projetos\leaked.json".into(),     // Windows path, as in the STEP header
            "/etc/cron.d/leaked".into(),           // absolute system path
        ] {
            let err = save_project(
                test_user(tmp.path()),
                Json(ProjectSaveRequest {
                    project_json: "{}".into(),
                    out_path: out_path.clone(),
                }),
            )
            .await
            .unwrap_err();
            assert_eq!(
                err.0,
                StatusCode::BAD_REQUEST,
                "out_path {out_path:?} was not rejected"
            );
        }
        assert!(!victim.exists(), "a rejected path still wrote to disk");
    }

    #[test]
    fn cad_uploads_are_step_or_iges_with_a_plain_name() {
        for ok in ["part.step", "PART.STP", "bracket.igs", "Bracket-2.IGES"] {
            assert_eq!(sanitize_step_name(ok).unwrap(), ok);
        }
        for bad in [
            "part.stl",
            "part.igs.exe",
            "../part.igs",
            ".igs",
            "a b.iges",
            "x/y.igs",
        ] {
            assert!(sanitize_step_name(bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn resolve_under_confines_to_the_root() {
        let tmp = tempfile::tempdir().unwrap();
        let root = tmp.path();

        // Nested relative paths are fine and land under the root.
        let ok = resolve_under(root, "step/imports/scene.mcnp").unwrap();
        assert!(ok.starts_with(root.canonicalize().unwrap()) || ok.starts_with(root));
        assert!(ok.ends_with("step/imports/scene.mcnp"));

        // A symlink pointing back out of the root does not become an escape hatch.
        let outside = tempfile::tempdir().unwrap();
        #[cfg(unix)]
        {
            std::os::unix::fs::symlink(outside.path(), root.join("escape")).unwrap();
            assert!(resolve_under(root, "escape/leaked.json").is_err());
        }
        let _ = outside;
    }

    #[tokio::test]
    async fn load_project_rejects_missing_path() {
        let tmp = tempfile::tempdir().unwrap();
        let err = load_project(
            test_user(tmp.path()),
            Json(ProjectLoadRequest {
                path: "nonexistent/srtc_project_test_path.json".into(),
            }),
        )
        .await
        .unwrap_err();
        assert_eq!(err.0, StatusCode::BAD_REQUEST);
    }

    /// The read counterpart of `save_project_refuses_paths_outside_the_work_dir`.
    /// Until this was fixed, `load_project` read whatever the browser named — so
    /// any file the server process could read was one request away.
    #[tokio::test]
    async fn load_project_refuses_paths_outside_the_work_dir() {
        // The secret sits right above the home, so that the relative paths below
        // do name it: a path to nothing is refused whatever the check does.
        let outside = tempfile::tempdir().unwrap();
        let secret = outside.path().join("secret.json");
        std::fs::write(&secret, r#"{"private":true}"#).unwrap();
        let home = outside.path().join("home");
        std::fs::create_dir_all(home.join("a/b")).unwrap();
        assert!(home.join("../secret.json").is_file());
        assert!(home.join("a/b/../../../secret.json").is_file());

        for path in [
            secret.to_string_lossy().into_owned(), // absolute host path
            "../secret.json".into(),               // parent traversal
            "a/b/../../../secret.json".into(),     // traversal via subdirs
            r"C:\Projetos\secret.json".into(),     // Windows path
            "/etc/passwd".into(),                  // absolute system path
        ] {
            let err = load_project(
                test_user(&home),
                Json(ProjectLoadRequest { path: path.clone() }),
            )
            .await
            .unwrap_err();
            assert_eq!(
                err.0,
                StatusCode::BAD_REQUEST,
                "path {path:?} was not rejected"
            );
        }
    }

    /// `/api/jobs/step_import` legitimately takes an absolute path (the one
    /// `/api/step/upload` handed the browser), so it cannot use `resolve_under`
    /// — but it must still refuse a path that is not actually inside the work
    /// dir, or any readable file on the host is an importable "STEP file".
    /// `path` on the geometry and job routes used to be read as given, so
    /// `{"path":"/etc/hostname"}` came back as `deck_text`.
    #[test]
    fn deck_paths_are_confined_to_the_home_and_shipped_examples() {
        let home = tempfile::tempdir().unwrap();
        let outside = tempfile::tempdir().unwrap();
        let user = test_user(home.path());
        std::fs::create_dir_all(home.path().join("saved")).unwrap();
        std::fs::write(home.path().join("saved/mine.mcnp"), "c mine\n").unwrap();
        std::fs::write(outside.path().join("secret.txt"), "secret\n").unwrap();

        // Relative to the home, and the absolute form the server hands back.
        let (text, dir) = read_base_deck(&user, None, Some("saved/mine.mcnp".into())).unwrap();
        assert_eq!(text.as_deref(), Some("c mine\n"));
        assert!(dir.unwrap().ends_with("saved"));
        let abs_inside = home.path().join("saved/mine.mcnp");
        assert!(read_base_deck(&user, None, Some(abs_inside.to_string_lossy().into())).is_ok());

        // Outside: absolute, traversal, and a symlink out of the home.
        for bad in [
            "/etc/hostname".to_string(),
            outside
                .path()
                .join("secret.txt")
                .to_string_lossy()
                .into_owned(),
            "../secret.txt".to_string(),
            "saved/../../secret.txt".to_string(),
        ] {
            let e = read_base_deck(&user, None, Some(bad.clone())).unwrap_err();
            assert_eq!(e.0, StatusCode::BAD_REQUEST, "{bad}: {}", e.1);
            assert!(e.1.contains("not under your work directory"), "{}", e.1);
        }
        #[cfg(unix)]
        {
            std::os::unix::fs::symlink(
                outside.path().join("secret.txt"),
                home.path().join("saved/link.mcnp"),
            )
            .unwrap();
            assert!(read_base_deck(&user, None, Some("saved/link.mcnp".into())).is_err());
        }

        // A missing deck inside the home is a 404 that names what was asked for,
        // not the server's absolute path.
        let e = read_base_deck(&user, None, Some("saved/nope.mcnp".into())).unwrap_err();
        assert_eq!(e.0, StatusCode::NOT_FOUND);
        assert_eq!(e.1, "reading deck 'saved/nope.mcnp': no such file");

        // Inline text wins, and an unreadable `path` beside it is not an error:
        // it only loses the directory MESH cards would resolve against.
        let (text, dir) = read_base_deck(
            &user,
            Some("c inline\n".into()),
            Some("/etc/hostname".into()),
        )
        .unwrap();
        assert_eq!(text.as_deref(), Some("c inline\n"));
        assert!(dir.is_none());
        assert!(matches!(
            read_base_deck(&user, None, None),
            Ok((None, None))
        ));
    }

    #[test]
    fn framework_errors_become_sentences() {
        let m = plain_error_message;
        assert_eq!(
            m(
                StatusCode::UNPROCESSABLE_ENTITY,
                "Failed to deserialize the JSON body into the target type: missing field `path` at line 1 column 2"
            ),
            "invalid request: missing field `path`"
        );
        assert!(m(
            StatusCode::BAD_REQUEST,
            "Failed to parse the request body as JSON: expected value at line 1 column 1"
        )
        .starts_with("request body is not valid JSON: expected value"));
        assert_eq!(
            m(StatusCode::METHOD_NOT_ALLOWED, ""),
            "this address does not accept that request method"
        );
        assert_eq!(m(StatusCode::BAD_REQUEST, "plain reason"), "plain reason");
    }

    #[test]
    fn scene_materials_name_the_parts_and_leave_void_out() {
        let deck = "1 182 -2.7 -1 imp=1\n2 0 1 -2 imp=1\n3 182 -2.7 2 -3 imp=1\n4 0 3 imp=0\n\
                    1 SO 1\n2 SO 2\n3 SO 3\n";
        let shapes: Vec<shapes::UserShape> = serde_json::from_value(serde_json::json!([
            {"kind":"sphere","center":[0,0,0],"radius":1,"material_id":411,"density":2.0,"name":"lid"},
            {"kind":"sphere","center":[0,0,0],"radius":1,"material_id":0,"void":true},
            {"kind":"sphere","center":[0,0,0],"radius":1,"material_id":182,"density":2.7}
        ]))
        .unwrap();
        let found = scene_materials(Some(deck), &shapes);
        assert_eq!(found[&182], ["cell 1", "cell 3", "shape 3"]);
        assert_eq!(found[&411], ["lid"]);
        assert_eq!(found.len(), 2);
    }

    #[test]
    fn a_not_built_refusal_reaches_the_client_as_an_object() {
        let body = serde_json::json!({ "code": NOT_BUILT, "error": "x", "missing": [] });
        let as_response = |e: ApiError| {
            let r = e.into_response();
            let bytes = tokio::runtime::Runtime::new()
                .unwrap()
                .block_on(axum::body::to_bytes(r.into_body(), 10_000))
                .unwrap();
            serde_json::from_slice::<serde_json::Value>(&bytes).unwrap()
        };
        assert_eq!(
            as_response(ApiError(StatusCode::CONFLICT, body.to_string())),
            body
        );
        // Any other conflict is still a sentence.
        assert_eq!(
            as_response(ApiError(StatusCode::CONFLICT, "stale".into())),
            serde_json::json!({ "error": "stale" })
        );
    }

    #[test]
    fn an_empty_scene_is_refused_before_a_run() {
        assert!(check_runnable_scene(None, &[]).is_err());
        assert!(check_runnable_scene(Some("  \n"), &[]).is_err());
        assert!(check_runnable_scene(Some("c a deck\n"), &[]).is_ok());
    }

    #[test]
    fn is_under_confines_absolute_paths() {
        let root = tempfile::tempdir().unwrap();
        let outside = tempfile::tempdir().unwrap();
        std::fs::create_dir_all(root.path().join("step/uploads")).unwrap();
        let inside = root.path().join("step/uploads/part.step");
        std::fs::write(&inside, "ISO-10303-21;").unwrap();

        assert!(is_under(root.path(), &inside));
        // A path that does not exist yet is still judged by its deepest existing
        // ancestor, so new files under the root are allowed.
        assert!(is_under(
            root.path(),
            &root.path().join("step/uploads/new.step")
        ));

        assert!(!is_under(root.path(), &outside.path().join("evil.step")));
        assert!(!is_under(root.path(), std::path::Path::new("/etc/passwd")));
        assert!(!is_under(root.path(), &root.path().join("../escaped.step")));

        // A symlink inside the root pointing out of it is not an escape hatch.
        #[cfg(unix)]
        {
            let target = outside.path().join("target.step");
            std::fs::write(&target, "ISO-10303-21;").unwrap();
            std::os::unix::fs::symlink(&target, root.path().join("link.step")).unwrap();
            assert!(!is_under(root.path(), &root.path().join("link.step")));
        }
    }

    #[tokio::test]
    async fn load_project_rejects_non_json_file() {
        let tmp = tempfile::tempdir().unwrap();
        std::fs::write(tmp.path().join("not_json.txt"), "not json at all").unwrap();
        let err = load_project(
            test_user(tmp.path()),
            Json(ProjectLoadRequest {
                path: "not_json.txt".into(),
            }),
        )
        .await
        .unwrap_err();
        assert_eq!(err.0, StatusCode::UNPROCESSABLE_ENTITY);
    }
}

#[cfg(test)]
mod hi_env_tests {
    use super::*;

    /// The upload name becomes a path under the work dir, so this is a security
    /// boundary, not a nicety.
    #[test]
    fn upload_names_are_constrained() {
        assert_eq!(
            sanitize_hi_env_name("hi_flux_boundary.dat").unwrap(),
            "hi_flux_boundary.dat"
        );
        assert_eq!(
            sanitize_hi_env_name("  spaced.txt  ").unwrap(),
            "spaced.txt"
        );

        for bad in [
            "bad.exe",        // wrong extension
            "../escape.dat",  // traversal
            "a/b.dat",        // separator
            "..\\win.dat",    // windows-style traversal
            ".hidden.dat",    // dotfile
            "weird name.dat", // space inside
            "semi;colon.dat", // shell-ish punctuation
        ] {
            assert!(
                sanitize_hi_env_name(bad).is_err(),
                "'{bad}' should be rejected"
            );
        }
    }

    /// CREME96 writes `.flx`, so an upload of one must be accepted alongside the
    /// `.dat`/`.txt` BON2020 exports.
    #[test]
    fn creme96_flx_uploads_are_accepted() {
        assert_eq!(
            sanitize_hi_env_name("gcr_solmin.flx").unwrap(),
            "gcr_solmin.flx"
        );
        assert_eq!(sanitize_hi_env_name("GCR.FLX").unwrap(), "GCR.FLX");
    }

    /// The `# SPECTRA` reader must stop at the next section marker. A curve
    /// generated with heavy ions carries `# HI` rows that are also 7 numeric-ish
    /// comma columns; before the section-aware stop they were ingested as
    /// spectrum bins, with the species name as the particle and Z/A as the bin
    /// edges — plausible-looking nonsense in the curve viewer's spectrum picker.
    #[test]
    fn spectra_section_stops_at_the_next_section_marker() {
        let text = "depth (mm Aluminum), dose (rad/day)\n0,1.0e-3\n\n                    # SPECTRA depth_g_cm2,particle,bin_low_MeV,bin_high_MeV,fluence\n                    0.000000,proton,1.0e0,2.0e0,3.0e2\n\n                    # HI depth_g_cm2,species,z,a,integral_flux_per_cm2_day,dose_rad_day,mean_let_keV_um\n                    0.000000,Fe56,26,56,2.0e1,4.2e-4,3.0e2\n\n                    # LET depth_g_cm2,let_low_keV_um,let_high_keV_um,flux_per_cm2_day,integral_flux_above_per_cm2_day\n                    0.000000,1.0e-2,1.1e-2,0.0e0,5.6e4\n";
        let rows = parse_curve_spectra_section(text);
        assert_eq!(rows.len(), 1, "only the one real spectrum row: {rows:?}");
        assert_eq!(rows[0].1, "proton");

        let hi = curve_section_rows(text, "# HI ");
        assert_eq!(hi.len(), 1);
        assert_eq!(hi[0][1], "Fe56");
        let lets = curve_section_rows(text, "# LET");
        assert_eq!(lets.len(), 1);
        assert_eq!(lets[0][4], "5.6e4");
    }

    /// A curve with no heavy-ion sections reads back as empty, not as an error —
    /// that is how the client decides not to show the ion panel at all.
    #[test]
    fn a_curve_without_heavy_ions_has_no_hi_sections() {
        let text = "depth (mm Aluminum), dose (rad/day)\n0,1.0e-3\n1,5.0e-4\n";
        assert!(curve_section_rows(text, "# HI ").is_empty());
        assert!(curve_section_rows(text, "# LET").is_empty());
    }
}

#[cfg(test)]
mod curve_listing_tests {
    use super::*;

    #[test]
    fn a_curve_is_recognized_by_its_depth_header() {
        assert!(text_looks_like_dose_curve(
            "depth (mm Aluminum), dose (rad/day)\n0,1.0\n"
        ));
        assert!(text_looks_like_dose_curve(
            "depth (g/cm2 Aluminum), dose (rad/day)\n"
        ));
        // Comment-first files (the OLTARIS-derived references) still read.
        assert!(text_looks_like_dose_curve(
            "\n# provenance\ndepth (g/cm²), dose (Gy)\n"
        ));
    }

    #[test]
    fn a_spectrum_slot_file_is_not_a_curve() {
        // What `--spectra` writes beside the curves, ~40 per run. Left in the
        // listing these swamped the dropdown AND parsed as a dose curve, since
        // the reader skips headers it cannot read and would have taken the
        // energy-bin columns as (depth, dose).
        assert!(!text_looks_like_dose_curve(
            "bin_low_MeV,bin_high_MeV,fluence\n1.0e-1,1.1e-1,5.0e10\n"
        ));
    }

    #[test]
    fn a_headerless_curve_is_still_listed() {
        // The reader accepts one, so the listing must not hide it.
        assert!(text_looks_like_dose_curve("0,2.7e-3\n1,1.9e-3\n"));
    }

    #[test]
    fn an_empty_file_is_not_a_curve() {
        assert!(!text_looks_like_dose_curve(""));
        assert!(!text_looks_like_dose_curve("\n# only a comment\n"));
    }

    /// The record follows the curve it describes: matched while the file is the one
    /// the job wrote, ignored once it is replaced, dropped by a job without one,
    /// and never listed as a curve itself.
    #[test]
    fn a_curve_record_belongs_to_the_file_it_was_written_for() {
        let dir = tempfile::tempdir().unwrap();
        let curve = dir.path().join("mission_1d.csv");
        std::fs::write(&curve, "depth (mm Aluminum), dose (rad/day)\n0,2\n1,1\n").unwrap();
        let record = CurveRecord {
            environment: "abc".into(),
            made_from: "proton a.csv".into(),
            transport_geometry: "spherical_4pi".into(),
            material: "aluminum".into(),
            detector_material: "silicon".into(),
        };
        assert_eq!(read_curve_source(&curve), None);
        write_curve_source(&curve, Some(&record));
        assert_eq!(read_curve_source(&curve), Some(record.clone()));
        let mut listed = Vec::new();
        collect_curves_recursive(dir.path(), dir.path(), &mut listed);
        assert_eq!(listed, ["mission_1d.csv"]);

        std::fs::write(&curve, "depth (mm Aluminum), dose (rad/day)\n0,20\n1,10\n").unwrap();
        assert_eq!(read_curve_source(&curve), None);
        write_curve_source(&curve, Some(&record));
        write_curve_source(&curve, None);
        assert_eq!(read_curve_source(&curve), None);
    }
}

#[cfg(test)]
mod cli_tests {
    use super::*;
    use clap::Parser;

    /// The compose files and docs/AUTH_AND_USERS.md document `SRTC_COOKIE_SECURE`
    /// as `0`/`1`. clap's stock bool parser rejects those, which took the whole
    /// shared stack down at startup — the backend exited before binding a port.
    #[test]
    fn cookie_secure_accepts_env_style_booleans() {
        for (value, want) in [
            ("0", false),
            ("1", true),
            ("false", false),
            ("true", true),
            ("off", false),
            ("ON", true),
        ] {
            assert_eq!(parse_bool_flag(value).unwrap(), want, "parsing {value:?}");
            let cli = Cli::try_parse_from(["srtc-viewer", "--cookie-secure", value])
                .unwrap_or_else(|e| panic!("--cookie-secure {value} rejected: {e}"));
            assert_eq!(cli.cookie_secure, want);
        }

        assert!(parse_bool_flag("maybe").is_err());
    }

    /// Defaults stay as they were: off unless asked for, and a bare flag means on.
    #[test]
    fn cookie_secure_defaults_off() {
        assert!(!Cli::try_parse_from(["srtc-viewer"]).unwrap().cookie_secure);
        assert!(
            Cli::try_parse_from(["srtc-viewer", "--cookie-secure"])
                .unwrap()
                .cookie_secure
        );
    }
}

#[cfg(test)]
mod data_digest_tests {
    use super::*;

    /// The digest is one algorithm spelled twice: `srtc` writes it into the stamp,
    /// this server re-derives it to check the library it is about to run against.
    /// Nothing links the two crates (this one deliberately does not depend on
    /// srtc-rs), so this fixture is the contract between them — the identical test
    /// lives in `srtc_rs::provenance::tests`, and both must produce these exact
    /// values. If the computation changes, both fail together, which is the point:
    /// a silent divergence would read as every library in the world having drifted.
    #[test]
    fn digest_matches_the_cross_crate_fixture() {
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(
            dir.path().join("multigroup_coupled.h5"),
            b"fixture operator bytes",
        )
        .unwrap();
        assert_eq!(
            content_digest(dir.path(), DataLayer::Multigroup).as_deref(),
            Some("d3c407d62b4e6eae"),
            "multigroup digest drifted from the format srtc and the viewer share"
        );

        // A layer with two of its six files missing: the absent ones must still
        // take part, or a truncated library could hash like a complete one.
        let pw = tempfile::tempdir().unwrap();
        for (name, body) in [
            ("materials.h5", "m"),
            ("em_stopping.h5", "s"),
            ("em_photon.h5", "p"),
            ("hadronic.h5", "h"),
        ] {
            std::fs::write(pw.path().join(name), body).unwrap();
        }
        assert_eq!(
            content_digest(pw.path(), DataLayer::Pointwise).as_deref(),
            Some("f7c19c5678421761"),
            "pointwise digest drifted from the format srtc and the viewer share"
        );
    }

    /// The memo must not outlive the bytes it describes: a rebuild replaces the
    /// file, and a cached digest would keep vouching for data that is gone.
    #[test]
    fn the_memo_follows_the_file_rather_than_the_path() {
        let dir = tempfile::tempdir().unwrap();
        let f = dir.path().join("multigroup_coupled.h5");
        std::fs::write(&f, b"operator v1").unwrap();
        let first = content_digest(dir.path(), DataLayer::Multigroup).unwrap();

        // Same path, different bytes AND a different length, which is what the
        // fingerprint keys on alongside mtime.
        std::fs::write(&f, b"operator v2 is longer").unwrap();
        assert_ne!(
            content_digest(dir.path(), DataLayer::Multigroup).unwrap(),
            first,
            "a rewritten library must not keep its cached digest"
        );
    }

    /// A drifted library is refused even though its version stamp is current —
    /// the reading the version keys alone cannot make.
    #[test]
    fn content_drift_is_visible_where_the_version_stamp_is_not() {
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(dir.path().join("multigroup_coupled.h5"), b"operator v1").unwrap();
        let digest = content_digest(dir.path(), DataLayer::Multigroup).unwrap();
        std::fs::write(
            dir.path().join("data_version.toml"),
            format!("xs_source_version = \"whatever\"\nmultigroup_digest = \"{digest}\"\n"),
        )
        .unwrap();
        assert_eq!(
            layer_content(dir.path(), DataLayer::Multigroup),
            ContentState::Match
        );
        assert!(drifted_layers(dir.path()).is_empty());

        std::fs::write(
            dir.path().join("multigroup_coupled.h5"),
            b"operator v1 truncat",
        )
        .unwrap();
        assert!(
            matches!(
                layer_content(dir.path(), DataLayer::Multigroup),
                ContentState::Mismatch { .. }
            ),
            "an edited library must not verify"
        );
        let drifted = drifted_layers(dir.path());
        assert_eq!(drifted.len(), 1, "the drifted layer must be reported");
        assert_eq!(drifted[0].0.name(), "multigroup");
        // And a run is refused because of it.
        let work = tempfile::tempdir().unwrap();
        let state = AppState {
            data_dir: dir.path().to_path_buf(),
            ..super::project_tests::test_state(work.path())
        };
        let refused = require_current_data(&state).unwrap_err();
        assert_eq!(refused.0, StatusCode::CONFLICT);
        assert!(
            refused.1.contains("changed after it was stamped"),
            "{}",
            refused.1
        );

        // A library with no recorded digest stays usable: older stamps carry none,
        // and a rebuild is what adds one.
        std::fs::write(
            dir.path().join("data_version.toml"),
            "xs_source_version = \"x\"\n",
        )
        .unwrap();
        assert_eq!(
            layer_content(dir.path(), DataLayer::Multigroup),
            ContentState::NotRecorded
        );
        assert!(drifted_layers(dir.path()).is_empty());
    }
}
