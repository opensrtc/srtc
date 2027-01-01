//! The script console: run a pasted Python script with the `srtc` package.
//!
//! Running a script is running arbitrary code as the server's own user, so this
//! is a single-user feature. A server with accounts refuses it outright: there
//! is nothing here that keeps one account's script out of another account's
//! files or the database (that needs a sandbox per run, which is not built).
//!
//! Without accounts the default (`local`) still refuses every client but a
//! browser on this machine, because the server binds `0.0.0.0` by default and
//! "anyone on the network may run code as you" must be something an operator
//! chooses (`--script-console on`), not something they get.

use std::net::{IpAddr, SocketAddr};
use std::path::{Path, PathBuf};
use std::str::FromStr;
use std::time::Duration;

use axum::extract::{ConnectInfo, Path as AxPath, State};
use axum::http::{header, HeaderMap, StatusCode};
use axum::Json;
use serde::Deserialize;
use serde_json::{json, Value};

use crate::jobs::{ResultParser, RunOpts};
use crate::{abs, auth, ApiError, AppState};

/// Largest script accepted. A script is text someone pasted; anything bigger is
/// a mistake (a data file in the wrong box).
const MAX_SCRIPT_BYTES: usize = 1_000_000;
/// Largest model deck written beside a script.
const MAX_DECK_BYTES: usize = 64_000_000;

/// Who may use the script console (`--script-console`, `SRTC_SCRIPT_CONSOLE`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ScriptConsole {
    /// A browser on this machine only.
    Local,
    /// Any client that can reach the server.
    On,
    /// Nobody.
    Off,
}

impl FromStr for ScriptConsole {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, String> {
        match s.trim().to_ascii_lowercase().as_str() {
            "local" => Ok(Self::Local),
            "on" | "1" | "true" => Ok(Self::On),
            "off" | "0" | "false" => Ok(Self::Off),
            other => Err(format!(
                "unknown script console mode '{other}' (local, on or off)"
            )),
        }
    }
}

/// The host of a `Host` header or an `Origin` URL, without scheme, port or the
/// brackets of an IPv6 literal.
fn host_of(value: &str) -> &str {
    let v = value.split("://").last().unwrap_or(value);
    let v = v.split('/').next().unwrap_or(v);
    if let Some(rest) = v.strip_prefix('[') {
        return rest.split(']').next().unwrap_or(rest);
    }
    v.rsplit_once(':').map(|(h, _)| h).unwrap_or(v)
}

fn is_loopback_name(host: &str) -> bool {
    host.eq_ignore_ascii_case("localhost")
        || host
            .parse::<IpAddr>()
            .map(|ip| ip.is_loopback())
            .unwrap_or(false)
}

/// Why this request may not use the script console, or `None` if it may.
///
/// `peer` is the address the connection came from; `host` and `origin` are the
/// request's headers of those names.
pub fn refusal(
    mode: ScriptConsole,
    accounts: bool,
    peer: Option<IpAddr>,
    host: Option<&str>,
    origin: Option<&str>,
) -> Option<String> {
    if accounts {
        return Some(
            "The script console is not available on a server with accounts: a script runs \
             with the server's own access, so one user's script could read another's files. \
             Use it on a single-user install, or run the script with the Python package \
             (docs/python/README.md)."
                .into(),
        );
    }
    match mode {
        ScriptConsole::Off => {
            Some("The script console is switched off on this server (--script-console off).".into())
        }
        ScriptConsole::On => {
            // A page from another site must not be able to start a script through
            // the user's browser.
            let same_site = match (origin, host) {
                (None, _) => true,
                (Some(o), Some(h)) => {
                    let o = host_of(o);
                    o.eq_ignore_ascii_case(host_of(h)) || is_loopback_name(o)
                }
                (Some(o), None) => is_loopback_name(host_of(o)),
            };
            (!same_site).then(|| "The script console refuses a request from another site.".into())
        }
        ScriptConsole::Local => {
            let local = peer.map(|ip| ip.is_loopback()).unwrap_or(false)
                // The name the browser asked for: a hostile page that points its own
                // name at 127.0.0.1 still sends that name here.
                && host.map(|h| is_loopback_name(host_of(h))).unwrap_or(false)
                && origin
                    .map(|o| is_loopback_name(host_of(o)))
                    .unwrap_or(true);
            (!local).then(|| {
                "The script console runs code on the machine SRTC is installed on, so by \
                 default it only answers a browser on that machine, at http://localhost. \
                 To allow other machines, start the viewer with --script-console on \
                 (SRTC_SCRIPT_CONSOLE=on): anyone who can reach this page can then run code \
                 as the user the viewer runs as."
                    .into()
            })
        }
    }
}

fn refusal_for(
    state: &AppState,
    peer: Option<ConnectInfo<SocketAddr>>,
    headers: &HeaderMap,
) -> Option<String> {
    let text = |name| headers.get(name).and_then(|v| v.to_str().ok());
    refusal(
        state.script_console,
        state.auth.enabled(),
        peer.map(|ConnectInfo(a)| a.ip()),
        text(header::HOST),
        text(header::ORIGIN),
    )
}

/// The checkout's `python/src`, when the server runs from a checkout: beside the
/// working directory, or three levels above the `srtc` binary
/// (`<root>/target/release/srtc`).
fn package_source(state: &AppState) -> Option<PathBuf> {
    let from_bin = abs(&state.srtc_bin)
        .ok()
        .and_then(|b| b.ancestors().nth(3).map(Path::to_path_buf));
    let from_cwd = std::env::current_dir().ok();
    [from_cwd, from_bin]
        .into_iter()
        .flatten()
        .map(|root| root.join("python").join("src"))
        .find(|src| src.join("srtc").join("__init__.py").is_file())
}

/// What a script's process is given so that `import srtc` works and finds this
/// server's engine and physics library, with nothing for the user to configure.
fn script_env(state: &AppState, user: &auth::CurrentUser) -> Vec<(String, String)> {
    let path = |p: &Path| abs(p).ok().map(|p| p.to_string_lossy().into_owned());
    let mut env = vec![
        // Output as it is printed, not when a buffer fills.
        ("PYTHONUNBUFFERED".to_string(), "1".to_string()),
        // A plot is saved to a file; there is no screen to open a window on.
        ("MPLBACKEND".to_string(), "Agg".to_string()),
    ];
    if let Some(bin) = path(&state.srtc_bin) {
        env.push(("SRTC_BIN".into(), bin));
    }
    if let Some(data) = path(&state.data_dir) {
        env.push(("SRTC_DATA_DIR".into(), data));
    }
    if let Some(cad) = path(&state.srtc_cad_bin).filter(|p| Path::new(p).is_file()) {
        env.push(("SRTC_CAD_BIN".into(), cad));
    }
    if let Some(home) = path(user.home()) {
        env.push(("SRTC_USER_MATERIALS_DIR".into(), home));
    }
    if let Some(src) = package_source(state) {
        // The checkout itself, for a script that wants its bundled spectra.
        if let Some(root) = src.ancestors().nth(2) {
            env.push(("SRTC_REPO".into(), root.to_string_lossy().into_owned()));
        }
        let mut parts = vec![src];
        if let Some(old) = std::env::var_os("PYTHONPATH") {
            parts.extend(std::env::split_paths(&old));
        }
        if let Ok(joined) = std::env::join_paths(parts) {
            env.push(("PYTHONPATH".into(), joined.to_string_lossy().into_owned()));
        }
    }
    env
}

/// Run `python <args>` briefly and return what it printed, trimmed.
async fn ask_python(
    state: &AppState,
    user: &auth::CurrentUser,
    args: &[&str],
) -> Result<String, String> {
    let run = tokio::process::Command::new(&state.python)
        .args(args)
        .envs(script_env(state, user))
        .stdin(std::process::Stdio::null())
        .kill_on_drop(true)
        .output();
    let out = tokio::time::timeout(Duration::from_secs(20), run)
        .await
        .map_err(|_| format!("{} did not answer within 20 s", state.python.display()))?
        .map_err(|e| format!("could not start {}: {e}", state.python.display()))?;
    let text = |b: &[u8]| String::from_utf8_lossy(b).trim().to_string();
    if out.status.success() {
        let stdout = text(&out.stdout);
        Ok(if stdout.is_empty() {
            text(&out.stderr)
        } else {
            stdout
        })
    } else {
        let err = text(&out.stderr);
        Err(err.lines().last().unwrap_or("it failed").to_string())
    }
}

/// `GET /api/script/status`: may this client run scripts, and with what.
pub async fn status(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    peer: Option<ConnectInfo<SocketAddr>>,
    headers: HeaderMap,
) -> Json<Value> {
    if let Some(reason) = refusal_for(&state, peer, &headers) {
        return Json(json!({ "available": false, "reason": reason }));
    }
    let python = state.python.display().to_string();
    let version = match ask_python(&state, &user, &["--version"]).await {
        Ok(v) => v,
        Err(e) => {
            return Json(json!({
                "available": false,
                "python": python,
                "reason": format!(
                    "No Python to run scripts with: {e}. Install Python 3.10 or later, or \
                     point the viewer at one with --python (SRTC_PYTHON)."
                ),
            }))
        }
    };
    let package = ask_python(
        &state,
        &user,
        &["-c", "import srtc; print(srtc.__version__)"],
    )
    .await;
    Json(json!({
        "available": true,
        "python": python,
        "python_version": version,
        "package_version": package.as_ref().ok(),
        // Not a refusal: a script that does not import srtc still runs.
        "package_problem": package.err().map(|e| format!(
            "This Python cannot import the srtc package ({e}). Install it with \
             `pip install ./python` from the SRTC checkout."
        )),
        "time_limit_s": state.script_timeout.map(|t| t.as_secs()),
    }))
}

/// `GET /api/script/api`: the `srtc` package as the editor's completions need
/// it: each public name, how it is called and the start of its help, read from
/// the package this server's scripts will import. `{members: {}}` with a
/// `problem` when the package cannot be imported: the editor then completes
/// only Python itself.
pub async fn package_api(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    peer: Option<ConnectInfo<SocketAddr>>,
    headers: HeaderMap,
) -> Result<Json<Value>, ApiError> {
    if let Some(reason) = refusal_for(&state, peer, &headers) {
        return Err(ApiError(StatusCode::FORBIDDEN, reason));
    }
    let described = ask_python(&state, &user, &["-c", include_str!("script_api.py")])
        .await
        .and_then(|text| serde_json::from_str::<Value>(&text).map_err(|e| e.to_string()));
    Ok(Json(match described {
        Ok(api) => api,
        Err(problem) => json!({ "members": {}, "problem": problem }),
    }))
}

#[derive(Deserialize)]
pub struct ScriptRequest {
    /// The script's text.
    code: String,
    /// The model open in the viewer, as deck text. Written beside the script as
    /// `model.deck`.
    #[serde(default)]
    deck_text: Option<String>,
}

/// A new folder for one script run: `<home>/scripts/run-<unix seconds>[-n]`.
fn new_script_dir(home: &Path) -> std::io::Result<PathBuf> {
    let root = home.join("scripts");
    std::fs::create_dir_all(&root)?;
    let secs = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0);
    for n in 0..1000 {
        let name = if n == 0 {
            format!("run-{secs}")
        } else {
            format!("run-{secs}-{n}")
        };
        match std::fs::create_dir(root.join(&name)) {
            Ok(()) => return Ok(root.join(name)),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(e),
        }
    }
    Err(std::io::Error::other("no free script folder name"))
}

/// `POST /api/jobs/script`: save the script in a folder of its own and run it
/// there. Answers with the job id and the folder, relative to the user's home,
/// so the client can list what the script wrote whether or not it succeeded.
pub async fn start(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    peer: Option<ConnectInfo<SocketAddr>>,
    headers: HeaderMap,
    Json(req): Json<ScriptRequest>,
) -> Result<Json<Value>, ApiError> {
    if let Some(reason) = refusal_for(&state, peer, &headers) {
        return Err(ApiError(StatusCode::FORBIDDEN, reason));
    }
    if req.code.trim().is_empty() {
        return Err(ApiError(
            StatusCode::UNPROCESSABLE_ENTITY,
            "the script is empty".into(),
        ));
    }
    if req.code.len() > MAX_SCRIPT_BYTES {
        return Err(ApiError(
            StatusCode::PAYLOAD_TOO_LARGE,
            format!(
                "the script is {} bytes; the limit is {MAX_SCRIPT_BYTES}",
                req.code.len()
            ),
        ));
    }
    if req.deck_text.as_ref().map(String::len).unwrap_or(0) > MAX_DECK_BYTES {
        return Err(ApiError(
            StatusCode::PAYLOAD_TOO_LARGE,
            format!("the model deck is over the limit of {MAX_DECK_BYTES} bytes"),
        ));
    }
    let io = |what: &'static str| {
        move |e: std::io::Error| ApiError(StatusCode::INTERNAL_SERVER_ERROR, format!("{what}: {e}"))
    };
    let home = abs(user.home()).map_err(io("resolving the work folder"))?;
    let dir = new_script_dir(&home).map_err(io("creating the script folder"))?;
    std::fs::write(dir.join("script.py"), &req.code).map_err(io("saving the script"))?;
    let mut env = script_env(&state, &user);
    if let Some(deck) = req.deck_text.as_deref().filter(|d| !d.trim().is_empty()) {
        let path = dir.join("model.deck");
        std::fs::write(&path, deck).map_err(io("saving the model"))?;
        env.push((
            "SRTC_VIEWER_DECK".into(),
            path.to_string_lossy().into_owned(),
        ));
    }
    let rel = dir
        .strip_prefix(&home)
        .unwrap_or(&dir)
        .to_string_lossy()
        .replace('\\', "/");
    let result = json!({ "dir": rel });
    let parse: ResultParser = Box::new(move || Ok(result));
    let job_id = state.jobs.start_with_opts(
        &user.owner_key(),
        "script",
        state.python.clone(),
        vec!["script.py".to_string()],
        env,
        dir,
        parse,
        RunOpts {
            stoppable: true,
            timeout: state.script_timeout,
        },
    );
    Ok(Json(json!({ "job_id": job_id, "dir": rel })))
}

/// `POST /api/jobs/:id/cancel`: stop a running script.
pub async fn cancel(
    State(state): State<AppState>,
    user: auth::CurrentUser,
    AxPath(id): AxPath<String>,
) -> Result<Json<Value>, ApiError> {
    match state.jobs.cancel(&id, &user.owner_key()) {
        Ok(()) => Ok(Json(json!({ "stopping": true }))),
        Err(why @ "no such job") => Err(ApiError(StatusCode::NOT_FOUND, format!("{why}: {id}"))),
        Err(why) => Err(ApiError(StatusCode::CONFLICT, why.into())),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const LOOPBACK: Option<IpAddr> = Some(IpAddr::V4(std::net::Ipv4Addr::LOCALHOST));

    fn lan() -> Option<IpAddr> {
        Some("192.168.1.20".parse().unwrap())
    }

    #[test]
    fn a_server_with_accounts_always_refuses() {
        for mode in [ScriptConsole::Local, ScriptConsole::On] {
            let why = refusal(mode, true, LOOPBACK, Some("localhost:8080"), None);
            assert!(why.unwrap().contains("accounts"));
        }
    }

    #[test]
    fn local_mode_answers_only_a_browser_on_this_machine() {
        let local = |peer, host, origin| refusal(ScriptConsole::Local, false, peer, host, origin);
        assert_eq!(local(LOOPBACK, Some("localhost:8081"), None), None);
        assert_eq!(
            local(
                LOOPBACK,
                Some("127.0.0.1:8081"),
                Some("http://localhost:8081")
            ),
            None
        );
        assert_eq!(
            local(
                Some("::1".parse().unwrap()),
                Some("[::1]:8081"),
                Some("http://[::1]:8081")
            ),
            None
        );
        // Another machine on the network.
        assert!(local(lan(), Some("10.0.0.5:8081"), None).is_some());
        // The same machine claiming a local name: only its address gives it away.
        assert!(local(lan(), Some("localhost:8081"), None).is_some());
        // No connection address at all is not proof of being local.
        assert!(local(None, Some("localhost:8081"), None).is_some());
        // A hostile page whose own name resolves to 127.0.0.1.
        assert!(local(
            LOOPBACK,
            Some("evil.example:8081"),
            Some("http://evil.example:8081")
        )
        .is_some());
        // A page from another site posting to localhost.
        assert!(local(
            LOOPBACK,
            Some("localhost:8081"),
            Some("https://evil.example")
        )
        .is_some());
        // Through a proxy on this machine, from elsewhere: the name gives it away.
        assert!(local(LOOPBACK, Some("10.0.0.5:5173"), None).is_some());
    }

    #[test]
    fn on_mode_takes_any_machine_but_not_another_site() {
        let on = |host, origin| refusal(ScriptConsole::On, false, lan(), host, origin);
        assert_eq!(on(Some("10.0.0.5:8080"), None), None);
        assert_eq!(
            on(Some("10.0.0.5:8080"), Some("http://10.0.0.5:8080")),
            None
        );
        assert!(on(Some("10.0.0.5:8080"), Some("https://evil.example")).is_some());
    }

    #[test]
    fn off_refuses() {
        assert!(refusal(ScriptConsole::Off, false, LOOPBACK, Some("localhost"), None).is_some());
    }

    #[test]
    fn hosts_are_read_out_of_headers() {
        assert_eq!(host_of("localhost:8081"), "localhost");
        assert_eq!(host_of("http://localhost:5173"), "localhost");
        assert_eq!(host_of("[::1]:8081"), "::1");
        assert_eq!(host_of("https://example.org/path"), "example.org");
        assert_eq!(host_of("example.org"), "example.org");
    }
}
