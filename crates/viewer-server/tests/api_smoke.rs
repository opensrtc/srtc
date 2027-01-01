//! End-to-end checks that drive the real router in-process.
//!
//! These exist because `viewer-server` used to be a bin-only crate: every handler
//! lived in `main.rs`, so nothing could exercise a route without launching a
//! server and binding a port. `viewer_server::app` plus `ServiceExt::oneshot`
//! closes that gap — this file is the proof, and the harness the auth and
//! per-user isolation tests build on.

use axum::body::Body;
use axum::http::{Request, StatusCode};
use http_body_util::BodyExt;
use tower::ServiceExt;
use viewer_server::{app, AppState, Cli};

use clap::Parser;

/// A server rooted at a throwaway work dir. Holds the `TempDir` so it outlives
/// the request.
async fn test_app(work: &tempfile::TempDir) -> axum::Router {
    let cli = Cli::parse_from([
        "srtc-viewer",
        "--work-dir",
        work.path().to_str().expect("temp dir path is utf-8"),
    ]);
    app(
        AppState::from_cli(&cli).await.expect("building state"),
        None,
    )
}

async fn body_json(res: axum::response::Response) -> serde_json::Value {
    let bytes = res
        .into_body()
        .collect()
        .await
        .expect("reading body")
        .to_bytes();
    serde_json::from_slice(&bytes).expect("body is JSON")
}

#[tokio::test]
async fn health_reports_the_build_and_data_state() {
    let work = tempfile::tempdir().unwrap();
    let res = test_app(&work)
        .await
        .oneshot(
            Request::builder()
                .uri("/api/health")
                .body(Body::empty())
                .unwrap(),
        )
        .await
        .unwrap();

    assert_eq!(res.status(), StatusCode::OK);
    let json = body_json(res).await;
    assert_eq!(json["service"], "srtc-viewer");
    assert!(
        json["git_commit"].as_str().is_some_and(|c| !c.is_empty()),
        "health reports the build commit: {json}"
    );
    assert!(
        json["data_status"].as_str().is_some_and(|s| !s.is_empty()),
        "health reports data state: {json}"
    );
}

#[tokio::test]
async fn unknown_api_routes_404_rather_than_falling_through() {
    // With no `--web-dir` there is no static fallback, so an unmatched route must
    // 404. Once a login wall exists this is what keeps an unauthenticated typo
    // from being answered by the SPA shell instead of the API.
    let work = tempfile::tempdir().unwrap();
    let res = test_app(&work)
        .await
        .oneshot(
            Request::builder()
                .uri("/api/nope")
                .body(Body::empty())
                .unwrap(),
        )
        .await
        .unwrap();
    assert_eq!(res.status(), StatusCode::NOT_FOUND);
}

/// With `SRTC_AUTH=off` (the default) the server must behave exactly as it did
/// before accounts existed: no login wall, and every route reachable.
mod auth_off {
    use super::*;

    #[tokio::test]
    async fn config_reports_that_accounts_are_disabled() {
        let work = tempfile::tempdir().unwrap();
        let res = test_app(&work)
            .await
            .oneshot(
                Request::builder()
                    .uri("/api/auth/config")
                    .body(Body::empty())
                    .unwrap(),
            )
            .await
            .unwrap();
        assert_eq!(res.status(), StatusCode::OK);
        let json = body_json(res).await;
        assert_eq!(json["auth_enabled"], false);
        assert_eq!(json["signup"], "disabled");
    }

    #[tokio::test]
    async fn the_caller_is_the_implicit_local_user() {
        let work = tempfile::tempdir().unwrap();
        let res = test_app(&work)
            .await
            .oneshot(
                Request::builder()
                    .uri("/api/auth/me")
                    .body(Body::empty())
                    .unwrap(),
            )
            .await
            .unwrap();
        assert_eq!(
            res.status(),
            StatusCode::OK,
            "no sign-in should be required"
        );
        let json = body_json(res).await;
        assert_eq!(json["email"], "local");
        assert_eq!(json["authenticated"], false);
    }

    #[tokio::test]
    async fn protected_routes_need_no_cookie() {
        let work = tempfile::tempdir().unwrap();
        let res = test_app(&work)
            .await
            .oneshot(
                Request::builder()
                    .uri("/api/results")
                    .body(Body::empty())
                    .unwrap(),
            )
            .await
            .unwrap();
        assert_eq!(res.status(), StatusCode::OK);
    }

    #[tokio::test]
    async fn signing_in_says_so_rather_than_failing_obscurely() {
        let work = tempfile::tempdir().unwrap();
        let res = test_app(&work)
            .await
            .oneshot(
                Request::builder()
                    .method("POST")
                    .uri("/api/auth/login")
                    .header("content-type", "application/json")
                    .body(Body::from(
                        serde_json::json!({ "email": "a@b.com", "password": "x" }).to_string(),
                    ))
                    .unwrap(),
            )
            .await
            .unwrap();
        assert_eq!(res.status(), StatusCode::NOT_IMPLEMENTED);
    }

    /// No allowed origins configured, so the API answers no cross-origin caller.
    /// This is the replacement for `CorsLayer::permissive()`, which could not
    /// stay once the session moved into a cookie.
    #[tokio::test]
    async fn no_wildcard_cors_header_is_sent() {
        let work = tempfile::tempdir().unwrap();
        let res = test_app(&work)
            .await
            .oneshot(
                Request::builder()
                    .uri("/api/health")
                    .header("origin", "https://evil.example")
                    .body(Body::empty())
                    .unwrap(),
            )
            .await
            .unwrap();
        assert!(
            res.headers().get("access-control-allow-origin").is_none(),
            "must not advertise itself to arbitrary origins"
        );
    }
}

/// The per-user home is what every path resolves under, so the same relative
/// path means a different file for a different user. Checked here without a
/// database by building the two identities directly — the auth-on wiring is
/// covered by `every_route_but_the_public_ones_needs_a_session`; what matters here is that the *path* layer keeps
/// them apart.
#[tokio::test]
async fn the_same_relative_path_is_a_different_file_for_each_user() {
    let work = tempfile::tempdir().unwrap();
    let alice = work.path().join("users/alice");
    let bob = work.path().join("users/bob");
    std::fs::create_dir_all(&alice).unwrap();
    std::fs::create_dir_all(&bob).unwrap();

    std::fs::create_dir_all(alice.join("saved")).unwrap();
    std::fs::write(alice.join("saved/mine.json"), r#"{"secret":"alice only"}"#).unwrap();

    // Alice's own home resolves the path to her file...
    let hers = viewer_server::resolve_under_for_test(&alice, "saved/mine.json").unwrap();
    assert_eq!(
        std::fs::read_to_string(hers).unwrap(),
        r#"{"secret":"alice only"}"#
    );

    // ...while the identical request under Bob's home names a file that is not
    // hers and does not exist.
    let his = viewer_server::resolve_under_for_test(&bob, "saved/mine.json").unwrap();
    assert!(!his.exists(), "bob must not reach alice's file");
    assert!(his.starts_with(&bob));

    // And neither can climb out of their own home into the other's.
    assert!(
        viewer_server::resolve_under_for_test(&bob, "../alice/saved/mine.json").is_err(),
        "traversal into another user's home must be refused"
    );
}

#[tokio::test]
async fn importing_a_step_file_outside_the_work_dir_is_refused() {
    // Reaches the containment check before the srtc-cad binary is looked for, so
    // this passes on a machine that has never built srtc-cad.
    let work = tempfile::tempdir().unwrap();
    let res = test_app(&work)
        .await
        .oneshot(
            Request::builder()
                .method("POST")
                .uri("/api/jobs/step_import")
                .header("content-type", "application/json")
                .body(Body::from(
                    serde_json::json!({ "path": "/etc/passwd" }).to_string(),
                ))
                .unwrap(),
        )
        .await
        .unwrap();

    assert_eq!(res.status(), StatusCode::BAD_REQUEST);
    let json = body_json(res).await;
    assert!(
        json["error"]
            .as_str()
            .unwrap_or_default()
            .contains("outside the server work directory"),
        "expected a containment error, got {json}"
    );
}

#[tokio::test]
async fn loading_a_project_outside_the_work_dir_is_refused() {
    let work = tempfile::tempdir().unwrap();
    let res = test_app(&work)
        .await
        .oneshot(
            Request::builder()
                .method("POST")
                .uri("/api/project/load")
                .header("content-type", "application/json")
                .body(Body::from(
                    serde_json::json!({ "path": "../../etc/passwd" }).to_string(),
                ))
                .unwrap(),
        )
        .await
        .unwrap();
    assert_eq!(res.status(), StatusCode::BAD_REQUEST);
}

#[tokio::test]
async fn saving_a_project_outside_the_work_dir_is_refused() {
    let work = tempfile::tempdir().unwrap();
    let res = test_app(&work)
        .await
        .oneshot(
            Request::builder()
                .method("POST")
                .uri("/api/project/save")
                .header("content-type", "application/json")
                .body(Body::from(
                    serde_json::json!({
                        "project_json": "{}",
                        "out_path": "../escaped.json",
                    })
                    .to_string(),
                ))
                .unwrap(),
        )
        .await
        .unwrap();

    assert_eq!(res.status(), StatusCode::BAD_REQUEST);
    assert!(
        !work.path().parent().unwrap().join("escaped.json").exists(),
        "nothing may be written outside the work dir"
    );
}

// --- saved mission profiles --------------------------------------------------
//
// `store::records` has carried a full CRUD implementation since the schema was
// written, but nothing had ever called it: the frontend used neither
// `/api/mission-profiles` nor `/api/projects`. These pin the contract the GUI
// now depends on, against the file-backed store that `SRTC_AUTH=off` uses. The
// Postgres branch is the same generic code with a different backend and is
// exercised by hand on the compose stack (see docs/MISSION_PROFILES.md).

/// POST a profile, returning the parsed body.
async fn save_profile(
    app: &axum::Router,
    name: &str,
    data: serde_json::Value,
) -> (StatusCode, serde_json::Value) {
    let res = app
        .clone()
        .oneshot(
            Request::builder()
                .method("POST")
                .uri("/api/mission-profiles")
                .header("content-type", "application/json")
                .body(Body::from(
                    serde_json::json!({ "name": name, "data": data }).to_string(),
                ))
                .unwrap(),
        )
        .await
        .unwrap();
    let status = res.status();
    (status, body_json(res).await)
}

async fn get_json_at(app: &axum::Router, uri: &str) -> (StatusCode, serde_json::Value) {
    let res = app
        .clone()
        .oneshot(Request::builder().uri(uri).body(Body::empty()).unwrap())
        .await
        .unwrap();
    let status = res.status();
    (status, body_json(res).await)
}

/// A payload with nesting, an array and a float, so a backend that stringifies
/// or reorders anything shows up here rather than in a user's saved mission.
fn sample_payload() -> serde_json::Value {
    serde_json::json!({
        "kind": "srtc.mission",
        "version": 1,
        "durationDays": 1826.0,
        "environment": {
            "sources": { "proton": [{ "meta": { "rawPoints": [{ "energy_mev": 1.5, "value": 2.5 }] } }] },
            "heavyIon": { "file": "gcr.dat", "speciesNames": ["proton", "Fe56"] }
        },
        "analyses": { "doseDepth": { "depths": [0.0, 2.0, 7.5] } }
    })
}

#[tokio::test]
async fn a_saved_mission_profile_round_trips_byte_for_byte() {
    let work = tempfile::tempdir().unwrap();
    let app = test_app(&work).await;

    let (status, saved) = save_profile(&app, "leo_600km", sample_payload()).await;
    assert_eq!(status, StatusCode::OK, "save failed: {saved}");
    let id = saved["id"]
        .as_str()
        .expect("save returns an id")
        .to_string();

    let (status, got) = get_json_at(&app, &format!("/api/mission-profiles/{id}")).await;
    assert_eq!(status, StatusCode::OK);
    assert_eq!(
        got["data"],
        sample_payload(),
        "the stored payload must come back unchanged — it is the whole mission"
    );
}

#[tokio::test]
async fn the_profile_listing_omits_the_payload() {
    // A listing is a dropdown; shipping every mission's embedded environment
    // (a BON2020 file is ~114 KB) to draw it would be the wrong trade, and
    // `RecordSummary` exists to prevent it.
    let work = tempfile::tempdir().unwrap();
    let app = test_app(&work).await;
    save_profile(&app, "leo_600km", sample_payload()).await;

    let (status, list) = get_json_at(&app, "/api/mission-profiles").await;
    assert_eq!(status, StatusCode::OK);
    let profiles = list["profiles"].as_array().expect("profiles array");
    assert_eq!(profiles.len(), 1);
    assert_eq!(profiles[0]["name"], "leo_600km");
    assert!(
        profiles[0].get("data").is_none(),
        "a listing row must not carry the payload, got {}",
        profiles[0]
    );
}

#[tokio::test]
async fn saving_twice_under_one_name_overwrites_rather_than_duplicating() {
    // Upsert on (user, name) — "Save" over an existing mission replaces it.
    // The GUI confirms first, because the server will not refuse.
    let work = tempfile::tempdir().unwrap();
    let app = test_app(&work).await;

    save_profile(&app, "leo", serde_json::json!({ "v": 1 })).await;
    let (status, _) = save_profile(&app, "leo", serde_json::json!({ "v": 2 })).await;
    assert_eq!(status, StatusCode::OK);

    let (_, list) = get_json_at(&app, "/api/mission-profiles").await;
    let profiles = list["profiles"].as_array().unwrap();
    assert_eq!(profiles.len(), 1, "one name, one record");

    let id = profiles[0]["id"].as_str().unwrap();
    let (_, got) = get_json_at(&app, &format!("/api/mission-profiles/{id}")).await;
    assert_eq!(got["data"]["v"], 2, "the later save wins");
}

#[tokio::test]
async fn renaming_onto_an_existing_name_is_refused() {
    let work = tempfile::tempdir().unwrap();
    let app = test_app(&work).await;
    let (_, a) = save_profile(&app, "leo", serde_json::json!({})).await;
    save_profile(&app, "geo", serde_json::json!({})).await;
    let id = a["id"].as_str().unwrap().to_string();

    let rename = |name: &str| {
        let app = app.clone();
        let uri = format!("/api/mission-profiles/{id}/rename");
        let body = serde_json::json!({ "name": name }).to_string();
        async move {
            app.oneshot(
                Request::builder()
                    .method("POST")
                    .uri(uri)
                    .header("content-type", "application/json")
                    .body(Body::from(body))
                    .unwrap(),
            )
            .await
            .unwrap()
            .status()
        }
    };

    assert_eq!(
        rename("geo").await,
        StatusCode::CONFLICT,
        "a taken name must not silently clobber"
    );
    assert_eq!(rename("leo_v2").await, StatusCode::OK);

    let (_, list) = get_json_at(&app, "/api/mission-profiles").await;
    let names: Vec<&str> = list["profiles"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| p["name"].as_str().unwrap())
        .collect();
    assert!(
        names.contains(&"leo_v2") && names.contains(&"geo"),
        "got {names:?}"
    );
}

#[tokio::test]
async fn deleting_a_profile_removes_it_and_an_unknown_id_is_a_404() {
    let work = tempfile::tempdir().unwrap();
    let app = test_app(&work).await;
    let (_, saved) = save_profile(&app, "leo", sample_payload()).await;
    let id = saved["id"].as_str().unwrap().to_string();

    let del = |id: String| {
        let app = app.clone();
        async move {
            app.oneshot(
                Request::builder()
                    .method("DELETE")
                    .uri(format!("/api/mission-profiles/{id}"))
                    .body(Body::empty())
                    .unwrap(),
            )
            .await
            .unwrap()
            .status()
        }
    };

    assert_eq!(del(id.clone()).await, StatusCode::OK);
    let (status, _) = get_json_at(&app, &format!("/api/mission-profiles/{id}")).await;
    assert_eq!(status, StatusCode::NOT_FOUND, "a deleted profile is gone");
    assert_eq!(
        del("00000000-0000-0000-0000-000000000000".into()).await,
        StatusCode::NOT_FOUND,
        "deleting something that was never yours is a 404, not a success"
    );
}

#[tokio::test]
async fn reading_a_heavy_ion_file_cannot_escape_the_environment_dirs() {
    // The raw reader exists so a mission can carry its environment; it takes a
    // bare file name and nothing else.
    let work = tempfile::tempdir().unwrap();
    let app = test_app(&work).await;

    for bad in ["../../etc/passwd", "sub/dir.dat", "..\\win.dat"] {
        let uri = format!("/api/hi-environment/raw?file={}", urlencoding_lite(bad));
        let (status, _) = get_json_at(&app, &uri).await;
        assert_eq!(
            status,
            StatusCode::UNPROCESSABLE_ENTITY,
            "'{bad}' must be refused as a path, not resolved"
        );
    }

    let (status, _) = get_json_at(&app, "/api/hi-environment/raw?file=nope.dat").await;
    assert_eq!(status, StatusCode::NOT_FOUND);
}

/// Minimal percent-encoding for the few characters these tests need; avoids a
/// dependency for one line.
fn urlencoding_lite(s: &str) -> String {
    s.chars()
        .map(|c| match c {
            '/' => "%2F".to_string(),
            '\\' => "%5C".to_string(),
            '.' | '-' | '_' | '~' => c.to_string(),
            c if c.is_ascii_alphanumeric() => c.to_string(),
            c => format!("%{:02X}", c as u32),
        })
        .collect()
}

// --- script console ---------------------------------------------------------

/// A server that lets any client run scripts, which is what an in-process
/// request (no connection, so no address) needs.
async fn script_app(work: &tempfile::TempDir, mode: &str) -> axum::Router {
    let cli = Cli::parse_from([
        "srtc-viewer",
        "--work-dir",
        work.path().to_str().unwrap(),
        "--script-console",
        mode,
    ]);
    app(
        AppState::from_cli(&cli).await.expect("building state"),
        None,
    )
}

async fn post_json(
    app: &axum::Router,
    uri: &str,
    body: serde_json::Value,
) -> (StatusCode, serde_json::Value) {
    let res = app
        .clone()
        .oneshot(
            Request::builder()
                .method("POST")
                .uri(uri)
                .header("content-type", "application/json")
                .header("host", "localhost:8081")
                .body(Body::from(body.to_string()))
                .unwrap(),
        )
        .await
        .unwrap();
    (res.status(), body_json(res).await)
}

async fn get_json(app: &axum::Router, uri: &str) -> serde_json::Value {
    let res = app
        .clone()
        .oneshot(
            Request::builder()
                .uri(uri)
                .header("host", "localhost:8081")
                .body(Body::empty())
                .unwrap(),
        )
        .await
        .unwrap();
    body_json(res).await
}

/// Poll a job until it leaves `running`.
async fn finished(app: &axum::Router, id: &str) -> serde_json::Value {
    for _ in 0..600 {
        let snap = get_json(app, &format!("/api/jobs/{id}")).await;
        if snap["status"] != "running" {
            return snap;
        }
        tokio::time::sleep(std::time::Duration::from_millis(50)).await;
    }
    panic!("job {id} never finished");
}

#[tokio::test]
async fn script_console_refuses_a_client_it_cannot_place_on_this_machine() {
    // The default mode. An in-process request has no connection address, which
    // must read as "not known to be local", never as local.
    let work = tempfile::tempdir().unwrap();
    let app = script_app(&work, "local").await;
    let status = get_json(&app, "/api/script/status").await;
    assert_eq!(status["available"], false, "{status}");
    let (code, body) = post_json(
        &app,
        "/api/jobs/script",
        serde_json::json!({ "code": "print(1)" }),
    )
    .await;
    assert_eq!(code, StatusCode::FORBIDDEN, "{body}");
    assert!(
        !work.path().join("scripts").exists(),
        "a refused script must not be written to disk"
    );
}

#[tokio::test]
async fn script_console_runs_a_script_in_its_own_folder() {
    let work = tempfile::tempdir().unwrap();
    let app = script_app(&work, "on").await;
    let code = "import os\n\
                print('deck', os.path.basename(os.environ['SRTC_VIEWER_DECK']))\n\
                print('engine', os.environ['SRTC_BIN'])\n\
                open('out.txt', 'w').write('42')\n";
    let (status, started) = post_json(
        &app,
        "/api/jobs/script",
        serde_json::json!({ "code": code, "deck_text": "c a model\n" }),
    )
    .await;
    assert_eq!(status, StatusCode::OK, "{started}");
    let snap = finished(&app, started["job_id"].as_str().unwrap()).await;
    assert_eq!(snap["status"], "done", "{snap}");
    let log = snap["log_tail"].as_str().unwrap();
    assert!(log.contains("deck model.deck"), "{log}");
    assert!(
        log.contains("engine /"),
        "the engine path is absolute: {log}"
    );

    let dir = work.path().join(started["dir"].as_str().unwrap());
    assert_eq!(snap["result"]["dir"], started["dir"]);
    assert_eq!(std::fs::read_to_string(dir.join("out.txt")).unwrap(), "42");
    assert_eq!(
        std::fs::read_to_string(dir.join("script.py")).unwrap(),
        code
    );
    assert_eq!(
        std::fs::read_to_string(dir.join("model.deck")).unwrap(),
        "c a model\n"
    );
}

#[tokio::test]
async fn script_console_reports_a_python_error() {
    let work = tempfile::tempdir().unwrap();
    let app = script_app(&work, "on").await;
    let (_, started) = post_json(
        &app,
        "/api/jobs/script",
        serde_json::json!({ "code": "raise ValueError('no such detector')" }),
    )
    .await;
    let snap = finished(&app, started["job_id"].as_str().unwrap()).await;
    assert_eq!(snap["status"], "failed", "{snap}");
    assert!(
        snap["error"]
            .as_str()
            .unwrap()
            .contains("ValueError: no such detector"),
        "{snap}"
    );
}

#[cfg(unix)]
#[tokio::test]
async fn script_console_stop_ends_the_script_and_what_it_started() {
    let work = tempfile::tempdir().unwrap();
    let app = script_app(&work, "on").await;
    // The script starts a child that would write a file after 3 s. Stopping the
    // script must stop the child too.
    let code = "import subprocess, sys, time\n\
                subprocess.Popen([sys.executable, '-c', \
                \"import time; time.sleep(3); open('late.txt','w').write('x')\"])\n\
                print('started', flush=True)\n\
                time.sleep(600)\n";
    let (_, started) = post_json(
        &app,
        "/api/jobs/script",
        serde_json::json!({ "code": code }),
    )
    .await;
    let id = started["job_id"].as_str().unwrap().to_string();
    for _ in 0..200 {
        let snap = get_json(&app, &format!("/api/jobs/{id}")).await;
        if snap["log_tail"].as_str().unwrap_or("").contains("started") {
            break;
        }
        tokio::time::sleep(std::time::Duration::from_millis(50)).await;
    }
    let (code, body) = post_json(
        &app,
        &format!("/api/jobs/{id}/cancel"),
        serde_json::json!({}),
    )
    .await;
    assert_eq!(code, StatusCode::OK, "{body}");
    let snap = finished(&app, &id).await;
    assert_eq!(snap["status"], "failed");
    assert!(
        snap["error"]
            .as_str()
            .unwrap()
            .contains("stopped by the user"),
        "{snap}"
    );

    tokio::time::sleep(std::time::Duration::from_secs(4)).await;
    let dir = work.path().join(started["dir"].as_str().unwrap());
    assert!(
        !dir.join("late.txt").exists(),
        "the script's child outlived the stop"
    );

    // A finished job cannot be stopped again.
    let (code, _) = post_json(
        &app,
        &format!("/api/jobs/{id}/cancel"),
        serde_json::json!({}),
    )
    .await;
    assert_eq!(code, StatusCode::CONFLICT);
}

#[tokio::test]
async fn script_console_describes_the_package_for_the_editor() {
    // A stand-in package, so the test needs neither numpy nor the checkout. The
    // real one is described in python/tests/test_script_api.py.
    let pkg = tempfile::tempdir().unwrap();
    std::fs::create_dir(pkg.path().join("srtc")).unwrap();
    std::fs::write(
        pkg.path().join("srtc/__init__.py"),
        "from __future__ import annotations\n\
         __version__ = '9.9'\n\
         __all__ = ['Geometry', 'adjoint', 'Result']\n\
         class Result:\n\
         \x20   def dose(self, unit: str = 'rad') -> float:\n\
         \x20       'The dose.'\n\
         class Geometry:\n\
         \x20   'A set of bodies.\\n\\nMore.'\n\
         \x20   def __init__(self, title: str | None = None):\n\
         \x20       self.title = title\n\
         \x20   @classmethod\n\
         \x20   def from_file(cls, path) -> Geometry: ...\n\
         \x20   @property\n\
         \x20   def world(self) -> float: ...\n\
         def adjoint(geometry, *, histories: int = 2000) -> Result:\n\
         \x20   'Run it.'\n",
    )
    .unwrap();
    std::env::set_var("PYTHONPATH", pkg.path());
    let work = tempfile::tempdir().unwrap();
    let app = script_app(&work, "on").await;
    let api = get_json(&app, "/api/script/api").await;
    assert_eq!(api["version"], "9.9", "{api}");
    let geometry = &api["members"]["Geometry"];
    assert_eq!(geometry["kind"], "class");
    assert_eq!(geometry["doc"], "A set of bodies.");
    assert_eq!(geometry["sig"], "(title: str | None = None)");
    assert_eq!(geometry["members"]["from_file"]["sig"], "(path)");
    assert_eq!(geometry["members"]["from_file"]["returns"], "Geometry");
    assert_eq!(geometry["members"]["world"]["kind"], "property");
    assert_eq!(geometry["members"]["title"]["kind"], "property");
    assert_eq!(api["members"]["adjoint"]["returns"], "Result");
    assert_eq!(
        api["members"]["adjoint"]["sig"],
        "(geometry, *, histories: int = 2000)"
    );
    assert_eq!(
        api["members"]["Result"]["members"]["dose"]["sig"],
        "(unit: str = 'rad')"
    );

    // Refused like the rest of the console.
    let local = script_app(&work, "local").await;
    let res = local
        .oneshot(
            Request::builder()
                .uri("/api/script/api")
                .body(Body::empty())
                .unwrap(),
        )
        .await
        .unwrap();
    assert_eq!(res.status(), StatusCode::FORBIDDEN);
}
