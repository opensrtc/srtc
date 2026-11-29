// Which server am I talking to, and is my tab stale?
//
// Two failure modes this closes. First, silent version ambiguity: a viewer left
// running for days is indistinguishable from a freshly deployed one, so a fix that
// "didn't work" may simply not be running. The commit is now on screen. Second, a
// browser holding an old bundle across a deploy — the SPA re-checks /api/health and
// prompts for a reload when the backend's commit changes underneath it.
//
// The baseline is whatever commit answered on load, so this needs no build-time
// coupling between the frontend and backend images; it detects the backend moving,
// which in this repo's compose stack is what a deploy does.
import { useCallback, useEffect, useRef, useState } from "react";
import { getHealth, type HealthInfo } from "./api";
import { DataBanner } from "./DataBanner";

const POLL_MS = 60_000;

export default function BuildInfo() {
  const [info, setInfo] = useState<HealthInfo | null>(null);
  const [stale, setStale] = useState(false);
  // Commit observed on first successful poll; null until then.
  const baseline = useRef<string | null>(null);

  // Held in a ref so the banner can force a re-poll the moment a rebuild
  // finishes, rather than leaving a fixed problem on screen for up to a minute.
  const checkRef = useRef<() => void>(() => {});
  const refresh = useCallback(() => checkRef.current(), []);

  useEffect(() => {
    let cancelled = false;

    const check = async () => {
      let health: HealthInfo;
      try {
        health = await getHealth();
      } catch {
        // A failed poll means the server is restarting or unreachable. Neither is
        // a version mismatch, so leave the last known state alone.
        return;
      }
      if (cancelled) return;
      setInfo(health);
      const commit = health.git_commit;
      if (!commit || commit === "unknown") return;
      if (baseline.current === null) {
        baseline.current = commit;
      } else if (baseline.current !== commit) {
        setStale(true);
      }
    };
    checkRef.current = () => void check();

    void check();
    const timer = window.setInterval(() => void check(), POLL_MS);
    // Re-check on focus too: a tab parked overnight should notice a deploy the
    // moment someone comes back to it, not up to a poll interval later.
    const onFocus = () => void check();
    window.addEventListener("focus", onFocus);
    return () => {
      cancelled = true;
      window.clearInterval(timer);
      window.removeEventListener("focus", onFocus);
    };
  }, []);

  if (!info) return null;

  const commit = info.git_commit && info.git_commit !== "unknown" ? info.git_commit : null;
  const label = [info.version ? `v${info.version}` : null, commit].filter(Boolean).join(" · ");

  return (
    <>
      {/* A disowned data volume is not a "reload to fix" condition like a redeploy
          — it needs the libraries rebuilt — so it gets its own persistent notice
          with no dismiss affordance. Physics jobs return 409 for as long as it is
          showing. `DataBanner` works out which layer is behind and whether this
          server can rebuild it itself. */}
      <DataBanner info={info} onRefresh={refresh} />
      {stale && (
        <div className="overlay update-banner">
          <span>
            The server was updated to <code>{commit}</code>. Reload to pick up the new version.
          </span>
          {/* Assets are fingerprinted and index.html is served no-store, so a plain
              reload is enough — no cache-busting query needed. */}
          <button onClick={() => window.location.reload()}>Reload</button>
        </div>
      )}
      <div
        className="overlay buildinfo"
        title={`srtc-viewer ${info.version ?? "?"}\ncommit ${info.git_commit ?? "unknown"}\nbuilt ${
          info.built_at ?? "unknown"
        }\nphysics data ${info.data_status ?? "unknown"}${
          info.data_version ? ` (${info.data_version})` : ""
        }`}
      >
        {label || "build unknown"}
      </div>
    </>
  );
}
