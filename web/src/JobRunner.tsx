import { useCallback, useEffect, useRef, useState } from "react";
import { getJob, JobSnapshot } from "./api";

interface Props {
  runLabel: string;
  disabled?: boolean;
  /// Reasons the run cannot start yet. The button stays CLICKABLE while
  /// blocked — clicking lists the missing selections (and console.warns them)
  /// instead of silently doing nothing like a disabled button would.
  blockers?: string[];
  /// Starts the job and returns its id; null when the user cancelled.
  start: () => Promise<string | null>;
  renderResult: (result: any) => React.ReactNode;
  /// `jobId` lets the caller pull tracks separately (`getJobTracks`) when
  /// `result.tracks_available` is set — tracks aren't included in `result`.
  onResult?: (result: any, jobId: string) => void;
  /// When set, the started job's id (not its result) is cached in
  /// localStorage under this key, so a browser refresh re-polls the same
  /// backend job instead of losing it — the job registry lives in the server
  /// process and survives a page reload, just not a server restart. Stale ids
  /// (server restarted) are dropped on the first failed poll.
  persistKey?: string;
}

// Pull the latest `[phase] i/n (p%)` progress out of the streamed job log
// (mc3d transport phases and the raytrace ray fan share the format).
function parseProgress(log: string): { phase: string; pct: number; count?: string } | null {
  const re = /\[(adjoint|forward|raytrace)\][^\n]*?(\d+\/\d+)?[^\n]*?\((\d+)%\)/g;
  let m: RegExpExecArray | null;
  let last: { phase: string; pct: number; count?: string } | null = null;
  while ((m = re.exec(log)) !== null)
    last = { phase: m[1], pct: parseInt(m[3], 10), count: m[2] };
  return last;
}

// Runs a backend job (raytrace/adjoint), polls it, and shows status + streamed
// log tail + result.
export function JobRunner({
  runLabel,
  disabled,
  blockers,
  start,
  renderResult,
  onResult,
  persistKey,
}: Props) {
  const [job, setJob] = useState<JobSnapshot | null>(null);
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [blocked, setBlocked] = useState<string[] | null>(null);
  const timer = useRef<number | null>(null);

  const poll = useCallback(
    (id: string) => {
      const tick = async () => {
        try {
          const snap = await getJob(id);
          setJob(snap);
          if (snap.status === "running") {
            timer.current = window.setTimeout(tick, 1000);
          } else if (snap.status === "done" && onResult) {
            onResult(snap.result, id);
          }
        } catch (e) {
          setError(e instanceof Error ? e.message : String(e));
          // The cached id no longer resolves (server restarted since) — drop it
          // so we don't keep trying to resume a dead job on every reload.
          if (persistKey) localStorage.removeItem(persistKey);
        }
      };
      tick();
    },
    [onResult, persistKey],
  );

  const run = useCallback(async () => {
    if (blockers && blockers.length > 0) {
      console.warn(`${runLabel}: run blocked —`, blockers);
      setBlocked(blockers);
      return;
    }
    setBlocked(null);
    setBusy(true);
    setError(null);
    setJob(null);
    try {
      const id = await start();
      if (id === null) return;
      if (persistKey) localStorage.setItem(persistKey, id);
      poll(id);
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
    } finally {
      setBusy(false);
    }
  }, [start, poll, blockers, runLabel, persistKey]);

  // Resume a job cached before an accidental refresh — this just re-polls the
  // same server-side job id, it does not start a new run.
  useEffect(() => {
    if (!persistKey) return;
    const id = localStorage.getItem(persistKey);
    if (id) poll(id);
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [persistKey]);

  useEffect(
    () => () => {
      if (timer.current) window.clearTimeout(timer.current);
    },
    [],
  );

  const running = job?.status === "running";
  const prog = running ? parseProgress(job?.log_tail ?? "") : null;
  // Physics warnings (e.g. a source energy above the multigroup ceiling, which
  // silently clamps transport) are emitted on stderr and land in the log tail,
  // where a long progress stream pushes them out of view. Lift them out so a
  // result that is quietly wrong can't be read as a result that is fine.
  const warnings = (job?.log_tail ?? "")
    .split("\n")
    .filter((l) => l.includes("WARNING"))
    .slice(-4);
  return (
    <div className="jobrunner">
      <button disabled={disabled || busy || running} onClick={run}>
        {running ? "Running…" : runLabel}
      </button>
      {blocked && blocked.length > 0 && (
        <div className="run-problems">
          <div className="save-err" style={{ fontWeight: 600 }}>
            Cannot run yet — {blocked.length} selection{blocked.length > 1 ? "s" : ""} missing:
          </div>
          <ul style={{ margin: "4px 0 0", paddingLeft: 18 }}>
            {blocked.map((b, i) => (
              <li key={i} className="save-err" style={{ fontWeight: 400 }}>
                {b}
              </li>
            ))}
          </ul>
        </div>
      )}
      {error && <div className="save-err">{error}</div>}
      {running && (
        <div className="progresswrap">
          <div className="progresslabel">
            {prog
              ? `${prog.phase}${prog.count ? ` ${prog.count}` : ""} · ${prog.pct}%`
              : "starting…"}
          </div>
          <div className={`progressbar${prog ? "" : " indeterminate"}`}>
            <div className="progressfill" style={prog ? { width: `${prog.pct}%` } : undefined} />
          </div>
        </div>
      )}
      {job && (
        <div className="jobstatus">
          <div className={`jobbadge ${job.status}`}>{job.status}</div>
          {warnings.length > 0 && (
            <div className="run-problems">
              {warnings.map((w, i) => (
                <div key={i} className="save-err" style={{ fontWeight: 400 }}>
                  {w.replace(/^\[[a-z0-9]+\]\s*/i, "")}
                </div>
              ))}
            </div>
          )}
          {job.status === "done" && <div className="jobresult">{renderResult(job.result)}</div>}
          {job.status === "failed" && <div className="save-err">{job.error}</div>}
          {job.log_tail && <pre className="joblog">{job.log_tail.slice(-1600)}</pre>}
        </div>
      )}
    </div>
  );
}
