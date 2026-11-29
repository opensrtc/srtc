import { useCallback, useEffect, useMemo, useState } from "react";
import {
  deleteResult,
  fetchResultFile,
  getResultDetail,
  listResults,
  pruneResults,
  resultFileUrl,
} from "./api";
import type {
  PruneResponse,
  RunDetail,
  RunFileRef,
  RunKind,
  RunSummary,
} from "./api";

// Run history: every raytrace / adjoint / dose-depth run the server has on disk,
// with each run's inputs and outputs linked. Nothing heavy is loaded because the
// tab is open — a run's file list is fetched when its row is expanded, and a file's
// contents only when that file is clicked (the same lazy pattern as the per-detector
// spectra in ResultsPopup). That matters: the history routinely runs to hundreds of
// folders and a gigabyte, and a single tracks.json can be tens of MB.

/** Preview cap. Above this a file is download-only — never inlined into the page. */
const PREVIEW_CAP = 512 * 1024;

const KIND_LABEL: Record<RunKind, string> = {
  raytrace: "Raytrace",
  adjoint_mc: "Adjoint MC",
  forward_3d: "Forward 3D",
  geant4_adjoint: "Geant4 adjoint",
  dose_depth: "Dose-depth",
  other: "Other",
  empty: "Empty",
};

function fmtBytes(n: number): string {
  if (n < 1024) return `${n} B`;
  if (n < 1024 * 1024) return `${(n / 1024).toFixed(0)} KB`;
  if (n < 1024 * 1024 * 1024) return `${(n / 1024 / 1024).toFixed(1)} MB`;
  return `${(n / 1024 / 1024 / 1024).toFixed(2)} GB`;
}

function fmtWhen(unix: number): string {
  if (!unix) return "unknown";
  return new Date(unix * 1000).toLocaleString();
}

/** CSV / JSON / text preview of one file, fetched on click. */
function FilePreview({ runId, file }: { runId: string; file: RunFileRef }) {
  const [state, setState] = useState<
    { status: "idle" | "loading" } | { status: "error"; message: string } | { status: "ok"; text: string; truncated: boolean }
  >({ status: "idle" });

  const tooBig = file.bytes > PREVIEW_CAP;

  const load = useCallback(async () => {
    setState({ status: "loading" });
    try {
      const r = await fetchResultFile(runId, file.rel_path, PREVIEW_CAP);
      setState({ status: "ok", text: r.text, truncated: r.truncated });
    } catch (e) {
      setState({ status: "error", message: e instanceof Error ? e.message : String(e) });
    }
  }, [runId, file.rel_path]);

  return (
    <div className="resfile">
      <div className="resfile-head">
        <span className="resfile-role">{file.role}</span>
        <span className="resfile-name" title={file.rel_path}>
          {file.name}
        </span>
        <span className="resfile-size">{fmtBytes(file.bytes)}</span>
        {!tooBig && state.status === "idle" && (
          <button className="linkbtn" onClick={load}>
            view
          </button>
        )}
        {state.status === "ok" && (
          <button className="linkbtn" onClick={() => setState({ status: "idle" })}>
            hide
          </button>
        )}
        <a className="linkbtn" href={resultFileUrl(runId, file.rel_path)} download={file.name}>
          download
        </a>
      </div>

      {state.status === "loading" && <div className="resfile-body muted">loading…</div>}
      {state.status === "error" && <div className="resfile-body err">{state.message}</div>}
      {state.status === "ok" && (
        <>
          {state.truncated && (
            <div className="muted small">
              showing the first {fmtBytes(PREVIEW_CAP)} of {fmtBytes(file.bytes)} — download for
              the whole file
            </div>
          )}
          <pre className="resfile-body">{state.text}</pre>
        </>
      )}
    </div>
  );
}

function RunRow({
  run,
  expanded,
  onToggle,
  onDeleted,
}: {
  run: RunSummary;
  expanded: boolean;
  onToggle: () => void;
  onDeleted: () => void;
}) {
  const [detail, setDetail] = useState<RunDetail | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [confirming, setConfirming] = useState(false);

  useEffect(() => {
    if (!expanded || detail) return;
    let alive = true;
    getResultDetail(run.id)
      .then((d) => alive && setDetail(d))
      .catch((e) => alive && setError(e instanceof Error ? e.message : String(e)));
    return () => {
      alive = false;
    };
  }, [expanded, detail, run.id]);

  return (
    <div className={expanded ? "resrun open" : "resrun"}>
      <div className="resrun-head" onClick={onToggle}>
        <span className="caret">{expanded ? "▾" : "▸"}</span>
        <span className={`kindbadge k-${run.kind}`}>{KIND_LABEL[run.kind]}</span>
        <span className="resrun-when">{fmtWhen(run.created_unix)}</span>
        <span className="resrun-meta">
          {run.file_count} file{run.file_count === 1 ? "" : "s"} · {fmtBytes(run.bytes)}
        </span>
        <span className="resrun-id" title={run.id}>
          {run.id}
        </span>
      </div>

      {expanded && (
        <div className="resrun-body">
          {error && <div className="err">{error}</div>}
          {!detail && !error && <div className="muted">loading…</div>}
          {detail && (
            <>
              {detail.inputs.length > 0 && (
                <>
                  <div className="ressec">Inputs</div>
                  {detail.inputs.map((f) => (
                    <FilePreview key={f.rel_path} runId={run.id} file={f} />
                  ))}
                </>
              )}
              {detail.outputs.length > 0 && (
                <>
                  <div className="ressec">Outputs</div>
                  {detail.outputs.map((f) => (
                    <FilePreview key={f.rel_path} runId={run.id} file={f} />
                  ))}
                </>
              )}
              {detail.external.length > 0 && (
                <>
                  <div className="ressec">Referenced</div>
                  {/* Paths outside the run folder (a dose-depth curve, the physics
                      library). Shown for provenance; not served by the file route. */}
                  {detail.external.map((r) => (
                    <div className="resext" key={`${r.label}:${r.path}`}>
                      <span className="resfile-role">{r.label}</span>
                      <code title={r.path}>{r.path}</code>
                    </div>
                  ))}
                </>
              )}

              <div className="resrun-actions">
                {!confirming ? (
                  <button className="linkbtn danger" onClick={() => setConfirming(true)}>
                    delete this run
                  </button>
                ) : (
                  <>
                    <span className="muted small">
                      Delete {run.id} and its {run.file_count} files?
                    </span>
                    <button
                      className="linkbtn danger"
                      onClick={async () => {
                        try {
                          await deleteResult(run.id);
                          onDeleted();
                        } catch (e) {
                          setError(e instanceof Error ? e.message : String(e));
                          setConfirming(false);
                        }
                      }}
                    >
                      yes, delete
                    </button>
                    <button className="linkbtn" onClick={() => setConfirming(false)}>
                      cancel
                    </button>
                  </>
                )}
              </div>
            </>
          )}
        </div>
      )}
    </div>
  );
}

/** Bulk cleanup. Always previews with a dry run first — a bulk delete driven by
 *  inferred metadata should never be one click. */
function PrunePanel({ onPruned }: { onPruned: () => void }) {
  const [mode, setMode] = useState<"age" | "keep">("keep");
  const [days, setDays] = useState(7);
  const [keep, setKeep] = useState(1);
  const [preview, setPreview] = useState<PruneResponse | null>(null);
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState<string | null>(null);

  const req = () =>
    mode === "age" ? { older_than_days: days } : { keep_latest_per_kind: keep };

  const doPreview = async () => {
    setBusy(true);
    setError(null);
    try {
      setPreview(await pruneResults({ ...req(), dry_run: true }));
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
    } finally {
      setBusy(false);
    }
  };

  const doDelete = async () => {
    setBusy(true);
    setError(null);
    try {
      const res = await pruneResults({ ...req(), dry_run: false });
      setPreview(null);
      if (res.errors.length) setError(res.errors.join("; "));
      onPruned();
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
    } finally {
      setBusy(false);
    }
  };

  return (
    <div className="prunepanel">
      <div className="ressec">Cleanup</div>
      <div className="prunerow">
        <label>
          <input
            type="radio"
            checked={mode === "keep"}
            onChange={() => {
              setMode("keep");
              setPreview(null);
            }}
          />{" "}
          keep newest
          <input
            className="numsm"
            type="number"
            min={0}
            value={keep}
            onChange={(e) => {
              setKeep(Math.max(0, Number(e.target.value)));
              setPreview(null);
            }}
          />
          of each type
        </label>
      </div>
      <div className="prunerow">
        <label>
          <input
            type="radio"
            checked={mode === "age"}
            onChange={() => {
              setMode("age");
              setPreview(null);
            }}
          />{" "}
          delete runs older than
          <input
            className="numsm"
            type="number"
            min={0}
            value={days}
            onChange={(e) => {
              setDays(Math.max(0, Number(e.target.value)));
              setPreview(null);
            }}
          />
          days
        </label>
      </div>

      <div className="prunerow">
        <button className="btn" disabled={busy} onClick={doPreview}>
          Preview
        </button>
        {preview && preview.removed.length > 0 && (
          <button className="btn danger" disabled={busy} onClick={doDelete}>
            Delete {preview.removed.length} run{preview.removed.length === 1 ? "" : "s"} (
            {fmtBytes(preview.bytes)})
          </button>
        )}
      </div>

      {error && <div className="err">{error}</div>}
      {preview && (
        <div className="prunepreview">
          {preview.removed.length === 0 ? (
            <span className="muted">Nothing matches — no runs would be removed.</span>
          ) : (
            <>
              <div className="muted small">
                Would remove {preview.removed.length} of them, freeing {fmtBytes(preview.bytes)}:
              </div>
              <div className="prunelist">
                {preview.removed.slice(0, 200).map((r) => (
                  <div key={r.id}>
                    <span className={`kindbadge k-${r.kind}`}>{KIND_LABEL[r.kind]}</span>{" "}
                    {fmtWhen(r.created_unix)} · {fmtBytes(r.bytes)}
                  </div>
                ))}
                {preview.removed.length > 200 && (
                  <div className="muted small">…and {preview.removed.length - 200} more</div>
                )}
              </div>
            </>
          )}
        </div>
      )}
    </div>
  );
}

export function ResultsTab({ refreshKey }: { refreshKey?: number }) {
  const [runs, setRuns] = useState<RunSummary[] | null>(null);
  const [totalBytes, setTotalBytes] = useState(0);
  const [error, setError] = useState<string | null>(null);
  const [openId, setOpenId] = useState<string | null>(null);
  const [kind, setKind] = useState<RunKind | "all">("all");
  const [tick, setTick] = useState(0);

  const reload = useCallback(() => setTick((t) => t + 1), []);

  useEffect(() => {
    let alive = true;
    listResults()
      .then((r) => {
        if (!alive) return;
        setRuns(r.runs);
        setTotalBytes(r.total_bytes);
        setError(null);
      })
      .catch((e) => alive && setError(e instanceof Error ? e.message : String(e)));
    return () => {
      alive = false;
    };
  }, [tick, refreshKey]);

  const counts = useMemo(() => {
    const c: Partial<Record<RunKind, number>> = {};
    for (const r of runs ?? []) c[r.kind] = (c[r.kind] ?? 0) + 1;
    return c;
  }, [runs]);

  const shown = useMemo(
    () => (runs ?? []).filter((r) => kind === "all" || r.kind === kind),
    [runs, kind],
  );

  return (
    <div className="resultstab">
      <div className="reshead">
        <strong>Run history</strong>
        <span className="muted small">
          {runs ? `${runs.length} runs · ${fmtBytes(totalBytes)}` : "…"}
        </span>
        <button className="linkbtn" onClick={reload}>
          refresh
        </button>
      </div>
      <p className="muted small">
        Every run on disk, newest first — including runs from earlier sessions. Expand one
        to see its inputs and outputs.
      </p>

      <div className="resfilter">
        <button className={kind === "all" ? "chip active" : "chip"} onClick={() => setKind("all")}>
          All {runs ? `(${runs.length})` : ""}
        </button>
        {(Object.keys(KIND_LABEL) as RunKind[])
          .filter((k) => (counts[k] ?? 0) > 0)
          .map((k) => (
            <button
              key={k}
              className={kind === k ? "chip active" : "chip"}
              onClick={() => setKind(k)}
            >
              {KIND_LABEL[k]} ({counts[k]})
            </button>
          ))}
      </div>

      {error && <div className="err">{error}</div>}
      {!runs && !error && <div className="muted">loading…</div>}
      {runs && shown.length === 0 && (
        <div className="muted">No runs yet — run a raytrace or an adjoint MC.</div>
      )}

      <div className="reslist">
        {shown.map((r) => (
          <RunRow
            key={r.id}
            run={r}
            expanded={openId === r.id}
            onToggle={() => setOpenId(openId === r.id ? null : r.id)}
            onDeleted={reload}
          />
        ))}
      </div>

      {runs && runs.length > 0 && <PrunePanel onPruned={reload} />}
    </div>
  );
}
