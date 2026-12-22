import { useCallback, useEffect, useMemo, useState } from "react";
import {
  deleteResult,
  fetchResultFile,
  getResultDetail,
  getResultParsed,
  getResultSpectrum,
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

import { CurveViewer } from "./CurveViewer";
import { forgetAllRuns, forgetRun } from "./report/loadRunReport";
import { RunReportView } from "./RunReportView";
import { ResultsPopup } from "./ResultsPopup";
import { CsvPopup, RaytraceRunPopup } from "./ResultsViews";
import { basisFromRecord, parseRunRecord, sourceLines, type RunRecord } from "./runRecord";
import type { SpectrumTimeUnit } from "./spectrumUnits";
import { UNRECORDED_NOTE } from "./unrecorded";

type Duration = { value: number; unit: SpectrumTimeUnit };

// Run history: every raytrace / adjoint / dose-depth run the server has on disk,
// with each run's inputs and outputs linked. Nothing heavy is loaded because the
// tab is open — a run's file list is fetched when its row is expanded, and a file's
// contents only when that file is clicked (the same lazy pattern as the per-detector
// spectra in ResultsPopup). That matters: the history routinely runs to hundreds of
// folders and a gigabyte, and a single tracks.json can be tens of MB.

/** Run kinds with detectors to report. A dose-depth run is a curve. */
const REPORT_KINDS: RunKind[] = ["raytrace", "adjoint_mc", "forward_3d", "geant4_adjoint"];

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
function FilePreview({ runId, file, unitNote }: { runId: string; file: RunFileRef; unitNote?: string }) {
  const [popup, setPopup] = useState<"table" | "plot" | null>(null);
  const isCsv = /\.(csv|dat)$/i.test(file.name);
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
        {isCsv && (
          <>
            <button className="linkbtn" title="open as a table in a pop-out" onClick={() => setPopup("table")}>
              table
            </button>
            <button className="linkbtn" title="plot the numeric columns in a pop-out" onClick={() => setPopup("plot")}>
              plot
            </button>
          </>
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
      {popup && (
        <CsvPopup
          runId={runId}
          relPath={file.rel_path}
          name={file.name}
          initial={popup}
          unitNote={unitNote}
          onClose={() => setPopup(null)}
        />
      )}
    </div>
  );
}

/** The printout: every spectrum file the run used and how each was read. */
function SourcesBlock({ record, detail }: { record: RunRecord | null; detail: RunDetail }) {
  const [copied, setCopied] = useState(false);
  const lines = useMemo(() => {
    if (record) return sourceLines(record);
    const files = detail.inputs.filter((f) => f.role === "source spectrum").map((f) => f.name);
    return [
      "not recorded: this run was made before the viewer stored its sources",
      files.length > 0
        ? `spectrum files in the folder (as handed to the engine, names not kept): ${files.join(", ")}`
        : detail.kind === "raytrace"
          ? "the spectrum handed to the engine is the SPECTRUM block of raytrace.deck"
          : "no spectrum file in the folder",
      "figures are per day if every source was a flux, a total if any was a fluence",
    ];
  }, [record, detail]);
  return (
    <>
      <div className="ressec">
        Sources{record?.label ? ` · ${record.label}` : ""}
        <button
          className="linkbtn"
          style={{ marginLeft: 8 }}
          onClick={() => {
            void navigator.clipboard?.writeText(lines.join("\n"));
            setCopied(true);
          }}
        >
          {copied ? "copied" : "copy"}
        </button>
      </div>
      <pre className="resfile-body" style={{ whiteSpace: "pre-wrap" }}>
        {lines.join("\n")}
      </pre>
    </>
  );
}

/** "Open results": the pop-out a run of this kind shows when it finishes. */
function RunResults({
  run,
  record,
  duration,
  onReport,
}: {
  run: RunSummary;
  record: RunRecord | null;
  duration: Duration;
  onReport: () => void;
}) {
  const [open, setOpen] = useState(false);
  const [parsed, setParsed] = useState<{ kind: RunKind; result: any } | null>(null);
  const [error, setError] = useState<string | null>(null);
  const basis = useMemo(() => (record ? basisFromRecord(record, duration) : null), [record, duration]);
  const isCurve = run.kind === "dose_depth";

  const show = async () => {
    setError(null);
    setOpen(true);
    if (isCurve || parsed) return;
    try {
      setParsed(await getResultParsed(run.id));
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
    }
  };

  if (!["raytrace", "adjoint_mc", "forward_3d", "geant4_adjoint", "dose_depth"].includes(run.kind)) return null;
  if (isCurve && !record?.curve) {
    return (
      <div className="muted small" style={{ margin: "4px 0" }}>
        The curve this run wrote is not recorded in its folder; open it from the 1D Transport or Raytrace tab's
        curve list.
      </div>
    );
  }
  const perSource = run.kind === "forward_3d" || record?.engineBasis === "per_source";
  const title = `${KIND_LABEL[run.kind]} · ${record?.label ?? run.id}`;
  return (
    <div style={{ margin: "6px 0" }}>
      <button className="btn" onClick={show}>
        Open results
      </button>
      {REPORT_KINDS.includes(run.kind) && (
        <button
          className="btn"
          style={{ marginLeft: 6 }}
          title="Every detector's dose and transported spectrum as one HTML file to share. A run of several detectors or sources is one report, gathered from all its jobs."
          onClick={onReport}
        >
          HTML report
        </button>
      )}
      {error && <div className="err">{error}</div>}
      {open && isCurve && (
        <CurveViewer curveName={record!.curve!} duration={duration} onClose={() => setOpen(false)} />
      )}
      {open && !isCurve && parsed && parsed.result == null && (
        <div className="muted small">This run wrote no result file (it may have failed or been stopped).</div>
      )}
      {open && !isCurve && parsed?.result != null && run.kind === "raytrace" && (
        <RaytraceRunPopup
          title={title}
          result={parsed.result}
          runId={run.id}
          environmentKey={record?.environmentKey}
          basis={basis ?? undefined}
          duration={duration}
          onClose={() => setOpen(false)}
        />
      )}
      {open && !isCurve && parsed?.result != null && run.kind !== "raytrace" && (
        <ResultsPopup
          result={parsed.result}
          basis={basis ?? undefined}
          perSource={perSource}
          unrecorded={!record}
          pointSpectrumFetcher={(id) => getResultSpectrum(run.id, id)}
          onClose={() => setOpen(false)}
        />
      )}
    </div>
  );
}

function RunRow({
  run,
  expanded,
  inReport,
  onToggle,
  onDeleted,
  onReport,
  duration,
}: {
  run: RunSummary;
  expanded: boolean;
  /** Part of the launch the open report covers. */
  inReport: boolean;
  onToggle: () => void;
  onDeleted: () => void;
  onReport: () => void;
  duration: Duration;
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
    <div className={`resrun${expanded ? " open" : ""}${inReport ? " inreport" : ""}`} id={`run-${run.id}`}>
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
              <RunResults run={run} record={parseRunRecord(detail.basis)} duration={duration} onReport={onReport} />
              <SourcesBlock record={parseRunRecord(detail.basis)} detail={detail} />
              {detail.inputs.length > 0 && (
                <>
                  <div className="ressec">Inputs</div>
                  {detail.inputs.map((f) => (
                    <FilePreview key={f.rel_path} runId={run.id} file={f} unitNote={unitNoteFor(parseRunRecord(detail.basis))} />
                  ))}
                </>
              )}
              {detail.outputs.length > 0 && (
                <>
                  <div className="ressec">Outputs</div>
                  {detail.outputs.map((f) => (
                    <FilePreview key={f.rel_path} runId={run.id} file={f} unitNote={unitNoteFor(parseRunRecord(detail.basis))} />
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
                          forgetRun(run.id);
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

/** What the units in a run's own files mean: the engine writes per-day column
 *  names whatever the source was, so the note says which reading holds. */
function unitNoteFor(record: RunRecord | null): string {
  if (!record) return UNRECORDED_NOTE;
  return {
    per_day:
      "Values are as the engine wrote them: PER DAY (every source of this run is a flux). The mission total is this times the mission duration in days.",
    total:
      "Values are as the engine wrote them: a TOTAL for the fluence as loaded. A column named per day (dose_rad_day) is a total here.",
    mixed:
      "Values are as the engine wrote them: the fluence total plus ONE DAY of each flux source. A column named per day (dose_rad_day) is that sum.",
    per_source: "Values are per source particle (flux 1/cm²/source, dose MeV/g/source).",
  }[record.engineBasis];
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

export function ResultsTab({ refreshKey, duration }: { refreshKey?: number; duration: Duration }) {
  const [runs, setRuns] = useState<RunSummary[] | null>(null);
  const [totalBytes, setTotalBytes] = useState(0);
  const [error, setError] = useState<string | null>(null);
  const [openId, setOpenId] = useState<string | null>(null);
  const [kind, setKind] = useState<RunKind | "all">("all");
  const [tick, setTick] = useState(0);

  const [reportOf, setReportOf] = useState<RunSummary | null>(null);
  const [reportIds, setReportIds] = useState<string[]>([]);

  const reload = useCallback(() => {
    forgetAllRuns();
    setTick((t) => t + 1);
  }, []);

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

  // ◀ ▶ in the report: the nearest reportable row above / below the open
  // launch in the list as filtered, skipping the launch's own rows.
  const step = useMemo(() => {
    if (!reportOf) return { prev: undefined, next: undefined };
    const inLaunch = new Set(reportIds.length > 0 ? reportIds : [reportOf.id]);
    const idx = shown.map((r, i) => (inLaunch.has(r.id) ? i : -1)).filter((i) => i >= 0);
    const top = idx.length > 0 ? Math.min(...idx) : shown.findIndex((r) => r.id === reportOf.id);
    const bottom = idx.length > 0 ? Math.max(...idx) : top;
    const ok = (r: RunSummary) => REPORT_KINDS.includes(r.kind) && !inLaunch.has(r.id);
    const prev = top > 0 ? [...shown.slice(0, top)].reverse().find(ok) : undefined;
    const next = bottom >= 0 ? shown.slice(bottom + 1).find(ok) : undefined;
    const go = (r: RunSummary | undefined) =>
      r
        ? () => {
            setReportIds([]);
            setReportOf(r);
            setOpenId(r.id);
            document.getElementById(`run-${r.id}`)?.scrollIntoView({ block: "nearest" });
          }
        : undefined;
    return { prev: go(prev), next: go(next) };
  }, [reportOf, reportIds, shown]);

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
        for its sources, its results in a pop-out, an HTML report of every detector to
        share, and its files (each CSV opens as a table or a plot).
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
            inReport={!!reportOf && reportIds.includes(r.id)}
            onToggle={() => setOpenId(openId === r.id ? null : r.id)}
            onDeleted={reload}
            onReport={() => {
              setReportIds([]);
              setReportOf(r);
            }}
            duration={duration}
          />
        ))}
      </div>

      {runs && runs.length > 0 && <PrunePanel onPruned={reload} />}

      {reportOf && runs && (
        <RunReportView
          anchor={reportOf}
          runs={runs}
          duration={duration}
          onPrev={step.prev}
          onNext={step.next}
          onLaunch={setReportIds}
          onClose={() => {
            setReportOf(null);
            setReportIds([]);
          }}
        />
      )}
    </div>
  );
}
