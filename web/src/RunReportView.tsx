import { useEffect, useMemo, useState } from "react";
import type { RunSummary } from "./api";
import { loadRunReport, type LoadedReport } from "./report/loadRunReport";
import { downloadHtml, reportFileName, reportHtml } from "./report/reportHtml";
import type { SpectrumTimeUnit } from "./spectrumUnits";
import { usePersisted } from "./usePersisted";

function fmtBytes(n: number): string {
  if (n < 1024 * 1024) return `${Math.max(1, Math.round(n / 1024))} KB`;
  return `${(n / 1024 / 1024).toFixed(1)} MB`;
}

/** The HTML report for one run of the history: the file itself, shown in a
 *  frame (so what is on screen is what downloads, and its styles stay out of
 *  the viewer's), with a download button and ◀ ▶ to the neighbouring runs. */
export function RunReportView({
  anchor,
  runs,
  duration,
  onPrev,
  onNext,
  onLaunch,
  onClose,
}: {
  anchor: RunSummary;
  /** The whole history, unfiltered: a launch's other jobs are found in it. */
  runs: RunSummary[];
  duration: { value: number; unit: SpectrumTimeUnit };
  /** Step to the next launch up / down the list; undefined at either end. */
  onPrev?: () => void;
  onNext?: () => void;
  /** The folders the shown report covers, so the list can mark them. */
  onLaunch?: (ids: string[]) => void;
  onClose: () => void;
}) {
  const [includeGeometry, setIncludeGeometry] = usePersisted("srtc.report.includeGeometry", true);
  const [status, setStatus] = useState<string | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [loaded, setLoaded] = useState<LoadedReport | null>(null);
  const [html, setHtml] = useState<string | null>(null);

  useEffect(() => {
    let alive = true;
    setError(null);
    setHtml(null);
    setStatus("…");
    loadRunReport(anchor, runs, {
      duration,
      includeGeometry,
      onStatus: (s) => alive && setStatus(s),
    })
      .then(async (r) => {
        if (!alive) return;
        setLoaded(r);
        onLaunch?.(r.ids);
        setStatus("building the report…");
        const h = await reportHtml(r.data);
        if (!alive) return;
        setHtml(h);
        setStatus(null);
      })
      .catch((e) => {
        if (!alive) return;
        setError(e instanceof Error ? e.message : String(e));
        setStatus(null);
      });
    return () => {
      alive = false;
    };
    // `runs` changes identity on every history refresh; the launch is the anchor's.
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [anchor.id, includeGeometry, duration.value, duration.unit]);

  // Keyboard stepping, as the detector stepper does it.
  useEffect(() => {
    const onKey = (e: KeyboardEvent) => {
      if (e.key === "Escape") onClose();
      else if (e.key === "ArrowLeft" && onPrev) onPrev();
      else if (e.key === "ArrowRight" && onNext) onNext();
    };
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, [onPrev, onNext, onClose]);

  const bytes = useMemo(() => (html ? new Blob([html]).size : 0), [html]);
  const summary = loaded?.data.summaries?.[0];

  return (
    <div className="overlay spectrum-backdrop" onClick={onClose}>
      <div className="runreport" onClick={(e) => e.stopPropagation()}>
        <div className="popup-head">
          <span className="popup-title">
            Report · {loaded ? loaded.data.title : anchor.id}
            {loaded && loaded.ids.length > 1 ? ` · ${loaded.ids.length} jobs` : ""}
          </span>
          <div className="winbtns">
            <button className="chip" disabled={!onPrev} title="newer run (←)" onClick={onPrev}>
              ◀
            </button>
            <button className="chip" disabled={!onNext} title="older run (→)" onClick={onNext}>
              ▶
            </button>
            <label className="runreport-opt" title="The 3D geometry makes the file larger, by a lot for an imported CAD model.">
              <input type="checkbox" checked={includeGeometry} onChange={(e) => setIncludeGeometry(e.target.checked)} />{" "}
              include 3D geometry
            </label>
            <button
              className="btn"
              disabled={!html}
              onClick={() =>
                html && downloadHtml(html, reportFileName(`${summary?.heading ?? "run"}_${loaded?.ids[0] ?? anchor.id}`))
              }
            >
              Download HTML{html ? ` (${fmtBytes(bytes)})` : ""}
            </button>
            <button className="rm" title="close (Esc)" onClick={onClose}>
              ✕
            </button>
          </div>
        </div>
        {error && <div className="err">{error}</div>}
        {status && <div className="muted small runreport-status">{status}</div>}
        {html && (
          <iframe
            className="runreport-frame"
            title="run report"
            // Scripts only: the report runs its own React and WebGL, and gets no
            // access to the viewer's page, storage or session.
            sandbox="allow-scripts"
            srcDoc={html}
          />
        )}
      </div>
    </div>
  );
}
