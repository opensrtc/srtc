// A dose-depth curve run, held above the 1D Transport tab.
//
// The tab unmounts on every tab switch, so a run whose progress lived there looked
// lost the moment the user went to do something else while it worked.
import { useCallback, useRef, useState } from "react";
import {
  awaitJob,
  startDoseDepthCurve,
  type CurveProgress,
  type DoseDepthCurveRequest,
} from "./api";

/** One curve of a run: a run makes one per shield material. */
export interface CurveJob {
  material: string;
  request: DoseDepthCurveRequest;
  /** Called once the server has accepted the job. */
  onStarted: (jobId: string, curve: string) => void;
}

/** What a run's curves are made from. */
export interface CurveRunBasis {
  madeFrom: string;
  nSources: number;
  ions: boolean;
}

export interface CurveRun extends CurveRunBasis {
  busy: boolean;
  /** Counts finished runs, so a view can react to one ending. */
  finished: number;
  material: string;
  /** 1-based position among the run's materials. */
  index: number;
  count: number;
  startedAt: number;
  progress: CurveProgress | null;
  /** Curves finished so far, in order. */
  curves: string[];
  error: string | null;
}

const IDLE: CurveRun = {
  busy: false,
  finished: 0,
  material: "",
  index: 0,
  count: 0,
  startedAt: 0,
  progress: null,
  curves: [],
  madeFrom: "",
  nSources: 0,
  ions: false,
  error: null,
};

/** The progress bar's label and fill; `pct` null means "working, no count". */
export function curveRunProgress(
  run: Pick<CurveRun, "material" | "index" | "count" | "progress" | "nSources" | "ions">,
): { label: string; pct: number | null } {
  const which = run.count > 1 ? `${run.material} (curve ${run.index} of ${run.count}): ` : "";
  const { progress: p, nSources, ions } = run;
  if (!p || p.total === null) {
    // One load per source; the server counts the ones begun.
    const n = Math.min(p?.tables ?? 0, nSources);
    const step = nSources > 1 && n > 0 ? ` (${n} of ${nSources})` : "";
    return { label: `${which}loading physics tables${step}`, pct: null };
  }
  if (p.done >= p.total) {
    return {
      label: `${which}${ions ? `heavy ions through ${p.total} thicknesses` : "writing the curve"}`,
      pct: null,
    };
  }
  return {
    label: `${which}${p.done} of ${p.total} thicknesses done`,
    pct: (100 * p.done) / p.total,
  };
}

/** Run curves one after another. `onCurve` fires as each lands on the server. */
export function useCurveRun(onCurve: () => void) {
  const [run, setRun] = useState<CurveRun>(IDLE);
  const busy = useRef(false);

  const start = useCallback(
    async (jobs: CurveJob[], basis: CurveRunBasis) => {
      if (busy.current || jobs.length === 0) return;
      busy.current = true;
      const patch = (p: Partial<CurveRun>) => setRun((r) => ({ ...r, ...p }));
      setRun((r) => ({
        ...IDLE,
        finished: r.finished,
        busy: true,
        count: jobs.length,
        startedAt: Date.now(),
        ...basis,
      }));
      try {
        for (const [i, job] of jobs.entries()) {
          patch({ material: job.material, index: i + 1, progress: null });
          const { job_id, curve } = await startDoseDepthCurve(job.request);
          job.onStarted(job_id, curve);
          await awaitJob(job_id, 500, (snap) => patch({ progress: snap.progress ?? null }));
          setRun((r) => ({ ...r, curves: [...r.curves, curve] }));
          onCurve();
        }
      } catch (e) {
        patch({ error: e instanceof Error ? e.message : String(e) });
      } finally {
        busy.current = false;
        setRun((r) => ({ ...r, busy: false, finished: r.finished + 1 }));
      }
    },
    [onCurve],
  );

  return { run, start };
}
