// Fetch what a launch's report needs from the run history and build its data.
// The pure parts are in runReport.ts; this is only the fetching, with caches:
// a finished run's folder does not change, so stepping back to a run already
// seen costs nothing.
import { getResultDetail, getResultParsed, getResultSpectrum, loadGeometry } from "../api";
import type { RunDetail, RunSummary, SceneModel } from "../api";
import { parseRunRecord, type RunRecord } from "../runRecord";
import type { SpectrumTimeUnit } from "../spectrumUnits";
import type { ReportData } from "./ReportApp";
import { launchOf, spectraToFetch, summarizeLaunch, type LaunchMember } from "./runReport";

/** How far either side of a run to look for the rest of its launch. A point
 *  launch's spectrum passes run when the spectrum is first opened, which can
 *  be well after the dose passes. */
const LAUNCH_WINDOW_S = 12 * 3600;
/** Most neighbours examined, nearest first. */
const MAX_CANDIDATES = 120;

const details = new Map<string, Promise<RunDetail>>();
const parsed = new Map<string, Promise<any>>();
const spectra = new Map<string, Promise<number[]>>();

function cached<T>(m: Map<string, Promise<T>>, key: string, get: () => Promise<T>): Promise<T> {
  let p = m.get(key);
  if (!p) {
    p = get();
    m.set(key, p);
    // Never cache a failure: a retry should retry.
    p.catch(() => m.delete(key));
  }
  return p;
}

/** Forget what is cached for a run (it was deleted, or is still being written). */
export function forgetRun(id: string): void {
  details.delete(id);
  parsed.delete(id);
  for (const k of [...spectra.keys()]) if (k.startsWith(`${id}#`)) spectra.delete(k);
}

/** Forget everything: the history was refreshed. */
export function forgetAllRuns(): void {
  details.clear();
  parsed.clear();
  spectra.clear();
}

/** Run `f` over `xs`, at most `n` at a time. */
async function pool<X, Y>(xs: X[], n: number, f: (x: X) => Promise<Y>): Promise<Y[]> {
  const out: Y[] = new Array(xs.length);
  let next = 0;
  const worker = async () => {
    while (next < xs.length) {
      const i = next++;
      out[i] = await f(xs[i]);
    }
  };
  await Promise.all(Array.from({ length: Math.min(n, xs.length) }, worker));
  return out;
}

export interface LoadedReport {
  data: ReportData;
  /** The folders the report covers, oldest first. */
  ids: string[];
}

export interface LoadOptions {
  duration: { value: number; unit: SpectrumTimeUnit };
  includeGeometry: boolean;
  onStatus?: (s: string) => void;
}

/** The report for the launch `anchor` belongs to. `runs` is the whole history
 *  list (not the filtered view): a launch's spectrum passes are its own rows. */
export async function loadRunReport(anchor: RunSummary, runs: RunSummary[], opts: LoadOptions): Promise<LoadedReport> {
  const status = opts.onStatus ?? (() => {});
  status("finding the rest of this run…");
  const candidates = runs
    .filter((r) => r.kind === anchor.kind && Math.abs(r.created_unix - anchor.created_unix) <= LAUNCH_WINDOW_S)
    .sort((a, b) => Math.abs(a.created_unix - anchor.created_unix) - Math.abs(b.created_unix - anchor.created_unix))
    .slice(0, MAX_CANDIDATES);
  if (!candidates.some((r) => r.id === anchor.id)) candidates.unshift(anchor);

  // The anchor first: a run with no record, or one whose launch is known to be
  // itself alone, needs no neighbours read.
  const anchorDetail = await cached(details, anchor.id, () => getResultDetail(anchor.id));
  const anchorRecord = parseRunRecord(anchorDetail.basis);
  let withRecords: { run: RunSummary; record: RunRecord | null; detail: RunDetail }[];
  if (!anchorRecord) {
    withRecords = [{ run: anchor, record: null, detail: anchorDetail }];
  } else {
    withRecords = await pool(candidates, 6, async (run) => {
      const detail = await cached(details, run.id, () => getResultDetail(run.id)).catch(() => null);
      return { run, record: detail ? parseRunRecord(detail.basis) : null, detail: detail as RunDetail };
    });
    withRecords = withRecords.filter((r) => r.detail);
  }
  const ids = launchOf(anchor.id, withRecords);
  const byId = new Map(withRecords.map((r) => [r.run.id, r]));

  status(`reading ${ids.length} job${ids.length === 1 ? "" : "s"}…`);
  const members: LaunchMember[] = await pool(ids, 6, async (id) => {
    const r = byId.get(id)!;
    const p = await cached(parsed, id, () =>
      getResultParsed(id).then((x) => {
        // A run still writing has no result yet: ask again next time.
        if (x.result == null) parsed.delete(id);
        return x.result;
      }),
    ).catch(() => null);
    return { run: r.run, record: r.record, result: p ?? null };
  });

  const wanted = spectraToFetch(members);
  const got = new Map<string, Map<number, number[]>>();
  const nSpectra = wanted.reduce((a, w) => a + w.detectorIds.length, 0);
  if (nSpectra > 0) status(`reading ${nSpectra} spectr${nSpectra === 1 ? "um" : "a"}…`);
  await pool(
    wanted.flatMap((w) => w.detectorIds.map((d) => ({ runId: w.runId, d }))),
    6,
    async ({ runId, d }) => {
      const flux = await cached(spectra, `${runId}#${d}`, () =>
        getResultSpectrum(runId, d).then((s) => s.flux ?? []),
      ).catch(() => null);
      if (flux) {
        const m = got.get(runId) ?? new Map<number, number[]>();
        m.set(d, flux);
        got.set(runId, m);
      }
    },
  );

  const { summary, run } = summarizeLaunch(members, got, opts.duration);

  let scene: SceneModel | undefined;
  let sceneNote: string | undefined;
  if (opts.includeGeometry) {
    status("loading the run's geometry…");
    const first = byId.get(ids[0]);
    const geom =
      first?.detail.inputs.find((f) => f.role === "geometry") ??
      first?.detail.inputs.find((f) => f.name.endsWith(".mcnp"));
    if (!geom) {
      sceneNote = "This run's folder holds no geometry file.";
    } else {
      try {
        scene = await loadGeometry({ path: `${ids[0]}/${geom.rel_path}` });
      } catch (e) {
        sceneNote = `The run's geometry could not be loaded: ${e instanceof Error ? e.message : String(e)}`;
      }
    }
  }

  const title = `${run.kind} · ${new Date(run.started).toLocaleString()}`;
  return {
    ids,
    data: {
      title,
      generated: new Date().toISOString(),
      scene,
      sceneNote,
      renderModes: {},
      run,
      summaries: [summary],
    },
  };
}
