// What a run was a run OF, stored in the run's own folder.
//
// The engine is handed spectra already normalized to per day, with no file
// name, so a run folder alone cannot say whether its dose is a rate or a total,
// nor which files it came from. The viewer knows both at the moment it starts
// the job; this writes them beside the run (`run_basis.json`), and the run
// history reads them back to label a past result and to list its sources.
import { postJobBasis } from "./api";
import {
  basisFromSummaries,
  describeSource,
  summarizeSource,
  type RunBasis,
  type SourceSummary,
} from "./runBasis";
import type { NormalizedSpectrumSource, Species, SpectrumTimeUnit } from "./spectrumUnits";

export type RunRecordKind =
  | "raytrace"
  | "dose_depth"
  | "adjoint_mc"
  | "adjoint_point"
  | "geant4_adjoint"
  | "forward_3d"
  | "forward_tracks";

export interface HeavyIonRecord {
  file: string;
  nSpecies: number;
  minEnergyMevPerNucleon: number;
}

export interface RunRecord {
  version: 1;
  kind: RunRecordKind;
  /** ISO time the job was started. */
  recordedAt: string;
  /** Mission profile applied at the time, or null for an unsaved environment. */
  mission: string | null;
  /** Mission duration at the time. Display only: it never entered the run. */
  duration: { value: number; unit: SpectrumTimeUnit };
  /** Environment spectra the run used. Empty for a per-source forward run. */
  sources: SourceSummary[];
  heavyIon?: HeavyIonRecord | null;
  /** What the engine's figures are: per day (every source a flux), a total (a
   *  fluence source, or a mix), or per source particle (forward 3D). */
  engineBasis: "per_day" | "total" | "mixed" | "per_source";
  /** Dose-depth curve the run wrote (dose-depth) or folded against (raytrace). */
  curve?: string;
  /** Fingerprint of the sources (`curveSource.ts::environmentKey`), to recognise
   *  the dose-depth curves made from the same ones. */
  environmentKey?: string;
  /** A source that is not a spectrum file: a forward 3D beam, say. */
  sourceNote?: string;
  /** What this pass is, within a multi-job run: "FC1 · proton". */
  label?: string;
  /** One id for every job a single launch started (each detector × source is
   *  its own job and folder), so the run history can put them back together.
   *  Absent before 2026-12-17; see `report/runReport.ts::launchOf`. */
  batch?: string;
}

export interface RunContext {
  sources: Partial<Record<Species, NormalizedSpectrumSource[]>>;
  missionName: string | null;
  duration: { value: number; unit: SpectrumTimeUnit };
}

let context: (() => RunContext) | null = null;

/** The app registers how to read the live environment; tabs only say which
 *  part of it their run uses. */
export function setRunContext(read: (() => RunContext) | null): void {
  context = read;
}

export interface RecordOptions {
  /** Species whose loaded spectra the run used. Omit for none. */
  species?: Species[];
  /** Narrow to these loaded sources (`NormalizedSpectrumSource.id`): a run that
   *  takes one source of several of a species. */
  sourceIds?: number[];
  heavyIon?: HeavyIonRecord | null;
  curve?: string;
  environmentKey?: string;
  sourceNote?: string;
  label?: string;
  /** Tallies per source particle: no environment, time base or mission. */
  perSource?: boolean;
  /** The launch this job belongs to (`newBatchId`). */
  batch?: string;
}

/** A fresh launch id: every job one click starts shares it. */
export function newBatchId(): string {
  const rnd = globalThis.crypto?.randomUUID?.() ?? `${Date.now()}-${Math.random().toString(36).slice(2)}`;
  return `launch-${rnd}`;
}

export function buildRunRecord(kind: RunRecordKind, ctx: RunContext, opts: RecordOptions): RunRecord {
  const sources = opts.perSource
    ? []
    : (opts.species ?? []).flatMap((sp) =>
        (ctx.sources[sp] ?? [])
          .filter((s) => s.points.length >= 2 && (!opts.sourceIds || opts.sourceIds.includes(s.id)))
          .map((s) => summarizeSource(sp, s)),
      );
  const anyFlux = sources.some((s) => s.quantity === "flux") || (opts.heavyIon?.nSpecies ?? 0) > 0;
  const anyFluence = sources.some((s) => s.quantity === "fluence");
  return {
    version: 1,
    kind,
    recordedAt: new Date().toISOString(),
    mission: ctx.missionName,
    duration: ctx.duration,
    sources,
    heavyIon: opts.heavyIon ?? null,
    engineBasis: opts.perSource
      ? "per_source"
      : anyFlux && anyFluence
        ? "mixed"
        : anyFluence
          ? "total"
          : "per_day",
    curve: opts.curve,
    environmentKey: opts.environmentKey,
    sourceNote: opts.sourceNote,
    label: opts.label,
    batch: opts.batch,
  };
}

/** Write the record for a job that has just been started. Never throws: a run
 *  whose record failed to save is still a run, and its history entry says the
 *  sources were not recorded. */
export async function recordRun(jobId: string, kind: RunRecordKind, opts: RecordOptions = {}): Promise<void> {
  if (!context) return;
  try {
    await postJobBasis(jobId, buildRunRecord(kind, context(), opts));
  } catch (e) {
    console.warn(`run record for ${jobId} was not saved:`, e);
  }
}

/** A stored record, or null when the folder has none or it is not one of ours. */
export function parseRunRecord(v: unknown): RunRecord | null {
  if (!v || typeof v !== "object") return null;
  const r = v as Partial<RunRecord>;
  if (r.version !== 1 || !Array.isArray(r.sources) || !r.duration || typeof r.kind !== "string") return null;
  return r as RunRecord;
}

/** The basis a past run is shown under. The sources are the run's own; the
 *  duration is the CURRENT mission's, because the duration is display only and
 *  a per-day result follows it without a rerun. */
export function basisFromRecord(
  record: RunRecord,
  duration: { value: number; unit: SpectrumTimeUnit },
): RunBasis | null {
  if (record.engineBasis === "per_source") return null;
  return basisFromSummaries({
    sources: record.sources,
    heavyIon: record.heavyIon,
    missionName: record.mission,
    duration,
  });
}

const spanText = (d: { value: number; unit: SpectrumTimeUnit }) =>
  `${d.value} ${d.value === 1 ? d.unit.replace(/s$/, "") : d.unit}`;

/** Plain lines listing every source of a run: the printout. */
export function sourceLines(record: RunRecord): string[] {
  const out: string[] = [];
  out.push(`mission profile: ${record.mission ?? "none (environment not saved as a mission)"}`);
  out.push(`mission duration when run: ${spanText(record.duration)}`);
  if (record.sourceNote) out.push(`source: ${record.sourceNote}`);
  record.sources.forEach((s) => out.push(describeSource(s)));
  if (record.heavyIon && record.heavyIon.nSpecies > 0) {
    out.push(
      `heavy ions: ${record.heavyIon.file.split("/").pop()} · ${record.heavyIon.nSpecies} species, per day · ` +
        `cut ${record.heavyIon.minEnergyMevPerNucleon} MeV/nucleon`,
    );
  }
  if (record.sources.length === 0 && !record.sourceNote && !record.heavyIon?.nSpecies) {
    out.push("no spectrum file: the run took no environment source");
  }
  if (record.curve) out.push(`dose-depth curve: ${record.curve}`);
  out.push(
    {
      per_day: "engine figures are PER DAY: every source is a flux",
      total: "engine figures are a TOTAL: the source is a fluence, used as loaded",
      mixed: "engine figures are a TOTAL: a fluence plus ONE DAY of each flux source",
      per_source: "engine figures are PER SOURCE PARTICLE",
    }[record.engineBasis],
  );
  return out;
}
