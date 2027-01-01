// A report for one launch read back from the run history.
//
// One click in the viewer starts one job per detector × source (point adjoint,
// raytrace), each in its own folder, plus — for a point adjoint — the forward
// "spectrum pass" jobs that run later when the spectrum is first opened. A
// report of one folder would be one detector's share of one source, so the
// history puts the launch back together first (`launchOf`) and then rolls it up
// per detector the way the tab that ran it did (`summarizeLaunch`).
//
// Everything here is pure: the caller fetches the run details, the parsed
// results and the spectra, and hands them in.
import type { RunSummary } from "../api";
import { basisFromSummaries, type SourceSummary } from "../runBasis";
import { sourceLines, type RunRecord } from "../runRecord";
import { countsCrossings, isAdjointWeight, spectrumUnit } from "../detectorTally";
import { depositedBySpecies, differential, fluxBySpecies, type GroupStructure } from "../spectra";
import type { SpectrumTimeUnit } from "../spectrumUnits";
import { UNRECORDED_DOSE_UNIT, UNRECORDED_NOTE } from "../unrecorded";

/** One plotted line: dN/dE against energy, already in the report's units. */
export interface ReportSeries {
  label: string;
  color: string;
  points: [number, number][];
}

/** Everything the report says about one detector. */
export interface ReportDetector {
  name: string;
  type: string;
  dose: number | null;
  unc: number | null;
  /** Dose by the environment species that caused it. */
  bySource?: Record<string, number>;
  /** Dose by the species that deposits it at the detector (adjoint blocks). */
  byDeposit?: Record<string, number>;
  /** Raytrace dose by particle, as the engine split it. */
  byParticle?: Record<string, number>;
  /** Displacement-damage dose, MeV/g in the summary's time base. */
  ddd?: number | null;
  spectrum?: ReportSeries[];
  /** The spectrum's unit where it is not the summary's: a surface detector's. */
  spectrumUnit?: string;
  /** Why there is no spectrum, or what it leaves out. */
  spectrumNote?: string;
}

/** One block of results: a launch, or one tab's live result. */
export interface ReportSummary {
  heading: string;
  doseLabel: string;
  doseUnit: string;
  /** Time part of a fluence or DDD unit: "/day", " over 5 years", "", "/source". */
  perTime: string;
  spectrumUnit: string;
  /** What the doses are doses of. */
  basis: string[];
  warnings: string[];
  notes: string[];
  detectors: ReportDetector[];
}

export interface ReportRunInfo {
  ids: string[];
  /** ISO time of the first job. */
  started: string;
  kind: string;
  /** The sources printout, per distinct record. */
  sources: string[];
}

/** One folder of a launch. `result` is `/api/results/:id/result`'s `result`. */
export interface LaunchMember {
  run: RunSummary;
  record: RunRecord | null;
  result: any | null;
}

/** Longest gap between two jobs of one launch that has no `batch` id. The
 *  tabs start the next pass the moment the last one ends, so a real launch has
 *  gaps of seconds; this only has to stop at the next launch. */
export const LEGACY_LAUNCH_GAP_S = 600;

const POINT_KINDS = new Set(["adjoint_point", "geant4_adjoint"]);
const DEPOSIT_SPECIES = ["electron", "photon", "proton", "neutron"] as const;

/** The kinds that can share a launch with a job of this kind. */
function launchKinds(kind: string): Set<string> {
  if (kind === "adjoint_point" || kind === "forward_tracks") return new Set(["adjoint_point", "forward_tracks"]);
  return new Set([kind]);
}

/** The ids of the launch `anchorId` belongs to, oldest first. `runs` is every
 *  candidate with its record, in any order. A run with a `batch` id takes every
 *  run with the same id. One without (made before 2026-12-17) takes its
 *  neighbours in time of the same kind and mission, each close to the next and
 *  no label twice — a second launch of the same set-up starts by repeating the
 *  first label. A run with no record at all stands alone. */
export function launchOf(anchorId: string, runs: { run: RunSummary; record: RunRecord | null }[]): string[] {
  const sorted = [...runs].sort((a, b) => a.run.created_unix - b.run.created_unix || a.run.id.localeCompare(b.run.id));
  const at = sorted.findIndex((r) => r.run.id === anchorId);
  if (at < 0) return [anchorId];
  const anchor = sorted[at];
  const rec = anchor.record;
  if (!rec) return [anchorId];
  if (rec.batch) return sorted.filter((r) => r.record?.batch === rec.batch).map((r) => r.run.id);

  const kinds = launchKinds(rec.kind);
  const sameSetUp = (r: RunRecord | null): r is RunRecord =>
    !!r &&
    !r.batch &&
    kinds.has(r.kind) &&
    r.mission === rec.mission &&
    r.duration.value === rec.duration.value &&
    r.duration.unit === rec.duration.unit;
  // The chain of close jobs of the same set-up around the anchor…
  let lo = at;
  while (
    lo > 0 &&
    sameSetUp(sorted[lo - 1].record) &&
    sorted[lo].run.created_unix - sorted[lo - 1].run.created_unix <= LEGACY_LAUNCH_GAP_S
  )
    lo--;
  let hi = at;
  while (
    hi < sorted.length - 1 &&
    sameSetUp(sorted[hi + 1].record) &&
    sorted[hi + 1].run.created_unix - sorted[hi].run.created_unix <= LEGACY_LAUNCH_GAP_S
  )
    hi++;
  // …cut, oldest first, wherever a label repeats: that is the next launch
  // starting over. Scanning from the chain's start makes the cut the same
  // whichever of its jobs was clicked.
  let start = lo;
  let labels = new Set<string>();
  const pieces: [number, number][] = [];
  for (let i = lo; i <= hi; i++) {
    const label = sorted[i].record?.label ?? "";
    if (labels.has(label)) {
      pieces.push([start, i - 1]);
      start = i;
      labels = new Set();
    }
    labels.add(label);
  }
  pieces.push([start, hi]);
  const [a, b] = pieces.find(([x, y]) => x <= at && at <= y)!;
  return sorted.slice(a, b + 1).map((r) => r.run.id);
}

/** "FC1 · proton" → "FC1". */
function detectorOfLabel(label: string | undefined): string | null {
  if (!label) return null;
  const i = label.indexOf(" · ");
  return i > 0 ? label.slice(0, i) : null;
}

/** Whether an adjoint launch included neutrons, for the report; null when no
 *  result says (Geant4, forward 3D, and runs from before the choice existed). */
export function neutronNote(results: any[]): string | null {
  const said = results.map((r) => r?.adjoint_neutrons).filter((v) => typeof v === "boolean");
  if (said.length === 0) return null;
  return said.some(Boolean)
    ? "Neutrons: included."
    : "Neutrons: not included, so the dose leaves out what neutrons carry.";
}

function addTo(m: Record<string, number>, k: string, v: number) {
  if (Number.isFinite(v) && v !== 0) m[k] = (m[k] ?? 0) + v;
}

function scaleMap(m: Record<string, number> | undefined, k: number): Record<string, number> | undefined {
  if (!m) return undefined;
  const out = Object.fromEntries(Object.entries(m).map(([s, v]) => [s, v * k]));
  return Object.keys(out).length > 0 ? out : undefined;
}

/** Group flux → plotted dN/dE series, times `k`. */
export function fluxSeries(flux: number[] | undefined, groups: GroupStructure | undefined, k: number): ReportSeries[] {
  if (!flux || !groups || !flux.some((v) => v > 0)) return [];
  return fluxBySpecies(
    flux.map((v) => v * k),
    groups,
  )
    .map((s) => ({ label: s.label, color: s.color, points: differential(s) }))
    .filter((s) => s.points.length > 1);
}

const RT_COLOR: Record<string, string> = {
  proton: "#ff6b6b",
  neutron: "#7cd992",
  electron: "#4ea1ff",
  photon: "#ffd166",
};

export interface RaytraceSpectrumRows {
  particle: string;
  /** Source species of the pass that wrote it: a proton pass's secondary
   *  electrons and an electron pass's electrons are on different bins. */
  source?: string;
  bin_low_MeV: number[];
  bin_high_MeV: number[];
  fluence: number[];
}

/** Per-bin raytrace fluence → dN/dE series, times `k`, one line per particle
 *  (passes that share a particle and its bins are summed). */
export function raytraceSeries(spectra: RaytraceSpectrumRows[], k: number): ReportSeries[] {
  const merged: RaytraceSpectrumRows[] = [];
  for (const s of spectra) {
    const same = merged.find(
      (m) =>
        m.particle === s.particle &&
        m.source === s.source &&
        m.bin_low_MeV.length === s.bin_low_MeV.length &&
        m.bin_low_MeV.every((v, i) => v === s.bin_low_MeV[i]),
    );
    if (same) same.fluence = same.fluence.map((v, i) => v + (s.fluence[i] ?? 0));
    else merged.push({ ...s, fluence: [...s.fluence] });
  }
  const count = new Map<string, number>();
  for (const m of merged) count.set(m.particle, (count.get(m.particle) ?? 0) + 1);
  return merged
    .map((s) => ({
      label: (count.get(s.particle) ?? 0) > 1 && s.source ? `${s.particle} (${s.source} source)` : s.particle,
      color: RT_COLOR[s.particle] ?? "#9aa7b4",
      points: s.bin_low_MeV
        .map((lo, i) => {
          const hi = s.bin_high_MeV[i];
          return [Math.sqrt(lo * hi), hi > lo ? (s.fluence[i] * k) / (hi - lo) : 0] as [number, number];
        })
        .filter(([e, v]) => e > 0 && v > 0 && Number.isFinite(v)),
    }))
    .filter((s) => s.points.length > 1);
}

interface Units {
  k: number;
  doseLabel: string;
  doseUnit: string;
  perTime: string;
  basis: string[];
  notes: string[];
}

function sourceKey(s: SourceSummary): string {
  return `${s.species}:${s.file}:${s.quantity}:${s.timeUnit}:${s.timeMultiplier}`;
}

/** How a launch's figures are stated: the popup's rules (`ResultsPopup`). */
function launchUnits(records: (RunRecord | null)[], duration: { value: number; unit: SpectrumTimeUnit }): Units {
  if (records.length > 0 && records.every((r) => r?.engineBasis === "per_source")) {
    return { k: 1, doseLabel: "dose", doseUnit: "MeV/g/source", perTime: "/source", basis: ["per source particle"], notes: [] };
  }
  if (records.some((r) => r === null)) {
    return { k: 1, doseLabel: "dose", doseUnit: UNRECORDED_DOSE_UNIT, perTime: "", basis: [], notes: [UNRECORDED_NOTE] };
  }
  const recs = records as RunRecord[];
  const seen = new Map<string, SourceSummary>();
  for (const r of recs) for (const s of r.sources) seen.set(sourceKey(s), s);
  const basis = basisFromSummaries({
    sources: [...seen.values()],
    heavyIon: recs.find((r) => r.heavyIon && r.heavyIon.nSpecies > 0)?.heavyIon ?? null,
    missionName: recs[0]?.mission ?? null,
    duration,
  });
  return {
    k: basis.scale.factor,
    doseLabel: basis.scale.doseLabel,
    doseUnit: basis.scale.doseUnit,
    perTime: basis.scale.perTime,
    basis: basis.lines,
    notes: [],
  };
}

const KIND_HEADING: Record<string, string> = {
  adjoint_point: "Adjoint MC · point detectors",
  geant4_adjoint: "Geant4 adjoint · point detectors",
  adjoint_mc: "Adjoint MC · surface-coupled",
  forward_3d: "Forward 3D",
  raytrace: "Raytrace",
  forward_tracks: "Adjoint MC · spectrum passes",
};

/** What the launch is: the record kind of its first dose job. */
function launchKind(members: LaunchMember[]): string {
  const dose = members.find((m) => m.record && m.record.kind !== "forward_tracks") ?? members[0];
  return dose?.record?.kind ?? dose?.run.kind ?? "other";
}

/** A point launch: per detector, the sum over its source passes — the same
 *  roll-up `AdjointTab.runPoint` does live — and the spectrum from the forward
 *  passes, when any were run. */
function pointDetectors(
  members: LaunchMember[],
  spectra: Map<string, Map<number, number[]>>,
  k: number,
  isG4: boolean,
): { detectors: ReportDetector[]; warnings: string[]; notes: string[] } {
  const dose = members.filter((m) => m.record?.kind !== "forward_tracks");
  const passes = members.filter((m) => m.record?.kind === "forward_tracks");
  const warnings = new Set<string>();
  type Acc = {
    name: string;
    dose: number;
    var: number;
    bySource: Record<string, number>;
    byDeposit: Record<string, number> | null;
    ddd: number | null;
  };
  const acc = new Map<string, Acc>();
  for (const m of dose) {
    const r = m.result;
    if (!r) continue;
    for (const w of (r.warnings ?? []) as string[]) warnings.add(w);
    const want = detectorOfLabel(m.record?.label);
    const entries: any[] = r.detectors ?? [];
    const entry =
      entries.find((d) => d.dose != null && (want === null || d.detector_name === want)) ??
      entries.find((d) => d.dose != null);
    if (!entry) continue;
    const name = want ?? String(entry.detector_name);
    const dep = isG4 ? null : depositedBySpecies(r.adjoint_spectrum, r.groups, r.adjoint_neutrons !== false);
    const total = dep
      ? (dep.electron ?? 0) + (dep.photon ?? 0) + (dep.proton ?? 0) + (dep.neutron ?? 0)
      : Number(entry.dose) || 0;
    const e = acc.get(name) ?? { name, dose: 0, var: 0, bySource: {}, byDeposit: null, ddd: null };
    e.dose += total;
    e.var += (Number(entry.dose_unc) || 0) ** 2;
    const species = m.record?.sources[0]?.species ?? "source";
    addTo(e.bySource, species, total);
    if (dep) {
      e.byDeposit = e.byDeposit ?? {};
      // The four blocks the total is summed from, as AdjointTab keeps them.
      // No neutron entry when the run left neutrons out (see neutronNote).
      for (const s of DEPOSIT_SPECIES) addTo(e.byDeposit, s, dep[s] ?? 0);
    }
    const dd = (r.displacement_damage ?? [])[0];
    if (dd) e.ddd = (e.ddd ?? 0) + (Number(dd.ddd_mev_per_g) || 0);
    acc.set(name, e);
  }

  // Spectra: each forward pass scores every detector for one source; the
  // detector's spectrum is the sum over passes.
  const sourcesDosed = new Set(dose.map((m) => m.record?.sources[0]?.file).filter(Boolean));
  const sourcesPassed = new Set(passes.map((m) => m.record?.sources[0]?.file).filter(Boolean));
  const flux = new Map<string, number[]>();
  let groups: GroupStructure | undefined;
  for (const p of passes) {
    const r = p.result;
    if (!r) continue;
    groups = groups ?? r.groups;
    const got = spectra.get(p.run.id);
    for (const d of (r.detectors ?? []) as any[]) {
      const f = got?.get(d.detector_id);
      if (!f || f.length === 0) continue;
      const name = String(d.detector_name);
      const cur = flux.get(name);
      flux.set(name, cur && cur.length === f.length ? cur.map((v, i) => v + f[i]) : [...f]);
    }
  }
  const notes: string[] = [];
  const missing = [...sourcesDosed].filter((f) => !sourcesPassed.has(f));
  let spectrumNote: string | undefined;
  if (isG4) spectrumNote = "The Geant4 engine scores dose only: no transported spectrum.";
  else if (passes.length === 0)
    spectrumNote =
      "No transported spectrum was computed for this run. A point detector's spectrum is an extra forward pass, " +
      "run when the spectrum is first opened in the run's results.";
  else if (missing.length > 0)
    notes.push(`The transported spectra leave out ${missing.join(", ")}: no spectrum pass was run for it.`);

  const detectors = [...acc.values()].map((e) => ({
    name: e.name,
    type: "point",
    dose: e.dose * k,
    // Geant4 reports no uncertainty: zero there means unknown, not exact.
    unc: e.var > 0 ? Math.sqrt(e.var) * k : null,
    bySource: scaleMap(e.bySource, k),
    byDeposit: scaleMap(e.byDeposit ?? undefined, k),
    ddd: e.ddd == null ? null : e.ddd * k,
    spectrum: fluxSeries(flux.get(e.name), groups, k),
    spectrumNote: flux.has(e.name) ? undefined : spectrumNote ?? "No spectrum pass scored this detector.",
  }));
  return { detectors, warnings: [...warnings], notes };
}

/** A tally-shaped launch (surface-coupled adjoint, forward 3D): each folder's
 *  detectors as they stand. */
function tallyDetectors(
  members: LaunchMember[],
  spectra: Map<string, Map<number, number[]>>,
  k: number,
  perTime: string,
): { detectors: ReportDetector[]; warnings: string[] } {
  const warnings = new Set<string>();
  const out: ReportDetector[] = [];
  for (const m of members) {
    const r = m.result;
    if (!r) continue;
    for (const w of (r.warnings ?? []) as string[]) warnings.add(w);
    for (const d of (r.detectors ?? []) as any[]) {
      const f = spectra.get(m.run.id)?.get(d.detector_id);
      out.push({
        name: String(d.detector_name),
        type: String(d.detector_type ?? ""),
        dose: d.dose == null ? null : Number(d.dose) * k,
        unc: d.dose_unc == null ? null : Number(d.dose_unc) * k,
        byDeposit: scaleMap(d.per_species, k),
        spectrum: isAdjointWeight(d) ? [] : fluxSeries(f, r.groups, k),
        spectrumUnit: countsCrossings(d) ? spectrumUnit(d, perTime) : undefined,
        spectrumNote: isAdjointWeight(d)
          ? "A surface detector scores no spectrum in an adjoint run."
          : f
            ? undefined
            : d.spectrum_available
              ? "Spectrum not loaded."
              : "This detector scores no spectrum.",
      });
    }
  }
  return { detectors: out, warnings: [...warnings] };
}

const RT_DOSE_COLUMNS: [string, string][] = [
  ["proton", "dose_proton"],
  ["electron", "dose_electron"],
  ["photon", "dose_photon"],
  ["neutron", "dose_neutron"],
  ["heavy ions", "dose_ion"],
];

/** A raytrace launch: per detector, its job (or, for an older launch, the
 * sum over its per-source jobs). */
function raytraceDetectors(members: LaunchMember[], k: number): ReportDetector[] {
  type Acc = { name: string; dose: number; bySource: Record<string, number>; byParticle: Record<string, number>; spectra: RaytraceSpectrumRows[] };
  const acc = new Map<string, Acc>();
  for (const m of members) {
    const r = m.result;
    if (!r) continue;
    const name = detectorOfLabel(m.record?.label) ?? "detector";
    const e = acc.get(name) ?? { name, dose: 0, bySource: {}, byParticle: {}, spectra: [] };
    const d = Number(r.dose_rad_day) || 0;
    e.dose += d;
    // One job now carries every source (one trace of the fan), so its dose
    // has no per-source split; a launch from before that ran one job a source.
    const species = [...new Set((m.record?.sources ?? []).map((x) => x.species))];
    addTo(e.bySource, species.length > 0 ? species.join(" + ") : "source", d);
    for (const [label, col] of RT_DOSE_COLUMNS) addTo(e.byParticle, label, Number(r[col]) || 0);
    const source = species.length === 1 ? species[0] : undefined;
    e.spectra.push(...((r.spectra ?? []) as RaytraceSpectrumRows[]).map((x) => ({ ...x, source })));
    acc.set(name, e);
  }
  return [...acc.values()].map((e) => {
    const spectrum = raytraceSeries(e.spectra, k);
    return {
      name: e.name,
      type: "point",
      dose: e.dose * k,
      unc: null,
      bySource: scaleMap(e.bySource, k),
      byParticle: scaleMap(e.byParticle, k),
      spectrum,
      spectrumNote: spectrum.length > 0 ? undefined : "This run wrote no spectrum at the detector.",
    };
  });
}

/** The report blocks for one launch. `spectra` maps a folder id to the
 *  detector spectra fetched for it (`/api/results/:id/spectrum`). */
/** Results of the jobs a proton environment drove: an electron pass is never
 *  asked about neutrons, so its "off" says nothing. A run without a record
 *  counts. */
function protonResults(members: LaunchMember[]): any[] {
  return members
    .filter((m) => {
      const sources = m.record?.sources ?? [];
      return sources.length === 0 || sources.some((s) => s.species === "proton");
    })
    .map((m) => m.result);
}

export function summarizeLaunch(
  members: LaunchMember[],
  spectra: Map<string, Map<number, number[]>>,
  duration: { value: number; unit: SpectrumTimeUnit },
): { summary: ReportSummary; run: ReportRunInfo } {
  const kind = launchKind(members);
  const doseRecords = members.filter((m) => m.record?.kind !== "forward_tracks").map((m) => m.record);
  const u = launchUnits(doseRecords, duration);
  const warnings: string[] = [];
  const notes = [...u.notes];
  let detectors: ReportDetector[];
  if (POINT_KINDS.has(kind)) {
    const p = pointDetectors(members, spectra, u.k, kind === "geant4_adjoint");
    detectors = p.detectors;
    warnings.push(...p.warnings);
    notes.push(...p.notes);
  } else if (kind === "raytrace") {
    detectors = raytraceDetectors(members, u.k);
  } else {
    const t = tallyDetectors(members, spectra, u.k, u.perTime);
    detectors = t.detectors;
    warnings.push(...t.warnings);
  }
  const neutrons = neutronNote(protonResults(members));
  if (neutrons) notes.push(neutrons);
  const nResults = members.filter((m) => m.result != null).length;
  if (nResults < members.length) {
    notes.push(`${members.length - nResults} of the ${members.length} jobs of this run wrote no result (failed or stopped).`);
  }
  const sorted = [...members].sort((a, b) => a.run.created_unix - b.run.created_unix);
  const firstRecord = sorted.find((m) => m.record)?.record ?? null;
  const sources = firstRecord ? sourceLines(firstRecord).filter((l) => !/^engine figures/.test(l)) : [];
  // Every distinct source across the launch: one record holds one pass's.
  const seen = new Set(sources);
  for (const m of sorted)
    if (m.record)
      for (const l of sourceLines(m.record)) if (!seen.has(l) && !/^engine figures|^mission/.test(l)) {
        seen.add(l);
        sources.push(l);
      }
  return {
    summary: {
      heading: KIND_HEADING[kind] ?? kind,
      doseLabel: u.doseLabel,
      doseUnit: u.doseUnit,
      perTime: u.perTime,
      spectrumUnit: `dN/dE [/cm²/MeV${u.perTime}]`,
      basis: u.basis,
      warnings,
      notes,
      detectors,
    },
    run: {
      ids: sorted.map((m) => m.run.id),
      started: new Date((sorted[0]?.run.created_unix ?? 0) * 1000).toISOString(),
      kind: KIND_HEADING[kind] ?? kind,
      sources,
    },
  };
}

/** The folders of a launch whose detector spectra the report needs, and which
 *  detector ids to fetch from each. */
export function spectraToFetch(members: LaunchMember[]): { runId: string; detectorIds: number[] }[] {
  const kind = launchKind(members);
  if (kind === "raytrace" || kind === "geant4_adjoint") return [];
  const out: { runId: string; detectorIds: number[] }[] = [];
  for (const m of members) {
    if (!m.result) continue;
    if (POINT_KINDS.has(kind) && m.record?.kind !== "forward_tracks") continue;
    const ids = ((m.result.detectors ?? []) as any[])
      .filter((d) => d.spectrum_available)
      .map((d) => Number(d.detector_id));
    if (ids.length > 0) out.push({ runId: m.run.id, detectorIds: ids });
  }
  return out;
}

/** A live adjoint / forward result (the shape `ResultsPopup` reads, already
 *  scaled for display) as a report block, for File → Export HTML report. */
export function summaryFromResult(
  result: any,
  shown: { doseUnit: string; doseLabel: string; perTime: string; basis: string[] } | undefined,
  heading: string,
): ReportSummary | null {
  const dets: any[] = result?.detectors ?? [];
  if (dets.length === 0) return null;
  const perTime = shown ? shown.perTime : "/day";
  return {
    heading,
    doseLabel: shown?.doseLabel ?? "dose",
    doseUnit: shown?.doseUnit ?? "rad/day",
    perTime,
    spectrumUnit: `dN/dE [/cm²/MeV${perTime}]`,
    basis: shown?.basis ?? [],
    warnings: (result?.warnings ?? []) as string[],
    notes: [neutronNote([result])].filter((n): n is string => n !== null),
    detectors: dets.map((d) => {
      const bySource: Record<string, number> = {};
      for (const s of (d.per_source ?? []) as any[]) addTo(bySource, s.species, Number(s.dose));
      const spectrum = fluxSeries(d.flux, result.groups, 1);
      return {
        name: String(d.detector_name),
        type: String(d.detector_type ?? ""),
        dose: d.dose == null ? null : Number(d.dose),
        unc: d.dose_unc == null ? null : Number(d.dose_unc),
        bySource: Object.keys(bySource).length > 0 ? bySource : undefined,
        byDeposit: d.per_species ?? undefined,
        ddd: d.niel ? Number(d.niel.total) : undefined,
        spectrum,
        spectrumUnit: countsCrossings(d) ? spectrumUnit(d, perTime) : undefined,
        spectrumNote:
          spectrum.length > 0
            ? undefined
            : "No spectrum in this export. A point detector's spectrum is an extra forward pass: open it in the results, " +
              "then write the report from the run's row in the Results tab.",
      };
    }),
  };
}

/** The live raytrace rows (already as shown) as a report block. */
export function summaryFromRaytrace(rt: {
  particle: string;
  doseLabel?: string;
  perTime?: string;
  basis?: string[];
  rows: { name: string; dose: number; unit: string; spectra?: RaytraceSpectrumRows[] }[];
}): ReportSummary | null {
  if (!rt || rt.rows.length === 0) return null;
  const perTime = rt.perTime ?? "/day";
  return {
    heading: `Raytrace (${rt.particle})`,
    doseLabel: rt.doseLabel ?? "dose",
    doseUnit: rt.rows[0]?.unit || "rad/day",
    perTime,
    spectrumUnit: `dN/dE [/cm²/MeV${perTime}]`,
    basis: rt.basis ?? [],
    warnings: [],
    notes: [],
    detectors: rt.rows.map((r) => {
      const spectrum = raytraceSeries(r.spectra ?? [], 1);
      return {
        name: r.name,
        type: "point",
        dose: r.dose,
        unc: null,
        spectrum,
        spectrumNote: spectrum.length > 0 ? undefined : "No spectrum at this detector.",
      };
    }),
  };
}
