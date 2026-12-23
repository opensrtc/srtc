// What a dose number is a dose OF: which environment files went in, how each
// was read (flux or fluence, time base, the factor applied), which mission it
// belongs to, and whether the mission duration is in the figure.
//
// A result that reads "4.39e+2 rad" answers none of that, and every one of
// those is a place a real error hides: a per-second flux read as a fluence is
// low by 86400, a five-year fluence read as one day is high by 1826. Printing
// the basis beside the number is what lets the user catch it at a glance.
import {
  doseFigures,
  doseUnitLabel,
  fluxTimeScale,
  missionScale,
  rateUnitLabel,
  SECONDS_PER_DAY,
  SECONDS_PER_UNIT,
  type DoseFigure,
  type MissionScale,
  type NormalizedSpectrumSource,
  type Species,
  type SpectrumTimeUnit,
} from "./spectrumUnits";

import { environmentLabel } from "./curveSource";

export interface RunBasisInput {
  /** The sources that fed the run, per species. */
  sources: Partial<Record<Species, NormalizedSpectrumSource[]>>;
  /** Heavy-ion environment folded into the result, if any. */
  heavyIon?: { file: string; nSpecies: number; minEnergyMevPerNucleon: number } | null;
  /** Name of the loaded mission profile, or null when the environment is unsaved. */
  missionName: string | null;
  duration: { value: number; unit: SpectrumTimeUnit };
}

export interface RunBasis {
  /** Unit of the ENGINE's dose: "rad" or "rad/day", as `doseUnitLabel` decides. */
  unit: string;
  unitTitle: string;
  /** True when every source is a flux, so the engine's dose is a rate. */
  isRate: boolean;
  /** Engine value → the value shown: × mission days for an all-flux result. */
  scale: MissionScale;
  /** The sources behind the result, for a per-source figure's own unit. */
  sources: SourceSummary[];
  /** The sources in words (`environmentLabel`). */
  environment: string;
  /** What the shown figure covers: the mission, a day, or the fluence as loaded. */
  covers: string;
  /** Set when the figure is easy to misread. */
  caution?: string;
  /** Label / value rows, in reading order. */
  rows: { label: string; value: string }[];
  /** The same content as plain lines, for the header of an exported file. */
  lines: string[];
  /** The rates behind a mission dose, for one ENGINE (rad/day) value. */
  figures: (radPerDay: number) => DoseFigure[];
}

const daysText = (d: number) => String(Number(d.toPrecision(7)));
const num = (v: number) => (v >= 0.01 && v < 1e5 ? String(Number(v.toPrecision(4))) : v.toExponential(3));

function span(value: number, unit: SpectrumTimeUnit): string {
  const days = (value * SECONDS_PER_UNIT[unit]) / SECONDS_PER_DAY;
  const name = value === 1 ? unit.replace(/s$/, "") : unit;
  return unit === "days" ? `${value} ${name}` : `${value} ${name} (${daysText(days)} days)`;
}

/** One environment source as a run used it, without its points: enough to say
 *  what the run was a run of, and small enough to store with the run. */
export interface SourceSummary {
  species: Species;
  /** File the spectrum came from, as the user loaded it. */
  file: string;
  quantity: "flux" | "fluence";
  form: "differential" | "integral";
  timeUnit: SpectrumTimeUnit;
  timeMultiplier: number;
  /** Energy unit of the file; the engine's copy is in MeV. */
  energyUnit: string;
  points: number;
  eminMev: number;
  emaxMev: number;
}

export function summarizeSource(species: Species, s: NormalizedSpectrumSource): SourceSummary {
  const m = s.meta;
  const e = s.points.map((p) => p.energy_mev);
  return {
    species,
    file: m.sourceFileName ?? "unnamed spectrum",
    quantity: m.quantity,
    form: m.form === "integral" ? "integral" : "differential",
    timeUnit: m.timeUnit,
    timeMultiplier: m.timeMultiplier,
    energyUnit: m.energyUnit ?? "MeV",
    points: s.points.length,
    eminMev: e.length > 0 ? Math.min(...e) : 0,
    emaxMev: e.length > 0 ? Math.max(...e) : 0,
  };
}

/** One line for one source: file, how it was read, what it was scaled by. */
export function describeSource(s: SourceSummary): string {
  const read =
    s.quantity === "flux"
      ? `flux ${rateUnitLabel(s.timeUnit, s.timeMultiplier).replace("rad/", "per ").replace(/[()]/g, "")}, ${s.form}, ` +
        `× ${fluxTimeScale(s.timeUnit, s.timeMultiplier).toExponential(3)} → per day`
      : `fluence, ${s.form}, used as loaded (no time scaling)`;
  const unit = s.energyUnit !== "MeV" ? ` · energies in ${s.energyUnit}, converted to MeV` : "";
  const range = s.points > 0 ? `${s.points} points, ${num(s.eminMev)}–${num(s.emaxMev)} MeV` : "no points";
  return `${s.species}: ${s.file} · ${read}${unit} · ${range}`;
}

export interface BasisSummaryInput {
  sources: SourceSummary[];
  heavyIon?: { file: string; nSpecies: number; minEnergyMevPerNucleon: number } | null;
  missionName: string | null;
  duration: { value: number; unit: SpectrumTimeUnit };
}

export function describeRunBasis(input: RunBasisInput): RunBasis {
  return basisFromSummaries({
    sources: (["proton", "electron"] as Species[]).flatMap((sp) =>
      (input.sources[sp] ?? []).filter((s) => s.points.length >= 2).map((s) => summarizeSource(sp, s)),
    ),
    heavyIon: input.heavyIon,
    missionName: input.missionName,
    duration: input.duration,
  });
}

/** The basis from source summaries: what a live run builds from its loaded
 *  spectra, and what the run history rebuilds from a run's stored record. */
export function basisFromSummaries(input: BasisSummaryInput): RunBasis {
  const used = input.sources;
  const metas = used;
  // Heavy ions are always a per-day flux on disk, whatever the light sources
  // are. Counting them as one is what makes a fluence run with ions read as the
  // mix it is (a fluence total plus one day of ions) instead of a clean total.
  const ions = !!input.heavyIon && input.heavyIon.nSpecies > 0;
  const quantities: ("flux" | "fluence")[] = [...metas.map((m) => m.quantity), ...(ions ? ["flux" as const] : [])];
  const { unit, title } = doseUnitLabel(quantities);
  const isRate = unit === "rad/day";
  const days = (input.duration.value * SECONDS_PER_UNIT[input.duration.unit]) / SECONDS_PER_DAY;

  const rows: { label: string; value: string }[] = [];
  rows.push({
    label: "mission profile",
    value: input.missionName ?? "none loaded (environment not saved as a mission)",
  });
  used.forEach((u, i) =>
    rows.push({ label: i === 0 ? "environment" : "", value: describeSource(u) }),
  );
  if (used.length === 0) rows.push({ label: "environment", value: "no proton or electron spectrum" });
  if (input.heavyIon && input.heavyIon.nSpecies > 0) {
    rows.push({
      label: "",
      value:
        `heavy ions: ${input.heavyIon.file.split("/").pop()} · ${input.heavyIon.nSpecies} species, per day · ` +
        `cut ${num(input.heavyIon.minEnergyMevPerNucleon)} MeV/nucleon`,
    });
  }
  rows.push({ label: "mission duration", value: span(input.duration.value, input.duration.unit) });
  const scale = missionScale(quantities, input.duration);
  if (isRate) {
    rows.push({
      label: "dose is",
      value: scale.applied
        ? `the MISSION TOTAL, in rad: every source is a flux, and the per-day rate is multiplied by the mission duration`
        : "a RATE, in rad/day: every source is a flux",
    });
    rows.push({
      label: "mission time multiplier",
      value: scale.applied
        ? `× ${daysText(days)} days, applied to every dose, fluence spectrum and displacement-damage figure shown; the rate is beside each dose`
        : "none: the mission duration is 0",
    });
  } else {
    const mixed = quantities.includes("flux");
    rows.push({
      label: "dose is",
      value: mixed
        ? "a TOTAL, in rad: flux (per day) and fluence sources are mixed, so it is the fluence total plus ONE DAY of each flux" +
          (ions ? " (the heavy ions are a per-day flux)" : "")
        : "a TOTAL, in rad, for the fluence exactly as loaded. It is not per day and not per mission unless the file is",
    });
    rows.push({
      label: "mission time multiplier",
      value:
        "none applied. A fluence file does not record the time it was accumulated over, so the mission duration cannot scale it" +
        (mixed ? "" : "; mark the source as a flux on the Environment tab if its values are a rate"),
    });
  }

  return {
    unit,
    unitTitle: title,
    isRate,
    scale,
    sources: used,
    environment: environmentLabel(used, ions ? input.heavyIon!.nSpecies : 0),
    covers: !isRate
      ? "the total for the fluence as loaded"
      : scale.applied
        ? `the total over ${span(input.duration.value, input.duration.unit)}`
        : "per day",
    caution:
      !isRate && quantities.includes("flux")
        ? "flux and fluence are mixed: this is the fluence total plus one day of each flux"
        : undefined,
    rows,
    lines: rows.map((r, i) => {
      const label = r.label || rows.slice(0, i).reverse().find((x) => x.label)?.label || "";
      return `${label}: ${r.value}`;
    }),
    figures: (radPerDay) => doseFigures(radPerDay, metas, input.duration),
  };
}
