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

function describeSource(species: Species, s: NormalizedSpectrumSource): string {
  const m = s.meta;
  const name = m.sourceFileName ?? "unnamed spectrum";
  const form = m.form === "integral" ? "integral" : "differential";
  const read =
    m.quantity === "flux"
      ? `flux ${rateUnitLabel(m.timeUnit, m.timeMultiplier).replace("rad/", "per ").replace(/[()]/g, "")}, ${form}, ` +
        `× ${fluxTimeScale(m.timeUnit, m.timeMultiplier).toExponential(3)} → per day`
      : `fluence, ${form}, used as loaded (no time scaling)`;
  const unit = m.energyUnit && m.energyUnit !== "MeV" ? ` · energies in ${m.energyUnit}, converted to MeV` : "";
  const e = s.points.map((p) => p.energy_mev);
  const range = e.length > 0 ? `${s.points.length} points, ${num(Math.min(...e))}–${num(Math.max(...e))} MeV` : "no points";
  return `${species}: ${name} · ${read}${unit} · ${range}`;
}

export function describeRunBasis(input: RunBasisInput): RunBasis {
  const used = (["proton", "electron"] as Species[]).flatMap((sp) =>
    (input.sources[sp] ?? []).filter((s) => s.points.length >= 2).map((s) => ({ sp, s })),
  );
  const metas = used.map((u) => u.s.meta);
  const { unit, title } = doseUnitLabel(metas.map((m) => m.quantity));
  const isRate = unit === "rad/day";
  const days = (input.duration.value * SECONDS_PER_UNIT[input.duration.unit]) / SECONDS_PER_DAY;

  const rows: { label: string; value: string }[] = [];
  rows.push({
    label: "mission profile",
    value: input.missionName ?? "none loaded (environment not saved as a mission)",
  });
  used.forEach((u, i) =>
    rows.push({ label: i === 0 ? "environment" : "", value: describeSource(u.sp, u.s) }),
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
  const scale = missionScale(
    metas.map((m) => m.quantity),
    input.duration,
  );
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
    const mixed = metas.some((m) => m.quantity === "flux");
    rows.push({
      label: "dose is",
      value: mixed
        ? "a TOTAL, in rad: flux (per day) and fluence sources are mixed, so it is the fluence total plus ONE DAY of the flux"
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
    rows,
    lines: rows.map((r, i) => {
      const label = r.label || rows.slice(0, i).reverse().find((x) => x.label)?.label || "";
      return `${label}: ${r.value}`;
    }),
    figures: (radPerDay) => doseFigures(radPerDay, metas, input.duration),
  };
}
