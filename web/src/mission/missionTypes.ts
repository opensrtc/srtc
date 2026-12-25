// The mission profile payload: the on-disk / in-database shape of a named
// environment plus the analyses derived from it.
//
// Deliberately self-contained. Spectra carry their points inline (they are a
// few kB each) and a heavy-ion environment carries the file's own text unless
// it is one the server ships, so an exported mission opens on a machine that
// has never seen the originals. The server stores this as opaque `jsonb`
// (`crates/viewer-server/src/user_api.rs`), so this file is the only definition
// of the schema — version it here.
import type { SpectrumPoint } from "../api";
import type { ChargingSettings } from "../AdjointTab";
import type { HeavyIonSettings } from "../HeavyIonPanel";
import type { DoseDepthSettings } from "../TransportTab";
import type { EnergyUnit, Species, SpectrumSourceMeta, SpectrumTimeUnit } from "../spectrumUnits";
import { MEV_PER_UNIT, SECONDS_PER_UNIT } from "../spectrumUnits";
import { emptyMissionSettings, LEGACY_DURATION, type MissionSettings } from "./useMission";

export const MISSION_KIND = "srtc.mission";
export const MISSION_VERSION = 1;
/** Suffix for an exported mission file. */
export const MISSION_EXT = ".srtcmission.json";

/** A heavy-ion environment as a mission stores it: a reference plus, for a file
 *  the server does not ship, the bytes needed to recreate it elsewhere. */
export interface MissionHeavyIon {
  /** Bare filename, as `resolve_hi_environment` expects. */
  file: string;
  /** Enabled species by name. Resolved against the file at apply time. */
  speciesNames: string[];
  minEnergyMevPerNucleon: number;
  /** Raw file text. Absent when `file` is one of the server's shipped
   *  environments, which every install already has. */
  embedded?: { name: string; text: string };
}

export interface MissionProfile {
  kind: typeof MISSION_KIND;
  version: typeof MISSION_VERSION;
  name: string;
  description?: string;
  /** ISO timestamp, set when exported to a file. Informational only. */
  exportedAt?: string;
  /** How long the mission lasts, in the unit it was stated in. See
   *  `MissionSettings.durationValue` — a window for charging, not a scale
   *  factor on any spectrum. */
  duration: { value: number; unit: SpectrumTimeUnit };

  environment: {
    /** Per species, the same `meta` the project blob stores: `rawPoints` are
     *  the points as uploaded, so unit conversion is reproduced, not baked in. */
    sources: Record<Species, { meta: SpectrumSourceMeta }[]>;
    heavyIon: MissionHeavyIon | null;
  };

  damage: {
    nielOn: boolean;
    nielProton: SpectrumPoint[];
    nielElectron: SpectrumPoint[];
  };

  analyses: {
    doseDepth: DoseDepthSettings;
    /** Names of the curves added to the mission; absent in older profiles. The
     *  curve files themselves stay in the user's curves directory. */
    curves?: string[];
    charging: ChargingSettings;
  };

  /** Optional, embedded at export time: what the inputs above produced when
   *  they were last run. Plot-only — see `MissionResults`. */
  results?: MissionResults;
}

/** Results a mission carries for reference. Stored as the parsed plot series
 *  rather than the curve file, and never written into the recipient's curves
 *  directory: a curve in there is indistinguishable in the Raytrace dropdown
 *  from one generated against the user's own geometry, and would be folded
 *  into a dose number as if it were. */
export interface MissionResults {
  doseDepth?: {
    /** Curve name it was generated as, for provenance. */
    name: string;
    x_label: string;
    series: { label: string; points: [number, number][] }[];
  };
}

// --- validation --------------------------------------------------------------
//
// An imported mission is a file from another machine; nothing below trusts it.
// Every failure throws with a message naming the field, because a half-applied
// mission is worse than a rejected one.

class MissionParseError extends Error {}

function fail(what: string): never {
  throw new MissionParseError(`not a valid mission profile: ${what}`);
}

function obj(v: unknown, what: string): Record<string, unknown> {
  if (!v || typeof v !== "object" || Array.isArray(v)) fail(`${what} is not an object`);
  return v as Record<string, unknown>;
}

function str(v: unknown, what: string, fallback?: string): string {
  if (typeof v === "string") return v;
  if (fallback !== undefined) return fallback;
  return fail(`${what} is not a string`);
}

function num(v: unknown, what: string, fallback?: number): number {
  if (typeof v === "number" && Number.isFinite(v)) return v;
  if (fallback !== undefined) return fallback;
  return fail(`${what} is not a number`);
}

function bool(v: unknown, fallback: boolean): boolean {
  return typeof v === "boolean" ? v : fallback;
}

function points(v: unknown, what: string): SpectrumPoint[] {
  if (v === undefined || v === null) return [];
  if (!Array.isArray(v)) fail(`${what} is not an array`);
  return v.map((p, i) => {
    const o = obj(p, `${what}[${i}]`);
    return {
      energy_mev: num(o.energy_mev, `${what}[${i}].energy_mev`),
      value: num(o.value, `${what}[${i}].value`),
    };
  });
}

/**
 * A heavy-ion environment is addressed by bare filename everywhere in the
 * server (`resolve_hi_environment` rejects anything else). Enforce that here
 * too so a hostile file cannot even get as far as an upload with a crafted
 * name.
 */
export function isBareFilename(name: string): boolean {
  return (
    name.length > 0 &&
    !name.includes("/") &&
    !name.includes("\\") &&
    !name.split(/[/\\]/).includes("..") &&
    name !== "." &&
    name !== ".."
  );
}

function parseSourceMeta(v: unknown, what: string): { meta: SpectrumSourceMeta } {
  const o = obj(v, what);
  const m = obj(o.meta, `${what}.meta`);
  const quantity = str(m.quantity, `${what}.meta.quantity`, "fluence");
  const form = str(m.form, `${what}.meta.form`, "differential");
  if (quantity !== "flux" && quantity !== "fluence") fail(`${what}.meta.quantity is "${quantity}"`);
  if (form !== "differential" && form !== "integral") fail(`${what}.meta.form is "${form}"`);
  const meta: SpectrumSourceMeta = {
    quantity,
    form,
    timeUnit: str(m.timeUnit, `${what}.meta.timeUnit`, "days") as SpectrumSourceMeta["timeUnit"],
    timeMultiplier: num(m.timeMultiplier, `${what}.meta.timeMultiplier`, 1),
    rawPoints: points(m.rawPoints, `${what}.meta.rawPoints`),
  };
  if (m.energyUnit !== undefined) {
    const u = str(m.energyUnit, `${what}.meta.energyUnit`, "MeV");
    if (!(u in MEV_PER_UNIT)) fail(`${what}.meta.energyUnit is "${u}"`);
    meta.energyUnit = u as EnergyUnit;
  }
  if (typeof m.delimiter === "string") meta.delimiter = m.delimiter as SpectrumSourceMeta["delimiter"];
  if (typeof m.sourceFileName === "string") meta.sourceFileName = m.sourceFileName;
  return { meta };
}

function parseSpeciesSources(v: unknown, what: string): { meta: SpectrumSourceMeta }[] {
  if (v === undefined || v === null) return [];
  if (!Array.isArray(v)) fail(`${what} is not an array`);
  return v.map((e, i) => parseSourceMeta(e, `${what}[${i}]`));
}

function parseHeavyIon(v: unknown): MissionHeavyIon | null {
  if (v === undefined || v === null) return null;
  const o = obj(v, "environment.heavyIon");
  const file = str(o.file, "environment.heavyIon.file");
  if (!isBareFilename(file)) {
    fail(`environment.heavyIon.file must be a bare filename, got "${file}"`);
  }
  const namesRaw = o.speciesNames;
  if (namesRaw !== undefined && !Array.isArray(namesRaw)) {
    fail("environment.heavyIon.speciesNames is not an array");
  }
  const speciesNames = ((namesRaw as unknown[]) ?? []).map((n, i) =>
    str(n, `environment.heavyIon.speciesNames[${i}]`),
  );
  const hi: MissionHeavyIon = {
    file,
    speciesNames,
    minEnergyMevPerNucleon: num(o.minEnergyMevPerNucleon, "environment.heavyIon.minEnergyMevPerNucleon", 10),
  };
  if (o.embedded !== undefined && o.embedded !== null) {
    const e = obj(o.embedded, "environment.heavyIon.embedded");
    const name = str(e.name, "environment.heavyIon.embedded.name");
    if (!isBareFilename(name)) {
      fail(`environment.heavyIon.embedded.name must be a bare filename, got "${name}"`);
    }
    hi.embedded = { name, text: str(e.text, "environment.heavyIon.embedded.text") };
  }
  return hi;
}

function parseDoseDepth(v: unknown, base: DoseDepthSettings): DoseDepthSettings {
  const o = obj(v, "analyses.doseDepth");
  const depthUnit = str(o.depthUnit, "analyses.doseDepth.depthUnit", base.depthUnit);
  if (depthUnit !== "mm" && depthUnit !== "g/cm²") {
    fail(`analyses.doseDepth.depthUnit is "${depthUnit}"`);
  }
  const spacing = str(o.spacing, "analyses.doseDepth.spacing", base.spacing);
  if (spacing !== "linear" && spacing !== "log") fail(`analyses.doseDepth.spacing is "${spacing}"`);

  const rawDepths = o.depths;
  if (rawDepths !== undefined && !Array.isArray(rawDepths)) fail("analyses.doseDepth.depths is not an array");
  const depths = ((rawDepths as unknown[]) ?? []).map((d, i) =>
    num(d, `analyses.doseDepth.depths[${i}]`),
  );
  if (depths.some((d) => d < 0)) fail("analyses.doseDepth.depths contains a negative depth");

  return {
    name: str(o.name, "analyses.doseDepth.name", base.name),
    outputFolder: str(o.outputFolder, "analyses.doseDepth.outputFolder", base.outputFolder),
    depthUnit,
    // An empty ladder would fail at run time with a less obvious message, so
    // keep the default rather than importing something unrunnable.
    depths: depths.length > 0 ? depths : base.depths,
    depthMin: num(o.depthMin, "analyses.doseDepth.depthMin", base.depthMin),
    depthMax: num(o.depthMax, "analyses.doseDepth.depthMax", base.depthMax),
    numPoints: num(o.numPoints, "analyses.doseDepth.numPoints", base.numPoints),
    spacing,
    spectra: bool(o.spectra, base.spectra),
    damage: bool(o.damage, base.damage),
    damageThicknessUm: num(
      o.damageThicknessUm,
      "analyses.doseDepth.damageThicknessUm",
      base.damageThicknessUm,
    ),
    gcm2Set: str(o.gcm2Set, "analyses.doseDepth.gcm2Set", base.gcm2Set),
    materialSlug: str(o.materialSlug, "analyses.doseDepth.materialSlug", base.materialSlug),
    detectorMaterialSlug: str(
      o.detectorMaterialSlug,
      "analyses.doseDepth.detectorMaterialSlug",
      base.detectorMaterialSlug,
    ),
    useProton: bool(o.useProton, base.useProton),
    useElectron: bool(o.useElectron, base.useElectron),
    withIons: bool(o.withIons, base.withIons),
  };
}

/**
 * The mission duration, accepting both the authored `{value, unit}` form and the
 * plain `durationDays` an earlier build wrote.
 */
function parseDuration(
  o: Record<string, unknown>,
  base: MissionSettings,
): { value: number; unit: SpectrumTimeUnit } {
  if (o.duration !== undefined && o.duration !== null) {
    const d = obj(o.duration, "duration");
    const unit = str(d.unit, "duration.unit", base.durationUnit);
    if (!(unit in SECONDS_PER_UNIT)) fail(`duration.unit is "${unit}"`);
    const value = num(d.value, "duration.value", base.durationValue);
    if (value < 0) fail("duration.value is negative");
    return { value, unit: unit as SpectrumTimeUnit };
  }
  if (typeof o.durationDays === "number") {
    return { value: num(o.durationDays, "durationDays"), unit: "days" };
  }
  return { ...LEGACY_DURATION };
}

function parseResults(v: unknown): MissionResults | undefined {
  if (v === undefined || v === null) return undefined;
  const o = obj(v, "results");
  if (o.doseDepth === undefined || o.doseDepth === null) return {};
  const d = obj(o.doseDepth, "results.doseDepth");
  const rawSeries = d.series;
  if (!Array.isArray(rawSeries)) fail("results.doseDepth.series is not an array");
  return {
    doseDepth: {
      name: str(d.name, "results.doseDepth.name", ""),
      x_label: str(d.x_label, "results.doseDepth.x_label", ""),
      series: rawSeries.map((sv, i) => {
        const so = obj(sv, `results.doseDepth.series[${i}]`);
        const pts = so.points;
        if (!Array.isArray(pts)) fail(`results.doseDepth.series[${i}].points is not an array`);
        return {
          label: str(so.label, `results.doseDepth.series[${i}].label`, ""),
          points: pts.map((pair, j) => {
            if (!Array.isArray(pair) || pair.length < 2) {
              fail(`results.doseDepth.series[${i}].points[${j}] is not a [x, y] pair`);
            }
            return [
              num(pair[0], `results.doseDepth.series[${i}].points[${j}][0]`),
              num(pair[1], `results.doseDepth.series[${i}].points[${j}][1]`),
            ] as [number, number];
          }),
        };
      }),
    },
  };
}

/**
 * Validate an untrusted value into a `MissionProfile`, or throw with a message
 * naming the offending field.
 *
 * Accepts a payload straight from the server (where it is opaque `jsonb`) or a
 * file the user picked — the two paths are the same shape and get the same
 * scrutiny.
 */
export function parseMission(raw: unknown): MissionProfile {
  const o = obj(raw, "payload");
  const kind = str(o.kind, "kind", "");
  if (kind !== MISSION_KIND) {
    fail(`kind is "${kind}", expected "${MISSION_KIND}" — is this a project file?`);
  }
  const version = num(o.version, "version", 0);
  if (version !== MISSION_VERSION) {
    throw new MissionParseError(
      `mission profile version ${version} was written by a newer SRTC than this one ` +
        `(this build reads version ${MISSION_VERSION}) — update the viewer to open it`,
    );
  }
  const base = emptyMissionSettings();
  const env = obj(o.environment, "environment");
  const src = obj(env.sources ?? {}, "environment.sources");
  const damage = obj(o.damage ?? {}, "damage");
  const analyses = obj(o.analyses, "analyses");
  const charging = obj(analyses.charging ?? {}, "analyses.charging");
  const curves = analyses.curves ?? [];
  if (!Array.isArray(curves)) fail("analyses.curves is not an array");

  return {
    kind: MISSION_KIND,
    version: MISSION_VERSION,
    name: str(o.name, "name", ""),
    description: typeof o.description === "string" ? o.description : undefined,
    exportedAt: typeof o.exportedAt === "string" ? o.exportedAt : undefined,
    duration: parseDuration(o, base),
    environment: {
      sources: {
        proton: parseSpeciesSources(src.proton, "environment.sources.proton"),
        electron: parseSpeciesSources(src.electron, "environment.sources.electron"),
      },
      heavyIon: parseHeavyIon(env.heavyIon),
    },
    damage: {
      nielOn: bool(damage.nielOn, false),
      nielProton: points(damage.nielProton, "damage.nielProton"),
      nielElectron: points(damage.nielElectron, "damage.nielElectron"),
    },
    analyses: {
      doseDepth: parseDoseDepth(analyses.doseDepth, base.doseDepth),
      curves: (curves as unknown[]).map((c, i) => str(c, `analyses.curves[${i}]`)),
      charging: {
        on: bool(charging.on, base.charging.on),
        eminMev: num(charging.eminMev, "analyses.charging.eminMev", base.charging.eminMev),
      },
    },
    results: parseResults(o.results),
  };
}

/** The settings half of a profile, ready to replace `MissionSettings`. The
 *  heavy-ion species map is resolved against the real file by the caller (it
 *  needs a fetch), so this seeds it from the stored names. */
export function settingsFromMission(m: MissionProfile): MissionSettings {
  return {
    durationValue: m.duration.value,
    durationUnit: m.duration.unit,
    heavyIon: heavyIonSettingsFromMission(m.environment.heavyIon),
    doseDepth: m.analyses.doseDepth,
    curves: m.analyses.curves ?? [],
    charging: m.analyses.charging,
  };
}

export function heavyIonSettingsFromMission(hi: MissionHeavyIon | null): HeavyIonSettings {
  if (!hi) return emptyMissionSettings().heavyIon;
  return {
    file: hi.file,
    enabled: Object.fromEntries(hi.speciesNames.map((n) => [n, true])),
    minEnergyMevPerNucleon: hi.minEnergyMevPerNucleon,
  };
}

/**
 * A short deterministic tag for a file's contents (FNV-1a, 32-bit, hex).
 *
 * Used to name an imported heavy-ion environment `<stem>__<tag>.<ext>`, which
 * makes the import idempotent (the same mission imported twice produces one
 * file) and means it can never overwrite a different file the user uploaded
 * under the same name.
 *
 * Deliberately not a cryptographic digest: `crypto.subtle` is unavailable on a
 * plain-HTTP origin, and the viewer binds 0.0.0.0 for LAN access. Nothing here
 * is a security boundary — the server re-validates the name it is handed.
 */
export function contentTag(text: string): string {
  let h = 0x811c9dc5;
  for (let i = 0; i < text.length; i++) {
    h ^= text.charCodeAt(i);
    // 32-bit FNV prime multiply, kept in range without BigInt.
    h = Math.imul(h, 0x01000193) >>> 0;
  }
  return h.toString(16).padStart(8, "0");
}

/**
 * Where an embedded environment lands on the importing machine: the original
 * stem, the content tag, and the original extension.
 */
export function embeddedHeavyIonName(originalName: string, text: string): string {
  const dot = originalName.lastIndexOf(".");
  const stem = (dot > 0 ? originalName.slice(0, dot) : originalName)
    .replace(/[^A-Za-z0-9_-]+/g, "_")
    .replace(/^_+/, "");
  // The server's `sanitize_hi_env_name` accepts only these three, so anything
  // else here would be a 400 on upload rather than a portable mission.
  const candidate = dot > 0 ? originalName.slice(dot).toLowerCase() : "";
  const ext = [".dat", ".txt", ".flx"].includes(candidate) ? candidate : ".dat";
  return `${stem || "hi_env"}__${contentTag(text)}${ext}`;
}

/** Filesystem-safe name for an exported mission. */
export function missionFileName(name: string): string {
  const stem = name.trim().replace(/[^A-Za-z0-9_-]+/g, "_").replace(/^_+|_+$/g, "");
  return `${stem || "mission"}${MISSION_EXT}`;
}
