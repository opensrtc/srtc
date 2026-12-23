// Assembling a mission profile from live app state, and resolving one back onto
// it. The parts that need the server (re-checking a heavy-ion environment
// actually exists and still contains the species the mission names) live here;
// the pure shape conversions are in `missionTypes.ts`.
import {
  getHiEnvironment,
  getHiEnvironmentRaw,
  listHiEnvironments,
  uploadHiEnvironment,
  type SpectrumPoint,
} from "../api";
import type { HeavyIonSettings } from "../HeavyIonPanel";
import type { Species, SpectrumSourceEntry } from "../spectrumUnits";
import {
  MISSION_KIND,
  MISSION_VERSION,
  embeddedHeavyIonName,
  type MissionHeavyIon,
  type MissionProfile,
  type MissionResults,
} from "./missionTypes";
import { emptyMissionSettings, type MissionSettings } from "./useMission";

export interface BuildMissionArgs {
  name: string;
  description?: string;
  settings: MissionSettings;
  sources: Record<Species, SpectrumSourceEntry[]>;
  nielOn: boolean;
  nielProton: SpectrumPoint[];
  nielElectron: SpectrumPoint[];
  /** Embedded at the caller's option — see `MissionResults`. */
  results?: MissionResults;
  /** Raw text of the heavy-ion environment file, when it is a user upload
   *  rather than one the server ships. Makes the export portable. */
  embeddedHeavyIon?: { name: string; text: string };
}

/**
 * Snapshot the current environment and analysis settings as a mission profile.
 *
 * The heavy-ion species come from the settings' `enabled` map rather than the
 * published `HeavyIonSelection`: the panel that publishes that is unmounted
 * whenever the user is looking at any other tab, so reading it here would
 * serialize an empty selection into a file destined for someone else.
 */
export function buildMissionProfile(args: BuildMissionArgs): MissionProfile {
  const { settings } = args;
  const hiSettings = settings.heavyIon;
  const speciesNames = Object.entries(hiSettings.enabled)
    .filter(([, on]) => on)
    .map(([name]) => name);

  const heavyIon: MissionHeavyIon | null = hiSettings.file
    ? {
        file: hiSettings.file,
        speciesNames,
        minEnergyMevPerNucleon: hiSettings.minEnergyMevPerNucleon,
        ...(args.embeddedHeavyIon ? { embedded: args.embeddedHeavyIon } : {}),
      }
    : null;

  return {
    kind: MISSION_KIND,
    version: MISSION_VERSION,
    name: args.name,
    ...(args.description ? { description: args.description } : {}),
    duration: { value: settings.durationValue, unit: settings.durationUnit },
    environment: {
      sources: {
        proton: args.sources.proton.map((s) => ({ meta: s.meta })),
        electron: args.sources.electron.map((s) => ({ meta: s.meta })),
      },
      heavyIon,
    },
    damage: {
      nielOn: args.nielOn,
      nielProton: args.nielProton,
      nielElectron: args.nielElectron,
    },
    analyses: {
      doseDepth: settings.doseDepth,
      curves: settings.curves,
      charging: settings.charging,
    },
    ...(args.results ? { results: args.results } : {}),
  };
}

/**
 * The environment's own bytes, when it is worth carrying.
 *
 * A file the server ships is on every install, so a reference is enough and
 * embedding it would only bloat the profile. A user upload exists nowhere else,
 * so its text travels with the mission.
 */
export async function collectEmbeddedHeavyIon(
  file: string,
): Promise<{ name: string; text: string } | undefined> {
  if (!file) return undefined;
  const list = await listHiEnvironments();
  if (list.files.includes(file)) return undefined;
  const raw = await getHiEnvironmentRaw(file);
  return { name: file, text: raw.text };
}

/**
 * Put an embedded environment on this server and return the name to use.
 *
 * The name is always `<stem>__<contentTag>.<ext>`, never the original: two
 * users can each have a different `gcr.dat`, and writing the mission's copy
 * over the importer's file would silently change what their other missions
 * transport. Keying on content also makes a repeated import a no-op instead of
 * a growing pile of copies.
 */
async function materializeHeavyIon(
  embedded: { name: string; text: string },
): Promise<{ file: string; warnings: string[] }> {
  const target = embeddedHeavyIonName(embedded.name, embedded.text);
  const list = await listHiEnvironments();
  if (list.uploaded.includes(target)) return { file: target, warnings: [] };
  await uploadHiEnvironment(new File([embedded.text], target, { type: "text/plain" }));
  return {
    file: target,
    warnings: [
      `heavy-ion environment "${embedded.name}" came with the mission and was ` +
        `saved as "${target}"`,
    ],
  };
}

export interface ResolvedHeavyIon {
  settings: HeavyIonSettings;
  /** Everything the user needs to be told about what did not survive. */
  warnings: string[];
}

/**
 * Check a mission's heavy-ion reference against the server before applying it.
 *
 * Two things go wrong across machines and both fail silently otherwise: the
 * file may not exist here, and a mission built against BON2020 names species a
 * CREME96 file does not have. An empty species selection publishes `null`
 * upward, and the dose curve then drops its heavy-ion leg with no message — so
 * every reduction is reported, and a selection that survives nothing falls back
 * to the file's own defaults rather than to nothing.
 */
export async function resolveMissionHeavyIon(
  hi: MissionHeavyIon | null,
): Promise<ResolvedHeavyIon> {
  const empty = emptyMissionSettings().heavyIon;
  if (!hi) return { settings: empty, warnings: [] };

  const warnings: string[] = [];
  // A carried file is written here first, under a content-derived name; without
  // one we can only hope this server already has the file the mission names.
  let file = hi.file;
  if (hi.embedded) {
    try {
      const m = await materializeHeavyIon(hi.embedded);
      file = m.file;
      warnings.push(...m.warnings);
    } catch (e) {
      const msg = e instanceof Error ? e.message : String(e);
      warnings.push(`could not save the mission's heavy-ion environment (${msg})`);
    }
  }

  let species: string[];
  try {
    // withLet matches the panel's own request, so this shares its server-side
    // cache entry instead of forcing a second parse of the file.
    const env = await getHiEnvironment(file, true);
    species = env.species.map((s) => s.name);
  } catch (e) {
    const msg = e instanceof Error ? e.message : String(e);
    return {
      settings: empty,
      warnings: [
        ...warnings,
        `heavy-ion environment "${file}" is not on this server (${msg}) — ` +
          `no ion environment was applied; pick one on the Environment tab`,
      ],
    };
  }

  const have = new Set(species);
  const found = hi.speciesNames.filter((n) => have.has(n));
  const missing = hi.speciesNames.filter((n) => !have.has(n));
  if (missing.length > 0) {
    const shown = missing.slice(0, 6).join(", ");
    warnings.push(
      `${missing.length} species in the mission are not in "${file}" and were dropped: ` +
        `${shown}${missing.length > 6 ? "…" : ""}`,
    );
  }
  if (found.length === 0 && hi.speciesNames.length > 0) {
    warnings.push(
      `none of the mission's species exist in "${file}" — that file's default ` +
        `selection is used instead, so check the species list before running`,
    );
  }

  return {
    settings: {
      file,
      // Left empty when nothing matched: the panel then applies the file's own
      // default set rather than transporting no ions at all.
      enabled: Object.fromEntries(found.map((n) => [n, true])),
      minEnergyMevPerNucleon: hi.minEnergyMevPerNucleon,
    },
    warnings,
  };
}
