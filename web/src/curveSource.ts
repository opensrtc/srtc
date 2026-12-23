// Which environment a dose-depth curve was made from.
//
// A curve file holds depths and doses and nothing about its source, so the
// Raytrace tab could only guess which one belonged beside its dose. It guessed a
// shipped OLTARIS proton curve, and showed that next to a proton + electron dose of
// another environment. A generated curve now carries a record of what made it
// (`CurveRecord`, written by the server when the job succeeds), and the raytrace
// takes the curve whose record matches what it is about to transport, or none.
import type { HeavyIonSelection } from "./HeavyIonPanel";
import type { Species } from "./spectrumUnits";

/** The 1D geometry every curve made here uses: a detector surrounded by solid
 *  material in every direction, the closest 1D counterpart of a raytrace. */
export const CURVE_GEOMETRY = "spherical_4pi";

export interface CurveRecord {
  /** `environmentKey` of the sources the curve was transported from. */
  environment: string;
  /** `environmentLabel` of the same sources. */
  made_from: string;
  transport_geometry: string;
  /** Compendium slugs. */
  material: string;
  detector_material: string;
}

/** A set of sources in words, short enough for a table row or a menu entry:
 *  `proton ap9.csv + solar.csv · electron ae9.csv · 6 GCR ions`. */
export function environmentLabel(
  light: { species: string; file: string }[],
  nIons: number,
): string {
  const files = new Map<string, string[]>();
  for (const s of light) {
    const file = s.file.replace(" (shipped example)", " (example)");
    files.set(s.species, [...(files.get(s.species) ?? []), file]);
  }
  const parts = [...files].map(([species, f]) => `${species} ${f.join(" + ")}`);
  if (nIons > 0) parts.push(`${nIons} GCR ion${nIons === 1 ? "" : "s"}`);
  return parts.join(" · ") || "no spectrum";
}

/**
 * Fingerprint of a set of sources: the spectra as transported (per day,
 * differential, MeV), whatever file or unit they came in, plus the heavy-ion
 * species and cut. Order does not matter; a second source of a species does.
 */
export function environmentKey(
  light: { species: Species; points: { energy_mev: number; value: number }[] }[],
  ions: HeavyIonSelection | null,
): string {
  const num = (v: number) => v.toPrecision(6);
  const spectrum = (points: { energy_mev: number; value: number }[]) =>
    points.map((p) => `${num(p.energy_mev)}:${num(p.value)}`).join(",");
  const parts = light.map((s) => `${s.species}|${spectrum(s.points)}`);
  if (ions && ions.species.length > 0) {
    parts.push(`cut|${num(ions.minEnergyMevPerNucleon)}`);
    parts.push(...ions.species.map((s) => `ion|${s.z}|${s.a}|${spectrum(s.points)}`));
  }
  // cyrb53: 53 bits is ample to tell a user's environments apart.
  let h1 = 0xdeadbeef;
  let h2 = 0x41c6ce57;
  for (const ch of parts.sort().join("\n")) {
    const c = ch.charCodeAt(0);
    h1 = Math.imul(h1 ^ c, 2654435761);
    h2 = Math.imul(h2 ^ c, 1597334677);
  }
  h1 = Math.imul(h1 ^ (h1 >>> 16), 2246822507) ^ Math.imul(h2 ^ (h2 >>> 13), 3266489909);
  h2 = Math.imul(h2 ^ (h2 >>> 16), 2246822507) ^ Math.imul(h1 ^ (h1 >>> 13), 3266489909);
  return (4294967296 * (2097151 & h2) + (h1 >>> 0)).toString(16);
}

/**
 * `environmentKey` of every choice of the loaded sources a curve can be made from:
 * the 1D Transport tab can leave out a species or the heavy ions, and such a curve
 * is still one of this environment's.
 */
export function environmentKeys(
  light: { species: Species; points: { energy_mev: number; value: number }[] }[],
  ions: HeavyIonSelection | null,
): Set<string> {
  const keys = new Set<string>();
  for (const species of [["proton", "electron"], ["proton"], ["electron"]]) {
    const chosen = light.filter((s) => species.includes(s.species));
    if (chosen.length === 0) continue;
    for (const hi of ions ? [ions, null] : [null]) keys.add(environmentKey(chosen, hi));
  }
  return keys;
}

/** What a raytrace needs of a curve for the two doses to be comparable. */
export interface CurveNeed {
  environment: string;
  /** Response materials of the detectors in the run. */
  detectorMaterials: string[];
}

/** Why a curve is not comparable with the raytrace, or null when it is. */
export function curveMismatch(source: CurveRecord | undefined, need: CurveNeed): string | null {
  if (!source) return "does not record which environment it was made from";
  if (source.environment !== need.environment) return "was made from a different environment";
  if (source.transport_geometry !== CURVE_GEOMETRY) {
    return `was made in the 1D ${source.transport_geometry} geometry, not a solid sphere`;
  }
  if (need.detectorMaterials.some((m) => m !== source.detector_material)) {
    return `scores dose in ${source.detector_material}, not in every selected detector's material`;
  }
  return null;
}

/**
 * What is wrong with reading a curve through this shielding, or null. A curve is
 * for one material; its lookup takes every g/cm² on a ray as that one, which is up
 * to an order of magnitude off once tungsten or tantalum is in the way.
 */
export function curveMaterialNote(
  source: CurveRecord | undefined,
  shield: { slug: string; name: string }[],
): string | null {
  if (!source || shield.length === 0) return null;
  if (shield.every((m) => m.slug === source.material)) return null;
  const name = shield.find((m) => m.slug === source.material)?.name ?? source.material;
  return `reads all shielding as ${name}`;
}
