// Which of the generated dose-depth curves belong to the mission in hand.
//
// The curves directory accumulates: every `dose-depth-curve` run writes a file
// there, the shipped reference set sits alongside them, and nothing is ever
// removed. Listed flat, the curve belonging to the mission being worked on is
// indistinguishable from a year-old one for a different orbit, and picking the
// wrong one silently folds the wrong environment into a dose.

import { createContext } from "react";
import type { CurveRecord } from "../curveSource";
import { curveNameFor, DEFAULT_CURVE_NAME, type DoseDepthSettings } from "../TransportTab";

export interface MissionCurveClaim {
  doseDepth: DoseDepthSettings;
  /** Curves the user added to the mission by name. */
  added: string[];
  /** Fingerprints of the loaded spectra (`environmentKeys`). */
  environments: ReadonlySet<string>;
}

/**
 * Whether a curve is this mission's: the user added it, it was made from the
 * spectra loaded now, or it is the file (or in the folder) the mission's own
 * dose-depth settings write to.
 */
export function missionOwnsCurve(
  curve: string,
  record: CurveRecord | undefined,
  { doseDepth, added, environments }: MissionCurveClaim,
): boolean {
  if (added.includes(curve)) return true;
  if (record && environments.has(record.environment)) return true;
  const own = curveNameFor(doseDepth);
  const folder = own.includes("/") ? own.slice(0, own.lastIndexOf("/") + 1) : null;
  return curve === own || (folder !== null && curve.startsWith(folder));
}

/**
 * The curves a picker lists: the mission's own, or all of them, mission first.
 * Whatever is selected is always listed, so narrowing the list can never
 * silently change which curve is used.
 */
export function visibleCurves(
  curves: string[],
  owns: (curve: string) => boolean,
  selected: string,
  showAll: boolean,
): string[] {
  const mine = curves.filter(owns);
  if (showAll) return [...mine, ...curves.filter((c) => !owns(c))];
  return selected === "" || mine.includes(selected) ? mine : [selected, ...mine];
}

/** A mission name as a curve file stem. */
export function curveStem(mission: string): string {
  return mission.trim().replace(/[^A-Za-z0-9_-]/g, "_");
}

/**
 * Dose-depth settings with the curve named after the mission, unless the user
 * named it. Every mission used to start on the same default name, so running one
 * mission's curve overwrote another's. `previous` is the mission these settings
 * were last recorded under: a name taken from it was not the user's choice either.
 */
export function curveNamedAfter(
  doseDepth: DoseDepthSettings,
  mission: string,
  previous: string | null,
): DoseDepthSettings {
  const automatic =
    doseDepth.outputFolder.trim() === "" &&
    (doseDepth.name === DEFAULT_CURVE_NAME ||
      (previous !== null && doseDepth.name === curveStem(previous)));
  const stem = curveStem(mission);
  return automatic && stem ? { ...doseDepth, name: stem } : doseDepth;
}

/** `missionOwnsCurve` for the mission in hand, for pickers far down the tree. */
export const MissionCurvesContext = createContext<
  (curve: string, record: CurveRecord | undefined) => boolean
>(() => false);
