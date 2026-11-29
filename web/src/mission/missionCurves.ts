// Which of the generated dose-depth curves belong to the mission in hand.
//
// The curves directory accumulates: every `dose-depth-curve` run writes a file
// there, the shipped reference set sits alongside them, and nothing is ever
// removed. Once a spacecraft has been flown against several missions the curve
// dropdown is a flat list of every curve the user has ever produced, in which
// the one belonging to the mission currently applied is indistinguishable from
// a year-old one for a different orbit — and picking the wrong one silently
// folds the wrong environment into a raytrace dose.
//
// A mission already names its curve (`curveNameFor` — the same identity the
// mission panel embeds results under), so the association exists; it just was
// not being used to narrow the list.

import { curveNameFor, type DoseDepthSettings } from "../TransportTab";

export interface CurveScope {
  /** Curves this mission's dose-depth settings own. */
  mine: string[];
  /** Everything else: other missions' curves and the shipped reference set. */
  others: string[];
}

/**
 * Split the curve list into the applied mission's own curves and the rest.
 *
 * A curve belongs to the mission when it is the file those dose-depth settings
 * generate, or when it sits under the mission's output folder — the folder
 * exists precisely to hold "this mission's curve set", so a mission that uses
 * one owns everything in it (a curve per shield material, say).
 */
export function missionCurveScope(
  curves: string[],
  doseDepth: DoseDepthSettings,
): CurveScope {
  const own = curveNameFor(doseDepth);
  const folder = own.includes("/") ? `${own.slice(0, own.lastIndexOf("/"))}/` : null;
  const mine: string[] = [];
  const others: string[] = [];
  for (const c of curves) {
    if (c === own || (folder !== null && c.startsWith(folder))) mine.push(c);
    else others.push(c);
  }
  return { mine, others };
}

/**
 * The curves a picker should offer, given the scope and whether the user asked
 * to see everything.
 *
 * Two rules keep the narrowing from taking away something needed:
 *
 * - a mission whose curve has not been generated yet owns nothing, and an
 *   empty dropdown would make the raytrace unusable — so the full list stands
 *   in until there is something to narrow to;
 * - whatever is currently selected is always offered, so narrowing the list
 *   can never silently change which curve a run uses.
 */
export function visibleCurves(scope: CurveScope, selected: string, showAll: boolean): string[] {
  if (showAll || scope.mine.length === 0) return [...scope.mine, ...scope.others];
  return scope.mine.includes(selected) || selected === "" ? scope.mine : [selected, ...scope.mine];
}
