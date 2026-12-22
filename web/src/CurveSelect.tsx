import { useMemo } from "react";
import { missionCurveScope, visibleCurves } from "./mission/missionCurves";
import type { DoseDepthSettings } from "./TransportTab";
import { usePersisted } from "./usePersisted";

/** `value` when the caller chooses the curve (see `autoLabel`). */
export const AUTO_CURVE = "auto";

interface Props {
  /** Every curve the server offers (shipped + this user's generated set). */
  curves: string[];
  value: string;
  onChange: (curve: string) => void;
  /** The applied mission's dose-depth settings — what "this mission's curves" means. */
  doseDepth: DoseDepthSettings;
  label: string;
  /** Offer an explicit "no curve" entry (deterministic transport needs none). */
  noneLabel?: string;
  /** Offer a first entry with this label and value `AUTO_CURVE`: the caller picks. */
  autoLabel?: string;
  title?: string;
}

/**
 * The dose-depth curve picker, scoped to the applied mission.
 *
 * The curves directory is cumulative — every run adds to it and nothing is
 * removed — so this listed every curve the user had ever generated, with the
 * one belonging to the mission actually applied buried among them. It now
 * offers the mission's own curves, and puts the rest behind a toggle rather
 * than dropping them: a run against a shipped reference curve is a legitimate
 * cross-check, and `visibleCurves` keeps whatever is currently selected on the
 * list so narrowing it can never quietly change which curve a run uses.
 */
export function CurveSelect({ curves, value, onChange, doseDepth, label, noneLabel, autoLabel, title }: Props) {
  const [showAll, setShowAll] = usePersisted("srtc.curves.showAll", false);
  const scope = useMemo(() => missionCurveScope(curves, doseDepth), [curves, doseDepth]);
  const shown = useMemo(
    () => visibleCurves(scope, value === AUTO_CURVE ? "" : value, showAll),
    [scope, value, showAll],
  );
  const hidden = curves.length - shown.length;

  return (
    <>
      <label className="fieldrow">
        <span>{label}</span>
        <select value={value} onChange={(e) => onChange(e.target.value)} title={title}>
          {autoLabel !== undefined && <option value={AUTO_CURVE}>{autoLabel}</option>}
          {noneLabel !== undefined && <option value="">{noneLabel}</option>}
          {shown.map((c) => (
            <option key={c} value={c}>
              {c}
            </option>
          ))}
        </select>
      </label>
      {(hidden > 0 || showAll) && (
        <div className="row" style={{ justifyContent: "flex-end" }}>
          <button
            className={showAll ? "mini active" : "mini"}
            title={
              showAll
                ? "show only the curves belonging to the applied mission"
                : `also list ${hidden} curve(s) from other missions and the shipped reference set`
            }
            onClick={() => setShowAll(!showAll)}
          >
            {showAll ? "mission curves only" : `+ ${hidden} other curve${hidden === 1 ? "" : "s"}`}
          </button>
        </div>
      )}
    </>
  );
}
