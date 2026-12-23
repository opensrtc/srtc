import { useContext, useState } from "react";
import { MissionCurvesContext, visibleCurves } from "./mission/missionCurves";
import type { CurveRecord } from "./curveSource";

interface Props {
  /** Every curve the server offers (shipped + this user's generated set). */
  curves: string[];
  value: string;
  onChange: (curve: string) => void;
  label: string;
  /** Offer an explicit "no curve" entry (deterministic transport needs none). */
  noneLabel?: string;
  /** What each curve was made from (`listCurvesWithSources`), shown under the pick. */
  sources: Record<string, CurveRecord>;
  title?: string;
}

/**
 * The dose-depth curve picker, scoped to the applied mission.
 *
 * Every run adds to the curves directory and nothing is removed, so it lists the
 * mission's own curves (`missionOwnsCurve`) and puts the rest behind a toggle: a
 * run against a shipped reference curve is a legitimate cross-check. The toggle
 * is not remembered, so a new visit starts on the mission's own again.
 */
export function CurveSelect({ curves, value, onChange, label, noneLabel, sources, title }: Props) {
  const [showAll, setShowAll] = useState(false);
  const owns = useContext(MissionCurvesContext);
  const shown = visibleCurves(curves, (c) => owns(c, sources[c]), value, showAll);
  const hidden = curves.length - shown.length;

  return (
    <>
      <label className="fieldrow">
        <span>{label}</span>
        <select value={value} onChange={(e) => onChange(e.target.value)} title={title}>
          {noneLabel !== undefined && <option value="">{noneLabel}</option>}
          {shown.map((c) => (
            <option key={c} value={c}>
              {c}
            </option>
          ))}
        </select>
      </label>
      {value && (
        <div className="k">made from: {sources[value]?.made_from || "not recorded"}</div>
      )}
      {shown.length === 0 && (
        <div className="rayhint">
          No curve for this mission yet: make one on the 1D Transport tab.
        </div>
      )}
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
