import type { RunBasis } from "./runBasis";

/** The basis of a dose result, printed with it: mission, environment files and
 *  how each was read, and the mission time multiplier (or why there is none). */
export function RunBasisBlock({ basis }: { basis: RunBasis }) {
  return (
    <div className="runbasis" style={{ margin: "6px 0 8px" }}>
      <div className="popup-section">what this dose is</div>
      {basis.rows.map((r, i) => (
        <div className="info-row" key={i} style={{ alignItems: "flex-start" }}>
          <span className="k" style={{ flex: "0 0 150px" }}>
            {r.label}
          </span>
          <span className="v" style={{ textAlign: "left", whiteSpace: "normal", flex: 1 }}>
            {r.value}
          </span>
        </div>
      ))}
    </div>
  );
}
