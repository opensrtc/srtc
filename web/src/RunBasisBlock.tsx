import type { RunBasis } from "./runBasis";

/** What a dose is a dose of: the environment and what the figure covers in one
 *  line, how each file was read and scaled under "details". */
export function RunBasisBlock({ basis }: { basis: RunBasis }) {
  return (
    <div className="runbasis" style={{ margin: "6px 0 8px" }}>
      <div>
        <span className="k">environment </span>
        <b>{basis.environment}</b>
      </div>
      <div>
        <span className="k">dose is </span>
        {basis.covers}
      </div>
      {basis.caution && <div className="specimport-warn">⚠ {basis.caution}</div>}
      <details>
        <summary className="k">details</summary>
        {basis.rows.map((r, i) => (
          <div className="info-row" key={i} style={{ alignItems: "flex-start" }}>
            <span className="k" style={{ flex: "0 0 110px" }}>
              {r.label}
            </span>
            <span
              className="v"
              style={{ textAlign: "left", whiteSpace: "normal", overflowWrap: "anywhere", flex: 1 }}
            >
              {r.value}
            </span>
          </div>
        ))}
      </details>
    </div>
  );
}
