// Banner listing why a run is blocked (red problems) plus non-blocking heads-up
// (amber warnings). Shared by the Raytrace and Adjoint tabs; renders nothing when both
// lists are empty.
export function RunProblems({
  problems,
  warnings = [],
}: {
  problems: string[];
  warnings?: string[];
}) {
  if (problems.length === 0 && warnings.length === 0) return null;
  return (
    <div className="run-problems" style={{ marginTop: 8 }}>
      {problems.length > 0 && (
        <>
          <div className="save-err" style={{ fontWeight: 600 }}>
            Cannot run yet — {problems.length} issue{problems.length > 1 ? "s" : ""}:
          </div>
          <ul style={{ margin: "4px 0 0", paddingLeft: 18 }}>
            {problems.map((p, i) => (
              <li key={i} className="save-err" style={{ fontWeight: 400 }}>
                {p}
              </li>
            ))}
          </ul>
        </>
      )}
      {warnings.length > 0 && (
        <>
          <div style={{ fontWeight: 600, color: "#e0a53a", marginTop: problems.length ? 6 : 0 }}>
            {warnings.length} warning{warnings.length > 1 ? "s" : ""}:
          </div>
          <ul style={{ margin: "4px 0 0", paddingLeft: 18 }}>
            {warnings.map((w, i) => (
              <li key={i} style={{ color: "#e0a53a" }}>
                {w}
              </li>
            ))}
          </ul>
        </>
      )}
    </div>
  );
}
