import { useEffect, useMemo, useState } from "react";
import { fetchCurveDoses, listCurvesWithSources, type CurveDose } from "./api";
import {
  curveMismatch,
  matchingCurve,
  type CurveNeed,
  type CurveRecord,
} from "./curveSource";
import { curveDoseUnit, missionScaleForRate, type MissionScale, type SpectrumTimeUnit } from "./spectrumUnits";

export interface ComparedRun {
  /** Column heading: the detector. */
  name: string;
  /** Run folder the curves are folded through. */
  jobId: string;
  /** The engine's own dose, before the mission factor. */
  dose: number;
}

/**
 * Dose-depth curves looked up on a finished raytrace's own rays.
 *
 * Chosen after the run, because nothing about the run depends on them: the server
 * folds every curve through the run's ray thicknesses at once, so picking another
 * environment's curve is immediate. A curve from the run's own environment says so;
 * any other names the environment its dose is for.
 */
export function CurveCompare({
  runs,
  need,
  scale,
  duration,
  ownCurve,
}: {
  runs: ComparedRun[];
  /** What a comparable curve must match; null when the run did not record it. */
  need: CurveNeed | null;
  scale: MissionScale | undefined;
  duration: { value: number; unit: SpectrumTimeUnit };
  /** The applied mission's own curve, preferred among those that match. */
  ownCurve?: string;
}) {
  const [curves, setCurves] = useState<string[]>([]);
  const [records, setRecords] = useState<Record<string, CurveRecord>>({});
  const [doses, setDoses] = useState<Record<string, Record<string, CurveDose>>>({});
  const [chosen, setChosen] = useState<string[] | null>(null);
  const [error, setError] = useState<string | null>(null);

  const ids = runs.map((r) => r.jobId).join(",");
  useEffect(() => {
    let alive = true;
    setChosen(null);
    setDoses({});
    setError(null);
    (async () => {
      const { curves, sources } = await listCurvesWithSources();
      if (!alive) return;
      setCurves(curves);
      setRecords(sources);
      for (const id of ids.split(",").filter(Boolean)) {
        const d = await fetchCurveDoses(id, curves);
        if (!alive) return;
        setDoses((prev) => ({ ...prev, [id]: d }));
      }
    })().catch((e) => alive && setError(e instanceof Error ? e.message : String(e)));
    return () => {
      alive = false;
    };
  }, [ids]);

  const auto = useMemo(
    () => (need ? matchingCurve(curves, records, need, ownCurve ?? "") : ""),
    [curves, records, need, ownCurve],
  );
  const shown = chosen ?? (auto ? [auto] : []);
  const same = (c: string) => need !== null && curveMismatch(records[c], need) === null;
  const madeFrom = (c: string) => records[c]?.made_from || "environment not recorded";
  const unit = scale?.doseUnit ?? "";
  const k = scale?.factor ?? 1;
  const rest = curves
    .filter((c) => !shown.includes(c))
    .sort((a, b) => Number(same(b)) - Number(same(a)) || a.localeCompare(b));

  const cell = (run: ComparedRun, curve: string) => {
    const d = doses[run.jobId]?.[curve];
    if (!d) return "…";
    if ("error" in d) return <span title={d.error}>unreadable</span>;
    const s = missionScaleForRate(/\/day/.test(d.label), duration);
    const curveUnit = curveDoseUnit(d.label, s);
    const value = d.dose * s.factor;
    const ratio = curveUnit === unit && run.dose > 0 ? value / (run.dose * k) : null;
    return (
      <>
        {value.toExponential(3)}
        {curveUnit !== unit && ` ${curveUnit}`}
        {ratio !== null && <span className="k"> ×{ratio.toPrecision(3)}</span>}
      </>
    );
  };

  return (
    <div style={{ marginTop: 8 }}>
      <div className="popup-section">
        compare with 1D curves{unit && ` · ${unit}`}
      </div>
      {error && <div className="save-err">{error}</div>}
      <div className="spectrum-table-scroll" style={{ maxHeight: 300 }}>
        <table className="spectrum-table curve-compare">
          <thead>
            <tr>
              {runs.map((r) => (
                <th key={r.jobId}>{r.name}</th>
              ))}
            </tr>
          </thead>
          <tbody>
            <tr className="curve-head">
              <td colSpan={runs.length}>
                <b>this raytrace</b>
              </td>
            </tr>
            <tr>
              {runs.map((r) => (
                <td key={r.jobId}>{(r.dose * k).toExponential(3)}</td>
              ))}
            </tr>
          </tbody>
          {shown.map((c) => {
            const why = need ? curveMismatch(records[c], need) : null;
            return (
              <tbody key={c}>
                <tr className="curve-head">
                  <td colSpan={runs.length} title={why ? `${c} ${why}` : madeFrom(c)}>
                    <button
                      className="rm"
                      style={{ float: "right" }}
                      title="remove from the comparison"
                      onClick={() => setChosen(shown.filter((x) => x !== c))}
                    >
                      ✕
                    </button>
                    <b>{c}</b>{" "}
                    {need && !why ? (
                      <span className="curve-same">✓ same environment</span>
                    ) : (
                      <div className={need ? "curve-other" : "k"}>
                        {need && "⚠ "}
                        {madeFrom(c)}
                      </div>
                    )}
                  </td>
                </tr>
                <tr>
                  {runs.map((r) => (
                    <td key={r.jobId}>{cell(r, c)}</td>
                  ))}
                </tr>
              </tbody>
            );
          })}
        </table>
      </div>
      {need && !auto && curves.length > 0 && (
        <div className="rayhint">
          No curve from this environment yet: make one on the 1D Transport tab, then open this run
          from Results.
        </div>
      )}
      <select
        value=""
        aria-label="add a curve"
        style={{ width: "100%" }}
        onChange={(e) => e.target.value && setChosen([...shown, e.target.value])}
      >
        <option value="">+ add a curve…</option>
        {rest.map((c) => (
          <option key={c} value={c}>
            {same(c) ? "✓ " : ""}
            {c} — {madeFrom(c)}
          </option>
        ))}
      </select>
      <div className="k" style={{ marginTop: 4 }}>
        A curve is the 1D dose behind solid material of each ray's thickness; it does not see gaps.
      </div>
    </div>
  );
}
