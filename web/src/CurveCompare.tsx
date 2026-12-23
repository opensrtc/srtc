import { useContext, useEffect, useMemo, useState } from "react";
import { MissionCurvesContext } from "./mission/missionCurves";
import { fetchCurveDoses, listCurvesWithSources, type CurveDoses } from "./api";
import {
  curveMaterialNote,
  curveMismatch,
  type CurveNeed,
  type CurveRecord,
} from "./curveSource";
import { curveDoseUnit, missionScaleForRate, type MissionScale, type SpectrumTimeUnit } from "./spectrumUnits";

/** Menu entry that lists the other missions' curves; not a curve name (no `.csv`). */
const OTHERS = "*others*";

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
 *
 * A curve is also for one material. Behind several, the run's own environment's
 * curves are combined layer by layer, one per material, and a single curve says it
 * reads all the shielding as its own.
 */
export function CurveCompare({
  runs,
  need,
  scale,
  duration,
}: {
  runs: ComparedRun[];
  /** What a comparable curve must match; null when the run did not record it. */
  need: CurveNeed | null;
  scale: MissionScale | undefined;
  duration: { value: number; unit: SpectrumTimeUnit };
}) {
  const [curves, setCurves] = useState<string[]>([]);
  const [records, setRecords] = useState<Record<string, CurveRecord>>({});
  const [doses, setDoses] = useState<Record<string, CurveDoses>>({});
  const [chosen, setChosen] = useState<string[] | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [showAll, setShowAll] = useState(false);
  const owns = useContext(MissionCurvesContext);

  const ids = runs.map((r) => r.jobId).join(",");
  const needKey = JSON.stringify(need);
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
        const d = await fetchCurveDoses(id, curves, need);
        if (!alive) return;
        setDoses((prev) => ({ ...prev, [id]: d }));
      }
    })().catch((e) => alive && setError(e instanceof Error ? e.message : String(e)));
    return () => {
      alive = false;
    };
    // `needKey` stands for `need`, which callers rebuild every render.
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [ids, needKey]);

  const ready = runs.length > 0 && runs.every((r) => doses[r.jobId]);
  // Every material any of these runs crosses.
  const shield = useMemo(() => {
    const seen = new Map<string, CurveDoses["shield"][number]>();
    for (const r of runs)
      for (const m of doses[r.jobId]?.shield ?? []) if (!seen.has(m.slug)) seen.set(m.slug, m);
    return [...seen.values()];
  }, [runs, doses]);
  const layers = shield.length > 1;
  const missing = shield.filter((m) => !m.curve);
  const combined = need !== null && layers && ready && missing.length === 0;
  const auto = !layers ? (shield[0]?.curve ?? "") : "";
  const shown = chosen ?? (auto ? [auto] : []);
  const problem = (c: string) => {
    const lines = [];
    if (need && curveMismatch(records[c], need)) lines.push(madeFrom(c));
    const material = curveMaterialNote(records[c], shield);
    if (material) lines.push(material);
    return lines;
  };
  const same = (c: string) => need !== null && records[c] !== undefined && problem(c).length === 0;
  const madeFrom = (c: string) => records[c]?.made_from || "environment not recorded";
  const unit = scale?.doseUnit ?? "";
  const k = scale?.factor ?? 1;
  const rest = curves
    .filter((c) => !shown.includes(c))
    .sort((a, b) => Number(same(b)) - Number(same(a)) || a.localeCompare(b));
  // The run's own environment's curves and the mission's; the rest on request.
  const relevant = (c: string) =>
    (need !== null && records[c]?.environment === need.environment) || owns(c, records[c]);
  const offered = showAll ? rest : rest.filter(relevant);
  const nOther = rest.length - offered.length;

  const cell = (run: ComparedRun, d: { dose: number; label: string } | { error: string } | null | undefined) => {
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
          {combined && (
            <tbody>
              <tr className="curve-head">
                <td colSpan={runs.length}>
                  <b>1D curves, layer by layer</b>{" "}
                  <span className="curve-same">✓ same environment</span>
                  <div className="k">{shield.map((m) => `${m.name}: ${m.curve}`).join(" · ")}</div>
                  {runs.some((r) => (doses[r.jobId]?.layered?.doubtful_share ?? 0) > 0.1) && (
                    <div className="curve-other">
                      ⚠ past the electrons' range: can be off several times, trust the raytrace
                    </div>
                  )}
                </td>
              </tr>
              <tr>
                {runs.map((r) => (
                  <td key={r.jobId}>{cell(r, doses[r.jobId]?.layered)}</td>
                ))}
              </tr>
            </tbody>
          )}
          {shown.map((c) => {
            const why = problem(c);
            return (
              <tbody key={c}>
                <tr className="curve-head">
                  <td colSpan={runs.length} title={madeFrom(c)}>
                    <button
                      className="rm"
                      style={{ float: "right" }}
                      title="remove from the comparison"
                      onClick={() => setChosen(shown.filter((x) => x !== c))}
                    >
                      ✕
                    </button>
                    <b>{c}</b>{" "}
                    {same(c) && <span className="curve-same">✓ same environment</span>}
                    {!need && <div className="k">{madeFrom(c)}</div>}
                    {why.map((w) => (
                      <div className="curve-other" key={w}>
                        ⚠ {w}
                      </div>
                    ))}
                  </td>
                </tr>
                <tr>
                  {runs.map((r) => (
                    <td key={r.jobId}>{cell(r, doses[r.jobId]?.doses[c])}</td>
                  ))}
                </tr>
              </tbody>
            );
          })}
        </table>
      </div>
      {need && ready && missing.length > 0 && (
        <div className="rayhint">
          No {missing.map((m) => `${m.name} (${Math.max(1, Math.round(m.share * 100))}% of the shielding)`).join(" or ")}{" "}
          curve from this environment yet: make {missing.length > 1 ? "them" : "one"} on the 1D
          Transport tab, then open this run from Results.
        </div>
      )}
      <select
        value=""
        aria-label="add a curve"
        style={{ width: "100%" }}
        onChange={(e) => {
          if (e.target.value === OTHERS) setShowAll(true);
          else if (e.target.value) setChosen([...shown, e.target.value]);
        }}
      >
        <option value="">+ add a curve…</option>
        {offered.map((c) => (
          <option key={c} value={c}>
            {same(c) ? "✓ " : ""}
            {c} — {madeFrom(c)}
          </option>
        ))}
        {nOther > 0 && (
          <option value={OTHERS}>
            list {nOther} curve{nOther === 1 ? "" : "s"} from other missions…
          </option>
        )}
      </select>
      <div className="k" style={{ marginTop: 4 }}>
        A curve is the 1D dose behind solid material; it does not see gaps.
      </div>
    </div>
  );
}
