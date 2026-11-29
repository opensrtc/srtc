import { useMemo, useState } from "react";
import type { HiEnvironment } from "./api";
import {
  colorForZ,
  energyCurve,
  letCurve,
  letEdges,
  letHistogram,
  LET_UNIT,
  SECONDS_PER_DAY,
  TOTAL_COLOR,
  xAxisLabel,
  yAxisLabel,
  type HiCurve,
  type HiForm,
  type HiTimeUnit,
  type HiViewOptions,
  type HiXAxis,
} from "./heavyIonSpectra";
import { NumField } from "./NumField";
import { SpectrumPlot } from "./SpectrumPlot";

interface Props {
  env: HiEnvironment;
  /** Enabled-by-name map, shared with the panel: what you inspect is what transports. */
  enabled: Record<string, boolean>;
  setEnabled: (next: Record<string, boolean>) => void;
  /** Tracking cut [MeV/nucleon], also shared — it is a property of the environment. */
  minEnergy: number;
  setMinEnergy: (v: number) => void;
  onClose: () => void;
}

/// Cut-slider span. 0 means "no cut"; 200 MeV/u is well past any cut worth
/// setting (CREME96's convention is 10, and by 200 MeV/u even Fe ranges cm).
const CUT_MAX_MEV_PER_NUC = 200;

/**
 * Full-size heavy-ion environment inspector.
 *
 * Everything that decides *what* is plotted lives in the header here rather
 * than in the side panel: the species filter, the x quantity (MeV/u, total MeV,
 * or silicon LET), differential ⇄ integral, the flux time base, and the
 * tracking cut. The cut is live — dragging it re-bins the LET spectrum in the
 * browser with no server round trip, which is the point: the top of the LET
 * spectrum is where SEE rate integrals are most sensitive, and it is entirely
 * made of the ions the cut is deciding about.
 */
export function HeavyIonViewer({
  env,
  enabled,
  setEnabled,
  minEnergy,
  setMinEnergy,
  onClose,
}: Props) {
  const [xAxis, setXAxis] = useState<HiXAxis>("mev_per_nuc");
  const [form, setForm] = useState<HiForm>("differential");
  const [timeUnit, setTimeUnit] = useState<HiTimeUnit>("second");
  const [showTotal, setShowTotal] = useState(true);
  const [table, setTable] = useState(false);
  const [tableIdx, setTableIdx] = useState(0);
  const [filterOpen, setFilterOpen] = useState(false);

  const opts: HiViewOptions = { xAxis, form, timeUnit, minMevPerNucleon: minEnergy };
  const selected = useMemo(
    () => env.species.filter((s) => enabled[s.name]),
    [env.species, enabled],
  );

  const edges = useMemo(() => letEdges(), []);

  // Neutral and leptonic components of a transmitted OLTARIS file (photon,
  // neutron, electron) are not part of a LET product — the same exclusion
  // `raytrace::hi_depth` makes. Photons and neutrons have no silicon LET at
  // all, but electrons do, so without this an enabled electron curve would
  // quietly inflate the "all species" total that SEE rates are read off.
  const ions = useMemo(() => selected.filter((s) => s.z >= 1), [selected]);
  const droppedFromLet = selected.length - ions.length;

  const curves = useMemo<HiCurve[]>(() => {
    if (xAxis !== "let") {
      // No total on an energy axis: species are tabulated on their own grids,
      // and summing densities across grids would need an interpolation this
      // plot has no business inventing. The LET axis bins, so there it is exact.
      return selected
        .map((s) => ({
          label: s.name,
          color: colorForZ(s.z),
          points: energyCurve(s, opts),
        }))
        .filter((c) => c.points.length > 1);
    }
    const total = new Array<number>(edges.length - 1).fill(0);
    const perSpecies: HiCurve[] = [];
    for (const s of ions) {
      const hist = letHistogram(s, minEnergy, edges);
      for (let b = 0; b < total.length; b++) total[b] += hist[b];
      const pts = letCurve(hist, edges, { form, timeUnit });
      if (pts.length > 1) {
        perSpecies.push({ label: s.name, color: colorForZ(s.z), points: pts });
      }
    }
    const totalPts = letCurve(total, edges, { form, timeUnit });
    return showTotal && totalPts.length > 1
      ? [...perSpecies, { label: "all species", color: TOTAL_COLOR, points: totalPts }]
      : perSpecies;
    // `opts` is rebuilt every render; its fields are the real dependencies.
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [selected, ions, edges, xAxis, form, timeUnit, minEnergy, showTotal]);

  const plotSeries = useMemo(
    () =>
      curves.map((c) => ({
        label: c.label,
        color: c.color,
        points: c.points,
        width: c.label === "all species" ? 3 : 1.5,
      })),
    [curves],
  );

  // Integral flux carried by the selected species above the cut, in the plot's
  // time base — the single number that says what the cut is keeping.
  const kept = useMemo(() => {
    const t = timeUnit === "second" ? 1 / SECONDS_PER_DAY : 1;
    return (
      ions.reduce(
        (acc, s) => acc + letHistogram(s, minEnergy, edges).reduce((a, b) => a + b, 0),
        0,
      ) * t
    );
  }, [ions, minEnergy, edges, timeUnit]);

  const allOn = env.species.every((s) => enabled[s.name]);
  const setAll = (on: boolean) =>
    setEnabled(Object.fromEntries(env.species.map((s) => [s.name, on])));
  const toggle = (name: string, on: boolean) => setEnabled({ ...enabled, [name]: on });

  const tblRows = curves[Math.min(tableIdx, Math.max(0, curves.length - 1))]?.points ?? [];
  const timeLabel = timeUnit === "second" ? "s" : "day";

  return (
    <div className="overlay spectrum-backdrop" onClick={onClose}>
      <div className="spectrum-viewer" onClick={(e) => e.stopPropagation()}>
        <div className="popup-head">
          <span className="popup-title">
            Heavy-ion environment — {env.file.split("/").pop()}
          </span>
          <div className="winbtns">
            <button className={table ? "chip active" : "chip"} onClick={() => setTable((t) => !t)}>
              {table ? "plot" : "table"}
            </button>
            <button className="rm" title="close" onClick={onClose}>
              ✕
            </button>
          </div>
        </div>

        <div className="row hi-controls">
          <div
            className="hi-filter"
            onMouseLeave={() => setFilterOpen(false)}
            style={{ position: "relative" }}
          >
            <button className="chip" onClick={() => setFilterOpen((v) => !v)}>
              species ({selected.length}/{env.species.length}) ▾
            </button>
            {filterOpen && (
              <div
                className="menubar-drop"
                style={{ maxHeight: 320, overflowY: "auto", minWidth: 200, zIndex: 30 }}
              >
                <label className="checkrow" style={{ borderBottom: "1px solid #333" }}>
                  <input
                    type="checkbox"
                    checked={allOn}
                    onChange={(e) => setAll(e.target.checked)}
                  />
                  <span>{allOn ? "none" : "all"}</span>
                </label>
                {env.species.map((s) => (
                  <label className="checkrow" key={s.name} title={`Z=${s.z} A=${s.a}`}>
                    <input
                      type="checkbox"
                      checked={!!enabled[s.name]}
                      onChange={(e) => toggle(s.name, e.target.checked)}
                    />
                    <span style={{ color: colorForZ(s.z) }}>{s.name}</span>
                    <span className="k" style={{ marginLeft: "auto" }}>
                      {s.integral.toExponential(1)}
                    </span>
                  </label>
                ))}
              </div>
            )}
          </div>

          <label className="num">
            <span>x axis</span>
            <select value={xAxis} onChange={(e) => setXAxis(e.target.value as HiXAxis)}>
              <option value="mev_per_nuc">Energy [MeV/u]</option>
              <option value="mev_total">Energy [MeV] total</option>
              <option value="let">LET in Si [{LET_UNIT}]</option>
            </select>
          </label>

          <label className="num">
            <span>flux</span>
            <select
              value={timeUnit}
              onChange={(e) => setTimeUnit(e.target.value as HiTimeUnit)}
              title="display time base only — transport always runs in SRTC's native per-day convention"
            >
              <option value="second">particles/cm²/s</option>
              <option value="day">particles/cm²/day</option>
            </select>
          </label>

          <div className="popup-modes">
            <button
              className={form === "differential" ? "chip active" : "chip"}
              onClick={() => setForm("differential")}
            >
              differential
            </button>
            <button
              className={form === "integral" ? "chip active" : "chip"}
              onClick={() => setForm("integral")}
              title="flux above each x — for LET this is the curve a device σ(LET) is folded against"
            >
              integral
            </button>
          </div>

          {xAxis === "let" && (
            <label className="checkrow" style={{ width: "auto" }}>
              <input
                type="checkbox"
                checked={showTotal}
                onChange={(e) => setShowTotal(e.target.checked)}
              />
              <span>total</span>
            </label>
          )}
        </div>

        <div className="row hi-cut">
          <span className="k" style={{ whiteSpace: "nowrap" }}>
            cut ≥
          </span>
          <input
            className="hi-cut-slider"
            type="range"
            min={0}
            max={CUT_MAX_MEV_PER_NUC}
            step={0.5}
            value={Math.min(minEnergy, CUT_MAX_MEV_PER_NUC)}
            onChange={(e) => setMinEnergy(parseFloat(e.target.value))}
            title="ions below this are dropped from the plot, from the LET spectrum and from transport"
          />
          <NumField value={minEnergy} min={0} onCommit={setMinEnergy} style={{ width: 66 }} />
          <span className="k">MeV/u</span>
          <button className="chip" onClick={() => setMinEnergy(10)} title="CREME96's convention">
            10
          </button>
          <button className="chip" onClick={() => setMinEnergy(0)} title="no cut">
            off
          </button>
          <span className="k" style={{ marginLeft: "auto", whiteSpace: "nowrap" }}>
            {kept.toExponential(3)} ions/cm²/{timeLabel} above the cut
          </span>
        </div>

        {curves.length === 0 ? (
          <div className="rayhint">
            Nothing to plot — no species selected, or the cut has removed every point.
          </div>
        ) : !table ? (
          <SpectrumPlot
            width={780}
            height={430}
            xLabel={xAxisLabel(xAxis)}
            yLabel={yAxisLabel(opts)}
            series={plotSeries}
            markerX={xAxis === "mev_per_nuc" && minEnergy > 0 ? minEnergy : undefined}
            markerLabel={xAxis === "mev_per_nuc" && minEnergy > 0 ? "cut" : undefined}
          />
        ) : (
          <div className="spectrum-table-wrap">
            <select value={tableIdx} onChange={(e) => setTableIdx(parseInt(e.target.value, 10))}>
              {curves.map((c, i) => (
                <option key={c.label} value={i}>
                  {c.label}
                </option>
              ))}
            </select>
            <div className="spectrum-table-scroll">
              <table className="spectrum-table">
                <thead>
                  <tr>
                    <th>{xAxisLabel(xAxis)}</th>
                    <th>{yAxisLabel(opts)}</th>
                  </tr>
                </thead>
                <tbody>
                  {tblRows.map(([x, y], i) => (
                    <tr key={i}>
                      <td>{x.toExponential(4)}</td>
                      <td>{y.toExponential(4)}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </div>
        )}

        <div className="rayhint">
          {xAxis === "let" ? (
            <>
              LET is <b>unrestricted</b> silicon <b>mass</b> stopping power (δ-rays
              counted at the track) in <b>{LET_UNIT}</b>, the unit device σ(LET) curves
              are published against. Binned on the same grid <code>hi-depth-sweep</code>
              writes — 24 bins/decade, 4.3×10⁻⁵ to 4.3×10² {LET_UNIT} — so an environment
              spectrum here overlays a transported one. Ions below the cut carry the highest LET of all, which is why
              the top of the curve moves so much as you drag it.
              {droppedFromLet > 0 && (
                <>
                  {" "}
                  {droppedFromLet} selected neutral/leptonic species (photon, neutron,
                  electron) are excluded here — they are not part of a LET product.
                </>
              )}
            </>
          ) : (
            <>
              Per-nucleon is a change of variable, not a relabelled axis: dN/d(E/A) = A ·
              dN/dE, so heavy species sit higher here than on the total-MeV axis. The dashed
              line marks the cut.
            </>
          )}{" "}
          Selection and cut are shared with the Transport and Raytrace tabs.
        </div>
      </div>
    </div>
  );
}
