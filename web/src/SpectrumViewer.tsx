import { useMemo, useState } from "react";
import { SpectrumPlot } from "./SpectrumPlot";
import { differential, integral, RawSpectrum } from "./spectra";
import type { MissionScale } from "./spectrumUnits";

interface Props {
  title: string;
  series: RawSpectrum[];
  onClose: () => void;
  /// x-axis quantity. Defaults to energy; the heavy-ion panel also views its
  /// spectra against silicon LET, where labelling the axis "Energy" and the
  /// density "/MeV" would be wrong.
  xLabel?: string;
  /// x-axis unit as it appears in the differential y-unit (`dN/dx [/cm²/<unit>]`).
  xUnit?: string;
  /// Time part of the y unit: "/day" for a per-day rate, "" for a total. When
  /// omitted, ungrouped series are taken to be per day and grouped ones not.
  perTime?: string;
  /// Set for a result of flux sources: `series` then holds the engine's
  /// PER-DAY values, and the viewer shows them over the mission (× the mission
  /// days) or as the average flux, switchable, with the span in the unit.
  mission?: MissionScale;
  /// Name of the plotted quantity when it is neither a plain flux nor a plain
  /// fluence — a plot that mixes the two, say. Default: from the time base.
  quantityWord?: string;
  /// The values count particles crossing a surface: no "/cm²", not a fluence.
  crossings?: boolean;
}

// Large modal for inspecting spectra: log–log plot with labelled axes/units, a
// differential ⇄ integral toggle, and a tabular (scientific-notation) view.
export function SpectrumViewer({
  title,
  series,
  onClose,
  xLabel = "Energy [MeV]",
  xUnit = "MeV",
  perTime,
  mission,
  quantityWord,
  crossings = false,
}: Props) {
  const [rate, setRate] = useState(false);
  const scaled = !!mission?.applied;
  const k = scaled && !rate ? mission!.factor : 1;
  const [form, setForm] = useState<"differential" | "integral">("differential");
  const [table, setTable] = useState(false);
  const [tableIdx, setTableIdx] = useState(0);

  const grouped = series[0]?.grouped ?? false;
  const time = scaled ? (rate ? "/day" : mission!.perTime) : (perTime ?? (grouped ? "" : "/day"));
  const area = crossings ? "" : "/cm²";
  const unit = form === "differential" ? `[${area}/${xUnit}${time}]` : `[${area || "count"}${time}]`;
  const axisSymbol = xUnit === "MeV" ? "E" : "x";
  // Name the quantity as well as its unit: "/cm²/MeV" alone does not say
  // whether the curve is a rate or a total over the mission.
  const total = crossings ? "particles crossing" : "mission fluence";
  const average = crossings ? "average crossings" : "average flux";
  const word = quantityWord ?? (scaled ? (rate ? average : total) : crossings ? total : time === "/day" ? "flux" : "fluence");
  const yLabel =
    (form === "differential" ? `${word} dN/d${axisSymbol} ` : `${word} (>${axisSymbol}) `) + unit;
  const mul = (pts: [number, number][]): [number, number][] =>
    k === 1 ? pts : pts.map(([e, v]) => [e, v * k]);

  const plotSeries = useMemo(
    () =>
      series.map((s) => ({
        label: s.label,
        color: s.color,
        points: mul(form === "differential" ? differential(s) : integral(s)),
      })),
    [series, form, k],
  );
  const tblRows = useMemo(() => {
    const s = series[tableIdx];
    if (!s) return [];
    return mul(form === "differential" ? differential(s) : integral(s));
  }, [series, tableIdx, form, k]);

  return (
    <div className="overlay spectrum-backdrop" onClick={onClose}>
      <div className="spectrum-viewer" onClick={(e) => e.stopPropagation()}>
        <div className="popup-head">
          <span className="popup-title">{title}</span>
          <div className="winbtns">
            {scaled && (
              <>
                <button
                  className={!rate ? "chip active" : "chip"}
                  title={mission!.title}
                  onClick={() => setRate(false)}
                >
                  {total} ({mission!.span})
                </button>
                <button
                  className={rate ? "chip active" : "chip"}
                  title={`the ${average} per day over the mission, as the engine transported it`}
                  onClick={() => setRate(true)}
                >
                  {average} (/day)
                </button>
              </>
            )}
            <button
              className={form === "differential" ? "chip active" : "chip"}
              onClick={() => setForm("differential")}
            >
              differential
            </button>
            <button
              className={form === "integral" ? "chip active" : "chip"}
              onClick={() => setForm("integral")}
            >
              integral
            </button>
            <button className={table ? "chip active" : "chip"} onClick={() => setTable((t) => !t)}>
              {table ? "plot" : "table"}
            </button>
            <button className="rm" title="close" onClick={onClose}>
              ✕
            </button>
          </div>
        </div>

        {scaled && <MissionNote mission={mission!} what={total} rate={`${average} per day`} />}

        {series.length === 0 ? (
          <div className="rayhint">No spectrum to show.</div>
        ) : !table ? (
          <SpectrumPlot
            width={780}
            height={460}
            xLabel={xLabel}
            yLabel={yLabel}
            series={plotSeries}
          />
        ) : (
          <div className="spectrum-table-wrap">
            <select value={tableIdx} onChange={(e) => setTableIdx(parseInt(e.target.value, 10))}>
              {series.map((s, i) => (
                <option key={i} value={i}>
                  {s.label}
                </option>
              ))}
            </select>
            <div className="spectrum-table-scroll">
              <table className="spectrum-table">
                <thead>
                  <tr>
                    <th>{xLabel}</th>
                    <th>{yLabel}</th>
                  </tr>
                </thead>
                <tbody>
                  {tblRows.map(([e, v], i) => (
                    <tr key={i}>
                      <td>{e.toExponential(4)}</td>
                      <td>{v.toExponential(4)}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </div>
        )}
      </div>
    </div>
  );
}

/// One line saying what span a mission total covers and how it relates to the
/// rate, shown under a popup's title so no figure in it is a bare "rad" or
/// "/cm²".
export function MissionNote({
  mission,
  what,
  rate,
}: {
  mission: MissionScale;
  what: string;
  rate: string;
}) {
  return (
    <div className="rayhint" style={{ margin: "2px 0 6px" }}>
      mission duration <b>{mission.span}</b> = {Number(mission.days.toPrecision(7))} days · {what} ={" "}
      {rate} × {Number(mission.days.toPrecision(7))} days
    </div>
  );
}
