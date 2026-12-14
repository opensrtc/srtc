import { useMemo, useState } from "react";
import { SpectrumPlot } from "./SpectrumPlot";
import { differential, integral, RawSpectrum } from "./spectra";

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
}: Props) {
  const [form, setForm] = useState<"differential" | "integral">("differential");
  const [table, setTable] = useState(false);
  const [tableIdx, setTableIdx] = useState(0);

  const grouped = series[0]?.grouped ?? false;
  const time = perTime ?? (grouped ? "" : "/day");
  const unit = form === "differential" ? `[/cm²/${xUnit}${time}]` : `[/cm²${time}]`;
  const axisSymbol = xUnit === "MeV" ? "E" : "x";
  const yLabel =
    (form === "differential" ? `dN/d${axisSymbol} ` : `fluence(>${axisSymbol}) `) + unit;

  const plotSeries = useMemo(
    () =>
      series.map((s) => ({
        label: s.label,
        color: s.color,
        points: form === "differential" ? differential(s) : integral(s),
      })),
    [series, form],
  );
  const tblRows = useMemo(() => {
    const s = series[tableIdx];
    if (!s) return [];
    return form === "differential" ? differential(s) : integral(s);
  }, [series, tableIdx, form]);

  return (
    <div className="overlay spectrum-backdrop" onClick={onClose}>
      <div className="spectrum-viewer" onClick={(e) => e.stopPropagation()}>
        <div className="popup-head">
          <span className="popup-title">{title}</span>
          <div className="winbtns">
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
