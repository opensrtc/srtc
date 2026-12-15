// Pop-out tables and plots for a run read back from history — the same views a
// run opens when it finishes, plus a generic one for any CSV in a run folder.
import { useEffect, useMemo, useState } from "react";
import { fetchResultFile, type RaytraceSpectrum } from "./api";
import { toRawSpectrum } from "./RaytraceTab";
import type { RunBasis } from "./runBasis";
import { RunBasisBlock } from "./RunBasisBlock";
import { SpectrumPlot } from "./SpectrumPlot";
import { MissionNote, SpectrumViewer } from "./SpectrumViewer";
import { curveDoseUnit, missionScaleForRate, type SpectrumTimeUnit } from "./spectrumUnits";
import { UNRECORDED_DOSE_UNIT, UNRECORDED_NOTE } from "./unrecorded";

const PLOT_CAP = 4 * 1024 * 1024;
const TABLE_ROWS = 2000;
const COLORS = ["#4ea1ff", "#ff6b6b", "#ffd166", "#b085f5", "#5fd38d", "#f29e4c", "#9aa7b4", "#e56bb0"];

export interface ParsedCsv {
  header: string[];
  rows: string[][];
  /** `#` lines above or between the rows: the engine's own notes and units. */
  comments: string[];
}

export function parseCsv(text: string): ParsedCsv {
  const comments: string[] = [];
  const lines: string[] = [];
  for (const raw of text.split(/\r?\n/)) {
    const line = raw.trim();
    if (!line) continue;
    if (line.startsWith("#")) comments.push(line);
    else lines.push(line);
  }
  const split = (l: string) => l.split(",").map((c) => c.trim());
  const first = lines[0] ? split(lines[0]) : [];
  // A file with no header row (all-numeric first line) gets column numbers.
  const headed = first.some((c) => c !== "" && !Number.isFinite(Number(c)));
  return {
    header: headed ? first : first.map((_, i) => `column ${i + 1}`),
    rows: lines.slice(headed ? 1 : 0).map(split),
    comments,
  };
}

/** Series for a generic plot of a CSV: x is the first numeric column (or the
 *  geometric middle of a leading low/high pair), every other numeric column is
 *  a curve, and a text column splits the rows into groups. */
export function csvSeries(csv: ParsedCsv): { xLabel: string; series: { label: string; color: string; points: [number, number][] }[] } {
  const n = csv.header.length;
  const numeric = csv.header.map((_, c) => csv.rows.length > 0 && csv.rows.every((r) => Number.isFinite(Number(r[c]))));
  const groupCol = numeric.findIndex((x) => !x);
  const nums = csv.header.map((_, c) => c).filter((c) => numeric[c]);
  if (nums.length < 2) return { xLabel: "", series: [] };
  const pair = /low|lo$|min/i.test(csv.header[nums[0]]) && /high|hi$|max/i.test(csv.header[nums[1]]);
  const xOf = (r: string[]) => {
    const a = Number(r[nums[0]]);
    if (!pair) return a;
    const b = Number(r[nums[1]]);
    return a > 0 && b > 0 ? Math.sqrt(a * b) : (a + b) / 2;
  };
  const yCols = nums.slice(pair ? 2 : 1);
  const groups = new Map<string, string[][]>();
  for (const r of csv.rows) {
    if (r.length < n) continue;
    const key = groupCol >= 0 ? r[groupCol] : "";
    if (!groups.has(key)) groups.set(key, []);
    groups.get(key)!.push(r);
  }
  const series: { label: string; color: string; points: [number, number][] }[] = [];
  for (const [key, rows] of groups) {
    for (const c of yCols) {
      const points = rows
        .map((r) => [xOf(r), Number(r[c])] as [number, number])
        .filter(([x, y]) => x > 0 && y > 0);
      if (points.length > 1) {
        series.push({
          label: key ? `${key} · ${csv.header[c]}` : csv.header[c],
          color: COLORS[series.length % COLORS.length],
          points,
        });
      }
    }
  }
  return {
    xLabel: pair ? `${csv.header[nums[0]]} – ${csv.header[nums[1]]} (bin middle)` : csv.header[nums[0]],
    series: series.slice(0, 16),
  };
}

/** Any CSV of a run as a table or a log–log plot. Axis and column names are the
 *  file's own, so a unit shown here is the one the engine wrote; `unitNote`
 *  says what that means for this run. */
export function CsvPopup({
  runId,
  relPath,
  name,
  unitNote,
  initial = "table",
  onClose,
}: {
  runId: string;
  relPath: string;
  name: string;
  unitNote?: string;
  initial?: "table" | "plot";
  onClose: () => void;
}) {
  const [csv, setCsv] = useState<ParsedCsv | null>(null);
  const [truncated, setTruncated] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [view, setView] = useState<"table" | "plot">(initial);

  useEffect(() => {
    let alive = true;
    fetchResultFile(runId, relPath, PLOT_CAP)
      .then((r) => {
        if (!alive) return;
        setCsv(parseCsv(r.text));
        setTruncated(r.truncated);
      })
      .catch((e) => alive && setError(e instanceof Error ? e.message : String(e)));
    return () => {
      alive = false;
    };
  }, [runId, relPath]);

  const plot = useMemo(() => (csv ? csvSeries(csv) : { xLabel: "", series: [] }), [csv]);

  return (
    <div className="overlay spectrum-backdrop" onClick={onClose}>
      <div className="spectrum-viewer" onClick={(e) => e.stopPropagation()}>
        <div className="popup-head">
          <span className="popup-title">{name}</span>
          <div className="winbtns">
            <button className={view === "table" ? "chip active" : "chip"} onClick={() => setView("table")}>
              table
            </button>
            <button
              className={view === "plot" ? "chip active" : "chip"}
              disabled={plot.series.length === 0}
              title={plot.series.length === 0 ? "no two numeric columns with positive values to plot" : "log–log plot of every numeric column against the first"}
              onClick={() => setView("plot")}
            >
              plot
            </button>
            <button className="rm" title="close" onClick={onClose}>
              ✕
            </button>
          </div>
        </div>
        {unitNote && <div className="rayhint">{unitNote}</div>}
        {error && <div className="save-err">{error}</div>}
        {!csv && !error && <div className="rayhint">loading…</div>}
        {csv && truncated && <div className="rayhint">showing the first {PLOT_CAP / 1024 / 1024} MB of the file</div>}
        {csv && csv.comments.length > 0 && (
          <pre className="resfile-body" style={{ maxHeight: 90 }}>
            {csv.comments.join("\n")}
          </pre>
        )}
        {csv && view === "plot" && plot.series.length > 0 && (
          <SpectrumPlot
            width={780}
            height={440}
            xLabel={plot.xLabel}
            yLabel={plot.series.length === 1 ? plot.series[0].label : "value (columns as named in the file)"}
            series={plot.series}
          />
        )}
        {csv && (view === "table" || plot.series.length === 0) && (
          <div className="spectrum-table-wrap">
            {csv.rows.length > TABLE_ROWS && (
              <div className="rayhint">
                first {TABLE_ROWS} of {csv.rows.length} rows — download the file for all of them
              </div>
            )}
            <div className="spectrum-table-scroll">
              <table className="spectrum-table">
                <thead>
                  <tr>
                    {csv.header.map((h, i) => (
                      <th key={i}>{h}</th>
                    ))}
                  </tr>
                </thead>
                <tbody>
                  {csv.rows.slice(0, TABLE_ROWS).map((r, i) => (
                    <tr key={i}>
                      {r.map((c, j) => (
                        <td key={j}>{c}</td>
                      ))}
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

const exp = (v: unknown, k = 1) => {
  const n = Number(v);
  return Number.isFinite(n) ? (n * k).toExponential(3) : "—";
};

/** One raytrace pass read back from its folder: the dose with its unit and the
 *  rates behind it, the split by depositing species, and the transmitted
 *  spectra — what the Raytrace tab shows when the pass finishes. */
export function RaytraceRunPopup({
  title,
  result,
  basis,
  duration,
  onClose,
}: {
  title: string;
  /** `out.csv` as an object, plus `spectra`. */
  result: any;
  /** Undefined when the run did not record its sources. */
  basis?: RunBasis;
  duration: { value: number; unit: SpectrumTimeUnit };
  onClose: () => void;
}) {
  const [spectrum, setSpectrum] = useState(false);
  const scale = basis?.scale;
  const k = scale?.factor ?? 1;
  const unit = scale?.doseUnit ?? UNRECORDED_DOSE_UNIT;
  const label = scale?.doseLabel ?? "dose";
  const dose = Number(result?.dose_rad_day);
  const spectra = (result?.spectra as RaytraceSpectrum[] | undefined) ?? [];
  const species: [string, string][] = [
    ["proton", "dose_proton"],
    ["electron", "dose_electron"],
    ["photon", "dose_photon"],
    ["neutron", "dose_neutron"],
    ["heavy ions", "dose_ion"],
  ];
  const curve = Number(result?.curve_dose_rad_day);
  const curveLabel = String(result?.curve_dose_unit ?? "");
  const curveScale = missionScaleForRate(/\/day/.test(curveLabel), duration);
  return (
    <div className="overlay spectrum-backdrop" onClick={onClose}>
      <div className="spectrum-viewer" onClick={(e) => e.stopPropagation()}>
        <div className="popup-head">
          <span className="popup-title">{title}</span>
          <div className="winbtns">
            {spectra.length > 0 && (
              <button className="chip" onClick={() => setSpectrum(true)}>
                spectrum plot
              </button>
            )}
            <button className="rm" title="close" onClick={onClose}>
              ✕
            </button>
          </div>
        </div>
        {scale?.applied && <MissionNote mission={scale} what="mission dose and fluence" rate="per-day rate" />}
        {basis ? <RunBasisBlock basis={basis} /> : <div className="dosewarning">⚠ {UNRECORDED_NOTE}</div>}
        <div className="spectrum-table-wrap">
          <div className="spectrum-table-scroll">
            <table className="spectrum-table">
              <thead>
                <tr>
                  <th style={{ textAlign: "left" }}>quantity</th>
                  <th>value</th>
                  <th style={{ textAlign: "left" }}>unit</th>
                </tr>
              </thead>
              <tbody>
                <tr>
                  <td style={{ textAlign: "left" }}>{label}</td>
                  <td>{exp(dose, k)}</td>
                  <td style={{ textAlign: "left" }}>{unit}</td>
                </tr>
                {Number.isFinite(dose) &&
                  basis?.figures(dose).map((f) => (
                    <tr key={f.label} title={f.title}>
                      <td style={{ textAlign: "left" }}>{f.label}</td>
                      <td>{f.value.toExponential(3)}</td>
                      <td style={{ textAlign: "left" }}>{f.unit}</td>
                    </tr>
                  ))}
                {species
                  .filter(([, key]) => Number(result?.[key]) > 0)
                  .map(([name, key]) => (
                    <tr key={key}>
                      <td style={{ textAlign: "left", paddingLeft: 18 }}>deposited by {name}</td>
                      <td>{exp(result[key], k)}</td>
                      <td style={{ textAlign: "left" }}>
                        {key === "dose_ion" && basis && !basis.isRate ? "rad/day (ions are a per-day flux)" : unit}
                      </td>
                    </tr>
                  ))}
                {Number.isFinite(curve) && (
                  <tr title="dose-depth-curve lookup on the same rays, in the curve file's own unit">
                    <td style={{ textAlign: "left" }}>curve cross-check</td>
                    <td>{exp(curve, curveScale.factor)}</td>
                    <td style={{ textAlign: "left" }}>{curveDoseUnit(curveLabel, curveScale)}</td>
                  </tr>
                )}
                <tr>
                  <td style={{ textAlign: "left" }}>mean depth</td>
                  <td>{exp(result?.mean_depth_g_cm2)}</td>
                  <td style={{ textAlign: "left" }}>g/cm²</td>
                </tr>
                <tr>
                  <td style={{ textAlign: "left" }}>rays</td>
                  <td>{String(result?.n_rays ?? "—")}</td>
                  <td style={{ textAlign: "left" }}>
                    {String(result?.method ?? "")}
                  </td>
                </tr>
              </tbody>
            </table>
          </div>
        </div>
        {spectrum && (
          <SpectrumViewer
            title={`Transmitted spectrum · ${title}`}
            series={toRawSpectrum(spectra)}
            perTime={scale ? scale.perTime : ""}
            mission={scale}
            onClose={() => setSpectrum(false)}
          />
        )}
      </div>
    </div>
  );
}
