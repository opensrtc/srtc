import { useEffect, useMemo, useRef } from "react";
import uPlot from "uplot";
import "uplot/dist/uPlot.min.css";

export interface PlotSeries {
  label: string;
  color: string;
  points: [number, number][]; // [energy_MeV, value]
  /// Line width in px (default 2) — e.g. a thicker line for a total that
  /// several other series break down.
  width?: number;
}

interface Props {
  series: PlotSeries[];
  width?: number;
  height?: number;
  xLabel?: string;
  yLabel?: string;
  logX?: boolean;
  /// Optional vertical reference line, in x-axis units — e.g. the heavy-ion
  /// tracking cut, so the user can see where on the spectrum it bites.
  markerX?: number;
  /// Label drawn beside `markerX`.
  markerLabel?: string;
}

// Content fingerprint of the series: label/color/width plus every plotted
// coordinate. The plot is rebuilt from scratch on each change, so this is what
// decides "changed". Array identity cannot: callers build the series inline, so
// it says "changed" on every parent render, and a plot that tears itself down
// and rebuilds at React's render rate is both wasted work and a place for a
// charting library to accumulate what it failed to release — worst with the
// tens of series a heavy-ion environment produces.
function seriesKey(series: PlotSeries[]): string {
  let h = 0x811c9dc5;
  let n = 0;
  const mix = (v: number) => {
    h = Math.imul(h ^ v, 16777619) >>> 0;
  };
  for (const s of series) {
    for (let i = 0; i < s.label.length; i++) mix(s.label.charCodeAt(i));
    for (let i = 0; i < s.color.length; i++) mix(s.color.charCodeAt(i));
    mix(s.width ?? 2);
    for (const [x, y] of s.points) {
      // Scaled before truncation to int32 so values that differ only below the
      // decimal point still separate; a collision costs a skipped redraw of
      // data that already looks identical, never a wrong plot.
      mix(x * 1e6);
      mix(y * 1e6);
      n++;
    }
  }
  return `${series.length}:${n}:${h}`;
}

// Compact scientific notation for axis ticks and cursor values (e.g. 1e6, 1.2e-3),
// since spectra energies and fluences span many decades.
function sci(v: number | null | undefined): string {
  if (v == null || !isFinite(v)) return "";
  if (v === 0) return "0";
  return v
    .toExponential(1)
    .replace(/\.0e/, "e")
    .replace("e+", "e");
}

// Log–log flux-vs-energy plot for source environment spectra (logX defaults on).
// For ordinal x (e.g. energy-group index) pass logX={false} to use a linear x axis.
export function SpectrumPlot({
  series,
  width = 300,
  height = 200,
  xLabel = "Energy (MeV)",
  yLabel = "flux",
  logX = true,
  markerX,
  markerLabel,
}: Props) {
  const ref = useRef<HTMLDivElement>(null);
  const plotRef = useRef<uPlot | null>(null);

  // Keyed on the content fingerprint, not on `series`: every parent render
  // hands this component a freshly-built array, and anything derived from that
  // identity (the aligned data, and with it the build effect below) would
  // recompute and tear the plot down each time.
  const key = seriesKey(series);
  // eslint-disable-next-line react-hooks/exhaustive-deps
  const nonEmpty = useMemo(() => series.filter((s) => s.points.length > 0), [key]);

  const data = useMemo<uPlot.AlignedData>(() => {
    const xs = Array.from(new Set(nonEmpty.flatMap((s) => s.points.map((p) => p[0])))).sort(
      (a, b) => a - b,
    );
    const xi = new Map(xs.map((x, i) => [x, i]));
    const ys = nonEmpty.map((s) => {
      const arr: (number | null)[] = new Array(xs.length).fill(null);
      for (const [x, y] of s.points) arr[xi.get(x)!] = y > 0 ? y : null;
      return arr;
    });
    return [xs, ...ys] as unknown as uPlot.AlignedData;
  }, [nonEmpty]);

  useEffect(() => {
    // Any early return below leaves no plot, so drop the previous one first —
    // otherwise a stale plot of the old data survives on screen.
    plotRef.current?.destroy();
    plotRef.current = null;
    if (!ref.current || nonEmpty.length === 0) return;
    // Need ≥2 distinct x values for a log axis, else uPlot's tick generation overflows.
    const xCount = (data[0] as number[])?.length ?? 0;
    if (xCount < 2) return;
    // Bound the log-y range: a degenerate (min==max) or unbounded span makes uPlot's
    // tick generation overflow ("Invalid array length"). Clamp to ≤9 decades.
    const ally = nonEmpty
      .flatMap((s) => s.points.map((p) => p[1]))
      .filter((v) => v > 0 && Number.isFinite(v));
    const ymax = Math.max(...ally);
    const ymin = Math.min(...ally);
    if (!(ymax > 0) || !(ymax > ymin)) return; // degenerate → skip plot
    const ylo = Math.max(ymin, ymax * 1e-9);
    // Same guard on x. uPlot's log-axis split generation walks one step per
    // decade from the scale minimum, so an x range spanning an absurd number of
    // decades (a stray near-zero LET against a TeV-scale energy) turns into an
    // unbounded loop rather than an axis.
    const allx = (data[0] as number[]).filter((v) => v > 0 && Number.isFinite(v));
    const xmax = Math.max(...allx);
    const xlo = logX ? Math.max(Math.min(...allx), xmax * 1e-12) : Math.min(...allx);
    const opts: uPlot.Options = {
      width,
      height,
      // x is numeric (log for energy, linear for group index) — never a timestamp.
      scales: {
        x: { distr: logX ? 3 : 1, time: false, range: () => [xlo, xmax] },
        y: { distr: 3, range: () => [ylo, ymax] },
      },
      axes: [
        {
          label: xLabel,
          stroke: "#9aa7b4",
          grid: { stroke: "#26313d" },
          ticks: { stroke: "#26313d" },
          values: (_u, splits) => splits.map(sci),
        },
        {
          label: yLabel,
          stroke: "#9aa7b4",
          grid: { stroke: "#26313d" },
          ticks: { stroke: "#26313d" },
          size: 60,
          values: (_u, splits) => splits.map(sci),
        },
      ],
      series: [
        { label: "E (MeV)", value: (_u, v) => sci(v) },
        ...nonEmpty.map((s) => ({
          label: s.label,
          stroke: s.color,
          width: s.width ?? 2,
          value: (_u: uPlot, v: number | null) => sci(v),
        })),
      ],
      legend: { show: true },
      hooks:
        markerX != null && markerX > 0
          ? {
              draw: [
                (u) => {
                  const x = u.valToPos(markerX, "x", true);
                  if (!Number.isFinite(x)) return;
                  const { ctx } = u;
                  ctx.save();
                  ctx.strokeStyle = "#9aa7b4";
                  ctx.setLineDash([4, 4]);
                  ctx.lineWidth = 1;
                  ctx.beginPath();
                  ctx.moveTo(x, u.bbox.top);
                  ctx.lineTo(x, u.bbox.top + u.bbox.height);
                  ctx.stroke();
                  if (markerLabel) {
                    ctx.setLineDash([]);
                    ctx.fillStyle = "#9aa7b4";
                    ctx.font = "10px sans-serif";
                    ctx.textAlign = "left";
                    ctx.fillText(markerLabel, x + 4, u.bbox.top + 11);
                  }
                  ctx.restore();
                },
              ],
            }
          : undefined,
    };
    try {
      plotRef.current = new uPlot(opts, data, ref.current);
    } catch {
      // Degenerate ranges can make uPlot's axis-tick generation throw; skip the plot.
      plotRef.current = null;
    }
    return () => plotRef.current?.destroy();
  }, [data, width, height, nonEmpty, xLabel, yLabel, logX, markerX, markerLabel]);

  if (nonEmpty.length === 0) {
    return <div className="spectrumplot empty">Load a spectrum to plot it.</div>;
  }
  return <div ref={ref} className="spectrumplot" />;
}
