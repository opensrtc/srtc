// Heavy-ion environment spectrum transforms for the viewer.
//
// The physics — silicon stopping power, and therefore LET per (species, energy)
// — stays server-side: `srtc hi-environment --with-let` attaches `let_si_kev_um`
// to every point, and nothing here recomputes it. What lives here is the
// *presentation* of those points: axis/unit conversions, and the binning of a
// differential energy spectrum into a LET spectrum.
//
// The LET grid deliberately mirrors `LetGrid::default()` in
// `src/raytrace/let_spectrum.rs` (1e-2 … 1e5 keV/µm, 24 bins/decade, clamping
// rather than dropping out-of-range values) so an environment's LET spectrum
// shown here and a transported one written by `hi-depth-sweep` land on the same
// bins and can be overlaid.

import type { HiSpecies } from "./api";

/** LET grid, matching `LET_MIN_KEV_UM` / `LET_MAX_KEV_UM` / `LET_BINS_PER_DECADE`. */
export const LET_MIN_KEV_UM = 1e-2;
export const LET_MAX_KEV_UM = 1e5;
export const LET_BINS_PER_DECADE = 24;

/**
 * keV/µm per MeV·cm²/mg in silicon.
 *
 * LET is *displayed* in MeV·cm²/mg — the unit SEE work is quoted in, because a
 * device cross-section curve σ(LET) is published against it. It is mass stopping
 * power, so no density enters the quantity itself; the density only appears here,
 * inverting the keV/µm form the server computes and the CSVs carry.
 *
 * Owned in Rust by `let_spectrum::kev_um_per_mev_cm2_mg` (ρ_Si = 2.33 g/cm³ from
 * `data/compendium/materials.csv`), and pinned there by
 * `mev_cm2_mg_factor_matches_the_compendium_silicon_density` — so a density edit
 * fails a Rust test naming this constant rather than silently skewing every LET
 * axis in the GUI.
 */
export const LET_KEV_UM_PER_MEV_CM2_MG = 233.0;

/** keV/µm → MeV·cm²/mg. */
export function letToMevCm2Mg(kevUm: number): number {
  return kevUm / LET_KEV_UM_PER_MEV_CM2_MG;
}

/** The LET unit as it appears on axes and in table headers. */
export const LET_UNIT = "MeV·cm²/mg";

/** Seconds per day — SRTC's native flux convention is per day. */
export const SECONDS_PER_DAY = 86400;

/** Which quantity the x axis carries. */
export type HiXAxis = "mev_per_nuc" | "mev_total" | "let";
/** Differential in x, or integral above x. */
export type HiForm = "differential" | "integral";
/** Flux time base for the y axis. */
export type HiTimeUnit = "second" | "day";

export interface HiViewOptions {
  xAxis: HiXAxis;
  form: HiForm;
  timeUnit: HiTimeUnit;
  /** Tracking cut [MeV/nucleon]; points below it are excluded. */
  minMevPerNucleon: number;
}

export interface HiCurve {
  label: string;
  color: string;
  points: [number, number][];
}

/** Geometric bin edges [keV/µm], `n + 1` of them. */
export function letEdges(): number[] {
  const decades = Math.log10(LET_MAX_KEV_UM / LET_MIN_KEV_UM);
  const n = Math.max(1, Math.round(decades * LET_BINS_PER_DECADE));
  const lo = Math.log(LET_MIN_KEV_UM);
  const hi = Math.log(LET_MAX_KEV_UM);
  return Array.from({ length: n + 1 }, (_, i) => Math.exp(lo + ((hi - lo) * i) / n));
}

/**
 * Bin holding `let_kev_um`, clamping into the end bins rather than dropping —
 * the same choice `LetGrid::bin_of` makes, and for the same reason: silently
 * losing the highest-LET ions would bias exactly the quantity a LET spectrum
 * exists to report.
 */
export function letBinOf(edges: number[], letKevUm: number): number | null {
  if (!(letKevUm > 0)) return null;
  const n = edges.length - 1;
  if (letKevUm <= edges[0]) return 0;
  if (letKevUm >= edges[n]) return n - 1;
  const t = Math.log(letKevUm / edges[0]) / Math.log(edges[n] / edges[0]);
  return Math.min(n - 1, Math.floor(t * n));
}

/**
 * Per-point energy bin widths [MeV], from a spectrum tabulated at points rather
 * than on bins. Interior edges are the geometric mean of neighbouring energies
 * (the grids are log-spaced); the two end points get the half-width they would
 * have had if the grid continued at the same ratio.
 *
 * This is what turns dN/dE [/MeV] into a per-point fluence, which is the form
 * the LET histogram accumulates — the same quantity `hi_depth.rs` bins straight
 * out of its group structure.
 */
export function energyWidths(energies: number[]): number[] {
  const n = energies.length;
  if (n === 0) return [];
  if (n === 1) return [energies[0]];
  const edges: number[] = new Array(n + 1);
  for (let i = 1; i < n; i++) edges[i] = Math.sqrt(energies[i - 1] * energies[i]);
  edges[0] = (energies[0] * energies[0]) / edges[1];
  edges[n] = (energies[n - 1] * energies[n - 1]) / edges[n - 1];
  return energies.map((_, i) => Math.max(0, edges[i + 1] - edges[i]));
}

interface Prepared {
  /** Total MeV per ion, ascending. */
  energy: number[];
  /** dN/dE_total [/cm²/day/MeV]. */
  value: number[];
  /** Silicon LET [keV/µm], or null where the server could not evaluate it. */
  let_: (number | null)[];
}

/** Sort by energy and apply the per-nucleon tracking cut. */
function prepare(s: HiSpecies, minMevPerNucleon: number): Prepared {
  const a = Math.max(1, s.a);
  const kept = s.points
    .filter((p) => p.energy_mev > 0 && p.value > 0 && p.energy_mev / a >= minMevPerNucleon)
    .sort((x, y) => x.energy_mev - y.energy_mev);
  return {
    energy: kept.map((p) => p.energy_mev),
    value: kept.map((p) => p.value),
    let_: kept.map((p) => (p.let_si_kev_um && p.let_si_kev_um > 0 ? p.let_si_kev_um : null)),
  };
}

/**
 * Flux vs energy for one species, in the requested axis and time base.
 *
 * The per-nucleon axis is a change of variable, not just a relabelled tick: with
 * x = E/A the density has to be multiplied by A so that ∫ dN/dx dx is unchanged.
 * Getting that wrong understates Fe-56 by 56×, which is the whole point of the
 * plot.
 */
export function energyCurve(s: HiSpecies, opts: HiViewOptions): [number, number][] {
  const a = Math.max(1, s.a);
  const { energy, value } = prepare(s, opts.minMevPerNucleon);
  const perNuc = opts.xAxis === "mev_per_nuc";
  const tScale = opts.timeUnit === "second" ? 1 / SECONDS_PER_DAY : 1;
  const xs = perNuc ? energy.map((e) => e / a) : energy;
  const density = perNuc ? value.map((v) => v * a) : value;

  if (opts.form === "differential") {
    return xs
      .map((x, i) => [x, density[i] * tScale] as [number, number])
      .filter(([, y]) => y > 0 && Number.isFinite(y));
  }
  // Integral above x: trapezoidal from the top, in whatever x the axis carries.
  const n = xs.length;
  const out: [number, number][] = new Array(n);
  let acc = 0;
  for (let i = n - 1; i >= 0; i--) {
    if (i < n - 1) acc += 0.5 * (density[i] + density[i + 1]) * (xs[i + 1] - xs[i]);
    out[i] = [xs[i], acc * tScale];
  }
  return out.filter(([, y]) => y > 0 && Number.isFinite(y));
}

/** A LET histogram [particles/cm²/day per bin] over `letEdges()`. */
export function letHistogram(s: HiSpecies, minMevPerNucleon: number, edges: number[]): number[] {
  const hist = new Array<number>(edges.length - 1).fill(0);
  const { energy, value, let_ } = prepare(s, minMevPerNucleon);
  const widths = energyWidths(energy);
  for (let i = 0; i < energy.length; i++) {
    const l = let_[i];
    if (l == null) continue;
    const bin = letBinOf(edges, l);
    if (bin == null) continue;
    // Per-point fluence = dN/dE × dE, the bin-integrated form the histogram and
    // its integral-above both consume.
    hist[bin] += value[i] * widths[i];
  }
  return hist;
}

/**
 * Turn a LET histogram into plottable points, with x in MeV·cm²/mg.
 *
 * - `differential`: dN/dLET [/cm²/time/(MeV·cm²/mg)] at the geometric bin centre.
 * - `integral`: Σ over bins at or above each bin's LOWER edge — the form SEE
 *   rate calculations consume, and what `LetGrid::integral_above` writes.
 *
 * The bins stay in keV/µm (they mirror the Rust `LetGrid`); only the reported x
 * is converted. The differential density is scaled by the same factor in the
 * opposite direction — a narrower x unit means a larger density — so the area
 * under the curve, which is the flux, is unchanged.
 */
export function letCurve(
  hist: number[],
  edges: number[],
  opts: Pick<HiViewOptions, "form" | "timeUnit">,
): [number, number][] {
  const tScale = opts.timeUnit === "second" ? 1 / SECONDS_PER_DAY : 1;
  if (opts.form === "differential") {
    return hist
      .map((h, b) => {
        const mid = Math.sqrt(edges[b] * edges[b + 1]);
        const widthKevUm = edges[b + 1] - edges[b];
        // h / (width in MeV·cm²/mg) === (h / width_keV_µm) × the factor.
        const density = (h / widthKevUm) * LET_KEV_UM_PER_MEV_CM2_MG;
        return [letToMevCm2Mg(mid), density * tScale] as [number, number];
      })
      .filter(([, y]) => y > 0 && Number.isFinite(y));
  }
  const out: [number, number][] = [];
  let acc = 0;
  for (let b = hist.length - 1; b >= 0; b--) {
    acc += hist[b];
    if (acc > 0) out.push([letToMevCm2Mg(edges[b]), acc * tScale]);
  }
  return out.reverse();
}

/** Axis label for the x quantity. */
export function xAxisLabel(x: HiXAxis): string {
  switch (x) {
    case "mev_per_nuc":
      return "Energy [MeV/u]";
    case "mev_total":
      return "Energy [MeV] (total per ion)";
    case "let":
      return `LET in Si [${LET_UNIT}]`;
  }
}

/** Unit shown after the y quantity, e.g. `/cm²/s/(MeV/u)`. */
export function yAxisLabel(opts: HiViewOptions): string {
  const t = opts.timeUnit === "second" ? "s" : "day";
  const xUnit =
    opts.xAxis === "mev_per_nuc" ? "(MeV/u)" : opts.xAxis === "let" ? `(${LET_UNIT})` : "MeV";
  const sym = opts.xAxis === "let" ? "LET" : "E";
  return opts.form === "differential"
    ? `dN/d${sym} [/cm²/${t}/${xUnit}]`
    : `flux(>${sym}) [/cm²/${t}]`;
}

/**
 * Distinct colors by Z group. A GCR environment has ~28 species, far more than
 * any categorical palette resolves, so color carries the *group* (H/He, light,
 * CNO, mid, Fe-peak) and the legend carries identity.
 */
export function colorForZ(z: number): string {
  if (z <= 1) return "#3987e5"; // blue — H
  if (z <= 2) return "#199e70"; // aqua — He
  if (z <= 5) return "#9085e9"; // violet — Li/Be/B
  if (z <= 8) return "#c98500"; // yellow — CNO
  if (z <= 14) return "#d95926"; // orange — mid
  if (z <= 20) return "#d55181"; // magenta — heavier mid
  return "#e66767"; // red — Fe peak
}

/** The summed-over-species curve, drawn thicker than the species it breaks down. */
export const TOTAL_COLOR = "#e8eef4";
