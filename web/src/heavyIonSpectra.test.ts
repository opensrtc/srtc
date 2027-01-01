import { describe, expect, it } from "vitest";
import type { HiSpecies } from "./api";
import {
  energyCurve,
  LET_KEV_UM_PER_MEV_CM2_MG,
  energyWidths,
  letBinOf,
  letCurve,
  letEdges,
  letHistogram,
  SECONDS_PER_DAY,
} from "./heavyIonSpectra";

// A log-spaced spectrum, the shape every BON2020/CREME96 file arrives in.
function species(over: Partial<HiSpecies> = {}): HiSpecies {
  const a = over.a ?? 56;
  const perNuc = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000];
  return {
    name: "Fe56",
    z: 26,
    a,
    particle: "Fe56",
    integral: 0,
    points: perNuc.map((e) => ({
      energy_mev: e * a,
      value: 1e-3 / e, // arbitrary falling spectrum
      // Roughly Bethe-like: LET falls with energy. Exact values don't matter,
      // only that the map is a function of energy, as the server's is.
      let_si_kev_um: 1e4 / e,
    })),
    ...over,
  };
}

describe("energyWidths", () => {
  it("tiles the axis with no gaps or overlaps", () => {
    const e = [1, 2, 4, 8, 16];
    const w = energyWidths(e);
    expect(w).toHaveLength(e.length);
    // Interior edges are geometric means, so the widths must sum to the span
    // between the two extrapolated outer edges.
    const total = w.reduce((a, b) => a + b, 0);
    const lo = (1 * 1) / Math.sqrt(1 * 2);
    const hi = (16 * 16) / Math.sqrt(8 * 16);
    expect(total).toBeCloseTo(hi - lo, 10);
    expect(w.every((x) => x > 0)).toBe(true);
  });

  it("handles degenerate inputs", () => {
    expect(energyWidths([])).toEqual([]);
    expect(energyWidths([3])).toEqual([3]);
  });
});

describe("energyCurve", () => {
  const s = species();
  const base = { form: "differential", timeUnit: "day", minMevPerNucleon: 0 } as const;

  it("scales the density by A on the per-nucleon axis", () => {
    const total = energyCurve(s, { ...base, xAxis: "mev_total" });
    const perNuc = energyCurve(s, { ...base, xAxis: "mev_per_nuc" });
    expect(perNuc).toHaveLength(total.length);
    for (let i = 0; i < total.length; i++) {
      // x = E/A, and dN/d(E/A) = A · dN/dE, or the integral would move by 56×.
      expect(perNuc[i][0]).toBeCloseTo(total[i][0] / s.a, 12);
      expect(perNuc[i][1] / total[i][1]).toBeCloseTo(s.a, 9);
    }
  });

  it("gives the same integral flux on either energy axis", () => {
    const total = energyCurve(s, { ...base, form: "integral", xAxis: "mev_total" });
    const perNuc = energyCurve(s, { ...base, form: "integral", xAxis: "mev_per_nuc" });
    expect(perNuc[0][1]).toBeCloseTo(total[0][1], 9);
  });

  it("converts per-day to per-second", () => {
    const day = energyCurve(s, { ...base, xAxis: "mev_per_nuc" });
    const sec = energyCurve(s, { ...base, xAxis: "mev_per_nuc", timeUnit: "second" });
    expect(sec[0][1]).toBeCloseTo(day[0][1] / SECONDS_PER_DAY, 20);
  });

  it("applies the cut in MeV/nucleon, not total MeV", () => {
    // 20 MeV/u is 1120 MeV total for Fe-56; a cut read as total MeV would keep
    // far more of the spectrum than this.
    const cut = energyCurve(s, { ...base, xAxis: "mev_per_nuc", minMevPerNucleon: 20 });
    expect(cut.every(([x]) => x >= 20)).toBe(true);
    expect(cut).toHaveLength(6); // 20, 50, 100, 200, 500, 1000 MeV/u
  });
});

describe("letBinOf", () => {
  const edges = letEdges();

  it("spans the Rust grid: 1e-2 … 1e5 keV/µm at 24 bins/decade", () => {
    expect(edges).toHaveLength(7 * 24 + 1);
    expect(edges[0]).toBeCloseTo(1e-2, 12);
    expect(edges[edges.length - 1]).toBeCloseTo(1e5, 6);
  });

  it("clamps rather than drops out-of-range LET", () => {
    // Losing the highest-LET ions would bias exactly what the spectrum is for.
    expect(letBinOf(edges, 1e-9)).toBe(0);
    expect(letBinOf(edges, 1e9)).toBe(edges.length - 2);
    expect(letBinOf(edges, 0)).toBeNull();
    expect(letBinOf(edges, -1)).toBeNull();
  });

  it("puts a value inside the bin it names", () => {
    const b = letBinOf(edges, 300)!;
    expect(edges[b]).toBeLessThanOrEqual(300);
    expect(edges[b + 1]).toBeGreaterThan(300);
  });
});

describe("letHistogram / letCurve", () => {
  const edges = letEdges();
  const s = species();

  it("conserves flux: the histogram sums to the fluence it was built from", () => {
    const hist = letHistogram(s, 0, edges);
    const widths = energyWidths(s.points.map((p) => p.energy_mev));
    const expected = s.points.reduce((acc, p, i) => acc + p.value * widths[i], 0);
    expect(hist.reduce((a, b) => a + b, 0)).toBeCloseTo(expected, 12);
  });

  it("drops everything below the cut", () => {
    expect(letHistogram(s, 1e6, edges).reduce((a, b) => a + b, 0)).toBe(0);
  });

  it("raising the cut removes the high-LET end, not the low", () => {
    // The point of making the cut interactive: slow ions carry the top of the
    // LET spectrum, so the cut truncates the curve from the right.
    const loCut = letCurve(letHistogram(s, 0, edges), edges, {
      form: "integral",
      timeUnit: "day",
    });
    const hiCut = letCurve(letHistogram(s, 20, edges), edges, {
      form: "integral",
      timeUnit: "day",
    });
    const maxLet = (c: [number, number][]) => c[c.length - 1][0];
    expect(maxLet(hiCut)).toBeLessThan(maxLet(loCut));
  });

  it("integral-above is monotone and tops out at the total fluence", () => {
    const hist = letHistogram(s, 0, edges);
    const curve = letCurve(hist, edges, { form: "integral", timeUnit: "day" });
    for (let i = 1; i < curve.length; i++) {
      expect(curve[i][1]).toBeLessThanOrEqual(curve[i - 1][1]);
    }
    expect(curve[0][1]).toBeCloseTo(
      hist.reduce((a, b) => a + b, 0),
      12,
    );
  });

  it("differential form is the per-bin fluence divided by the bin width", () => {
    const hist = letHistogram(s, 0, edges);
    const diff = letCurve(hist, edges, { form: "differential", timeUnit: "day" });
    const b = hist.findIndex((h) => h > 0);
    // x is reported in MeV·cm²/mg; the bins themselves stay in keV/µm.
    const mid = Math.sqrt(edges[b] * edges[b + 1]) / LET_KEV_UM_PER_MEV_CM2_MG;
    const row = diff.find(([x]) => Math.abs(x / mid - 1) < 1e-9)!;
    const widthMevCm2Mg = (edges[b + 1] - edges[b]) / LET_KEV_UM_PER_MEV_CM2_MG;
    expect(row[1]).toBeCloseTo(hist[b] / widthMevCm2Mg, 9);
  });

  /// Changing the x unit must not change the flux the curve represents.
  it("conserves flux across the keV/µm → MeV·cm²/mg change of unit", () => {
    const hist = letHistogram(s, 0, edges);
    const diff = letCurve(hist, edges, { form: "differential", timeUnit: "day" });
    // ∫ dN/dLET dLET over the bins, in the reported unit.
    const area = diff.reduce((acc, [x, y], i) => {
      const b = edges.findIndex(
        (_, j) =>
          j < edges.length - 1 &&
          Math.abs(Math.sqrt(edges[j] * edges[j + 1]) / LET_KEV_UM_PER_MEV_CM2_MG / x - 1) < 1e-9,
      );
      const w = (edges[b + 1] - edges[b]) / LET_KEV_UM_PER_MEV_CM2_MG;
      return acc + y * w + i * 0;
    }, 0);
    expect(area).toBeCloseTo(
      hist.reduce((a, b) => a + b, 0),
      9,
    );
  });

  it("reports the integral curve in MeV·cm²/mg", () => {
    const hist = letHistogram(s, 0, edges);
    const curve = letCurve(hist, edges, { form: "integral", timeUnit: "day" });
    // Silicon at 2.33 g/cm³: 1 MeV·cm²/mg = 233 keV/µm.
    expect(LET_KEV_UM_PER_MEV_CM2_MG).toBe(233);
    // The lowest reported LET is the grid floor, 1e-2 keV/µm, in the display unit.
    expect(curve[0][0]).toBeCloseTo(edges[0] / LET_KEV_UM_PER_MEV_CM2_MG, 12);
    // A GCR Fe ion tops out in the tens of MeV·cm²/mg, never the thousands that
    // a keV/µm number would read as.
    expect(curve[curve.length - 1][0]).toBeLessThan(500);
  });

  it("ignores points the server could not give a LET for", () => {
    // Photons and neutrons in a transmitted OLTARIS file arrive with no LET.
    const neutral = species({ name: "neutron", z: 0, a: 1 });
    neutral.points = neutral.points.map((p) => ({ ...p, let_si_kev_um: undefined }));
    expect(letHistogram(neutral, 0, edges).reduce((a, b) => a + b, 0)).toBe(0);
  });
});
