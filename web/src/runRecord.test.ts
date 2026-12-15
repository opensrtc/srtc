import { describe, expect, it } from "vitest";
import { toPlotSeries, toRawSpectrum } from "./RaytraceTab";
import { csvSeries, parseCsv } from "./ResultsViews";
import { basisFromRecord, buildRunRecord, parseRunRecord, sourceLines, type RunContext } from "./runRecord";
import { describeRunBasis } from "./runBasis";
import { differential, integral } from "./spectra";
import {
  curveDoseUnit,
  defaultSpectrumMeta,
  missionScaleForRate,
  type NormalizedSpectrumSource,
} from "./spectrumUnits";

const pts = [
  { energy_mev: 0.1, value: 10 },
  { energy_mev: 100, value: 1 },
];
const src = (id: number, over: Partial<NormalizedSpectrumSource["meta"]>): NormalizedSpectrumSource => ({
  id,
  meta: { ...defaultSpectrumMeta(), rawPoints: pts, ...over },
  points: pts,
});
const sevenYears = { value: 7, unit: "years" as const };
const ctx: RunContext = {
  sources: {
    proton: [
      src(1, { quantity: "flux", timeUnit: "seconds", sourceFileName: "ap9.csv" }),
      src(2, { quantity: "fluence", sourceFileName: "flare.csv" }),
    ],
    electron: [src(3, { quantity: "flux", timeUnit: "days", sourceFileName: "ae9.csv" })],
  },
  missionName: "GEO 15 yr",
  duration: sevenYears,
};

describe("run record", () => {
  it("lists only the sources the run used, and says what the engine's figures are", () => {
    const one = buildRunRecord("adjoint_point", ctx, { species: ["proton"], sourceIds: [1] });
    expect(one.sources.map((s) => s.file)).toEqual(["ap9.csv"]);
    expect(one.engineBasis).toBe("per_day");

    expect(buildRunRecord("raytrace", ctx, { species: ["proton"] }).engineBasis).toBe("mixed");
    expect(buildRunRecord("raytrace", ctx, { species: ["proton"], sourceIds: [2] }).engineBasis).toBe("total");
    expect(buildRunRecord("forward_3d", ctx, { perSource: true, species: ["proton"] })).toMatchObject({
      engineBasis: "per_source",
      sources: [],
    });
  });

  it("counts heavy ions as a per-day flux: a fluence run with ions is a mix", () => {
    const ions = { file: "gcr.dat", nSpecies: 6, minEnergyMevPerNucleon: 10 };
    const r = buildRunRecord("raytrace", ctx, { species: ["proton"], sourceIds: [2], heavyIon: ions });
    expect(r.engineBasis).toBe("mixed");
    const b = describeRunBasis({
      sources: { proton: [ctx.sources.proton![1]] },
      heavyIon: ions,
      missionName: null,
      duration: sevenYears,
    });
    expect(b.isRate).toBe(false);
    expect(b.rows.find((x) => x.label === "dose is")?.value).toMatch(/ONE DAY of each flux.*heavy ions/);
  });

  it("prints every source with how it was read", () => {
    const r = buildRunRecord("dose_depth", ctx, { species: ["proton", "electron"], curve: "mission_1d.csv" });
    const text = sourceLines(r).join("\n");
    expect(text).toContain("mission profile: GEO 15 yr");
    expect(text).toContain("proton: ap9.csv · flux per s, differential, × 8.640e+4 → per day");
    expect(text).toContain("proton: flare.csv · fluence, differential, used as loaded");
    expect(text).toContain("electron: ae9.csv · flux per day");
    expect(text).toContain("dose-depth curve: mission_1d.csv");
    expect(text).toMatch(/TOTAL: a fluence plus ONE DAY/);
  });

  it("round-trips through JSON and gives the basis under the CURRENT duration", () => {
    const r = buildRunRecord("raytrace", ctx, { species: ["electron"] });
    const back = parseRunRecord(JSON.parse(JSON.stringify(r)));
    expect(back).not.toBeNull();
    const b = basisFromRecord(back!, { value: 1, unit: "years" });
    expect(b?.scale).toMatchObject({ applied: true, doseUnit: "rad over 1 year" });
    expect(b?.scale.factor).toBeCloseTo(365.25, 9);
    expect(parseRunRecord({ version: 2 })).toBeNull();
    expect(parseRunRecord(undefined)).toBeNull();
    expect(basisFromRecord(buildRunRecord("forward_3d", ctx, { perSource: true }), sevenYears)).toBeNull();
  });
});

describe("raytrace spectra are per bin", () => {
  // One bin 1–3 MeV holding 10 particles/cm²: dN/dE is 5 per MeV, not 10.
  const spectra = [{ particle: "proton", bin_low_MeV: [1, 3], bin_high_MeV: [3, 9], fluence: [10, 12] }];
  it("divides the bin width out for a dN/dE plot", () => {
    const p = toPlotSeries(spectra)[0].points;
    expect(p[0][1]).toBeCloseTo(5, 12);
    expect(p[1][1]).toBeCloseTo(2, 12);
  });
  it("hands the viewer grouped bins, so the integral is the sum of the bins", () => {
    const raw = toRawSpectrum(spectra)[0];
    expect(raw.grouped).toBe(true);
    expect(differential(raw)[0][1]).toBeCloseTo(5, 12);
    expect(integral(raw)[0][1]).toBeCloseTo(22, 12);
  });
});

describe("curveDoseUnit", () => {
  const on = missionScaleForRate(true, sevenYears);
  const off = missionScaleForRate(false, sevenYears);
  it("keeps the curve file's own unit", () => {
    expect(curveDoseUnit("dose (rad/day)", on)).toBe("rad over 7 years");
    expect(curveDoseUnit("dose (rad)", off)).toBe("rad");
    expect(curveDoseUnit("dose (Gy)", off)).toBe("Gy");
    expect(curveDoseUnit("dose (rad/day)", missionScaleForRate(true, { value: 0, unit: "years" }))).toBe("rad/day");
    expect(curveDoseUnit("dose", off)).toMatch(/not stated/);
  });
});

describe("run-history CSV views", () => {
  it("parses a headed file, keeping comment lines apart", () => {
    const csv = parseCsv("# per day\nenergy_MeV,flux\n1,10\n2,5\n");
    expect(csv.comments).toEqual(["# per day"]);
    expect(csv.header).toEqual(["energy_MeV", "flux"]);
    expect(csvSeries(csv).series[0]).toMatchObject({ label: "flux", points: [[1, 10], [2, 5]] });
  });
  it("splits on a text column and plots a low/high pair at the bin middle", () => {
    const csv = parseCsv("particle,bin_low_MeV,bin_high_MeV,fluence\nproton,1,4,3\nproton,4,16,2\nelectron,1,4,7\nelectron,4,16,6\n");
    const { series, xLabel } = csvSeries(csv);
    expect(series.map((s) => s.label)).toEqual(["proton · fluence", "electron · fluence"]);
    expect(series[0].points[0]).toEqual([2, 3]);
    expect(xLabel).toContain("bin middle");
  });
  it("numbers the columns of a file with no header", () => {
    expect(parseCsv("1,2\n3,4\n")).toMatchObject({ header: ["column 1", "column 2"], rows: [["1", "2"], ["3", "4"]] });
  });
});
