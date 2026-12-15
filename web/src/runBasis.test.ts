import { describe, expect, it } from "vitest";
import { describeRunBasis } from "./runBasis";
import { defaultSpectrumMeta, type NormalizedSpectrumSource } from "./spectrumUnits";

const pts = [
  { energy_mev: 0.1, value: 10 },
  { energy_mev: 100, value: 1 },
];
const src = (over: Partial<NormalizedSpectrumSource["meta"]>): NormalizedSpectrumSource => ({
  id: 1,
  meta: { ...defaultSpectrumMeta(), rawPoints: pts, ...over },
  points: pts,
});
const fiveYears = { value: 5, unit: "years" as const };
const row = (b: ReturnType<typeof describeRunBasis>, label: string) =>
  b.rows.find((r) => r.label === label)?.value ?? "";

describe("describeRunBasis", () => {
  it("says a fluence dose is a total with no mission multiplier", () => {
    const b = describeRunBasis({
      sources: { proton: [src({ sourceFileName: "ap9.dat" })] },
      missionName: null,
      duration: fiveYears,
    });
    expect(b.unit).toBe("rad");
    expect(b.isRate).toBe(false);
    expect(row(b, "mission profile")).toMatch(/none loaded/);
    expect(row(b, "environment")).toBe(
      "proton: ap9.dat · fluence, differential, used as loaded (no time scaling) · 2 points, 0.1–100 MeV",
    );
    expect(row(b, "dose is")).toMatch(/TOTAL.*not per day/);
    expect(row(b, "mission time multiplier")).toMatch(/^none applied/);
    expect(b.figures(1)).toEqual([]);
    expect(b.scale).toMatchObject({ factor: 1, applied: false, doseUnit: "rad" });
  });

  it("states a flux dose over the mission and says what the multiplier is", () => {
    const b = describeRunBasis({
      sources: {
        electron: [src({ quantity: "flux", timeUnit: "seconds", sourceFileName: "ae9.csv" })],
      },
      missionName: "GEO 15 yr",
      duration: fiveYears,
    });
    expect(b.unit).toBe("rad/day");
    expect(row(b, "mission profile")).toBe("GEO 15 yr");
    expect(row(b, "environment")).toContain("flux per s, differential, × 8.640e+4 → per day");
    expect(b.isRate).toBe(true);
    expect(row(b, "mission duration")).toBe("5 years (1826.25 days)");
    expect(row(b, "dose is")).toMatch(/^the MISSION TOTAL, in rad/);
    expect(row(b, "mission time multiplier")).toMatch(/^× 1826.25 days, applied to every dose/);
    expect(b.scale.factor).toBeCloseTo(1826.25, 9);
    expect(b.scale.doseUnit).toBe("rad over 5 years");
    expect(b.figures(86.4).map((f) => f.unit)).toEqual(["rad/day", "rad/s"]);
  });

  it("keeps a flux dose a rate when the mission has no duration", () => {
    const b = describeRunBasis({
      sources: { electron: [src({ quantity: "flux" })] },
      missionName: null,
      duration: { value: 0, unit: "years" },
    });
    expect(row(b, "dose is")).toMatch(/^a RATE, in rad\/day/);
    expect(row(b, "mission time multiplier")).toMatch(/^none/);
    expect(b.scale).toMatchObject({ factor: 1, doseUnit: "rad/day", perTime: "/day" });
  });

  it("lists every source and calls a flux + fluence mix what it is", () => {
    const b = describeRunBasis({
      sources: {
        proton: [src({ sourceFileName: "a" }), src({ quantity: "flux", sourceFileName: "b" })],
        electron: [{ ...src({}), points: [] }],
      },
      heavyIon: { file: "gcr.dat", nSpecies: 28, minEnergyMevPerNucleon: 10 },
      missionName: null,
      duration: fiveYears,
    });
    expect(b.rows.filter((r) => r.value.startsWith("proton:"))).toHaveLength(2);
    expect(b.rows.some((r) => r.value.startsWith("electron:"))).toBe(false);
    expect(b.rows.some((r) => r.value.startsWith("heavy ions: gcr.dat · 28 species"))).toBe(true);
    expect(row(b, "dose is")).toMatch(/ONE DAY of each flux/);
    // Exported lines carry a label on every line.
    expect(b.lines.every((l) => /^[a-z ]+: /.test(l))).toBe(true);
  });
});
