import { describe, expect, it } from "vitest";
import {
  curveIsRate,
  doseFigures,
  missionScale,
  missionScaleForRate,
  rateUnitLabel,
  type SpectrumSourceMeta,
} from "./spectrumUnits";

type Basis = Pick<SpectrumSourceMeta, "quantity" | "timeUnit" | "timeMultiplier">;
const flux = (timeUnit: Basis["timeUnit"], timeMultiplier = 1): Basis => ({
  quantity: "flux",
  timeUnit,
  timeMultiplier,
});
const fluence: Basis = { quantity: "fluence", timeUnit: "days", timeMultiplier: 1 };
const fiveYears = { value: 5, unit: "years" as const };

describe("doseFigures", () => {
  it("states the rates behind a mission dose: per day, then in the source's time base", () => {
    // 86.4 rad/day is 1e-3 rad/s.
    const f = doseFigures(86.4, [flux("seconds")], fiveYears);
    expect(f.map((x) => x.unit)).toEqual(["rad/day", "rad/s"]);
    expect(f[0]).toMatchObject({ label: "average dose rate", value: 86.4 });
    expect(f[1].label).toBe("per second");
    expect(f[1].value).toBeCloseTo(1e-3, 12);
  });

  it("handles hours and a multiple of the unit", () => {
    expect(doseFigures(24, [flux("hours")], fiveYears)[1]).toMatchObject({ unit: "rad/h", value: 1 });
    const ten = doseFigures(86400, [flux("seconds", 10)], fiveYears)[1];
    expect(ten.unit).toBe("rad/(10 s)");
    expect(ten.label).toBe("per 10 seconds");
    expect(ten.value).toBeCloseTo(10, 9);
  });

  it("does not repeat rad/day for a per-day flux", () => {
    const f = doseFigures(2, [flux("days")], { value: 30, unit: "days" });
    expect(f).toHaveLength(1);
    expect(f[0]).toMatchObject({ unit: "rad/day", label: "average dose rate", value: 2 });
  });

  it("gives no input-unit rate when the sources disagree on the time base", () => {
    const f = doseFigures(1, [flux("seconds"), flux("years")], fiveYears);
    expect(f.map((x) => x.label)).toEqual(["average dose rate"]);
  });

  it("with no mission duration the headline is already per day, so only the source base is added", () => {
    const none = { value: 0, unit: "years" as const };
    expect(doseFigures(1, [flux("days")], none)).toEqual([]);
    expect(doseFigures(86.4, [flux("seconds")], none).map((x) => x.unit)).toEqual(["rad/s"]);
  });

  it("is empty for a fluence source, alone or mixed: that dose is already a total", () => {
    expect(doseFigures(1, [fluence], fiveYears)).toEqual([]);
    expect(doseFigures(1, [flux("seconds"), fluence], fiveYears)).toEqual([]);
    expect(doseFigures(1, [], fiveYears)).toEqual([]);
  });
});

describe("missionScale", () => {
  it("multiplies a flux-sourced result by the mission in days, with a 365.25-day year", () => {
    const s = missionScale(["flux", "flux"], { value: 7, unit: "years" });
    expect(s.applied).toBe(true);
    expect(s.factor).toBeCloseTo(7 * 365.25, 9);
    expect(s).toMatchObject({
      span: "7 years",
      doseUnit: "rad over 7 years",
      perTime: " over 7 years",
      spectrumWord: "mission fluence",
      doseLabel: "mission dose",
    });
    expect(s.title).toContain("2556.75 days");
  });

  it("names a singular span and takes other units", () => {
    expect(missionScale(["flux"], { value: 1, unit: "years" }).doseUnit).toBe("rad over 1 year");
    expect(missionScale(["flux"], { value: 0, unit: "years" })).toMatchObject({
      applied: false,
      doseUnit: "rad/day",
      doseLabel: "dose rate",
      spectrumWord: "flux",
    });
    expect(missionScale(["flux"], { value: 30, unit: "days" }).factor).toBe(30);
    expect(missionScale(["flux"], { value: 12, unit: "months" }).factor).toBeCloseTo(365.25, 9);
  });

  it("leaves a fluence result, alone or mixed with a flux, as loaded", () => {
    for (const q of [["fluence"], ["flux", "fluence"], []] as const) {
      expect(missionScale([...q], fiveYears)).toMatchObject({
        factor: 1,
        applied: false,
        doseUnit: "rad",
        perTime: "",
        doseLabel: "dose",
      });
    }
  });

  it("leaves a rate as a rate when the mission has no duration", () => {
    expect(missionScale(["flux"], { value: 0, unit: "years" })).toMatchObject({
      factor: 1,
      applied: false,
      doseUnit: "rad/day",
      perTime: "/day",
    });
  });
});

describe("curveIsRate", () => {
  it("reads the unit in the total column's label", () => {
    expect(curveIsRate({ series: [{ label: "dose (rad/day)" }] })).toBe(true);
    expect(curveIsRate({ series: [{ label: "dose (rad)" }, { label: "heavy_ion (rad/day)" }] })).toBe(false);
    expect(curveIsRate({ series: [] })).toBe(false);
    expect(missionScaleForRate(true, fiveYears).factor).toBeCloseTo(1826.25, 9);
    expect(missionScaleForRate(false, fiveYears).applied).toBe(false);
  });
});

describe("rateUnitLabel", () => {
  it("abbreviates each unit", () => {
    expect(rateUnitLabel("minutes", 1)).toBe("rad/min");
    expect(rateUnitLabel("years", 1)).toBe("rad/yr");
  });
});
