import { describe, expect, it } from "vitest";
import { doseFigures, rateUnitLabel, type SpectrumSourceMeta } from "./spectrumUnits";

type Basis = Pick<SpectrumSourceMeta, "quantity" | "timeUnit" | "timeMultiplier">;
const flux = (timeUnit: Basis["timeUnit"], timeMultiplier = 1): Basis => ({
  quantity: "flux",
  timeUnit,
  timeMultiplier,
});
const fluence: Basis = { quantity: "fluence", timeUnit: "days", timeMultiplier: 1 };
const fiveYears = { value: 5, unit: "years" as const };

describe("doseFigures", () => {
  it("restates a per-second flux's dose per second and over the mission", () => {
    // 86.4 rad/day is 1e-3 rad/s; five 365-day years are 1825 days.
    const f = doseFigures(86.4, [flux("seconds")], fiveYears);
    expect(f.map((x) => x.unit)).toEqual(["rad/s", "rad"]);
    expect(f[0].label).toBe("per second");
    expect(f[0].value).toBeCloseTo(1e-3, 12);
    expect(f[1].label).toBe("mission dose (5 years)");
    expect(f[1].value).toBeCloseTo(86.4 * 1825, 6);
  });

  it("handles hours and a multiple of the unit", () => {
    expect(doseFigures(24, [flux("hours")], fiveYears)[0]).toMatchObject({ unit: "rad/h", value: 1 });
    const ten = doseFigures(86400, [flux("seconds", 10)], fiveYears)[0];
    expect(ten.unit).toBe("rad/(10 s)");
    expect(ten.label).toBe("per 10 seconds");
    expect(ten.value).toBeCloseTo(10, 9);
  });

  it("does not repeat rad/day for a per-day flux", () => {
    const f = doseFigures(2, [flux("days")], { value: 30, unit: "days" });
    expect(f).toHaveLength(1);
    expect(f[0]).toMatchObject({ unit: "rad", label: "mission dose (30 days)", value: 60 });
  });

  it("gives no input-unit rate when the sources disagree on the time base", () => {
    const f = doseFigures(1, [flux("seconds"), flux("years")], fiveYears);
    expect(f.map((x) => x.label)).toEqual(["mission dose (5 years)"]);
  });

  it("is empty for a fluence source, alone or mixed: that dose is already a total", () => {
    expect(doseFigures(1, [fluence], fiveYears)).toEqual([]);
    expect(doseFigures(1, [flux("seconds"), fluence], fiveYears)).toEqual([]);
    expect(doseFigures(1, [], fiveYears)).toEqual([]);
  });

  it("names a singular mission span", () => {
    expect(doseFigures(1, [flux("days")], { value: 1, unit: "years" })[0].label).toBe(
      "mission dose (1 year)",
    );
  });
});

describe("rateUnitLabel", () => {
  it("abbreviates each unit", () => {
    expect(rateUnitLabel("minutes", 1)).toBe("rad/min");
    expect(rateUnitLabel("years", 1)).toBe("rad/yr");
  });
});
