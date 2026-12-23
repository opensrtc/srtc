import { describe, expect, it } from "vitest";
import { curveRunProgress } from "./curveRun";

const run = (progress: { tables: number; done: number; total: number | null } | null, nSources = 2, ions = false, count = 1) => ({
  material: "Aluminum",
  index: 1,
  count,
  progress,
  nSources,
  ions,
});

describe("curveRunProgress", () => {
  it("says it is loading before there is anything to count", () => {
    expect(curveRunProgress(run(null))).toEqual({
      label: "loading physics tables",
      pct: null,
    });
    expect(curveRunProgress(run({ tables: 1, done: 0, total: null })).label).toBe(
      "loading physics tables (1 of 2)",
    );
  });

  it("counts shield thicknesses", () => {
    expect(curveRunProgress(run({ tables: 2, done: 11, total: 22 }))).toEqual({
      label: "11 of 22 thicknesses done",
      pct: 50,
    });
  });

  it("names the heavy-ion stage, which reports nothing until it ends", () => {
    const p = { tables: 2, done: 22, total: 22 };
    expect(curveRunProgress(run(p, 2, true))).toEqual({
      label: "heavy ions through 22 thicknesses",
      pct: null,
    });
    expect(curveRunProgress(run(p)).label).toBe("writing the curve");
  });

  it("names the material when there are several curves", () => {
    expect(curveRunProgress(run({ tables: 1, done: 3, total: 22 }, 1, false, 2)).label).toBe(
      "Aluminum (curve 1 of 2): 3 of 22 thicknesses done",
    );
  });
});
