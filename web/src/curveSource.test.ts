import { describe, expect, it } from "vitest";
import { curveMismatch, environmentKey, environmentLabel, matchingCurve, type CurveRecord } from "./curveSource";
import { withoutOldLadder } from "./mission/useMission";
import { emptyDoseDepthSettings, genDepthLadder } from "./TransportTab";

const pts = (k: number) => [
  { energy_mev: 1, value: 10 * k },
  { energy_mev: 10, value: k },
];
const p = { species: "proton" as const, points: pts(1) };
const e = { species: "electron" as const, points: pts(3) };
const ions = {
  file: "a.dat",
  minEnergyMevPerNucleon: 10,
  species: [{ name: "Fe56", z: 26, a: 56, particle: "ion", integral: 1, points: pts(5) }],
} as any;

describe("environmentKey", () => {
  const key = environmentKey([p, e], ions);
  it("ignores order and changes below the sixth digit", () => {
    expect(environmentKey([e, p], ions)).toBe(key);
    const jitter = { ...p, points: p.points.map((x) => ({ ...x, value: x.value * (1 + 1e-12) })) };
    expect(environmentKey([jitter, e], ions)).toBe(key);
  });
  it("changes with a spectrum, a species, a second source, the ions or their cut", () => {
    const others = [
      environmentKey([{ ...p, points: pts(2) }, e], ions),
      environmentKey([p], ions),
      environmentKey([p, p, e], ions),
      environmentKey([p, e], null),
      environmentKey([p, e], { ...ions, minEnergyMevPerNucleon: 20 }),
      environmentKey([{ ...p, species: "electron" }, e], ions),
    ];
    expect(new Set([key, ...others]).size).toBe(others.length + 1);
  });
});

describe("environmentLabel", () => {
  it("names every file, by species, and counts the ions", () => {
    const light = [
      { species: "proton", file: "ap9.csv" },
      { species: "electron", file: "e.dat (shipped example)" },
      { species: "proton", file: "solar.csv" },
    ];
    expect(environmentLabel(light, 6)).toBe(
      "proton ap9.csv + solar.csv · electron e.dat (example) · 6 GCR ions",
    );
    expect(environmentLabel([], 1)).toBe("1 GCR ion");
    expect(environmentLabel([], 0)).toBe("no spectrum");
  });
});

describe("the curve beside a raytrace", () => {
  const rec = (patch: Partial<CurveRecord> = {}): CurveRecord => ({
    environment: "k",
    made_from: "proton a.csv",
    transport_geometry: "spherical_4pi",
    material: "aluminum",
    detector_material: "silicon",
    ...patch,
  });
  const need = { environment: "k", detectorMaterials: ["silicon"] };

  it("is none rather than a shipped or unrecorded curve", () => {
    expect(matchingCurve(["ap9_proton_oltaris_al.csv"], {}, need, "mission_1d.csv")).toBe("");
  });
  it("prefers the mission's own, then aluminium", () => {
    const s = { "a_w.csv": rec({ material: "tungsten" }), "b_al.csv": rec(), "own.csv": rec() };
    const names = Object.keys(s);
    expect(matchingCurve(names, s, need, "own.csv")).toBe("own.csv");
    expect(matchingCurve(names, s, need, "x.csv")).toBe("b_al.csv");
    expect(matchingCurve(["a_w.csv"], s, need, "x.csv")).toBe("a_w.csv");
  });
  it("says why a chosen curve does not compare", () => {
    expect(curveMismatch(rec(), need)).toBeNull();
    expect(curveMismatch(undefined, need)).toMatch(/does not record/);
    expect(curveMismatch(rec({ environment: "z" }), need)).toMatch(/different environment/);
    expect(curveMismatch(rec({ transport_geometry: "straight_ahead" }), need)).toMatch(/straight_ahead/);
    expect(curveMismatch(rec({ detector_material: "water" }), need)).toMatch(/water/);
  });
});

describe("the depth ladder", () => {
  it("starts at the bare detector and puts most points below 1 mm", () => {
    const { depths } = emptyDoseDepthSettings();
    expect(depths).toHaveLength(22);
    expect(depths[0]).toBe(0);
    expect(depths[1]).toBeCloseTo(0.05);
    expect(depths[21]).toBeCloseTo(50);
    expect(depths.filter((d) => d > 0 && d < 1).length).toBeGreaterThanOrEqual(9);
    expect(genDepthLadder(0, 5, 2, "log")).toEqual([0, 5]);
  });
  it("replaces only the untouched old default in saved settings", () => {
    const old = {
      name: "leo",
      depthUnit: "mm" as const,
      depths: genDepthLadder(0, 50, 10, "linear"),
      depthMin: 0,
      depthMax: 50,
      numPoints: 10,
      spacing: "linear" as const,
    };
    expect(withoutOldLadder(old)).toEqual({ name: "leo", depthUnit: "mm" });
    const edited = { ...old, depths: [...old.depths.slice(0, 9), 60] };
    expect(withoutOldLadder(edited)).toBe(edited);
  });
});
