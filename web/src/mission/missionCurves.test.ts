import { describe, expect, it } from "vitest";
import type { CurveRecord } from "../curveSource";
import { emptyDoseDepthSettings } from "../TransportTab";
import {
  curveNamedAfter,
  missionOwnsCurve,
  visibleCurves,
  type MissionCurveClaim,
} from "./missionCurves";

const settings = (patch: Partial<ReturnType<typeof emptyDoseDepthSettings>>) => ({
  ...emptyDoseDepthSettings(),
  ...patch,
});

const record = (environment: string): CurveRecord => ({
  environment,
  made_from: "",
  transport_geometry: "spherical_4pi",
  material: "aluminum",
  detector_material: "silicon",
});

// What a working curves directory looks like after a few missions: the shipped
// reference set, other missions' curves, and this mission's own.
const CURVES = [
  "ae9_electron_al.csv",
  "ap9_proton_oltaris_al.csv",
  "geo_15yr.csv",
  "geo_15yr_tungsten.csv",
  "leo_600km/mission_1d.csv",
  "leo_600km/mission_1d_W.csv",
  "leo_600km_old/mission_1d.csv",
  "mission_1d.csv",
];
const RECORDS: Record<string, CurveRecord> = {
  "geo_15yr.csv": record("geo"),
  "geo_15yr_tungsten.csv": record("geo"),
  "mission_1d.csv": record("leo"),
};

const claim = (patch: Partial<MissionCurveClaim>): MissionCurveClaim => ({
  doseDepth: settings({ name: "not_run_yet" }),
  added: [],
  environments: new Set(),
  ...patch,
});
const mine = (c: MissionCurveClaim) => CURVES.filter((x) => missionOwnsCurve(x, RECORDS[x], c));

describe("missionOwnsCurve", () => {
  it("claims the curve the mission's own settings generate", () => {
    expect(mine(claim({ doseDepth: settings({ name: "geo_15yr" }) }))).toEqual(["geo_15yr.csv"]);
  });

  it("claims everything under the mission's output folder, and only that folder", () => {
    const doseDepth = settings({ name: "mission_1d", outputFolder: "leo_600km" });
    expect(mine(claim({ doseDepth }))).toEqual([
      "leo_600km/mission_1d.csv",
      "leo_600km/mission_1d_W.csv",
    ]);
  });

  it("claims every curve made from the loaded spectra, whatever it is called", () => {
    expect(mine(claim({ environments: new Set(["geo"]) }))).toEqual([
      "geo_15yr.csv",
      "geo_15yr_tungsten.csv",
    ]);
  });

  it("claims a curve the user added", () => {
    expect(mine(claim({ added: ["ap9_proton_oltaris_al.csv"] }))).toEqual([
      "ap9_proton_oltaris_al.csv",
    ]);
  });

  it("claims nothing for a mission with no curve yet", () => {
    expect(mine(claim({}))).toEqual([]);
  });
});

describe("visibleCurves", () => {
  const owns = (c: string) => c === "geo_15yr.csv";

  it("offers only the mission's curves by default", () => {
    expect(visibleCurves(CURVES, owns, "", false)).toEqual(["geo_15yr.csv"]);
  });

  it("offers none, not everyone else's, when the mission has none", () => {
    expect(visibleCurves(CURVES, () => false, "", false)).toEqual([]);
  });

  it("offers everything when asked, mission curves first", () => {
    const all = visibleCurves(CURVES, owns, "geo_15yr.csv", true);
    expect(all[0]).toBe("geo_15yr.csv");
    expect([...all].sort()).toEqual([...CURVES].sort());
  });

  it("keeps offering a selection from outside the mission", () => {
    expect(visibleCurves(CURVES, owns, "mission_1d.csv", false)).toEqual([
      "mission_1d.csv",
      "geo_15yr.csv",
    ]);
  });
});

describe("curveNamedAfter", () => {
  it("names the curve after the mission when the user did not name it", () => {
    expect(curveNamedAfter(settings({}), "LEO 600 km", null).name).toBe("LEO_600_km");
  });

  it("renames a curve named after the mission this one was copied from", () => {
    const copied = settings({ name: "LEO_600_km" });
    expect(curveNamedAfter(copied, "GEO", "LEO 600 km").name).toBe("GEO");
  });

  it("keeps a name or folder the user chose", () => {
    expect(curveNamedAfter(settings({ name: "mine" }), "GEO", "LEO").name).toBe("mine");
    expect(curveNamedAfter(settings({ outputFolder: "leo" }), "GEO", null).name).toBe("mission_1d");
  });
});
