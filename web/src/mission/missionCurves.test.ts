import { describe, expect, it } from "vitest";
import { emptyDoseDepthSettings } from "../TransportTab";
import { missionCurveScope, visibleCurves } from "./missionCurves";

const settings = (patch: Partial<ReturnType<typeof emptyDoseDepthSettings>>) => ({
  ...emptyDoseDepthSettings(),
  ...patch,
});

// What a working curves directory looks like after a few missions: the shipped
// reference set, other missions' curves, and this mission's own.
const CURVES = [
  "ae9_electron_al.csv",
  "ap9_proton_oltaris_al.csv",
  "geo_15yr.csv",
  "leo_600km/mission_1d.csv",
  "leo_600km/mission_1d_W.csv",
  "mission_1d.csv",
];

describe("missionCurveScope", () => {
  it("claims the curve the mission's own settings generate", () => {
    const { mine, others } = missionCurveScope(CURVES, settings({ name: "geo_15yr" }));
    expect(mine).toEqual(["geo_15yr.csv"]);
    expect(others).not.toContain("geo_15yr.csv");
    expect(others).toContain("mission_1d.csv");
  });

  it("claims everything under the mission's output folder", () => {
    const { mine, others } = missionCurveScope(
      CURVES,
      settings({ name: "mission_1d", outputFolder: "leo_600km" }),
    );
    expect(mine).toEqual(["leo_600km/mission_1d.csv", "leo_600km/mission_1d_W.csv"]);
    // The root-level curve of the same stem belongs to a different mission.
    expect(others).toContain("mission_1d.csv");
  });

  it("does not claim a folder that merely starts with the same letters", () => {
    const { mine } = missionCurveScope(
      ["leo_600km_old/mission_1d.csv"],
      settings({ name: "mission_1d", outputFolder: "leo_600km" }),
    );
    expect(mine).toEqual([]);
  });

  it("claims nothing when the mission's curve has not been generated", () => {
    const { mine, others } = missionCurveScope(CURVES, settings({ name: "not_run_yet" }));
    expect(mine).toEqual([]);
    expect(others).toEqual(CURVES);
  });
});

describe("visibleCurves", () => {
  const scope = missionCurveScope(CURVES, settings({ name: "geo_15yr" }));

  it("offers only the mission's curves by default", () => {
    expect(visibleCurves(scope, "geo_15yr.csv", false)).toEqual(["geo_15yr.csv"]);
  });

  it("offers everything when the user asks for it, mission curves first", () => {
    expect(visibleCurves(scope, "geo_15yr.csv", true)).toEqual([
      "geo_15yr.csv",
      ...scope.others,
    ]);
  });

  it("keeps offering a selection from outside the mission, so narrowing changes nothing", () => {
    // A cross-check against a shipped reference stays selected and visible.
    expect(visibleCurves(scope, "ap9_proton_oltaris_al.csv", false)).toEqual([
      "ap9_proton_oltaris_al.csv",
      "geo_15yr.csv",
    ]);
  });

  it("falls back to the full list when the mission owns nothing yet", () => {
    const empty = missionCurveScope(CURVES, settings({ name: "not_run_yet" }));
    expect(visibleCurves(empty, "", false)).toEqual(CURVES);
  });
});
