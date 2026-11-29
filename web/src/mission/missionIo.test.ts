import { describe, expect, it } from "vitest";
import { buildMissionProfile } from "./missionIo";
import { parseMission } from "./missionTypes";
import { emptyMissionSettings } from "./useMission";

function settings() {
  const s = emptyMissionSettings();
  s.durationValue = 5;
  s.durationUnit = "years";
  s.heavyIon = {
    file: "gcr.dat",
    // Fe56 deliberately off: only the enabled ones should be carried.
    enabled: { proton: true, alpha: true, Fe56: false },
    minEnergyMevPerNucleon: 12.5,
  };
  s.doseDepth = { ...s.doseDepth, depths: [0, 2, 7.5], materialSlug: "tantalum", name: "leo" };
  s.charging = { on: true, eminMev: 0.25 };
  return s;
}

function sources() {
  return {
    proton: [
      {
        id: 7,
        meta: {
          quantity: "flux" as const,
          form: "differential" as const,
          timeUnit: "years" as const,
          timeMultiplier: 5,
          rawPoints: [
            { energy_mev: 1, value: 3 },
            { energy_mev: 2, value: 1 },
          ],
          sourceFileName: "ap9.csv",
        },
      },
    ],
    electron: [],
  };
}

describe("buildMissionProfile", () => {
  it("survives a round trip through the validator", () => {
    const built = buildMissionProfile({
      name: "leo_600km",
      settings: settings(),
      sources: sources(),
      nielOn: true,
      nielProton: [{ energy_mev: 1, value: 2 }],
      nielElectron: [],
    });
    expect(parseMission(JSON.parse(JSON.stringify(built)))).toEqual(built);
  });

  it("carries only the enabled heavy-ion species", () => {
    const built = buildMissionProfile({
      name: "m",
      settings: settings(),
      sources: sources(),
      nielOn: false,
      nielProton: [],
      nielElectron: [],
    });
    expect(built.environment.heavyIon).toEqual({
      file: "gcr.dat",
      speciesNames: ["proton", "alpha"],
      minEnergyMevPerNucleon: 12.5,
    });
  });

  it("stores no heavy-ion section when no environment is chosen", () => {
    const s = settings();
    s.heavyIon = emptyMissionSettings().heavyIon;
    const built = buildMissionProfile({
      name: "m",
      settings: s,
      sources: sources(),
      nielOn: false,
      nielProton: [],
      nielElectron: [],
    });
    expect(built.environment.heavyIon).toBeNull();
  });

  it("keeps the source's own unit convention rather than a converted copy", () => {
    const built = buildMissionProfile({
      name: "m",
      settings: settings(),
      sources: sources(),
      nielOn: false,
      nielProton: [],
      nielElectron: [],
    });
    const meta = built.environment.sources.proton[0].meta;
    expect(meta.timeUnit).toBe("years");
    expect(meta.timeMultiplier).toBe(5);
    expect(meta.rawPoints).toHaveLength(2);
    // The transient per-session source id must not leak into a shared file.
    expect(built.environment.sources.proton[0]).not.toHaveProperty("id");
  });

  it("carries the analyses the mission is meant to reproduce", () => {
    const built = buildMissionProfile({
      name: "m",
      settings: settings(),
      sources: sources(),
      nielOn: true,
      nielProton: [{ energy_mev: 1, value: 2 }],
      nielElectron: [],
    });
    expect(built.duration).toEqual({ value: 5, unit: "years" });
    expect(built.analyses.doseDepth.depths).toEqual([0, 2, 7.5]);
    expect(built.analyses.doseDepth.materialSlug).toBe("tantalum");
    expect(built.analyses.charging).toEqual({ on: true, eminMev: 0.25 });
    expect(built.damage.nielOn).toBe(true);
  });

  it("embeds a heavy-ion file when one is supplied", () => {
    const built = buildMissionProfile({
      name: "m",
      settings: settings(),
      sources: sources(),
      nielOn: false,
      nielProton: [],
      nielElectron: [],
      embeddedHeavyIon: { name: "gcr.dat", text: "flux table" },
    });
    expect(built.environment.heavyIon?.embedded).toEqual({ name: "gcr.dat", text: "flux table" });
    // And it still validates.
    expect(() => parseMission(JSON.parse(JSON.stringify(built)))).not.toThrow();
  });
});
