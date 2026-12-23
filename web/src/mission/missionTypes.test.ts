import { describe, expect, it } from "vitest";
import {
  MISSION_KIND,
  MISSION_VERSION,
  contentTag,
  embeddedHeavyIonName,
  heavyIonSettingsFromMission,
  isBareFilename,
  missionFileName,
  parseMission,
  settingsFromMission,
  type MissionProfile,
} from "./missionTypes";
import {
  emptyMissionSettings,
  LEGACY_DURATION,
  missionDurationDays,
} from "./useMission";

/// A complete, valid profile — the baseline every "reject" case mutates.
function valid(): MissionProfile {
  return {
    kind: MISSION_KIND,
    version: MISSION_VERSION,
    name: "leo_600km",
    description: "5 year LEO",
    duration: { value: 5, unit: "years" as const },
    environment: {
      sources: {
        proton: [
          {
            meta: {
              quantity: "flux",
              form: "differential",
              timeUnit: "days",
              timeMultiplier: 1,
              rawPoints: [
                { energy_mev: 1, value: 10 },
                { energy_mev: 10, value: 1 },
              ],
              sourceFileName: "ap9.csv",
            },
          },
        ],
        electron: [],
      },
      heavyIon: {
        file: "hi_flux_boundary.dat",
        speciesNames: ["proton", "Fe56"],
        minEnergyMevPerNucleon: 10,
      },
    },
    damage: {
      nielOn: true,
      nielProton: [{ energy_mev: 1, value: 2e-3 }],
      nielElectron: [],
    },
    analyses: {
      doseDepth: {
        ...emptyMissionSettings().doseDepth,
        depths: [0, 1, 5],
        materialSlug: "aluminum",
      },
      curves: ["leo_600km.csv"],
      charging: { on: true, eminMev: 0.1 },
    },
  };
}

/// Round-trip through JSON the way an exported file does.
function roundTrip(m: unknown): MissionProfile {
  return parseMission(JSON.parse(JSON.stringify(m)));
}

describe("parseMission", () => {
  it("round-trips a complete profile unchanged", () => {
    const m = valid();
    expect(roundTrip(m)).toEqual(m);
  });

  it("preserves a hand-edited depth ladder exactly", () => {
    const m = valid();
    m.analyses.doseDepth.depths = [0, 0.37, 1.5, 12.25];
    expect(roundTrip(m).analyses.doseDepth.depths).toEqual([
      0, 0.37, 1.5, 12.25,
    ]);
  });

  it("keeps raw spectrum points, so unit conversion is reproduced not baked in", () => {
    const got = roundTrip(valid());
    expect(got.environment.sources.proton[0].meta.rawPoints).toEqual([
      { energy_mev: 1, value: 10 },
      { energy_mev: 10, value: 1 },
    ]);
    expect(got.environment.sources.proton[0].meta.quantity).toBe("flux");
  });

  it("rejects a project file (wrong kind)", () => {
    expect(() => parseMission({ version: 3, tree: {}, sources: {} })).toThrow(
      /kind/,
    );
  });

  it("names the version when the file is from a newer build", () => {
    const m = { ...valid(), version: 2 };
    expect(() => parseMission(m)).toThrow(/version 2 .* newer SRTC/);
  });

  it("rejects a path traversal in the heavy-ion filename", () => {
    const m = valid();
    m.environment.heavyIon!.file = "../../etc/passwd";
    expect(() => roundTrip(m)).toThrow(/bare filename/);
  });

  it("rejects a path traversal in an embedded filename", () => {
    const m = valid();
    m.environment.heavyIon!.embedded = { name: "../evil.dat", text: "x" };
    expect(() => roundTrip(m)).toThrow(/bare filename/);
  });

  it("rejects garbage and truncated payloads", () => {
    expect(() => parseMission(null)).toThrow(/not an object/);
    expect(() => parseMission('{"kind":')).toThrow(/not an object/);
    expect(() => parseMission([])).toThrow(/not an object/);
    // A mission missing the section that defines the analyses is not runnable.
    const m = valid() as unknown as Record<string, unknown>;
    delete m.analyses;
    expect(() => parseMission(m)).toThrow(/analyses is not an object/);
  });

  it("rejects a non-numeric spectrum point rather than importing NaN", () => {
    const m = valid() as any;
    m.environment.sources.proton[0].meta.rawPoints[0].value = "lots";
    expect(() => roundTrip(m)).toThrow(/rawPoints\[0\].value is not a number/);
  });

  it("rejects a negative depth", () => {
    const m = valid();
    m.analyses.doseDepth.depths = [0, -1];
    expect(() => roundTrip(m)).toThrow(/negative depth/);
  });

  it("falls back to the default ladder rather than importing an unrunnable one", () => {
    const m = valid();
    m.analyses.doseDepth.depths = [];
    expect(roundTrip(m).analyses.doseDepth.depths).toEqual(
      emptyMissionSettings().doseDepth.depths,
    );
  });

  it("tolerates a profile with no damage, heavy ions or results", () => {
    const m = valid() as unknown as Record<string, unknown>;
    delete m.damage;
    (m.environment as any).heavyIon = null;
    const got = parseMission(JSON.parse(JSON.stringify(m)));
    expect(got.damage).toEqual({
      nielOn: false,
      nielProton: [],
      nielElectron: [],
    });
    expect(got.environment.heavyIon).toBeNull();
    expect(got.results).toBeUndefined();
  });

  it("validates embedded results series", () => {
    const m = valid() as any;
    m.results = {
      doseDepth: {
        name: "c",
        x_label: "mm",
        series: [{ label: "total", points: [[0, 1]] }],
      },
    };
    expect(roundTrip(m).results?.doseDepth?.series[0].points).toEqual([[0, 1]]);
    m.results.doseDepth.series[0].points = [[0]];
    expect(() => roundTrip(m)).toThrow(/\[x, y\] pair/);
  });
});

describe("isBareFilename", () => {
  it("accepts a plain name and rejects anything with a path in it", () => {
    expect(isBareFilename("hi_flux_boundary.dat")).toBe(true);
    expect(isBareFilename("env__a1b2c3d4.flx")).toBe(true);
    expect(isBareFilename("")).toBe(false);
    expect(isBareFilename("..")).toBe(false);
    expect(isBareFilename("a/b.dat")).toBe(false);
    expect(isBareFilename("a\\b.dat")).toBe(false);
    expect(isBareFilename("../b.dat")).toBe(false);
  });
});

describe("mission curves", () => {
  it("reads a profile saved before missions listed their curves", () => {
    const m = JSON.parse(JSON.stringify(valid()));
    delete m.analyses.curves;
    expect(settingsFromMission(parseMission(m)).curves).toEqual([]);
  });
});

describe("settingsFromMission", () => {
  it("turns stored species names into the panel's enabled map", () => {
    const s = settingsFromMission(valid());
    expect(s.heavyIon.file).toBe("hi_flux_boundary.dat");
    expect(s.heavyIon.enabled).toEqual({ proton: true, Fe56: true });
    expect(s.durationValue).toBe(5);
    expect(s.durationUnit).toBe("years");
    expect(s.charging).toEqual({ on: true, eminMev: 0.1 });
  });

  it("falls back to empty heavy-ion settings when the mission has none", () => {
    expect(heavyIonSettingsFromMission(null)).toEqual(
      emptyMissionSettings().heavyIon,
    );
  });
});

describe("missionFileName", () => {
  it("sanitizes the name into a filename", () => {
    expect(missionFileName("LEO 600 km / 5 yr")).toBe(
      "LEO_600_km_5_yr.srtcmission.json",
    );
    expect(missionFileName("   ")).toBe("mission.srtcmission.json");
  });
});

describe("embeddedHeavyIonName", () => {
  it("is deterministic in the content, so re-importing is idempotent", () => {
    const a = embeddedHeavyIonName("gcr.dat", "one\ntwo\n");
    expect(a).toBe(embeddedHeavyIonName("gcr.dat", "one\ntwo\n"));
    expect(a).toMatch(/^gcr__[0-9a-f]{8}\.dat$/);
  });

  it("separates two different files that share a name", () => {
    expect(embeddedHeavyIonName("gcr.dat", "alpha")).not.toBe(
      embeddedHeavyIonName("gcr.dat", "beta"),
    );
  });

  it("produces a name the server's own sanitizer accepts", () => {
    // sanitize_hi_env_name: letters, digits, . _ - only; no leading dot; a
    // .dat/.txt/.flx extension.
    const name = embeddedHeavyIonName("BON2020 solar min (r1).FLX", "x");
    expect(name).toMatch(/^[A-Za-z0-9._-]+$/);
    expect(name.startsWith(".")).toBe(false);
    expect(name.includes("..")).toBe(false);
    expect(name.endsWith(".flx")).toBe(true);
  });

  it("falls back to a usable stem and extension", () => {
    expect(embeddedHeavyIonName("...", "x")).toMatch(
      /^hi_env__[0-9a-f]{8}\.dat$/,
    );
    expect(embeddedHeavyIonName("gcr", "x")).toMatch(/^gcr__[0-9a-f]{8}\.dat$/);
  });

  it("rewrites an extension the server's upload would reject", () => {
    // sanitize_hi_env_name allows .dat/.txt/.flx only; a .csv would 400.
    expect(embeddedHeavyIonName("gcr.csv", "x")).toMatch(
      /^gcr__[0-9a-f]{8}\.dat$/,
    );
    expect(embeddedHeavyIonName("gcr.txt", "x")).toMatch(/\.txt$/);
  });
});

describe("contentTag", () => {
  it("is stable and differs for different text", () => {
    expect(contentTag("abc")).toBe(contentTag("abc"));
    expect(contentTag("abc")).not.toBe(contentTag("abd"));
    expect(contentTag("")).toMatch(/^[0-9a-f]{8}$/);
  });
});

describe("mission duration", () => {
  it("keeps the unit it was stated in", () => {
    const m = valid();
    m.duration = { value: 5, unit: "years" };
    const got = roundTrip(m);
    expect(got.duration).toEqual({ value: 5, unit: "years" });
    // 5 years must not come back as 1826.2500001 days.
    expect(settingsFromMission(got).durationValue).toBe(5);
  });

  it("reads the plain durationDays an earlier build wrote", () => {
    const m = valid() as unknown as Record<string, unknown>;
    delete m.duration;
    m.durationDays = 1826;
    expect(parseMission(JSON.parse(JSON.stringify(m))).duration).toEqual({
      value: 1826,
      unit: "days",
    });
  });

  it("rejects a unit that is not a time base", () => {
    const m = valid() as any;
    m.duration = { value: 5, unit: "parsecs" };
    expect(() => roundTrip(m)).toThrow(/duration.unit is "parsecs"/);
  });

  it("rejects a negative duration", () => {
    const m = valid() as any;
    m.duration = { value: -1, unit: "days" };
    expect(() => roundTrip(m)).toThrow(/duration.value is negative/);
  });

  it("defaults when the section is absent entirely", () => {
    const m = valid() as unknown as Record<string, unknown>;
    delete m.duration;
    expect(parseMission(JSON.parse(JSON.stringify(m))).duration).toEqual({
      value: 1,
      unit: "days",
    });
  });
});

describe("missionDurationDays", () => {
  it("uses the same calendar as a flux source's time base", () => {
    expect(missionDurationDays(5, "years")).toBe(5 * 365.25);
    expect(missionDurationDays(7, "years")).toBe(2556.75);
    expect(missionDurationDays(12, "months")).toBeCloseTo(365.25, 9);
    expect(missionDurationDays(1, "days")).toBe(1);
    expect(missionDurationDays(86400, "seconds")).toBe(1);
    expect(missionDurationDays(1440, "minutes")).toBe(1);
  });

  it("defaults a new mission to five years, and reads a record with no duration as the 1 day it was written under", () => {
    const fresh = emptyMissionSettings();
    expect([fresh.durationValue, fresh.durationUnit]).toEqual([5, "years"]);
    expect(missionDurationDays(fresh.durationValue, fresh.durationUnit)).toBe(1826.25);
    expect(LEGACY_DURATION).toEqual({ value: 1, unit: "days" });
  });
});
