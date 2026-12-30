import { describe, expect, it } from "vitest";
import ae9 from "../../geant4/sphere_dose/spectra/ae9_electron.txt?raw";
import ap9 from "../../geant4/sphere_dose/spectra/ap9_proton.txt?raw";
import {
  detectSpectrumUnits,
  parseSpectrumFile,
  sniffDelimiter,
  splitFields,
  validateSpectrum,
} from "./spectrumImport";
import { defaultSpectrumMeta, normalizeSpectrum, type SpectrumSourceMeta } from "./spectrumUnits";

const COMMA = 'Energy,Flux\n0.1,1.0e6\n1.0,2.5e5\n10.0,3.0e3\n';
// The case the old `[,\t]` split produced ZERO points from.
const SPACE = "# proton differential flux\n  0.1   1.0e6\n  1.0   2.5e5\n 10.0   3.0e3\n";
const TAB = "Energy\tFlux\n0.1\t1.0e6\n1.0\t2.5e5\n";
const SEMI = "0.1;1.0e6\n1.0;2.5e5\n";

describe("delimiter handling", () => {
  it("splits on each supported delimiter", () => {
    expect(splitFields("0.1,2.0", "comma")).toEqual(["0.1", "2.0"]);
    expect(splitFields("0.1\t2.0", "tab")).toEqual(["0.1", "2.0"]);
    expect(splitFields("  0.1   2.0", "whitespace")).toEqual(["0.1", "2.0"]);
    expect(splitFields("0.1;2.0", "semicolon")).toEqual(["0.1", "2.0"]);
    expect(splitFields('"0.1","2.0"', "comma")).toEqual(["0.1", "2.0"]);
  });

  it("auto-detects the delimiter that yields the most rows", () => {
    expect(sniffDelimiter(COMMA)).toBe("comma");
    expect(sniffDelimiter(TAB)).toBe("tab");
    expect(sniffDelimiter(SEMI)).toBe("semicolon");
    // Space-delimited files are the reason this dialog exists: the old parser
    // split only on comma/tab and silently produced an empty spectrum.
    expect(["whitespace", "space"]).toContain(sniffDelimiter(SPACE));
  });

  it("parses the same points regardless of delimiter", () => {
    for (const text of [COMMA, SPACE]) {
      const p = parseSpectrumFile(text, "auto");
      expect(p.points.length).toBe(3);
      expect(p.points[0]).toEqual({ energy_mev: 0.1, value: 1.0e6 });
      expect(p.skippedCount).toBe(0);
    }
  });

  it("reports rows it could not use, with a reason", () => {
    const p = parseSpectrumFile("0.1 1.0\n0.2 1.0\n", "comma");
    expect(p.points).toHaveLength(0);
    expect(p.skippedCount).toBe(2);
    expect(p.skipped[0].reason).toContain("1 column");
    expect(p.skipped[0].line).toBe(1);
  });

  it("drops non-positive energies and empty cells rather than reading them as zero", () => {
    const p = parseSpectrumFile("0,1.0e6\n0.1,\n1.0,2.0\n", "comma");
    expect(p.points).toEqual([{ energy_mev: 1.0, value: 2.0 }]);
    expect(p.skippedCount).toBe(2);
  });

  it("counts headers and comments without calling them errors", () => {
    const p = parseSpectrumFile(COMMA, "comma");
    expect(p.commentLines).toBe(1);
    expect(p.skippedCount).toBe(0);
  });
});

describe("validation", () => {
  const parse = (t: string) => parseSpectrumFile(t, "auto");

  it("blocks a file with no usable rows", () => {
    const v = validateSpectrum(parseSpectrumFile(SPACE, "comma"), "fluence", "differential");
    expect(v.errors.join(" ")).toContain("no (energy, value) rows parsed");
  });

  it("blocks a single-point file", () => {
    const v = validateSpectrum(parse("1.0,2.0\n"), "fluence", "differential");
    expect(v.errors.join(" ")).toContain("only 1 point");
  });

  it("blocks an all-zero spectrum", () => {
    const v = validateSpectrum(parse("0.1,0\n1.0,0\n"), "fluence", "differential");
    expect(v.errors.join(" ")).toContain("every value is zero");
  });

  it("accepts a well-formed differential spectrum", () => {
    expect(validateSpectrum(parse(COMMA), "fluence", "differential").errors).toHaveLength(0);
  });

  it("warns when a rising spectrum is declared integral", () => {
    const rising = "0.1,1.0\n1.0,10.0\n10.0,100.0\n100.0,1000.0\n";
    const v = validateSpectrum(parse(rising), "fluence", "integral");
    expect(v.warnings.join(" ")).toContain("must fall");
  });

  it("warns about negative values", () => {
    const v = validateSpectrum(parse("0.1,1.0\n1.0,-2.0\n"), "fluence", "differential");
    expect(v.warnings.join(" ")).toContain("negative flux");
  });

  it("warns when energies look like they are not in MeV", () => {
    const kev = "1.0e-4,1.0\n2.0e-3,2.0\n";
    const v = validateSpectrum(parse(kev), "fluence", "differential");
    expect(v.warnings.join(" ")).toContain("MeV");
  });
});

describe("detectSpectrumUnits", () => {
  const rows = "\n0.1,1e9\n1,1e8\n10,1e6\n";

  it("reads a per-day differential flux in MeV from a quoted column header", () => {
    const d = detectSpectrumUnits(
      '"Energy (MeV)","Flux (1/cm2/MeV/day), worst-case GEO plasma, ECSS-E-ST-10-04C Table 8-1"' + rows,
    );
    expect(d).toMatchObject({ quantity: "flux", timeUnit: "days", form: "differential", energyUnit: "MeV" });
    expect(d.warnings).toEqual([]);
    expect(d.evidence).toHaveLength(3);
  });

  it("reads a fluence with no time base from a commented header", () => {
    const d = detectSpectrumUnits("#Electron Energy,Electron Fluence (cm2/MeV)" + rows);
    expect(d).toMatchObject({ quantity: "fluence", form: "differential", energyUnit: "MeV" });
    expect(d.timeUnit).toBeUndefined();
  });

  it("reads exponent notation, per second, in keV, and is not fooled by per steradian", () => {
    const d = detectSpectrumUnits("Energy [keV], Flux [cm^-2 s^-1 sr^-1 keV^-1]" + rows);
    expect(d).toMatchObject({ quantity: "flux", timeUnit: "seconds", form: "differential", energyUnit: "keV" });
    expect(d.warnings.join(" ")).toMatch(/per steradian/);
    const u = detectSpectrumUnits("# units: cm⁻² s⁻¹ MeV⁻¹\nE F" + "\n0.1 1e9\n1 1e8\n");
    expect(u).toMatchObject({ quantity: "flux", timeUnit: "seconds", energyUnit: "MeV" });
    // "/sr" alone is not a time base.
    expect(detectSpectrumUnits("E (MeV), J (/cm2/sr/MeV)" + rows).timeUnit).toBeUndefined();
  });

  it("reads an integral spectrum from the word or from an above-energy header", () => {
    expect(detectSpectrumUnits("Energy (MeV),Integral Flux (cm-2 s-1)" + rows).form).toBe("integral");
    expect(detectSpectrumUnits("Energy (MeV),Flux(>E) (/cm2/day)" + rows)).toMatchObject({
      form: "integral",
      timeUnit: "days",
    });
  });

  it("reads other time bases", () => {
    expect(detectSpectrumUnits("E (MeV),Flux (/cm2/MeV/yr)" + rows).timeUnit).toBe("years");
    expect(detectSpectrumUnits("E (MeV),Flux (#/cm2/MeV per hour)" + rows).timeUnit).toBe("hours");
    expect(detectSpectrumUnits("E (MeV),Flux (cm-2 MeV-1 min-1)" + rows).timeUnit).toBe("minutes");
  });

  it("warns instead of guessing a time base when a flux states none", () => {
    const d = detectSpectrumUnits("Energy (MeV),Differential Flux" + rows);
    expect(d.quantity).toBe("flux");
    expect(d.timeUnit).toBeUndefined();
    expect(d.warnings.join(" ")).toMatch(/no time base/);
  });

  it("flags per m², and a value per a different energy unit than the column", () => {
    expect(detectSpectrumUnits("E (MeV),Flux (m-2 s-1 MeV-1)" + rows).warnings.join(" ")).toMatch(/per m²/);
    expect(detectSpectrumUnits("E (MeV),Flux (/cm2/s/MeV)" + rows).warnings).toEqual([]);
    expect(detectSpectrumUnits("E (keV),Flux (/cm2/s/MeV)" + rows).warnings.join(" ")).toMatch(
      /energy column is in keV but the values are per MeV/,
    );
  });

  it("falls back to the file name, and sets nothing when the file says nothing", () => {
    const named = detectSpectrumUnits("0.1,1e9\n1,1e8\n", "550x53deg_e_fluence.csv");
    expect(named.quantity).toBe("fluence");
    expect(named.evidence.join(" ")).toMatch(/file name/);
    const blank = detectSpectrumUnits('"Energy (EU*)","Particle = proton_Depth in aluminum = 0"' + rows, "p.csv");
    expect(blank).toEqual({ evidence: [], warnings: [] });
  });
});

describe("energy unit in normalizeSpectrum", () => {
  const meta = (over: Partial<SpectrumSourceMeta>): SpectrumSourceMeta => ({
    ...defaultSpectrumMeta(),
    rawPoints: [
      { energy_mev: 100, value: 5 },
      { energy_mev: 1000, value: 1 },
    ],
    ...over,
  });

  it("converts keV energies to MeV and a per-keV density to per-MeV", () => {
    const { points } = normalizeSpectrum(meta({ energyUnit: "keV" }));
    expect(points.map((p) => p.energy_mev)).toEqual([0.1, 1]);
    expect(points.map((p) => p.value)).toEqual([5000, 1000]);
    // Absent means MeV: nothing moves.
    expect(normalizeSpectrum(meta({})).points[0]).toEqual({ energy_mev: 100, value: 5 });
  });

  it("converts only the energies of an integral spectrum, so the count is preserved", () => {
    const { points } = normalizeSpectrum(meta({ energyUnit: "keV", form: "integral" }));
    // 4 particles between 0.1 and 1 MeV: 4 / 0.9 per MeV.
    expect(points).toHaveLength(1);
    expect(points[0].value * 0.9).toBeCloseTo(4, 12);
  });
});

// The two files hold a 31.5-day total. Read as a flux per day, every dose
// from them is 31.5 times too high.
describe("the AP9 and AE9 spectra that come with SRTC", () => {
  it.each([["ap9_proton.txt", ap9], ["ae9_electron.txt", ae9]])("%s is read as a fluence", (name, text) => {
    const found = detectSpectrumUnits(text, name);
    expect(found.quantity).toBe("fluence");
    expect(found.timeUnit).toBeUndefined();
  });
});
