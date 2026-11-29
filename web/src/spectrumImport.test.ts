import { describe, expect, it } from "vitest";
import {
  parseSpectrumFile,
  sniffDelimiter,
  splitFields,
  validateSpectrum,
} from "./spectrumImport";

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
