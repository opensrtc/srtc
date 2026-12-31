import { describe, expect, it } from "vitest";
import { formatBytes, imageType, indentSelection } from "./scriptConsole";

describe("indentSelection", () => {
  it("pads a lone caret to the next stop of four", () => {
    expect(indentSelection("ab", 2, 2, false)).toEqual({ text: "ab  ", start: 4, end: 4 });
    expect(indentSelection("x\nabcd", 6, 6, false)).toEqual({ text: "x\nabcd    ", start: 10, end: 10 });
  });

  it("indents every selected line and keeps them selected", () => {
    const r = indentSelection("a\nb\nc", 0, 3, false);
    expect(r.text).toBe("    a\n    b\nc");
    expect(r.text.slice(r.start, r.end)).toBe("a\n    b");
  });

  it("leaves a line the selection only touches the start of", () => {
    expect(indentSelection("a\nb", 0, 2, false).text).toBe("    a\nb");
  });

  it("outdents by at most four spaces and never eats text", () => {
    expect(indentSelection("      a\n  b\nc", 0, 13, true).text).toBe("  a\nb\nc");
    expect(indentSelection("abc", 1, 1, true).text).toBe("abc");
  });
});

describe("formatBytes", () => {
  it("scales the unit", () => {
    expect(formatBytes(512)).toBe("512 B");
    expect(formatBytes(1234)).toBe("1.2 kB");
    expect(formatBytes(45_600_000)).toBe("46 MB");
  });
});

describe("imageType", () => {
  it("knows a picture by its extension", () => {
    expect(imageType("dose_map.PNG")).toBe("image/png");
    expect(imageType("dose.csv")).toBeNull();
  });
});
