import { describe, expect, it } from "vitest";
import { formatBytes, imageType } from "./scriptConsole";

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
