import { describe, expect, it } from "vitest";
import { shiftDetectorKeys, shiftSelectedDetector } from "./detectorIds";

const mat = (slug: string) => ({ id: 1, name: slug, slug });

describe("shiftDetectorKeys", () => {
  it("drops the deleted detector and moves the ones above it down", () => {
    const assigned = { 1: mat("silicon"), 2: mat("germanium"), 3: mat("gaas") };
    expect(shiftDetectorKeys(assigned, 2)).toEqual({
      1: mat("silicon"),
      2: mat("gaas"),
    });
  });

  it("keeps a response material with its own detector, not with its old id", () => {
    // Detector 3 is the one made of germanium. After deleting detector 2 the
    // backend renumbers it to 2 — the material has to travel with it, or the
    // dose there is scored in silicon and nothing says so.
    const assigned = { 1: mat("silicon"), 2: mat("silicon"), 3: mat("germanium") };
    expect(shiftDetectorKeys(assigned, 2)[2]).toEqual(mat("germanium"));
  });

  it("leaves detectors below the deleted one alone", () => {
    const assigned = { 1: mat("silicon"), 5: mat("gaas") };
    expect(shiftDetectorKeys(assigned, 5)).toEqual({ 1: mat("silicon") });
  });

  it("is a no-op for an id that isn't in the map", () => {
    expect(shiftDetectorKeys({ 1: mat("silicon") }, 7)).toEqual({ 1: mat("silicon") });
  });
});

describe("shiftSelectedDetector", () => {
  it("clears the selection when its own detector is deleted", () => {
    expect(shiftSelectedDetector(2, 2)).toBeNull();
  });

  it("follows the selected detector to its new id", () => {
    expect(shiftSelectedDetector(4, 2)).toBe(3);
  });

  it("leaves a selection below the deleted detector where it is", () => {
    expect(shiftSelectedDetector(1, 2)).toBe(1);
  });

  it("stays empty when nothing is selected", () => {
    expect(shiftSelectedDetector(null, 2)).toBeNull();
  });
});
