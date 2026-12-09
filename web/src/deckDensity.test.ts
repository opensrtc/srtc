import { describe, expect, it } from "vitest";
import { signLegacyCellDensities } from "./deckDensity";

describe("signLegacyCellDensities", () => {
  it("re-signs positive cell densities and nothing else", () => {
    const deck = [
      "c SRTC geometry authored in the web viewer",
      "1 SO 5",
      "2 RPP -1 1 -2 2 -3 3",
      "10 182 2.6989 -1 imp=1.0 $ shell 2.5 thick",
      "20 88 2.33   1 -2 imp=1.0",
      "30 0 2 imp=0.0",
      "FC2 TYPE SURFACE surf_id=2",
    ].join("\n");
    expect(signLegacyCellDensities(deck).split("\n")).toEqual([
      "c SRTC geometry authored in the web viewer",
      "1 SO 5",
      "2 RPP -1 1 -2 2 -3 3",
      "10 182 -2.6989 -1 imp=1.0 $ shell 2.5 thick",
      "20 88 -2.33   1 -2 imp=1.0",
      "30 0 2 imp=0.0",
      "FC2 TYPE SURFACE surf_id=2",
    ]);
  });

  it("leaves a density that is already negative", () => {
    const deck = "10 182 -2.6989 -1 imp=1.0\n20 1 -1e-3 1 -2 imp=1.0";
    expect(signLegacyCellDensities(deck)).toBe(deck);
  });
});
