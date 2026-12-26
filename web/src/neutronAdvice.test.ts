import { describe, expect, it } from "vitest";
import { neutronAdvice, neutronLevel, neutronsApply } from "./neutronAdvice";
import { depositedBySpecies } from "./spectra";

describe("neutron advice before an adjoint run", () => {
  it("changes level at 20 and 50 g/cm²", () => {
    expect([19.9, 20, 49.9, 50].map(neutronLevel)).toEqual([
      "none",
      "may_matter",
      "may_matter",
      "recommended",
    ]);
  });

  it("counts the detectors over the limit and lets the thickest decide", () => {
    const p = (name: string, thin: number) => ({ name, thin });
    expect(neutronAdvice([p("a", 3), p("b", 12)])).toBeNull();
    expect(neutronAdvice([])).toBeNull();
    const may = neutronAdvice([p("a", 3), p("b", 25), p("c", 30)])!;
    expect(may.level).toBe("may_matter");
    expect(may.text).toContain("2 of 3 detectors are behind more than 20 g/cm²");
    const strong = neutronAdvice([p("a", 3), p("b", 25), p("c", 80)])!;
    expect(strong.level).toBe("recommended");
    expect(strong.text).toContain("1 of 3 detectors is behind more than 50 g/cm²");
    expect(neutronAdvice([p("FC1", 25)])!.text).toMatch(/^FC1 is behind/);
  });

  it("asks for neutrons much sooner when displacement damage is scored", () => {
    const at = (thin: number) => neutronAdvice([{ name: "FC1", thin }], true);
    expect(at(4)).toBeNull();
    expect(at(8)!.level).toBe("recommended");
    expect(at(8)!.text).toContain("displacement damage");
  });

  it("applies only to an SRTC run with a proton environment", () => {
    expect(neutronsApply(["proton", "electron"], "srtc")).toBe(true);
    expect(neutronsApply(["electron"], "srtc")).toBe(false);
    expect(neutronsApply(["proton"], "geant4")).toBe(false);
  });

  it("leaves neutrons out of a dose split that did not calculate them", () => {
    const g = { n_electron: 1, n_photon: 1, n_hadron: 1, n_neutron: 1 };
    expect(depositedBySpecies([1, 2, 3, 0], g, false)).toEqual({ electron: 1, photon: 2, proton: 3 });
    expect(depositedBySpecies([1, 2, 3, 4], g)).toHaveProperty("neutron", 4);
  });
});
