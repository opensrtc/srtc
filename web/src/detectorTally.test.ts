import { createElement } from "react";
import { renderToStaticMarkup } from "react-dom/server";
import { describe, expect, it, vi } from "vitest";
import { ResultsPopup } from "./ResultsPopup";
import { spectrumUnit } from "./detectorTally";
import { missionScale } from "./spectrumUnits";

// The plot library needs a browser as soon as it is imported.
vi.mock("./SpectrumPlot", () => ({ SpectrumPlot: () => null }));

const surface = {
  detector_id: 2,
  detector_name: "scoring_surface",
  detector_type: "surface",
  dose: null,
  dose_unc: null,
  flux_total: 2,
  flux_total_unc: 0.5,
};
const volume = { ...surface, detector_id: 1, detector_name: "scoring_volume", detector_type: "volumetric" };
const html = (props: object) =>
  renderToStaticMarkup(createElement(ResultsPopup, { result: null, onClose: () => {}, ...props }));
const fiveDays = { scale: missionScale(["flux"], { value: 5, unit: "days" }), lines: [], rows: [], sources: [], figures: () => [] };

describe("a surface detector in the results", () => {
  it("is a count of particles over the mission, not a fluence (#170)", () => {
    const out = html({ result: { detectors: [surface] }, basis: fiveDays });
    expect(out).toContain("particles crossing the surface [count over 5 days]");
    expect(out).toContain("1.000e+1 ± 2.5e+0"); // ×5: a count per day adds up over the mission
    expect(out).not.toContain("mission fluence [");
    expect(out).not.toContain("/cm²");
  });

  it("leaves a volume detector a fluence", () => {
    const out = html({ result: { detectors: [volume] }, basis: fiveDays });
    expect(out).toContain("mission fluence [/cm² over 5 days]");
    expect(out).toContain("Track-length flux");
    expect(out).not.toContain("crossing");
  });

  it("is per source particle in a forward run", () => {
    expect(html({ result: { detectors: [surface] }, perSource: true })).toContain(
      "particles crossing the surface [count/source]",
    );
  });

  it("has nothing to show when adjoint histories crossed it", () => {
    const d = { ...surface, units: { flux: "adjoint weight crossing the surface" } };
    expect(html({ result: { detectors: [d] } })).not.toContain("crossing");
  });

  it("has a spectrum of crossings per MeV, not per cm²", () => {
    const d = { ...surface, spectrum_available: true };
    const out = html({ result: { detectors: [d] }, basis: fiveDays, jobId: "j" });
    expect(out).toContain("scoring_surface spectrum (particles crossing dN/dE, 5 days)");
    expect(spectrumUnit(surface, "/day")).toBe("crossings dN/dE [/MeV/day]");
    expect(spectrumUnit(volume, "/day")).toBe("dN/dE [/cm²/MeV/day]");
  });
});
