import { describe, expect, it } from "vitest";
import type { RunSummary } from "../api";
import type { SourceSummary } from "../runBasis";
import type { RunRecord } from "../runRecord";
import type { GroupStructure } from "../spectra";
import { compactScene, injectReport, reportFileName } from "./reportHtml";
import {
  neutronNote,
  launchOf,
  raytraceSeries,
  spectraToFetch,
  summarizeLaunch,
  summaryFromResult,
  type LaunchMember,
} from "./runReport";

const src = (species: "proton" | "electron", quantity: "flux" | "fluence" = "flux"): SourceSummary => ({
  species,
  file: `${species}.dat`,
  quantity,
  form: "differential",
  timeUnit: "days",
  timeMultiplier: 1,
  energyUnit: "MeV",
  points: 10,
  eminMev: 0.1,
  emaxMev: 100,
});

const rec = (kind: RunRecord["kind"], label: string, extra: Partial<RunRecord> = {}): RunRecord => ({
  version: 1,
  kind,
  recordedAt: "2026-12-17T00:00:00Z",
  mission: null,
  duration: { value: 1, unit: "days" },
  sources: [src(label.includes("electron") ? "electron" : "proton")],
  engineBasis: "per_day",
  heavyIon: null,
  label,
  ...extra,
});

const run = (id: string, t: number, kind: RunSummary["kind"] = "adjoint_mc"): RunSummary => ({
  id,
  kind,
  created_unix: t,
  bytes: 1,
  file_count: 1,
});

const ONE_DAY = { value: 1, unit: "days" as const };

describe("launchOf", () => {
  it("takes every run with the anchor's batch id, and nothing else", () => {
    const runs = [
      { run: run("a", 100), record: rec("adjoint_point", "FC1 · proton.dat", { batch: "L1" }) },
      { run: run("b", 110), record: rec("adjoint_point", "FC2 · proton.dat", { batch: "L1" }) },
      { run: run("c", 120), record: rec("adjoint_point", "FC1 · proton.dat", { batch: "L2" }) },
      // A spectrum pass run an hour later still belongs to its launch.
      { run: run("d", 3700), record: rec("forward_tracks", "spectrum pass · proton.dat", { batch: "L1" }) },
    ];
    expect(launchOf("b", runs)).toEqual(["a", "b", "d"]);
    expect(launchOf("c", runs)).toEqual(["c"]);
  });

  it("groups an old launch by neighbours and stops where a label repeats", () => {
    const runs = [
      { run: run("a1", 100), record: rec("adjoint_point", "FC1 · proton.dat") },
      { run: run("a2", 117), record: rec("adjoint_point", "FC1 · electron.dat") },
      { run: run("a3", 134), record: rec("adjoint_point", "FC2 · proton.dat") },
      // The same set-up launched again: FC1 · proton repeats.
      { run: run("b1", 151), record: rec("adjoint_point", "FC1 · proton.dat") },
      { run: run("b2", 168), record: rec("adjoint_point", "FC1 · electron.dat") },
    ];
    expect(launchOf("a2", runs)).toEqual(["a1", "a2", "a3"]);
    expect(launchOf("b2", runs)).toEqual(["b1", "b2"]);
  });

  it("stops an old launch at a long gap, another kind or another mission", () => {
    const runs = [
      { run: run("a", 100), record: rec("adjoint_point", "FC1 · proton.dat") },
      { run: run("far", 100 + 3600), record: rec("adjoint_point", "FC2 · proton.dat") },
      { run: run("rt", 99), record: rec("raytrace", "FC3 · proton") },
      {
        run: run("other", 101),
        record: rec("adjoint_point", "FC4 · proton.dat", { duration: { value: 2, unit: "years" } }),
      },
    ];
    expect(launchOf("a", runs)).toEqual(["a"]);
  });

  it("leaves a run with no record on its own", () => {
    const runs = [
      { run: run("a", 100), record: null },
      { run: run("b", 110), record: rec("adjoint_point", "FC1 · proton.dat") },
    ];
    expect(launchOf("a", runs)).toEqual(["a"]);
  });
});

// Two coupled blocks of two groups each (electron, photon), then protons.
const groups: GroupStructure = {
  energy_mev: [1, 2, 1, 2, 10, 20],
  width_mev: [1, 1, 1, 1, 10, 10],
  n_electron: 2,
  n_photon: 2,
  n_hadron: 2,
  n_neutron: 0,
};

/** A point-adjoint dose pass: only `name` scores, with this adjoint spectrum. */
const dosePass = (name: string, adjoint: number[], unc = 0.1) => ({
  groups,
  adjoint_spectrum: adjoint,
  detectors: ["FC1", "FC2"].map((n, i) => ({
    detector_id: i + 4,
    detector_name: n,
    detector_type: "point",
    dose: n === name ? adjoint.reduce((a, b) => a + b, 0) : null,
    dose_unc: n === name ? unc : null,
  })),
});

describe("summarizeLaunch, point adjoint", () => {
  const members: LaunchMember[] = [
    { run: run("p1", 100), record: rec("adjoint_point", "FC1 · proton.dat"), result: dosePass("FC1", [0, 0, 0, 0, 2, 1]) },
    { run: run("e1", 110), record: rec("adjoint_point", "FC1 · electron.dat"), result: dosePass("FC1", [3, 1, 1, 0, 0, 0]) },
    { run: run("p2", 120), record: rec("adjoint_point", "FC2 · proton.dat"), result: dosePass("FC2", [0, 0, 0, 0, 1, 0]) },
  ];

  it("sums each detector over its source passes, as the Adjoint tab does", () => {
    const { summary } = summarizeLaunch(members, new Map(), ONE_DAY);
    const fc1 = summary.detectors.find((d) => d.name === "FC1")!;
    expect(fc1.dose).toBeCloseTo(8);
    expect(fc1.unc).toBeCloseTo(Math.sqrt(0.02));
    expect(fc1.bySource).toEqual({ proton: 3, electron: 5 });
    expect(fc1.byDeposit).toEqual({ proton: 3, electron: 4, photon: 1 });
    expect(summary.detectors.map((d) => d.name)).toEqual(["FC1", "FC2"]);
  });

  it("scales a per-day result to the mission, and says so", () => {
    const { summary } = summarizeLaunch(members, new Map(), { value: 10, unit: "days" });
    expect(summary.detectors[0].dose).toBeCloseTo(80);
    expect(summary.doseUnit).toBe("rad over 10 days");
    expect(summary.perTime).toBe(" over 10 days");
  });

  it("explains a missing spectrum instead of drawing nothing", () => {
    const { summary } = summarizeLaunch(members, new Map(), ONE_DAY);
    expect(summary.detectors[0].spectrum).toEqual([]);
    expect(summary.detectors[0].spectrumNote).toMatch(/extra forward pass/);
    expect(spectraToFetch(members)).toEqual([]);
  });

  it("takes the spectrum from the spectrum passes, summed over sources", () => {
    const pass = (id: string, label: string) => ({
      run: run(id, 200),
      record: rec("forward_tracks", label),
      result: {
        groups,
        detectors: ["FC1", "FC2"].map((n, i) => ({
          detector_id: i + 4,
          detector_name: n,
          detector_type: "point",
          spectrum_available: true,
        })),
      },
    });
    const all = [...members, pass("sp", "spectrum pass · proton.dat"), pass("se", "spectrum pass · electron.dat")];
    expect(spectraToFetch(all)).toEqual([
      { runId: "sp", detectorIds: [4, 5] },
      { runId: "se", detectorIds: [4, 5] },
    ]);
    const spectra = new Map([
      ["sp", new Map([[4, [0, 0, 0, 0, 5, 5]]])],
      ["se", new Map([[4, [2, 2, 0, 0, 0, 0]]])],
    ]);
    const { summary } = summarizeLaunch(all, spectra, ONE_DAY);
    const fc1 = summary.detectors.find((d) => d.name === "FC1")!;
    const proton = fc1.spectrum!.find((s) => s.label === "proton")!;
    // Per-group fluence ÷ width: 5 / 10.
    expect(proton.points).toEqual([
      [10, 0.5],
      [20, 0.5],
    ]);
    expect(fc1.spectrum!.map((s) => s.label).sort()).toEqual(["electron", "proton"]);
    // FC2 was fetched from neither pass here.
    expect(summary.detectors.find((d) => d.name === "FC2")!.spectrumNote).toBeTruthy();
  });

  it("states a run that recorded no sources as the engine wrote it", () => {
    const old = members.map((m) => ({ ...m, record: null }));
    const { summary } = summarizeLaunch(old, new Map(), { value: 10, unit: "days" });
    expect(summary.notes.join(" ")).toMatch(/before the viewer recorded its sources/);
    // No mission factor without a record: the single folder's own figure.
    expect(summary.detectors.every((d) => d.dose === null || d.dose < 10)).toBe(true);
  });
});

describe("summarizeLaunch, surface-coupled", () => {
  const det = (id: number, name: string, type: string) => ({
    detector_id: id,
    detector_name: name,
    detector_type: type,
    dose: null,
    spectrum_available: true,
  });
  const member: LaunchMember = {
    run: run("s", 100),
    record: rec("adjoint_mc", "surface-coupled · chip"),
    result: {
      groups,
      warnings: ["only 12 histories per (group × angle) cell"],
      detectors: [det(1, "volume", "volumetric"), det(2, "surface", "surface")],
    },
  };
  const spectra = new Map([["s", new Map([1, 2].map((id) => [id, [0, 0, 0, 0, 5, 5]]))]]);

  it("gives the surface's spectrum as a count, and shows the run's warnings", () => {
    const { summary } = summarizeLaunch([member], spectra, { value: 10, unit: "days" });
    expect(summary.spectrumUnit).toBe("dN/dE [/cm²/MeV over 10 days]");
    expect(summary.detectors.map((d) => d.spectrumUnit)).toEqual([
      undefined,
      "crossings dN/dE [/MeV over 10 days]",
    ]);
    expect(summary.detectors[1].spectrum!.length).toBeGreaterThan(0);
    expect(summary.warnings).toEqual(["only 12 histories per (group × angle) cell"]);
  });
});

describe("summarizeLaunch, raytrace", () => {
  const bins = { bin_low_MeV: [1, 10], bin_high_MeV: [10, 100], fluence: [9, 90] };
  const members: LaunchMember[] = [
    {
      run: run("rp", 100, "raytrace"),
      record: rec("raytrace", "FC1 · proton"),
      result: { dose_rad_day: 2, dose_proton: 2, spectra: [{ particle: "proton", ...bins }] },
    },
    {
      run: run("re", 110, "raytrace"),
      record: rec("raytrace", "FC1 · electron"),
      result: {
        dose_rad_day: 6,
        dose_electron: 5,
        dose_photon: 1,
        spectra: [
          { particle: "electron", ...bins },
          { particle: "photon", ...bins },
        ],
      },
    },
  ];

  it("sums the particle passes of a detector and keeps the particle split", () => {
    const { summary, run: info } = summarizeLaunch(members, new Map(), ONE_DAY);
    expect(summary.heading).toBe("Raytrace");
    expect(summary.detectors).toHaveLength(1);
    const d = summary.detectors[0];
    expect(d.dose).toBe(8);
    expect(d.byParticle).toEqual({ proton: 2, electron: 5, photon: 1 });
    expect(d.bySource).toEqual({ proton: 2, electron: 6 });
    expect(d.spectrum!.map((s) => s.label)).toEqual(["proton", "electron", "photon"]);
    expect(info.ids).toEqual(["rp", "re"]);
    expect(info.sources.join("\n")).toMatch(/proton\.dat/);
    expect(info.sources.join("\n")).toMatch(/electron\.dat/);
  });
});

describe("summarizeLaunch, raytrace with one job for every source", () => {
  const bins = { bin_low_MeV: [1, 10], bin_high_MeV: [10, 100], fluence: [9, 90] };
  const members: LaunchMember[] = [
    {
      run: run("rc", 100, "raytrace"),
      record: rec("raytrace", "FC1 · proton+electron", { sources: [src("proton"), src("electron")] }),
      result: {
        dose_rad_day: 8,
        dose_proton: 2,
        dose_electron: 5,
        dose_photon: 1,
        spectra: [
          { particle: "proton", ...bins },
          { particle: "electron", ...bins },
          { particle: "photon", ...bins },
        ],
      },
    },
  ];

  it("reports the detector under its own name with both sources listed", () => {
    const { summary, run: info } = summarizeLaunch(members, new Map(), ONE_DAY);
    expect(summary.detectors).toHaveLength(1);
    const d = summary.detectors[0];
    expect(d.name).toBe("FC1");
    expect(d.dose).toBe(8);
    expect(d.byParticle).toEqual({ proton: 2, electron: 5, photon: 1 });
    // One trace carries both sources: no per-source split to state.
    expect(d.bySource).toEqual({ "proton + electron": 8 });
    expect(d.spectrum!.map((s) => s.label)).toEqual(["proton", "electron", "photon"]);
    expect(info.sources.join("\n")).toMatch(/proton\.dat/);
    expect(info.sources.join("\n")).toMatch(/electron\.dat/);
  });
});

describe("raytraceSeries", () => {
  it("divides the per-bin fluence by the bin width and sums repeated particles", () => {
    const s = { particle: "photon", bin_low_MeV: [1], bin_high_MeV: [3], fluence: [4] };
    const two = { particle: "photon", bin_low_MeV: [1, 3], bin_high_MeV: [3, 5], fluence: [4, 2] };
    expect(raytraceSeries([two, { ...two }], 1)[0].points).toEqual([
      [Math.sqrt(3), 4],
      [Math.sqrt(15), 2],
    ]);
    // One point is not a line.
    expect(raytraceSeries([s], 1)).toEqual([]);
    // The same particle from two passes on different bins: two lines, each named.
    const other = { ...two, bin_low_MeV: [2, 4], bin_high_MeV: [4, 6] };
    expect(
      raytraceSeries([{ ...two, source: "electron" }, { ...other, source: "proton" }], 1).map((x) => x.label),
    ).toEqual(["photon (electron source)", "photon (proton source)"]);
  });
});

describe("summaryFromResult", () => {
  it("rolls the live result's per-source doses up by species", () => {
    const s = summaryFromResult(
      {
        detectors: [
          {
            detector_name: "FC1",
            detector_type: "point",
            dose: 3,
            dose_unc: 0.3,
            per_source: [
              { label: "a", species: "proton", dose: 1 },
              { label: "b", species: "proton", dose: 1.5 },
              { label: "c", species: "electron", dose: 0.5 },
            ],
          },
        ],
      },
      { doseUnit: "rad/day", doseLabel: "dose rate", perTime: "/day", basis: [] },
      "Adjoint MC",
    )!;
    expect(s.detectors[0].bySource).toEqual({ proton: 2.5, electron: 0.5 });
    expect(summaryFromResult({ detectors: [] }, undefined, "x")).toBeNull();
  });
});

describe("report file", () => {
  it("injects the data where the placeholder was, without $-pattern expansion", () => {
    const tmpl = '<script>window.__REPORT_DATA__ = "__SRTC_REPORT_DATA__";</script>';
    const html = injectReport(tmpl, {
      title: "a $& b </script>",
      generated: "x",
      renderModes: {},
    });
    expect(html).toContain('"a $& b \\u003c/script>"');
    expect(html).not.toContain("__SRTC_REPORT_DATA__");
  });

  it("rounds mesh vertices and normals, and leaves everything else alone", () => {
    const scene = {
      bounds: [
        [0, 0, 0],
        [1, 1, 1],
      ],
      regions: [
        { id: 1, render: { type: "mesh", positions: [-0.081714354, 0, 12.345678], normals: [0.70710677, 0], indices: [0, 1, 2] } },
        { id: 2, render: { type: "primitive", primitive: { kind: "sphere", center: [0.123456789, 0, 0], radius: 1 } } },
      ],
    };
    const c = compactScene(scene) as typeof scene;
    expect(c.regions[0].render.positions).toEqual([-0.081714, 0, 12.346]);
    expect(c.regions[0].render.normals).toEqual([0.707, 0]);
    expect(c.regions[0].render.indices).toEqual([0, 1, 2]);
    expect(c.regions[1]).toBe(scene.regions[1]);
    // The caller's scene is not modified.
    expect(scene.regions[0].render.positions?.[0]).toBe(-0.081714354);
  });

  it("names the file after its run, safely", () => {
    const n = reportFileName("Raytrace / FC1", new Date("2026-12-17T10:31:05Z"));
    expect(n).toBe("srtc_report_Raytrace_FC1_2026-12-17-10-31-05.html");
  });
});

describe("neutrons in an adjoint report", () => {
  it("says whether they were included, and nothing when no run says", () => {
    expect(neutronNote([{ adjoint_neutrons: false }])).toContain("not included");
    expect(neutronNote([{ adjoint_neutrons: true }])).toBe("Neutrons: included.");
    expect(neutronNote([{}, null])).toBeNull();
  });
});
