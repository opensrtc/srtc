import { useEffect, useMemo, useState } from "react";
import {
  awaitJob,
  DetectorDoseRow,
  DetectorSpectrumRow,
  listCurvesWithSources,
  PointDetector,
  RaytraceSpectrum,
  SceneModel,
  SpectrumPoint,
  startRaytrace,
  traceRays,
  UserShape,
} from "./api";
import { CollapsibleSection } from "./CollapsibleSection";
import { AUTO_CURVE, CurveSelect } from "./CurveSelect";
import {
  CURVE_GEOMETRY,
  curveMismatch,
  environmentKey,
  matchingCurve,
  type CurveRecord,
} from "./curveSource";
import { DetectorChecklist, usePointDetectorSelection } from "./DetectorChecklist";
import type { HeavyIonSelection } from "./HeavyIonPanel";
import { OutputExport } from "./OutputExport";
import { ProgressBar } from "./ProgressBar";
import { RunProblems } from "./RunProblems";
import { DetectorMaterialMap, deckMaterialWarnings, runProblems, shieldingVerdict } from "./runValidation";
import { SpectrumPlot } from "./SpectrumPlot";
import { SpectrumViewer } from "./SpectrumViewer";
import { newBatchId, recordRun } from "./runRecord";
import type { RawSpectrum } from "./spectra";
import { curveDoseUnit, missionScaleForRate, type MissionScale, type Species } from "./spectrumUnits";
import { describeRunBasis, type RunBasis } from "./runBasis";
import { RunBasisBlock } from "./RunBasisBlock";
import type { NormalizedSpectrumSource, SpectrumTimeUnit } from "./spectrumUnits";
import { curveNameFor, type DoseDepthSettings } from "./TransportTab";
import { usePersisted } from "./usePersisted";

const PARTICLE_COLOR: Record<string, string> = {
  proton: "#ff6b6b",
  neutron: "#ffd166",
  electron: "#4ea1ff",
  photon: "#b085f5",
};

// The engine's raytrace spectra are BIN-INTEGRATED: particles/cm² in each
// energy bin (`RayResult::spectra` in src/raytrace/deterministic.rs), not per
// MeV. Plotting them as dN/dE needs the bin width divided out; without it a
// curve on a log grid is high by the bin width, which grows with energy.
function binned(s: RaytraceSpectrum) {
  return s.bin_low_MeV
    .map((lo, i) => {
      const hi = s.bin_high_MeV[i];
      return { e: Math.sqrt(lo * hi), w: hi - lo, v: s.fluence[i] };
    })
    .filter((b) => b.e > 0 && b.w > 0 && b.v > 0);
}

// dN/dE plot points at the geometric-mean energy of each bin, empty bins dropped.
export function toPlotSeries(spectra: RaytraceSpectrum[]) {
  return spectra
    .map((s) => ({
      label: s.particle,
      color: PARTICLE_COLOR[s.particle] ?? "#9aa7b4",
      points: binned(s).map((b) => [b.e, b.v / b.w] as [number, number]),
    }))
    .filter((s) => s.points.length > 1);
}

// The same spectra for the viewer, kept per bin with the widths: its
// differential view divides by them and its integral view sums the bins.
export function toRawSpectrum(spectra: RaytraceSpectrum[]): RawSpectrum[] {
  return spectra
    .map((s) => {
      const bins = binned(s);
      return {
        label: s.particle,
        color: PARTICLE_COLOR[s.particle] ?? "#9aa7b4",
        energy: bins.map((b) => b.e),
        value: bins.map((b) => b.v),
        width: bins.map((b) => b.w),
        grouped: true,
      };
    })
    .filter((s) => s.energy.length > 1);
}

// Interpolated per-particle spectra at one detector (energy midpoint vs fluence),
// expandable into the large SpectrumViewer like the Environment-tab plots.
function DetectorSpectra({
  name,
  spectra: engineSpectra,
  scale,
  perTime,
  mission,
}: {
  name: string;
  spectra: RaytraceSpectrum[];
  /// Engine value → shown value: mission days for a flux-sourced run.
  scale: number;
  /// Time part of the fluence unit after `scale`: "/day" or "".
  perTime: string;
  mission?: MissionScale;
}) {
  const [expand, setExpand] = useState(false);
  const word = mission?.applied ? "mission fluence" : perTime === "/day" ? "flux" : "fluence";
  const spectra = useMemo(
    () =>
      scale === 1
        ? engineSpectra
        : engineSpectra.map((s) => ({ ...s, fluence: s.fluence.map((v) => v * scale) })),
    [engineSpectra, scale],
  );
  const series = toPlotSeries(spectra);
  if (series.length === 0) return null;
  return (
    <div style={{ marginTop: 6 }}>
      <div className="row" style={{ justifyContent: "space-between", alignItems: "center" }}>
        <span className="rayhint">
          {word} spectrum @ {name}
          {mission?.applied ? ` (${mission.span})` : ""}
        </span>
        <button className="chip" title="expand into a large viewer" onClick={() => setExpand(true)}>
          ⤢ expand
        </button>
      </div>
      <SpectrumPlot width={232} height={150} xLabel="Energy [MeV]" yLabel={`dN/dE [/cm²/MeV${mission?.applied ? "" : perTime}]`} series={series} />
      {expand && (
        <SpectrumViewer
          title={`Spectrum @ ${name}`}
          series={toRawSpectrum(mission?.applied ? engineSpectra : spectra)}
          perTime={perTime}
          mission={mission}
          onClose={() => setExpand(false)}
        />
      )}
    </div>
  );
}

export type BaseSource = { path?: string; deck_text?: string } | null;

interface Props {
  base: BaseSource;
  shapes: UserShape[];
  detectors: PointDetector[];
  scene: SceneModel | null;
  detectorMaterials: DetectorMaterialMap;
  proton: SpectrumPoint[];
  electron: SpectrumPoint[];
  /** Heavy-ion environment selected on the Environment tab, if any. */
  heavyIon: HeavyIonSelection | null;
  /** Every loaded source. The raytrace transports the FIRST of each species. */
  sources: Record<Species, NormalizedSpectrumSource[]>;
  /** Loaded mission profile's name, if any. */
  missionName: string | null;
  /** Mission duration: a flux-sourced result is shown as the total over it. */
  duration: { value: number; unit: SpectrumTimeUnit };
  /** The applied mission's dose-depth settings — scopes the curve picker to it. */
  doseDepth: DoseDepthSettings;
  onReport?: (r: { particle: string; curve: string; rows: Row[]; doseLabel: string; perTime: string; basis: string[] }) => void;
}

interface Row {
  name: string;
  dose: number;
  unit: string;
  meanDepth: number;
  nRays: number;
  /** Curve-lookup dose alongside a deterministic run (cross-check). */
  curveDose?: number;
  /** Whether the cross-check curve is itself a rate (its total column says
   *  rad/day). It is scaled and labelled by that, not by the run's sources: the
   *  curve is a saved file and can be on the other basis. */
  curveRate?: boolean;
  /** The curve's dose column label, e.g. "dose (rad/day)" or "dose (Gy)". */
  curveLabel?: string;
  /** The curve is a 1D solid sphere (from its record; unknown for older files). */
  curveSolidSphere?: boolean;
  /** Heavy-ion contribution to `dose`, when ions were transported. */
  ionDose?: number;
  spectra?: RaytraceSpectrum[];
}

export function RaytraceTab({
  base,
  shapes,
  detectors,
  scene,
  detectorMaterials,
  proton,
  electron,
  heavyIon,
  sources,
  missionName,
  duration,
  doseDepth,
  onReport,
}: Props) {
  const [curves, setCurves] = useState<string[]>([]);
  // Run-config knobs persist across an accidental refresh (localStorage) —
  // never the run results (busy/status/rows/prog stay plain useState below).
  const [curveSources, setCurveSources] = useState<Record<string, CurveRecord>>({});
  // `auto`, a curve name, or "" for none. A new key: the old one held the shipped
  // OLTARIS curve in every browser that had opened this tab.
  const [curveChoice, setCurveChoice] = usePersisted("srtc.raytrace.curveChoice", AUTO_CURVE);
  const [particle, setParticle] = usePersisted<"proton" | "electron">(
    "srtc.raytrace.particle",
    "proton",
  );
  // A mission dose is generally both species together (mirrors the Environment
  // tab's dose-depth curve, which sums proton + electron by default). On by
  // default whenever both are loaded; the particle dropdown below only matters
  // when this is off, or only one species has a spectrum.
  const [combine, setCombine] = usePersisted("srtc.raytrace.combine", true);
  const [nAz, setNAz] = usePersisted("srtc.raytrace.nAz", 72);
  const [nPol, setNPol] = usePersisted("srtc.raytrace.nPol", 36);
  const [depthMm, setDepthMm] = usePersisted("srtc.raytrace.depthMm", true);
  // The raytrace always transports through each ray's own materials (per-material
  // range/attenuation tables); the curve-lookup dose method is gone.
  const deterministic = true;
  // Heavy ions ride the FIRST species pass as extra SPECTRUM blocks, so a whole
  // GCR environment costs one job rather than one per species. Deterministic-only,
  // because this is what transports them per ray; in curve mode the ion dose has to
  // come from the curve itself (generate one with the ion leg on the Transport tab —
  // its heavy_ion column sits inside the total the curve estimator reads).
  const [withIons, setWithIons] = usePersisted("srtc.raytrace.withIons", true);
  const ionsAvailable = (heavyIon?.species.length ?? 0) > 0;
  const ionsOn = withIons && ionsAvailable && deterministic;
  const [busy, setBusy] = useState(false);
  const [status, setStatus] = useState<string | null>(null);
  const [rows, setRows] = useState<Row[]>([]);
  // The basis as it stood when the rows on screen were computed: they must keep
  // describing the spectra they came from if the Environment tab changes after.
  const [ranBasis, setRanBasis] = useState<RunBasis | null>(null);
  const [prog, setProg] = useState<{ done: number; total: number; name: string } | null>(null);

  useEffect(() => {
    listCurvesWithSources()
      .then((c) => {
        setCurves(c.curves);
        setCurveSources(c.sources);
      })
      .catch(() => undefined);
  }, []);

  const pointDetectors = useMemo(
    () =>
      (scene?.detectors.filter((d) => d.kind === "point") ?? []) as Extract<
        SceneModel["detectors"][number],
        { kind: "point" }
      >[],
    [scene],
  );
  const sel = usePointDetectorSelection(pointDetectors);

  // Blocking pre-run problems (scene-only). The shielding-mass check needs a ray cast,
  // so it runs at Run time inside runAll.
  const problems = useMemo(
    () => runProblems({ scene, shapes, selectedIds: sel.selected, detectorMaterials }),
    [scene, shapes, sel.selected, detectorMaterials],
  );
  // Both species together whenever combine is on and both are loaded; falls
  // back to the single dropdown selection otherwise.
  const speciesToRun = useMemo<("proton" | "electron")[]>(() => {
    if (combine) {
      const list: ("proton" | "electron")[] = [];
      if (proton.length >= 2) list.push("proton");
      if (electron.length >= 2) list.push("electron");
      if (list.length > 0) return list;
    }
    return [particle];
  }, [combine, proton, electron, particle]);
  const bothLoaded = proton.length >= 2 && electron.length >= 2;
  // The curve beside the dose: the one made from exactly what this run
  // transports, unless the user picked one.
  const curveNeed = useMemo(
    () => ({
      environment: environmentKey(
        speciesToRun
          .map((species) => ({ species, points: species === "proton" ? proton : electron }))
          .filter((s) => s.points.length >= 2),
        ionsOn ? heavyIon : null,
      ),
      detectorMaterials: [...sel.selected].map((id) => detectorMaterials[id]?.slug ?? "silicon"),
    }),
    [speciesToRun, proton, electron, ionsOn, heavyIon, sel.selected, detectorMaterials],
  );
  const autoCurve = useMemo(
    () => matchingCurve(curves, curveSources, curveNeed, curveNameFor(doseDepth)),
    [curves, curveSources, curveNeed, doseDepth],
  );
  const curve = curveChoice === AUTO_CURVE ? autoCurve : curveChoice;
  const curveProblem =
    curve && curves.includes(curve) ? curveMismatch(curveSources[curve], curveNeed) : null;
  // What the doses below are doses of. The raytrace reads `proton` / `electron`,
  // which are the first loaded source of each species, so that is what is named.
  const liveBasis = useMemo(
    () =>
      describeRunBasis({
        sources: Object.fromEntries(speciesToRun.map((sp) => [sp, sources[sp].slice(0, 1)])),
        heavyIon: ionsOn
          ? {
              file: heavyIon!.file,
              nSpecies: heavyIon!.species.length,
              minEnergyMevPerNucleon: heavyIon!.minEnergyMevPerNucleon,
            }
          : null,
        missionName,
        duration,
      }),
    [speciesToRun, sources, ionsOn, heavyIon, missionName, duration],
  );
  const basis = ranBasis ?? liveBasis;
  // Rows hold the engine's per-day figures; `k` turns them into what is shown
  // (the mission total for flux sources, see `missionScale`).
  const k = basis.scale.factor;
  const curveScale = useMemo(
    () => missionScaleForRate(rows.find((r) => r.curveRate !== undefined)?.curveRate ?? false, duration),
    [rows, duration],
  );
  const doseUnit = useMemo(
    () => ({ unit: basis.scale.doseUnit, title: basis.scale.title, label: basis.scale.doseLabel }),
    [basis],
  );
  const figuresFor = basis.figures;
  const figureHeads = useMemo(() => figuresFor(1), [figuresFor]);

  // Full reason list for the run button: shared scene problems plus the
  // mode-specific input requirements, so a blocked button always says why.
  const blockers = useMemo(
    () => [
      ...problems,
      ...(deterministic || curve
        ? []
        : ["No dose-depth curve selected — pick one above (create curves from the Environment tab)."]),
      ...(deterministic && speciesToRun.every((sp) => (sp === "proton" ? proton : electron).length < 2)
        ? [
            `No ${speciesToRun.join("/")} source spectrum — set one on the Environment tab (deterministic transport propagates it).`,
          ]
        : []),
    ],
    [problems, curve, deterministic, speciesToRun, proton, electron],
  );
  const warnings = useMemo(() => deckMaterialWarnings(scene), [scene]);

  const runAll = async () => {
    setBusy(true);
    setStatus(null);
    setRows([]);
    setRanBasis(liveBasis);
    try {
      const chosen = pointDetectors.filter((d) => sel.selected.has(d.id));
      if (chosen.length === 0) throw new Error("select at least one detector");

      // Shielding-mass gate: cast 4π from each detector and refuse to run any that sit
      // in open vacuum (no material in any direction). Warnings (not fully enclosed) are
      // surfaced but don't block.
      setStatus("checking detector shielding…");
      const blocks: string[] = [];
      const warns: string[] = [];
      for (const d of chosen) {
        const rays = await traceRays({ ...(base ?? {}), shapes, origin: d.position, n_rays: 400 });
        const v = shieldingVerdict(d.name, rays);
        if (v.blocked) blocks.push(v.blocked);
        if (v.warning) warns.push(v.warning);
      }
      if (blocks.length > 0) throw new Error(blocks.join(" "));

      const out: Row[] = [];
      // Every pass of this launch shares one id (see runRecord.ts `batch`).
      const batch = newBatchId();
      // ONE job per detector carries every source: the engine traces the ray
      // fan once and propagates all of them along each unique material stack.
      // A job per species traced the same fan again for each.
      const lightSpecies = speciesToRun.filter(
        (sp) => (sp === "proton" ? proton : electron).length >= 2,
      );
      const primary = lightSpecies[0] ?? speciesToRun[0];
      const spectrumOf = (sp: string) => (sp === "proton" ? proton : electron);
      const speciesLabel = (lightSpecies.length > 0 ? lightSpecies : [primary]).join("+");
      for (let i = 0; i < chosen.length; i++) {
        const d = chosen[i];
        let dose = 0;
        let curveDose: number | undefined;
        let curveRate: boolean | undefined;
        let curveLabel: string | undefined;
        let unit = "";
        let meanDepth = 0;
        let nRays = 0;
        let ionDose: number | undefined;
        const spectraByParticle = new Map<string, RaytraceSpectrum>();
        setProg({ done: i, total: chosen.length, name: `${d.name} · ${speciesLabel}` });
        setStatus(
          `raytrace @ ${d.name} (${speciesLabel}${ionsOn ? ` + ${heavyIon!.species.length} ions` : ""})…`,
        );
        const id = await startRaytrace({
          ...(base ?? {}),
          shapes,
          detectors,
          particle: primary,
          spectrum: spectrumOf(primary),
          extra_sources: [
            ...lightSpecies.slice(1).map((sp) => ({
              particle: sp,
              spectrum: spectrumOf(sp).map((p) => ({ energy_mev: p.energy_mev, value: p.value })),
            })),
            ...(ionsOn
              ? heavyIon!.species.map((s) => ({
                  particle: "ion",
                  z: s.z,
                  a: s.a,
                  spectrum: s.points.map((p) => ({
                    energy_mev: p.energy_mev,
                    value: p.value,
                  })),
                }))
              : []),
          ],
          // Heavy-ion tracking cut, from the Environment tab — the same number
          // the Transport tab's curve leg uses, so a curve-mode cross-check
          // and the per-ray transport agree on which ions exist.
          ion_min_energy_mev_per_nucleon: heavyIon?.minEnergyMevPerNucleon,
          curve,
          detector: d.position,
          detector_material: detectorMaterials[d.id]?.slug,
          n_azimuth: nAz,
          n_polar: nPol,
          depth_in_mm: depthMm,
          deterministic,
        });
        void recordRun(id, "raytrace", {
          species: lightSpecies.length > 0 ? lightSpecies : [primary],
          heavyIon: ionsOn
            ? {
                file: heavyIon!.file,
                nSpecies: heavyIon!.species.length,
                minEnergyMevPerNucleon: heavyIon!.minEnergyMevPerNucleon,
              }
            : null,
          curve: curve || undefined,
          label: `${d.name} · ${speciesLabel}`,
          batch,
        });
        const r = await awaitJob(id);
        dose = Number(r?.dose_rad_day) || 0;
        const idose = Number(r?.dose_ion);
        if (Number.isFinite(idose) && idose > 0) ionDose = idose;
        const cd = Number(r?.curve_dose_rad_day);
        if (Number.isFinite(cd)) {
          curveDose = cd;
          curveLabel = String(r?.curve_dose_unit ?? "");
          curveRate = /\/day/.test(curveLabel);
        }
        unit = r?.dose_unit || unit;
        meanDepth = Number(r?.mean_depth_g_cm2) || meanDepth;
        nRays = r?.n_rays ?? nRays;
        // One spectrum per particle AT the detector, summed over the sources
        // that made it (photons from the electrons and from the protons).
        for (const s of (r?.spectra as RaytraceSpectrum[] | undefined) ?? []) {
          spectraByParticle.set(s.particle, s);
        }
        out.push({
          name: d.name,
          dose,
          unit,
          meanDepth,
          nRays,
          curveDose,
          curveRate,
          curveLabel,
          curveSolidSphere: curveSources[curve]?.transport_geometry === CURVE_GEOMETRY,
          ionDose,
          spectra: spectraByParticle.size > 0 ? [...spectraByParticle.values()] : undefined,
        });
        setRows([...out]);
      }
      setStatus(
        `done — ${out.length} detector(s)` +
          (warns.length ? ` · ${warns.length} warning(s): ${warns.join(" ")}` : ""),
      );
      // The report states what the table states: the mission total, with its unit.
      const shown = liveBasis.scale;
      onReport?.({
        particle: speciesToRun.join("+"),
        curve,
        rows: out.map((r) => ({
          ...r,
          dose: r.dose * shown.factor,
          unit: shown.doseUnit,
          spectra: r.spectra?.map((sp) => ({
            ...sp,
            fluence: sp.fluence.map((v) => v * shown.factor),
          })),
        })),
        doseLabel: shown.doseLabel,
        perTime: shown.perTime,
        basis: liveBasis.lines,
      });
    } catch (e) {
      setStatus("error: " + (e instanceof Error ? e.message : String(e)));
    } finally {
      setBusy(false);
      setProg(null);
    }
  };

  const exportDose: DetectorDoseRow[] = useMemo(
    () =>
      rows.map((r) => ({
        detector: r.name,
        particle: speciesToRun.join("+"),
        dose: r.dose * k,
        unit: doseUnit.unit,
        mean_depth_g_cm2: r.meanDepth,
        n_rays: r.nRays,
      })),
    [rows, speciesToRun, doseUnit, k],
  );
  const exportSpectrum: DetectorSpectrumRow[] = useMemo(
    () =>
      rows.flatMap((r) =>
        (r.spectra ?? []).flatMap((s) =>
          s.bin_low_MeV.map((lo, i) => ({
            detector: r.name,
            particle: s.particle,
            bin_low_MeV: lo,
            bin_high_MeV: s.bin_high_MeV[i],
            fluence: s.fluence[i] * k,
          })),
        ),
      ),
    [rows, k],
  );

  return (
    <CollapsibleSection title="Raytrace dose (per detector)" className="tabpanel">
      <p className="rayhint">
        Solid-angle raytrace through the geometry from each selected detector.
        Each source spectrum is transported through each ray's own materials, once per
        detector. A 1D dose-depth curve can be looked up on the same rays and shown
        beside the dose; it does not change it.
      </p>

      {ionsAvailable && (
        <label className="checkrow" title={heavyIon!.file}>
          <input
            type="checkbox"
            checked={withIons}
            disabled={!deterministic}
            onChange={(e) => setWithIons(e.target.checked)}
          />
          <span>
            transport {heavyIon!.species.length} heavy-ion species
            {!deterministic &&
              " (needs deterministic transport — in curve mode, ion dose comes from a curve generated with its heavy-ion leg)"}
          </span>
        </label>
      )}

      <CurveSelect
        curves={curves}
        value={curveChoice}
        onChange={setCurveChoice}
        doseDepth={doseDepth}
        label="1D curve to compare"
        autoLabel={`automatic: ${autoCurve || "none made from this environment"}`}
        noneLabel="(none)"
        title="automatic picks the curve made on the 1D Transport tab from exactly the sources this run transports"
      />
      {curveChoice === AUTO_CURVE && !autoCurve && (
        <div className="rayhint">Generate one on the 1D Transport tab to compare with.</div>
      )}
      {curveProblem && (
        <div className="specimport-warn">
          ⚠ {curve} {curveProblem}: its dose is not comparable with this raytrace.
        </div>
      )}

      {bothLoaded && (
        <label className="checkrow">
          <input type="checkbox" checked={combine} onChange={(e) => setCombine(e.target.checked)} />
          <span>combine proton + electron (mission total)</span>
        </label>
      )}

      {(!combine || !bothLoaded) && (
        <label className="fieldrow">
          <span>particle</span>
          <select value={particle} onChange={(e) => setParticle(e.target.value as any)}>
            <option value="proton">proton</option>
            <option value="electron">electron</option>
          </select>
        </label>
      )}

      <div className="row">
        <label className="num">
          <span>n azimuth</span>
          <input type="number" value={nAz} onChange={(e) => setNAz(parseInt(e.target.value || "0", 10))} />
        </label>
        <label className="num">
          <span>n polar</span>
          <input type="number" value={nPol} onChange={(e) => setNPol(parseInt(e.target.value || "0", 10))} />
        </label>
      </div>

      <label className="checkrow">
        <input type="checkbox" checked={depthMm} onChange={(e) => setDepthMm(e.target.checked)} />
        <span>curve depth is mm Al</span>
      </label>

      <DetectorChecklist
        detectors={pointDetectors}
        selected={sel.selected}
        onToggle={sel.toggle}
        onAll={sel.all}
        onNone={sel.none}
      />

      <RunProblems problems={blockers} warnings={warnings} />

      <div className="jobrunner" style={{ marginTop: 8 }}>
        <button
          disabled={busy}
          onClick={() => {
            if (blockers.length > 0) {
              console.warn("Run raytrace: run blocked —", blockers);
              setStatus(
                `error: ${blockers.length} selection${blockers.length > 1 ? "s" : ""} missing — see the list above`,
              );
              return;
            }
            runAll();
          }}
        >
          {busy ? "Running…" : `Run raytrace (${sel.selected.size})`}
        </button>
        {prog && (
          <ProgressBar
            label={`pass ${prog.done}/${prog.total}${prog.name ? ` · ${prog.name}` : ""}`}
            pct={(prog.done / Math.max(prog.total, 1)) * 100}
          />
        )}
        {status && <div className={status.startsWith("error") ? "save-err" : "rayhint"}>{status}</div>}
      </div>

      {rows.length > 0 && <RunBasisBlock basis={basis} />}
      {rows.length > 0 && (
        <div className="spectrum-table-scroll" style={{ maxHeight: 260, marginTop: 8 }}>
          <table className="spectrum-table">
            <thead>
              <tr>
                <th style={{ textAlign: "left" }}>detector</th>
                <th title={doseUnit.title}>
                  {doseUnit.label} [{doseUnit.unit}]
                </th>
                {figureHeads.map((f) => (
                  <th key={f.label} title={f.title}>
                    {f.label} [{f.unit}]
                  </th>
                ))}
                {rows.some((r) => r.ionDose !== undefined) && (
                  <th title="heavy ions are a per-day flux: with a fluence source they are one day's dose inside the total">
                    of which ions [{basis.isRate ? doseUnit.unit : "rad/day"}]
                  </th>
                )}
                {rows.some((r) => r.curveDose !== undefined) && (
                  <th
                    title={
                      "1D dose-depth curve looked up at each ray's thickness, in the curve file's own unit." +
                      (rows.some((r) => r.curveSolidSphere)
                        ? " The 1D puts the detector inside solid material; a curve knows a ray's thickness, not the gaps along it."
                        : "")
                    }
                  >
                    curve dose{rows.some((r) => r.curveSolidSphere) ? ", 1D solid sphere" : ""} [{curveDoseUnit(rows.find((r) => r.curveLabel !== undefined)?.curveLabel ?? "", curveScale)}]
                  </th>
                )}
                <th>mean depth [g/cm²]</th>
                <th>rays</th>
              </tr>
            </thead>
            <tbody>
              {rows.map((r, i) => (
                <tr key={i}>
                  <td style={{ textAlign: "left" }}>{r.name}</td>
                  <td title={doseUnit.title}>{(r.dose * k).toExponential(3)}</td>
                  {figuresFor(r.dose).map((f) => (
                    <td key={f.label} title={f.title}>
                      {f.value.toExponential(3)}
                    </td>
                  ))}
                  {rows.some((x) => x.ionDose !== undefined) && (
                    <td title="heavy-ion contribution, already included in the dose column">
                      {r.ionDose !== undefined ? (r.ionDose * k).toExponential(3) : "—"}
                    </td>
                  )}
                  {rows.some((x) => x.curveDose !== undefined) && (
                    <td title="dose-depth-curve lookup on the same rays">
                      {r.curveDose !== undefined ? (r.curveDose * curveScale.factor).toExponential(3) : "—"}
                    </td>
                  )}
                  <td>{r.meanDepth.toFixed(2)}</td>
                  <td>{r.nRays}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      )}

      {rows.some((r) => r.spectra && r.spectra.length > 0) && (
        <div style={{ marginTop: 8 }}>
          <div className="rayhint">
            {deterministic
              ? "Transmitted particle spectra at each detector (deterministic transport through each ray's material stack, incl. secondaries)."
              : "Spectrum vs depth detected — interpolated particle spectra at each detector (proton+neutron / electron+photon). Straight-line slant-depth estimate."}
          </div>
          {rows.map(
            (r, i) =>
              r.spectra &&
              r.spectra.length > 0 && (
                <DetectorSpectra
                  key={i}
                  name={r.name}
                  spectra={r.spectra}
                  scale={k}
                  perTime={basis.scale.perTime}
                  mission={basis.scale}
                />
              ),
          )}
        </div>
      )}

      <OutputExport
        dose={exportDose}
        spectrum={exportSpectrum}
        hasSpectrum={exportSpectrum.length > 0}
        defaultFolder={`raytrace_${speciesToRun.join("_")}`}
        notes={[...basis.lines, `spectrum column PerCm2InBin: particles per cm² in each energy bin${basis.scale.perTime} (not per MeV)`]}
      />
    </CollapsibleSection>
  );
}
