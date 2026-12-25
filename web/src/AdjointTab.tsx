import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import {
  awaitJob,
  getHealth,
  parseAdjointGroup,
  PointDetector,
  SceneModel,
  SpectrumPoint,
  startAdjoint,
  startAdjointPoint,
  startAdjointSet,
  startForwardTracks,
  Track,
  getJobTracks,
  traceRaysMany,
  UserShape,
  MaterialEntry,
  getNielCurves,
} from "./api";
import { JobRunner } from "./JobRunner";
import type { BaseSource } from "./RaytraceTab";
import { CollapsibleSection } from "./CollapsibleSection";
import { DetectorChecklist, usePointDetectorSelection } from "./DetectorChecklist";
import { ProgressBar } from "./ProgressBar";
import { RunProblems } from "./RunProblems";
import { DetectorMaterialMap, deckMaterialWarnings, adjointMaterialProblems, runProblems, shieldingVerdict } from "./runValidation";
import type {
  NormalizedSpectrumSource,
  Species,
  SpectrumQuantity,
  MissionScale,
  SpectrumTimeUnit,
} from "./spectrumUnits";
import { DurationField } from "./mission/DurationField";
import { newBatchId, recordRun } from "./runRecord";
import { depositedBySpecies } from "./spectra";
import { NeutronDialog } from "./NeutronDialog";
import { neutronsApply, type ShieldedPoint } from "./neutronAdvice";
import { missionDurationDays } from "./mission/useMission";
import type { TrackBatchKey } from "./trackBuffer";
import type { ChargingResult } from "./api";
import { NumField } from "./NumField";
import { usePersisted } from "./usePersisted";

/// Largest AABB side of a region, used only to order parts outermost-first for
/// the default coupling/scoring pick. Regions with no bounds sort last.
function extentOf(r: { bounds?: [[number, number, number], [number, number, number]] }): number {
  if (!r.bounds) return -1;
  const [min, max] = r.bounds;
  return Math.max(max[0] - min[0], max[1] - min[1], max[2] - min[2]);
}

interface Props {
  base: BaseSource;
  shapes: UserShape[];
  detectors: PointDetector[];
  scene: SceneModel | null;
  detectorMaterials: DetectorMaterialMap;
  materials: MaterialEntry[];
  /// Every loaded spectrum source per species (however many) — point-detector
  /// mode samples each independently and combines the doses. Edited on the
  /// Environment tab.
  normalizedSources: Record<Species, NormalizedSpectrumSource[]>;
  /// Shared displacement-damage (NIEL) curves — set here (computed from a
  /// detector's response material) or on the Environment tab (manual upload);
  /// both tabs read/write the same state.
  nielOn: boolean;
  setNielOn: (v: boolean) => void;
  nielProton: SpectrumPoint[];
  setNielProton: (p: SpectrumPoint[]) => void;
  nielElectron: SpectrumPoint[];
  setNielElectron: (p: SpectrumPoint[]) => void;
  /// Flush recorded tracks into the shared 3D overlay. The key groups batches
  /// per run: a new runId replaces the previous run's tracks, and re-delivering
  /// the same batch (e.g. JobRunner re-firing onResult for its persisted job on
  /// remount) is idempotent instead of appending duplicates. See trackBuffer.ts.
  addTracks: (tracks: Track[], key: TrackBatchKey) => void;
  clearTracks: () => void;
  /// `jobId` backs a lazy on-demand spectrum re-fetch (surface mode); `spectrumFetcher`
  /// overrides that with an explicit fetch — point mode's spectrum is an extra transport
  /// pass, not a re-read of an already-computed result (see runPoint below).
  /// `species`: the environment species the run actually used (the ticked
  /// ones), so the result's basis is built from those and not every loaded source.
  onResult: (
    result: any,
    jobId?: string,
    spectrumFetcher?: SpectrumFetcher,
    species?: Species[],
  ) => void;
  /// Internal-charging settings, owned by the mission profile rather than this
  /// panel: they describe the environment being charged against, and they have
  /// to be readable when this tab is unmounted in order to be saved.
  charging: ChargingSettings;
  onChargingChange: (patch: Partial<ChargingSettings>) => void;
  /// How long the mission spans. Supplies the averaging window for
  /// time-integrated (fluence) sources — see `needsChargingWindow`.
  /// Mission-level rather than charging-level because it describes the mission,
  /// not this modifier, so it is edited here and in the Mission panel alike.
  duration: { value: number; unit: SpectrumTimeUnit };
  /** Engine dose → the dose shown: × mission days for flux sources. */
  doseScale: MissionScale;
  onDurationChange: (patch: { value?: number; unit?: SpectrumTimeUnit }) => void;
}

/// Internal (deep-dielectric) charging modifier settings.
export interface ChargingSettings {
  on: boolean;
  /// Lower energy cut on the electron integral [MeV].
  eminMev: number;
}

export function emptyChargingSettings(): ChargingSettings {
  return { on: false, eminMev: 0.1 };
}

export type SpectrumProgress = { pct: number | null; label: string };
export type SpectrumFetcher = (
  detectorId: number,
  onProgress?: (p: SpectrumProgress) => void,
) => Promise<{ flux: number[] }>;

type Mode = "surface" | "point";

// Session-unique run ids for point-mode track batches (surface mode uses the
// backend job id, which is already unique per run).
let pointRunSeq = 0;

// Deposited dose species, in display order.
const SPECIES = ["electron", "photon", "proton", "neutron"] as const;

export function AdjointTab({
  base,
  shapes,
  detectors,
  scene,
  detectorMaterials,
  materials,
  normalizedSources,
  nielOn,
  setNielOn,
  nielProton,
  setNielProton,
  nielElectron,
  setNielElectron,
  charging,
  onChargingChange,
  duration,
  doseScale,
  onDurationChange,
  addTracks,
  clearTracks,
  onResult,
}: Props) {
  // Run-config knobs persist across an accidental refresh (localStorage) —
  // never the results themselves. Detector/region ids (surfId, volId,
  // sourceRegion) are deliberately excluded: they're scene-relative and can
  // go stale across a geometry edit with no KeyedMap-style re-keying to catch
  // it, unlike the full-project autosave in App.tsx.
  const [mode, setMode] = usePersisted<Mode>("srtc.adjoint.mode", "surface");

  // --- surface→forward (volume detector) mode ---
  // Leg 1's budget is SPREAD over (energy group x angle bin) cells — 600 x 10
  // with a coupled library — so this is not a count of histories through the
  // problem. The old default of 200 gave two per cell and returned noise that
  // looked like an answer; the run now warns below ~20 per cell.
  const [nHistories, setNHistories] = usePersisted("srtc.adjoint.nHistories", 60000);
  const [surfId, setSurfId] = useState<number | "">("");
  const [volId, setVolId] = useState<number | "">("");
  // Two-step coupling: the ONE part to score in. Its own boundary is the
  // coupling surface, resolved server-side — a raw surface id would mean
  // nothing to anyone driving a STEP assembly, where the ids are an artefact of
  // emission order, and there is no second thing to choose.
  const [scoringRegion, setScoringRegion] = useState<number | "">("");
  const [forwardPerAdjoint, setForwardPerAdjoint] = usePersisted(
    "srtc.adjoint.forwardPerAdjoint",
    4,
  );
  const [recordTracks, setRecordTracks] = usePersisted("srtc.adjoint.recordTracks", true);
  const [tracksPerType, setTracksPerType] = usePersisted("srtc.adjoint.tracksPerType", 100);

  // --- point detector (pure adjoint) mode ---
  const [sourceRegion, setSourceRegion] = useState<number | "">("");
  const [useProton, setUseProton] = usePersisted("srtc.adjoint.useProton", true);
  const [useElectron, setUseElectron] = usePersisted("srtc.adjoint.useElectron", true);
  const [pointHistories, setPointHistories] = usePersisted("srtc.adjoint.pointHistories", 500);
  const [pointTracks, setPointTracks] = usePersisted("srtc.adjoint.pointTracks", true);
  // Internal (deep-dielectric) charging. The number itself is computed by `srtc`
  // (src/charging.rs) and read back off the forward pass's tally — nothing here
  // redoes the unit conversion.
  // Charging and the mission duration are held by App (and saved into a mission
  // profile); this panel only edits them. The number itself is computed by
  // `srtc` (src/charging.rs) and read back off the forward pass's tally —
  // nothing here redoes the unit conversion.
  const { on: chargingOn, eminMev: chargingEmin } = charging;
  const setChargingOn = (v: boolean) => onChargingChange({ on: v });
  const setChargingEmin = (v: number) => onChargingChange({ eminMev: v });
  // Mission duration for time-integrated (fluence) sources — see
  // `needsChargingWindow`. In days, which is what `[charging]` takes.
  const chargingDays = missionDurationDays(duration.value, duration.unit);
  const [pointBusy, setPointBusy] = useState(false);
  /// Physics caveats the last point run raised — shown here as well as on the
  /// result, so they are visible from the tab that produced the number.
  const [doseWarnings, setDoseWarnings] = useState<string[]>([]);
  const [pointStatus, setPointStatus] = useState<string | null>(null);
  const [prog, setProg] = useState<{ pct: number | null; label: string } | null>(null);

  // --- transport engine (SRTC multigroup MC | Geant4 G4Adjoint) ---
  // Default to Geant4: the SRTC electron adjoint over-predicts due to the open CSD
  // transpose (root cause C, docs/ELECTRON_PHYSICS_HANDOFF.md); Geant4 is the validated
  // reference until it's fixed.
  const [engineChoice, setEngine] = usePersisted<"srtc" | "geant4">(
    "srtc.adjoint.engine",
    "geant4",
  );
  const [geant4Available, setGeant4Available] = useState(false);
  // Geant4 only where the server has it. Asking for it anyway got an SRTC run with
  // the options of a Geant4 one: no photon dose, and an error of zero.
  const engine = geant4Available ? engineChoice : "srtc";
  const [neutronData, setNeutronData] = useState(true);
  useEffect(() => {
    getHealth()
      .then((h) => {
        setGeant4Available(!!h.geant4_available);
        // An older server does not say; its library may well have them.
        setNeutronData(h.neutron_data !== false);
      })
      .catch(() => setGeant4Available(false));
  }, []);
  // Geant4 adjoint is EM-only (electron/gamma); it can't score the proton environment.
  const engineIsG4 = engine === "geant4";

  // --- modifiers: displacement-damage (NIEL) functions (shared with the
  // Environment tab — nielOn/nielProton/nielElectron come from props) ---
  const [nielStatus, setNielStatus] = useState<string | null>(null);

  const surfaceDets = useMemo(
    () => scene?.detectors.filter((d) => d.kind === "surface") ?? [],
    [scene],
  );
  const volumeDets = useMemo(() => scene?.detectors.filter((d) => d.kind === "volume") ?? [], [
    scene,
  ]);
  const pointDets = useMemo(
    () =>
      (scene?.detectors.filter((d) => d.kind === "point") ?? []) as Extract<
        SceneModel["detectors"][number],
        { kind: "point" }
      >[],
    [scene],
  );
  const sel = usePointDetectorSelection(pointDets);
  // Parts that can be scored in. The boundary requirement is not about the
  // tally — it is the coupling surface: the flux is collected on the part's own
  // skin, so a region with no single skin (a union of bodies) cannot be the
  // subject of a coupled run. Void regions are fine; a cavity's averaged flux is
  // a legitimate thing to want.
  const scoringParts = useMemo(
    () =>
      (scene?.regions ?? []).filter(
        (r) => !r.is_world && r.bounding_surface_id !== undefined,
      ),
    [scene],
  );
  const voidRegions = useMemo(
    () => (scene?.regions ?? []).filter((r) => r.is_void && !r.is_world),
    [scene],
  );

  // Sensible defaults + mode when the scene loads.
  useEffect(() => {
    if (surfId === "" && surfaceDets[0]) setSurfId(surfaceDets[0].id);
    if (volId === "" && volumeDets[0]) setVolId(volumeDets[0].id);
    // Default to the innermost part: the common case is a sensor buried in
    // structure, and that is the volume whose dose someone came here for.
    if (scoringRegion === "" && scoringParts.length > 0) {
      const inner = [...scoringParts].sort((a, b) => extentOf(a) - extentOf(b))[0];
      setScoringRegion(inner.id);
    }
    // Prefer point mode when there is nothing to score in at all.
    if (scoringParts.length === 0 && pointDets.length > 0) setMode("point");
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [surfaceDets, volumeDets, pointDets, voidRegions, scoringParts]);

  // Every (species, source) pair with an enabled environment and ≥2 points — sampled
  // independently for both the dose passes and (lazily) the transported-spectrum
  // forward passes in runPoint below.
  const doseSources = useMemo(() => {
    type DoseSource = {
      species: string;
      sourceId: number;
      label: string;
      spectrum: SpectrumPoint[];
      /// "flux" ⇒ already a per-day rate, so a charging current averages over 1 day.
      /// "fluence" ⇒ time-integrated, and the averaging window has to come from the user.
      quantity: SpectrumQuantity;
    };
    const out: DoseSource[] = [];
    for (const [species, enabled] of [
      ["proton", useProton],
      ["electron", useElectron],
    ] as [string, boolean][]) {
      if (!enabled) continue;
      for (const s of normalizedSources[species as Species]) {
        if (s.points.length >= 2) {
          out.push({
            species,
            sourceId: s.id,
            label: s.meta.sourceFileName ?? species,
            spectrum: s.points,
            quantity: s.meta.quantity,
          });
        }
      }
    }
    return out;
  }, [useProton, useElectron, normalizedSources]);
  const usedSpecies = useMemo(
    () => [...new Set(doseSources.map((s) => s.species as Species))],
    [doseSources],
  );

  // Per-detector transported-spectrum flux, cached for the life of the current results
  // (keyed by detector id). The forward pass that computes it is a real extra MC run
  // (min 20000 histories per source) — once paid for one detector, every detector's tab
  // is free (one pass scores all of them), so the cache lets reopening a tab, or opening
  // a second detector's tab, skip re-running it. runPoint clears this on every new run.
  const spectrumCache = useRef<Map<number, number[]>>(new Map());
  // Per-detector charging block from the same forward pass, summed across dose
  // sources the way the flux is. Summation is right because the fold is linear —
  // and a proton environment legitimately contributes, through the secondary
  // electrons that reach the detector.
  const chargingCache = useRef<Map<number, ChargingResult>>(new Map());

  // True when at least one contributing source is a time-integrated fluence, which
  // carries no duration of its own — a current density then has no meaning until the
  // user says what span it was accumulated over. Note the Environment tab's default
  // for a freshly-loaded spectrum IS "fluence", so this is the common case, not a
  // corner one.
  const needsChargingWindow = useMemo(
    () => doseSources.some((s) => s.quantity !== "flux"),
    [doseSources],
  );

  // Runs the forward transport pass (one MC run per dose source, each scoring every
  // detector at once) and folds the result into spectrumCache. Shared by the NIEL-eager
  // path in runPoint (NIEL dose needs flux immediately at run time, so can't be
  // deferred) and the on-demand per-detector fetch below.
  // Launch id of the last point run: its dose passes and the spectrum passes
  // run for it later (on demand) share it, so the run history can rebuild one
  // report from all of them.
  const pointLaunch = useRef<string | undefined>(undefined);

  const runForwardPasses = useCallback(
    async (onProgress?: (p: SpectrumProgress) => void) => {
      for (let i = 0; i < doseSources.length; i++) {
        const src = doseSources[i];
        onProgress?.({
          pct: Math.round((i / Math.max(doseSources.length, 1)) * 100),
          label: `spectrum: ${src.label} forward pass…`,
        });
        const id = await startForwardTracks({
          ...(base ?? {}),
          shapes,
          detectors,
          particle: src.species,
          spectrum: src.spectrum,
          region_id: sourceRegion === "" ? undefined : Number(sourceRegion),
          n_histories: Math.max(pointHistories, 20000),
          tracks_per_type: 1,
          // The spectrum describes the same calculation as the dose beside it.
          neutrons: pointNeutrons.current,
          charging_emin_mev: chargingOn ? chargingEmin : undefined,
          // A flux source is already a per-day rate, so its current averages over one
          // day whatever the mission length. A fluence source carries no time at all
          // and takes the user's window. Summing the two is still the mission-average
          // current: a sustained daily rate contributes the same average regardless
          // of how long it is sustained.
          charging_averaging_days: chargingOn
            ? src.quantity === "flux"
              ? 1
              : chargingDays
            : undefined,
        });
        void recordRun(id, "forward_tracks", {
          species: [src.species as Species],
          sourceIds: [src.sourceId],
          label: `spectrum pass · ${src.label}`,
          batch: pointLaunch.current,
        });
        const r = await awaitJob(id);
        for (const d of r?.detectors ?? []) {
          const c = d.charging as ChargingResult | undefined;
          if (c) {
            const prevC = chargingCache.current.get(d.detector_id);
            chargingCache.current.set(
              d.detector_id,
              prevC
                ? {
                    ...c,
                    current_pa_cm2: prevC.current_pa_cm2 + c.current_pa_cm2,
                    electron_fluence_per_cm2:
                      prevC.electron_fluence_per_cm2 + c.electron_fluence_per_cm2,
                    groups_used: Math.max(prevC.groups_used, c.groups_used),
                    // Mixed bases: a per-day flux pass runs at 1 day while a fluence
                    // pass runs at the mission window. Summing the CURRENTS is still
                    // the mission-average — a sustained daily rate averages the same
                    // over any span — but the span the total refers to is the longest
                    // one, not whichever pass happened to finish last.
                    averaging_days: Math.max(prevC.averaging_days, c.averaging_days),
                    note:
                      prevC.averaging_days === c.averaging_days
                        ? c.note
                        : `${c.note}; summed across sources on different time bases ` +
                          `(${prevC.averaging_days} d and ${c.averaging_days} d) — the ` +
                          `total is the average over the longer span`,
                  }
                : c,
            );
          }
          const f = d.flux as number[] | undefined;
          if (!f) continue;
          const prev = spectrumCache.current.get(d.detector_id);
          spectrumCache.current.set(
            d.detector_id,
            prev ? prev.map((v, k) => v + (f[k] ?? 0)) : f.slice(),
          );
        }
      }
      onProgress?.({ pct: 100, label: "done" });
    },
    [doseSources, base, shapes, detectors, sourceRegion, pointHistories, chargingOn, chargingEmin, chargingDays],
  );

  // Fetches one detector's transported spectrum on demand (see ResultsPopup /
  // DetectorSpectrumPanel): a cache hit (already computed, by an earlier expand or by
  // the NIEL-eager path below) resolves instantly; a miss runs the forward passes for
  // every dose source once, which scores every detector, so the next detector's tab
  // opens for free too.
  const fetchDetectorSpectrum = useCallback<SpectrumFetcher>(
    async (detectorId, onProgress) => {
      if (engineIsG4 || doseSources.length === 0) return { flux: [] };
      if (!spectrumCache.current.has(detectorId)) {
        await runForwardPasses(onProgress);
      }
      return { flux: spectrumCache.current.get(detectorId) ?? [] };
    },
    [engineIsG4, doseSources, runForwardPasses],
  );

  // --- "Include neutrons?" before a run ---
  const [neutronAsk, setNeutronAsk] = useState<{
    measure: () => Promise<ShieldedPoint[]>;
    done: (v: boolean | null) => void;
  } | null>(null);
  // The last point run's answer: its spectrum passes may start much later.
  const pointNeutrons = useRef(false);
  const hydrogenRich = useMemo(() => {
    const used = new Set((scene?.regions ?? []).filter((r) => !r.is_void).map((r) => r.material_id));
    return materials.filter((m) => m.hydrogen_rich && used.has(m.id)).map((m) => m.name);
  }, [scene, materials]);

  /// The user's answer, or null when they cancelled the run. Runs that make no
  /// neutrons (no proton environment, or Geant4) are not asked about.
  const askNeutrons = useCallback(
    (
      points: { name: string; at: [number, number, number] }[],
      forEngine: "srtc" | "geant4",
    ): Promise<boolean | null> => {
      if (!neutronsApply(doseSources.map((s) => s.species), forEngine)) return Promise.resolve(false);
      const measure = async () => {
        const out: ShieldedPoint[] = [];
        // The server takes at most 64 origins per request.
        for (let i = 0; i < points.length; i += 64) {
          const part = points.slice(i, i + 64);
          const fans = await traceRaysMany({
            ...(base ?? {}),
            shapes,
            origins: part.map((p) => p.at),
            n_rays: 400,
          });
          fans.forEach((f, j) => out.push({ name: part[j].name, thin: f.p10_g_cm2 }));
        }
        return out;
      };
      return new Promise((resolve) =>
        setNeutronAsk({
          measure,
          done: (v) => {
            setNeutronAsk(null);
            resolve(v);
          },
        }),
      );
    },
    [base, shapes, doseSources],
  );

  const startSurface = async () => {
    const scoring = scoringParts.find((r) => r.id === scoringRegion);
    const b = scoring?.bounds;
    const neutrons = await askNeutrons(
      b
        ? [
            {
              name: scoring.name,
              at: [0, 1, 2].map((i) => (b[0][i] + b[1][i]) / 2) as [number, number, number],
            },
          ]
        : [],
      "srtc",
    );
    if (neutrons === null) return null;
    clearTracks();
    // Every loaded environment goes into the SAME run. The coupled multigroup
    // source vector is indexed by the coupled group and the species blocks are
    // disjoint, so proton and electron environments merge by addition and one
    // pass transports both — no summing of separate runs.
    const environments = doseSources.map((s) => ({
      particle: s.species,
      spectrum: s.spectrum,
    }));
    const id = await startAdjoint({
      ...(base ?? {}),
      shapes,
      detectors,
      n_histories: nHistories,
      // Legacy ids, still sent so a deck that carries its own FC cards keeps
      // working when no part is picked.
      surface_detector_id: Number(surfId) || 0,
      volume_detector_id: Number(volId) || 0,
      // One id. The server resolves this region's own boundary as the coupling
      // surface and emits both detector cards from it.
      scoring_region_id: scoring?.id,
      forward_per_adjoint: forwardPerAdjoint,
      environments,
      source_region: sourceRegion === "" ? undefined : Number(sourceRegion),
      record_tracks: recordTracks,
      tracks_per_type: tracksPerType,
      neutrons,
    });
    void recordRun(id, "adjoint_mc", {
      species: [...new Set(doseSources.map((s) => s.species as Species))],
      sourceIds: doseSources.map((s) => s.sourceId),
      label: scoring ? `surface-coupled · ${scoring.name ?? `region ${scoring.id}`}` : "surface-coupled",
      batch: newBatchId(),
    });
    return id;
  };

  const runPoint = useCallback(async () => {
    const neutrons = await askNeutrons(
      pointDets.filter((d) => sel.selected.has(d.id)).map((d) => ({ name: d.name, at: d.position })),
      engine,
    );
    if (neutrons === null) return;
    pointNeutrons.current = neutrons;
    setPointBusy(true);
    pointLaunch.current = newBatchId();
    setPointStatus(null);
    // The track overlay always belongs to the CURRENT run: drop the previous
    // run's tracks even when this run records none, so a stale overlay never
    // sits next to fresh results (and its memory is released).
    clearTracks();
    const trackRunId = `point-${++pointRunSeq}-${Date.now()}`;
    // A fresh run's flux belongs to this run's geometry/sources — drop whatever an
    // earlier run (or earlier tab expansions of it) cached.
    spectrumCache.current = new Map();
    chargingCache.current = new Map();
    try {
      if (doseSources.length === 0)
        throw new Error("enable at least one environment (proton/electron) with a loaded spectrum");
      // The Geant4 adjoint engine handles electron (adj e⁻) AND proton (adjoint
      // ionisation), so both environments run; the dose is attributed per source species.
      const speciesPresent = Array.from(new Set(doseSources.map((s) => s.species)));
      const chosen = pointDets.filter((d) => sel.selected.has(d.id));
      if (chosen.length === 0) throw new Error("select at least one detector");

      // Shielding-mass gate: refuse detectors sitting in open vacuum (no material in any
      // direction from a 4π cast). Warnings (not fully enclosed) are surfaced, not blocking.
      setPointStatus("checking detector shielding…");
      const shieldBlocks: string[] = [];
      // The server takes at most 64 origins per request.
      for (let i = 0; i < chosen.length; i += 64) {
        const part = chosen.slice(i, i + 64);
        const fans = await traceRaysMany({
          ...(base ?? {}),
          shapes,
          origins: part.map((d) => d.position),
          n_rays: 400,
        });
        fans.forEach((rays, j) => {
          const v = shieldingVerdict(part[j].name, rays);
          if (v.blocked) shieldBlocks.push(v.blocked);
        });
      }
      if (shieldBlocks.length > 0) throw new Error(shieldBlocks.join(" "));

      // Geometry (incl. shield thickness) is taken from the deck; the backend measures it.
      const common = {
        ...(base ?? {}),
        shapes,
        detectors,
        source_region: sourceRegion === "" ? undefined : Number(sourceRegion),
        n_histories: pointHistories,
        // Per-species dose (electron/photon/proton/neutron blocks) needs the
        // full-species pass engine — the single-species block discards the
        // brems-photon and (p,xn)-neutron shares at adjoint birth. The old
        // Batch tab set this; the point loop lost it when Batch was removed.
        full_species: !engineIsG4,
        // Displacement damage is folded by srtc over these same adjoint
        // histories (src/damage/response.rs); the Geant4 engine has no fold.
        niel_proton: nielOn && !engineIsG4 && nielProton.length >= 2 ? nielProton : undefined,
        niel_electron: nielOn && !engineIsG4 && nielElectron.length >= 2 ? nielElectron : undefined,
        // The pure-adjoint pseudo-particles are BORN AT the detector; recording tracks
        // here (not the forward pass) shows the adjoint point source emitting isotropically.
        record_tracks: pointTracks && !engineIsG4,
        tracks_per_type: pointTracks ? 40 : 1,
        neutrons,
      };

      // 1) Dose runs — the pure-adjoint source is born AT one point detector, so a run
      // only scores that detector. One adjoint pass per (detector × source); each
      // source is sampled independently so its dose can be kept separate (per_source)
      // as well as summed into the detector total. The status bar spans all runs, each
      // sweeping its adjoint source groups.
      const totalRuns = chosen.length * doseSources.length;
      // SRTC runs every pass in one process, started here: reading a CAD model and
      // the physics library once instead of once per pass is most of a short run.
      // Each pass is still a job, in the order of the loop below. (Geant4 passes are
      // started one at a time, in the loop.)
      const setIds = engineIsG4
        ? null
        : await startAdjointSet({
            ...common,
            environments: doseSources.map((s) => ({ particle: s.species, spectrum: s.spectrum })),
            score: chosen.map((d) => ({
              point_detector_id: d.id,
              response_material: detectorMaterials[d.id]?.slug,
            })),
          });
      if (setIds) {
        // Recorded now, not as each is awaited: a run whose page is closed half
        // way still knows what all its passes were.
        setIds.forEach((id, k) => {
          const det = chosen[Math.floor(k / doseSources.length)];
          const src = doseSources[k % doseSources.length];
          void recordRun(id, "adjoint_point", {
            species: [src.species as Species],
            sourceIds: [src.sourceId],
            label: `${det.name} · ${src.label}`,
            batch: pointLaunch.current,
          });
        });
      }
      let runIdx = 0;
      let groups: any = null;
      const acc = new Map<number, any>();
      // Collected locally and flushed once after the loop (not per pass): each
      // addTracks call fully rebuilds the 3D line geometry from every track
      // recorded so far (TracksView's useMemo), so calling it once per pass
      // made a multi-detector/multi-source run rebuild that geometry from
      // scratch O(passes) times, the last (biggest) rebuild landing right as
      // the run finished — the GUI stall this fixes.
      const pendingTracks: Track[] = [];
      // Caveats the server raised about the runs themselves (the electron-range
      // check in electron_range.rs). Deduped: the same warning comes back from
      // every pass over the same environment, and it only needs saying once.
      const warnings = new Set<string>();
      for (const det of chosen) {
        for (const src of doseSources) {
          setPointStatus(`dose: ${det.name} · ${src.label}${engineIsG4 ? " (Geant4)" : ""}…`);
          const cur = runIdx;
          let id = setIds?.[cur];
          if (!id) {
            id = await startAdjointPoint({
              ...common,
              particle: src.species,
              spectrum: src.spectrum,
              point_detector_id: det.id,
              response_material: detectorMaterials[det.id]?.slug,
              transport_engine: engine,
            });
            void recordRun(id, "geant4_adjoint", {
              species: [src.species as Species],
              sourceIds: [src.sourceId],
              label: `${det.name} · ${src.label}`,
              batch: pointLaunch.current,
            });
          }
          const r = await awaitJob(id, 500, (snap) => {
            const gp = parseAdjointGroup(snap.log_tail ?? "");
            const passFrac = gp ? gp.k / Math.max(gp.ng, 1) : 0;
            const overall = Math.round(((cur + passFrac) / Math.max(totalRuns, 1)) * 100);
            const detail = gp ? `${gp.particle} · group ${gp.k}/${gp.ng}` : "starting…";
            setProg({ pct: overall, label: `${det.name} (${cur + 1}/${totalRuns}) · ${detail}` });
          });
          runIdx++;
          // Tracks aren't in `r` — fetch them separately (bounded, on demand),
          // only for passes that actually recorded any.
          if (r?.tracks_available) {
            // Tagged with the SCENE detector they were born at, so the viewer
            // can show one detector's tracks at a time (the engine's own
            // detector index is a deck position, not the scene id).
            const got = await getJobTracks(id).catch(() => [] as Track[]);
            pendingTracks.push(...got.map((t) => ({ ...t, detector_id: det.id })));
          }
          groups = r?.groups ?? groups;
          for (const w of (r?.warnings ?? []) as string[]) warnings.add(w);
          // Deposited dose by species = the adjoint per-group score summed over each
          // coupled block (electron / photon / proton / neutron), for the birth detector.
          const dep = depositedBySpecies(r?.adjoint_spectrum, r?.groups, r?.adjoint_neutrons !== false);
          const e = acc.get(det.id) ?? {
            detector_id: det.id,
            detector_name: det.name,
            detector_type: "point",
            dose: 0,
            var: 0,
            deposited: {} as Record<string, number>,
            // Whether ANY pass produced a depositing-species split. Geant4 returns a
            // scalar dose per run with no coupled spectrum, so its results carry the
            // source-species split only — attributing its scalar to `deposited` would
            // silently relabel a source split as a depositing split.
            hasDeposited: false,
            // Displacement-damage dose [MeV/g per source time unit] from srtc's
            // fold of this detector's adjoint histories, summed over sources.
            ddd: null as null | { total: number; var: number; byParticle: Record<string, number> },
            bySource: new Map<string, { label: string; species: string; dose: number; var: number }>(),
          };
          const entry =
            (r?.detectors ?? []).find((d: any) => d.detector_id === det.id && d.dose != null) ??
            (r?.detectors ?? []).find((d: any) => d.dose != null);
          const runTotal = dep
            ? SPECIES.reduce((sum, s) => sum + (dep[s] ?? 0), 0)
            : Number(entry?.dose ?? 0) || 0;
          const runVar = (Number(entry?.dose_unc ?? 0) || 0) ** 2;
          e.dose += runTotal;
          e.var += runVar;
          const dd = (r?.displacement_damage ?? [])[0];
          if (dd) {
            const cur = e.ddd ?? { total: 0, var: 0, byParticle: {} as Record<string, number> };
            cur.total += Number(dd.ddd_mev_per_g) || 0;
            cur.var += (Number(dd.ddd_unc_mev_per_g) || 0) ** 2;
            for (const [sp, v] of Object.entries(dd.by_species ?? {})) {
              const x = Number(v) || 0;
              if (x > 0) cur.byParticle[sp] = (cur.byParticle[sp] ?? 0) + x;
            }
            e.ddd = cur;
          }
          if (dep) {
            // SRTC: split by depositing species (coupled blocks of the adjoint spectrum).
            for (const s of SPECIES)
              if (s in dep) e.deposited[s] = (e.deposited[s] ?? 0) + dep[s];
            e.hasDeposited = true;
          }
          const sourceKey = `${src.species}:${src.sourceId}`;
          const bySrc = e.bySource.get(sourceKey) ?? {
            label: src.label,
            species: src.species,
            dose: 0,
            var: 0,
          };
          bySrc.dose += runTotal;
          bySrc.var += runVar;
          e.bySource.set(sourceKey, bySrc);
          acc.set(det.id, e);
        }
      }
      if (pendingTracks.length > 0) addTracks(pendingTracks, { runId: trackRunId });

      // The transported-spectrum overlay is an SRTC next-event estimate; unavailable when
      // the dose came from Geant4 (the G4 adjoint app produces dose only, no group flux).
      const spectrumAvailable = !engineIsG4;
      // The charging current needs each detector's flux right now, folded into the
      // result before onResult fires — it can't be deferred to an on-demand tab
      // expand like the plain spectrum plot can. Run the forward passes eagerly only
      // in that case; otherwise leave them for fetchDetectorSpectrum to run lazily.
      // (Displacement damage no longer needs them: srtc folds the adjoint run.)
      if (chargingOn && spectrumAvailable) {
        await runForwardPasses((p) => {
          setPointStatus(`spectrum: ${p.label}`);
          setProg({ pct: p.pct, label: `transported spectrum · ${p.label}` });
        });
      }

      const combined: any = {
        detectors: [...acc.values()].map((d) => ({
          detector_id: d.detector_id,
          detector_name: d.detector_name,
          detector_type: d.detector_type,
          dose: d.dose,
          dose_unc: Math.sqrt(d.var),
          // Depositing species (coupled blocks) — omitted when no pass produced one.
          per_species: d.hasDeposited ? d.deposited : undefined,
          per_source: [...d.bySource.values()].map((s: any) => ({
            label: s.label,
            species: s.species,
            dose: s.dose,
            dose_unc: Math.sqrt(s.var),
          })),
          spectrum_available: spectrumAvailable,
        })),
      };
      if (groups) combined.groups = groups;
      if (neutronsApply(speciesPresent, engine)) combined.adjoint_neutrons = neutrons;
      if (warnings.size > 0) combined.warnings = [...warnings];
      setDoseWarnings([...warnings]);
      // Displacement-damage dose per detector, as srtc folded it from the adjoint
      // histories with the NIEL curves sent above.
      if (nielOn) {
        for (const d of combined.detectors) {
          const dd = acc.get(d.detector_id)?.ddd;
          d.niel = dd
            ? { total: dd.total, unc: Math.sqrt(dd.var), byParticle: dd.byParticle }
            : null;
        }
      }
      // Charging comes back already folded from srtc — attach it as-is.
      if (chargingOn) {
        for (const d of combined.detectors) {
          d.charging = chargingCache.current.get(d.detector_id);
        }
      }
      onResult(combined, undefined, fetchDetectorSpectrum, usedSpecies);
      setPointStatus(
        `done — ${chosen.length} detector(s) × ${doseSources.length} source(s) (${speciesPresent.join(" + ")})`,
      );
    } catch (e) {
      setPointStatus("error: " + (e instanceof Error ? e.message : String(e)));
    } finally {
      setPointBusy(false);
      setProg(null);
    }
  }, [
    base,
    shapes,
    detectors,
    doseSources,
    engine,
    engineIsG4,
    sourceRegion,
    pointHistories,
    pointTracks,
    pointDets,
    sel.selected,
    detectorMaterials,
    nielOn,
    nielProton,
    nielElectron,
    askNeutrons,
    runForwardPasses,
    fetchDetectorSpectrum,
    addTracks,
    clearTracks,
    onResult,
  ]);

  // Blocking pre-run problems for the point-adjoint dose (same gate as the Raytrace tab:
  // a materialed detector inside materialed, shielding geometry). Shielding-mass is
  // checked at run time in runPoint (needs a ray cast).
  const matFidelity = useMemo(
    () => adjointMaterialProblems(shapes, materials),
    [shapes, materials],
  );
  const pointProblems = useMemo(
    () => [
      ...runProblems({ scene, shapes, selectedIds: sel.selected, detectorMaterials }),
      ...matFidelity.problems,
    ],
    [scene, shapes, sel.selected, detectorMaterials, matFidelity],
  );
  // `notes` are informational (a material will be built before the run), not a
  // caveat about the result — but they surface in the same strip so the user
  // knows why the first run of a new material takes a few extra seconds.
  const deckWarnings = useMemo(
    () => [...deckMaterialWarnings(scene), ...matFidelity.warnings, ...matFidelity.notes],
    [scene, matFidelity],
  );

  // Every reason a run can't start, as user-readable text — these drive both
  // the always-visible RunProblems list and the click-time warning, so a
  // blocked button is never unexplained.
  const surfaceBlockers = useMemo(() => {
    const out: string[] = [];
    if (doseSources.length === 0)
      out.push(
        "No environment loaded — the reverse leg folds against a source spectrum, so " +
          "enable a proton or electron environment on the Environment tab.",
      );
    if (scoringParts.length === 0)
      out.push(
        "Nothing to score in — insert a shape (Geometry tab) or import a STEP part. " +
          "A region built from a union of bodies has no single boundary to collect the " +
          "flux on, so it cannot be the subject of a coupled run.",
      );
    if (scoringRegion === "")
      out.push("No scoring volume selected — pick the part to average flux and dose inside.");
    return out;
  }, [scoringParts, scoringRegion, doseSources]);
  const pointBlockers = useMemo(() => {
    const out = [...pointProblems];
    if (!useProton && !useElectron) {
      out.push("No source particle enabled — check proton and/or electron above.");
    }
    return out;
  }, [pointProblems, useProton, useElectron]);

  return (
    <CollapsibleSection title="Adjoint Monte Carlo" className="tabpanel">
      {neutronAsk && (
        <NeutronDialog
          measure={neutronAsk.measure}
          available={neutronData}
          hydrogenRich={hydrogenRich}
          onDone={neutronAsk.done}
        />
      )}
      <div className="popup-modes" style={{ marginBottom: 8 }}>
        <button className={mode === "surface" ? "chip active" : "chip"} onClick={() => setMode("surface")}>
          scoring volume
        </button>
        <button className={mode === "point" ? "chip active" : "chip"} onClick={() => setMode("point")}>
          point detector
        </button>
      </div>

      {mode === "surface" && (
        <>
          <p className="rayhint">
            <b>Surface coupling.</b> Adjoint particles leave the scoring volume's own
            surface for the world sphere, where they are folded against the environment —
            that gives the flux arriving at the surface, with its energy and direction
            distributions. Those are then transported forward back through the volume for
            averaged flux and dose. Every loaded environment runs in the same pass, and
            secondaries transport with it (neutrons only if you include them). Needs the physics data on
            the server.
          </p>
          <label className="fieldrow">
            <span>score in</span>
            <select
              value={scoringRegion}
              title="the part to average flux and dose over — its own boundary is where the flux is collected"
              onChange={(e) => setScoringRegion(Number(e.target.value))}
            >
              <option value="">—</option>
              {scoringParts.map((r) => (
                <option key={r.id} value={r.id}>
                  {r.name} ({r.material_name})
                </option>
              ))}
            </select>
          </label>
          <label className="fieldrow">
            <span>histories</span>
            <input
              type="number"
              step={1000}
              value={nHistories}
              title="stage-1 budget, SPREAD over (energy group x angle bin) cells — 600 x 10 with a coupled library, so this is not a count of histories through the problem. Below ~20 per cell the collected flux is still moving and the run warns."
              onChange={(e) => setNHistories(parseInt(e.target.value || "0", 10))}
            />
          </label>
          <label className="fieldrow">
            <span>forward / adjoint</span>
            <input
              type="number"
              step={1}
              min={1}
              value={forwardPerAdjoint}
              title="forward histories per stage-1 history; the answer does not depend on this, only its uncertainty"
              onChange={(e) => setForwardPerAdjoint(Math.max(1, parseInt(e.target.value || "1", 10)))}
            />
          </label>
          <label className="checkrow">
            <input
              type="checkbox"
              checked={recordTracks}
              onChange={(e) => setRecordTracks(e.target.checked)}
            />
            <span>trace particle paths</span>
          </label>
          {recordTracks && (
            <>
              <label className="fieldrow">
                <span>tracks / type</span>
                <input
                  type="number"
                  step={25}
                  value={tracksPerType}
                  onChange={(e) => setTracksPerType(parseInt(e.target.value || "0", 10))}
                />
              </label>
              <div className="rayhint">
                Both legs are drawn. Reverse tracks (boundary → environment) render dashed
                and are colored by the species block they are born into; forward tracks
                (boundary → volume) render solid, secondaries included. The budget is split
                between them, so the forward leg stays visible.
              </div>
            </>
          )}
          <RunProblems problems={surfaceBlockers} />
          <JobRunner
            runLabel="Run adjoint MC"
            blockers={surfaceBlockers}
            start={startSurface}
            persistKey="srtc.job.adjointSurface"
            onResult={(r, jobId) => {
              // Tracks aren't in `r` — fetch them separately (bounded, on demand)
              // only when the run actually recorded any.
              if (r?.tracks_available) {
                // Keyed by job id: JobRunner re-fires this onResult every time
                // the tab remounts (persisted-job re-poll), so the same job's
                // tracks replace themselves instead of appending duplicates.
                // One coupling surface: nothing to switch between, so these
                // tracks belong to no detector and always draw.
                getJobTracks(jobId)
                  .then((t) =>
                    addTracks(
                      t.map((x) => ({ ...x, detector_id: null })),
                      { runId: jobId },
                    ),
                  )
                  .catch(() => {});
              }
              // Per-detector spectra are likewise fetched on demand (GET
              // /api/jobs/:id/spectrum) — pass jobId through so ResultsPopup can.
              onResult(r, jobId, undefined, usedSpecies);
            }}
            renderResult={(r) => (
              <div>
                {(r?.detectors ?? []).map((d: any) => (
                  <div className="info-row" key={d.detector_id}>
                    <span className="k">
                      {d.detector_name} ({d.detector_type})
                    </span>
                    <span className="v">
                      {d.dose == null ? "n/a" : (Number(d.dose) * doseScale.factor).toExponential(3)}
                      {d.dose_unc != null
                        ? ` ± ${(Number(d.dose_unc) * doseScale.factor).toExponential(1)}`
                        : ""}{" "}
                      {doseScale.doseUnit}
                    </span>
                  </div>
                ))}
              </div>
            )}
          />
        </>
      )}

      {mode === "point" && (
        <>
          <p className="rayhint">
            Pure adjoint: dose to a <b>point detector</b> through a spherical shield. The
            environment enters from the source region and is scored with a Silicon dose
            response; both proton and electron environments can be applied (summed). The
            Results also plot the <b>transported spectrum at the detector</b> per species
            (proton / electron / photon) — a forward next-event estimate that matches the
            environment for penetrating energies and attenuates below the shield cutoff, so
            you can apply DD / SEE multipliers.
          </p>
          <label className="fieldrow" title="SRTC multigroup MC, or the Geant4 G4Adjoint EM app (electron/gamma only)">
            <span>transport engine</span>
            <select
              value={engine}
              onChange={(e) => setEngine(e.target.value as "srtc" | "geant4")}
            >
              <option value="srtc">SRTC (multigroup MC)</option>
              <option value="geant4" disabled={!geant4Available}>
                Geant4 (G4Adjoint, EM-only){geant4Available ? "" : " — unavailable"}
              </option>
            </select>
          </label>
          {engineIsG4 && (
            <div className="rayhint" style={{ marginTop: -2 }}>
              Geant4 adjoint (G4Adjoint) scores the <b>electron</b> (adj e⁻/γ) and{" "}
              <b>proton</b> (adjoint ionisation) environments; the per-species panel shows
              the dose attributed to each source. Neutron has no adjoint model and stays on
              SRTC. Dose comes from the adjoint app (scalar edep per run); the
              transported-spectrum overlay and adjoint track view are SRTC-only and are
              skipped here. Shield shape is taken from the deck geometry. Each run takes the
              loaded environment spectrum, normalised to its integral, so the dose is on
              the same basis as SRTC's: per day for a flux source, a total for a fluence.
            </div>
          )}
          {!geant4Available && (
            <div className="rayhint" style={{ marginTop: -2 }}>
              Geant4 engine unavailable — set <code>SRTC_G4_BIN</code> on the server to the
              compiled <code>exampleRMC01</code> binary to enable it.
            </div>
          )}
          <DetectorChecklist
            detectors={pointDets}
            selected={sel.selected}
            onToggle={sel.toggle}
            onAll={sel.all}
            onNone={sel.none}
          />
          <label className="fieldrow">
            <span>source region</span>
            <select
              value={sourceRegion}
              title="where the environment enters; auto = the outermost void, or a space region added to the run automatically"
              onChange={(e) =>
                setSourceRegion(e.target.value === "" ? "" : Number(e.target.value))
              }
            >
              <option value="">auto (space)</option>
              {voidRegions.map((r) => (
                <option key={r.id} value={r.id}>
                  {r.name} (void)
                </option>
              ))}
            </select>
          </label>
          <div className="rayhint">
            Shield geometry comes from the model: edit it on the Geometry tab.
          </div>
          <div className="row" style={{ alignItems: "flex-start", gap: 6 }}>
            {(["proton", "electron"] as Species[]).map((species) => (
              <div key={species} className="num" style={{ flex: 1, minWidth: 0 }}>
                <span>{species} spectra (Environment tab)</span>
                <div className="row" style={{ gap: 4, flexWrap: "wrap" }}>
                  {normalizedSources[species].length === 0 && (
                    <span className="k">none loaded</span>
                  )}
                  {normalizedSources[species].map((s) => (
                    <span
                      key={s.id}
                      className="chip"
                      title="each source is sampled independently and its dose kept separate, then summed — set on the Environment tab"
                    >
                      {s.meta.sourceFileName ?? species} · {s.points.length} pts
                    </span>
                  ))}
                </div>
              </div>
            ))}
          </div>
          <div className="checkrow" style={{ gap: 12 }}>
            <span>environments</span>
            <label className="checkrow" style={{ margin: 0 }}>
              <input type="checkbox" checked={useProton} onChange={(e) => setUseProton(e.target.checked)} />
              <span>proton</span>
            </label>
            <label className="checkrow" style={{ margin: 0 }}>
              <input
                type="checkbox"
                checked={useElectron}
                onChange={(e) => setUseElectron(e.target.checked)}
              />
              <span>electron</span>
            </label>
          </div>
          <label className="fieldrow" title="adjoint pseudo-particles launched per energy group (per detector-response bin)">
            <span>histories / bin</span>
            <input
              type="number"
              step={1000}
              value={pointHistories}
              onChange={(e) => setPointHistories(parseInt(e.target.value || "0", 10))}
            />
          </label>
          <div className="rayhint" style={{ marginTop: -2 }}>
            Adjoint particles launched <b>per energy bin</b> (per group) — the count per
            sampled adjoint source group, not a total.
          </div>
          <label className="checkrow">
            <input
              type="checkbox"
              checked={pointTracks}
              onChange={(e) => setPointTracks(e.target.checked)}
            />
            <span>trace adjoint tracks</span>
          </label>
          {pointTracks && (
            <div className="rayhint">
              Draws the adjoint paths (backward from the detector), colored by species — a
              separate fully-coupled pass, so secondaries appear under their own filter
              (proton/electron → bremsstrahlung photons; photons → knock-on electrons). The
              dose above still uses the validated single-block transport. Electrons diffuse
              (high scatter); protons are line-of-sight. Wireframe/hide the shell to see them.
            </div>
          )}
          <div className="detsection">
            <label className="checkrow">
              <input
                type="checkbox"
                checked={chargingOn}
                onChange={(e) => setChargingOn(e.target.checked)}
              />
              <span>modifiers: internal charging (pA/cm²)</span>
            </label>
            {chargingOn && (
              <>
                <div className="rayhint" style={{ marginTop: -2 }}>
                  Integrates each detector's transported <em>electron</em> spectrum into an
                  incident current density — the driver for deep-dielectric charging. Like
                  NIEL, this needs the flux at run time, so it adds a forward transport pass
                  (the run will take noticeably longer). Incident current only: no charge
                  deposition, conductivity or leakage model, and no threshold is applied.
                </div>
                <label className="num">
                  <span>electrons above</span>
                  <NumField
                    value={chargingEmin}
                    onCommit={setChargingEmin}
                    min={0}
                    style={{ width: 72 }}
                    title="Lower energy cut on the electron integral [MeV]. 100 keV is the conventional line between surface charging (a NASCAP-class problem) and the penetrating electrons that drive deep-dielectric charging."
                  />
                  <span>MeV</span>
                </label>
                {needsChargingWindow ? (
                  <>
                    <div className="row" style={{ alignItems: "flex-end", gap: 6 }}>
                      <span className="k">averaged over</span>
                      <DurationField
                        value={duration.value}
                        unit={duration.unit}
                        onChange={onDurationChange}
                        showDays
                      />
                    </div>
                    <div className="rayhint">
                      At least one loaded spectrum is a <em>fluence</em> (already
                      time-integrated), so it carries no duration of its own and the current
                      has to be averaged over one you give. Sources marked <em>flux</em> are
                      per-day rates and ignore this. Set the quantity per source on the
                      Environment tab.
                    </div>
                    {!(chargingDays > 0) && (
                      <div className="save-err">
                        enter the duration the fluence was accumulated over — without it there
                        is no time base to report a current against
                      </div>
                    )}
                  </>
                ) : (
                  <div className="rayhint">
                    Every loaded spectrum is a per-day <em>flux</em>, so the current is that
                    rate — no averaging window needed.
                  </div>
                )}
                {engineIsG4 && (
                  <div className="save-err">
                    the Geant4 engine returns dose only, with no group flux to integrate —
                    switch the transport engine above to SRTC to get a charging current
                  </div>
                )}
              </>
            )}
          </div>
          <div className="detsection">
            <label className="checkrow">
              <input type="checkbox" checked={nielOn} onChange={(e) => setNielOn(e.target.checked)} />
              <span>modifiers: displacement damage (NIEL)</span>
            </label>
            {nielOn && (
              <>
                <div className="rayhint" style={{ marginTop: -2 }}>
                  Folded with each detector's transported spectrum to give a displacement-damage
                  dose in the results. Compute it here from a detector's response material, or
                  upload a curve manually on the Environment tab (energy [MeV], damage [MeV·g⁻¹
                  per particle]) — either way it's shared between both tabs.
                </div>
                <div className="envrow">
                  <span className="envlabel">auto</span>
                  <button
                    title="compute NIEL curves for the selected detector's response material (Coulomb-elastic calculator; proton curve quantitative below ~30 MeV)"
                    onClick={async () => {
                      const first = [...sel.selected][0];
                      const slug =
                        first !== undefined ? detectorMaterials[first]?.slug : undefined;
                      if (!slug) {
                        setNielStatus("select a detector with a response material first");
                        return;
                      }
                      try {
                        setNielStatus(`computing NIEL for ${slug}…`);
                        const curves = await getNielCurves(slug);
                        setNielProton(curves.proton);
                        setNielElectron(curves.electron);
                        setNielStatus(`✓ computed for ${slug} — ${curves.caveat}`);
                      } catch (e) {
                        setNielStatus(e instanceof Error ? e.message : String(e));
                      }
                    }}
                  >
                    Compute from detector material
                  </button>
                </div>
                {nielStatus && <div className="rayhint">{nielStatus}</div>}
                <div className="envrow">
                  <span className="envlabel">proton</span>
                  <span className="k">
                    {nielProton.length >= 2 ? `${nielProton.length} pts` : "not set"}
                  </span>
                  <span className="envlabel" style={{ marginLeft: 12 }}>
                    electron
                  </span>
                  <span className="k">
                    {nielElectron.length >= 2 ? `${nielElectron.length} pts` : "not set"}
                  </span>
                </div>
                {nielProton.length < 2 && nielElectron.length < 2 && (
                  <div className="save-err">
                    load at least one damage function (≥ 2 points) — here or on the Environment tab
                  </div>
                )}
              </>
            )}
          </div>

          <RunProblems problems={pointBlockers} warnings={deckWarnings} />

          <div className="jobrunner">
            <button
              disabled={pointBusy}
              onClick={() => {
                if (pointBlockers.length > 0) {
                  console.warn("Run point adjoint: run blocked —", pointBlockers);
                  setPointStatus(
                    `error: ${pointBlockers.length} selection${pointBlockers.length > 1 ? "s" : ""} missing — see the list above`,
                  );
                  return;
                }
                runPoint();
              }}
            >
              {pointBusy ? "Running…" : "Run point adjoint"}
            </button>
            {prog && <ProgressBar label={prog.label} pct={prog.pct} />}
            {pointStatus && (
              <div className={pointStatus.startsWith("error") ? "save-err" : "rayhint"}>
                {pointStatus}
              </div>
            )}
            {/* A finished run that lands in a regime the adjoint is known to get
                wrong says so, next to the number it produced. */}
            {doseWarnings.map((w, i) => (
              <div className="dosewarning" key={`dosewarn-${i}`}>
                ⚠ {w}
              </div>
            ))}
          </div>
        </>
      )}
    </CollapsibleSection>
  );
}
