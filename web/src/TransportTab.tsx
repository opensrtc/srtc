import { usePersisted } from "./usePersisted";
import { CURVE_GEOMETRY, environmentKey, environmentLabel } from "./curveSource";
import { useEffect, useMemo, useRef, useState } from "react";
import type { MaterialEntry, SpectrumPoint } from "./api";
import { listForwardMaterials } from "./api";
import { curveRunProgress, type CurveJob, type CurveRun, type CurveRunBasis } from "./curveRun";
import type { HeavyIonSelection } from "./HeavyIonPanel";
import { CurveViewer } from "./CurveViewer";
import { recordRun } from "./runRecord";
import { CollapsibleSection } from "./CollapsibleSection";
import { NumField } from "./NumField";
import type { NormalizedSpectrumSource, Species, SpectrumTimeUnit } from "./spectrumUnits";
import { AddCurves, AddToMission } from "./mission/AddToMission";
import { ProgressBar } from "./ProgressBar";

/**
 * The dose-depth curve's configuration — everything a mission profile needs to
 * reproduce this curve, held by `App` rather than here.
 *
 * Lifted because this panel unmounts on every dock-panel switch: kept local,
 * a hand-built depth ladder and the chosen materials were lost the moment the
 * user looked at another tab, and nothing outside this component could read
 * them in order to save them.
 *
 * Transient UI (busy, status, the curve viewer) stays local.
 */
export interface DoseDepthSettings {
  /** Curve file stem; shown in the Raytrace tab's dropdown. */
  name: string;
  /** Optional subfolder under the curves dir. */
  outputFolder: string;
  depthUnit: "mm" | "g/cm²";
  /**
   * The depth ladder actually transported, one entry per target depth. This is
   * authoritative: min/max/points/spacing only auto-fill it, and a hand-edited
   * ladder has to survive a save/load unchanged.
   */
  depths: number[];
  depthMin: number;
  depthMax: number;
  numPoints: number;
  spacing: "linear" | "log";
  /** Also tally spectrum vs depth (charging / SEE). */
  spectra: boolean;
  /** Also displacement damage, in a part of the detector material this thick. */
  damage: boolean;
  damageThicknessUm: number;
  gcm2Set: string;
  /**
   * Shield and detector material by compendium slug. Slugs rather than resolved
   * `MaterialEntry`s: the entry (and its density) comes from
   * `listForwardMaterials()`, which resolves after mount, so storing a copy
   * would let the density drift away from the material it claims to describe.
   */
  materialSlug: string;
  detectorMaterialSlug: string;
  useProton: boolean;
  useElectron: boolean;
  withIons: boolean;
}

/** The curve name nobody chose; a saved mission replaces it with its own name. */
export const DEFAULT_CURVE_NAME = "mission_1d";

export function emptyDoseDepthSettings(): DoseDepthSettings {
  return {
    name: DEFAULT_CURVE_NAME,
    outputFolder: "",
    depthUnit: "mm",
    // Dose falls fastest in the first millimetre, so most of the points are there.
    depths: genDepthLadder(0, 50, 22, "log"),
    depthMin: 0,
    depthMax: 50,
    numPoints: 22,
    spacing: "log",
    spectra: false,
    damage: false,
    damageThicknessUm: 100,
    gcm2Set: "0,0.1,0.5,1,2,5,10,20",
    materialSlug: "",
    detectorMaterialSlug: "",
    useProton: true,
    useElectron: true,
    withIons: true,
  };
}

interface Props {
  normalizedSources: Record<Species, NormalizedSpectrumSource[]>;
  /// Mission duration: a curve built from flux sources is viewed as the total over it.
  duration: { value: number; unit: SpectrumTimeUnit };
  nielOn: boolean;
  nielProton: SpectrumPoint[];
  nielElectron: SpectrumPoint[];
  /// Heavy-ion environment picked on the Environment tab. Transported on the
  /// same depth ladder, in the same run, as the proton/electron dose curve.
  heavyIon: HeavyIonSelection | null;
  /** Slugs of the materials the model is made of. */
  modelMaterials: string[];
  settings: DoseDepthSettings;
  onSettingsChange: (patch: Partial<DoseDepthSettings>) => void;
  /// Applied mission profile, and the action that writes the live setup into
  /// it — the curve configuration is a mission's, not a session's.
  activeMission: string | null;
  /** With curve names: also add those curves to the mission. */
  onAddToMission: (curves?: string[]) => Promise<void>;
  /** Curves already added to the mission. */
  missionCurves: string[];
  /** The current or last curve run, held by `App` so it outlives this tab. */
  run: CurveRun;
  startRun: (jobs: CurveJob[], basis: CurveRunBasis) => void;
}

/// Auto-fill a target-depth ladder from min → max (inclusive), linearly or
/// log-spaced. Feeds the depths textarea; the user is free to hand-edit the
/// result afterward (a later min/max/points/spacing change overwrites it again).
/// A log ladder from 0 is the bare detector, then three decades up to max.
export function genDepthLadder(
  min: number,
  max: number,
  points: number,
  spacing: "linear" | "log",
): number[] {
  const n = Math.max(2, Math.round(points));
  const lo = Math.min(min, max);
  const hi = Math.max(min, max);
  if (spacing === "log") {
    if (lo <= 0 && hi > 0) {
      // 0 has no logarithm: keep it as the first depth and space the rest.
      return n === 2 ? [0, hi] : [0, ...genDepthLadder(hi / 1000, hi, n - 1, "log")];
    }
    const logLo = Math.log(Math.max(lo, 1e-6));
    const logHi = Math.log(Math.max(hi, 1e-6));
    return Array.from({ length: n }, (_, i) => Math.exp(logLo + ((logHi - logLo) * i) / (n - 1)));
  }
  return Array.from({ length: n }, (_, i) => lo + ((hi - lo) * i) / (n - 1));
}

// Readable precision for the depths textarea (5 sig figs, exponential outside
// the "normal" magnitude range).
function fmtDepth(v: number): string {
  if (v === 0) return "0";
  const abs = Math.abs(v);
  if (abs >= 1000 || abs < 0.001) return v.toExponential(4);
  return Number(v.toPrecision(5)).toString();
}

// Parse the depths textarea: one numeric value per line, deduped and sorted.
function parseDepthsText(text: string): number[] {
  const values = text
    .split(/\r?\n/)
    .map((s) => s.trim())
    .filter((s) => s.length > 0)
    .map(Number)
    .filter((n) => Number.isFinite(n) && n >= 0);
  return Array.from(new Set(values)).sort((a, b) => a - b);
}

// Display-only preview of the server's folder sanitization (viewer-server's
// `sanitize_folder`) — actual sanitization happens server-side regardless.
function sanitizeForPath(folder: string): string {
  return folder
    .split("/")
    .map((seg) => seg.replace(/[^A-Za-z0-9_-]/g, "_"))
    .filter((seg) => seg.length > 0 && seg !== "." && seg !== "..")
    .join("/");
}

/// The curve file a given configuration writes, as the Raytrace tab's dropdown
/// names it. Exported so a mission profile can find the curve its own settings
/// produced without duplicating the naming rule.
export function curveNameFor(s: DoseDepthSettings): string {
  const stem = s.name.trim().replace(/[^A-Za-z0-9_-]/g, "_") || "mission_1d";
  const folder = sanitizeForPath(s.outputFolder);
  return `${folder ? `${folder}/` : ""}${stem}.csv`;
}

// The two material <select>s (shield / detector) share the same compendium
// listing and fidelity grouping.
function MaterialOptionGroups({ materials }: { materials: MaterialEntry[] }) {
  return (
    <>
      <optgroup label="High-fidelity (pre-built)">
        {materials
          .filter((m) => m.prebuilt)
          .map((m) => (
            <option key={m.id} value={m.slug}>
              {m.name} ({m.density_g_cm3} g/cm³)
            </option>
          ))}
      </optgroup>
      <optgroup label="Analytic fallback (any compendium material)">
        {materials
          .filter((m) => !m.prebuilt)
          .map((m) => (
            <option key={m.id} value={m.slug}>
              {m.name} ({m.density_g_cm3} g/cm³)
            </option>
          ))}
      </optgroup>
    </>
  );
}

/** Progress with the time so far, which moves even while a stage has no count. */
function CurveProgressBar({
  startedAt,
  label,
  pct,
}: {
  startedAt: number;
  label: string;
  pct: number | null;
}) {
  const [now, setNow] = useState(() => Date.now());
  useEffect(() => {
    const t = window.setInterval(() => setNow(Date.now()), 1000);
    return () => window.clearInterval(t);
  }, []);
  const seconds = Math.max(0, Math.round((now - startedAt) / 1000));
  return <ProgressBar label={`${label} · ${seconds} s`} pct={pct} />;
}

// Build one 1D forward dose-depth curve from every currently-loaded spectrum
// source (both species, however many) — the server sums their per-depth doses;
// the curve lands in the curves dir and shows up in the Raytrace tab's
// dropdown, so a single raytrace gives total mission dose.
//
// Lives here rather than on the Environment tab because it is transport, not
// environment: Environment describes what is out there, this pushes it through
// slabs. Its spectrum inputs still come from Environment via `normalizedSources`.
export function TransportTab({
  normalizedSources,
  duration,
  nielOn,
  nielProton,
  nielElectron,
  heavyIon,
  modelMaterials,
  settings,
  onSettingsChange: set,
  activeMission,
  onAddToMission,
  missionCurves,
  run,
  startRun,
}: Props) {
  // Depth unit: g/cm² (areal density) is density-insensitive — the same ladder
  // means the same shielding for any material. Species toggles are independent
  // of the heavy-ion leg: a mission usually wants proton+electron dose AND a
  // heavy-ion LET spectrum, and neither should imply the other. `withIons` is
  // on by default whenever an environment is selected — a mission curve that
  // silently omits the GCR contribution is the failure mode this replaced, not
  // a feature.
  const {
    name,
    outputFolder,
    depthUnit,
    depthMin,
    depthMax,
    numPoints,
    spacing,
    spectra,
    gcm2Set,
    materialSlug,
    damage,
    damageThicknessUm,
    detectorMaterialSlug,
    useProton,
    useElectron,
    withIons,
  } = settings;

  const [error, setError] = useState<string | null>(null);
  const [viewCurve, setViewCurve] = useState<string | null>(null);

  // The textarea's raw text is local; the parsed ladder in `settings.depths` is
  // what runs and what a mission profile stores. Seeded from that ladder on
  // mount, so a hand-edited set of depths survives a tab switch.
  const [depthsText, setDepthsText] = useState(() => settings.depths.map(fmtDepth).join("\n"));
  // The ladder this textarea is currently showing. Lets the effect below tell
  // an edit made *here* from one applied from outside.
  const shownLadder = useRef(settings.depths);
  const editDepths = (text: string) => {
    setDepthsText(text);
    const parsed = parseDepthsText(text);
    shownLadder.current = parsed;
    set({ depths: parsed });
  };
  // Follow a ladder applied while this panel is open — loading a mission
  // profile. Skipped for our own edits: re-rendering the textarea from the
  // parsed ladder mid-keystroke would turn "1." back into "1".
  useEffect(() => {
    if (settings.depths === shownLadder.current) return;
    shownLadder.current = settings.depths;
    setDepthsText(settings.depths.map(fmtDepth).join("\n"));
  }, [settings.depths]);
  const regenDepths = (min: number, max: number, points: number, sp: "linear" | "log") =>
    editDepths(genDepthLadder(min, max, points, sp).map(fmtDepth).join("\n"));

  // Shield + detector material for the curve — the srtc-supported subset of the
  // compendium, resolved from the stored slug once the listing arrives.
  const [materials, setMaterials] = useState<MaterialEntry[]>([]);
  const material = materials.find((m) => m.slug === materialSlug) ?? null;
  const detectorMaterial = materials.find((m) => m.slug === detectorMaterialSlug) ?? null;
  // Uploaded damage functions ask for the damage curve by themselves.
  const ownDamage = nielOn && (nielProton.length >= 2 || nielElectron.length >= 2);
  const withDamage = damage || ownDamage;
  useEffect(() => {
    listForwardMaterials()
      .then((m) => {
        setMaterials(m);
        // Default the *slug*, and only when none is set: the listing resolves
        // after mount, and it must not overwrite a slug a mission just applied.
        const patch: Partial<DoseDepthSettings> = {};
        if (!materialSlug) {
          patch.materialSlug = (m.find((x) => x.slug === "aluminum") ?? m[0])?.slug ?? "";
        }
        if (!detectorMaterialSlug) {
          patch.detectorMaterialSlug = (m.find((x) => x.slug === "silicon") ?? m[0])?.slug ?? "";
        }
        if (patch.materialSlug || patch.detectorMaterialSlug) set(patch);
      })
      .catch(() => undefined);
    // Mount-only: re-running on a slug change would fight the user's choice.
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  // Every currently-loaded source of an enabled species with ≥2 points — what
  // actually feeds the curve. Edit sources on the Environment tab.
  const readySources = useMemo(
    () =>
      (["proton", "electron"] as Species[])
        .filter((sp) => (sp === "proton" ? useProton : useElectron))
        .flatMap((species) =>
          normalizedSources[species]
            .filter((s) => s.points.length >= 2)
            .map((s) => ({
              species,
              points: s.points,
              label: s.meta.sourceFileName ?? `${species} spectrum`,
              quantity: s.meta.quantity,
            })),
        ),
    [normalizedSources, useProton, useElectron],
  );
  // "rad/day" only when EVERY contributing source is a genuine flux (rate);
  // a fluence source is already time-integrated, so a curve built from it (or
  // a mix) is a one-shot total — "rad", not a daily rate (matches doseUnitLabel
  // elsewhere in the app).
  const rate = readySources.length > 0 && readySources.every((s) => s.quantity === "flux");

  const ionsOn = withIons && (heavyIon?.species.length ?? 0) > 0;

  // A curve is for one material. A layered model needs one of each to be compared
  // with its raytrace, on the same ladder in g/cm².
  const [perMaterial, setPerMaterial] = usePersisted("srtc.transport.perMaterial", true);
  const otherMaterials = materials.filter(
    (m) => m.slug !== materialSlug && modelMaterials.includes(m.slug),
  );

  const gen = () => {
    setError(null);
    if (readySources.length === 0) {
      setError("load at least one proton or electron spectrum on the Environment tab (≥2 points)");
      return;
    }
    const depths = settings.depths;
    if (depths.length === 0) {
      setError("add at least one target depth (one per line) in the depths box");
      return;
    }
    const ladder = depths.join(",");
    // g/cm² overrides mm in the CLI; the spectra preset only applies when the
    // curve itself is laddered in mm (otherwise one areal-density sweep serves both).
    const gcm2 = depthUnit === "g/cm²" ? ladder : spectra ? gcm2Set : undefined;
    const madeFrom = environmentLabel(
      readySources.map((s) => ({ species: s.species, file: s.label })),
      ionsOn ? heavyIon!.species.length : 0,
    );
    const request = {
      sources: readySources.map((s) => ({ particle: s.species, spectrum: s.points })),
      depths_mm: depthUnit === "mm" ? ladder : undefined,
      name,
      spectra,
      depths_g_cm2: gcm2,
      material: material?.slug,
      density: material?.density_g_cm3,
      detector_material: detectorMaterial?.slug,
      transport_geometry: CURVE_GEOMETRY,
      environment_key: environmentKey(readySources, ionsOn ? heavyIon : null),
      made_from: madeFrom,
      folder: outputFolder.trim() || undefined,
      rate,
      damage: withDamage,
      damage_thickness_um: withDamage ? damageThicknessUm : undefined,
      niel_proton: ownDamage && nielProton.length >= 2 ? nielProton : undefined,
      niel_electron: ownDamage && nielElectron.length >= 2 ? nielElectron : undefined,
      // The heavy-ion leg of the SAME run: same depth ladder, same shield and
      // detector material, results folded into the same curve file (a
      // heavy_ion dose column inside the total, plus the per-species summary
      // and the LET spectrum vs depth). Generating them together is what lets
      // a curve-mode raytrace include GCR dose without a second action.
      hi_environment: ionsOn ? (heavyIon!.file.split("/").pop() ?? heavyIon!.file) : undefined,
      hi_species: ionsOn ? heavyIon!.species.map((s) => s.name) : undefined,
      // The cut lives with the environment (Environment tab), so the curve's
      // ion leg and a raytrace of the same environment can never disagree.
      hi_min_energy_mev_per_nucleon: ionsOn ? heavyIon!.minEnergyMevPerNucleon : undefined,
    };
    const recorder = (shield: string) => (jobId: string, curve: string) =>
      void recordRun(jobId, "dose_depth", {
        species: [...new Set(readySources.map((s) => s.species))],
        heavyIon: ionsOn
          ? {
              file: heavyIon!.file,
              nSpecies: heavyIon!.species.length,
              minEnergyMevPerNucleon: heavyIon!.minEnergyMevPerNucleon,
            }
          : null,
        curve,
        label: `${shield} shield, ${depths.length} depths`,
      });
    const shield = material?.name ?? "aluminum";
    const stem = curveNameFor(settings).split("/").pop()!.replace(/\.csv$/, "");
    const toGcm2 = depthUnit === "mm" ? (material?.density_g_cm3 ?? 2.6989) / 10 : 1;
    startRun(
      [
        { material: shield, request, onStarted: recorder(shield) },
        ...(perMaterial ? otherMaterials : []).map((m) => ({
          material: m.name,
          request: {
            ...request,
            name: `${stem}_${m.slug}`,
            material: m.slug,
            density: m.density_g_cm3,
            depths_mm: undefined,
            depths_g_cm2: depths.map((d) => d * toGcm2).join(","),
            spectra: false,
          },
          onStarted: recorder(m.name),
        })),
      ],
      { madeFrom, nSources: readySources.length, ions: ionsOn },
    );
  };

  // Open the curve when its run ends in front of the user; a run that ended
  // while another tab was open waits under its "view" button.
  const seenFinished = useRef(run.finished);
  useEffect(() => {
    if (run.finished === seenFinished.current) return;
    seenFinished.current = run.finished;
    if (!run.error && run.curves.length > 0) setViewCurve(run.curves[0]);
  }, [run]);

  const progress = curveRunProgress(run);
  const addable = run.curves.filter((c) => !missionCurves.includes(c));
  const addCurves = !run.busy && run.curves.length > 0 && (
    <AddCurves
      n={run.curves.length}
      added={addable.length === 0 && activeMission !== null}
      mission={activeMission}
      onAdd={() => {
        // With no mission applied this opens the Mission panel, under the popup.
        if (!activeMission) setViewCurve(null);
        return onAddToMission(run.curves);
      }}
    />
  );

  return (
    <CollapsibleSection title="1D transport" className="tabpanel">
      <div className="dosecurve">
        <div className="rayhint">
          Combined mission dose-depth curve from everything loaded on the Environment tab —
          proton and electron spectra plus, when one is selected, the heavy-ion (GCR)
          environment. All of it is transported through the same depth ladder in one run,
          doses are summed at each depth, and the per-particle breakdown (including the
          heavy-ion column and the LET spectrum vs depth) is shown when you view the curve.
          Each depth is the dose at the centre of a <b>solid sphere</b> of that radius.
        </div>
        <div className="row" style={{ alignItems: "center", gap: 12 }}>
          <span className="k">dose curve species</span>
          <label style={{ display: "flex", alignItems: "center", gap: 4 }}>
            <input
              type="checkbox"
              checked={useProton}
              onChange={(e) => set({ useProton: e.target.checked })}
            />
            <span>proton</span>
          </label>
          <label style={{ display: "flex", alignItems: "center", gap: 4 }}>
            <input
              type="checkbox"
              checked={useElectron}
              onChange={(e) => set({ useElectron: e.target.checked })}
            />
            <span>electron</span>
          </label>
        </div>
        <div className="row" style={{ alignItems: "center", gap: 6, flexWrap: "wrap" }}>
          {!heavyIon ? (
            <span className="rayhint">
              no heavy-ion environment selected — pick one in the Environment tab to add GCR
              dose and a LET spectrum to this curve
            </span>
          ) : (
            <>
              <label
                className="checkrow"
                style={{ margin: 0 }}
                title={`${heavyIon.file} — transported on the same depth ladder, into the same curve file`}
              >
                <input
                  type="checkbox"
                  checked={withIons}
                  onChange={(e) => set({ withIons: e.target.checked })}
                />
                <span>
                  transport {heavyIon.species.length} heavy-ion species (GCR)
                </span>
              </label>
              {withIons && (
                <span
                  className="k"
                  title="set on the Environment tab, so this curve and a raytrace of the same environment always use the same cut"
                >
                  cut ≥ {heavyIon.minEnergyMevPerNucleon} MeV/u
                </span>
              )}
            </>
          )}
        </div>
        {ionsOn && (
          <div className="rayhint">
            {rate ? (
              <>
                Ion dose lands in a <b>heavy_ion</b> column inside the curve's total (rad/day),
              </>
            ) : (
              <>
                Ion dose lands in a <b>heavy_ion</b> column in rad/day that is <b>not</b> added
                to the total: the total is a fluence dose in rad, and the ions are a per-day
                flux,
              </>
            )}{" "}
            alongside a
            per-species <b># HI</b> summary and the silicon <b># LET</b> spectrum at each
            depth. Ions below {heavyIon?.minEnergyMevPerNucleon ?? 10} MeV/u are dropped from
            transport and from the LET spectrum (their range is microscopic but their LET is
            not). Fragments are not produced, so ion flux at depth is a lower bound; LET is
            unrestricted, an upper bound for thin sensitive volumes.
          </div>
        )}
        <div className="row" style={{ gap: 6, flexWrap: "wrap" }}>
          {readySources.length === 0 && (
            <span className="rayhint">
              no sources loaded yet — add one in the Environment tab's "Source environment"
            </span>
          )}
          {readySources.map((s, i) => (
            <span className="chip" key={`${s.species}-${i}`} title="edit sources on the Environment tab">
              {s.species}: {s.label} · {s.points.length} pts
            </span>
          ))}
        </div>
        <div className="row" style={{ alignItems: "center", gap: 6 }}>
          <label className="num" style={{ flex: 2, minWidth: 0 }}>
            <span>curve name</span>
            <input
              value={name}
              onChange={(e) => set({ name: e.target.value })}
              placeholder="e.g. leo_600km_5yr"
              title="names the generated curve file — shown in the Raytrace tab's curve dropdown and this popup's title"
            />
          </label>
          <label className="num" style={{ flex: 2, minWidth: 0 }}>
            <span>output folder (optional)</span>
            <input
              value={outputFolder}
              onChange={(e) => set({ outputFolder: e.target.value })}
              placeholder="e.g. leo_600km (nests under the curves dir)"
              title="organizes this mission's curve set into a subfolder under the server's curves directory"
            />
          </label>
          <span className="k" title="the curve file this run writes (a single file — SEE spectra and NIEL, if enabled, are appended into it)">
            → {curveNameFor(settings)}
          </span>
        </div>
        <div className="row" style={{ alignItems: "center", gap: 6 }}>
          <label className="num" style={{ flex: 1, minWidth: 0 }}>
            <span>shield material</span>
            <select
              value={materialSlug}
              onChange={(e) => set({ materialSlug: e.target.value })}
            >
              <MaterialOptionGroups materials={materials} />
            </select>
          </label>
          <label className="num" style={{ flex: 1, minWidth: 0 }}>
            <span>detector material</span>
            <select
              value={detectorMaterialSlug}
              title="detector response material for the dose tally (compendium)"
              onChange={(e) => set({ detectorMaterialSlug: e.target.value })}
            >
              <MaterialOptionGroups materials={materials} />
            </select>
          </label>
        </div>
        {otherMaterials.length > 0 && (
          <label className="checkrow">
            <input
              type="checkbox"
              checked={perMaterial}
              onChange={(e) => setPerMaterial(e.target.checked)}
            />
            <span>
              also one for each other material in the model:{" "}
              {otherMaterials.map((m) => m.name).join(", ")}
            </span>
          </label>
        )}
        <div className="row" style={{ alignItems: "center", gap: 6, flexWrap: "wrap" }}>
          <label className="num">
            <span>depth unit</span>
            <select
              value={depthUnit}
              title="g/cm² (areal density) gives density-insensitive depths — the same ladder for any shield material"
              onChange={(e) => set({ depthUnit: e.target.value as "mm" | "g/cm²" })}
            >
              <option value="mm">mm</option>
              <option value="g/cm²">g/cm²</option>
            </select>
          </label>
          <label className="num">
            <span>min {depthUnit}</span>
            <NumField
              value={depthMin}
              min={0}
              onCommit={(v) => {
                set({ depthMin: v });
                regenDepths(v, depthMax, numPoints, spacing);
              }}
              title={`shallowest auto-fill depth [${depthUnit}]`}
            />
          </label>
          <label className="num">
            <span>max {depthUnit}</span>
            <NumField
              value={depthMax}
              min={0.001}
              onCommit={(v) => {
                set({ depthMax: v });
                regenDepths(depthMin, v, numPoints, spacing);
              }}
              title={`deepest auto-fill depth [${depthUnit}]`}
            />
          </label>
          <label className="num">
            <span>points</span>
            <NumField
              value={numPoints}
              min={2}
              max={500}
              onCommit={(v) => {
                const n = Math.round(v);
                set({ numPoints: n });
                regenDepths(depthMin, depthMax, n, spacing);
              }}
              title="number of depths to auto-fill below"
            />
          </label>
          <label className="num">
            <span>spacing</span>
            <select
              value={spacing}
              title="linear or logarithmic depth sampling for the auto-fill"
              onChange={(e) => {
                const sp = e.target.value as "linear" | "log";
                set({ spacing: sp });
                regenDepths(depthMin, depthMax, numPoints, sp);
              }}
            >
              <option value="linear">Linear</option>
              <option value="log">Logarithmic</option>
            </select>
          </label>
        </div>
        <div className="row" style={{ alignItems: "stretch", gap: 6 }}>
          <label className="num depthbox" style={{ flex: 1 }}>
            <span>target depths ({depthUnit}) — one per line</span>
            <textarea
              value={depthsText}
              onChange={(e) => editDepths(e.target.value)}
              rows={6}
              spellCheck={false}
              title="each line is one shield thickness sampled for the dose-depth curve; auto-filled from min/max/points/spacing above, or edit/expand freely"
            />
          </label>
        </div>
        <div className="row" style={{ alignItems: "center", gap: 6 }}>
          <button disabled={run.busy} onClick={gen} style={{ marginLeft: "auto" }}>
            {run.busy ? "Running…" : "Generate curve"}
          </button>
        </div>
        {run.busy && <CurveProgressBar startedAt={run.startedAt} {...progress} />}
        {run.curves.length > 0 && (
          <div className="save-ok">
            ✓{" "}
            {run.curves.map((c) => (
              <button key={c} className="chip" title="view this curve" onClick={() => setViewCurve(c)}>
                {c}
              </button>
            ))}{" "}
            ready · {run.madeFrom}
          </div>
        )}
        {addCurves}
        {(error ?? run.error) && <div className="save-err">{error ?? run.error}</div>}
        <div className="row" style={{ alignItems: "center", gap: 6 }}>
          <label style={{ display: "flex", alignItems: "center", gap: 4 }}>
            <input
              type="checkbox"
              checked={spectra}
              onChange={(e) => set({ spectra: e.target.checked })}
            />
            <span>also spectrum vs depth (charging / SEE)</span>
          </label>
          {spectra && depthUnit === "mm" && (
            <label className="num" style={{ marginLeft: "auto" }}>
              <span>g/cm² depths</span>
              <select value={gcm2Set} onChange={(e) => set({ gcm2Set: e.target.value })}>
                <option value="0,0.1,0.5,1,2,5,10,20">0–20 (fine)</option>
                <option value="0,0.5,1,2,5,10,20,30,50">0–50</option>
                <option value="0,1,2,5,10,20,50,100">0–100 (coarse)</option>
              </select>
            </label>
          )}
        </div>
        {spectra && (
          <div className="rayhint">
            proton→proton+neutron, electron→electron+photon at each g/cm² depth, appended to the
            same curve file as a second section; the raytrace tab auto-uses it to show
            interpolated spectra per detector.
          </div>
        )}
        <div className="row" style={{ alignItems: "center", gap: 6 }}>
          <label style={{ display: "flex", alignItems: "center", gap: 4 }}>
            <input
              type="checkbox"
              checked={withDamage}
              disabled={ownDamage}
              onChange={(e) => set({ damage: e.target.checked })}
            />
            <span>also displacement damage vs depth</span>
          </label>
          {withDamage && (
            <label className="num" style={{ marginLeft: "auto" }}>
              <span>part thickness [µm]</span>
              <NumField
                value={damageThicknessUm}
                min={0.01}
                title="thickness of the part whose damage is wanted; a particle that stops in the part does less damage than its arrival energy suggests"
                onCommit={(v) => set({ damageThicknessUm: v })}
              />
            </label>
          )}
        </div>
        {withDamage && (
          <div className="rayhint">
            Proton, electron and shield-made neutron damage [MeV/g] in{" "}
            {detectorMaterial?.name ?? "the detector material"}
            {ownDamage
              ? ", with the damage (NIEL) functions uploaded on the Environment tab."
              : ", with calculated damage functions. Upload your own on the Environment tab."}{" "}
            Heavy-ion damage is not included. The curve is for a part touching its shield: inside a
            hollow box electrons read 1.5–2.5 times high, so use Adjoint MC there.
          </div>
        )}
        {(addable.length === 0 || run.busy) && (
          <AddToMission
            active={activeMission}
            onAdd={onAddToMission}
            what="this dose-depth curve setup"
          />
        )}
        {viewCurve && (
          <CurveViewer
            curveName={viewCurve}
            duration={duration}
            action={run.curves.includes(viewCurve) ? addCurves : null}
            onClose={() => setViewCurve(null)}
          />
        )}
      </div>

    </CollapsibleSection>
  );
}
