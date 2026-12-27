import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import {
  basisFromSummaries,
  describeRunBasis,
  summarizeSource,
  type RunBasis,
  type SourceSummary,
} from "./runBasis";
import {
  getDefaultSpectra,
  listCurvesWithSources,
  listMaterials,
  startBuildAdjointData,
  startBuildMaterial,
  waitForJob,
  loadGeometry,
  loadProjectFromServer,
  LoadRequest,
  MaterialEntry,
  PointDetector,
  RaysModel,
  RegionView,
  saveDeck,
  saveMissionProfile,
  saveProjectToServer,
  SaveRequest,
  SceneModel,
  setCellMaterial,
  SpectrumPoint,
  Track,
  traceRays,
  traceRaysMany,
  UserShape,
} from "./api";
import type { AuthConfig, Me } from "./auth";
import {
  clearLocalState,
  fetchAuthConfig,
  fetchMe,
  logout,
  setUnauthorizedHandler,
} from "./auth";
import { AccountMenu } from "./AccountMenu";
import { LoginScreen } from "./LoginScreen";
import { detectorsToCsv, parseDetectorCsv } from "./detectorCsv";
import { shiftDetectorKeys, shiftSelectedDetector } from "./detectorIds";
import { ProjectPanel } from "./ProjectPanel";
import { Scene } from "./Scene";
import { Toolbar } from "./Toolbar";
import { InfoPanel } from "./InfoPanel";
import { DeckLoader } from "./DeckLoader";
import { ShapeBuilder } from "./ShapeBuilder";
import { StepImportPanel } from "./StepImportPanel";
import { SaveDeck } from "./SaveDeck";
import { RaysPanel } from "./RaysPanel";
import { DetectorStepper } from "./DetectorStepper";
import {
  activeDetector,
  EMPTY_RAY_SET,
  raysFor,
  raySetIsEmpty,
  stepDetector,
  trackDetectorIds,
  tracksForDetector,
  type PointDetectorRef,
  type RaySet,
} from "./detectorView";
import { ReadinessStrip } from "./ReadinessStrip";
import type { RaysViewMode } from "./RaysView";
import { DockPanel, MenuBar } from "./MenuBar";
import { EnvironmentTab, Species } from "./EnvironmentTab";
import type { HeavyIonSelection } from "./HeavyIonPanel";
import { useMissionSettings, type MissionSettings } from "./mission/useMission";
import { MissionPanel } from "./mission/MissionPanel";
import {
  buildMissionProfile,
  collectEmbeddedHeavyIon,
  resolveMissionHeavyIon,
} from "./mission/missionIo";
import { getCurve } from "./api";
import {
  missionFileName,
  parseMission,
  settingsFromMission,
  type MissionProfile,
  type MissionResults,
} from "./mission/missionTypes";
import {
  curveDoseUnit,
  defaultSpectrumMeta,
  missionScaleForRate,
  normalizeSpectrum,
  NormalizedSpectrumSource,
  SpectrumSourceEntry,
  SpectrumSourceMeta,
} from "./spectrumUnits";
import { RaytraceTab } from "./RaytraceTab";
import { Forward3dTab, type ScoringChoice } from "./Forward3dTab";
import { ResultsTab } from "./ResultsTab";
import { downloadHtml, reportFileName, reportHtml } from "./report/reportHtml";
import { summaryFromRaytrace, summaryFromResult, type ReportSummary } from "./report/runReport";
import { TransportTab } from "./TransportTab";
import { useCurveRun } from "./curveRun";
import { environmentKeys, type CurveRecord } from "./curveSource";
import { curveNamedAfter, missionOwnsCurve, MissionCurvesContext } from "./mission/missionCurves";
import { AdjointTab, SpectrumFetcher } from "./AdjointTab";
import { DetectorsTab } from "./DetectorsTab";
import { GeometryExplorer, shapeTitle, subtreeVisState } from "./GeometryExplorer";
import { DetectorsSection } from "./GeometryTree";
import { IntegrityPanel } from "./IntegrityPanel";
import { RenderMode, ShapeContextMenu } from "./ShapeContextMenu";
import { ResultsPopup } from "./ResultsPopup";
import { setRunContext } from "./runRecord";
import BuildInfo from "./BuildInfo";
import { ChainRow, chainRows } from "./TransformChain";
import { isNoRotation } from "./transform";
import { MaterialBuilder } from "./MaterialBuilder";
import { particleColor } from "./colormap";
import {
  addTrackBatch,
  EMPTY_TRACK_BUFFER,
  flattenTracks,
  TrackBatchKey,
  TrackRunBuffer,
} from "./trackBuffer";
import {
  add3,
  addAssemblyNestedFromPaths,
  addGroupWithShapes,
  addShapeToGroup,
  addSubGroup,
  ancestorOffset,
  emptyRoot,
  findNode,
  flattenNodeIds,
  mapShapes,
  flattenTree,
  groupOffset,
  GroupNode,
  listGroups,
  listShapes,
  moveNode,
  removeNode,
  renameNode,
  setGroupTranslate,
  setGroupRotate,
  nodePath,
  TreeNode,
  setMaterialInSubtree,
  setShapePosition,
  shapePosition,
  shapeRegionNames,
  subtreeShapeIds,
  updateNthShape,
  updateShapeById,
  moveShapesToNewGroup,
  removeNodes,
  shapeRows,
  updateShapes,
} from "./tree";
import {
  clickSelection,
  displayName,
  EMPTY_FILTER,
  filterIsEmpty,
  indexImports,
  matchParts,
  partInfoFor,
  type PartFilter,
  type PartRow,
} from "./partFilter";
import type { ExplorerParts } from "./GeometryExplorer";
import { listStepImports, type StepImportSummary } from "./api";
import { ViewMode, ViewRequest } from "./CameraRig";
import { signLegacyCellDensities } from "./deckDensity";
import { isUnassigned, pickedMaterial } from "./voidMaterial";

type SaveStatus = { ok: boolean; message: string } | null;

// The world position a detector "attached to" a tree node (`PointDetector.group`
// — a group OR a shape node id, ids are unique across both) resolves to: a
// group's cumulative translate; a STEP-imported mesh_part's resolved scene
// transform (the CAD assembly's true instance placement — the whole reason a
// part-attached detector can track a part that moves, see Fix 1's ancestorOffset
// comment in tree.ts); any other shape's local center/base plus ancestor group
// translate. Returns null when the node/region can't be resolved yet (e.g. the
// scene hasn't loaded, or a stale reference to a deleted node).
// The scene region backing a shape node: user shapes occupy the last
// `shapesCount` regions, in `flattenNodeIds` order.
function regionForShapeNode(
  tree: GroupNode,
  scene: SceneModel | null,
  shapesCount: number,
  nodeId: string,
) {
  if (!scene) return null;
  const i = flattenNodeIds(tree).indexOf(nodeId);
  if (i < 0) return null;
  return scene.regions[scene.regions.length - shapesCount + i] ?? null;
}

// Centre of the union of the world AABBs of every shape in `nodeIds`.
function boundsCentre(
  tree: GroupNode,
  scene: SceneModel | null,
  shapesCount: number,
  nodeIds: string[],
): [number, number, number] | null {
  const min: [number, number, number] = [Infinity, Infinity, Infinity];
  const max: [number, number, number] = [-Infinity, -Infinity, -Infinity];
  let any = false;
  for (const id of nodeIds) {
    const b = regionForShapeNode(tree, scene, shapesCount, id)?.bounds;
    if (!b) continue;
    any = true;
    for (let k = 0; k < 3; k++) {
      min[k] = Math.min(min[k], b[0][k]);
      max[k] = Math.max(max[k], b[1][k]);
    }
  }
  return any ? [(min[0] + max[0]) / 2, (min[1] + max[1]) / 2, (min[2] + max[2]) / 2] : null;
}

// The world position a detector "attached to" a tree node (`PointDetector.group`
// — a group OR a shape node id, ids are unique across both) resolves to.
//
// Parts and groups anchor on the CENTRE OF THEIR GEOMETRY, not on their placement
// origin. For a STEP part those are different points: the instance transform's
// translation is where the part's local origin lands, and CAD exporters author
// parts in assembly coordinates, so that origin is routinely outside the part
// entirely (median 0.95 cm away on the Scania 8x4 assembly, worst case 5.15 m).
// Anchoring on it put "+ Add detector here" detectors nowhere near the component
// they were attached to. Likewise a group's `translate` is (0,0,0) for an imported
// assembly, so group-attached detectors all piled onto the world origin.
//
// Both fall back to the old placement-origin behaviour when bounds are unavailable
// (scene not loaded yet, or a region the server could not bound). CSG shapes keep
// anchoring on their own local position — that was already the shape's centre for
// boxes and spheres, and changing it would silently move existing detectors.
function nodeWorldAnchor(
  tree: GroupNode,
  scene: SceneModel | null,
  shapesCount: number,
  nodeId: string,
): [number, number, number] | null {
  const node = findNode(tree, nodeId);
  if (node?.kind === "group") {
    return boundsCentre(tree, scene, shapesCount, flattenNodeIds(node)) ?? groupOffset(tree, nodeId);
  }
  const g = groupOffset(tree, nodeId);
  if (g) return g;
  if (!node || node.kind !== "shape") return null;
  if (node.shape.kind === "mesh_part") {
    const centre = boundsCentre(tree, scene, shapesCount, [nodeId]);
    if (centre) return centre;
    const region = regionForShapeNode(tree, scene, shapesCount, nodeId);
    if (!region || region.render.type !== "mesh_instance") return null;
    const t = region.render.transform;
    return [t[3], t[7], t[11]];
  }
  const anc = ancestorOffset(tree, nodeId) ?? [0, 0, 0];
  return add3(anc, shapePosition(node.shape));
}

// Nested detectors store coords relative to their attach target (a group or a
// part, see `nodeWorldAnchor`); resolve to absolute for the backend (which is
// tree-unaware). `scene` is used only for part-attached detectors — best-effort
// from whatever scene is currently on hand; self-corrects once a fresh one
// loads (the same bootstrapping already used for the geometry-token echo).
function resolveDetectors(
  dets: PointDetector[],
  tree: GroupNode,
  scene: SceneModel | null,
): PointDetector[] {
  const shapesCount = flattenNodeIds(tree).length;
  return dets.map((d) => {
    const off = d.group ? nodeWorldAnchor(tree, scene, shapesCount, d.group) : null;
    return off
      ? { x: d.x + off[0], y: d.y + off[1], z: d.z + off[2], name: d.name }
      : { x: d.x, y: d.y, z: d.z, name: d.name };
  });
}

// The base deck the geometry is layered on: a server path or uploaded text. The viewer
// owns all point detectors (it imports the deck's on load), so every request built from
// the base carries `omit_deck_point_detectors: true` to drop the deck's own point cards.
type BaseSource = { path?: string; deck_text?: string; omit_deck_point_detectors?: boolean };

// `colorOverrides`/`renderModes`/`detectorMaterials` are keyed by backend-assigned
// region/detector ids, which are only stable across a reload because scene building
// is a deterministic function of (base, tree, userDetectors) — see the geometry-build
// cache key in crates/viewer-server/src/scene.rs. `keys` snapshots each entry's id+name
// at save time so a reload can drop (rather than silently misapply) any entry whose
// id now names something else — e.g. a referenced STEP mesh changed externally.
interface KeyedMap<T> {
  entries: Record<number, T>;
  keys: { id: number; name: string }[];
}

// Version 3 adds group rotations (GroupNode.rotate) and mesh-part placement
// rotations. A project is written as 3 ONLY when it actually uses one: a viewer
// predating rotations ignores unknown fields, so it would load a rotated project
// and silently place every affected part by translation alone. Refusing to load
// is the right failure there, but refusing every rotation-free project along with
// it would break interoperability for no reason — so the version is chosen per
// project, not per build. Loading accepts 1, 2 and 3.
const PROJECT_VERSION = 3 as const;
const PROJECT_VERSION_NO_ROTATION = 2 as const;

/// Does this tree use anything a pre-rotation viewer would misinterpret?
function usesRotation(node: TreeNode): boolean {
  if (node.kind === "shape") {
    return node.shape.kind === "mesh_part" && !isNoRotation(node.shape.rotation);
  }
  return !isNoRotation(node.rotate) || node.children.some(usesRotation);
}

// Browser-local backup of the current session (geometry, detectors, materials,
// colors, source spectra — the same shape as a saved .srtcproj.json), written
// automatically on every change and restored on the next page load. This is
// the fix for "accidentally refreshed and lost my geometry" — it only ever
// holds a *pointer-sized* snapshot of session config, never run results
// (dose/spectra/tracks): those stay server-side, referenced by job id (see
// `JobRunner`'s `persistKey`) rather than duplicated into localStorage.
const AUTOSAVE_KEY = "srtc.autosave.project";
/// Server-side mirror of the browser autosave, under the signed-in account's home
/// (`<home>/autosave/session.json`). Survives a cleared browser, a private window
/// and a different machine — which localStorage does not, and which is the normal
/// case on a shared install. The explicit Save in ProjectPanel remains the durable,
/// user-named copy; this is the unnamed working state that precedes it.
const SERVER_AUTOSAVE_PATH = "autosave/session.json";

// A full viewer session — geometry, detectors, materials, colors, and the source
// spectra — as one portable JSON file (see ProjectPanel.tsx / the CSV-only detector
// list in detectorCsv.ts for a narrower export).
interface SrtcProject {
  version: typeof PROJECT_VERSION | typeof PROJECT_VERSION_NO_ROTATION;
  /// Present when the base deck's cell densities are signed as MCNP signs them
  /// (negative g/cm³). A project without it was saved under the old rule, where
  /// g/cm³ was written positive, and is re-signed on load (see deckDensity.ts).
  /// A marker, not a version: an older viewer reads either sign as g/cm³, so it
  /// still loads a project that carries this.
  cellDensities?: "signed";
  base: BaseSource | null;
  tree: GroupNode;
  userDetectors: PointDetector[];
  detectorMaterials: KeyedMap<{ id: number; name: string; slug: string }>;
  colorOverrides: KeyedMap<string>;
  renderModes: KeyedMap<RenderMode>;
  /// Any number of named spectrum sources per species (e.g. a trapped-radiation
  /// source plus a plasma source) — each keeps its own unit convention.
  sources: Record<Species, { meta: SpectrumSourceMeta }[]>;
  /// Shared displacement-damage (NIEL) curves — one per species, independent
  /// of how many spectrum sources feed that species.
  nielOn: boolean;
  nielProton: SpectrumPoint[];
  nielElectron: SpectrumPoint[];
}

// Version-1 project shape (single spectrum per species, no DDD curves) — read
// for backward compatibility when loading an older saved project.
interface SrtcProjectV1 {
  version: 1;
  base: BaseSource | null;
  tree: GroupNode;
  userDetectors: PointDetector[];
  detectorMaterials: KeyedMap<{ id: number; name: string; slug: string }>;
  colorOverrides: KeyedMap<string>;
  renderModes: KeyedMap<RenderMode>;
  proton: SpectrumPoint[];
  electron: SpectrumPoint[];
}

function keyedMap<T>(rec: Record<number, T>, nameOf: (id: number) => string | undefined): KeyedMap<T> {
  return {
    entries: rec,
    keys: Object.keys(rec)
      .map(Number)
      .map((id) => ({ id, name: nameOf(id) ?? "" })),
  };
}

// Restore a KeyedMap against the fresh scene: an entry is kept only if its id
// still names the same region/detector it did at save time. `dropped` collects
// a label per stale entry for the caller's status message.
function restoreKeyedMap<T>(
  km: KeyedMap<T>,
  currentNames: Map<number, string>,
  label: string,
  dropped: string[],
): Record<number, T> {
  const next: Record<number, T> = {};
  for (const k of km.keys) {
    if (currentNames.get(k.id) === k.name) {
      next[k.id] = km.entries[k.id];
    } else {
      dropped.push(`${label} "${k.name}"`);
    }
  }
  return next;
}

/** What the signed-in session looks like to the viewer. */
export interface Account {
  me: Me;
  config: AuthConfig;
  signOut: () => void;
}

/**
 * Sign-in gate.
 *
 * Asks the server whether it requires accounts before rendering anything. With
 * `SRTC_AUTH=off` it reports `auth_enabled: false` and this falls straight
 * through to the viewer, so a native dev run never sees a login screen.
 *
 * When a session expires mid-use the login form comes back as an overlay with
 * the viewer still mounted behind it — re-authenticating must not throw away the
 * geometry someone is halfway through building.
 */
/// The shipped AP9 / AE9 examples are one day of the environment, so they load
/// as a per-day flux: their dose is a rate (rad/day) with a mission dose beside
/// it. An uploaded spectrum still starts as a fluence until the user says so.
const SHIPPED_EXAMPLE_BASIS = {
  quantity: "flux",
  timeUnit: "days",
  timeMultiplier: 1,
} as const;

/// A run result with every per-day figure multiplied by `k`, for the exported
/// report, which states results as the viewer shows them (see `missionScale`).
/// Charging is left alone: a current is a rate whatever the mission length.
function scaleRunResult(result: any, k: number): any {
  if (k === 1 || !Array.isArray(result?.detectors)) return result;
  const mul = (v: unknown) => (typeof v === "number" ? v * k : v);
  const mulMap = (m: unknown) =>
    m && typeof m === "object"
      ? Object.fromEntries(Object.entries(m as Record<string, unknown>).map(([n, v]) => [n, mul(v)]))
      : m;
  return {
    ...result,
    detectors: result.detectors.map((d: any) => ({
      ...d,
      dose: mul(d.dose),
      dose_unc: mul(d.dose_unc),
      flux: Array.isArray(d.flux) ? d.flux.map(mul) : d.flux,
      per_species: mulMap(d.per_species),
      per_source: Array.isArray(d.per_source)
        ? d.per_source.map((x: any) => ({ ...x, dose: mul(x.dose), dose_unc: mul(x.dose_unc) }))
        : d.per_source,
      niel: d.niel
        ? { ...d.niel, total: mul(d.niel.total), unc: mul(d.niel.unc), byParticle: mulMap(d.niel.byParticle) }
        : d.niel,
    })),
  };
}

/// The shipped example environment has no upload name; give it one that says
/// what it is, so a result never reads "unnamed spectrum".
function shippedName(file: string | undefined): string {
  return file ? `${file} (shipped example)` : "shipped example spectrum";
}

export function App() {
  const [config, setConfig] = useState<AuthConfig | null>(null);
  const [me, setMe] = useState<Me | null>(null);
  const [expired, setExpired] = useState(false);
  const [fatal, setFatal] = useState<string | null>(null);

  useEffect(() => {
    let cancelled = false;
    void (async () => {
      try {
        const cfg = await fetchAuthConfig();
        if (cancelled) return;
        setConfig(cfg);
        setMe(await fetchMe());
      } catch (e) {
        if (!cancelled) setFatal(e instanceof Error ? e.message : String(e));
      }
    })();
    return () => {
      cancelled = true;
    };
  }, []);

  // Any 401 from anywhere in the app lands here.
  useEffect(() => {
    setUnauthorizedHandler(() => {
      setMe((current) => {
        if (current) setExpired(true);
        return null;
      });
    });
    return () => setUnauthorizedHandler(null);
  }, []);

  const signOut = useCallback(() => {
    void logout().finally(() => {
      // Drop the autosaved project and the persisted run settings. Without this,
      // signing in as somebody else on a shared browser would restore the
      // previous user's geometry under their account.
      clearLocalState();
      setMe(null);
      setExpired(false);
      // A full reload is the honest way to clear ~55 pieces of viewer state.
      window.location.reload();
    });
  }, []);

  if (fatal) {
    return (
      <div className="auth-overlay">
        <div className="auth-modal">
          <div className="auth-brand">SRTC</div>
          <div className="save-err">Cannot reach the server: {fatal}</div>
        </div>
      </div>
    );
  }
  if (!config) return <div className="auth-overlay" />;

  // With accounts off, /api/auth/me answers as the implicit local user, so `me`
  // is set either way and the viewer renders without a login screen ever
  // appearing.
  return (
    <>
      {me && <ViewerApp account={{ me, config, signOut }} />}
      {!me && (
        <LoginScreen
          config={config}
          expired={expired}
          onSignedIn={(who) => {
            setMe(who);
            setExpired(false);
          }}
        />
      )}
    </>
  );
}

function ViewerApp({ account }: { account: Account }) {
  const [scene, setScene] = useState<SceneModel | null>(null);
  // Latest scene for callbacks with empty dep lists (token echo, proto reuse).
  const sceneRef = useRef<SceneModel | null>(null);
  sceneRef.current = scene;
  const [loading, setLoading] = useState(false);
  const rebuildSeq = useRef(0);
  const [error, setError] = useState<string | null>(null);
  const [selectedRegion, setSelectedRegion] = useState<number | null>(null);
  const [selectedDetector, setSelectedDetector] = useState<number | null>(null);
  const [view, setView] = useState<ViewRequest>({ mode: "iso", nonce: 0 });
  // Left-drag interaction on the 3D canvas: orbit (rotate) or pan. Toggled from the toolbar.
  const [dragMode, setDragMode] = useState<"rotate" | "pan">("rotate");

  // Start from a blank scene: no base deck, no shapes, no detectors. The user must
  // build geometry and add a materialed detector before a run is allowed.
  const [base, setBase] = useState<BaseSource | null>(null);
  const [tree, setTree] = useState<GroupNode>(emptyRoot());
  const [selectedGroupId, setSelectedGroupId] = useState("root");
  // Parts picked as a set (ctrl / shift-click, or "select" on a filter), by
  // tree node id, and the filter that narrows the navigator.
  const [selectedParts, setSelectedParts] = useState<Set<string>>(new Set());
  const [partFilter, setPartFilter] = useState<PartFilter>(EMPTY_FILTER);
  const [pickMatchingOnly, setPickMatchingOnly] = useState(false);
  // Every CAD import on the server, so a placed part can be traced back to what
  // the import recorded about it (state, warnings, volume).
  const [stepImports, setStepImports] = useState<StepImportSummary[]>([]);
  const refreshStepImports = useCallback(() => {
    listStepImports()
      .then(setStepImports)
      .catch(() => {});
  }, []);
  useEffect(() => refreshStepImports(), [refreshStepImports]);
  const importIndex = useMemo(() => indexImports(stepImports), [stepImports]);
  const shapes = useMemo(() => flattenTree(tree), [tree]);
  // Shapes usable as Forward 3D scoring cells, with the region each maps to.
  // The mapping is positional (see regionForShapeNode), so it is recomputed
  // from the live scene rather than stored.
  const scoringChoices = useMemo<ScoringChoice[]>(() => {
    if (!scene) return [];
    const ids = flattenNodeIds(tree);
    return ids.flatMap((nodeId, i) => {
      const region = regionForShapeNode(tree, scene, ids.length, nodeId);
      if (!region) return [];
      return [{ nodeId, name: shapes[i]?.name ?? region.name ?? `shape ${i + 1}`, regionId: region.id }];
    });
  }, [tree, scene, shapes]);
  const [saveBusy, setSaveBusy] = useState(false);
  const [saveStatus, setSaveStatus] = useState<SaveStatus>(null);
  // Full-session project save/load + the standalone detector CSV (both set this
  // shared status line — see the block after downloadDeck / before detectorPanel).
  const [projectBusy, setProjectBusy] = useState(false);
  const [projectStatus, setProjectStatus] = useState<SaveStatus>(null);
  // Shape count restored from the browser autosave on this mount, or null when
  // the session started blank. Drives the "this geometry came from your last
  // session" banner — see the mount effect.
  const [restoredNotice, setRestoredNotice] = useState<number | null>(null);
  // True when geometry/detectors changed since the last save/download — drives the
  // "unsaved geometry" nudge in the Save-deck panel.
  const [geometryDirty, setGeometryDirty] = useState(false);
  // One ray fan per point detector (detectorView.ts); the one drawn follows the
  // selected detector.
  const [raySet, setRaySet] = useState<RaySet>(EMPTY_RAY_SET);
  const pointDetectorRefs = useMemo<PointDetectorRef[]>(
    () =>
      (scene?.detectors ?? []).flatMap((d) =>
        d.kind === "point" ? [{ id: d.id, name: d.name, position: d.position }] : [],
      ),
    [scene],
  );
  // The point detector the overlays follow: the selected one, else the first.
  const activePoint = useMemo(
    () => activeDetector(pointDetectorRefs, selectedDetector),
    [pointDetectorRefs, selectedDetector],
  );
  const shownRays = useMemo(() => raysFor(raySet, activePoint), [raySet, activePoint]);
  const rays = shownRays.kind === "rays" ? shownRays.model : null;
  const stepPointDetector = useCallback(
    (step: 1 | -1) => {
      const next = stepDetector(pointDetectorRefs, activePoint?.id ?? null, step);
      if (next !== null) setSelectedDetector(next);
    },
    [pointDetectorRefs, activePoint],
  );
  // Master visibility for the raytrace ray overlay: results stay loaded, only
  // the 3D drawing toggles. (Particle tracks have no hide-but-keep toggle:
  // they are retained only while drawn — discard via the legend's ✕.)
  const [raysVisible, setRaysVisible] = useState(true);
  const [rayBusy, setRayBusy] = useState(false);
  const [nRays, setNRays] = useState(1000);
  const [rayThreshold, setRayThreshold] = useState(0);
  const [rayMode, setRayMode] = useState<RaysViewMode>("rays");
  const [rayBandCount, setRayBandCount] = useState(6);
  const [rayEnabledBands, setRayEnabledBands] = useState<boolean[]>(Array(6).fill(true));
  const [rayCurves, setRayCurves] = useState<Awaited<ReturnType<typeof listCurvesWithSources>>>({
    curves: [],
    sources: {},
  });
  const [rayCurve, setRayCurve] = useState("");
  const refreshCurves = useCallback(() => {
    listCurvesWithSources().then(setRayCurves).catch(() => {});
  }, []);
  useEffect(refreshCurves, [refreshCurves]);

  const [dockPanel, setDockPanel] = useState<DockPanel | null>(null);
  // Which engine the consolidated Run panel shows (raytrace = fast estimate,
  // adjoint = full MC) — both launch from the single "5 Run" entry.
  const [runMode, setRunMode] = useState<"raytrace" | "adjoint">("raytrace");
  const [loadBarOpen, setLoadBarOpen] = useState(true);
  /// Per-region display tint overriding the material color (bulk assembly edits).
  const [colorOverrides, setColorOverrides] = useState<Record<number, string>>({});
  // Left panel column: user-resizable width (persisted) + collapse-to-tab-bar.
  const [panelWidth, setPanelWidth] = useState(() => {
    const saved = Number(localStorage.getItem("srtc.panelWidth"));
    return saved >= 232 && saved <= 720 ? saved : 300;
  });
  const [panelCollapsed, setPanelCollapsed] = useState(false);
  // Guards the autosave-write effect below until the mount effect has finished
  // either restoring the browser-cached session or bootstrapping a blank one —
  // otherwise the initial blank render would fire first and clobber the very
  // autosave it's about to restore.
  const [bootReady, setBootReady] = useState(false);
  const startPanelResize = useCallback((e: React.PointerEvent) => {
    e.preventDefault();
    const target = e.currentTarget as HTMLElement;
    target.setPointerCapture(e.pointerId);
    const move = (ev: PointerEvent) => {
      // Column is anchored at left: 12px.
      const w = Math.min(720, Math.max(232, ev.clientX - 12));
      setPanelWidth(w);
    };
    const up = () => {
      window.removeEventListener("pointermove", move);
      window.removeEventListener("pointerup", up);
      setPanelWidth((w) => {
        localStorage.setItem("srtc.panelWidth", String(w));
        return w;
      });
    };
    window.addEventListener("pointermove", move);
    window.addEventListener("pointerup", up);
  }, []);
  // Any number of named spectrum sources per species — e.g. a trapped-radiation
  // source plus a plasma source generated by different software, each keeping
  // its own unit convention until `normalizeSpectrum` converts it. See
  // `normalizedSources`/`proton`/`electron` below for the derived values every
  // consumer actually reads.
  const [sources, setSources] = useState<Record<Species, SpectrumSourceEntry[]>>({
    proton: [],
    electron: [],
  });
  const nextSourceId = useRef(1);
  const addSpectrumSource = useCallback((species: Species) => {
    setSources((prev) => ({
      ...prev,
      [species]: [...prev[species], { id: nextSourceId.current++, meta: defaultSpectrumMeta() }],
    }));
  }, []);
  const removeSpectrumSource = useCallback((species: Species, id: number) => {
    setSources((prev) => ({ ...prev, [species]: prev[species].filter((s) => s.id !== id) }));
  }, []);
  const updateSpectrumSource = useCallback(
    (species: Species, id: number, patch: Partial<SpectrumSourceMeta>) => {
      setSources((prev) => ({
        ...prev,
        [species]: prev[species].map((s) => (s.id === id ? { ...s, meta: { ...s.meta, ...patch } } : s)),
      }));
    },
    [],
  );
  // Commit an imported spectrum file: the points plus whatever convention the
  // import dialog resolved (delimiter, flux/fluence, differential/integral,
  // flux time base) — one update so the raw points and the convention they are
  // to be read under can never disagree.
  const loadSpectrumSourceFile = useCallback(
    (
      species: Species,
      id: number,
      rawPoints: SpectrumPoint[],
      patch?: Partial<SpectrumSourceMeta>,
    ) => updateSpectrumSource(species, id, { rawPoints, ...patch }),
    [updateSpectrumSource],
  );
  // Each source normalized to SRTC's native differential-per-day convention —
  // what the dose-depth curve generator and Adjoint MC's per-source sampling
  // actually consume.
  const normalizedSources = useMemo<Record<Species, NormalizedSpectrumSource[]>>(() => {
    const build = (list: SpectrumSourceEntry[]) =>
      list.map((s) => {
        const { points, error } = normalizeSpectrum(s.meta);
        return { id: s.id, meta: s.meta, points, error };
      });
    return { proton: build(sources.proton), electron: build(sources.electron) };
  }, [sources]);
  // Legacy single-spectrum view (the first loaded source per species) for
  // consumers that only ever wanted one: the deterministic raytrace transport
  // and the readiness/project-save plumbing below. Multi-source environments
  // (proton/electron with >1 source) feed the dose-depth curve generator and
  // Adjoint MC's per-source sampling instead — see EnvironmentTab/AdjointTab.
  const proton = normalizedSources.proton[0]?.points ?? [];
  const electron = normalizedSources.electron[0]?.points ?? [];
  // Heavy-ion (GCR) environment chosen on the Environment tab. Kept as ONE
  // multi-species object rather than widening `Species` (a record key threaded
  // through this file, AdjointTab and project save/load): ion species arrive as a
  // set from one file, they are not individually uploaded curves.
  const [heavyIon, setHeavyIon] = useState<HeavyIonSelection | null>(null);
  // The mission-owned settings the dock panels edit but must not own, because
  // they unmount on every tab switch: the heavy-ion file/species/cut, the
  // dose-depth curve configuration, charging, and the mission duration.
  const {
    mission,
    setMission,
    setHeavyIon: setHeavyIonSettings,
    setDoseDepth: setDoseDepthSettings,
    setCharging: setChargingSettings,
    setDuration,
  } = useMissionSettings();
  // Shared displacement-damage (NIEL) curves — one per species, set on the
  // Environment tab (manual upload / checkbox) or Adjoint tab (computed from
  // a detector's response material); both tabs read/write the same state.
  const [nielOn, setNielOn] = useState(false);
  const [nielProton, setNielProton] = useState<SpectrumPoint[]>([]);
  const [nielElectron, setNielElectron] = useState<SpectrumPoint[]>([]);
  const [renderModes, setRenderModes] = useState<Record<number, RenderMode>>({});
  const [materials, setMaterials] = useState<MaterialEntry[]>([]);
  // The one geometry context menu, opened from BOTH the 3D viewport (by scene
  // region) and the part navigator (by tree node). Held here rather than in each
  // view so a single place assembles the full action set — before this, clicking
  // a part in 3D and right-clicking the same part in the tree gave two different
  // menus. `region` and `nodeId` are each optional: base-deck cells have no tree
  // node, assemblies have no region.
  const [popup, setPopup] = useState<{
    region?: RegionView;
    nodeId?: string;
    x: number;
    y: number;
  } | null>(null);
  // User-material builder dialog; `assign` routes the created material back to
  // the select that requested it (auto-assignment keeps the workflow linear).
  const [matBuilder, setMatBuilder] = useState<{ assign?: (m: MaterialEntry) => void } | null>(
    null,
  );
  const refreshMaterials = useCallback(
    () => listMaterials().then(setMaterials).catch(() => undefined),
    [],
  );
  const openMaterialBuilder = useCallback(
    (assign?: (m: MaterialEntry) => void) => setMatBuilder({ assign }),
    [],
  );
  const [detectorMaterials, setDetectorMaterials] = useState<
    Record<number, { id: number; name: string; slug: string }>
  >({});
  const [userDetectors, setUserDetectors] = useState<PointDetector[]>([]);
  // Absolute detectors for the backend (group/part nesting resolved). Depends on
  // `scene` so a part-attached detector's resolved position refreshes as soon as
  // a fresh scene arrives (e.g. after the part itself is moved).
  const resolvedDetectors = useMemo(
    () => resolveDetectors(userDetectors, tree, scene),
    [userDetectors, tree, scene],
  );
  // Ref mirrors resolved detectors so `rebuild` (deps []) always reads the latest.
  const userDetectorsRef = useRef<PointDetector[]>([]);
  userDetectorsRef.current = resolvedDetectors;
  const [tracks, setTracks] = useState<Track[]>([]);
  const [escapedOnly, setEscapedOnly] = useState(true);
  // `reached_source` is an adjoint concept (the pseudo-particle got back to the
  // source region). Forward runs report it as null, so the "escaping only"
  // filter is only offered — and only applied — when the retained tracks
  // actually carry it; otherwise it would silently hide every forward track.
  const hasEscapeFlag = useMemo(() => tracks.some((t) => t.reached_source != null), [tracks]);
  const escapeFilterActive = escapedOnly && hasEscapeFlag;
  // Point-adjoint tracks belong to the detector each history was born at; the
  // scene draws one detector's at a time (the selected point detector, else the
  // first that has tracks), or all of them together when asked.
  const trackDetectors = useMemo(() => trackDetectorIds(tracks), [tracks]);
  const [allTrackDetectors, setAllTrackDetectors] = useState(false);
  const trackDetector =
    selectedDetector !== null && pointDetectorRefs.some((d) => d.id === selectedDetector)
      ? selectedDetector
      : (trackDetectors[0] ?? null);
  const shownTracks = useMemo(
    () =>
      trackDetectors.length > 0
        ? tracksForDetector(tracks, trackDetector, allTrackDetectors)
        : tracks,
    [tracks, trackDetectors, trackDetector, allTrackDetectors],
  );
  const trackDetectorRefs = useMemo<PointDetectorRef[]>(
    () =>
      trackDetectors.map(
        (id) =>
          pointDetectorRefs.find((d) => d.id === id) ?? {
            id,
            name: `detector ${id}`,
            position: [0, 0, 0],
          },
      ),
    [trackDetectors, pointDetectorRefs],
  );
  const [trackVisible, setTrackVisible] = useState<Record<string, boolean>>({});
  const [runResult, setRunResult] = useState<any | null>(null);
  // Bumped whenever a run finishes, so the Results tab picks up the new folder
  // without the user reopening the panel.
  const [resultsRefresh, setResultsRefresh] = useState(0);
  const noteRunFinished = useCallback(() => setResultsRefresh((n) => n + 1), []);
  const { run: curveRun, start: startCurveRun } = useCurveRun(
    useCallback(() => {
      refreshCurves();
      noteRunFinished();
    }, [refreshCurves, noteRunFinished]),
  );
  // Which job (if any) backs `runResult`, and/or an explicit per-detector spectrum
  // fetcher (point-detector mode's is an extra transport pass, not a job re-read) —
  // both feed ResultsPopup's on-demand, discard-on-close spectrum panels.
  const [runJobId, setRunJobId] = useState<string | undefined>(undefined);
  // The environment and mission as they stood when `runResult` arrived. The
  // popup stays open while the user edits the Environment tab, and a result must
  // keep describing the spectra it was computed from, not the ones loaded since.
  // Held as the sources themselves, not a finished basis: the mission duration
  // is display only, so the open result follows a duration edit without a rerun.
  const [runSnapshot, setRunSnapshot] = useState<{
    sources: SourceSummary[];
    missionName: string | null;
  } | null>(null);
  // A forward 3D result is per source particle: no environment or mission
  // duration applies to it, so it must not be labelled or scaled with one.
  const [runPerSource, setRunPerSource] = useState(false);
  const [runSpectrumFetcher, setRunSpectrumFetcher] = useState<SpectrumFetcher | undefined>(
    undefined,
  );
  // Popup visibility is separate from the result itself, so closing the popup
  // does NOT discard the data — the HTML report export uses the latest result
  // for as long as the scene is unchanged.
  const [resultsOpen, setResultsOpen] = useState(false);
  const [raytraceReport, setRaytraceReport] = useState<any | null>(null);
  const [reportBusy, setReportBusy] = useState(false);

  // Merge freshly-arrived tracks (adjoint photons + forward proton/electron jobs).
  // Keyed by run (see trackBuffer.ts): a new run's batch REPLACES the previous
  // run's tracks, and re-delivery of the same batch (JobRunner re-polls its
  // persisted job id every time the Adjoint tab remounts, firing onResult →
  // getJobTracks again) overwrites itself instead of appending a duplicate — the
  // old unconditional append grew the array (and TracksView's Float32Array
  // rebuilds) without bound across runs and tab switches. MAX_RETAINED_TRACKS
  // backstops even a single oversized run, dropping oldest first.
  const trackBuffer = useRef<TrackRunBuffer>(EMPTY_TRACK_BUFFER);
  // Runs the user explicitly discarded (legend ✕, geometry change): a late or
  // re-delivered batch from a discarded run is ignored, not resurrected.
  const droppedTrackRuns = useRef<Set<string>>(new Set());
  const addTracks = useCallback((t: Track[], key: TrackBatchKey) => {
    if (!t?.length) return;
    if (droppedTrackRuns.current.has(key.runId)) return;
    trackBuffer.current = addTrackBatch(trackBuffer.current, key, t);
    const flat = flattenTracks(trackBuffer.current);
    setTracks(flat);
    // Rebuild the per-type filter map from what is actually retained, keeping
    // the user's on/off choices for types still present.
    setTrackVisible((prev) => {
      const next: Record<string, boolean> = {};
      for (const x of flat)
        if (!(x.particle_type in next)) next[x.particle_type] = prev[x.particle_type] ?? true;
      return next;
    });
  }, []);
  const clearTracks = useCallback(() => {
    if (trackBuffer.current.runId) droppedTrackRuns.current.add(trackBuffer.current.runId);
    trackBuffer.current = EMPTY_TRACK_BUFFER;
    setTracks([]);
    setTrackVisible({});
  }, []);
  // Surface a per-source normalization error (e.g. a bad integral-form
  // upload) the same way a failed request would.
  useEffect(() => {
    for (const species of ["proton", "electron"] as Species[]) {
      for (const s of normalizedSources[species]) {
        if (s.error) setError(`${species} spectrum: ${s.error}`);
      }
    }
  }, [normalizedSources]);

  const requestView = useCallback((mode: ViewMode) => {
    setView((v) => ({ mode, nonce: v.nonce + 1 }));
  }, []);

  // Rebuild the scene from the current base + shapes. Returns the resolved
  // scene (or null on failure) so callers that need the fresh region/detector
  // ids — e.g. re-applying a loaded project's saved assignments — can chain
  // off it without a second round trip or a useEffect race.
  const rebuild = useCallback(
    async (
      nextBase: BaseSource | null,
      nextShapes: UserShape[],
      refit: boolean,
    ): Promise<SceneModel | null> => {
      // A later rebuild supersedes this one: its answer is the one the tree
      // describes, and an older answer arriving after it would put the scene
      // behind the tree. This is what lets material and tint edits stay live
      // while a build is in flight.
      const seq = ++rebuildSeq.current;
      setLoading(true);
      setError(null);
      try {
        const req: LoadRequest = {
          ...(nextBase ?? {}),
          shapes: nextShapes,
          detectors: userDetectorsRef.current,
          known_geometry_token: sceneRef.current?.geometry_token,
          known_mesh_protos_token: sceneRef.current?.mesh_protos_token,
        };
        const raw = await loadGeometry(req);
        if (seq !== rebuildSeq.current) return null;
        const geometryUnchanged =
          !!raw.geometry_token &&
          raw.geometry_token === sceneRef.current?.geometry_token;
        // Elided payloads: keep the previous arrays (same identity, so the
        // GPU geometries in Scene.tsx are not rebuilt either). geometry_reused
        // (detector-only edit) keeps regions + protos; mesh_protos_reused
        // (e.g. a CSG shape edit in a CAD scene) keeps just the protos. `model`
        // (not `raw`) is what's actually in `scene` state — return this one so
        // callers that need fresh region/detector data never see an elided
        // (empty) array.
        const model: SceneModel = raw.geometry_reused
          ? {
              ...raw,
              regions: sceneRef.current?.regions ?? [],
              mesh_protos: sceneRef.current?.mesh_protos ?? [],
            }
          : raw.mesh_protos_reused
            ? { ...raw, mesh_protos: sceneRef.current?.mesh_protos ?? [] }
            : raw;
        setScene(model);
        // Hide the enclosing space/void regions (the "world sphere") by default — users
        // never interact with them in 3D (they pick the source region from a dropdown).
        // Only set a default for regions the user hasn't already given an explicit mode.
        setRenderModes((prev) => {
          const next = { ...prev };
          // The viewer's own shapes are the LAST `nextShapes.length` regions.
          // A part with no material yet is void too, and hiding it left a
          // freshly added CAD assembly invisible, every row struck through.
          const firstPart = model.regions.length - nextShapes.length;
          model.regions.forEach((r, i) => {
            if (i < firstPart && r.is_void && !r.is_world && !(r.id in next)) next[r.id] = "hidden";
          });
          return next;
        });
        if (!geometryUnchanged) {
          // Real geometry change: selections, traced rays, tracks, and run
          // results are stale. Detector-only edits keep them.
          setSelectedRegion(null);
          setSelectedDetector(null);
          setPopup(null);
          setRaySet(EMPTY_RAY_SET);
          clearTracks();
          setRunResult(null);
        }
        if (refit) setView((v) => ({ mode: "iso", nonce: v.nonce + 1 }));
        return model;
      } catch (e) {
        if (seq === rebuildSeq.current) setError(e instanceof Error ? e.message : String(e));
        return null;
      } finally {
        if (seq === rebuildSeq.current) setLoading(false);
      }
    },
    [clearTracks],
  );

  // Load a base deck and import its own point detectors into the editable list, so
  // deck-defined FC detectors can be moved/renamed/re-materialed in the Detectors tab.
  // We probe once with the omit flag off to read the deck's detectors, then own them
  // and reload with the flag on (the backend then drops the deck's point cards).
  const loadDeck = useCallback(
    async (source: BaseSource, refit: boolean) => {
      const b: BaseSource = { ...source, omit_deck_point_detectors: true };
      setBase(b);
      let imported: PointDetector[] = [];
      try {
        const probe = await loadGeometry({
          path: source.path,
          deck_text: source.deck_text,
          shapes: [],
          detectors: [],
          omit_deck_point_detectors: false,
        });
        imported = probe.detectors
          .filter((d): d is Extract<typeof d, { kind: "point" }> => d.kind === "point")
          .map((d) => ({ x: d.position[0], y: d.position[1], z: d.position[2], name: d.name }));
      } catch {
        /* probe failure is non-fatal; the real load below surfaces any error */
      }
      setUserDetectors(imported);
      userDetectorsRef.current = resolveDetectors(imported, tree, sceneRef.current);
      await rebuild(b, shapes, refit);
    },
    [rebuild, shapes, tree],
  );

  const loadBase = useCallback((req: BaseSource) => void loadDeck(req, true), [loadDeck]);

  // Apply a geometry-changing tree edit and rebuild the scene from the new shapes.
  const applyTree = useCallback(
    (fn: (t: GroupNode) => GroupNode, refit = false) => {
      const next = fn(tree);
      setTree(next);
      setGeometryDirty(true);
      rebuild(base, flattenTree(next), refit);
    },
    [tree, base, rebuild],
  );

  const addShape = useCallback(
    (shape: UserShape) => applyTree((t) => addShapeToGroup(t, selectedGroupId, shape)),
    [applyTree, selectedGroupId],
  );
  // Who keeps a volume two shapes share, by shape position in flatten order.
  const setOverlapPriorities = useCallback(
    (priorities: Map<number, number>) => {
      if (priorities.size === 0) return;
      applyTree((t) => {
        const ids = flattenNodeIds(t);
        const byId = new Map([...priorities].map(([i, p]) => [ids[i], p]));
        return mapShapes(t, (id, s) => (byId.has(id) ? { ...s, overlap_priority: byId.get(id) } : s));
      });
    },
    [applyTree],
  );
  // Whole-assembly placement: all instances land in one movable group.
  const addAssembly = useCallback(
    (name: string, shapes: UserShape[]) =>
      applyTree((t) => addGroupWithShapes(t, selectedGroupId, name, shapes), true),
    [applyTree, selectedGroupId],
  );
  // Structured placement: occurrence paths become nested sub-assembly folders.
  const addAssemblyNested = useCallback(
    (name: string, parts: { path: string; shape: UserShape }[]) =>
      // Refit: an assembly sits wherever its CAD origin put it, rarely in view.
      applyTree((t) => addAssemblyNestedFromPaths(t, selectedGroupId, name, parts), true),
    [applyTree, selectedGroupId],
  );

  const treeOps = useMemo(
    () => ({
      selectedGroupId,
      onSelectGroup: setSelectedGroupId,
      // Adding an empty group changes no shapes → no rebuild needed.
      onAddGroup: (parentId: string) =>
        setTree((t) => addSubGroup(t, parentId, `group ${listGroups(t).length}`)),
      onRemove: (id: string) => applyTree((t) => removeNode(t, id)),
      // Renaming changes only labels/deck comments → no geometry rebuild.
      onRename: (id: string, name: string) => setTree((t) => renameNode(t, id, name)),
      onTranslate: (id: string, tr: [number, number, number]) =>
        applyTree((t) => setGroupTranslate(t, id, tr)),
      onRotate: (id: string, r: [number, number, number]) =>
        applyTree((t) => setGroupRotate(t, id, r)),
      onShapePos: (id: string, p: [number, number, number]) =>
        applyTree((t) => setShapePosition(t, id, p)),
      onEditShape: (id: string, next: UserShape) =>
        applyTree((t) => updateShapeById(t, id, () => next)),
      onMove: (id: string, target: string) => applyTree((t) => moveNode(t, id, target)),
    }),
    [selectedGroupId, applyTree],
  );

  // Explorer = tree ops + selecting a shape's scene region on click.
  const explorerOps = useMemo(
    () => ({
      ...treeOps,
      onSelectShapeRegion: (regionId: number) => {
        setSelectedRegion(regionId);
        setSelectedDetector(null);
      },
      // Right-click in the navigator opens the same menu the 3D viewport opens,
      // by tree node (the region, if any, is resolved where the menu is rendered).
      onOpenMenu: (nodeId: string, x: number, y: number) => setPopup({ nodeId, x, y }),
    }),
    [treeOps],
  );

  const selectedGroupName = useMemo(
    () => listGroups(tree).find((g) => g.id === selectedGroupId)?.name,
    [tree, selectedGroupId],
  );

  const applyDetectors = useCallback(
    (next: PointDetector[]) => {
      setUserDetectors(next);
      userDetectorsRef.current = resolveDetectors(next, tree, sceneRef.current);
      setGeometryDirty(true);
      rebuild(base, shapes, false);
    },
    [base, shapes, rebuild, tree],
  );

  // Standalone detector-list CSV (name, material, x, y, z) — independent of a
  // full project, for sharing/bulk-editing a detector layout.
  const exportDetectorCsv = useCallback(() => {
    const sceneDetectors = scene?.detectors ?? [];
    const userSceneDetectors = sceneDetectors.slice(sceneDetectors.length - userDetectors.length);
    const rows = userDetectors.map((d, i) => {
      const id = userSceneDetectors[i]?.id;
      const material = id !== undefined ? detectorMaterials[id]?.slug ?? "" : "";
      return { name: d.name ?? "", material, x: d.x, y: d.y, z: d.z };
    });
    const csv = detectorsToCsv(rows);
    const blob = new Blob([csv], { type: "text/csv" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = "detectors.csv";
    document.body.appendChild(a);
    a.click();
    a.remove();
    URL.revokeObjectURL(url);
  }, [scene, userDetectors, detectorMaterials]);

  const importDetectorCsv = useCallback(
    async (text: string) => {
      const { rows, errors } = parseDetectorCsv(text);
      if (rows.length === 0) {
        setProjectStatus({
          ok: false,
          message: errors.length > 0 ? `CSV import failed: ${errors[0]}` : "CSV had no detector rows",
        });
        return;
      }
      if (
        !window.confirm(
          `Import ${rows.length} detector(s)? This replaces the current detector list (${userDetectors.length} detector(s)).`,
        )
      ) {
        return;
      }
      const nextDetectors: PointDetector[] = rows.map((r) => ({
        x: r.x,
        y: r.y,
        z: r.z,
        name: r.name || undefined,
      }));
      setUserDetectors(nextDetectors);
      userDetectorsRef.current = resolveDetectors(nextDetectors, tree, sceneRef.current);
      setGeometryDirty(true);
      const model = await rebuild(base, shapes, false);
      if (!model) return;
      const sceneDetectors = model.detectors;
      const newUserDetectors = sceneDetectors.slice(sceneDetectors.length - nextDetectors.length);
      const unresolved: string[] = [];
      const nextMaterials: Record<number, { id: number; name: string; slug: string }> = {};
      rows.forEach((r, i) => {
        if (!r.material) return;
        const id = newUserDetectors[i]?.id;
        const m = materials.find((x) => x.slug === r.material);
        if (id !== undefined && m) {
          nextMaterials[id] = { id: m.id, name: m.name, slug: m.slug };
        } else if (r.material) {
          unresolved.push(r.material);
        }
      });
      setDetectorMaterials(nextMaterials);
      const parts = [`Imported ${rows.length} detector(s)`];
      if (errors.length > 0) parts.push(`${errors.length} row(s) skipped`);
      if (unresolved.length > 0) {
        parts.push(`${unresolved.length} unrecognized material(s) left unassigned: ${unresolved.join(", ")}`);
      }
      setProjectStatus({ ok: true, message: parts.join(" — ") });
    },
    [base, shapes, tree, rebuild, materials, userDetectors.length],
  );

  // Detector panel (shown in the geometry tree): select, add/remove GUI point detectors,
  // and assign a dose-response material.
  const detectorPanel = useMemo(() => {
    const dets = scene?.detectors ?? [];
    const userCount = userDetectors.length;
    return {
      detectors: dets,
      userCount, // the last `userCount` detectors are GUI-authored (removable/editable)
      selectedId: selectedDetector,
      onSelect: (id: number) => {
        setSelectedDetector(id);
        setSelectedRegion(null);
        setPopup(null);
        // Center/zoom the 3D view on the selected detector.
        const d = dets.find((x) => x.id === id);
        if (d && d.kind === "point") {
          setView((v) => ({ mode: v.mode, nonce: v.nonce + 1, focus: d.position }));
        }
      },
      onAddDetector: () => {
        const c = scene?.bounds
          ? ([
              (scene.bounds[0][0] + scene.bounds[1][0]) / 2,
              (scene.bounds[0][1] + scene.bounds[1][1]) / 2,
              (scene.bounds[0][2] + scene.bounds[1][2]) / 2,
            ] as [number, number, number])
          : ([0, 0, 0] as [number, number, number]);
        applyDetectors([...userDetectors, { x: c[0], y: c[1], z: c[2] }]);
      },
      // Deleting a detector is applied to the rendered scene FIRST, then
      // confirmed by the rebuild.
      //
      // The rebuild is a server round trip, and on a large CAD assembly it is
      // not always a fast one, so waiting for it left the deleted detector's
      // marker sitting in the viewport with the panel greyed out — the delete
      // looked like it had hung. Nothing about dropping a detector needs the
      // server: its id and marker are already known here. The ids of the
      // detectors ABOVE it change (see detectorIds.ts), so the selection and
      // the response-material map are shifted with them rather than left
      // pointing at ids that now name different detectors.
      onRemoveDetector: (userIdx: number) => {
        const removed = dets[dets.length - userCount + userIdx];
        if (removed) {
          setScene((s) =>
            s
              ? {
                  ...s,
                  detectors: s.detectors
                    .filter((d) => d.id !== removed.id)
                    .map((d) => (d.id > removed.id ? { ...d, id: d.id - 1 } : d)),
                }
              : s,
          );
          setDetectorMaterials((prev) => shiftDetectorKeys(prev, removed.id));
          setSelectedDetector((prev) => shiftSelectedDetector(prev, removed.id));
        }
        applyDetectors(userDetectors.filter((_, i) => i !== userIdx));
      },
      onEditDetector: (userIdx: number, pos: PointDetector) =>
        applyDetectors(
          userDetectors.map((d, i) => (i === userIdx ? { ...pos, name: d.name } : d)),
        ),
      onNameDetector: (userIdx: number, name: string) =>
        applyDetectors(
          userDetectors.map((d, i) =>
            i === userIdx ? { ...d, name: name.trim() || undefined } : d,
          ),
        ),
      // Attach/detach a detector to a group OR a part. Its x/y/z are left
      // exactly as they are — attaching sets the frame they're measured from,
      // it doesn't try to preserve where the detector happened to be sitting.
      // `resolveDetectors` adds the target's live position to these local
      // coords to get the assembly-level position, so the detector visibly
      // moves to (target + local xyz); fine-tuning the mount point afterward
      // is just editing x/y/z, same as any other detector.
      onGroupDetector: (userIdx: number, groupId: string | undefined) => {
        const d = userDetectors[userIdx];
        if (!d) return;
        const next = { ...d, group: groupId };
        applyDetectors(userDetectors.map((x, i) => (i === userIdx ? next : x)));
      },
      userData: userDetectors,
      groups: listGroups(tree),
      parts: listShapes(tree),
      materials,
      assigned: detectorMaterials,
      onAssign: (detId: number, materialId: number) => {
        const m = materials.find((x) => x.id === materialId);
        if (m)
          setDetectorMaterials((prev) => ({
            ...prev,
            [detId]: { id: m.id, name: m.name, slug: m.slug },
          }));
      },
      onNewMaterial: openMaterialBuilder,
      onExportCsv: exportDetectorCsv,
      onImportCsv: (file: File) => void file.text().then(importDetectorCsv),
      busy: loading,
    };
  }, [
    scene,
    selectedDetector,
    materials,
    detectorMaterials,
    userDetectors,
    applyDetectors,
    tree,
    openMaterialBuilder,
    exportDetectorCsv,
    importDetectorCsv,
    loading,
  ]);

  // Read-only listing of the loaded deck's cells, so the tree reflects the whole
  // geometry (base deck + GUI shapes). Clicking selects/highlights the cell.
  const deckCellsPanel = useMemo(
    () => ({
      cells: (scene?.regions ?? []).filter((r) => r.cell !== null && !r.is_world),
      selectedId: selectedRegion,
      // Clicking a cell in the tree opens the same popup as clicking it in 3D — the only
      // way to reach a hidden region (it can't be picked in the viewport when hidden).
      onSelect: (id: number) => {
        const region = scene?.regions.find((r) => r.id === id) ?? null;
        setSelectedRegion(id);
        setSelectedDetector(null);
        setPopup(region ? { region, x: 252, y: 96 } : null);
      },
    }),
    [scene, selectedRegion],
  );

  // Regions rendered in 3D that the geometry tree cannot account for.
  //
  // A region belongs to exactly one of two places in the tree: a deck cell
  // (`cell !== null`, listed read-only under "deck geometry") or a GUI shape
  // (`cell === null`, listed as an editable node built from `tree`). Anything
  // else is a desync — visible in the viewport, absent from the tree, and
  // therefore impossible to select, edit or delete. Worth naming rather than
  // rendering silently: the symptom reads as "the app invented geometry".
  //
  // Void/world regions are excluded: the builder synthesizes them, they are
  // never tree nodes, and they are hidden by default.
  const orphanRegions = useMemo(() => {
    // By the backend's region name, not `sh.name`: an unnamed shape's region is
    // `shape_N`, and comparing against `undefined` reported every unnamed box,
    // sphere or cylinder as a region missing from the tree.
    const known = new Set(shapeRegionNames(shapes));
    return (scene?.regions ?? []).filter(
      (r) => r.cell === null && !r.is_world && !r.is_void && !known.has(r.name),
    );
  }, [scene, shapes]);

  // Suggested output path derived from the base deck. Always relative to the
  // server's work directory — the backend rejects absolute paths, so an edited
  // deck lands in the server's save area rather than overwriting the file it
  // was loaded from (which may be a read-only example in the source tree).
  const defaultOutPath = useMemo(() => {
    const name = base?.path?.split(/[/\\]/).pop();
    if (name) {
      const dot = name.lastIndexOf(".");
      const stem = dot > 0 ? name.slice(0, dot) : name;
      const ext = dot > 0 ? name.slice(dot) : ".mcnp";
      return `saved/${stem}.edited${ext}`;
    }
    return "saved/viewer_geometry.mcnp";
  }, [base]);

  const saveToServer = useCallback(
    async (outPath: string) => {
      setSaveBusy(true);
      setSaveStatus(null);
      try {
        const req: SaveRequest = {
          ...(base ?? {}),
          shapes,
          detectors: resolvedDetectors,
          out_path: outPath,
        };
        const res = await saveDeck(req);
        setGeometryDirty(false);
        setSaveStatus({ ok: true, message: `Saved ${res.bytes} B → ${res.written_path}` });
      } catch (e) {
        setSaveStatus({ ok: false, message: e instanceof Error ? e.message : String(e) });
      } finally {
        setSaveBusy(false);
      }
    },
    [base, shapes, resolvedDetectors],
  );

  const downloadDeck = useCallback(async () => {
    setSaveBusy(true);
    setSaveStatus(null);
    try {
      const req: SaveRequest = { ...(base ?? {}), shapes, detectors: resolvedDetectors };
      const res = await saveDeck(req);
      const blob = new Blob([res.deck_text], { type: "text/plain" });
      const url = URL.createObjectURL(blob);
      const a = document.createElement("a");
      a.href = url;
      a.download = defaultOutPath.split("/").pop() || "geometry.mcnp";
      document.body.appendChild(a);
      a.click();
      a.remove();
      URL.revokeObjectURL(url);
      setGeometryDirty(false);
      setSaveStatus({ ok: true, message: `Downloaded ${res.bytes} B` });
    } catch (e) {
      setSaveStatus({ ok: false, message: e instanceof Error ? e.message : String(e) });
    } finally {
      setSaveBusy(false);
    }
  }, [base, shapes, defaultOutPath, resolvedDetectors]);

  // Full-session project save/load: geometry + detectors + materials + colors +
  // spectra as one JSON file. See the `SrtcProject`/`KeyedMap` comments above.
  // (`projectBusy`/`projectStatus` are declared up near `saveBusy` — this block
  // and `exportDetectorCsv`/`importDetectorCsv` above both use them.)
  // Also work-dir-relative — see `defaultOutPath`.
  const defaultProjectPath = useMemo(() => {
    const name = base?.path?.split(/[/\\]/).pop();
    if (!name) return "saved/project.srtcproj.json";
    const dot = name.lastIndexOf(".");
    return `saved/${dot > 0 ? name.slice(0, dot) : name}.srtcproj.json`;
  }, [base]);

  const buildProject = useCallback((): SrtcProject => {
    const regionName = (id: number) => scene?.regions.find((r) => r.id === id)?.name;
    const detectorName = (id: number) => scene?.detectors.find((d) => d.id === id)?.name;
    return {
      // See PROJECT_VERSION: only claim 3 when a rotation is actually present.
      version: usesRotation(tree) ? PROJECT_VERSION : PROJECT_VERSION_NO_ROTATION,
      cellDensities: "signed",
      base,
      tree,
      userDetectors,
      detectorMaterials: keyedMap(detectorMaterials, detectorName),
      colorOverrides: keyedMap(colorOverrides, regionName),
      renderModes: keyedMap(renderModes, regionName),
      sources: {
        proton: sources.proton.map((s) => ({ meta: s.meta })),
        electron: sources.electron.map((s) => ({ meta: s.meta })),
      },
      nielOn,
      nielProton,
      nielElectron,
    };
  }, [
    base,
    tree,
    userDetectors,
    detectorMaterials,
    colorOverrides,
    renderModes,
    sources,
    nielOn,
    nielProton,
    nielElectron,
    scene,
  ]);

  // Autosave: debounce-mirror the current session into localStorage so an
  // accidental refresh (or crashed tab) doesn't lose unsaved geometry/run
  // config — the explicit Save/Download in ProjectPanel remains the durable
  // way to keep a project long-term; this is just a browser-local safety net
  // using the same `buildProject` snapshot. Gated on `bootReady` so the
  // pre-restore blank render never overwrites the autosave it's about to load.
  const writeAutosave = useCallback(() => {
    try {
      localStorage.setItem(AUTOSAVE_KEY, JSON.stringify(buildProject()));
    } catch (e) {
      // Surfaced, not swallowed — a silent failure here (quota exceeded,
      // storage disabled in private mode) means the next refresh loses work
      // with no diagnostic trail.
      console.warn("srtc autosave: write failed", e);
    }
  }, [buildProject]);

  useEffect(() => {
    if (!bootReady) return;
    const t = window.setTimeout(writeAutosave, 800);
    return () => window.clearTimeout(t);
  }, [bootReady, writeAutosave]);

  // The same snapshot, mirrored into the user's home on the server.
  //
  // localStorage above covers an accidental refresh, but it is per-browser and
  // per-machine: clearing site data, a private window, or simply signing in from
  // the other desk loses the session with nothing to recover from. On a shared
  // machine that is the common case, not the edge one, so the work also goes to
  // `autosave/session.json` under the account's home — the same per-user home
  // every job and upload resolves under, and the path the boot restore falls
  // back to when the browser has nothing.
  //
  // Slower cadence than the localStorage write (30 s vs 800 ms): this one is a
  // network round trip and a file write, and it is a backstop rather than the
  // first line of recovery. Failures are logged, never surfaced — a viewer that
  // still works offline should not nag about a backup it could not take.
  useEffect(() => {
    if (!bootReady) return;
    const t = window.setTimeout(() => {
      void saveProjectToServer(JSON.stringify(buildProject()), SERVER_AUTOSAVE_PATH).catch(
        (e) => console.warn("srtc autosave: server mirror failed", e),
      );
    }, 30_000);
    return () => window.clearTimeout(t);
  }, [bootReady, buildProject]);

  // Belt-and-suspenders: flush synchronously the moment a refresh/close
  // actually starts, so a debounce window that hasn't elapsed yet (edit
  // right before hitting refresh) can't lose the last few seconds of work.
  // Uses a ref so the listener (registered once) always calls the latest
  // `writeAutosave` closure rather than a stale one from mount.
  const writeAutosaveRef = useRef(writeAutosave);
  writeAutosaveRef.current = writeAutosave;
  const bootReadyRef = useRef(bootReady);
  bootReadyRef.current = bootReady;
  useEffect(() => {
    const flush = () => {
      if (bootReadyRef.current) writeAutosaveRef.current();
    };
    const onVisibility = () => {
      if (document.visibilityState === "hidden") flush();
    };
    window.addEventListener("beforeunload", flush);
    window.addEventListener("pagehide", flush);
    document.addEventListener("visibilitychange", onVisibility);
    return () => {
      window.removeEventListener("beforeunload", flush);
      window.removeEventListener("pagehide", flush);
      document.removeEventListener("visibilitychange", onVisibility);
    };
  }, []);

  // Restores a project's geometry + state, rebuilding from `base`/`tree` (a
  // deterministic function of its inputs — see the `KeyedMap` comment) and then
  // re-keying the id-indexed maps against the freshly built scene. Returns the
  // list of stale (dropped) assignment labels; throws on a hard failure (bad
  // version, geometry rebuild failed).
  const applyProject = useCallback(
    async (p: SrtcProject | SrtcProjectV1): Promise<string[]> => {
      if (p.version !== PROJECT_VERSION && p.version !== PROJECT_VERSION_NO_ROTATION && p.version !== 1) {
        throw new Error(
          `unsupported project version ${(p as { version: number }).version} (expected ${PROJECT_VERSION})`,
        );
      }
      // A deck saved before cell densities were signed: re-sign it once here.
      if (!("cellDensities" in p) && p.base?.deck_text) {
        p = { ...p, base: { ...p.base, deck_text: signLegacyCellDensities(p.base.deck_text) } };
      }
      setBase(p.base);
      setTree(p.tree);
      setUserDetectors(p.userDetectors);
      userDetectorsRef.current = resolveDetectors(p.userDetectors, p.tree, sceneRef.current);
      if (p.version === 1) {
        // Pre-multi-source project: one unnamed source per species, no DDD curves.
        setSources({
          proton:
            p.proton.length > 1
              ? [{ id: nextSourceId.current++, meta: { ...defaultSpectrumMeta(), rawPoints: p.proton } }]
              : [],
          electron:
            p.electron.length > 1
              ? [{ id: nextSourceId.current++, meta: { ...defaultSpectrumMeta(), rawPoints: p.electron } }]
              : [],
        });
        setNielOn(false);
        setNielProton([]);
        setNielElectron([]);
      } else {
        setSources({
          proton: p.sources.proton.map((s) => ({ id: nextSourceId.current++, meta: s.meta })),
          electron: p.sources.electron.map((s) => ({ id: nextSourceId.current++, meta: s.meta })),
        });
        setNielOn(p.nielOn);
        setNielProton(p.nielProton);
        setNielElectron(p.nielElectron);
      }
      // A project carries spectra and NIEL curves too, so loading one after a
      // mission overwrites exactly those fields. Last write wins — but never
      // silently, or the Environment tab ends up showing a project's spectra
      // under a mission's name.
      if (activeMissionRef.current) {
        setMissionStatus({
          ok: false,
          message:
            `Project spectra replaced mission "${activeMissionRef.current.name}" — ` +
            `the mission is no longer applied (its curve and charging settings are unchanged)`,
        });
        activeMissionRef.current = null;
        setActiveMission(null);
      }
      setGeometryDirty(false);
      const nextShapes = flattenTree(p.tree);
      const model = await rebuild(p.base, nextShapes, true);
      if (!model) throw new Error("failed to load project geometry — see the error banner");

      const regionNames = new Map(model.regions.map((r) => [r.id, r.name]));
      const detectorNames = new Map(model.detectors.map((d) => [d.id, d.name]));
      const dropped: string[] = [];
      setColorOverrides(restoreKeyedMap(p.colorOverrides, regionNames, "color override", dropped));
      setRenderModes((prev) => ({
        ...restoreKeyedMap(p.renderModes, regionNames, "render mode", dropped),
        // Re-apply the default void-hiding rule for anything the project didn't
        // itself have an explicit mode for (mirrors `rebuild`'s own default).
        ...Object.fromEntries(
          // The project's own parts come last and stay visible: one without a
          // material yet has to be found, and one made void is drawn faintly.
          model.regions
            .slice(0, model.regions.length - nextShapes.length)
            .filter((r) => r.is_void && !r.is_world)
            .filter((r) => !(r.id in prev))
            .map((r) => [r.id, "hidden" as RenderMode]),
        ),
      }));
      setDetectorMaterials(
        restoreKeyedMap(p.detectorMaterials, detectorNames, "detector material", dropped),
      );
      return dropped;
    },
    [rebuild],
  );

  const loadProjectText = useCallback(
    async (json: string, sourceLabel: string) => {
      setProjectBusy(true);
      setProjectStatus(null);
      try {
        const parsed = JSON.parse(json) as SrtcProject | SrtcProjectV1;
        const dropped = await applyProject(parsed);
        setProjectStatus({
          ok: true,
          message:
            dropped.length > 0
              ? `Loaded ${sourceLabel} — ${dropped.length} stale assignment(s) dropped (geometry changed): ${dropped.slice(0, 5).join(", ")}${dropped.length > 5 ? "…" : ""}`
              : `Loaded ${sourceLabel}`,
        });
      } catch (e) {
        setProjectStatus({ ok: false, message: e instanceof Error ? e.message : String(e) });
      } finally {
        setProjectBusy(false);
      }
    },
    [applyProject],
  );

  const saveProjectServer = useCallback(
    async (outPath: string) => {
      setProjectBusy(true);
      setProjectStatus(null);
      try {
        const json = JSON.stringify(buildProject(), null, 2);
        const res = await saveProjectToServer(json, outPath);
        setProjectStatus({ ok: true, message: `Saved ${res.bytes} B → ${res.written_path}` });
      } catch (e) {
        setProjectStatus({ ok: false, message: e instanceof Error ? e.message : String(e) });
      } finally {
        setProjectBusy(false);
      }
    },
    [buildProject],
  );

  const downloadProject = useCallback(() => {
    setProjectStatus(null);
    try {
      const json = JSON.stringify(buildProject(), null, 2);
      const blob = new Blob([json], { type: "application/json" });
      const url = URL.createObjectURL(blob);
      const a = document.createElement("a");
      a.href = url;
      a.download = defaultProjectPath.split("/").pop() || "project.srtcproj.json";
      document.body.appendChild(a);
      a.click();
      a.remove();
      URL.revokeObjectURL(url);
      setProjectStatus({ ok: true, message: `Downloaded ${json.length} B` });
    } catch (e) {
      setProjectStatus({ ok: false, message: e instanceof Error ? e.message : String(e) });
    }
  }, [buildProject, defaultProjectPath]);

  const loadProjectServer = useCallback(
    (path: string) => void loadProjectFromServer(path).then((json) => loadProjectText(json, path)),
    [loadProjectText],
  );

  const uploadProject = useCallback(
    (file: File) => void file.text().then((text) => loadProjectText(text, file.name)),
    [loadProjectText],
  );

  // --- mission profiles ------------------------------------------------------
  //
  // A mission is the environment — proton/electron spectra, the heavy-ion
  // environment, NIEL curves — plus the analyses derived from it. The project
  // is the spacecraft: geometry, detectors, materials. They are saved and
  // applied independently, so one spacecraft can be run against many missions.
  //
  // The overlap is deliberate and one-directional: `sources` and the NIEL
  // curves live in BOTH blobs, because a project has always carried them. Last
  // write wins, and whichever load happens second says so (see `applyProject`).
  const [missionStatus, setMissionStatus] = useState<{ ok: boolean; message: string } | null>(null);
  type ActiveMission = { name: string; description?: string };
  const [activeMission, setActiveMission] = useState<ActiveMission | null>(null);
  // Mirrors `activeMission` for readers that must not take it as a dependency
  // (`applyProject` would otherwise be rebuilt on every mission change, and
  // "add to mission" needs the current one without re-creating its callback).
  const activeMissionRef = useRef<ActiveMission | null>(null);
  // What a dose computed right now would be a dose of (see runBasis.ts).
  const liveBasis = useMemo(
    () =>
      describeRunBasis({
        sources: normalizedSources,
        missionName: activeMission?.name ?? null,
        duration: { value: mission.durationValue, unit: mission.durationUnit },
      }),
    [normalizedSources, activeMission, mission.durationValue, mission.durationUnit],
  );
  const liveBasisRef = useRef(liveBasis);
  liveBasisRef.current = liveBasis;
  // Every job a tab starts records its sources in its own folder (runRecord.ts);
  // this is where that reads the environment as it stands when the job starts.
  const runContextRef = useRef({
    sources: normalizedSources,
    missionName: activeMission?.name ?? null,
    duration: { value: mission.durationValue, unit: mission.durationUnit },
  });
  runContextRef.current = {
    sources: normalizedSources,
    missionName: activeMission?.name ?? null,
    duration: { value: mission.durationValue, unit: mission.durationUnit },
  };
  useEffect(() => {
    setRunContext(() => runContextRef.current);
    return () => setRunContext(null);
  }, []);
  // How the result in the popup is stated, for the exported report: the basis
  // it was run under, or none for a per-source forward 3D result.
  const runBasis: RunBasis | null = useMemo(
    () =>
      runSnapshot
        ? basisFromSummaries({
            ...runSnapshot,
            duration: { value: mission.durationValue, unit: mission.durationUnit },
          })
        : null,
    [runSnapshot, mission.durationValue, mission.durationUnit],
  );
  const reportBasis = runPerSource ? null : (runBasis ?? liveBasis);
  const reportScale = reportBasis?.scale ?? null;
  // The ray panel's dose is a lookup on a saved curve, whose own unit label
  // says whether it is a rate. Only a rate is multiplied by the mission.
  const [rayCurveLabel, setRayCurveLabel] = useState("");
  useEffect(() => {
    setRayCurveLabel("");
    if (!rayCurve) return;
    let stale = false;
    getCurve(rayCurve)
      .then((c) => {
        if (!stale) setRayCurveLabel(c.series[0]?.label ?? "");
      })
      .catch(() => {});
    return () => {
      stale = true;
    };
  }, [rayCurve]);
  const rayCurveScale = useMemo(() => {
    const scale = missionScaleForRate(/\/day/.test(rayCurveLabel), {
      value: mission.durationValue,
      unit: mission.durationUnit,
    });
    // In the curve's own unit: a curve from another tool can be in Gy.
    return rayCurveLabel ? { ...scale, doseUnit: curveDoseUnit(rayCurveLabel, scale) } : scale;
  }, [rayCurveLabel, mission.durationValue, mission.durationUnit]);
  const noteMissionApplied = useCallback((m: ActiveMission | null) => {
    activeMissionRef.current = m;
    setActiveMission(m);
  }, []);

  const environments = useMemo(
    () =>
      environmentKeys(
        (["proton", "electron"] as Species[]).flatMap((species) =>
          normalizedSources[species]
            .filter((s) => s.points.length >= 2)
            .map((s) => ({ species, points: s.points })),
        ),
        heavyIon,
      ),
    [normalizedSources, heavyIon],
  );
  const ownsCurve = useCallback(
    (curve: string, record: CurveRecord | undefined) =>
      missionOwnsCurve(curve, record, {
        doseDepth: mission.doseDepth,
        added: mission.curves,
        environments,
      }),
    [mission.doseDepth, mission.curves, environments],
  );

  // Changing mission drops a ray-panel curve that is not the new mission's.
  useEffect(() => {
    setRayCurve((c) => (c && !ownsCurve(c, rayCurves.sources[c]) ? "" : c));
    // On a change of mission only: a curve picked by hand from another one stays.
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [activeMission?.name]);

  // What a save would capture, for the panel's contents list. Derived, so it
  // cannot drift from what `buildMission` actually writes.
  const missionContents = useMemo(
    () => ({
      protonSources: sources.proton.map(
        (src, i) => src.meta.sourceFileName ?? `proton source ${i + 1}`,
      ),
      electronSources: sources.electron.map(
        (src, i) => src.meta.sourceFileName ?? `electron source ${i + 1}`,
      ),
      heavyIon: mission.heavyIon.file
        ? {
            file: mission.heavyIon.file,
            species: Object.values(mission.heavyIon.enabled).filter(Boolean).length,
          }
        : null,
      niel: {
        on: nielOn,
        proton: nielProton.length >= 2,
        electron: nielElectron.length >= 2,
      },
      charging: mission.charging,
      curves: rayCurves.curves
        .filter((c) => ownsCurve(c, rayCurves.sources[c]))
        .map((name) => ({ name, added: mission.curves.includes(name) })),
    }),
    [
      sources,
      mission.heavyIon,
      mission.charging,
      mission.curves,
      rayCurves,
      ownsCurve,
      nielOn,
      nielProton,
      nielElectron,
    ],
  );

  /// Async because a heavy-ion environment the user uploaded has to be read
  /// back off the server and carried inside the profile; without it the export
  /// only names a file the recipient does not have.
  const buildMission = useCallback(
    async (
      name: string,
      description?: string,
      results?: MissionResults,
      settings: MissionSettings = mission,
    ): Promise<MissionProfile> => {
      let embeddedHeavyIon: { name: string; text: string } | undefined;
      try {
        embeddedHeavyIon = await collectEmbeddedHeavyIon(mission.heavyIon.file);
      } catch (e) {
        // Worth saying, not worth failing the save over: the profile still
        // references the file by name and works for anyone who has it.
        setMissionStatus({
          ok: false,
          message:
            `could not read "${mission.heavyIon.file}" to carry it with the mission ` +
            `(${e instanceof Error ? e.message : String(e)}) — saved as a reference only`,
        });
      }
      return buildMissionProfile({
        name,
        description,
        settings,
        sources,
        nielOn,
        nielProton,
        nielElectron,
        results,
        embeddedHeavyIon,
      });
    },
    [mission, sources, nielOn, nielProton, nielElectron],
  );

  /// Save the live state as a mission and make it the applied one: what is on
  /// screen after a save IS that mission, so later curves and additions are its.
  const saveMission = useCallback(
    async (
      name: string,
      description?: string,
      results?: MissionResults,
      newCurves: string[] = [],
    ) => {
      const previous = activeMissionRef.current?.name ?? null;
      const doseDepth = curveNamedAfter(mission.doseDepth, name, previous);
      // A mission copied from another keeps only the curves of its own spectra.
      const foreign = (c: string) => {
        const record = rayCurves.sources[c];
        return record !== undefined && !environments.has(record.environment);
      };
      const curves = [
        ...mission.curves.filter((c) => previous === name || !foreign(c)),
        ...newCurves,
      ].filter((c, i, all) => all.indexOf(c) === i);
      const profile = await buildMission(name, description, results, {
        ...mission,
        doseDepth,
        curves,
      });
      await saveMissionProfile(name, description, profile);
      setMission((m) => ({ ...m, doseDepth: { ...m.doseDepth, name: doseDepth.name }, curves }));
      noteMissionApplied({ name, description });
    },
    [mission, rayCurves, environments, buildMission, setMission, noteMissionApplied],
  );

  /// Apply a profile to the live app state. Async because the heavy-ion
  /// reference is re-checked against this server first — a mission from another
  /// machine can name a file that is not here, or species this file lacks.
  const applyMission = useCallback(
    async (m: MissionProfile, label: string) => {
      setMissionStatus(null);
      try {
        const hi = await resolveMissionHeavyIon(m.environment.heavyIon);
        setSources({
          proton: m.environment.sources.proton.map((src) => ({
            id: nextSourceId.current++,
            meta: src.meta,
          })),
          electron: m.environment.sources.electron.map((src) => ({
            id: nextSourceId.current++,
            meta: src.meta,
          })),
        });
        setNielOn(m.damage.nielOn);
        setNielProton(m.damage.nielProton);
        setNielElectron(m.damage.nielElectron);
        const name = m.name || label;
        const settings = settingsFromMission(m);
        setMission({
          ...settings,
          heavyIon: hi.settings,
          doseDepth: curveNamedAfter(settings.doseDepth, name, null),
        });
        noteMissionApplied({ name, description: m.description });
        const n =
          m.environment.sources.proton.length + m.environment.sources.electron.length;
        setMissionStatus({
          ok: hi.warnings.length === 0,
          message: [`Applied "${name}" — ${n} spectrum source(s)`, ...hi.warnings].join(" · "),
        });
      } catch (e) {
        setMissionStatus({ ok: false, message: e instanceof Error ? e.message : String(e) });
      }
    },
    [setMission, noteMissionApplied],
  );

  const downloadMission = useCallback(
    async (name: string, description?: string, results?: MissionResults) => {
      setMissionStatus(null);
      try {
        const profile: MissionProfile = {
          ...(await buildMission(name, description, results)),
          exportedAt: new Date().toISOString(),
        };
        const json = JSON.stringify(profile, null, 2);
        const blob = new Blob([json], { type: "application/json" });
        const url = URL.createObjectURL(blob);
        const a = document.createElement("a");
        a.href = url;
        a.download = missionFileName(name);
        document.body.appendChild(a);
        a.click();
        a.remove();
        URL.revokeObjectURL(url);
        setMissionStatus({ ok: true, message: `Downloaded ${missionFileName(name)} (${json.length} B)` });
      } catch (e) {
        setMissionStatus({ ok: false, message: e instanceof Error ? e.message : String(e) });
      }
    },
    [buildMission],
  );

  /**
   * Write what is loaded now into the applied mission profile.
   *
   * Offered from the Environment and 1D Transport tabs, where the things a
   * mission is made of are actually edited — otherwise the only way to record a
   * newly added spectrum is to remember to go back to the Mission panel. With
   * no mission applied there is nothing to add to, so it opens the panel to
   * name one instead.
   */
  const addToMission = useCallback(async (curves: string[] = []) => {
    const active = activeMissionRef.current;
    // Ready to use: the ray panel takes the curve unless it already has one.
    if (curves.length > 0) setRayCurve((c) => c || curves[0]);
    if (!active) {
      // Held in the live settings, so the save that names the mission has them.
      setMission((m) => ({ ...m, curves: [...new Set([...m.curves, ...curves])] }));
      setDockPanel("mission");
      setMissionStatus({
        ok: false,
        message: "no mission is applied — name one here and save it first",
      });
      return;
    }
    setMissionStatus(null);
    try {
      await saveMission(active.name, active.description, undefined, curves);
      setMissionStatus({
        ok: true,
        message: `Updated "${active.name}" with the environment and analyses loaded now`,
      });
    } catch (e) {
      setMissionStatus({ ok: false, message: e instanceof Error ? e.message : String(e) });
    }
  }, [saveMission, setMission]);

  const uploadMission = useCallback(
    (file: File) =>
      void file.text().then(async (text) => {
        let raw: unknown;
        try {
          raw = JSON.parse(text);
        } catch {
          setMissionStatus({ ok: false, message: `${file.name} is not valid JSON` });
          return;
        }
        try {
          // Validated before anything is touched: a half-applied mission is
          // worse than a rejected one.
          await applyMission(parseMission(raw), file.name);
        } catch (e) {
          setMissionStatus({ ok: false, message: e instanceof Error ? e.message : String(e) });
        }
      }),
    [applyMission],
  );

  // Export a self-contained interactive HTML report (geometry + dose tables + spectra)
  // the user can email. Fetches the inlined report template (built into dist/report.html)
  // and injects the current scene + latest results in place of the data placeholder.
  const exportReport = useCallback(async () => {
    if (!scene) return;
    setReportBusy(true);
    setError(null);
    try {
      const data = {
        title: base?.path?.split("/").pop() || "SRTC report",
        generated: new Date().toISOString(),
        scene,
        renderModes,
        adjoint: runResult ? scaleRunResult(runResult, reportScale?.factor ?? 1) : undefined,
        adjointShown:
          runResult && reportScale
            ? {
                doseUnit: reportScale.doseUnit,
                doseLabel: reportScale.doseLabel,
                perTime: reportScale.perTime,
                basis: reportBasis?.lines ?? [],
              }
            : runResult && runPerSource
              ? { doseUnit: "MeV/g/source", doseLabel: "dose", perTime: "/source", basis: [] }
              : undefined,
        raytrace: raytraceReport ?? undefined,
        rays: rays
          ? {
              n: rays.rays.length,
              origin: rays.origin,
              min_g_cm2: rays.min_g_cm2,
              max_g_cm2: rays.max_g_cm2,
              p10_g_cm2: rays.p10_g_cm2,
              mass_g: rays.mass_g,
              total_dose_rad_day: rays.total_dose_rad_day,
              dose_shown:
                rays.total_dose_rad_day === undefined
                  ? undefined
                  : {
                      value: rays.total_dose_rad_day * rayCurveScale.factor,
                      unit: rayCurveScale.doseUnit,
                      label: rayCurveScale.doseLabel,
                    },
            }
          : undefined,
      };
      const adjointShown = data.adjointShown;
      const summaries = [
        data.adjoint
          ? summaryFromResult(data.adjoint, adjointShown, runPerSource ? "Forward 3D" : "Adjoint MC")
          : null,
        data.raytrace ? summaryFromRaytrace(data.raytrace) : null,
      ].filter((x): x is ReportSummary => x !== null);
      const html = await reportHtml({ ...data, summaries });
      downloadHtml(html, reportFileName());
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
    } finally {
      setReportBusy(false);
    }
  }, [
    scene,
    renderModes,
    runResult,
    runPerSource,
    reportBasis,
    reportScale,
    raytraceReport,
    rays,
    rayCurveScale,
    base,
  ]);

  // Trace rays from the selected point detector, else the first point detector in the
  // scene (so a single detector near the edge is used even if it isn't clicked), else
  // the scene centre.
  // Trace from EVERY point detector at once (one geometry build server-side),
  // so stepping between detectors afterwards needs no request; with no point
  // detector, from the scene centre as before.
  const runTraceRays = useCallback(async () => {
    setRayBusy(true);
    try {
      const req = { ...(base ?? {}), shapes, n_rays: nRays, curve: rayCurve || undefined };
      if (pointDetectorRefs.length === 0) {
        setRaySet({ byDetector: new Map(), centre: await traceRays(req) });
      } else {
        const byDetector = new Map<number, RaysModel>();
        // The server takes at most 64 origins per request.
        for (let i = 0; i < pointDetectorRefs.length; i += 64) {
          const chunk = pointDetectorRefs.slice(i, i + 64);
          const models = await traceRaysMany({ ...req, origins: chunk.map((d) => d.position) });
          chunk.forEach((d, k) => byDetector.set(d.id, models[k]));
        }
        setRaySet({ byDetector, centre: null });
      }
      setRayEnabledBands(Array(rayBandCount).fill(true));
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
    } finally {
      setRayBusy(false);
    }
  }, [base, shapes, nRays, rayCurve, rayBandCount, pointDetectorRefs]);

  // Default: show ALL of the drawn fan's rays (color encodes thickness — rays
  // crossing extra detached parts read visibly thicker/blue); slide down to
  // isolate the least-material cone. Reset per fan: each detector's range
  // differs, and a threshold carried over could hide every ray of the next.
  useEffect(() => {
    if (rays) setRayThreshold(rays.max_g_cm2);
  }, [rays]);

  const shownRayCount = useMemo(
    () => (rays ? rays.rays.filter((r) => r.total_g_cm2 <= rayThreshold).length : 0),
    [rays, rayThreshold],
  );

  // Reset to the blank scene: no base deck, no shapes, no detectors, default
  // AP9/AE9 source spectra. Shared by first boot and the explicit "New project".
  const bootstrapBlank = useCallback(() => {
    setBase(null);
    setTree(emptyRoot());
    setSelectedGroupId("root");
    setUserDetectors([]);
    userDetectorsRef.current = [];
    setColorOverrides({});
    setRenderModes({});
    setDetectorMaterials({});
    setNielOn(false);
    setNielProton([]);
    setNielElectron([]);
    setGeometryDirty(false);
    // Blanking is NOT best-effort. `rebuild` swallows its own errors and returns
    // null, leaving `scene` at whatever it held — and the tree has just been
    // emptied above. That combination is what put geometry in the 3D viewport
    // that the tree did not list and nothing could select or edit: a restore
    // that failed after its rebuild had already succeeded fell into exactly this
    // path. If the blank rebuild does not land, drop the scene outright.
    void rebuild(null, [], true).then((model) => {
      if (!model) setScene(null);
    });
    getDefaultSpectra()
      .then((s) => {
        setSources({
          proton:
            s.proton.length > 1
              ? [
                  {
                    id: nextSourceId.current++,
                    meta: {
                      ...defaultSpectrumMeta(),
                      ...SHIPPED_EXAMPLE_BASIS,
                      rawPoints: s.proton,
                      sourceFileName: shippedName(s.proton_file),
                    },
                  },
                ]
              : [],
          electron:
            s.electron.length > 1
              ? [
                  {
                    id: nextSourceId.current++,
                    meta: {
                      ...defaultSpectrumMeta(),
                      ...SHIPPED_EXAMPLE_BASIS,
                      rawPoints: s.electron,
                      sourceFileName: shippedName(s.electron_file),
                    },
                  },
                ]
              : [],
        });
      })
      .catch(() => undefined);
  }, [rebuild]);

  // Explicit "start over": drop the browser autosave FIRST, so a reload can't
  // resurrect the session the user just discarded, then blank the scene. Without
  // this there was no way to get rid of a restored project short of editing
  // localStorage by hand — a big imported CAD assembly reappeared in the build
  // tree on every visit, with no UI that admitted where it came from.
  const newProject = useCallback(() => {
    try {
      localStorage.removeItem(AUTOSAVE_KEY);
    } catch {
      /* storage disabled: the blank scene below still applies for this session */
    }
    setRestoredNotice(null);
    setProjectStatus({ ok: true, message: "Started a new (blank) project" });
    bootstrapBlank();
  }, [bootstrapBlank]);

  // On first mount: if a browser autosave exists (see AUTOSAVE_KEY above),
  // restore it — this is what makes an accidental refresh non-destructive.
  // Otherwise start blank (empty scene) and load the default AP9/AE9 source
  // spectra, same as always. No example deck is ever auto-loaded.
  useEffect(() => {
    listMaterials().then(setMaterials).catch(() => undefined);

    const saved = localStorage.getItem(AUTOSAVE_KEY);
    if (saved) {
      try {
        const parsed = JSON.parse(saved) as SrtcProject | SrtcProjectV1;
        const restoredShapes = flattenTree(parsed.tree).length;
        applyProject(parsed)
          .then((dropped) => {
            setProjectStatus({
              ok: true,
              message:
                dropped.length > 0
                  ? `Restored autosaved session (browser refresh recovery) — ${dropped.length} stale assignment(s) dropped: ${dropped.slice(0, 5).join(", ")}${dropped.length > 5 ? "…" : ""}`
                  : "Restored autosaved session (browser refresh recovery)",
            });
            // Say so where the user is actually looking. A silent restore made a
            // populated build tree indistinguishable from geometry the app had
            // loaded on its own.
            if (restoredShapes > 0) setRestoredNotice(restoredShapes);
          })
          .catch((e) => {
            // Deliberately NOT removing the cached key here: the geometry
            // failed to rebuild (e.g. a transient backend error), not the
            // cached JSON being bad — deleting it would throw away the only
            // copy of the session on top of failing to show it.
            console.warn("autosave restore failed, starting blank:", e);
            setProjectStatus({
              ok: false,
              message: `Autosaved session found but failed to restore (${e instanceof Error ? e.message : String(e)}) — starting blank; the cached data is still in localStorage["${AUTOSAVE_KEY}"]`,
            });
            bootstrapBlank();
          })
          .finally(() => setBootReady(true));
        return;
      } catch (e) {
        console.warn("corrupt autosave, ignoring:", e);
        localStorage.removeItem(AUTOSAVE_KEY);
      }
    }

    // Nothing in this browser. Before falling back to blank, look for the
    // server-side mirror: on a shared install the same account is routinely
    // opened from a different machine or after site data was cleared, and the
    // work is still sitting in their home directory.
    void loadProjectFromServer(SERVER_AUTOSAVE_PATH)
      .then((json) => {
        const parsed = JSON.parse(json) as SrtcProject | SrtcProjectV1;
        const restoredShapes = flattenTree(parsed.tree).length;
        return applyProject(parsed).then(() => {
          setProjectStatus({
            ok: true,
            message: "Restored your last session from this account's autosave on the server",
          });
          if (restoredShapes > 0) setRestoredNotice(restoredShapes);
        });
      })
      // No mirror yet (first run), or it failed to rebuild. Either way a blank
      // scene is the right answer and the mirror is left alone for inspection.
      .catch(() => bootstrapBlank())
      .finally(() => setBootReady(true));
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);



  const setMode = useCallback((id: number, mode: RenderMode) => {
    setRenderModes((prev) => ({ ...prev, [id]: mode }));
  }, []);

  // Visibility + stats for the geometry tree. GUI shapes are the last `shapes.length`
  // scene regions (append order = flattenTree DFS order), so a tree shape node maps to
  // its region even when hidden — letting the user toggle it back on and open its stats
  // (a hidden region can't be picked in the 3D viewport).
  const shapeNodeIds = useMemo(() => flattenNodeIds(tree), [tree]);
  const regionVis = useMemo(
    () => ({
      regionForNode: (nodeId: string): RegionView | undefined => {
        if (!scene || shapes.length === 0) return undefined;
        const i = shapeNodeIds.indexOf(nodeId);
        if (i < 0) return undefined;
        return scene.regions[scene.regions.length - shapes.length + i];
      },
      mode: (rid: number): RenderMode => renderModes[rid] ?? "solid",
      onToggleHidden: (rid: number) =>
        setMode(rid, (renderModes[rid] ?? "solid") === "hidden" ? "solid" : "hidden"),
      onShowStats: (region: RegionView) => {
        setSelectedRegion(region.id);
        setSelectedDetector(null);
        setPopup({ region, x: 252, y: 96 });
      },
    }),
    [scene, shapes.length, shapeNodeIds, renderModes, setMode],
  );

  // Reverse of `regionVis.regionForNode`: the tree shape node a clicked scene
  // region maps back to (undefined for base-deck cells, which have no tree
  // node) — lets the region-click popup offer "add detector here".
  const nodeIdForRegion = useCallback(
    (region: RegionView): string | undefined => {
      if (!scene) return undefined;
      const idx = scene.regions.findIndex((r) => r.id === region.id);
      if (idx < 0) return undefined;
      const i = idx - (scene.regions.length - shapes.length);
      return i >= 0 && i < shapeNodeIds.length ? shapeNodeIds[i] : undefined;
    },
    [scene, shapes.length, shapeNodeIds],
  );

  // Click a geometry → select it and open the context popup at the cursor.
  // Ctrl / shift-click adds the part to (or takes it out of) the navigator's
  // multi-selection instead, and opens nothing.
  const handleSelectRegion = useCallback(
    (id: number | null, screen?: [number, number], mods?: { toggle: boolean }) => {
      const hit = id !== null ? scene?.regions.find((r) => r.id === id) : undefined;
      const nodeId = hit ? nodeIdForRegion(hit) : undefined;
      if (mods?.toggle && nodeId) {
        setSelectedParts((prev) => clickSelection(prev, nodeId, { toggle: true, range: false }, [], null));
        setPopup(null);
        return;
      }
      if (nodeId) setSelectedParts(new Set([nodeId]));
      setSelectedRegion(id);
      if (id !== null) setSelectedDetector(null);
      const region = id !== null ? scene?.regions.find((r) => r.id === id) : undefined;
      if (region && screen && !region.is_world) {
        setPopup({ region, x: screen[0], y: screen[1] });
      } else {
        setPopup(null);
      }
    },
    [scene, nodeIdForRegion],
  );

  // Bulk edits on a whole (sub-)assembly: material / visibility / color for every
  // contained part. Shape nodes degrade to single-part edits (subtree = itself).
  const bulkOps = useMemo(
    () => ({
      onBulkMaterial: (nodeId: string, materialId: number) => {
        prepareMaterial(materialId);
        const density = materials.find((m) => m.id === materialId)?.density_g_cm3 ?? 1.0;
        applyTree((t) => setMaterialInSubtree(t, nodeId, materialId, density));
      },
      onBulkVisibility: (nodeId: string, hidden: boolean) => {
        const ids = subtreeShapeIds(tree, nodeId);
        setRenderModes((prev) => {
          const next = { ...prev };
          for (const nid of ids) {
            const r = regionVis.regionForNode(nid);
            if (r) next[r.id] = hidden ? "hidden" : "solid";
          }
          return next;
        });
      },
      onBulkColor: (nodeId: string, color: string | null) => {
        const ids = subtreeShapeIds(tree, nodeId);
        setColorOverrides((prev) => {
          const next = { ...prev };
          for (const nid of ids) {
            const r = regionVis.regionForNode(nid);
            if (!r) continue;
            if (color === null) delete next[r.id];
            else next[r.id] = color;
          }
          return next;
        });
      },
    }),
    [applyTree, tree, regionVis, materials],
  );

  // ── Parts as a set: filter, multi-selection, and the actions on either ─────
  const partRows = useMemo<PartRow[]>(
    () =>
      shapeRows(tree).map((r) => {
        const region = regionVis.regionForNode(r.id);
        return {
          ...r,
          info: partInfoFor(r.shape, importIndex),
          hidden: region ? regionVis.mode(region.id) === "hidden" : false,
        };
      }),
    [tree, regionVis, importIndex],
  );
  const matchedParts = useMemo(() => matchParts(partRows, partFilter), [partRows, partFilter]);
  // A selection outlives the edit that made it only for parts still in the tree.
  const liveSelection = useMemo(() => {
    const ids = new Set(partRows.map((r) => r.id));
    return new Set([...selectedParts].filter((id) => ids.has(id)));
  }, [partRows, selectedParts]);
  const regionIdsOf = useCallback(
    (ids: Iterable<string>) => {
      const out = new Set<number>();
      for (const id of ids) {
        const r = regionVis.regionForNode(id);
        if (r) out.add(r.id);
      }
      return out;
    },
    [regionVis],
  );
  const selectedRegions = useMemo(
    () => (liveSelection.size > 1 ? regionIdsOf(liveSelection) : undefined),
    [liveSelection, regionIdsOf],
  );
  const unassignedRegions = useMemo(
    () => regionIdsOf(partRows.filter((r) => isUnassigned(r.shape)).map((r) => r.id)),
    [partRows, regionIdsOf],
  );
  const pickableRegions = useMemo(
    () => (pickMatchingOnly && !filterIsEmpty(partFilter) ? regionIdsOf(matchedParts) : null),
    [pickMatchingOnly, partFilter, matchedParts, regionIdsOf],
  );
  const partOps = useMemo<ExplorerParts>(
    () => ({
      rows: partRows,
      filter: partFilter,
      onFilter: setPartFilter,
      matched: matchedParts,
      selection: liveSelection,
      onSelection: setSelectedParts,
      pickMatchingOnly,
      onPickMatchingOnly: setPickMatchingOnly,
      onMaterial: (ids, materialId) => {
        prepareMaterial(materialId);
        const density = materials.find((m) => m.id === materialId)?.density_g_cm3 ?? 1.0;
        applyTree((t) =>
          updateShapes(t, new Set(ids), (sh) => ({ ...sh, ...pickedMaterial(materialId, density) })),
        );
      },
      onHidden: (ids, hidden) =>
        setRenderModes((prev) => {
          const next = { ...prev };
          for (const rid of regionIdsOf(ids)) next[rid] = hidden ? "hidden" : "solid";
          return next;
        }),
      onIsolate: (ids) => {
        const keep = regionIdsOf(ids);
        const all = regionIdsOf(partRows.map((r) => r.id));
        setRenderModes((prev) => {
          const next = { ...prev };
          for (const rid of all) next[rid] = keep.has(rid) ? "solid" : "hidden";
          return next;
        });
      },
      onTint: (ids, color) =>
        setColorOverrides((prev) => {
          const next = { ...prev };
          for (const rid of regionIdsOf(ids)) {
            if (color === null) delete next[rid];
            else next[rid] = color;
          }
          return next;
        }),
      onRemove: (ids) => {
        setSelectedParts(new Set());
        applyTree((t) => removeNodes(t, new Set(ids)));
      },
      onToFolder: (ids, name) => applyTree((t) => moveShapesToNewGroup(t, new Set(ids), name)),
    }),
    // prepareMaterial is a stable-enough closure (see bulkOps).
    // eslint-disable-next-line react-hooks/exhaustive-deps
    [partRows, partFilter, matchedParts, liveSelection, pickMatchingOnly, materials, applyTree, regionIdsOf],
  );

  // Tint one scene region directly. `bulkOps.onBulkColor` needs a tree node, which
  // base-deck cells don't have — this keeps the colour control available for them
  // too, so the shared menu offers the same actions from either entry point.
  const setRegionColor = useCallback((regionId: number, color: string | null) => {
    setColorOverrides((prev) => {
      const next = { ...prev };
      if (color === null) delete next[regionId];
      else next[regionId] = color;
      return next;
    });
  }, []);

  // Materials whose multigroup library we have already asked the server to
  // build this session, so repeatedly reassigning the same material doesn't
  // queue a build each time.
  const preparedMaterials = useRef<Set<number>>(new Set());
  const [preparingMaterials, setPreparingMaterials] = useState<string[]>([]);

  // Why the last material build could not run (read-only data volume, no ENDF
  // store) or failed. Shown once, dismissable; before this a refused build was
  // swallowed and the material just stayed unusable with no explanation.
  const [materialBuildNotice, setMaterialBuildNotice] = useState<string | null>(null);

  // Build a material's library data the moment it is ASSIGNED, rather than
  // leaving it to the start of the next run.
  //
  // A material outside the pointwise library is built (both layers, via
  // `srtc data build-material`); one that has pointwise data but is absent from
  // `multigroup_coupled.h5` gets only the multigroup build. Runs would otherwise
  // build it on demand at their own start, so the user pays the ~1–2 min at the
  // moment they expect transport to begin. Not a gate: the user keeps editing.
  const prepareMaterial = useCallback(
    (materialId: number) => {
      if (materialId === 0 || preparedMaterials.current.has(materialId)) return;
      const entry = materials.find((m) => m.id === materialId);
      if (entry?.prebuilt && entry?.adjoint_ready) return;
      preparedMaterials.current.add(materialId);
      const label = entry?.name ?? `#${materialId}`;
      setPreparingMaterials((prev) => (prev.includes(label) ? prev : [...prev, label]));
      const done = () => setPreparingMaterials((prev) => prev.filter((l) => l !== label));
      const start = entry?.prebuilt
        ? startBuildAdjointData(materialId)
        : startBuildMaterial(materialId);
      start
        .then((jobId) =>
          waitForJob(jobId).then(
            () => refreshMaterials(),
            () => {
              preparedMaterials.current.delete(materialId);
              setMaterialBuildNotice(
                `Building data for ${label} failed — the job log in the server output has the reason.`,
              );
            },
          ),
        )
        .catch((e) => {
          preparedMaterials.current.delete(materialId);
          setMaterialBuildNotice(
            `${label} is not built and cannot be built here: ${e instanceof Error ? e.message : String(e)}`,
          );
        })
        .finally(done);
    },
    [materials, refreshMaterials],
  );

  // Reassign a GUI shape's material (base-deck cells are set by the deck).
  const assignMaterial = useCallback(
    async (region: RegionView, materialId: number, density: number) => {
      // GUI-authored shape: identify it by position (the last `shapes.length` regions are
      // the GUI shapes, in flatten order), not by name — named shapes ("boxA") don't match
      // the `shape_N` fallback name.
      prepareMaterial(materialId);
      if (scene && shapes.length > 0) {
        const pos = scene.regions.findIndex((r) => r.id === region.id);
        const shapeIdx = pos - (scene.regions.length - shapes.length);
        if (shapeIdx >= 0 && shapeIdx < shapes.length) {
          applyTree((t) =>
            updateNthShape(t, shapeIdx, (s) => ({ ...s, ...pickedMaterial(materialId, density) })),
          );
          return;
        }
      }
      // Base-deck cell: rewrite its material in the deck text and adopt it as the new
      // base (source of truth) so scene, runs, and save all reflect the change.
      if (region.cell != null) {
        try {
          const deck_text = await setCellMaterial({
            ...(base ?? {}),
            cell: region.cell,
            material_id: materialId,
            density,
          });
          // Adopt the rewritten deck but keep the already-imported detectors (a material
          // change doesn't touch them), so the omit flag persists and no re-import runs.
          const nextBase: BaseSource = { deck_text, omit_deck_point_detectors: true };
          setBase(nextBase);
          setGeometryDirty(true);
          rebuild(nextBase, shapes, false);
        } catch (e) {
          setError(e instanceof Error ? e.message : String(e));
        }
      }
    },
    [applyTree, base, shapes, rebuild, scene, prepareMaterial],
  );

  const selectedRegionView = useMemo(
    () => scene?.regions.find((r) => r.id === selectedRegion) ?? null,
    [scene, selectedRegion],
  );
  const selectedDetectorView = useMemo(
    () => scene?.detectors.find((d) => d.id === selectedDetector) ?? null,
    [scene, selectedDetector],
  );

  // Transform chain for whatever is selected: root → component, or root →
  // a detector's attach target with the detector's own offset alongside.
  //
  // Detectors are matched positionally: the viewer's own point detectors are
  // appended after the deck's, in `userDetectors` order, exactly as shapes are
  // appended after deck cells. A length mismatch means the assumption no longer
  // holds, so the chain is dropped rather than shown against the wrong detector.
  const selectedPart = useMemo(() => {
    if (!selectedRegionView) return null;
    const nodeId = nodeIdForRegion(selectedRegionView);
    return partRows.find((r) => r.id === nodeId) ?? null;
  }, [selectedRegionView, nodeIdForRegion, partRows]);
  const selectionChain = useMemo(() => {
    const none = { rows: [] as ChainRow[], detectorLocal: undefined, setDetectorLocal: undefined };
    if (!scene) return none;

    if (selectedDetectorView?.kind === "point") {
      const points = scene.detectors.filter((d) => d.kind === "point");
      const k = points.findIndex((d) => d.id === selectedDetectorView.id);
      const first = points.length - userDetectors.length;
      const idx = k - first;
      const det = idx >= 0 ? userDetectors[idx] : undefined;
      if (!det?.group) return none;
      const path = nodePath(tree, det.group);
      if (!path) return none;
      return {
        rows: chainRows(path),
        detectorLocal: [det.x, det.y, det.z] as [number, number, number],
        setDetectorLocal: (t: [number, number, number]) =>
          applyDetectors(
            userDetectors.map((d, i) =>
              i === idx ? { ...d, x: t[0], y: t[1], z: t[2] } : d,
            ),
          ),
      };
    }

    if (selectedRegionView) {
      const nodeId = nodeIdForRegion(selectedRegionView);
      const path = nodeId ? nodePath(tree, nodeId) : null;
      if (path) return { ...none, rows: chainRows(path) };
    }
    return none;
  }, [scene, selectedRegionView, selectedDetectorView, tree, userDetectors, applyDetectors, nodeIdForRegion]);

  return (
    <MissionCurvesContext.Provider value={ownsCurve}>
    <div className="viewer">
      <div className="canvas-wrap">
        <Scene
          scene={scene}
          view={view}
          rays={raysVisible ? rays : null}
          rayThreshold={rayThreshold}
          rayMode={rayMode}
          rayBandCount={rayBandCount}
          rayEnabledBands={rayEnabledBands}
          tracks={shownTracks}
          trackVisible={trackVisible}
          escapedOnly={escapeFilterActive}
          renderModes={renderModes}
          colorOverrides={colorOverrides}
          selectedRegion={selectedRegion}
          selectedRegions={selectedRegions}
          unassignedRegions={unassignedRegions}
          pickableRegions={pickableRegions}
          onSelectRegion={handleSelectRegion}
          selectedDetector={selectedDetector}
          onSelectDetector={(id) => {
            setSelectedDetector(id);
            if (id !== null) {
              setSelectedRegion(null);
              setPopup(null);
            }
          }}
          dragMode={dragMode}
        />
      </div>

      <MenuBar
        accountSlot={
          // Only when the server actually has accounts: with SRTC_AUTH=off there
          // is nobody to sign out as, and a chip reading "local" would be noise.
          account.config.auth_enabled ? (
            <AccountMenu
              me={account.me}
              minPasswordLength={account.config.min_password_length}
              onSignOut={account.signOut}
            />
          ) : undefined
        }
        activePanel={dockPanel}
        activeMission={activeMission?.name ?? null}
        onTogglePanel={(p) => setDockPanel((cur) => (cur === p ? null : p))}
        onOpenMaterials={() => openMaterialBuilder()}
        onNewSession={() => {
          // One click from the menu bar, so ask first when there is something
          // to lose. The session is autosaved, but "New" is what discards that.
          const n = shapes.length;
          const hasWork = n > 0 || (scene?.detectors?.length ?? 0) > 0 || base !== null;
          if (
            !hasWork ||
            window.confirm(
              "Start a new session? The current geometry, detectors and material " +
                "assignments are discarded unless you have saved the project.",
            )
          ) {
            newProject();
          }
        }}
        onToggleLoad={() => setLoadBarOpen((v) => !v)}
        loadOpen={loadBarOpen}
        onExportReport={exportReport}
        reportBusy={reportBusy}
        reportEnabled={!!scene}
        onSaveServer={() => void saveToServer(defaultOutPath)}
        onDownloadDeck={() => void downloadDeck()}
        saveEnabled={shapes.length > 0 || userDetectors.length > 0}
        onSaveProjectServer={() => void saveProjectServer(defaultProjectPath)}
        onDownloadProject={() => downloadProject()}
      />
      <Toolbar onView={requestView} dragMode={dragMode} onDragMode={setDragMode} />
      {loadBarOpen && <DeckLoader onLoad={loadBase} loading={loading} />}
      {!loadBarOpen && (
      <ReadinessStrip
        scene={scene}
        shapes={shapes}
        detectorMaterials={detectorMaterials}
        materials={materials}
        hasSpectrum={proton.length >= 2 || electron.length >= 2}
        onOpenPanel={(p) => setDockPanel(p)}
      />
      )}

      {/* Left dock: the part navigator (geometry explorer + deck cells + detectors). */}
      <div
        className={`overlay left-col${panelCollapsed ? " collapsed" : ""}`}
        style={{ width: panelCollapsed ? undefined : panelWidth }}
      >
        <div className="left-col-inner">
          <div className="left-col-head">
            <span className="popup-section" style={{ margin: 0 }}>
              model
            </span>
            <button
              className="collapse-toggle"
              title={panelCollapsed ? "Expand panel" : "Collapse panel"}
              onClick={() => setPanelCollapsed((v) => !v)}
            >
              {panelCollapsed ? "▸" : "▾"}
            </button>
          </div>

          {!panelCollapsed && (
            <>
              {orphanRegions.length > 0 && (
                <div className="save-err" style={{ marginBottom: 6 }}>
                  <strong>
                    {orphanRegions.length} region(s) in the 3D view are not in this tree
                  </strong>{" "}
                  — {orphanRegions.slice(0, 4).map((r) => r.name).join(", ")}
                  {orphanRegions.length > 4 ? "…" : ""}. They cannot be selected or
                  edited, so the view and the model disagree. Reload to restore the
                  autosaved session, or use “New project” to start clean.
                </div>
              )}
              <GeometryExplorer
                root={tree}
                ops={explorerOps}
                bulk={bulkOps}
                vis={regionVis}
                parts={partOps}
                materials={materials}
                onNewMaterial={openMaterialBuilder}
                deck={deckCellsPanel}
                busy={loading}
              />
              <DetectorsSection panel={detectorPanel} />
              <IntegrityPanel
                base={base}
                shapes={shapes}
                selectedRegion={selectedRegion}
                onSelectRegion={setSelectedRegion}
                onSetOverlapPriorities={setOverlapPriorities}
              />
              <SaveDeck
                defaultPath={defaultOutPath}
                busy={saveBusy}
                status={saveStatus}
                dirty={geometryDirty && (shapes.length > 0 || userDetectors.length > 0)}
                onSaveServer={saveToServer}
                onDownload={downloadDeck}
              />
              <ProjectPanel
                defaultPath={defaultProjectPath}
                busy={projectBusy}
                status={projectStatus}
                onSaveServer={saveProjectServer}
                onLoadServer={loadProjectServer}
                onDownload={downloadProject}
                onUpload={uploadProject}
                onNew={newProject}
              />
            </>
          )}
        </div>

        {!panelCollapsed && (
          <div
            className="col-resize-handle"
            title="Drag to resize the panel"
            onPointerDown={startPanelResize}
          />
        )}
      </div>

      {/* Right dock: the function panel opened from the top menu. */}
      {dockPanel && (
        <div className="overlay right-dock">
          <div className="right-dock-head">
            <span className="popup-title">
              {
                {
                  detectors: "Detectors",
                  environment: "Environment",
                  transport: "1D Transport",
                  run: "Run",
                  forward3d: "Forward 3D",
                  "insert-shape": "Insert shape",
                  "import-step": "STEP import",
                  results: "Results",
                  mission: "Mission profile",
                }[dockPanel]
              }
            </span>
            <button className="rm" title="close panel" onClick={() => setDockPanel(null)}>
              ✕
            </button>
          </div>
          <div className="right-dock-body">
            {dockPanel === "insert-shape" && (
              <ShapeBuilder onAdd={addShape} materials={materials} onNewMaterial={openMaterialBuilder} targetGroup={selectedGroupName} />
            )}
            {dockPanel === "import-step" && (
              <StepImportPanel onAdd={addShape} materials={materials} onNewMaterial={openMaterialBuilder} onAddAssembly={addAssembly} onAddAssemblyNested={addAssemblyNested} onImportsChanged={refreshStepImports} />
            )}
            {dockPanel === "detectors" && <DetectorsTab panel={detectorPanel} />}
            {/* Run history. `resultsRefresh` bumps when a job finishes so a new
                run shows up without reopening the panel. */}
            {dockPanel === "results" && <ResultsTab
                refreshKey={resultsRefresh}
                duration={{ value: mission.durationValue, unit: mission.durationUnit }}
              />}
            {dockPanel === "mission" && (
              <MissionPanel
                active={activeMission?.name ?? null}
                status={missionStatus}
                setStatus={setMissionStatus}
                save={saveMission}
                apply={applyMission}
                download={downloadMission}
                upload={uploadMission}
                duration={{ value: mission.durationValue, unit: mission.durationUnit }}
                onDurationChange={setDuration}
                doseDepth={mission.doseDepth}
                contents={missionContents}
                onRemoveCurve={(c) =>
                  setMission((m) => ({ ...m, curves: m.curves.filter((x) => x !== c) }))
                }
              />
            )}
            {dockPanel === "forward3d" && (
              <Forward3dTab
                base={base}
                shapes={shapes}
                detectors={resolvedDetectors}
                scoringChoices={scoringChoices}
                addTracks={addTracks}
                onResult={(r, jobId) => {
                  setRunResult(r);
                  setRunPerSource(true);
                  setRunJobId(jobId);
                  setRunSpectrumFetcher(() => undefined);
                  setResultsOpen(true);
                  noteRunFinished();
                }}
              />
            )}
            {dockPanel === "environment" && (
              <EnvironmentTab
                sources={sources}
                normalizedSources={normalizedSources}
                onAddSource={addSpectrumSource}
                onRemoveSource={removeSpectrumSource}
                onSourceMetaChange={updateSpectrumSource}
                onLoadSourceFile={loadSpectrumSourceFile}
                nielOn={nielOn}
                setNielOn={setNielOn}
                nielProton={nielProton}
                setNielProton={setNielProton}
                nielElectron={nielElectron}
                setNielElectron={setNielElectron}
                onHeavyIonChange={setHeavyIon}
                heavyIonSettings={mission.heavyIon}
                onHeavyIonSettingsChange={setHeavyIonSettings}
                activeMission={activeMission?.name ?? null}
                onAddToMission={addToMission}
              />
            )}
            {dockPanel === "transport" && (
              <TransportTab
                normalizedSources={normalizedSources}
                duration={{ value: mission.durationValue, unit: mission.durationUnit }}
                nielOn={nielOn}
                nielProton={nielProton}
                nielElectron={nielElectron}
                heavyIon={heavyIon}
                modelMaterials={[
                  ...new Set(
                    (scene?.regions ?? []).flatMap((r) =>
                      r.is_world || !r.material_id
                        ? []
                        : (materials.find((m) => m.id === r.material_id)?.slug ?? []),
                    ),
                  ),
                ]}
                missionCurves={mission.curves}
                run={curveRun}
                startRun={startCurveRun}
                settings={mission.doseDepth}
                onSettingsChange={setDoseDepthSettings}
                activeMission={activeMission?.name ?? null}
                onAddToMission={addToMission}
              />
            )}
            {dockPanel === "run" && (
              <div className="popup-modes" style={{ marginBottom: 8 }}>
                <button
                  className={runMode === "raytrace" ? "chip active" : "chip"}
                  title="fast dose estimate: 4π ray cast folded through a 1D dose-depth curve"
                  onClick={() => setRunMode("raytrace")}
                >
                  Raytrace
                </button>
                <button
                  className={runMode === "adjoint" ? "chip active" : "chip"}
                  title="full 3D multigroup adjoint Monte Carlo"
                  onClick={() => setRunMode("adjoint")}
                >
                  Adjoint MC
                </button>
              </div>
            )}
            {dockPanel === "run" && runMode === "adjoint" && (
              <AdjointTab
                base={base}
                shapes={shapes}
                detectors={resolvedDetectors}
                scene={scene}
                detectorMaterials={detectorMaterials}
                materials={materials}
                normalizedSources={normalizedSources}
                nielOn={nielOn}
                setNielOn={setNielOn}
                nielProton={nielProton}
                setNielProton={setNielProton}
                nielElectron={nielElectron}
                setNielElectron={setNielElectron}
                charging={mission.charging}
                onChargingChange={setChargingSettings}
                doseScale={(runBasis ?? liveBasis).scale}
                duration={{ value: mission.durationValue, unit: mission.durationUnit }}
                onDurationChange={setDuration}
                addTracks={addTracks}
                clearTracks={clearTracks}
                onResult={(r, jobId, spectrumFetcher, species) => {
                  setRunResult(r);
                  setRunPerSource(false);
                  // A point run has no job id and is always a fresh result; a
                  // surface job re-fires this for the SAME id when the tab
                  // remounts, and must keep the sources it was run with. Only
                  // the species the tab actually ran are in the basis: an
                  // unticked fluence source does not make a flux run a total.
                  if (jobId === undefined || jobId !== runJobId || !runSnapshot) {
                    setRunSnapshot({
                      sources: (["proton", "electron"] as Species[])
                        .filter((sp) => !species || species.includes(sp))
                        .flatMap((sp) =>
                          normalizedSources[sp]
                            .filter((x) => x.points.length >= 2)
                            .map((x) => summarizeSource(sp, x)),
                        ),
                      missionName: activeMission?.name ?? null,
                    });
                  }
                  setRunJobId(jobId);
                  setRunSpectrumFetcher(() => spectrumFetcher);
                  setResultsOpen(true);
                  noteRunFinished();
                }}
              />
            )}
            {dockPanel === "run" && runMode === "raytrace" && (
              <>
                <RaytraceTab
                  base={base}
                  shapes={shapes}
                  detectors={resolvedDetectors}
                  scene={scene}
                  detectorMaterials={detectorMaterials}
                  proton={proton}
                  electron={electron}
                  heavyIon={heavyIon}
                  sources={normalizedSources}
                  missionName={activeMission?.name ?? null}
                  duration={{ value: mission.durationValue, unit: mission.durationUnit }}
                  onReport={(r) => {
                    setRaytraceReport(r);
                    noteRunFinished();
                  }}
                />
                <RaysPanel
                  rays={rays}
                  loaded={!raySetIsEmpty(raySet)}
                  stepper={
                    raySet.byDetector.size > 0 && activePoint
                      ? {
                          name: activePoint.name,
                          index: pointDetectorRefs.findIndex((d) => d.id === activePoint.id) + 1,
                          count: pointDetectorRefs.length,
                          onStep: stepPointDetector,
                        }
                      : null
                  }
                  notice={
                    shownRays.kind === "untraced"
                      ? `${shownRays.detector.name} was added after the trace: Trace again to include it.`
                      : shownRays.kind === "rays" && shownRays.moved
                        ? "This detector has moved since the trace: the rays show where it was. Trace again to update."
                        : null
                  }
                  busy={rayBusy}
                  nRays={nRays}
                  onNRays={setNRays}
                  onTrace={runTraceRays}
                  onClear={() => setRaySet(EMPTY_RAY_SET)}
                  visible={raysVisible}
                  onVisible={setRaysVisible}
                  threshold={rayThreshold}
                  onThreshold={setRayThreshold}
                  shownCount={shownRayCount}
                  mode={rayMode}
                  onMode={setRayMode}
                  nBands={rayBandCount}
                  onNBands={setRayBandCount}
                  enabledBands={rayEnabledBands}
                  onEnabledBands={setRayEnabledBands}
                  doseScale={rayCurveScale}
                  curves={rayCurves.curves}
                  curveSources={rayCurves.sources}
                  curve={rayCurve}
                  onCurve={setRayCurve}
                />
              </>
            )}
          </div>
        </div>
      )}
      <InfoPanel
        region={selectedRegionView}
        detector={selectedDetectorView}
        shifted={dockPanel !== null}
        chain={selectionChain.rows}
        part={selectedPart?.info}
        partLabel={selectedPart ? displayName(selectedPart) : undefined}
        detectorLocal={selectionChain.detectorLocal}
        onTranslate={treeOps.onTranslate}
        onRotate={treeOps.onRotate}
        onDetectorLocal={selectionChain.setDetectorLocal}
      />

      {matBuilder && (
        <MaterialBuilder
          userMaterials={materials.filter((m) => m.user)}
          onCreated={(m) => {
            refreshMaterials();
            matBuilder.assign?.(m);
            setMatBuilder(null);
          }}
          onChanged={refreshMaterials}
          onClose={() => setMatBuilder(null)}
        />
      )}

      {/* The shared geometry menu. The opener supplies whichever identity it has
          (viewport → region, part navigator → tree node) and the other is resolved
          here, so the same part offers the same actions from either entry point. */}
      {popup &&
        (() => {
          const nodeId = popup.nodeId ?? (popup.region ? nodeIdForRegion(popup.region) : undefined);
          const region = popup.region ?? (nodeId ? regionVis.regionForNode(nodeId) : undefined);
          const node = nodeId ? findNode(tree, nodeId) : null;
          const isGroup = node?.kind === "group";
          if (!region && !node) return null;
          // Prefer the part navigator's label so the header matches the tree row
          // the user right-clicked ("Box 3×3×3", not the backend's "shape_3").
          const title = node
            ? node.kind === "group"
              ? node.name
              : shapeTitle(node)
            : region && region.cell !== null
              ? `Cell ${region.cell}`
              : (region?.name ?? "part");
          // The world cell's material is structural, and base-deck cell materials
          // are owned by the deck text (assignMaterial rewrites it there).
          const canAssignMaterial = !region?.is_world;
          return (
            <ShapeContextMenu
              x={popup.x}
              y={popup.y}
              target={{
                nodeId,
                region,
                title,
                isGroup,
                groupVis: isGroup && nodeId ? subtreeVisState(tree, nodeId, regionVis) : undefined,
              }}
              materials={materials}
              onNewMaterial={openMaterialBuilder}
              mode={!isGroup && region ? (renderModes[region.id] ?? "solid") : undefined}
              onMode={!isGroup && region ? (m) => setMode(region.id, m) : undefined}
              onBulkVisibility={
                isGroup && nodeId ? (hidden) => bulkOps.onBulkVisibility(nodeId, hidden) : undefined
              }
              onAssignMaterial={
                canAssignMaterial
                  ? (mid, density) => {
                      // Tree nodes go through the subtree writer (an assembly assigns to
                      // every part under it); a base-deck cell has no node, so its
                      // material is rewritten in the deck text instead.
                      if (nodeId) bulkOps.onBulkMaterial(nodeId, mid);
                      else if (region) assignMaterial(region, mid, density);
                      setPopup(null);
                    }
                  : undefined
              }
              materialNote={
                region?.is_world ? "The world cell's material is fixed." : undefined
              }
              onColor={
                nodeId
                  ? (c) => bulkOps.onBulkColor(nodeId, c)
                  : region
                    ? (c) => setRegionColor(region.id, c)
                    : undefined
              }
              onRename={
                nodeId && node
                  ? () => {
                      const current = node.kind === "group" ? node.name : (node.shape.name ?? "");
                      const name = window.prompt("Rename", current);
                      if (name && name.trim()) explorerOps.onRename(nodeId, name.trim());
                    }
                  : undefined
              }
              onAddGroup={isGroup && nodeId ? () => explorerOps.onAddGroup(nodeId) : undefined}
              onEditShape={(() => {
                // CSG shapes only: focus the part in the navigator, whose properties
                // panel carries the dimension/rotation editors (STEP parts and
                // base-deck cells have no editable dimensions).
                if (!node || node.kind !== "shape" || node.shape.kind === "mesh_part")
                  return undefined;
                return () => {
                  setSelectedGroupId(node.id);
                  setPanelCollapsed(false);
                };
              })()}
              onAddDetectorHere={
                nodeId
                  ? () => applyDetectors([...userDetectors, { x: 0, y: 0, z: 0, group: nodeId }])
                  : undefined
              }
              onRemove={
                nodeId && nodeId !== "root" ? () => explorerOps.onRemove(nodeId) : undefined
              }
              onClose={() => setPopup(null)}
              busy={loading}
            />
          );
        })()}

      {preparingMaterials.length > 0 && (
        <div className="overlay preparing-materials">
          <span className="spinner-dot" />
          <span>
            Building cross-section data for {preparingMaterials.join(", ")} — you can
            keep editing; runs will wait for it.
          </span>
        </div>
      )}

      {materialBuildNotice != null && (
        <div className="overlay restored-notice">
          <span>{materialBuildNotice}</span>
          <button className="rm" title="dismiss" onClick={() => setMaterialBuildNotice(null)}>
            ✕
          </button>
        </div>
      )}

      {restoredNotice != null && (
        <div className="overlay restored-notice">
          <span>
            Restored your last session — {restoredNotice} shape
            {restoredNotice === 1 ? "" : "s"} in the build tree. Nothing was loaded
            from disk.
          </span>
          <button onClick={newProject}>Start blank</button>
          <button className="rm" title="keep it" onClick={() => setRestoredNotice(null)}>
            ✕
          </button>
        </div>
      )}

      <div className="overlay hint">
        {error ? (
          <span className="error">Error: {error}</span>
        ) : (
          <span>Drag to orbit · scroll to zoom · click a cell/detector for details</span>
        )}
      </div>

      <BuildInfo />

      {resultsOpen && runResult && (
        <ResultsPopup
          result={runResult}
          basis={runBasis ?? liveBasis}
          perSource={runPerSource}
          jobId={runJobId}
          pointSpectrumFetcher={runSpectrumFetcher}
          onClose={() => setResultsOpen(false)}
        />
      )}

      {tracks.length > 0 && (
        <div className="overlay trackslegend">
          <div className="popup-head">
            <span className="popup-title">Particle tracks</span>
            <button
              className="rm"
              title="discard tracks (frees memory — rerun with 'trace particle paths' to record again)"
              onClick={clearTracks}
            >
              ✕
            </button>
          </div>
          {trackDetectors.length > 0 && (
            <>
              <DetectorStepper
                name={
                  pointDetectorRefs.find((d) => d.id === trackDetector)?.name ??
                  `detector ${trackDetector}`
                }
                index={trackDetectors.indexOf(trackDetector ?? -1) + 1}
                count={trackDetectors.length}
                onStep={(step) => {
                  const next = stepDetector(trackDetectorRefs, trackDetector, step);
                  if (next !== null) setSelectedDetector(next);
                }}
                title="adjoint tracks are born at a detector; step through the detectors in this run, or select one in the scene"
              />
              {trackDetector !== null && !trackDetectors.includes(trackDetector) && !allTrackDetectors && (
                <div className="rayhint">No tracks for this detector: the run did not include it.</div>
              )}
              {trackDetectors.length > 1 && (
                <label className="track-legend-row" title="draw every detector's tracks together">
                  <input
                    type="checkbox"
                    checked={allTrackDetectors}
                    onChange={(e) => setAllTrackDetectors(e.target.checked)}
                  />
                  <span style={{ fontSize: 11 }}>all detectors</span>
                </label>
              )}
            </>
          )}
          {["electron", "photon", "proton", "neutron", "rustino"].map((ty) => {
            const of = shownTracks.filter((t) => t.particle_type === ty);
            const shown = escapeFilterActive
              ? of.filter((t) => t.reached_source !== false).length
              : of.length;
            return (
              <label className="track-legend-row" key={ty}>
                <input
                  type="checkbox"
                  checked={trackVisible[ty] ?? true}
                  disabled={of.length === 0}
                  onChange={(e) =>
                    setTrackVisible((prev) => ({ ...prev, [ty]: e.target.checked }))
                  }
                />
                <span className="track-swatch" style={{ background: particleColor(ty) }} />
                <span>
                  {ty} ({shown})
                </span>
              </label>
            );
          })}
          {/* Adjoint-only filter: forward tracks carry no `reached_source`, so
              showing it for them would offer a control that hides everything. */}
          {hasEscapeFlag && (
            <label className="track-legend-row" title="show only adjoint tracks that reach the source region and contribute to detector dose">
              <input
                type="checkbox"
                checked={escapedOnly}
                onChange={(e) => setEscapedOnly(e.target.checked)}
              />
              <span style={{ fontSize: 11 }}>escaping (dose-contributing) only</span>
            </label>
          )}
        </div>
      )}
    </div>
    </MissionCurvesContext.Provider>
  );
}
