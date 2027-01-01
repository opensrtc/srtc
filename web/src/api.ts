// Types mirroring the Rust `SceneModel` JSON, plus the load call.

import type { CurveNeed, CurveRecord } from "./curveSource";
import { reportUnauthorized } from "./authEvents";
import { NotBuiltError, parseNotBuilt, withMaterialGate } from "./materialGate";


// Configurable API base so a separate frontend container can target the backend
// service. Default "" = same-origin (single-server / dev-proxy mode).
export const API_BASE = (import.meta.env.VITE_API_BASE as string | undefined) ?? "";

function apiUrl(path: string): string {
  return `${API_BASE}${path}`;
}

/**
 * Notice an expired session on any response.
 *
 * A session expires on a timer, so the first sign that it is gone is an ordinary
 * request failing rather than anything the user did. Funnelling every 401 through
 * one handler turns that into a single "your session expired" prompt instead of a
 * scatter of confusing per-panel errors.
 *
 * Called from the two JSON wrappers below and from every raw `fetch` in this file
 * that bypasses them (uploads, blob reads, DELETEs).
 */
function checkAuth(res: Response): Response {
  if (res.status === 401) reportUnauthorized();
  return res;
}

/// The message to show for a failed response: the server's own `error` text
/// when it sent one (every `/api/` error does), else the body, else the status.
/// Every caller goes through this. Reading the body only on POST used to turn
/// each GET failure into a bare "HTTP 422", however well the server explained it.
export async function errorMessage(res: Response): Promise<string> {
  let text = "";
  try {
    text = (await res.text()).trim();
  } catch {
    /* no body */
  }
  return messageOf(res.status, text);
}

function messageOf(status: number, text: string): string {
  if (text) {
    try {
      const b = JSON.parse(text);
      if (typeof b?.error === "string" && b.error) return b.error;
    } catch {
      /* not JSON */
    }
    if (text.length <= 300 && !text.startsWith("<")) return text;
  }
  return `HTTP ${status}`;
}

async function postJson<T>(path: string, body: unknown): Promise<T> {
  const res = await fetch(apiUrl(path), {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(body),
  });
  checkAuth(res);
  if (!res.ok) {
    const text = (await res.text().catch(() => "")).trim();
    const notBuilt = parseNotBuilt(res.status, text);
    throw notBuilt ? new NotBuiltError(notBuilt) : new Error(messageOf(res.status, text));
  }
  return res.json();
}

/** Start a run. A material without physics data is offered to be built first. */
const postRun = <T>(path: string, body: unknown): Promise<T> => withMaterialGate(() => postJson<T>(path, body));

async function getJson<T>(path: string, timeoutMs?: number): Promise<T> {
  const controller = timeoutMs ? new AbortController() : undefined;
  const timer = controller ? setTimeout(() => controller.abort(), timeoutMs) : undefined;
  try {
    const res = checkAuth(await fetch(apiUrl(path), { signal: controller?.signal }));
    if (!res.ok) throw new Error(await errorMessage(res));
    return await res.json();
  } catch (e) {
    if (e instanceof DOMException && e.name === "AbortError") {
      throw new Error(`timed out waiting for ${path} (${(timeoutMs! / 1000).toFixed(0)}s)`);
    }
    throw e;
  } finally {
    if (timer) clearTimeout(timer);
  }
}

export type Primitive =
  | { kind: "box"; center: [number, number, number]; half: [number, number, number] }
  | { kind: "cylinder"; base: [number, number, number]; axis: [number, number, number]; radius: number }
  | { kind: "sphere"; center: [number, number, number]; radius: number };

export type RenderShape =
  | { type: "primitive"; primitive: Primitive }
  | { type: "mesh"; positions: number[]; normals: number[]; indices: number[] }
  // One placed occurrence of scene.mesh_protos[proto]; transform is
  // world-from-part, row-major 3×4, cm.
  | { type: "mesh_instance"; proto: number; transform: number[] }
  | { type: "none" };

/// Shared prototype display mesh (indexed; flat-shaded client-side).
export interface MeshProtoRender {
  positions: number[];
  indices: number[];
  source_triangles: number;
}

export interface RegionView {
  id: number;
  cell: number | null;
  name: string;
  material_id: number;
  material_name: string;
  density_g_cm3: number;
  is_void: boolean;
  is_world: boolean;
  render: RenderShape;
  /** The surface bounding this region from outside — the part's own skin.
   *  This is what a coupling surface resolves to: pick a part, couple on this.
   *  Absent for the world cell and for a deck cell with no single such surface. */
  bounding_surface_id?: number;
  /** World-space AABB [min, max] in cm; absent for the world cell. Detectors
   *  attached to a part or group anchor on the centre of this — a mesh_instance
   *  transform's translation is the part's local ORIGIN, which for STEP data is
   *  usually nowhere near the part. */
  bounds?: [[number, number, number], [number, number, number]];
}

export type DetectorView =
  | { kind: "point"; id: number; name: string; position: [number, number, number]; material_id: number }
  | { kind: "surface"; id: number; name: string; surface_id: number }
  | { kind: "volume"; id: number; name: string; region_id: number };

export interface SceneModel {
  bounds: [[number, number, number], [number, number, number]];
  regions: RegionView[];
  detectors: DetectorView[];
  mesh_protos: MeshProtoRender[];
  /** Identity of the geometry build; echo via LoadRequest.known_geometry_token. */
  geometry_token?: string;
  /** True when regions/mesh_protos were elided because the client already holds them. */
  geometry_reused?: boolean;
  /** Identity of the mesh-prototype set; echo via known_mesh_protos_token. */
  mesh_protos_token?: string;
  /** True when only mesh_protos was elided (regions are fresh). */
  mesh_protos_reused?: boolean;
}

/** Which shape keeps a volume two shapes share: the higher priority (absent = 0),
 *  and between equals the one first in the tree. Set from the overlap check. */
interface OverlapRank {
  overlap_priority?: number;
  /** Empty space on purpose. Material 0 without it is a part nobody has given a
   *  material, which a run refuses (see voidMaterial.ts). */
  void?: boolean;
}

export type UserShape = OverlapRank &
  (
  | {
      kind: "box";
      center: [number, number, number];
      size: [number, number, number];
      /** Euler degrees about fixed world axes, applied X → Y → Z. */
      rotation?: [number, number, number];
      thickness: number;
      material_id: number;
      density: number;
      name?: string;
    }
  | {
      kind: "cylinder";
      base: [number, number, number];
      axis: [number, number, number];
      radius: number;
      thickness: number;
      material_id: number;
      density: number;
      name?: string;
    }
  | {
      kind: "sphere";
      center: [number, number, number];
      radius: number;
      thickness: number;
      material_id: number;
      density: number;
      name?: string;
    }
  | {
      kind: "mesh_part";
      /// Server path of an srtc-cad geometry.h5 artifact (absolute).
      file: string;
      /// Part group id (p0000) or product name; optional for single-part artifacts.
      part?: string;
      /// Assembly occurrence selector (index or path): places the prototype
      /// with its stored rigid transform; implies `part`.
      instance?: string;
      scale?: number;
      /// Placement rotation, Euler degrees about the fixed world axes (X → Y → Z),
      /// applied about the parent frame's origin and BEFORE `offset`. Emitted as
      /// the MESH card's `rotate=`; absent means no rotation.
      rotation?: [number, number, number];
      /// Placement translation (cm); how group moves reposition the part.
      offset: [number, number, number];
      material_id: number;
      density: number;
      name?: string;
    }
  );

export interface PointDetector {
  x: number;
  y: number;
  z: number;
  name?: string;
  /// Frontend-only: group id this detector is nested in (x/y/z are then relative to the
  /// group). Stripped + resolved to absolute before sending to the backend.
  group?: string;
}

export interface LoadRequest {
  deck_text?: string;
  path?: string;
  shapes?: UserShape[];
  detectors?: PointDetector[];
  omit_deck_point_detectors?: boolean;
  grid?: number;
  /** Last seen SceneModel.geometry_token: the server skips the regions +
   *  mesh payloads when it still matches (e.g. detector-only edits). */
  known_geometry_token?: string;
  /** Last seen SceneModel.mesh_protos_token: the server skips just the mesh
   *  prototype payload when it still matches (e.g. CSG shape edits). */
  known_mesh_protos_token?: string;
}

export interface RayOut {
  dose_rad_day?: number;
  dir: [number, number, number];
  total_g_cm2: number;
  length_cm: number;
}

export interface RaysModel {
  origin: [number, number, number];
  rays: RayOut[];
  min_g_cm2: number;
  max_g_cm2: number;
  p10_g_cm2: number;
  /** Model mass [g] from the same 4π cast (r²-weighted). */
  mass_g: number;
  total_dose_rad_day?: number;
}

export interface RaysRequest {
  deck_text?: string;
  path?: string;
  shapes?: UserShape[];
  origin?: [number, number, number];
  n_rays?: number;
  /// Dose-depth curve name (from listCurves) — adds per-ray + total dose.
  curve?: string;
}

/// One ray fan per origin, in order, on a single geometry build server-side —
/// how the viewer traces every point detector in one go.
export async function traceRaysMany(
  req: Omit<RaysRequest, "origin"> & { origins: [number, number, number][] },
): Promise<RaysModel[]> {
  return (await postJson<{ models: RaysModel[] }>("/api/geometry/rays/many", req)).models;
}

export async function traceRays(req: RaysRequest): Promise<RaysModel> {
  const res = await fetch(apiUrl("/api/geometry/rays"), {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(req),
  });
  checkAuth(res);
  if (!res.ok) {
    throw new Error(await errorMessage(res));
  }
  return res.json();
}

export interface OverlapView {
  region_a: number;
  region_b: number;
  name_a: string;
  name_b: string;
  overlap_cm3: number;
  /** The region that keeps the shared volume in every run (region_a or region_b). */
  owner: number;
  /** Position in the request's shapes; null for a cell of the loaded deck. */
  shape_a: number | null;
  shape_b: number | null;
  /** Same material and density: the owner makes no difference to a dose. */
  same_material: boolean;
}

export interface RegionMassView {
  region_id: number;
  name: string;
  material_id: number;
  material_name: string;
  density_g_cm3: number;
  volume_cm3: number;
  mass_g: number;
  /** STEP/mesh regions: exact analytic mesh volume [cm³] (import cross-check); null for CSG. */
  mesh_volume_cm3?: number | null;
}

export interface IntegrityModel {
  regions: RegionMassView[];
  total_mass_g: number;
  samples: number;
  overlaps: OverlapView[];
  has_overlaps: boolean;
  raytrace_mass_g: number;
  raytrace_n_rays: number;
  raytrace_origin: [number, number, number];
  raytrace_per_octant_g: number[];
}

export interface IntegrityRequest {
  deck_text?: string;
  path?: string;
  shapes?: UserShape[];
  origin?: [number, number, number];
  samples?: number;
  n_rays?: number;
}

export async function checkIntegrity(req: IntegrityRequest): Promise<IntegrityModel> {
  return postJson<IntegrityModel>("/api/geometry/integrity", req);
}

export interface SaveRequest {
  deck_text?: string;
  path?: string;
  shapes?: UserShape[];
  detectors?: PointDetector[];
  omit_deck_point_detectors?: boolean;
  out_path?: string;
}

export interface SaveResponse {
  deck_text: string;
  bytes: number;
  written_path: string | null;
}

export async function saveDeck(req: SaveRequest): Promise<SaveResponse> {
  const res = await fetch(apiUrl("/api/geometry/save"), {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(req),
  });
  checkAuth(res);
  if (!res.ok) {
    throw new Error(await errorMessage(res));
  }
  return res.json();
}

export async function loadGeometry(req: LoadRequest): Promise<SceneModel> {
  return postJson<SceneModel>("/api/geometry/load", req);
}

/// Server-side project persistence. The server never interprets `project_json`
/// (see `SrtcProject` below) — it only writes/reads bytes at a path, mirroring
/// the geometry-save server-write mode.
export async function saveProjectToServer(
  projectJson: string,
  outPath: string,
): Promise<{ written_path: string; bytes: number }> {
  return postJson("/api/project/save", { project_json: projectJson, out_path: outPath });
}

export async function loadProjectFromServer(path: string): Promise<string> {
  const res = await postJson<{ project_json: string }>("/api/project/load", { path });
  return res.project_json;
}

export interface SetMaterialRequest {
  deck_text?: string;
  path?: string;
  cell: number;
  material_id: number;
  density: number;
}

// Reassign a base-deck cell's material; returns the rewritten deck text to adopt as base.
export async function setCellMaterial(req: SetMaterialRequest): Promise<string> {
  return (await postJson<{ deck_text: string }>("/api/geometry/set_material", req)).deck_text;
}

// --- Materials, curves, and calculation jobs -------------------------------

export interface MaterialEntry {
  id: number;
  name: string;
  slug: string;
  density_g_cm3: number;
  /// In the pointwise library (1D forward). False/undefined means NOT BUILT:
  /// nothing falls back to analytic data, so a run either builds it first
  /// (source checkout with the raw ENDF store) or is refused.
  prebuilt?: boolean;
  /// Present in multigroup_coupled.h5 — usable by the 3D adjoint.
  adjoint_ready?: boolean;
  /// User-defined material (stored server-side, deletable, ids ≥ 411).
  user?: boolean;
  /// Its elements that have no proton reaction data: built and transported
  /// without proton nuclear reactions on them.
  no_proton_data?: string[];
}

export interface ElementInfo {
  z: number;
  symbol: string;
  name: string;
  atomic_mass_g_mol: number;
  /// False when there is no nuclear data for it: no material with it can be built.
  buildable?: boolean;
  /// False when protons have no nuclear reactions on it in the data.
  proton_data?: boolean;
}

export interface UserMaterialSpec {
  name: string;
  density_g_cm3: number;
  elements: { z: number; atom_pct: number }[];
}

export interface SpectrumPoint {
  energy_mev: number;
  value: number;
}

export interface JobSnapshot {
  id: string;
  kind: string;
  status: "running" | "done" | "failed";
  log_tail?: string;
  result?: any;
  error?: string | null;
  created_unix?: number;
  /** Dose-depth curve jobs only. */
  progress?: CurveProgress | null;
}

/** How far a dose-depth curve job has got. */
export interface CurveProgress {
  /** Physics-table loads begun, one per source. */
  tables: number;
  /** Shield thicknesses finished, of `total` (null until the tables are in). */
  done: number;
  total: number | null;
}

export async function listMaterials(): Promise<MaterialEntry[]> {
  return (await getJson<{ materials: MaterialEntry[] }>("/api/materials")).materials;
}

/** Compendium materials srtc's 1D forward transport has physics tables for. */
export interface NielCurves {
  material: string;
  proton: SpectrumPoint[];
  electron: SpectrumPoint[];
  caveat: string;
}

/// Computed displacement-damage (NIEL) curves for a compendium material slug.
export async function getNielCurves(slug: string): Promise<NielCurves> {
  return getJson<NielCurves>(`/api/niel/${slug}`);
}

export async function listElements(): Promise<ElementInfo[]> {
  return (await getJson<{ elements: ElementInfo[] }>("/api/elements")).elements;
}

export async function createMaterial(spec: UserMaterialSpec): Promise<MaterialEntry> {
  return (await postJson<{ material: MaterialEntry }>("/api/materials", spec)).material;
}

export async function deleteMaterial(id: number): Promise<void> {
  // Was a bare path, ignoring API_BASE — broken for a split-origin frontend.
  const res = await fetch(apiUrl(`/api/materials/${id}`), { method: "DELETE" });
  checkAuth(res);
  if (!res.ok) throw new Error(await errorMessage(res));
}

/// Kick off `srtc data build-material` (both library layers, merging) for these
/// materials, in one pass. Rejects with the server's reason where building is
/// impossible (read-only volume, no ENDF store).
export async function startBuildMaterials(materialIds: number[]): Promise<string> {
  return (
    await postJson<{ job_id: string }>("/api/jobs/build_material", { material_ids: materialIds })
  ).job_id;
}

export async function listForwardMaterials(): Promise<MaterialEntry[]> {
  return (await getJson<{ materials: MaterialEntry[] }>("/api/forward-materials")).materials;
}

export async function listCurves(): Promise<string[]> {
  return (await listCurvesWithSources()).curves;
}

/** The curves, and for those that record it, what each was made from. */
export async function listCurvesWithSources(): Promise<{
  curves: string[];
  sources: Record<string, CurveRecord>;
}> {
  const r = await getJson<{ curves: string[]; sources?: Record<string, CurveRecord> }>("/api/curves");
  return { curves: r.curves, sources: r.sources ?? {} };
}

export type CurveDose = { dose: number; label: string } | { error: string };

export interface CurveDoses {
  /** What each curve gives on the run's own rays, by curve name. */
  doses: Record<string, CurveDose>;
  /** Materials the rays cross, most first, as shares of the areal density, each
   *  with the curve of the run's own environment made in it, if there is one. */
  shield: { slug: string; name: string; share: number; curve: string | null }[];
  /** Those curves combined layer by layer; null when a material has none.
   *  `doubtful_share`: the part of the dose where electrons have run out of range
   *  and combining is known to fail. */
  layered: { dose: number; doubtful_share: number; label: string } | null;
}

/** Fold dose-depth curves through a finished raytrace. */
export async function fetchCurveDoses(
  runId: string,
  curves: string[],
  need: CurveNeed | null,
): Promise<CurveDoses> {
  return postJson<CurveDoses>(`/api/results/${encodeURIComponent(runId)}/curve-doses`, {
    curves,
    environment: need?.environment,
    detector_materials: need?.detectorMaterials ?? [],
  });
}

/** One dose column from a curve CSV — the total, or one particle type's contribution. */
export interface CurveSeries {
  label: string;
  points: [number, number][];
}

/** A generated dose-depth curve's plot series, for the Environment tab's curve
 * viewer. `series[0]` is always the total dose; a curve built from more than
 * one particle type carries one additional series per type. */
export interface CurveData {
  name: string;
  x_label: string;
  series: CurveSeries[];
}

export async function getCurve(name: string): Promise<CurveData> {
  return getJson<CurveData>(`/api/curves/detail?name=${encodeURIComponent(name)}`, 20000);
}

/** One spectrum-vs-depth file available for a curve (proton→proton+neutron, electron→electron+photon). */
export interface CurveSpectrumFile {
  particle: string;
  depth_g_cm2: number;
  file: string;
}

export async function listCurveSpectra(curveName: string): Promise<CurveSpectrumFile[]> {
  return (
    await getJson<{ files: CurveSpectrumFile[] }>(
      `/api/curves/spectra?name=${encodeURIComponent(curveName)}`,
      20000,
    )
  ).files;
}

export interface CurveSpectrumData {
  bin_low_MeV: number[];
  bin_high_MeV: number[];
  fluence: number[];
}

export async function getCurveSpectrum(
  curveName: string,
  file: string,
): Promise<CurveSpectrumData> {
  return getJson<CurveSpectrumData>(
    `/api/curves/spectrum?name=${encodeURIComponent(curveName)}&file=${encodeURIComponent(file)}`,
    20000,
  );
}

export async function getDefaultSpectra(): Promise<{
  proton: SpectrumPoint[];
  electron: SpectrumPoint[];
  /** File names of the shipped examples, for labelling results. */
  proton_file?: string;
  electron_file?: string;
}> {
  return getJson("/api/default-spectra");
}

export async function getJob(id: string): Promise<JobSnapshot> {
  return getJson<JobSnapshot>(`/api/jobs/${id}`);
}

/** Poll a job to completion. Resolves on `done`, rejects on `failed`/timeout. */
export async function waitForJob(
  id: string,
  { intervalMs = 1000, timeoutMs = 600_000 }: { intervalMs?: number; timeoutMs?: number } = {},
): Promise<JobSnapshot> {
  const deadline = Date.now() + timeoutMs;
  for (;;) {
    const snap = await getJob(id);
    if (snap.status === "done") return snap;
    if (snap.status === "failed") throw new Error(snap.error ?? `job ${id} failed`);
    if (Date.now() > deadline) throw new Error(`job ${id} timed out`);
    await new Promise((r) => setTimeout(r, intervalMs));
  }
}

// Tracks are never embedded in the polled job snapshot (see the server's
// get_job_tracks) — the raw per-run dump can be tens of MB, so it stays on disk
// until a client actually wants to visualize it. Call this once, after the job
// is done and `result.tracks_available` is true.
export async function getJobTracks(id: string, perType?: number): Promise<Track[]> {
  const qs = perType != null ? `?per_type=${perType}` : "";
  const res = await getJson<{ tracks: Track[] }>(`/api/jobs/${id}/tracks${qs}`);
  return res.tracks ?? [];
}

export interface DetectorSpectrum {
  detector_id: number;
  flux: number[];
  flux_unc?: number[] | null;
  let_spectrum?: number[] | null;
}

// Per-detector spectra are likewise never embedded in the job result (see the
// server's strip_detector_spectra / get_job_spectrum) — fetched one detector at a
// time, only when a client expands that detector's spectrum view.
export async function getJobSpectrum(id: string, detectorId: number): Promise<DetectorSpectrum> {
  return getJson<DetectorSpectrum>(`/api/jobs/${id}/spectrum?detector=${detectorId}`);
}

export interface RaytraceJobRequest {
  deck_text?: string;
  path?: string;
  shapes?: UserShape[];
  detectors?: PointDetector[];
  omit_deck_point_detectors?: boolean;
  particle: string;
  spectrum?: SpectrumPoint[];
  /** Extra species transported in the SAME run — heavy ions carry z/a. */
  extra_sources?: RaytraceExtraSource[];
  /** Dose-depth curve file name; may be "" when deterministic transport is on. */
  curve: string;
  detector: [number, number, number];
  detector_material?: string;
  n_azimuth?: number;
  n_polar?: number;
  depth_in_mm?: boolean;
  /** Deterministic per-ray spectrum transport (server default: true). */
  deterministic?: boolean;
  /** Heavy-ion tracking cut [MeV/nucleon] for `extra_sources` (server default
   *  10, CREME96's convention): ions slower than this are neither transported
   *  nor scored into the LET spectrum. */
  ion_min_energy_mev_per_nucleon?: number;
}

export interface CurveSource {
  particle: string;
  spectrum: SpectrumPoint[];
}

export interface HiDepthSweepRequest {
  environment: string;
  species?: string[];
  material?: string;
  density?: number;
  depths_g_cm2?: string;
  depths_mm?: string;
  min_energy_mev_per_nucleon?: number;
  detector_material?: string;
  folder?: string;
}

/**
 * Heavy-ion flux + silicon-LET spectra vs depth as a STANDALONE job, writing
 * `flux_vs_depth.csv` / `let_vs_depth.csv` / `summary_vs_depth.csv` into their
 * own directory.
 *
 * The workflow GUI does not use this: `startDoseDepthCurve`'s `hi_environment`
 * transports the ions on the same ladder, in the same run, into the same curve
 * file — which is what a curve-mode raytrace can then read. This stays for
 * scripted use of the endpoint, where the per-species flux CSVs are the point.
 */
export async function startHiDepthSweep(req: HiDepthSweepRequest): Promise<string> {
  return (await postRun<{ job_id: string }>("/api/jobs/hi_depth_sweep", req)).job_id;
}

/** One additional raytrace source species; ions set z/a and particle "ion". */
export interface RaytraceExtraSource {
  particle: string;
  z?: number;
  a?: number;
  spectrum: SpectrumPoint[];
}

/** One species of a heavy-ion environment file, as served by the backend. */
export interface HiSpecies {
  name: string;
  z: number;
  a: number;
  particle: string;
  /** Integral flux [#/cm²/day]. */
  integral: number;
  /** Energies are TOTAL MeV per particle, not per nucleon. */
  points: { energy_mev: number; value: number; let_si_kev_um?: number }[];
}

export interface HiEnvironment {
  file: string;
  /** Which reader ran: `oltaris_bon2020` | `creme96` (detected from content). */
  format?: string;
  /** The unit convention the file was read under, and any conversion applied.
   *  CREME96 fluxes are per m²·s·sr and carry a ~10² conversion to SRTC's
   *  per-cm²-per-day convention, so the assumption is stated rather than
   *  silently applied. */
  flux_note?: string;
  energy_unit: string;
  flux_unit: string;
  species: HiSpecies[];
}

/**
 * Heavy-ion environment files the server can parse (OLTARIS BON2020 or CREME96).
 *
 * `files` are the shipped set, `uploaded` are user-supplied ones (which shadow a
 * shipped file of the same name), and `default` is what to load on startup.
 */
export async function listHiEnvironments(): Promise<{
  dir: string;
  files: string[];
  uploaded: string[];
  default: string | null;
}> {
  return getJson<{ dir: string; files: string[]; uploaded: string[]; default: string | null }>(
    "/api/hi-environments",
    20000,
  );
}

/**
 * Upload a heavy-ion environment file (`.dat`/`.txt` BON2020, `.flx` CREME96),
 * returning the name to load it by.
 *
 * Unlike proton/electron spectra — two-column CSVs parsed in the browser — a
 * multi-species environment file's reader lives in srtc-rs, so the bytes must
 * reach the server before anything can be displayed.
 */
export async function uploadHiEnvironment(file: File): Promise<{ file: string; bytes: number }> {
  const res = await fetch(
    apiUrl(`/api/hi-environment/upload?name=${encodeURIComponent(file.name)}`),
    { method: "POST", body: file },
  );
  checkAuth(res);
  if (!res.ok) {
    throw new Error(await errorMessage(res));
  }
  return res.json();
}

/**
 * Parse one heavy-ion environment. `withLet` adds silicon LET per point, which
 * the server computes from the real stopping tables — never recompute it here.
 */
/**
 * The environment file's own bytes, as text.
 *
 * `getHiEnvironment` returns the parsed form for plotting; this is what a
 * mission profile embeds so the file can be recreated on a machine that has
 * never seen it.
 */
export async function getHiEnvironmentRaw(file: string): Promise<{ file: string; text: string }> {
  return getJson<{ file: string; text: string }>(
    `/api/hi-environment/raw?file=${encodeURIComponent(file)}`,
    30_000,
  );
}

export async function getHiEnvironment(file: string, withLet = true): Promise<HiEnvironment> {
  const q = `file=${encodeURIComponent(file)}&with_let=${withLet ? 1 : 0}`;
  // Bounded, like every other heavy fetch here. Without a timeout a server-side
  // stall (the parse subprocesses `srtc hi-environment`, which loads the physics
  // libraries when `with_let` is set) leaves the Environment tab's panel showing
  // "loading…" forever with no error and no way to retry — indistinguishable
  // from a hung program. 90s is well clear of a ~1s parse.
  return getJson<HiEnvironment>(`/api/hi-environment?${q}`, 90000);
}

export interface DoseDepthCurveRequest {
  /** One or more (particle, spectrum) sources; per-depth doses are summed. */
  sources: CurveSource[];
  depths_mm?: string;
  histories?: number;
  name?: string;
  /** Also generate spectrum-vs-depth tables (proton→proton+neutron, electron→electron+photon). */
  spectra?: boolean;
  /** g/cm² depths for the spectrum-vs-depth tables. */
  depths_g_cm2?: string;
  /** Shield material (compendium slug); default aluminum. */
  material?: string;
  /** Shield material density [g/cm³]. */
  density?: number;
  /** Detector material (compendium slug); default silicon. */
  detector_material?: string;
  /** 1D geometry; the server's own default is straight_ahead. */
  transport_geometry?: string;
  /** `environmentKey` of `sources` and the ions, kept beside the curve. */
  environment_key?: string;
  /** `environmentLabel` of the same. */
  made_from?: string;
  /** Output subfolder under the curves dir, for organizing a mission's curve set. */
  folder?: string;
  /** Whether the combined source is a rate (flux, dose labeled rad/day) or already
   *  time-integrated (fluence, dose labeled rad). Default true. */
  rate?: boolean;
  /** Also give the displacement damage at every depth in a part of the detector
   *  material: `niel_*` columns in the same curve file. */
  damage?: boolean;
  /** Thickness of that part [µm]. */
  damage_thickness_um?: number;
  /** The user's own damage (NIEL) functions, in place of the calculated ones. */
  niel_proton?: SpectrumPoint[];
  niel_electron?: SpectrumPoint[];
  /** Heavy-ion (GCR) environment file name (from `/api/hi-environments`). When
   *  set, the same depth ladder is transported for the ion species too, and the
   *  results land in the SAME curve file: a `heavy_ion` dose column inside the
   *  total, plus `# HI` and `# LET` sections read back by `getCurveHeavyIons`. */
  hi_environment?: string;
  /** Ion species to transport; omit for every species in the file. */
  hi_species?: string[];
  /** Heavy-ion tally cut [MeV/nucleon]; server default 10. */
  hi_min_energy_mev_per_nucleon?: number;
}

/** One (depth, species) row of a curve's `# HI` section. */
export interface CurveHiSpecies {
  depth_g_cm2: number;
  species: string;
  z: number;
  a: number;
  integral_flux_per_cm2_day: number;
  dose_rad_day: number;
  mean_let_kev_um: number;
}

/** One depth's silicon LET spectrum: [let_low, let_high, flux, integral_above]. */
export interface CurveLetSpectrum {
  depth_g_cm2: number;
  bins: [number, number, number, number][];
}

export interface CurveHeavyIons {
  name: string;
  /** The environment's unit convention as the reader reported it. */
  source: string;
  species: CurveHiSpecies[];
  let_spectra: CurveLetSpectrum[];
}

/** Heavy-ion products of a curve; `species`/`let_spectra` are empty when the
 *  curve was generated without a heavy-ion environment. */
export async function getCurveHeavyIons(curveName: string): Promise<CurveHeavyIons> {
  return getJson<CurveHeavyIons>(
    `/api/curves/heavy-ions?name=${encodeURIComponent(curveName)}`,
    20000,
  );
}

/** Interpolated per-particle spectrum at a raytrace detector. */
export interface RaytraceSpectrum {
  particle: string;
  bin_low_MeV: number[];
  bin_high_MeV: number[];
  fluence: number[];
}

export async function startDoseDepthCurve(
  req: DoseDepthCurveRequest,
): Promise<{ job_id: string; curve: string }> {
  return postRun<{ job_id: string; curve: string }>("/api/jobs/dose_depth_curve", req);
}

export async function startRaytrace(req: RaytraceJobRequest): Promise<string> {
  return (await postRun<{ job_id: string }>("/api/jobs/raytrace", req)).job_id;
}

export interface Track {
  particle_type: string;
  points: [number, number, number][];
  /// Adjoint tracks: true if the pseudo-particle reached the source region and
  /// contributed to detector dose (has an AdjointScore waypoint). `null` on
  /// forward runs, where the flag has no meaning — see the server's TrackDump.
  reached_source?: boolean | null;
  /// Which leg produced this track. A surface-coupled run returns both in one
  /// batch — `adjoint` is the reverse leg (boundary → environment), `forward`
  /// is the restart (boundary → scoring volume) — so they can be drawn apart.
  mode?: "adjoint" | "forward";
  /// Scene detector id an adjoint history was born at. Absent on tracks that
  /// belong to no detector: forward runs, and both legs of a surface-coupled
  /// run (one coupling surface, nothing to switch between).
  detector_id?: number | null;
}

export interface AdjointJobRequest {
  /** Transport neutrons (off by default). */
  neutrons?: boolean;
  deck_text?: string;
  path?: string;
  shapes?: UserShape[];
  detectors?: PointDetector[];
  omit_deck_point_detectors?: boolean;
  n_histories?: number;
  surface_detector_id: number;
  volume_detector_id: number;
  forward_per_adjoint?: number;
  /** Two-step surface coupling: the region to score in. Its own boundary is the
   *  coupling surface — adjoint particles leave that surface for the world
   *  sphere, are folded against the environment there, and the resulting flux is
   *  transported forward back through the same region. One selection, because
   *  the surface and the volume are two views of one part. Omitted falls back to
   *  the legacy point-sourced workflow. */
  scoring_region_id?: number;
  /** Environments the reverse leg folds against. Several share one run — the
   *  coupled group blocks are disjoint, so proton and electron environments
   *  merge into one source rather than needing a run each. Without any, stage 1
   *  has nothing to score and the run reports zero. */
  environments?: { particle: string; spectrum: SpectrumPoint[] }[];
  source_region?: number;
  record_tracks?: boolean;
  tracks_per_type?: number;
}

export async function startAdjoint(req: AdjointJobRequest): Promise<string> {
  return (await postRun<{ job_id: string }>("/api/jobs/adjoint", req)).job_id;
}

export interface AdjointPointJobRequest {
  /** Transport neutrons (off by default). */
  neutrons?: boolean;
  deck_text?: string;
  path?: string;
  shapes?: UserShape[];
  detectors?: PointDetector[];
  omit_deck_point_detectors?: boolean;
  particle: string;
  spectrum?: SpectrumPoint[];
  /// Omitted → the server resolves/creates the space region automatically.
  source_region?: number;
  response_material?: string;
  /// Omitted (what this client sends) → the shared detector: the same 0.01 cm
  /// slab of the response material the raytrace and 1D dose-depth decks score,
  /// so an adjoint dose and a raytrace dose can be compared. Send a value only
  /// to model a specific part's own sensitive volume.
  detector_areal_g_cm2?: number;
  // Shield geometry is measured from the deck server-side; no longer sent by the client.
  n_histories?: number;
  point_detector_id?: number; // batch: birth at this detector
  full_species?: boolean; // batch: per-species dose (coupled)
  /** Displacement-damage (NIEL) curves [MeV·cm²/g]. Sent ⇒ `srtc` folds the
   *  adjoint histories with them (the cell is the response material at the
   *  detector thickness) and the result carries `displacement_damage`. */
  niel_proton?: SpectrumPoint[];
  niel_electron?: SpectrumPoint[];
  record_tracks?: boolean;
  tracks_per_type?: number;
}

export async function startAdjointPoint(req: AdjointPointJobRequest): Promise<string> {
  return (await postRun<{ job_id: string }>("/api/jobs/adjoint_point", req)).job_id;
}

/** Every (detector, environment) pair of a point-adjoint run, in one engine
 *  process: the CAD model and the physics library are read once for all of them.
 *  The rest of the request is what the pairs share. */
export interface AdjointSetRequest
  extends Omit<
    AdjointPointJobRequest,
    "particle" | "spectrum" | "point_detector_id" | "response_material"
  > {
  environments: { particle: string; spectrum: SpectrumPoint[] }[];
  score: { point_detector_id: number; response_material?: string }[];
}

/** One job id per pair: every environment of the first detector, then the next. */
export async function startAdjointSet(req: AdjointSetRequest): Promise<string[]> {
  return (await postRun<{ job_ids: string[] }>("/api/jobs/adjoint_set", req)).job_ids;
}

export interface HealthInfo {
  status?: string;
  /// Build provenance of the running backend (crates/viewer-server/build.rs).
  /// `git_commit` is the redeploy signal: when it differs from the value seen on
  /// page load, this tab is holding assets from an older build.
  version?: string;
  git_commit?: string;
  built_at?: string;
  /// Physics-library provenance. "stale" means the mounted cross-section libraries
  /// were built by different code than this server expects, and every physics job
  /// will be refused with 409 until they are rebuilt.
  data_status?: "current" | "stale" | "unstamped" | "unknown";
  data_version?: string | null;
  data_version_expected?: string | null;
  /** Per-layer provenance; the two halves go stale independently. */
  data_layers?: DataLayerStatus[];
  /** Whether the library can transport neutrons; the default download cannot. */
  neutron_data?: boolean;
}

export async function getHealth(): Promise<HealthInfo> {
  return getJson<HealthInfo>("/api/health");
}

// ── STEP import ──────────────────────────────────────────────────────────────

export interface StepPartSummary {
  id: string;
  name: string;
  outcome: "clean" | "healed" | "degraded" | "fallback" | "failed";
  triangles: number;
  watertight: boolean;
  volume_cm3: number;
  warnings: string[];
}

export interface StepImportSummary {
  geo_dir: string;
  source_file: string;
  created_unix: number;
  totals: {
    parts: number;
    clean: number;
    healed: number;
    degraded: number;
    fallback?: number;
    failed: number;
  };
  parts: StepPartSummary[];
  instances: number;
  /// Occurrence list for whole-assembly placement.
  instance_list?: {
    path: string;
    prototype: string;
    /** Per-level assembly placements, root first (schema v3 artifacts). Empty or
     *  absent for older imports, which only carry the composed transform. */
    chain?: { name: string; transform_cm: number[] }[];
  }[];
}

export async function uploadStep(file: File): Promise<{ path: string; bytes: number }> {
  const res = await fetch(apiUrl(`/api/step/upload?name=${encodeURIComponent(file.name)}`), {
    method: "POST",
    body: file,
  });
  checkAuth(res);
  if (!res.ok) {
    throw new Error(await errorMessage(res));
  }
  return res.json();
}

export interface StepImportRequest {
  path: string;
  lin_defl_mm?: number;
  ang_defl_deg?: number;
  max_hole_perimeter_mm?: number;
  degraded?: "keep" | "bbox" | "skip";
  flat?: boolean;
}

export async function startStepImport(
  req: StepImportRequest,
): Promise<{ job_id: string; geo_dir: string }> {
  return postJson("/api/jobs/step_import", req);
}

export async function listStepImports(): Promise<StepImportSummary[]> {
  const res = await getJson<{ imports: StepImportSummary[] }>("/api/step/imports");
  return res.imports;
}

export interface ForwardTracksJobRequest {
  /** `false`: leave out the neutrons the run makes, to match an adjoint run
   *  without them. Omitted: transported. */
  neutrons?: boolean;
  deck_text?: string;
  path?: string;
  shapes?: UserShape[];
  detectors?: PointDetector[];
  omit_deck_point_detectors?: boolean;
  particle: string;
  spectrum?: SpectrumPoint[];
  region_id?: number;
  n_histories?: number;
  tracks_per_type?: number;
  /** Internal-charging analysis: lower energy cut [MeV] on the electron integral.
   *  Set ⇒ the run emits a per-detector `charging` block in its tally. */
  charging_emin_mev?: number;
  /** Window the arriving fluence is averaged over [days]. 1 for a per-day flux
   *  source; the mission duration for a time-integrated fluence one. */
  charging_averaging_days?: number;
}

/** Incident electron current density at one detector, from `srtc`'s charging fold.
 *  Computed in Rust (src/charging.rs) and carried through verbatim — the browser
 *  never redoes the unit conversion. */
export interface ChargingResult {
  current_pa_cm2: number;
  /** Integrated electron fluence [#/cm²] over the averaging window. */
  electron_fluence_per_cm2: number;
  /** Window the current is averaged across [days]. 1 for a per-day flux source. */
  averaging_days: number;
  emin_mev: number;
  groups_used: number;
  note: string;
}

export async function startForwardTracks(req: ForwardTracksJobRequest): Promise<string> {
  return (await postRun<{ job_id: string }>("/api/jobs/forward_tracks", req)).job_id;
}

// Poll a job to completion and return its result (or throw on failure). `onSnap` is
// called with every snapshot so callers can drive a live progress bar.
export async function awaitJob(
  id: string,
  intervalMs = 1000,
  onSnap?: (snap: JobSnapshot) => void,
): Promise<any> {
  for (;;) {
    const snap = await getJob(id);
    onSnap?.(snap);
    if (snap.status === "done") return snap.result;
    if (snap.status === "failed") throw new Error(snap.error || "job failed");
    await new Promise((r) => setTimeout(r, intervalMs));
  }
}

// ── Standardized detector-output export (Raytrace / Adjoint MC "save outputs") ─────

/** One detector's total dose for `/api/export/detector-outputs`'s DetectorDose.txt row. */
export interface DetectorDoseRow {
  detector: string;
  particle?: string;
  dose: number;
  unit?: string;
  mean_depth_g_cm2?: number;
  n_rays?: number;
}

/** One (detector, particle, energy bin) row for DetectorSpectrum.txt. */
export interface DetectorSpectrumRow {
  detector: string;
  particle: string;
  bin_low_MeV: number;
  bin_high_MeV: number;
  fluence: number;
  /// `fluence` is a surface detector's count of particles crossing (not per cm²).
  crossings?: boolean;
}

export interface ExportDetectorOutputsResult {
  dir: string;
  files: string[];
}

export async function exportDetectorOutputs(
  folder: string,
  dose: DetectorDoseRow[],
  spectrum: DetectorSpectrumRow[],
  notes: string[] = [],
): Promise<ExportDetectorOutputsResult> {
  return postJson<ExportDetectorOutputsResult>("/api/export/detector-outputs", {
    folder,
    dose,
    spectrum,
    notes,
  });
}

// Latest `[adjoint] group <k>/<ng> particle=<sp> (<pct>%)` line from a streamed job log.
export function parseAdjointGroup(
  log: string,
): { k: number; ng: number; particle: string; pct: number } | null {
  const re = /\[adjoint\] group (\d+)\/(\d+) particle=(\w+) \((\d+)%\)/g;
  let m: RegExpExecArray | null;
  let last: { k: number; ng: number; particle: string; pct: number } | null = null;
  while ((m = re.exec(log)) !== null)
    last = { k: +m[1], ng: +m[2], particle: m[3], pct: +m[4] };
  return last;
}

// ---------------------------------------------------------------- run history
// Every run the viewer has ever produced, read off disk by the backend. This is
// deliberately NOT the job registry: that is capped (default 50) and cleared on
// restart, while the run folders survive — so most of the history it lists has no
// in-memory counterpart. See crates/viewer-server/src/results.rs.

export type RunKind =
  | "raytrace"
  | "adjoint_mc"
  | "forward_3d"
  | "geant4_adjoint"
  | "dose_depth"
  | "other"
  | "empty";

export interface RunSummary {
  id: string;
  kind: RunKind;
  created_unix: number;
  bytes: number;
  file_count: number;
}

export interface RunFileRef {
  name: string;
  rel_path: string;
  bytes: number;
  /** Short label for what the file is ("geometry", "dose", "spectra", …). */
  role: string;
}

/** An input the run used that lives outside its folder (a curve, the physics library). */
export interface RunExternalRef {
  label: string;
  path: string;
}

export interface RunDetail extends RunSummary {
  inputs: RunFileRef[];
  outputs: RunFileRef[];
  external: RunExternalRef[];
  /** What the run was a run of (`run_basis.json`), when it recorded one. Runs
   *  from before the viewer wrote it have none. Shape: `RunRecord`. */
  basis?: unknown;
}

/** Store what a just-started job is a run of in its folder. */
export async function postJobBasis(jobId: string, basis: unknown): Promise<void> {
  await postJson(`/api/jobs/${encodeURIComponent(jobId)}/basis`, basis);
}

/** A past run's result in the shape its live job returned; `result` is null
 *  when the kind has nothing to rebuild or the run wrote no output. */
export async function getResultParsed(id: string): Promise<{ kind: RunKind; result: any }> {
  return getJson(`/api/results/${encodeURIComponent(id)}/result`);
}

/** One detector's spectrum out of a past run's tally. */
export async function getResultSpectrum(id: string, detectorId: number): Promise<DetectorSpectrum> {
  return getJson(`/api/results/${encodeURIComponent(id)}/spectrum?detector=${detectorId}`);
}

export async function listResults(): Promise<{ runs: RunSummary[]; total_bytes: number }> {
  return getJson<{ runs: RunSummary[]; total_bytes: number }>("/api/results");
}

/** One run's inputs/outputs — fetched only when a row is expanded, like job spectra. */
export async function getResultDetail(id: string): Promise<RunDetail> {
  return getJson<RunDetail>(`/api/results/${encodeURIComponent(id)}`);
}

export function resultFileUrl(id: string, relPath: string, maxBytes?: number): string {
  const cap = maxBytes === undefined ? "" : `&max_bytes=${maxBytes}`;
  return apiUrl(
    `/api/results/${encodeURIComponent(id)}/file?path=${encodeURIComponent(relPath)}${cap}`,
  );
}

/** Body of one run file. `truncated` is set when the server hit `maxBytes`. */
export async function fetchResultFile(
  id: string,
  relPath: string,
  maxBytes?: number,
): Promise<{ text: string; truncated: boolean; totalBytes: number }> {
  const res = await fetch(resultFileUrl(id, relPath, maxBytes));
  checkAuth(res);
  if (!res.ok) {
    throw new Error(await errorMessage(res));
  }
  return {
    text: await res.text(),
    truncated: res.headers.get("x-srtc-truncated") === "true",
    totalBytes: Number(res.headers.get("x-srtc-total-bytes") ?? 0),
  };
}

export async function deleteResult(id: string): Promise<{ removed_bytes: number }> {
  const res = await fetch(apiUrl(`/api/results/${encodeURIComponent(id)}`), { method: "DELETE" });
  checkAuth(res);
  if (!res.ok) throw new Error(await errorMessage(res));
  return res.json();
}

export interface PruneRequest {
  older_than_days?: number;
  keep_latest_per_kind?: number;
  ids?: string[];
  /** Always call with true first — the UI shows exactly what would go before deleting. */
  dry_run?: boolean;
}

export interface PruneResponse {
  dry_run: boolean;
  removed: RunSummary[];
  bytes: number;
  errors: string[];
}

export async function pruneResults(req: PruneRequest): Promise<PruneResponse> {
  return postJson<PruneResponse>("/api/results/prune", req);
}

// ── Forward 3D ───────────────────────────────────────────────────────────────
// Beam/region source -> volumetric F4 flux + F6 dose in cells bound to shapes,
// plus an optional Cartesian mesh tally written as VTK for ParaView. Flux and
// dose come back PER SOURCE PARTICLE (1/cm^2/source, MeV/g/source).

export type Forward3dSourceKind = "point" | "pencil" | "surface" | "region";
export type Forward3dSpecies =
  | "proton"
  | "electron"
  | "photon"
  | "neutron"
  /// Zero-cross-section test particle: streams in a straight line, no reactions,
  /// no stopping, no dose. Scores track length only, so a cell flux is exactly
  /// (chord length x weight) / volume and can be checked by hand.
  | "rustino";

export interface Forward3dMesh {
  name: string;
  origin: [number, number, number];
  size: [number, number, number];
  bins: [number, number, number];
  /** Subset of ["flux", "dose"]. */
  score: string[];
  /** Species filter; empty means all. */
  particles: string[];
}

export interface Forward3dJobRequest {
  deck_text?: string;
  path?: string;
  shapes: UserShape[];
  detectors: PointDetector[];
  omit_deck_point_detectors?: boolean;

  source_kind: Forward3dSourceKind;
  particle: Forward3dSpecies;
  energy_mev?: number;
  position?: [number, number, number];
  direction?: [number, number, number];
  surface_id?: number;
  radius_cm?: number;
  hemisphere?: "cosine" | "isotropic";
  spectrum?: { energy_mev: number; value: number }[];
  region_id?: number;

  spatial_sigma_cm?: number;
  energy_sigma_mev?: number;
  angular_sigma_deg?: number;

  n_histories: number;
  seed?: number;
  /** Scoring cells, each bound to a region in the model. At least one required. */
  volume_detectors: { region_id: number; name?: string }[];
  mesh?: Forward3dMesh;
  /** Debug: record a subset of particle paths for the 3D overlay. */
  record_tracks?: boolean;
  /** Primary histories to trace in full (primary + its whole secondary cascade). */
  trace_histories?: number;
}

export function startForward3d(req: Forward3dJobRequest): Promise<{ job_id: string }> {
  return postRun("/api/jobs/forward_3d", req);
}

// ── Physics-library provenance ──────────────────────────────────────────────

/**
 * One independently-built half of a physics library.
 *
 * They go stale separately and block different run types, so a single
 * directory-level "stale" is not enough to act on: `pointwise` (`hadronic.h5`,
 * `em_*.h5`) is what a 1D forward run reads and is rebuilt by `srtc data
 * process-run`; `multigroup` (`multigroup_coupled.h5`) feeds 3D forward/adjoint
 * and comes from `srtc data build-multigroup`.
 */
export interface DataLayerStatus {
  layer: "pointwise" | "multigroup";
  status: "current" | "stale" | "unstamped" | "absent" | "unknown";
  found_version?: string | null;
  /**
   * The second, independent reading of the same layer.
   *
   * `status` says which cross-section code BUILT this layer; `content` says
   * whether these are still the bytes it built. They are orthogonal, and the
   * combination that matters is `status: "current"` with `content: "mismatch"`
   * — a library stamped by the right code and then changed underneath it, which
   * a partial or interrupted rebuild leaves behind. Absent on servers older
   * than per-layer digests.
   */
  content?: "match" | "mismatch" | "not_recorded" | "absent";
  /** Digest of the layer's own files as they sit on disk. */
  digest?: string | null;
  read_by: string;
  rebuild_command: string;
}

export interface DataStatus {
  data_dir: string;
  expected_version?: string | null;
  status: "current" | "stale" | "unstamped" | "unknown";
  layers: DataLayerStatus[];
  /**
   * Whether THIS server can rebuild the libraries itself.
   *
   * False on a deployed runtime image: it carries the pre-built HDF5 but not the
   * source checkout the synthesis reads, so every rebuild there fails on a
   * missing compendium no matter how it is invoked. The UI uses this to choose
   * between offering a button and printing the host procedure.
   */
  can_rebuild: boolean;
  /** Why `can_rebuild` is false: no source checkout, or no raw ENDF store. */
  cannot_rebuild_reason?: string | null;
  /** Whether this server can write the library in place (a deployment's data
   * volume is mounted read-only). */
  data_dir_writable?: boolean;
  source_repo?: string;
  note?: string;
}

export async function getDataStatus(): Promise<DataStatus> {
  return getJson<DataStatus>("/api/data/status", 40_000);
}

/** Start an in-place rebuild of the stale layers. Returns the job to poll. */
export async function startDataRebuild(): Promise<{ job_id: string }> {
  return postJson<{ job_id: string }>("/api/data/rebuild", {});
}

// --- saved mission profiles --------------------------------------------------
//
// Named records the user owns, stored server-side by `user_api.rs` against
// Postgres when accounts are on and a JSON file under the user's home when they
// are off. The payload is opaque `jsonb` there — its schema lives entirely in
// `web/src/mission/missionTypes.ts` and is versioned inside the payload.

/** Listing row. The payload is deliberately excluded server-side, so a list of
 *  fifty missions does not ship fifty embedded environments. */
export interface MissionProfileSummary {
  id: string;
  name: string;
  description?: string | null;
  created_at: string;
  updated_at: string;
}

export interface MissionProfileRecord extends MissionProfileSummary {
  /** Untrusted until run through `parseMission`. */
  data: unknown;
}

export async function listMissionProfiles(): Promise<MissionProfileSummary[]> {
  return (await getJson<{ profiles: MissionProfileSummary[] }>("/api/mission-profiles")).profiles;
}

export async function getMissionProfile(id: string): Promise<MissionProfileRecord> {
  return getJson<MissionProfileRecord>(`/api/mission-profiles/${encodeURIComponent(id)}`);
}

/** Save under `name`. The server upserts on (user, name), so an existing name
 *  is overwritten rather than rejected — confirm before calling. */
export async function saveMissionProfile(
  name: string,
  description: string | undefined,
  data: unknown,
): Promise<MissionProfileRecord> {
  return postJson<MissionProfileRecord>("/api/mission-profiles", { name, description, data });
}

/** Rename; 409 when the new name is already taken by another profile. */
export async function renameMissionProfile(id: string, name: string): Promise<void> {
  await postJson(`/api/mission-profiles/${encodeURIComponent(id)}/rename`, { name });
}

export async function deleteMissionProfile(id: string): Promise<void> {
  const res = await fetch(apiUrl(`/api/mission-profiles/${encodeURIComponent(id)}`), {
    method: "DELETE",
  });
  checkAuth(res);
  if (!res.ok) throw new Error(await errorMessage(res));
}

// --- script console ---------------------------------------------------------

/** Whether this browser may run Python scripts on the server, and with what. */
export interface ScriptStatus {
  available: boolean;
  /** Why not, when `available` is false. */
  reason?: string;
  python?: string;
  python_version?: string;
  package_version?: string | null;
  /** Set when Python runs but cannot import the srtc package. */
  package_problem?: string | null;
  time_limit_s?: number | null;
}

export async function getScriptStatus(): Promise<ScriptStatus> {
  return getJson<ScriptStatus>("/api/script/status");
}

/** The srtc package as the script editor's completions need it. */
export async function getScriptApi(): Promise<import("./scriptComplete").PackageApi> {
  return getJson("/api/script/api", 30000);
}

/** Run a script. `dir` is its folder, relative to the user's files. */
export async function startScript(
  code: string,
  deckText?: string,
): Promise<{ job_id: string; dir: string }> {
  return postJson("/api/jobs/script", { code, deck_text: deckText });
}

export async function cancelJob(id: string): Promise<void> {
  await postJson(`/api/jobs/${id}/cancel`, {});
}

/** A job with more of its log than `getJob` asks for. */
export async function getJobWithLog(id: string, logTail: number): Promise<JobSnapshot> {
  return getJson<JobSnapshot>(`/api/jobs/${id}?log_tail=${logTail}`);
}

export interface FileEntry {
  name: string;
  /** Relative to the user's files; pass back to `fileDownloadUrl`. */
  path: string;
  kind: "dir" | "file";
  bytes: number;
  modified_unix: number;
}

export async function listFiles(path: string): Promise<FileEntry[]> {
  const r = await getJson<{ entries: FileEntry[] }>(`/api/files?path=${encodeURIComponent(path)}`);
  return r.entries;
}

export function fileDownloadUrl(path: string): string {
  return apiUrl(`/api/files/download?path=${encodeURIComponent(path)}`);
}
