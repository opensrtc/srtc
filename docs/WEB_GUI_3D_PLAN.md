# Web GUI + Live 3D Geometry Viewer — Design Notes

**Status:** Phase 1 (foundation) implemented — see "Phase 1: implemented" below.
Original parked design notes retained afterwards for the roadmap. Captured
2026-06-29; Phase 1 landed 2026-07-03.

## Phase 1: implemented

An interactive browser viewer that loads an SRTC/MCNP CSG deck and renders it in 3D.

- **Backend** (`crates/viewer-server/`, binary `srtc-viewer`): axum server that parses
  a deck with the existing `geometry` crate and returns a **`SceneModel`** — per-cell
  geometry rendered to *transport truth* (exact primitives for `RPP`/`RCC`/`SPH`/`SO`,
  voxel boundary-face meshes over `region.contains()` for shells/complex CSG) plus
  `material`/`density` (density scanned from the cell cards) and detector placements.
  Endpoints: `GET /api/health`, `POST /api/geometry/load {deck_text|path}`; serves the
  built frontend via `--web-dir`.
- **Frontend** (`web/`, React + react-three-fiber + Vite): orbit/rotate by dragging,
  click a cell → bottom-right panel with cell/material/density, detector point markers,
  and XY/XZ/YZ/reset view buttons + an axis gizmo.

### Running it

```bash
# 1. Backend (default port 8080). Build once with the 3D feature available.
cargo run -p viewer-server --bin srtc-viewer -- --port 8080

# 2a. Dev frontend (hot reload, proxies /api → :8080)
cd web && npm install && npm run dev      # http://localhost:5173

# 2b. Or build the frontend and let the backend serve it
cd web && npm install && npm run build
cargo run -p viewer-server --bin srtc-viewer -- --web-dir web/dist   # http://localhost:8080
```

Load `examples/mc3d_adjoint/mc3d_demo.mcnp` (the default) to see a solid-sphere core,
meshed shells, and a volume detector.

Both servers bind all interfaces by default for **LAN access**: the backend prints its
LAN URL on startup (e.g. `http://10.0.0.84:8080`) and the Vite dev server (`host: true`)
is reachable at `http://<server-ip>:5173`. Restrict the backend with `--host 127.0.0.1`.

### Phase 2: primitive builder (implemented)

The **Add geometry** panel builds primitives in the GUI and layers them on the loaded
deck (or on an empty scene):

- **Rectangular prism** (`RPP`), **disc/cylinder** (`RCC`), **sphere** (`SPH`), each with
  a **wall thickness** field — a non-zero wall makes the shape hollow via a boolean
  subtract of an inner macrobody (`inside(outer) AND outside(inner)`), rendered as a
  correct shell.
- Assign a **material id + density** (with common presets). Added shapes list under the
  panel with remove buttons; selecting one shows its material/density like any cell.
- Backend: `POST /api/geometry/load` now also accepts a `shapes: [...]` array (and an
  optional base), appending each as real `geometry` surfaces + regions so it renders and
  (later) saves identically to deck cells. See `crates/viewer-server/src/shapes.rs`.

### Phase 3: save an augmented deck (implemented)

The **Save deck** panel writes the base deck plus the GUI-added geometry:

- The base deck text is preserved **verbatim**; new `RPP`/`RCC`/`SPH` surface cards and
  cell cards for the user shapes are appended (hollow shapes as `-outer inner`). New
  surface/cell numbers are chosen above the existing maxima. Re-loading the emitted deck
  reproduces the same geometry (shapes become real cells). Only geometry is emitted;
  source/physics/scoring stay in the original deck/config.
- **Save to server** writes to a server-side path (`out_path`); **Download** returns the
  deck text for the browser to save. Backend: `POST /api/geometry/save` →
  `{ deck_text, bytes, written_path }`. See `crates/viewer-server/src/deck.rs`.

### Phase 4: ray display (implemented)

The **Rays (dose entry)** panel casts rays over a 4π Fibonacci sphere from an origin
(a selected point detector, else the scene centre) and shows where radiation reaches
the detector through the **least material** — i.e. where most dose comes from:

- Each ray reports its total traversed areal density [g/cm²] via the CSG raytracer
  (`Geometry::slant_depths_from_point`). A **max-thickness slider** filters rays;
  it defaults to the **10th percentile** (the least-material 10%). Rays are colored
  green (thin) → red (thick). GUI shapes take precedence in the ray geometry so added
  shielding is reflected. Backend: `POST /api/geometry/rays` →
  `{ origin, rays[{dir,total_g_cm2,length_cm}], min/max/p10 }`. See
  `crates/viewer-server/src/rays.rs`.

### Phase 5: tabbed workflow + run orchestration (implemented)

The viewer is now a front-end for the whole workflow via a **tabbed side menu**
(Geometry / Environment / Raytrace / Adjoint), and can **kick off calculations** —
the written deck/config is always the source of truth.

- **Execution model:** the backend **subprocesses the `srtc` binary** (kept dependent
  only on `geometry`); each run assembles its inputs into a work dir (`SRTC_WORK_DIR`)
  and runs `srtc raytrace` / `srtc mc3d`, streaming stdout/stderr. An in-memory
  **job registry** (`jobs.rs`) backs `POST /api/jobs/{raytrace,adjoint}`,
  `GET /api/jobs/:id` (status + progress log + result), `GET /api/jobs`.
- **Deck as source of truth:** `runspec.rs` writes `geometry.mcnp` (via
  `deck::emit_deck`) + a raytrace `.deck` or an mc3d adjoint `config.toml`; re-loadable.
- **Materials:** `GET /api/materials` serves the real SRTC registry
  (`data/compendium/materials.csv`) so geometry uses run-compatible ids/densities.
- **Tabs:** Environment (proton/electron spectra + uPlot log–log plot), Raytrace
  (pick detector + dose-depth curve → dose), Adjoint (config → per-detector dose ±
  unc from `tally.json`, live progress). Geometry keeps the editing panels; the
  phase-4 ray visualization lives in the Raytrace tab.
- **Config via env** (12-factor): `SRTC_WORK_DIR`, `SRTC_BIN`, `SRTC_DATA_DIR`,
  `SRTC_CURVES_DIR`, `SRTC_MATERIALS_CSV`, `SRTC_WEB_DIR`; frontend `VITE_API_BASE`.
- **Containers:** `Dockerfile` (backend: viewer-server + `srtc`; small ~170 MB image),
  `web/Dockerfile` + `web/nginx.conf` (frontend, proxies `/api`), `docker-compose.yml`
  with health checks + `restart: unless-stopped`.

### Phase 6: geometry tree, default spectra, shared-data volume (implemented)

- **Geometry hierarchy tree** (`web/src/tree.ts`, `GeometryTree.tsx`): shapes nest into
  groups (CAD sub-assemblies); a group's offset applies to all descendants. **Drag-and-
  drop** reparents a node into a group (the dragged id is a ref so `drop` reads it
  synchronously); a dropped shape keeps its local coords, now **relative to the parent
  group**, and each shape's position is editable in the tree. The tree flattens to
  absolute `UserShape[]` for the backend.
- **Per-geometry view modes + click popup**: clicking a cell opens a context popup
  (`ShapePopup.tsx`) with **solid / wireframe / hidden** visibility per region and, for
  GUI shapes, **material reassignment** (updates the tree; base cells are read-only).
- **Ray damage heatmap**: rays colored by traversed thickness (red = thin/most dose →
  blue = thick) with a legend (`colormap.ts`).
- **Particle tracks**: adjoint tracks drawn as polylines colored by species
  (`TracksView.tsx`) with a per-species toggle legend. The mc3d adjoint labels each
  recorded track by the coupled block its pseudo-particle is *born* into (electron /
  photon / proton) via `Particle::track_species` — a display-only field that leaves
  transport and dose bit-identical (see `src/mc3d/workflow.rs::adjoint_ptype`). A
  `POST /api/jobs/forward_tracks` endpoint (pure_forward mc3d) also exists for true
  forward trajectories, if needed.
- **Results popup** (`ResultsPopup.tsx`): per-detector dose + the transported flux
  spectrum (detector flux per energy group) shown when a run completes.
- **Naming & detectors**: name/rename shapes and groups (double-click); detectors show
  in the tree with a ★ and take a dose-response material.
- **Default source spectra**: `GET /api/default-spectra` parses the AP9 proton CSV +
  AE9 electron IRENE export (`spectra.rs`); the Environment tab loads/plots them on start.
- **Shared physics-data volume (scalable):** the large HDF5 libraries live in a named
  volume `srtc-data` (populated once via `docker compose --profile init up data-init`),
  mounted **read-only** by the backend. This maps directly to a **ReadOnlyMany
  PersistentVolume (e.g. AWS EFS)** shared by all backend pods in Kubernetes. The
  backend image is data-free (~170 MB); the 32 GB raw data and `data/processed` are
  `.dockerignore`d.

### Scaling notes (AWS / Kubernetes)
- **Data**: back `srtc-data` with EFS (ReadOnlyMany); mount at `/data`, `SRTC_DATA_DIR=/data/<lib>`.
- **Frontend/backend split**: nginx frontend Deployment + backend Deployment (HPA);
  frontend targets the backend Service (`VITE_API_BASE` or same-origin ingress).
- **Compute**: today the backend subprocesses `srtc` in-pod. To scale runs, promote that
  to a **Job/worker Deployment** (the process boundary already exists) fed by a queue.
- **Caveat**: the job registry is **in-memory per replica** — multi-replica needs sticky
  routing or a shared job store (Redis/DB); `/work` is pod-local ephemeral (emptyDir).

### Follow-up ideas (not yet built)
Job queue / dedicated worker container + shared job store; richer material metadata;
wiring the Environment spectra into the adjoint forward source; run history persistence.

---

## Original design notes (parked roadmap)

**Status:** Parked / not started. Captured 2026-06-29. This is a forward-looking
design record, not a committed implementation. Revisit when prioritized.

## Goal

Make SRTC's user-facing input friendlier by building a web app: a Rust backend
hosted on a server, with a usable React GUI frontend. Two headline features:

1. **NOVICE-style geometry input** — SRTC aims to mimic NOVICE, so the geometry
   authoring UX should offer NOVICE-like body/zone (combinatorial geometry) options.
2. **Live geometry viewer** — when the user edits the CSG geometry, the rendered
   geometry updates automatically so they can see the result.

## Important correction / caveat (read first)

The existing geometry **raytracer is for dose-depth calculations, not viewing.**

- `crates/geometry/src/raytrace.rs` (`trace_ray`, `slant_depths_from_point`,
  `fibonacci_sphere/hemisphere`, `total_areal_density_*`) integrates areal density
  along rays for **dose-vs-depth** physics. It is **not** a general-purpose renderer
  and should not be repurposed wholesale as the viewer backend.
- What *is* reusable at a lower level: the ray–surface intersection math and
  sense/region classification in `crates/geometry/src/surface.rs` and
  `region.rs` (point-in-region via half-space senses). A viewer's own rendering
  path could build on those primitives, but that is a separate code path from the
  dose-depth raytracer and must be designed as such.

## Current state of the codebase (what we can build on)

- **Geometry model is already `serde::Serialize`/`Deserialize`** — `Surface`,
  `Region`, `RegionNode`, `Detector`, `Geometry` (`crates/geometry/src/`). The
  backend can hand parsed CSG to a frontend as JSON with no new conversion layer.
- **Deck parser exists**: `crates/geometry/src/parser.rs` parses an MCNP6-subset
  deck. Supported surfaces today: `PX PY PZ P SO S CX CY CZ KX KY KZ GQ TX TY TZ`
  plus macrobodies `RPP RCC SPH`. Cells carry CSG region expressions with
  intersection (juxtaposition), union (`:`), complement (`#`), and grouping `()`.
  Detectors via `FC<id> TYPE POINT|SURFACE|VOLUME`. Parser never panics; returns
  `ParseError`.
- **Run config schema**: `src/io/mod.rs` (`SimulationConfig`, `GeometryConfig`,
  `McnpGeometryConfig`, `SourceConfig`, `PhysicsConfig`, `ScoringConfig`) — these
  are `Deserialize` (TOML/deck). The frontend ultimately needs to produce one of
  these. NOTE: today they are deserialize-only; serializing back out (for the GUI
  to round-trip) would need `Serialize` added.
- **CLI**: `src/main.rs` (clap) exposes `run`, `raytrace`, `data ...`, and many
  `compare-*` harnesses. `geometry_3d` feature gates 3D/CSG. No web server, no
  HTTP framework today — only `serde_json` is present as a dep.
- **Input formats**: `srtc run` accepts TOML or NOVICE-style `.deck`; paths in
  `spectrum_csv`/`data_dir` resolve relative to the config file.

## Open design decisions (resolve before implementing)

These are the forks that change the architecture; record the choice when revisited.

### 1. Viewer rendering approach

- **(A) Server-side cross-section/projection images.** Backend renders 2D slices by
  casting rays against the CSG primitives (a *new* viewer path built on
  `surface.rs` intersection math — NOT the dose-depth raytracer) and returns an
  image / region-id raster. Pros: exactly matches transport CSG, modest effort,
  no JS CSG. Cons: image-based (pan/zoom/slice planes), not free-orbit 3D. Maps
  well to NOVICE's slice/projection heritage.
- **(B) Client-side interactive 3D (Three.js / react-three-fiber).** Backend sends
  CSG as JSON; frontend tessellates primitives to meshes and does boolean CSG in
  JS. Pros: free orbit/rotate. Cons: meshing boolean half-space CSG is substantial
  work and can diverge from the true transport geometry.
- **(C) Hybrid.** Ship (A) first for correctness; add (B) orbit view later over the
  same shared JSON CSG model. Best end state, most total work.
- _Leaning: (A) first, optionally (C). Avoid making the picture "lie" relative to
  transport truth._

### 2. Geometry authoring model

- **(A) Form/body builder + synced read-only deck view.** Add bodies (RPP/RCC/SPH/
  quadrics) and zones via forms/dropdowns; closest to NOVICE body/zone workflow.
- **(B) Deck text editor + live preview.** Monaco-style editor over the existing
  parser with inline `ParseError` surfacing; fastest to build, assumes deck literacy.
- **(C) Both, switchable tabs over one geometry model.** Most flexible, more sync work.
- _Leaning: start with (B) on the existing parser, grow toward (A)/(C) for NOVICE feel._

### 3. First-milestone scope

- **(A) Geometry slice only** — backend + React + geometry editing + live viewer,
  to prove the full stack end-to-end before wiring source/physics/run/results.
- **(B) Full simulation app** — geometry + source spectra + physics/materials + run
  submission/progress + results/dose plots, all designed up front.
- _Leaning: (A) first._

### 4. Other questions to settle

- Single local user vs. multi-user/hosted (sessions, auth, per-job isolation)?
- Live update on every keystroke (debounced) vs. explicit "Render" button?
- NOVICE geometry parity: which primitives beyond the current set are required?
  Candidates: `BOX`, `WED`, `ARB`, `ELL`, `REC`/elliptic cylinder, transformations
  (`TRn`), lattices/universes/repeats. Confirm against the NOVICE feature list and
  extend `Surface`/parser accordingly.

## Candidate architecture sketch (for when we build it)

- **Backend (Rust):** add an HTTP server (axum + tokio) as a new binary or a
  `server` feature/subcommand. Endpoints (illustrative):
  - `POST /api/geometry/parse` — deck text → parsed `Geometry` JSON + errors.
  - `POST /api/geometry/render` — geometry + view params (plane, axis, bounds,
    resolution) → slice image / region-id raster (new viewer path on `surface.rs`).
  - `POST /api/run` (later) — `SimulationConfig` → job; stream progress; return dose.
  - Reuse `serde` types from `crates/geometry` and `src/io`. Add `Serialize` where
    only `Deserialize` exists today (e.g. `SimulationConfig` round-trip).
- **Frontend (React):** geometry editor (form and/or deck), viewer pane, debounced
  calls to the parse/render endpoints. State = single geometry model; deck and form
  are two projections of it.
- **Keep transport truth authoritative:** the viewer must render from the same CSG
  the transport stack consumes — never a separately-authored approximation.

## Suggested phasing (when revisited)

1. Backend skeleton: axum server, `/parse` endpoint over existing parser.
2. React app shell + deck editor + parse-error display.
3. Server-side slice renderer (`/render`) + viewer pane (pan/zoom, axis/plane).
4. NOVICE-style form/body builder over the geometry model; extend primitives.
5. (Stretch) Three.js orbit view; then source/physics/run/results.

## Pointers (entry points to re-read on resume)

- `crates/geometry/src/parser.rs` — deck parsing, `ParseError`.
- `crates/geometry/src/surface.rs` — surface enum + ray-intersection math (viewer reuse).
- `crates/geometry/src/region.rs`, `geometry.rs`, `detector.rs` — serde CSG model.
- `crates/geometry/src/raytrace.rs` — dose-depth raytracer (NOT a viewer; caveat above).
- `src/io/mod.rs` — `SimulationConfig` and friends (frontend output target).
- `src/main.rs` — CLI; where a `server` subcommand/feature would slot in.
