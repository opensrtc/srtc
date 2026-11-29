# SRTC Geometry Viewer — frontend

React + [react-three-fiber](https://docs.pmnd.rs/react-three-fiber) + Vite UI for the
SRTC viewer. Talks to the Rust backend in `crates/viewer-server` (binary
`srtc-viewer`).

A **tabbed side menu** drives the workflow — the written deck/config is the source of
truth, and calculations run by subprocessing `srtc` on the backend:

- **Geometry** — build/edit CSG, save a deck.
- **Environment** — load proton/electron spectra, plotted log–log (uPlot).
- **Raytrace** — pick a detector + dose-depth curve → run `srtc raytrace` → dose.
- **Adjoint** — configure + run `srtc mc3d` adjoint → per-detector dose, live progress.

Set `VITE_API_BASE` to point the frontend at a non-same-origin backend (default `""`).

**Full feature-by-feature how-to: [`docs/VIEWER_GUIDE.md`](../docs/VIEWER_GUIDE.md).**

## Develop

```bash
# terminal 1 — backend API on :8080
cargo run -p viewer-server --bin srtc-viewer -- --port 8080

# terminal 2 — Vite dev server on :5173 (proxies /api → :8080)
npm install
npm run dev
```

Override the proxied API target with `SRTC_VIEWER_API=http://host:port`.

## Build for the backend to serve

```bash
npm install
npm run build          # → web/dist
cargo run -p viewer-server --bin srtc-viewer -- --web-dir web/dist   # serves UI + API on :8080
```

## LAN access (reach it from other machines in the house)

Both servers now bind all interfaces by default:

- **Backend** binds `0.0.0.0`; it prints the LAN URL on startup
  (e.g. `http://10.0.0.84:8080`). Restrict to this machine with `--host 127.0.0.1`.
- **Dev server** (`npm run dev`) binds `0.0.0.0` (Vite `host: true`); open
  `http://<server-ip>:5173` from any machine on the network. The `/api` proxy runs on
  the server, so the backend can stay on localhost for the dev path.

For the served-build path, just browse to `http://<server-ip>:8080`.

## Features

- **Load** a deck by server path or file upload (`POST /api/geometry/load`).
- **Orbit/rotate** (drag), zoom (scroll); XY/XZ/YZ/reset view buttons + axis gizmo.
- **Select** a cell → bottom-right panel: cell number, material, density. Point
  detectors render as selectable markers; volume detectors are reported.
- **Build geometry** — the "Add geometry" panel adds rectangular prisms (`RPP`),
  discs/cylinders (`RCC`), and spheres (`SPH`), each with a wall thickness that makes it
  hollow (boolean subtract), plus a material id + density.
- **Save** — the "Save deck" panel writes the base deck + GUI-added geometry to a
  server path or downloads it (`POST /api/geometry/save`). Re-loading the saved deck
  reproduces the geometry.
- **Rays** — the "Rays (dose entry)" panel casts rays over 4π from a point (detector or
  scene centre) and draws those traversing the least material, with a max-thickness
  slider defaulting to the least-material 10% (`POST /api/geometry/rays`).

Geometry is meshed **on the backend** so the picture matches the transport geometry
exactly (exact primitives for macrobodies/spheres; voxel meshes for complex/hollow
CSG). See `docs/WEB_GUI_3D_PLAN.md`.
