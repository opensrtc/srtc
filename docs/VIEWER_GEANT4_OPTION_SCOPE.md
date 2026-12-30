# Scope — Viewer Geant4 Transport Option (Part 3)

> **Removed 2026-12-30.** The option ignored the loaded deck: it saw only shapes added in
> the viewer, and otherwise ran a solid 1 mm aluminium sphere without saying so. The
> Geant4 program itself (`geant4/sphere_dose_adjoint`) stays, with its scripts. What
> follows is the original plan, kept as a record.

Add a **Transport engine: SRTC | Geant4** dropdown to the viewer's Adjoint MC tab, so
a run can be executed by a validated **Geant4** adjoint instead of SRTC. Motivated by
the finding that SRTC's 3D electron **adjoint does not attenuate with depth**
(`docs/ADJOINT_ELECTRON_SINGLE_TRACK.md`, commit `bc6beee`) — Geant4 is the correct
reference to offer users while that's fixed.

## Why this is tractable

- **Geometry maps directly.** The viewer's `UserShape` enum is already
  `Box | Cylinder | Sphere` (`crates/viewer-server/src/shapes.rs`) → `G4Box` /
  `G4Tubs` / `G4Sphere`. No new primitives needed.
- **The job runner is engine-agnostic.** `jobs.rs::run(program, args, parse)`
  subprocesses any binary with a parse callback — point it at the Geant4 binary.
- **The Geant4 forward geometry generalization is done.** `geant4/sphere_dose`
  `GEOMETRY=box` (commit `3ae5cca`) already builds a G4Box slab + normal source; the
  `G4Box/G4Tubs/G4Sphere` includes are in. The remaining new piece is the **adjoint**
  generalization.

## Components

### 1. General-geometry Geant4 adjoint app
Generalize `geant4/sphere_dose_adjoint/RMC01DetectorConstruction` (sphere-only) to
build the shield + detector from a **geometry spec** (JSON the viewer writes):
- shapes: `[{kind: box|cylinder|sphere, half_extents|r,h|r, center, material, hollow}]`
  → nested `G4PVPlacement`s (shield contains detector), mirroring `UserShape`.
- source: external-surface spectrum (already `/adjoint/DefineExtSourceOnExtSurfaceOfAVolume`).
- detector: the sensitive volume + adjoint source on its surface.
- output: per-detector, per-species dose to a JSON matching `export_tally_json`
  (`src/mc3d/workflow.rs`) so the frontend parser is unchanged.
The G4Adjoint framework (`G4AdjointSimManager`) is geometry-agnostic, so this is
mechanical once the DetectorConstruction reads the spec.

### 2. viewer-server backend (`runspec.rs`, `jobs.rs`, `main.rs`)
- `AdjointSpec`: add `transport_engine: TransportEngine` (`#[serde] enum { Srtc, Geant4 }`,
  default `Srtc`).
- When `Geant4`: instead of the mc3d `config.toml`, `build_geant4_spec(dir, shapes,
  detectors, source, histories)` writes `geometry.json` translating each `UserShape`
  → G4 params + material; subprocess `SRTC_G4_BIN` (new env, like `SRTC_BIN`) with the
  spec; the `parse` callback reads the G4 dose JSON → the existing tally result.
- **CSG scope:** support the common nested case (one shield volume + central/embedded
  detector) first — the viewer's shield+detector decks. General CSG
  union/intersection → G4 boolean solids is a later extension.

### 3. web frontend (`AdjointTab.tsx`, `api.ts`)
- A `<select>` "Transport engine" (SRTC / Geant4) bound to the adjoint request.
- Thread `transport_engine` through `startJob` / the adjoint POST body.
- Surface the engine in the run status/result header; show a hint if `SRTC_G4_BIN`
  is unset (Geant4 unavailable in this deployment).

## Phasing
| phase | deliverable | status |
|---|---|---|
| A | G4 forward geometry-spec reader (box/cylinder/sphere from JSON) — extends the done `GEOMETRY=box` | ✅ done (env-based; box/cyl/sphere shield + detector) |
| B | **G4 adjoint** generalization (RMC01 DetectorConstruction from the spec) + dose JSON output | ✅ done (env-driven geometry; tally.json bridge matches `export_tally_json`) |
| C | viewer-server engine selector + `UserShape`→G4 translation + subprocess + parse | ✅ done (`becd0c1`: `SRTC_G4_BIN`, `transport_engine`, `geant4_geometry_env`, `/api/health`) |
| D | frontend dropdown + plumbing + deployment note | ✅ done (AdjointTab engine `<select>` gated on `/api/health` `geant4_available`, EM-only guard, `transport_engine` in the request) |

### Implementation notes (as built)
- **Geometry translation is env-based, not a JSON spec file.** The G4 apps read
  `GEOMETRY` + `SHIELD_*_MM` / `DET_*_MM` env vars (Phase A/B); the viewer's
  `runspec::geant4_geometry_env` maps the largest `UserShape` → shield env (cm→mm),
  falling back to a spherical shield of `shield_mm`. Simpler than a JSON reader and
  keeps the G4 app dependency-free.
- **Frontend gating.** The Geant4 option is `disabled` unless `/api/health` reports
  `geant4_available` (i.e. `SRTC_G4_BIN` is set). Under Geant4 the tab scores the
  **electron** environment only (EM-only), skips the SRTC transported-spectrum overlay
  and adjoint track view, and takes the shield shape from the deck.

### Building the Geant4 app + wiring `SRTC_G4_BIN`
The adjoint engine **is the repo's vendored ReverseMC01 example** — one app, three
names: the folder is `geant4/sphere_dose_adjoint/`, the CMake project is `ReverseMC01`,
the binary is `exampleRMC01`. Nothing compiles a separate copy; the geometry
generalization lives in `geant4/sphere_dose_adjoint/src/RMC01DetectorConstruction.cc`.
The `src/`/`include/`/`CMakeLists.txt` are git-tracked; `build/` is gitignored, so each
machine builds its own binary against its local Geant4 install:

```bash
# one-time, needs a Geant4 11.x install (source geant4.sh so cmake finds it)
cd geant4/sphere_dose_adjoint && cmake -S . -B build && cmake --build build -j
# -> geant4/sphere_dose_adjoint/build/exampleRMC01

# point the viewer at it (enables the Geant4 option; /api/health flips geant4_available)
export SRTC_G4_BIN="$PWD/build/exampleRMC01"
cargo run -p viewer-server --bin srtc-viewer -- --web-dir web/dist
#   ...or pass --geant4-bin <path>; restart via scripts/restart_viewer.sh
```

The forward reference app builds the same way under `geant4/sphere_dose/`. Both link a
Geant4 runtime + data at run time, so `SRTC_G4_BIN` only works where Geant4 is
installed; unset → the dropdown offers SRTC only.

### Species coverage (Geant4 adjoint engine)
The G4Adjoint app handles **electron** (adj e⁻), **photon** (adj γ), and **proton**
(adjoint ionisation via `G4AdjointProton` + `G4AdjointhIonisationModel`, enabled by
`/adjoint_physics/UseProtonIonisation true` for proton sources). `write_geant4_adjoint_macro`
is species-aware: proton uses a higher energy ceiling (`SetEmaxForAdjointModels`,
`SetExtSourceEmax`, adjoint-source `Emax` = 300 MeV) and folding `E0` = 100 MeV; e⁻/γ
use 10 MeV / `E0` = 1 MeV. The frontend runs both proton and electron environments under
Geant4 and attributes each run's scalar dose to its **source species** in the per-species
panel. **Neutron** has no adjoint model and stays on SRTC.

### Real spectrum normalization + absorbed dose (done — `7803d4c`)
The G4 adjoint now normalises to the **real uploaded environment spectrum**, not a
placeholder exponential, and reports an absolute **absorbed dose in Si** so it shares a
basis with SRTC:
- New `SetFileSpectrumForAdjointSim <particle> <file> <omni_fluence>` messenger reads an
  ASCII `E_MeV diff_flux` table (built the app's own file loader rather than the fiddly
  GPS-arb path, and fixed the genuinely half-implemented USER path — the flux lookup
  `PrimDiffAndDirFluxForAdjointSim` ignored the loaded table and fell through to the
  power law; it now log-log interpolates it). `runspec::write_geant4_adjoint_macro`
  writes `adjoint_spectrum.dat` from `req.spectrum` and passes `omni = ∫f dE`.
- Verified unit-consistent: an exponential-shaped file reproduces the built-in
  exponential dose to 0.1%.
- tally.json `dose` is now **rad_per_source** = edep[MeV]→J / m_SV[kg] → Gy ×100, using
  the real Si detector mass; `normalised_edep_MeV` + `detector_mass_g` retained.

Both engines now consume the same spectrum + geometry and report absorbed dose in Si, so
the viewer compares SRTC vs Geant4 directly by toggling the engine on one deck. Bringing
the *numbers* into agreement is now an SRTC-side calibration/debugging task (Geant4 = the
reference), not a setup mismatch.

### SRTC↔Geant4 comparison harness (done)
`geant4/sphere_dose_adjoint/scripts/compare_srtc_vs_geant4_adjoint.py` runs BOTH engines
on the same IRENE spectrum (AP9 proton / AE9 electron) + solid-Al-sphere geometry across
shield depths and tabulates absorbed dose in Si (rad) with SRTC/G4 and S2D/G4 ratios
(→ `tests/comparisons/geant4_adjoint_compare/`). SRTC side reuses `srtc
compare-library-selection`; Geant4 side drives the adjoint app via
`SetFileSpectrumForAdjointSim`. Run after `source geant4.sh` + `export SRTC_G4_BIN=…`.

Findings (depths 1/5/10 mm Al, Geant4 = reference):
- Geant4 attenuates strongly and physically with depth.
- **Detector definition resolved:** switching the G4 sensitive volume from a 1 mm Si
  sphere to a **thin 0.1 g/cm² Si slab** (`DET_GEOMETRY=box`, hz=areal/ρ/2, via
  `geant4_detector_env`) collapsed the Geant4↔Shield2Dose offset from ~5–8× to
  **~5–9% agreement** across depths and species (proton S2D/G4 0.996/1.05, electron
  0.92/1.09). A thin detector scores dose ∝ dE/dx (CPE), matching the SRTC/S2D
  convention, instead of a compact sphere's stopping over-count (dose ∝ 1/R²…1/R³).
  The viewer engine uses the same thin detector (`req.detector_areal_g_cm2`).
- With Geant4 validated against S2D, the residual is **SRTC-side**: SRTC adjoint runs
  SRTC/G4 ≈ 0.05 for protons and falls off far too steeply for deep electrons — the
  clean calibration target (Geant4 = truth).

### Known follow-ups (not blocking)
- **Drive SRTC toward the Geant4 reference** — the harness now isolates the SRTC adjoint
  deficit (proton ~20× low; electron over-attenuates with depth); this is the remaining
  physics/debug work, with Geant4↔S2D agreement establishing the reference.
- **Flux/time unit** of `rad_per_source` follows the uploaded spectrum's flux unit
  (per /cm²/s or /cm²/day as supplied); both engines inherit it identically.
- **Per-detector position**: the G4 shield env is a single shape; multiple point
  detectors at different offsets all get the same central-detector G4 dose.
- **Transported spectrum at the detector**: SRTC emits a next-event flux spectrum; a
  comparable per-species spectrum from the G4 adjoint answer-matrices is not yet bridged.

## Risks / notes
- **Deployment:** the Geant4 binary needs a Geant4 runtime + data; the viewer
  container would bundle or mount it (like `SRTC_DATA_DIR`). Where `SRTC_G4_BIN` is
  unset, the dropdown offers SRTC only.
- **G4 adjoint is EM-only** (e/γ; no hadronic adjoint) — proton/neutron adjoint stays
  SRTC-only; the dropdown should disable Geant4 for those source species.
- **Estimated effort:** Phase B (adjoint app) is the bulk; A/C/D are mechanical given
  the direct `UserShape`→G4 mapping and the engine-agnostic job runner.
