# SRTC Documentation

SRTC is a Monte Carlo radiation transport code for spacecraft shielding analysis,
written in Rust. Three solvers share the same geometry and environments: 1D
forward continuous-energy transport over areal depth, 3D forward multigroup
transport on CSG geometry, and 3D adjoint transport on the transposed operator.
It scores dose, particle spectra, displacement-damage dose and internal charging.

This documentation describes how the code is organized, how each capability
works, which physics models are used, and where the limits are.

## Contents

| Document | Description |
|----------|-------------|
| **[Validation status](VALIDATION.md)** | **Read this before quoting a number** — measured agreement vs Geant4 / PHITS / OLTARIS / Shield2Dose, the detector-convention rule, known limitations, what is *not* validated |
| **[User manual](user-manual.md)** | **Start here** — build, run, deck syntax, workflows, outputs, troubleshooting |
| [Deferred: adjoint electron gap](DEFERRED_ADJOINT_ELECTRON.md) | The one large open physics gap: what is current, what is superseded, what is ruled out, and the next experiment |
| [Brief: close the adjoint electron gap](ADJOINT_ELECTRON_FABLE_BRIEF.md) | Working brief for a dedicated session on it: the two remaining blockers, the instruments, the traps, and what done looks like |
| [Open-source release plan](OPEN_SOURCE_RELEASE_PLAN.md) | What the public release still needs, and the decisions behind it |
| [White paper plan](WHITE_PAPER_PLAN.md) | Outline, source-material map and house style for the SRTC white paper |
| [Getting started for AI assistants](CLAUDE_GETTING_STARTED.md) | AI handoff — 1D regression commands, XS architecture, open-issue index |
| [Architecture and program flow](architecture-and-flow.md) | Module map, end-to-end execution, transport algorithm |
| [Physics and data references](physics-references.md) | Stopping power, reactions, analytic models, data pipeline |
| [Input, output, and CLI](input-and-output.md) | TOML/deck field reference, spectrum formats, output columns |
| [Scripting from Python](python/README.md) | the `srtc` Python package: geometry, detectors, runs and custom responses from scripts |
| [Capabilities by command](capabilities.md) | Step-by-step flow for `run`, `compare-oltaris`, and `data` |
| **[Ray-trace sectoring transport](raytrace.md)** | **Deterministic 4π dose from tabulated depth curves, CSV units, named curves** |
| **[Response kernels](RESPONSE_KERNEL.md)** | **`srtc export-kernel`: the transport operator as HDF5, so a spectrum is folded instead of transported — 100 000 trajectory points in 15 ms instead of days** |
| **[SPAR risk-model interface](SPAR_INTERFACE.md)** | **Which spectra SPAR folds, which SRTC column is differential and which is not, and what `export-spar` still has to do** |
| [Adjoint multigroup transport](adjoint-multigroup.md) | Why adjoint, the coupled group structure, the transfer matrix and its transpose, detector response and dose normalization |
| **[Displacement-damage dose (NIEL)](DISPLACEMENT_DAMAGE.md)** | **NIEL flux multiplier: fold transported proton/electron spectra → DDD [MeV/g], `srtc displacement-damage`, data provenance** |
| **[Internal charging (pA/cm²)](INTERNAL_CHARGING.md)** | **Incident electron current density at a detector: the deep-dielectric charging driver, `[charging]` config, energy cut, what it deliberately does not model** |
| **[3D Monte Carlo transport](mc3d-3d-transport.md)** | **`geometry_3d` feature: CSG MC, program flow, spherical 4π validation** |
| [Validation development log](VALIDATION_REFERENCE.md) | Eight months of findings, reproduction commands and open items. A running log, **not** a status page — several figures in it are superseded by [VALIDATION.md](VALIDATION.md) |
| **[Test audit](TEST_AUDIT.md)** | Which tests hit production transport vs helper/geometry-only code |
| **[CI / PR gates](CI.md)** | GitHub Actions jobs, local `./scripts/ci_run_tests.sh`, branch protection |
| **[Web viewer user guide](VIEWER_GUIDE.md)** | **Start here for the GUI** — detailed how-to for every feature: 3D navigation, click popup (solid/wireframe/hidden + material assign), geometry tree with drag-and-drop, environment spectra, raytrace + adjoint MC runs, API reference, troubleshooting |
| **[Web GUI design + deployment](WEB_GUI_3D_PLAN.md)** | Architecture/roadmap for `crates/viewer-server` + `web/`; container + Kubernetes/AWS (EFS) scaling notes |

## Quick orientation

```text
Input (TOML or .deck)
        │
        ▼
   src/io          parse config, spectrum, layers
        │
        ▼
   src/physics     load stopping + reaction + photon tables
        │
        ▼
   src/transport   Monte Carlo histories through shield stack
        │
        ▼
   src/tally       particle-resolved dose + transmitted spectra
        │
        ▼
   CSV / stdout
```

## Design goals

- **1D areal transport** — geometry is expressed as sequential material layers in `g/cm²`,
  similar in spirit to HZETRN-style slab calculations rather than full 3D Geant4 geometry.
- **Stochastic transport** — continuous energy loss plus discrete nuclear reaction sampling
  from tabulated cross sections.
- **Space-community inputs** — NOVICE-style text decks with inline spectra and explicit layer
  ordering, plus TOML for programmatic use.
- **OLTARIS validation** — compare dose vs depth against the existing `test_spectrums/` dataset.
- Extensible data pipeline — manifests and parsers for NIST, XCOM, TENDL, and JENDL; build
  output is multi-file HDF5 under `data/processed/` (411 compendium materials synthesized at build time).

## Current limitations (read before interpreting results)

- `data/xs_sample/` is a **bootstrap CSV seed** for the build pipeline, not runtime data.
- Runtime loads HDF5 libraries from `data/processed/` (see `data/README.md`).
- Nuclear secondaries use simplified product yields and fixed energy fractions; angular
  distributions and full ENDF secondary laws are not parsed yet.
- Geometry is strictly 1D slab/stack in the default build; **3D CSG adjoint MC** is
  available with `--features geometry_3d` (see [mc3d-3d-transport.md](mc3d-3d-transport.md)).
- Materials are represented by a single effective composition per `MaterialKind` (for example
  stainless steel as Fe-like, polyethylene as C-like).
- OLTARIS comparisons use a single aluminum slab depth sweep; layered spacecraft decks are a
  separate use case.

## Related files in the repository

| Path | Role |
|------|------|
| `src/main.rs` | CLI entry point |
| `src/transport/mod.rs` | Core Monte Carlo engine |
| `src/io/mod.rs` | Config, deck parser, spectrum handling |
| `src/physics/mod.rs` | Physics table loader and interpolation |
| `src/tally/mod.rs` | Dose and spectrum tallies |
| `src/data/` | CLI-facing data fetch/process wrappers |
| `srtc-data/` | Build-time fetch, synthesis, and HDF5 I/O |
| `crates/viewer-server/` | axum backend for the web 3D geometry viewer (`srtc-viewer`) |
| `web/` | React + react-three-fiber frontend for the viewer |
| `examples/` | TOML and `.deck` inputs (`fwd_transport/`, `mc3d_*`, `raytrace/`) |
| `test_spectrums/` | OLTARIS reference spectra and dose-vs-depth |
| `data/processed/` | Runtime HDF5 physics libraries (gitignored; built by `cargo build`) |
| `data/xs_sample/` | Bootstrap CSV seed for the build pipeline |
