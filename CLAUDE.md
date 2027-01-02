# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

> **Start here for AI-assisted development:** `docs/CLAUDE_GETTING_STARTED.md` — detailed XS architecture, regression commands, open issues index, and suggested reading order. Read it before touching physics or multigroup code.

> **Using SRTC to compute something, not changing its code?** Read `python/src/srtc/GUIDE.md`
> (or run `python -m srtc guide`); this file is for development.

## Public repository (opensrtc/srtc) — change rules

`github.com/opensrtc/srtc` is the public home of SRTC. For any change bound for it:

- **Branch and pull request, always.** Never push to its `main`, never force-push it.
- **The maintainer (Jeff Clemens) approves** every pull request (`.github/CODEOWNERS`).
- **The full validation suite passes before merge**: all five CI checks, including
  `Validation ledger is current` — so run `./scripts/validation_ledger.py run` and
  commit `tests/validation/ledger.json` with any change under `src/`, `crates/`, the
  data sources or a reference file.
- **Only the maintainer merges.** Open the pull request and stop; do not merge it,
  enable auto-merge, or bypass a check.
- **No history from any other repository.** opensrtc/srtc started from a single
  commit; never push, merge or cherry-pick another repository's history into it.
  Port a change by applying the files to a clone of opensrtc/srtc and committing there.

Contact for fixes: jeff.t.clemens@gmail.com (`CONTRIBUTING.md`).

## Build

```bash
cargo build --release                             # 1D forward MC
cargo build --release --features geometry_3d      # + 3D CSG MC and all compare harnesses
```

The build populates `data/processed/` (gitignored) with HDF5 physics libraries via `build.rs`. If libraries are missing or the energy group mesh changes, rebuild with:

```bash
srtc data build-multigroup --materials Al,Si --out data/processed/jendl-5
```

On a fresh machine, `scripts/install_linux.sh` / `scripts/install_mac.sh` (each `curl | bash`-able) clone, run `scripts/bootstrap.sh` (packages, Rust, build, then the library) and `scripts/install_check.sh`. **By default the library is DOWNLOADED**: the prebuilt charged-particle JENDL-5 standard set, a public GitHub release `data-jendl-5-<xs_source_version>` on opensrtc/srtc written by `scripts/publish_physics_data.sh` (refuses a stale or full library) and read by `scripts/refresh_physics_data.sh --download` (exit 3 = none published for this version; bootstrap then falls back to building). It is the ONLY data SRTC publishes: processed JENDL-5, a good-faith redistribution with attribution (JAEA states copyright + citation, no licence), withdrawn if JAEA asks; raw evaluations are never re-hosted and no full library is published. `--neutrons` / `--from-source` / `--full` / `--materials` / `--library` BUILD instead via `scripts/fetch_physics_data.sh`: `scripts/fetch_evaluations.py` downloads raw evaluations from each publisher, checked against the SHA-256 pins in `data/evaluations.json` (JENDL-5 via a guided browser step — JAEA blocks scripts; ENDF/B-VIII.1 from NNDC and TENDL-2025 automatically), into `data/reference/endf`. A library is **charged-only** (`neutron_data = "omitted"` in `pointwise_provider.toml`, read by `srtc_data::library_omits_neutrons`: no `n` sublibrary; neutrons from proton reactions are produced but not transported, neutron sources refused) or **full** (`--neutrons`); `EndfCatalog::with_neutrons(false)` makes every neutron lookup empty, and builders inherit the kind of the library they add to (`neutrons_for` in `src/main.rs`). **Hosted CI (physics, nightly, JENDL-5 install legs) runs on the published charged-only library, no secret**: `ci_run_tests.sh` skips by name the 20 neutron tests (`NEUTRON_TESTS`) and the 4 raw-evaluation tests and lists them; a change to the cross-section sources fails those jobs until its library is published, which is deliberate (docs/DEVELOPING.md §7). The full tier and the validation ledger run on a developer's FULL library. ENDF/B-VIII.1 and TENDL-2025 are EXPERIMENTAL (LRF=7 resonances unread; ENDF/B proton gap undiagnosed). `scripts/fresh_install_test.sh` feeds the installer to bash on stdin in an empty directory and checks the result; `.github/workflows/install.yml` runs it on Ubuntu and macOS (the default download, plus an ENDF/B-VIII.1 build from source) for PRs touching the install path and weekly. `scripts/uninstall.sh` is the inverse (checkout, `~/.local/share/srtc`, the `.zprofile` block, the pip package, the checkout's compose stack and volumes; never system packages, Rust only with `--rust`; refuses a checkout with uncommitted or unpushed work without `--force`), checked by `scripts/uninstall_test.sh` in the fast tier against a throwaway HOME. Developer setup: `docs/DEVELOPING.md`.

## Tests

See **`docs/TEST_AUDIT.md`** for which integration tests call production transport
entry points vs analytic rustino helpers vs geometry-only raytrace checks.

**Hosted CI runs on every push and PR** (`.github/workflows/ci.yml`: lint, unit, web,
physics, plus a seconds-long `ledger` job), but run `./scripts/ci_run_tests.sh fast` and
`physics` yourself before pushing — the hosted physics job takes up to 90 minutes.
See **`docs/CI.md`**.

**Validation ledger.** `tests/validation/ledger.json` records each reference suite's
measured ratios under a digest of the engine sources, cross-section sources and the
suite's own test and reference files. After any change under `src/`, `crates/geometry/`,
the data sources or a reference file, run `./scripts/validation_ledger.py run` and commit
the ledger with the change; `status` says what is stale and why, `table` prints every
recorded comparison. The digest decides what to skip — it is not evidence a result is
right (one seed, library bytes not hashed).

```bash
# Local CI (fast tier — no ENDF)
./scripts/ci_run_tests.sh fast

# Full physics tier (needs minimal ENDF + multigroup build)
./scripts/ci_run_tests.sh all

# Individual targets (same as CI physics job)
cargo test --release --features geometry_3d --test adjoint_regression
cargo test --release --features geometry_3d --test scatter_angular_validation
cargo test --release --features geometry_3d --test <test_file_name>
```

## Architecture

Two transport stacks share the same binary; feature flag `geometry_3d` gates the second:

| Stack | Entry point | Physics model |
|---|---|---|
| **1D forward MC** | `src/transport/mod.rs` | Continuous-energy CSDA + discrete reactions; NIST stopping + JENDL HDF5 (`em_stopping.h5`, `hadronic.h5`, `em_photon.h5`) |
| **3D CSG MC** (forward + adjoint) | `src/mc3d/` + `crates/geometry/` | Multigroup MC on `multigroup_coupled.h5`; forward uses `t_forward`, adjoint uses `t_adjoint` (transpose) |

3D forward tallies are **per source particle** (flux 1/cm²/source, dose
MeV/g/source — the PHITS convention). Volumetric detectors are the MCNP F4/F6
analogues, normalized by `Geometry::region_volume`; `src/mc3d/mesh_tally.rs` is
the Cartesian `fmesh` analogue and `src/mc3d/vtk.rs` writes it as `.vti` for
ParaView. Closed-form gates live in `tests/forward_3d_normalization.rs`.

Those are the three supported transport methods: **1D forward MC**, **3D forward
MC**, **3D adjoint MC**.

**Surface coupling** (`workflow = "surface_coupled"`, `src/mc3d/workflow.rs`) composes the
last two. The user picks ONE thing — the volume to score in; its own boundary is the
coupling surface. Adjoint particles leave that surface for the world sphere, where they
are folded against the environment and normalized (reciprocity — cheaper than a forward
pass exactly when the part is small and deeply buried); the resulting flux is cached to
`boundary_flux.h5` and transported forward back through the same volume for
volume-averaged flux and dose. The workflow itself still takes a separate
`surface_detector_id`, which is what makes surface-placement invariance testable and lets
a hand-written deck couple elsewhere; the viewer never exposes that. Results are absolute, in the environment's units. Every loaded environment merges into ONE run (coupled source vectors are indexed by the
coupled group and the species blocks are disjoint), which also picks up the cross-species
channel that summing per-species runs discards. Two
non-obvious requirements: the coupling surface must **bound a cell** (one referenced only
by an `FC` card is geometrically inert and the tracker never reports crossing it), and leg
2 treats it as a **black boundary** (a re-entry is already counted in the collected inward
current). Validated in `tests/adjoint_surface_coupling.rs` against closed forms — a
Lambertian sphere's uniform interior field `I/(πR²)`, and `A·J/4` for a known vacuum
environment — plus surface-placement invariance and volume→point convergence.

### Cross-section paths (critical to understand)

There are three distinct physics paths that are **not interchangeable**:

- **Build-time multigroup** (`srtc-data/src/multigroup/`): produces `multigroup_coupled.h5` with mass-macroscopic σ [cm²/g] for e/γ/hadron groups. Key files: `mixing.rs`, `stopping_lookup.rs`, `matrices.rs`.
- **1D forward MC** (`src/physics/mod.rs`, `src/transport/`): loads `em_stopping.h5` / `hadronic.h5` / `em_photon.h5`; uses continuous-energy tables, not multigroup collisions. Comparing 1D forward MC dose vs 3D multigroup dose tests different physics fidelity.
- **3D MC** (`src/mc3d/mgxs.rs`): reads `multigroup_coupled.h5`; converts mass σ → volume σ [1/cm] = σ_mass × ρ. Electrons, protons and the light ions (α, ³He, d, t) slow down by an operator-split continuous step (`apply_*_mg_csd` in `track.rs`, default on), with the matrix's CSDA neighbour element excluded from the flight so it is not double-counted; the adjoint carries the energy-measure weight on those steps and on every hadron energy jump. Blocks are e | γ | p | n | α | ³He | d | t (multigroup **schema 3**; `srtc-data/src/multigroup/helium.rs`): helium on the ASTAR curve (³He at equal velocity), d / t on the PSTAR proton curve at equal E/A, Geant4 ion-table removal/production into every light-ion block (NO light-ion reaction below the tables' first point, 10 MeV/n — holding it flat to 1 keV/n wrecked the adjoint, see `helium.rs`), the slow z ≥ 3 remnant energy (`nuclear_local_mev`) deposited at the reaction site, and p → α / ³He / d / t production (JENDL-5 MF6 MT5 ≤ 200 MeV, Geant4 `hadron_he` above). Light ions get a differential-Highland multiple-scattering deflection on every CSD step. Schema-1/2 libraries load with the missing blocks empty; a light-ion source without its block, and ANY z > 2 ion source (no 3D heavy-ion transport — use the 1D engine), is refused (`mc3d::coupled::species_range` → `None`), never put in the proton block. The light-ion blocks are always part of the FORWARD operator; the 3D ADJOINT does **not transport light ions** (since 2026-11-29): in every adjoint route (`srtc mc3d` pure adjoint and full-species passes, surface coupling, `spherical_run`) the light-ion environments are stripped from the adjoint source / births and `MultigroupXs::light_ions_live` stays false, and their dose is a 1D `Spherical4Pi` forward-MC dose-depth curve (Al shield, thin detector of the response material, ion cut 1 MeV/n) read at each ray's TOTAL areal density over a 4π ray fan from the detector — volume detectors averaged over points sampled in the region — added into the detector dose and the alpha/he3/deuteron/triton columns, flagged `light_ion_method = "1d_curve_sector"` (`src/mc3d/light_ion_curve.rs`, `docs/ADJOINT_LIGHT_IONS_1D.md`; knobs `SRTC_LIGHT_ION_CURVE_*`, old behaviour only via the diagnostic `SRTC_ADJ_LIGHT_IONS_3D=1`). No light-ion flux/spectra in adjoint results. The adjoint never carries p → light-ion production (`mgxs::p_to_light_ion_in`), so every adjoint omits the dose of light ions made by protons (forward includes it).

**Neutrons in the 3D adjoint are OFF by default** (2026-12-23): `[weight] adjoint_neutrons = true` / `--adjoint-neutrons` / `srtc.adjoint(neutrons=True)`, or a neutron source, turns them on (`adjoint_species::resolve_adjoint_neutrons`, `MultigroupXs::with_neutrons`; both legs of surface coupling). Off, `tally.json` carries `adjoint_neutrons: false` and a `null` neutron dose. Proton runs also carry a shielding check (`mc3d/neutron_advice.rs`: 10th-percentile g/cm² per detector; warnings at 20 and 50 in `tally.json`/report JSON `warnings`), which never changes the run; the viewer asks before each adjoint run (`NeutronDialog.tsx`, same limits in `neutronAdvice.ts`), and its spectrum pass follows the answer (`[weight] forward_neutrons`). The sphere harnesses (`spherical_run`) build their own operator and keep neutrons in it; forward 3D and 1D are unaffected. Adjoint hadron collisions bank the other species as one expected-value daughter, with no energy-ratio factor on jumps and a weight window that follows S/σ_coll (`docs/adjoint-multigroup.md`, "Exact branching"; until 2026-12-25 hard proton spectra read 0.65 of Geant4 behind 50 g/cm²; gated in `adjoint_secondary_hadrons`, `adjoint_neutron_polyethylene`). Displacement damage (`[displacement_damage]`, `dose-depth-curve --damage-material`) includes shield-made neutrons, which do most of it behind ~30 g/cm² (`data/niel/neutron_elements.csv`, `reference_damage_curve`).

The adjoint transfer operator is the transpose of the forward operator — this is the consistency property verified by reciprocity tests.

### Data pipeline

`srtc-data/` is a build-time crate (also invoked via `srtc data` CLI) that fetches ENDF/JENDL/NIST/XCOM data and synthesizes HDF5 physics libraries. Runtime code in `src/` only reads the produced HDF5 files; it never writes to `data/processed/`.

### Workspace layout

```
srtc-rs/              ← main crate (src/)
srtc-data/            ← build-time HDF5 synthesis crate
crates/geometry/      ← CSG geometry crate (geometry_3d feature)
crates/srtc-cad/      ← STEP import via static OpenCASCADE (binary srtc-cad; heavy
                        first build, only compiled via `cargo build -p srtc-cad`;
                        see docs/STEP_IMPORT_PLAN.md)
crates/viewer-server/ ← axum backend for the web 3D geometry viewer (binary srtc-viewer)
web/                  ← React + react-three-fiber frontend for the viewer
data/processed/       ← runtime HDF5 libraries (gitignored, built by cargo build)
examples/             ← TOML + .deck inputs for fwd_transport, adjoint, mc3d
tests/                ← integration tests and comparisons/
docs/                 ← all documentation
```

### Web workflow GUI

`crates/viewer-server` (depends only on `geometry`, not `srtc-rs` — no build.rs
data-pipeline cost; its default-on `step-import` feature links libhdf5 for STEP
mesh artifacts, `--no-default-features` for a slim CSG-only build) + `web/`
provide a browser workflow GUI with a tabbed side menu
(geometry / environment / raytrace / adjoint MC): edit/save CSG decks, plot source
spectra, and **kick off calculations by subprocessing the `srtc` binary** (job
registry in `jobs.rs`, deck/config assembly in `runspec.rs`; the written deck is the
source of truth). The Geometry tab's "Import STEP" panel uploads CAD files (STEP or IGES) and converts them by
subprocessing `srtc-cad` (`SRTC_CAD_BIN`); imported parts join the scene as
`mesh_part` shapes. Adjoint MC needs `data/processed` at runtime. Config via env
(`SRTC_BIN`, `SRTC_WORK_DIR`, `SRTC_DATA_DIR`, …); container-ready (`Dockerfile`,
`web/Dockerfile`, `docker-compose.yml`).

The shared stack is **multi-user**: a `db` service (Postgres) holds accounts,
sessions and saved projects/mission profiles, and every request resolves to a
`CurrentUser` whose home is `<work_dir>/users/<uuid>` — that home is what every
path is resolved under. `SRTC_AUTH` defaults to **off**, giving a single implicit
local user homed at the work dir itself, so native dev runs need no database and
no login. Accounts come from `srtc-viewer admin add-user`. Full contract:
`docs/AUTH_AND_USERS.md`.

Two run paths, deliberately non-interchangeable — never point one at the other's
port or work dir (a native process and a container sharing `work/` is what left
root-owned, unwritable upload dirs behind):
- **Shared server:** `scripts/deploy.sh` → compose stack on :8080, state in the
  `srtc-work`/`srtc-data` volumes, build commit stamped in via the
  `SRTC_GIT_COMMIT` build arg and reported by `/api/health`.
- **Dev instance:** `scripts/restart_viewer.sh` → :8081, `work-dev/`.

Shipping it to someone without the source: `scripts/release_bundle.sh <tag>` →
one `dist/srtc-<tag>-<arch>.tar.gz` holding `docker save`d images plus
`packaging/bundle/install.sh` (offline, `pull_policy: never`, one command). The
bundle installs single-user by default; `install.sh --multi-user` layers
`docker-compose.multiuser.yml` on to add the bundled `postgres:16-alpine` and
`SRTC_AUTH=on`, for shared machines. Note `packaging/` is in `.dockerignore` —
it is read host-side when staging a tarball and is not a build input, so leaving
it in the context made every installer edit invalidate the emulated arm64 build.
Alternatively `scripts/release_docker.sh <tag>`
pushes the same images to a registry for `docker-compose.release.yml`. See
`docs/DEPLOY_DOCKER.md`, and `docs/AUTH_AND_USERS.md` for the accounts model.

### Public site (srtc.space) — NOT in this repository

The static site, its Firebase/GCS deploy scripts (`setup_gcp_site.sh`,
`publish_release.sh`), the Cloud Run download gate, the AWS Elastic Beanstalk
scripts and their runbooks were split out when SRTC was open-sourced: they are
operator infrastructure for one deployment, and the download gate's whole purpose
— keeping a private beta out of circulation — ended with the source going public.
The files remain on disk, gitignored, ready to move into a private `srtc-site`
repository; see the `.gitignore` block that names them.

What users need to self-host IS here: `Dockerfile*`, `docker-compose*.yml`,
`packaging/`, `scripts/deploy.sh`, `scripts/restart_viewer.sh`,
`scripts/release_bundle.sh`, `scripts/release_docker.sh`,
`docs/DEPLOY_DOCKER.md` and `docs/AUTH_AND_USERS.md`.

The published validation figures the site carried now live in
`docs/VALIDATION.md`, which is the authoritative copy.

Note `.dockerignore` excludes `site/`, `docs/`, `geant4/`, `test_geometry/` and
`google-cli/` — they are not build inputs, and leaving them in the context made every
docs or website edit invalidate `COPY . .` and, with it, the multi-hour emulated arm64
image build.

Physics libraries carry a `data_version.toml` stamp holding **two independent
readings**, and a library can pass one while failing the other:

| Reading | Keys | Question |
|---|---|---|
| source version | `xs_source_version`, `*_version` | Which cross-section code BUILT this? |
| content digest | `*_digest` | Are these still the bytes it built? |

The source version is a digest of the cross-section sources
(`scripts/data_version.sh`), baked into every binary at build time and written
beside a library when it is built. The content digest hashes each layer's own
HDF5 files (~0.5 s for a 194 MB tree), and catches what the source version
structurally cannot: a truncated file from an interrupted rebuild, a file swapped
under a volume mount, a hand-edited table — all of which keep a version that still
matches. A stamp with no `*_digest` keys predates them and is reported
`not_recorded`; a rebuild is what adds one.

Both readings gate at the point of use, in two places that deliberately differ on
one point:

- **Viewer** — reports `data_status` on `/api/health` and refuses physics jobs
  (409) on `stale`, on `unstamped`, or on a content mismatch. Unstamped is refused
  because a deployment whose data volume was never reloaded once reported an air
  geometry's dose after transporting it as aluminium.
- **CLI** — `srtc run` and `srtc mc3d` refuse the same way, but **allow**
  unstamped: `cargo build` populates the `data/processed` ROOT without stamping
  it, so refusing would refuse the repo's own build output and every stock deck in
  `examples/`. `--allow-stale-data` (or `SRTC_ALLOW_STALE_DATA=1`) overrides,
  printing the refusal it is bypassing.

Each stack checks only the layers it reads: `srtc run` is 1D and checks pointwise
alone; `srtc mc3d` checks both, since it transports on the multigroup operator but
loads the pointwise tables for its dose/LET tallies.

The digest is one algorithm spelled twice — `srtc` writes it, `crates/viewer-server`
re-derives it, and the two crates are deliberately not linked. A shared fixture
test in both (`digest_matches_the_cross_crate_fixture`) is the contract; change one
side and both fail together.

This is the only thing that invalidates `data/processed/<lib>/`:
`cargo build` writes the processed ROOT, never the per-library subdir.

A library has **two independently-built layers**, and the stamp records one version
per layer plus an aggregate:

| Layer | Files | Rebuilt by | Read by |
|---|---|---|---|
| pointwise | `hadronic.h5`, `em_*.h5`, `materials.h5` | `srtc data process-run` | 1D forward MC |
| multigroup | `multigroup_coupled.h5` | `srtc data build-multigroup` | 3D forward + adjoint MC |

`xs_source_version` is the aggregate readers compare against, and it may only say
`current` when every layer PRESENT in the directory is (`src/provenance.rs`). Rebuilding
one layer no longer certifies the other — before that, a multigroup-only rebuild stamped
the whole directory and the 1D stack read old-code `hadronic.h5` behind a
`data_status: current` banner.

Both builders **merge by default**. `process-run` rebuilds the listed materials together
with those already in `<out>/run_materials.txt` (`--replace` writes only the listed ones;
before 2026-12-02 it always did, so "add one material" emptied the rest of the library).
`srtc data build-material --materials X` runs both, merging, and is what the viewer's
build job calls. `build-multigroup` `--no-merge` overwrites the file with only
`--materials`, and lists what it discards first; without merging you also lose the
stale-stamp recovery path (rebuild every material the stamp has disowned). Note
`run_materials.txt` records only the *pointwise* material set — it is not the
multigroup material list, so never use it to decide what to pass to `--materials`.

**Recovering a stale library.** `scripts/refresh_physics_data.sh` rebuilds whichever
layers are behind and then reloads the compose volume. Both layers are built from the
raw ENDF store, not from each other (`build-multigroup` does not read the pointwise HDF5). `--check` reports without
changing anything. There is no download path: a host without the raw evaluations fetches
them (`scripts/fetch_evaluations.py`) and builds. `srtc data status --data-dir <lib>` is the underlying per-layer
reading, as JSON; the viewer asks the same binary the same question, so operator and
GUI never disagree.

**Material data is never borrowed from another material.** Stopping powers come from
`data/reference/stopping` (written by `geant4/stopping_tables`: Geant4's ICRU 49 /
PSTAR / ASTAR / ESTAR for every element and all 411 compendium materials; a user material
is built from its elements, `srtc_data::stopping_db`); photon and hadronic data from each
material's evaluated files. Until 2026-11-27 every material without seed data got
aluminium's tables scaled by Z/A (copper proton stopping 19–38% high). A material a run
needs but the library lacks is refused (`PhysicsTables::require_material`, and `srtc mc3d`
for multigroup), never substituted.

Note what invalidates a library: the digest hashes `srtc-data/src`, `data/manifests`,
`data/compendium`, `data/reference/isotopes.csv`, `data/reference/stopping`,
`data/reference/hadron_he`, `data/reference/ion_frag` and `data/evaluations.json` (the raw-file
pins; the raw store itself is not hashed) (the `PATHS` list in
`scripts/data_version.sh`), so **any** edit under those paths
disowns every built library — including one that changes no physics. Adding a `pub use`
to `srtc-data/src/lib.rs` is enough to cost a 184 MB rebuild, so prefer not to touch
that tree for conveniences.

The viewer surfaces all of this: `/api/health` carries `data_layers`, `/api/data/status`
adds `can_rebuild` (compendium AND raw JENDL-5 photo/e/p/n present), `cannot_rebuild_reason`
and `data_dir_writable`, and the banner offers a one-click rebuild of a stale multigroup
layer. Assigning a material that is not built starts `POST /api/jobs/build_material`
(`srtc data build-material`, both layers; ~1–2 min per material), and the GUI badge reads
`not built` — never "analytic": nothing falls back to analytic data. A deployed image
cannot build either layer (`repo` is the baked-in `CARGO_MANIFEST_DIR`, absent at runtime,
there is no ENDF store, and the data volume is mounted `:ro`); the endpoint refuses with
that reason, and the remedy is a host build plus `docker compose --profile init up data-init`.

**Mission profiles** (File → Mission profiles…) are the second saved record beside
the project, and orthogonal to it: a project is the spacecraft (geometry, detectors,
materials), a mission is the environment (proton/electron spectra, heavy-ion file,
NIEL curves) plus the analyses derived from it (dose-depth setup, charging, mission
duration) — one spacecraft, many missions. Stored per user in `mission_profiles`
(Postgres with accounts on, `<home>/.srtc/mission_profiles.json` with them off) and
exportable as one self-contained `.srtcmission.json` that carries an uploaded
heavy-ion environment's own text, so it opens on a machine that has never seen it.
Two non-obvious rules: an imported environment lands under a **content-derived**
name (`<stem>__<tag>.<ext>`) so it can never overwrite the importer's own file of
the same name, and the mission duration never changes a run: the engine and its
files stay per day, and the viewer multiplies an all-flux result (dose, transported
spectra, DDD, dose-depth curves) by the duration in days for display
(`spectrumUnits.ts::missionScale`; 365.25-day year), leaves a result with a fluence
source as loaded, and uses the duration as the charging averaging window for a
fluence. An uploaded spectrum's units (flux/fluence, time base, form, energy unit)
are read from its header (`spectrumImport.ts::detectSpectrumUnits`), each overridable. `sources` and the NIEL curves live in BOTH blobs, so
loading a project after a mission overwrites them — reported, never silent. Schema
and contract: `docs/MISSION_PROFILES.md`.

Full feature how-to in `docs/VIEWER_GUIDE.md`; design/deployment in
`docs/WEB_GUI_3D_PLAN.md`. Binds `0.0.0.0` by default (LAN access).

### Python package

`python/` (`pip install ./python`, docs in `docs/python/`) scripts the engine by writing
the same decks and running the same `srtc` commands. `srtc.Assembly` (`python/src/srtc/cad.py`)
is the imported-CAD geometry: it reads an `srtc-cad` artifact's `import_report.json` (no
HDF5 dependency), exposes the design tree (`tree_text`, `parts_table`, `problems`), sets
materials per PART so every instance follows (`set_material`, `assign_materials`), and
places a detector in every instance of a part through each instance's transform
(`add_detectors`). It writes its own `MESH ... instance=<k>` deck, where `k` indexes the
artifact's `/instances` and so must skip nothing when a failed part is left out.
`docs/python/reference.md` is generated (`python/tools/make_reference.py`) and checked by
the tests; `docs/python/README.md` has the notes for AI agents.

**Script console.** The viewer's Script panel (`web/src/ScriptPanel.tsx`,
`crates/viewer-server/src/script.rs`, `docs/VIEWER_GUIDE.md` §7c) runs a pasted Python
script as a `script` job in `<home>/scripts/run-<time>/`, with `SRTC_BIN`, `SRTC_DATA_DIR`
and `PYTHONPATH` set so `import srtc` needs no setup. It is arbitrary code execution as the
server's user, so it is **single-user only**: refused whenever `SRTC_AUTH=on`, and by
default (`SRTC_SCRIPT_CONSOLE=local`) for any client that is not a browser on the same
machine (loopback peer AND loopback `Host`/`Origin`; a request with no connection address
counts as not local). Do not loosen either check without a per-run sandbox. Script jobs are
the only stoppable jobs (`JobRegistry::cancel`; own process group, so their `srtc` children
stop too). The Docker images have no Python. The editor (CodeMirror, loaded only with the
panel) completes from `GET /api/script/api`, which is `script_api.py` run by the server's
Python on the installed package; what is offered is decided in `web/src/scriptComplete.ts`
from the script's text alone (nothing is executed), and `python/tests/test_script_api.py`
holds the shape the two sides share.

**Load once, run many.** `srtc worker` (`src/worker.rs`, `docs/user-manual.md` §4.5)
stays running with `SRTC_LIBRARY_CACHE` on and runs the commands sent to it as JSON
lines, each answered with the exit status a separate `srtc` would have had; Python uses
it through `Engine(keep_loaded=True)` / `SRTC_KEEP_LOADED=1` (off by default; replaced
when the binary, the custom materials or an `SRTC_*` variable changes; `data` commands
never go through it). The multigroup cache is per material
(`MultigroupData::load_only`, which `mc3d` and `detector-report` use to read only the
geometry's materials plus Al). Statics read once per process (material catalogue,
`SRTC_*` knobs, warn-once messages) are NOT refreshed between a worker's requests.

### Heavy-ion (GCR) environments

Read in **two formats, detected from file content**: OLTARIS BON2020 and CREME96
(`src/io/hi_env.rs`). A CREME96 flux is per m²·s·sr·(MeV/nuc) and picks up a ~108.6×
conversion to SRTC's per-cm²-per-day convention — always reported (`flux_note`), never
assumed silently. CREME96 tabulates per element, so each Z transports as its most
abundant isotope.

Ions are cut at **10 MeV/nucleon** by default (`TRANSPORT ION_EMIN_MEV_PER_NUCLEON`,
CREME96's convention): below it an ion is neither transported nor scored into a LET
spectrum, because its residual range is microscopic while its LET is at the very top of
the spectrum — exactly where SEE rate integrals are most sensitive. Applies to A ≥ 2;
protons keep `EMIN_MEV`, since a 10 MeV proton cut would discard most shallow dose.

`dose-depth-curve --hi-environment` transports them on the *same* depth ladder as the
proton/electron sources and folds the results into the *same* curve file — a `heavy_ion`
dose column inside the total, plus `# HI` (per-species summary) and `# LET` (silicon LET
spectrum vs depth) sections. The raytrace's own dose is always the per-material
deterministic transport (`docs/RAYTRACE_DETERMINISTIC.md`); a curve is only its
`curve_dose_rad_day` cross-check. `hi-depth-sweep` remains for the standalone per-species CSV bundle; both share
`raytrace::compute_hi_depth`.

### Input formats

`srtc run` accepts either TOML (`[...]` leading char or `.toml` extension) or NOVICE-style `.deck` files. Paths in `spectrum_csv` and `data_dir` are resolved relative to the config file.

`srtc-cad import` also reads IGES (`.igs` / `.iges`, by extension): one part per solid or sewn shell, with subfigures (308/408) read as shared parts and a tree; a file without them is flat (`examples/step/README.md`). STEP-imported parts (via `srtc-cad import`) enter MCNP-subset geometry through the `MESH file=<geometry.h5> [part=…] [scale=…]` surface card (negative sense = inside; loading needs the `geometry/mesh_hdf5` feature, on via `geometry_3d`). See `examples/step/README.md` and `docs/STEP_IMPORT_PLAN.md`.

## Key validation commands

All `compare-*` subcommands except `compare-oltaris`, `compare-shield2dose`, `compare-all`, and `compare-slab-geometries` require `--features geometry_3d`.

```bash
./target/release/srtc compare-oltaris --histories 100000 --seed 1
./target/release/srtc compare-forward-1d-3d --histories 100000 --seed 1 --jobs 48
./target/release/srtc compare-transport-modes --histories 100000 --seed 1 --jobs 48
./target/release/srtc compare-phits --output tests/comparisons/phits
```

Output artifacts go under `tests/comparisons/` (gitignored except baselines in `tests/comparisons/README.md`).

## Active development context

Work branches off `main` (every older branch is merged and deleted). Current focus: the
production adjoint's photon-carried electron dose — making the `SRTC_ADJ_BREMS_MESH`
estimator converge without hand-tuned resolution or tens of GB (voxel size as a length,
shared `f32` tallies, the viewer path; `docs/ELECTRON_ADJOINT_CHMS_LOG.md` M14). See `docs/VALIDATION_REFERENCE.md` §7 for the master open-items table and `PHYSICS_TRANSITION.md` for R1–R7 remaining feature gaps.

Notable known gaps (not regressions):
- AE9 electron adjoint 3D, deep (brems-carried) dose: **production** adjoint runs
  (`srtc mc3d`, surface coupling, viewer) use the analog photon chain, which under-reads
  the PHOTON-carried dose: about half of a forward run through `srtc mc3d` on Al (log M14;
  10 mm Al sphere total 0.085 rad/day against Shield2Dose 0.136), and far less under the
  sphere harness's population sampling (0.27–0.30 of Geant4 at 10 mm Al, 0.07 at 10 mm Fe,
  with the harness's own fix switched off). The sphere
  validation harness fixes it with a two-step estimator
  (`spherical_run::brems_skin_adjoint_dose`, log M12: adjoint photon dose 0.77–0.84 of
  forward; Fe 10 mm 1.38–1.49 of Geant4, Al 10 mm 1.37–1.69 of an uncertified Geant4
  adjoint row). Production can opt in with `SRTC_ADJ_BREMS_MESH=1` (mesh form,
  `mc3d/brems_mesh.rs`, log M13–M14: through `srtc mc3d` on an electronics-box deck the
  photon-carried dose is 0.93–1.00 of a forward run where the analog chain gives 0.5, but
  only with `SRTC_ADJ_BREMS_MESH_BINS` raised until voxels are ~1 mm — the default over-reads
  10–25% there, and a fine mesh costs tens of GB). **Update 2026-11-28:** much of the
  analog-chain under-read was the adjoint forced-conversion daughter taking the
  post-capture weight; with it pre-capture (`SRTC_ADJ_CONV_PRECAPTURE`, default on) the
  analog chain reads 0.95 / 0.90 of the two-step mesh at Al 5 / 10 mm and 0.72 / 0.68 at
  Fe 2 / 10 mm (probe, not gated); with adjoint photons banking that conversion along the
  flight (`SRTC_ADJ_TL_CONV`, default on, log M16) it reads 0.92 / 0.97 and 0.89 / 0.91
  ± ~0.1 and is no longer one-seed dominated (Al 10 mm γ FOM ×77 at unchanged cost). The same day fixed three forward 3D e/γ bugs
  (`tests/photon_electron_production_3d.rs`, `docs/ADJOINT_FIX_STRATEGY.md` Phase 7):
  photon→electron production at Compton's rate only, photon E−E′ deposited locally on top
  of the banked electrons, and the electron step dose scoring S(E_after)·ρ·ℓ. The FORWARD 3D
  AE9 electron dose (solid-sphere convention, seeds 1–4) reads 0.95–1.08 of Geant4 at 0.5–5 mm Al
  (was 1.04–1.15) and 0.98 / 1.01 / 0.93 at Fe 0.5 / 1 / 2 mm (gated:
  `reference_fe_w_forward_3d`); deep photon-carried Fe reads high (10 mm 1.76 ± 0.49, matching the
  adjoint's 1.38–1.49 direction) and W 0.5 / 1 mm reads 1.18 / 1.43 (log M15). **2026-12-21 (issue #101):**
  the tungsten excess was photon-carried — photo-electrons left with the photon's full
  energy; they now leave with it less the subshell binding energy (evaluated MF23
  MT534–572; binding energy deposited on the spot, `photoelectric_binding` in the library).
  Ball adjoint vs Geant4 shell rows W 0.5 / 1 / 2 / 5 mm 1.34 / 1.62 / 1.17 / 1.09 →
  1.18 / 1.28 / 1.14 / 1.06; photon lines through a 0.2 mm W wall 3.6× → 1.7× at 150 keV
  (1.19 since 2026-12-29) and 1.38 → 1.02 at 300 keV (`photon_wall_electrons_3d`)
- Production point adjoint, trapped electrons behind thick shields (2026-12-25, issue #114):
  the dose response is a finite detector's (`mc3d/finite_detector.rs`, size =
  `detector_areal_g_cm2`): photons score only what they deposit inside it, arriving electrons
  what they leave. NOT a kerma, which counted photon-made electrons twice (2–2.5× Geant4
  behind Fe). Against Geant4 with 100 µm of Si (`reference/thin_detector_ae9.csv`) and with the
  ball of `shell_ae9`: `adjoint_electron_deep_dose`. The spherical harnesses, the raytrace and
  the 1D still use kerma / `min(S·t, E)`, so they differ from it behind Fe and W. Open: a ball
  touching a W wall reads 1.37 (a point cannot stand for it)
- Angles (2026-12-25, issues #38 #44 #117): collisions keep their stored mean cosine
  (`sample_mu_from_moments`), protons scatter by Highland like the light ions. Compare single
  histories with Geant4: `scripts/single_history_physics.py`. No nuclear elastic scattering in 3D
- Open-issue round (2026-12-29, `docs/VALIDATION.md` §"The 2026-12-29 round of fixes"):
  electron CH-MS runs to 10 keV with a random hinge and a per-step soft/hard boundary, and
  hard scatters do not count toward the collision cap; neutrons carry a place within the group
  (`neutron_fine_total`, 64 bins, exact transpose, #31); K/L fluorescence photons (#28); a 3D
  cell transports at its card's density (`mc3d_cell_density`, #39). Knock-ons
  (`SRTC_ELECTRON_DELTA=1`) work but stay off (about 3× the time, no adjoint counterpart).
  Open: raytrace W 1–2 mm / PE 20–50 mm (#79)
- Electron scattering and proton angles (2026-12-30, #142 #44): CH-MS takes strength and
  angles from partial-wave cross sections (`src/mc3d/elastic_partial_wave.csv`), with recoil
  off atomic electrons, and the strength grows along the step as the electron slows
  (`strength_growth`). For 0.3–2 MeV electrons compare with Geant4 single scattering
  (`mono_e1_ss`, `mono_e2_ss`: 0.97–1.06): `FTFP_BERT_EMZ` reads up to 11% high there. Reaction
  products above 200 MeV leave at Geant4's mean angle per energy (`hadron_he/cosines.csv`), and
  protons a reaction leaves in the same or the next group are collisions (`proton_near` in the
  library), not slowing down. Open: neutrons above 100 MeV straight ahead of 1 GeV protons
  1.41 (Al) / 1.24 (W) of Geant4 — a mean angle cannot hold their shape; AE9 electrons
  behind 1 mm Fe 1.09 in the adjoint (0.99 before, probably cancelling errors; log M19)
- Deterministic raytrace electrons (2026-12-12, issue #79): the march is straight-ahead
  (no scattering), which alone reads 1.1–11× Geant4 at 0.2–3 mm and 5–44× deeper.
  `srtc raytrace` now applies the 1D `Spherical4Pi` exit correction per ray
  (`DeterministicEngine::with_exit_geometry`; source electrons weighted by the path's
  electron transmission at their exit energy, photons × 0.35, photon-made electrons in the
  electron SPECTRUM but not the dose, because the photon response is already the kerma). Against Geant4 under AE9:
  point rows 0.82–1.07 (15 rows, gated), deep Al 8 mm 1.32, Fe/Cu 5–10 mm 0.97–1.05, W
  5/10 mm 0.81/0.93. Pinned open: W 1/2 mm 0.40/0.53 (high-Z wall electrons unseen by a kerma response), PE
  20/50 mm 2.00/1.85 (end-of-range source electrons, 10–30 keV photons). Walls behind a gap
  (2026-12-22): the correction takes each ray's standoff (`path::standoff`), fitted to
  `reference/cavity_ae9`, 0.84–1.21 (was 1.16–4.28; the 1D curve is still a solid ball). The
  adjoint takes no exit correction (`shield_mm` is ignored in adjoint runs). `DeterministicEngine::build`
  alone is still straight-ahead (parity tests); `SRTC_RAYTRACE_STRAIGHT_AHEAD=1` for
  diagnosis. The old "20× deep-electron adjoint deficit" on the Al/Fe/W multilayer was the
  straight-ahead engine, not the adjoint (`docs/RAYTRACE_DETERMINISTIC.md`)
- Shield2Dose reads high, not SRTC low: its export is `Spherical4pi` / Silicon (a detector
  behind exactly R, like the 1D), yet it sits 9–11% above the shell-geometry Geant4 AP9 rows
  and 18–49% above the shell AE9 rows (it tracks the embedded-ball "solid" rows), while
  OLTARIS agrees with Geant4 to 1–4%. The 1D/S2D proton band 0.87–0.92 is mostly that.
  Against OLTARIS with a matched input the 1D reads 1.00 at 0.1 g/cm² (`oltaris_3way`)
- Geant4 sphere references come in two conventions (2026-11-28): "solid" (Si ball of radius
  max(0.1 mm, R/10) INSIDE the R sphere, behind R − r_det — `fe_w_curves/`,
  `ae9_electron/`) and "shell" (R of shield outside the ball — `shell_ap9/`, `shell_ae9/`,
  `ap9_proton_deep` shell rows). 1D `Spherical4Pi`, the 3D point adjoint and OLTARIS score
  behind R → compare with shell rows; the 3D forward/surface-coupled harnesses model the
  embedded ball → solid rows. The old solid AP9 Fe/W rows were also 2×10⁵-event noise
  (±25%); with shell rows 1D Fe/W/Cu protons read 0.92–1.00
- Plasma under micrometres of Al (2026-12-12): the repo carries the ECSS-E-ST-10-04C worst-case
  GEO bi-Maxwellian (`test_spectrums/geo_worst_case_plasma_*.csv`) and a Geant4 reference for
  it (`reference/thin_al_dose/thin_al_plasma.csv`), gated in `dose_depth_thin_shield`. Protons
  agree at 0.1–2 µm (raytrace 0.99–1.03, 1D 1.04–1.08, adjoint 0.92–1.16). Electrons read HIGH
  and are pinned: raytrace 1.11 at 1 µm → 1.27 at 10 → 2.26 at 100 → 3.86 at 200 µm (1D the
  same or worse), adjoint 0.8–1.0 to 100 µm (1.1–1.8 before 2026-12-29). The 1D and raytrace legs need the ball's slant paths folded
  in (`shell_paths_um`); a point behind the shell thickness reads plasma protons 1.3–3.7× high
  (`docs/PLASMA_SPECTRA.md`)
- Flat thin sheets (2026-12-12): no geometry artefact in a 5 cm × 5 cm × 1 µm sheet
  (`thin_slab_point_detector`: `srtc raytrace` within 0.2% of the closed form, point adjoint
  within 1–3% of it, 11% for AP9). Against the Geant4 FINITE-SLAB reference
  (`thin_al_slab.csv`, sheet over 10 µm Si, one-sided field) the raytrace protons agree
  (0.90–1.03) and electrons are pinned high, more than behind a shell (AE9 1.14 / 1.40 / 1.36
  at 10 µm / 100 µm / 1 mm; plasma 3.0 at 100 µm). A point detector's fixed chord over-reads
  particles that STOP in a flat detector (plasma protons 1.1–1.6×); `RAYTRACE
  DETECTOR_NORMAL_X/Y/Z` declares a flat detector (each ray crosses thickness / |cos|; gated
  through the CLI, plasma protons 0.98–1.03; raytrace only, not the adjoint or the viewer).
  The 1D `infinite_slab` mode dropped every history steeper than 60° and ignored the detector
  slant until 2026-12-12 (0.38 of a closed form); now 0.99, and 0.90–1.07 of that reference
  for protons. Its source is the one-sided current (¼ of an omnidirectional fluence), which
  `srtc run` does not apply
- Electron 1D `Spherical4Pi` (2026-12-01): the correction ramp has a material term (the
  shield's scattering charge Z_s = Σ w Z(Z+1)/A ÷ Σ w Z/A − 1) and is fitted to the Geant4
  POINT rows (`reference/point_ae9/`: shell geometry, the dose at the centre — what a point
  engine computes; single scattering since 2027-01-01, the `FTFP_BERT_EMZ` rows before read
  up to 1.3 high in balls that small). PE / Al / Fe / Cu / W at 0.2–3 mm read 0.88–1.14
  (gated, `point_e_1d_matches_geant4_point_rows`). It is a fit to single materials: behind
  layers of light and heavy materials the 1D and the raytrace read 0.67–1.8 of Geant4
  (`reference/layered_ae9`, pinned in `layered_shields`) and warn
  (`geometry::common::is_mixed_shield`), while the 3D adjoint reads 0.96–1.21. Do not add
  constants for that; the remedy is real scattering, layer by layer.
  Against the r ≥ 0.1 mm BALL shell rows it reads 0.94–1.69 (pinned) and
  vs Shield2Dose 0.79 / 0.77 / 1.09 at Al 1 / 2 / 4 mm (no point row past 3 mm). Radiation
  lengths are composition-derived (`materials::ElectronConstants`), not from the
  atom-averaged `effective_z` (PE X₀ was 66 g/cm² for 44.8). The 3D point ADJOINT reads
  Fe/Cu ~1.3 and W 0.5 mm 2.45 of the ball rows but 0.88 of the Fe 0.5 mm point row (log M17).
  Deep PE 20 / 50 mm 1D photon dose in a thick (mean-chord) slab reads 0.83 / 0.68 (pinned
  known-low; 0.63 / 0.56 before 2026-12-02, when the electron step's bremsstrahlung share
  became each material's own radiative / total stopping instead of the 800 rule at the
  atom-averaged Z, `tests/electron_radiative_split.rs`)
- 1D forward vs OLTARIS (primary reference, same input and geometry): 1.01–1.03 to 5 g/cm²,
  1.04 / 1.06 / 1.07 at 10 / 20 / 50, 1–3% above Geant4 (`tests/comparisons/oltaris_3way`).
  The deep-proton deficit (0.50 at 100 g/cm²) was the 1D engine's above-200 MeV fallback;
  fixed 2026-11-28 by Geant4 p/n tables (`data/reference/hadron_he`). Ions likewise use
  Geant4 tables (`data/reference/ion_frag`); GCR light fragments still 0.4–0.7 of OLTARIS
  at 20 g/cm², and the deterministic raytrace engine discards ion reaction products
- Light ions in the 3D stack (α / ³He since 2026-11-28, d / t schema 3 the same day): R80
  within 1% of CSDA and of the 1D MC (`tests/helium_3d.rs`), Highland deflection within 1%,
  z > 2 sources refused. Open: the distal tail behind a 400 MeV alpha Bragg peak is ~0.66
  of the 1D's (was 0.1–0.3 without d / t blocks); product angles are a kinematic
  approximation (the ion tables have none). The 3D ADJOINT's light-ion dose is a 1D
  curve + sector fold, not transport: Al-equivalent by total g/cm² (not material-aware),
  light-ion reaction products only as far as the 1D engine transports them, no light-ion
  flux/spectra; against forward 3D (`alpha_curve_sector_vs_forward_3d`, 80–600 MeV alpha
  band) it reads 0.953 / 1.136 at 1 / 5 mm Al (pinned; the 5 mm excess is open). Every adjoint omits the dose of light ions made by protons (+1.2% forward on a
  100 MeV proton cell); light ions have no reactions below 10 MeV/n; neutrons make
  light ions from 20 MeV up (MF6 MT5, since 2026-12-28, issue #32), not below ((n,α),
  (n,d), (n,t) as their own MTs, B-10 and Li-6 capture among them)
- Deep proton dose: against shell-geometry Geant4 with a mean-chord Si detector the 3D adjoint
  reads 0.96 / 0.95 / 1.04 and the 1D 0.97 / 0.96 / 1.09 at 100 / 200 / 300 mm Al
  (`reference_deep_proton`, 300 mm now gated). The former 300 mm "p→n→p excess" (1.64) and
  the 1D deficit were a 0.43 mm Si slab compared with a 30 mm-radius embedded Si ball

To grep open work: `rg 'TODO|FIXME|R[0-9]' src/mc3d src/adjoint srtc-data/src/multigroup`
