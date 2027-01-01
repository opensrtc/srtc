# SRTC Web Viewer — User Guide

The SRTC web viewer is a browser front-end for the whole SRTC workflow: build and
edit CSG geometry in 3D, define the source environment, and launch **raytrace** and
**adjoint Monte Carlo** calculations — all from a tabbed side menu. The written
deck/config is always the **source of truth**: every run assembles a real SRTC deck
and executes the `srtc` binary.

- **Backend** — `crates/viewer-server` (Rust, axum). Depends only on the `geometry`
  crate (no HDF5), and runs physics by **subprocessing `srtc`**.
- **Frontend** — `web/` (React + react-three-fiber + Vite).

---

## 0. Quick start (worked example)

On first load the viewer opens its **default geometry**:
`examples/viewer/al1mm_si_detector.mcnp` — a **1 mm aluminium spherical shell** with a
**silicon point detector at the centre** (the canonical "dose behind 1 mm Al to a Si
detector" setup). Walk through it to learn the workflow:

1. **Geometry tab** — the **Geometry tree** shows the loaded deck under **deck geometry**:
   `cell_10 (void)` (the cavity) and `cell_20 (m182)` (the 1 mm Al shell). The
   **detectors** section lists `★ FC1 (point)` at the centre. Click any of them to
   highlight it in 3D.
2. **Environment tab** — the default AP9 proton / AE9 electron 350 km spectra are
   already loaded and plotted.
3. **Run ▸ Raytrace** — tick the **FC1** detector. **Run raytrace**: it casts rays from the point
   detector out through the shell — every ray traverses **0.27 g/cm² = exactly 1 mm Al**
   — and reports a **dose** (≈0.05 Gy/day for the default proton environment). This is
   a **point-detector** calculation end to end.
4. Assign the detector a **Silicon** dose response via its dropdown in the tree (or the
   raytrace detector material) to score dose-to-silicon.

To build your own: add shells/detectors from the Geometry tab, or **Load path** /
**Upload deck** a different `.mcnp`.

---

## 1. Running the viewer

There are two ways to run it, and they are **not interchangeable**:

| | Command | Port | Work dir |
|---|---|---|---|
| **Shared server** (everyone on the network) | `scripts/deploy.sh` | 8080 | `srtc-work` volume |
| **Private dev instance** (you, on your own checkout) | `scripts/restart_viewer.sh` | 8081 | `work-dev/` |

Keeping them on separate ports and separate state is deliberate. A native process
and a container sharing one work directory is how `work/step/` ended up owned by
root and unwritable by the next run — and how a viewer once served a two-day-old
binary while its rebuilt replacement sat on disk. Do not override
`SRTC_PORT`/`SRTC_WORK_DIR` to point the dev instance at the deployed values.

### Shared server (the deployment path)
```bash
# one-time: build the physics data on the host, load it into the shared volume
cargo build --release --features geometry_3d
docker compose --profile init up data-init

scripts/deploy.sh          # build + start + wait for healthy
scripts/deploy.sh --pull   # git pull first
scripts/deploy.sh --down   # stop (volumes preserved)
```
Frontend and backend go up and down together, `restart: unless-stopped` brings
them back after a host reboot, and the deployed commit is stamped into the image
and reported by `/api/health`. Nothing needs restarting by hand.

### Local dev (hot reload)
```bash
# terminal 1 — backend API on :8080
cargo run -p viewer-server --bin srtc-viewer -- --port 8080
# terminal 2 — Vite dev server on :5173 (proxies /api → :8080)
cd web && npm install && npm run dev        # open http://localhost:5173
```
To run calculations you also need the `srtc` binary built with the 3D feature:
```bash
cargo build --release --features geometry_3d --bin srtc
```

### Served build (single process)
```bash
cd web && npm install && npm run build && cd ..
cargo run -p viewer-server --bin srtc-viewer -- --web-dir web/dist   # http://localhost:8080
```

### Restart your dev instance
`scripts/restart_viewer.sh` stops any `srtc-viewer` **owned by you** (it never
touches the containerised backend, which runs as uid 10001), rebuilds the release
binary, and relaunches it in the background from the repo root (logs →
`$TMPDIR/srtc-viewer.log`):
```bash
scripts/restart_viewer.sh            # rebuild binary + restart on :8081, work-dev/
scripts/restart_viewer.sh --web      # also rebuild the frontend (web/dist)
scripts/restart_viewer.sh --no-build # just restart the existing binary
```

### Docker Compose directly
`scripts/deploy.sh` wraps this and is what you should normally use — it also stamps
the build commit, which a bare `docker compose up` leaves as `unknown`:
```bash
docker compose --profile init up data-init   # one-time data load
docker compose up --build                    # open http://localhost:8080
```
See [WEB_GUI_3D_PLAN.md](WEB_GUI_3D_PLAN.md) for the container/Kubernetes/AWS design.

### Knowing which build is running
`/api/health` reports `version`, `git_commit` and `built_at`, the viewer logs the
same line at startup, and the UI shows the commit bottom-right. If the backend's
commit changes while a tab is open, that tab shows a "server was updated — reload"
banner: `index.html` is served `no-store` and Vite's assets are fingerprinted, so a
plain reload is always sufficient to get the matching frontend.
```bash
curl -s http://localhost:8080/api/health
# {"built_at":"2026-08-01T14:36:13Z","git_commit":"dee653dd1c96",...,"version":"0.1.0"}
```

### Physics-data version checking
The cross-section libraries live in a volume loaded independently of the image, so
nothing about a successful deploy implies they match the code reading them — and a
mismatch produces plausible-looking dose, not an error. `srtc data build-multigroup`
and `srtc data process-run` therefore stamp every library they write with
`data_version.toml`, a digest of the cross-section sources
(`scripts/data_version.sh`: `srtc-data/src`, `data/manifests`, `data/compendium`,
`data/reference/isotopes.csv` and the committed `data/reference/{stopping,hadron_he,ion_frag}`
databases — the same set `ci_run_tests.sh` guards staleness with).
The backend bakes in the digest it expects and compares:

| `data_status` | Meaning | Effect |
|---|---|---|
| `current` | Stamp matches the server's build | Normal operation |
| `stale` | Libraries built from other cross-section sources | **Physics jobs refused (409)**; red banner in the UI; `deploy.sh` exits non-zero |
| `unstamped` | No `data_version.toml` — built before stamping existed | Allowed, reported; rebuild to stamp |
| `unknown` | Server built without the source tree | Nothing to compare |

A stale volume does **not** fail the container healthcheck. That would stop the
frontend starting (`depends_on: service_healthy`) and take the whole GUI down —
geometry editing, STEP import and deck authoring are unaffected by stale cross
sections, so the block is applied where the physics actually happens.

To clear a stale state, rebuild and reload:
```bash
srtc data build-multigroup --materials Al,Si,Iron,Tungsten --out data/processed/jendl-5
docker compose --profile init up data-init      # copies the stamp into the volume
```
Building a material from the viewer rewrites the library in place and re-stamps it, so
it also clears the state without a redeploy.

### LAN access
The server binds `0.0.0.0` by default and prints its LAN URL on startup
(`http://<server-ip>:8080`). Restrict to localhost with `--host 127.0.0.1`. If a
remote machine can't reach it, open the port in the host firewall
(`sudo ufw allow 8080/tcp`).

### Configuration (env vars / flags)
| Env var | Flag | Default | Purpose |
|---|---|---|---|
| `SRTC_VIEWER_HOST`*/ `--host` | `--host` | `0.0.0.0` | Bind address |
| — | `--port` | `8080` | Port |
| `SRTC_WEB_DIR` | `--web-dir` | — | Serve a built frontend |
| `SRTC_WORK_DIR` | `--work-dir` | `work` | Job scratch/outputs (a volume in containers) |
| `SRTC_BIN` | `--srtc-bin` | `target/release/srtc` | Path to the `srtc` binary |
| `SRTC_DATA_DIR` | `--data-dir` | `data/processed/jendl-5` | Physics data for adjoint MC |
| `SRTC_CURVES_DIR` | `--curves-dir` | `examples/raytrace/curves` | Dose-depth curves |
| `SRTC_MATERIALS_CSV` | `--materials-csv` | `data/compendium/materials.csv` | Material registry |
| `SRTC_DEFAULT_PROTON_CSV` / `SRTC_DEFAULT_ELECTRON_CSV` | | AP9/AE9 350 km | Default Environment spectra |
| `SRTC_HI_ENV_DIR` | `--hi-env-dir` | `test_spectrums/oltaris_bon2020_hi/spectrums` | Heavy-ion (BON2020) environment files |
| `SRTC_DEFAULT_HI_ENV` | `--default-hi-env` | `hi_flux_boundary.dat` | Heavy-ion environment loaded on startup |
| `SRTC_SCRIPT_CONSOLE` | `--script-console` | `local` | Who may run Python scripts (§7c): `local`, `on` or `off` |
| `SRTC_PYTHON` | `--python` | `python3` | The Python that runs them |
| `SRTC_SCRIPT_TIMEOUT_S` | `--script-timeout-s` | `86400` | Stop a script after this long (0: no limit) |
| `VITE_API_BASE` (frontend build) | | `""` (same-origin) | Point the UI at a remote backend |

---

## 2. The 3D view

- **Orbit**: drag. **Zoom**: scroll. **Pan**: right-drag.
- **View toolbar** (top-left): `XY` / `XZ` / `YZ` snap to axis-aligned views; `⟳ Reset`
  frames the whole model (isometric).
- **Axis gizmo** (bottom-right): shows orientation; click an axis to snap.
- Geometry is meshed **on the backend** to match transport truth exactly: macrobodies
  (`RPP`/`RCC`/`SPH`) and spheres render as crisp primitives; complex/hollow CSG is
  voxel-meshed (blocky is expected — it reflects the sampling resolution).

### Selecting geometry and the context popup
Click any cell to select it. A **context popup** opens at the cursor with:
- **Cell/shape name, material, density**.
- **Visibility**: `solid` · `wireframe` · `hidden` — set per geometry so you can see
  inside assemblies (e.g. wireframe the outer shell to view interior cells).
- **Assign material** (GUI-built shapes only): pick any SRTC material; the shape's
  material id + density update and the deck/runs follow. Base-deck cells show their
  material read-only (edit the deck to change those).

The bottom-right **info panel** mirrors the current selection. Detectors render as
markers (point detectors) or highlight their region (volume detectors); click a point
detector to select it.

---

## 3. Geometry tab

### Add geometry
Build a primitive with the **Add geometry** form:
- **Rect. prism** (`RPP`), **Disc/Cyl** (`RCC`), **Sphere** (`SPH`).
- **Coordinates**: box/sphere use a centre; cylinder uses a base point + axis vector.
- **wall (0 = solid)**: a non-zero wall makes the shape **hollow** (a boolean subtract
  of an inner body) — a shell/tube.
- **material + density**: a searchable select over the full material compendium
  (~411 entries) — type to filter by name; picking a material fills its density
  (editable after). Each entry shows a fidelity badge:
  - `prebuilt` — tabulated hadronic physics (run_materials.txt);
  - `adjoint` — present in `multigroup_coupled.h5`, usable by the 3D adjoint;
  - `not built` — in neither library layer: a run on it asks to build it first
    (see [Building physics data](#building-physics-data));
  - `user` — a material you defined (see below).

  **Any compendium material can be used in a run**, once its physics data is built.
  The rebuild **preserves the installed energy mesh** (reconstructed from the library's
  stored group bounds), so adding a material never regrids the ones already there.

  Before this, a material missing from the library was silently transported with
  the *default* material's cross sections (`MultigroupXs::matrices` falls back to
  `materials[0]`) — an argon sphere ran as aluminium.
- **Void (empty space)**, first in the list, makes the part empty on purpose, such as a hole
  through a solid. It shows as `void` in the navigator, and the run tabs warn that the run
  will cross it as empty space. A part with neither a material nor Void shows `none`, and no
  run starts until it has one: the server refuses it too.
- **+ Add to `<group>`** adds the shape into the currently selected tree group.

### User-defined materials (periodic-table builder)

Every material select has a pinned **＋ New material…** row that opens the builder:
click elements on the periodic table, set each one's **atom %** (normalized on
save; the live `wt%` preview shows the conversion), then a name and bulk density.
Saved materials get ids ≥ 411, live in `user_materials.csv` /
`user_material_elements.csv` in the server work dir, and appear in every select
with a `user` badge. The dialog also lists your materials for deletion.

Elements greyed out in the table have no nuclear data in SRTC (neodymium, samarium,
rhodium, hafnium, rhenium and most other rare earths among them), so a material that
contains one cannot be built or saved. A few others (Ne, La, Ce, Eu, Gd, Pt, Th) have none
for **proton reactions**: protons slow down in them, but their nuclear reactions on those
elements are left out. The builder and the run tabs say so.

Like any material it needs its physics data built before a run can use it. The library
records the density and composition it was built from: a material that takes over a deleted
one's number is built afresh, not run on the old data.

### Building physics data

No run starts on a material the server's physics library has not been built for. Press Run
and a dialog lists what is missing and which parts use it:

- **Build and run** builds it and then starts the run you asked for.
- **Build only** builds it; the run is not started.
- **Cancel** does neither.

A build usually takes several minutes for each material and is done once: the data goes into
the library every run on this server uses. The dialog shows the step, the time and the log.
Hiding it leaves the build going, and a run pressed meanwhile starts by itself when the build
is done. A failed build shows its reason and starts nothing.

Picking a material that is not built shows a notice with **Build now**, to do it ahead of the
run. Nothing is built unless you ask.

A server that cannot build (a Docker install carries the library read-only, without the raw
nuclear data) says so and gives the command to run on a machine that can.

A user material's **stopping power is built from its elemental composition** out of
the same Geant4 ICRU 49 / PSTAR / ASTAR / ESTAR element tables every compendium
material comes from (`data/reference/stopping`): Bragg additivity for protons and
alphas, and the ESTAR compound method (its own mean excitation energy and density
effect) for electron collision stopping (`srtc-data/src/stopping_db.rs`; agreement
with the directly tabulated compendium materials is checked by
`user_path_matches_the_compendium`). This replaced an analytic Bethe synthesis that
read sub-MeV protons 45–82% low; `srtc-data/tests/bragg_stopping.rs` still pins that
older model, which no library is built from any more.

The Adjoint tab flags any run that uses a synthesized material so the provenance is
visible in the results, not just in the build log.

### Geometry hierarchy tree (CAD-style)
The tree opens with a read-only **deck geometry** section listing the cells parsed from
the loaded input deck (e.g. `cell_10 (void)`, `cell_20 (m182)`) — so the hierarchy
reflects the **whole** geometry, not just GUI-authored shapes. Click a deck cell with the
**▧** icon to highlight it in 3D. GUI shapes you add live below it under the **model**
group.

The **Geometry tree** also organizes your shapes into nested **groups** (sub-assemblies):
- **Click a group** to make it the target for new shapes.
- **＋grp** adds a sub-group; **✕** removes a node.
- **Drag & drop** a shape or group **onto a group** to nest it (file-explorer style).
  A dropped item keeps its local coordinates, now **relative to the parent group**.
- **offset x/y/z** on a group translates *all* its descendants together — move a whole
  sub-assembly as one unit.
- **pos x/y/z** on a shape edits its position relative to its parent group.
- **Naming**: give a shape a **name** in the Add geometry form, or **double-click** any
  shape/group label in the tree to rename it — makes complex models easy to navigate.

Internally the tree is flattened to absolute geometry before it's sent to the backend,
so runs and saves always see resolved coordinates.

### Importing CAD (STEP / IGES) and leaving parts out

**Insert → Import STEP** uploads a `.step` / `.stp` / `.igs` / `.iges` file and converts
it. Each part is listed with what the import made of it:

| Mark | State | Meaning |
|---|---|---|
| ● | clean / healed | a closed solid (healed = repaired by sewing or hole filling) |
| ▲ | degraded | not watertight; tracked with tolerant winding-number containment |
| ▲ | fallback | unrepairable; replaced by its bounding box |
| ✕ | failed | no usable mesh — nothing to place |

**+ Add assembly** places every instance with its stored transform and frames the camera
on it. To keep a part out, press **✕** on its row, or **leave out all with issues** for
every degraded / fallback / failed part at once; the button then reads
`+ Add assembly (14 of 18)`. A failed part is always left out. **↺** puts a part back.

Parts arrive with **no material** and are drawn **amber** until one is assigned. (Before
this they were hidden along with the world void, so a new assembly was invisible and
every row in the navigator was struck through.) A run stays blocked while any part is
unassigned.

### Finding parts and acting on many at once

The filter bar above the part navigator narrows the tree to the parts that match, by any
combination of:

- **name** — text contained in the part name or its folder path, ignoring case
  (`bracket`, `rod-assembly/`); wrap it in slashes for a regular expression (`/^nut/`)
- **material** — any material in use, **void**, or **unassigned** (nothing picked yet)
- **state** — what the CAD import made of the part: with issues, imported OK, one
  specific state, or "not imported CAD" for boxes, spheres and cylinders
- **visibility** — shown or hidden

**select** turns the match into a selection. A selection can also be built by hand:
ctrl-click (cmd on macOS) toggles a row, shift-click extends from the last row clicked,
ctrl-click on a folder adds everything in it, and ctrl- or shift-click on a part in the
3D view toggles that part. With more than one part selected, the box under the tree acts
on all of them:

| Action | Effect |
|---|---|
| material | assign to every selected part (one scene rebuild, however many parts) |
| tint / reset | colour them, or return to the material colours |
| hide / show | visibility in the 3D view only; the geometry is unchanged |
| only these | show the selection and hide every other part |
| to folder | move them into a new folder, each staying where it is in space |
| remove | delete them from the geometry (asks first) |

So "everything made of aluminium → hide" is: material filter → select → hide; and
"drop the parts the import could not close" is: state **with issues** → select → remove.

**3D picks these only** makes clicks in the 3D view pass through every part the filter
does not match, to reach a part buried inside others.

Clicking a part (in the tree or the 3D view) shows, in the details panel at the bottom
right, the CAD file and part it came from, the import state and any warnings, whether it
is watertight, its triangle count, volume, mass (once it has a material) and how many
times the import places it. A ▲ / ✕ mark on a tree row flags a part with issues.

While the scene is being rebuilt after an edit the navigator says **building scene…**;
only the position and dimension fields wait for it — material, tint and visibility stay
live.

### Detectors in the tree
Detectors appear at the bottom of the tree marked with a **★**. Click one to select it
(highlighted in 3D). Use its dropdown to **assign a dose-response material** — the
material whose response function converts the detector's flux to dose.
- **+ add** creates a **point detector** (emitted as an `FC<id> TYPE POINT x y z` card,
  so save/runs pick it up); edit its **x/y/z** inline and remove it with **✕**. Detectors
  that came from the loaded deck are read-only here.

**Point detectors are fully supported by the transport code.** Each `FC … TYPE POINT`
card becomes a real `PointDetector` in `srtc mc3d` (an MCNP-style next-event estimator
scoring fluence/dose) and is the origin the **Raytrace** tab casts rays from. So a point
detector at the centre of a shield gives a dose end to end — the default deck demonstrates
exactly this (Quick start, §0). Assign it a material to score dose in that material
(e.g. **Silicon**).

### Collapsing side panels
Every side-menu panel has a **▾/▸** header — click it to **minimize/expand** the panel,
so you can collapse menus you're done with while setting up a run.

### Overlapping parts
**Mass & overlaps ▸ Check mass & overlaps** lists every pair of parts that fill the same
space and how much they share. Only one part can fill it, so each pair has two buttons:
**Keep** the part that should be there, and the other is cut away where they meet. The
check runs again by itself. To have no overlap at all, move, resize or delete a part.

One rule settles every overlap, and the runs, the ray preview, the saved deck and the
mass all use it:
- **Two added or imported parts:** the one you keep; until you choose, the one higher in
  the geometry tree. The choice is saved with the project (`overlap_priority` on the
  shape) and can be undone by keeping the other part.
- **An added part over a cell of the loaded deck:** the added part replaces the cell, and
  the void around it, where it sits. The deck cell's card gets a `#<cell>` cut.
- **Two cells of the loaded deck:** the first one listed. Edit the deck to change it.
- **A shape used as a scoring volume** in a run always keeps its full volume.

The check samples random points, so a sliver much smaller than the model can be missed;
raise **samples** to look harder. Two parts of the same material and density give the same
dose whichever is kept. The panel also says when a part lies wholly inside the one kept
(it is then removed), and when an imported part's surface is not closed, in which case the
overlap may come from the import, not the design.

### Save deck
The **Save deck** panel writes the base deck **plus** your GUI geometry:
- **Save to server** writes to a path on the server (`out_path`).
- **Download** saves the deck to your machine.
Re-loading a saved deck reproduces the geometry exactly (shapes become real cells).

### Load geometry
Top bar: **Load path** (a server-side `.mcnp`/`.deck` path) or **Upload deck** (a local
file). Loading a new base keeps your GUI-added shapes layered on top.

---

## 4. Environment tab

Defines the **source spectra** that feed runs. On startup it loads default **AP9
proton** and **AE9 electron** 350 km LEO spectra.
- **Load CSV** replaces a species' spectrum from a two-column `energy,value` file (or an
  IRENE export for electrons). It opens the **import prompt** below rather than parsing
  silently.
- The inline **plot** shows both spectra log–log; **⤢ expand** opens a large viewer with
  labelled axes (**Energy [MeV]** vs **dN/dE**), a **differential ⇄ integral** toggle, and
  a **table** view (scientific notation) for reading exact values.
- The selected particle's spectrum is passed to the raytrace `SPECTRUM` card.

### Spectrum import prompt (units detected from the file, each one overridable)

Picking a file opens a dialog before anything is loaded, because every one of these
choices is a silent-wrong-answer if it is wrong.

The dialog first reads what the file says about itself, from its column header and
comment lines: `Flux (1/cm2/MeV/day)`, `cm-2 s-1 MeV-1`, `cm⁻² s⁻¹`, `per hour`,
`Integral Flux`, `Flux(>E)`, `Energy [keV]`. A stated time base makes it a flux on
that base; the word fluence with no time base makes it a fluence; a per-energy unit
or the word differential makes it differential. Failing the header, the words
flux, fluence, integral and differential in the file name are used. Each detection
is listed with the text it came from, the control it set is marked **(detected)**,
and anything the file does not state is listed as not stated and keeps the source's
previous setting. Change any control to overrule the file; **reset to detected**
puts them back.

Three things are flagged and not converted: values per steradian, values per m², and
an energy column in one unit with values per another. A file that says flux but
gives no time base is set to flux with a warning to set the time base.

| Control | Options | Why it matters |
|---|---|---|
| **column delimiter** | auto-detect, comma, tab, space, semicolon, any whitespace | A space-delimited export read as comma-delimited yields **zero** points and looks like an empty file. Auto-detect picks whichever delimiter parses the most rows. |
| **quantity** | fluence (already time-integrated) / flux (rate) | A flux is scaled to SRTC's per-day convention and its results are shown as the **total over the mission duration** (dose in rad), with the rate per day and in the flux's own time base (rad/s for a per-second flux) beside each dose; a fluence is a one-shot exposure, used as loaded, and its dose is **rad**. |
| **form** | differential (/cm²/MeV) / integral above each energy (/cm²) | An integral table read as differential is wrong by the bin width at every energy. |
| **energy unit** | eV, keV, MeV, GeV | The unit of the energy column and of the per-energy of a differential value; both are converted to MeV. A keV file read as MeV is wrong by 1000 in energy and in density. |
| **per N ⟨unit⟩** (flux only) | seconds, minutes, hours, days, months, years | Shown with the exact scale factor applied, e.g. `× 8.640e4 → /day`. A year is 365.25 days and a month a twelfth of it. |

The dialog shows the **first lines of the file as split** under the current delimiter,
the point count and energy span, and every line it could not use with the reason
(`only 1 column under this delimiter`, `non-numeric energy or value`, …). It then
plots the spectrum **as SRTC will read it**, so a wrong form or time base is visible
as a shifted curve before it is committed.

It **blocks** the load on: no usable rows, a single point (nothing to integrate over),
or an all-zero/negative spectrum. It **warns** (without blocking) on negative values,
duplicate energies, skipped lines, an energy range that looks like keV or eV rather
than MeV, and a form/monotonicity mismatch — values that *rise* with energy while
declared "integral above" mean the file is really differential.

The declared convention lives with the source, so a later change to it re-normalizes
the already-uploaded points; there is no need to re-upload.

### Heavy-ion (GCR) environment

Two formats are accepted, **detected from the file's content, not its name**:

| Format | Recognised by | Axis as written | Flux as written |
|---|---|---|---|
| OLTARIS **BON2020** | its `… array dimensions and data` header cards | MeV/amu | #/(cm²·day·EU\*) |
| **CREME96** | anything else | MeV/nucleon | #/(m²·s·sr·MeV/nuc) |

BON2020 already writes SRTC's per-cm²-per-day, omnidirectional convention, so the
only conversion is the per-nucleon energy axis. A CREME96 flux is a **directional
rate** — per steradian, per second, per m² — and reaching SRTC's units multiplies by
4π sr, by 1e-4 (m²→cm²) and by 86400 (s→day): a factor of ~108.6, which is exactly
the kind of thing that silently produces a two-orders-of-magnitude wrong dose if
guessed. So the units are read out of the file's own header when it states them,
defaulted to CREME96's standard when it does not, and the assumption is **printed in
the panel** rather than buried (`CREME96: #/(m²·s·sr·MeV/nuc) vs MeV/nucleon — ×1.0857e2
to #/(cm²·day·MeV) vs total MeV`). Force a reader with `srtc hi-environment --format
oltaris|creme96` if detection ever gets it wrong.

CREME96 files may be laid out either as **per-element blocks** (a `Z = 26` / `Fe` /
`Fe56` / `ION 26 56` header line, then `energy flux` rows, repeated) or as a **wide
table** (`Energy H He Li …` header, then one energy and one flux column per element).
Two-column data appearing before any species header is an error, not a guess. CREME96
tabulates per **element**, so each Z transports as its most abundant isotope (Z=26 →
Fe-56, Z=28 → Ni-58). `test_spectrums/creme96/format_example.flx` is a runnable layout
example — illustrative numbers, not a physics reference.

Below the NIEL controls, **environment file** lists the environment files
under `SRTC_HI_ENV_DIR`, grouped into **Uploaded** and **Shipped**. On startup the
panel loads `SRTC_DEFAULT_HI_ENV` (the BON2020 **boundary** flux — free-space GCR),
so heavy ions arrive populated like the AP9/AE9 proton and electron spectra rather
than needing a selection first. The `hi_Flux_*gcm2` files in the same directory are
already-transported spectra behind aluminium; using one as a source double-counts
that shielding.

**Load file** uploads your own `.dat`/`.txt` (BON2020) or `.flx`/`.txt` (CREME96),
which is then selected and parsed. Uploads land in `<work_dir>/hi_env/uploads/` (a
volume in containers) and shadow a shipped file of the same name. Unlike the
proton/electron **Load CSV** buttons — two-column files the browser parses itself —
a multi-species environment file's reader lives in srtc-rs, so the bytes go to the
server first.

Selecting a file parses it server-side (`srtc hi-environment`) into per-species
spectra — 28 species for the shipped boundary file — with energies converted from
the file's per-nucleon axis to **total MeV per ion**.

The parse is cached by (file, mtime, LET) for the session, so re-selecting an
environment is instant, and the LET evaluation loads **only** `em_stopping.h5`
(~5 MB) rather than the whole library set (~180 MB, almost all of it `hadronic.h5`) —
LET is dE/dx and nothing else. Measured on the shipped boundary file: 0.70 s →
0.16 s cold, 0.01 s cached. If a load is still slow, the time is I/O on the
physics volume or an emulated-architecture container, not the parse — check
`docs/DEPLOY_DOCKER.md` before looking anywhere else.

- **species (n/m) ▾** opens a checkbox dropdown, one row per species with its
  integral flux, plus an all/none toggle. H, He, C, O, Si and Fe are on by
  default; the rest stay available rather than crowding a 28-series plot.
- **⤢ inspect spectra** opens the large viewer — the practical way to read 28
  curves, and where every control that decides *what* is plotted now lives:
  species filter, x axis, differential ⇄ integral, flux time base, and the
  tracking cut. There is no inline plot in the side panel; a 232 px log–log plot
  of overlapping spectra was unreadable, and keeping one mounted meant rebuilding
  it on every render of a tab whose job is form entry.
- **x axis** switches between **Energy [MeV/u]** (default), **Energy [MeV]**
  total per ion, and **LET in Si [MeV·cm²/mg]**. LET comes from the server's
  stopping tables — the browser never computes stopping power, only unit
  conversions.
- Per-nucleon is a **change of variable**, not a relabelled tick: with x = E/A the
  density is multiplied by A so ∫ dN/dx dx is unchanged. It is what puts Fe-56 and
  a trapped proton on the same span instead of two decades apart.
- **Flux** switches the y axis between particles/cm²/s and /cm²/day. Display only —
  transport always runs in SRTC's native per-day convention.

#### LET units

LET is displayed in **MeV·cm²/mg in silicon**, which is *mass* stopping power: no
density enters the quantity, and "in silicon" names the material whose stopping
power it is. This is the unit device SEE cross-section curves σ(LET) are published
against, so a spectrum here can be folded against a datasheet without converting.

The internals stay in keV/µm — the `LetGrid` bins, the `# LET` section of a curve
CSV, and `let_vs_depth.csv` from `hi-depth-sweep` all carry `keV/µm` column names,
and `srtc hi-environment --with-let` emits `let_si_kev_um`. Only the GUI converts,
by 233.0 keV/µm per MeV·cm²/mg (ρ_Si = 2.33 g/cm³). That factor is owned by
`let_spectrum::kev_um_per_mev_cm2_mg` and pinned by a Rust test that names the
web-side constant, so a compendium density edit fails a test instead of silently
mislabelling every LET axis in the viewer.

The **LET spectrum** mode bins each selected species' fluence onto the same grid
`hi-depth-sweep` writes (24 bins/decade), sums them into an "all species" total,
and offers differential (dN/dLET) or integral-above — the latter being the curve an
SEE rate integral consumes. Neutral and leptonic species (photon, neutron,
electron) are excluded from it, the same exclusion `raytrace::hi_depth` makes:
photons and neutrons have no silicon LET at all, and an electron does, so leaving
it in would quietly inflate the total.

- The **cut slider** is live: dragging it re-bins in the browser with no server
  round trip, which is the point — the top of the LET spectrum is made entirely of
  the ions the cut is deciding about.
- Colors group by Z (H/He, Li–B, CNO, mid, Fe-peak) since no categorical palette
  resolves 28 series.

### Heavy-ion tracking cut (min energy [MeV/u])

**min energy [MeV/u]** (default **10**, the CREME96 convention) is the energy per
nucleon below which an ion is **neither transported nor counted in any LET
spectrum**. It is a transport cut, not a display filter: below it the ion is removed
from the state and never scored.

The reason is range against LET. Fe-56 at 10 MeV/u has a residual range of
~0.03 g/cm² — it cannot cross a shield, and it cannot reach a sensitive volume from
anywhere outside one. But LET *rises* as an ion slows, so an ion at that energy sits
at the very top of the LET spectrum (~8 MeV·cm²/mg), which is precisely the region an
SEE rate integral is most sensitive to. Without the cut, tracks that go nowhere
dominate the part of the answer that matters most.

Consequences worth knowing:

- Dose from ions below the cut is **not** scored. That is what "stop transport"
  means, and it is a small omission: sub-10 MeV/u ions carry a negligible share of
  GCR dose precisely because they stop so fast.
- Protons are exempt (they keep `TRANSPORT EMIN_MEV`): a 10 MeV cut on protons would
  discard the bulk of shallow proton dose. The cut applies to A ≥ 2.
- On the shipped BON2020 boundary environment the default barely does anything —
  the environment itself starts near 11 MeV/u. It earns its keep on environments
  that reach lower (a CREME96 spectrum down to 0.1 MeV/u) and on transmitted spectra
  at depth, where slow ions accumulate.

The same number reaches every consumer: the 1D Transport tab's curve (§4b), the
Raytrace tab's per-ray ion transport, and the deck field
`TRANSPORT ION_EMIN_MEV_PER_NUCLEON=` for hand-written decks.

The panel states the two approximations inline: **no fragment production** in the
deterministic engine these paths use (so each species misses what fragmentation of
heavier ions would add at depth) and **unrestricted LET** (an upper bound for thin
sensitive volumes).

Selected species carry over to **both** run paths, and in both they ride the same
job as the proton/electron pass rather than a job per species: the **1D Transport**
tab's dose-depth curve (§4b) and the **Raytrace** tab (one deck with many `SPECTRUM`
blocks).

---

## 4b. 1D Transport tab

Pushes the environment through slab ladders. **One action transports everything
loaded on the Environment tab** — proton and electron spectra plus, when one is
selected, the heavy-ion (GCR) environment — through the same depth ladder, into one
curve file. Generating them together is the point: one curve then carries the whole
environment's dose, and a raytrace's `curve_dose_rad_day` cross-check read from a curve
built without the ion leg would silently carry no GCR dose.

Checkboxes pick which light species contribute; **transport N heavy-ion species
(GCR)** (on by default whenever an environment is selected) adds the ion leg. The
depth ladder, shield/detector material and curve naming work as before, and the
curve feeds the Raytrace tab's dropdown.

While it runs, the tab shows the stage and the time so far: loading the physics tables
(once per spectrum, and most of a short run), then **n of N thicknesses done**, then the
heavy ions. The run carries on if you open another tab. When it ends, **Add curve to
mission** saves the curve into the applied mission and selects it for the ray panel
(`docs/MISSION_PROFILES.md`, "Which curves are a mission's").

What the ion leg adds to the same curve file:

| Where | Contents |
|---|---|
| `heavy_ion (rad/day)` column | ion dose at each depth, summed over the selected species, **inside the curve's total** — so comparing it with a raytrace includes GCR dose with no extra step |
| `# HI` section | per depth and species: integral flux, dose, mean silicon LET |
| `# LET` section | silicon **LET spectrum vs depth**, differential and integral-above per bin |
| `# SPECTRA` section (only with *also spectrum vs depth*) | per-species ion flux vs depth, as `ion_<species>` alongside the `proton`/`electron`/`neutron`/`photon` rows |

The curve viewer grows a **heavy ions (GCR) vs depth** panel for such a curve: a
depth picker, the LET spectrum (integral-above by default — the SEE convention, since
an event rate is a rate above a threshold) and the per-species table sorted by dose.

Each depth is the dose at the centre of a **solid sphere** of that radius
(`spherical_4pi`), the 1D geometry closest to a raytrace. Until 2026-12-22 the curve was
made `straight_ahead`, which reads 1.4–2.3× higher for trapped electrons behind
0.5–3 mm of aluminium; regenerate older curves before comparing. The default ladder is
0 and then 0.05–50 mm in even logarithmic steps, because dose falls fastest in the first
millimetre. For a model of several materials, **also one for each other material in the
model** makes the set a layered comparison needs, on the same ladder in g/cm². A curve
remembers what it was made from in `<curve>.csv.source.json` beside
it, which is how the Raytrace tab recognises it.

The ion leg transports **exactly the species ticked on the Environment tab**, which by
default includes the environment's own **H and He** rows. Those are GCR protons and
alphas — a different population from a trapped-proton spectrum loaded as a source, so
counting both is correct. Untick them if your proton source already covers the same
population; the `# HI` table shows each species' contribution, so a double count is
visible rather than hidden in a total.

A heavy-ion environment is always a **rate**. If the proton/electron sources are a
*fluence* (already time-integrated), the ion dose cannot be summed with them without
a mission duration, so the column is still written — honestly labelled `rad/day` —
but marked `[not in total]` and left out of the sum.

The **min energy [MeV/u]** cut is set on the Environment tab (§4) beside the
environment itself, so this curve and a raytrace of the same environment can never
disagree about which ions exist. The chip here shows the value in force.

**The ion leg runs the deterministic engine: stopping power plus attenuation by the
Geant4 ion cross sections (`data/reference/ion_frag`), with the reaction products
discarded** — heavy primaries are removed at the right rate, but the light ions and
lighter fragments built up from fragmenting heavies are missing, so their flux at depth
is a lower bound. The 1D forward MC (`srtc run`, `compare-oltaris-hi`) does produce them. LET is unrestricted (δ-rays counted at the track),
an upper bound for thin sensitive volumes.

### Standalone heavy-ion sweep (CLI / API)

The separate per-species CSV bundle is still available outside the GUI, for scripted
use where `flux_vs_depth.csv` itself is the product:

```bash
srtc hi-depth-sweep --environment <file> [--format oltaris|creme96] \
  --species Fe56,O16,alpha --material AL --depths-g-cm2 0,1,5,10 --out <dir>
```

| File | Contents |
|---|---|
| `flux_vs_depth.csv` | `depth, species, z, a, bin_low_MeV, bin_high_MeV, fluence` — kept **per species** so LET can later be recomputed in another target material without re-transporting |
| `let_vs_depth.csv` | silicon LET per depth, differential and integral-above |
| `summary_vs_depth.csv` | per depth and species: integral flux, dose, mean LET |

The same numbers, from the same code path (`raytrace::compute_hi_depth`), as the
sections the curve file carries.

---

## 5. Raytrace (Run panel)

Opened from **5 Run** in the top menu (or the ▶ 5 Run step in the readiness
stepper), then the **Raytrace** engine chip. The menu's function entries are
numbered in workflow order — **1 Geometry · 2 Materials · 3 Detectors ·
4 Environment · 5 Run** — and the stepper under the menu mirrors them: each
step shows a ✓ when complete or how many selections are missing (click for the
list; items open the panel that fixes them).

Solid-angle **dose from a detector point** through the CSG (ray-trace sectoring):
- **Dose method (always on):** the Environment spectrum is transported through
  **each ray's actual material stack**, with that material's own range,
  attenuation and secondary-production tables interpolated through each
  segment's thickness (multi-material aware, e.g. steel→Al→poly). Outputs
  per-species doses and **transmitted spectra** per detector. Physics mirrors
  the SRTC 1D forward MC (validated 0.93–1.02 proton, 0.97–1.19 electron against
  it — `docs/RAYTRACE_DETERMINISTIC.md`). Since 2026-11-27 there is no
  alternative: the dose-depth-curve lookup read every material as aluminium of
  equal g/cm², and was removed as a dose method (the checkbox went with it).
- **will use**: every spectrum the run transports, by species and file, plus the GCR
  ions. All loaded sources of a species are used (only the first was, silently, until
  2026-12-22). The same line heads the result, with what the dose covers; how each file
  was read and scaled is under **details**.
- **compare with 1D curves** (after the run, and on any past raytrace opened from
  Results): dose-depth curves looked up on that run's own rays, as a dose and a ratio to
  the raytrace. The curve made from the same environment is there already, marked
  **✓ same environment**; add any others from the menu, which names what each was made
  from. A curve from another environment shows that environment with a ⚠, and shipped or
  older curves say it was not recorded. Nothing is run again, so switching is immediate.
  - For a solid sphere the two agree: 1 mm of aluminium around a silicon detector reads
    within 4% (the 1D is a Monte Carlo, the raytrace is not).
  - **Several materials.** A curve is for one material; read through others at the same
    g/cm² it is wrong (aluminium behind 0.1–0.5 mm of tungsten: 1.5–16× high for trapped
    electrons, 0.8× for protons), and the row says "reads all shielding as Aluminum".
    With a curve of the environment in every material the rays cross, the comparison is
    **layer by layer** instead: each layer continues on its own material's curve from
    the depth giving the dose so far, electrons and protons separately. Against 1D runs
    through the real layers it reads 1.00–1.16 for electrons and 0.95–1.05 for protons.
    Past the electrons' range it can be off several times either way, and says so; the
    raytrace's own dose transports every layer and does not use it.
  - A curve knows only a ray's thickness, so it reads the same with or without a gap
    between wall and detector.
  - "Same environment" means the same spectra after conversion, the same ions and cut,
    the solid-sphere geometry and, for a run just finished, the same detector material.
- **transport N heavy-ion species** (checkbox, shown only once a heavy-ion
  environment is selected on the Environment tab). The
  selected ions ride the detector's one job as extra `SPECTRUM` blocks, beside
  the proton and electron spectra: the ray fan is traced once per detector and
  every source is propagated along it. The results table gains an
  **of which ions** column (already included in the dose column), and the run
  writes a silicon **LET spectrum** (`<out>.let.csv`, differential and integral
  above each bin).
- **particle**: proton/electron (uses the matching Environment spectrum).
- **detector**: pick a scene point detector or type x/y/z.
- **n azimuth / n polar**: angular sampling density.
- **Run raytrace** launches `srtc raytrace`; a **progress bar** tracks completion, then
  the result shows the mission dose (rad) with the rate (rad/day) beside it for flux
  sources, mean traversed depth, and ray count.

**Absolute normalization.** The Environment spectra are absolute differential fluence
(`per_day_cm2_mev`); deterministic doses are physical **rad/day** directly from them.
A compared curve carries its own absolute dose-vs-depth. (An
OLTARIS electron curve is not yet shipped — only the proton reference exists in-repo.)

### Ray visualization (dose-entry directions)
The **Rays (dose entry)** panel casts rays over 4π from a point and draws them
**colored by traversed thickness** (a damage heatmap): **red = thin** (least shielding →
most dose/damage), **blue = thick** (well shielded). A color legend shows the g/cm²
range. **Trace** computes them; the **max-thickness slider** filters which rays show
(default = least-material 10% — the highest-dose directions). Added shielding shapes
are reflected in the rays.

**Trace** casts a fan from **every point detector** at once (with none, from the scene
centre), and the scene draws the fan of the **selected** detector (the first one when
none is selected). Step through them with **◀ ▶** in the panel, or click a detector in
the scene or tree: no re-trace is needed. A detector added after the trace says
"Trace again to include it"; one moved since says its rays show where it was.

---

## 6. Adjoint MC (Run panel)

Opened from **5 Run** in the top menu, then the **Adjoint MC** engine chip.
Two modes, chosen with the toggle at the top:

### scoring volume (surface coupling)
Volume-averaged **flux and dose inside a part**, obtained in two legs — the scheme
Geant4, NOVICE and FASTRAD all offer. Protons, neutrons, photons and electrons transport
together (the coupled multigroup group index carries the species).

```
   world sphere (environment)
        ▲                  │
 leg 1  │ adjoint          │ leg 2  forward
        │                  ▼
      ╔═╧══ scoring volume's own surface ══╗
      ║              scoring volume        ║
      ╚════════════════════════════════════╝
```

**You pick one thing: the volume to score in.** Its own boundary is the coupling
surface — there is no second surface to choose, and no pair to get wrong.

**Leg 1 (adjoint)** emits from that surface out to the **world sphere**, where the
histories are folded against the environment and normalized. That yields the flux
arriving at the surface, with its energy and direction distributions. This is
reciprocity used directly: an adjoint history born on the surface, folded against the
environment where it arrives, estimates the forward flux there. Running it in reverse
costs one pass over the geometry *outside* the part, rather than transporting the whole
environment inward and keeping the small fraction that reaches it — which is why it pays
off exactly when the part is small and deeply buried. The result is cached to
`boundary_flux.h5`; the outside of the problem does not change when the inside does.

**Leg 2 (forward)** takes that distribution and transports it forward **through the
scoring volume**, tallying track-length flux and dose. Unlike the point-detector mode,
this gives you the **flux spectrum inside the volume**, not just a scalar dose.

Controls:
- **score in**: the part to average flux and dose over. Any CSG shape or imported STEP
  part works — the server resolves the part to its own bounding surface, so you never
  name a surface id. A region built as a *union* of bodies has no single boundary to
  collect the flux on and is not offered.
- **histories**: leg 1's budget, **spread over (energy group × angle bin) cells** and
  allocated by variance after a short pilot. This is not a count of histories through the
  problem, and the difference matters: the standard library gives 500 groups × 10 bins =
  5000 cells, or 7600 with neutrons. Below twenty per cell the collected boundary
  flux is still drifting, and the results, the run opened again later and the HTML report
  say so, naming the number to raise it to. The default, 160 000, is above that
  in both cases.
  The stated errors include leg 1's.
- **forward / adjoint**: leg 2 histories per leg 1 history. This changes the uncertainty,
  not the answer (`coupled_transport_reproduces_the_direct_adjoint_answer` pins that).
- An **environment** must be loaded on the Environment tab: leg 1 folds against it, and
  without one the run has nothing to score. **Every** loaded environment goes into the
  same run — the coupled source vector is indexed by the coupled group and the species
  blocks are disjoint, so a proton and an electron environment merge by addition rather
  than needing a run each. This is not the same as summing two separate runs: a merged
  run also captures the cross-species channel (a proton-born adjoint history that
  converts to an electron and scores against the *electron* environment), which two
  separate runs each discard. On a 2 cm Al shell over a 5 mm Si die that channel is worth
  ~13% of the volume flux and ~1.7% of the dose.

**Displacement damage against depth.** On the 1D Transport tab, tick **also displacement
damage vs depth** and give the part's thickness. The curve then carries proton, electron and
shield-made neutron damage [MeV/g] in the detector material, drawn under the dose. Damage
(NIEL) functions uploaded on the Environment tab replace the calculated ones. Heavy ions are
left out, and neutrons too on a server whose physics library has no neutron data; the plot
says so. It is for a part touching its shield (`docs/DISPLACEMENT_DAMAGE.md`).

**Include neutrons?** With a proton environment, both the scoring-volume and the
point-detector run ask this first. The box starts unticked every time: neutrons add run
time and usually carry little of the dose (1–5% behind 20 g/cm² of aluminium,
17–20% behind 100). The dialog measures the shielding round each scored point and says
when they may matter (more than 20 g/cm² in nine of ten directions) or are recommended
(more than 50, or more than 5 when the run scores displacement damage). For a scoring volume it measures from the middle of the part.
The box is greyed out when the server's physics library has no neutron data, as the
default download does not. The answer covers everything the run starts, including the
later spectrum passes, and the results and reports say which it was. If neutrons were left
out behind thick shielding, the warning stays with the result. Details:
`docs/adjoint-multigroup.md`, "Neutrons are off by default".

**Run adjoint MC** launches `srtc mc3d`. Results are absolute, in the environment's own
units (per day for a daily flux, a total for a fluence), not per source particle.

- **trace particle paths** (default on) draws **both legs**, which is the point of it
  here — the adjoint leg renders **dashed**, the forward leg **solid**, both colored by
  particle type (photon = yellow, electron = blue, proton = red). The track budget is
  split between them so leg 1 cannot fill it before leg 2 runs. Forward tracks include
  secondaries. A **Particle tracks** legend (bottom) toggles each species on/off. Tip:
  set the surrounding geometry to **wireframe or hidden** (click-a-shape popup) to see
  the tracks clearly.

**Two things worth knowing.** Leg 2 treats the surface as a **black boundary**: a
particle that leaves through it is done, because its re-entry is already counted in the
collected inward current. And the surface has to bound a cell — which a part's own
boundary always does, but a hand-written deck can name a surface no cell references, and
that one is geometrically inert: the tracker never reports crossing it, so the restart
silently would not happen. The run refuses rather than returning a wrong number.

**Validation.** Two external codes and two closed forms.

*Geant4* (`tests/comparisons/surface_coupled_geant4/`,
`scripts/compare_surface_coupled.py`, not a gated test) — the same sphere geometry and
IRENE environment, absolute dose on both sides. AP9 protons over 1–20 mm Al agree to
0.99–1.07; AE9 electrons read 1.06 / 1.01 / 1.00 / 1.01 / 0.94 / 0.79 at 0.5 / 1 / 2 / 3 /
5 / 8 mm — the 8 mm shortfall is the bremsstrahlung-carried dose, which this workflow's
adjoint leg carries by the analog route only (`docs/VALIDATION.md`, 2026-11-25).

*PHITS* (`tests/comparisons/surface_coupled_phits/`) — isotropic AP9 protons above
50 MeV, compared as an Al/void **ratio** so each code's source normalisation cancels:
SRTC 0.9389 ± 0.0010 against PHITS 0.9562 ± 0.0047, i.e. SRTC/PHITS 0.9819
(`docs/SITE_PLOTS.md`).

*Closed forms* (`tests/adjoint_surface_coupling.rs`, fast tier, no ENDF) — these need no
reference code at all, which is what lets them catch an error that scales everything
equally: a Lambertian sphere of radius R carrying current I must produce a uniform
interior field of exactly `I/(πR²)`, and in vacuum an isotropic environment `J` across
area `A` must be collected as `A·J/4`. On top of those: coupling on the scoring volume's
own surface reproduces the direct adjoint, the answer does not depend on where the
coupling surface sits, and a volume detector converges onto a point detector as it
shrinks (volume/point 4 cm → 1.397, 2 cm → 1.105, 1 cm → 1.024, 0.25 cm → 1.000;
`tests/comparisons/adjoint_convergence/convergence.csv`).

**Where it is weaker.** A near-monoenergetic environment makes the adjoint fold
heavy-tailed — seed to seed it moves ~50%, against 2.4% for a broad spectrum — so this is
a solver for the broad environments it was built for (AP9, AE9, GCR), not for beam lines.
And leg 2 transports only through the part you scored in; collecting on one surface and
scoring somewhere deeper is reachable from a hand-written deck, not from here.

### point detector (pure adjoint)
Dose to a **point detector** through a spherical shield (the default deck's setup). This
is the validated Shield2Dose-spherical physics — pure adjoint born at the point detector,
scored against the environment with a **Silicon dose response** and a spherical exit
correction:
- **point det**: the `FC … POINT` detector; **source region**: the void the environment
  fills (e.g. the surrounding space cell); **histories**. The shield is the model's
  geometry: no thickness is asked for or corrected for.
- **environments**: check **proton** and/or **electron** — the run applies each loaded
  Environment spectrum as a source and **sums the doses** (the adjoint dose is linear in
  the source). The Results popup shows the total plus a **per-species breakdown**.
- **trace adjoint tracks**: records the adjoint paths of each detector's run. The
  **Particle tracks** legend shows the tracks of the **selected** detector (the first
  one in the run when none is selected); step through the run's detectors with **◀ ▶**
  in the legend or click one in the scene, and tick **all detectors** to draw them
  together. A selected detector the run did not include shows no tracks, never another
  detector's. Up to 2,000 tracks are kept per detector.
- **modifiers: internal charging (pA/cm²)**: integrates each detector's transported
  **electron** spectrum above an energy cut (default 0.1 MeV) into an **incident current
  density** — the driver for deep-dielectric charging. The number is computed by `srtc`,
  not the browser, and appears per detector in the Results popup next to the dose; hover
  it for the exact conversion factor, cut and time base that produced it. Like the NIEL
  toggle it needs the flux at run time, so **it adds a forward transport pass and the run
  takes noticeably longer**. Incident current only — no charge deposition, conductivity
  or leakage model, and **no threshold is applied**.
  - **averaged over … days**: appears only when a contributing spectrum is a *fluence*.
    A current is a rate, and a time-integrated fluence carries no time of its own — this
    supplies it, and the result is the average across that span. Sources marked *flux*
    on the Environment tab are per-day rates and ignore it. Note the Environment tab's
    default for a newly loaded spectrum **is** fluence, so this normally appears; a
    5-year mission fluence left at 1 day overstates the current by ~1800×.
  See [`INTERNAL_CHARGING.md`](INTERNAL_CHARGING.md).
- **Detector**: the response volume is the **same 0.01 cm slab of the response material
  the Raytrace and 1D dose-depth decks score** (`runspec::DETECTOR_THICKNESS_CM`), so an
  adjoint dose and a raytrace dose are two estimates of one quantity. They were not always:
  the adjoint used a flat 0.1 g/cm², a 4.3× thicker detector — invisible for penetrating
  particles, but a real offset for anything stopping in the detector. Adjoint electron
  doses read ~1.10× higher than before that was unified; proton doses are unchanged.
- **Electron accuracy** (SRTC engine): there is **no accuracy flag on the result any
  more**. The viewer used to attach an amber "electron adjoint dose is probably LOW here"
  warning; it was removed on 2026-08-31 because a one-line banner cannot carry a picture
  that depends on the **detector convention** by up to 2.5× and on which reference is held
  to at which depth. Current figures ([`VALIDATION.md`](VALIDATION.md), 2026-12-30,
  `adjoint_electron_deep_dose`): the production 3D adjoint gives AE9 electron dose
  **0.88–1.09** of Geant4 behind 20 mm PE, 2–8 mm Al, 1–10 mm Fe and 2–5 mm W, for a
  100 µm silicon slab and for a silicon ball. Behind Fe or W a thin part gets a higher
  dose than a thick one, so give the detector its real thickness.
  Read `VALIDATION.md` rather than a banner.
- **Which forward leg to cross-check against**: for a solid sphere with a central detector,
  use a 1D dose-depth curve in the **`spherical_4pi`** transport geometry — that is the leg
  validated against the Geant4 sphere reference (AE9 **0.88–1.14** over 0.5–8 mm Al,
  `dose_depth_materials`, `VALIDATION.md`).
  The default `straight_ahead` convention, and the **Raytrace** tab (which transports along
  straight chords per ray), run **2.5–3.6× hot for electrons** at depths comparable to their
  range, because a straight chord skips the detour a real electron takes. Protons are
  insensitive to the choice (identical to 4 significant figures at 4 mm).
- Accuracy note: this is a **first-principles Monte Carlo** dose (4π spherical), distinct
  from the ray-trace/OLTARIS curve. For **protons** the SRTC adjoint is validated against
  a Geant4 forward sphere down to deep shielding: AP9 dose behind solid Al reads **1.05**
  and **1.13** of Geant4 at 100 and 200 mm (`reference_deep_proton`, fixed 2026-11-25);
  300 mm reads 1.64 and is pinned as a known residual (the p→n→p adjoint lineage).
  For **electrons** see *Electron accuracy* above.

- **Results popup**: when a run finishes, a **Results** panel (top-right) shows each
  detector's **dose ± uncertainty** (and per-species breakdown for point mode), and
  **auto-plots a per-species spectrum** (electron / photon / proton) with the same
  **differential/integral/table** viewer via **⤢** as the Environment tab. No user input —
  it comes from the run:
  - **point-detector** mode → the **transported spectrum at the detector**: a forward
    next-event estimate of the flux reaching the point, per species (proton / electron /
    secondary photon). It matches the environment for penetrating energies and attenuates
    below the shield cutoff, so it can be multiplied by DD / SEE response functions — or,
    with the charging toggle on, integrated into a current density in pA/cm². (This
    forward pass runs regardless of the tracks toggle; the dose still uses the validated
    adjoint transport.)
  - **surface→volume** mode → the forward **transported flux** at the volume detector.
  **Minimize** (—) or **maximize** (⤢ on the panel header); close with ✕.

---

## 6b. Forward 3D tab

Its own top-level panel, not part of Run. Forward Monte Carlo on the CSG
geometry, scoring **volumetric** cells and an optional 3D mesh.

It is separate because it shares nothing with the raytrace/adjoint forms: the
source is a beam rather than an environment spectrum, the detectors are
volumetric cells rather than points, and the main output is a `.vti` file opened
in ParaView.

**Source** — pick a kind (point / pencil / surface / environment), a species
(proton, electron, photon, neutron) and an energy. Pencil takes a direction;
surface takes a deck surface id, a disc radius for planes, and a cosine or
isotropic hemisphere. The three Gaussian sigmas (beam spot, energy width,
divergence) are 0 = exact.

**Where the beam may start** — anywhere. A particle is only transported if some
region claims the point it is born at; a point no cell contains is killed at
birth, transporting nothing and scoring nothing (`which_region` in
`src/mc3d/track.rs`), which reads as a clean run with zero dose and no tracks.
GUI-authored geometry has no world cell at all, so for point and pencil sources
the viewer appends a void space region sized to reach the source position. Two
cases it cannot fix for you, both now reported by `mc3d` as
`warning: N particles were born outside every region`:
a hand-written deck whose own world does not reach the source, and a source
placed inside a cell with `imp=0`.

**Scoring cells** — tick the shapes to score in. Each becomes one volumetric
tally: MCNP **F4** flux and **F6** dose, both per source particle. Users
normally add a cube or sphere for the purpose. The selection is held by shape,
not by region id, so editing the geometry drops a stale pick rather than
silently moving it to a different shape.

**3D mesh** — an axis-aligned box with its own origin, size and bin counts,
independent of the geometry. Written as VTK ImageData for ParaView.

**Scoring particles** — leave all unchecked to score every species (the usual
case); check some to isolate one component in the mesh.

**Trace particle paths (debug)** — records the first N paths of each species and
draws them in the 3D view: **electrons red, protons blue, photons green,
neutrons yellow**, with secondaries under their own species (proton/electron →
bremsstrahlung photons → knock-on electrons). Recording runs on the serial
transport path, so it is a small subset of the histories — a look at where
particles go, never a tally. Off by default. The per-species checkboxes and the
✕ (discard) are in the track legend overlay; wireframe or hide the outer shell
to see inside. The "escaping (dose-contributing) only" filter is adjoint-only
and is not offered for forward tracks.

Outputs, in the run folder (Results tab): `forward3d.toml`, `geometry.mcnp`,
`tally.json`, `forward_summary.csv`, `<name>.vti`, and `tracks.json` when path
tracing is on. Runs are listed as **Forward 3D**.

Units are per source particle: flux 1/cm²/source, dose MeV/g/source — the PHITS
convention, so a run compares directly against a `mesh=reg` PHITS tally.
With an environment (region) source, a "source particle" is one crossing the
sphere just enclosing every part, and `tally.json` carries that sphere's
`environment_area_cm2` (πR²): multiply by it for dose per unit environment
fluence, i.e. rad/day for a daily flux after MeV/g → rad.

## 7. How runs execute (the deck is the source of truth)

Each run assembles inputs into `WORK_DIR/<job>/` and runs `srtc`:
- **Raytrace** → `geometry.mcnp` (from your geometry) + `raytrace.deck` →
  `srtc raytrace -i raytrace.deck -o out.csv`.
- **Adjoint** → `geometry.mcnp` + `config.toml` →
  `srtc mc3d --config config.toml --tally-output tally.json`.
Jobs run asynchronously; the panel polls status and streams the log. You can inspect
the exact deck/config written under the work dir.

### Results tab (run history)

Every run on disk, newest first, including runs from earlier sessions. Expanding a
run gives:

- **Open results** — the pop-out that run shows when it finishes: the detector
  results popup for an adjoint, Geant4 or forward 3D run (doses, splits, and each
  detector's spectrum on demand), a dose table with a spectrum plot for a raytrace
  pass, and the dose-depth curve viewer for a 1D transport run.
- **HTML report** — one self-contained HTML file for the run, to send to people
  who don't have the viewer (see below).
- **Sources** — a plain printout (with a copy button) of every spectrum file the
  run used and how each was read: species, file name, flux or fluence, time base
  and the factor to per day, energy unit, point count and energy range; the
  heavy-ion file, the mission profile and its duration, the dose-depth curve, and
  whether the engine's figures are per day, a total, or per source particle.
- **Files** — each input and output, with `view` (raw text), `download`, and for a
  CSV `table` and `plot` pop-outs. Column names and units there are the file's own.

The sources come from `run_basis.json`, which the viewer writes into the run folder
when it starts the job (`POST /api/jobs/:id/basis`). The engine never reads it. It
is the only record of whether a run's sources were fluxes or fluences: the spectrum
the engine receives is already per day and has no name. A run made before this
existed has no record, and its results open with the unit stated both ways (per day
for flux sources, a total for a fluence) and no mission multiplier.

A past result is shown under the **current** mission duration, like a live one; the
duration at the time of the run is in the printout.

#### HTML report

**HTML report** on an expanded run opens the report for that run: the file that
downloads, shown in a frame, so what you check is what you send. It holds:
- a table with one row per detector: dose, its 1σ as a share, and the splits by
  source species, by depositing species (SRTC adjoint) or by particle (raytrace),
  plus DDD when the run folded one
- each detector's transported spectrum as dN/dE
- the 3D geometry, optional
- the run's sources

It opens offline in any browser and needs nothing else. **◀ ▶** (or the arrow
keys) step to the next run up or down the list as filtered, and **Download HTML**
saves the file, with its size shown first. Untick **include 3D geometry** for a
smaller file: an imported CAD model can make it tens of MB.

**One launch is one report.** A point adjoint starts one job per detector ×
source and a raytrace one job per detector (all sources in it since 2026-12-19; one
per source before), each in its own folder and its own row. The point adjoint's
jobs share one engine process (`srtc mc3d-batch`, since 2026-12-25), which reads the
CAD model and the physics library once and takes the jobs in turn; if one fails, the
ones after it are not run. A raytrace job that
carries several sources has no per-source dose split: its report gives the dose by
particle at the detector instead. The report gathers every
job of the launch, from whichever of its rows you open, and the rows it covers are
marked in the list. It sums each detector's passes the way the tab did when the run
finished. Runs started since 2026-12-17 carry a launch id (`batch` in
`run_basis.json`). For older runs the launch is rebuilt from neighbouring rows of
the same kind and mission, each started within 10 minutes of the last, and is cut
where a detector · source label repeats.

**Where the spectra come from:**
- **SRTC point adjoint.** The dose passes score no spectrum. A point detector's
  spectrum is the forward "spectrum pass" that runs the first time it is opened in
  the results. If one was run, the report sums those passes over sources. If not,
  it says so.
- **Geant4 runs from before 2026-12-30.** They scored dose only, so there is no spectrum.
- **Raytrace.** The spectrum each pass wrote at the detector.

Units follow the table below and the current mission duration, like the results
pop-out.

File → **Export HTML report** writes the same kind of file from what is live in the
session: the current geometry and the latest result. It holds a point detector's
spectrum only when the result carries it. For a point adjoint's spectra, export
from the Results tab instead.

### Units, everywhere a number is shown

| The run's sources | Dose | Spectrum |
|---|---|---|
| all fluxes, mission duration > 0 | `rad over <span>`, with `rad/day` beside it | mission fluence `/cm²/MeV over <span>`, switchable to average flux `/day` |
| all fluxes, duration 0 | `rad/day` | flux `/cm²/MeV/day` |
| a fluence | `rad` | fluence `/cm²/MeV` |
| a fluence plus a flux (or heavy ions, always a per-day flux) | `rad`: the fluence total plus one day of each flux, stated; each source's own share keeps its own unit | as loaded |
| forward 3D | `MeV/g/source` | `1/cm²/source` |

A dose looked up on a saved curve is in the curve file's own unit (a curve from
another tool can be in Gy) and is multiplied by the mission only when the curve's
column says `/day`. Raytrace spectra are stored per energy bin and plotted as dN/dE
(divided by the bin width); the exported `DetectorSpectrum.txt` keeps them per bin
in a column named `PerCm2InBin`.

A **surface** detector counts the particles that cross it. Its total and spectrum are
numbers of particles over the whole surface, not per cm², and are exported to
`SurfaceCrossings.txt` (column `CountInBin`). In a surface-coupled run the particles that
enter are started just inside the surface, so the count is of those that leave.

---

## 7b. Mission profiles (File → Mission profiles…)

A **mission profile** saves the whole environment and everything computed from
it under a name, so a mission can be reloaded — or handed to a colleague — in
one action instead of re-picking three spectra, a species subset, a depth ladder
and a charging window.

It holds the proton and electron spectra, the heavy-ion environment and its
species selection, the NIEL curves, the 1D Transport tab's dose-depth setup, the
charging settings, and the mission duration. It does **not** hold geometry,
detectors or materials — those stay in the project, so one spacecraft can be run
against several missions. Selecting a mission fills all of it in.

- **Save to server** stores it against your account; **Load** on a row applies it.
  Saving under an existing name *overwrites* it (you are asked first).
- **Export file** writes one self-contained `.srtcmission.json`. A heavy-ion
  environment you uploaded is carried inside it, so the file works on a machine
  that has never seen the original; a shipped environment is referenced by name.
- **Import file…** applies one. A carried environment is saved under a
  content-derived name like `their_gcr__11ade028.flx`, which never overwrites
  your own file of the same name and makes importing twice a no-op.
- **Mission duration** turns a flux result into the mission total. When every
  source of a result is a flux, each dose, transported spectrum and
  displacement-damage figure shown is the per-day result times the duration in
  days (a year is 365.25 days), with the per-day rate beside each dose. The
  dose-depth curve viewer has a **mission total / per day** switch. The run and
  its files stay per day, so changing the duration needs no rerun. A result with
  a fluence source is used as loaded, and a charging current is unchanged; for a
  fluence source the duration is the window the current is averaged over.
- **Every dose result prints what it is a dose of**: a "what this dose is" block
  above the numbers (raytrace table and results popup), repeated as `#` lines at
  the head of `DetectorDose.txt` / `DetectorSpectrum.txt`. It names the mission
  profile, each environment file and how it was read (flux or fluence, time base,
  the factor applied), the mission duration, whether the dose is the mission total, a
  rate or a fluence total, and the mission time multiplier, or why none was applied. The shipped
  example spectra load as a **per-day flux** and a new mission lasts **5 years**,
  so an untouched session reports the 1826.25-day mission dose with rad/day beside
  it. A spectrum you upload takes the units its file states, and starts as a
  fluence where the file states none.

Anything an import cannot honour is reported rather than silently dropped: an
environment file this server does not have, or species the file lacks (a BON2020
mission opened against a CREME96 file). A rejected import changes nothing.

Note that a **project** also carries the spectra and NIEL curves, so loading one
after a mission replaces them — the status line says so when it happens.

Full contract, schema and storage: `docs/MISSION_PROFILES.md`.

---

## 7c. Python script console (Script)

**Script** in the top menu opens a panel with a text box. Paste a Python script,
press **Run** (or Ctrl+Enter), and it runs on the machine SRTC is installed on
with the [`srtc` Python package](python/README.md). What it prints appears under
the text box as it is printed. The files it writes are listed below that, each a
download link, and pictures (PNG, JPEG, SVG) are shown. **Stop** ends the script
and every `srtc` run it started.

The text box is a code editor: Python is coloured, Tab indents, and it completes
names as you type (Ctrl+Space asks for the list). It offers:

- after `srtc.`, the package's classes and functions, each with how it is called
  and the start of its help;
- after a variable made from the package (`geo = srtc.Geometry()`, then `geo.`;
  `result = srtc.adjoint(...)`, then `result.`), that object's methods and values;
- inside a call's brackets, the call's keyword arguments;
- inside quotes, the materials in the library and the detectors and parts of the
  model open in the viewer; inside `os.environ["`, the variables listed below.

The names come from the package this viewer's scripts import, read by Python when
the panel opens, so they match the installed version. The editor reads the script's
text and does not run it: a variable it cannot trace back to the package gets only
Python's own completions.

Nothing needs configuring for `import srtc`: the script is given this viewer's
engine, physics library and custom materials, and, when the viewer runs from a
source checkout, that checkout's copy of the package.

| A script can read | What it is |
|---|---|
| its working directory | a new folder, `scripts/run-<time>/` under the work dir, holding the script as `script.py` |
| `SRTC_VIEWER_DECK` | with **include the open model** ticked: the path of `model.deck`, the model open in the viewer. `srtc.DeckGeometry.from_file(os.environ["SRTC_VIEWER_DECK"])` |
| `SRTC_REPO` | the source checkout, when the viewer runs from one (for its bundled spectra) |
| `SRTC_BIN`, `SRTC_DATA_DIR`, `SRTC_CAD_BIN` | the viewer's own engine, library and CAD importer, which the package reads |

Plots: matplotlib is set to draw to files (`MPLBACKEND=Agg`), so
`plt.savefig("dose.png")` shows the picture in the panel. The script and the id
of its run are kept in the browser, so a reload returns to the same run. A script
is stopped after 24 hours unless `SRTC_SCRIPT_TIMEOUT_S` says otherwise.

**Who may use it.** A script is not limited to SRTC: it can do whatever its
author could do at a terminal on that machine, as the user the viewer runs as.
So:

- **A server with accounts (`SRTC_AUTH=on`) refuses scripts**, whatever else is
  set. Nothing keeps one account's script out of another account's files.
- **Without accounts, the default (`local`) answers only a browser on the same
  machine**, opened at `http://localhost:<port>`. The viewer listens on the
  network by default (§1, LAN access), and other machines are told why they are
  refused.
- `SRTC_SCRIPT_CONSOLE=on` allows any machine that can reach the viewer. Use it
  only on a network where everyone may run code as you. `off` removes the feature.

The Docker images do not contain Python, so the console is not available in the
Docker deployments; use the Python package on the host instead
(`srtc.Engine.docker`, [python/README.md](python/README.md)).

---

## 8. HTTP API reference

| Method | Path | Body / result |
|---|---|---|
| GET | `/api/health` | liveness `{status:"ok"}` |
| POST | `/api/geometry/load` | `{deck_text?|path?, shapes[], grid?}` → `SceneModel` |
| POST | `/api/geometry/save` | `{…, out_path?}` → `{deck_text, bytes, written_path}` |
| POST | `/api/geometry/rays` | `{…, origin?, n_rays?}` → per-ray areal density |
| POST | `/api/geometry/rays/many` | `{…, origins, n_rays?}` → `{models}`: one fan per origin (≤ 64), one geometry build |
| GET | `/api/materials` | SRTC material registry |
| GET | `/api/curves` | shipped dose-depth curve names |
| GET | `/api/curves/detail` | `?name=` → `{x_label, series[]}` (main dose table only) |
| GET | `/api/curves/spectra` | `?name=` → per-(particle, depth) spectrum slots |
| GET | `/api/curves/heavy-ions` | `?name=` → `{source, species[], let_spectra[]}` from the curve's `# HI` / `# LET` sections; empty for a curve built without ions |
| GET | `/api/hi-environments` | shipped + uploaded heavy-ion environment files |
| GET | `/api/hi-environment` | `?file=&with_let=` → parsed per-species spectra (`format`, `flux_note`) |
| POST | `/api/hi-environment/upload` | `?name=` + raw body (`.dat`/`.txt`/`.flx`) → `{file, bytes}` |
| GET | `/api/hi-environment/raw` | `?file=` → `{file, text}`, the file's own bytes (for embedding in a mission profile) |
| GET | `/api/mission-profiles` | saved mission summaries (no payloads) |
| POST | `/api/mission-profiles` | `{name, description?, data}` → saved record; **upserts** on name |
| GET | `/api/mission-profiles/:id` | one profile, with its payload |
| DELETE | `/api/mission-profiles/:id` | remove one |
| POST | `/api/mission-profiles/:id/rename` | `{name}`; 409 when the name is taken |
| POST | `/api/jobs/dose_depth_curve` | `{sources[], depths_*, hi_environment?, hi_species[]?, …}` → `{job_id, curve}` |
| GET | `/api/default-spectra` | `{proton[], electron[]}` |
| POST | `/api/jobs/raytrace` | `{…, particle, curve, detector, spectrum[]}` → `{job_id}` |
| POST | `/api/jobs/adjoint` | `{…, n_histories, surface_detector_id, volume_detector_id}` → `{job_id}` |
| GET | `/api/jobs/:id` | `{status, log_tail, result, error}`; `?log_tail=<bytes>` for more of the log (default 8000) |
| GET | `/api/script/status` | `{available, reason?, python_version, package_version}`: may this client run scripts |
| GET | `/api/script/api` | the `srtc` package for the editor: `{version, members: {name: {kind, sig, returns, doc, members?}}}` |
| POST | `/api/jobs/script` | `{code, deck_text?}` → `{job_id, dir}`; 403 with the reason when refused |
| POST | `/api/jobs/:id/cancel` | stop a running script (409 for any other job, or one that has finished) |
| POST | `/api/jobs/:id/basis` | store the run's sources and units as `run_basis.json` in its folder |
| GET | `/api/results/:id/result` | a past run's result, rebuilt from its folder: `{kind, result}` |
| POST | `/api/results/:id/curve-doses` | `{curves[], environment?}` → `{doses: {name: {dose, label} or {error}}, shield[], layered}`: dose-depth curves folded through a past or just-finished raytrace's own rays, singly and layer by layer |
| GET | `/api/results/:id/spectrum?detector=N` | one detector's spectrum from a past run's `tally.json` |
| GET | `/api/jobs` | job summaries |

---

## 9. Troubleshooting

- **Adjoint fails immediately** — physics data missing. Check `SRTC_DATA_DIR` (and that
  the shared volume is populated in Docker). The job's **log tail** shows the `srtc` error.
- **Raytrace "requires a curve"** — pick a curve in the Raytrace tab; add curves under
  the curves dir.
- **A deck won't load** — the geometry parser reports the error verbatim (e.g. an
  unsupported detector card syntax). Fix the deck line it names.
- **Nothing renders / blank canvas** — check the browser console; ensure WebGL is
  enabled. Complex regions mesh on the backend and may take a moment on first load.
- **Can't reach it from another machine** — the backend binds `0.0.0.0`; open the host
  firewall for the port. In Docker the frontend publishes host `8080`.
- **Port already in use** — a bare `srtc-viewer` and `docker compose` both want host
  8080; run only one, or change the port.
