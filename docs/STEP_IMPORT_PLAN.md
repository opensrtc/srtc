# STEP Import Plan — CAD assemblies → SRTC transport geometry

Status (2026-07-12): **Phase 1 done** — `crates/srtc-cad`: OCCT 7.8.1 (static,
via `occt-sys`) behind a five-function cxx shim, single-file STEP → heal →
mesh → weld/audit → `geometry.h5` + `import_report.json`, with a synthetic-STEP
round-trip suite (`cargo test -p srtc-cad --release`). **Phase 2 runtime
tracking done** — `Surface::Mesh` (BVH `TriMesh` in `crates/geometry/src/mesh.rs`)
plugs mesh solids into the existing CSG machinery; `MESH file=… part=…` deck
card loads artifacts behind the `mesh_hdf5` feature; validated by CSG-vs-mesh
tracking-equivalence tests (`crates/geometry/tests/mesh_surface.rs`) and a
bit-identical `srtc raytrace` dose on the mesh vs `RPP` box
(`examples/step/mesh_box_raytrace.deck`). **Phase 3 assembly path done** —
pure-Rust streaming Part-21 scanner (`srtc-cad/src/part21.rs`), product-tree
build with per-occurrence transforms (NAUO/CDSR/IDT/AXIS2, `assembly.rs`),
prototype dedup, per-part STEP extraction by reference closure, parallel
worker *processes* with a resumable spool manifest, and an instanced
`geometry.h5` (schema v2: `/instances` prototype + 3x4 transform + path).
Validated on `as1`: 5 prototypes / 18 instances reconstruct the flat compound's
volume and union AABB to machine precision (`srtc-cad/tests/assembly.rs`).
**IGES (2026-12-13)** — `srtc-cad import` also reads `.igs` / `.iges`
(`IGESControl_Reader`, `import_iges` in the shim; format chosen by extension) and
feeds the same heal → mesh → repair ladder, in process (no worker pool). Its
assembly structure is subfigures (308 definitions placed by 408 instances): OCCT
transfers a definition once and gives each instance the same shape under another
location, so the shim reads the structure back as compounds that share a TShape —
one part per body of a distinct compound, one placement per occurrence, written
to the same `/instances` + per-level chain as a STEP assembly. Names come from
the 308 records through the transfer results; unnamed levels placed at identity
are folded into their parent. Bodies are found PER LEVEL: each solid, then each
shell after sewing that level's loose surfaces at `--sew-tol-mm`. (Sewing the
whole file at once, as the first version did, joined faces of different bodies:
on a 36 MB CATIA assembly it produced a −12 790 cm³ body; per level the same file
gives 1127 parts in 1680 placements, 6 degraded.) Tests: `srtc-cad/tests/iges.rs`.
**Repair additions (2026-12-13)**, measured on a 188-part truck STEP and a
1642-body CATIA IGES assembly (degraded parts 17 → 5 and 23 → 10): (1) coincident
triangles are removed before orientation — opposite-wound pairs are the interior
wall between two bodies of one part that share a face, same-wound copies a face
listed twice (`repair::remove_duplicate_triangles`); (2) `unify_orientation` no
longer flips an OPEN patch by the sign of its origin-dependent "volume", which
turned correctly wound input into unbalanced edges wherever bodies touch;
(3) `mesh::audit` calls a mesh watertight when every edge is traversed equally
often each way, so bodies touching along an edge (four triangles on it, two each
way) are closed, with `nonmanifold_edges` still reported — runtime parity
containment on such meshes is tested in `srtc-cad/tests/nonmanifold.rs`;
(4) B-rep-certified fill: when OCCT holds a valid solid, holes above
`--max-hole-perimeter-mm` are faces the mesher dropped, not openings, and are
filled if the result closes within 2% of the solid's volume; (5) a part with no
faces (sketch curves exported as a product) says so. Still degraded on those
models: surface bodies (the cab), invalid B-reps with a missing face and no
volume referee, and open tubes attached to a solid.
**Phase 4 repair ladder done** — rung 2 mesh repair in `srtc-cad/src/repair.rs`
(orientation unification via manifold-edge BFS + component volume sign; hole
filling by ear clipping of boundary loops up to `--max-hole-perimeter-mm`,
wound against the surrounding triangles), rung 3 tolerant tracking
(`Containment::Winding` in `crates/geometry/src/mesh.rs`: generalized winding
number, auto-selected by the loader for parts flagged non-watertight), rung 4
policy `--degraded keep|bbox|skip` (bbox stand-ins flagged `fallback` with the
volume delta reported). Caveat: crossings *through* a missing facet are not
boundary events — material assignment updates at the next real surface hit,
which is why the ladder repairs first and tolerates second. (Winding evaluation
was O(triangles) per query when this was written; the hierarchical
approximation has since landed — order-1 dipole far field at `WN_BETA = 2.5`
plus a containment voxel grid, in `e6ad0e5` and `cc4e5f5`.)

**How much damage winding tolerates, measured.**
`crates/geometry/tests/mesh_degradation.rs` walks a 2304-triangle sphere from
intact to half-destroyed and classifies points at 0.5 R and 1.5 R, where ground
truth cannot move:

| facets removed | winding misclassification |
|---|---|
| 0 – 46 % | **0.000 %** |
| 50 % | 6.1 % |

The failure is a cliff, not a slope, and the reason is exact: the generalized
winding number of an interior point is the fraction of 4π its surviving facets
subtend, so losing fraction *f* of the surface drives it to ≈ 1 − *f*.
Containment thresholds at 0.5, so errors cannot begin until *f* ≈ 0.5 — measured
mean interior winding number at half the surface removed is **0.5056**. A single
contiguous cap hole of 25 % behaves the same way, including for points directly
beneath the opening. Ray parity, by contrast, is already at 50 % error (pure
coin-flip) by 10 % facet loss, which is what justifies the automatic switch.

So the Scania-8x4's `degraded` parts are comfortably inside the safe band for
*containment*; their problem was volume conservation, not tracking. Caveat: this
characterises deep-interior and far-exterior points only — within a facet of the
surface of a perforated mesh, "inside" is genuinely ambiguous for any method.

> **Known limitation — CAD surface bodies read as solid billets.** Automotive
> and aerospace CAD commonly models sheet metal as *zero-thickness surfaces*
> rather than solids. OCCT cannot form a solid from such a body, so the import
> reports `outcome: degraded` with a **null `brep.volume_cm3`**, and rung-3
> winding-number containment then classifies the entire enclosed cavity as
> material. Measured on `Scania-8x4.stp`: the cab (`Scania topline`, 374,057 cm²
> of ~1 mm skin, 1267 boundary edges, 72 holes left open) reports a *mesh*
> volume of 14.3 million cm³ — 61 % of its own bounding box, and 98 % of the
> whole model's mesh-vs-B-rep volume excess. A detector in the engine bay behind
> it read **1.6e-5 rad/day** instead of **1.55 rad/day**, a ~96,000× dose
> understatement, with a median line of sight of 1308 mm Al-equivalent instead
> of 6.8 mm.
>
> Repair does not help: sealing a single-walled surface just makes the billet
> watertight. A proper fix needs a thin-shell surface type that assigns an areal
> thickness to a surface instead of a containment volume.
>
> **Detected at import since the volume-conservation gate landed.** Each part
> carries a `volume_check` verdict in `import_report.json`
> (`ok` / `not_checked` / `deviation` / `phantom_volume`), and any
> `phantom_volume` part is called out on stderr at the end of the run. The
> earlier check compared B-rep against mesh volume only when *both* a B-rep
> volume and a watertight mesh were present — so it went silent exactly when the
> representation had failed, and the Scania cab passed it without a word. It also
> attributed an 18× discrepancy on `Reservatorio de Ar 2` to "deflection too
> coarse", which is the wrong diagnosis by three orders of magnitude.
> `tests/comparisons/scania_truck_fe_vs_al/void_shell_parts.py` applies the same
> screen to an existing deck.

> **Known limitation — electron adjoint is impractical on mesh scenes.**
> Adjoint electron transport issues far more geometry queries per history than
> protons do (many short steps versus few long ones), and each query is more
> expensive on a mesh than on CSG. The two multiply. Measured with
> `srtc detector-report`, one point detector, 100 histories/group, 96 threads,
> on the 2.1 M-triangle Scania-8x4 import versus a three-shell CSG sphere:
>
> | | CSG sphere | 2.1 M-tri mesh | mesh penalty |
> |---|---|---|---|
> | proton | 1.3 s | 8.4 s | 6.5x |
> | electron | 20.6 s | >1040 s | >50x |
>
> Electron/proton is ~16x on CSG but >120x on the mesh — electrons pay ~7.7x
> more mesh penalty than protons do. Extrapolated, a 10-detector two-material
> electron sweep is >5.8 h at those (poor) statistics and ~4 days at the 2000
> histories/group used for the proton leg, so
> `tests/comparisons/scania_truck_fe_vs_al/` ships a proton adjoint leg only.
>
> **Cause, measured.** Two controlled experiments, replacing an earlier guess
> that blamed O(triangles) winding evaluation — wrong on both counts, since the
> hierarchical approximation already exists *and* these meshes are watertight,
> so containment uses parity, not winding.
>
> *Same sphere, same physics, representation varied* (`detector-report`, 100
> histories/group, 96 threads) — the original truck-vs-CSG comparison confounded
> shape, representation and 560-region scene complexity at once:
>
> | geometry | electron | proton |
> |---|---|---|
> | CSG `So` | 17.2 s | 1.34 s |
> | mesh 646 tris | 31.0 s | 1.21 s |
> | mesh 10 598 tris | 79.1 s | 1.46 s |
> | mesh 66 278 tris | 196.9 s | 1.96 s |
>
> Protons are **flat** — 1.2–2.0 s across a 100x range of triangle counts.
> Electrons scale with tessellation, reaching 11.4x the CSG cost. Same geometry
> and therefore the same per-query cost for both species, so the difference is
> query *count*.
>
> *Per-query cost in isolation* (`crates/geometry/tests/mesh_query_cost.rs`,
> 20 000 queries, no physics):
>
> | representation | `which_region` | `distance_to_boundary` |
> |---|---|---|
> | CSG | 194 ns | 894 ns |
> | mesh 256 tris | 359 ns | 3 524 ns |
> | mesh 9 216 tris | 216 ns | 7 619 ns |
> | mesh 36 864 tris | 178 ns | 10 343 ns |
>
> `which_region` is fine — flat, even *falling* with triangle count, because the
> containment voxel grid absorbs it. **`distance_to_boundary` is the hotspot**,
> 4x CSG at 256 triangles and 11.6x at 37 k. Growth is sub-linear (144x
> triangles for 2.7x cost), so the BVH is working; the problem is a large
> constant factor on ray–surface intersection versus an analytic surface.
>
> **So: electron adjoint is geometry-query-bound and inherits the full per-query
> mesh penalty; proton adjoint is physics-bound and never notices.**
>
> *Scene complexity is a second, independent term.* Holding the triangle budget
> at 55 296 **and** the occupied volume fixed, varying only how many regions
> they are split across — the shape `emit-deck` produces, with a vacuum region
> complementing every part:
>
> | parts | tris/part | `which_region` | `distance_to_boundary` | vs 1 part |
> |---|---|---|---|---|
> | 1 | 55 296 | 418 ns | 3 071 ns | 1.0x |
> | 8 | 6 912 | 514 ns | 3 547 ns | 1.2x |
> | 64 | 864 | 1 114 ns | 6 163 ns | 2.1x |
> | 216 | 256 | 2 480 ns | 13 439 ns | 4.6x |
>
> **216x the regions at identical triangle count costs 4.6x per query** — roughly
> N^0.3, so the region acceleration is working but far from free. The two terms
> attack different paths: triangle count hurts `distance_to_boundary` while
> `which_region` stays flat or improves; region count hurts **both**, and
> `which_region` worst in relative terms (6x). Extrapolating N^0.3 to the truck's
> 560 regions gives ~6-7x, which multiplied by the tessellation term is the right
> order for the >60x observed — neither term alone explains it.
>
> Both terms have since been attacked (surface-level BVH, region-referenced
> surface filter, and a crossing-side hint that removes the on-surface parity
> cast from the probe): `distance_to_boundary` went from 6.6x CSG to 2.9x at
> 36 864 triangles, and the region penalty at fixed triangles from 4.6x to
> ~2-4x. All sweeps reproduce via
> `cargo test -p geometry --release --test mesh_query_cost -- --nocapture --test-threads=1`
> (serial: the `WALK_*` counters are process-global and parallel tests corrupt
> each other's readings).
>
> **But that was the wrong target.** A controlled A/B on a quiet machine — three
> repeats each way, 10 598-triangle mesh electron — put the end-to-end win at
> only **3.5 %** (78.55 s -> 75.79 s, no overlap between the groups, dose
> bit-identical). A 2.3x query speedup buying 3.5 % of wall time puts boundary
> queries at roughly **6 % of runtime**, so they were never what made mesh
> electron transport slow.
>
> **`safety_distance` is the real cost.** It is the third geometry query on the
> hot path (`src/mc3d/track.rs`), it scans **every surface linearly** with only
> a per-mesh AABB early reject, and none of the sweeps above measured it:
>
> | parts | tris | `safety_distance` per call | vs `distance_to_boundary` |
> |---|---|---|---|
> | 1 | 256 | 3 096 ns | 4.2x |
> | 64 | 16 384 | 10 572 ns | 6.9x |
> | 216 | 55 296 | 22 037 ns | 5.9x |
> | 512 | 131 072 | 38 592 ns | 6.8x |
>
> It dominates at every scale, and the same surface BVH turns that linear scan
> into a nearest-surface query: 3.1x at 512 parts (the linear scan is kept below
> 128 surfaces, where a tight loop with an AABB reject still wins).
>
> **The end-to-end verdict: 3.6 %.** A controlled A/B of the whole optimization
> branch against its merge base — truck electrons, 561 surfaces, 2.1 M
> triangles, two repeats each way on an idle machine:
>
> | | wall |
> |---|---|
> | before (`main`) | 1001.17 s, 997.12 s — mean **999.1 s** |
> | after (all four fixes) | 962.39 s, 963.01 s — mean **962.7 s** |
>
> Geometry queries got 2–3x faster and bought 3.6 %, which puts them at roughly
> **6 % of runtime**. So the premise this work started from — "electron adjoint
> on mesh geometry is geometry-query-bound" — is **wrong**. It was inferred from
> mesh-vs-CSG wall-clock ratios without ever measuring what fraction of that
> wall clock was geometry.
>
> That leaves the real question open. Mesh electron transport is ~11x CSG, and
> per-query cost explains almost none of it, so the difference must be in **how
> many steps are taken**, not what each step costs. The untested hypothesis
> worth measuring next: `safety_distance` is what lets the stepper skip boundary
> searches, and on a tessellated surface every point is near a facet, so the
> safety radius collapses and no step can be skipped — where a CSG sphere yields
> a large radius and skips most of them. `SRTC_GEOM_STATS=1` on an `srtc mc3d`
> run already reports boundary queries versus safety-skipped steps and would
> settle it. Measure before optimizing: the two diagnoses in this section that
> were reasoned rather than measured were both wrong.
**Phase 5 viewer integration done** — Geometry tab "Import STEP" panel
(`web/src/StepImportPanel.tsx`): upload (`/api/step/upload`) → `srtc-cad
import` as a registered job (`/api/jobs/step_import`, `SRTC_CAD_BIN` env) →
parts listed with repair-outcome badges and per-part material presets → "+ Add"
places a `mesh_part` `UserShape`, which flows through scene rendering (exact
triangles via `Surface::Mesh`, not voxels), the geometry tree (group moves work
via the new `MESH … offset=x,y,z` card param), deck save/reload, and all job
runs. Imports persist on disk and are re-listed on reload
(`/api/step/imports`). viewer-server gains a default-on `step-import` feature
(→ `geometry/mesh_hdf5`; the only hdf5 cost is linking libhdf5 — srtc-rs's
build.rs pipeline stays out; `--no-default-features` restores the slim build).
Caveats: the Geant4 adjoint engine maps only primitive shields, so mesh parts
fall back to its default sphere; assembly *instances* aren't auto-placed in the
scene yet (parts are added individually; whole-assembly placement pairs with
the TLAS work).
**Phase 6 GDML/STL export done** — `srtc-cad export-gdml <geo> --out m.gdml
[--material part=G4_NIST_NAME]…` writes one `<tessellated>` solid per
prototype and one `<physvol>` per instance in a `G4_Galactic` world; materials
are NIST refs resolved by the Geant4 reader (no `<materials>` section).
`export-stl` writes per-part binary STLs (mm) for the CADMesh path. Validated
against **real Geant4 11.4.1** with the committed `geant4/gdml_probe/` tool:
all 18 as1 instances reconstruct with rotations exact to 2e-16 (the
Rz·Ry·Rx-with-reader-inverse convention is unit-tested in `gdml.rs`) and
Geant4 mass = volume × density. Deviations from the original §6 sketch:
single-file GDML instead of modular `<!ENTITY>` per-part files (fine at
current sizes; modularize when out-of-core assemblies land), and NIST
material refs instead of an emitted `<materials>` block.
**Global TLAS done** (2026-07-13) — `crates/geometry/src/accel.rs`: a lazily
built BVH over conservative region AABBs accelerates `which_region` (point
candidates only) and `distance_to_boundary` (only surfaces of regions whose
AABB the ray crosses are intersection candidates); regions without finite
bounds sit in an always-checked list, so results are **exactly** the linear
scans' (bit-identical, enforced by equivalence fuzz tests over randomized
scenes with overlaps, complements, and mesh solids —
`crates/geometry/tests/accel_equivalence.rs`, which also keeps the linear
reference implementations and an `--ignored` scaling bench: 8.9× at 2000
regions, per-crossing 15 µs vs 132 µs, growing with region count). Together
with each `TriMesh`'s internal BVH this completes the §5 two-level scheme.
Invariant: mutating `surfaces`/`regions` requires `invalidate_accel()` (the
in-crate mutators and the viewer's shape appender comply). Future: ordered
BVH traversal with best-t pruning if dense scenes show up in profiles.
**Assembly auto-placement done** (2026-07-13) — the `MESH` card gained
`instance=<index|occurrence-path>`, which applies the artifact's stored rigid
transform (rotation at last!) and implies the prototype; `srtc-cad emit-deck`
generates a complete placed-assembly scene deck (per-part materials, vacuum
gap, fitted world sphere) with deck-relative artifact paths — the committed
`examples/step/as1_scene.mcnp` loads straight into the GUI (path-loaded decks
now resolve MESH paths against the deck's own directory). The viewer's Import
STEP panel gained **“+ Add assembly”**, placing every instance as one movable
group (`UserShape::MeshPart.instance`). Verified live: 18 as1 instances render
their exact 6392 combined triangles at the correct union AABB; instance math
(index/path selection, transform + offset composition) is unit-tested against
hand-computed placements.
Notes: assembly structure comes from the Part-21 scan (no XCAF dependency was
needed after all — the plan's §2 XCAF shim function remains unimplemented);
unit detection covers SI prefixes + inch; deck `MESH` cards can reference any
prototype by name (`part=plate`), but a card that places a *whole assembly*
with its instance transforms is future work, paired with the still-missing
global TLAS (`distance_to_boundary` remains brute-force — fine at current deck
sizes, required before spacecraft-scale assemblies).
Covers STEP part/assembly import, parallel
conversion at 10s-of-GB scale, part repair, runtime tracking on tessellated
solids, and GDML export for Geant4 interchange.

## 0. Decisions up front

| Question | Recommendation | Why |
|---|---|---|
| Build a STEP reader from scratch? | **No — use OpenCASCADE (OCCT)** | STEP AP203/214/242 + a B-rep kernel + shape healing is a multi-year, ~million-LOC effort. OCCT is the only open-source stack with all three (STEPCAFControl reader, ShapeFix/Sewing healing, BRepMesh tessellation). LGPL-2.1-with-exception — fine to link. |
| Where does OCCT live? | **Isolated converter, not in `srtc-rs`** | Keep the heavy C++ dep out of the main build (same philosophy as `viewer-server` depending only on `geometry`). New workspace crate `srtc-cad` producing the `srtc-cad` binary; the main `srtc` binary and viewer invoke it as a subprocess (the viewer already subprocesses `srtc` via its job registry). A crashed/leaking OCCT worker then can't take down a simulation or the server. |
| Runtime geometry representation | **Tessellated solids (watertight triangle meshes) + two-level BVH**, side by side with existing CSG | Converting B-rep → CSG primitives is not feasible in general. Meshes are what Geant4 (G4TessellatedSolid), PHITS, and every ray tracer consume. Import cost is paid once at conversion time, not per run. |
| Interchange with Geant4 | **Yes — GDML export with per-part modular files** | GDML supports `<tessellated>` solids, assemblies, and materials, and Geant4 reads it natively. Details/caveats in §6. GDML is the *export* format, not our internal one. |
| Internal artifact format | **HDF5 mesh library** (`geometry.h5`) | Consistent with everything else in SRTC; binary, chunked, compressible, partially loadable. A 10 GB STEP file must never be re-parsed at simulation start. |

## 1. Architecture

```
                    ┌───────────────────────────────────────────┐
 user.step ───────▶│ srtc-cad (OCCT, C++ FFI, separate binary) │
 (10s of GB)       │  1. streaming Part-21 scan (pure Rust)     │
                    │  2. product-tree split → per-part jobs    │
                    │  3. N worker processes: transfer → heal   │
                    │     → mesh → watertight check             │
                    └───────────────┬───────────────────────────┘
                                    │
                    geometry.h5 ────┤────▶ import_report.json
                    (prototype meshes,      (per-part: healed /
                     instance tree,          degraded / failed)
                     names, transforms)
                                    │
              ┌─────────────────────┼──────────────────────┐
              ▼                     ▼                      ▼
       crates/geometry        viewer (three.js       srtc-cad export-gdml
       MeshSolid + BVH        renders meshes          → .gdml + materials
       (mc3d tracking)        directly; material         for Geant4
                              mapping UI)
```

### Conversion is offline and cached

`srtc-cad import assembly.step --out assembly.geo/` runs once. Simulation decks
then reference the artifact:

```
* deck syntax (extends the existing MCNP-style deck)
mesh 100 file=assembly.geo part="SolarPanel*" material=Al importance=1
```

Part selection by name/glob against the STEP product tree; material assignment
lives in the deck (or a viewer-edited mapping file), because STEP files from
real CAD systems almost never carry usable material/density data.

## 2. srtc-cad: the OCCT boundary

Rust ↔ OCCT via the `opencascade-rs` bindings **where they suffice**, plus a
thin `cxx` shim for the pieces they don't cover (bindings are geared toward
modeling, not data exchange). The shim exposes exactly five operations — keep
it minimal so OCCT version bumps stay cheap:

1. `read_step_xcaf(path) -> XdeDoc` — STEPCAFControl_Reader into an XCAF
   document: assembly structure, instance transforms, product names, colors,
   (rare) material/density.
2. `heal(shape, tol) -> shape` — `BRepBuilderAPI_Sewing` + `ShapeFix_Shape` +
   `ShapeUpgrade_UnifySameDomain`.
3. `mesh(shape, lin_defl, ang_defl) -> IndexedMesh` —
   `BRepMesh_IncrementalMesh` with `InParallel=true`, extract triangulations.
4. `is_valid_solid(shape) -> bool` — `BRepCheck_Analyzer`.
5. `bbox / volume / area(shape)` — for sanity checks and repair heuristics
   (a healed part whose volume changed >X% gets flagged).

Everything else — Part-21 scanning, splitting, scheduling, mesh repair,
welding, BVH build, HDF5 writing, GDML writing — is pure Rust.

## 3. Scaling to 10s-of-GB assemblies (parallelism)

OCCT's STEP reader is effectively single-threaded and holds the whole entity
graph in RAM (rule of thumb 5–10× file size). Feeding it a 30 GB monolith is a
non-starter. The pipeline therefore never gives OCCT the whole file:

**Stage 1 — streaming Part-21 scan (pure Rust).** ISO 10303-21 DATA sections
are line-oriented `#id = ENTITY(args);` records. Memory-map + chunked scan to
build: (a) the entity reference graph (just `#id → [#refs]`, u32 pairs — a few
GB of edges for a 30 GB file, fine), (b) the product tree from
`PRODUCT_DEFINITION` / `NEXT_ASSEMBLY_USAGE_OCCURRENCE`, (c) byte offsets of
every entity. This scan itself parallelizes over chunks.

**Stage 2 — prototype deduplication.** Spacecraft assemblies are dominated by
instancing (one fastener referenced 10,000 times). Group occurrences by
`PRODUCT`; each unique product is converted **once** and instanced by
transform. This is the single biggest time/memory win and also what makes the
runtime BVH (§5) and GDML export (§6) tractable.

**Stage 3 — split + fan out.** For each unique product, take the transitive
closure of its entity subgraph and write a small self-contained STEP file to a
spool dir (closures overlap via shared geometry; acceptable duplication).
A supervisor fans these out to **N worker processes** (`srtc-cad worker`),
each doing transfer → heal → mesh → repair for one part.

Process- (not thread-) level parallelism is deliberate:
- OCCT is not reliably thread-safe across independent documents in one process;
- a segfault or runaway allocation on one pathological part kills one worker,
  not the import — the supervisor records the failure and moves on;
- a manifest (`parts.json`: pending/done/failed + content hash) makes the whole
  import **resumable**, which matters when a 30 GB conversion runs for hours.

Meshing tolerances (`--lin-defl`, `--ang-defl`) are per-import and per-part
overridable. Transport needs far coarser tessellation than rendering — default
should target chord error ≪ the thinnest shielding wall, not visual quality.
Optional quadric decimation (volume-preserving) as a post-pass for parts that
tessellate into millions of triangles.

## 4. Repair pipeline (per part, escalating)

Each rung is attempted only if the previous one failed; every part's outcome is
recorded in `import_report.json` and surfaced in the viewer.

1. **B-rep healing (OCCT):** sew with increasing tolerance → `ShapeFix_Shape`
   → re-check solid validity. Fixes the common CAD export sins (unsewn faces,
   bad orientations, tiny edges/gaps).
2. **Mesh anyway, repair the mesh (Rust):** tessellate the (possibly open)
   shell, then weld duplicate vertices, unify winding via ray parity, fill
   small holes (< tolerance) by ear-clipping boundary loops. Most "unhealable"
   B-reps yield perfectly usable transport meshes this way.
3. **Tolerant tracking instead of watertightness:** parts that still aren't
   two-manifold get flagged `degraded`; runtime point-membership for degraded
   parts uses the **generalized winding number** (robust to cracks/overlaps)
   instead of ray parity. Slower, correct-ish, never leaks particles.
4. **Last resort:** convex hull (or user-chosen: skip / bounding box), flagged
   `failed:hulled` with the volume delta reported — the user decides whether a
   hulled bracket matters for their dose calc.

## 5. Runtime: MeshSolid in crates/geometry

New alongside the implicit `Surface` set:

- `MeshPrototype { vertices, triangles, blas: Bvh }` — one per unique part,
  loaded (lazily, by part selection) from `geometry.h5`.
- `MeshInstance { prototype_id, transform, region_id }`.
- Two-level BVH: TLAS over instance AABBs, BLAS per prototype (rays transformed
  into prototype space — instancing costs no memory). Build with the `parry3d`
  or `bvh` crate to start; embree bindings are a later optimization if needed.

Integration points are exactly the two queries mc3d uses today
(`crates/geometry/src/geometry.rs`): `which_region(p)` gains a TLAS point query
(parity or winding test in the BLAS); `distance_to_boundary(origin, dir, …)`
gains a TLAS ray cast whose nearest hit competes with the CSG surface hits.

~~⚠ The current implementations are brute force~~ **Done** — see the TLAS
entry in the status block: `accel.rs` covers CSG regions and mesh parts alike,
with the linear implementations retained as fuzz-tested references.

Precedence rule for overlaps (CSG region vs mesh, mesh vs mesh): explicit
`importance`-style priority on the deck card, error on ambiguous ties at load
time — silent overlap resolution is how transport codes grow haunted geometry.

## 6. GDML export for Geant4

`srtc-cad export-gdml assembly.geo/ --out assembly.gdml` — agreed that this is
worth having; SRTC already drives Geant4 (`SRTC_G4_BIN` adjoint engine), so an
imported spacecraft becomes cross-checkable against Geant4 immediately.

- Each unique prototype → one `<tessellated>` solid; occurrences →
  `<physvol>` with transforms (GDML has no true assembly-instancing of solids,
  but solid-level dedup gives the same win).
- **Modular files:** GDML supports external file entities
  (`<!ENTITY part SYSTEM "part.gdml">`). Emit one file per prototype + a
  top-level assembly file. A monolithic multi-GB XML would be unusable.
- Materials from the SRTC mapping (name, density, composition) → `<materials>`.
- Caveats to document for users: G4TessellatedSolid tracking is slow on huge
  meshes (Geant4 11's G4TessellatedSolid+voxelization helps; recommend our
  decimated LOD for export), and XML inflates mesh data ~10×. Offer
  `--stl-bundle` as an alternative (per-part STL + GDML skeleton) since the
  widely-used CADMesh path in Geant4 consumes exactly that.

## 7. Viewer integration

The workflow GUI already has deck editing + job registry + subprocess pattern:

- Geometry tab: "Import STEP" → upload → `srtc-cad import` as a registered job
  with streamed progress (parts done/failed), reusing `jobs.rs`.
- Render prototypes as instanced `THREE.InstancedMesh` — *easier* than the
  current CSG rendering path, and LOD-decimated meshes keep 10k-part scenes
  interactive.
- Material-mapping panel: product-tree browser, glob rules
  (`"*bracket*" → Al6061`), unassigned parts highlighted.
- Repair report panel from `import_report.json` (healed / degraded / hulled),
  click-to-isolate.

## 8. Phasing

| Phase | Deliverable | Proves |
|---|---|---|
| 1 | `srtc-cad` crate + shim: single-part STEP → healed mesh → HDF5 + report. CLI only. | OCCT FFI works; heal/mesh quality on real parts |
| 2 | `MeshSolid` + two-level BVH in `crates/geometry`; TLAS over existing CSG too; deck `mesh` card; mc3d tracks through a meshed part (validate: mesh sphere vs analytic CSG sphere dose, existing raytrace harnesses) | runtime correctness + the scaling fix |
| 3 | Assembly import: Part-21 scanner, product-tree split, dedup, parallel workers, resumable manifest | 10s-of-GB scale path |
| 4 | Repair escalation ladder (§4) incl. winding-number degraded tracking | dirty real-world CAD |
| 5 | Viewer: import job, instanced rendering, material mapping, repair report | end-user workflow |
| 6 | GDML (+STL bundle) export; cross-check an imported geometry SRTC-vs-Geant4 with the existing dose-depth harnesses | interchange |

Phases 1–2 are independently useful (single-part import covers plenty of use
cases) and de-risk everything downstream; 3–4 are where the "extremely large
spacecraft" requirements land.

## 9. Risks

- **opencascade-rs coverage** — data-exchange (XCAF) bindings may be thin;
  budget for the cxx shim from day one rather than discovering it in Phase 3.
- **Watertightness is the whole game** for parity-based tracking; the
  winding-number fallback (§4.3) is the safety net — implement it early, not
  as an afterthought.
- **Entity-closure splitting** (§3 Stage 3) can duplicate shared geometry
  across part files; if spool size explodes on some CAD exporter's output,
  fall back to batching sibling parts per worker.
- **STEP dialect zoo** — AP214 vs AP242, exporter quirks (NX, CATIA, Creo,
  SolidWorks). Collect a corpus of real spacecraft-adjacent STEP files early
  and make it a test fixture set (small ones committed, big ones fetched like
  ENDF data).
