# Viewer: linear geometry→simulation workflow — fix plan

Goal (user, 2026-07-16): make define-geometry → run-simulation **linear** and
unblock the reported quirks. Four workstreams, ordered so each lands as its own
PR with the quick ergonomic wins first.

## V1 — input ergonomics + context menu (small, immediate)

**Numeric fields reject `-`, `1e-3`, engineering notation.** Root cause: every
size/position box is `<input type="number">` with
`onChange={parseFloat(e.target.value) || 0}` — transitional strings ("-",
"1e", "2.5e-") parse to NaN and are instantly overwritten with 0, so the minus
sign "doesn't work". Fix: a shared `<NumField>` component —
- `type="text"` with `inputMode="decimal"`, local string state;
- commits on blur/Enter when `Number(text)` is finite (accepts `-1.2`,
  `3e-2`, `1.5E6`), reverts on Escape;
- red outline while unparseable; never force-writes 0.
Replace at every numeric site: GeometryExplorer XYZ/properties, ShapeBuilder,
DetectorsTab positions, RaysPanel, StepImport scale.

**Mac context menu closes on ctrl+click release.** The explorer closes its
menu via `onClick` on the container — macOS ctrl+click dispatches that click
on release. Fix: close on `window mousedown` outside the menu element
(ref-contains check, the same pattern `MenuBar::DropMenu` already uses), and
swallow the synthetic click that follows the opening right-click.

## V2 — run-readiness banner (make the blockers visible)

`runValidation.ts` already derives the blocking problems (no detector, no
material, no spectrum, …) but they render only inside the Raytrace/Adjoint
tabs after scrolling. Add a persistent **readiness strip** under the top menu:
- three goal chips — `Raytrace · Adjoint · Dose curve` — each green
  (ready) or showing `N missing`;
- expanding a chip lists the remaining required selections, each item a
  **link that opens the right panel** (e.g. "No environment spectrum → opens
  Environment");
- reuse/extend `runValidation.ts` so the strip and the tabs share one source
  of truth; add the adjoint-specific requirements (data dir present, detector
  material assigned) that today only surface as run errors.
This is the backbone of the "linear" feel: the strip is effectively a
checklist that walks the user Geometry → Materials → Detectors → Environment
→ Run.

## V3 — materials: full compendium + user-defined materials

**Any compendium material assignable.** The server already loads the full
compendium CSV (`list_materials` / `list_forward_materials`, with a
`prebuilt` high-fidelity flag). Unify every material dropdown (shape builder,
explorer bulk-assign, detectors) on the full list with a searchable select
(type-ahead; hundreds of entries don't work as a flat `<select>`), showing the
fidelity badge: `prebuilt` (tabulated hadronic) vs `analytic` (elemental
fallback) vs `adjoint-ready` (present in `multigroup_coupled.h5`).

**User-defined materials (atom-percent builder).**
- UI: "New material…" in the material selects opens a builder dialog — a
  **periodic-table grid** (clickable element tiles; the compendium's
  `material_elements.csv` already gives Z/A/mass data) + per-element **atom %**
  rows + density [g/cm³] + name. Atom % → weight fractions via atomic masses
  (the registry's `ElementFraction` carries both, so both are stored).
- Server: `POST /api/materials` appends to a `user_materials.csv` in the work
  dir (ids allocated in a reserved range above the compendium); `load_materials`
  merges compendium + user file, so persistence and listing come free.
  `DELETE /api/materials/{id}` for cleanup.
- Physics reach, stated honestly in the UI:
  - raytrace + 1D forward work immediately (analytic elemental synthesis
    already covers non-prebuilt compendium entries — same path);
    *(superseded 2026-11-27/12-02: there is no analytic fallback any more; an
    unbuilt material is built by `POST /api/jobs/build_material` or refused —
    see CLAUDE.md "Material data is never borrowed")*
  - **3D adjoint needs multigroup data**: the builder shows "adjoint: needs
    build" with a one-click server job running
    `srtc data build-multigroup --materials <name>` (same job plumbing as
    dose-depth curves); the badge flips to adjoint-ready when the h5 gains
    the material.

## V4 — linear workflow polish (after V1–V3) — DONE

- Top-menu function entries are numbered in workflow order: **1 Geometry**
  (insert shape) · **2 Materials** (user-material builder) · **3 Detectors** ·
  **4 Environment** · **5 Run**.
- The readiness strip is now a stepper (`runValidation.workflowSteps`): four
  numbered chips matching the menu, ✓ when complete / "— N" expanding to the
  missing selections (items open the fixing panel), plus a **▶ 5 Run** chip
  that lights up when everything is ready.
- The Raytrace and Adjoint panels are consolidated under one **Run** dock panel
  with an engine chip toggle (Raytrace = fast curve-folded estimate, Adjoint MC
  = full 3D multigroup) — exactly one place to start a simulation.

## Sequencing & effort

| PR | scope | size | status |
|---|---|---|---|
| V1 | NumField + context-menu persistence | small (1 component + swaps) | merged (#132) |
| V2 | readiness strip + validation unification | medium (frontend only) | merged (#132) |
| V3a | searchable full-compendium selects + fidelity badges | medium | merged (#133) |
| V3b | user materials: periodic-table builder + server CRUD + adjoint build job | large | this PR |
| V4 | workflow ordering/stepper polish | small | this PR |

### V3b implementation notes

- **Runtime contract**: `SRTC_USER_MATERIALS_DIR` points at a directory holding
  `user_materials.csv` + `user_material_elements.csv` (compendium schemas, ids ≥ 411).
  The srtc binary's embedded registry and srtc-data's disk compendium both merge
  these at load, so name/id resolution, analytic 1D physics, on-demand pointwise
  synthesis, and multigroup builds all cover user materials. The viewer stores the
  files in its work dir and sets the env on every srtc subprocess job.
- **Adjoint gating**: `runValidation.adjointMaterialProblems` BLOCKS adjoint runs
  for user materials missing from `multigroup_coupled.h5` (the builder offers a
  one-click `build-multigroup --merge` job; `--merge` unions with the mesh-compatible
  materials already in the file). Compendium materials without multigroup data warn
  (the 3D engine substitutes its default material — legacy behavior, now surfaced).
- **Synthesis fixes shaken out by V3b testing**: `element_atomic_mass` had a 26.0
  fallback for all but 10 elements (isotope hints like S-26 → hard failure; wrong
  dominant isotopes otherwise) — replaced with the full Z=1–98 standard-weights
  table; `build_hadronic_rows` now skips (with a warning) elements whose
  charged-particle ENDF evaluations don't exist (e.g. S in SS304L) instead of
  failing the whole material; `PhysicsTables` load skips table rows for material
  ids this process doesn't know (user materials synthesized by another session).

Accuracy note: custom-material *adjoint* runs are gated behind the explicit
multigroup build so the physics guarantees (validated multigroup pipeline)
hold — no silent analytic substitution in the adjoint path.
