# Example STEP and IGES files for `srtc-cad import`

Import any of these with (build the tool first: `cargo build -p srtc-cad --release`):

```bash
./target/release/srtc-cad import examples/step/box_10x20x30mm.step --out /tmp/box_import
```

which writes `geometry.h5` (welded triangle meshes, cm units) and
`import_report.json` (per-part clean/healed/degraded/failed outcome). See
`docs/STEP_IMPORT_PLAN.md` for the pipeline design.

| File | What it is | Expected outcome |
|---|---|---|
| `box_10x20x30mm.step` | 10×20×30 mm box (6 cm³ exactly) | `clean`, watertight, exact volume |
| `cylinder_r5_h20mm.step` | r=5 mm, h=20 mm cylinder (0.5π cm³) | `clean`; mesh volume slightly under analytic (inscribed tessellation — tighten with `--ang-defl-deg`) |
| `open_box_unhealable.step` | Box shell with one face deleted | `degraded` by default (60 mm hole > the 5 mm `--max-hole-perimeter-mm` threshold); runtime tracking auto-switches to winding-number containment. `--max-hole-perimeter-mm 100` ear-clips it shut (`healed`, exact 6 cm³); `--degraded bbox` swaps in a bounding-box stand-in (`fallback`) |
| `box_10x20x30mm.igs` | The same box as IGES, written as six loose trimmed surfaces (entity 144), the form most CAD systems export | `healed`: the faces are sewn into one closed solid, watertight, exact 6 cm³ |
| `as1_assembly.stp` | The classic AP214 "as1" bolted-assembly test case (plates, brackets, bolts, nuts), via the [STEPcode test data](https://github.com/stepcode/stepcode) | 5 unique prototypes (`nut`, `rod`, `bolt`, `l-bracket`, `plate`), all `clean`, + 18 placed instances in `/instances`; converted by parallel worker processes with a resumable spool. `--flat` restores the single-compound behavior |

The synthetic files were generated with `srtc-cad make-test-step` (an output named
`.igs` is written as IGES) and can be regenerated at any time; they are also what the
`srtc-cad` round-trip tests build internally.

## IGES

`srtc-cad import` reads `.igs` / `.iges` as well as STEP, chosen by the file
extension, through the same heal → mesh → repair pipeline. Three differences from STEP:

- **Assembly structure only as subfigures.** IGES groups entities with subfigure
  definitions (entity 308) placed by instances (408). Those are read: a definition
  used several times becomes one part with several placements, and named definitions
  give the tree and the parts their names (`srtc-cad make-test-step asm.igs --shape
  subfigures` writes a small example). Unnamed levels are called `group_N`, unnamed
  bodies `body_N`. A file with no subfigures is a flat list of parts, each placed once.
- **Bodies are found by sewing.** Within one level each manifold solid is a part; the
  remaining surfaces are sewn (`--sew-tol-mm`) and every connected shell is a part.
  Surfaces that join nothing at that tolerance are collected into one last part.
- **Usually surfaces, not solids.** Most IGES exports are loose trimmed surfaces, so
  expect `healed` where the same part from STEP would be `clean`, and `degraded` where
  the surfaces do not close. Prefer STEP when the CAD system offers both.

## Whole-assembly placement (`instance=` + `emit-deck`)

Every occurrence in an assembly artifact can be placed with its stored rigid
transform via `instance=<index|occurrence-path>` on the MESH card, and
`srtc-cad emit-deck` generates a complete scene deck:

```bash
./target/release/srtc-cad import examples/step/as1_assembly.stp --out examples/step/as1_assembly.geo
./target/release/srtc-cad emit-deck examples/step/as1_assembly.geo --out examples/step/as1_scene.mcnp \
    --material plate=182:2.6989 --material l-bracket=182:2.6989 \
    --material bolt=271:7.874 --material nut=271:7.874 --material rod=271:7.874
```

> **Material ids are compendium ids, not atomic numbers.** `182` is aluminum,
> `271` iron, `88` silicon — see `data/compendium/materials.csv`. Passing the
> element's Z picks an unrelated material (13 is Tissue-Equivalent Gas, 26 is
> Methanol), and the cell-card density does **not** save you: `Region` stores no
> density, so raytrace and mc3d both resolve it from the material.

**`as1_scene.mcnp` is committed** (run the `import` above once to build the
gitignored artifact it references): 18 placed instances, per-part materials, a
vacuum gap, and a fitted world sphere. Load it in the GUI by entering
`examples/step/as1_scene.mcnp` in the deck loader — or skip the deck entirely
and use the Import STEP panel's **“+ Add assembly”** button, which places all
instances as one movable group.

## Exporting to Geant4

```bash
./target/release/srtc-cad export-gdml as1.geo --out as1.gdml \
    --material plate=G4_Al --material bolt=G4_STAINLESS-STEEL
./target/release/srtc-cad export-stl as1.geo --out as1_stl/   # CADMesh path
```

GDML holds one tessellated solid per prototype + every assembly instance
placed in a `G4_Galactic` world; materials are Geant4 NIST names. Validate a
file against a real Geant4 install with `geant4/gdml_probe/`.

## Using an imported mesh in a simulation (`MESH` card)

Imported parts are referenced from MCNP-subset geometry with a `MESH` surface
card; negative sense = inside the part, exactly like any other surface:

```
1  182 -2.699  -1   imp:n=1   $ Al part
2  0           1   imp:n=0   $ outside world
c
1  MESH file=box_10x20x30mm.geo/geometry.h5 part=p0000 [scale=1.0]
```

`file=` is resolved relative to the deck; `part=` accepts the HDF5 group id
(`p0000`) or the part name from the import report, and may be omitted for
single-part artifacts. `mesh_box_raytrace.deck` is a runnable demo (import the
box first, as in its header comment); it produces bit-identical dose to the
equivalent analytic `RPP` deck.

