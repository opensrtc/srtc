# MCNP geometry for ray-trace

Ray-trace mode can use **MCNP-style cell/surface definitions** instead of analytic
sphere/cube/slab models. Geometry is parsed by the [`geometry`](../crates/geometry/)
crate (same CSG engine as 3D Monte Carlo) and walked ray-by-ray to accumulate
areal depth τ [g/cm²] per material.

See also: [raytrace.md](raytrace.md), [examples/raytrace/mcnp_cube.deck](../examples/raytrace/mcnp_cube.deck).

---

## Enabling

```bash
cargo test --features geometry_3d
cargo run --features geometry_3d -- raytrace -i examples/raytrace/mcnp_cube.deck
```

Set `RAYTRACE GEOMETRY=MCNP` and supply geometry via one of the deck cards below.

---

## Deck cards

### `MCNP_GEOMETRY`

Inline block or external file:

```text
MCNP_GEOMETRY BEGIN
1  182 -2.699  -1           imp:n=1   $ Al cube
2  0          1           imp:n=0   $ outside world
c
1  RPP -0.5 0.5 -0.5 0.5 -0.5 0.5
END
```

```text
MCNP_GEOMETRY FILE=shield.mcnp
```

### `SURFACES` / `CELLS`

Alternative section syntax (lines are appended to the MCNP geometry text):

```text
SURFACES
1  RPP -0.5 0.5 -0.5 0.5 -0.5 0.5
2  PZ 0.0
END

CELLS
1  182 -2.699  -1 -2
2  27  -8.96   -1  2
3  0          1
END
```

### `MCNP_MATERIAL`

Map traditional MCNP `m1`, `m2`, … numbers to srtc materials:

```text
MCNP_MATERIAL ID=1 MATERIAL=IRON
MCNP_MATERIAL ID=2 MATERIAL=WATER
```

Alternatively, put the srtc [`MaterialKind`](../src/physics/materials.rs) numeric id
directly in the cell card (e.g. `182` for aluminium).

### Materials and void

No run starts until every cell has a material and a density.

- **An unknown material number is an error** that names the cell. A material of your own
  needs `SRTC_USER_MATERIALS_DIR` to point at its definition; without it the number is
  unknown. (Up to v0.1.9 such a cell was traced as empty space, without a message.)
- **Void is material `0`**, written `<cell> 0 <region>`, with no density. The run prints a
  warning that lists the void cells inside the model.
- **A card without its density** reads its first surface as the density. The run is refused
  when that number is a whole number, a surface of the deck, and more than 10% from the
  material's own density. If it is the density you mean, write it with a decimal point,
  such as `-2.0`.

### Detector position (Cartesian)

Detector origin [cm] for ray casting:

```text
DETECTOR MATERIAL=SI THICKNESS_CM=0.01 X=0 Y=0 Z=0
RAYTRACE DETECTOR_X=0 DETECTOR_Y=0 DETECTOR_Z=0
```

`FC` point detectors inside MCNP geometry blocks are also parsed (`FC1 TYPE POINT 0 0 0`).

---

## Surface types (phase 1)

| MCNP | Meaning |
|------|---------|
| `PX d` | Plane x = d |
| `PY d` | Plane y = d |
| `PZ d` | Plane z = d |
| `SO r` | Sphere at origin, radius r |
| `S cx cy cz r` | General sphere |
| `CX/CY/CZ r` | Infinite cylinder on axis |
| `RPP xmin xmax ymin ymax zmin zmax` | Rectangular parallelepiped (macrobody) |
| `SPH cx cy cz r` | Sphere macrobody |
| `RCC vx vy vz hx hy hz r` | Right circular cylinder macrobody |
| `BOX vx vy vz a1x a1y a1z a2x a2y a2z a3x a3y a3z` | Box macrobody: corner `v` plus three mutually orthogonal edge vectors (an arbitrarily rotated prism) |
| `MESH file=<geometry.h5> [part=…] [scale=…]` | Imported STEP part (`srtc-cad import`); needs the `mesh_hdf5` feature, on via `geometry_3d` |

Additional types are supported by the parser (`crates/geometry/src/parser.rs`) but are
less used in verification decks, and two differ from MCNP's card layout:

| Card | Meaning |
|------|---------|
| `P a b c d` | General plane `ax + by + cz = d` |
| `GQ a b c d e f g h j k` | General quadric |
| `KX/KY/KZ apex t` | Cone on the coordinate axis, apex at that axis coordinate. `t` is the slope (tangent of the half-angle), **not** MCNP's t² |
| `TX/TY/TZ R r` | Circular-section torus centred at the origin, about that axis. Only two parameters — an MCNP-style `TX x y z A B C` card is read as R = x, r = y |

---

## Cell syntax

```text
<cell_id>  <material_id>  <density>  <surface senses...>  [imp:...=value]
```

- **Material** `0` = void; **importance** `imp:...=0` marks the outside/world (kill) cell.
- **Sense**: `−n` = inside surface n (negative half-space); `+n` or bare `n` = outside (positive).
- **Density**: as in MCNP, a negative value is g/cm³ and a positive value is atoms/(barn·cm).
  The cell's density overrides its material's (the library value, or a `MATERIAL … DENSITY_G_CM3=`
  card), so one material can be a solid part in one cell and a foam in another.
  - A positive value is converted with the material's composition. One above 0.5 atoms/b-cm is
    refused: nothing is that dense, so it is a g/cm³ value missing its minus sign.
  - The raytrace and the viewer's mass and ray tools use the cell's density. The 3D Monte Carlo
    (`srtc mc3d`) still runs every material at the material's own density, and refuses a deck with a
    cell more than 0.5% away from it rather than run it at the wrong density (#39).
  - SRTC before 0.1.7 wrote g/cm³ without the minus sign. The viewer re-signs a saved project
    when it loads one; a deck file written by an older version needs the minus signs added.

Example — Al shell between r = 5 and r = 10 cm:

```text
1  271 -7.874  -1
2  11  -1.0     1 -2
3  0            2 -3
4  0            3           imp:n=0
c
1  SO 5.0
2  SO 10.0
3  SO 20.0
```

---

## Geometry build rules

Rules a deck must satisfy for the 3D MC / adjoint transport and the web viewer to
load and score it correctly.

### World region + graveyard

- Every deck needs an **outermost world region** whose bounding surface encloses all
  other geometry, and a **graveyard (kill) cell** — `imp=0`, material `0` (void) —
  in the space outside it. Tracks that reach the graveyard are terminated.
- The world/graveyard is what stops particles that miss the assembly; without it,
  tracks can escape before interacting with all geometry and the run under-scores.

### World auto-sizing (viewer)

When a deck is saved through the viewer, the world surface is resized automatically
(`viewer-server` `auto_size_world`):

- The bounding box is computed over **every non-world region's AABB**.
- The world becomes a sphere (`SPH cx cy cz r`) centered on that bbox, with
  **radius = the largest single-axis extent** ("major dimension"). The world
  **diameter is therefore ≥ 2× the major dimension**, and the assembly's bbox
  half-diagonal (≤ 0.87·major) sits comfortably inside with ≥ major/2 of void margin
  per side. Radius is floored at `1.0` cm for degenerate/tiny assemblies.
- The rewritten card is tagged `$ auto-sized world (>=2x major dim)`. Only the world
  region's bounding surface is replaced; all other surface and cell cards are left
  untouched.

### Coordinates

- Surface and macrobody coordinates **may be negative** — build geometry anywhere in
  space, not just the positive octant (e.g. a stack centered on the origin with cells
  at negative z).

### Materials

- Cell material ids must resolve to a material present in the multigroup library
  (`data/processed/<lib>/multigroup_coupled.h5`), e.g. **182 = Al, 269 = W, 271 = Fe,
  88 = Si**. Material `0` is void.
- An id **not** in the library is never transported silently as something else.
  `srtc mc3d` first builds multigroup data for every missing material on demand
  (~1.4 s each, merged into the library and re-stamped; `src/main.rs`, before
  `check_physics_data`). If that cannot run — the deployed container carries no raw
  ENDF/JENDL inputs — the run is **refused**, naming the material and the
  `srtc data build-multigroup` command that would add it. (The engine's own lookup,
  `MultigroupXs::matrices`, still falls back to the default material; the refusal
  exists so it is never reached with a missing id.)

### Macrobodies and senses

- **RPP** requires ordered bounds: `xmin < xmax`, `ymin < ymax`, `zmin < zmax`.
- Cell sense `-N` = **inside** surface/body N (negative half-space); `+N` or bare `N`
  = **outside**. For a macrobody, `-N` is the region enclosed by the body.

### Detectors

- Place point detectors (`FC ... TYPE POINT x y z`) **inside** a material region, not
  exactly on a surface/material boundary — a detector on a boundary can read zero.
  Nudge it just inside (e.g. `-101E-4` instead of the boundary at `-100E-4`).

---

## Ray-trace path

From the detector point, each ray direction is walked through CSG regions. Every
non-void segment contributes `τ = ρ · ℓ` [g/cm²]. Results feed the same dose-depth
and spectrum estimators as analytic geometry modes.

---

## Gaps vs full MCNP

| Supported | Not yet |
|-----------|---------|
| Planes PX/PY/PZ/P, spheres SO/S, on-axis cylinders CX/CY/CZ, on-axis cones KX/KY/KZ, origin-centred tori TX/TY/TZ, GQ | Off-axis cylinders/cones (`C/X`, `K/X`, …), `SQ`, elliptical-section or off-centre tori |
| Macrobodies RPP, SPH, RCC, BOX; `MESH` (imported STEP parts) | Macrobodies RHP/HEX, TRC, WED, REC, ELL, ARB; arbitrary lattice/universe fills |
| Cell booleans `:`, `#`, parentheses | Periodic surfaces, embedded universes |
| FC point/surface/volume detectors | Full tally card suite |
| Cartesian detector from deck | Rotated/transformed surfaces (TR cards) |

Incremental additions can extend `crates/geometry/src/surface.rs` and the deck
parser without changing the ray-trace API.
