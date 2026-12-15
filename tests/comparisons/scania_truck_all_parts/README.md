# Scania 6x4 truck, all aluminium — raytrace vs 3D adjoint in every part

A CAD-scale consistency test of SRTC's two independent dose paths on identical
geometry: a silicon point detector inside every placed part of a 560-instance,
2.1 M-triangle STEP import, the whole assembly made aluminium, AP9 trapped
protons.

- **Raytrace leg** — `srtc raytrace`, 180 × 90 rays per detector, transporting
  the AP9 spectrum through each ray's own material segments with per-material
  tables (the deterministic method, the raytrace's only dose method since
  2026-11-27). A proton dose-depth curve from the **1D SRTC forward MC**
  (`srtc dose-depth-curve`, `spherical_4pi`, Si detector) rides along as the
  `curve_dose_rad_day` cross-check; the published run before that date used the
  curve as the dose and read 1.10 above 1 rad/day and 1.87 at an unshielded
  line of sight, where the per-material method reads 1.00 and 0.99.
- **Adjoint leg** — `srtc detector-report`, one pure-adjoint proton pass over
  every kept detector, same AP9 environment.

The point is the **raytrace/adjoint ratio per detector**, not the absolute dose
to a truck. Results: `RESULTS.md`. Gate: `tests/scania_truck_all_parts.rs`.

**Geometry.** `test_geometry/Scania-8x4.stp` (294 MB; its assembly root is
named "Scania 6x4"), 188 part shapes, 560 placed instances, 3.0 × 8.2 × 4.1 m.
Gitignored: re-import it as in step 1.

## Reproduce

```bash
# 1. Import the CAD at 1 mm tessellation (~66 s; 2.09 M triangles)
cargo build --release --features geometry_3d && cargo build --release -p srtc-cad
./target/release/srtc-cad import test_geometry/Scania-8x4.stp \
    --out test_geometry/scania_coarse.geo --lin-defl-mm 1.0 --ang-defl-deg 30

# 2. Aluminium deck, CAD surface bodies voided (see Caveat 1). The committed
#    truck_al_voided.mcnp is this output with its MESH path made repo-relative.
cd tests/comparisons/scania_truck_all_parts
../../../target/release/srtc-cad emit-deck ../../../test_geometry/scania_coarse.geo \
    --out truck_al.mcnp --default-material 182:2.6989
python3 void_shell_parts.py --geo ../../../test_geometry/scania_coarse.geo \
    --deck truck_al.mcnp --out truck_al_voided.mcnp

# 3. A point inside every placed part (ray-cast inside segments, most clearance)
python3 site_all_parts.py --geo ../../../test_geometry/scania_coarse.geo \
    --out detectors_all_parts.csv

# 4. Engine check: which part each point actually lands in (writes resolved_regions.csv)
cd ../../..
cargo test --release --features geometry_3d --test scania_truck_all_parts \
    every_detector_resolves_to_its_own_part

# 5. Both legs and the comparison on the published 100-detector subset
#    (~6 h on 96 cores, almost all adjoint)
python3 tests/comparisons/scania_truck_all_parts/run_study.py \
    --only "$(cat tests/comparisons/scania_truck_all_parts/subset_100.txt)"
```

Every kept detector (409) takes ~3 h on 48 cores with today's engine
(`run_study.py --force --jobs 48`); the published results (2026-11-28) are that
full run. `subset_100.txt` is the earlier published subset — 100 detectors
chosen evenly on a log scale of raytrace dose (0.01–52 rad/day) — kept for
quick reruns.
`run_study.py --only inst012,inst200` runs any subset (the gated test does);
each step is skipped when its output exists, `--force` redoes it.

## What this study found

The first full run (409 detectors, 2026-11-26) read raytrace/adjoint **0.39**,
flat with depth — not physics, a fold-placement bug. The adjoint folded the
environment on first *entry* into the deck's outermost void, and in a STEP
assembly deck that one cell is also every gap between parts, so a history
leaving its own part scored there and the rest of the truck's shielding was
ignored. Fixed in `e30107c` (fold where the history leaves the geometry;
`tests/adjoint_escape_fold.rs`); the forward solver's region source had the same
flaw — it birthed the environment inside those gaps — and was fixed alongside
(`tests/forward_environment_source.rs`).

On the fixed engine the 100-detector subset (2026-11-27) read median 1.00 but
fell to 0.67–0.84 for parts whose thinnest line of sight is past 10 g/cm². That
was the 1D engine's above-200 MeV hadronic fallback, which the per-material
raytrace inherits: JENDL-5 p/n data stop at 200 MeV and the engine fell back to
an analytic cross-section with no fast secondaries. With the Geant4 p/n tables
(`data/reference/hadron_he`, 2026-11-28) the full 409-detector run reads median
**1.026** (10–90 % 1.007–1.063), and 1.03–1.07 behind 10–81 g/cm². The
raytrace now sits 2–7 % above the adjoint, about as far as the 1D engine sits
above OLTARIS at the same depths. See `RESULTS.md`.

## The gated test

`tests/scania_truck_all_parts.rs` reruns both legs on the 12 detectors in
`gate_subset.csv` (one per raytrace-dose stratum) at half the adjoint histories
(`--histories 1000 --curve-histories 5000`, seed 1). Each band is the gate
configuration's own mean ± max(4 sd, 5 %), measured over seeds 1–4
(`make_gate_subset.py --seed-runs …`, which records `gate_mean`, `gate_sd` and
`n_seeds` beside each band). Seed scatter is 0.1–3 % per detector (6.5 % for
inst240, behind 22.5 g/cm²), so the bands are ±5–12 % (±25 % for inst240).
Regenerate them whenever the engine moves the study:

```bash
for s in 1 2 3 4; do python3 run_study.py --out-dir /tmp/gate_s$s \
    --only "$(tail -n +2 gate_subset.csv | cut -d, -f1 | paste -sd,)" \
    --histories 1000 --curve-histories 5000 --seed $s; done
python3 make_gate_subset.py results/dose_compare.csv gate_subset.csv \
    --seed-runs /tmp/gate_s1 /tmp/gate_s2 /tmp/gate_s3 /tmp/gate_s4
```

**Re-banded 2026-12-15.** The gate needs the gitignored CAD import, and from
2026-12-03 the machine that records the validation ledger did not have it, so
the test skipped and was recorded as passing for twelve days. When the import
came back, four detectors were out of band and all twelve ratios had dropped
3–7 %: the gate now reads 0.94–1.03 where it read 1.01–1.08. The cause is the
3D adjoint's proton dose, which rose 2–10 % on 2026-12-04 and 2026-12-07 (the
thin-detector response and the deep-proton fix) and moved toward Geant4 in
every suite that has a Geant4 reference: Fe 10 mm 0.91 → 1.00, polyethylene
5 mm 0.92 → 0.98, Al 100 mm 0.92 → 1.00. The 1D curve under the raytrace leg
moved 1–5 % the other way at depth. An engine from 2026-12-11 reproduces
today's adjoint doses exactly, and the import settings and the containment
check are unchanged, so it is not the CAD import. The full study in
`results/` and `RESULTS.md` predates those changes (it reports the raytrace
2–7 % above the adjoint) and has not been rerun; it takes about 10 h.

## Which parts get a detector

Of 560 instances, a detector is kept when all hold:

1. **An interior point exists.** The ray grid finds none in the coil spring
   (3 instances) — geometry too fine and irregular for a point to stand for it.
2. **The engine puts it in its own part** (`resolved_regions.csv`). 50 points
   land elsewhere: fittings modelled inside a solid neighbour (the engine
   resolves an overlap to the lower cell), points swallowed by the voided cab
   shell or the chassis, and two the tessellation parity placed outside.
3. **The part has ≥ 1 cm³ of B-rep volume** — fasteners and small fittings
   (105) are skipped as too small for a 1 mm tessellation.
4. **The point is ≥ 0.5 mm inside the surface** (18) — closer, and the 1 mm
   tessellation may not contain it in the real part.

409 detectors remain. Thresholds are `--min-volume-cm3` / `--min-clearance-cm`;
every instance's reason is in `results/selection.csv`.

## Caveats

1. **CAD surface bodies are voided, not filled.** The cab (`Scania topline`)
   is zero-thickness sheet metal with no B-rep volume; winding-number
   containment would fill its whole cavity with aluminium. It and
   `Reservatorio de Ar 2` (mesh 18× its B-rep volume) are voided — see the
   older `scania_truck_fe_vs_al` study for the measurement behind this.
2. **Absolute dose carries the IRENE accumulation factor.** These exports are
   cumulative (the last row is the whole sweep), so "rad/day" is really the
   accumulated dose. Both legs fold the same file the same way and the factor
   cancels in every ratio.
3. **Every part is one homogeneous material.** Tyres, glass and wiring are
   aluminium too. Deliberate: the study tests transport, not a truck.
4. **Deep lines of sight.** Rays reach ~2000 g/cm²; the 1D curve runs to
   6000 mm of aluminium (1619 g/cm²). The raytrace dose does not read the
   curve (it is the per-material deterministic transport); a ray past its end
   affects only the `curve_dose_rad_day` cross-check column, and the run says
   how many detectors have one.
   Behind 81 g/cm² (300 mm) the adjoint carries a known residual
   (`tests/reference_deep_proton.rs`), so detectors whose *thinnest* line of
   sight is that deep are the least certain.
5. **Point detector vs thin silicon.** The adjoint scores a 0.1 g/cm² Si
   response; the raytrace curve is the 1D solver's Si dose. Protons are
   insensitive to that difference.
