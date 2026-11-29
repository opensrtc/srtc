# SRTC → SPAR: producing the spectra a risk model folds

SPAR is the system-level half of the same question SRTC answers. It takes a reliability
block diagram, attaches a failure model and an aluminium-equivalent shielding depth to
each part, folds that part's response against the spectra at its depth, and simulates the
mission — producing a system reliability, a risk rate against mission time, and a map of
expected hits over the Earth. It transports nothing. SRTC is the transport half.

Only two things cross the boundary, both tabulated against Al-equivalent depth:

| SPAR failure model | Folds against | Wants from SRTC |
|---|---|---|
| `bendel` (proton SEE) | σ(E), the one-parameter Bendel curve | proton **differential** flux vs energy, `#/cm²/MeV/day` |
| `4param` (heavy-ion SEE) | σ(LET), a four-parameter Weibull | heavy-ion **integral-above-LET** flux, `#/cm²/day` |

SPAR's own side of the contract — the `spar-environment` JSON bundle, its validator, and
the work order it wrote for this repository — lives in the SPAR tree:

```
/home/jeff/spar/docs/SRTC_INTERFACE.md        the bundle format
/home/jeff/spar/docs/SRTC_LOOKUP_TRANSPORT.md what it wanted from a response matrix
/home/jeff/spar/docs/SRTC_TASKS.md            the work order, in priority order
```

---

## The thing that actually broke: which column is differential

This is first because it is the only defect the coupling has produced so far, and because
nothing about it looks wrong. SRTC writes four spectrum columns. Three of them are named
some variant of *fluence* or *flux*, and they do **not** share a convention:

| Written by | File / section | Column | Convention |
|---|---|---|---|
| `dose-depth-curve --spectra` | `# SPECTRA` section of the curve | `fluence` | **differential**, `#/cm²/MeV/day` |
| `hi-depth-sweep` | `flux_vs_depth.csv` | `fluence_per_cm2_day` | bin-integrated, per species |
| `hi-depth-sweep` | `let_vs_depth.csv` | `flux_per_cm2_day` | bin-integrated over the LET bin |
| `hi-depth-sweep` | `let_vs_depth.csv` | `integral_flux_above_per_cm2_day` | integral at or above the bin's **lower** edge |
| legacy `--spectrum-output` | `*_spectrum.csv` | `weighted_counts` | bin-integrated |

`dose_depth_curve` divides by the bin width before it writes — *"Differential fluence
dN/dE for downstream plotting/interpolation"* (`src/main.rs`) — so the `# SPECTRA` column
is the one that needs **no** division. Every other one does.

Dividing the `# SPECTRA` column again is silent. The bins are log-spaced, so width ∝ E and
the error is a clean 1/E tilt rather than anything that reads as broken. Measured against
`test_spectrums/350kmx350kmx53deg_proton_0gcm2.csv` at zero depth, where the transmitted
spectrum must reproduce the incident one:

| E (MeV) | 0.1 | 1.2 | 14 | 47 | 160 | 542 |
|---|---|---|---|---|---|---|
| column as written ÷ source | 0.62 | 1.000 | 1.004 | 0.990 | 1.000 | 0.998 |
| column ÷ bin width ÷ source | 58 | 8.1 | 0.71 | 0.21 | 0.06 | 0.02 |

A factor of ~2900 across the band, centred right where the Bendel fold lives. SPAR's
importer made exactly this division from the beginning and it has now been removed; SRTC's
own plotting scripts set the same trap once, recorded in
[`SITE_PLOTS.md`](SITE_PLOTS.md) §1. **Re-run that zero-depth control after any change to
the spectrum writer.**

The lesson for the interface, not just for the bug: a consumer should never have to know
which of four columns it is holding. That is what `export-spar` below is for — a bundle
that carries its own units.

---

## Producing a bundle with today's SRTC

Nothing has to change for the coupling to work. Two commands cover the two legs and SPAR's
importer stitches them:

```bash
# Heavy-ion leg -> let_vs_depth.csv, flux_vs_depth.csv, summary_vs_depth.csv
srtc hi-depth-sweep --environment <bon2020-or-creme96> --material AL \
  --depths-g-cm2 0,0.05,0.1,0.2,0.3,0.4,0.5,0.75,1,2,3,4,5,7.5,10,20,30,40,50,75,100 \
  --out /tmp/hi

# Proton leg -> curve.csv with a "# SPECTRA" section
srtc dose-depth-curve --spectrum-csv <trapped-proton.csv> --particle proton \
  --material AL --depths-g-cm2 <the same ladder> --spectra --out /tmp/curve.csv

# then, in the SPAR tree
python3 -m graph_files.srtc_import --hi-sweep /tmp/hi --curve /tmp/curve.csv \
  --label "525 km x 53 deg" --out env.json
```

**Pass the same ladder to both.** Nothing checks it. The real run this coupling was built
against went through `--depths-mm` on one leg and `--depths-g-cm2` on the other and
produced `[0, 1.5, 3.0, …]` against `[0, 1.499, 2.999, …]`; the bundle format allows a
separate ladder per section, so a part at 2 g/cm² silently interpolated between different
rungs on each leg. The same silence covers a mismatched shield material, detector
material, or `ION_EMIN_MEV_PER_NUCLEON`.

---

## Conventions this coupling depends on

Changing any of these moves SPAR's answers without erroring. If one has to change, say so
in the bundle's `source.notes` rather than letting it propagate quietly.

| Convention | Where it lives | Why it matters to SPAR |
|---|---|---|
| **233.0 keV/µm per MeV·cm²/mg**, ρ_Si = 2.33 | `let_spectrum::kev_um_per_mev_cm2_mg` | SPAR moved off its own 230.0 onto this. A change shifts every LET axis ~1.3% and every heavy-ion rate with it. |
| **Everything per day** | `#/cm²/MeV/day`, `#/cm²/day` | SPAR divides by 86400 for an event rate. A bundle declaring another time base is refused, not converted. |
| **`integral_above` is at-or-above the bin's *lower* edge** | `LetGrid::integral_above` | The importer pairs `let_low_keV_um` with the integral. Pairing the upper edge shifts the axis a whole bin. |
| **Silicon is the LET reference; aluminium is the shield** | `let_si_kev_um`, the sweep's material | Declared in the bundle so a future non-silicon detector cannot silently reuse a silicon axis. |
| **Per-species `flux_vs_depth.csv` stays per species** | `run_hi_depth_sweep` | SPAR does not use it yet. It is the only thing that would let LET be recomputed in another detector material without re-transporting. |
| **Neutron rows are dropped on the way in** | SPAR's importer | They are real spallation secondaries, but the Bendel curve is a *proton* cross-section. Folding them against it would be a different physics claim made by accident. |

---

## What is still missing, and what `export-kernel` changed about it

SPAR's work order lists six asks. [`export-kernel`](RESPONSE_KERNEL.md) has since landed,
and it dissolves or cheapens most of them — the remaining work is smaller than that
document assumes.

### 1. `srtc export-spar --out env.json` — the one command

Still to build, and still the highest-value item: it is what removes the two-commands-plus-
a-Python-importer shape and the silent ladder disagreement above.

The pieces are now all library code:

- **Ion leg.** `raytrace::hi_depth::compute_hi_depth` returns a `HiDepthSweep` carrying the
  full `LetGrid` and `let_integral_above` at every depth. The bundle wants a **dense**
  grid; the sparsity SPAR's work order asks to fix is only in the CSV writer, which skips
  bins where both columns are zero. Emitting every bin here is free, and `let_vs_depth.csv`
  should stay sparse — that file is not the bundle and its size matters.
- **Proton leg.** `TransportEngine::proton_response` gives the `[E_in][E_out]` matrix at a
  depth, and `ProtonResponse::fold_proton_spectrum` folds a source through it. That is the
  spectrum-vs-depth tally as callable code, so the work order's task 2 — lift
  `dose_depth_curve` out of `main.rs` — is no longer on the critical path. Convert to a
  differential on the way out, and drop neutron rows.
- **The JSON.** `run_hi_environment` in `src/main.rs` is the nearest existing
  `serde_json::json!` pattern. `provenance::git_commit()` fills `source.tool_version`, and
  `source.command` must come from the process's own argv, not a hand-written string.

One invocation, one ladder, one shield material, one detector material, one min-energy cut,
by construction. Check it the way SPAR checks it:

```bash
cd /home/jeff/spar
python3 -c "from graph_files import environment_creation as e; \
            env, w = e.Environment.from_bundle('/tmp/env.json', mission_years=1.0); \
            print(env.label, len(env.proton_shielding_values), len(env.gcr_energy_array)); \
            [print('warning:', x) for x in w]"
```

Warnings are not failures — flux rising with depth is real secondary buildup, and both legs
produce it at shallow depths. Read them; do not silence them.

### 2. `heavy_ion.geomagnetic`

Two values, `none` and `included`: whether the heavy-ion spectrum has already been through
the Earth's field. Applying the Störmer cutoff to a spectrum that already carries it counts
the field twice, which is a factor of ten between a polar and an equatorial orbit.

A BON2020 boundary environment transported by `hi-depth-sweep` is **`none`** — the
transport does aluminium, not magnetosphere. An orbit-averaged OLTARIS environment is
`included`. `HiEngine` now carries the source `format`, so this is a decision made from
what the file actually is rather than a hard-coded default.

### 3. `time_profile` — the one that unlocks the most

SPAR plots risk rate against mission time and expected hits over the Earth, and both are
flat if the environment is a single mission average. This is the difference between "your
payload has a 0.95 reliability" and "nearly all of your risk arrives in a few minutes per
orbit over the South Atlantic."

It does not want a spectrum per trajectory point. It wants a scalar multiplier per sample:

```json
"time_profile": {
  "units": {"time": "s"},
  "time_s":          [0, 60, 120, ...],
  "proton_scale":    [1.0, 1.2, 8.4, ...],
  "heavy_ion_scale": [1.0, 1.0, 0.3, ...]
}
```

— how many times the mission average the environment is at that moment. A profile that is
1.0 everywhere must reproduce the no-profile answer exactly; SPAR pins that in
`tests/test_time_profile.py` and the mirror of it belongs on this side.

The proton half is the valuable one and the easier one: an AE9/AP9 interval-fluence file
already carries a GEI position and a differential fluence per row, so the belt structure is
in the data and needs no model. The heavy-ion half is the geomagnetic cutoff, which SPAR
already computes itself (`graph_files/geo.py`) — so doing only the proton half is a fine
outcome, as long as `heavy_ion_scale` is omitted and `source.notes` says why. An omitted
leg is left unmodulated.

**This is what the kernel was for.** 100 000 trajectory points at 8 depths fold in 15 ms
against a 6.6 s build, where re-transporting each point is about 7.6 days. Building
`time_profile` without the kernel means one transport run per sample; with it, one build
and a GEMM.

### 4. The kernel is not yet a bundle path

`export-kernel` writes the operator, not the bundle. Two gaps between the two:

- **The proton matrix's exit axis is not the bundle's energy axis.** `proton/response` is
  `[depth][E_in][E_out]` per unit integrated source flux, so a bundle's proton section is
  `response[d].T @ S` converted to a differential — cheap, but it is a step nothing writes
  yet.
- **The ion table is keyed to the entry energies of the environment it was built from.**
  `ion/entry_energy_mev` holds the source characteristics of that file, and `survival` is a
  ratio, so the table rescales and re-cuts freely — which is exactly what a geomagnetic
  cutoff along an orbit is, a threshold on the entry axis. It does **not** re-grid to a
  different GCR model without interpolating. Say so in the bundle when one is built this
  way.

---

## Where the two tools meet when both are hosted

Both are headed for srtc.space, and the shape the coupling takes there is worth settling
before either grows around the current one. Today the handoff is: SRTC writes CSVs into a
job directory → a human runs a Python importer → SPAR uploads the resulting JSON. Three
steps, two of them manual, and the middle one is where the unit bug lived.

The shape that removes the clunk, in the order the pieces should land:

1. **`export-spar` makes the bundle SRTC's own output**, not something reconstructed from
   its output by a second program. The importer stays as the reader for existing runs and
   for anyone driving SRTC from outside, but it stops being on the happy path — and with
   it goes every chance to get a column convention backwards.
2. **The bundle becomes a job artifact type in the viewer.** `crates/viewer-server`'s job
   registry already subprocesses `srtc` and holds the outputs (`jobs.rs`, `runspec.rs`);
   a `spar-environment` output is one more artifact beside `out.csv` and `out.let.csv`.
3. **SPAR selects a bundle by reference, not by upload.** Both services resolve paths under
   the same `CurrentUser` home (`<work_dir>/users/<uuid>`, see
   [`AUTH_AND_USERS.md`](AUTH_AND_USERS.md)), so a mission profile can name a bundle the
   way it names an uploaded heavy-ion environment today, and re-running the SRTC job
   refreshes what SPAR solves against. Note the same content-derived-name rule mission
   profiles already use (`<stem>__<tag>.<ext>`): a bundle must not be able to overwrite
   another user's file of the same name.

The mapping is already close: SRTC's **mission profile** is the environment plus the
analyses derived from it, and SPAR's **environment bundle** is the transported form of the
same thing. One spacecraft, many missions, on both sides. Keeping the bundle the single
carrier — units, depth ladder, provenance, and geomagnetic flag all inside the data — is
what makes that mapping hold, and it is the same property that makes each of the three
defects the two repositories have recorded impossible to reintroduce.
