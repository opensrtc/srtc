# Mission profiles

A **mission profile** is a named, saved bundle of the radiation environment and
the analyses derived from it. It answers "what is out there, and what do we
compute from it" — as opposed to the project (`.srtcproj.json`), which answers
"what is the spacecraft".

```
project.srtcproj.json           mission.srtcmission.json
  geometry tree                   proton / electron spectra
  detectors                       heavy-ion (GCR) environment
  materials, colors               NIEL curves
  render modes                    dose-depth curve setup
                                  charging, mission duration

  ← one spacecraft →        ×        ← many missions →
```

They are **orthogonal on purpose**: load a geometry once and swap missions
against it (LEO vs GEO vs cruise) without rebuilding either.

## Where it is in the GUI

**File → Mission profiles…** opens the panel in the right dock. It is
deliberately not one of the numbered workflow steps in the menu bar — like the
project, it is a save/load surface, not a step on the path.

The panel offers: the mission duration, a name and description, save to server,
export to a file, import from a file, and the list of saved missions with
Load / Rename / Delete.

Once a profile is applied, its name appears as a **badge in the menu bar** after
the numbered workflow entries — it qualifies all of them, since the spectra, the
curve setup and the charging window on those tabs are that mission's. Clicking
the badge reopens the panel.

### What belongs to a mission

A mission is a **snapshot of everything currently loaded**, not a basket that
items are added to one at a time. There is deliberately no way to have a
spectrum loaded but excluded from the mission: every loaded source already feeds
the dose curve, so a second notion of membership would contradict the rest of
the app (use the per-species toggles on the 1D Transport tab for that).

Two things make that visible, because the snapshot model is otherwise invisible:

- The panel lists **what a save would capture** — each spectrum by filename, the
  heavy-ion file and species count, NIEL, the curve name, charging.
- The Environment and 1D Transport tabs carry an **"Add to mission: «name»"**
  button, so a spectrum or curve setup can be recorded from where it was edited
  instead of having to reopen this panel. It saves the whole mission, not just
  that tab — the button's caption says so. With no mission applied it opens this
  panel to name one.

Loading a mission does not lock anything: edits after a load are not stored
until you press *Add to mission* or save from here.

## What a profile contains

| Section | Fields | Edited on |
|---|---|---|
| `environment.sources` | every proton and electron spectrum, with its own unit convention (`quantity`, `form`, time base) and its **raw** points | Environment tab |
| `environment.heavyIon` | environment filename, enabled species, MeV/u tracking cut, and the file's own text when it is a user upload | Environment tab |
| `damage` | NIEL on/off and the proton/electron damage curves | Environment tab |
| `analyses.doseDepth` | depth ladder, depth unit, shield + detector material, output name/folder, species toggles, spectrum-vs-depth | 1D Transport tab |
| `analyses.curves` | names of the dose-depth curves added to the mission | 1D Transport tab |
| `analyses.charging` | on/off and the electron energy cut | Adjoint tab |
| `duration` | how long the mission lasts, in the unit it was stated in | Mission panel, Adjoint tab |
| `results` (optional) | the last generated dose-depth curve's plotted series | — |

Geometry, detectors and materials are **not** in a mission.

### Which curves are a mission's

The curves directory is cumulative, so the curve pickers on the Run tab list only
the mission's own and put the rest behind **+ N other curves** (or **list N curves
from other missions…** in the raytrace comparison). A curve is the mission's when any
of these holds (`missionOwnsCurve`):

- it was added with **Add curve to mission**, offered when a 1D run ends and stored
  by name in `analyses.curves` (the panel lists them, with ✕ to take one out);
- it was made from the spectra loaded now, all of them or one species, going by the
  record kept beside the curve;
- it is the file the mission's dose-depth setup writes, or is in its output folder.

A curve with no record of its spectra (made before 2026-12-22, or shipped) is listed
only by the first or last rule. A profile carries curve names, not the files.

Saving a mission makes it the applied one and, unless you named the curve yourself,
names its curve after the mission: missions used to share `mission_1d`, and one
mission's run overwrote another's curve.

Schema: `web/src/mission/missionTypes.ts` (`MissionProfile`), version 1. The
server stores it as opaque `jsonb` and never interprets it, so that file is the
only definition — version it there, and `parseMission` is the only way in.

### Spectra are stored raw

A source keeps `rawPoints` exactly as uploaded plus its unit metadata, not a
converted copy. Conversion is reproduced on load by `web/src/spectrumUnits.ts`,
so a mission that says "flux, per 5 years, integral" still means that after a
round trip, and a later fix to the conversion applies to old missions.

### Duration multiplies a flux result into the mission total

The engine works per day. A flux source is converted to a per-day rate on the way
in, so the run's own figures are a dose in rad/day and spectra per cm² per day.

When **every** source of a result is a flux, the viewer shows that result times
the mission duration in days: the dose over the mission in rad, the transported
fluence over the mission per cm², the displacement-damage dose in MeV/g. The
per-day rate is listed beside each dose, with the rate in the flux's own time
base (rad/s for a per-second flux). This applies to the results popup, the
raytrace table and its spectra, the adjoint tab's summary, the ray panel's curve
dose, the dose-depth curve viewer and the
exported report and `DetectorDose.txt` / `DetectorSpectrum.txt`. A duration of 0
leaves the rate as the headline.

Every such figure names its span in the unit, never a bare "rad" or "/cm²":
`mission dose [rad over 7 years]` beside `average dose rate [rad/day]`, and a
spectrum is a `mission fluence dN/dE [/cm²/MeV over 7 years]`. The pop-out
spectrum and curve viewers state the duration in days under the title and switch
between the mission total and the average per-day rate (average flux).

What the duration does **not** change:

- The run and the files the engine writes. A deck, a tally and a saved
  dose-depth curve stay per day, so one curve serves any mission length and a
  result follows the duration without being run again.
- A result with a fluence source. A fluence is already a total, over a span the
  file does not state, so it is used as loaded. A flux and a fluence mixed in
  one run give the fluence total plus one day of the flux; the result says so.
- A charging current, which is a rate whatever the mission length. For a
  fluence source the duration is the window the fluence is averaged over to get
  that current (`docs/INTERNAL_CHARGING.md`).
- A forward 3D result, which is per source particle.

`missionScale()` in `web/src/spectrumUnits.ts` is the one place this is decided.

Stored as `{value, unit}` in the unit the user stated, not pre-converted, so
"5 years" survives a round trip as 5 years rather than 1826.2500001 days.
`missionDurationDays()` is the single place it becomes days. The unit list is
`SpectrumTimeUnit` — the same one a flux source's time base uses — so "per year"
on the Environment tab and "5 years" here mean the same 365.25 days (a month is a
twelfth of that, 30.4375 days). A payload carrying the older plain `durationDays`
number is read as days.

## Sharing between users

**Export file** writes one self-contained `<name>.srtcmission.json`. Spectra and
NIEL curves are inline (a few kB each). A heavy-ion environment the user
uploaded is carried inside the file as text (~114 KB for a BON2020 table, ~1.5 kB
for CREME96); one the server *ships* is referenced by name only, since every
install already has it.

On import, a carried environment is written to the importer's
`<home>/hi_env/uploads/` under a **content-derived name**:

```
their_gcr.flx  +  <file text>   →   their_gcr__11ade028.flx
                                              ^ FNV-1a tag of the contents
```

Never the original name. Two people can each have a different `gcr.dat`, and
writing the mission's copy over the importer's file would silently change what
their *other* missions transport. Keying on content also makes a repeated import
a no-op rather than a growing pile of copies. The extension is forced to one
`sanitize_hi_env_name` accepts (`.dat`/`.txt`/`.flx`).

An imported file is untrusted and validated before anything is touched — wrong
`kind`, a future `version`, a non-numeric spectrum point, a negative depth, or a
path in a filename all fail with a message naming the field. **A rejected import
changes nothing**; a half-applied mission would be worse.

Two things can survive import in reduced form, and both are reported rather than
applied silently:

- the named environment is not on this server → no ion environment is applied;
- the mission names species the file does not have (a BON2020 mission against a
  CREME96 file) → the intersection is used, and if nothing matches, that file's
  own default species set is, because an empty selection publishes `null` and
  the dose curve then drops its heavy-ion leg with no message.

## Precedence against the project

A project has always carried `sources` and the NIEL curves too, so those fields
live in **both** blobs. Last write wins, and the second load says so: loading a
project after a mission clears the applied-mission badge with *"Project spectra
replaced mission «name»"*. The mission's curve and charging settings are not
touched, since a project has never held those.

## Storage

Saved profiles are per user, via the record store that has existed since the
first migration (`crates/viewer-server/src/store/records.rs`, table
`mission_profiles`):

- `SRTC_AUTH=on` → a row in Postgres, `user_id` in the `WHERE` by construction.
- `SRTC_AUTH=off` → `<home>/.srtc/mission_profiles.json`, same semantics.

Endpoints (`crates/viewer-server/src/lib.rs`):

```
GET    /api/mission-profiles              list (summaries only — no payload)
POST   /api/mission-profiles              save (UPSERT on user+name)
GET    /api/mission-profiles/:id          one profile, with its payload
DELETE /api/mission-profiles/:id
POST   /api/mission-profiles/:id/rename   409 if the new name is taken
GET    /api/hi-environment/raw?file=      the environment file's bytes, for embedding
```

**Save overwrites.** The store upserts on `(user, name)` rather than rejecting a
duplicate, so saving under an existing name replaces it. The panel confirms
first — the server will not.

**A listing carries no payloads.** `RecordSummary` excludes them, so drawing a
dropdown of fifty missions does not ship fifty embedded environments.

## Embedded results

Ticking *include the generated dose-depth curve* embeds the curve's plotted
series (from `/api/curves/detail`) so a recipient sees numbers without a rerun.

It is stored as **series, not the CSV, and is never written into the recipient's
curves directory**. A curve in there is indistinguishable in the Raytrace tab's
dropdown from one the user generated against their own geometry and materials,
and would be folded into a dose number as though it were. If byte-exact curve
archival is ever wanted, it needs its own `imported/` namespace, an extension
allowlist and a size cap first.

## Tests

- `crates/viewer-server/tests/api_smoke.rs` — the CRUD contract: payload
  round-trips unchanged, listings omit the payload, save-twice upserts, rename
  conflicts are 409, delete then 404, and the raw environment reader refuses a
  path.
- `web/src/mission/missionTypes.test.ts` — the validator, including the
  adversarial import cases, and the content-tag naming rule.
- `web/src/mission/missionIo.test.ts` — building a profile from live state and
  round-tripping it back through the validator.

The Postgres branch of the store is the same generic code with a different
backend; exercise it by hand once on the compose stack (two accounts, each
sees only its own profiles) before shipping a change to it.
