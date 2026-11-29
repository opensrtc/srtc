# Internal charging (electron current density)

SRTC can convert a transported electron spectrum at a detector into the **incident
electron current density** that drives internal — "deep dielectric" — charging,
reported in **pA/cm²**:

```
J [pA/cm²] = Σ over electron groups of  fluence(E) [#/cm²] · q_e [C]  ÷  (averaging_days · 86400 s)
```

The electrons that penetrate a spacecraft's shielding deposit charge in whatever
dielectric they stop in. Whether that charge builds toward an electrostatic
discharge is set, to first order, by the current density arriving at the location —
which is what this computes.

## ⚠️ What this is, and what it is not

It is the **incident** current density: the rate at which electron charge arrives at
a point, behind whatever shielding the geometry describes.

It is **not** a net trapped-charge rate. Nothing here models which electrons stop
inside a given dielectric thickness and which pass through, and there is no field
solver, no bulk conductivity, no radiation-induced conductivity, and no leakage
path. A real internal-charging assessment — DICTAT, NUMIT, FLUMIC-class — takes a
current density like this one as its **input**. SRTC does the transport half.

**No threshold is applied**, deliberately. The screening figures in circulation
(the familiar "0.1 pA/cm²") are order-of-magnitude values whose derivation assumes a
particular accumulation time and dielectric geometry. Stamping a pass/fail onto a
transport result would imply more than the transport knows. The number is reported;
the comparison against whatever criterion your program uses is yours to make.

This is also distinct from **surface** charging, which is driven by the eV–100 keV
plasma population, is dominated by surface chemistry and secondary emission rather
than transport, and needs a NASCAP-class tool — see `docs/PLASMA_SPECTRA.md`.
Deep-dielectric charging at MeV electron energies is squarely inside this
transport's validated range.

## The averaging window — read this before trusting a number

**A current is a rate, so this only means anything against a span of time.** Where
that span comes from depends on how the source spectrum was supplied, and getting it
wrong is a silent factor-of-hundreds error rather than a visible failure.

### Flux sources: the span is free

When the spectrum is a **flux**, SRTC's per-day convention supplies it. The
transported per-group weights already carry the external fluence integral — the same
convention that makes the dose tally come out in rad/day (see
[`DISPLACEMENT_DAMAGE.md`](DISPLACEMENT_DAMAGE.md)) — so the arriving fluence *is* a
daily rate, `averaging_days = 1`, and the conversion collapses to one factor:

```
q_e × 1e12 pA/A ÷ 86400 s/day  =  1.854371e-12  pA/cm² per #/(cm²·day)
```

with `q_e = 1.602176634e-19 C`, exact by the SI definition. A useful reference
point: **1e10 e⁻/cm²/day → 0.0185 pA/cm²**.

### Fluence sources: you must supply the span

When the spectrum is a **fluence** — already time-integrated, which is exactly what
SRTC does with a spectrum marked that way — there is no time in the numbers at all,
and the window has to be given. `averaging_days` is it, and the result is the
**average** current density across that window.

There is no safe default here. A 5-year mission fluence charged against one day
overstates the current by ~1800×, which is the difference between "well under any
screening criterion" and "redesign the shield". So the window is an explicit
parameter, never an assumption:

| source quantity | `averaging_days` | what the number means |
|---|---|---|
| flux (per-day rate) | `1` | the instantaneous rate |
| fluence (time-integrated) | mission duration in days | the average over the mission |

Note the Environment tab's **default for a freshly-loaded spectrum is `fluence`**
(`defaultSpectrumMeta` in `web/src/spectrumUnits.ts`), so this is the common case
rather than a corner one. The viewer asks for the duration whenever a contributing
source is a fluence, and refuses to report a current without it.

Mixing bases in one run is fine: a flux source runs at 1 day and a fluence source at
the mission window, and the summed current is still the mission average — a
sustained daily rate averages to the same value over any span. The reported window
is then the longer of the two, and the note says so.

Following the same rule as the heavy-ion `flux_note` (`src/io/hi_env.rs`), the
factor, the energy cut and the window are **always reported** alongside the value in
the result's `note` field, rather than applied silently. A unit factor nobody can see
is how a result ends up wrong by orders of magnitude with nothing to point at.

## The energy cut

The integral runs over electron groups at or above a lower cut, default **0.1 MeV**.
The cut matters and is not cosmetic: flux above 100 keV and flux above 1 MeV are
different numbers, so a bare pA/cm² with no stated cut is not reproducible. It is
echoed back in every result.

100 keV is the conventional dividing line between the surface-charging regime and
the penetrating electrons that drive deep-dielectric charging. It also sits
comfortably above the 3D multigroup transport's ~1 keV floor, so the integral is not
sensitive to where that floor happens to land.

## Usage

### In the viewer

Run panel → **Adjoint MC** → **point detector** mode → *modifiers: internal charging
(pA/cm²)*, with the energy cut beside it. The result appears per detector in the
results popup, next to the dose.

Like the displacement-damage toggle, this needs the transported flux at run time, so
turning it on adds a forward transport pass and the run takes **noticeably longer**.
With it off, the spectrum is still fetched lazily when you expand a detector's
spectrum panel, and costs nothing until then.

### From the CLI

Add a `[charging]` table to any 3D forward run config:

```toml
[charging]
enabled = true
emin_mev = 0.1
averaging_days = 1.0    # 1 = per-day flux convention; set the mission duration
                        # for a time-integrated fluence source
```

`averaging_days` must be a positive finite number. A zero, a negative, or a NaN
produces **no** `charging` block rather than an infinite current — "nobody said over
what time" is reported as a missing answer, not guessed at.

```bash
srtc mc3d --config run.toml --tally-output tally.json
```

Every detector that tallied a flux spectrum gets a `charging` object in
`tally.json`:

```json
{
  "current_pa_cm2": 4.388691601375314e-06,
  "electron_fluence_per_cm2": 2366673.850511461,
  "averaging_days": 1.0,
  "emin_mev": 0.1,
  "groups_used": 58,
  "note": "incident electron current density: fluence #/cm² × q_e ÷ (1 × 86400 s) → pA/cm² (factor 1.854371e-12 per #/(cm²·day)), over 1 day (per-day flux convention); electron groups below 0.1000 MeV excluded; incident current only — no deposition, conductivity or leakage model, and no threshold applied"
}
```

`electron_fluence_per_cm2` is the transport result before any unit conversion,
carried so the arithmetic can be redone by hand from the same file. It does not move
with `averaging_days` — only the current does.

It is computed for **any** detector with a flux spectrum, not only point detectors —
the fold is a sum over a vector the run already produced, and a volumetric
detector's average electron flux is a legitimate (if coarser) figure for that cell.
A detector with no flux array — a pure-adjoint point detector, whose score is dose —
gets no `charging` key at all rather than a zero, because "no electrons arrived" and
"this run does not estimate flux here" are different claims.

## Where it lives

| | |
|---|---|
| Fold + conversion | `src/charging.rs` (`electron_current_density`) |
| Constants | `src/lib.rs` (`ELEMENTARY_CHARGE_C`, `SECONDS_PER_DAY`) |
| Config | `src/mc3d/config.rs` (`ChargingConfig`) |
| Tally emission | `src/main.rs` (`attach_charging`) |
| Viewer request | `crates/viewer-server/src/runspec.rs` (`ForwardTracksSpec::charging_emin_mev`) |
| Viewer UI | `web/src/AdjointTab.tsx`, rendered by `web/src/ResultsPopup.tsx` |

## Related

- [`DISPLACEMENT_DAMAGE.md`](DISPLACEMENT_DAMAGE.md) — the other derived quantity
  folded from the same transported spectrum, and where the per-day normalization
  convention is stated.
- [`PLASMA_SPECTRA.md`](PLASMA_SPECTRA.md) — the low-energy end, and why surface
  charging is out of scope.
- `docs/ADJOINT_FIX_STRATEGY.md` "Phase 8 — charging readiness" — the remaining
  piece: J(z) depth profiles for external internal-charging solvers.
