# Displacement-damage dose (NIEL flux multiplier)

SRTC can convert a transported proton/electron spectrum into a **displacement-damage
dose (DDD)** for a semiconductor part using the **NIEL scaling hypothesis**:
displacement damage is proportional to the particle's Non-Ionizing Energy Loss, so
the DDD is the transported fluence spectrum folded with an energy-dependent NIEL
curve (the "flux multiplier"):

```
DDD [MeV/g] = Σ over energy of  fluence(E) [#/cm²] · NIEL(E) [MeV·cm²/g]
```

With SRTC's per-day source normalization the transported-spectrum weights already
carry the external fluence integral (they sum to the source spectrum, the same
convention as the dose tally), so the DDD totals come out in **MeV/g/day**.

## How the NIEL multiplier is built (and the FASTRAD/composite question)

Commercial tools (FASTRAD/OMERE) compute a material's NIEL from the elastic and
inelastic displacement cross sections of each **constituent atom**, combined by
stoichiometry. Under Bragg additivity this is a mass-fraction-weighted sum of the
elemental NIELs:

```
NIEL_compound(E) = Σ_i  w_i · NIEL_i(E)          (w_i = mass fraction of element i)
```

`srtc_rs::damage::combine_by_mass_fraction` implements exactly this, so a compound
curve can be assembled from elemental NIEL tables. The shipped compound curves
(GaAs, GaN, SiC, SiO₂) are computed this way from their stoichiometry.

## Built-in data: computed, checked against the ECSS tables

Every curve under `data/niel/` is computed from the material's own
constituents by `srtc data build-niel`: the Coulomb term from
`src/damage/niel_calc.rs` (screened relativistic Rutherford for protons,
McKinley–Feshbach–Mott for electrons, Lindhard–Robinson partition, Bragg
additivity over the stoichiometry) and, for protons, the nuclear-inelastic term
from the ENDF MF6 MT5 recoil spectra of every natural isotope
(`srtc-data/src/niel_nuclear.rs`). The CSV headers record the displacement
thresholds and the elements covered.

Checked against the two published evaluations in ECSS-E-HB-10-12A (2010),
Tables 8–10 (`damage::niel::tests::builtin_*_match_ecss_table*`):

| curve | computed / Summers et al. | computed / Akkerman et al. |
|---|---|---|
| Si proton, 1–200 MeV | 0.81–1.14 | 0.83–1.19 |
| GaAs proton, 1–200 MeV | 0.87–1.19 | 0.84–1.19 |
| Si electron, 0.4–200 MeV | — | 0.83–0.86 |
| GaAs electron, 0.4–200 MeV | — | 0.83–0.91 |

The two evaluations differ from each other by up to 40% for protons above
50 MeV. Ge, GaN, SiC and SiO₂ use the same calculation and have no published
table in the repository to check against.

Until 2026-12 the Si proton curve was "anchored to Jun et al. (2003) and
interpolated to the curve shape", and read 0.61–0.84 of Summers' table (1.6×
low at 1 MeV). The GaAs, Ge and GaN proton curves and the Ge and GaN electron
curves were that Si curve times a composition factor (×1.4, ×1.55, ×0.85), and
SiC and SiO₂ were Si × 0.85 and × 0.65 at run time.

SRTC still prints a warning whenever a built-in curve is used. **For
quantitative work, export the NIEL table for your material from SR-NIEL and
pass it with `--niel-csv` (CLI) or `ddd_niel_proton_csv` /
`ddd_niel_electron_csv` (run config).** User CSVs are used verbatim and
suppress the warning.

See `data/niel/README.md` for the per-file provenance and the material list
(Si, GaAs, Ge, GaN, SiC, SiO₂).

## Displacement damage at a point detector (3D adjoint)

A point detector in the 3D adjoint is a thin cell: a material and an areal
thickness `t` [g/cm²]. Its displacement-damage dose comes from the same adjoint
histories as its ionising dose.

**The cell response.** A charged particle arriving with energy `E` slows through
the cell along its continuous-slowing-down path, leaving with
`E_out = R⁻¹(R(E) − t)` (zero if it ranges out), and spends

```
D(E, t) = ∫ from E_out to E of  NIEL(E′) / S(E′) dE′      [MeV]
```

of non-ionising energy on the way; `S` and the range `R` are the cell
material's own. The response per unit fluence is `D(E, t) / t` [MeV·cm²/g]
(`damage::niel_group_response`). It reduces to NIEL(E) for a particle that
barely slows and to the whole stopping budget ÷ t for one that stops. For a
particle that crosses the cell while slowing through the steep low-energy rise
of NIEL it is *more* than NIEL(E): a 3 MeV proton in a 100 µm silicon cell
deposits about twice NIEL(E)·t. The `min(NIEL·t, D_stop)` cap used until
2026-12 missed that (0.60 of Geant4 for that case; 1.13 now, the remainder
being Geant4's ball against a slab of its mean chord).

**One run, any number of materials.** The adjoint score binned by the detector
group a history was born in is `R(g)·φ(g)`: the born response times the
detector fluence. Dividing out `R(g)` leaves the fluence, so any other response
folds over the same histories (`AdjointPointSpectrum::refold`), with the
variance of every group carried through. A run born with the ionising response
therefore also gives the displacement-damage dose for every listed cell
material, with its own statistical error, at no transport cost.

**Any material.** The cell is any compendium or user material in the pointwise
library (its stopping power and range are needed). Its NIEL curve is the
shipped one for `si`, `gaas`, `ge`, `sic`, `sio2`, a user CSV, or the curve
computed from the material's composition: Coulomb term from
`src/damage/niel_calc.rs` plus the proton nuclear-inelastic term from the
shipped per-element table `data/niel/proton_nuclear_elements.csv` (63 elements;
no raw ENDF store needed). The curve's label names any element the table does
not cover.

**Neutrons.** The 3D adjoint adds the damage of the neutrons protons make in the shield
when it transports neutrons (`adjoint_neutrons = true`); without them `by_species.neutron`
is `null` and the run warns from 5 g/cm². Their NIEL is computed for every element with a
JENDL-5 evaluation (`src/damage/neutron_niel.rs`, shipped as
`data/niel/neutron_elements.csv`): elastic, inelastic and charged-particle reactions, 0.1 keV
to 200 MeV, held above. Against the ASTM E722 functions as Sandia tabulates them
(SAND2016-2269; OSTI 1868140), band averages from 0.1 to 20 MeV read 0.86–1.08 for silicon
and 0.87–1.18 for GaAs, from different nuclear data.

**Not included.** Damage by ions heavier than protons; electrons set in motion by
bremsstrahlung photons in the last wall; angular dependence of the path through the cell
(the cell is crossed at its stated thickness).

### In a run config

```toml
[weight]
detector_response_material = "silicon"
detector_areal_g_cm2 = 0.0233          # the cell: 100 µm of silicon
adjoint_full_species = true

[displacement_damage]
materials = ["si", "gaas", "germanium_high_purity"]
# detector_areal_g_cm2 = 0.0053        # default: [weight] detector_areal_g_cm2
# particles = ["proton"]               # default: both
# niel_proton_csv = "my_niel_p.csv"    # one material only
```

`srtc mc3d` then prints, and writes to the tally JSON under
`displacement_damage`, one entry per material: `ddd_mev_per_g` and its
standard error, the electron and proton parts, the NIEL curve labels and the
per-group contributions. The unit is MeV/g per unit of the source's time
normalisation (per day for SRTC's per-day spectra). The viewer's Adjoint tab
sends its NIEL curves with the dose request and shows the same number;
`srtc detector-report --niel-material` uses the same response.

### Validation

`tests/reference_thin_cell_ddd.rs` against a Geant4 reference built for it
(`geant4/sphere_dose/scripts/run_thin_cell_ddd.py`): Si, GaAs and Ge cells
behind 1–500 µm of aluminium in the AP9 proton and AE9 electron fields.
Geant4 scores displacement damage directly — track length × NIEL averaged
over the path of each step, with the same curves SRTC folds — so the
comparison isolates transport and the cell response from the NIEL evaluation.

SRTC ÷ Geant4 (2026-12-07; ranges over Si, GaAs and Ge, which agree with each
other to 2%):

| | cell | 1–10 µm Al | 50–100 µm Al | 500 µm Al |
|---|---|---|---|---|
| proton displacement damage | 100 µm | 1.04–1.06 | 1.03–1.05 | 0.97–0.99 |
| proton displacement damage | 10 µm | 1.00–1.03 | 0.96–1.01 | 0.98–1.09 (±0.24) |
| electron displacement damage | 100 µm | 1.02–1.05 | 0.99–1.05 | 0.93–0.94 (±0.04) |
| electron displacement damage | 33 µm | 1.01–1.03 | 0.94–1.05 | 0.86–0.91 (±0.07) |
| proton ionising dose | both | 1.02–1.07 | 0.99–1.05 | 0.98–1.00 |

"Cell" is the mean chord of the Geant4 ball (radius 75, 25 or 7.5 µm). SRTC
samples the ball with five point detectors, because a point at the centre of
the shell would see every particle cross the cover head-on where the ball
mostly sees it at a slant. Electron ionising dose in these µm-scale cells reads
0.94–1.37 and is not gated: it is carried by sub-100 keV electrons, a separate
known gap that displacement damage (electrons above ~0.25 MeV) does not share.

Behind deep shields (`geant4/sphere_dose/reference/deep_damage.csv`, 100 µm of silicon in a
cavity; `tests/reference_damage_curve.rs`), SRTC ÷ Geant4 with neutrons:

| shield, source | neutron share (Geant4) | adjoint: total | neutrons | 1D curve: total | neutrons |
|---|---|---|---|---|---|
| Al 10 mm, AP9 | 2% | 1.03 | 1.46 | 1.04 | 1.75 |
| Al 30 mm | 10% | 1.06 | 1.33 | 1.12 | 1.73 |
| Al 100 mm | 43% | 1.16 | 1.32 | 1.29 | 1.60 |
| Al 200 mm | 75% | 1.38 | 1.48 | 1.49 | 1.61 |
| Fe 50 mm | 64% | 0.94 | 0.87 | 1.17 | 1.20 |
| PE 200 mm | 13% | 1.09 | 1.42 | 1.02 | 1.74 |
| Al 1 / 2 / 4 mm, AE9 | – | 1.05 / 1.04 / 1.02 | – | see below | – |

Geant4's nuclear models disagree by 20% on the neutrons behind 100 mm of aluminium
(FTFP_BERT 1.00, BERT-HP 0.96, INCL 1.13, BIC 1.17).

Two things the reference taught:

- The July 2026 "proton DDD 1.4–2.1× Geant4" (`docs/THIN_CELL_DDD_COMPARISON.md`)
  was the reference: a coarse spectrum fold with the NIEL curve of the time.
- Geant4's `FTFP_BERT_EMZ` (and `_LIV`) over-read the electron fluence in a
  7.5 µm ball behind ≥ 50 µm of aluminium: 0.95 of the unshielded fluence above
  0.25 MeV behind 100 µm, where the energy lost crossing the shell alone allows
  0.76. `_EMY`, the standard EM list and a 25 µm ball under `_EMZ` read
  0.76–0.82, and SRTC 0.74. The electron reference therefore uses no ball
  under 25 µm.

## Against depth (`srtc dose-depth-curve`)

```bash
srtc dose-depth-curve --spectrum-csv ap9.csv --particle proton \
  --spectrum-csv ae9.csv --particle electron --transport-geometry spherical_4pi \
  --depths-mm 0.1,1,3,10,30 --data-dir data/processed/jendl-5 \
  --damage-material si --damage-thickness-um 100 --out curve.csv
```

adds `niel_proton`, `niel_electron`, `niel_neutron` and `niel_total` columns [MeV/g, per day
for a flux]. `--damage-material` takes the names above; `--niel-proton-csv` and
`--niel-electron-csv` replace the calculated functions with your own. The neutron column is
left out when the physics library has no neutron data. In the viewer it is "also displacement
damage vs depth" on the 1D Transport tab, and in Python
`srtc.dose_depth_curve(..., damage_material="si")`.

The part responds as the thin cell above. Until 2026-12-25 the curve multiplied the arriving
fluence by NIEL alone, and counted electrons below the damage threshold: 4.9 of Geant4 for
protons behind 1 µm of aluminium, 1.27 for electrons. Now 1.00–1.17 and 1.01–1.05 to 500 µm;
the rest of the proton excess is the reference's ball seeing the shield at a slant.

**The part touches its shield.** Electrons read 0.88 / 0.96 of Geant4 behind 1 / 2 mm that way,
but 1.6 / 1.9 / 2.6 at 1 / 2 / 4 mm for a part inside a hollow box. Use the 3D adjoint there.

## Usage

### As part of a transport run

Add `ddd_material` to the `[scoring]` block of a run config:

```toml
[scoring]
detector_area_cm2 = 1.0
ddd_material = "si"                      # si | gaas | ge | gan
# optional SR-NIEL overrides:
# ddd_niel_proton_csv = "niel/si_p_srniel.csv"
# ddd_niel_electron_csv = "niel/si_e_srniel.csv"
```

The run then writes `<stem>_ddd.csv` (provenance-stamped) alongside the dose and
spectrum outputs, with the proton, electron, and total DDD in MeV/g/day.

### Standalone (fold any saved spectrum)

```
srtc displacement-damage \
  --spectrum output/run_spectrum.out \
  --material gaas \
  [--niel-csv sr_niel_proton.csv] \
  [--niel-electron-csv sr_niel_electron.csv] \
  [-o output/run_ddd.csv]
```

The spectrum CSV is any run's `*_spectrum.out`
(`shield_depth_g_cm2,particle,bin_low_MeV,bin_high_MeV,weighted_counts`).

## Provenance stamping

Every comparison and run artifact is stamped with the git commit that produced the
binary (`build.rs` → `SRTC_GIT_COMMIT`), so results can be tied back to the exact
code state now that SRTC dose values are approaching commercial-code references:

- CSV files begin with `# srtc_commit=<hash>[-dirty] generated_unix=<epoch>`
  (readers skip `#` lines).
- Markdown reports carry a `_Generated by SRTC commit …_` subtitle.

See `src/provenance.rs`.
