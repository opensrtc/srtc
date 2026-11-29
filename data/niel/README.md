# Built-in NIEL (Non-Ionizing Energy Loss) reference tables

These CSV files provide **coarse reference** NIEL curves used by SRTC's
displacement-damage (DDD) flux multiplier:

```
DDD [MeV/g] = Σ over the transported spectrum of  fluence(E) [#/cm²] × NIEL(E) [MeV·cm²/g]
```

One file per `<material>_<particle>.csv`, columns:

```
energy_MeV,niel_MeV_cm2_per_g
```

Lines starting with `#` are comments (provenance/citations).

## ⚠️ Accuracy caveat — read before using quantitatively

Full, validated NIEL curves for these materials are produced by the
[SR-NIEL calculator](https://www.sr-niel.org) and by commercial tools
(FASTRAD/OMERE); those tables are not freely redistributable. The curves
shipped here are **anchored to published values and interpolated to the known
curve shape** — they are order-of-magnitude reference data, **not validated**
against SR-NIEL/OMERE. SRTC prints a warning when a built-in curve is used.

For quantitative work, export the NIEL table for your exact material from
SR-NIEL and pass it with `--niel-csv <file>` (or `ddd_niel_csv` in the run
config). User CSVs are used verbatim and suppress the warning.

## How NIEL for a compound is built (the FASTRAD/composite question)

Commercial tools compute a material's NIEL from the elastic/inelastic
displacement cross sections of each **constituent atom**, combined by
stoichiometry. Under Bragg additivity this is a **mass-fraction-weighted sum of
the elemental NIELs**:

```
NIEL_compound(E) = Σ_i  w_i · NIEL_i(E)         (w_i = mass fraction of element i)
```

`srtc_rs::damage::combine_by_mass_fraction` implements this so a compound curve
can be assembled from elemental NIEL tables. The shipped compound files
(GaAs, GaN) are provided directly for convenience.

### SiC / SiO2 (coarse derived curves)

`Material::SiC` and `Material::SiO2` do **not** ship their own tables. They are
derived at run time by scaling the Si curve by a documented mass-fraction proxy
(SiC ≈ 0.85·Si, SiO2 ≈ 0.65·Si — see `Material::derived_from`). These are coarse
placeholders that fire the built-in-reference warning; replace with a real
SR-NIEL export (`MULTIPLIER … FILE=…` or `ddd_niel_*_csv`) for quantitative work.

## Response multipliers (`MULTIPLIER` deck card)

Beyond DDD, any energy→response fold is available via PHITS-`[Multiplier]`-style
`MULTIPLIER` cards (`src/damage/multiplier.rs`). Each folds the transported
fluence and writes `<stem>_multipliers.csv`:

```
MULTIPLIER NAME=H_bio  PARTICLE=NEUTRON RESPONSE=bio_dose    # coarse ICRP-116 H/φ
MULTIPLIER NAME=ddd_si PARTICLE=PROTON  RESPONSE=ddd:si      # NIEL (this module)
MULTIPLIER NAME=mine   PARTICLE=PROTON  FILE=response.csv    # energy_MeV,factor
MULTIPLIER NAME=inline PARTICLE=NEUTRON PAIRS=1.0:0.5,10:0.8 # inline table
```

`bio_dose` coefficients are coarse ICRP-116-shaped placeholders (neutron curve
peaks ~1 MeV); supply `FILE=` with the validated tables for quantitative
dose-equivalent results. See `examples/fwd_transport/multiplier_demo.deck`.

## References

- I. Jun et al., "Proton Nonionizing Energy Loss (NIEL) for Device
  Applications," *IEEE Trans. Nucl. Sci.* **50**, 1924 (2003).
- G. P. Summers et al., *IEEE Trans. Nucl. Sci.* **40**, 1372 (1993).
- A. Akkerman et al., "Updated NIEL calculations … in Si and GaAs" (2001).
- A. Vasilescu & G. Lindström, "Displacement damage in silicon," on-line
  compilation, https://rd50.web.cern.ch/NIEL.
