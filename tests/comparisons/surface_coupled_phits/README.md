# SRTC surface-coupled vs PHITS — isotropic AP9 protons

**Status: agrees to 0.6%.**

```
                     Al/void dose ratio
  PHITS              0.9562 +/- 0.0047      (1e6 histories per variant)
  SRTC coupled       0.9508 +/- 0.0011      (1.2e5 leg-1 histories)
  SRTC / PHITS       0.9943
```

Seed-to-seed on the SRTC side: 0.9508, 0.9531 — 0.24% apart.

Run it:

```bash
python3 make_broad_case.py --run-phits    # decks, both PHITS runs, both SRTC runs
python3 make_broad_case.py                # reuse the committed PHITS tallies
```

The monoenergetic first attempt is kept below, because its failure is worth
knowing about and because it is where the heavy-tail behaviour of the adjoint
fold was first characterised.

## The case

AP9 protons **above 50 MeV**, isotropic, into the Si sphere. The truncation is
applied identically to both codes, so the comparison stays exact while removing
work neither code needs: a proton must cross ~2.7 g/cm2 to get through the 1 cm
Al shell, about 60 MeV, and the 98% of AP9 flux below 50 MeV cannot reach the Si.
Cutting it buys roughly 50x on the PHITS side.

PHITS takes the differential spectrum directly through `e-type=21`
(manual 5.3.19.2 — "energy bins e(i) and differential probabilities dphi/dE(i)"),
so nothing is rebinned by hand on the way in. Each bin carries the mean of its
two tabulated endpoints, making the bin integral the trapezoid that SRTC's own
group projection computes.

The Al shell slightly *lowers* the dose here (0.956) where the monoenergetic
100 MeV case raised it (1.195) — with a broad spectrum the high-energy protons
pass through without the relative slowing that drives the mono result up. Either
way it is not a number a merely-attenuating transport would reproduce.

## Why a new case

The pencil-beam comparison next door (`../forward3d_phits_species`) cannot
exercise the coupled solver: it takes an *isotropic environment*, not a beam.
This is the same geometry with PHITS's own recommended isotropic boundary source
(`s-type=9`, `dir=iso`, `totfact=pi*r^2` — see
`phits/recommendation/{CosmicRay,DetectorResponse}`), which is also the
normalisation convention the Geant4 sphere app and SRTC's `spherical_4pi`
fluence scale use.

## Geometry (identical in both codes)

Si sphere r = 1 cm (rho 2.33) inside an Al shell r = 1..2 cm (rho 2.70), source
shell at r = 3 cm, isotropic 100 MeV protons inward.

## The comparison is a ratio, on purpose

Each code is run twice — with the Al shell, and with it replaced by void — and
only the **ratio** is compared. Whatever each code's source normalisation is, it
cancels. Reconciling absolute normalisation across two codes is where this kind
of comparison goes wrong quietly, and this project has already lost a day to
exactly that (a 4pi and a history-count dilution, both in the coupled solver).

The ratio is not trivial. At 100 MeV a proton's range in Al is ~3.6 g/cm2 and the
shell is 2.7 g/cm2, so protons arrive at the Si *slowed*, depositing more per unit
path: the shell RAISES the dose. A transport that merely attenuated would miss it.

## PHITS result — solid

```
                 dose [MeV/cm3/source]   rel. err
  Al shell            1.8461e1             0.31%
  void                1.5450e1             0.31%
  ratio (Al/void)     1.1949 +/- 0.0052
```

1e6 histories each. Reproduce:

```bash
~/phits/PHITS333_NEA/phits/bin/phits333_lin_openmp.exe < proton_iso_100mev.inp
mv deposit_si.out deposit_si_void.out   # after the void variant
~/phits/PHITS333_NEA/phits/bin/phits333_lin_openmp.exe < proton_iso_100mev_void.inp
```

## SRTC result — NOT usable, and why

PHITS is a delta at 100 MeV; SRTC needs a band, because a source line narrower
than the multigroup width integrates to nothing. Varying that band should move
the answer by a few percent. It does not:

```
  band [MeV]     SRTC ratio    SRTC/PHITS
  99 - 101         1.5842        1.326
  95 - 105         3.8183        3.196
  90 - 110         1.3199        1.105
```

That is not band-width dependence, it is an unstable estimate — so no number
here is reportable, including the one that happens to look closest.

**Cause — measured, not assumed.** The first guess was cell starvation: stage 1
births per (energy group x angle) cell across all 600 groups, so a
near-monoenergetic environment would leave nearly every cell measuring a true
zero. That is wrong. Reading the collected `boundary_flux.h5` back:

```
  cells total     6000
  cells nonzero    947      (16%)
  groups nonzero   217 of 600, spanning index 211..599
```

947 productive cells at ~20 histories each is not starvation. The real cause is
that a delta source makes `SourceSpectrum::current` a huge spike in one or two
groups, and the fold score is `weight * J[arrival group]` — so the estimator is
**heavy-tailed**: almost every history scores zero and the answer is carried by
the rare ones that arrive in the spike. Seed-to-seed on the collected current:

```
  42.1   65.3   69.9   56.4      (~50% spread, 1.2e5 histories each)
```

against 2.4% for the broad AP9 spectrum at the same budget.

**What will NOT fix it.** Pruning stage-1 birth groups by reachability through
the transposed operator — the follow-up an earlier version of this file proposed.
It is achievable and would cut 600 groups to the 217 that carry flux, roughly 3x.
It cannot touch a heavy tail, so the estimate would stay unstable and the work
would have to be redone.

**What will.** Give PHITS a *broad* spectrum instead of a delta — the AP9 proton
environment already used in `../surface_coupled_geant4`. Broad spectra are also
the actual use case: AP9, AE9 and the GCR models are all broad, and a
monoenergetic line is a validation convenience rather than something anyone
transports. That needs PHITS's source energy-histogram syntax, which is the only
open piece.

Biasing PHITS would not help here — its statistics are already 0.31%, and the
unstable side is SRTC's. Biasing becomes necessary for a thick-shield or
deep-detector case, where forward transport wastes nearly every history. That is
the regime the coupled solver exists for, and the case worth building next.
