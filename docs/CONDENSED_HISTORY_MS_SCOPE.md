# Condensed-History Multiple Scattering — Scope & Design

**Target:** SRTC 3D multigroup MC, electron transport.
**Fixes:** Bug B — the ~45 % backscatter over-diffusion that starves electron
penetration in the 3D forward (and, downstream, adjoint) MC.
**Status:** Bug A (electron energy loss) fixed — `fb65326`. Bug B — scoped, open.

Baseline ground truth: Geant4 11.4 solid-Al-sphere reference
(`geant4/sphere_dose`). Validation harness:
`src/validation/electron_range_diag.rs`.

---

## A. The question that reframes the work

> "Don't the nuclear libraries already carry the double-differential scattering
> angle?"

Yes — and the sharper point is that **we already parse it and then throw it away.**

Two distinct kinds of scattering get conflated:

- **Nuclear reactions** (neutrons, protons off nuclei) carry full
  double-differential energy–angle distributions in ENDF/JENDL `MF6`. SRTC uses
  those directly for hadronic transport.
- **Electron elastic scattering** is *electro-atomic* — screened-Coulomb
  deflection off the nucleus, not a nuclear reaction. Its angular distribution
  lives in a different sub-library: ENDF-6 `MF26 MT525`. JENDL-5 has it.

**What the pipeline does today:** `srtc-data/src/electron_endf.rs`
(`parse_mf26_mt525_mubar`) reads the complete `MF26 MT525` angular table — the
full list of `(μ, pdf)` points into `pairs` — then calls `mean_cosine()` and
keeps **only the mean cosine μ̄**. The distribution's shape is discarded, and the
transfer matrix truncates at `l_max = 3` (`srtc-data/src/multigroup/generate.rs`).
The double-differential angle is in hand at parse time; we collapse it to one
number.

---

## B. Why having the DCS isn't enough

Possessing the single-scattering distribution does not make analog Monte Carlo
feasible. Measured on the real 2 MeV Al electron group:

| Quantity | Value | Meaning |
|---|---|---|
| σ_total / σ_transport | **556×** | full elastic rate vs the transport-corrected rate |
| within-group μ̄ | **1.000** | scatter is near pure-forward |
| collisions/electron at full rate | **~10⁵** | vs the `max_collisions` cap of 256 |
| current backscatter | **45 %** | vs physical ~5–10 % for 2 MeV on Al |

(Probe: `MultigroupXs::group_of_energy_for(e, Electron)`, then
`m.sigma_total[g]` vs `m.sigma_transport[g]`, and
`m.forward(1,g,g)/m.forward(0,g,g) = μ̄_wg`.)

This is exactly why Geant4, MCNP, and EGSnrc — all of which hold the full DCS —
never sample it collision-by-collision. They use **condensed history**:
pre-integrate many single scatterings into one macroscopic step via
multiple-scattering theory.

SRTC's present workaround is the **transport correction**: `sigma_total`
(`mgxs.rs`) returns the reduced `σ_transport` rate and the within-group residual
is sampled *isotropically* (`sample_mu_from_transfer`, the `from == to` branch).
That preserves the diffusion coefficient — correct in the S_N limit — but an
isotropic residual sends half of all scatters backward, which is what a Monte
Carlo *trajectory* actually feels. Right for diffusion, wrong for backscatter.
Confirmed: the two effects are orthogonal — fixing Bug A (energy loss) did
nothing to backscatter.

**On the earlier "dead end":** the reverted attempt was commit `9fd39c9 — "Cap
electron scatter angle at the Highland estimate."` That clamps the angle drawn
from the *isotropic* sampler; it never solves the multiple-scattering
distribution. Goudsmit–Saunderson has **not** been attempted — this is new
ground, not a repeat.

Also confirmed infeasible and reverted: the naive "full σ_total rate +
forward-peaked scatter" (same diffusion coefficient). At 556× the rate with
μ̄→1, electrons hit the collision cap before moving (tested
`SRTC_E_FWD_FULL_SCATTER`: path 0, no energy loss).

---

## C. The approach: Goudsmit–Saunderson

GS gives the *exact* net angular deflection after a macroscopic path length `s`,
built directly from the Legendre moments of the single-scattering DCS — the
moments we can recover from the `MF26` table we already read:

```
f(μ, s) = Σ_l (2l+1)/2 · exp(−s·G_l) · P_l(μ)

    G_l = N·σ_el·(1 − ⟨P_l⟩)    the l-th transport cross section
    G_0 = 0;  G_1 is the momentum-transfer XS SRTC already computes
```

One angular sample per step, from data built offline. The higher moments
`⟨P_l⟩` are precisely what the current pipeline drops; recovering them is the
crux of the data work.

---

## D. Data pipeline — `srtc-data`

- Replace the `mean_cosine()` collapse (`electron_endf.rs`) with a
  Legendre-moment integrator: extract `⟨P_l⟩(E)` for `l = 1 … L` (`L ≈ 8–16`)
  from the `MF26 MT525` `(μ, pdf)` points — already in memory as `pairs`.
- Carry `σ_el(E)` (`MF23 MT525`, already parsed) plus the moment series through
  to the HDF5 physics library (`srtc-data/src/hdf5/multigroup.rs`, `types.rs`).
- Precompute the GS series `G_l(E) = N·σ_el·(1 − ⟨P_l⟩)` per material.

**Convergence watch:** because μ̄ → 1, the screened-Coulomb moments fall off
slowly — a low `L` won't reproduce the backscatter tail. Provide a high `L`, and
where the tabulated DCS runs out of resolution, splice an analytic
screened-Rutherford tail so the moments stay well-defined.

---

## E. Runtime — `mc3d`

Decouple the elastic angular walk from the multigroup collision loop and step it
under condensed history (`track_particle_3d`):

```
step = min( csd_energy_loss_step,      // existing (Bug A)
            distance_to_boundary,      // geometry
            s_max )                    // G_1 * s_max < deflection limit

apply_electron_mg_csd(step)              // energy: unchanged, already correct
mu = sample_goudsmit_saunderson(s, G_l)  // net deflection from exp(-s*G_l)
rotate_direction(mu); advance(step)
```

- **Remove** the within-group isotropic elastic scatter — the GS step replaces
  it.
- **Keep** discrete down-scatter (group/energy transitions) and cross-species
  production (bremsstrahlung) in the transfer matrix.
- Sample GS by folding the per-step moments `exp(−s·G_l)` into the existing
  Legendre sampler (`sample_mu_from_moments`), or a precomputed per-step CDF.

**Boundary crossings:** condensed history's classic weak point — and thin
shields are precisely our regime. Near an interface, shorten steps or drop to
single-scatter mode (PRESTA/PLC-style) so the electron doesn't "step over" the
boundary with a bulk deflection.

---

## F. Validation — the harness already exists

`electron_range_diag.rs` (committed this session) reports every quantity the fix
must move, geometry- and normalization-independent:

| Signal | Now | Target |
|---|---|---|
| Backscatter fraction (2 MeV, Al) | 45 % | ~5–10 % |
| Stopped-electron path / CSDA range | 0.92× | hold 0.9–1.0× |
| Step-size independence | — | invariant in `s_max` |
| Lateral spread vs Highland / Geant4 | — | ±10 % |
| Forward depth-dose vs Geant4 sphere | −15 … −30 % | close the deficit |
| Proton / photon / neutron regression | pass | untouched |

The change is scoped to **forward electrons only**, so every other species rides
the unchanged path.

---

## G. Risks & boundaries

- **[HIGH] Boundary artifacts in thin shields.** Condensed history is weakest at
  interfaces, which is our target regime (sub-mm to few-mm shields).
  *Mitigate:* step-shortening + single-scatter fallback near boundaries;
  validate on the thinnest shields first.
- **[MED] Moment convergence at μ̄ → 1.** Too few Legendre terms miss the
  plural-scattering backscatter tail — the very thing we're fixing.
  *Mitigate:* high `L` plus an analytic screened-Rutherford tail.
- **[MED] Adjoint reciprocity.** GS is not simply transposable, so the reverse
  walk needs its own treatment. *Decision:* keep the adjoint on the transport
  correction initially; revisit the reciprocity residual (which Bug A just
  exposed) after the forward lands.
- **[LOW] Interaction with operator-split CSD (Bug A).** Energy loss and angular
  deflection are handled independently per step, so they compose cleanly.

---

## H. Phasing

Each phase is independently verifiable against the harness before the next
begins.

1. **Data — recover the moments.** Extract `⟨P_l⟩(E)` from MF26; build `G_l(E)`.
   Offline-validate that the GS distribution reproduces analytic / Geant4
   multiple scattering for a bare slab. → *GS distribution matches reference MS.*
2. **Runtime — forward GS stepping.** Condensed-history angular walk in
   `track.rs`, no boundary refinement yet. Measure on `electron_range_diag`.
   → *backscatter 45 % → ~8 %, range held.*
3. **Boundaries & convergence.** Interface step control; step-size independence;
   forward depth-dose vs the Geant4 sphere reference. → *mid-range deficit closed
   vs Geant4.*
4. **Adjoint (optional).** Reverse condensed history + reconcile the reciprocity
   residual that fixing the forward exposed. → *shape_ratio → 1 across depth.*

---

*Companion visual: an artifact version of this scope was rendered for review.
See also `docs/VALIDATION_REFERENCE.md` and the memory note
`project-srtc-electron-error-geant4` for the full Bug A / Bug B investigation
trail.*
