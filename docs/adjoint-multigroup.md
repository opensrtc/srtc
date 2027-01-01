# Adjoint multigroup transport

SRTC ships **two independent transport methods** that solve the same shielding
problem:

1. **1D forward Monte Carlo** (`src/transport/`) — stochastic histories streamed
   through the slab stack in continuous energy.
2. **3D multigroup Monte Carlo** (`src/mc3d/`) — histories on CSG geometry using
   the coupled electron/photon/hadron/neutron group structure in
   `multigroup_coupled.h5`. Run **forward** it transports the source; run
   **adjoint** it transports the detector response through the transposed
   operator, so a single run gives the detector dose for *any* incident spectrum.

Having two methods that share no sampling, no solver, and no normalization is the
whole point: agreement between them is real evidence, disagreement localizes a
bug or a method-fidelity gap. This document explains the adjoint formulation, the
coupled group structure and transfer matrix both 3D modes read, and how the
detector response is normalized to be comparable to the forward MC.

---

## 1. Why adjoint?

For a detector response `R(E)` (dose per unit fluence at energy `E`) and an
incident source spectrum `S(E)`, the dose is

```text
D = ⟨ φ_forward , R ⟩            (forward: transport S, contract with R)
  = ⟨ S , φ_adjoint ⟩            (adjoint: transport R, contract with S)
```

These are equal — this is the **adjoint identity**. The adjoint flux
`φ_adjoint` (the *importance*) is the solution of the transposed transport
operator driven by the detector response as its source. Once you have it, you
can evaluate the dose for many different incident spectra with one solve, which
is exactly what a depth/spectrum sweep needs.

The code checks the pieces of this separately. `adjoint_operator_is_the_transpose_of_the_forward_matrix`
(`tests/adjoint_regression.rs`) asserts that the rates and the sampled out-groups the
tracker uses in adjoint mode are the columns of the forward matrix, and `test_reciprocity_multigroup_volumetric`
(`tests/adjoint_verification.rs`) asserts forward↔adjoint reciprocity of the core 3D
tracker on a 2-group analytic operator (holds to ~0.2%). Those tests exercise the
operator transpose, not the physics fidelity.

Reciprocity of the *production* multigroup run is **not** exact, because the
continuous slowing-down step (§4) lives outside the transposed matrix: measured
forward/adjoint ratios are about **0.90** for electrons (shape ratio at 1 mm,
`docs/ADJOINT_FIX_STRATEGY.md`, `docs/DEFERRED_ADJOINT_ELECTRON.md`) and protons
(slope probe, comment at `apply_proton_mg_csd` in `src/mc3d/track.rs`). On the
Al-shell sphere with a 20–150 MeV/n band (`tests/helium_3d.rs`), converged in adjoint
histories, protons read 0.928 / 1.038 at 1 / 5 mm and alphas 0.955 / 1.087 — the same
operator-split CSD transpose; a 16 000-history adjoint under-samples the tail and reads
4–5% lower still.
`reciprocity_absolute_3d` gates absolute electron reciprocity (Al, Fe, W) with one detector
in both legs.

---

## 2. Group structure and coupled layout

The coupled group space concatenates eight particle blocks, in order
(`srtc_data::multigroup::matrices::CoupledLayout`):

```text
[ electron ) [ photon ) [ hadron (p) ) [ neutron ) [ ⁴He ) [ ³He ) [ d ) [ t )
  0 .. n_e    .. +n_g    .. +n_h        .. +n_n     +n_a    +n_h3   +n_d  +n_t = n_total
```

The neutron block (`n_n`) is 0 on pre-neutron libraries, and
`MultigroupData::group_source` falls back to the hadron block when it is absent.
The two helium blocks arrived with multigroup **schema 2** and the deuteron and triton
blocks with **schema 3** (root attribute `schema_version` of `multigroup_coupled.h5`, both
2026-11-28). Each light-ion block is the proton mesh read per nucleon (⁴He bounds = 4 × the
proton bounds, ³He and t = 3 ×, d = 2 ×), stored in total kinetic energy like every block;
they carry continuous slowing down (helium on the ASTAR alpha curve, ³He at equal velocity;
d and t on the PSTAR proton curve at equal E/A) and nuclear removal + production into the
p / n / α / ³He / d / t / γ blocks from the Geant4 ion tables, with the slow z ≥ 3 remnant
energy per reaction stored as `nuclear_local_mev` and deposited locally by the forward
tracker (`srtc-data/src/multigroup/helium.rs`). Schema 3 also gives the proton block
p → α / ³He / d / t production columns (JENDL-5 MF6 MT5 ≤ 200 MeV, Geant4 `hadron_he`
above; the forward transports them, the adjoint leaves them out — §4). Light-ion blocks
have no nuclear reaction below 10 MeV/n, where the Geant4 ion tables start. A schema-1/2 library still loads, with the missing blocks empty; a light-ion source
without its block is **refused** (`mc3d::coupled::require_species_range`), never placed in the
hadron block, and so is every z > 2 ion — the 3D stack has no heavy-ion transport.

Each block has its own energy grid (log-spaced `ilog` mesh in the
production build). The combined index space lets a single matrix carry every
physical transfer, including **cross-particle production**:

- electron → photon (bremsstrahlung)
- photon → electron (Compton recoil, photo-electron, pair leptons)
- within-block down-scatter (electron slowing-down, Compton degradation)
- hadron nuclear non-elastic: since 2026-11-25 (commit `f96c67e`) a proton
  non-elastic reaction **removes the primary** and emits the evaluated (p,xp)
  secondaries (MF6 MT5, ZAP=1001); p→n and p→γ production likewise consumes the
  primary rather than forking beside it. Before, non-elastic was modelled as the
  proton surviving one group down, which the continuous-CSD split then discarded

All particles share one operator, so coupled cascades (e.g. a photon
Compton-scattering to an electron that then brems back to a photon) are captured
self-consistently.

---

## 3. Transfer-matrix assembly and the transport correction

`srtc_data::multigroup::matrices::build_coupled` assembles the forward transfer
matrix `t_forward[l][from][to]` (Legendre moment `l`), the per-group total cross
section `sigma_total`, and the transport-corrected removal `sigma_transport`.
The adjoint operator is the **per-moment transpose** `t_adjoint = t_forwardᵀ`,
which also swaps the off-diagonal e↔γ production blocks — exactly what the
adjoint requires.

### Transport correction (diagonal-only l=1)

Forward-peaked elastic scattering drives the within-group scattering ratio toward
1, where ordinary transport stalls. The standard transport-corrected-P0 fix
subtracts the forward peak from **both** the removal and the within-group
self-scatter source:

```text
sigma_transport[g] = sigma_total[g] − t_forward[1][g][g]      // WITHIN-GROUP only
```

> **Critical:** only the *diagonal* (`g→g`) `l=1` moment is subtracted.
> Off-diagonal transfers remove the particle from its group entirely and must
> **not** be transport-corrected. The slowing-down kernel is built strongly
> forward-peaked (`mu_bar ≈ 0.95`); subtracting *its* `l=1` moment (the previous
> "same-block row-sum" behavior) gutted `sigma_transport` (down to ~1 cm²/g) while
> leaving the full `l=0` down-scatter source intact. That made the electron
> cascade amplify the flux by ~2.5× per group — a super-critical chain that blew
> the solve up by ~10⁶⁰ over the electron group set.

This is locked in by the regression test
`matrices::tests::electron_slowing_down_cascade_is_subcritical`, which asserts the
per-group down-scatter stays below the next group's transport removal
(sub-critical). With the bug it would be super-critical and fail.

---

## 4. How the 3D MC uses the operator (`src/mc3d/mgxs.rs`)

- **Units:** libraries store **mass macroscopic** σ [cm²/g]; `MultigroupXs`
  converts at query time to volume σ [1/cm] = σ_mass × ρ using the density
  assigned to the geometry material.
- **Removal:** collision distances use the transport-corrected `sigma_transport`
  when present (§3).
- **Scatter:** the outgoing group is sampled from the `l = 0` transfer matrix —
  `t_forward` in forward mode, `t_adjoint` in adjoint mode. The angle
  (`sample_mu_from_transfer`):
  - within-group (`g→g`) self-scatter is isotropic — its forward peak is already
    folded into `sigma_transport`;
  - cross-group transfers sample μ from the stored Legendre moments (rejection
    sampler, `sample_mu_from_moments`) — electrons and hadrons in both modes, and
    forward photons (Klein–Nishina);
  - **adjoint photons scatter isotropically** (the pinned 10 mm electron ratio
    moves out of band with Legendre there); adjoint hadrons use the moments by
    default, `SRTC_ADJ_HADRON_MU=iso|straight` overrides for diagnostics.

  Electrons (`SRTC_E_CHMS`) and protons (`SRTC_P_CHMS`) additionally replace the
  soft within-group elastic with condensed-history multiple scattering, default on.
  For electrons, since 2026-12-29: it runs down to 10 keV (was 100 keV); a step turns
  the electron at a uniformly random point along it (PENELOPE's hinge), which gives the
  step's sideways spread and its shortfall forwards; and scatters beyond an angle set so
  that one comes about once per step are sampled singly (that angle was 26° at every
  energy). The single scatters do not count towards the per-track collision cap.
- **Neutrons keep their place inside a group.** `neutron_fine_total` holds σ_t on 64
  equal-lethargy bins of each group, as ratios r with a mean 1/r of 1. A forward neutron
  flies on r·σ_t and draws a new place after each collision; every other ratio is the
  group's. The transpose weighs an adjoint collision by 1/r of the place it left and
  draws the place it arrives at in proportion to r. This is what lets neutrons stream
  through resonance windows (issue #31).
- **CSD:** electrons and protons slow down by an **operator-split continuous step**,
  default on (`apply_electron_mg_csd` / `apply_proton_mg_csd` in
  `src/mc3d/track.rs`; `SRTC_P_CSD=0` and `SRTC_DISABLE_E_CSD=1` are diagnostics).
  The matrix's CSDA neighbour element (`g→g+1` forward) is subtracted from the
  free-flight rate and excluded from collision sampling, so slowing-down is not
  counted twice. Forward steps lose `S·ρ·ℓ`; adjoint steps gain it and carry the
  **energy-measure weight** `(E_low/E_high)·(S_high/S_low)` per step, which
  telescopes to `(E_birth/E_arrival)·(S_arrival/S_birth)` over a climb. Discrete
  jumps (nuclear transfer, p↔n conversion) carry no such factor: a matrix element is
  already integrated over the group arrived in. From 2026-11-25 to 2026-12-25 adjoint
  hadron jumps did carry `E_before/E_after`, which cancelled an older branching error in
  the dose of trapped protons and starved secondaries: see "Exact branching" below.

- **Positron annihilation (library format 2, 2026-11-28):** pair production's two
  0.511 MeV photons are NOT in `t_forward`. The library stores them as a separate
  per-photon-group production vector `annihilation_gamma = 2·Σ_pair` [cm²/g]
  (`materials/{id}/annihilation_gamma`, root attribute `format_version = 2`), and
  `track.rs::bank_annihilation_photons` banks them at every photon collision as
  expected-value secondaries at the PRE-capture weight: forward, two back-to-back
  isotropic 0.511 MeV photons of `w·A/(2σ_coll)` each; adjoint, the transpose — an
  adjoint photon in the 0.511 MeV group banks one adjoint photon of `w·ΣA/σ_coll`
  with its origin group drawn ∝ `A(g)`. They cannot live in the photon→photon
  row: the collision weights the primary by σ_s/σ_t (Compton only) and then
  draws from that row, so they would be sampled at Compton's weight, and they
  would spend the like-particle scatter budget (verification gate 5). Gate 9
  checks the vector instead (non-negative, zero below 1.022 MeV, `A/2 ≤ σ_t −
  σ_s`). A format-1 library still loads, with a warning, and emits none;
  `SRTC_ANNIHILATION=0` drops them for A/B runs. Gated by
  `tests/annihilation_photons_3d.rs`.

- **The point adjoint's dose response stands for a detector of finite size
  (2026-12-25, issue #114).** `mc3d::finite_detector`: a ball whose mean chord is
  `detector_areal_g_cm2`. The photon groups hold only what a photon deposits by
  interacting INSIDE it; the electron groups hold what an arriving electron
  leaves, whatever made it (measured in Geant4: an electron that stops in silicon
  takes 23% of its energy back out). The electron pass follows adjoint electron →
  photon → electron, so every joule is counted once and no charged-particle
  equilibrium is assumed. A photon kerma in place of the first counted
  photon-made electrons twice. Photon and neutron sources therefore have an
  electron pass too. The spherical harnesses keep kerma + an electrons-only
  operator, and so does `SRTC_ADJ_BREMS_MESH=1`.
- **First-generation adjoint electrons fork photons at a raised rate and lowered
  weight** (`adjoint_fork_boost`, about one per electron range; the electron is
  untouched by a fork, so the mean does not depend on the factor). Behind iron and
  tungsten the seed-to-seed spread fell from 24–37% to 3–9% for up to twice the
  time. `SRTC_ADJ_FORK_BOOST=0` restores the natural rate.
- **A collision keeps its stored mean angle (2026-12-25, issue #38).** Where the
  truncated Legendre series is negative somewhere, the density ∝ exp(λμ) with the
  stored mean stands in for it; clipping kept 0.65 of a proton's forward peak.
  Negative moments (backward scatter) are used, not read as zero. Protons take
  this angle after a nuclear reaction (#44).
- **Reactions that barely slow a proton are collisions (2026-12-30, issue #44).** A
  proton that a reaction leaves in its own group, or the next one down, shares its
  matrix element with elastic scattering or with continuous slowing down. Both
  directions used to skip the whole element, so those reactions did not happen and
  the proton went straight on. The library now says how much of each element is a
  reaction (`proton_near`: production and first moment). Forward, the flight's
  collisions include it and the product leaves at its own angle; the adjoint takes
  the same numbers from the group above. A library without the table behaves as before.
- **Protons scatter by Highland's formula, like the light ions (2026-12-25, issue
  #117)**: `highland_split` / `apply_highland_msc`. Their strength used to pass
  through a nuclear within-group element, which left 0.04–0.5 of it. Nuclear
  elastic scattering is still not modelled.

- **e↔γ conversion is forced, at the pre-capture weight (2026-11-28).** At every
  forward photon collision, and every adjoint electron or photon collision, the
  tracker banks ONE converted secondary drawn from the cross block with weight
  `w·cross/σ_coll` (`w` before implicit capture and the weight window), and the
  primary then does a same-block collision only. The per-cm expectation is the
  cross-block rate `cross·w` exactly, in both modes. For forward photons `cross` is
  the whole γ→e row (Compton recoil + photo-electron + 2·pair) while capture leaves
  the primary `w·σ_C/σ_t`; the older sampled fork gave every electron Compton's
  weight, so photo-electrons and pair leptons were under-weighted by `σ_C/cross`
  (0.019 / 0.56 / 0.33 of the track-length rate in W at 0.1 / 1 / 6 MeV). The
  adjoint daughter used the post-capture weight, an extra `σ_s^adj/σ_t` for adjoint
  photons (0.027 / 0.49 in W at 0.1 / 1 MeV, 0.62 in Al at 1 MeV). A forward photon
  collision that banks electrons also no longer scores `E − E′` locally — the
  electrons carry that energy. Switches: `SRTC_FWD_FORCED_CONV=0`,
  `SRTC_ADJ_CONV_PRECAPTURE=0`, `SRTC_PHOTON_ENERGY_TO_ELECTRONS=0`. Gated by
  `tests/photon_electron_production_3d.rs`.

- **Conversion daughters are rouletted at birth onto the parent's weight scale
  (2026-11-28).** A daughter lighter than the converting particle's roulette
  threshold `weight_min` survives with `p = w/(ww_survival_multiplier·weight_min)`
  at that survival weight (E[w′] = w). Without it each daughter opened a weight
  window at its own birth weight and was never rouletted, and adjoint electrons'
  photon daughters (`cross/σ_coll ~ 1e-3`) each grew a full sub-tree:
  `electron_reciprocity` 2872 → 571 s for the same answer, production adjoint AE9
  Fe 2 mm FOM ×68. Forward photon daughters weigh ≈ w and are untouched.
  `SRTC_CONV_DAUGHTER_ROULETTE=0` disables (a number sets the floor multiplier);
  `docs/ADJOINT_FIX_STRATEGY.md` Phase 7.

- **Adjoint photons bank their γ†→e† conversion along the flight (2026-11-28).**
  One daughter per flight segment at a point drawn from a uniform + exit-exponential
  mixture `q(s)` (scale: the daughter electron's CSDA range, only on segments ending
  on a surface), weight `w·cross/q(s)` — the same per-cm expectation `cross·w` as the
  collision estimator, with the conversions inside an electron range of the exit
  surface (the only ones an escaping adjoint electron can come from) sampled on
  purpose instead of once in thousands of histories. Production adjoint AE9 Al 10 mm
  γ-carried FOM ×77 at unchanged cost (one seed of 24 read 2.06 against a median 0.03; now 0.045–0.19),
  Fe 2 / 10 mm ×6 / ×8; agrees with the two-step mesh within statistics (0.89–0.97).
  `SRTC_ADJ_TL_CONV=0` restores the collision estimator; log M16.

- **Forward photon-born electrons that cannot reach a tally are rouletted
  (2026-11-28, `src/mc3d/importance.rs`).** A forward electron with a photon ancestor
  whose path bound `2·R_CSDA/(ρ(1−f_rad))` fits inside the safety ball of an
  untallied region (and no point detector, electron-moment mesh or electron mesh
  tally within reach) survives with `p = 1/8` at `w/p`. Unbiased whatever the test
  decides; it only chooses where to play. Forward photon pencils and photon-source
  mesh tallies FOM ×1.7–3.0; AE9 electron sources neutral (×1.03).
  `SRTC_E_RANGE_ROULETTE=0` disables (a number in (0, 1)
  sets `p`, `SRTC_E_RANGE_MARGIN` the margin); `docs/ADJOINT_FIX_STRATEGY.md` Phase 7.

- **Light ions (α, ³He, d, t; schemas 2–3).** They slow down on the proton CSD split
  (`apply_proton_mg_csd`, each on its own stopping) with the same adjoint energy-measure
  weight, get a differential-Highland deflection with correlated lateral displacement on
  every CSD step (`apply_highland_msc`, mode-symmetric), and their nuclear reactions emit
  p / n / α / ³He / d / t / γ through the matrix. The slow z ≥ 3 remnant energy of a
  reaction (`nuclear_local_mev`) is deposited at the site forward; a light-ion adjoint
  run folds its transpose as the detector material's local kerma `σ_in·E_local`
  (`MultigroupData::detector_response_in`). Three things are deliberately NOT in the
  adjoint operator:
  - the light-ion blocks themselves, unless the run has a light-ion source
    (`MultigroupXs::light_ions_live`): the transposed ion → p/n columns would turn adjoint
    protons into adjoint ions that fold against nothing;
  - **p → light-ion production** (schema 3), in every run (`mgxs::p_to_light_ion_in`;
    `SRTC_ADJ_P_TO_LIGHT_ION=1` adds it for diagnostics). Its transpose banks an adjoint
    proton from an adjoint ion at `w·X/σ_coll`, `X` summed over every proton group, and
    leaving it out keeps a proton environment, an alpha environment and their sum
    consistent: every adjoint omits exactly the dose of light ions MADE BY PROTONS. Forward,
    that dose is `SRTC_P_TO_LIGHT_ION=0`'s difference (see `docs/VALIDATION.md`);
  - light-ion reactions below the Geant4 tables' first point (10 MeV/n) — absent from the
    library itself, forward too. Held flat down to 1 keV/n (as the 1D does under its own
    10 MeV/n ion cut) they put sub-barrier reactions whose transposed p-production columns
    gave a low-energy adjoint proton a cross-block rate ~10³ × its collision rate: the
    alpha adjoint kept ~5 effective histories of 16 000 (`SRTC_ADJ_TAIL=1`), ±50%.

  An adjoint hadron collision banks its cross-block transfer as one expected-value
  daughter ("Exact branching", below).

### Neutrons are off by default

Since 2026-12-23 a 3D adjoint run transports neutrons only when asked to
(`[weight] adjoint_neutrons = true`, `--adjoint-neutrons`, `srtc.adjoint(...,
neutrons=True)`) or when a source is itself a neutron spectrum. Forward 3D and the 1D
engine always transport them. The switch covers `srtc mc3d`, `detector-report` and both
legs of a surface-coupled run (`MultigroupXs::with_neutrons`):

- **adjoint**: no neutron is born at a detector, and none is reached on the way
  (a proton's transposed n → p, a photon's transposed n → γ). Skipping only the neutron
  pass would leave them inside the proton pass, which is where most of their dose is;
- **forward leg**: a proton reaction is still sampled at its true rate and loses the
  energy its neutrons take, but the neutrons are not followed.

What is left out is the dose neutrons carry. The result says so: `tally.json` has
`adjoint_neutrons: false` and a `null` neutron dose. Off ÷ on, total silicon dose at the
centre of solid spheres (3 seeds × 600 histories/group; ± is the standard error; "GCR" is
an analytic solar-modulated proton spectrum, not a tabulated environment; 2026-12-25):

| Shield | g/cm² | AP9 protons | GCR protons |
|---|---|---|---|
| Al | 20 | 0.991 ± 0.004 | 0.952 ± 0.003 |
| Al | 50 | 0.961 ± 0.003 | 0.874 ± 0.024 |
| Al | 100 | 0.833 ± 0.004 | 0.802 ± 0.003 |
| Fe | 50 | 0.966 ± 0.009 | 0.910 ± 0.008 |
| Fe | 100 | 0.90 ± 0.03 | 0.824 ± 0.012 |
| W | 50 | 0.988 ± 0.007 | 0.930 ± 0.005 |
| PE | 20 | 0.991 ± 0.002 | 0.961 ± 0.005 |
| PE | 50 | 0.963 ± 0.006 | 0.891 ± 0.003 |
| PE | 100 | 0.859 ± 0.006 | 0.788 ± 0.003 |

So turn them on behind more than about 20 g/cm². A run with a proton environment checks
this itself (`src/mc3d/neutron_advice.rs`): it casts 400 rays from each scored detector and
warns when the **10th percentile** of g/cm² over directions passes 20 ("may matter") or 50
("recommended"). The percentile, not the mean, because dose comes in through the thin
side. The warning goes to the log, the text report and the JSON results
(`warnings`, `neutron_advice`); it never switches neutrons on. Transport takes 1.2–1.55× longer with
them on these spheres, and about 2.2× for one detector in a 560-part CAD assembly.

**Displacement damage needs them much sooner**: Geant4 gives neutrons 10% of the damage
behind 8 g/cm² of aluminium, 43% behind 27 and 75% behind 54. A run that scores damage
without them warns from 5 g/cm² (`DAMAGE_G_CM2`).

**Exact branching (2026-12-25).** Every adjoint proton, neutron and light-ion collision
banks its other-species transfer as one expected-value daughter and carries on in its own
species with the exact weight. Three faults went with the code it replaced:

- a sampled branch took the same-species continuation low by `same/(same + cross)`, so in
  polyethylene, where n → p makes `cross` large, neutrons *lowered* the dose;
- an energy-ratio factor on every jump, put in to cancel that branch's overweighted
  neutrons, left the protons and neutrons made in a shield at 0.01–0.3 of a forward run
  below 100 MeV;
- slow protons redrew their origin until it was not the slowing-down neighbour, gave up
  after 128 tries, and lost most reactions below a few MeV. The origin is now drawn
  directly (`sample_same_block_out_group_except`), in the forward run too.

The weight window follows each collision's `S/σ_coll`, the in-scatter from every energy
above: 4.6 in the lowest neutron group, hundreds for a slow proton. Splitting on that
factor made copies that split again, and a run with neutrons did not finish.

Forward and adjoint now agree on the secondary fluence (`adjoint_secondary_hadrons`:
0.96–1.07 behind 10 cm of aluminium, 0.1–100 MeV). Dose over Geant4, neutrons on:

| Shield, source | Before 2026-12-25 | Now |
|---|---|---|
| Al 100 / 200 / 300 mm, AP9 | 0.98 / 1.01 / 1.06 | 1.04 / 1.06 / 1.16 |
| PE 200 / 500 mm, AP9 | 0.91 / 0.91 | 1.01 / 1.13 |
| Al, Fe 50 g/cm², hard protons (10–1600 MeV) | 0.67 / 0.66 | 1.01 / 0.98 |

Without neutrons the hard-proton rows read 0.91 (were 0.64). Trapped-proton doses rose by
2–8%. What is left above 1 grows with depth and is in the shared tables: the 1D engine
reads the same, and neutron production is 1.3–1.5 of Geant4's.

### Forward ≡ adjoint operator, by construction

In the transfer matrix the two modes differ **only** in which one they read:
`t_forward` or its per-moment transpose `t_adjoint`. That is what makes the
matrix part of forward–adjoint reciprocity a property of the code rather than a
coincidence, and it is what the tests in §1 assert. The tracking loop is not
otherwise identical — the continuous CSD step runs in opposite energy directions
with the adjoint measure weights above, and the angular model differs for
photons — which is why production reciprocity measures ~0.90 rather than 1 (§1).

---

## 5. Detector response and dose normalization

This is the subtlety that produced the long debugging arc, so it is worth being
explicit. There are **two different detector responses** in play:

| Response | Used for | Physics |
|----------|----------|---------|
| Full-energy kerma (`MultigroupData::dose_response`) | reciprocity checks on the operator itself | credits the whole group energy |
| **Si thin-detector** (`si_detector_response`) | the dose compared against forward MC and external references | mass stopping power / energy-transfer, **capped at particle energy** |

The forward MC scores energy *deposited* in a thin silicon detector: a charged
particle loses `min(S/ρ · ρt, E)` — it cannot deposit more than its kinetic
energy (a stopper dumps everything; a penetrator deposits `S/ρ · ρt`). To make
the adjoint dose comparable, `MultigroupData::si_detector_response`
(`src/adjoint/data.rs`) builds the matching response:

```text
charged:  r[g] = min( (S/ρ)(E_g) · ρt , E_g ) / ρt     // cap reproduces MC stoppers
photon:   r[g] = μ(E_g) · E_dep(E_g)                    // mass energy-transfer
```

where `ρt` is the detector areal density (`detector_areal_g_cm2`). The cap is the
key correction — without it the adjoint over-credits low-energy stoppers.

### Thin-detector dose conversion

`validation::shield2dose::exit_response_to_rad` converts the width-free exit
response to rad:

```text
dose [rad] = exit_response [MeV·cm²/g] · fluence_scale · MEV_TO_J · G_PER_KG · J_PER_KG_TO_RAD
```

`fluence_scale` comes from the transport geometry
(`TransportGeometry::fluence_scale`): 0.25 for a one-sided slab current, 1.0 for
a full-4π isotropic environment.

`exit_response` is deliberately **mesh-width-free** (energy per unit detector
mass, not integrated over a mesh cell) so the dose does not scale with an
arbitrary scoring-cell width.

### Beware circular calibration

A comparison that calibrates the multigroup dose to the forward MC will report
perfect agreement by construction. Reports must carry an **independent**
absolute column so genuine systematic and statistical differences stay visible.

---

## 6. Multi-material geometry

Stacked or nested materials introduce no cross-section artifact, provided every
material shares the same group structure — which the build pipeline guarantees by
using one fixed coupled grid for every material.

`MultigroupXs` is built per geometry material, so a material change is just a
different σ set in the cell the particle is currently in; the tracking loop
re-samples the distance to collision on crossing. Because the group grid is
shared, a group index means the same energy band on both sides of an interface.

The one real requirement is that shared grid. If two materials had different
group structures, groups would be silently mis-mapped across the interface —
which is why `MultigroupData::load` and the 3D cross-section setup check
`n_total` and the group energies rather than trusting the caller.

---

## 7. Known trends and limitations

The 3D adjoint MC is pinned against committed Geant4 solid-sphere references;
the current measured ratios and their gates are in
[`VALIDATION.md`](VALIDATION.md) (authoritative), with band provenance in
[`REFERENCE_CURVES.md`](REFERENCE_CURVES.md). As of 2026-11-25:

- **Electrons:** the production adjoint reads AE9 dose at **0.81–0.87** of the
  Geant4 forward sphere through 5 mm Al and 1.18–1.31 at 8 mm, and falls further
  short behind high-Z (Cu 0.57–0.79, W 0.46–0.50; `dose_depth_materials`). Past
  the direct-electron range the dose is bremsstrahlung-carried, and the analog
  adjoint photon chain returns about half of it; `SRTC_ADJ_BREMS_MESH=1` is the
  opt-in fix (`ELECTRON_ADJOINT_CHMS_LOG.md` M13–M14).
- **Protons:** AP9 dose behind solid Al reads **1.05 / 1.13** of Geant4 at
  100 / 200 mm (`reference_deep_proton`, after the 2026-11-25 nuclear-removal and
  hadron jump-measure fixes); 300 mm reads 1.64 and is pinned (the p→n→p adjoint
  lineage).
- **Photons:** the kerma / energy-transfer response is used for operator
  reciprocity checks; the Si energy-transfer response is used for anything
  compared against forward MC or an external code.

Open items are tracked in [`VALIDATION_REFERENCE.md`](VALIDATION_REFERENCE.md)
§7. Regression tests are gated on the built data
(`data/processed/jendl-5/multigroup_coupled.h5`) and skip cleanly when the
multigroup library has not been generated.

---

## 8. Where things live

| Path | Role |
|------|------|
| `src/adjoint/data.rs` | coupled multigroup loader, block accessors, `group_source`, `si_detector_response` / `detector_response` |
| `src/mc3d/mgxs.rs` | mass σ → volume σ, `sigma_transport` removal, forward/transposed scatter sampling |
| `src/mc3d/workflow.rs`, `src/mc3d/track.rs` | 3D forward/adjoint history loop, weight windows, CSD policy |
| `src/validation/shield2dose.rs` | `exit_response_to_rad`, `slab_fluence_scale`, Shield2Dose reference parsing |
| `src/validation/transport_modes_compare.rs` | `compare-transport-modes` (1D forward MC vs 3D adjoint MC) |
| `src/validation/triple_compare.rs` | `compare-all` (Shield2Dose vs 1D forward MC) |
| `src/validation/slab_compare.rs` | `compare-slab-geometries` |
| `tests/reference_adjoint_dose.rs` | 3D adjoint dose pinned vs the Geant4 adjoint reference |
| `srtc-data/src/multigroup/matrices.rs` | transfer-matrix assembly, transport correction, adjoint transpose, verification gates |
