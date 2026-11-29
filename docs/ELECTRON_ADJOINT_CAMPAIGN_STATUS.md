# Electron adjoint campaign — status and what to do next

Written 2026-08-29 at the end of the P0–P3 phases; the "next campaign" section
revised 2026-08-30 after its first experiment was run. This is the entry point:
it says what is known, what each number means, and which piece of work is next.
Detail lives in [`ADJOINT_ELECTRON_SINGLE_TRACK.md`](ADJOINT_ELECTRON_SINGLE_TRACK.md)
(the track-level instrument and every measurement it produced).

## The question

An adjoint electron dose behind a shield reads roughly half what a
geometry-matched forward calculation gives, and the gap grows with shield
thickness. Everything below is about locating that, and it is now located.

## What is settled

**The dose response function is not the problem.** Folding the *forward's* own
arrival flux through the *adjoint's* own response function reproduces the
forward's dose to **0.90×** (the residual is flux below the 0.1 MeV tally floor).
Given the right flux, the response gives the right dose. This matters because the
response is the natural suspect and the site's spectrum panels cannot test it —
they recover the adjoint spectrum by dividing that same response out, so the
operation cancels exactly what is in question.

**The scoring machinery is not the problem.** An adjoint history scores
`weight × J(arrival group)`. The track harness gave the source region one
mono-energetic line, so only a walk landing in that single group could register,
and the score fraction read 0/200. With a band, every history that reaches the
source scores (63/63, 102/103, 133/133).

**The deficit is histories not arriving.** The fraction of adjoint histories that
get back to the source region falls the same two ways the dose does — with
softer electrons and, much harder, with thicker shields:

| | SRTC | Geant4 | ratio |
|---|---|---|---|
| 2 mm Al, 0.3 MeV | 0.315 | 0.545 | 0.58 |
| 2 mm Al, 4.0 MeV | 0.795 | 0.965 | 0.82 |
| 1 MeV, 1 mm | 0.710 | 1.000 | 0.71 |
| 1 MeV, 8 mm | 0.190 | 0.755 | **0.25** |

**The cause is over-scattering, and the term is named.** SRTC's detour ratio
(path ÷ straight-line displacement) is 1.43–1.71× Geant4's across a 13× range of
energy and an 8× range of thickness — a near-constant multiplier, which is what
pointed at a single over-strong term rather than an energy-dependent kernel
error. `track.rs` states it directly: *"the multigroup σ_transport is ~16× too
strong for MS"*, in the comment above the branch that replaces it with a
Highland-anchored screened-Rutherford condensed history. That branch is gated on
`TrackOptions::electron_chms`, **default false for electrons** while
`proton_chms` defaults true.

**The sub-MeV residual was the harness, not the physics.** The slab killed any
reverse history that turned around and crossed the detector plane
(`importance: 0.0` behind it), where the production sphere and Geant4's sphere
let it carry on through material. With 2 mm of backing — what a sphere of the
same shield gives on the far side — the 0.3 MeV escape fraction goes 0.315 →
0.525 against Geant4's 0.545, a ratio of **0.96**, and CH-MS makes no difference
at that energy. Above ~1 MeV the scattering term is what matters instead: at
2 MeV backing alone gives 0.78 and CH-MS carries it to 0.96. With both, the
reverse walk reaches the source within 4–17% of Geant4 across 0.3–2 MeV. There
is no third mechanism in the escape observable.

**Turning it on works, at track level and at dose level.** The detour lands on
Geant4's within a few percent from 0.5 MeV up. Dose against the committed Geant4
sphere reference: AE9 electrons **0.57 → 0.76** at 3 mm and **0.46 → 0.84** at
5 mm. On a real mission's electron leg behind 1.08 g/cm², **0.50 → 0.80** of the
geometry-matched forward.

**And against the Geant4 ADJOINT solver** (2026-08-30,
[`SRTC_VS_GEANT4_ADJOINT_RESULTS.md`](SRTC_VS_GEANT4_ADJOINT_RESULTS.md)), which is the
stronger statement because the reference is an independent adjoint rather than a
forward. Converged settings (`--mc3d-histories 8000 --g4-histories 1000000`):

| depth | off | on |
|---|---|---|
| 1 mm | 0.875 | 0.739 |
| 2 mm | 0.872 | 0.917 |
| 5 mm | 0.503 | **0.927** |
| 10 mm | *not usable* | *not usable* |

CH-MS costs ~15% at 1 mm and roughly doubles the 5 mm result into agreement. Note also
that the shallow electron over-prediction older docs report is **gone** on current main
(2.485 → 0.875 at 1 mm); the remaining default-mode error is a single monotonic
attenuation deficit, not the front-loaded shape those docs describe.

**Statistics are not a detail here.** At the `--mc3d-histories 100 --g4-histories 40000`
settings the earlier snapshot used, the Geant4 10 mm point was 2× high and the SRTC one
4× low; the two compounded into a "CH-MS buys 7.4× at 10 mm" reading that did not
survive convergence. The 10 mm cell is still not converged at 8000 histories (a 6× swing
across settings with CH-MS on) and the reference itself disagrees there
(Shield2Dose/Geant4 = 2.21 against 0.94–1.13 at 1–5 mm), so it carries no conclusion in
either direction. Deep-electron claims need that cell fixed first.

## The bremsstrahlung channel (2026-08-30)

The sphere adjoint ran ONE pass. `run_adjoint_with_response` used a single
species for the birth response, the transport primary and the source block, so
the only channel it could score was "X deposits" ← "X is in the environment" —
primary ionisation. `adjoint_passes_for` has listed `(Photon, Electron)` as the
second required pass for an electron source all along, and the sphere never ran
it. That is bremsstrahlung: past ~1 g/cm² of Al the electron's range is spent and
what reaches a central detector is photons made in the shield. Brem share of the
total: 0.0% at 1 mm, 0.2% at 2 mm, 2–5% at 5 mm, **49–82% at 10 mm**.

`run_adjoint_species_pass` can now express it and `SRTC_SPHERE_MULTIPASS=1` runs
every channel `adjoint_passes_for` lists. It is **not** on by default, because:

**The brems pass is decided by a handful of histories.** Kish effective sample
size (`SRTC_ADJ_TAIL=1`), 20 000 histories per pass:

| shield | e→e n_eff | γ→e n_eff | γ→e rel SE |
|---|---|---|---|
| 1 mm | 4563 (22.8%) | **4.3** (0.02%) | 48% |
| 2 mm | 3077 (15.4%) | **1.8** (0.009%) | 74% |
| 5 mm | 977 (4.9%) | **7.7** (0.04%) | 36% |
| 10 mm | 24.9 (0.12%) | **1.4** (0.007%) | 83% |

n_eff of 1–8 out of 20 000 **at every depth** — so this is a property of the pass,
not of deep shielding, and it is why the channel moved 4.2× for 4× the histories.
Any dose it reports is one or two histories wide. A photon born at the detector
has to reverse-convert to an electron *and* land where the AE9 source is nonzero;
almost none do, and the few that do carry enormous scores. **This wants variance
reduction on the γ→e conversion (forced conversion / biased channel selection)
before any number from it is quotable.** The electron pass degrades with depth
too (22.8% → 0.12%), which is ordinary deep-adjoint behaviour by comparison.

**A transpose bug was found on the way.** `zero_electron_brems` zeroed `[e][γ]`
in both matrices; `t_adjoint` is stored transposed, so that index there is the
Compton/pair block. "Brems off" left the adjoint reverse-brems path live and
disabled adjoint Compton instead — affecting four call sites including
`tests/electron_reciprocity.rs`, whose premise is an adjoint run with brems off.
Fixed; the test still passes with correct matrices.

### Which reference to trust, and where (2026-08-30)

Three references, and each fails somewhere. Using the wrong one at the wrong
depth has already produced two retracted conclusions in this campaign.

| depth | Geant4 adjoint (Al) | Shield2Dose | Geant4 forward |
|---|---|---|---|
| ≤3 mm | ~~good (adj/fwd 0.99–1.02)~~ **uncertified** | good (G4/S2D 0.96–1.01) | good |
| 5 mm | ~~good (0.994)~~ **uncertified** | no data | good |
| 8–10 mm | **diverges (2.8e69)** | **~50% high** (G4/S2D 0.661 @8 mm) | good |

On aluminium the Geant4 adjoint is **uncertified at every depth**: the ≤3 mm and
5 mm entries came from runs whose sensitive volume had displaced the whole shield,
and once the geometry is fixed the self-check diverges at 1 mm too. Off
aluminium it does certify — Fe/Cu/W to 1.5–3.9% at 3.5–4.0 mm. Details below.

**Retracted 2026-08-31 — see the next section. The Geant4-adjoint column above
was measured in a geometry with no shield in it.**

The Geant4 *adjoint* self-check (`compare_g4_forward_vs_adjoint.py`) certifies it
to 1–2% at 1–5 mm and blows up at 10 mm. Shield2Dose matches the Geant4 *forward*
to 2% out to 3 mm (`geant4/sphere_dose/reference/ae9_electron/dose_depth.csv`,
column `ratio_g4_over_s2d`: 0.982 / 1.010 / 1.012 / 0.955 at 0.5/1/2/3 mm) and
then drifts, reading **0.661 at 8 mm** — S2D is half again too high there. So the
only reference good at depth is the **Geant4 forward**, and any deep number
quoted against the adjoint or against S2D is quoted against a broken yardstick.

### Deep comparison, and why it is still not a result

Against the Geant4 forward, AE9 electrons on Al, 300 000 histories per pass:

| depth | e→e only | + brems | G4 fwd | (e+γ)/G4 |
|---|---|---|---|---|
| 5 mm | 5.377e-1 | 6.189e-1 | 1.3457e0 | 0.460 |
| 8 mm | 3.978e-2 | 1.397e-1 | 1.3190e-1 | **1.06** |

The 8 mm agreement is tempting and should not be believed yet: n_eff there is
**4.0 out of 300 000**, and the 5 mm photon channel has climbed monotonically
with statistics (1.14e-2 → 2.87e-2 → 8.13e-2 at 20k/80k/300k), which is an
estimator still finding its tail and therefore still biased low. The right
reading is that brems moves 8 mm from 0.30 to order-unity, not that it lands on
1.06.

### The channel is not aluminium-specific

Brems share of the total adjoint dose, AE9 electrons, depths matched in areal
density (`brems_channel_across_materials`):

| g/cm² | Al (Z=13) | Fe (26) | Cu (29) | W (74) |
|---|---|---|---|---|
| 0.54 | 0.2% | 0.4% | 0.2% | 2.5% |
| 1.35 | 2.1% | 10.4% | 17.8% | 12.6% |

Live in all four, and the share climbs with Z at fixed shielding, as a Z²-scaling
yield should. The `zero_electron_brems` transpose fix is material-independent by
construction — it is index arithmetic over the block layout, with no material
term.

### The Geant4 adjoint now answers off aluminium — and its certification does not (2026-08-31)

PR #195 gave the adjoint app `SHIELD_MATERIAL`, which is what let the table above
finally be held against an independent adjoint. Doing that turned up two defects
in the *certification*, both of which the "which reference to trust" table rests
on.

**1. The self-check was measuring a silicon ball.** `RMC01DetectorConstruction`
places the Si sensitive volume as a **daughter of the shield orb**, with no
overlap check, so an SV at least as large as the shield silently displaces all of
it. The recorded certification ran `--sv-radius-mm 3`, so every shield ≤3 mm had
no shield material at all. The tell: at a 3 mm shield, `G4_Al` and `G4_W` agree to
**0.2%**; nested at 0.5 mm they differ by **137×**.

**2. With a real shield, aluminium diverges at every depth, not just deep ones.**
Nested inside 1 mm of Al, 4e6 adjoint histories give **3.41e+67** against a
forward measured to 0.91%. And it is a rare enormous-weight history whose rate
rises with depth rather than a threshold — 6.5 and 7.0 mm read 0.50%-converged at
3e5 histories and blow up at 4e6. **Apparent convergence at low statistics is not
evidence of health**, which is the same trap this campaign already fell into once
with the 10 mm cell.

**What still holds.** The divergence needs *both* the power-law primary spectrum
and a low-Z (long reverse-walk) shield. Fe/Cu/W stay finite and 0.5%-converged at
2e7 histories out to 12 mm, and the **file-spectrum** dose runs every comparison
on this page actually uses are stable in aluminium too (2e6 vs 2e7 histories:
50.18 vs 51.37 rad at 0.54 g/cm²; 1.084 vs 1.111 at 1.35). So the dose numbers are
not implicated — their certificate is.

**The certification that survives**, geometrically valid and converged (1e8
forward / 2e7 adjoint, both legs 0.5%): Fe/Cu/W reproduce their own forward to
**1.5–3.9%** at 3.5–4.0 mm (1.037/1.039/1.023 and 1.033/1.029/1.015). **Aluminium
has no valid certification at any depth.**

Both harnesses now refuse the configurations rather than returning them:
`compare_g4_forward_vs_adjoint.py` skips `SV radius >= shield`, and
`run_geant4` skips a detector whose corner does not fit inside the shield orb.

### Cross-material adjoint dose: SRTC against Geant4 (2026-08-31)

The reference column the brems table never had. Geant4 adjoint, AE9 electrons, Si
detector at SRTC's own 0.0233 g/cm², 2e6 histories, depths matched in areal
density (`geant4/sphere_dose_adjoint/scripts/brems_across_materials.py`), against
SRTC's **sum** of the e→e and γ→e passes — Geant4 does not decompose into
channels, so the comparison is of totals:

| g/cm² | | Al | Fe | Cu | W |
|---|---|---|---|---|---|
| 0.54 | Geant4 | 5.014e1 | 4.333e1 | 4.484e1 | 4.329e1 |
| | SRTC (e+γ) | 4.441e1 | 2.348e1 | 1.685e1 | 5.07e0 |
| | **SRTC/G4** | **0.886** | *0.542* | *0.376* | *0.117* |
| 1.35 | Geant4 | 1.083e0 | 7.615e-1 | 8.030e-1 | 4.880e-1 |
| | SRTC (e+γ) | 5.283e-1 | 2.188e-1 | 1.999e-1 | 2.582e-1 |
| | **SRTC/G4** | **0.488** | **0.287** | **0.249** | **0.529** |

**Superseded 2026-08-31 (below) — the box detector under-shielded Geant4.**
The Geant4 sensitive volume is a daughter of the shield orb, so a box detector of
corner extent 0.15 mm inside a nominal 2.0 mm orb transports only 1.85–1.95 mm of
Al, while SRTC's point at the centre transports the full 2.0 mm. That biases every
Geant4 cell high, and at areal-matched high-Z depths it is fatal: 0.54 g/cm² of W
is a 0.280 mm orb, so the detector corner left 0.13 mm of tungsten.

### The same comparison with the geometry fixed (2026-08-31)

A **sphere** sensitive volume of radius r inside an orb of radius `thickness + r`
transports exactly `thickness` from every direction — no averaging ambiguity, and
it works however thin the shield is, which retires the high-Z problem above. It
also gives an exact detector match: a Si sphere of radius r has mean chord 4r/3,
so `ρ_Si·4r/3` is the SRTC areal density that corresponds to it. r = 0.075 mm is
exactly SRTC's default 0.0233 g/cm² thin detector.

**Both engines, both detector conventions** (`--det-sphere-radius-mm`;
`SRTC_DET_AREAL_G_CM2` on the SRTC side), AE9 electrons, SRTC = e→e + γ→e:

| | | Al | Fe | Cu | W |
|---|---|---|---|---|---|
| **0.54 g/cm², POINT** (r=0.075 mm ↔ 0.0233) | Geant4 | 4.485e1 | 3.025e1 | 2.891e1 | 1.290e1 |
| | SRTC | 4.543e1 | 2.321e1 | 1.614e1 | 4.93e0 |
| | **SRTC/G4** | **1.013** | 0.767 | 0.558 | 0.382 |
| **0.54 g/cm², VOLUME** (r=1.0 mm ↔ 0.3107) | Geant4 | 1.834e1 | 9.263e0 | 8.690e0 | 3.371e0 |
| | SRTC | 3.110e1 | 1.629e1 | 1.139e1 | 3.186e0 |
| | **SRTC/G4** | 1.695 | 1.758 | 1.310 | 0.945 |
| **1.35 g/cm², POINT** | Geant4 | 9.869e-1 | 8.780e-1* | 5.976e-1 | 3.072e-1 |
| | SRTC | 6.777e-1 | 2.373e-1 | 1.918e-1 | 2.621e-1 |
| | **SRTC/G4** | 0.687 | 0.270* | 0.321 | 0.853 |
| **1.35 g/cm², VOLUME** | Geant4 | 4.995e-1 | 2.133e-1 | 2.029e-1 | 9.564e-2 |
| | SRTC | 5.156e-1 | 1.293e-1 | 9.167e-2 | 8.397e-2 |
| | **SRTC/G4** | 1.032 | 0.607 | 0.452 | 0.878 |

\* Geant4's Fe point cell carries 32% statistical error and carries no conclusion.

**The detector convention is worth up to 2.5× in the verdict**, so a ratio quoted
without it is not a result. In aluminium at 0.54 g/cm² SRTC lands on Geant4 to
1.3% with a point detector and over-predicts by 70% with a 1 mm sphere.

**And the convention-dependence is itself a diagnostic.** Going from point to a
1 mm sphere at 2 mm Al, Geant4's dose falls **2.45×** (44.85 → 18.34) while
SRTC's falls only **1.46×** (45.43 → 31.10). Dose in a thick detector is diluted
by exactly the electrons that STOP inside it (`E/areal` instead of `dE/dx`), so a
shallower fall means SRTC's arriving electron spectrum is **too hard** — too few
arrivals soft enough to stop in the detector. That is an independent line on the
same arrival-flux deficit the campaign already localised, and it is measurable
without any adjoint/forward comparison at all.

### Aluminium depth series, point convention, against all three references (2026-08-31)

SRTC 3D adjoint (e→e + γ→e, thin detector 0.0233 g/cm², `spherical_4pi`) against
the committed Geant4 **forward** sphere reference and Shield2Dose
(`geant4/sphere_dose/reference/ae9_electron/dose_depth.csv`), AE9 electrons on Al:

| mm | SRTC | G4 fwd | S2D | SRTC/G4 | SRTC/S2D | G4/S2D |
|---|---|---|---|---|---|---|
| 0.5 | 1.068e3 | 1.119e3 | 1.140e3 | 0.954 | 0.937 | 0.982 |
| 1.0 | 2.674e2 | 2.934e2 | 2.905e2 | 0.911 | 0.920 | 1.010 |
| 2.0 | 4.537e1 | 5.937e1 | 5.866e1 | 0.764 | 0.773 | 1.012 |
| 3.0 | 9.726e0 | 1.518e1 | 1.590e1 | 0.641 | 0.612 | 0.955 |
| 5.0 | 6.265e-1 | 1.346e0 | — | 0.466 | — | — |
| 8.0 | 1.086e-1 | 1.319e-1 | 1.995e-1 | 0.823 | 0.544 | 0.661 |

SRTC and Shield2Dose agree with each other about as well as SRTC agrees with
Geant4 down to 3 mm, because G4 and S2D agree to 1–5% there; past 5 mm S2D is the
one that breaks (0.661 at 8 mm), so **SRTC/S2D = 0.544 at 8 mm is against a broken
yardstick** and SRTC/G4 = 0.823 is the one to read — and even that is 63% brems on
the SRTC side, which is the n_eff-limited channel.

Two caveats. The reference's own detector thickness **varies with depth**
(0.1/0.1/0.2/0.3/0.5/0.8 mm), so only the 0.5 and 1.0 mm rows match SRTC's
0.0233 g/cm² exactly; deeper rows use a thicker detector, which by the convention
sweep above reads LOW, so the true point-convention SRTC/G4 is if anything worse
than the table says. And the brems share climbs with statistics — Al at
1.35 g/cm² read 2.1% at 20k histories and **18.8% at 200k**, a 9× move for 10×
the histories, so the γ→e channel is still not converged and every "+brems" total
here is a lower bound.

### Heavy ions in Fe and W, against OLTARIS (2026-08-31)

Nothing had ever been run against the `HEAVY_ION_TRANSPORT/` block of the
committed OLTARIS solid-sphere exports (`test_spectrums/OLTARIS/`) — the only
heavy-ion reference the campaign used was the BON2020 **aluminium slab**. The
spheres score at the CENTRE, so every direction sees exactly the radius and the
comparison is a 1D transport through ρ·R (`tests/heavy_ion_oltaris_fe_w.rs`).

Two species carry the question. SRTC's ion transport is stopping power plus
Tripathi/Kox attenuation with **no fragment production**, so **He** (which OLTARIS
builds up from fragmenting heavies) is the fragment observable and **Fe56** (top
of the spectrum, only attenuates) is the attenuation observable.

| g/cm² | Al He | Al Fe56 | | Fe He | Fe Fe56 | | W He | W Fe56 |
|---|---|---|---|---|---|---|---|---|
| ~1 | 0.991 | 1.009 | | 0.994 | 1.003 | | 0.991 | 1.003 |
| ~2–4 | 0.987 | 1.018 | | 0.995 | 1.038 | | 0.995 | 1.029 |
| ~8–10 | 0.976 | 1.152 | | 0.997 | 1.085 | | 1.003 | 1.081 |
| ~16–20 | 0.945 | 1.262 | | 1.001 | 1.185 | | 1.016 | 1.176 |
| ~39 | — | — | | 1.017 | 1.555 | | 1.045 | 1.407 |

**Fe56 over-predicts everywhere and the error compounds with depth** — SRTC's ion
attenuation is too weak. At fixed areal density the over-prediction is largest in
Al (1.26 at 20 g/cm²) and smallest in W (1.18 at 19.3), which is the right
ordering for an attenuation error rather than a target-A scaling error: per
g/cm² the reaction cross section falls with target A, so 20 g/cm² of Al is
several times more interaction lengths than 20 g/cm² of W.

**He is within 5% in all three materials**, but it moves the wrong way with
target: in Al it declines with depth (0.993 → 0.945), the expected fragment
deficit, while in Fe and W it climbs *above* 1 (1.017, 1.045). Transmitted He is
dominated by surviving primary alphas (~5e3 against ~1.5e1 for Fe56), so the
too-weak attenuation pushes it up and the missing fragment source pushes it down;
in Al the fragment term wins and in Fe/W the attenuation term does. **Neither
material's He number should be read as validating fragment production** — it is
two errors of opposite sign in one observable.

Note the three jobs do not share a boundary spectrum (all three files differ), so
absolute fluxes are not comparable across materials; each ratio is against its own
source, which is what makes the ratios comparable.

## What is not settled

**The mid-energy overshoot.** Narrow near-monoenergetic bands move the wrong way
with CH-MS on — 2.5 MeV 0.88 → 1.83, 3.5 MeV 1.68 → 2.77 — while full trapped
spectra improve. CH-MS is redistributing where dose is credited across energy,
not scaling it, and an environment weighted differently from AE9 could land on
the wrong side of that. **This is the reason the default has not been flipped.**

**Cost.** CH-MS is slow: the backscatter suite runs 36 s off and 203 s on; the
reciprocity gate takes 22 minutes.

## The next campaign: the mid-energy overshoot

One thing blocks turning `electron_chms` on by default, and it is well posed.

**The observation.** With CH-MS on, whole trapped spectra improve against Geant4
(AE9 0.57 → 0.76 at 3 mm, 0.46 → 0.84 at 5 mm) while narrow near-monoenergetic
bands at the same depth overshoot: 2.5 MeV 0.88 → 1.83, 3.5 MeV 1.68 → 2.77,
5.0 MeV 1.50 → 1.47. Sub-range bands stay near zero either way (1.5 MeV, whose
range is 0.83× the shield: 0.03 → 0.02).

**What that means.** CH-MS is changing *where across arrival energy* dose is
credited, not scaling it. A spectrum that happens to weight the compensating
regions improves; one weighted differently need not. That is why this cannot be
shipped on the strength of AE9 alone.

**What is already excluded.** The escape observable is closed — with the backed
harness the reverse walk reaches the source within 4–17% of Geant4 across
0.3–2 MeV, so this is not histories failing to arrive. The response operator is
exonerated at 0.90 closure, now reproduced independently (below). Scoring is
exonerated. So the overshoot lives in the *energy distribution* of what arrives,
or in the weight each arrival carries.

### First experiment — run 2026-08-30, and it moved the question

The experiment as originally written was *"repeat the response-fold closure with
CH-MS on; it should still give ~0.90"*. Running it required building the fold
first — the 0.90 was ad hoc and nothing was committed — and building it exposed
that the sentence conflates two different folds.

**§7's 0.90 is real and reproducible.** `fold_1d_closure_vs_section7` folds the
**1D forward's** arrival spectrum through the adjoint response and compares it
against the 1D run's own dose, on the AE9 electron environment in
`spherical_4pi`:

| shield | dose [rad/day] | folded | closure |
|---|---|---|---|
| 1.0 mm | 2.9399e2 | 2.5390e2 | 0.864 |
| 1.5 mm | 1.1535e2 | 1.0236e2 | 0.887 |
| 2.0 mm | 5.2709e1 | 4.7776e1 | **0.906** |
| 3.0 mm | 1.4672e1 | 1.3205e1 | **0.900** |
| 4.0 mm | 4.7656e0 | 4.1489e0 | 0.871 |

That is an independent reimplementation reproducing a number measured months
earlier. **The response operator is exonerated, as recorded.**

**But CH-MS cannot be tested on that fold.** `SRTC_E_CHMS` is a 3D multigroup
track option; the 1D continuous-energy stack never sees it. §7 frames the whole
electron comparison as "adjoint ÷ 1D forward MC", so its closure is the 1D fold —
and "repeat it with CH-MS on" therefore has no meaning. The CH-MS-sensitive fold
is the **3D forward's**, which is a different quantity whose baseline is not
0.90, so the expectation does not transfer.

**What the 3D fold says** (`response_fold_closure_grid`, 4 mm Al, 200k histories,
`SRTC_FOLD_AREAL=0.0233` matching the 1D detector convention):

| E₀ | range/shield | CH-MS off | CH-MS on |
|---|---|---|---|
| 1.5 MeV | 0.83× | 0.900 | 0.292 |
| 2.5 MeV | 1.44× | 1.406 | 1.376 |
| 3.5 MeV | 2.02× | 1.461 | **1.604** |
| 5.0 MeV | 2.86× | 1.411 | **1.633** |

Two readings. At 1.5 MeV — where the response's stopping cap binds — the 3D fold
agrees with the 1D one at 0.900, so the two operators do line up where the
electron is a stopper. **Above range they disagree by 41–46%**, and CH-MS widens
that to 60–63%. Not an areal artifact: matching the areal moves 1.5 MeV from
0.380 to 0.900 and leaves 2.5–5.0 MeV at 1.41–1.46, because the cap does not bind
for non-stoppers.

Separately, CH-MS raises the 3D forward's own **deposited** dose at 3.5 MeV by
76% (3.22e-1 → 5.68e-1 MeV/g). It is mode-symmetric, so flipping the default
moves forward results by that much too — that belongs in the flip decision
alongside the adjoint gains.

**The climb-toll branch is closed.** The original plan sent a moved closure to
`e_csd_measure` / `e_s_measure`. Those are applied inside
`TransportMode::Adjoint` (`src/mc3d/track.rs:1933`), so they cannot act on a
forward-only fold and cannot explain this.

**Where that leaves it.** The deficit is not the response operator — settled
twice now. The open question has moved to the 3D multigroup stack's own
consistency: `dose_by_group` is scored from the tracker's stopping power while
the fold applies the analytic thin-detector response to the same tracks' path
length, and above range those disagree by ~40% before CH-MS and ~60% after.
Whether that is the multigroup discrete-collision energy loss diverging from
analytic dE/dx (CSD is disabled in 3D MG to avoid double-counting `σ_transport`)
or a genuine operator inconsistency is **not yet established** — that is the next
piece of work, and it is upstream of the mid-energy overshoot rather than a
detour from it.

**Gates for calling it done.** Band table inside 0.8–1.25 at 2.5/3.5/5.0 MeV;
AE9 at 3 and 5 mm inside 0.8–1.25; the **1D** response-fold closure still ~0.9
(it is the operator check, and CH-MS must not be able to move it); the 3D fold's
above-range closure explained, if not yet closed; the physics tier's electron arm
green with the switch on. Then flip the default — it is mode-symmetric, so
forward results move too, and `electron_backscatter`, `electron_coupling` and
`electron_reciprocity` already pass with it on.

Until that lands, **`SRTC_E_CHMS=1` is the right setting for a deep-shield
electron adjoint dose**, and it is a documented lever rather than a default.

## A separate campaign: the high-Z bremsstrahlung gap

Not adjoint, larger in absolute terms, and now gated rather than only recorded.
`tests/dose_depth_materials.rs` measures the **1D forward** electron dose behind
tungsten at **0.07–0.09 of Geant4** at 0.97 and 3.86 g/cm², while aluminium
matches and iron is 0.85–1.29 at 0.5–1 mm. `REFERENCE_CURVES.md` row 5 had this
by hand at ~0.05 since 2026-07; nothing enforced it. Tungsten is where dose
behind the shield stops being surviving primaries and becomes bremsstrahlung made
inside the shield, so it indicts the radiative chain rather than the electron
transport aluminium validates. Pinned 0.02–0.30 with an `#[ignore]`d 0.6–1.6
target that flips green when it closes.

Any electron dose behind a high-Z shield, forward or adjoint, is currently about
an order of magnitude low. For a mission that matters more than everything above.

## Two traps this campaign fell into

Both cost real time and both are easy to repeat.

**Transport geometry.** `dose-depth-curve` defaults to
`--transport-geometry straight_ahead`, but the Geant4 sphere references,
`scripts/dose_spectrum_report.py` and the 3D adjoint point detector all use
`spherical_4pi`. For electrons near end-of-range the two differ by **2.5–3.6×**
(measured against the AE9 reference: `straight_ahead`/G4 = 2.53 at 3 mm and 3.64
at 5 mm; `spherical_4pi`/G4 = 0.99 and 1.11). Comparing an adjoint dose against a
`straight_ahead` forward exaggerates the adjoint deficit ~3× — it produced a
"6.4× low" verdict that was really ~2×. The **deterministic raytrace transports
straight along each ray**, so it tracks `straight_ahead` and inherits the same
over-prediction for electrons on a sphere; it is not a neutral arbiter for them.

**Metrics that include free flight.** A reverse history that leaves the shield
then flies to the world boundary adds tens of mm of straight vacuum path. Left in
the average, that pulls the detour toward 1.0 and divides the energy gain by a
length over which nothing was gained — reading 0.22 MeV/mm (ratio 0.40 vs Geant4,
"CSD is broken") where the in-shield walk reads 0.52 (ratio 0.95, CSD is fine).
See `summarize_track_in_shield`.

## Tools

| what | where |
|---|---|
| single adjoint histories, JSONL | `srtc debug-adjoint-track` |
| SRTC vs Geant4, one pair | `scripts/adjoint_track_diff.py` |
| the grid, both engines, variants | `scripts/adjoint_track_sweep.py --srtc-env SRTC_E_CHMS=1 --label chms` |
| committed Geant4 reference tracks | `geant4/sphere_dose_adjoint/reference/adjoint_electron_tracks.jsonl` |
| 4-way dose vs Geant4/Shield2Dose | `scripts/dose_spectrum_report.py` |
| Geant4 adjoint vs its own forward, per material | `geant4/sphere_dose_adjoint/scripts/compare_g4_forward_vs_adjoint.py --shield-material G4_W --shields-g-cm2 1.35` |
| Geant4 adjoint dose vs shield material (the brems-vs-Z reference) | `geant4/sphere_dose_adjoint/scripts/brems_across_materials.py` |
| response-fold closure, 1D and 3D | `src/validation/response_fold.rs` (both `#[ignore]`d; `SRTC_FOLD_AREAL` pins the detector convention) |
