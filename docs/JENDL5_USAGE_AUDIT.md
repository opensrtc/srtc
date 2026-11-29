# Which JENDL-5 data the multigroup pipeline actually uses

Answers "are all the neutron cross sections from JENDL-5 used during any neutron
transport, primary or secondary?" from the files on disk rather than from
memory. Regenerate the evidence with:

```bash
cargo run -p srtc-data --example endf_inventory -- \
  data/reference/endf/jendl-5/n/n_013-Al-27_1325.zip
cargo run -p srtc-data --example mf6_products -- <extracted>.dat 5 16 22 28 91
cargo run -p srtc-data --example mu_curve -- \
  data/reference/endf/jendl-5/n/n_013-Al-27_1325.zip 27
```

Reference nuclide throughout: **Al-27** (`n_013-Al-27_1325`). Fe-56 is noted
where its file differs — it carries 241 MF3 MTs and 233 MF6 MTs against Al-27's
34 and 7, so per-level data is present for some nuclides and lumped for others.

Everything below describes the **3D multigroup** stack (`multigroup_coupled.h5`,
built by `srtc-data/src/multigroup/`). The 1D continuous-energy stack is a
separate path — see `docs/CLAUDE_GETTING_STARTED.md`.

## Neutron sublibrary (`jendl-5/n/`)

| Section | Content | Status |
|---|---|---|
| MF2 MT151 | resonance parameters | **used** — reconstructed and added to the MF3 background (`endf_mf2.rs`) |
| MF3 MT1 | total | **used** |
| MF3 MT2 | elastic | **used** |
| MF3 MT5 | lumped nonelastic | **used** |
| MF3 MT102 | radiative capture (n,γ) | **used** |
| MF3 MT103 | (n,p) | **used** — the sub-MT5 part of the n→p return channel |
| MF4 MT2 | elastic angular distribution | **used as of 2026-08** — was ignored; `mu_bar` was a hard-coded `0.1` |
| MF6 MT5 ZAP=1 | (n,xn) yield + spectra | **used as of 2026-08** — multiplicity was pinned at 1 |
| MF6 MT5 ZAP=0 | prompt γ yield + spectra | **used as of 2026-08** — was absent entirely |
| MF6 MT5 ZAP=1001 | (n,xp) yield + spectra | **used** |
| MF3/MF6 MT16, 22, 28, 91 | (n,2n), (n,n'α), (n,n'p), continuum inelastic | **lumped** into the derived nonelastic; not resolved per channel |
| MF3 MT51–91 | 40 discrete inelastic levels | **lumped**; the level structure is not resolved |
| MF4 MT51–70 | per-level angular distributions | **not used** |
| MF12/13/14/15 | photon production multiplicities and spectra (23 MTs) | **not used** — see below |
| MF8, MF10 | radioactive product yields, production XS | **not used** (activation, out of scope) |
| MF33/MF34 | covariances | **not used** (no uncertainty propagation) |

## Proton sublibrary (`jendl-5/p/`)

Al-27's proton evaluation carries only MF3 MT2/MT5 and MF6 MT2/MT5 — there is no
MF4, and no MF12–15. So the proton block has less to draw on to begin with.

| Section | Content | Status |
|---|---|---|
| MF3 MT2, MT5 | elastic, lumped nonelastic | **used** |
| MF6 MT5 ZAP=1 | (p,xn) yield + spectra | **used** |
| MF6 MT5 ZAP=0 | prompt γ yield + spectra | **used as of 2026-08** — was absent entirely |
| MF6 MT5 ZAP=1002/1003/2003/2004 | d, t, ³He, α | **not used** — light-ion secondaries are not transported by the 3D MG stack |
| MF6 MT5 ZAP≥4007 | ~60 residual nuclides | **not used** (activation) |

## What changed in 2026-08, and why it mattered

### 1. Hadron → photon production (`p→γ`, `n→γ`)

`build_coupled`'s hadron loop emitted only `p→n`. Measured directly on the
shipped library, `T[p→γ]` and `T[p→e]` were **identically zero in every material
of every installed library** — so a proton or neutron source produced literally
no photons and no electrons.

The data was in the *same* MF6 MT5 section the (p,xn) build already read, as
product ZAP=0 with LAW=1, and `capture_law1_spectra` already existed. Yields:
1.295 γ per nonelastic reaction for the Al-27 proton evaluation at 200 MeV,
1.316 for the neutron one.

Block sums after rebuilding (`forward/T_coupled`, l=0, summed over the block):

| material | p→γ before | p→γ after | n→γ before | n→γ after |
|---|---|---|---|---|
| Aluminum (182) | 0 | 0.638 | 0.0057 | 0.586 |
| Silicon (88) | 0 | 0.808 | 0.0053 | 0.522 |
| Iron (271) | 0 | 0.751 | 0.0085 | 0.625 |
| Tungsten (269) | 0 | 0.707 | 0.107 | 0.841 |
| Hydrogen (353) | 0 | 0 | 0.0129 | 0.0129 |

Hydrogen staying at zero is correct: ¹H has no excited states and no
proton-induced nonelastic γ.

`n→γ` rising ~100× is the point: the old value was the (n,γ) **capture** line
alone, and capture was represented as a single hard-coded 7.0 MeV photon
(`CAPTURE_GAMMA_MEV`). The de-excitation cascade that accompanies an inelastic
scatter — the dominant neutron γ source at MeV energies — was missing. The
capture line is still hard-coded; replacing it with the evaluated MF12/15
spectra is the obvious next step and is **not** done.

Validated against PHITS — see `tests/comparisons/forward3d_phits_species/`.
The photon row went from 0.000 to **0.941–0.964** of PHITS.

### 2. Elastic mean cosine from MF4

`charged_hadron_group_xs` set `mu_bar: vec![0.1; n]` — one constant for every
group, every material, and both hadron species. `mu_bar` drives the transport
correction `Σ_tr = Σ_t − within-group l=1`, i.e. the effective mean free path.

For isotropic centre-of-mass elastic scattering the lab mean cosine is `2/(3A)`:
0.67 for H, 0.025 for Al, 0.012 for Fe, 0.0036 for W. No single constant covers
that range, and real evaluations are strongly forward-peaked at high energy on
top of it. The parsed Al-27 MF4 MT2 curve (`endf_mf4.rs`):

| E | ⟨μ⟩_CM | ⟨μ⟩_lab |
|---|---|---|
| thermal | 0.0000 | 0.0247 (= 2/(3·27), exactly) |
| 1 MeV | 0.3144 | 0.3387 |
| 14 MeV | 0.6912 | 0.5285 |
| 20 MeV | 0.7865 | 0.5475 |

So the old constant was ~4× too large at thermal and ~5× too small at 14 MeV.

### 3. (n,xn) multiplicity

The neutron block emitted **exactly one** neutron per nonelastic reaction, into
the next group down. JENDL-5 MF6 MT5 ZAP=1 gives ν = 2.41 per reaction for Al-27
at 200 MeV, and MF6 MT16 states ν = 2 exactly for (n,2n).

Neutron-block row sums after the fix, versus before:

| E | Al ratio | Fe ratio |
|---|---|---|
| 1860 MeV | 1.97 | 2.00 |
| 436 MeV | 1.97 | 2.00 |
| 102 MeV | 1.66 | 1.62 |
| 5.6 MeV | 1.000 | 1.000 |

The exact 1.000 below the MT5 threshold is by design: ν is floored at 1 where
the evaluation has no MT5 coverage, so the sub-threshold region keeps the single
scattered neutron it always had. Same-block production raises `sigma_scatter` to
match, so the build-time budget gate does not read a multiplying medium as a
defect — all four gates (budget, μ range, adjoint transpose, reciprocity) pass.

### 4. Forward scattering was isotropic for photons and neutrons

Reported from the viewer: all scattering looked isotropic. It was, in both
species, for reasons that had stopped being true.

- **Photons.** `sample_mu_from_transfer` returned isotropic for every transfer
  out of the photon block, justified in comment by "the multigroup model omits
  photoelectric absorption, so anisotropic Compton in thick geometries creates a
  divergent EM cascade (photon weight never decreases)". The photon block adds
  photoelectric *and* pair to `sigma_total` while adding only Compton to
  `sigma_scatter`, so σ_s/σ_t < 1 and photon weight does fall at every collision.
  The override was discarding the Klein–Nishina moments the library stores.
- **Neutrons.** The elastic *downscatter* transfer was deposited at build time
  with μ = 0 — isotropic moments — so the runtime Legendre sampler had nothing to
  sample regardless of what MF4 said.

Measured as ⟨cos θ⟩ across sampled collisions in recorded tracks:

| beam | before | after |
|---|---|---|
| 5 MeV photon | −0.043 | **+0.428** |
| 20 MeV neutron | −0.033 | **+0.139** |

Both "before" numbers are zero within sampling error, i.e. exactly isotropic.

**Forward mode only.** The adjoint photon path deliberately stays isotropic: the
adjoint operator's angular model is calibrated against the Geant4-adjoint sphere
references, and switching it to Legendre moved the pinned 10 mm electron ratio
from inside its band to 1.255 (the e→γ→e bremsstrahlung importance chain is
sensitive to it). Re-validating the adjoint angular model is its own piece of
work; this change is scoped to what was asked for and what is verified.

`SRTC_PHOTON_ISO_SCATTER=1` restores isotropic in forward mode too, for A/B work.

Pinned at three levels, because the two defects sat at *different* levels and a
test at any one of them alone would have missed the other:

| level | where | what it catches |
|---|---|---|
| sampler unit tests | `src/mc3d/mgxs.rs` — `legendre_sampler_orders_by_p1_moment`, `isotropic_moments_sample_a_flat_distribution` | the rejection sampler itself: ⟨μ⟩ must order by the P₁ moment, and isotropic moments must sample *flat*, not merely zero-mean |
| library + sampler | `tests/forward_3d_angular_distributions.rs` — Compton vs Klein–Nishina integrated in the test, neutron downscatter vs the library's own stored moments, within-group pinned isotropic, all cosines physical | isotropic moments reaching the sampler (the neutron elastic-downscatter defect) and the sampler being bypassed (the photon defect) |
| end-to-end transport | same file — `recorded_forward_tracks_show_anisotropic_deflection` | the sampled cosine failing to reach the particle's direction — which is what is actually visible in the viewer |

Verified to have teeth: with `SRTC_PHOTON_ISO_SCATTER=1` three of the seven fail,
reporting ⟨μ⟩ = −0.0035 ± 0.0034 and ⟨cosθ⟩ = −0.0033 ± 0.0134 as "consistent
with ISOTROPIC". The neutron and within-group gates keep passing under that flag,
confirming they are independent of the photon path.

`forward_3d_angular_distributions` runs in the `physics` tier of
`scripts/ci_run_tests.sh` (~3 s).

## Known limits after this work

These are deliberate, not oversights:

- **Within-group neutron elastic scatter is still isotropic**, and must stay so
  while the library is transport-corrected: `sigma_transport` already removes the
  within-group l=1 forward peak, and sampling that transfer anisotropically as
  well would double-count it. This is why the neutron ⟨cos θ⟩ above is 0.139 and
  not ~0.5 — only the group-crossing part of elastic carries angle. Getting fully
  physical neutron tracks means a non-transport-corrected operator (flight on
  `sigma_total`, full Legendre sampling everywhere), which is a larger change with
  its own validation cost.
- **No explicit `p→e` δ-ray channel.** Not an ENDF gap — δ-rays are atomic, not
  nuclear. The proton CSDA uses *unrestricted* stopping power, which already
  carries the energy given to knock-on electrons; transporting them as explicit
  secondaries too would double-count that energy. Doing it properly needs a
  restricted-stopping table.
- **Discrete inelastic levels (MT51–91) stay lumped** into the derived
  nonelastic, and their MF4/MF6 angular data is unused.
- **MF12–15 photon production is unused**; the (n,γ) capture photon is still a
  single hard-coded 7.0 MeV line. This is now the **largest measured gap**: in a
  thick-target neutron benchmark (100 MeV n → 10 cm Fe, see
  `tests/comparisons/forward3d_phits_neutron/`) the photon flux is **0.148** of
  PHITS, against 0.941 for the thin-shell proton case. The `n→γ` channel this
  work added comes from MF6 MT5 ZAP=0, whose coverage starts near the MT5
  threshold (~20 MeV); below it — where most neutrons in a thick target
  interact — the de-excitation γ lives in MF12/13/14/15.
- **No light-ion secondary transport** (d, t, ³He, α from MF6 MT5), and no
  activation/residual-nuclide path (MF8/MF10).
- **Photon and electron group meshes top out at 100 MeV**, and a source above a
  block's ceiling is silently clamped to the top group by `nearest_group`. A run
  now prints a `WARNING` when the source energy exceeds the ceiling, but the
  clamp itself is unchanged.
