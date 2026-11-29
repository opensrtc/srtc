# Plan: the SRTC white paper

Written 2026-11-23, before the public push. This is the plan, not the paper.

## Decisions taken (2026-11-23)

| Question | Decision |
|---|---|
| Scope | **The full paper**, straight away — no separate launch note. It will not be ready for Wednesday, so the announcement links `docs/VALIDATION.md` and the paper follows. |
| Audience | **The radiation engineer evaluating it** — someone with OLTARIS, Geant4 or NOVICE already on their desk. Numbers early, conventions stated precisely, transport knowledge assumed. |
| Voice | **Fully impersonal.** No first person. See the note under House style: this changes the grammar, not the candour. |
| Production | Markdown in `docs/whitepaper/`, rendered with **Typst** to PDF, plus an HTML version on the site. |

## The finding that should shape the schedule

**Roughly two-thirds of this paper is already written, in prose good enough to
publish.** It is scattered across `site/physics.html`, `docs/VALIDATION.md`,
`docs/physics-references.md`, `THIRD_PARTY.md` and a dozen feature documents, and
the best of it reads like this:

> Reconciling normalisation across codes is where a comparison like this goes
> wrong quietly, and this solver has already lost two bugs to exactly that.

That sentence is why the paper will sound like a person wrote it: it has a
specific claim, a consequence, and an admission. The job is **selection,
sequencing and editing**, not composition. Budget accordingly — the hard part is
deciding what to leave out and writing the ~30% of connective material that does
not exist yet (the motivation, the method narrative for the multigroup
construction, and the licensing section's user-facing framing).

---

## 1. What the paper is for

One sentence, to be settled before drafting, because everything else follows:

> **A radiation engineer who has OLTARIS, Geant4 or NOVICE on their desk should
> be able to read this and decide whether SRTC is worth an afternoon — and know
> exactly which of its answers they can quote.**

That audience implies a specific set of choices:

- Lead with what it computes and what it gets wrong. Not with architecture.
- Every number carries its geometry, its detector convention, and its reference
  code. A dose ratio without those is not a result, and saying so is part of the
  argument.
- Assume they know transport. Do not explain what a cross section is. Do explain
  SRTC's *particular* multigroup construction, because that is not standard.
- The limitations section is a selling point, not a disclaimer. Codes that
  publish their gaps are the ones you can calibrate against.

## 2. House style — how to keep it sounding human

The existing prose already does this; these are the rules it follows, written
down so the new material matches.

**Do:**

- Open a section with a claim or a problem. "Space shielding problems do not have
  one right numerical method" is a start; "This section describes the transport
  solvers" is not.
- Give numbers with units, and say where each came from. `0.86–0.97 of
  Shield2Dose over 0.5–10 mm aluminium` beats "good agreement".
- Name what went wrong. The repository's own documents are credible because they
  say things like *"the recorded certification certified a silicon ball"*. Keep
  that register.
- State judgment calls as judgments, impersonally. "A point detector was chosen
  to match Shield2Dose's convention; the choice is worth 2.5× in the answer" does
  the same work as "we chose" without the first person.
- Let paragraph length vary. A one-sentence paragraph is allowed and lands hard.
- Prefer prose to bullets. Reserve lists for things that genuinely enumerate:
  material sets, file formats, the four evaluated libraries.
- Let figures earn their place. Each one should answer a question the text raises.

**Don't:**

- "comprehensive", "robust", "cutting-edge", "state-of-the-art", "leverage",
  "delve into", "it is worth noting that", "in order to", "a wide range of".
- Triads of adjectives. Sentences that restate the heading. Paragraphs that open
  by announcing what the paragraph will do.
- A bulleted list of three-word fragments where two sentences would read better.
  This is the single clearest tell.
- Hedging a number you have measured. If it is 0.69, say 0.69; do not say
  "approximately 0.7, though results may vary".
- Burying the known gaps in an appendix.
- Claiming validation the suite does not assert. Every quantitative claim in the
  paper should be traceable to a test name or a committed reference curve.

**A test for any paragraph:** could a competitor's marketing department have
written it unchanged? If yes, it says nothing. Cut it or make it specific.

### Impersonal voice without losing the candour

The voice decision removes the first person, not the admissions — and the
admissions are what make the existing writing credible. Those two are
independent, and the repository already proves it:

> The recorded certification used `--sv-radius-mm 3`, so every shield ≤ 3 mm had
> its material entirely displaced by silicon. "Self-certifies to 1–2%" certified a
> silicon ball.

Not a first person pronoun in it, and it is the most candid sentence in the
repository. What impersonal voice forbids is "we decided", "I found", "our
approach". What it does **not** forbid, and what must survive into the paper:

- naming a defect and its consequence, in the active voice, with the subject
  being the thing rather than a person ("the guard matched its own legend";
  "aluminium diverges from 1 mm onward");
- quantifying how wrong something is instead of calling it approximate;
- saying which of two references to trust and why;
- stating a limitation in the body with a number attached.

The failure mode to watch for is passive-voice evasion — "it was determined
that", "an inconsistency was observed". That is how impersonal writing turns into
the institutional mush this style section exists to prevent. Impersonal does not
mean passive: prefer a concrete subject ("the multigroup σ_transport is ~16× too
strong for multiple scattering") over an agentless construction.

---

## 3. Section outline, with source material

Target for the main paper: **18–24 pages** including figures. Lengths below are
rough page counts.

### Front matter (1.5 pp)
Title, author, version and date, a ~200-word abstract, and a one-page summary
that a manager can read alone: what it is, the three solvers, the headline
agreement figures, the headline gaps, the licence.

*New writing. The abstract is the hardest paragraph in the document — write it last.*

### 1. Why another transport code (1.5 pp)
The landscape — HZETRN/OLTARIS, NOVICE, Geant4, PHITS, FASTRAD/OMERE — and the
specific gap: an open code that does **adjoint** transport on real CAD geometry,
with a workflow GUI, whose validation status is published and enforced. Say
honestly what the established codes do better.

*Sources: `docs/physics-references.md` §"HZETRN lineage (design context)". Mostly new writing.*

### 2. Capability and tools (5–6 pp) — **explicit requirement**

| § | Content | Source |
|---|---|---|
| 2.1 | The three solvers and when to use each | `site/physics.html` §"Three transport solvers" — publishable as-is |
| 2.2 | Forward vs adjoint, and why the transpose matters | `site/physics.html` §"Forward and adjoint" — strong |
| 2.3 | Surface coupling: both directions in one run | `site/physics.html` §"Surface coupling" — strong, includes the closed-form argument |
| 2.4 | Geometry: MCNP-subset CSG, macrobodies, STEP CAD import, assemblies and instancing | `docs/mcnp-geometry.md`, `docs/STEP_IMPORT_PLAN.md` |
| 2.5 | Environments: AE9/AP9 (IRENE), GCR via BON2020 and CREME96, plasma spectra, user CSV | `docs/PLASMA_SPECTRA.md`, `src/io/hi_env.rs` header, `CLAUDE.md` §heavy-ion |
| 2.6 | What it scores: dose and per-species dose, transmitted spectra, F4/F6 cell tallies, Cartesian mesh tally → VTK, silicon LET spectra, displacement-damage dose, internal charging current | `docs/DISPLACEMENT_DAMAGE.md`, `docs/INTERNAL_CHARGING.md`, `docs/mc3d-3d-transport.md` |
| 2.7 | The deterministic sectoring raytrace — when a ray-trace beats a Monte Carlo | `docs/raytrace.md`, `docs/RAYTRACE_DETERMINISTIC.md` |
| 2.8 | Response kernels: the operator as HDF5, so a trajectory is folded not transported | `docs/RESPONSE_KERNEL.md`, `docs/SPAR_INTERFACE.md` |
| 2.9 | The workflow GUI, projects and mission profiles | `docs/VIEWER_GUIDE.md`, `docs/MISSION_PROFILES.md` |
| 2.10 | Inputs, outputs and reproducibility: decks and TOML, HDF5 artifacts, the provenance stamp, determinism and its one caveat | `docs/input-and-output.md`, `src/provenance.rs`, `tests/reproducibility.rs` |

2.10 must state the open job-count reproducibility defect. A paper that claims
reproducibility while `tests/reproducibility.rs` carries an `#[ignore]`d target
for it would not survive a reader who looks.

### 3. Physics (6–7 pp) — **explicit requirement**

| § | Content | Source |
|---|---|---|
| 3.1 | Units, coordinates, and the transport-geometry conventions. `straight_ahead` vs `spherical_4pi` is worth **2.53× at 3 mm and 3.64× at 5 mm for electrons** — a convention, not a bug, and one a reader must know before comparing anything | `docs/physics-references.md` §§1,"Electron geometry corrections"; `docs/ELECTRON_ADJOINT_CAMPAIGN_STATUS.md`:502 |
| 3.2 | 1D continuous-energy transport: CSDA with energy-loss straggling, discrete reaction sampling, the secondary stack, particle cuts | `docs/physics-references.md` §§"Continuous energy loss","Discrete nuclear reactions" |
| 3.3 | **The multigroup construction** — group meshes per species block, collapse from the evaluation's own grid, the transport correction, P₀/Legendre moments, and the coupled electron/photon/hadron/neutron blocks. *This is the least-documented and most distinctive part of the code* | `docs/energy-groups.md`, `docs/adjoint-multigroup.md`, `srtc-data/src/multigroup/` — **needs the most new writing** |
| 3.4 | The adjoint operator as the exact transpose, and reciprocity as a numerically testable property rather than an assertion | `docs/adjoint-multigroup.md`, `site/physics.html` |
| 3.5 | Charged-particle slowing in 3D: operator splitting, continuous slowing-down against `sigma_transport`, the electron S-ratio climb toll | `docs/mc3d-3d-transport.md`, `src/mc3d/track.rs` headers |
| 3.6 | Photons: partial cross sections, Compton kinematics, pair production, and Seltzer–Berger bremsstrahlung spectra taken from ENDF MF26/MT527 rather than an analytic *f(y)* | `docs/physics-references.md` §"Photon interactions"; the Phase-3e notes in `docs/REFERENCE_CURVES.md` row 2 |
| 3.7 | Neutrons: secondary production, elastic-recoil kerma response, and MF2 resolved-resonance reconstruction — without it aluminium read 1.4e-4 barn from 1–90 keV | `scripts/ci_run_tests.sh` (the `resonance_reconstruction` comment), `srtc-data/src/endf_mf2.rs` |
| 3.8 | Heavy ions: stopping plus Tripathi/Kox attenuation, **no fragment production**, the 10 MeV/nucleon cut and why it exists | `docs/physics-references.md` §"Analytic heavy-ion fallback"; `CLAUDE.md` §heavy-ion |
| 3.9 | Detector response and the detector convention — thin-detector dE/dx under CPE, and the 2.45× vs 1.46× asymmetry that makes the same problem read 1.01 or 1.70 | `docs/VALIDATION.md` — publishable as-is |
| 3.10 | Data provenance: JENDL-5 by default (ENDF/B-VIII.1, JEFF-4.0, TENDL-2025 selectable), NIST PSTAR/ESTAR/XCOM, PNNL-15870 compositions, CIAAW/AME isotopes; and the build-time synthesis into HDF5 | `THIRD_PARTY.md` §2, `site/physics.html` §"Nuclear and atomic data" |

### 4. Verification and validation (3–4 pp)

The differentiator, and the section that earns the rest of the paper. Structure
it as the *argument*, not as a table dump:

1. **Closed forms first.** A Lambertian sphere must give `I/(πR²)`; a vacuum
   environment must collect `A·J/4`; volume and point detectors must converge as
   the volume shrinks (40% → 0.01%). These catch errors that scale everything
   equally — which no code-to-code ratio can.
2. **Then self-consistency.** Forward–adjoint reciprocity, exact Bragg additivity
   for mixtures, `--jobs` invariance.
3. **Then external codes.** The measured table from `docs/VALIDATION.md`, each row
   naming its test.
4. **Then the method.** Bands set from a measured run; known-bad physics pinned at
   today's value so it cannot worsen, paired with an `#[ignore]`d target that turns
   green when fixed; `SRTC_REQUIRE_DATA=1` so a skipped test fails rather than
   passing silently.
5. **And the caveat on the references themselves.** The Geant4 adjoint has no
   valid certification in aluminium at any depth; Fe/Cu/W do. Publishing that is
   the point.

*Sources: `docs/VALIDATION.md`, `docs/REFERENCE_CURVES.md`, `site/physics.html`. Largely assembly.*

### 5. Known limitations (1.5 pp)
Lift `docs/VALIDATION.md` §"Known limitations" nearly verbatim — it is already
written in the right register, with numbers. Add the framing that most entries
limit a *flux or spectrum*, not *dose*, and that a species can be badly wrong and
still carry a negligible share of the answer.

Keep this in the body. In an appendix it reads as concealment.

### 6. Performance and practical limits (1–1.5 pp)
Figure of merit, measured baselines and what actually dominates: 1D electron
histories cost ~26× proton histories; memory per workload; what the adjoint buys
as a function of shield thickness and detector size. Say where it does *not*
scale.

*Source: `docs/EFFICIENCY_CAMPAIGN.md` §"Measured baselines". Needs re-measuring if the numbers are to be quoted as current.*

### 7. Licensing, rights and obligations (2–2.5 pp) — **explicit requirement**

The user-facing inversion of `THIRD_PARTY.md`: not "what is in here", but **"what
may I do, and what do I owe"**.

| § | Content |
|---|---|
| 7.1 | The code is MIT. What that grants plainly: commercial use, modification, redistribution, no copyleft on your own work, no warranty. |
| 7.2 | What is **not** MIT, and what each requires. `geant4/sphere_dose_adjoint/` is Geant4-licensed (keep the headers; acknowledge Geant4 in publications). `crates/srtc-cad` statically links OpenCASCADE, LGPL-2.1-with-exception — which matters if you **distribute binaries** with STEP import, and not at all if you build it yourself. |
| 7.3 | Nuclear and atomic data is **not redistributed**. SRTC ships a builder; you fetch JENDL-5 (or another evaluation) from the evaluator and cite it. A dose number from SRTC is a number from that evaluation as processed by `srtc-data`. |
| 7.4 | Redistributing a **built** library is a separate question from redistributing the builder, and must be answered against the evaluation's own terms before anyone ships one. State the position reached; do not imply one. |
| 7.5 | The reference curves committed here are our own runs of Geant4, PHITS, OLTARIS and Shield2Dose. No third-party source or binary is included. Each reference directory names the code, version and physics list. |
| 7.6 | How to cite: SRTC (`CITATION.cff`), the evaluation, and any reference code the comparison leans on. |
| 7.7 | No-warranty in substance, not just in licence boilerplate: treat SRTC as one input alongside an established code for any flight-hardware decision. |
| 7.8 | **Export control — open question, see §Decisions.** A transport code for spacecraft shielding may raise ITAR/EAR questions depending on jurisdiction and content. This needs a real answer from someone qualified before the paper makes any statement, including a reassuring one. |

*Sources: `LICENSE`, `THIRD_PARTY.md`, `CITATION.cff`. 7.1–7.6 are assembly; 7.7–7.8 need decisions.*

### 8. Roadmap, and how to contribute (0.5–1 pp)
What is being worked on, what is deliberately deferred (the adjoint electron gap,
with a pointer to `docs/DEFERRED_ADJOINT_ELECTRON.md`), and the contribution rule:
a physics change needs a reference-curve band.

### Appendices
- A: Reference-curve inventory — provenance and band per curve (`docs/REFERENCE_CURVES.md`).
- B: Default group structures (`docs/energy-groups.md`).
- C: Deck card reference — point at `docs/input-and-output.md` rather than duplicating.
- D: Glossary. Worth it: CSDA, adjoint, areal depth, NIEL, DDD, LET, kerma, TID, CPE.

---

## 4. Figures

Most already exist and are generated from committed data, which is the right
property for a paper: they can be regenerated rather than trusted.

| Figure | Status |
|---|---|
| Dose vs depth, AP9 and AE9, four codes on one axis | exists (site plots) |
| Transmitted spectra at 1 and 10 g/cm², four species vs Geant4 | exists |
| Five shield materials, both solvers, as ratio-to-Geant4 panels | exists — the clearest single statement of where SRTC stands |
| Volume → point detector convergence | exists |
| Heavy-ion transmitted flux vs OLTARIS | exists |
| **Solver selection decision tree** | **new** — which solver for which problem; probably the most useful figure for the target reader |
| **Surface-coupling schematic** | **new** — two legs, one surface |
| **Group structure / coupled block diagram** | **new** — supports §3.3, which is the weakest-documented physics |
| **Pipeline diagram**: evaluated data → `srtc-data` → HDF5 → three solvers | **new** |

Regeneration commands belong in a figure-provenance appendix or beside each
caption, as `site/physics.html` already does.

---

## 5. Production

- **Draft in Markdown in the repo** (`docs/whitepaper/`), so it is diffable and
  reviewable like everything else, and so the numbers in it can be checked
  against the tests.
- **Render to PDF with Typst or Pandoc+LaTeX.** Typst is the lighter choice and
  handles tables and figures well; either can live in a `make paper` target.
- **Publish both**: the PDF for citation and circulation, and an HTML version on
  the site. The site's physics page becomes a summary that links the paper, so
  there is one authoritative source per claim rather than two that drift.
- **Keep it honest over time.** Every quantitative claim should name the test or
  curve behind it, so that when a band moves the paper's staleness is
  discoverable. Consider a release checklist item: re-read §4 and §5 against
  `docs/VALIDATION.md` before tagging.

## 6. Schedule

The full paper was chosen over a launch note, which means it is not a Wednesday
deliverable and should not be forced into one. For the announcement,
`docs/VALIDATION.md` is the thing to link: it already carries the measured table,
the detector-convention rule and the limitations, and it is the paper's §4, §5
and part of §3 in summary form.

Suggested drafting order, steepest value first — each block is independently
useful, so the paper is readable at every stage rather than only at the end:

1. ~~**§7 licensing** and **§5 limitations**~~ — *drafted 2026-11-23.* Not the
   pure assembly it looked like: holding every claim to "name the test that
   enforces it" caught two statements in `docs/VALIDATION.md` that no live test
   supports, both now corrected there. That rule is worth keeping for the rest.
2. **§2 capability** and **§4 verification**. Mostly assembly from
   `site/physics.html` and `docs/VALIDATION.md`.
3. **§1 motivation** and the abstract's first attempt.
4. **§3 physics**, leaving §3.3 (the multigroup construction) for last and
   longest — it needs reading `srtc-data/src/multigroup/` rather than an existing
   document.
5. **§6 performance**, after re-measuring, since quoting 2026-07 baselines as
   current would be a claim the repository cannot support.
6. The four new figures, then the abstract properly, then a full pass for the
   style rules in §2.

## 7. Still open

1. **Export control** — does SRTC need a position stated in §7.8, and who is
   qualified to sign off on it? The paper should say nothing on this, reassuring
   or otherwise, until someone with standing has answered. Everything else in §7
   can be drafted around it.
2. ~~**Attribution**~~ — *settled 2026-11-25*: author Jeffrey Clemens, matching
   `LICENSE`'s copyright holder.
3. **§6 performance numbers** — re-measure, or cut the section? The committed
   baselines are from 2026-07 on a 96-core machine, and quoting them as current
   would be unsupported.
4. ~~**3D multigroup forward proton stopping**~~ — *retired 2026-11-25*: the
   gated 3D forward slab at 81% of the proton range and the deep AP9 sphere probe
   contradict the "100% escape" claim (`docs/VALIDATION.md`). Original text: measure and pin it, or retire the
   claim. It is recorded as an open gap in two places and covered by no test; the
   limitations section cannot publish it either way until it is settled. See
   `docs/VALIDATION.md`.
