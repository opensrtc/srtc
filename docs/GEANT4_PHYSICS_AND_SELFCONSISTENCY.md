# Geant4 reference: physics lists + adjoint self-consistency

Answers "what physics is each Geant4 app using, and are they consistent?" — important
because two different Geant4 apps serve as references.

## The two apps use different physics lists

| | **Forward** `geant4/sphere_dose` (Phase-0 range) | **Adjoint** `geant4/sphere_dose_adjoint` / RMC01 (dose harness) |
|---|---|---|
| physics list | `FTFP_BERT_EMZ` (reference) | `G4AdjointPhysicsList` (custom) |
| EM accuracy | **option4** (highest) | standard `G4eIonisation` |
| e⁻ MSC | **Goudsmit–Saunderson** | `G4UrbanMscModel` |
| proton MSC | **WentzelVI** | `G4hMultipleScattering` (Urban) |
| nuclear/hadronic | **full FTFP_BERT** | **none** (EM-only; adjoint proton *ionisation* only) |

So the forward app is the fuller "gold standard"; the adjoint app is a faster,
EM-only/Urban approximation. **Anchor absolute truth to the forward app.**

Phase-0 (`docs/PROTON_RANGE_PHASE0.md`) was already clean: it compared SRTC *forward* MG
vs Geant4 *forward* (FTFP_BERT_EMZ) — same regime, gold-standard MSC. The proton
angular-diffusion finding is robust to the MSC choice (both WentzelVI and Urban give
straight protons; SRTC diffuses).

## Adjoint self-consistency — the adjoint *method* is validated (~1%)

Within RMC01, forward and adjoint modes use the **same** `G4AdjointPhysicsList`, so a
forward-vs-adjoint comparison isolates the reverse-MC **method** (not physics). Harness:
`geant4/sphere_dose_adjoint/scripts/compare_g4_forward_vs_adjoint.py` — same binary,
forward `/run/beamOn` (GPS cosine surface source) vs adjoint `/adjoint/start_run`
(matched power-law), converting forward "edep/event" to per-fluence via `π·R_s²`.

Result (proton, E⁻¹ spectrum 0.05–60 MeV, solid Al sphere, central Si SV):

| shield mm | forward×πR_s² | adjoint | **adj/fwd** |
|---|---|---|---|
| 1 | 1.563e-1 | 1.552e-1 | **0.993** |
| 2 | 6.583e-1 | 6.563e-1 | **0.997** |
| 4 | 7.549e-1 | 7.443e-1 | **0.986** |

**adj/fwd = 1.00 ± ~1% at every depth, with no drift.** The `π·R_s²` factor is exact
(validates the fluence normalization). This certifies the Geant4 adjoint reverse tracking
faithfully reproduces the Geant4 forward — the reverse-MC method is correct, and it does
**not** lose accuracy with depth (the opposite of SRTC's adjoint).

## Consequences for the validation logic

1. **The Geant4 adjoint is a trustworthy reference** for the SRTC dose harness — a
   SRTC-vs-Geant4-adjoint discrepancy is SRTC's error, not a Geant4-adjoint artifact.
2. **Two residual, second-order caveats** (adjoint app vs forward gold standard), to
   note when quoting absolute dose:
   - EM-only: no nuclear secondaries (small for TID at these energies), and
   - Urban vs WentzelVI/GS MSC (both physical; minor).
   For absolute proton dose to a real part, cross-check against the *forward* app.
3. **Physics scope in SRTC↔Geant4 comparisons:** SRTC's multigroup includes nuclear;
   the Geant4 adjoint does not. For the cleanest method comparison, compare SRTC to the
   Geant4 *forward* full-physics, or note the EM-only scope for adjoint-to-adjoint.

Reproduce: `source geant4.sh; export SRTC_G4_BIN=…; python3
geant4/sphere_dose_adjoint/scripts/compare_g4_forward_vs_adjoint.py --particle proton
--shields-mm 1,2,4`.
