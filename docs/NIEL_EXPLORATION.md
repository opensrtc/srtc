# Computing displacement damage (NIEL) from nuclear cross sections — exploration

*2026-07-17. Prototype: `scripts/niel_prototype.py`. Companion data fix:
`data/niel/{si,gaas}_electron.csv` regenerated (see §5).*

**Question (user):** FASTRAD computes displacement damage in MeV/g for arbitrary
materials from per-atom nuclear cross sections. Can SRTC do the same?

**Answer: yes — the formalism is standard, the prototype already reproduces the
published Coulomb-elastic curves, and the nuclear data needed for the hadronic
part is already inside SRTC's JENDL-5 ENDF store.**

## 1. What FASTRAD actually does

FASTRAD's TNID output is a **fold of the transported spectrum with a NIEL
curve** — either through its Reverse MC module post-processed by a NIEL table,
or through ray-tracing against an equivalent-fluence depth curve. The NIEL
tables themselves come from OMERE (TRAD's companion tool), whose curves follow
the same formalism as the academic SR-NIEL calculator and Akkerman/Summers
literature. SRTC **already has the fold** (`src/damage/mod.rs`,
`DDD [MeV/g] = Σ fluence(E)·NIEL(E)`, wired into the CLI and the viewer's
Adjoint tab as uploadable damage functions). What SRTC lacks is computing
NIEL(E) itself. That is this exploration.

## 2. The formalism (Akkerman et al. 2001 — the recipe every tool uses)

For a primary of energy E on a lattice atom (Z₂, A₂):

```
NIEL(E) = (N_A / A) · Σ_recoils ∫_{T_min}^{T_max}  T · Q(T) · (dσ/dT)_recoil  dT
```

- **T** — recoil kinetic energy; **T_min = 2·T_d** (T_d = displacement
  threshold: 21 eV Si, 10 eV GaAs); **T_max** from two-body kinematics.
- **Q(T)** — Lindhard–Robinson partition function (the fraction of the recoil's
  energy that produces displacements rather than ionization); general
  two-species form so light-ion and heavy-residual recoils partition correctly.
- **(dσ/dT)** — one term per recoil channel:
  1. **Coulomb elastic** (dominant for protons ≲30 MeV, all of electron NIEL):
     screened relativistic Rutherford (Wentzel–Molière screening) with the
     McKinley–Feshbach Mott correction; for electrons the MFM cross section.
  2. **Nuclear elastic** (optical-model deviation from Rutherford at large T).
  3. **Nuclear inelastic** (dominant for protons ≳50 MeV): recoil spectra of
     every residual nucleus from (p,x) reactions.
- **Compounds:** Bragg additivity — mass-fraction-weighted sum of elemental
  NIELs. This is the "per-atom cross sections" structure FASTRAD advertises,
  and it plugs directly into SRTC's compendium (every material already carries
  its elemental weight fractions — including user-defined materials).

## 3. Prototype results (`scripts/niel_prototype.py`)

Implemented: Coulomb-elastic NIEL for protons + electrons, any element or
compound. ~150 lines, no dependencies. Validation:

**Electrons in Si vs Akkerman 2001 Fig. 1** (the anchor FASTRAD-class curves
trace back to):

| E (MeV) | prototype | Akkerman Fig. 1 (read-off) |
|---|---|---|
| 0.3 | 5.7e-6 | ~5e-6 |
| 1.0 | 2.7e-5 | ~2.5e-5 |
| 10.0 | 9.0e-5 | ~1.0e-4 |
| 100–200 | 1.4–1.5e-4 | ~1.8e-4 plateau |

GaAs electron curve lands ~2× below Si at 1 MeV — exactly the Fig. 1 ordering.

**Protons in Si** (Coulomb-only vs the legacy Summers/Jun *total*):

| E (MeV) | prototype Coulomb | published total | ratio |
|---|---|---|---|
| 1 | 5.8e-2 | 3.9e-2 | 1.48 |
| 10 | 6.5e-3 | 6.6e-3 | 0.99 |
| 100 | 7.6e-4 | 1.8e-3 | 0.42 |

The ≥10 MeV behavior is textbook: at 100 MeV the nuclear term carries ~60% of
the total (Akkerman Fig. 4), which is exactly the missing piece. The ≤2 MeV
excess (~1.5×) matches the **documented spread between the modern
screened-relativistic treatment (SR-NIEL) and the legacy Summers 1993 curve**
in that regime (screening model + free-atom assumptions); resolving it means
adopting ZBL universal screening below ~50–200 keV/nucleon, as SR-NIEL does.

## 4. The nuclear part: the data is already on disk

Audit of SRTC's JENDL-5 ENDF store (`data/reference/endf/jendl-5`):

- **p + Si-28, MF6 MT2**: energy–angle distributions for the *outgoing proton
  AND the Si-28 recoil* — the nuclear-elastic recoil term, interference
  included.
- **p + Si-28, MF6 MT5**: **54 products** with spectra — light ejectiles
  (p, d, t, ³He, α) *and every heavy residual* (P, Si, Al, Mg, Na, Ne, F, O
  isotopes). This is precisely the "recoil spectra for different reaction
  channels [that] might be used directly in Eq. (1)" (Akkerman §6.2, who used
  ENDF/B-VI the same way).
- **n + Si-28**: MF4 MT2 elastic angular distributions (→ recoil energies via
  kinematics) + MF6 for the continuum/level reactions — the neutron NIEL
  ingredients (equivalently the ASTM E722-style damage function).

SRTC's `srtc-data` crate already parses MF6 (it extracts p/n products for the
transport pipeline); extending the parse to heavy-residual ZAPs is incremental,
not new machinery.

## 5. Finding: the shipped electron NIEL curves were badly mis-anchored

The MFM prototype exposed that `data/niel/*_electron.csv` (the "coarse
reference" curves) were **~6–25× hot above 0.5 MeV** (e.g. shipped Si @1 MeV
1.8e-4 vs Akkerman Fig. 1 ≈ 2.5e-5; GaAs 2.5e-4 vs ≈1e-5). The threshold
anchor (0.26 MeV → 3e-6) was right; everything above was inflated — any DDD
computed with the built-in electron curves overstated electron damage by
roughly an order of magnitude. **Fixed in this change** for Si and GaAs
(regenerated from the validated MFM calculator, provenance in the headers);
`ge_electron.csv` / `gan_electron.csv` carry a SUSPECT flag pending threshold
confirmation. Proton curves were checked and left untouched (anchors
consistent with the literature within the documented low-E spread).

## 6. Implementation status (updated 2026-07-17, second PR)

**Landed:**
- `src/damage/niel_calc.rs` — the Rust Coulomb calculator (screened
  relativistic Rutherford + MFM, Lindhard–Robinson two-species partition,
  **T_d integration floor** — the SR-NIEL/Summers convention; Akkerman's
  textual 2·T_d variant shifts threshold-region electron NIEL ~1.5–2× and is
  noted in the module docs). Works for any compendium material including
  runtime user-defined materials (Bragg additivity over `ElementFraction`s).
  Unit tests pin the Akkerman anchors.
- `srtc data build-niel --materials <names> --out <dir>` — emits
  `<slug>_{proton,electron}.csv` with provenance headers.
- DDD path (`--material` on the ddd CLI / `ddd_material` scoring config) now
  accepts **any compendium material**: curated 6-material tables first,
  computed curves otherwise (with a printed Coulomb-only caveat), per-channel
  `--niel-csv` overrides still win.
- Viewer: `GET /api/niel/<slug>` (cached `build-niel` subprocess) + a
  **"Compute from detector material"** button in the Adjoint tab's NIEL
  modifiers box — damage functions no longer require an upload.
- `data/niel/{si,gaas}_electron.csv` regenerated **from the Rust module**
  (single source of truth).

**Nuclear term LANDED (third PR):** `srtc-data/src/niel_nuclear.rs` computes
the hadronic-inelastic NIEL from JENDL-5 MF6 recoil spectra (Akkerman §6.2):
σ_MT5 × Σ over charged products of y·⟨T·Q(T)⟩, with LAW=1 (heavy residuals)
and LAW=7 (light ejectiles) spectra angle-integrated, and the two-species
partition per recoil species. The outgoing-proton/neutron continua are
EXCLUDED (transported explicitly — counting them at the reaction point would
double-count against their own fluence fold); deuterons and heavier deposit
locally and are included. Validation: Si inelastic peaks ~2.2e-3 near 30 MeV
and declines to 1.38e-3/1.07e-3 at 100/200 MeV — the Akkerman Fig. 4 shape,
plateau within the JENDL-vs-HETC model spread; per-product mean recoil
energies match their Table 2 ENDF-based column. `srtc data build-niel` now
emits Coulomb+nuclear proton totals when the raw ENDF store is present
(header records per-element coverage); the DDD path prefers those artifacts
in `data/niel/` over the runtime Coulomb-only computation. The "1.19–1.52× the legacy Summers/Jun anchors" this
section used to report was against the curated `si_proton.csv`, not against
Summers: ECSS-E-HB-10-12A Table 9 gives Summers' and Akkerman's Si values, and
the computed total is 0.81–1.14 of Summers and 0.83–1.19 of Akkerman over
1–200 MeV, while the curated curve read 0.61–0.84 of Summers. Since 2026-12
every shipped curve is computed (`docs/DISPLACEMENT_DAMAGE.md`), Si proton
included, and is pinned to the ECSS tables.

**Remaining:** ZBL screening below ~200 keV/u; Ge/GaN threshold
confirmation; SR-NIEL export comparison; neutron damage functions (ASTM
E722-style or computed from the n-sublibrary MF4/MF6).

## 6b. Original proposed implementation path

1. **`src/damage/niel_calc.rs` — analytic Coulomb NIEL in Rust** (port of the
   prototype): protons/ions (screened relativistic Rutherford; ZBL screening
   below ~200 keV/u) + electrons (MFM), Lindhard–Robinson partition, per
   compendium element, Bragg-additivity combine using the existing
   `ElementFraction` data. This alone gives *quantitative electron NIEL* and
   *proton NIEL to ~30 MeV* for **any compendium or user-defined material** —
   already more than the 6-material hardcoded list.
2. **Nuclear term from JENDL MF6** (build-time, alongside the multigroup
   pipeline): extend the MF6 parse to heavy-residual ZAPs; per (E, channel)
   compute ⟨T·Q(T)⟩ over the recoil spectrum with the two-species partition;
   sum σ-weighted. Nuclear elastic from MF6 MT2 recoils (protons) / MF4 MT2
   (neutrons). Output: `niel_<material>.h5` or CSVs in `data/niel/`, one curve
   per species (p, n, e).
3. **Wire-up** (all folds already exist):
   - `srtc data build-niel --materials ...` CLI;
   - replace the 6-material builtin enum with compendium-wide computed curves
     (keep `--niel-csv` override precedence);
   - viewer: auto-fill the Adjoint tab's damage functions from the detector
     material instead of upload-only, and add a NIEL column to raytrace
     reports (the transported spectra per depth are already computed).
4. **Validation gates**: pin Si/GaAs against Akkerman Fig. 1/Fig. 4 read-offs
   (±40%), proton total @10 MeV vs the existing 6.6e-3 pin, and — when
   available — an SR-NIEL export comparison (their web calculator provides
   tables for exactly this purpose).

## 7. Open questions / caveats

- **Legacy-vs-modern low-E proton spread (~1.5×)**: pick a convention (SR-NIEL
  screened-relativistic vs Summers legacy) and document it; equivalence-factor
  users care (JPL solar-cell methods are calibrated to specific curves).
- **T_min = 2·T_d vs T_d**: Akkerman's text says 2·T_d; their electron figure
  is more consistent with T_d. The prototype exposes it as a parameter; the
  choice moves threshold-region electron NIEL by ~1.5–4×.
- **Displacement thresholds** per material (Ge, GaN, SiC…) need literature
  values before regenerating their curves.
- **NIEL scaling caveat** (physics, not implementation): measured electron
  damage in Si is known to deviate from strict NIEL proportionality; NIEL is
  the standard *metric*, not a perfect damage predictor.
- Neutron curves could alternatively ship as ASTM E722 / IAEA-standard damage
  functions with provenance — cheaper than computing, and they are the
  certification-facing convention for 1-MeV-equivalent fluence.

## Sources

- Akkerman, Barak, Chadwick et al., *Updated NIEL calculations for estimating
  the damage induced by particles and γ-rays in Si and GaAs*, Radiat. Phys.
  Chem. 62 (2001) 301 — formalism (Eqs. 1–9), ENDF-based inelastic method,
  Fig. 1/4 validation anchors.
- [SR-NIEL project](https://www.sr-niel.org/) — screened-relativistic NIEL
  calculators; [Coulomb formalism write-up](https://www.sr-niel.org/index.php/sr-niel-long-write-up/niel-from-screened-coulomb-scattering-of-protons-and-ions).
- [FASTRAD modules](https://www.fastrad.net/modules/) + [FAQ](https://www.fastrad.net/faq/) —
  TNID via Reverse MC + NIEL-table post-processing / equivalent-fluence depth
  curves ([OMERE](https://www.trad.fr/en/space/omere-software/) supplies the
  curves).
- Summers et al., IEEE TNS 40 (1993) 1372 — the legacy NIEL curves.
