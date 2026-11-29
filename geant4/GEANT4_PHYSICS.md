# What "Geant4" means in this repo's references

Every committed Geant4 reference curve was produced with the configuration below.
A dose comparison is only as meaningful as the physics behind the reference, so
this states it once, in one place, and the reference files point here rather than
each carrying a version string that can drift.

## Toolkit and physics list

| | |
|---|---|
| Geant4 | **11.4.1** (`geant4-config --version`) |
| physics list | **`FTFP_BERT_EMZ`** — FTFP/BERT hadronic, EM **option 4** (`EMZ`) |
| install | `~/geant4/geant4-v11.4.0-install` (the 11.4.0 tree carries the 11.4.1 release) |

`EMZ` is the highest-accuracy EM option: Urban multiple scattering with the most
conservative step limitation, Seltzer–Berger bremsstrahlung, and no range-cut
shortcuts on the low-energy models. It is the right reference for electron
transport, which is what most of these curves test, and it is why the runs are
slow. `FTFP_BERT` covers the hadronic side for the proton curves.

## Data libraries

The numbered data sets that ship with the toolkit determine most of the answer
below a few MeV. As installed:

| variable | data set |
|---|---|
| `G4LEDATA` | **G4EMLOW 8.8** — low-energy EM: ionisation, bremsstrahlung, photoelectric, Compton |
| `G4NEUTRONHPDATA` | **G4NDL 4.7.1** — high-precision neutron cross sections |
| `G4PARTICLEXSDATA` | **G4PARTICLEXS 4.2** — hadronic inelastic/elastic/capture cross sections |
| `G4LEVELGAMMADATA` | **PhotonEvaporation 6.1.2** |
| `G4RADIOACTIVEDATA` | **RadioactiveDecay 6.1.2** |
| `G4ENSDFSTATEDATA` | **G4ENSDFSTATE 3.0** |
| `G4ABLADATA` | **G4ABLA 3.3** |
| `G4INCLDATA` | **G4INCL 1.3** |
| `G4SAIDXSDATA` | **G4SAIDDATA 2.0** |
| `G4PIIDATA` | **G4PII 1.3** |
| `G4REALSURFACEDATA` | **RealSurface 2.2** |
| `G4CHANNELINGDATA` | **G4CHANNELING 2.0** |

Reproduce with `source ~/geant4/geant4-v11.4.0-install/bin/geant4.sh` — the same
script the sweep scripts source.

## What SRTC is being compared against

SRTC reads JENDL-5 (plus NIST stopping powers and XCOM photon data) through its
own pipeline; Geant4 reads the sets above. The two are **independent evaluations**,
not the same data behind two transport codes, which is what makes the comparison
worth running — and also why a few-percent difference is not automatically a bug
in either.

## Geometry conventions

The sphere references (`sphere_dose/`) are a solid shield sphere with a central
silicon detector and an **isotropic boundary source**. The matching SRTC
convention is `--transport-geometry spherical_4pi`; the CLI default
`straight_ahead` is a normal-incidence beam and reads **2.5–3.6× hot for
electrons** at depths comparable to their range. See
`docs/ELECTRON_ADJOINT_CAMPAIGN_STATUS.md`.

The detector radius scales as `shield_mm / 10` (floor 0.1 mm) so the scoring
volume stays a small fraction of the shield at every depth; each reference row
records the `det_mm` it used.

## Reference sets

| directory | shields | source | notes |
|---|---|---|---|
| `sphere_dose/reference/{ae9_electron,ap9_proton}/` | Al | IRENE AE9/AP9 350×350 km | also carries per-depth degraded spectra |
| `sphere_dose/reference/fe_w_curves/` | Fe, W | same | electron rows marked zero are statistical holes — upper bounds only |
| `sphere_dose/reference/pe_cu_curves/` | polyethylene, Cu | same | generated 2026-08-29; depths chosen so the areal ladder matches the others (0.27–4.7 g/cm²) |
| `sphere_dose/reference/shell_ap9/` | Fe, W, Cu, Al, polyethylene | IRENE AP9 | **shell convention** (`GEOMETRY=shell`): R of shield outside the Si ball, the 1D / point-detector question; every other sphere set embeds the ball inside the R sphere (detector behind R − r_det). 4e7 events/depth, 2026-11-28; `ap9_proton_deep.csv` Al 37–300 mm |
| `sphere_dose/reference/shell_ae9/` | Al, Fe, Cu, W, polyethylene | IRENE AE9 | **shell convention**, AE9 electrons, same spectrum / physics list / detector-radius rule as the solid electron rows; serial 1e6-event chunks, events, seeds and standard error per row in each header, 2026-11-28 |
| `sphere_dose/reference/{mono_e5,mono_p30,slab_*}/` | Al | mono lines | shape references; absolute scale follows the one-line spectrum |
| `sphere_dose_adjoint/reference/` | Al | — | Geant4 *adjoint* (exampleRMC01), including single reverse tracks |

A zero in a `geant4_rad_day` column always means "no scoring event in the
detector at this depth", never "the dose is zero". Those rows are dropped by the
comparison tests rather than compared.
