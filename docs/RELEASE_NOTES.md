# Release notes

One section per released version, newest first. The website publisher (kept
outside this repository) renders the section matching the version being published
into its downloads page.

Two rules, because the publish script rewrites every `vX.Y.Z` string it finds on
the site pages:

- **Never name an older version inside a section.** It would be silently
  rewritten to the version being published, turning "upgrades from v0.1.3" into a
  sentence that says the release upgrades from itself.
- Write for someone deciding whether to download, not for the commit log. What
  they can now do, and what is known not to work.

## v0.1.8-beta

**3D adjoint electrons and photons corrected.** The adjoint was not the exact reverse
of the forward calculation for bremsstrahlung, energy straggling and photon
scattering. Adjoint ÷ forward for single-energy electrons now reads 0.97–1.01 in
aluminium, iron, copper and tungsten (0.90 for 2 MeV behind 0.5 mm of tungsten), and
0.99–1.00 for 300 keV and 1 MeV photons behind aluminium, iron and tungsten. Under a
trapped-electron spectrum the adjoint behind 0.5 mm of tungsten reads 1.11 of Geant4,
down from 1.8.

**Photo-electrons in heavy shields.** A photo-electron now leaves with the photon's
energy less the binding energy of the shell that absorbed it, read from JENDL-5.
Dose from 300 keV photons through a 0.2 mm tungsten wall reads 1.02 of Geant4 (was
1.38), and the trapped-electron dose behind 1 mm of tungsten 1.28 (was 1.62). This
changes the physics library: the installers download the new one.

**Forward 3D electrons below 100 keV.** A 98 keV electron's track in silicon read
0.85–0.95 of its range depending on the step size and now reads 0.97 at any step.
Dose at the end of range of 1 and 2 MeV electrons in aluminium reads 0.94 of Geant4.

**IGES import and CAD repair.** `srtc-cad import` and the viewer read IGES files as
well as STEP, with assemblies. Mesh repair closes more parts: on two real models the
parts left open fell from 17 to 5 and from 23 to 6. The Python package gains
`srtc.Assembly` for setting materials and placing detectors per part.

**Viewer: large assemblies.** Parts can be filtered, multi-selected, bulk-edited and
inspected, and left out at import. A material edit on a 1,127-part assembly takes
0.1 s instead of 258 s. Parts without a material are drawn instead of hidden.

**Viewer: results.** Flux results are shown as mission totals beside the average
rate, each labelled with its span. A spectrum file's units are detected on import and
can be overridden. The run history reopens any run's results and lists the sources it
used, and each run exports as one self-contained HTML report. Rays and adjoint tracks
follow the selected detector. A raytrace runs once per detector for all sources.

**Uninstall.** `scripts/uninstall.sh` removes everything the source installers put
on a machine, after listing it. It leaves system packages and, unless asked, Rust.

### Validation in this release

The repository records every reference comparison in a validation ledger: 75 suites
against Geant4, PHITS, OLTARIS, Shield2Dose, NIST and closed forms, re-run for this
release. `docs/VALIDATION.md` holds the measured ratios.

### Known limitations

The main ones for this release. The full list, with numbers, is at the end of the
Physics page and in the repository README.

- **Electron dose behind tungsten reads high in the 3D engines**: 1.18× Geant4 at
  0.5 mm and 1.28× at 1 mm in the adjoint. Photons below about 200 keV carry the
  excess (1.7× at 150 keV through a 0.2 mm wall). No fluorescence or Auger emission
  is transported.
- **Plasma and trapped electrons behind thin flat or spherical shields read high**:
  1.1× Geant4 at 1 µm of aluminium rising to 2.4× at 100 µm and 4.4× at 200 µm for the
  plasma spectrum.
- **Raytrace electrons behind thin tungsten** read 0.48–0.53 of Geant4 at 1–2 mm, and
  1.85–2.00 behind 20–50 mm of polyethylene.
- **The flat-detector option** exists in `srtc raytrace` only, not in the 3D adjoint
  or the viewer.
- **Production adjoint runs** (`srtc mc3d`, the viewer) under-read the
  bremsstrahlung-carried electron dose behind thick shields. Use the 3D forward
  engine there.
- **The downloaded physics library has no neutron transport.** Neutrons made by
  protons are produced but not transported, and neutron sources are refused. Build
  with `--neutrons` for those.
- **Light fragments from galactic cosmic rays** read 0.4–0.7 of OLTARIS at 20 g/cm².
- **No ions heavier than helium in the 3D engines**; use the 1D engine for those.

## v0.1.7-beta

**One-command install from source.** `scripts/install_linux.sh` and
`scripts/install_mac.sh` clone SRTC, install what it needs, build it and download a
prebuilt JENDL-5 physics library for protons, electrons, photons and light ions. No
nuclear data has to be fetched by hand. A library with neutron transport is built
locally with `--neutrons`. Both installers are tested on clean Ubuntu and macOS
machines. The offline Docker bundle remains for running the GUI without compiling.

**Raytrace electron dose corrected.** The deterministic raytrace marched electrons
straight ahead with no scattering, which read 1.1–11× Geant4 behind 0.2–3 mm of shield
and 5–44× deeper. `srtc raytrace` now corrects each ray for scattering. Against Geant4
under a trapped-electron spectrum it reads 0.86–1.28 at 14 gated depths in
polyethylene, aluminium, iron, copper and tungsten, 1.32 behind 8 mm of aluminium and
0.97–1.05 behind 5–10 mm of iron or copper.

**Plasma environments and micrometre shields.** SRTC now carries the ECSS worst-case
geostationary plasma spectra and a Geant4 reference for them behind 0.1–200 µm of
aluminium, as a sphere and as a flat sheet. Plasma protons agree with Geant4 within
0.92–1.16 in the raytrace, the 1D engine and the 3D adjoint.

**Flat detectors in the raytrace.** A raytrace detector can be a flat layer with a
normal (`RAYTRACE DETECTOR_NORMAL_X/Y/Z`), so each ray crosses the detector along its
own slant path. Behind a flat aluminium sheet it reads 0.98–1.03 of Geant4 for plasma
protons, 0.90–1.02 for trapped protons and 0.86–1.10 for electrons to 5 µm.

**1D slab geometry fixed.** The 1D `infinite_slab` mode dropped every history steeper
than 60° and scored the detector at its nominal thickness for all angles. It read 0.38
of the closed form for crossing protons and now reads 0.96–0.99.

**Other transport fixes.** Neutron collisions no longer deposit the energy their
banked products carry. An MCNP cell card's own density is kept and used. `srtc mc3d`
refuses a configuration whose library path holds no library.

**Viewer.** Every dose figure states what it is a dose of, with the rate, the rate in
the input's units and the mission dose side by side. File → New session starts clean.
Deck paths are confined to the user's own files, errors share one format, and input a
run cannot mean is refused before the run starts.

### Validation in this release

The repository records every reference comparison in a validation ledger: 72 suites
against Geant4, PHITS, OLTARIS, Shield2Dose, NIST and closed forms, re-run for this
release. `docs/VALIDATION.md` holds the measured ratios.

### Known limitations

The main ones for this release. The full list, with numbers, is at the end of the
Physics page and in the repository README.

- **Plasma and trapped electrons behind thin flat or spherical shields read high**:
  1.1× Geant4 at 1 µm of aluminium rising to 2.4× at 100 µm and 4.4× at 200 µm for the
  plasma spectrum.
- **Raytrace electrons behind thin tungsten** read 0.48–0.53 of Geant4 at 1–2 mm, and
  1.85–2.00 behind 20–50 mm of polyethylene.
- **The flat-detector option** exists in `srtc raytrace` only, not in the 3D adjoint
  or the viewer.
- **Production adjoint runs** (`srtc mc3d`, the viewer) under-read the
  bremsstrahlung-carried electron dose behind thick shields. Use the 3D forward
  engine there.
- **The downloaded physics library has no neutron transport.** Neutrons made by
  protons are produced but not transported, and neutron sources are refused. Build
  with `--neutrons` for those.
- **Light fragments from galactic cosmic rays** read 0.4–0.7 of OLTARIS at 20 g/cm².
- **No ions heavier than helium in the 3D engines**; use the 1D engine for those.

## v0.1.4-beta

**Mission profiles.** A project is the spacecraft — geometry, detectors,
materials. A mission is the environment — proton and electron spectra, a
heavy-ion file, NIEL curves — plus the analyses derived from it: the dose-depth
setup, internal charging, and the mission duration. They are now separate saved
records, so one spacecraft can be flown against many missions without rebuilding
the geometry each time. Missions export as a single self-contained file that
carries an uploaded heavy-ion environment's own text, so it opens on a machine
that has never seen that file.

**Faster, safer detector editing.** Deleting a detector on a large imported CAD
assembly could freeze the interface for many seconds and leave the marker on
screen. The geometry cache now keeps the scene you are editing instead of
evicting it, and deletions apply immediately. Detector selections and per-detector
response materials follow the right detector when the list is renumbered, rather
than quietly moving to a neighbour.

**Dose-depth curves are scoped to the mission.** The curve picker offered every
CSV in the curves directory, including the spectrum files a `--spectra` run writes
alongside — which could be selected and silently read as a dose curve. Only real
dose-depth curves are listed now, and the picker shows the applied mission's own
curves first with the rest one click away.

**One detector definition across solvers.** The adjoint and raytrace paths scored
detectors of different thickness, so their doses were not directly comparable.
They now describe the same detector, converted through the response material's own
density.

**Accuracy flags on adjoint electron results.** An electron run whose environment
sits below the shield's range cutoff now says so on the result, with what to
cross-check it against. Those electrons reach the detector only through straggling
and bremsstrahlung, which the adjoint under-credits.

### Validation in this release

Dose-depth is now checked against Geant4 in five shield materials —
polyethylene, aluminium, iron, copper and tungsten — on both transport solvers,
rather than aluminium alone. The Geant4 configuration behind every reference
curve, including each nuclear and electromagnetic data library, is published with
the code. Secondary-neutron production is compared against OLTARIS in iron and
tungsten.

The public physics page carries the result, including where SRTC does not yet
agree.

### Known limitations

- **Electron dose behind high-Z shields is about an order of magnitude low** —
  tungsten reads 0.07–0.09 of Geant4 for both solvers. Aluminium and iron agree.
  Dose behind a heavy shield is carried by bremsstrahlung made inside it, and that
  chain is under investigation.
- **Copper dose reads 0.63–0.86 of Geant4 for protons**, consistently across both
  solvers, which points at the copper cross-section data rather than transport.
- **The 3D adjoint under-predicts electron dose behind thick shields**, growing
  with thickness. The mechanism is identified — the reverse walk over-scatters and
  fewer histories reach the source — and a mitigation exists but is not yet the
  default. For a deep-shield electron dose, cross-check against a 1D dose-depth
  curve in the matching sphere geometry.
- Heavy-ion transport produces no fragments, so ion flux at depth is a lower
  bound and LET is unrestricted — an upper bound for thin sensitive volumes.
