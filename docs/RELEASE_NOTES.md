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
