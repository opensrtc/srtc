#import "../template.typ": caveat

= Known limitations <sec-limitations>

Every limitation in this section is measured rather than estimated, and every one
is held by a regression test that fails if it gets worse. None of them is a
surprise to the project, and none can deteriorate quietly: the pattern throughout
is a band pinned at the currently measured value, paired with a second test
carrying the value the physics ought to produce, marked `#[ignore]` until it
does. When a gap closes, that second test turns green and says so.

Publishing this list in the body rather than an appendix is deliberate. A
transport code whose failure modes are enumerated and bounded is more useful than
one whose agreement is asserted in general terms, because a bounded error can be
worked around and an unbounded one cannot.

== How to read these numbers

Three qualifications attach to every figure here, and a figure quoted without
them is not reproducible.

*The reference code and version.* Agreement is always agreement with something.
Geant4 11.4.1, PHITS 3.33, NASA OLTARIS and Shield2Dose (IRENE 1.57.004) each
appear below, and they do not always agree with each other --- the secondary
neutron entry in @sec-secondaries is a case where two references disagree in
direction, which bounds how much either can settle.

*The detector convention.* SRTC scores dose on a point detector with a
thin-detector response, $D prop dif E slash dif x$ under charged-particle
equilibrium, which is also Shield2Dose's convention. A finite volume detector is
a different measurement, not a refinement of the same one: an electron that stops
inside it deposits its whole energy rather than contributing a path-length
sample, and the result is then diluted by the volume's mass. Moving from a point
detector to a 1 mm silicon ball on a 2 mm aluminium sphere costs Geant4 a factor
2.45 and SRTC only 1.46, so the same problem reads 1.01 one way and 1.70 the
other. Every figure in this section is point-detector.

*The transport geometry.* For a solid sphere with a central detector,
`spherical_4pi` reproduces the Geant4 AE9 reference to 0.99 at 3 mm and 1.11 at
5 mm, while `straight_ahead` --- the command-line default --- reads 2.53 and 3.64
on the same problem. A straight chord omits the detour a real electron takes near
the end of its range. Neither convention is wrong; they answer different
questions, and an electron dose ratio computed under one and compared against the
other is wrong by a factor of three before any physics is considered.

#caveat[
  A dose ratio quoted without its detector convention and transport geometry is
  not a result. The two together are worth more than a factor of eight for
  electrons, which is larger than every discrepancy catalogued below.
]

== Protons behind very thin shields

Below roughly 0.5 mm of aluminium the 1D forward solver under-predicts proton
dose, reaching about 0.60 of Shield2Dose at 0.1 mm. Over the range where it is
sound --- 0.5 to 10 mm --- it tracks the same reference at 0.86 to 0.97.

The deficit is held at its measured value by
`reference_dose_depth::srtc_1d_forward_proton_thin_shield_pinned`, with
`..._thin_shield_target` carrying the band the physics should reach.

For a shield thinner than half a millimetre of aluminium, prefer a reference
code. Note that this is the regime where the shield is thin compared with the
detector and its mounting, so the geometry idealisation is doing more work than
the transport.

== Electrons beyond the primary range <sec-lim-electrons>

Electron dose is the weakest part of SRTC, and where it is weak depends on which
solver produced it.

*The forward solvers are sound in aluminium.* Against the Geant4 forward sphere
reference, AE9 electron dose reads 0.88 to 1.14 in the 1D forward solver over
0.5 to 8 mm (`dose_depth_materials`) and 0.99 to 1.10 in the 3D forward solver
over the same depths (`sphere_forward_electron_probe`, a diagnostic probe rather
than a gated test). The 3D figure is recent: until 2026-11-24 a stale
bremsstrahlung table and an isotropic within-group elastic scatter left the 3D
forward electron dose well short at depth.

*The production adjoint under-reads the photon-carried part.* Past the electron
range the dose is carried by bremsstrahlung photons, and the adjoint's analog
route to them --- the one `srtc mc3d`, the surface-coupled workflow and the
browser interface run by default --- returns about half the photon-carried dose
of a forward run on the same deck. AE9 dose through the production adjoint reads
0.81 to 0.87 of Geant4 over 0.5 to 5 mm of aluminium and 1.18 to 1.31 at 8 mm
(`dose_depth_materials`), the electron and photon errors partly cancelling. A
two-step estimator --- forward electron flux to a bremsstrahlung emission density,
then a photon-only adjoint --- recovers the photon-carried dose: in the sphere
harness it is the default, and production runs can opt into a mesh form of it
(`SRTC_ADJ_BREMS_MESH=1`) that reads 0.93 to 1.00 of a forward run on an
electronics-box deck. It is not the default because the right answer needs
voxels of about 1 mm, set by hand, and a mesh that fine costs tens of gigabytes
(`docs/ELECTRON_ADJOINT_CHMS_LOG.md`, entry M14).

*Behind high-Z shielding both solvers are worse.* At matched areal depth the
production adjoint reads 0.72 to 0.91 in iron, 0.57 to 0.79 in copper, and 0.46
to 0.50 in tungsten past 1.9 g/cm#super[2], where aluminium reads 0.81 to 0.87
(`dose_depth_materials`, `reference_fe_w_dose_depth`). The 1D forward solver in
tungsten reads 0.15 of Geant4 at 0.5 mm and 2.1 at 2 mm, pinned by
`dose_depth_materials::forward_electron_tungsten_deficit_is_pinned`; the figure
this section would have carried before 2026-11-24, 0.07 to 0.09 at both depths,
was measured against Geant4 rows generated with so few events that each was
decided by a handful of hits, two and twenty times too high.

Polyethylene shows the opposite failure fixed. Its deep electron dose read 2.3
and 3.6 times Geant4 at 1.88 and 4.70 g/cm#super[2] until 2026-11-25; half of
that was a reference curve with the same too-few-events defect, and half was the
1D solver's photon table, which mixed compound elements by atom fraction rather
than mass fraction so that polyethylene barely absorbed soft bremsstrahlung. With
both corrected it reads 1.00 and 1.25 and the pin is now a gate.

#caveat[
  Treat SRTC electron dose behind high-Z shielding as qualitative. For electron
  dose behind aluminium-like shielding, prefer the 1D or 3D forward solvers; the
  production 3D adjoint carries a known shortfall in the photon-carried dose past
  the electron range. The browser interface defaults its adjoint tab to the
  Geant4 engine for this reason.
]

The 3D adjoint electron rows against the Geant4 *adjoint* reference --- 1.01 and
0.69 at 0.54 and 1.35 g/cm#super[2] in aluminium --- were measured before the
2026-11-24 electron changes. Their bands still pass, but they have not been
re-measured, and @sec-val-references explains why that reference is the one to
trust least.

== Protons deep in thick shielding <sec-lim-deep-protons>

Behind 300 mm of aluminium (81 g/cm#super[2]) the 3D adjoint reads 1.64 of
Geant4, converged at $2.6 times 10^5$ histories, where the 3D forward reads about
1.1. The excess is in the adjoint's proton-to-neutron-to-proton lineage: an
adjoint proton converts to a neutron that crosses the shield almost unattenuated
and converts back, and that path adds about 0.46 of the Geant4 dose that the
forward solver does not. Through 200 mm the adjoint reads 1.05 and 1.13 at 100
and 200 mm, after the 2026-11-25 corrections @sec-val-self describes. Gated at
100 and 200 mm and pinned at 300 mm by `reference_deep_proton`; the Geant4
reference row at 300 mm carries a 17% standard error of its own.

The 1D forward solver reads 0.89, 0.77 and 0.77 at the same three depths. It is
not gated there, and its deficit at depth is not yet attributed.

== Secondary production <sec-secondaries>

*Neutrons are uncertain to a factor of a few, and the references disagree about
the direction.* Secondary production runs roughly 1.5 to 3.7 times above Geant4
in the sphere geometry at these depths, while the 1D fast-neutron integral above
1 MeV sits *below* OLTARIS, at 0.71 to 0.99 across iron spheres from 1 to 500 mm.
In tungsten the same integral falls to 0.25 at 96.5 g/cm#super[2]; compared at
matched areal depth against iron it is 0.36 against 0.73, so the falloff tracks
atomic number rather than thickness. Held by
`reference_oltaris_spectra::srtc_1d_fast_neutron_production_matches_oltaris_fe`
and `..._tungsten`.

*Thermal neutrons are not resolved.* There is no thermal group in the multigroup
mesh. Thermal-neutron effects are outside what SRTC models, rather than modelled
badly.

*Secondary electrons behind thick shielding are present but unquantified.* Beyond
a primary's CSDA range the transmitted electron field is entirely secondary:
primaries convert to bremsstrahlung, those photons penetrate much further than
any electron, and they regenerate electrons throughout the shield including at
the exit face. That channel was once being deleted outright --- the `spherical_4pi`
exit correction charged every electron for the full stack thickness, including
secondaries born a fraction of a millimetre from the exit face, putting the
transmitted flux 8500 times below Geant4 while the photon field that creates it
agreed to within a factor of two. That defect is fixed, and
`electron_secondary_deep_shield::secondary_electrons_survive_beyond_the_primary_range`
exists to catch its return. But that test is a floor, not a band: it requires the
electron field to remain commensurate with the photon field producing it, and
makes no claim about how accurately it is modelled. The fidelity of deep
secondary electron spectra is therefore untested.

== Heavy ions: no fragment source

SRTC transports heavy ions with stopping power and Tripathi/Kox attenuation, and
produces *no nuclear fragments*. Two consequences follow, and they work in
opposite directions.

Surviving primaries are over-predicted, because attenuation alone removes an ion
without creating the lighter ions a real interaction would make, and the error
compounds with depth: transmitted #super[56]Fe runs at parity shallow and 1.56
times OLTARIS through 39 g/cm#super[2] of iron. Light ions are correspondingly
under-predicted, because the fragment source that should feed them is absent.

Transmitted helium lands within 5% at every depth measured in aluminium, iron and
tungsten. That agreement is two errors of opposite sign cancelling --- too-weak
attenuation pushing it up, the missing fragment source pushing it down --- and not
evidence of a validated fragment model. The test names in
`tests/heavy_ion_oltaris.rs` state the attribution directly:
`iron_over_prediction_at_depth_tracks_the_reaction_cross_section`,
`proton_deficit_at_depth_is_the_missing_fragment_source` and
`fragment_deficit_grows_with_depth`.

For GCR behind thick shielding, where fragmentation dominates the transmitted
spectrum, this is the limitation that matters most.

== Electron leakage from thin geometry

The transport-corrected multigroup model is diffusion-limited, so electron
leakage out of geometry thinner than an electron range is under-predicted. For a
1 MeV photon source in an aluminium sphere of 0.1 to 2 cm, exiting electron
current runs about seven times below PHITS: the continuous-slowing model gives
nearly straight-line electron paths with an effective range of about 0.13 cm,
where the transport-corrected multigroup model gives roughly 0.07 cm and a
correspondingly lower escape probability.

This is a property of the P#sub[0] transport-corrected method rather than a
defect in its implementation, and it does not affect bulk dose-versus-depth,
where the same model agrees well. It bounds the use of 3D multigroup *exit
spectra* from thin shells.

== Reproducibility depends on the job count

A run is reproducible for a fixed job count: the same seed and the same `--jobs`
produce bit-identical tallies, and within the parallel path the answer does not
depend on the chunking. Both are held by
`reproducibility::a_run_is_reproducible_and_schedule_independent`.

Across job counts it is not. `TransportEngine::run` dispatches between a
sequential arm that threads one random stream through every history in order and
a parallel arm that seeds each history from its own flat index, and the two
sample different histories --- 0.8% apart in dose at 4000 histories, against a
10#super[-9] tolerance for floating-point merge order. Both samplings are
unbiased, so this is a reproducibility defect rather than a physics error. But
the job count defaults to the machine's own parallelism, so reproducing a
published SRTC number currently requires knowing the core count of the machine
that produced it, which nobody records.

Quote a seed and a job count together, or quote neither. The fix is to unify the
seeding; it is deferred because it moves the measured value of every reference
band whose run takes the sequential path, and those all need re-measuring.

== At a glance

#table(
  columns: (1.9fr, 1.5fr, 1.6fr),
  [Limitation], [Measured], [Held by],

  [Proton dose, aluminium thinner than 0.5 mm],
  [0.60 of Shield2Dose at 0.1 mm],
  [`reference_dose_depth`],

  [Photon-carried electron dose, production 3D adjoint],
  [about half of a forward run; AE9 0.81--0.87 of Geant4 to 5 mm Al],
  [`dose_depth_materials`],

  [Electron dose behind high-Z, production 3D adjoint],
  [Cu 0.57--0.79, W 0.46--0.50 past 1.9 g/cm#super[2]],
  [`dose_depth_materials`, `reference_fe_w_dose_depth`],

  [Electron dose, tungsten, 1D forward],
  [0.15 at 0.5 mm, 2.1 at 2 mm],
  [`dose_depth_materials`],

  [Proton dose behind 81 g/cm#super[2] Al, 3D adjoint],
  [1.64 of Geant4 (1.05 / 1.13 at 100 / 200 mm)],
  [`reference_deep_proton`],

  [Secondary fast neutrons],
  [0.71--0.99 of OLTARIS in Fe; 0.25 deep in W],
  [`reference_oltaris_spectra`],

  [Heavy-ion attenuation at depth],
  [#super[56]Fe 1.56× OLTARIS at 39 g/cm#super[2]],
  [`heavy_ion_oltaris`],

  [Deep secondary electron spectra],
  [channel present; accuracy untested],
  [`electron_secondary_deep_shield` (floor only)],

  [Electron exit spectra from thin shells],
  [~7× below PHITS, 0.1--2 cm Al],
  [not pinned --- model limitation],

  [Thermal neutrons],
  [not modelled],
  [---],

  [Run-to-run reproducibility across job counts],
  [0.8% in dose at 4000 histories],
  [`reproducibility` (target `#[ignore]`d)],
)

== What this means for use

SRTC is sound for proton dose behind aluminium-like shielding over the
thicknesses that matter for most trade studies --- in both the forward and the
adjoint solver through 200 mm of aluminium --- for relative comparisons between
shield designs, and for the forward--adjoint geometry work that is its reason for
existing. It is weakest for electrons past the primary range, for anything behind
high-Z material, and for heavy ions behind thick shielding where fragmentation
dominates.

#caveat[
  Treat SRTC results as one input alongside an established code for any
  flight-hardware decision. The figures in this section are specific to the cases
  listed and are not a general accuracy guarantee.
]
