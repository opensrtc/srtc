#import "../template.typ": caveat

= Why another transport code <sec-motivation>

Spacecraft shielding analysis already has good tools, and a reader evaluating
SRTC almost certainly has one of them open. The question this section answers is
narrow: what problem were those tools leaving unsolved that made a new code worth
writing, and what do they still do better.

== The established tools

*Deterministic one-dimensional transport.* HZETRN, and NASA's OLTARIS web
service built on it, solve the Boltzmann equation along straight-ahead paths
through layered shielding. They are fast enough to run a full galactic-cosmic-ray
spectrum through hundreds of thicknesses in minutes, they carry a nuclear
fragmentation model that heavy-ion work cannot do without, and they have decades
of flight comparisons behind them. Their geometry is a depth distribution, not a
model of the spacecraft.

*Monte Carlo toolkits.* Geant4 and PHITS transport every particle species
through arbitrary geometry with physics lists refined over many years and many
user communities. They are the references this paper validates against, and they
are better than SRTC at almost everything: hadronic and fragmentation physics,
low-energy electrons, breadth of independent validation. They are toolkits rather
than analysis tools. A dose-depth curve behind a sphere, the simplest result in
this paper, takes a purpose-built application, and the Geant4 adjoint mode is a
specialist's tool whose certification failed in a way @sec-val-references
describes.

*Industrial sector-analysis and reverse Monte Carlo codes.* NOVICE, FASTRAD and
the tools in OMERE combine a ray-traced view of a CAD model with a dose-depth
curve, and in some cases with adjoint ("reverse") Monte Carlo at the detector.
This is the workflow most spacecraft programmes use for total ionising dose and
displacement damage, and these codes have the flight heritage to back it. Most of
them are commercial, and their internal validation, where it exists, is not
published in a form a user can rerun.

== The gap

Three requirements are rarely met in one code that a reader can obtain, inspect
and modify.

The first is *adjoint transport on real CAD geometry*. A shielding analysis cares
about dose at a small number of small detectors buried inside a large structure.
Forward Monte Carlo spends almost every history somewhere else; a deterministic
sector analysis treats every direction as a straight chord and every chord as a
slab. Adjoint Monte Carlo started at the detector spends its histories where the
answer is, and it needs a geometry engine that can read the structure as built
--- an imported STEP assembly, not a hand-built approximation of one.

The second is *more than one transport method on the same geometry, environment
and data*, so that the methods can check each other. SRTC carries a 1D forward
Monte Carlo, a 3D forward Monte Carlo and a 3D adjoint Monte Carlo over one
geometry description and one evaluated-data pipeline, plus a ray-traced sector
analysis that folds the 1D solver's dose-depth curve over the 3D geometry. Where
two of them disagree, the disagreement is itself a measurement: the deep-proton
fault described in @sec-val-self was found that way, as an adjoint that read 1.5
times its own forward solver on the same library.

The third is *a validation status that is published, specific and enforced*.
"Validated against Geant4" says nothing without the geometry, environment,
detector convention and depth. SRTC's status is a table of measured ratios, each
row naming the test that holds it, including the rows where it is wrong; a
change that moves any of them fails continuous integration until the ledger is
re-recorded (@sec-val-method).

== What SRTC is, and is not

SRTC is an MIT-licensed transport code in Rust for total ionising dose,
displacement damage, linear-energy-transfer spectra and internal charging behind
spacecraft shielding, with a browser-based workflow that drives it end to end
(@sec-capability). It reads evaluated nuclear data --- JENDL-5 by default --- and
NIST stopping and attenuation tables, and builds its own libraries from them
rather than redistributing anyone's.

It is not a replacement for the codes above. Its heavy-ion transport has no
fragment production; its electron dose behind high-Z shielding is qualitative;
and its adjoint electron transport under-reads the bremsstrahlung-carried dose
past the electron range (@sec-limitations). It is most useful where the
established tools are least convenient: an open, inspectable adjoint calculation
on a CAD model, cross-checked by a second method on the same inputs, with every
number in this paper traceable to a test.

#caveat[
  For any flight-hardware decision, treat SRTC as one input alongside an
  established code.
]
