#import "../template.typ": caveat

= Capability and tools <sec-capability>

Space shielding problems do not have one right numerical method. A quick
areal-density trade study, a detailed CAD model and a deep-shield dose point each
want something different, so SRTC carries three transport solvers, a composition
of two of them, and a deterministic ray-trace, all reading the same material and
source definitions. This section says what each one computes, what goes in and
comes out, and where each is the wrong tool. Agreement figures are kept sparse
here; @sec-validation carries them, and @sec-limitations carries the gaps.

== Three solvers, and when to use each <sec-cap-solvers>

The solvers do not run the same physics. The 1D solver uses continuous-energy
tables; the 3D solvers use a coupled electron--photon--hadron--neutron multigroup
library, the forward on the transfer operator and the adjoint on its transpose.
Comparing a 1D dose with a 3D dose therefore compares two levels of physics
fidelity as well as two geometries. Section 3 describes both.

#figure(
  table(
    columns: (1.15fr, 2fr, 1.75fr),
    [Solver], [Method], [Use it for],

    [1D forward Monte Carlo],
    [Continuous-energy transport in areal depth: CSDA slowing-down with
     energy-loss straggling, sampled nuclear channels, secondaries. Protons,
     electrons, photons and neutrons.],
    [Slab and sphere-equivalent trade studies, dose--depth curves, transmitted
     spectra.],

    [3D forward Monte Carlo],
    [Multigroup transport on MCNP-subset CSG or imported CAD, from a source
     inward. Protons, neutrons, photons, electrons; no heavy ions.],
    [Fluence and dose maps, cell tallies, beam problems, electron dose behind
     thick shields.],

    [3D adjoint Monte Carlo],
    [The same geometry and library on the transposed operator, born at the
     detector and folded against the environment at the boundary.],
    [Dose at a small detector buried deep in structure.],

    [Surface coupling],
    [Adjoint outward from a part's surface, then forward back through the part.],
    [Flux spectrum and volume-averaged dose inside a buried part.],

    [Ray-trace (curve or deterministic)],
    [Straight chords from a point over $4 pi$, folded through a dose--depth curve
     or transported deterministically per ray.],
    [Fast screening of CAD-scale geometry; heavy ions; dose-entry direction.],
  ),
  caption: [Transport methods. The first three are the supported solvers; the
  last two are built from them.],
)

The 1D solver also has a geometry convention that dominates its electron answers.
Its `spherical_4pi` mode reproduces the Geant4 AE9 sphere reference to 0.99 at
3 mm and 1.11 at 5 mm aluminium, while `straight_ahead` --- the command-line
default --- reads 2.53 and 3.64 (@sec-limitations). Protons are insensitive to
the choice.

== Forward and adjoint, and why the transpose matters <sec-cap-adjoint>

Forward transport follows particles from the environment boundary inward and
scores whatever reaches the detector; for a small buried part nearly every history
ends somewhere else. Adjoint transport starts from the detector response,
propagates importance outward, and folds it against the environment spectrum at
the boundary. Every history contributes, which makes a deep, small detector
tractable, and since dose is linear in the source each loaded spectrum is folded
against the same walk.

SRTC's adjoint transfer operator is the exact transpose of its forward operator,
built from the same multigroup matrices. That is more than an implementation
convenience: it turns forward--adjoint reciprocity into a property that can be
tested numerically. `adjoint_regression::adjoint_operator_is_the_transpose_of_the_forward_matrix`
asserts the identity, and
`adjoint_verification::test_reciprocity_multigroup_volumetric` asserts that
forward and adjoint Monte Carlo agree on the same multigroup problem. The
transpose covers the matrix, not everything around it: continuous slowing-down
and the angular sampling of cross-group transfers sit outside the matrix, and in
production the two solvers agree to about 0.90 rather than exactly (Section 3).
A transpose does not make the forward physics right, but when the two solvers
disagree by more than that, the disagreement is in an estimator, not in two
different operators.

The adjoint carries no heavy ions, and its neutron pass has no external
benchmark, only self-consistency (`docs/VALIDATION.md`).

== Surface coupling: both directions in one run <sec-cap-coupling>

Neither direction alone gives the whole answer for a part buried in structure.
The adjoint gives a dose cheaply but not the spectrum inside the part; the forward
gives the spectrum but spends almost every history elsewhere. The surface-coupled
workflow (`workflow = "surface_coupled"`, `src/mc3d/workflow.rs`) runs one leg of
each, and the user picks one thing: the volume to score in. Its own boundary is
the coupling surface.

In the first leg, adjoint particles leave that surface for the world sphere, where
they are folded against the environment and normalised. This is reciprocity used
directly: an adjoint history born on the surface and folded where it arrives
estimates the forward flux on the surface, with its energy and direction
distributions, at the cost of one pass over the geometry _outside_ the part. The
result is cached to `boundary_flux.h5`, so many interior analyses share one
boundary flux. In the second leg, that distribution is transported forward through
the volume, tallying track-length flux and dose --- a spectrum inside the part,
not only a scalar. Results are absolute, in the environment's units.

Every loaded environment merges into one run, which also captures the
cross-species channel --- a proton-born adjoint history that converts to an
electron and scores against the electron environment --- that summing
per-species runs discards. The second leg treats the surface as a black boundary,
because a re-entry is already counted in the collected inward current.

The coupling is pinned against closed forms rather than against another Monte
Carlo estimator, which is the only way to catch an error that scales everything
equally. In `adjoint_surface_coupling`, a Lambertian sphere of radius $R$
carrying current $I$ must produce a uniform interior field of exactly
$I slash (pi R^2)$; in vacuum an isotropic environment $J$ across area $A$ must
be collected as $A J slash 4$; the answer must not depend on where the coupling
surface is placed; and a volume detector must converge onto a point detector as
it shrinks. On the published convergence curve
(`diag_volume_point_convergence_curve`, plotted in `site/physics.html`) the
volume's excess over the point value falls from 40% at a 4 cm radius to 0.01% at
0.25 cm, inside the Monte Carlo error.

It is weaker for narrow spectra: a near-monoenergetic environment makes the
adjoint fold heavy-tailed, moving about 50% seed to seed against 2.4% for a broad
spectrum (`docs/VIEWER_GUIDE.md` §6). It is a solver for AP9, AE9 and GCR, not for
beam lines.

== Geometry: CSG, CAD, assemblies <sec-cap-geometry>

All 3D work and the ray-trace share one geometry engine (`crates/geometry`),
which reads an MCNP-subset deck: planes, spheres, axis cylinders, cones
(`KX`/`KY`/`KZ`), tori (`TX`/`TY`/`TZ`), general quadrics, and the `RPP`, `SPH`,
`RCC` and rotated `BOX` macrobodies, combined by intersection, union and
complement with per-cell material and importance. `TR` transform cards, lattices
and universe fills are missing (`docs/mcnp-geometry.md`). Cell material numbers
are SRTC compendium ids, not atomic numbers: aluminium is 182, silicon 88.

Mechanical models come in through `srtc-cad`, a separate binary that links a
static OpenCASCADE build. It heals and tessellates STEP solids into a
`geometry.h5` artifact, and the `MESH file=… part=…` surface card places the
result in a deck, where triangle meshes participate in transport as ordinary
surfaces behind a bounding-volume hierarchy. Assemblies are read from the Part-21
product tree with per-occurrence transforms; repeated parts are stored once as
prototypes with instance transforms, and `MESH … instance=` applies a stored
transform. The same artifact exports to GDML, and Geant4 11.4.1 reconstructs the
test assembly's 18 instances from it with rotations exact to $2 times 10^(-16)$
(`docs/STEP_IMPORT_PLAN.md`, Phase 6).

Meshes that stay open after repair switch to generalised-winding-number
containment, which `mesh_degradation` measures at 0.000% misclassification with up
to 46% of a sphere's facets removed, where ray parity is a coin-flip at 10%. Two
limitations of the CAD path are large enough to state here.

#caveat[
  *Sheet-metal surface bodies import as solid billets.* CAD that models sheet
  metal as zero-thickness surfaces cannot form a solid, and winding containment
  then fills the enclosed cavity with material. On a truck CAD model a
  detector behind the cab read 1.6#sym.times;10#super[-5] rad/day instead of 1.55,
  a factor of about 96 000, because its median line of sight crossed 1308 mm
  aluminium-equivalent instead of 6.8 mm (`docs/STEP_IMPORT_PLAN.md`). Repair
  cannot fix it; a thin-shell surface type would. The import now flags such parts
  as `phantom_volume` in `import_report.json` and on stderr. Check that verdict
  before trusting a CAD result.
]

*Adjoint electrons are slow on meshes.* On a 2.1-million-triangle import one
adjoint electron detector took more than 1040 s where a CSG sphere took 20.6 s,
against 8.4 s and 1.3 s for protons (`docs/STEP_IMPORT_PLAN.md`). The cause is
not yet measured; faster geometry queries did not remove it.

== Environments <sec-cap-environments>

SRTC transports environments; it does not generate them. Trapped-particle
spectra come from an external model run --- AE9/AP9 through IRENE is the tested
path, and the default viewer environment is a 350 km, 53#sym.degree orbit --- and
enter as a two-column energy--value file.

#figure(
  table(
    columns: (1.2fr, 1.5fr, 2.3fr),
    [Source], [Format], [Conventions],

    [Trapped protons and electrons; any user spectrum],
    [Two-column CSV (energy in MeV, value); IRENE electron export],
    [Flux or fluence, differential or integral-above, declared on import.
     Zero outside the tabulated range.],

    [GCR, OLTARIS],
    [BON2020, detected from its header cards],
    [Already per cm#super[2] per day; per-amu axis converted.],

    [GCR, CREME96],
    [Any other heavy-ion file],
    [Per m#super[2]#sym.dot.c s#sym.dot.c sr#sym.dot.c MeV/nuc, converted by a
     factor of about 108.6 and always reported.],

    [Plasma (eV to 100s of keV)],
    [Two-column CSV, as above],
    [1D and ray-trace only; 1 keV transport floor.],

    [3D forward beams],
    [`[forward_source]`: region, point, pencil, surface],
    [Monoenergetic or spectral, with optional Gaussian smearing in position,
     energy and angle.],
  ),
  caption: [Source inputs. Heavy-ion format detection and conversion are in
  `src/io/hi_env.rs`; plasma handling in `docs/PLASMA_SPECTRA.md`; forward source
  kinds in `docs/mc3d-3d-transport.md`.],
)

Every unit conversion is reported rather than applied silently, because a
guessed factor is how a dose ends up two orders of magnitude wrong with nothing to
point at; the CREME96 conversion is carried in `flux_note`. CREME96 tabulates per
element, so each $Z$ transports as its most abundant isotope.

Heavy ions are cut at 10 MeV per nucleon by default (`ION_EMIN_MEV_PER_NUCLEON`,
CREME96's convention). Below it an ion is neither transported nor scored into a
LET spectrum: its residual range is microscopic --- about 0.03 g/cm#super[2] for
#super[56]Fe at 10 MeV/u (`docs/input-and-output.md`) --- while its LET sits at
the top of the spectrum, exactly where single-event rate integrals are most
sensitive. Protons keep their own floor, since a 10 MeV proton cut would discard
most shallow dose. A GCR environment is transported by the deterministic
characteristic engine described in @sec-cap-raytrace (`raytrace::compute_hi_depth`),
whether it is called from `dose-depth-curve --hi-environment`, which folds a
heavy-ion column into the same curve as the proton and electron dose, from
`hi-depth-sweep`, or from a ray-trace. The 3D multigroup library carries no ion
species, and no ion fragments are produced anywhere (@sec-limitations).

Plasma populations sit below the usual trapped-radiation floors. Before an audit, a hard-coded 100 keV floor removed two-thirds of
the surface dose of a 30 keV proton plasma (`docs/PLASMA_SPECTRA.md`); the floor is
now 1 keV, a spectrum is zero outside its table, and the 1D engine warns with the
lost-fluence percentage whenever a source extends below the transport floor. keV
particles deposit at the surface, so 3D Monte Carlo adds nothing. Sub-keV surface
charging is not a transport problem and needs a NASCAP-class tool.

== What it scores <sec-cap-tallies>

The default dose is a point detector with a thin-detector response, dose
proportional to $dif E slash dif x$ under charged-particle equilibrium --- the
Shield2Dose convention, and worth up to 2.5$times$ in an electron answer against a
finite silicon volume (@sec-limitations). Every dose is broken down by species.

#figure(
  table(
    columns: (1.35fr, 1.1fr, 2.2fr),
    [Quantity], [Solvers], [Notes],

    [Point-detector dose, per species],
    [1D, 3D adjoint, ray-trace],
    [rad/day for a flux source, rad for a fluence. Any compendium or user
     detector material.],

    [Transmitted spectra],
    [1D, surface coupling, deterministic ray-trace],
    [Per species, versus depth; see @sec-cap-repro on column conventions.],

    [Cell flux and dose (F4, F6)],
    [3D forward, surface coupling],
    [Per source particle (the PHITS convention), normalised by an estimated
     region volume whose error travels with the tally.],

    [Cartesian mesh flux and dose],
    [3D forward],
    [DDA track-length split per voxel; written as VTK ImageData (`.vti`) for
     ParaView.],

    [Silicon LET spectrum],
    [Heavy-ion engine: curves, sweeps, ray-trace],
    [Unrestricted LET, differential and integral-above; an upper bound for thin
     sensitive volumes.],

    [Displacement-damage dose],
    [1D, 3D adjoint],
    [Spectrum folded with a NIEL curve, MeV/g/day.],

    [Internal-charging current],
    [Any detector with a flux spectrum],
    [Incident electron current density above a cut, pA/cm#super[2].],

    [Arbitrary response],
    [1D],
    [`MULTIPLIER` cards fold any energy--response table, PHITS-style.],
  ),
  caption: [Tallies and derived quantities.],
)

The forward 3D normalisation is gated by closed forms in
`forward_3d_normalization`: an isotropic point source at the centre of a void
ball must give $3 slash (4 pi R^2)$, a pencil beam $2 R slash V$, and a pencil
through a mesh $1 slash h^2$, each to within 0.03% (`docs/mc3d-3d-transport.md`).

*Displacement damage* follows the NIEL scaling hypothesis: the transported
fluence spectrum folded with an energy-dependent NIEL curve, with compounds
assembled by mass-fraction-weighted Bragg additivity --- the FASTRAD/OMERE
construction. The tables shipped in `data/niel/` are interpolated
order-of-magnitude reference data and print a warning when used;
`srtc data build-niel` computes proton and electron curves for any compendium
material from the Akkerman formalism plus a JENDL MF6 nuclear term. The built-in
curves are not validated against SR-NIEL or OMERE (`docs/VALIDATION.md`); for
quantitative work a user-supplied SR-NIEL export replaces them.

*Internal charging* is reported as the incident electron current density above a
cut (default 0.1 MeV), the input a DICTAT- or NUMIT-class deep-dielectric
charging tool takes. It is not a deposited-charge rate: there is no field solver,
conductivity or leakage model, and no pass/fail threshold is applied
(`docs/INTERNAL_CHARGING.md`). A current is a rate, so a fluence source needs an
explicit averaging window; a 5-year mission fluence charged against one day
overstates the current by about 1800$times$, so the run refuses to report a
current without that window.

== The ray-trace: when it beats Monte Carlo <sec-cap-raytrace>

The ray-trace casts straight chords from a point detector over $4 pi$ and
records each chord's ordered material segments through the same geometry the
Monte Carlo uses, imported CAD included (`docs/raytrace.md`). It estimates dose in
one of two ways.

*Curve mode* is classical sector analysis. Each ray's total areal depth is mapped
through a tabulated dose--depth curve --- usually one SRTC's own 1D solver
produced for the mission's environment, or a reference curve --- and the results
are averaged over solid angle. It is fast and transparent, and it inherits the
curve's material: a chord through steel, aluminium and polyethylene is collapsed
to one aluminium-equivalent depth.

*Deterministic mode* removes that approximation. The external spectrum is
transported along each ray's actual material stack (`docs/RAYTRACE_DETERMINISTIC.md`):
primaries as about 512 characteristics advanced by exact per-material CSDA range
algebra with tabulated nuclear-removal optical depth, secondaries --- protons,
electrons, photons, neutrons --- as binned spectra marched in substeps. Each
mechanism is the expectation value of the matching 1D forward sampler on the same
tables: a deterministic mirror of the 1D solver, not an independent code. It reports per-species dose, transmitted spectra and, for heavy ions, a
silicon LET spectrum.

The ray-trace beats Monte Carlo when the answer is set by how much material lies
along each line of sight. On a 5.15-million-triangle truck model, a 2592-ray fan
took 7.9 s wall on 48 threads, of which about 1.9 s was the deterministic
transport and the rest mesh loading and tracing (`docs/RAYTRACE_DETERMINISTIC.md`).
There is no statistical noise, every direction is resolved --- the viewer draws
the dose-entry directions coloured by traversed thickness --- and adding a shield
and re-running costs seconds. Heavy ions are the species it suits best: their
lateral straggle is negligible, so straight-ahead transport along a chord is close
to exact.

It does not beat Monte Carlo when particles do not travel in straight lines.
Straight-ahead transport omits the detour an electron takes near the end of its
range, and against the validated `spherical_4pi` leg the ray-trace runs
2.5--3.6$times$ hot for electrons at depths comparable to their range
(`docs/VIEWER_GUIDE.md` §6). Neutrons in deterministic mode attenuate by removal
but are not re-injected from their own reactions, and light-ion reaction products
are dropped. It is a point estimate, so it says nothing about a volume detector,
and on deep chords it inherits the 1D solver's accuracy: at 100, 200 and 300 mm
of aluminium the 1D forward reads 0.89, 0.77 and 0.77 of Geant4 for AP9 proton
dose (`reference_deep_proton`). For electrons behind thick or scattering
structure, use the 3D forward solver.

== Response kernels: transport once, fold many times <sec-cap-kernels>

`srtc export-kernel` writes the transport operator to HDF5 rather than one
answer, so a consumer evaluates any source spectrum with a matrix multiply
(`docs/RESPONSE_KERNEL.md`). Transport is linear in the source, so tallies kept
separate by birth bin are the operator itself. The use is trajectory work, where
the environment changes at every point of an orbit.

The two legs are different objects. Protons need a real matrix,
`[depth][E_in][E_out]`, because the 1D solver straggles energy and makes nuclear
secondaries; columns are per unit integrated source flux in the bin, so the matrix
does not depend on the spectrum it was built with. Heavy ions need only a transmission table --- with no fragment
production an ion merely slows and depletes, so one characteristic in is one out
--- giving an exit energy, survival fraction and exit LET per entry energy, and
a geomagnetic cutoff becomes a threshold on the entry-energy axis. Measured on one machine, a kernel of eight depths,
protons and 27 ion species took 6.6 s and 3.2 MB, and folding 100 000 trajectory
points from it took 0.015 s; folding the source back reproduced the direct run to
$2.8 times 10^(-7)$ (`docs/RESPONSE_KERNEL.md`; round-trip and linearity are
asserted in `response_kernel`). The file carries its reference source spectrum so
a consumer can repeat that round-trip before trusting it.

Electrons are not in the kernel: they cost about 26 times a proton history, and
deep electron transport is SRTC's largest open accuracy gap. The kernel is built
from the 1D forward solver because that is the validated proton path.

== The workflow GUI, projects and mission profiles <sec-cap-gui>

A browser interface (`crates/viewer-server` and `web/`) covers the whole
workflow: build and edit CSG geometry in 3D, import STEP parts and assemblies,
define materials from a periodic-table builder, load environments, and launch
ray-trace, adjoint, surface-coupled and forward 3D runs. It runs physics by
subprocessing the same `srtc` binary as the command line, and every run writes a
real deck and configuration into its job directory first. The written deck is the
source of truth, so any GUI result can be re-run, inspected or edited by hand.

Its adjoint tab offers a choice of engine, SRTC or a Geant4 adjoint application,
and defaults to Geant4 (`web/src/AdjointTab.tsx`) because of the deep-electron
gap in SRTC's production adjoint.

Two saved records are deliberately orthogonal. A _project_ is the spacecraft:
geometry, detectors, materials. A _mission profile_ is the environment --- proton
and electron spectra, heavy-ion file and species selection, NIEL curves --- plus
the analyses derived from it: dose--depth setup, charging settings, mission
duration (`docs/MISSION_PROFILES.md`). One spacecraft can be flown against many
missions without rebuilding either. A mission exports as one self-contained
`.srtcmission.json`, carrying an uploaded heavy-ion environment's own text. Mission duration is an averaging window for
charging, not a scale factor on any spectrum.

It runs single-user with no database by default, or multi-user with accounts
(`docs/AUTH_AND_USERS.md`), and ships as Docker images or an offline bundle.

== Inputs, outputs and reproducibility <sec-cap-repro>

The 1D solver reads either a TOML configuration or a NOVICE-style `.deck`, which
also carries ordered multi-material layer stacks; the 3D solvers read a TOML
configuration plus an MCNP-subset geometry deck (`docs/input-and-output.md`).
Outputs are CSV for dose, spectra and curves, JSON for 3D tallies, VTK for
meshes, and HDF5 for the surface-coupling boundary flux and response kernels.
Every CSV begins with `# srtc_commit=<hash>` and the generation time, with a
`-dirty` suffix when the binary was built from uncommitted code
(`src/provenance.rs`).

#caveat[
  Spectrum columns do not share a convention. The `fluence` column of a
  `dose-depth-curve --spectra` run is already differential, per MeV; the
  heavy-ion sweep and the legacy spectrum output are bin-integrated. Dividing the
  differential column by the bin width again is silent --- the bins are
  log-spaced, so the error is a clean $1 slash E$ tilt, about 58$times$ too high at
  0.1 MeV and 0.02$times$ at 500 MeV --- and it has happened twice, once in SRTC's
  own plotting scripts and once in a downstream importer
  (`docs/input-and-output.md`). The control is a zero-depth run, whose
  transmitted spectrum must reproduce the incident one bin for bin.
]

*Physics-library provenance.* Each processed library carries a
`data_version.toml` stamp holding two independent readings: a source version,
the digest of the cross-section code that built it, and a content digest of its
HDF5 files. The content digest catches what a version cannot: a file truncated by
an interrupted rebuild, swapped under a volume mount, or edited by hand. The two layers of a library,
pointwise for the 1D solver and multigroup for the 3D solvers, are versioned
separately, and a library reads as current only when every layer present is.
`srtc run` and `srtc mc3d` refuse a stale or mismatched library, checking only
the layers they read; the GUI also refuses an unstamped one.

*Determinism.* For a fixed job count, a run is reproducible: the same seed and the
same `--jobs` give bit-identical tallies, and within the parallel path the answer
does not depend on how histories are chunked across threads. Both are held by `reproducibility::a_run_is_reproducible_and_schedule_independent`.

Across job counts the 1D engine is not reproducible, and this is an open defect.
`TransportEngine::run` dispatches between two arms that seed differently. The
sequential arm threads one ChaCha8 stream through every history in order; the
parallel arm, taken when more than one job is in use and the run exceeds a
256-history threshold, seeds each history from its own flat index. Both samplings
are unbiased, so this is not a physics error, but they are different samplings:
at 4000 histories of 100 MeV protons through 1 mm aluminium, one job gives
$9.585 times 10^(-8)$ rad/day and eight jobs $9.508 times 10^(-8)$, 0.8% apart
against a $10^(-9)$ tolerance. The test that would assert agreement,
`reproducibility::the_sequential_and_parallel_paths_sample_the_same_histories`,
is `#[ignore]`d. The job count defaults to the machine's own parallelism, so
reproducing a published SRTC number currently requires knowing the core count of
the machine that produced it, which nothing records. The fix --- seed the
sequential arm per history --- is known and deferred, because it moves every
reference band whose run takes the sequential path, and each would need
re-measuring. The test exercises the 1D engine only and makes no claim about
the 3D solvers --- where a related fault was found: until 2026-11-25
`detector-report` ignored `--seed`, so no seed-to-seed spread measured through it
before then was real (`docs/VALIDATION.md`).

#caveat[
  Quote a seed and a job count together, or quote neither.
]
