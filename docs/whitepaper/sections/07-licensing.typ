#import "../template.typ": caveat

= Licensing, rights and obligations

This section answers two practical questions: what may be done with SRTC, and
what is owed in return. It is a summary written for evaluation purposes. The
licence texts govern, and they are short enough to read --- `LICENSE` and
`THIRD_PARTY.md` in the repository root, and
`geant4/sphere_dose_adjoint/LICENSE`.

Three categories carry different obligations, and conflating them is the usual
source of trouble: the *code*, which is permissively licensed; the *nuclear and
atomic data*, which is not distributed with SRTC at all; and the *reference
curves* from other transport codes, which are original measurements committed
here.

== The code is MIT

SRTC's own source --- the transport solvers, the geometry engine, the data
pipeline, the browser interface --- is released under the MIT licence.

In practice that permits commercial use, modification, redistribution in source
or binary form, and incorporation into proprietary software, with no obligation
to publish derived work. The conditions are that the copyright notice and
permission notice travel with substantial portions of the software, and that the
warranty disclaimer is understood to apply.

There is no copyleft, no per-seat term, no field-of-use restriction and no
distinction between academic and commercial use.

== Components under other licences

Two parts of the repository are not MIT, and both have been kept in identifiable
subtrees so that the boundary is unambiguous.

=== The Geant4 adjoint reference application

`geant4/sphere_dose_adjoint/` contains 29 files derived from Geant4's
`examples/extended/biasing/ReverseMC01`. They remain under the *Geant4 Software
License*, reproduced at `geant4/sphere_dose_adjoint/LICENSE`, and each file
carries the Geant4 Collaboration copyright header. Those headers must not be
removed.

The licence asks that use be acknowledged in resulting scientific publications.
Results produced with this application --- or with the reference curves under
`geant4/*/reference/` that it generated, which includes several of the figures in
this paper --- should cite Geant4 accordingly.

The Geant4 toolkit itself is not included. These are example-derived applications
built against an installation obtained separately. The version and physics list
behind every committed curve are recorded in `geant4/GEANT4_PHYSICS.md`.

=== OpenCASCADE, and when it matters

`crates/srtc-cad`, which converts STEP CAD assemblies into mesh solids, builds a
static OpenCASCADE from vendored source. OpenCASCADE is distributed under
*LGPL-2.1 with the Open CASCADE exception*, not MIT.

Whether this constrains anything depends entirely on distribution:

- *Building from source for internal use* raises no question. Nothing in the SRTC
  workspace depends on `srtc-cad`, so an ordinary `cargo build` never compiles
  OpenCASCADE at all.
- *Distributing a binary* that includes STEP import --- an `srtc-cad` executable,
  or a container image containing one --- statically links LGPL-2.1 code, and the
  obligations that attach to that, including the terms of OpenCASCADE's own
  exception, fall on whoever distributes it.

An organisation that wants SRTC without that question can simply not build or
ship `srtc-cad`; every other capability is unaffected, and geometry can be
authored directly as constructive solid geometry.

=== Dependencies

The Rust and JavaScript dependency trees are overwhelmingly MIT or Apache-2.0.
Resolved versions are pinned in `Cargo.lock` and `web/package-lock.json`, and the
actual tree can be audited with `cargo license` and `npx license-checker`.

== Nuclear and atomic data is not redistributed

#caveat[
  SRTC ships a *builder*, not a library. `data/processed/` is not in the
  repository. The `srtc-data` crate reads evaluated nuclear data obtained
  independently and synthesises the HDF5 tables the solvers read.
]

This is the point most often misread, and it has a practical consequence: a dose
number from SRTC is a number from a particular evaluation as processed by
`srtc-data`, and the evaluation deserves citation as much as the code does.

`scripts/fetch_physics_data.sh` retrieves a minimal subset from the IAEA Nuclear
Data Services mirrors. JENDL-5 is the default; ENDF/B-VIII.1, JEFF-4.0 and
TENDL-2025 are selectable. Each is obtained from its evaluator's own
distribution, under that evaluator's terms, and none passes through this project.

What *is* committed is small, auditable and separately sourced: natural isotopic
abundances and nuclidic masses from CIAAW 2021 and AME2020, held as CSV
specifically so they stay checkable against the published tables; material
compositions derived from PNNL-15870 Rev. 2; and extracts from the NIST PSTAR,
ESTAR and XCOM databases used as build fixtures and regression anchors. Full
attribution is in `THIRD_PARTY.md`.

Two caveats belong with this, because both concern what a user actually receives:

*The seed tables are not physics.* `cargo build` populates `data/processed/` from
CSV seeds in `data/xs_sample/`, which exist so the build pipeline has something
to run on before any evaluated data is present. A library built from them alone
is an engineering fixture. SRTC records what produced each library and prints an
unmissable banner before transporting on seed tables; the regression suite
refuses them outright.

*The built-in NIEL curves are order-of-magnitude reference data.* Validated
non-ionising energy loss tables come from the SR-NIEL calculator and from
commercial tools, and are not freely redistributable. The curves in `data/niel/`
are anchored to published values and interpolated to the known curve shape. They
are not validated against SR-NIEL or OMERE, SRTC warns when one is used, and
quantitative displacement-damage work should supply its own.

== Redistributing a built library

Redistributing the *builder* raises no question; that is what this repository
does. Redistributing a *built* HDF5 library --- as a release asset, inside a
container image, or to a colleague --- is a separate question, because such a
library is a derived work of the evaluation it was synthesised from.

#caveat[
  *Open item.* Free use with citation is the common expectation for these
  evaluations, but redistribution of a derived table is governed by each
  evaluation's own terms and has not been settled here. Until it is, SRTC
  publishes the builder and not the built library. Anyone intending to ship a
  prebuilt library should answer this against the terms of the evaluation it came
  from.
]

== Reference data from other transport codes

The regression suite asserts banded ratios against curves committed under
`geant4/`, `tests/comparisons/` and `test_spectrums/`. These are original runs
made for this project --- of Geant4 11.4.1, PHITS 3.33, NASA OLTARIS and
Shield2Dose (IRENE 1.57.004) --- and no third-party source code or binary is
redistributed. What is committed is input decks, output tallies and the
comparison scripts, which is what makes the comparisons reproducible without
those codes installed.

PHITS in particular is licensed per user by JAEA and the OECD Nuclear Energy
Agency and is not included in any form; SRTC locates an existing installation
through `SRTC_PHITS_BIN`. Per-curve provenance, including the code version and
physics list behind each, is recorded in `docs/REFERENCE_CURVES.md`.

== Citation

Published work that uses SRTC should cite three things, which are not
interchangeable:

+ *SRTC itself*, using the metadata in `CITATION.cff`.
+ *The evaluation the results were built from* --- JENDL-5 by default. The
  transport is SRTC's; the cross sections are not.
+ *Any reference code the argument leans on.* Geant4's licence asks for this
  explicitly where its example-derived application or its reference curves are
  involved.

`srtc data status --data-dir <library>` reports which cross-section code built
each layer of a library and whether the files are still the ones it built, so the
data provenance of a published number is recoverable after the fact rather than
reconstructed from memory.

== Warranty, and what the figures in this paper do and do not support

The MIT licence disclaims warranty in the usual terms. Beyond that boilerplate,
two substantive statements:

The validation figures in @sec-validation and the limitations in
@sec-limitations are specific to the cases listed --- those geometries, those
environments, those detector conventions --- and are not a general accuracy
guarantee. They are published so that a user can judge which of SRTC's answers
are quotable for a given problem, which is a narrower and more useful claim than
"validated".

#caveat[
  Treat SRTC as one input alongside an established code for any flight-hardware
  decision. Nothing in this paper is an argument for using it as a sole source.
]

== Export control

#caveat[
  *Open item --- intentionally unanswered.* A transport code for spacecraft
  shielding may raise export-control questions depending on jurisdiction, and
  this paper takes no position, reassuring or otherwise, until one has been
  established by someone qualified to give it. Organisations with export-control
  obligations should perform their own assessment.
]
