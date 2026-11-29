#import "../template.typ": caveat

= Roadmap, and how to contribute <sec-roadmap>

The work in progress follows the limitations in @sec-limitations, in roughly the
order they cost a user.

*The photon-carried electron dose in production adjoint runs.* A two-step
estimator already recovers it --- 0.93 to 1.00 of a forward run on an
electronics-box deck --- but only with voxels of about a millimetre set by hand,
at a memory cost that does not scale to a spacecraft model. The next steps are a
voxel size given as a length with per-region refinement, and tallies shared
across worker threads in single precision; the estimator becomes the default when
it needs neither hand tuning nor tens of gigabytes
(`docs/ELECTRON_ADJOINT_CHMS_LOG.md`, entry M14).

*The deep-proton adjoint residual.* Behind 81 g/cm#super[2] of aluminium the
adjoint's proton-to-neutron-to-proton lineage still adds about 0.46 of the Geant4
dose that the forward solver does not (`reference_deep_proton`). The suspect is
the transpose of the multiplicity-weighted production channels between the
proton and neutron blocks.

*Seeding that does not depend on the job count.* The sequential and parallel
paths sample different histories (@sec-val-self). Unifying them moves every
reference band whose run takes the sequential path, so it lands together with a
re-measurement of those bands.

*Deferred, deliberately.* Heavy-ion fragmentation, thermal neutrons, and the
remaining adjoint electron transport gap are not in progress. The last is
documented as a separate campaign in `docs/DEFERRED_ADJOINT_ELECTRON.md`, which
records what is settled, what has been ruled out with evidence, and the leads
worth trying next, because the investigation spans documents whose earlier
figures later work superseded.

== Contributing

One rule governs physics changes, and `CONTRIBUTING.md` states it first: *a
change to transport physics needs a reference-curve band, or a documented
reason why none exists.* Where a committed reference covers the change, assert a
band around the measured value; where none exists, assert an invariant ---
monotonic falloff in areal depth, ordering by shield Z/A --- that would catch the
change being wired to the wrong thing. A change that makes a known gap better
flips its `#[ignore]`d target green and re-pins the band; a change that makes it
worse fails.

Reference data is as welcome as code. Every comparison in @sec-validation rests
on runs of another code that someone had to make, at statistics someone had to
check; three of those references were themselves wrong (@sec-val-references), and
the corrections were as valuable as any transport fix. A result that disagrees
with SRTC, with its geometry, environment, detector convention and statistics
stated, is a contribution whether or not it comes with a fix.
