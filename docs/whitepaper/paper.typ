#import "template.typ": srtc-paper, caveat

#show: srtc-paper.with(
  title: "SRTC: Monte Carlo radiation transport for spacecraft shielding analysis",
  subtitle: "Forward and adjoint transport, shared geometry, and a published validation status",
  authors: ("Jeffrey Clemens",),
  version: "DRAFT",
  date: datetime.today().display("[day] [month repr:long] [year]"),
  abstract: [
    TODO. Written last, per the plan: the abstract is the hardest paragraph in
    the document and cannot be written before the sections it summarises.
  ],
)

#include "sections/01-motivation.typ"
#include "sections/02-capability.typ"
#include "sections/03-physics.typ"
#include "sections/04-validation.typ"
#include "sections/05-limitations.typ"
#include "sections/06-performance.typ"
#include "sections/07-licensing.typ"
#include "sections/08-roadmap.typ"
#include "sections/99-appendices.typ"
