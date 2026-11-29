// HTML entry point for the white paper, for review in Google Docs.
//
// Same sections as paper.typ, none of its print styling: the template's custom
// heading and inline-code show rules render as plain blocks in Typst's HTML
// export, so a document imported from that loses its heading outline and its
// code formatting. Built by `./build.sh --html`, which also flattens MathML
// (Docs does not render it) into text with sub/superscripts.

#set document(
  title: "SRTC: Monte Carlo radiation transport for spacecraft shielding analysis",
  author: "Jeffrey Clemens",
)
#set heading(numbering: "1.1")

#html.elem("h1")[SRTC: Monte Carlo radiation transport for spacecraft shielding analysis]

_Forward and adjoint transport, shared geometry, and a published validation
status_

Jeffrey Clemens · DRAFT for review ·
#datetime.today().display("[day] [month repr:long] [year]")

*Abstract.* Not yet written --- per the plan, the abstract is written last.

#include "sections/01-motivation.typ"
#include "sections/02-capability.typ"
#include "sections/03-physics.typ"
#include "sections/04-validation.typ"
#include "sections/05-limitations.typ"
#include "sections/06-performance.typ"
#include "sections/07-licensing.typ"
#include "sections/08-roadmap.typ"
#include "sections/99-appendices.typ"
