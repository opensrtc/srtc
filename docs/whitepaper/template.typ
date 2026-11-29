// Typography and page setup for the SRTC white paper.
//
// Kept deliberately plain: a technical report that looks like a technical report
// reads as more trustworthy than one that looks like a brochure. Two things are
// non-default and both earn it -- a wide-ish measure with generous leading,
// because the paper has long tables of numbers, and a monospace face that is
// legible at 9pt, because deck cards and test names appear inline throughout.

#let srtc-paper(
  title: none,
  subtitle: none,
  authors: (),
  version: none,
  date: none,
  abstract: none,
  body,
) = {
  set document(title: title, author: authors)
  set page(
    paper: "a4",
    margin: (x: 2.4cm, top: 2.4cm, bottom: 2.6cm),
    footer: context {
      set text(8pt, fill: luma(40%))
      grid(
        columns: (1fr, auto),
        align: (left, right),
        [SRTC #version], [#counter(page).display("1")],
      )
    },
  )
  set text(font: ("Libertinus Serif", "Noto Serif", "DejaVu Serif"), size: 10.5pt, lang: "en")
  set par(justify: true, leading: 0.68em, spacing: 0.9em)
  show raw.where(block: true): set text(font: ("DejaVu Sans Mono", "Liberation Mono"), size: 9pt)

  // Inline code is mostly `module::test_function_name`, which is one unbreakable
  // token longer than a line can hold -- justification then stretches the whole
  // line to fit it, and a page of that is unreadable. Emit inline raw as text
  // with a zero-width space after each `_` and `::`, so a break is available at
  // the places a reader would naturally split the identifier anyway.
  show raw.where(block: false): it => text(
    font: ("DejaVu Sans Mono", "Liberation Mono"),
    size: 9pt,
    it.text.replace("_", "_\u{200B}").replace("::", "::\u{200B}"),
  )

  set heading(numbering: "1.1")
  show heading.where(level: 1): it => {
    pagebreak(weak: true)
    block(above: 0pt, below: 1.1em)[
      #set text(16pt, weight: "bold")
      #counter(heading).display() #h(0.6em) #it.body
    ]
  }
  show heading.where(level: 2): it => block(above: 1.4em, below: 0.7em)[
    #set text(12pt, weight: "bold")
    #counter(heading).display() #h(0.5em) #it.body
  ]
  show heading.where(level: 3): it => block(above: 1.1em, below: 0.5em)[
    #set text(10.5pt, weight: "bold", style: "italic")
    #it.body
  ]

  // Tables carry most of the quantitative content, so they get a readable
  // default rather than Typst's boxed one.
  set table(
    stroke: (x, y) => (
      top: if y == 0 { 0.7pt } else if y == 1 { 0.5pt } else { 0pt },
      bottom: 0pt,
    ),
    inset: (x: 6pt, y: 4.5pt),
  )
  show table.cell.where(y: 0): strong

  set figure(gap: 0.9em)
  show figure.caption: set text(9pt)

  // Title block
  align(center)[
    #block(text(20pt, weight: "bold", title))
    #if subtitle != none { block(above: 0.6em, text(12pt, fill: luma(30%), subtitle)) }
    #block(above: 1.4em, text(10.5pt)[#authors.join(", ")])
    #block(above: 0.5em, text(9.5pt, fill: luma(40%))[#version #sym.dot.c #date])
  ]

  if abstract != none {
    block(above: 2em, below: 1.6em, width: 100%)[
      #set text(9.8pt)
      #strong[Abstract.] #abstract
    ]
  }

  outline(depth: 2, indent: auto)

  body
}

// A callout for the things the paper must not let a reader miss: a convention
// that changes a number, or a limitation that bounds what may be quoted.
// In the HTML export (paper-html.typ, for import into Google Docs) a caveat
// becomes a <blockquote>, which Docs renders as an indented quote.
#let caveat(body) = context {
  if target() == "html" {
    html.elem("blockquote", body)
  } else {
    block(
      width: 100%,
      inset: (x: 9pt, y: 8pt),
      stroke: (left: 2pt + luma(55%)),
      fill: luma(96%),
      text(9.8pt, body),
    )
  }
}
