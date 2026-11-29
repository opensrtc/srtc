# The SRTC white paper

Outline, house style and source-material map: [`../WHITE_PAPER_PLAN.md`](../WHITE_PAPER_PLAN.md).
Read the house style section before writing any of it.

## Build

```bash
./build.sh                       # PDF -> srtc-whitepaper.pdf
./build.sh --watch               # rebuild on save
./build.sh --html                # HTML for review in Google Docs -> srtc-whitepaper.html
```

For review in Google Docs: upload `srtc-whitepaper.html` to Drive, then
right-click it → *Open with* → *Google Docs*. Headings, tables, code and the
caveat boxes (as indented quotes) survive the conversion; maths is flattened to
text with sub/superscripts by `flatten_math.py`, since Docs does not render
MathML. The HTML build uses `paper-html.typ`, which includes the same sections
without the print template.

Needs the Typst CLI (`cargo install typst-cli --locked`). Nothing else — no
LaTeX, no system packages. `build.sh` says so if it is missing.

## Layout

| Path | What |
|---|---|
| `paper.typ` | front matter and the include list; section order lives here |
| `template.typ` | page setup, typography, the `caveat` callout |
| `sections/*.typ` | one file per numbered section |
| `figures/` | figures that are authored here rather than generated |

Figures generated from run output belong with the code that produces them, not
here. Each caption names its regeneration command, so a figure can be rebuilt
rather than trusted — the same rule the site's physics page already follows.

## Two rules for anything quantitative

1. **Every number names its source.** A test name, a committed reference curve,
   or a measurement command. A figure in this paper that cannot be traced back to
   something in the repository is a liability, because the first reader who checks
   will find it.
2. **Every dose ratio names its detector convention and its transport geometry.**
   Point versus volume detector is worth up to 2.5×, and `straight_ahead` versus
   `spherical_4pi` is worth 2.5–3.6× for electrons. A ratio without them is not a
   result. See `../VALIDATION.md`.

## Status

First full draft of §1–5, §7 and §8 (2026-11-25); §6 (performance) is a stub
pending the re-measure-or-cut decision, and the abstract and appendices are not
written. ~35 pages as built. Open items: the export-control position and the
author line (see the plan, "Still open").
