// Build the srtc.space docs section from the repo's markdown.
//
//   npm --prefix web run build:docs
//
// The repo docs are the single source of truth; this generates styled, deep-linkable
// HTML from them into site/docs/. Never hand-edit site/docs — regenerate.
//
// The docs are written for someone with a source checkout, but everyone reading them
// on the website has only the Docker bundle. So each one goes through an ADAPTATION
// pass that rewrites `cargo run …` into the equivalent `docker compose run … srtc …`
// and replaces the build/install sections with the bundle install. After the pass the
// output is scanned for anything still telling a reader to build from source, and the
// build FAILS if any survives — an instruction the reader cannot follow is worse than
// no instruction, and it would otherwise slip in silently the next time a doc changes.
import { readFileSync, writeFileSync, mkdirSync, existsSync } from "node:fs";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";
import { marked } from "marked";

const HERE = dirname(fileURLToPath(import.meta.url));
const ROOT = join(HERE, "..", "..");
const OUT = join(ROOT, "site", "docs");

// Footer version. Read from downloads.html, which `scripts/publish_release.sh`
// rewrites on every release — hardcoding it here left the generated docs pages
// advertising the previous version alongside the new bundles.
const SITE_VERSION = (() => {
  try {
    const html = readFileSync(new URL("../../site/downloads.html", import.meta.url), "utf8");
    const m = html.match(/v\d+\.\d+\.\d+(?:-[A-Za-z0-9.]+)?/);
    if (m) return m[0];
  } catch {
    /* fall through */
  }
  return "";
})();

const DOCS = [
  {
    slug: "user-manual",
    src: "docs/user-manual.md",
    title: "User manual",
    blurb: "Deck syntax and every card, the command-line reference, spectra, materials, layered stacks, worked examples, and output formats.",
  },
  {
    slug: "viewer-guide",
    src: "docs/VIEWER_GUIDE.md",
    title: "Viewer guide",
    blurb: "The browser GUI end to end: geometry, environment, 1D transport, raytrace, adjoint MC, results, and troubleshooting.",
  },
  {
    slug: "geometry-reference",
    src: "docs/mcnp-geometry.md",
    title: "Geometry reference",
    blurb: "The supported MCNP surface and cell card subset, for hand-writing or reading geometry decks.",
  },
  {
    slug: "input-output",
    src: "docs/input-and-output.md",
    title: "Input & output formats",
    blurb: "File formats going in and coming out, in more detail than the manual's summary.",
  },
  {
    slug: "python",
    src: "docs/python/README.md",
    title: "Python scripting",
    blurb: "Install the package, connect it to SRTC, a first run and three short examples, and every function in one list.",
    python: true,
  },
  {
    slug: "python-guide",
    src: "docs/python/guide.md",
    title: "Python guide",
    blurb: "How the pieces fit together: geometry, CAD models, detectors, spectra, the run functions, results and custom responses.",
    python: true,
  },
  {
    slug: "python-cookbook",
    src: "docs/python/cookbook.md",
    title: "Python examples",
    blurb: "Worked recipes: detector grids, mission totals, damage responses, shield trade studies, beam tests, CAD assemblies, dose maps.",
    python: true,
  },
  {
    slug: "python-reference",
    src: "docs/python/reference.md",
    title: "Python reference",
    blurb: "Every class and function, with its arguments and what it returns.",
    python: true,
  },
  {
    slug: "python-errors",
    src: "docs/python/errors.md",
    title: "Python error codes",
    blurb: "What every error and warning code means, and what to do about it.",
    python: true,
  },
  {
    slug: "python-agents",
    src: "python/src/srtc/GUIDE.md",
    title: "For AI agents",
    blurb: "One page to give to Claude, Codex or another agent that writes SRTC scripts for you.",
    python: true,
  },
];

const REPO_URL = "https://github.com/opensrtc/srtc";

// ---------------------------------------------------------------- adaptation

/** Drop a section by heading text, up to the next heading at the same level. */
function dropSection(md, headingRe) {
  const lines = md.split("\n");
  const out = [];
  let skipping = null;
  for (const line of lines) {
    const m = /^(#{2,4})\s+(.*)$/.exec(line);
    if (m) {
      // Headings are numbered ("3.2 Development runs"); match on the text itself.
      const heading = m[2].replace(/^[\d.]+\s*/, "").trim();
      if (skipping && m[1].length <= skipping) skipping = null;
      if (!skipping && headingRe.test(heading)) {
        skipping = m[1].length;
        continue;
      }
    }
    if (!skipping) out.push(line);
  }
  return out.join("\n");
}

/** Insert markdown right after the document's H1. */
function afterTitle(md, insert) {
  const i = md.indexOf("\n", md.indexOf("# "));
  return md.slice(0, i + 1) + "\n" + insert + "\n" + md.slice(i + 1);
}

const INSTALL_NOTE = `> **Running SRTC from the release bundle.** These docs are written against the
> \`srtc\` command line. In the distributed bundle that command lives inside the
> container, so run it through Compose from the unpacked bundle directory:
>
> \`\`\`bash
> docker compose run --rm -v "$PWD":/io backend srtc --help
> \`\`\`
>
> Files you pass in should sit under the mounted \`/io\`, and that is also where to
> write outputs. On Linux the container runs as an unprivileged user, so add
> \`--user "$(id -u):$(id -g)"\` when writing to a mounted directory or the run fails
> with a permission error creating the output directory:
>
> \`\`\`bash
> docker compose run --rm --user "$(id -u):$(id -g)" -v "$PWD":/io backend \\
>   srtc -i examples/fwd_transport/oltaris_al_si.deck -o /io/out/results.out \\
>      --depth-g-cm2 1.0 --histories 100000 --seed 1
> \`\`\`
>
> The physics libraries are already in place, and the shipped example decks resolve
> against them, so the examples below run as written. See
> [Downloads](../downloads.html) to get the bundle, and the
> [Viewer guide](viewer-guide.html) for the browser GUI, which needs none of this.
`;

/** Swap a section's body for replacement markdown, keeping its heading.
 *  Preferred over deleting: these docs cross-reference their own section numbers
 *  ("see §5.9"), so removing §2 outright would both break the sequence and leave a
 *  conspicuous gap. */
function replaceSection(md, headingRe, body) {
  const lines = md.split("\n");
  const out = [];
  let skipping = null;
  for (const line of lines) {
    const m = /^(#{2,4})\s+(.*)$/.exec(line);
    if (m) {
      const heading = m[2].replace(/^[\d.]+\s*/, "").trim();
      if (skipping && m[1].length <= skipping) skipping = null;
      if (!skipping && headingRe.test(heading)) {
        skipping = m[1].length;
        out.push(line, "", body, "");
        continue;
      }
    }
    if (!skipping) out.push(line);
  }
  return out.join("\n");
}

const BUNDLE_INSTALL = `SRTC is distributed as a self-contained container bundle — see
[Downloads](../downloads.html). Docker is the only prerequisite.

\`\`\`bash
tar xzf srtc-<version>-<arch>.tar.gz
./srtc-<version>-<arch>/install.sh
# -> http://localhost:8080
\`\`\`

That starts the browser GUI and brings the physics libraries with it; nothing else
needs installing. To use the command line described below, run it through Compose
from the unpacked bundle directory:

\`\`\`bash
docker compose run --rm -v "$PWD":/io backend srtc --help
\`\`\``;

function adapt(md, slug) {
  // Build/install instructions assume a source tree; the reader has a bundle. Keep
  // the section, swap its contents, so the numbering the doc refers to still holds.
  md = replaceSection(md, /^Installation and build$/i, BUNDLE_INSTALL);
  if (slug === "viewer-guide") md = replaceSection(md, /^Running the viewer$/i, BUNDLE_INSTALL);
  md = dropSection(md, /^(Requirements|Linux server bootstrap|Build|Verify the build)$/i);
  md = dropSection(md, /^Development runs$/i);

  md = md
    // `cargo run --bin srtc --` and friends -> the containerised equivalent
    .replace(/cargo run\s+--features\s+\S+\s+--\s+/g, "docker compose run --rm backend srtc ")
    .replace(/cargo run\s+--bin\s+srtc\s+--\s+/g, "docker compose run --rm backend srtc ")
    .replace(/cargo run\s+--\s+/g, "docker compose run --rm backend srtc ")
    .replace(/cargo run\s+--bin\s+srtc\b/g, "docker compose run --rm backend srtc")
    // built binaries -> the one on PATH inside the image
    .replace(/\.\/target\/release\/srtc\b/g, "srtc")
    .replace(/target\/release\/srtc\b/g, "srtc")
    // host data dir -> the mounted library
    .replace(/data\/processed\/jendl-5/g, "/data/jendl-5")
    .replace(/`data\/processed\/`/g, "`/data/jendl-5`")
    // leftover build lines inside fenced blocks
    .replace(/^\s*cargo (build|test)[^\n]*\n/gm, "")
    // Prose that describes where the physics libraries come from. In the bundle they
    // are already built and mounted, so "built by cargo build" is both wrong and
    // unactionable for this reader.
    .replace(/\(built by `cargo build`[^)]*\)/g, "(shipped inside the bundle)")
    .replace(/\(built by `\.\/scripts\/fetch_physics_data\.sh`;[^)]*\)/g, "(shipped inside the bundle)")
    .replace(/Built automatically by `cargo build`[\s\S]*?(?=Data sources and refresh)/g,
             "Shipped inside the release bundle, already built. ")
    .replace(/`cargo build` output: see `data\/README\.md`\.[\s\S]*?skip regeneration\./g, "")
    .replace(/^.*During development you can use `cargo run`.*$/gm, "");

  return afterTitle(md, INSTALL_NOTE);
}

const PYTHON_INSTALL = `You need Python 3.10 or newer, git, and SRTC itself installed from
[Downloads](../downloads.html).

\`\`\`bash
pip install "srtc[pandas] @ git+${REPO_URL}@${SITE_VERSION || "main"}#subdirectory=python"
\`\`\`

\`[pandas]\` is optional: it gives result tables as DataFrames. The package is not on
PyPI. The examples read spectra from the repository; get them with the example scripts from
[GitHub](${REPO_URL}/tree/main/examples/python), or use your own.`;

/** The Python pages: the package runs on the reader's machine and drives the bundle's
 *  image, so none of the \`docker compose run\` rewriting above applies. */
function adaptPython(md, slug) {
  if (slug === "python") {
    md = replaceSection(md, /^Install$/, PYTHON_INSTALL);
    // Every reader has the bundle: lead with it and drop the source-checkout route.
    const bundle = md.indexOf("**With the Docker release bundle**");
    const from = md.indexOf("**From a source checkout**");
    if (bundle < from || from < 0) throw new Error("docs/python/README.md: connection text has moved");
    md = md.slice(0, from) + md.slice(bundle);
    md = md.replace(/^\| \[`examples\/python.*$\n/m, "");
    // The list of everything, from the generated reference.
    const ref = readFileSync(join(ROOT, "docs/python/reference.md"), "utf8");
    const list = /^## At a glance\n([\s\S]*?)(?=^## )/m.exec(ref);
    if (!list) throw new Error("docs/python/reference.md: no \"At a glance\" section");
    const table = list[1].replace(/\]\(#/g, "](reference.md#");
    md = md.replace(/^## For AI agents/m, () => `## Every function and class\n${table}\n## For AI agents`);
  }
  if (slug === "python-cookbook")
    md = md.replace(
      /run it from the repository root:\n\n```bash[\s\S]*?```/,
      () => `run it from a copy of the [repository](${REPO_URL}):\n\n` +
        "```bash\ngit clone " + REPO_URL + "\ncd srtc\npython examples/python/01_detector_grid.py\n```",
    );
  if (slug === "python-guide")
    md = md.replace(/\(`cargo build --release -p srtc-cad`,\s*or `SRTC_CAD_BIN`\)/,
                    "(set `SRTC_CAD_BIN` to it; it is built from source)");
  md = md.replace(/srtc-backend:v\d[\w.-]*/g, `srtc-backend:${SITE_VERSION || "<version>"}`);
  return md;
}

/** Links between the source files -> the page on this site, or the file on GitHub. */
function relink(md, src) {
  return md.replace(/\]\(([^)#\s]+)(#[^)\s]*)?\)/g, (whole, target, hash = "") => {
    if (/^(https?:|mailto:|(\.\.\/)?[\w-]+\.html)/.test(target)) return whole;
    const file = join(dirname(src), target);
    const doc = DOCS.find((d) => d.src === file);
    if (doc) return `](${doc.slug}.html${hash})`;
    if (!existsSync(join(ROOT, file))) throw new Error(`${src}: link to ${target}, which does not exist`);
    return `](${REPO_URL}/${target.endsWith("/") ? "tree" : "blob"}/main/${file}${hash})`;
  });
}

/** Anything still pointing the reader at a source-only workflow. */
function sourceOnlyLeftovers(md) {
  const hits = [];
  md.split("\n").forEach((line, i) => {
    if (/\bcargo\b|bootstrap_linux\.sh|git clone/.test(line)) hits.push(`${i + 1}: ${line.trim()}`);
  });
  return hits;
}

// ------------------------------------------------------------------ rendering

const esc = (s) =>
  s
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;")
    .replace(/'/g, "&#39;");

// Text with every tag removed. One pass of the tag pattern is not enough: removing
// the inner tag of `<scr<b>ipt>` leaves a new one behind, so repeat until nothing
// changes, then drop any angle bracket that is left over.
function stripTags(html) {
  let out = html;
  for (;;) {
    const next = out.replace(/<[^>]*>/g, "");
    if (next === out) break;
    out = next;
  }
  return out.replace(/[<>]/g, "");
}

function slugify(text) {
  return text
    .toLowerCase()
    .replace(/`/g, "")
    .replace(/[^\w\s-]/g, "")
    .trim()
    .replace(/\s+/g, "-");
}

/** Render with anchored headings, collecting a table of contents as we go. */
function render(md) {
  const toc = [];
  const seen = new Map();
  const renderer = new marked.Renderer();
  renderer.heading = function ({ tokens, depth }) {
    const text = this.parser.parseInline(tokens);
    const plain = stripTags(text);
    let id = slugify(plain) || `s${toc.length}`;
    if (seen.has(id)) {
      // GitHub's numbering, so an in-page link works in both places.
      const n = seen.get(id);
      seen.set(id, n + 1);
      id = `${id}-${n}`;
    } else seen.set(id, 1);
    if (depth === 2 || depth === 3) toc.push({ depth, id, text: plain });
    return `<h${depth} id="${id}"><a class="anchor" href="#${id}">${text}</a></h${depth}>\n`;
  };
  // Wide tables must scroll inside their own box rather than widening the page.
  renderer.table = function (token) {
    const base = marked.Renderer.prototype.table.call(this, token);
    return `<div class="table-scroll">${base}</div>`;
  };
  const html = marked.parse(md, { renderer, mangle: false, headerIds: false, gfm: true });
  return { html, toc };
}

function page({ title, blurb, html, toc, slug }) {
  const links = (docs) =>
    docs
      .map((d) => `<a class="${d.slug === slug ? "on" : ""}" href="${d.slug}.html">${esc(d.title)}</a>`)
      .join("\n        ");
  const nav = links(DOCS.filter((d) => !d.python));
  const pythonNav = links(DOCS.filter((d) => d.python));
  const tocHtml = toc
    .map((t) => `<a class="lvl${t.depth}" href="#${t.id}">${esc(t.text)}</a>`)
    .join("\n        ");
  return `<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>${esc(title)} — SRTC docs</title>
<meta name="description" content="${esc(blurb)}">
<link rel="stylesheet" href="../style.css">
<link rel="icon" href="../satellite.svg" type="image/svg+xml">
</head>
<body>

<header class="top">
  <div class="wrap nav">
    <a class="brand" href="../index.html">SRTC<span>.space</span></a>
    <nav>
      <a href="../index.html">Overview</a>
      <a href="../physics.html">Physics</a>
      <a href="index.html" aria-current="page">Docs</a>
      <a href="../downloads.html">Downloads</a>
      <a href="../admin.html">Shared installs</a>
    </nav>
  </div>
</header>

<div class="wrap docs-layout">
  <aside class="docs-side">
    <div class="docs-side-sec">Documentation</div>
    <div class="docs-nav">
        ${nav}
    </div>
    <div class="docs-side-sec">Python</div>
    <div class="docs-nav">
        ${pythonNav}
    </div>
    ${toc.length ? `<div class="docs-side-sec">On this page</div>\n    <div class="docs-toc">\n        ${tocHtml}\n    </div>` : ""}
  </aside>

  <main class="docs-main">
    ${html}
  </main>
</div>

<footer>
  <div class="wrap">
    <span>SRTC — Space Radiation Transport Code</span>
    <span class="ver">${SITE_VERSION}</span>
  </div>
</footer>

</body>
</html>
`;
}

function indexPage(entries) {
  const cards = (docs) => docs
    .map(
      (d) => `      <a class="card doc-card" href="${d.slug}.html">
        <h3>${esc(d.title)}</h3>
        <p>${esc(d.blurb)}</p>
      </a>`,
    )
    .join("\n");
  return `<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Documentation — SRTC</title>
<meta name="description" content="SRTC documentation: user manual, viewer guide, geometry reference, input/output formats, and Python scripting.">
<link rel="stylesheet" href="../style.css">
<link rel="icon" href="../satellite.svg" type="image/svg+xml">
</head>
<body>

<header class="top">
  <div class="wrap nav">
    <a class="brand" href="../index.html">SRTC<span>.space</span></a>
    <nav>
      <a href="../index.html">Overview</a>
      <a href="../physics.html">Physics</a>
      <a href="index.html" aria-current="page">Docs</a>
      <a href="../downloads.html">Downloads</a>
      <a href="../admin.html">Shared installs</a>
    </nav>
  </div>
</header>

<main class="wrap">
  <section>
    <h2 style="font-size:1.9rem">Documentation</h2>
    <p class="sub">
      Everything shipped with SRTC, written for the release bundle. New here? The
      <a href="viewer-guide.html">viewer guide</a> walks through the browser GUI, which
      is the quickest way to a first result; the <a href="user-manual.html">user
      manual</a> is the reference for decks and the command line.
    </p>
    <div class="cards">
${cards(entries.filter((d) => !d.python))}
    </div>
  </section>

  <section id="python">
    <h2>Python scripting</h2>
    <p class="sub">
      Build geometry, place detectors, run any of the transport methods and work with the
      results from a script. A scripted run gives the same numbers as the same run made by
      hand.
    </p>
    <div class="cards">
${cards(entries.filter((d) => d.python))}
    </div>
  </section>
</main>

<footer>
  <div class="wrap">
    <span>SRTC — Space Radiation Transport Code</span>
    <span class="ver">${SITE_VERSION}</span>
  </div>
</footer>

</body>
</html>
`;
}

// ---------------------------------------------------------------------- main

mkdirSync(OUT, { recursive: true });
const built = [];
let leftovers = 0;

for (const doc of DOCS) {
  const src = join(ROOT, doc.src);
  if (!existsSync(src)) {
    console.error(`  MISSING ${doc.src} — skipped`);
    continue;
  }
  const text = readFileSync(src, "utf8");
  const adapted = relink(doc.python ? adaptPython(text, doc.slug) : adapt(text, doc.slug), doc.src);

  // A clone is how the example scripts are had; nothing is built from it.
  const stragglers = sourceOnlyLeftovers(
    doc.python ? adapted.replaceAll(`git clone ${REPO_URL}`, "") : adapted,
  );
  if (stragglers.length) {
    leftovers += stragglers.length;
    console.error(`\n  ${doc.src}: ${stragglers.length} source-only reference(s) survived adaptation:`);
    for (const s of stragglers.slice(0, 10)) console.error(`      ${s}`);
  }

  const { html, toc } = render(adapted);
  writeFileSync(join(OUT, `${doc.slug}.html`), page({ ...doc, html, toc }));
  built.push(doc);
  console.log(`  ${doc.slug}.html  (${toc.length} sections, ${(html.length / 1024).toFixed(0)} KB)`);
}

// Agents read plain text better than a page: the guide as Markdown, and the
// index file (llmstxt.org) that points them to it.
const guide = readFileSync(join(ROOT, "python/src/srtc/GUIDE.md"), "utf8");
writeFileSync(join(OUT, "python-agents.md"), guide.replace(/srtc-backend:v\d[\w.-]*/g, `srtc-backend:${SITE_VERSION || "<version>"}`));
writeFileSync(join(OUT, "..", "llms.txt"), [
  "# SRTC", "",
  "> Space Radiation Transport Code: dose inside spacecraft, scripted from Python.", "",
  "- [Guide for AI agents](https://srtc.space/docs/python-agents.md): start here to write a script",
  ...built.map((d) => `- [${d.title}](https://srtc.space/docs/${d.slug}.html): ${d.blurb}`), "",
].join("\n"));

writeFileSync(join(OUT, "index.html"), indexPage(built));
console.log(`  index.html  (${built.length} docs)`);

if (leftovers) {
  console.error(
    `\nFAILED: ${leftovers} source-only reference(s) remain. Website readers have only\n` +
      `the Docker bundle, so an instruction to build from source is one they cannot\n` +
      `follow. Extend the adaptation rules in web/tools/build-docs.mjs.`,
  );
  process.exit(1);
}
console.log("docs built");
