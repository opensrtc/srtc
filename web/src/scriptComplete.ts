// What the script editor offers while typing, worked out from the text alone.
//
// Nothing here runs the script. The names come from two places: the srtc
// package as the server's Python describes it (`/api/script/api`), and a light
// reading of the script itself: which names are imports, and which were assigned
// from a call whose result type the package states (`geo = srtc.Geometry()`,
// `result = srtc.adjoint(...)`). That is enough for `geo.` and `result.` to list
// the right methods; anything it cannot follow simply offers nothing.

export type ApiKind = "class" | "function" | "method" | "property" | "module" | "variable";

export interface ApiEntry {
  kind: ApiKind;
  /** How it is called, `(a, b=1)`; empty for what is not called. */
  sig: string;
  /** The stated result type, as text. For a class, its own name. */
  returns: string | null;
  /** First paragraph of its help. */
  doc: string;
  members?: Record<string, ApiEntry>;
}

export interface PackageApi {
  version?: string | null;
  members: Record<string, ApiEntry>;
  /** Why the package could not be read, when it could not. */
  problem?: string;
}

/** One offered completion, independent of the editor that shows it. */
export interface Offer {
  label: string;
  kind: ApiKind | "keyword" | "text";
  /** Shown beside the label: the call signature or what kind of name it is. */
  detail?: string;
  /** Shown in the side box. */
  info?: string;
  /** Inserted instead of the label. */
  apply?: string;
}

export interface Offers {
  /** How many characters before the cursor the offers replace. */
  replace: number;
  offers: Offer[];
}

const IDENT = "[A-Za-z_][A-Za-z0-9_]*";

/** The package's class a type text names: `Body`, `"Body | None"`. Null for
 *  anything else, a list or tuple of them included. */
export function classOf(api: PackageApi, type: string | null | undefined): ApiEntry | null {
  if (!type) return null;
  const t = type.replace(/["']/g, "").trim();
  const m = new RegExp(`^(?:srtc\\.)?(${IDENT})(?:\\s*\\|\\s*None)?$`).exec(t);
  const entry = m ? api.members[m[1]] : undefined;
  return entry?.kind === "class" ? entry : null;
}

/** What `entry` is once it has been evaluated: a property or variable of a
 *  class type stands for that class. */
function settle(api: PackageApi, entry: ApiEntry): ApiEntry {
  if (entry.kind === "property" || entry.kind === "variable") return classOf(api, entry.returns) ?? entry;
  return entry;
}

/** Follow `a.b.c` from the names in scope. */
export function resolveChain(parts: string[], scope: Map<string, ApiEntry>, api: PackageApi): ApiEntry | null {
  const first = scope.get(parts[0]);
  if (!first) return null;
  let at: ApiEntry = first;
  for (const part of parts.slice(1)) {
    const next: ApiEntry | undefined = settle(api, at).members?.[part];
    if (!next) return null;
    at = next;
  }
  return at;
}

/** The names a script binds to something of the package: its imports, and
 *  variables assigned from a class, a call or an attribute whose type is known.
 *  Read top to bottom, so a later line can build on an earlier one. */
export function scriptScope(code: string, api: PackageApi): Map<string, ApiEntry> {
  const scope = new Map<string, ApiEntry>();
  const root: ApiEntry = { kind: "module", sig: "", returns: null, doc: "The srtc package.", members: api.members };
  const moduleAt = (path: string): ApiEntry | null => {
    const parts = path.split(".");
    if (parts[0] !== "srtc") return null;
    let at: ApiEntry = root;
    for (const p of parts.slice(1)) {
      const next = at.members?.[p];
      if (!next) return null;
      at = next;
    }
    return at;
  };
  const importRe = new RegExp(`^\\s*import\\s+(srtc(?:\\.${IDENT})*)(?:\\s+as\\s+(${IDENT}))?\\s*$`);
  const fromRe = new RegExp(`^\\s*from\\s+(srtc(?:\\.${IDENT})*)\\s+import\\s+\\(?([^)#]*)\\)?`);
  const assignRe = new RegExp(`^\\s*(${IDENT})\\s*(?::[^=]+)?=\\s*(${IDENT}(?:\\.${IDENT})*)\\s*(\\()?`);
  for (const line of code.split("\n")) {
    let m = importRe.exec(line);
    if (m) {
      const mod = moduleAt(m[1]);
      if (mod && m[2]) scope.set(m[2], mod);
      else if (mod) scope.set("srtc", root);
      continue;
    }
    m = fromRe.exec(line);
    if (m) {
      const mod = moduleAt(m[1]);
      if (!mod) continue;
      for (const item of m[2].split(",")) {
        const [name, , alias] = item.trim().split(/\s+/);
        const entry = name ? mod.members?.[name] : undefined;
        if (entry) scope.set(alias ?? name, entry);
      }
      continue;
    }
    m = assignRe.exec(line);
    if (m) {
      const value = resolveChain(m[2].split("."), scope, api);
      let bound: ApiEntry | null = null;
      if (value && m[3]) {
        // A call: a class makes one of itself, anything else gives what it says.
        bound = value.kind === "class" ? value : classOf(api, value.returns);
      } else if (value) {
        bound = value.kind === "function" || value.kind === "method" ? value : settle(api, value);
      }
      if (bound) scope.set(m[1], bound);
      // Rebound to something unknown: stop offering the old type's names.
      else scope.delete(m[1]);
    }
  }
  return scope;
}

function offerFor(name: string, entry: ApiEntry): Offer {
  const called = entry.kind === "class" || entry.kind === "function" || entry.kind === "method";
  const detail = called ? entry.sig : entry.returns ?? (entry.kind === "module" ? "module" : undefined);
  const head = called ? `${name}${entry.sig}${entry.returns && entry.kind !== "class" ? ` -> ${entry.returns}` : ""}` : "";
  return {
    label: name,
    kind: entry.kind,
    detail: detail && detail.length > 60 ? detail.slice(0, 57) + "…" : detail,
    info: [head, entry.doc].filter(Boolean).join("\n\n") || undefined,
  };
}

/** The parameter names of a call signature, `(a, b: int = 1, *, c=None)`. */
export function parameterNames(sig: string): string[] {
  const inner = sig.trim().replace(/^\(/, "").replace(/\)$/, "");
  const names: string[] = [];
  let depth = 0;
  let quote: string | null = null;
  let piece = "";
  const push = () => {
    const m = new RegExp(`^\\s*(${IDENT})`).exec(piece);
    if (m) names.push(m[1]);
    piece = "";
  };
  for (const ch of inner) {
    if (quote) {
      if (ch === quote) quote = null;
    } else if (ch === "'" || ch === '"') quote = ch;
    else if ("([{".includes(ch)) depth += 1;
    else if (")]}".includes(ch)) depth -= 1;
    else if (ch === "," && depth === 0) {
      push();
      continue;
    }
    piece += ch;
  }
  push();
  return names;
}

/** The call the cursor is inside, if its opening bracket is in `before`: the
 *  dotted name called and the argument text typed so far. */
function enclosingCall(before: string): { chain: string; args: string } | null {
  let depth = 0;
  let quote: string | null = null;
  // Walk back to the unmatched "(". Strings are skipped roughly: good enough for
  // a line or two of arguments, and a miss only means no offer.
  for (let i = before.length - 1; i >= 0 && before.length - i < 2000; i -= 1) {
    const ch = before[i];
    if (quote) {
      if (ch === quote) quote = null;
      continue;
    }
    if (ch === '"' || ch === "'") quote = ch;
    else if (")]}".includes(ch)) depth += 1;
    else if ("[{".includes(ch)) {
      if (depth === 0) return null;
      depth -= 1;
    } else if (ch === "(") {
      if (depth > 0) {
        depth -= 1;
        continue;
      }
      const m = new RegExp(`(${IDENT}(?:\\.${IDENT})*)\\s*$`).exec(before.slice(0, i));
      return m ? { chain: m[1], args: before.slice(i + 1) } : null;
    }
  }
  return null;
}

/** What to offer for the text before the cursor, given the whole script. */
export function completionsAt(before: string, code: string, api: PackageApi): Offers | null {
  const scope = scriptScope(code, api);

  // After a dot: the members of what stands before it.
  const dotted = new RegExp(`(${IDENT}(?:\\.${IDENT})*)\\.(${IDENT})?$`).exec(before);
  if (dotted) {
    const owner = resolveChain(dotted[1].split("."), scope, api);
    const members = owner && settle(api, owner).members;
    if (!members) return null;
    return {
      replace: (dotted[2] ?? "").length,
      offers: Object.entries(members)
        .sort(([a], [b]) => a.localeCompare(b))
        .map(([name, entry]) => offerFor(name, entry)),
    };
  }

  const word = new RegExp(`(${IDENT})?$`).exec(before)?.[1] ?? "";
  const offers: Offer[] = [];

  // At the start of an argument: the keywords the call takes.
  const call = enclosingCall(before);
  if (call && /(^|,)\s*[A-Za-z_0-9]*$/.test(call.args)) {
    const target = resolveChain(call.chain.split("."), scope, api);
    if (target && target.sig) {
      const given = new Set([...call.args.matchAll(new RegExp(`(${IDENT})\\s*=(?!=)`, "g"))].map((m) => m[1]));
      for (const name of parameterNames(target.sig)) {
        if (!given.has(name)) offers.push({ label: `${name}=`, kind: "keyword", detail: `argument of ${call.chain}` });
      }
    }
  }

  // A bare name: what the script has bound from the package.
  if (word) {
    for (const [name, entry] of scope) {
      if (name !== word) offers.push(offerFor(name, entry));
    }
  }
  return offers.length ? { replace: word.length, offers } : null;
}

/** The names of the viewer's session a script is likely to quote. */
export interface SessionNames {
  materials: { slug: string; name: string }[];
  detectors: string[];
  parts: string[];
}

/** Variables the server sets for a script. */
export const SCRIPT_ENV: Record<string, string> = {
  SRTC_VIEWER_DECK: "the open model, as a deck file (when included)",
  SRTC_REPO: "the SRTC source checkout",
  SRTC_BIN: "the srtc engine",
  SRTC_DATA_DIR: "the physics library",
  SRTC_CAD_BIN: "the CAD importer",
  SRTC_USER_MATERIALS_DIR: "your custom materials",
};

/** What to offer inside a string literal. `typed` is the text between the
 *  opening quote and the cursor, `lead` the code before the quote. */
export function stringOffers(typed: string, lead: string, names: SessionNames): Offers | null {
  if (/environ(\.get)?\s*[[(]\s*$/.test(lead) || /getenv\s*\(\s*$/.test(lead)) {
    return {
      replace: typed.length,
      offers: Object.entries(SCRIPT_ENV).map(([label, detail]) => ({ label, kind: "text", detail })),
    };
  }
  // A path or a sentence is not a name.
  if (!typed || /[\s/\\]/.test(typed)) return null;
  const seen = new Set<string>();
  const offers: Offer[] = [];
  const add = (label: string, detail: string) => {
    if (!label || seen.has(label)) return;
    seen.add(label);
    offers.push({ label, kind: "text", detail });
  };
  names.detectors.forEach((d) => add(d, "detector in the open model"));
  names.parts.forEach((p) => add(p, "part in the open model"));
  names.materials.forEach((m) => add(m.slug, `material: ${m.name}`));
  return offers.length ? { replace: typed.length, offers } : null;
}
