// Parsing + validation for an uploaded proton/electron spectrum file.
//
// The Environment tab used to parse an upload silently: split on `,` or tab,
// keep whatever rows produced two finite numbers, drop everything else without
// a word. A space-delimited export (common from OLTARIS/SPENVIS text dumps) then
// yielded ZERO points and looked like an empty file, and a file whose values
// were an integral flux (or a per-second rate) was silently used as if it were
// SRTC's native differential per-day fluence.
//
// So the upload is now a two-step: parse here, show the user what came out and
// what convention it will be read under (`SpectrumImportDialog`), and only then
// commit it to `App`'s source state. `spectrumUnits.ts` still owns the actual
// unit conversion — this module only decides which numbers made it in.
import type { SpectrumPoint } from "./api";
import { MEV_PER_UNIT } from "./spectrumUnits";
import type { EnergyUnit, SpectrumForm, SpectrumQuantity, SpectrumTimeUnit } from "./spectrumUnits";

export type Delimiter = "auto" | "comma" | "tab" | "space" | "semicolon" | "whitespace";

/// Concrete (non-`auto`) delimiters, and how each splits one line.
const SPLITTERS: Record<Exclude<Delimiter, "auto">, RegExp> = {
  comma: /,/,
  tab: /\t/,
  space: / +/,
  semicolon: /;/,
  // Anything whitespace-ish, collapsing runs — what a fixed-width FORTRAN-style
  // column dump needs, where columns are separated by a variable number of spaces.
  whitespace: /\s+/,
};

export const DELIMITER_LABELS: Record<Delimiter, string> = {
  auto: "Auto-detect",
  comma: "Comma  ( , )",
  tab: "Tab",
  space: "Space",
  semicolon: "Semicolon  ( ; )",
  whitespace: "Any whitespace",
};

/// Split one line into trimmed fields, dropping surrounding quotes (CSV
/// exporters quote numeric cells often enough to matter) and empty leading
/// fields left by indented columns.
export function splitFields(line: string, delimiter: Exclude<Delimiter, "auto">): string[] {
  return line
    .split(SPLITTERS[delimiter])
    .map((f) => f.trim().replace(/^"(.*)"$/, "$1").trim())
    .filter((f, i, all) => f.length > 0 || (i > 0 && i < all.length - 1));
}

/// A line that can't be data no matter the delimiter: blank, or a comment in any
/// of the conventions these files arrive in (`#`, `!`, `%`, `C ` FORTRAN cards).
function isCommentLine(line: string): boolean {
  const t = line.trim();
  return t.length === 0 || /^[#!%*]/.test(t) || /^C(\s|$)/.test(t);
}

/// Pick the delimiter that yields the most usable (energy, value) rows; ties go
/// to the earlier entry in this list, which puts the unambiguous single-character
/// separators ahead of whitespace-collapsing.
export function sniffDelimiter(text: string): Exclude<Delimiter, "auto"> {
  const candidates: Exclude<Delimiter, "auto">[] = [
    "comma",
    "tab",
    "semicolon",
    "whitespace",
    "space",
  ];
  let best: Exclude<Delimiter, "auto"> = "comma";
  let bestCount = -1;
  for (const d of candidates) {
    const count = parseSpectrumFile(text, d).points.length;
    if (count > bestCount) {
      best = d;
      bestCount = count;
    }
  }
  return best;
}

export interface SkippedRow {
  /// 1-based line number in the uploaded file.
  line: number;
  text: string;
  reason: string;
}

export interface ParsedSpectrumFile {
  points: SpectrumPoint[];
  /// The delimiter actually used (`auto` resolved).
  delimiter: Exclude<Delimiter, "auto">;
  /// Lines that looked like headers/comments — expected, not a problem.
  commentLines: number;
  /// Lines that looked like data but did not parse. Capped at MAX_SKIPPED so a
  /// wholly mis-delimited 10k-row file does not build a 10k-entry array.
  skipped: SkippedRow[];
  /// Total count of skipped rows (`skipped` itself is truncated).
  skippedCount: number;
  totalLines: number;
}

const MAX_SKIPPED = 12;

/// Parse a two-column `energy, value` file under one delimiter. Rows whose first
/// two fields are both finite numbers become points; everything else is either a
/// comment (counted) or a skipped row (reported).
export function parseSpectrumFile(text: string, delimiter: Delimiter): ParsedSpectrumFile {
  const resolved: Exclude<Delimiter, "auto"> =
    delimiter === "auto" ? sniffDelimiter(text) : delimiter;
  const lines = text.split(/\r?\n/);
  const points: SpectrumPoint[] = [];
  const skipped: SkippedRow[] = [];
  let skippedCount = 0;
  let commentLines = 0;

  lines.forEach((line, i) => {
    if (isCommentLine(line)) {
      if (line.trim().length > 0) commentLines++;
      return;
    }
    const fields = splitFields(line, resolved);
    const note = (reason: string) => {
      skippedCount++;
      if (skipped.length < MAX_SKIPPED) skipped.push({ line: i + 1, text: line.trim(), reason });
    };
    if (fields.length < 2) {
      note(`only ${fields.length} column${fields.length === 1 ? "" : "s"} under this delimiter`);
      return;
    }
    // An empty cell (`1.0,,2.0`) must not read as Number("") === 0.
    const num = (f: string) => (f.length === 0 ? NaN : Number(f));
    const e = num(fields[0]);
    const v = num(fields[1]);
    if (!Number.isFinite(e) || !Number.isFinite(v)) {
      // A header row (`Energy,Flux`) is the overwhelmingly common case here and
      // is not worth alarming anyone about.
      if (fields.every((f) => !Number.isFinite(num(f)))) commentLines++;
      else note("non-numeric energy or value");
      return;
    }
    if (!(e > 0)) {
      note("energy must be > 0 (log-log transport has no bin at or below zero)");
      return;
    }
    points.push({ energy_mev: e, value: v });
  });

  return {
    points,
    delimiter: resolved,
    commentLines,
    skipped,
    skippedCount,
    totalLines: lines.length,
  };
}

export interface SpectrumIssues {
  /// Blocking — the file cannot be used as a source spectrum as parsed.
  errors: string[];
  /// Non-blocking, but usually means the wrong delimiter or the wrong
  /// quantity/form was selected.
  warnings: string[];
}

/// Check a parsed file against what the transport stack requires, plus the
/// consistency checks that catch a mis-declared convention (an integral spectrum
/// read as differential rises with energy; a differential one read as integral
/// does not fall).
export function validateSpectrum(
  parsed: ParsedSpectrumFile,
  quantity: SpectrumQuantity,
  form: SpectrumForm,
  energyUnit: EnergyUnit = "MeV",
): SpectrumIssues {
  const errors: string[] = [];
  const warnings: string[] = [];
  const mev = MEV_PER_UNIT[energyUnit];
  const pts = parsed.points
    .map((p) => ({ energy_mev: p.energy_mev * mev, value: p.value }))
    .sort((a, b) => a.energy_mev - b.energy_mev);

  if (pts.length === 0) {
    errors.push(
      "no (energy, value) rows parsed — check the delimiter; every line was a comment, " +
        "a header, or had fewer than two numeric columns",
    );
  } else if (pts.length < 2) {
    errors.push(
      `only 1 point parsed — a source spectrum needs at least 2 so it can be integrated ` +
        `over energy (check the delimiter)`,
    );
  }
  if (pts.length > 0 && !pts.some((p) => p.value > 0)) {
    errors.push("every value is zero or negative — nothing would be transported");
  }
  if (form === "integral" && pts.length < 2) {
    errors.push("integral form needs at least 2 energy points to differentiate");
  }

  const negatives = pts.filter((p) => p.value < 0).length;
  if (negatives > 0) {
    warnings.push(
      `${negatives} row${negatives === 1 ? " has a" : "s have"} negative flux — kept as-is, ` +
        `but a negative source term is almost always a parse or column mix-up`,
    );
  }
  if (parsed.skippedCount > 0) {
    warnings.push(
      `${parsed.skippedCount} line${parsed.skippedCount === 1 ? "" : "s"} skipped ` +
        `(see below) — if that is most of the file, the delimiter is wrong`,
    );
  }
  const duplicates = pts.filter((p, i) => i > 0 && p.energy_mev === pts[i - 1].energy_mev).length;
  if (duplicates > 0) {
    warnings.push(
      `${duplicates} duplicate energ${duplicates === 1 ? "y" : "ies"} — the later value wins ` +
        `wherever the spectrum is interpolated`,
    );
  }

  if (pts.length >= 2) {
    const lo = pts[0].energy_mev;
    const hi = pts[pts.length - 1].energy_mev;
    if (hi < 0.05) {
      warnings.push(
        `energies span ${lo.toExponential(2)}–${hi.toExponential(2)} MeV — very low for a ` +
          `space environment; check the energy unit (column 1 is being read as ${energyUnit})`,
      );
    } else if (lo > 1.0e5) {
      warnings.push(
        `energies start at ${lo.toExponential(2)} MeV — check the energy unit ` +
          `(column 1 is being read as ${energyUnit})`,
      );
    }

    // Monotonicity check against the declared form. Integral flux above E must
    // fall with E; a differential spectrum over this range essentially always
    // falls too, but not by definition, so only the integral case is asserted.
    const positive = pts.filter((p) => p.value > 0);
    if (form === "integral" && positive.length >= 2) {
      const rises = positive.filter((p, i) => i > 0 && p.value > positive[i - 1].value * 1.001);
      if (rises.length > positive.length / 4) {
        warnings.push(
          `values RISE with energy over ${rises.length} of ${positive.length - 1} intervals, ` +
            `but "integral" means fluence ABOVE each energy, which must fall — this file ` +
            `looks differential`,
        );
      }
    }
    if (form === "differential" && positive.length >= 4) {
      const falls = positive.filter((p, i) => i > 0 && p.value < positive[i - 1].value);
      // A near-perfectly monotone fall spanning many decades is what an integral
      // table looks like; a differential one usually has structure (peaks, a
      // trapped-belt shoulder, a spectral break).
      const decades = Math.log10(positive[positive.length - 1].value / positive[0].value);
      if (falls.length === positive.length - 1 && decades < -6) {
        warnings.push(
          `values fall monotonically by ${(-decades).toFixed(1)} decades — check this is a ` +
            `differential (per-MeV) spectrum and not an integral flux above each energy`,
        );
      }
    }
  }

  if (quantity === "flux") {
    warnings.push(
      "declared a FLUX (rate): values are scaled to SRTC's per-day convention using the " +
        "time base set here; when every source of a run is a flux, results are the total over " +
        "the mission duration with the rate (rad/day) beside each dose",
    );
  }

  return { errors, warnings };
}

/// A one-line human summary of what was parsed, for the dialog header and the
/// Environment tab's source row.
export function parseSummary(parsed: ParsedSpectrumFile, energyUnit: EnergyUnit = "MeV"): string {
  if (parsed.points.length === 0) return "0 points";
  const sorted = [...parsed.points].sort((a, b) => a.energy_mev - b.energy_mev);
  const lo = sorted[0].energy_mev;
  const hi = sorted[sorted.length - 1].energy_mev;
  return `${parsed.points.length} points, ${lo.toExponential(2)}–${hi.toExponential(2)} ${energyUnit}`;
}

/// What a spectrum file says about its own units, read from its header and
/// comment lines (and, failing those, its name).
///
/// Every field is optional: only what the file actually states is set, and the
/// import dialog falls back to the source's current setting for the rest. Each
/// detection is paired with the text it was read from, so the user can see why
/// a control was set and overrule it.
export interface DetectedUnits {
  quantity?: SpectrumQuantity;
  form?: SpectrumForm;
  timeUnit?: SpectrumTimeUnit;
  energyUnit?: EnergyUnit;
  /// One line per detection: what was concluded, and from what.
  evidence: string[];
  /// Things the header says that SRTC does not convert, or that are unclear.
  warnings: string[];
}

const ENERGY_NAMES: Record<string, EnergyUnit> = { ev: "eV", kev: "keV", mev: "MeV", gev: "GeV" };

/// Time bases as they appear in a unit expression: "/s", "per second", "s-1",
/// "s^-1". The word boundary after the unit is what keeps "/sr" (per steradian)
/// from reading as "/s".
const TIME_PATTERNS: [SpectrumTimeUnit, string][] = [
  ["seconds", "s|sec|secs|second|seconds"],
  ["minutes", "min|mins|minute|minutes"],
  ["hours", "h|hr|hrs|hour|hours"],
  ["days", "d|day|days"],
  ["months", "mo|month|months"],
  ["years", "y|yr|yrs|year|years"],
];

/// Lower-case, with the typographic variants a unit string arrives in folded to
/// plain ASCII: "cm⁻² s⁻¹", "cm−2", "cm**-2", "cm^-2" all become "cm-2".
function foldUnits(text: string): string {
  return text
    .toLowerCase()
    .replace(/[⁻−–]/g, "-")
    .replace(/¹/g, "1")
    .replace(/²/g, "2")
    .replace(/\*\*/g, "")
    .replace(/\^/g, "")
    .replace(/\{|\}|\$|\\/g, "");
}

function timeUnitsIn(text: string): SpectrumTimeUnit[] {
  return TIME_PATTERNS.filter(([, names]) =>
    new RegExp(`(?:/|\\bper\\s+)\\s*(?:${names})\\b|\\b(?:${names})\\s*-1\\b`).test(text),
  ).map(([unit]) => unit);
}

function perEnergyUnitsIn(text: string): EnergyUnit[] {
  const found = new Set<EnergyUnit>();
  for (const m of text.matchAll(/(?:\/|\bper\s+)\s*(ev|kev|mev|gev)\b|\b(ev|kev|mev|gev)\s*-1\b/g)) {
    found.add(ENERGY_NAMES[m[1] ?? m[2]]);
  }
  return [...found];
}

function energyUnitsIn(text: string): EnergyUnit[] {
  const found = new Set<EnergyUnit>();
  for (const m of text.matchAll(/\b(ev|kev|mev|gev)\b/g)) found.add(ENERGY_NAMES[m[1]]);
  return [...found];
}

const quote = (t: string) => `"${t.length > 70 ? t.slice(0, 70) + "…" : t}"`;

/// Read a file's stated units. Looks at the header and comment lines in the
/// first 60 lines; the column header row (the last non-numeric row that splits
/// into two or more fields) is trusted over free-text comments, since a comment
/// may describe some other quantity.
export function detectSpectrumUnits(
  text: string,
  fileName = "",
  delimiter: Delimiter = "auto",
): DetectedUnits {
  const resolved = delimiter === "auto" ? sniffDelimiter(text) : delimiter;
  const out: DetectedUnits = { evidence: [], warnings: [] };
  const headers: string[] = [];
  let columns: string[] | null = null;
  let sawData = false;
  for (const raw of text.replace(/^\uFEFF/, "").split(/\r?\n/).slice(0, 60)) {
    const line = raw.trim();
    if (line.length === 0) continue;
    const comment = isCommentLine(line);
    const body = comment ? line.replace(/^(?:[#!%*]+|C\s)\s*/, "") : line;
    const fields = splitFields(body, resolved);
    const numeric = fields.length >= 2 && fields.slice(0, 2).every((f) => f !== "" && Number.isFinite(Number(f)));
    if (numeric && !comment) {
      sawData = true;
      continue;
    }
    headers.push(body);
    // The column header is the row just above the data, so later rows win
    // until the first data row is seen.
    if (!sawData && fields.length >= 2) columns = fields;
  }

  const all = foldUnits(headers.join("\n"));
  const energyHead = columns ? foldUnits(columns[0]) : "";
  const valueHead = columns ? foldUnits(columns.slice(1).join(" ")) : "";
  const valueShown = columns ? columns.slice(1).join(" ").replace(/"/g, "").trim() : "";
  const name = foldUnits(fileName);

  // Time base, which also decides flux against fluence.
  let times = timeUnitsIn(valueHead);
  let timeFrom = valueShown;
  if (times.length === 0) {
    times = timeUnitsIn(all);
    timeFrom = headers.find((h) => timeUnitsIn(foldUnits(h)).length > 0) ?? "";
  }
  if (times.length === 1) {
    out.quantity = "flux";
    out.timeUnit = times[0];
    out.evidence.push(`flux, per ${times[0].replace(/s$/, "")}: a time base in ${quote(timeFrom)}`);
  } else if (times.length > 1) {
    out.warnings.push(
      `the header names more than one time base (${times.join(", ")}); the time base was not set from it`,
    );
  }
  if (out.quantity === undefined) {
    const said = (t: string) =>
      /\bfluence\b/.test(t) ? "fluence" : /\bflux\b/.test(t) ? "flux" : undefined;
    const word = said(valueHead) ?? said(all);
    const fromName = word === undefined ? said(name.replace(/[_.-]/g, " ")) : undefined;
    const q = word ?? fromName;
    if (q === "fluence") {
      out.quantity = "fluence";
      out.evidence.push(
        fromName ? `fluence: the file name says so` : `fluence: the header says so and gives no time base`,
      );
    } else if (q === "flux") {
      out.quantity = "flux";
      out.evidence.push(fromName ? `flux: the file name says so` : `flux: the header says so`);
      out.warnings.push(
        "the file says flux but states no time base; set what the values are a count per",
      );
    }
  }

  // Differential or integral.
  const perEnergy = perEnergyUnitsIn(valueHead).length > 0 ? perEnergyUnitsIn(valueHead) : perEnergyUnitsIn(all);
  const integralWord = (t: string) => /\bintegral\b|>\s*=?\s*e\b|\(\s*>/.test(t);
  const differentialWord = (t: string) => /\bdifferential\b/.test(t);
  if (integralWord(valueHead) || (!differentialWord(valueHead) && perEnergy.length === 0 && integralWord(all))) {
    out.form = "integral";
    out.evidence.push("integral: the header says integral, or above an energy");
  } else if (differentialWord(valueHead) || differentialWord(all)) {
    out.form = "differential";
    out.evidence.push("differential: the header says so");
  } else if (perEnergy.length > 0) {
    out.form = "differential";
    out.evidence.push(`differential: the values are per ${perEnergy[0]}`);
  } else {
    const n = name.replace(/[_.-]/g, " ");
    if (/\bintegral\b/.test(n)) {
      out.form = "integral";
      out.evidence.push("integral: the file name says so");
    } else if (/\b(differential|diff)\b/.test(n)) {
      out.form = "differential";
      out.evidence.push("differential: the file name says so");
    }
  }

  // Energy unit: the energy column's own header first, then the "per energy"
  // of the values, then a single unit named anywhere in the header.
  const inColumn = energyUnitsIn(energyHead.replace(/(ev|kev|mev|gev)\s*\/\s*(n|u|nuc|nucleon)\b/g, "$1"));
  const anywhere = energyUnitsIn(all);
  if (inColumn.length === 1) {
    out.energyUnit = inColumn[0];
    out.evidence.push(`energy in ${inColumn[0]}: the energy column is headed ${quote(columns![0])}`);
  } else if (perEnergy.length === 1) {
    out.energyUnit = perEnergy[0];
    out.evidence.push(`energy in ${perEnergy[0]}: the values are per ${perEnergy[0]}`);
  } else if (anywhere.length === 1) {
    out.energyUnit = anywhere[0];
    out.evidence.push(`energy in ${anywhere[0]}: the only energy unit the header names`);
  }
  if (out.energyUnit && perEnergy.length === 1 && perEnergy[0] !== out.energyUnit) {
    out.warnings.push(
      `the energy column is in ${out.energyUnit} but the values are per ${perEnergy[0]}; ` +
        `SRTC applies one energy unit to both, so convert one of them before loading`,
    );
  }
  if (/(ev|kev|mev|gev)\s*\/\s*(n|u|nuc|nucleon)\b/.test(all)) {
    out.warnings.push(
      "the header gives energy per nucleon; a proton or electron spectrum is read as total energy",
    );
  }

  if (/(?:\/|\bper\s+)\s*sr\b|\bsr\s*-1\b|\bsteradian/.test(all)) {
    out.warnings.push(
      "the header says per steradian; SRTC reads an omnidirectional value, which for an " +
        "isotropic field is 4π times the per-steradian one, and does not apply that factor",
    );
  }
  if (/(?:^|[^a-z])m\s*-2\b|\/\s*m2\b/.test(all)) {
    out.warnings.push(
      "the header says per m²; SRTC reads per cm² and does not convert (a per-m² value is 10⁴ too large)",
    );
  }
  return out;
}
