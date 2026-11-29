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
import type { SpectrumForm, SpectrumQuantity } from "./spectrumUnits";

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
): SpectrumIssues {
  const errors: string[] = [];
  const warnings: string[] = [];
  const pts = [...parsed.points].sort((a, b) => a.energy_mev - b.energy_mev);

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
          `space environment; if the file is in keV or eV, convert it before loading ` +
          `(SRTC reads column 1 as MeV)`,
      );
    } else if (lo > 1.0e5) {
      warnings.push(
        `energies start at ${lo.toExponential(2)} MeV — if the file is in eV or keV, ` +
          `convert it before loading (SRTC reads column 1 as MeV)`,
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
        "time base below, and results are reported as a rate (rad/day)",
    );
  }

  return { errors, warnings };
}

/// A one-line human summary of what was parsed, for the dialog header and the
/// Environment tab's source row.
export function parseSummary(parsed: ParsedSpectrumFile): string {
  if (parsed.points.length === 0) return "0 points";
  const sorted = [...parsed.points].sort((a, b) => a.energy_mev - b.energy_mev);
  const lo = sorted[0].energy_mev;
  const hi = sorted[sorted.length - 1].energy_mev;
  return `${parsed.points.length} points, ${lo.toExponential(2)}–${hi.toExponential(2)} MeV`;
}
