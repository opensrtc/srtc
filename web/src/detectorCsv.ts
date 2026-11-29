// Standalone detector-list CSV: `name,material,x,y,z`, independent of full
// project save/load — for sharing a detector layout or bulk-editing it in a
// spreadsheet. `material` is a compendium/user-material slug, or blank for
// "unassigned" (falls back to the run-time default, SI).

export interface DetectorCsvRow {
  name: string;
  material: string;
  x: number;
  y: number;
  z: number;
}

export function detectorsToCsv(rows: DetectorCsvRow[]): string {
  const lines = ["name,material,x,y,z"];
  for (const r of rows) {
    lines.push([csvField(r.name), csvField(r.material), r.x, r.y, r.z].join(","));
  }
  return lines.join("\n") + "\n";
}

function csvField(value: string): string {
  return /[",\n]/.test(value) ? `"${value.replace(/"/g, '""')}"` : value;
}

// Minimal RFC4180-ish line splitter: handles quoted fields with embedded
// commas/quotes, which is all `detectorsToCsv` ever produces plus what a
// spreadsheet export typically looks like.
function splitCsvLine(line: string): string[] {
  const out: string[] = [];
  let field = "";
  let inQuotes = false;
  for (let i = 0; i < line.length; i++) {
    const c = line[i];
    if (inQuotes) {
      if (c === '"') {
        if (line[i + 1] === '"') {
          field += '"';
          i++;
        } else {
          inQuotes = false;
        }
      } else {
        field += c;
      }
    } else if (c === '"') {
      inQuotes = true;
    } else if (c === ",") {
      out.push(field);
      field = "";
    } else {
      field += c;
    }
  }
  out.push(field);
  return out;
}

export interface ParsedDetectorCsv {
  rows: DetectorCsvRow[];
  errors: string[];
}

// Parses a `name,material,x,y,z` CSV. Header row (if the first cell isn't
// numeric) is skipped automatically so files with or without a header both work.
export function parseDetectorCsv(text: string): ParsedDetectorCsv {
  const rows: DetectorCsvRow[] = [];
  const errors: string[] = [];
  const lines = text.split(/\r\n|\r|\n/).filter((l) => l.trim().length > 0);
  for (const [i, line] of lines.entries()) {
    const cells = splitCsvLine(line).map((c) => c.trim());
    if (i === 0 && cells.length >= 3 && Number.isNaN(Number(cells[cells.length - 3]))) {
      continue; // header row
    }
    if (cells.length < 5) {
      errors.push(`line ${i + 1}: expected 5 columns (name,material,x,y,z), got ${cells.length}`);
      continue;
    }
    const [name, material, xs, ys, zs] = cells;
    const [x, y, z] = [xs, ys, zs].map(Number);
    if ([x, y, z].some(Number.isNaN)) {
      errors.push(`line ${i + 1}: non-numeric x/y/z`);
      continue;
    }
    rows.push({ name, material, x, y, z });
  }
  return { rows, errors };
}
