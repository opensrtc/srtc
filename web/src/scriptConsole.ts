// Pure helpers of the Script panel, apart from it so they can be tested.

/** The script a new user sees: short, runs as it is, and shows the three things
 *  a script here can lean on (the package, the open model, files it writes). */
export const STARTER_SCRIPT = `# Runs on the machine SRTC is installed on, in a new folder of its own.
# Files written here are listed under the output when the script ends.
import os
from pathlib import Path

import srtc

engine = srtc.default_engine()
print("engine", engine.version, "library", engine.data_dir)

# A 2 mm aluminium box with one detector at its centre.
geo = srtc.Geometry("box")
geo.add(srtc.Box.centered((10, 8, 4)), "aluminum", name="walls")
inside = geo.add(srtc.Box.centered((9.6, 7.6, 3.6)), None, name="interior")
geo.add_detectors([(0.0, 0.0, 0.0)], prefix="centre", inside=inside)

# To use the model open in the viewer instead (tick "include the open model"):
#   geo = srtc.DeckGeometry.from_file(os.environ["SRTC_VIEWER_DECK"])

# The AP9 / AE9 example spectra that come with the source (31.5-day totals).
spectra = Path(os.environ["SRTC_REPO"]) / "geant4" / "sphere_dose" / "spectra"
environment = [
    srtc.Spectrum.from_file(spectra / "ap9_proton.txt", "proton", label="AP9").scaled(1 / 31.5),
    srtc.Spectrum.from_file(spectra / "ae9_electron.txt", "electron", label="AE9").scaled(1 / 31.5),
]

result = srtc.adjoint(geo, environment, histories=20000)
print("dose [rad/day]:", result.dose("rad"))
result.to_csv("dose.csv")
`;

/** `1.2 kB`, `3.4 MB`. */
export function formatBytes(n: number): string {
  if (n < 1000) return `${n} B`;
  const units = ["kB", "MB", "GB", "TB"];
  let v = n / 1000;
  let i = 0;
  while (v >= 1000 && i < units.length - 1) {
    v /= 1000;
    i += 1;
  }
  return `${v < 10 ? v.toFixed(1) : Math.round(v)} ${units[i]}`;
}

const IMAGE_TYPES: Record<string, string> = {
  png: "image/png",
  jpg: "image/jpeg",
  jpeg: "image/jpeg",
  gif: "image/gif",
  svg: "image/svg+xml",
  webp: "image/webp",
};

/** The media type to show a file as a picture with, if it is one. */
export function imageType(name: string): string | null {
  const ext = name.split(".").pop()?.toLowerCase() ?? "";
  return IMAGE_TYPES[ext] ?? null;
}

/** What Tab or Shift+Tab does to the text: indent or outdent the selected lines
 *  by four spaces (a lone caret gets spaces up to the next stop). Returns the new
 *  text and selection. */
export function indentSelection(
  text: string,
  start: number,
  end: number,
  outdent: boolean,
): { text: string; start: number; end: number } {
  if (start === end && !outdent) {
    const col = start - (text.lastIndexOf("\n", start - 1) + 1);
    const pad = " ".repeat(4 - (col % 4));
    return { text: text.slice(0, start) + pad + text.slice(end), start: start + pad.length, end: start + pad.length };
  }
  const first = text.lastIndexOf("\n", start - 1) + 1;
  // A selection that ends at the start of a line does not include that line.
  const last = end > start && text[end - 1] === "\n" ? end - 1 : end;
  const lines = text.slice(first, last).split("\n");
  let dStart = 0;
  let dTotal = 0;
  const out = lines.map((line, i) => {
    let next: string;
    if (outdent) {
      const strip = Math.min(4, line.length - line.trimStart().length, (line.match(/^ */)?.[0].length ?? 0));
      next = line.slice(strip);
    } else {
      next = line.length ? "    " + line : line;
    }
    const d = next.length - line.length;
    if (i === 0) dStart = d;
    dTotal += d;
    return next;
  });
  return {
    text: text.slice(0, first) + out.join("\n") + text.slice(last),
    start: Math.max(first, start + dStart),
    end: end + dTotal,
  };
}
