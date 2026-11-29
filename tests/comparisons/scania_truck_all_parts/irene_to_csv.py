#!/usr/bin/env python3
"""Convert an IRENE (AE9/AP9) 1PtDiff export to a two-column SRTC spectrum CSV.

Mirrors `parse_irene_fluence` (src/validation/shield2dose.rs) exactly — energy
grid from the `Energy levels (MeV):` header, values from the LAST data row with
the four leading datetime/position columns dropped, non-positive entries removed
— so the raytrace leg (which reads a CSV via `SPECTRUM … FILE=`) and the adjoint
leg (which reads the IRENE file directly via `detector-report --source`) fold
numerically identical spectra.

Usage:
    python3 irene_to_csv.py in.AE9.output_mean_fluenceIntv.txt out.csv
"""

import pathlib
import sys


def parse_header_numbers(text, marker):
    for line in text.splitlines():
        if marker in line:
            tail = line.split(marker, 1)[1]
            return [float(t) for t in tail.split()]
    raise SystemExit(f"missing header {marker!r}")


def last_data_values(text):
    last = None
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        try:
            last = [float(t) for t in line.split(",")]
        except ValueError:
            continue
    if last is None:
        raise SystemExit("no data rows")
    return last


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    src, dst = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
    text = src.read_text()
    energies = parse_header_numbers(text, "Energy levels (MeV):")
    values = last_data_values(text)[4:4 + len(energies)]

    rows = [(e, v) for e, v in zip(energies, values) if e > 0.0 and v > 0.0]
    dst.parent.mkdir(parents=True, exist_ok=True)
    with dst.open("w") as fh:
        fh.write(f"#Energy (MeV),Fluence (per cm2 per MeV) — from {src.name}\n")
        for e, v in rows:
            fh.write(f"{e:.6g},{v:.6e}\n")
    print(f"wrote {dst} ({len(rows)} points, "
          f"{rows[0][0]:g}–{rows[-1][0]:g} MeV)", file=sys.stderr)


if __name__ == "__main__":
    main()
