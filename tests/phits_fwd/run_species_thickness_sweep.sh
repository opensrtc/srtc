#!/usr/bin/env bash
# Four-species Al sphere radius sweep: PHITS vs SRTC exit spectra.
#
# Energies (monoenergetic isotropic point source at sphere center):
#   electron  5 MeV   — validated default; coupled e-γ in Al
#   proton   10 MeV   — scoring-smoke energy; moderate Al stopping
#   photon    1 MeV   — typical γ shielding benchmark
#   neutron  14 MeV   — fast-neutron reference (DT-like)
#
# Radii [cm]: 0.1, 0.3, 0.5, 1.0, 2.0, 5.0 (DEFAULT_RADII_CM)
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
# shellcheck source=/dev/null
source scripts/phits_env.sh

export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$ROOT/target}"
cargo build --release --features geometry_3d -p srtc-rs

OUT_BASE="tests/comparisons/sphere_exit_spectrum/03_species_thickness_sweep"
SRTC_HIST="${SRTC_HISTORIES:-5000}"
PHITS_MAXCAS="${PHITS_MAXCAS:-5000}"
JOBS="${JOBS:-80}"

echo "=== All species × radius sweep (24 cases, JOBS=${JOBS}) ==="
"$ROOT/target/release/srtc" compare-sphere-exit-spectrum --jobs "$JOBS" \
  --species-thickness-sweep \
  --srtc-histories "$SRTC_HIST" \
  --phits-maxcas "$PHITS_MAXCAS" \
  --output "$OUT_BASE"

python3 <<'PY'
"""Merge per-species sweep CSVs and write combined summary."""
from __future__ import annotations

import csv
import math
from pathlib import Path

OUT = Path("tests/comparisons/sphere_exit_spectrum/03_species_thickness_sweep")
SWEEPS = [
    ("electron_5MeV", "al_electron_5mev"),
    ("proton_10MeV", "al_proton_10mev"),
    ("photon_1MeV", "al_photon_1mev"),
    ("neutron_14MeV", "al_neutron_14mev"),
]

rows: list[dict[str, str]] = []
for tag, sub in SWEEPS:
    csv_path = OUT / sub / "sphere_exit_radius_sweep.csv"
    if not csv_path.is_file():
        print(f"skip missing {csv_path}")
        continue
    with csv_path.open(newline="") as f:
        for row in csv.DictReader(f):
            row = dict(row)
            row["sweep"] = tag
            rows.append(row)

if not rows:
    raise SystemExit("no sweep rows found")

all_csv = OUT / "species_thickness_sweep_all.csv"
fieldnames = ["sweep"] + [k for k in rows[0].keys() if k != "sweep"]
with all_csv.open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)

def fnum(x: str) -> float:
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")

outliers: list[tuple[float, str, str, str, str, float]] = []
for row in rows:
    if row.get("species") not in ("electron", "photon", "proton", "neutron"):
        continue
    pj, sj = fnum(row.get("phits_current_per_src", "nan")), fnum(row.get("srtc_current_per_src", "nan"))
    if not (math.isfinite(pj) and math.isfinite(sj) and pj != 0):
        continue
    rel = 100.0 * (sj - pj) / pj
    outliers.append((abs(rel), row["sweep"], row.get("radius_cm", ""), row["species"], "rel_J", rel))
outliers.sort(reverse=True)

md = OUT / "species_thickness_sweep_summary.md"
lines = [
    "# Species × thickness sweep: PHITS vs SRTC\n",
    "\n**Geometry:** isotropic point source at center of solid Al sphere. **Radii:** 0.1–5 cm. **Histories:** 5000/case.\n",
    "\n**Energies:** e⁻ 5 MeV | p 10 MeV | γ 1 MeV | n 14 MeV\n",
    "\n## Primary comparison\n\n",
    "| Sweep | R [cm] | species | PHITS J | SRTC J | ΔJ% | PHITS E_peak | SRTC E_peak | escape PHITS | escape SRTC | L2% |\n",
    "|-------|--------|---------|---------|--------|-----|--------------|-------------|--------------|-------------|-----|\n",
]
for row in rows:
    if row.get("species") not in ("electron", "photon", "proton", "neutron"):
        continue
    pj, sj = fnum(row.get("phits_current_per_src", "nan")), fnum(row.get("srtc_current_per_src", "nan"))
    rel = 100.0 * (sj - pj) / pj if math.isfinite(pj) and pj != 0 else float("nan")
    ep, es = row.get("phits_peak_energy_mev", ""), row.get("srtc_peak_energy_mev", "")
    l2 = row.get("spectrum_l2_rel_pct", "NaN")
    lines.append(
        f"| {row['sweep']} | {row.get('radius_cm','')} | {row['species']} | "
        f"{pj:.4e} | {sj:.4e} | {rel:.0f} | {ep} | {es} | "
        f"{fnum(row.get('escape_phits','nan')):.4f} | {fnum(row.get('escape_srtc','nan')):.4f} | {l2} |\n"
    )
lines.append("\n## Top 10 largest |ΔJ%|\n\n")
lines.append("| Rank | Case | R | species | rel diff % |\n|------|------|---|---------|------------|\n")
for i, (_, sw, r, sp, _, rel) in enumerate(outliers[:10], 1):
    lines.append(f"| {i} | {sw} | {r} cm | {sp} | {rel:+.0f}% |\n")
md.write_text("".join(lines))
print(f"Wrote {all_csv} and {md} ({len(rows)} rows)")
PY

echo "=== Done: ${OUT_BASE} ==="
