#!/usr/bin/env python3
"""Overlay SRTC 1D / 3D vs OLTARIS transported proton spectra.

Reads the per-depth `overlay_*gcm2.csv` files written by

    srtc compare-oltaris --emit-3d --output <dir>

and draws a small-multiples grid (one panel per Al depth) of transported proton
flux vs energy, log-log, with one curve per source. This is the diagnostic view
for where SRTC 1D, SRTC 3D and OLTARIS diverge.

Usage:
    python scripts/plot_oltaris_spectra.py tests/comparisons/oltaris/1d
    python scripts/plot_oltaris_spectra.py <dir> --norm      # unit-integral shapes
    python scripts/plot_oltaris_spectra.py <dir> -o spectra.png

Each overlay CSV is tidy/long: source,shield_depth_g_cm2,energy_MeV,
flux_native,flux_unit_norm  (a leading `# srtc_commit=...` provenance line).
"""
from __future__ import annotations

import argparse
import csv
import glob
import math
import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Categorical palette (CVD-safe, fixed order) — one hue per source, never cycled.
SOURCES = [
    ("srtc_1d", "SRTC 1D", "#2a78d6"),   # blue
    ("srtc_3d", "SRTC 3D", "#1baf7a"),   # aqua
    ("oltaris", "OLTARIS", "#eda100"),   # yellow
]
LABEL = {k: lbl for k, lbl, _ in SOURCES}
COLOR = {k: c for k, _, c in SOURCES}
ORDER = [k for k, _, _ in SOURCES]


def read_overlay(path):
    """Return {source: [(energy, native, norm), ...]} for one depth file."""
    out = {}
    with open(path, newline="") as fh:
        rows = (ln for ln in fh if not ln.startswith("#"))
        for r in csv.DictReader(rows):
            try:
                e = float(r["energy_MeV"])
                nat = float(r["flux_native"])
                nrm = float(r["flux_unit_norm"])
            except (KeyError, ValueError):
                continue
            out.setdefault(r["source"], []).append((e, nat, nrm))
    return out


def depth_from_name(path):
    m = re.search(r"overlay_([0-9.]+)gcm2", os.path.basename(path))
    return float(m.group(1)) if m else math.inf


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dir", help="directory of overlay_*gcm2.csv files")
    ap.add_argument("-o", "--out", default=None, help="output PNG (default <dir>/oltaris_spectra.png)")
    ap.add_argument("--norm", action="store_true",
                    help="plot unit-integral shape instead of native flux")
    args = ap.parse_args()

    files = sorted(glob.glob(os.path.join(args.dir, "overlay_*gcm2.csv")),
                   key=depth_from_name)
    if not files:
        raise SystemExit(f"no overlay_*gcm2.csv files in {args.dir}")

    # Each stored point is (energy, native, norm); pick the column to plot.
    val_idx = 2 if args.norm else 1
    ylabel = ("differential flux dΦ/dE (unit-integral shape)" if args.norm
              else "differential flux dΦ/dE (per MeV)")

    n = len(files)
    ncol = min(4, n)
    nrow = math.ceil(n / ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.0 * ncol, 3.1 * nrow),
                             squeeze=False)
    axes_flat = [ax for row in axes for ax in row]

    for ax, path in zip(axes_flat, files):
        data = read_overlay(path)
        depth = depth_from_name(path)
        for src in ORDER:
            pts = [(row[0], row[val_idx]) for row in data.get(src, [])
                   if row[0] > 0 and row[val_idx] > 0]
            if not pts:
                continue
            pts.sort()
            xs = [p[0] for p in pts]
            ys = [p[1] for p in pts]
            ax.plot(xs, ys, "-o", color=COLOR[src], label=LABEL[src],
                    linewidth=1.8, markersize=3.5, markeredgewidth=0)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_title(f"{depth:g} g/cm² Al", fontsize=10)
        ax.grid(True, which="major", alpha=0.18)
        ax.tick_params(labelsize=8)
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)

    for ax in axes_flat[n:]:
        ax.set_visible(False)

    # Shared axis labels + one legend.
    fig.supxlabel("energy (MeV)", fontsize=11)
    fig.supylabel(ylabel, fontsize=11)
    handles = [plt.Line2D([], [], color=c, marker="o", markersize=5,
                          linewidth=1.8, label=lbl) for _, lbl, c in SOURCES]
    fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False,
               fontsize=10, bbox_to_anchor=(0.5, 1.0))
    fig.suptitle("Transported proton spectrum: SRTC 1D / 3D vs OLTARIS (350×350×53° AP9)",
                 y=1.02, fontsize=12)

    out = args.out or os.path.join(args.dir, "oltaris_spectra.png")
    fig.tight_layout(rect=[0.02, 0.02, 1, 0.97])
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
