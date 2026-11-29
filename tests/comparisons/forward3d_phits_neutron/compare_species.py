#!/usr/bin/env python3
"""Species-resolved SRTC-vs-PHITS cell-flux comparison.

100 MeV NEUTRON pencil beam into a thick Fe sphere (r = 10 cm, ~4 mfp) with a Si
scoring sphere at its centre — thick enough for the (n,xn) cascade to develop, so
the neutron flux is sensitive to the multiplicity nu that the proton-beam case
does not exercise.

PHITS gives one [T-Track] per species in [1/cm^2/MeV/source]; SRTC's tally.json
carries the flat 600-group flux plus the block structure, so the per-species
totals are the block sums. Both are per source proton, so they compare directly
with no normalization step.
"""
import json, sys

def read_phits(path):
    """(total flux [1/cm^2/source], [(e_lo, e_hi, dflux)]) from a T-Track file."""
    rows, in_data = [], False
    for line in open(path):
        s = line.strip()
        if s.startswith("#  e-lower"):
            in_data = True
            continue
        if not in_data or s.startswith("#") or not s:
            continue
        parts = s.split()
        if len(parts) < 3:
            continue
        try:
            lo, hi, val = float(parts[0]), float(parts[1]), float(parts[2])
        except ValueError:
            continue
        rows.append((lo, hi, val))
    total = sum(v * (hi - lo) for lo, hi, v in rows)   # unit=2 is per MeV
    return total, rows

def srtc_by_species(tally_path):
    t = json.load(open(tally_path))
    det = t["detectors"][0]
    flux = det["flux"]
    g = t["groups"]
    ne, ng = g["n_electron"], g["n_photon"]
    nh, nn = g["n_hadron"], g["n_neutron"]
    off = 0
    out = {}
    for name, n in (("electron", ne), ("photon", ng), ("proton", nh), ("neutron", nn)):
        out[name] = sum(flux[off:off + n])
        off += n
    return out, det

srtc, det = srtc_by_species("srtc_tally.json")
print("100 MeV neutron pencil -> Fe sphere r=10 cm -> Si sphere r=1 cm at centre")
print("Cell flux in the Si sphere, per source neutron [1/cm^2/source]\n")
print(f"{'species':10} {'PHITS':>12} {'SRTC':>12} {'SRTC/PHITS':>11}")
print("-" * 48)
for sp in ("proton", "neutron", "photon", "electron"):
    ph, _ = read_phits(f"track_si_{sp}.out")
    sr = srtc[sp]
    ratio = f"{sr/ph:.3f}" if ph > 0 else "n/a"
    print(f"{sp:10} {ph:12.4e} {sr:12.4e} {ratio:>11}")
print()
print(f"SRTC detector volume {det['region_volume_cm3']:.5f} cm^3 "
      f"(PHITS used 4.18879), mass {det['region_mass_g']:.4f} g")
print(f"SRTC total dose {det['dose']:.4e} MeV/g/source")
