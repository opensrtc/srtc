#!/usr/bin/env python3
"""SRTC 3D forward vs PHITS: secondary emission angle vs energy from a lead target.

Two beams onto a 5 cm lead cylinder, with 3 cm low-density (1e-5 g/cm3) detector
cubes on a 25 cm arc at 0/15/30/60/90/135 deg from the beam axis:

  * 1 GeV protons  -> secondary NEUTRONS. The intranuclear cascade is sharply
    forward-peaked and gets more so with neutron energy; the evaporation
    component (a few MeV) is nearly isotropic. A code that emits secondaries
    isotropically shows a FLAT angular distribution with no energy dependence.
  * 100 MeV electrons -> BREMSSTRAHLUNG photons, forward within ~1/gamma.

Reports the angular distribution normalised to 0 deg, split into a low- and a
high-energy band, because the discriminating signal is the ENERGY DEPENDENCE of
the anisotropy, not the anisotropy alone.
"""
import json, os, sys

ANGLES = [0, 15, 30, 60, 90, 135]

def phits_flux(species, angle, e_lo=None, e_hi=None):
    """Integrated flux over [e_lo, e_hi] MeV from a PHITS T-Track file."""
    path = f"trk_{species}_{angle}deg.out"
    if not os.path.exists(path):
        return None
    total, in_data = 0.0, False
    for line in open(path):
        s = line.strip()
        if s.startswith("#  e-lower"):
            in_data = True
            continue
        if not in_data or s.startswith("#") or not s:
            continue
        p = s.split()
        if len(p) < 3:
            continue
        try:
            lo, hi, v = float(p[0]), float(p[1]), float(p[2])
        except ValueError:
            continue
        mid = (lo * hi) ** 0.5
        if e_lo is not None and mid < e_lo:
            continue
        if e_hi is not None and mid >= e_hi:
            continue
        total += v * (hi - lo)     # unit=2 is per MeV
    return total

def srtc_flux(tally, species, angle, e_lo=None, e_hi=None):
    g = tally["groups"]
    sizes = [("electron", g["n_electron"]), ("photon", g["n_photon"]),
             ("proton", g["n_hadron"]), ("neutron", g["n_neutron"])]
    off = 0
    span = None
    for name, n in sizes:
        if name == species:
            span = (off, off + n)
        off += n
    det = next((d for d in tally["detectors"] if d["detector_name"] == f"det_{angle}deg"), None)
    if det is None or span is None:
        return None
    lo, hi = span
    energies = g["energy_mev"][lo:hi]
    flux = det["flux"][lo:hi]
    return sum(v for e, v in zip(energies, flux)
               if (e_lo is None or e >= e_lo) and (e_hi is None or e < e_hi))

def table(title, tally, species, bands):
    print(f"\n=== {title}")
    for label, lo, hi in bands:
        s = [srtc_flux(tally, species, a, lo, hi) for a in ANGLES]
        p = [phits_flux(species, a, lo, hi) for a in ANGLES]
        if not s or s[0] in (None, 0) or p[0] in (None, 0):
            print(f"  {label}: missing data"); continue
        print(f"  {label} — flux relative to 0 deg")
        print("    " + "".join(f"{a:>10}" for a in ANGLES) + "   (deg)")
        print("    " + "".join(f"{v/s[0]:10.3f}" for v in s) + "   SRTC 3D")
        print("    " + "".join(f"{v/p[0]:10.3f}" for v in p) + "   PHITS")
        f2b = lambda x: x[-1] / x[0] if x[0] else float("nan")
        print(f"    front/back (135deg / 0deg):  SRTC {f2b(s):.3f}   PHITS {f2b(p):.3f}")

if __name__ == "__main__":
    if os.path.exists("srtc_proton.json"):
        t = json.load(open("srtc_proton.json"))
        table("1 GeV proton on lead -> secondary NEUTRONS", t, "neutron",
              [("evaporation band (1-10 MeV)", 1.0, 10.0),
               ("cascade band (>100 MeV)", 100.0, None),
               ("all energies", None, None)])
    if os.path.exists("srtc_electron.json"):
        t = json.load(open("srtc_electron.json"))
        table("100 MeV electron on lead -> BREMSSTRAHLUNG photons", t, "photon",
              [("soft (<1 MeV)", None, 1.0),
               ("hard (>10 MeV)", 10.0, None),
               ("all energies", None, None)])
