#!/usr/bin/env python3
"""Write the worst-case geostationary plasma spectra used by the thin-shield
dose reference: `spectra/plasma_geo_electron.txt`, `spectra/plasma_geo_proton.txt`,
and the same tables as CSV for decks and the viewer:
`test_spectrums/geo_worst_case_plasma_{electron,proton}.csv`.

Environment: the worst-case bi-Maxwellian of ECSS-E-ST-10-04C Table 8-1 (the
surface-charging design environment for the outer magnetosphere):

                 density [cm^-3]   temperature [keV]
  electrons  1        0.2               0.4
             2        1.2              27.5
  ions (H+)  1        0.6               0.2
             2        1.3              28.0

Each population is an isotropic Maxwellian. Its omnidirectional differential
flux is n v(E) f(E), with f(E) = 2/sqrt(pi) sqrt(E) (kT)^-3/2 exp(-E/kT) the
Maxwellian energy distribution and v(E) the particle speed (relativistic, which
matters only in the electron tail: 4% at 27.5 keV). The two populations are
summed. Units are the other spectra's: per cm2 per MeV per day.

Tabulated from 1 keV, the transport floor of both codes (docs/PLASMA_SPECTRA.md),
to 0.7 MeV, where the hot population is 1e-10 of its peak. The cold populations
sit almost entirely below 1 keV and are not transported; what the table drops is
printed. 240 log-spaced points, so the file reads the same under log-log
(Geant4 `sphere_dose`) and log-linear (SRTC) interpolation.

Usage: python3 scripts/make_plasma_spectra.py
"""
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
C_CM_S = 2.99792458e10
DAY_S = 86400.0
E_MIN_MEV, E_MAX_MEV, N = 1.0e-3, 0.7, 240

# name -> (rest energy [MeV], [(density cm^-3, kT MeV), ...])
SPECIES = {
    "electron": (0.51099895, [(0.2, 0.4e-3), (1.2, 27.5e-3)]),
    "proton": (938.27208816, [(0.6, 0.2e-3), (1.3, 28.0e-3)]),
}


def speed_cm_s(e_mev, rest_mev):
    gamma = 1.0 + e_mev / rest_mev
    return C_CM_S * math.sqrt(1.0 - 1.0 / gamma**2)


def flux(e_mev, rest_mev, populations):
    """Omnidirectional differential flux [1 / (cm2 MeV day)]."""
    total = 0.0
    for n, kt in populations:
        f = 2.0 / math.sqrt(math.pi) * math.sqrt(e_mev) * kt**-1.5 * math.exp(-e_mev / kt)
        total += n * speed_cm_s(e_mev, rest_mev) * f
    return total * DAY_S


def main():
    for name, (rest, pops) in SPECIES.items():
        grid = [E_MIN_MEV * (E_MAX_MEV / E_MIN_MEV) ** (i / (N - 1)) for i in range(N)]
        path = os.path.join(HERE, "..", "spectra", f"plasma_geo_{name}.txt")
        with open(path, "w") as out:
            out.write(
                "# energy_MeV  flux_per_cm2_MeV_day (omnidirectional differential)\n"
                "# Worst-case GEO bi-Maxwellian plasma, ECSS-E-ST-10-04C Table 8-1; "
                "written by scripts/make_plasma_spectra.py\n"
            )
            for e in grid:
                out.write(f"{e:.6e}\t{flux(e, rest, pops):.6e}\n")
        # The same table as a CSV, the form a deck's `SPECTRUM FILE=` and the
        # viewer's spectrum import read (examples/fwd_transport/geo_plasma_thin_al.deck).
        csv = os.path.join(HERE, "..", "..", "..", "test_spectrums",
                           f"geo_worst_case_plasma_{name}.csv")
        with open(csv, "w") as out:
            out.write('"Energy (MeV)","Flux (1/cm2/MeV/day), worst-case GEO plasma, '
                      'ECSS-E-ST-10-04C Table 8-1"\n')
            for e in grid:
                out.write(f"{e:.6e},{flux(e, rest, pops):.6e}\n")
        # Number flux of each population, and the share the 1 keV floor drops
        # (fine trapezoid in log E from 1 eV).
        for n, kt in pops:
            def integral(lo, hi, m=4000):
                s, prev_e, prev_f = 0.0, None, None
                for i in range(m + 1):
                    e = lo * (hi / lo) ** (i / m)
                    f = flux(e, rest, [(n, kt)])
                    if prev_e is not None:
                        s += 0.5 * (f + prev_f) * (e - prev_e)
                    prev_e, prev_f = e, f
                return s
            whole = integral(1e-6, E_MAX_MEV)
            kept = integral(E_MIN_MEV, E_MAX_MEV)
            print(f"{name} kT={kt * 1e3:g} keV n={n}: {whole:.3e} /cm2/day, "
                  f"{100 * kept / whole:.1f}% above 1 keV")
        print(f"wrote {os.path.normpath(path)}")


if __name__ == "__main__":
    main()
