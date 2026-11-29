#!/usr/bin/env python3
"""Exploratory NIEL (displacement damage) calculator from first principles.

Computes the COULOMB-ELASTIC part of NIEL(E) [MeV·cm²/g] for protons and
electrons on any element or compound, following the Akkerman et al. (2001)
formalism (Radiat. Phys. Chem. 62, 301) that FASTRAD/OMERE-class tools and
SR-NIEL implement:

    NIEL(E) = (N_A/A) ∫_{2·T_d}^{T_max}  T · Q(T) · (dσ/dT)  dT

  - dσ/dT: screened relativistic Rutherford (Wentzel–Molière screening) with
    the McKinley–Feshbach Mott correction; for electrons the same MFM form
    with electron kinematics (Akkerman Eq. 7–9).
  - Q(T): Lindhard–Robinson partition function (Akkerman Eq. 4–6), general
    two-species k_L, so light-ion/heavy-recoil partitions are also available
    for the future nuclear-inelastic term.
  - T_min = 2·T_d per Akkerman (T_d: 21 eV Si, 10 eV GaAs).

Validated against Akkerman 2001 Fig. 1 (electrons in Si) and Fig. 4 /
Summers 1993 (protons in Si) — see docs/NIEL_EXPLORATION.md for the numbers
and the known deviations (low-energy screening model, missing nuclear term).

The NUCLEAR elastic+inelastic contribution (dominant for protons above
~30–50 MeV) is NOT computed here; the exploration doc shows the JENDL-5
MF6 recoil spectra needed for it are already in SRTC's ENDF store.

Usage:
    python3 scripts/niel_prototype.py             # validation tables
    python3 scripts/niel_prototype.py Si p 10     # one value: element p|e E_MeV
"""
import math
import sys

E2 = 1.43996        # e² [MeV·fm]
HBARC = 197.327     # ħc [MeV·fm]
MP = 938.272        # proton mass [MeV]
ME = 0.510999       # electron mass [MeV]
AMU = 931.494       # 1 u [MeV]
NA = 6.02214076e23
A0_FM = 52917.7     # Bohr radius [fm]
RE_FM = 2.81794     # classical electron radius [fm]
FM2_TO_CM2 = 1e-26
ALPHA = 1.0 / 137.036

# Z, A, T_d [eV] (displacement threshold; 21 eV Si / 10 eV GaAs per Akkerman;
# 25 eV is a common generic default for metals)
ELEMENTS = {
    "C": (6, 12.011, 25.0),
    "N": (7, 14.007, 25.0),
    "O": (8, 15.999, 25.0),
    "Al": (13, 26.982, 25.0),
    "Si": (14, 28.0855, 21.0),
    "P": (15, 30.974, 25.0),
    "Ga": (31, 69.723, 10.0),
    "Ge": (32, 72.63, 21.0),
    "As": (33, 74.922, 10.0),
    "In": (49, 114.82, 10.0),
}


def lindhard_partition(T_mev, z1, a1, z2, a2):
    """Robinson form of the Lindhard partition Q(T): fraction of a recoil's
    kinetic energy T that produces displacements. (z1,a1) = recoil species,
    (z2,a2) = lattice. Akkerman Eq. 4–6 (general two-species k_L)."""
    T_ev = T_mev * 1e6
    # Lindhard reduced energy for (recoil z1,a1) in lattice (z2,a2)
    el = 30.724 * z1 * z2 * math.sqrt(z1 ** (2 / 3) + z2 ** (2 / 3)) * (a1 + a2) / a2
    eps = T_ev / el
    kl = (
        0.0794
        * z2 ** (2 / 3)
        * z1 ** 0.5
        * (a1 + a2) ** 1.5
        / ((z1 ** (2 / 3) + z2 ** (2 / 3)) ** 0.75 * a1 ** 1.5 * a2 ** 0.5)
    )
    g = eps + 0.40244 * eps ** 0.75 + 3.4008 * eps ** (1 / 6)
    return 1.0 / (1.0 + kl * g)


def tmax_mev(E, m1, M2):
    """Relativistic maximum energy transfer to a free target of rest mass M2."""
    return (2.0 * M2 * (E * E + 2.0 * m1 * E)) / ((m1 + M2) ** 2 + 2.0 * M2 * E)


def _niel_integral(E, m1, z1proj, Z2, A2, Td_ev, amp_fm2_mev2, As, n=6000):
    """Common ∫ T·Q·dσ/dT dT for dσ/dT = amp·[Mott]/(T + A_s·T_max)²
    (both the proton screened-Rutherford and electron MFM forms reduce to
    this; `amp_fm2_mev2` has units fm²·MeV²·... such that amp/T² is fm²/MeV)."""
    M2 = A2 * AMU
    Tmax = tmax_mev(E, m1, M2)
    Tmin = 2.0 * Td_ev * 1e-6
    if Tmax <= Tmin:
        return 0.0
    Etot = E + m1
    pc2 = E * (E + 2.0 * m1)
    beta2 = pc2 / Etot ** 2
    beta = math.sqrt(beta2)
    lo, hi = math.log(Tmin), math.log(Tmax)
    s = 0.0
    for i in range(n):
        u0 = lo + (hi - lo) * i / n
        u1 = lo + (hi - lo) * (i + 1) / n
        T = math.exp(0.5 * (u0 + u1))
        dT = math.exp(u1) - math.exp(u0)
        x = T / Tmax
        mott = 1.0 - beta2 * x + math.pi * ALPHA * z1proj * Z2 * beta * (math.sqrt(x) - x)
        dsig = amp_fm2_mev2 * max(mott, 0.0) / (T + As * Tmax) ** 2  # fm²/MeV
        # recoil species = lattice atom (elastic)
        s += T * lindhard_partition(T, Z2, A2, Z2, A2) * dsig * dT
    return (NA / A2) * s * FM2_TO_CM2


def proton_coulomb_niel(E_mev, Z2, A2, Td_ev):
    """Screened relativistic Rutherford, proton projectile."""
    M2 = A2 * AMU
    pc2 = E_mev * (E_mev + 2.0 * MP)
    Etot = E_mev + MP
    beta2 = pc2 / Etot ** 2
    beta = math.sqrt(beta2)
    # Molière screening parameter (Thomas–Fermi radius)
    a_tf = 0.885 * A0_FM * Z2 ** (-1.0 / 3.0)
    As = (HBARC / (2.0 * math.sqrt(pc2) * a_tf)) ** 2 * (
        1.13 + 3.76 * (ALPHA * Z2 / beta) ** 2
    )
    amp = 2.0 * math.pi * (Z2 * E2) ** 2 / (M2 * beta2)  # amp/T² → fm²/MeV
    return _niel_integral(E_mev, MP, 1.0, Z2, A2, Td_ev, amp, As)


def electron_coulomb_niel(E_mev, Z2, A2, Td_ev):
    """McKinley–Feshbach–Mott, electron projectile (Akkerman Eq. 7–9)."""
    M2 = A2 * AMU
    Tmax = tmax_mev(E_mev, ME, M2)
    Etot = E_mev + ME
    pc2 = E_mev * (E_mev + 2.0 * ME)
    beta2 = pc2 / Etot ** 2
    # dσ/dT = π r_e² Z² (1−β²)/β⁴ · Tmax/T²  (× Mott factor in the integral)
    amp = math.pi * RE_FM ** 2 * Z2 ** 2 * (1.0 - beta2) / (beta2 * beta2) * Tmax
    # electron screening is negligible at displacing energies → As = 0
    return _niel_integral(E_mev, ME, 1.0, Z2, A2, Td_ev, amp, 0.0)


def compound_niel(comp, particle, E_mev):
    """Bragg additivity: mass-fraction-weighted elemental NIELs.
    comp = [(element, atom_count), ...]"""
    masses = [(ELEMENTS[el], cnt) for el, cnt in comp]
    total_mass = sum(a * cnt for (z, a, td), cnt in masses)
    out = 0.0
    for (z, a, td), cnt in masses:
        w = a * cnt / total_mass
        f = proton_coulomb_niel if particle == "p" else electron_coulomb_niel
        out += w * f(E_mev, z, a, td)
    return out


def validation_tables():
    print("=" * 72)
    print("Si PROTON — Coulomb-only vs published TOTAL (Summers/Jun anchors)")
    print("  (nuclear term missing here: expect ratio → ~0.4 above 50 MeV,")
    print("   ~1.2–1.6 below 5 MeV where the legacy curves differ from the")
    print("   screened-relativistic treatment — see docs/NIEL_EXPLORATION.md)")
    anchors_p = {
        0.5: 7.0e-2, 1.0: 3.9e-2, 2.0: 2.3e-2, 5.0: 1.1e-2,
        10.0: 6.6e-3, 20.0: 4.0e-3, 50.0: 2.4e-3, 100.0: 1.8e-3,
    }
    z, a, td = ELEMENTS["Si"]
    for E, ref in anchors_p.items():
        c = proton_coulomb_niel(E, z, a, td)
        print(f"  E={E:>6.1f} MeV: coulomb {c:.3e}   published_total {ref:.3e}   ratio {c/ref:.2f}")

    print()
    print("Si ELECTRON — MFM vs Akkerman 2001 Fig. 1 (read off the figure)")
    anchors_e = {0.3: 5e-6, 0.5: 1.3e-5, 1.0: 2.5e-5, 2.0: 4.5e-5, 5.0: 7e-5, 10.0: 1.0e-4}
    for E, ref in anchors_e.items():
        c = electron_coulomb_niel(E, z, a, td)
        print(f"  E={E:>5.1f} MeV: mfm {c:.3e}   akkerman_fig1 ~{ref:.1e}   ratio {c/ref:.2f}")

    print()
    print("GaAs ELECTRON (compound, Td=10 eV) — Akkerman Fig. 1 shows GaAs below Si")
    for E in [0.3, 0.5, 1.0, 2.0, 5.0, 10.0]:
        c = compound_niel([("Ga", 1), ("As", 1)], "e", E)
        print(f"  E={E:>5.1f} MeV: {c:.3e} MeV·cm²/g")


if __name__ == "__main__":
    if len(sys.argv) == 4:
        el, part, e = sys.argv[1], sys.argv[2], float(sys.argv[3])
        z, a, td = ELEMENTS[el]
        f = proton_coulomb_niel if part == "p" else electron_coulomb_niel
        print(f"{f(e, z, a, td):.4e} MeV·cm²/g (Coulomb-elastic only)")
    else:
        validation_tables()
