#!/usr/bin/env python3
"""Write src/mc3d/elastic_partial_wave.csv from Geant4's electron elastic data.

Geant4's single-scattering model (G4eDPWACoulombScatteringModel) carries Dirac
partial-wave differential cross sections computed with ELSEPA for electrons on
Z = 1-103 (G4EMLOW dpwa/). For each element and energy this writes

    transport   first transport cross section
    eta         the screening parameter with which Rutherford's law has it
    r_<x>       d(sigma)/d(Omega) over that screened Rutherford law,
                at x = sin(theta/2)

in units where unscreened Rutherford is (Z r_e m c^2 / beta p c)^2, that is
transport = integral of (1 - mu) / (1 - mu + 2 eta)^2 d(mu).

Usage: extract.py $G4LEDATA > src/mc3d/elastic_partial_wave.csv
"""
import math
import pathlib
import sys
import zlib

import numpy as np

X = [0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 1.0]
MC2, RE_CM = 0.51099895, 2.8179403262e-13

data = pathlib.Path(sys.argv[1]) / "dpwa"
grid = (data / "grid.dat").read_text().split()
n_energy, n_dense, n_theta = map(int, grid[:3])
grid = np.array(grid[3:], float)
energies = grid[:n_energy]
# 0.5 (1 - cos theta) = sin^2(theta/2)
half = np.sin(np.radians(grid[n_energy + n_dense : n_energy + n_dense + n_theta]) / 2) ** 2
fine = np.concatenate([[0.0], np.geomspace(1e-14, 1, 40001)])

print("z,energy_mev,transport,eta," + ",".join(f"r_{x:g}" for x in X))
for z in range(1, 99):
    values = np.array(zlib.decompress((data / f"dcss/el/dcs_{z}_h.z").read_bytes()).split(), float)
    table = values.reshape(n_theta, -1)[:, 1:]
    high = energies[n_energy - table.shape[1] :]
    for i in [i for i, e in enumerate(high) if e > 0.006][::2]:
        e = high[i]
        pc2 = e * (e + 2 * MC2)
        beta2 = pc2 / (e + MC2) ** 2
        rutherford = (z * RE_CM * MC2) ** 2 / (beta2 * pc2)
        shape = lambda s: np.exp(np.interp(np.log(s + 1e-13), np.log(half + 1e-13), np.log(np.maximum(table[:, i], 1e-60))))
        # d(mu) = 2 ds, 1 - mu = 2 s
        f = 4 * fine * shape(fine) / rutherford
        transport = float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(fine)))
        low, up = math.log(1e-12), math.log(1e3)
        for _ in range(80):
            eta = math.exp(0.5 * (low + up))
            if math.log1p(1 / eta) - 1 / (1 + eta) > transport:
                low = math.log(eta)
            else:
                up = math.log(eta)
        s = np.array(X) ** 2
        ratio = shape(s) / rutherford * (2 * s + 2 * eta) ** 2
        print(f"{z},{e:.5g},{transport:.5g},{eta:.5g}," + ",".join(f"{r:.4g}" for r in ratio))
