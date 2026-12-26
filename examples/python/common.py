"""Shared by the example scripts: where the bundled spectra are, and how many
histories to run.

Set ``SRTC_EXAMPLE_HISTORIES`` to trade accuracy for speed (the test suite runs
every example with a small number).
"""

import os
from pathlib import Path

import srtc

REPO = Path(__file__).resolve().parents[2]
SPECTRA = REPO / "geant4" / "sphere_dose" / "spectra"
NIEL = REPO / "data" / "niel"
OUT = Path(os.environ.get("SRTC_EXAMPLE_OUT", REPO / "out" / "python_examples"))
HISTORIES = int(os.environ.get("SRTC_EXAMPLE_HISTORIES", "20000"))


# The two files hold the fluence IRENE accumulated over a 31.5-day run (the last
# row of test_spectrums/350x350x53_export), although their header says per day.
IRENE_RUN_DAYS = 31.5


def trapped_environment():
    """AP9 protons and AE9 electrons for a 350 km, 53 degree orbit, per day."""
    return [
        srtc.Spectrum.from_file(SPECTRA / name, particle, label=label).scaled(1.0 / IRENE_RUN_DAYS)
        for name, particle, label in (("ap9_proton.txt", "proton", "AP9"), ("ae9_electron.txt", "electron", "AE9"))
    ]


def out_dir(name: str) -> Path:
    path = OUT / name
    path.mkdir(parents=True, exist_ok=True)
    return path
