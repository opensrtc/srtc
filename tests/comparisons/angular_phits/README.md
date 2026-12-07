# Secondary emission angle: SRTC vs PHITS

Reference data for `tests/reference_phits_angular.rs`.

A pencil beam on the axis of a 5 cm long, 3 cm radius target cylinder
(aluminium, Z = 13, 2.699 g/cm³; tungsten, Z = 74, 19.3 g/cm³). Six void
3 cm detector cubes sit on a 25 cm arc from the target centre, at 0, 15, 30,
60, 90 and 135° from the beam axis.

| case | beam | PHITS cutoffs |
|---|---|---|
| `al_p1000`, `w_p1000` | 1 GeV protons | 1 keV |
| `al_p100`, `w_p100` | 100 MeV protons | 0.1 MeV (not gated: too little secondary flux on the arc) |
| `al_e50`, `w_e50` | 50 MeV electrons | 0.1 MeV |

Each case directory holds:

- `phits.inp`: the PHITS 3.33 deck, 200 000 histories (10 batches × 20 000);
- `trk_<species>_<angle>deg.out`: PHITS `[T-Track]` flux of electrons,
  photons, protons and neutrons in each cube, per MeV per source, 60 log bins
  from 1 keV to 2 GeV;
- `geom.mcnp`, `srtc.toml`: the same geometry and beam for `srtc mc3d`.

`make_decks.py` writes all three. It skips cases that already have PHITS
output. To rerun PHITS, delete a case's `trk_*.out` files, then run
`make_decks.py` and `$PHITS_DIR/bin/phits333_lin_openmp.exe < phits.inp` in
the case directory. The PHITS scratch files (`fort.*`, `pegs5*`,
`batch.out`, `phits.out`, logs) are gitignored.

The test compares SRTC ÷ PHITS flux per species, energy band and angle. Known
gaps are pinned at their 2026-12-07 values: #44 (secondary protons emitted
straight ahead), #45 (bremsstrahlung in tungsten too wide), #46 (aluminium:
slow electrons and the bremsstrahlung tip low).
