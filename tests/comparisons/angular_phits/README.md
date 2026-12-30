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
gaps are pinned: #46 (aluminium: slow electrons and the bremsstrahlung tip low),
and what is left of #44 (neutrons above 100 MeV straight ahead of 1 GeV protons
read about 1.4 of Geant4 behind Al and 1.25 behind W).

`geant4_1gev.csv` is Geant4 11.4 (`FTFP_BERT`) on the same two targets under
1 GeV protons, 1.4 million per target (`geant4/angular_target`): neutron and
proton flux in the cubes, 10–100 MeV and above 100 MeV, with the standard error.
The `no_elastic` columns repeat it without nuclear elastic scattering, which SRTC
does not model; at 15° and wider they differ by a few percent at most where the
statistics can tell. At 15° Geant4's protons above 100 MeV are 1.04 (Al) and 0.89
(W) of PHITS. To rewrite it, build the app, run
`angular_target FTFP_BERT G4_Al 2.699 100000 <seed> 1` (tungsten: `G4_W 19.3`;
last argument 0 for no elastic) with seeds 1–14, and add up the `ROW` lines.
