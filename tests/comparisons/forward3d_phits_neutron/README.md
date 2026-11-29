# Thick-target neutron benchmark — SRTC vs PHITS

Companion to `../forward3d_phits_species/` (thin shell, proton source). This one
uses a **neutron** source and a target thick enough (10 cm Fe ≈ 4 mfp) for the
`(n,xn)` cascade to develop, so it exercises the neutron multiplicity ν and the
`n→γ` channel — neither of which the thin-shell proton case reaches.

## Geometry (identical in both codes)

100 MeV neutron pencil beam from z = −30 cm along +z into
Si sphere r = 1 cm (ρ 2.33) at the centre of an Fe sphere r = 10 cm (ρ 7.874),
in void. Scoring: cell flux in the Si sphere, one `[T-Track]` per species.

## Reproduce

```bash
~/phits/PHITS333_NEA/phits/bin/phits333_lin_openmp.exe < neutron_100mev.inp   # ~45 min
srtc mc3d --config srtc_match.toml --tally-output srtc_tally.json             # ~50 s
python3 compare_species.py
```

Both 200 000 histories, per source neutron, no normalization step.

## Result (see `results.txt`)

| species  | PHITS      | SRTC       | SRTC/PHITS | share of SRTC dose |
|----------|------------|------------|-----------:|-------------------:|
| neutron  | 2.2108e-01 | 1.8894e-01 |      0.855 |             95.2 % |
| photon   | 3.4651e-02 | 5.3579e-03 |  **0.155** |              0.1 % |
| proton   | 1.4343e-03 | 4.7880e-04 |      0.334 |              4.6 % |
| electron | 5.0649e-04 | 9.3702e-05 |      0.185 |              0.1 % |

Re-verified against the current build (identical to `results.txt`; the run is
seeded, so it reproduces bit for bit).

**Read the rows by what they carry.** The dose-share column is the reason: the
6.5x photon deficit costs well under a percent of dose here, while the 15%
neutron shortfall is most of it. Scaling each species by its own ratio puts the
total dose at roughly **0.79** of PHITS — indicative only, since it assumes the
spectral shape within each species is right, and the flux x response fold it uses
(0.217 MeV/g) is itself 23% above the deposition tally (0.176 MeV/g).

A previous edition of this table read 0.823 / 0.148 / 0.355 / 0.143; the numbers
moved with the LAW=7 emission-cosine work and the table was not updated with
them.

## Reading the numbers

- **neutron 0.855** — in the same band as the thin-shell case (0.812), now with
  the `(n,xn)` multiplicity from MF6 MT5 ZAP=1 included (ν = 2.41 per reaction at
  200 MeV for Al-27; ~2.0 for Fe). Still ~18 % low.
- **photon 0.155** — much worse than the 0.941 the *proton* source achieves, and
  this is the useful diagnostic. The `n→γ` channel comes from MF6 MT5 ZAP=0,
  whose yield curve only has coverage above roughly the MT5 threshold (~20 MeV).
  In a thick target most neutrons have slowed well below that before they
  interact, and there the de-excitation γ is carried by **MF12/13/14/15**
  (discrete-level photon production plus the capture cascade) — which the
  pipeline still does not read. The capture γ is meanwhile a single hard-coded
  7.0 MeV line (`CAPTURE_GAMMA_MEV` in `srtc-data/src/multigroup/matrices.rs`).
  So this row is a direct measurement of the largest remaining JENDL-5 gap.
- **electron 0.185** — tracks the photon row; these electrons are Compton and
  photoelectric secondaries of the photons above.
- **proton 0.334** — the `n→p` return channel, built from MF6 MT5 ZAP=1001 above
  ~20 MeV and an MF3 MT103 kinematic first cut below. The low-energy first cut is
  the crude half and dominates in a thick target.

See `docs/JENDL5_USAGE_AUDIT.md` for the full section-by-section accounting.
