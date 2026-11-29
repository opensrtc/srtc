# Species-resolved SRTC vs PHITS — 100 MeV proton, Al shell → Si sphere

Cross-check for the **hadron→lepton production channel** (`p→γ`, and the `γ→e`
cascade it feeds). Before this channel existed, `T[p→γ]` was identically zero in
every material of every library, so a proton source produced **no photons and no
electrons at all** — SRTC/PHITS was 0.000 for both rows below.

## Geometry (identical in both codes)

100 MeV proton pencil beam from z = −20 cm along +z into
Si sphere r = 1 cm (ρ 2.33) inside an Al shell r = 1→2 cm (ρ 2.70), in void.
Scoring: cell flux in the Si sphere (PHITS `[T-Track] mesh=reg`, the F4
analogue) and cell dose (`[T-Deposit] output=dose`, the F6 analogue).

## Reproduce

```bash
# PHITS (one [T-Track] per species)
~/phits/PHITS333_NEA/phits/bin/phits333_lin_openmp.exe < proton_100mev.inp

# SRTC
srtc mc3d --config srtc_match.toml --tally-output srtc_tally.json

python3 compare_species.py
```

Both are per source proton, so they compare with no normalization step.
PHITS: 200 000 histories. SRTC: 200 000 histories, seed 1.

## Result (see `results.txt`)

| species  | PHITS      | SRTC       | SRTC/PHITS | before |
|----------|------------|------------|-----------:|-------:|
| proton   | 4.5564e-01 | 4.5805e-01 |      1.005 |  1.005 |
| neutron  | 1.1199e-02 | 9.0897e-03 |      0.812 |  0.845 |
| photon   | 2.3982e-02 | 2.2579e-02 |      0.941 | **0.000** |
| electron | 5.3053e-04 | 4.6628e-04 |      0.879 | **0.000** |

Dose: PHITS 8.9596 MeV/cm³/source ÷ 2.33 = 3.845 MeV/g/source;
SRTC 3.948 → **1.027**.

"before" is the shipped library as of 2026-08-07. The neutron row moved
0.845 → 0.812 when elastic downscatter gained its real angular moments (slightly
more forward streaming out of the thin shell); everything else is stable.

## Reading the numbers

- **photon 0.957** — the new `p→γ` channel, from JENDL-5 proton MF6 MT5 product
  ZAP=0 (LAW=1). Al-27 carries 1.295 γ per nonelastic reaction at 200 MeV.
- **electron 0.884** — secondary electrons from those photons via the existing
  γ→e block. There is deliberately **no explicit p→e δ-ray channel**: the proton
  CSDA uses *unrestricted* stopping power, which already carries the energy given
  to knock-on electrons, so producing them as transported secondaries as well
  would double-count that energy. Closing the remaining 12% properly means a
  restricted-stopping table, not a δ-ray fork bolted onto the current one.
- **neutron 0.812** — essentially unmoved by this work and still the weakest
  row. The (n,xn) multiplicity fix (ν from MF6 MT5 ZAP=1, 2.41 per reaction at
  200 MeV for Al-27) does not show here: in a 1 cm Al shell the neutrons reaching
  the Si sphere come almost entirely from the PROTON-induced (p,xn) channel,
  which already had multiplicity, and a secondary neutron rarely gets a second
  reaction. A thick-target neutron-source benchmark is the case that exercises it.

See `docs/JENDL5_USAGE_AUDIT.md` for what the pipeline reads from JENDL-5 and
what it still leaves on the table.
