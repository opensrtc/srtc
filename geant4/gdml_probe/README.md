# GDML validation probe

Loads a `srtc-cad export-gdml` file with the **real Geant4 parser** and prints
per-instance placements (translation, active rotation matrix) plus Monte Carlo
mass estimates — the authoritative check that the export's rotation convention
and materials are what Geant4 actually reconstructs.

```bash
# needs a GDML-enabled Geant4 (geant4-config --has-feature gdml)
g++ -std=c++17 probe.cc -o probe $(geant4-config --cflags --libs) -lxerces-c
./target/release/srtc-cad export-gdml my_import.geo --out model.gdml
./probe model.gdml
```

Compare the printed `t_mm` / `R` values against the `assembly.instances`
transforms in the artifact's `import_report.json` (`R` should equal the 3×3
part exactly; `t_mm` equals the translation ×10 minus the world center), and
sanity-check `mass_g` ≈ part volume × material density.

Validated 2026-07-12 against Geant4 11.4.1 on the `as1` example: 18/18
instances, rotations exact to 2e-16, translations exact to print precision,
plate mass 1432.11 g = 530.606 cm³ × 2.699 g/cm³ (G4_Al).
