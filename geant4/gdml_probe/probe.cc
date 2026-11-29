// GDML validation probe for srtc-cad export-gdml (STEP import Phase 6).
//
// Loads a GDML file with the real Geant4 parser and prints, per world
// daughter: name, logical volume, material, translation (mm), the active
// object rotation matrix (child->parent, row-major), and a Monte Carlo mass
// estimate. Compare against the exporter's import_report.json instances.
//
// Build: g++ -std=c++17 probe.cc -o probe $(geant4-config --cflags --libs)
// Run:   ./probe model.gdml

#include "G4GDMLParser.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4SystemOfUnits.hh"
#include "G4VPhysicalVolume.hh"

#include <iostream>

int main(int argc, char** argv) {
  if (argc < 2) {
    std::cerr << "usage: probe <file.gdml>\n";
    return 2;
  }
  G4GDMLParser parser;
  // validate=false: no network fetch of the CERN schema.
  parser.Read(argv[1], false);

  G4VPhysicalVolume* world = parser.GetWorldVolume();
  G4LogicalVolume* wl = world->GetLogicalVolume();
  std::cout << "world=" << wl->GetName() << " solid=" << wl->GetSolid()->GetName()
            << " material=" << wl->GetMaterial()->GetName()
            << " daughters=" << wl->GetNoDaughters() << "\n";

  double total_mass = 0.0;
  for (size_t i = 0; i < wl->GetNoDaughters(); ++i) {
    G4VPhysicalVolume* d = wl->GetDaughter(i);
    G4LogicalVolume* dl = d->GetLogicalVolume();
    G4ThreeVector t = d->GetObjectTranslation();
    G4RotationMatrix r = d->GetObjectRotationValue();  // active child->parent
    double mass = dl->GetMass(false, false) / g;
    total_mass += mass;
    std::cout << "physvol " << d->GetName() << " lv=" << dl->GetName()
              << " mat=" << dl->GetMaterial()->GetName()
              << " t_mm=" << t.x() / mm << "," << t.y() / mm << "," << t.z() / mm
              << " R=" << r.xx() << "," << r.xy() << "," << r.xz() << ";"
              << r.yx() << "," << r.yy() << "," << r.yz() << ";"
              << r.zx() << "," << r.zy() << "," << r.zz()
              << " mass_g=" << mass << "\n";
  }
  std::cout << "total_mass_g=" << total_mass << "\n";
  return 0;
}
