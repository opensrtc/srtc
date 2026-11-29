//
// ********************************************************************
// * License and Disclaimer                                           *
// *                                                                  *
// * The  Geant4 software  is  copyright of the Copyright Holders  of *
// * the Geant4 Collaboration.  It is provided  under  the terms  and *
// * conditions of the Geant4 Software License,  included in the file *
// * LICENSE and available at  http://cern.ch/geant4/license .  These *
// * include a list of copyright holders.                             *
// *                                                                  *
// * Neither the authors of this software system, nor their employing *
// * institutes,nor the agencies providing financial support for this *
// * work  make  any representation or  warranty, express or implied, *
// * regarding  this  software system or assume any liability for its *
// * use.  Please see the license in the file  LICENSE  and URL above *
// * for the full disclaimer and the limitation of liability.         *
// *                                                                  *
// * This  code  implementation is the result of  the  scientific and *
// * technical work of the GEANT4 collaboration.                      *
// * By using,  copying,  modifying or  distributing the software (or *
// * any work based  on the software)  you  agree  to acknowledge its *
// * use  in  resulting  scientific  publications,  and indicate your *
// * acceptance of all terms of the Geant4 Software license.          *
// ********************************************************************
//
/// \file RMC01DetectorConstruction.cc
/// \brief Implementation of the RMC01DetectorConstruction class

//      Class Name:        RMC01DetectorConstruction
//        Author:               L. Desorgher
//         Organisation:         SpaceIT GmbH
//        Contract:        ESA contract 21435/08/NL/AT
//         Customer:             ESA/ESTEC
//////////////////////////////////////////////////////////////

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#include "RMC01DetectorConstruction.hh"

#include "RMC01DetectorMessenger.hh"
#include "RMC01SD.hh"

#include "G4Box.hh"
#include "G4NistManager.hh"
#include "G4Colour.hh"
#include "G4GeometryManager.hh"
#include "G4LogicalVolume.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4Material.hh"
#include "G4Orb.hh"
#include "G4PVPlacement.hh"
#include "G4PhysicalConstants.hh"
#include "G4PhysicalVolumeStore.hh"
#include "G4RunManager.hh"
#include "G4SDManager.hh"
#include "G4SolidStore.hh"
#include "G4SystemOfUnits.hh"
#include "G4Tubs.hh"
#include "G4VisAttributes.hh"

#include "G4StateManager.hh"

#include <cstdlib>
#include <string>

// Geometry-spec env helpers (Phase A): the viewer/driver sets GEOMETRY and the
// shape parameters so the adjoint shield can be a box / cylinder / sphere while the
// G4Adjoint framework keys off the volume NAMES ("Shielding", "SensitiveVolume").
namespace {
double genvd(const char* k, double def) { const char* v = std::getenv(k); return v ? std::atof(v) : def; }
std::string genvs(const char* k, const char* def) { const char* v = std::getenv(k); return v ? std::string(v) : std::string(def); }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

RMC01DetectorConstruction::RMC01DetectorConstruction()
  : G4VUserDetectorConstruction(),
    fDetectorMessenger(0),
    fShield_Thickness(5. * mm),
    fSensitive_cylinder_H(1. * mm),
    fSensitive_cylinder_Rout(1. * mm)
{
  fDetectorMessenger = new RMC01DetectorMessenger(this);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

RMC01DetectorConstruction::~RMC01DetectorConstruction()
{
  if (fDetectorMessenger) delete fDetectorMessenger;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

G4VPhysicalVolume* RMC01DetectorConstruction::Construct()
{
  DefineMaterials();
  return ConstructSimpleGeometry();
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void RMC01DetectorConstruction::ConstructSDandField()
{

  G4SDManager::GetSDMpointer()->SetVerboseLevel(1);

  RMC01SD *theSensitiveDetector = new RMC01SD("/SensitiveCylinder");

  G4SDManager::GetSDMpointer()->AddNewDetector(theSensitiveDetector);
  //logicDetectingCylinder->SetSensitiveDetector(theSensitiveDetector);
  SetSensitiveDetector("SensitiveVolume", theSensitiveDetector);

  G4SDManager::GetSDMpointer()->SetVerboseLevel(0);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void RMC01DetectorConstruction::DefineMaterials()
{
  G4String symbol;  // a=mass of a mole;
  G4double a, z, density;  // z=mean number of protons;
  G4double fractionmass;
  G4int ncomponents;

  //
  // define Elements
  //

  G4Element* N = new G4Element("Nitrogen", symbol = "N", z = 7., a = 14.01 * g / mole);
  G4Element* O = new G4Element("Oxygen", symbol = "O", z = 8., a = 16.00 * g / mole);

  //
  // define simple materials
  //

  new G4Material("Aluminum", z = 13., a = 26.98 * g / mole, density = 2.700 * g / cm3);
  new G4Material("Silicon", z = 14., a = 28.09 * g / mole, density = 2.33 * g / cm3);
  new G4Material("Tantalum", z = 73., a = 180.9479 * g / mole, density = 16.654 * g / cm3);

  //
  // define air
  //

  G4Material* Air = new G4Material("Air", density = 1.290 * mg / cm3, ncomponents = 2);
  Air->AddElement(N, fractionmass = 0.7);
  Air->AddElement(O, fractionmass = 0.3);

  //
  // Example of Vacuum
  //

  new G4Material("Vacuum", z = 1., a = 1.01 * g / mole, density = universe_mean_density, kStateGas,
                 3.e-18 * pascal, 2.73 * kelvin);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

G4VPhysicalVolume* RMC01DetectorConstruction::ConstructSimpleGeometry()
{
  // Clean old geometry, if any

  G4GeometryManager::GetInstance()->OpenGeometry();
  G4PhysicalVolumeStore::GetInstance()->Clean();
  G4LogicalVolumeStore::GetInstance()->Clean();
  G4SolidStore::GetInstance()->Clean();

  // World
  //-----------

  G4Box* solidWorld = new G4Box("World", 15. * cm, 15. * cm, 15. * cm);
  G4LogicalVolume* logicWorld =
    new G4LogicalVolume(solidWorld, G4Material::GetMaterial("Vacuum"), "World");

  G4VPhysicalVolume* physiWorld = new G4PVPlacement(0,  // no rotation
                                                    G4ThreeVector(),  // at (0,0,0)
                                                    logicWorld,  // its logical volume
                                                    "World",  // its name
                                                    0,  // its mother  volume
                                                    false,  // no boolean operation
                                                    0);

  // Solid aluminium shield sphere. Its RADIUS is the swept shield depth (set via
  // /RMC01/geometry/SetShieldingThickness), matching the SRTC/Shield2Dose solid
  // sphere and the forward sphere_dose reference. The external adjoint source is
  // defined on this sphere's outer surface.
  //-------------------
  // Shield shape from GEOMETRY (sphere default | box | cylinder). Parameters in mm;
  // default falls back to the messenger radius (fShield_Thickness) for sphere so
  // existing sphere macros are unchanged. The external adjoint source is defined on
  // this volume's outer surface regardless of shape.
  std::string geom = genvs("GEOMETRY", "sphere");
  G4VSolid* solidShield = nullptr;
  if (geom == "box") {
    double d = fShield_Thickness / mm;
    solidShield = new G4Box("Shielding", genvd("SHIELD_HX_MM", d) * mm,
                            genvd("SHIELD_HY_MM", d) * mm, genvd("SHIELD_HZ_MM", d) * mm);
  } else if (geom == "cylinder") {
    double d = fShield_Thickness / mm;
    solidShield = new G4Tubs("Shielding", 0., genvd("SHIELD_ROUT_MM", d) * mm,
                             genvd("SHIELD_HALFH_MM", d) * mm, 0., twopi);
  } else {
    solidShield = new G4Orb("Shielding", genvd("SHIELD_RADIUS_MM", fShield_Thickness / mm) * mm);
  }
  // Shield material selectable via SHIELD_MATERIAL, mirroring the forward
  // sibling (`geant4/sphere_dose/sphere_dose.cc`), which has taken it since the
  // Fe/W/Cu/PE curves were generated. Without it the adjoint app could only ever
  // answer for aluminium, so every cross-material question — and bremsstrahlung
  // is the one that matters, its yield scaling as Z² — had a forward reference
  // and no adjoint one.
  //
  // A NIST name (G4_Al, G4_Fe, G4_Cu, G4_W, G4_POLYETHYLENE) is looked up
  // through G4NistManager; the default keeps the locally-defined "Aluminum" so
  // every existing macro and reference run is byte-identical.
  G4Material* shieldMat = nullptr;
  {
    std::string want = genvs("SHIELD_MATERIAL", "");
    if (!want.empty()) {
      shieldMat = G4NistManager::Instance()->FindOrBuildMaterial(want);
      if (!shieldMat) {
        G4cout << "[RMC01] SHIELD_MATERIAL=" << want
               << " is not a NIST material; falling back to Aluminum" << G4endl;
      } else {
        G4cout << "[RMC01] shield material: " << want << G4endl;
      }
    }
    if (!shieldMat) shieldMat = G4Material::GetMaterial("Aluminum");
  }
  G4LogicalVolume* logicShield = new G4LogicalVolume(solidShield, shieldMat, "Shielding");
  new G4PVPlacement(0, G4ThreeVector(), logicShield, "Shielding", logicWorld, false, 0);

  // Silicon detector (the sensitive volume) inside the shield. Shape from
  // DET_GEOMETRY (sphere default | box | cylinder); the adjoint source is generated
  // on its surface. Centred by default; offset via DET_CENTER_*_MM.
  std::string dgeom = genvs("DET_GEOMETRY", "sphere");
  G4VSolid* solidDet = nullptr;
  if (dgeom == "box") {
    double r = fSensitive_cylinder_Rout / mm;
    solidDet = new G4Box("SensitiveVolume", genvd("DET_HX_MM", r) * mm,
                         genvd("DET_HY_MM", r) * mm, genvd("DET_HZ_MM", r) * mm);
  } else if (dgeom == "cylinder") {
    solidDet = new G4Tubs("SensitiveVolume", 0., fSensitive_cylinder_Rout,
                          fSensitive_cylinder_H * 0.5, 0., twopi);
  } else {
    solidDet = new G4Orb("SensitiveVolume", fSensitive_cylinder_Rout);
  }
  G4LogicalVolume* logicDetecting =
    new G4LogicalVolume(solidDet, G4Material::GetMaterial("Silicon"), "SensitiveVolume");
  G4ThreeVector detCenter(genvd("DET_CENTER_X_MM", 0.) * mm, genvd("DET_CENTER_Y_MM", 0.) * mm,
                          genvd("DET_CENTER_Z_MM", 0.) * mm);
  new G4PVPlacement(0, detCenter, logicDetecting, "SensitiveVolume", logicShield, false, 0);

  return physiWorld;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void RMC01DetectorConstruction::SetSensitiveVolumeRadius(G4double r)
{  fSensitive_cylinder_Rout=r;
UpdateGeometry();
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void RMC01DetectorConstruction::SetSensitiveVolumeHeight(G4double h)
{
  fSensitive_cylinder_H = h;
  UpdateGeometry();
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void RMC01DetectorConstruction::SetShieldingThickness(G4double d)
{ fShield_Thickness=d;
  UpdateGeometry();
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void RMC01DetectorConstruction::UpdateGeometry()
{
  G4RunManager* runManager = G4RunManager::GetRunManager();
   if ( G4StateManager::GetStateManager()->GetCurrentState() != G4State_PreInit ) {
//      delete G4SDManager::GetSDMpointer()->FindSensitiveDetector("SensitiveVolume");
      runManager->DefineWorldVolume(ConstructSimpleGeometry());
//      runManager->DefineWorldVolume(Construct());
      runManager->ReinitializeGeometry();
   }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
