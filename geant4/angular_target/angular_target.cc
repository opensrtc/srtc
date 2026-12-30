// Nucleon flux around a thick target hit by 1 GeV protons: the geometry of
// tests/comparisons/angular_phits (a 5 cm long, 3 cm radius cylinder; void 3 cm
// cubes on a 25 cm arc from its centre at 0, 15, 30, 60, 90 and 135 degrees).
//
//   angular_target <physics list> <G4 material> <density g/cm3> <events> <seed> <elastic 0|1>
//
// Each nucleon leaving the target flies straight through vacuum, so its track
// length in the cubes is computed, not tallied, and averaged over 48 rotations
// about the beam axis. One line per species, energy band and angle:
//   ROW species band_MeV angle events sum sum_of_squares    [1/cm2, over events]
#include "G4Box.hh"
#include "G4Event.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4Neutron.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4PhysListFactory.hh"
#include "G4ProcessTable.hh"
#include "G4Proton.hh"
#include "G4RunManager.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4Tubs.hh"
#include "G4UserSteppingAction.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "Randomize.hh"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

namespace {

const int kAngles[6] = {0, 15, 30, 60, 90, 135};
const char* const kSpecies[2] = {"proton", "neutron"};
const char* const kBands[2] = {"10-100", "100-2000"};
const int kRotations = 48;

double gEvent[2][2][6], gSum[2][2][6], gSquare[2][2][6];
int gEventId = -1;

void CloseEvent() {
  for (int s = 0; s < 2; ++s)
    for (int b = 0; b < 2; ++b)
      for (int a = 0; a < 6; ++a) {
        const double x = gEvent[s][b][a];
        gSum[s][b][a] += x;
        gSquare[s][b][a] += x * x;
        gEvent[s][b][a] = 0;
      }
}

// Length of the ray in the 30 mm cube centred at (x, 0, z).
double Chord(const G4ThreeVector& p, const G4ThreeVector& u, double x, double z) {
  const double centre[3] = {x, 0, z};
  double in = 0, out = 1e9;
  for (int i = 0; i < 3; ++i) {
    double lo = centre[i] - 15 - p[i], hi = centre[i] + 15 - p[i];
    if (std::fabs(u[i]) < 1e-12) {
      if (lo > 0 || hi < 0) return 0;
      continue;
    }
    lo /= u[i];
    hi /= u[i];
    if (lo > hi) std::swap(lo, hi);
    in = std::max(in, lo);
    out = std::min(out, hi);
  }
  return std::max(0., out - in);
}

struct Target : G4VUserDetectorConstruction {
  std::string material;
  double density;
  Target(std::string m, double d) : material(std::move(m)), density(d) {}
  G4VPhysicalVolume* Construct() override {
    auto nist = G4NistManager::Instance();
    auto vacuum = nist->FindOrBuildMaterial("G4_Galactic");
    auto filled = nist->BuildMaterialWithNewDensity("filled", material, density * g / cm3);
    auto world = new G4LogicalVolume(new G4Box("world", 1 * m, 1 * m, 1 * m), vacuum, "world");
    auto target = new G4LogicalVolume(new G4Tubs("target", 0, 3 * cm, 2.5 * cm, 0, 360 * deg), filled, "target");
    new G4PVPlacement(nullptr, {0, 0, 2.5 * cm}, target, "target", world, false, 0);
    return new G4PVPlacement(nullptr, {}, world, "world", nullptr, false, 0);
  }
};

struct Beam : G4VUserPrimaryGeneratorAction {
  G4ParticleGun gun{1};
  Beam() {
    gun.SetParticleDefinition(G4Proton::Definition());
    gun.SetParticleEnergy(1 * GeV);
    gun.SetParticlePosition({0, 0, -1 * cm});
    gun.SetParticleMomentumDirection({0, 0, 1});
  }
  void GeneratePrimaries(G4Event* event) override { gun.GeneratePrimaryVertex(event); }
};

struct Leaving : G4UserSteppingAction {
  void UserSteppingAction(const G4Step* step) override {
    const int id = G4RunManager::GetRunManager()->GetCurrentEvent()->GetEventID();
    if (id != gEventId) {
      CloseEvent();
      gEventId = id;
    }
    auto pre = step->GetPreStepPoint(), post = step->GetPostStepPoint();
    if (pre->GetPhysicalVolume()->GetName() != "target" || !post->GetPhysicalVolume() ||
        post->GetPhysicalVolume()->GetName() != "world")
      return;
    auto particle = step->GetTrack()->GetDefinition();
    const int s = particle == G4Proton::Definition() ? 0 : particle == G4Neutron::Definition() ? 1 : -1;
    const double e = post->GetKineticEnergy() / MeV;
    const int b = e >= 100 && e < 2000 ? 1 : e >= 10 && e < 100 ? 0 : -1;
    if (s < 0 || b < 0) return;
    const double step_angle = CLHEP::twopi / kRotations, start = G4UniformRand() * step_angle;
    for (int k = 0; k < kRotations; ++k) {
      auto p = post->GetPosition(), u = post->GetMomentumDirection();
      p.rotateZ(start + k * step_angle);
      u.rotateZ(start + k * step_angle);
      for (int a = 0; a < 6; ++a) {
        const double t = kAngles[a] * deg;
        // mm / 27 cm3 -> 1/cm2
        gEvent[s][b][a] += Chord(p, u, 250 * std::sin(t), 25 + 250 * std::cos(t)) / 270. / kRotations;
      }
    }
  }
};

struct Actions : G4VUserActionInitialization {
  void Build() const override {
    SetUserAction(new Beam);
    SetUserAction(new Leaving);
  }
};

}  // namespace

int main(int argc, char** argv) {
  if (argc != 7) {
    std::fprintf(stderr, "usage: %s <physics list> <G4 material> <g/cm3> <events> <seed> <elastic 0|1>\n", argv[0]);
    return 1;
  }
  const int events = std::atoi(argv[4]);
  G4Random::setTheSeed(std::atol(argv[5]));
  G4RunManager run;
  run.SetUserInitialization(new Target(argv[2], std::atof(argv[3])));
  G4PhysListFactory factory;
  auto physics = factory.GetReferencePhysList(argv[1]);
  physics->SetVerboseLevel(0);
  run.SetUserInitialization(physics);
  run.SetUserInitialization(new Actions);
  run.Initialize();
  if (std::atoi(argv[6]) == 0)
    for (auto name : {"proton", "neutron"})
      G4ProcessTable::GetProcessTable()->SetProcessActivation("hadElastic", name, false);
  run.BeamOn(events);
  CloseEvent();
  for (int s = 0; s < 2; ++s)
    for (int b = 0; b < 2; ++b)
      for (int a = 0; a < 6; ++a)
        std::printf("ROW %s %s %d %d %.8e %.8e\n", kSpecies[s], kBands[b], kAngles[a], events, gSum[s][b][a],
                    gSquare[s][b][a]);
}
