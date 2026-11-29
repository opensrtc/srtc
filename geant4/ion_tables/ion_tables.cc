// ion_tables — light-ion and heavy-ion nuclear data for SRTC's 1D ion transport.
//
// For one projectile (d, t, he3, alpha, or a nucleus Z >= 3) writes, on a grid
// of kinetic energy per nucleon from 10 MeV/n to 10 GeV/n:
//
//   xs_<tag>.csv      inelastic cross section per atom [barn] on every element
//                     Z = 1..92 (Glauber-Gribov nucleus-nucleus in FTFP_BERT);
//   yields_<tag>.csv  per inelastic reaction on each tabulated TARGET element:
//                     mean multiplicity and mean velocity ratio x of each light
//                     product (n, p, d, t, he3, alpha, gamma);
//   spectra_<tag>.csv dN/dx per reaction of each light product, where
//                     x = (E'/A') / (E/A) is the product's kinetic energy per
//                     nucleon over the projectile's (gamma: E' / (E/A)), on 60
//                     log bins from 1e-4 to 10 — fragments of the projectile sit
//                     at x ~ 1 at every energy, so tables interpolate cleanly;
//   frags_<tag>.csv   yield per reaction and mean x of every projectile-like
//                     fragment with Z >= 3 (and He/H isotopes beyond 3He/4He/3H),
//                     "projectile-like" meaning x > 0.5. Slow target remnants
//                     are left out: they range out where they are made.
//
// Light-product histograms clamp x below 1e-4 into the first bin and above 10
// into the last, so they integrate to the multiplicity. The surviving projectile
// itself (status alive, x > 0.5) is recorded in frags as its own species. The
// yields file also carries pion_energy_mev and slow_remnant_energy_mev rows:
// kinetic energy per reaction (not per particle) that nothing transports.
//
// Output is suffixed _<Z>_<A>.csv per projectile; merge.py concatenates them
// into data/reference/ion_frag/*.csv, which srtc-data/src/ion_frag.rs reads
// (pointwise 1D library only).
//
// Products come from the model the physics list's inelastic process chooses
// (binary light-ion cascade / FTF in FTFP_BERT), called directly on a target
// nucleus sampled from the element's natural isotopes.
//
// Usage: ion_tables <out_dir> <Z> <A> [events_per_point]
//   env PHYSLIST (default FTFP_BERT_EMZ)
#include "G4Alpha.hh"
#include "G4Box.hh"
#include "G4Deuteron.hh"
#include "G4DynamicParticle.hh"
#include "G4Element.hh"
#include "G4Event.hh"
#include "G4GenericIon.hh"
#include "G4HadFinalState.hh"
#include "G4HadProjectile.hh"
#include "G4HadronicInteraction.hh"
#include "G4HadronicProcess.hh"
#include "G4HadronicProcessStore.hh"
#include "G4HadronicProcessType.hh"
#include "G4He3.hh"
#include "G4IonTable.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4Nucleus.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4PhysListFactory.hh"
#include "G4RunManagerFactory.hh"
#include "G4SystemOfUnits.hh"
#include "G4Triton.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "Randomize.hh"

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <vector>

static std::vector<G4Material*> g_mats;

class Det : public G4VUserDetectorConstruction {
 public:
  G4VPhysicalVolume* Construct() override {
    auto* vac = G4NistManager::Instance()->FindOrBuildMaterial("G4_Galactic");
    auto* world = new G4LogicalVolume(new G4Box("w", 1 * km, 1 * km, 1 * km), vac, "w");
    auto* pw = new G4PVPlacement(nullptr, {}, world, "w", nullptr, false, 0);
    int i = 0;
    for (auto* m : g_mats) {
      auto* lv = new G4LogicalVolume(new G4Box("b", 1 * mm, 1 * mm, 1 * mm), m, "b");
      new G4PVPlacement(nullptr, G4ThreeVector(-900 * CLHEP::m + i * 4.5 * CLHEP::m, 0, 0), lv,
                        "b", world, false, i);
      ++i;
    }
    return pw;
  }
};

class Gun : public G4VUserPrimaryGeneratorAction {
 public:
  Gun() : gun_(new G4ParticleGun(1)) {}
  void GeneratePrimaries(G4Event* e) override { gun_->GeneratePrimaryVertex(e); }

 private:
  G4ParticleGun* gun_;
};

class Act : public G4VUserActionInitialization {
 public:
  void Build() const override { SetUserAction(new Gun); }
};

struct Opener : public G4HadronicProcess {
  static G4HadronicInteraction* choose(G4HadronicProcess* p, const G4HadProjectile& pr,
                                       G4Nucleus& n, const G4Material* m, const G4Element* e) {
    return (p->*(&Opener::ChooseHadronicInteraction))(pr, n, m, e);
  }
};

static const std::vector<std::string> kLight = {"neutron", "proton", "deuteron", "triton",
                                                "he3",     "alpha",  "photon"};
// Target elements the product tables are generated on (H, C, O, Al, Fe, Cu, W, Pb;
// srtc-data interpolates
// between them in A^(1/3)); cross sections are written for every Z.
static const std::vector<int> kTargets = {1, 6, 8, 13, 26, 29, 74, 82};

static int light_index(const G4ParticleDefinition* d) {
  const auto& n = d->GetParticleName();
  if (n == "neutron") return 0;
  if (n == "proton") return 1;
  if (n == "deuteron") return 2;
  if (n == "triton") return 3;
  if (n == "He3") return 4;
  if (n == "alpha") return 5;
  if (n == "gamma") return 6;
  return -1;
}

int main(int argc, char** argv) {
  if (argc < 4) {
    std::cerr << "usage: ion_tables <out_dir> <Z> <A> [events_per_point]\n";
    return 2;
  }
  const std::string out = argv[1];
  const int pz = std::atoi(argv[2]), pa = std::atoi(argv[3]);
  const int events = argc > 4 ? std::atoi(argv[4]) : 2000;
  G4Random::setTheSeed(777 + 100 * pz + pa);

  auto* nist = G4NistManager::Instance();
  std::vector<G4Material*> byz(93, nullptr);
  for (int z = 1; z <= 92; ++z) {
    auto* el = nist->FindOrBuildElement(z);
    if (!el) continue;
    auto* m = new G4Material("iz" + std::to_string(z), 1.0 * g / cm3, 1);
    m->AddElement(el, 1);
    g_mats.push_back(m);
    byz[z] = m;
  }

  auto* rm = G4RunManagerFactory::CreateRunManager(G4RunManagerType::Serial);
  rm->SetUserInitialization(new Det);
  G4PhysListFactory factory;
  const char* pl = std::getenv("PHYSLIST");
  rm->SetUserInitialization(factory.GetReferencePhysList(pl ? pl : "FTFP_BERT_EMZ"));
  rm->SetUserInitialization(new Act);
  rm->Initialize();
  rm->BeamOn(0);

  const G4ParticleDefinition* part = nullptr;
  std::string tag;
  if (pz == 1 && pa == 2) { part = G4Deuteron::Definition(); tag = "deuteron"; }
  else if (pz == 1 && pa == 3) { part = G4Triton::Definition(); tag = "triton"; }
  else if (pz == 2 && pa == 3) { part = G4He3::Definition(); tag = "he3"; }
  else if (pz == 2 && pa == 4) { part = G4Alpha::Definition(); tag = "alpha"; }
  else {
    part = G4IonTable::GetIonTable()->GetIon(pz, pa, 0.0);
    tag = "ion:" + std::to_string(pz) + ":" + std::to_string(pa);
  }
  if (!part) {
    std::cerr << "no particle for Z=" << pz << " A=" << pa << "\n";
    return 1;
  }
  auto* store = G4HadronicProcessStore::Instance();
  auto* proc = store->FindProcess(part, fHadronInelastic);
  if (!proc) proc = store->FindProcess(G4GenericIon::Definition(), fHadronInelastic);
  if (!proc) {
    std::cerr << "no inelastic process for " << tag << "\n";
    return 1;
  }

  std::vector<double> grid;  // MeV per nucleon: 16 log points, ratio 10^0.2
  for (int i = 0; i <= 15; ++i) grid.push_back(10.0 * std::pow(1000.0, i / 15.0));
  std::vector<double> xedges;  // velocity ratio bins
  for (int i = 0; i <= 60; ++i) xedges.push_back(1e-4 * std::pow(10.0, i / 12.0));
  const int nb = (int)xedges.size() - 1;

  const std::string file_tag = std::to_string(pz) + "_" + std::to_string(pa);
  std::ofstream fx(out + "/xs_" + file_tag + ".csv");
  std::ofstream fy(out + "/yields_" + file_tag + ".csv");
  std::ofstream fs(out + "/spectra_" + file_tag + ".csv");
  std::ofstream ff(out + "/frags_" + file_tag + ".csv");
  fx << std::setprecision(5);
  fy << std::setprecision(5);
  fs << std::setprecision(4);
  ff << std::setprecision(5);

  for (double epn : grid) {
    const double ekin = epn * pa * MeV;
    G4DynamicParticle probe(part, G4ThreeVector(0, 0, 1), ekin);
    for (int z = 1; z <= 92; ++z) {
      if (!byz[z]) continue;
      const G4Element* el = byz[z]->GetElement(0);
      double sig = proc->GetElementCrossSection(&probe, el, byz[z]) / barn;
      fx << tag << "," << z << "," << epn << "," << sig << "\n";
    }
    for (int zt : kTargets) {
      auto* mat = byz[zt];
      const G4Element* el = mat->GetElement(0);
      const auto* iso = el->GetIsotopeVector();
      const double* ab = el->GetRelativeAbundanceVector();
      std::vector<double> mult(kLight.size(), 0.0), xsum(kLight.size(), 0.0);
      std::vector<std::vector<double>> hist(kLight.size(), std::vector<double>(nb, 0.0));
      std::map<std::pair<int, int>, std::pair<double, double>> frags;  // (Z,A) -> (count, sum x)
      double e_pion = 0.0, e_slow = 0.0;
      int done = 0, tries = 0;
      while (done < events && tries < 20 * events) {
        ++tries;
        double u = G4UniformRand(), acc = 0.0;
        size_t k = 0;
        for (; k + 1 < iso->size(); ++k) {
          acc += ab[k];
          if (u <= acc) break;
        }
        G4Nucleus nucleus((*iso)[k]->GetN(), (*iso)[k]->GetZ());
        G4DynamicParticle dyn(part, G4ThreeVector(0, 0, 1), ekin);
        G4HadProjectile hp(dyn);
        auto* model = Opener::choose(proc, hp, nucleus, mat, el);
        if (!model) continue;
        G4HadFinalState* fsr = model->ApplyYourself(hp, nucleus);
        if (!fsr) continue;
        bool alive = fsr->GetStatusChange() != stopAndKill;
        int nsec = (int)fsr->GetNumberOfSecondaries();
        // Nothing emitted: resample, so the tables are per inelastic reaction.
        if (alive && nsec == 0) {
          fsr->Clear();
          continue;
        }
        auto add = [&](const G4ParticleDefinition* d, double ek) {
          const int baryons = d->GetBaryonNumber();
          const double x = (baryons > 0 ? ek / baryons : ek) / epn;
          int li = light_index(d);
          if (li >= 0) {
            mult[li] += 1.0;
            xsum[li] += x;
            int b = (int)std::floor(12.0 * std::log10(std::max(x, 1e-30) / xedges[0]));
            hist[li][std::min(std::max(b, 0), nb - 1)] += 1.0;
            return;
          }
          const auto& n = d->GetParticleName();
          if (n.rfind("pi", 0) == 0) {
            e_pion += ek;
            return;
          }
          const int z = (int)std::lround(d->GetPDGCharge() / eplus);
          if (baryons >= 2 && z >= 1 && x > 0.5) {
            auto& f = frags[{z, baryons}];
            f.first += 1.0;
            f.second += x;
          } else {
            e_slow += ek;
          }
        };
        if (alive) add(part, fsr->GetEnergyChange() / MeV);
        for (int i = 0; i < nsec; ++i) {
          auto* s = fsr->GetSecondary(i)->GetParticle();
          add(s->GetDefinition(), s->GetKineticEnergy() / MeV);
          delete s;
        }
        fsr->Clear();
        ++done;
      }
      const double n = std::max(done, 1);
      for (size_t p = 0; p < kLight.size(); ++p) {
        fy << tag << "," << zt << "," << epn << "," << kLight[p] << "," << mult[p] / n << ","
           << (mult[p] > 0 ? xsum[p] / mult[p] : 0.0) << "\n";
        if (mult[p] <= 0) continue;
        fs << tag << "," << zt << "," << epn << "," << kLight[p] << ",";
        for (int b = 0; b < nb; ++b) {
          double d = hist[p][b] / n / (xedges[b + 1] - xedges[b]);
          fs << (b ? " " : "") << d;
        }
        fs << "\n";
      }
      fy << tag << "," << zt << "," << epn << ",pion_energy_mev," << e_pion / n << ",0\n";
      fy << tag << "," << zt << "," << epn << ",slow_remnant_energy_mev," << e_slow / n << ",0\n";
      for (auto& [za, cx] : frags) {
        ff << tag << "," << zt << "," << epn << ",ion:" << za.first << ":" << za.second << ","
           << cx.first / n << "," << cx.second / cx.first << "\n";
      }
      std::cerr << tag << " on Z=" << zt << " at " << epn << " MeV/n: " << done << " reactions\n";
    }
  }
  return 0;
}
