// hadron_tables — high-energy proton and neutron nuclear data for SRTC's 1D engine.
//
// The JENDL-5 proton and neutron sublibraries stop at 200 MeV. Above that SRTC
// used to fall back to a heavy-ion model (Tripathi sigma + abrasion), which
// over-removes nucleons and emits no fast secondaries. This writes, for p and n
// on every element Z, from 150 MeV to 10 GeV:
//
//   xs.csv      inelastic (non-elastic) cross section per atom [barn], from the
//               cross-section data set the physics list registers (BGG / Glauber-
//               Gribov in FTFP_BERT);
//   yields.csv  mean multiplicity and mean kinetic energy per inelastic reaction
//               of each light product (n, p, d, t, he3, alpha, gamma) plus the
//               untransported remainder (pions, residual nuclei) for the budget;
//   spectra.csv per product, dN/dE' per reaction [1/MeV] on a fixed log grid of
//               secondary energy (0.1 MeV - 10 GeV, 10 bins per decade).
//               Products below 0.1 MeV are counted in the first bin and those
//               above 10 GeV in the last, so the histogram integrates to the
//               multiplicity;
//   cosines.csv per product, the mean cosine to the beam (lab frame) of the
//               products in each bin of spectra.csv; 0 where the bin is empty.
//
// The "pion" yields row holds the pion multiplicity and mean kinetic energy per
// pion; the "other" row (residual nuclei and anything else not listed) holds 0
// and the TOTAL kinetic energy per reaction it carries — not a per-particle mean.
//
// Output is one set of files per invocation, suffixed _z<Z_first>.csv; merge.py
// concatenates them into data/reference/hadron_he/{xs,yields,spectra,cosines}.csv,
// which srtc-data/src/hadron_he.rs reads.
//
// Products come from the hadronic model the physics list's inelastic process
// chooses at that energy and target (Bertini below ~12 GeV in FTFP_BERT),
// called directly on a nucleus sampled from the element's natural isotopes.
//
// Usage: hadron_tables <out_dir> <Z_first> <Z_last> [events_per_point]
//   env PHYSLIST (default FTFP_BERT_EMZ, the list every Geant4 reference here uses)
#include "G4Box.hh"
#include "G4DynamicParticle.hh"
#include "G4Element.hh"
#include "G4Event.hh"
#include "G4HadFinalState.hh"
#include "G4HadProjectile.hh"
#include "G4HadronicInteraction.hh"
#include "G4HadronicProcess.hh"
#include "G4HadronicProcessStore.hh"
#include "G4HadronicProcessType.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4Neutron.hh"
#include "G4NistManager.hh"
#include "G4Nucleus.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4PhysListFactory.hh"
#include "G4Proton.hh"
#include "G4RunManagerFactory.hh"
#include "G4SystemOfUnits.hh"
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
#include <sstream>
#include <string>
#include <vector>

static std::vector<G4Material*> g_mats;

// The geometry is never tracked through (BeamOn(0) only builds physics tables);
// each target material needs a placed volume so its material-cuts couple, and
// hence its cross-section tables, exist.
class Det : public G4VUserDetectorConstruction {
 public:
  G4VPhysicalVolume* Construct() override {
    auto* vac = G4NistManager::Instance()->FindOrBuildMaterial("G4_Galactic");
    auto* world = new G4LogicalVolume(new G4Box("w", 1 * km, 1 * km, 1 * km), vac, "w");
    auto* pw = new G4PVPlacement(nullptr, {}, world, "w", nullptr, false, 0);
    int i = 0;
    for (auto* m : g_mats) {
      auto* lv = new G4LogicalVolume(new G4Box("b", 1 * mm, 1 * mm, 1 * mm), m, "b");
      new G4PVPlacement(nullptr, G4ThreeVector(-900 * m_ + i * 4.5 * m_, 0, 0), lv, "b", world,
                        false, i);
      ++i;
    }
    return pw;
  }

 private:
  static constexpr double m_ = CLHEP::m;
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

// ChooseHadronicInteraction is protected; reach it through a member pointer
// formed in a derived class (never instantiated).
struct Opener : public G4HadronicProcess {
  static G4HadronicInteraction* choose(G4HadronicProcess* p, const G4HadProjectile& pr,
                                       G4Nucleus& n, const G4Material* m, const G4Element* e) {
    return (p->*(&Opener::ChooseHadronicInteraction))(pr, n, m, e);
  }
};

static const std::vector<std::string> kProducts = {"neutron", "proton", "deuteron", "triton",
                                                   "he3",     "alpha",  "gamma"};

static int product_index(const G4ParticleDefinition* d) {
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
    std::cerr << "usage: hadron_tables <out_dir> <Z_first> <Z_last> [events_per_point]\n";
    return 2;
  }
  const std::string out = argv[1];
  const int z0 = std::atoi(argv[2]), z1 = std::atoi(argv[3]);
  const int events = argc > 4 ? std::atoi(argv[4]) : 4000;
  G4Random::setTheSeed(12345 + z0);

  auto* nist = G4NistManager::Instance();
  std::vector<std::pair<int, G4Material*>> targets;
  for (int z = z0; z <= z1; ++z) {
    auto* el = nist->FindOrBuildElement(z);
    if (!el) continue;
    auto* m = new G4Material("hz" + std::to_string(z), 1.0 * g / cm3, 1);
    m->AddElement(el, 1);
    g_mats.push_back(m);
    targets.push_back({z, m});
  }

  auto* rm = G4RunManagerFactory::CreateRunManager(G4RunManagerType::Serial);
  rm->SetUserInitialization(new Det);
  G4PhysListFactory factory;
  const char* pl = std::getenv("PHYSLIST");
  rm->SetUserInitialization(factory.GetReferencePhysList(pl ? pl : "FTFP_BERT_EMZ"));
  rm->SetUserInitialization(new Act);
  rm->Initialize();
  rm->BeamOn(0);

  // Incident grid [MeV]: 150, then 200 -> 10 GeV in 24 log steps (ratio 1.177).
  std::vector<double> grid = {150.0};
  for (int i = 0; i <= 24; ++i) grid.push_back(200.0 * std::pow(50.0, i / 24.0));
  // Secondary-energy bin edges [MeV]: 0.1 -> 10^4, 10 per decade.
  std::vector<double> edges;
  for (int i = 0; i <= 50; ++i) edges.push_back(0.1 * std::pow(10.0, i / 10.0));
  const int nb = (int)edges.size() - 1;

  auto* store = G4HadronicProcessStore::Instance();
  std::ofstream fx(out + "/xs_z" + std::to_string(z0) + ".csv");
  std::ofstream fy(out + "/yields_z" + std::to_string(z0) + ".csv");
  std::ofstream fs(out + "/spectra_z" + std::to_string(z0) + ".csv");
  std::ofstream fc(out + "/cosines_z" + std::to_string(z0) + ".csv");
  fc << std::setprecision(4);
  fx << std::setprecision(5);
  fy << std::setprecision(5);
  fs << std::setprecision(4);

  for (const G4ParticleDefinition* part :
       {(const G4ParticleDefinition*)G4Proton::Definition(),
        (const G4ParticleDefinition*)G4Neutron::Definition()}) {
    const std::string pname = part->GetParticleName();
    auto* proc = store->FindProcess(part, fHadronInelastic);
    if (!proc) {
      std::cerr << "no inelastic process for " << pname << "\n";
      return 1;
    }
    for (auto& [z, mat] : targets) {
      const G4Element* el = mat->GetElement(0);
      const auto* iso = el->GetIsotopeVector();
      const double* ab = el->GetRelativeAbundanceVector();
      for (double e : grid) {
        const double sig =
            store->GetInelasticCrossSectionPerAtom(part, e * MeV, el, mat) / barn;
        fx << pname << "," << z << "," << e << "," << sig << "\n";

        std::vector<double> mult(kProducts.size(), 0.0), esum(kProducts.size(), 0.0);
        std::vector<std::vector<double>> hist(kProducts.size(), std::vector<double>(nb, 0.0));
        auto cosine = hist;  // sum of the cosines behind each histogram entry
        double e_pion = 0.0, e_other = 0.0, n_pion = 0.0;
        int done = 0, tries = 0;
        while (done < events && tries < 20 * events) {
          ++tries;
          double u = G4UniformRand(), acc = 0.0;
          size_t k = 0;
          for (; k + 1 < iso->size(); ++k) {
            acc += ab[k];
            if (u <= acc) break;
          }
          const auto* is = (*iso)[k];
          G4Nucleus nucleus(is->GetN(), is->GetZ());
          G4DynamicParticle dyn(part, G4ThreeVector(0, 0, 1), e * MeV);
          G4HadProjectile hp(dyn);
          auto* model = Opener::choose(proc, hp, nucleus, mat, el);
          if (!model) continue;
          G4HadFinalState* fsr = model->ApplyYourself(hp, nucleus);
          if (!fsr) continue;
          // A surviving projectile (status isAlive) counts as a product with its
          // changed energy; a reaction that changed nothing is resampled, so the
          // tables are per inelastic reaction as sigma (above) defines it.
          // tries caps the loop at 20x events in case a model keeps returning
          // null final states.
          bool alive = fsr->GetStatusChange() != stopAndKill;
          int nsec = (int)fsr->GetNumberOfSecondaries();
          if (alive && nsec == 0 && std::abs(fsr->GetEnergyChange() - e * MeV) < 1e-6 * MeV) {
            fsr->Clear();
            continue;
          }
          auto add = [&](const G4ParticleDefinition* d, double ek, double mu) {
            int pi = product_index(d);
            if (pi >= 0) {
              mult[pi] += 1.0;
              esum[pi] += ek;
              int b = 0;
              if (ek >= edges[nb]) {
                b = nb - 1;
              } else if (ek >= edges[0]) {
                b = (int)std::floor(10.0 * std::log10(ek / edges[0]));
              }
              if (b >= 0 && b < nb) {
                hist[pi][b] += 1.0;
                cosine[pi][b] += mu;
              }
            } else {
              const auto& n = d->GetParticleName();
              if (n.rfind("pi", 0) == 0) {
                e_pion += ek;
                n_pion += 1.0;
              } else {
                e_other += ek;
              }
            }
          };
          if (alive) add(part, fsr->GetEnergyChange() / MeV, fsr->GetMomentumChange().cosTheta());
          for (int i = 0; i < nsec; ++i) {
            auto* s = fsr->GetSecondary(i)->GetParticle();
            add(s->GetDefinition(), s->GetKineticEnergy() / MeV,
                s->GetMomentumDirection().cosTheta());
            delete s;
          }
          fsr->Clear();
          ++done;
        }
        const double n = std::max(done, 1);
        for (size_t p = 0; p < kProducts.size(); ++p) {
          fy << pname << "," << z << "," << e << "," << kProducts[p] << "," << mult[p] / n
             << "," << (mult[p] > 0 ? esum[p] / mult[p] : 0.0) << "\n";
          if (mult[p] <= 0) continue;
          fs << pname << "," << z << "," << e << "," << kProducts[p] << ",";
          for (int b = 0; b < nb; ++b) {
            double d = hist[p][b] / n / (edges[b + 1] - edges[b]);
            fs << (b ? " " : "") << (d > 0 ? d : 0.0);
          }
          fs << "\n";
          fc << pname << "," << z << "," << e << "," << kProducts[p] << ",";
          for (int b = 0; b < nb; ++b) {
            fc << (b ? " " : "") << (hist[p][b] > 0 ? cosine[p][b] / hist[p][b] : 0.0);
          }
          fc << "\n";
        }
        fy << pname << "," << z << "," << e << ",pion," << n_pion / n << ","
           << (n_pion > 0 ? e_pion / n_pion : 0.0) << "\n";
        fy << pname << "," << z << "," << e << ",other,0," << e_other / n << "\n";
        std::cerr << pname << " Z=" << z << " E=" << e << " sigma=" << sig << " b, n/p mult "
                  << mult[0] / n << "/" << mult[1] / n << "\n";
      }
    }
  }
  return 0;
}
