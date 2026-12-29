// stopping_tables — the stopping-power database for SRTC's physics libraries.
//
// For every element Z = 1..98 and every material in data/compendium, writes the
// total (unrestricted) mass stopping power [MeV cm2/g] of protons, alphas and
// electrons on a fixed log grid, computed by G4EmCalculator under
// G4EmStandardPhysics_option4 (the EM configuration of FTFP_BERT_EMZ, which every
// Geant4 reference in this repository uses):
//
//   proton / alpha : ICRU 49 parametrisations and PSTAR/ASTAR data below 2 MeV/u
//                    (G4BraggModel / G4BraggIonModel), Bethe-Bloch with shell,
//                    density, Mott and Barkas corrections above, plus ICRU 49
//                    nuclear stopping — the same physics PSTAR/ASTAR tabulate.
//   electron       : collision (Berger-Seltzer, as ESTAR) + radiative
//                    (Seltzer-Berger tables) — ESTAR's "total".
//
// A compendium material is matched to the Geant4 NIST material with the same
// elemental composition (every weight fraction within 0.01 absolute) and density
// (within 3%), trace elements below 10 ppm by weight left out of the comparison
// (reactor graphite carries 1 ppm of boron): that carries NIST's measured mean excitation energy and, where
// PSTAR/ESTAR have the compound, its measured stopping. Otherwise it is built
// from its elements and Geant4 applies Bragg additivity with the ICRU 37 mean
// excitation energy rule. The match is recorded per material.
//
// Outputs (in <out_dir>, copied to data/reference/stopping and read by
// srtc-data/src/stopping_db.rs): elements.csv and materials.csv as
// (key, particle, energy_mev, dedx_mev_cm2_g); elements.csv also carries an
// electron_radiative curve per element so a user material can combine additive
// radiative stopping with a compound collision term; material_match.csv records
// which Geant4 material and mean excitation energy each compendium id used.
//
// Usage: stopping_tables <materials.csv> <material_elements.csv> <out_dir>
#include "G4DataVector.hh"
#include "G4Box.hh"
#include "G4Electron.hh"
#include "G4EmCalculator.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4Alpha.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4Proton.hh"
#include "G4RunManagerFactory.hh"
#include "G4SystemOfUnits.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4VModularPhysicsList.hh"
#include "G4DecayPhysics.hh"
#include "G4VUserActionInitialization.hh"
#include "G4ParticleGun.hh"
#include "G4Event.hh"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

struct CompMat {
  int id;
  std::string name, slug;
  double density;
  std::vector<std::pair<int, double>> elems;  // Z, weight fraction
};

static std::vector<std::string> split_csv(const std::string& line) {
  std::vector<std::string> out;
  std::string cur;
  bool q = false;
  for (char c : line) {
    if (c == '"') { q = !q; continue; }
    if (c == ',' && !q) { out.push_back(cur); cur.clear(); continue; }
    cur += c;
  }
  out.push_back(cur);
  return out;
}

static std::vector<G4Material*> g_mats;

class Det : public G4VUserDetectorConstruction {
 public:
  G4VPhysicalVolume* Construct() override {
    auto* nist = G4NistManager::Instance();
    auto* vac = nist->FindOrBuildMaterial("G4_Galactic");
    auto* world = new G4LogicalVolume(new G4Box("w", 1 * km, 1 * km, 1 * km), vac, "w");
    auto* pw = new G4PVPlacement(nullptr, {}, world, "w", nullptr, false, 0);
    // One tiny box per material so every material gets a production couple.
    int i = 0;
    for (auto* m : g_mats) {
      auto* lv = new G4LogicalVolume(new G4Box("b", 1 * mm, 1 * mm, 1 * mm), m, "b");
      double x = -900 * CLHEP::m + (i % 400) * 4.5 * CLHEP::m;
      double y = -900 * CLHEP::m + (i / 400) * 4.5 * CLHEP::m;
      new G4PVPlacement(nullptr, G4ThreeVector(x, y, 0), lv, "b", world, false, i);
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

class Phys : public G4VModularPhysicsList {
 public:
  Phys() {
    RegisterPhysics(new G4EmStandardPhysics_option4());
    RegisterPhysics(new G4DecayPhysics());
  }
};

int main(int argc, char** argv) {
  if (argc != 4) {
    std::cerr << "usage: stopping_tables <materials.csv> <material_elements.csv> <out_dir>\n";
    return 2;
  }
  // ---- compendium
  std::map<int, CompMat> comp;
  {
    std::ifstream f(argv[1]);
    std::string line;
    std::getline(f, line);
    while (std::getline(f, line)) {
      if (line.empty()) continue;
      auto c = split_csv(line);
      CompMat m;
      m.id = std::stoi(c[0]);
      m.name = c[1];
      m.slug = c[2];
      m.density = std::stod(c[3]);
      comp[m.id] = m;
    }
  }
  {
    std::ifstream f(argv[2]);
    std::string line;
    std::getline(f, line);
    while (std::getline(f, line)) {
      if (line.empty()) continue;
      auto c = split_csv(line);
      int id = std::stoi(c[0]);
      int z = std::stoi(c[2]);
      double w = std::stod(c[3]);
      if (comp.count(id) && w > 0) comp[id].elems.push_back({z, w});
    }
  }

  auto* nist = G4NistManager::Instance();
  nist->SetVerbose(0);
  auto sym = [&](int z) { return std::string(nist->FindOrBuildElement(z)->GetSymbol()); };

  // ---- elements Z = 1..98
  std::vector<std::pair<int, G4Material*>> elements;
  for (int z = 1; z <= 98; ++z) {
    auto* m = nist->FindOrBuildMaterial("G4_" + sym(z), false);
    if (!m) {
      // Elements Geant4 has no NIST material for: build at a nominal 5 g/cm3
      // (mass stopping depends on density only through the density effect).
      auto* el = nist->FindOrBuildElement(z);
      m = new G4Material("SRTC_Z" + std::to_string(z), 5.0 * g / cm3, 1);
      m->AddElement(el, 1.0);
    }
    elements.push_back({z, m});
    g_mats.push_back(m);
  }

  // ---- G4 NIST compounds, for composition matching
  std::vector<G4Material*> nist_mats;
  for (const auto& n : nist->GetNistMaterialNames()) {
    if (n.rfind("G4_", 0) != 0) continue;
    auto* m = nist->FindOrBuildMaterial(n, false);
    if (m) nist_mats.push_back(m);
  }
  auto matches = [](const CompMat& c, G4Material* m) {
    if (std::abs(m->GetDensity() / (g / cm3) - c.density) > 0.03 * c.density) return false;
    std::map<int, double> a, b;
    for (auto& e : c.elems) a[e.first] += e.second;
    double sa = 0;
    for (auto& [z, w] : a) sa += w;
    for (auto& [z, w] : a) w /= sa;
    const auto* fr = m->GetFractionVector();
    for (size_t i = 0; i < m->GetNumberOfElements(); ++i)
      b[(int)std::lround(m->GetElement(i)->GetZ())] += fr[i];
    if (a.size() != b.size()) return false;
    for (auto& [z, w] : a) {
      if (!b.count(z) || std::abs(b[z] - w) > 0.01) return false;
    }
    return true;
  };

  // Elements below 10 ppm by weight do not decide which material this is. One
  // ppm of boron kept the graphite grades from matching any NIST carbon, and as
  // a two-element mixture their proton stopping read 0.74 of PSTAR at 10 keV and
  // 1.037 at 2 MeV (issue #43).
  auto without_traces = [](CompMat c) {
    double sum = 0;
    for (auto& e : c.elems) sum += e.second;
    decltype(c.elems) kept;
    for (auto& e : c.elems)
      if (e.second > 1e-5 * sum) kept.push_back(e);
    c.elems = kept;
    return c;
  };

  std::vector<std::tuple<int, G4Material*, std::string>> compmats;
  std::ofstream match((std::string(argv[3]) + "/material_match.csv"));
  match << "material_id,name,source,geant4_material,mean_excitation_ev\n";
  for (auto& [id, full] : comp) {
    if (full.elems.empty()) continue;
    const CompMat c = without_traces(full);
    G4Material* use = nullptr;
    std::string source = "composition";
    if (c.elems.size() == 1) {
      // A pure element: its own NIST material, at the compendium density when
      // that differs (graphite grades, gases at other pressures).
      auto* base = nist->FindOrBuildMaterial("G4_" + sym(c.elems[0].first), false);
      if (base && std::abs(base->GetDensity() / (g / cm3) - c.density) <= 0.03 * c.density) {
        use = base;
        source = "element";
      }
    }
    if (!use) {
      // Several NIST materials can share a composition (polyethylene and
      // paraffin are both CH2): prefer one whose name shares a word with the
      // compendium name, then the closest density.
      auto lower = [](std::string s) { for (auto& ch : s) ch = (char)std::tolower(ch); return s; };
      std::string cname = lower(c.name);
      double best = 1e9;
      for (auto* m : nist_mats) {
        if (!matches(c, m)) continue;
        std::string gname = lower(m->GetName().substr(3));
        bool named = false;
        std::stringstream ss(gname);
        std::string tok;
        while (std::getline(ss, tok, '_'))
          if (tok.size() >= 4 && cname.find(tok) != std::string::npos) named = true;
        double score = std::abs(m->GetDensity() / (g / cm3) - c.density) / c.density + (named ? 0.0 : 1.0);
        if (score < best) { best = score; use = m; source = "nist_compound"; }
      }
    }
    if (!use && c.elems.size() == 1) {
      // A solid element at a density of its own (activated carbon, 0.45 g/cm3):
      // the NIST form of that element nearest in density. Mass stopping depends
      // on density only through the density effect, while a material built from
      // the bare element loses the form's measured stopping below 2 MeV.
      double best = 1e9;
      for (auto* m : nist_mats) {
        if (m->GetState() != kStateSolid || m->GetNumberOfElements() != 1) continue;
        if ((int)std::lround(m->GetElement(0)->GetZ()) != c.elems[0].first) continue;
        double d = std::abs(m->GetDensity() / (g / cm3) - c.density);
        if (d < best) { best = d; use = m; source = "nist_form"; }
      }
    }
    if (!use) {
      use = new G4Material("SRTC_" + std::to_string(id), c.density * g / cm3, (int)full.elems.size());
      double s = 0;
      for (auto& e : full.elems) s += e.second;
      for (auto& e : full.elems) use->AddElement(nist->FindOrBuildElement(e.first), e.second / s);
    }
    std::string nm = c.name;
    for (auto& ch : nm) if (ch == ',') ch = ';';
    match << id << ",\"" << nm << "\"," << source << "," << use->GetName() << ","
          << std::setprecision(5) << use->GetIonisation()->GetMeanExcitationEnergy() / eV << "\n";
    compmats.push_back({id, use, source});
    g_mats.push_back(use);
  }
  match.close();

  // ---- physics
  auto* rm = G4RunManagerFactory::CreateRunManager(G4RunManagerType::Serial);
  rm->SetUserInitialization(new Det);
  rm->SetUserInitialization(new Phys);
  rm->SetUserInitialization(new Act);
  rm->Initialize();
  rm->BeamOn(0);

  G4EmCalculator calc;
  // Log grids [MeV], 20 points per decade, in TOTAL kinetic energy of the
  // particle (not per nucleon): protons 1 keV - 100 GeV, alphas 4 keV - 400 GeV
  // (the same 1 keV/u - 100 GeV/u), electrons 1 keV - 1 GeV.
  auto grid = [](double lo, double hi, int per_decade) {
    std::vector<double> e;
    int n = (int)std::lround(std::log10(hi / lo) * per_decade);
    for (int i = 0; i <= n; ++i) e.push_back(lo * std::pow(10.0, (double)i / per_decade));
    return e;
  };
  const auto ep = grid(1e-3, 1e5, 20);
  const auto ea = grid(4e-3, 4e5, 20);
  const auto ee = grid(1e-3, 1e3, 20);
  auto* proton = G4Proton::Proton();
  auto* alpha = G4Alpha::Alpha();
  auto* electron = G4Electron::Electron();

  auto write = [&](std::ofstream& o, const std::string& key, G4Material* m) {
    double dens = m->GetDensity() / (g / cm3);
    auto emit = [&](const char* name, G4ParticleDefinition* p, const std::vector<double>& es) {
      for (double e : es) {
        double dedx = calc.ComputeTotalDEDX(e * MeV, p, m);  // MeV/mm (internal units)
        double mass = dedx / (MeV / cm) / dens;               // MeV cm2/g
        o << key << "," << name << "," << std::setprecision(6) << e << "," << mass << "\n";
      }
    };
    emit("proton", proton, ep);
    emit("alpha", alpha, ea);
    emit("electron", electron, ee);
  };

  std::ofstream oe(std::string(argv[3]) + "/elements.csv");
  oe << "z,particle,energy_mev,dedx_mev_cm2_g\n";
  for (auto& [z, m] : elements) {
    write(oe, std::to_string(z), m);
    // The radiative part on its own: it is additive over elements with no
    // density effect, so a user-defined material can take it by Bragg
    // additivity while its collision part is computed for the compound.
    double dens = m->GetDensity() / (g / cm3);
    for (double e : ee) {
      double rad = calc.ComputeDEDX(e * MeV, electron, "eBrem", m) / (MeV / cm) / dens;
      oe << z << ",electron_radiative," << std::setprecision(6) << e << "," << rad << "\n";
    }
  }
  oe.close();

  std::ofstream om(std::string(argv[3]) + "/materials.csv");
  om << "material_id,particle,energy_mev,dedx_mev_cm2_g\n";
  for (auto& [id, m, src] : compmats) write(om, std::to_string(id), m);
  om.close();

  std::cerr << "stopping_tables: " << elements.size() << " elements, " << compmats.size()
            << " compendium materials\n";
  delete rm;
  return 0;
}
