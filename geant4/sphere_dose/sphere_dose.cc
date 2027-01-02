// Geant4 reference: dose at the centre of a solid Al sphere under an isotropic
// external proton/electron field, as a function of sphere radius (= Al shield
// depth). Serves as ground truth for the SRTC 1D forward MC and Shield2Dose.
//
// Geometry: Al sphere of radius R (env SPHERE_RADIUS_MM) with a small Si detector
// sphere at the centre (env DET_RADIUS_MM). Isotropic field is produced with the
// standard boundary-source method: particles launched from a source sphere of
// radius R_s (just outside the Al) with a cosine-law inward angular distribution
// give a uniform isotropic interior fluence Phi = N / (pi R_s^2). Primary energies
// are sampled from a tabulated differential fluence spectrum (env SPECTRUM_FILE:
// "energy_MeV  flux" columns). Edep in the Si detector is summed; the RESULT line
// reports raw quantities and the Python driver applies the fluence normalization.
//
// Config via environment variables (all optional except SPECTRUM_FILE):
//   SPHERE_RADIUS_MM   Al sphere radius              (default 1.0); with
//                      GEOMETRY=shell, the shield THICKNESS outside the detector
//   GEOMETRY           sphere (default): solid shield sphere of radius R with the
//                      Si detector embedded at its centre, so the detector surface
//                      sits behind only R - DET_RADIUS_MM of shield.
//                      shell: shield shell from DET_RADIUS_MM to DET_RADIUS_MM + R
//                      around the detector, so every radial ray crosses exactly R
//                      -- the convention of a 1D solid-sphere / point-detector
//                      calculation (SRTC Spherical4Pi, OLTARIS, Shield2Dose).
//                      cavity: shield shell from CAVITY_RADIUS_MM to
//                      CAVITY_RADIUS_MM + R, vacuum inside, detector at the centre
//                      -- a wall that stands off from the detector.
//                      box: slab (see README).
//   CAVITY_RADIUS_MM   GEOMETRY=cavity only          (default 10)
//   DET_DENSITY_SCALE  GEOMETRY=cavity only: detector density over the material's
//                      own, so a large ball does not shield itself (default 1)
//   DET_RADIUS_MM      central Si detector radius    (default 0.05)
//   SOURCE_GAP_MM      R_s = R_Al + gap              (default 0.5)
//   PARTICLE           proton | e-                   (default proton)
//   SPECTRUM_FILE      path to "E_MeV flux" table    (required)
//   N_EVENTS           primaries                     (default 100000)
//   PHYSLIST           Geant4 physics list           (default FTFP_BERT_EMZ)
//   SEED               RNG seed                       (default 1)
//   SOURCE_ANGULAR     cosine (GEOMETRY=box only): cosine-law incidence on the slab
//                      front face, i.e. an isotropic field on one side -- the
//                      finite-slab geometry of a sheet such as a solar cell.
//                      Default: normal incidence.
//   SOURCE_SAMPLING    loguniform: draw primary energies log-uniformly over the
//                      spectrum table with weight f(E) E ln(Emax/Emin) / Phi
//                      (all geometries). Default: analog sampling of the spectrum.
//   SHIELD_LAYERS      GEOMETRY=shell, a shield of several materials from the outside
//                      in, e.g. "G4_Al:1,G4_W:0.2" (mm); replaces SHIELD_MATERIAL
//                      and SPHERE_RADIUS_MM.
//   RANGE_ROULETTE     N > 1 (GEOMETRY=shell, electrons): an electron in the shield
//                      whose range is shorter than its distance to the detector
//                      ball survives with probability 1/N and weight N, once.
//                      Unbiased, photons it still radiates included. Spares the
//                      collision-by-collision tracking (PHYSLIST=FTFP_BERT__SS) of
//                      electrons that can no longer arrive (default 1 = off).
//   STEP_LOG           write every step of every particle to this CSV (single-
//                      history comparisons with SRTC; a few thousand events)
//   BREM_SPLIT         eBrem secondary splitting factor (default 1 = analog).
//                      N > 1 makes every bremsstrahlung interaction emit N
//                      photons of weight w/N (G4EmParameters secondary biasing,
//                      whole world). Unbiased: all scoring uses track weights.
//                      Used for deep heavy-metal electron dose, which is carried
//                      by rare brems photons and is otherwise a handful of hits.

#include "G4RunManagerFactory.hh"
#include "G4PhysListFactory.hh"
#include "G4ProductionCutsTable.hh"
#include "G4VModularPhysicsList.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4UserRunAction.hh"
#include "G4VUserActionInitialization.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4NistManager.hh"
#include "G4Sphere.hh"
#include "G4Box.hh"
#include "G4Tubs.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"
#include "G4PhysicalConstants.hh"
#include "G4Step.hh"
#include "G4Accumulable.hh"
#include "G4AccumulableManager.hh"
#include "G4Run.hh"
#include "G4RunManager.hh"
#include "Randomize.hh"

#include "G4Event.hh"
#include "G4Track.hh"
#include "G4VProcess.hh"
#include "G4EmParameters.hh"
#include "G4EmCalculator.hh"
#include "G4ParticleDefinition.hh"
#include "G4Proton.hh"
#include "G4Electron.hh"
#include "G4Neutron.hh"
#include "G4Material.hh"

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <vector>
#include <cmath>
#include <iostream>
#include <mutex>
#include <map>

namespace {
double envd(const char* k, double def) { const char* v = std::getenv(k); return v ? std::atof(v) : def; }
long   envl(const char* k, long def)   { const char* v = std::getenv(k); return v ? std::atol(v) : def; }
std::string envs(const char* k, const std::string& def) { const char* v = std::getenv(k); return v ? std::string(v) : def; }
}

// ---- track-length flux spectrum accumulator (per species, log-E bins) -------
// Matches SRTC's `flux_by_group`: sum of step lengths in the Si detector binned
// by kinetic energy, per source particle. MT-safe via a global mutex.
//
// Range and resolution: SPEC_EMAX_MEV (default 100) and SPEC_NBINS (default 64)
// over a 1 keV floor. Anything at or above Emax lands in the LAST bin, so a source
// reaching past 100 MeV (an OLTARIS/AP9 spectrum runs to ~2 GeV) needs a larger
// Emax or that bin reads several times high. Defaults are unchanged so committed
// references reproduce.
struct FluxAccum {
  int NB = 64;
  double Emin = 1e-3, Emax = 1e2; // MeV
  FluxAccum() {
    if (const char* v = std::getenv("SPEC_EMAX_MEV")) Emax = std::atof(v);
    if (const char* v = std::getenv("SPEC_NBINS")) NB = std::atoi(v);
  }
  std::mutex mtx;
  std::map<std::string, std::vector<double>> flux; // species -> [NB] track-length mm
  int bin(double e) const {
    if (e <= Emin) return 0; if (e >= Emax) return NB - 1;
    int b = int(std::log(e / Emin) / std::log(Emax / Emin) * NB);
    return b < 0 ? 0 : (b >= NB ? NB - 1 : b);
  }
  double blo(int i) const { return Emin * std::pow(Emax / Emin, double(i) / NB); }
  double bhi(int i) const { return Emin * std::pow(Emax / Emin, double(i + 1) / NB); }
  void add(const std::string& sp, double e, double len) {
    std::lock_guard<std::mutex> lk(mtx);
    auto& v = flux[sp]; if (v.empty()) v.assign(NB, 0.0);
    v[bin(e)] += len;
  }
};
FluxAccum gFlux;

// ---- displacement-damage (NIEL) track-length fold ---------------------------
// With NIEL_PROTON_CSV / NIEL_ELECTRON_CSV / NIEL_NEUTRON_CSV set ("energy_MeV,NIEL_MeV_cm2_per_g",
// `#` comments), every proton / electron step in the detector adds
//   len [cm] x <NIEL> over the step's energy interval [E_post, E_pre],
// the average weighted by the PATH spent at each energy (dx = dE / S, Geant4's
// own stopping power). Geant4 stops a soft proton in one step, so this is what
// credits a particle stopping in the detector the non-ionising energy it
// actually spends there, not NIEL(E_pre) x len. Divided by the detector volume this
// is the displacement-damage dose [MeV/g per source] for the SAME curve SRTC
// folds, so the comparison isolates transport from the NIEL evaluation.
// Interpolation is log-log, zero below the first point and clamped above the
// last, as SRTC's `NielCurve`.
struct NielCurve {
  std::vector<double> e, v; // energy [MeV], NIEL [MeV cm2/g]
  bool on = false;
  void load(const char* env) {
    const char* path = std::getenv(env);
    if (!path) return;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      for (auto& c : line) if (c == ',') c = ' ';
      std::istringstream is(line);
      double x, y;
      if (is >> x >> y && x > 0.0 && y > 0.0) { e.push_back(x); v.push_back(y); }
    }
    if (e.size() < 2) { std::cerr << "NIEL curve " << path << " unreadable\n"; std::exit(2); }
    on = true;
  }
  double eval(double E) const {
    if (E < e.front()) return 0.0;
    if (E >= e.back()) return v.back();
    size_t i = std::upper_bound(e.begin(), e.end(), E) - e.begin() - 1;
    return v[i] * std::pow(E / e[i], std::log(v[i + 1] / v[i]) / std::log(e[i + 1] / e[i]));
  }
  // Path-weighted tables on a log grid, from Geant4's own unrestricted total
  // stopping power S in the detector material:
  //   gR(E) = integral dE'/S        (CSDA path length, cm)
  //   gD(E) = integral NIEL dE'/S   (non-ionising energy spent stopping from E)
  std::vector<double> gE, gR, gD;
  std::once_flag built;
  void build(const G4ParticleDefinition* pd, const G4Material* mat) {
    G4EmCalculator calc;
    const int n = 1200;
    const double lo = 1e-4, hi = 1e4; // MeV
    gE.resize(n + 1); gR.assign(n + 1, 0.0); gD.assign(n + 1, 0.0);
    auto inv_s = [&](double E) { // cm / MeV
      const double sdx = calc.ComputeTotalDEDX(E * MeV, pd, mat) / (MeV / cm);
      return sdx > 0.0 ? 1.0 / sdx : 0.0;
    };
    for (int i = 0; i <= n; ++i) gE[i] = lo * std::pow(hi / lo, double(i) / n);
    // Below the grid floor: constant stopping power down to zero.
    gR[0] = lo * inv_s(lo); gD[0] = eval(lo) * gR[0];
    for (int i = 1; i <= n; ++i) {
      const double a = gE[i - 1], b = gE[i], m = std::sqrt(a * b);
      // Simpson in E over one (narrow) log interval.
      const double w = (b - a) / 6.0;
      gR[i] = gR[i - 1] + w * (inv_s(a) + 4.0 * inv_s(m) + inv_s(b));
      gD[i] = gD[i - 1]
            + w * (eval(a) * inv_s(a) + 4.0 * eval(m) * inv_s(m) + eval(b) * inv_s(b));
    }
    if (std::getenv("NIEL_DUMP"))
      for (double E : {0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0})
        std::cout << "NIELDUMP " << pd->GetParticleName() << " E=" << E
                  << " R_cm=" << interp(gE, gR, E) << " D_stop=" << interp(gE, gD, E)
                  << " S_MeV_cm=" << 1.0 / inv_s(E) << std::endl;
  }
  static double interp(const std::vector<double>& x, const std::vector<double>& y, double E) {
    if (E <= x.front()) return y.front() * E / x.front();
    if (E >= x.back()) return y.back();
    size_t i = std::upper_bound(x.begin(), x.end(), E) - x.begin() - 1;
    return y[i] + (y[i + 1] - y[i]) * (E - x[i]) / (x[i + 1] - x[i]);
  }
  // NIEL averaged over the path a particle travels slowing from hi to lo.
  double mean(const G4ParticleDefinition* pd, const G4Material* mat, double lo, double hi) {
    std::call_once(built, [&] { build(pd, mat); });
    const double dr = interp(gE, gR, hi) - interp(gE, gR, lo);
    if (dr <= 0.0 || hi - lo < 1e-9 * hi) return eval(hi);
    return (interp(gE, gD, hi) - interp(gE, gD, lo)) / dr;
  }
};
NielCurve gNielP, gNielE, gNielN;

// ---- single-primary track dump (Phase-0 range/Bragg diagnostic) -------------
// When TRACK_DUMP is set, dump every step of the primary proton (track 1) to a CSV:
// projected depth z_mm, pre-step kinetic energy, step edep. Use N_EVENTS=1 (single
// history) for a clean SRTC-vs-Geant4 track comparison; Geant4 is the reference.
struct TrackDump {
  std::ofstream out;
  std::mutex mtx;
  bool on = false;
  void open(const std::string& path) {
    out.open(path); on = out.good();
    if (on) out << "i,z_mm,path_mm,energy_mev,de_mev,event\n";
  }
};
TrackDump gDump;

// ---- whole-history step log -------------------------------------------------
// STEP_LOG=<file>: every step of every particle, one CSV row each, for
// comparing single histories with `srtc mc3d --trace-histories`
// (scripts/single_history_physics.py). Large: use a few thousand events.
struct StepLog {
  std::ofstream out;
  std::mutex mtx;
  bool on = false;
  void open(const std::string& path) {
    out.open(path); on = out.good(); out.precision(9);
    if (on) out << "event,track,parent,particle,creator,step,x_mm,y_mm,z_mm,"
                   "x0_mm,y0_mm,z0_mm,ux0,uy0,uz0,e_pre,e_post,length_mm,edep,weight,process\n";
  }
  void add(const G4Step* step) {
    const auto* t = step->GetTrack();
    const auto *a = step->GetPreStepPoint(), *b = step->GetPostStepPoint();
    const auto p = b->GetPosition() / mm, q = a->GetPosition() / mm;
    const auto u = a->GetMomentumDirection();
    const auto* ev = G4RunManager::GetRunManager()->GetCurrentEvent();
    std::lock_guard<std::mutex> lk(mtx);
    out << (ev ? ev->GetEventID() : -1) << ',' << t->GetTrackID() << ',' << t->GetParentID() << ','
        << t->GetParticleDefinition()->GetParticleName() << ','
        << (t->GetCreatorProcess() ? t->GetCreatorProcess()->GetProcessName() : "primary") << ','
        << t->GetCurrentStepNumber() << ',' << p.x() << ',' << p.y() << ',' << p.z() << ','
        << q.x() << ',' << q.y() << ',' << q.z() << ',' << u.x() << ',' << u.y() << ',' << u.z() << ','
        << a->GetKineticEnergy() / MeV << ',' << b->GetKineticEnergy() / MeV << ','
        << step->GetStepLength() / mm << ',' << step->GetTotalEnergyDeposit() / MeV << ','
        << t->GetWeight() << ','
        << (b->GetProcessDefinedStep() ? b->GetProcessDefinedStep()->GetProcessName() : "none") << '\n';
  }
};
StepLog gSteps;

// ------------------------------------------------------------------ spectrum
// Tabulated differential fluence f(E) sampled as a PDF ∝ f(E). A fine log grid
// with log-log interpolation gives both the sampler CDF and the integral Phi.
class Spectrum {
public:
  void load(const std::string& path) {
    std::ifstream in(path);
    if (!in) { G4cerr << "cannot open spectrum " << path << G4endl; std::exit(2); }
    std::vector<double> e, f;
    std::string line;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream ss(line);
      double ee, ff;
      if (ss >> ee >> ff && ee > 0 && ff > 0) { e.push_back(ee); f.push_back(ff); }
    }
    if (e.size() < 2) { G4cerr << "spectrum needs >=2 positive points\n"; std::exit(2); }
    fE = e; fF = f;
    // Fine log grid spanning the table; log-log interpolate f.
    const int M = 4000;
    double lemin = std::log(e.front()), lemax = std::log(e.back());
    fGridE.resize(M); fCdf.resize(M);
    double cum = 0.0, integral = 0.0, prevE = 0.0, prevF = 0.0;
    for (int i = 0; i < M; ++i) {
      double le = lemin + (lemax - lemin) * i / (M - 1);
      double E = std::exp(le);
      double F = loglog(e, f, E);
      fGridE[i] = E;
      if (i > 0) {
        double dE = E - prevE;
        double favg = 0.5 * (F + prevF);
        cum += favg * dE;
        integral += favg * dE;
      }
      fCdf[i] = cum;
      prevE = E; prevF = F;
    }
    fIntegral = integral;                 // Phi_total [/cm^2/day]
    for (auto& c : fCdf) c /= (cum > 0 ? cum : 1.0);
  }
  double integral() const { return fIntegral; }
  // SOURCE_SAMPLING=loguniform: draw E log-uniformly over the table and return
  // the weight f(E) E ln(Emax/Emin) / Phi that restores the spectrum. Every
  // energy is launched, so no part of the source (or its secondaries) is cut.
  double sample_loguniform(double& w) const {
    double lo = std::log(fGridE.front()), hi = std::log(fGridE.back());
    double E = std::exp(lo + (hi - lo) * G4UniformRand());
    w = fValue(E) * E * (hi - lo) / fIntegral;
    return E;
  }
  double fValue(double E) const { return loglog(fE, fF, E); }
  double sample() const {
    double xi = G4UniformRand();
    // binary search in normalized CDF
    int lo = 0, hi = (int)fCdf.size() - 1;
    while (lo + 1 < hi) { int m = (lo + hi) / 2; if (fCdf[m] < xi) lo = m; else hi = m; }
    double c0 = fCdf[lo], c1 = fCdf[hi];
    double t = (c1 > c0) ? (xi - c0) / (c1 - c0) : 0.0;
    return fGridE[lo] + t * (fGridE[hi] - fGridE[lo]);
  }
private:
  static double loglog(const std::vector<double>& e, const std::vector<double>& f, double E) {
    if (E <= e.front()) return f.front();
    if (E >= e.back()) return f.back();
    int i = 0; while (i + 1 < (int)e.size() && e[i + 1] < E) ++i;
    double t = (std::log(E) - std::log(e[i])) / (std::log(e[i + 1]) - std::log(e[i]));
    return std::exp(std::log(f[i]) + t * (std::log(f[i + 1]) - std::log(f[i])));
  }
  std::vector<double> fGridE, fCdf, fE, fF;
  double fIntegral = 0.0;
};

// ------------------------------------------------------------- geometry
class Detector : public G4VUserDetectorConstruction {
public:
  G4LogicalVolume* fSi = nullptr;
  double fRshield_mm, fRdet_mm, fRsource_mm;
  std::string fGeom;         // "sphere" (default) | "shell" | "box" (slab)
  double fRouter_mm;         // outer shield radius: R (sphere) or R_det + R (shell)
  double fShieldT_mm, fDetT_mm, fSlabL_mm, fSrcGap_mm;
  std::vector<std::pair<std::string, double>> fLayers; // SHIELD_LAYERS, outside in [mm]
  std::vector<const G4Material*> fShieldMaterials;
  Detector() {
    fGeom = envs("GEOMETRY", "sphere");
    fRshield_mm = envd("SPHERE_RADIUS_MM", 1.0);
    std::stringstream layers(envs("SHIELD_LAYERS", ""));
    for (std::string l; std::getline(layers, l, ',');) {
      const auto c = l.find(':');
      if (fGeom != "shell" || c == std::string::npos) { std::cerr << "bad SHIELD_LAYERS\n"; std::exit(2); }
      fLayers.emplace_back(l.substr(0, c), std::stod(l.substr(c + 1)));
    }
    if (!fLayers.empty()) {
      fRshield_mm = 0.0;
      for (const auto& l : fLayers) fRshield_mm += l.second;
    }
    fRdet_mm    = envd("DET_RADIUS_MM", 0.05);
    fRouter_mm  = fGeom == "shell" ? fRdet_mm + fRshield_mm : fRshield_mm;
    if (fGeom == "cavity") fRouter_mm = envd("CAVITY_RADIUS_MM", 10.0) + fRshield_mm;
    fRsource_mm = fRouter_mm + envd("SOURCE_GAP_MM", 0.5);
    // Slab (box) parameters, matching the SRTC slab: Al thickness, thin Si behind,
    // large lateral extent (near-infinite), source just in front of the Al.
    fShieldT_mm = envd("SHIELD_THICK_MM", fRshield_mm);
    fDetT_mm    = envd("DET_THICK_MM", 0.2);
    fSlabL_mm   = envd("SLAB_LATERAL_MM", 200.0);
    fSrcGap_mm  = envd("SOURCE_GAP_MM", 0.5);
  }
  G4VPhysicalVolume* Construct() override {
    auto* nist = G4NistManager::Instance();
    auto* vac = nist->FindOrBuildMaterial("G4_Galactic");
    // Shield material selectable via SHIELD_MATERIAL (NIST name, e.g. G4_Al,
    // G4_Fe, G4_W) for the Fe/W shielding-curve references.
    auto* al  = nist->FindOrBuildMaterial(fLayers.empty() ? envs("SHIELD_MATERIAL", "G4_Al") : fLayers[0].first);
    fShieldMaterials = {al};
    // Detector material (NIST name): G4_Si by default; G4_GALLIUM_ARSENIDE,
    // G4_Ge, ... for the displacement-damage references.
    auto* si  = nist->FindOrBuildMaterial(envs("DET_MATERIAL", "G4_Si"));
    if (!si) { std::cerr << "unknown DET_MATERIAL\n"; std::exit(2); }

    if (fGeom == "box") {
      // Slab: Al [0, T] then Si [T, T+d] in +z; source plane at z = -gap.
      double L = fSlabL_mm * mm, T = fShieldT_mm * mm, d = fDetT_mm * mm;
      double zw = (fSrcGap_mm + fShieldT_mm + fDetT_mm + 2.0) * mm;
      auto* wSolid = new G4Box("world", L, L, zw);
      auto* wLog = new G4LogicalVolume(wSolid, vac, "world");
      auto* wPhys = new G4PVPlacement(nullptr, {}, wLog, "world", nullptr, false, 0);
      auto* alSolid = new G4Box("al", L * 0.5, L * 0.5, T * 0.5);
      auto* alLog = new G4LogicalVolume(alSolid, al, "al");
      new G4PVPlacement(nullptr, {0, 0, T * 0.5}, alLog, "al", wLog, false, 0);
      auto* siSolid = new G4Box("si", L * 0.5, L * 0.5, d * 0.5);
      fSi = new G4LogicalVolume(siSolid, si, "SensitiveVolume");
      new G4PVPlacement(nullptr, {0, 0, T + d * 0.5}, fSi, "si", wLog, false, 0);
      return wPhys;
    }

    double worldR = (fRsource_mm + 1.0) * mm;
    auto* wSolid = new G4Sphere("world", 0, worldR, 0, twopi, 0, pi);
    auto* wLog = new G4LogicalVolume(wSolid, vac, "world");
    auto* wPhys = new G4PVPlacement(nullptr, {}, wLog, "world", nullptr, false, 0);

    auto* alSolid = new G4Sphere("al", 0, fRouter_mm * mm, 0, twopi, 0, pi);
    auto* alLog = new G4LogicalVolume(alSolid, al, "al");
    new G4PVPlacement(nullptr, {}, alLog, "al", wLog, false, 0);

    G4LogicalVolume* mother = alLog;
    double r_mm = fRouter_mm;
    for (size_t i = 1; i < fLayers.size(); ++i) {
      r_mm -= fLayers[i - 1].second;
      auto* m = nist->FindOrBuildMaterial(fLayers[i].first);
      if (!m) { std::cerr << "unknown material in SHIELD_LAYERS\n"; std::exit(2); }
      fShieldMaterials.push_back(m);
      auto* in = new G4LogicalVolume(new G4Sphere("layer", 0, r_mm * mm, 0, twopi, 0, pi), m, "layer");
      new G4PVPlacement(nullptr, {}, in, "layer", mother, false, 0);
      mother = in;
    }
    if (fGeom == "cavity") {
      auto* cs = new G4Sphere("cav", 0, envd("CAVITY_RADIUS_MM", 10.0) * mm, 0, twopi, 0, pi);
      mother = new G4LogicalVolume(cs, vac, "cav");
      new G4PVPlacement(nullptr, {}, mother, "cav", alLog, false, 0);
      const double k = envd("DET_DENSITY_SCALE", 1.0);
      if (k != 1.0) {
        auto* thin = new G4Material("thin_detector", si->GetDensity() * k, 1);
        thin->AddMaterial(si, 1.0);
        si = thin;
      }
    }
    auto* siSolid = new G4Sphere("si", 0, fRdet_mm * mm, 0, twopi, 0, pi);
    fSi = new G4LogicalVolume(siSolid, si, "SensitiveVolume");
    new G4PVPlacement(nullptr, {}, fSi, "si", mother, false, 0);
    return wPhys;
  }
};

// -------------------------------------------------------------- primary
class Primary : public G4VUserPrimaryGeneratorAction {
public:
  Primary(const Detector* det, const Spectrum* spec) : fDet(det), fSpec(spec) {
    fGun = new G4ParticleGun(1);
    auto* pt = G4ParticleTable::GetParticleTable();
    fGun->SetParticleDefinition(pt->FindParticle(envs("PARTICLE", "proton")));
  }
  ~Primary() override { delete fGun; }
  void GeneratePrimaries(G4Event* evt) override {
    if (fDet->fGeom == "box") {
      // Slab: normal-incidence pencil at the Al front face (z = 0), on axis,
      // matching the SRTC slab source (one primary per history, +z).
      fGun->SetParticlePosition(G4ThreeVector(0, 0, -1e-3 * mm));
      // SOURCE_ANGULAR=cosine: the current an isotropic field drives through
      // the front face (cosine law about +z). On a laterally infinite slab a
      // pencil at one point scores, over the whole detector plane, what a
      // uniform illumination scores per unit area: with J = Phi/4 primaries
      // per cm2, dose = (edep / N) (Phi / 4) / (rho d).
      static const bool cosine = envs("SOURCE_ANGULAR", "") == "cosine";
      if (cosine) {
        double ct = std::sqrt(G4UniformRand()), st = std::sqrt(1 - ct * ct);
        double ph = twopi * G4UniformRand();
        fGun->SetParticleMomentumDirection(
            G4ThreeVector(st * std::cos(ph), st * std::sin(ph), ct));
      } else {
        fGun->SetParticleMomentumDirection(G4ThreeVector(0, 0, 1));
      }
      static const bool logu = envs("SOURCE_SAMPLING", "") == "loguniform";
      double w = 1.0;
      fGun->SetParticleEnergy((logu ? fSpec->sample_loguniform(w) : fSpec->sample()) * MeV);
      fGun->GeneratePrimaryVertex(evt);
      if (logu) evt->GetPrimaryVertex(0)->SetWeight(w);
      return;
    }
    double Rs = fDet->fRsource_mm * mm;
    // Uniform point on the source sphere.
    double cost = 2.0 * G4UniformRand() - 1.0, sint = std::sqrt(1 - cost * cost);
    double phi = twopi * G4UniformRand();
    G4ThreeVector pos(Rs * sint * std::cos(phi), Rs * sint * std::sin(phi), Rs * cost);
    G4ThreeVector inward = -pos.unit();
    // Cosine-law direction about the inward normal (Lambertian).
    double ct = std::sqrt(G4UniformRand()), st = std::sqrt(1 - ct * ct);
    double ph = twopi * G4UniformRand();
    G4ThreeVector local(st * std::cos(ph), st * std::sin(ph), ct);
    // Rotate local +z onto the inward normal.
    G4ThreeVector u = inward.orthogonal().unit();
    G4ThreeVector v = inward.cross(u);
    G4ThreeVector dir = local.x() * u + local.y() * v + local.z() * inward;
    fGun->SetParticlePosition(pos);
    fGun->SetParticleMomentumDirection(dir.unit());
    static const bool logu = envs("SOURCE_SAMPLING", "") == "loguniform";
    double w = 1.0;
    fGun->SetParticleEnergy((logu ? fSpec->sample_loguniform(w) : fSpec->sample()) * MeV);
    fGun->GeneratePrimaryVertex(evt);
    if (logu) evt->GetPrimaryVertex(0)->SetWeight(w);
  }
private:
  G4ParticleGun* fGun;
  const Detector* fDet;
  const Spectrum* fSpec;
};

// ------------------------------------------------------------- scoring
class RunAct;
class Stepping : public G4UserSteppingAction {
public:
  Stepping(const Detector* det, RunAct* ra) : fDet(det), fRun(ra) {}
  void UserSteppingAction(const G4Step* step) override;
private:
  const Detector* fDet;
  RunAct* fRun;
};

class RunAct : public G4UserRunAction {
public:
  G4Accumulable<G4double> fEdep{"Edep", 0.0};
  // Track-length estimator of the energy deposit: sum over charged steps in the
  // detector of len x unrestricted electronic dE/dx (capped at the pre-step
  // kinetic energy). Scores on every crossing, so a tiny detector -- a point --
  // is affordable where the edep tally is not (see POINT REFERENCE in README).
  G4Accumulable<G4double> fEdepTl{"EdepTl", 0.0};
  // Sum of len [cm] x NIEL [MeV cm2/g] in the detector: protons, electrons, neutrons.
  G4Accumulable<G4double> fNielP{"NielP", 0.0};
  G4Accumulable<G4double> fNielE{"NielE", 0.0};
  G4Accumulable<G4double> fNielN{"NielN", 0.0};
  const Detector* fDet;
  RunAct(const Detector* det) : fDet(det) {
    G4AccumulableManager::Instance()->RegisterAccumulable(fEdep);
    G4AccumulableManager::Instance()->RegisterAccumulable(fEdepTl);
    G4AccumulableManager::Instance()->RegisterAccumulable(fNielP);
    G4AccumulableManager::Instance()->RegisterAccumulable(fNielE);
    G4AccumulableManager::Instance()->RegisterAccumulable(fNielN);
  }
  void BeginOfRunAction(const G4Run*) override {
    G4AccumulableManager::Instance()->Reset();
  }
  void EndOfRunAction(const G4Run* run) override {
    G4AccumulableManager::Instance()->Merge();
    if (!IsMaster()) return;
    G4int n = run->GetNumberOfEvent();
    G4double edepMeV = fEdep.GetValue() / MeV;
    G4double massG = fDet->fSi->GetMass() / (kg) * 1000.0; // g
    G4double rsCm = fDet->fRsource_mm * 0.1;                // mm -> cm
    std::cout << "RESULT"
              << " r_shield_mm=" << fDet->fRshield_mm
              << " r_det_mm=" << fDet->fRdet_mm
              << " r_outer_mm=" << fDet->fRouter_mm
              << " r_source_cm=" << rsCm
              << " n=" << n
              << " edep_MeV=" << edepMeV
              << " edep_tl_MeV=" << fEdepTl.GetValue() / MeV
              << " si_mass_g=" << massG
              << " det_volume_cm3=" << fDet->fSi->GetSolid()->GetCubicVolume() / cm3
              << " niel_p_MeV_cm3_per_g=" << fNielP.GetValue()
              << " niel_e_MeV_cm3_per_g=" << fNielE.GetValue()
              << " niel_n_MeV_cm3_per_g=" << fNielN.GetValue()
              << std::endl;
    // Differential flux spectrum CSV (track-length per source, per species).
    std::string specOut = envs("SPECTRUM_OUT", "");
    if (!specOut.empty()) {
      std::ofstream out(specOut);
      out << "species,e_lo_MeV,e_hi_MeV,e_mid_MeV,tracklen_mm_per_src\n";
      std::lock_guard<std::mutex> lk(gFlux.mtx);
      for (auto& kv : gFlux.flux)
        for (int i = 0; i < gFlux.NB; ++i) {
          double lo = gFlux.blo(i), hi = gFlux.bhi(i);
          out << kv.first << "," << lo << "," << hi << "," << std::sqrt(lo * hi)
              << "," << kv.second[i] / n << "\n";
        }
      std::cout << "wrote spectrum -> " << specOut << std::endl;
    }
  }
};

// RANGE_ROULETTE. The range is Geant4's own (restricted, so longer than the CSDA
// range) with 30% on top for straggling; it only chooses who plays the roulette,
// the weights keep every mean unchanged.
// Behind several materials the range is the longest (in mm) in any of them.
static void rangeRoulette(const G4Step* step, double rdet_mm, const std::vector<const G4Material*>& shield) {
  static const double n = envd("RANGE_ROULETTE", 1.0);
  static const bool on = n > 1.0 && envs("GEOMETRY", "") == "shell";
  G4Track* t = step->GetTrack();
  if (!on || t->GetDefinition() != G4Electron::Definition() || t->GetTrackStatus() != fAlive) return;
  const G4Material* mat = t->GetMaterial();
  if (mat->GetDensity() < 0.1 * g / cm3) return; // the vacuum outside: no range to spend
  const double w0 = G4RunManager::GetRunManager()->GetCurrentEvent()->GetPrimaryVertex(0)->GetWeight();
  if (t->GetWeight() > 1.5 * w0) return; // has played
  const double dist = t->GetPosition().mag() / mm - rdet_mm;
  if (dist <= 0.0) return;
  constexpr int NT = 600;
  const double lo = std::log(1e-3), hi = std::log(12.0);
  static thread_local std::vector<double> tab;
  if (tab.empty()) {
    G4EmCalculator calc;
    for (int i = 0; i < NT; ++i) {
      double r = 0.0;
      for (const auto* m : shield)
        r = std::max(r, calc.GetRangeFromRestricteDEDX(
                            std::exp(lo + (hi - lo) * i / (NT - 1)) * MeV, G4Electron::Definition(), m) / mm);
      tab.push_back(1.3 * r);
    }
  }
  const double e = t->GetKineticEnergy() / MeV;
  if (e >= 12.0) return;
  const int i = e <= 1e-3 ? 0 : std::min(NT - 1, int(std::ceil((std::log(e) - lo) / (hi - lo) * (NT - 1))));
  if (tab[i] >= dist) return;
  if (G4UniformRand() * n < 1.0) t->SetWeight(t->GetWeight() * n);
  else t->SetTrackStatus(fStopAndKill);
}

void Stepping::UserSteppingAction(const G4Step* step) {
  if (gSteps.on) gSteps.add(step);
  rangeRoulette(step, fDet->fRdet_mm, fDet->fShieldMaterials);
  // Single-primary track dump: the primary proton (track 1, parent 0), post-step
  // depth + pre-step KE, mirroring the SRTC waypoint dump columns.
  if (gDump.on && step->GetTrack()->GetTrackID() == 1
      && step->GetTrack()->GetParentID() == 0) {
    static thread_local int idx = 0;
    static thread_local double path = 0.0, prevE = -1.0;
    double z = step->GetPostStepPoint()->GetPosition().z() / mm;
    double e = step->GetPostStepPoint()->GetKineticEnergy() / MeV;
    path += step->GetStepLength() / mm;
    if (prevE < 0.0) prevE = step->GetPreStepPoint()->GetKineticEnergy() / MeV;
    std::lock_guard<std::mutex> lk(gDump.mtx);
    gDump.out << idx << "," << z << "," << path << "," << e << "," << (e - prevE)
              << ",Step\n";
    prevE = e; ++idx;
  }
  if (step->GetPreStepPoint()->GetTouchableHandle()->GetVolume()->GetLogicalVolume() == fDet->fSi) {
    const double wt = step->GetTrack()->GetWeight();
    fRun->fEdep += step->GetTotalEnergyDeposit() * wt;
    const G4ParticleDefinition* pd = step->GetTrack()->GetParticleDefinition();
    if (pd->GetPDGCharge() != 0.0 && step->GetStepLength() > 0.0) {
      static thread_local G4EmCalculator calc;
      const G4double ek = step->GetPreStepPoint()->GetKineticEnergy();
      const G4double dedx = calc.ComputeElectronicDEDX(
          ek, pd, step->GetPreStepPoint()->GetMaterial());
      fRun->fEdepTl += std::min(step->GetStepLength() * dedx, ek) * wt;
    }
    // Track-length flux spectrum in the Si detector (per species), matching SRTC.
    double len = step->GetStepLength() / mm;
    if (len > 0.0) {
      double e = step->GetPreStepPoint()->GetKineticEnergy() / MeV;
      const double ePost = step->GetPostStepPoint()->GetKineticEnergy() / MeV;
      if (gNielP.on && pd == G4Proton::Definition())
        fRun->fNielP += len * 0.1 * gNielP.mean(pd, step->GetPreStepPoint()->GetMaterial(), ePost, e) * wt;
      if (gNielE.on && pd == G4Electron::Definition())
        fRun->fNielE += len * 0.1 * gNielE.mean(pd, step->GetPreStepPoint()->GetMaterial(), ePost, e) * wt;
      // A neutron does not slow along its path: NIEL at its energy.
      if (gNielN.on && pd == G4Neutron::Definition())
        fRun->fNielN += len * 0.1 * gNielN.eval(e) * wt;
      gFlux.add(step->GetTrack()->GetParticleDefinition()->GetParticleName(), e, len * wt);
    }
  }
}

class ActionInit : public G4VUserActionInitialization {
public:
  ActionInit(const Detector* det, const Spectrum* spec) : fDet(det), fSpec(spec) {}
  void BuildForMaster() const override { SetUserAction(new RunAct(fDet)); }
  void Build() const override {
    SetUserAction(new Primary(fDet, fSpec));
    auto* ra = new RunAct(fDet);
    SetUserAction(ra);
    SetUserAction(new Stepping(fDet, ra));
  }
private:
  const Detector* fDet;
  const Spectrum* fSpec;
};

// ---------------------------------------------------------------- main
int main() {
  CLHEP::HepRandom::setTheSeed(envl("SEED", 1));
  { std::string td = envs("TRACK_DUMP", ""); if (!td.empty()) gDump.open(td); }
  { std::string sl = envs("STEP_LOG", ""); if (!sl.empty()) gSteps.open(sl); }
  static Spectrum spec;
  spec.load(envs("SPECTRUM_FILE", ""));
  gNielP.load("NIEL_PROTON_CSV");
  gNielE.load("NIEL_ELECTRON_CSV");
  gNielN.load("NIEL_NEUTRON_CSV");

  auto* rm = G4RunManagerFactory::CreateRunManager();
  auto* det = new Detector();
  rm->SetUserInitialization(det);

  G4PhysListFactory factory;
  auto* physList = factory.GetReferencePhysList(envs("PHYSLIST", "FTFP_BERT_EMZ"));
  // PROD_CUT_UM: secondary production cut [um] (Geant4's default is 700 um when
  // unset). At the default, delta electrons and bremsstrahlung photons whose
  // range is under 0.7 mm are not made and their energy is deposited on the
  // spot, which matters when the detector is tens of micrometres across.
  if (const double cutUm = envd("PROD_CUT_UM", 0.0); cutUm > 0.0) {
    G4ProductionCutsTable::GetProductionCutsTable()->SetEnergyRange(100.0 * eV, 100.0 * TeV);
    physList->SetDefaultCutValue(cutUm * um);
  }
  rm->SetUserInitialization(physList);

  rm->SetUserInitialization(new ActionInit(det, &spec));
  if (const long nsplit = envl("BREM_SPLIT", 1); nsplit > 1) {
    G4EmParameters::Instance()->ActivateSecondaryBiasing(
        "eBrem", "DefaultRegionForTheWorld", double(nsplit), 100.0 * TeV);
    std::cout << "BIASING eBrem split=" << nsplit << std::endl;
  }
  rm->Initialize();
  // Report the spectrum integral (Phi_total) once for the driver.
  std::cout << "SPECTRUM phi_total_per_cm2=" << spec.integral() << std::endl;
  rm->BeamOn(envl("N_EVENTS", 100000));
  delete rm;
  return 0;
}
