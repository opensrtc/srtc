//! Thin-target secondary-species production: single-collision checks that
//! localize a nuclear-data or processing bug in seconds.
//!
//! A deep-penetration integral test (dose behind 30 g/cm², say) folds every
//! production channel, every transport step and every species together, so
//! when it moves it does not say which. Here a mono pencil beam crosses a slab
//! of about 1 g/cm² — thin enough that most primaries collide at most once —
//! and each secondary species is counted on its own:
//!
//! | material | slab | g/cm² |
//! |---|---|---|
//! | Al | 4.0 mm | 1.08 |
//! | Fe | 1.3 mm | 1.02 |
//! | W  | 0.5 mm | 0.97 |
//!
//! ## 1. Library consistency (tight)
//!
//! SRTC 3D multigroup forward against the multigroup library it reads. Surface
//! detectors on the slab's two faces count every particle leaving it, per
//! coupled group. Photons and neutrons escape a thin slab almost entirely, so
//! their leakage per source must equal the library's production
//! `∫ Σ_{g'∈species} T_forward(0, g(E(x)), g') dx` along the primary's CSDA path
//! (each step at the group the tracker would use), times the primary's survival
//! `exp(−∫σ_nuc dx)` with `σ_nuc = σ_t − T(g,g) − T(g,g+1)` (the tracker's
//! nuclear split), times each secondary group's escape probability from a slab
//! with the library's own removal cross section (`σ_t` minus the in-species
//! row; uniform isotropic source, `(1 − 2E₃(μτ))/(2μτ)`). That correction is
//! under 1% except for tungsten photons (up to 20%). Light ions stop in the
//! slab, so for them the check is energy: deposit (species-filtered dose mesh)
//! plus kinetic energy leaving the faces against `∫ Σ T(g,g')·E_g' dx`.
//!
//! The 1D continuous-energy engine (`TransportEngine`, pointwise tables — the
//! other processing of the same JENDL-5 evaluation) runs the same slab
//! straight-ahead, and its neutrons per incident proton are held to the
//! library and to the 3D leakage.
//!
//! ## 2. Geant4 (looser)
//!
//! The same slab with the 0.2 mm Si detector behind it, 200 mm wide as in
//! Geant4's `box` geometry: per-species track length in the Si per source and
//! the Si energy deposit against `FTFP_BERT_EMZ`
//! (`geant4/sphere_dose/reference/thin_*`, `scripts/run_thin_species.py`,
//! 10 × 10⁶ events, chunk standard errors in the files). Geant4's nuclear models
//! are not JENDL-5, so tens of percent in light-ion yields are expected.
//!
//! ## What it found (2026-12-03; re-measured 2026-12-04 with the MF6 neutron data)
//!
//! Seeds 1–4; full tables above each band list. Agreements first:
//!
//! * 100 and 400 MeV protons on Al, Fe, W: photon leakage 0.995–1.018 and
//!   neutron leakage 0.991–1.012 of the library (sd ≤ 3%, W 400 MeV γ 6%);
//!   light-ion energy 0.89–1.05 (sd 3–18%: a few thousand sampled products).
//!   p+Al 100 MeV: γ 1.006, n 1.012; 400 MeV: γ 1.018, n 1.001.
//! * The 1D engine's neutrons per proton are 0.976–1.034 of the multigroup
//!   library and 0.965–1.033 of the 3D leakage: the pointwise and multigroup
//!   processings of JENDL-5 agree on p → n to ~3%.
//! * Geant4: proton fluence 0.994–0.997, Si deposit 0.986–1.011.
//!
//! Disagreements — each pinned at its measured value with an `#[ignore]`d
//! target that flips green when it is fixed:
//!
//! * **3D forward proton nuclear production fades below ~20 MeV.** A stopping
//!   20 MeV proton makes 0.58 / 0.57 (Al / W) of the library's photons, 0.65 /
//!   0.54 of its neutrons, 0.57 of its light-ion energy (Al). In a 0.01 cm Al
//!   slab (one seed, 10⁶ histories) γ leakage / library is 0.89 at 20 MeV, 0.61
//!   at 15, 0.51 at 12, 0.19 at 9 MeV, neutrons alike — while 100–400 MeV
//!   agree. The library's own σ_nuc there is fine (0.010–0.016 cm²/g, 0.1% of
//!   σ_t, which the CSDA neighbour dominates); the deficit is in the tracker.
//! * **Neutron-beam secondaries (fixed 2026-12-06).** 100 MeV neutrons made
//!   0.16–0.30 of the library's photons and proton energy: the forward neutron
//!   survival was `same/σ_t` clamped at 1 while the row carries the (n,xn)
//!   multiplicity, and a neutron's cross-block products carried its own
//!   weight. Now 0.98–1.05 of the library (pinned at that, below); below 20 MeV
//!   the library itself carries n → γ from every channel's MF6 since the same
//!   day.
//! * **Library: no neutron → light-ion columns** (n → α / ³He / d / t are
//!   zero), so a neutron beam makes no light ions in SRTC; Geant4 has them.
//! * **1D engine: no photons from 100 MeV protons** (0 transmitted, 1 keV
//!   tally floor) while at 400 MeV it transmits 0.99 of the library's photons.
//! * **Geant4, 100 MeV protons: SRTC light-ion fluence in the Si is 2–31×
//!   Geant4's** (α 10–11×, ³He 4–9×, d 2.4–3.2×, t 12–31×), while at 400 MeV
//!   (where the library's light-ion channels are Geant4 tables) α 0.74, d 0.96.
//!   SRTC's 100 MeV light-ion yields follow its library (check 1), whose p+Al
//!   cross sections are of the measured magnitude (α ~0.19 b, d ~0.06 b,
//!   t ~0.012 b), so this is JENDL-5 against Geant4's Bertini evaporation,
//!   and a third reference has to arbitrate. Neutrons 1.63× (Al) / 1.07 (Fe) /
//!   0.85 (W), photons 0.72 (Al) / 0.92 (Fe) / 1.59 (W).
//! * **Geant4, electrons:** SRTC hadron runs transport no electrons
//!   (`CoupledMask::HadronsWithPhotons`): e⁻ fluence 0 against Geant4's δ-rays
//!   above its 0.7 mm production cut.
//! * **Geant4, 100 MeV neutrons:** Si deposit 1.7–2.0× Geant4's. A neutron
//!   collision deposits the material's kerma less the energy of the protons it
//!   banks (issue #32; until 2026-12-08 it deposited the neutron's whole energy
//!   loss, which the banked products carried away as well: 10–14×). What is
//!   left is the recoil plus the d / t / ³He / α the neutron makes, which the
//!   neutron row does not transport and which therefore stop where they are
//!   born instead of leaving a 0.2 mm layer. With that local term off the
//!   proton tracks alone read 0.68–0.92 of Geant4's total. Photons 0.78 (Al) /
//!   0.88 (Fe) / 1.67 (W), protons 1.18–1.55 (were 0.24–0.26 and 0.32–0.44
//!   before the neutron-beam fix above).
//!
//! Every comparison prints `SPM <key> srtc ref ratio` (eprintln), so a branch
//! can be compared against another (`--nocapture | grep SPM`). The p+Al 100 and
//! 400 MeV rows are there to judge proton-on-aluminium production changes.
//!
//! Overrides: `SRTC_SPECIES_SEED` (default 1), `SRTC_SPECIES_LIB_HIST`,
//! `SRTC_SPECIES_G4_HIST`; `SRTC_SPECIES_MEASURE=1` prints without asserting
//! (how the bands below were measured).
#![cfg(feature = "geometry_3d")]

use std::collections::BTreeMap;
use std::path::Path;

use geometry::DVec3;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::io::{
    GeometryConfig, HistorySamplingMode, PhysicsConfig, ScoringConfig, ShieldLayer,
    SimulationConfig, SourceConfig, SpectrumPoint, TransportConfig as Transport1d,
    TransportGeometry,
};
use srtc_rs::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
use srtc_rs::mc3d::detector::{DetectorBank, SurfaceDetector, SurfaceSide};
use srtc_rs::mc3d::forward_source::PencilBeamSource;
use srtc_rs::mc3d::mesh_tally::{MeshScore, MeshTally, MeshTallySpec};
use srtc_rs::mc3d::mgxs::MultigroupXs;
use srtc_rs::mc3d::slab::{build_shield_slab_geometry_with_material, SiDetectorMode};
use srtc_rs::mc3d::workflow::WorkflowRunner;
use srtc_rs::mc3d::{ParticleType, TransportMode};
use srtc_rs::physics::{MaterialKind, PhysicsTables};
use srtc_rs::transport::{RunRequest, TransportEngine};
use srtc_rs::validation::sphere_spectrum_dump::{
    slab_species_spectra, species_blocks, SlabSpeciesOptions,
};

const DATA: &str = "data/processed/jendl-5";

/// Forward worker count. Fixed, so a seed gives the same sample on any machine
/// (the runner cuts histories into 4 chunks per job, each with its own stream).
const JOBS: usize = 24;

/// Species blocks in `species_blocks` order.
const SPECIES: [&str; 8] = [
    "e-", "gamma", "proton", "neutron", "alpha", "He3", "deuteron", "triton",
];
/// Energy-balance species and their dose-mesh particle names.
const MESH_SPECIES: [(&str, &str); 5] = [
    ("proton", "proton"),
    ("alpha", "alpha"),
    ("He3", "he3"),
    ("deuteron", "deuteron"),
    ("triton", "triton"),
];

fn libraries() -> Option<(MultigroupData, PhysicsTables)> {
    let dir = Path::new(DATA);
    if !dir.join("multigroup_coupled.h5").is_file() || !dir.join("em_stopping.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("physics libraries ({DATA}) unavailable"));
        return None;
    }
    let mg = MultigroupData::load(dir).expect("multigroup");
    for mat in [MaterialKind::Al, MaterialKind::Iron, MaterialKind::Tungsten] {
        if mg.material(mat.id()).is_none() {
            srtc_rs::testsupport::note_skip(&format!(
                "multigroup library has no {} block",
                mat.slug()
            ));
            return None;
        }
    }
    if !mg.materials[0].has_hydrogen_ions() {
        srtc_rs::testsupport::note_skip(
            "multigroup library predates schema 3 (no d/t blocks) — rebuild with \
             `srtc data build-multigroup`",
        );
        return None;
    }
    let tables = PhysicsTables::load(dir).expect("pointwise tables");
    Some((mg, tables))
}

fn envu(k: &str, d: u64) -> u64 {
    std::env::var(k)
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(d)
}

fn seed() -> u64 {
    envu("SRTC_SPECIES_SEED", 1)
}

fn measuring() -> bool {
    std::env::var("SRTC_SPECIES_MEASURE").is_ok_and(|v| v == "1")
}

/// Thin-slab thickness [cm] per material (~1 g/cm²).
fn slab_cm(mat: MaterialKind) -> f64 {
    if mat == MaterialKind::Al {
        0.4
    } else if mat == MaterialKind::Iron {
        0.13
    } else {
        0.05
    }
}

fn mat_tag(mat: MaterialKind) -> &'static str {
    if mat == MaterialKind::Al {
        "Al"
    } else if mat == MaterialKind::Iron {
        "Fe"
    } else {
        "W"
    }
}

fn particle_tag(p: ParticleType) -> &'static str {
    if p == ParticleType::Neutron {
        "n"
    } else {
        "p"
    }
}

// ---------------------------------------------------------------------------
// Banded comparison bookkeeping
// ---------------------------------------------------------------------------

/// Collects one test's comparisons: prints each, records it for the ledger
/// and, unless measuring, holds it to its band.
struct Gate<'a> {
    bands: &'a [(&'a str, f64, f64)],
    failures: Vec<String>,
}

impl<'a> Gate<'a> {
    fn new(bands: &'a [(&'a str, f64, f64)]) -> Self {
        Self {
            bands,
            failures: Vec::new(),
        }
    }

    fn check(&mut self, key: &str, what: &str, srtc: f64, reference: f64) {
        let ratio = srtc / reference;
        eprintln!("SPM {key} {srtc:.5e} {reference:.5e} {ratio:.4}");
        let Some(&(_, lo, hi)) = self.bands.iter().find(|(k, _, _)| *k == key) else {
            if !measuring() {
                self.failures.push(format!("{key}: no band"));
            }
            return;
        };
        srtc_rs::testsupport::record_comparison(what, srtc, reference, lo, hi);
        if !measuring() && !(lo..=hi).contains(&ratio) {
            self.failures.push(format!(
                "{key}: SRTC {srtc:.4e} / reference {reference:.4e} = {ratio:.3} outside [{lo}, {hi}]"
            ));
        }
    }

    fn finish(self, what: &str) {
        assert!(
            self.failures.is_empty(),
            "{what}:\n{}",
            self.failures.join("\n")
        );
    }
}

// ---------------------------------------------------------------------------
// 3D thin-slab leakage run
// ---------------------------------------------------------------------------

fn runner_config(n_histories: usize) -> TransportConfig {
    TransportConfig {
        mesh_tallies: Vec::new(),
        charging: Default::default(),
        displacement_damage: Default::default(),
        mode: TransportMode::Forward,
        workflow: WorkflowMode::PureForward,
        weight: WeightConfig::default(),
        n_histories,
        output_path: "unused.h5".into(),
        geometry_path: "unused.mcnp".into(),
        xs_path: DATA.into(),
        source_path: DATA.into(),
        track_output: None,
        seed: None,
        forward_source: None,
        source_sampling: HistorySamplingMode::Population,
    }
}

struct Leakage {
    /// Particles leaving the slab (either face) per source, per coupled group.
    per_group: Vec<f64>,
    /// Energy deposited in the slab per source [MeV], by `MESH_SPECIES`.
    deposit: [f64; 5],
}

/// Mono pencil beam through the bare slab; surface detectors on both faces.
fn slab_leakage(
    mg: &MultigroupData,
    tables: &PhysicsTables,
    particle: ParticleType,
    e0: f64,
    mat: MaterialKind,
    histories: usize,
) -> Leakage {
    let t_cm = slab_cm(mat);
    let (mut geometry, _) =
        build_shield_slab_geometry_with_material(t_cm, 1.0e-4, 5.0, SiDetectorMode::Thin, mat);
    // The builder registers only the exit plane (surface 2); the tracker scores
    // surface detectors on registered surfaces only.
    geometry
        .detectors
        .push(geometry::Detector::surface(2, "front", 1));
    let xs = MultigroupXs::for_species(mg, particle).expect("xs");
    let ng = mg.material(mat.id()).expect("material").n_total;
    let mut bank = DetectorBank::new();
    // Surface normals are +z: leaving through the front is the inward side.
    let mut front = SurfaceDetector::new(1, "front", 1, ng);
    front.n_sides = SurfaceSide::Inward;
    let mut back = SurfaceDetector::new(2, "back", 2, ng);
    back.n_sides = SurfaceSide::Outward;
    bank.surface_detectors.push(front);
    bank.surface_detectors.push(back);
    for (_, name) in MESH_SPECIES {
        let spec = MeshTallySpec {
            name: name.into(),
            origin: [-50.0, -50.0, 0.0],
            size: [100.0, 100.0, t_cm],
            bins: [1, 1, 1],
            score: vec![MeshScore::Dose],
            particles: vec![name.into()],
        };
        bank.mesh_tallies
            .push(MeshTally::new(&spec, &geometry, &xs).expect("mesh"));
    }
    let mut runner = WorkflowRunner::new(
        runner_config(histories),
        geometry,
        Box::new(xs),
        Some(tables.clone()),
        bank,
    );
    runner.n_jobs = JOBS;
    runner.particle_type = particle;
    runner.forward_pencil_beam = Some(PencilBeamSource::new(
        DVec3::new(0.0, 0.0, -0.5),
        DVec3::Z,
        e0,
        1.0,
        particle,
    ));
    let mut rng = ChaCha8Rng::seed_from_u64(seed());
    runner.run(&mut rng);
    let nn = histories as f64;
    let d = &runner.detectors;
    let per_group = (0..ng)
        .map(|g| {
            (d.surface_detectors[0].current_tally[0][g]
                + d.surface_detectors[1].current_tally[1][g])
                / nn
        })
        .collect();
    let mut deposit = [0.0; 5];
    for (k, mesh) in d.mesh_tallies.iter().enumerate() {
        deposit[k] = mesh.dose[0] * mesh.voxel_mass_g[0] / nn;
    }
    Leakage { per_group, deposit }
}

// ---------------------------------------------------------------------------
// Library expectation
// ---------------------------------------------------------------------------

/// E₃(x) = ∫₀¹ u·e^{−x/u} du.
fn e3(x: f64) -> f64 {
    if x <= 0.0 {
        return 0.5;
    }
    let n = 2000;
    let h = 1.0 / n as f64;
    let f = |u: f64| if u <= 0.0 { 0.0 } else { u * (-x / u).exp() };
    let mut s = f(0.0) + f(1.0);
    for k in 1..n {
        s += f(k as f64 * h) * if k % 2 == 1 { 4.0 } else { 2.0 };
    }
    s * h / 3.0
}

/// Escape probability from a slab `tau` [g/cm²] thick of an isotropic source
/// uniform in depth, removal coefficient `mu` [cm²/g].
fn p_escape(mu: f64, tau: f64) -> f64 {
    let b = mu * tau;
    if b < 1e-9 {
        1.0
    } else {
        (1.0 - 2.0 * e3(b)) / (2.0 * b)
    }
}

/// Library production per source, in `species_blocks` order.
struct LibraryYield {
    /// Number escaping the slab (attenuation-corrected).
    escape: [f64; 8],
    /// Number produced.
    number: [f64; 8],
    /// Kinetic energy produced [MeV].
    energy: [f64; 8],
}

/// The library's secondary production in the thin slab for a mono beam (see
/// the module doc for the construction).
fn library_yield(
    mg: &MultigroupData,
    tables: &PhysicsTables,
    particle: ParticleType,
    e0: f64,
    mat: MaterialKind,
) -> LibraryYield {
    let m = mg.material(mat.id()).expect("material");
    let xs = MultigroupXs::for_species(mg, particle).expect("xs");
    let blocks = species_blocks(m);
    let en: Vec<f64> = m.group_energies().iter().map(|e| e / 1e6).collect();
    let tau = mat.density_g_cm3() * slab_cm(mat);
    let removal = |g: usize, lo: usize, hi: usize| {
        let same: f64 = (lo..hi).map(|to| m.forward(0, g, to)).sum();
        (m.sigma_total[g] - same).max(0.0)
    };
    let mut p_esc = vec![1.0; m.n_total];
    for (_, lo, hi) in blocks {
        for (g, p) in p_esc.iter_mut().enumerate().take(hi).skip(lo) {
            *p = p_escape(removal(g, lo, hi), tau);
        }
    }
    let primary_block = if particle == ParticleType::Neutron {
        3
    } else {
        2
    };
    let mut out = LibraryYield {
        escape: [0.0; 8],
        number: [0.0; 8],
        energy: [0.0; 8],
    };
    // Production at group `g` over `dx` g/cm² at primary weight `w`, skipping
    // the primary's own non-nuclear elements (self, CSDA neighbour).
    let add = |g: usize, dx: f64, w: f64, out: &mut LibraryYield| {
        for (k, (_, lo, hi)) in blocks.iter().enumerate() {
            for to in *lo..*hi {
                if k == primary_block && (to == g || to == g + 1) {
                    continue;
                }
                let t = m.forward(0, g, to) * dx * w;
                if t <= 0.0 {
                    continue;
                }
                out.number[k] += t;
                out.energy[k] += t * en[to];
                out.escape[k] += t * p_esc[to];
            }
        }
    };
    if particle == ParticleType::Neutron {
        add(xs.group_of_energy_for(e0, particle), tau, 1.0, &mut out);
        return out;
    }
    let block_end = blocks[primary_block].2;
    let (mut e, mut x, mut surv) = (e0, 0.0, 1.0);
    while x < tau && e > 0.5 {
        let de = (0.002 * e).max(0.01);
        let s = tables
            .stopping_power(particle, mat, e - 0.5 * de)
            .expect("stopping power");
        let dx = (de / s).min(tau - x);
        let g = xs.group_of_energy_for(e - 0.5 * dx * s, particle);
        let nb = if g + 1 < block_end {
            m.forward(0, g, g + 1)
        } else {
            0.0
        };
        let sig_nuc = (m.sigma_total[g] - m.forward(0, g, g) - nb).max(0.0);
        add(g, dx, surv * (-0.5 * sig_nuc * dx).exp(), &mut out);
        surv *= (-sig_nuc * dx).exp();
        x += dx;
        e -= dx * s;
    }
    out
}

// ---------------------------------------------------------------------------
// 1D engine
// ---------------------------------------------------------------------------

fn mono_line(e0: f64) -> Vec<SpectrumPoint> {
    let w = 5.0e-3 * e0;
    let phi = 1.0 / (2.0 * w);
    vec![
        SpectrumPoint {
            energy_mev: (e0 - w) * (1.0 - 1e-9),
            value: 0.0,
        },
        SpectrumPoint {
            energy_mev: e0 - w,
            value: phi,
        },
        SpectrumPoint {
            energy_mev: e0 + w,
            value: phi,
        },
        SpectrumPoint {
            energy_mev: (e0 + w) * (1.0 + 1e-9),
            value: 0.0,
        },
    ]
}

/// 1D straight-ahead forward MC of a mono proton beam: particles per source
/// leaving the back of the slab, by species (transmitted-spectrum tally, 1 keV
/// floor). Every 1D secondary moves forward, so for neutrons this is the
/// production.
fn transmitted_1d(e0: f64, mat: MaterialKind, histories: u64) -> BTreeMap<String, f64> {
    let mut densities = std::collections::HashMap::new();
    densities.insert("DET".to_string(), mat.density_g_cm3());
    let config = SimulationConfig {
        source: SourceConfig {
            particle: ParticleType::Proton,
            spectrum_csv: "inline".to_string(),
            spectrum_unit: "per_cm2_mev_interval".to_string(),
            spectrum_form: "differential".to_string(),
            spectrum_interpolation: "log_linear".to_string(),
            inline_spectrum: mono_line(e0),
            spectra: Vec::new(),
        },
        geometry: GeometryConfig {
            shield_material: mat,
            detector_material: mat,
            detector_thickness_cm: 1.0e-5,
            layers: Vec::<ShieldLayer>::new(),
            material_densities: densities,
            detector_material_name: "DET".to_string(),
        },
        scoring: ScoringConfig {
            detector_area_cm2: 1.0,
            detector_mass_kg: None,
            ..Default::default()
        },
        physics: PhysicsConfig {
            data_dir: DATA.to_string(),
            provider: "jendl".to_string(),
            stopping_mode: "total".to_string(),
            allow_effective_charge_scaling: false,
        },
        transport: Transport1d {
            geometry: TransportGeometry::StraightAhead,
            ion_min_energy_mev_per_nucleon: 0.1,
            separate_hi_secondary_tally: false,
            spectrum_tally_emin_mev: Some(1.0e-3),
            ..Transport1d::default()
        },
        energy_groups: Default::default(),
        raytrace: None,
        raytrace_curves: Default::default(),
        raytrace_spectra: Default::default(),
        mcnp_geometry: None,
    };
    let t0 = std::time::Instant::now();
    let engine = TransportEngine::new(config).expect("1D engine");
    let t_new = t0.elapsed().as_secs_f64();
    let r = engine
        .run(RunRequest::new(
            mat.density_g_cm3() * slab_cm(mat),
            histories,
            HistorySamplingMode::Population,
            seed(),
        ))
        .expect("1D run");
    eprintln!(
        "  1D engine: setup {t_new:.1} s, run {:.1} s",
        t0.elapsed().as_secs_f64() - t_new
    );
    let mut sums = BTreeMap::new();
    for row in &r.spectrum_rows {
        if let (Some(p), false) = (row.particle, row.hi_secondary) {
            *sums.entry(format!("{p:?}")).or_insert(0.0) += row.weighted_counts;
        }
    }
    sums
}

// ---------------------------------------------------------------------------
// Check 1: library consistency
// ---------------------------------------------------------------------------

/// One beam against the library: γ / n leakage counts and the light-ion (and,
/// for a neutron beam, proton) energy balance. Returns the 3D neutron leakage
/// and the library's neutron production, for the 1D comparison.
#[allow(clippy::too_many_arguments)]
fn library_case(
    gate: &mut Gate,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    particle: ParticleType,
    e0: f64,
    mat: MaterialKind,
    histories: usize,
    label: &str,
) -> (f64, f64) {
    let t0 = std::time::Instant::now();
    let leak = slab_leakage(mg, tables, particle, e0, mat, histories);
    let lib = library_yield(mg, tables, particle, e0, mat);
    let m = mg.material(mat.id()).expect("material");
    let blocks = species_blocks(m);
    let en: Vec<f64> = m.group_energies().iter().map(|e| e / 1e6).collect();
    let case = format!("{}{e0}_{}", particle_tag(particle), mat_tag(mat));
    eprintln!(
        "{case}: {histories} histories, {:.1} s; library production per source: \
         γ {:.4e} n {:.4e} p {:.4e} α {:.4e} ³He {:.4e} d {:.4e} t {:.4e}",
        t0.elapsed().as_secs_f64(),
        lib.number[1],
        lib.number[3],
        lib.number[2],
        lib.number[4],
        lib.number[5],
        lib.number[6],
        lib.number[7]
    );
    let count = |k: usize| -> f64 {
        let (_, lo, hi) = blocks[k];
        leak.per_group[lo..hi].iter().sum()
    };
    for k in [1usize, 3] {
        if particle == ParticleType::Neutron && k == 3 {
            continue; // the primary
        }
        gate.check(
            &format!("{label} {case} {}", SPECIES[k]),
            &format!(
                "3D thin slab {case}: {} leakage per source vs the multigroup library",
                SPECIES[k]
            ),
            count(k),
            lib.escape[k],
        );
    }
    // Energy balance for the species that stop in the slab. The light ions are
    // gated as one sum: per species (printed) a 10⁶-history run carries 5–150%
    // seed scatter (³He and t are a few hundred sampled products), the sum
    // 4–18%.
    let (mut ion_srtc, mut ion_lib) = (0.0, 0.0);
    for (j, (sp, _)) in MESH_SPECIES.iter().enumerate() {
        if *sp == "proton" && particle == ParticleType::Proton {
            continue; // the primary
        }
        let k = SPECIES.iter().position(|s| s == sp).expect("species");
        let (_, lo, hi) = blocks[k];
        let e_leak: f64 = (lo..hi).map(|g| leak.per_group[g] * en[g]).sum();
        let srtc = leak.deposit[j] + e_leak;
        if *sp == "proton" && lib.energy[k] > 1.0e-4 {
            gate.check(
                &format!("{label} {case} proton energy"),
                &format!(
                    "3D thin slab {case}: proton energy (deposit + leakage) vs the multigroup library"
                ),
                srtc,
                lib.energy[k],
            );
        } else if *sp != "proton" {
            eprintln!(
                "  {sp} energy: SRTC {srtc:.4e} / library {:.4e} = {:.3} (not gated alone)",
                lib.energy[k],
                srtc / lib.energy[k]
            );
            ion_srtc += srtc;
            ion_lib += lib.energy[k];
        }
    }
    // Below 5e-4 MeV per source (the library has no neutron → light-ion
    // columns; 20 MeV protons in W) the sum is a handful of products.
    if ion_lib > 5.0e-4 {
        gate.check(
            &format!("{label} {case} light-ion energy"),
            &format!(
            "3D thin slab {case}: α+³He+d+t energy (deposit + leakage) vs the multigroup library"
        ),
            ion_srtc,
            ion_lib,
        );
    }
    (count(3), lib.number[3])
}

fn lib_hist(d: u64) -> usize {
    envu("SRTC_SPECIES_LIB_HIST", d) as usize
}

// Photon rows re-measured 2026-12-06, same rule: a reaction's secondary
// neutrons now make their own (n,n′γ) photons in the slab (n → γ below 20 MeV
// was essentially absent from the library, and a neutron's products carried
// too little weight), which the p → γ expectation here does not count — +1–2%
// at 100 MeV, up to +10% at 400 MeV in Fe / W:
//   p100_Al gamma: 1.013 (0.026)
//   p100_Fe gamma: 1.025 (0.017)
//   p100_W gamma: 1.021 (0.008)
//   p400_Al gamma: 1.022 (0.012)
//   p400_Fe gamma: 1.065 (0.030)
//   p400_W gamma: 1.101 (0.060)
// Measured 2026-12-04, seeds 1–4 (SRTC_SPECIES_SEED); band = mean ± max(5σ, 3%)
// of the ratio (σ the seed-to-seed sd). Mean (sd):
//   p100_Al gamma: 1.006 (0.034)
//   p100_Al neutron: 1.012 (0.017)
//   p100_Al light-ion energy: 0.991 (0.074)
//   p100_Al 1D neutron: 0.976 (0.009)
//   p100_Al 1D/3D neutron: 0.965 (0.017)
//   p100_Fe gamma: 0.998 (0.018)
//   p100_Fe neutron: 1.005 (0.019)
//   p100_Fe light-ion energy: 0.975 (0.027)
//   p100_Fe 1D neutron: 0.982 (0.006)
//   p100_Fe 1D/3D neutron: 0.978 (0.014)
//   p100_W gamma: 1.004 (0.004)
//   p100_W neutron: 0.991 (0.014)
//   p100_W light-ion energy: 0.888 (0.097)
//   p100_W 1D neutron: 0.979 (0.018)
//   p100_W 1D/3D neutron: 0.989 (0.015)
//   p400_Al gamma: 1.018 (0.014)
//   p400_Al neutron: 1.001 (0.020)
//   p400_Al light-ion energy: 0.964 (0.065)
//   p400_Al 1D neutron: 1.034 (0.012)
//   p400_Al 1D/3D neutron: 1.033 (0.021)
//   p400_Fe gamma: 1.016 (0.030)
//   p400_Fe neutron: 1.011 (0.014)
//   p400_Fe light-ion energy: 1.050 (0.173)
//   p400_W gamma: 0.995 (0.062)
//   p400_W neutron: 1.011 (0.012)
//   p400_W light-ion energy: 1.015 (0.182)
// Two rows whose four-seed sd was a lucky underestimate (0.008, 0.006), so
// that other seeds left the band with no change of code. Seeds 1–8, same rule,
// 2026-12-25 (the W photons before and after the angle fix of #38 pooled:
// 1.018 and 1.024):
//   p100_W gamma: 1.021 (0.023)
//   p100_Fe 1D neutron: 0.993 (0.014)
const LIBRARY_BANDS: &[(&str, f64, f64)] = &[
    ("lib p100_Al gamma", 0.882, 1.144),
    ("lib p100_Al neutron", 0.925, 1.099),
    ("lib p100_Al light-ion energy", 0.622, 1.360),
    ("lib p100_Al 1D neutron", 0.932, 1.020),
    ("lib p100_Al 1D/3D neutron", 0.882, 1.048),
    ("lib p100_Fe gamma", 0.939, 1.112),
    ("lib p100_Fe neutron", 0.912, 1.097),
    ("lib p100_Fe light-ion energy", 0.841, 1.109),
    ("lib p100_Fe 1D neutron", 0.923, 1.063),
    ("lib p100_Fe 1D/3D neutron", 0.910, 1.047),
    ("lib p100_W gamma", 0.906, 1.136),
    ("lib p100_W neutron", 0.920, 1.061),
    ("lib p100_W light-ion energy", 0.405, 1.372),
    ("lib p100_W 1D neutron", 0.887, 1.071),
    ("lib p100_W 1D/3D neutron", 0.915, 1.063),
    ("lib p400_Al gamma", 0.962, 1.081),
    ("lib p400_Al neutron", 0.901, 1.100),
    ("lib p400_Al light-ion energy", 0.639, 1.288),
    ("lib p400_Al 1D neutron", 0.975, 1.092),
    ("lib p400_Al 1D/3D neutron", 0.926, 1.140),
    ("lib p400_Fe gamma", 0.914, 1.216),
    ("lib p400_Fe neutron", 0.943, 1.079),
    ("lib p400_Fe light-ion energy", 0.187, 1.913),
    ("lib p400_W gamma", 0.800, 1.402),
    ("lib p400_W neutron", 0.950, 1.071),
    ("lib p400_W light-ion energy", 0.105, 1.925),
];

/// Proton beams at 100 and 400 MeV on Al, Fe and W: photon and neutron
/// leakage, the light-ion energy balance and the 1D neutron yield against the
/// multigroup library.
#[test]
fn proton_secondaries_match_the_library() {
    let Some((mg, tables)) = libraries() else {
        return;
    };
    // The 1D engines load their tables for ~6 s each and run in 0.1 s: one
    // thread works through them while the 3D cases run.
    let one_d_cases = [
        (100.0, MaterialKind::Al),
        (100.0, MaterialKind::Iron),
        (100.0, MaterialKind::Tungsten),
        (400.0, MaterialKind::Al),
    ];
    let one_d = std::thread::spawn(move || {
        one_d_cases
            .iter()
            .map(|&(e0, mat)| transmitted_1d(e0, mat, 400_000))
            .collect::<Vec<_>>()
    });
    let mut gate = Gate::new(LIBRARY_BANDS);
    let mut neutrons = Vec::new();
    for e0 in [100.0, 400.0] {
        for mat in [MaterialKind::Al, MaterialKind::Iron, MaterialKind::Tungsten] {
            let n = library_case(
                &mut gate,
                &mg,
                &tables,
                ParticleType::Proton,
                e0,
                mat,
                lib_hist(1_000_000),
                "lib",
            );
            neutrons.push(((e0, mat), n));
        }
    }
    let one_d = one_d.join().expect("1D thread");
    for (&(e0, mat), sums) in one_d_cases.iter().zip(&one_d) {
        let case = format!("p{e0}_{}", mat_tag(mat));
        let &(_, (n3, n_lib)) = neutrons
            .iter()
            .find(|((e, m), _)| *e == e0 && *m == mat)
            .expect("3D case");
        eprintln!(
            "{case} 1D transmitted per source: {}",
            sums.iter()
                .map(|(k, v)| format!("{k} {v:.4e}"))
                .collect::<Vec<_>>()
                .join("  ")
        );
        let n1 = sums.get("Neutron").copied().unwrap_or(0.0);
        gate.check(
            &format!("lib {case} 1D neutron"),
            &format!("1D straight-ahead {case}: neutrons per proton vs the multigroup library"),
            n1,
            n_lib,
        );
        gate.check(
            &format!("lib {case} 1D/3D neutron"),
            &format!("1D straight-ahead {case}: neutrons per proton vs 3D multigroup leakage"),
            n1,
            n3,
        );
    }
    gate.finish("SRTC 3D thin-target proton secondaries drifted from the library");
}

fn run_deficit_cases(gate: &mut Gate, mg: &MultigroupData, tables: &PhysicsTables, label: &str) {
    for mat in [MaterialKind::Al, MaterialKind::Tungsten] {
        let _ = library_case(
            gate,
            mg,
            tables,
            ParticleType::Proton,
            20.0,
            mat,
            lib_hist(200_000),
            label,
        );
    }
    for mat in [MaterialKind::Al, MaterialKind::Iron, MaterialKind::Tungsten] {
        let _ = library_case(
            gate,
            mg,
            tables,
            ParticleType::Neutron,
            100.0,
            mat,
            lib_hist(1_000_000),
            label,
        );
    }
}

// PINNED, measured 2026-12-04, seeds 1–4; band = mean ± max(5σ, 3%). Mean (sd):
//   p20_Al gamma: 0.576 (0.033)
//   p20_Al neutron: 0.649 (0.055)
//   p20_Al light-ion energy: 0.573 (0.051)
//   p20_W gamma: 0.572 (0.026)
//   p20_W neutron: 0.541 (0.008)
// n100 rows re-measured 2026-12-06 (neutron multiplicity and product-weight
// fixes), seeds 1–4, same rule — now at the library rate:
//   n100_Al gamma: 1.019 (0.007)
//   n100_Al proton energy: 0.983 (0.013)
//   n100_Fe gamma: 1.050 (0.007)
//   n100_Fe proton energy: 1.001 (0.038)
//   n100_W gamma: 1.051 (0.025)
//   n100_W proton energy: 1.025 (0.061)
const PINNED_BANDS: &[(&str, f64, f64)] = &[
    ("pin p20_Al gamma", 0.412, 0.739),
    ("pin p20_Al neutron", 0.373, 0.924),
    ("pin p20_Al light-ion energy", 0.316, 0.830),
    ("pin p20_W gamma", 0.440, 0.704),
    ("pin p20_W neutron", 0.502, 0.580),
    ("pin n100_Al gamma", 0.984, 1.055),
    ("pin n100_Al proton energy", 0.921, 1.046),
    ("pin n100_Fe gamma", 1.015, 1.084),
    ("pin n100_Fe proton energy", 0.810, 1.191),
    ("pin n100_W gamma", 0.925, 1.178),
    ("pin n100_W proton energy", 0.722, 1.328),
];

/// A stopping 20 MeV proton (Al, W) and a 100 MeV neutron (Al, Fe, W) against
/// the library: PINNED at the measured deficits (module doc) so they cannot
/// drift unnoticed. The `_target` test below holds the library value.
#[test]
fn low_energy_proton_and_neutron_secondaries_pinned() {
    let Some((mg, tables)) = libraries() else {
        return;
    };
    let mut gate = Gate::new(PINNED_BANDS);
    run_deficit_cases(&mut gate, &mg, &tables, "pin");
    gate.finish("SRTC 3D thin-target secondaries moved off their pinned values");
}

/// TARGET: the 20 MeV proton and 100 MeV neutron secondaries at the library
/// rate (γ / n counts within 5%, energy balance within 15%). Fails today
/// (module doc); flips green when forward production is fixed.
#[test]
#[ignore = "target for the low-energy proton and neutron-beam production deficits"]
fn low_energy_proton_and_neutron_secondaries_target() {
    let Some((mg, tables)) = libraries() else {
        return;
    };
    let mut owned = Vec::new();
    // The 100 MeV neutron rows reached the library rate on 2026-12-06 and are
    // gated by the pins above; the 20 MeV proton rows are still open.
    for case in ["p20_Al", "p20_W"] {
        for sp in ["gamma", "neutron"] {
            owned.push((format!("target {case} {sp}"), 0.95, 1.05));
        }
        for sp in ["proton", "light-ion"] {
            owned.push((format!("target {case} {sp} energy"), 0.85, 1.15));
        }
    }
    let bands: Vec<(&str, f64, f64)> = owned.iter().map(|(k, l, h)| (k.as_str(), *l, *h)).collect();
    let mut gate = Gate::new(&bands);
    run_deficit_cases(&mut gate, &mg, &tables, "target");
    gate.finish("thin-target secondaries are not yet at the library rate");
}

// ---------------------------------------------------------------------------
// Check 2: Geant4
// ---------------------------------------------------------------------------

struct G4Case {
    dir: &'static str,
    particle: ParticleType,
    e0: f64,
    mat: MaterialKind,
}

/// Committed references, `scripts/run_thin_species.py` (10 × 10⁶ events each).
const G4_CASES: [G4Case; 7] = [
    G4Case {
        dir: "geant4/sphere_dose/reference/thin_p100_al",
        particle: ParticleType::Proton,
        e0: 100.0,
        mat: MaterialKind::Al,
    },
    G4Case {
        dir: "geant4/sphere_dose/reference/thin_p400_al",
        particle: ParticleType::Proton,
        e0: 400.0,
        mat: MaterialKind::Al,
    },
    G4Case {
        dir: "geant4/sphere_dose/reference/thin_p100_fe",
        particle: ParticleType::Proton,
        e0: 100.0,
        mat: MaterialKind::Iron,
    },
    G4Case {
        dir: "geant4/sphere_dose/reference/thin_p100_w",
        particle: ParticleType::Proton,
        e0: 100.0,
        mat: MaterialKind::Tungsten,
    },
    G4Case {
        dir: "geant4/sphere_dose/reference/thin_n100_al",
        particle: ParticleType::Neutron,
        e0: 100.0,
        mat: MaterialKind::Al,
    },
    G4Case {
        dir: "geant4/sphere_dose/reference/thin_n100_fe",
        particle: ParticleType::Neutron,
        e0: 100.0,
        mat: MaterialKind::Iron,
    },
    G4Case {
        dir: "geant4/sphere_dose/reference/thin_n100_w",
        particle: ParticleType::Neutron,
        e0: 100.0,
        mat: MaterialKind::Tungsten,
    },
];

/// `species_totals.csv`: species → (track length [mm/src], standard error).
fn g4_totals(dir: &str) -> Option<BTreeMap<String, (f64, f64)>> {
    let text = std::fs::read_to_string(Path::new(dir).join("species_totals.csv")).ok()?;
    let mut out = BTreeMap::new();
    for line in text.lines() {
        if line.starts_with('#') || line.starts_with("species") {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        if f.len() >= 3 {
            out.insert(f[0].to_string(), (f[1].parse().ok()?, f[2].parse().ok()?));
        }
    }
    Some(out)
}

fn run_geant4_cases(gate: &mut Gate, mg: &MultigroupData, tables: &PhysicsTables, label: &str) {
    let histories = envu("SRTC_SPECIES_G4_HIST", 1_000_000) as usize;
    for c in &G4_CASES {
        let Some(g4) = g4_totals(c.dir) else {
            srtc_rs::testsupport::note_skip(&format!("Geant4 reference {} unavailable", c.dir));
            continue;
        };
        let t0 = std::time::Instant::now();
        let (spec, edep) = slab_species_spectra(
            c.e0,
            slab_cm(c.mat) * 10.0,
            c.particle,
            histories,
            mg,
            tables,
            c.mat,
            &SlabSpeciesOptions {
                n_jobs: JOBS,
                seed: seed(),
                // Geant4's slab: SLAB_LATERAL_MM = 200 (full width).
                lateral_half_width_cm: Some(10.0),
            },
        )
        .expect("SRTC slab run");
        let case = format!("{}{}_{}", particle_tag(c.particle), c.e0, mat_tag(c.mat));
        let (g_edep, g_edep_se) = g4["si_edep_MeV"];
        eprintln!(
            "{case} vs Geant4: {histories} histories, {:.1} s",
            t0.elapsed().as_secs_f64()
        );
        eprintln!("G4SE {label} {case} si_edep {:.5}", g_edep_se / g_edep);
        gate.check(
            &format!("{label} {case} si_edep"),
            &format!("3D thin slab {case}: Si energy deposit vs Geant4"),
            edep,
            g_edep,
        );
        for (sp, s) in &spec {
            // SRTC track length is cm/src (detector volume 1); Geant4's mm/src.
            let v: f64 = s.iter().map(|(_, w)| w * 10.0).sum();
            let Some(&(g, se)) = g4.get(*sp) else {
                continue;
            };
            eprintln!("G4SE {label} {case} {sp} {:.5}", se / g);
            gate.check(
                &format!("{label} {case} {sp}"),
                &format!("3D thin slab {case}: {sp} track length in Si vs Geant4"),
                v,
                g,
            );
        }
    }
}

// PINNED, measured 2026-12-04, seeds 1–4 at 10⁶ histories against the committed
// references; band = mean ± max(5σ, 6%), σ² = seed sd² + (Geant4 SE)², all as
// ratios. Mean (seed sd, Geant4 SE):
//   p100_Al si_edep: 1.011 (0.004, 0.0%)
//   p100_Al e-: 0.000 (0.000, 2.0%)
//   p100_Al gamma: 0.721 (0.028, 0.6%)
//   p100_Al proton: 0.995 (0.000, 0.0%)
//   p100_Al neutron: 1.630 (0.045, 1.0%)
//   p100_Al alpha: 10.168 (3.609, 5.8%)
//   p100_Al He3: 8.869 (5.241, 19.4%)
//   p100_Al deuteron: 2.992 (0.272, 2.4%)
//   p100_Al triton: 11.796 (3.098, 14.4%)
//   p400_Al si_edep: 0.986 (0.001, 0.1%)
//   p400_Al e-: 0.000 (0.000, 0.3%)
//   p400_Al gamma: 0.800 (0.027, 1.1%)
//   p400_Al proton: 0.994 (0.000, 0.0%)
//   p400_Al neutron: 0.873 (0.043, 0.6%)
//   p400_Al alpha: 0.734 (0.095, 6.0%)
//   p400_Al He3: 0.511 (1.022, 13.5%)
//   p400_Al deuteron: 0.961 (0.223, 3.7%)
//   p400_Al triton: 2.017 (1.213, 7.2%)
//   p100_Fe si_edep: 1.011 (0.001, 0.0%)
//   p100_Fe e-: 0.000 (0.000, 2.7%)
//   p100_Fe gamma: 0.921 (0.064, 0.7%)
//   p100_Fe proton: 0.996 (0.000, 0.0%)
//   p100_Fe neutron: 1.066 (0.100, 0.9%)
//   p100_Fe alpha: 10.080 (1.330, 7.1%)
//   p100_Fe He3: 3.631 (2.765, 15.2%)
//   p100_Fe deuteron: 3.181 (0.466, 2.1%)
//   p100_Fe triton: 31.137 (5.518, 18.9%)
//   p100_W si_edep: 1.008 (0.002, 0.0%)
//   p100_W e-: 0.000 (0.000, 3.5%)
//   p100_W gamma: 1.594 (0.148, 1.4%)
//   p100_W proton: 0.997 (0.000, 0.0%)
//   p100_W neutron: 0.846 (0.069, 1.1%)
//   p100_W alpha: 10.935 (2.258, 4.3%)
//   p100_W He3: 8.599 (5.033, 12.6%)
//   p100_W deuteron: 2.411 (0.367, 2.5%)
//   p100_W triton: 24.217 (6.861, 21.8%)
//   n100_Al si_edep: 1.830 (0.080; re-measured 2026-12-08, issue #32)
//   n100_Al e-: 0.000 (0.000, 1.7%)
//   n100_Al gamma: 0.779 (0.063; re-measured 2026-12-06)
//   n100_Al proton: 1.421 (0.128; re-measured 2026-12-06)
//   n100_Al neutron: 0.994 (0.001, 0.0%)
//   n100_Al alpha: 0.000 (0.000, 6.1%)
//   n100_Al He3: 0.000 (0.000, 15.7%)
//   n100_Al deuteron: 0.000 (0.000, 3.1%)
//   n100_Al triton: 0.067 (0.134, 9.4%)
//   n100_Fe si_edep: 1.739 (0.078; re-measured 2026-12-08, issue #32)
//   n100_Fe e-: 0.000 (0.000, 3.1%)
//   n100_Fe gamma: 0.879 (0.082; re-measured 2026-12-06)
//   n100_Fe proton: 1.177 (0.165; re-measured 2026-12-06)
//   n100_Fe neutron: 0.981 (0.000, 0.0%)
//   n100_Fe alpha: 0.000 (0.000, 6.7%)
//   n100_Fe He3: 0.000 (0.000, 25.2%)
//   n100_Fe deuteron: 0.000 (0.000, 2.3%)
//   n100_Fe triton: 0.000 (0.000, 9.8%)
//   n100_W si_edep: 2.022 (0.068; re-measured 2026-12-08, issue #32)
//   n100_W e-: 0.000 (0.000, 4.0%)
//   n100_W gamma: 1.668 (0.098; re-measured 2026-12-06)
//   n100_W proton: 1.551 (0.121; re-measured 2026-12-06)
//   n100_W neutron: 0.948 (0.001, 0.0%)
//   n100_W alpha: 0.000 (0.000, 4.9%)
//   n100_W He3: 0.000 (0.000, 18.8%)
//   n100_W deuteron: 0.000 (0.000, 2.2%)
//   n100_W triton: 0.000 (0.000, 8.9%)
// Floors: a mean ± 5σ band that ran below zero was clamped at 0, which let a
// species SRTC stopped producing altogether pass. Where the measured mean is at
// least 2.5σ above zero the floor is now min(mean/4, mean − 2.5σ) (2026-12-06);
// rows still floored at 0 are statistically consistent with zero. `ABSENT` rows
// pin a species SRTC does not score in this harness at all (electrons, and
// light ions from 100 MeV neutrons) — they flip red the day it starts, which is
// the point: re-measure then.
const G4_BANDS: &[(&str, f64, f64)] = &[
    ("g4 p100_Al si_edep", 0.950, 1.071),
    ("g4 p100_Al e-", 0.000, 0.000), // ABSENT: SRTC scores none
    ("g4 p100_Al gamma", 0.580, 0.862),
    ("g4 p100_Al proton", 0.936, 1.055),
    ("g4 p100_Al neutron", 1.389, 1.871),
    ("g4 p100_Al alpha", 1.145, 28.455), // floor raised from 0
    ("g4 p100_Al He3", 0.000, 36.457),
    ("g4 p100_Al deuteron", 1.586, 4.398),
    ("g4 p100_Al triton", 2.949, 29.448), // floor raised from 0
    ("g4 p400_Al si_edep", 0.927, 1.045),
    ("g4 p400_Al e-", 0.000, 0.000), // ABSENT: SRTC scores none
    ("g4 p400_Al gamma", 0.656, 0.943),
    ("g4 p400_Al proton", 0.934, 1.053),
    ("g4 p400_Al neutron", 0.654, 1.091),
    ("g4 p400_Al alpha", 0.211, 1.258),
    ("g4 p400_Al He3", 0.000, 5.633),
    ("g4 p400_Al deuteron", 0.240, 2.091), // floor raised from 0
    ("g4 p400_Al triton", 0.000, 8.127),
    ("g4 p100_Fe si_edep", 0.950, 1.071),
    ("g4 p100_Fe e-", 0.000, 0.000), // ABSENT: SRTC scores none
    ("g4 p100_Fe gamma", 0.597, 1.244),
    ("g4 p100_Fe proton", 0.937, 1.056),
    ("g4 p100_Fe neutron", 0.565, 1.568),
    ("g4 p100_Fe alpha", 2.537, 17.622),
    ("g4 p100_Fe He3", 0.000, 17.726),
    ("g4 p100_Fe deuteron", 0.829, 5.533),
    ("g4 p100_Fe triton", 7.784, 71.449), // floor raised from 0
    ("g4 p100_W si_edep", 0.947, 1.068),
    ("g4 p100_W e-", 0.000, 0.000), // ABSENT: SRTC scores none
    ("g4 p100_W gamma", 0.848, 2.340),
    ("g4 p100_W proton", 0.938, 1.057),
    ("g4 p100_W neutron", 0.499, 1.192),
    ("g4 p100_W alpha", 2.734, 22.466), // floor raised from 0
    ("g4 p100_W He3", 0.000, 34.344),
    ("g4 p100_W deuteron", 0.551, 4.271),
    ("g4 p100_W triton", 6.054, 67.514), // floor raised from 0
    ("g4 n100_Al si_edep", 1.430, 2.231),
    ("g4 n100_Al e-", 0.000, 0.000), // ABSENT: SRTC scores none
    ("g4 n100_Al gamma", 0.462, 1.095),
    ("g4 n100_Al proton", 0.781, 2.062),
    ("g4 n100_Al neutron", 0.934, 1.054),
    ("g4 n100_Al alpha", 0.000, 0.000), // ABSENT: SRTC scores none
    ("g4 n100_Al He3", 0.000, 0.000),   // ABSENT: SRTC scores none
    ("g4 n100_Al deuteron", 0.000, 0.000), // ABSENT: SRTC scores none
    ("g4 n100_Al triton", 0.000, 0.737),
    ("g4 n100_Fe si_edep", 1.348, 2.129),
    ("g4 n100_Fe e-", 0.000, 0.000), // ABSENT: SRTC scores none
    ("g4 n100_Fe gamma", 0.466, 1.291),
    ("g4 n100_Fe proton", 0.349, 2.004),
    ("g4 n100_Fe neutron", 0.922, 1.040),
    ("g4 n100_Fe alpha", 0.000, 0.000), // ABSENT: SRTC scores none
    ("g4 n100_Fe He3", 0.000, 0.000),   // ABSENT: SRTC scores none
    ("g4 n100_Fe deuteron", 0.000, 0.000), // ABSENT: SRTC scores none
    ("g4 n100_Fe triton", 0.000, 0.000), // ABSENT: SRTC scores none
    ("g4 n100_W si_edep", 1.682, 2.362),
    ("g4 n100_W e-", 0.000, 0.000), // ABSENT: SRTC scores none
    ("g4 n100_W gamma", 1.180, 2.156),
    ("g4 n100_W proton", 0.948, 2.155),
    ("g4 n100_W neutron", 0.891, 1.005),
    ("g4 n100_W alpha", 0.000, 0.000), // ABSENT: SRTC scores none
    ("g4 n100_W He3", 0.000, 0.000),   // ABSENT: SRTC scores none
    ("g4 n100_W deuteron", 0.000, 0.000), // ABSENT: SRTC scores none
    ("g4 n100_W triton", 0.000, 0.000), // ABSENT: SRTC scores none
];

/// Per-species Si track length and Si deposit against Geant4, PINNED at the
/// measured ratios (several are far from 1 — module doc); the `_target` test
/// holds the agreement Geant4's model spread allows.
#[test]
fn species_fluence_behind_thin_slabs_pinned_vs_geant4() {
    let Some((mg, tables)) = libraries() else {
        return;
    };
    let mut gate = Gate::new(G4_BANDS);
    run_geant4_cases(&mut gate, &mg, &tables, "g4");
    gate.finish("SRTC thin-slab species fluence moved off its pinned Geant4 ratios");
}

/// TARGET: agreement with Geant4 within model spread — n / γ / p and the Si
/// deposit within 15%, light ions and e⁻ within 30%. Fails today (module doc).
#[test]
#[ignore = "target for the light-ion, electron and neutron-kerma disagreements with Geant4"]
fn species_fluence_behind_thin_slabs_target_vs_geant4() {
    let Some((mg, tables)) = libraries() else {
        return;
    };
    let mut owned = Vec::new();
    for c in &G4_CASES {
        let case = format!("{}{}_{}", particle_tag(c.particle), c.e0, mat_tag(c.mat));
        for (sp, tol) in [
            ("si_edep", 0.15),
            ("gamma", 0.15),
            ("proton", 0.15),
            ("neutron", 0.15),
            ("e-", 0.30),
            ("alpha", 0.30),
            ("He3", 0.30),
            ("deuteron", 0.30),
            ("triton", 0.30),
        ] {
            owned.push((format!("target {case} {sp}"), 1.0 - tol, 1.0 + tol));
        }
    }
    let bands: Vec<(&str, f64, f64)> = owned.iter().map(|(k, l, h)| (k.as_str(), *l, *h)).collect();
    let mut gate = Gate::new(&bands);
    run_geant4_cases(&mut gate, &mg, &tables, "target");
    gate.finish("SRTC thin-slab species fluence is not yet within Geant4 model spread");
}
