//! Deterministic raytrace engine vs the production transport stacks.
//!
//! * `*_matches_1d_transport` — user test 1: the deterministic per-ray
//!   spectrum propagation must reproduce the 1D forward MC
//!   (`TransportEngine`, StraightAhead) dose-depth behaviour in aluminum —
//!   same physics tables, deterministic vs Monte Carlo solution method.
//! * `multilayer_shell_al_fe_w_matches_1d_transport` — user test 2: the same
//!   comparison through the Al 1 mm (inner) / Fe 1 mm / W 1 mm stack, which
//!   exercises multi-material range algebra + brems generation in W.
//! * `multilayer_shell_matches_3d_adjoint` — user test 3: the multilayer
//!   config against the 3D multigroup adjoint MC (spherical shells, Si
//!   detector at centre).
//!
//! Guarded by the repo's `skip:` pattern — needs `data/processed` physics
//! libraries (and `multigroup_coupled.h5` for the adjoint test). History
//! knobs: `SRTC_DET_RT_HIST` (1D MC, per spectrum bin), `SRTC_DET_RT_ADJ_HIST`
//! (adjoint histories).

use srtc_rs::io::{parse_novice_deck, HistorySamplingMode, Spectrum, SpectrumPoint};
use srtc_rs::physics::cuts::ParticleCuts;
use srtc_rs::physics::{MaterialKind, PhysicsTables};
use srtc_rs::raytrace::deterministic::{DeterministicEngine, SourceCharacteristics};
use srtc_rs::raytrace::MaterialSegment;
use srtc_rs::transport::{RunRequest, TransportEngine};
use std::str::FromStr;

/// The physics library these tests read: `SRTC_DATA_DIR` when set (CI points it
/// at the evaluated data/processed/jendl-5 build), else the `data/processed` root
/// that `cargo build` writes locally. CI sets SRTC_SKIP_DATA_BUILD=1, so that
/// root never exists on a runner and a hardcoded root made these tests skip --
/// which SRTC_REQUIRE_DATA turns into a failure.
fn data_dir() -> &'static str {
    static DIR: std::sync::OnceLock<String> = std::sync::OnceLock::new();
    DIR.get_or_init(|| std::env::var("SRTC_DATA_DIR").unwrap_or_else(|_| "data/processed".into()))
}

/// Parity tests compare the deterministic raytrace against the DETERMINISTIC
/// 1D transport model: pin the MC to legacy straight-path CSDA
/// (`SRTC_E_1D_DISPERSION=0`) so the comparison stays like-for-like. The
/// 2026-07-31 in-transport electron straggling (default ON in production)
/// suppresses threshold electrons the raytrace cannot model — mirroring that
/// suppression into the raytrace electron leg is the tracked follow-up.
/// Every test here that runs the 1D engine must call this first: the flag is
/// latched process-wide on first read. The raytrace does not read it (its exit
/// correction takes `ramp_strength`, which the flag does not touch).
fn pin_legacy_electron_model() {
    std::env::set_var("SRTC_E_1D_DISPERSION", "0");
}

fn tungsten() -> MaterialKind {
    MaterialKind::from_id(269).expect("tungsten material id")
}

fn iron() -> MaterialKind {
    MaterialKind::from_id(271).expect("iron material id")
}

/// Al 1 mm (inner, detector side) / Fe 1 mm / W 1 mm, as areal densities.
fn multilayer_taus() -> Vec<(MaterialKind, f64)> {
    vec![
        (MaterialKind::Al, 0.1 * MaterialKind::Al.density_g_cm3()),
        (iron(), 0.1 * iron().density_g_cm3()),
        (tungsten(), 0.1 * tungsten().density_g_cm3()),
    ]
}

fn histories_per_bin() -> u64 {
    std::env::var("SRTC_DET_RT_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(4000)
}

/// AP9-like falling power-law proton spectrum (differential, per cm²·MeV·day).
fn proton_spectrum_rows() -> String {
    let mut s = String::new();
    let (e_lo, e_hi, phi0, index) = (1.0_f64, 400.0_f64, 1.0e6_f64, -1.5_f64);
    for i in 0..=8 {
        let e = e_lo * (e_hi / e_lo).powf(i as f64 / 8.0);
        s.push_str(&format!("  {:.6e} {:.6e}\n", e, phi0 * e.powf(index)));
    }
    s
}

/// AE9-like exponentially falling electron spectrum.
fn electron_spectrum_rows() -> String {
    let mut s = String::new();
    let (e_lo, e_hi, phi0, e_fold) = (0.04_f64, 7.0_f64, 1.0e8_f64, 0.4_f64);
    for i in 0..=11 {
        let e = e_lo * (e_hi / e_lo).powf(i as f64 / 11.0);
        s.push_str(&format!("  {:.6e} {:.6e}\n", e, phi0 * (-e / e_fold).exp()));
    }
    s
}

fn deck(particle: &str, spectrum_rows: &str) -> String {
    let data_dir = data_dir();
    format!(
        "TITLE DETERMINISTIC_REFERENCE\n\
         MATERIAL NAME=AL Z=13 A=26.9815385 DENSITY_G_CM3=2.699\n\
         MATERIAL NAME=SI Z=14 A=28.085 DENSITY_G_CM3=2.33\n\
         SPECTRUM PARTICLE={particle} UNIT=per_day_cm2_mev FORM=DIFFERENTIAL INTERP=LOG_LINEAR\n\
         {spectrum_rows}END_SPECTRUM\n\
         SHIELD MATERIAL=AL\n\
         DETECTOR MATERIAL=SI THICKNESS_CM=0.01 AREA_CM2=1.0\n\
         PHYSICS DATA_DIR={data_dir} PROVIDER=SAMPLE STOPPING=TOTAL EFFECTIVE_CHARGE_SCALING=NO\n\
         TRANSPORT EMIN_MEV=0.001 MAX_STEPS=40000 STEP_FRACTION=0.03\n\
         END\n"
    )
}

struct Comparison {
    depth_g_cm2: f64,
    mc_rad_day: f64,
    det_rad_day: f64,
}

fn compare_at_depths(
    particle: &str,
    spectrum_rows: &str,
    depths: &[f64],
) -> Option<Vec<Comparison>> {
    if !std::path::Path::new(data_dir())
        .join("em_stopping.h5")
        .is_file()
    {
        srtc_rs::testsupport::note_skip(&format!("physics libraries ({}) unavailable", data_dir()));
        return None;
    }
    let config = parse_novice_deck(&deck(particle, spectrum_rows)).expect("deck parses");
    let cuts = ParticleCuts::from_transport(&config.transport);
    let detector = config.geometry.detector_material;
    let detector_areal =
        config.geometry.detector_thickness_cm * config.geometry.detector_density_g_cm3();

    // Deterministic side: same spectrum, same cuts, same detector.
    let tables = PhysicsTables::load(data_dir()).expect("physics tables load");
    let specs = config.source.particle_sources().expect("source specs");
    let sources: Vec<SourceCharacteristics> = specs
        .iter()
        .map(|spec| {
            let spectrum = Spectrum::from_spec(spec).expect("spectrum");
            SourceCharacteristics::from_spectrum(&spectrum, spec.particle, 512).expect("chars")
        })
        .collect();
    let det_engine = DeterministicEngine::build(
        &tables,
        &[MaterialKind::Al],
        detector,
        detector_areal,
        cuts,
        sources,
    )
    .expect("deterministic engine");

    // MC side: one engine reused across depths (per `dose-depth-curve`).
    let mc_engine = TransportEngine::new(config).expect("transport engine");

    let mut rows = Vec::new();
    for &depth in depths {
        let mc = mc_engine
            .run(RunRequest {
                shield_depth_g_cm2: depth,
                history_count: histories_per_bin(),
                sampling: HistorySamplingMode::FixedPerBin,
                seed: 1,
                debug: false,
            })
            .expect("mc run");
        let det = det_engine
            .propagate_segments(&[MaterialSegment {
                material: MaterialKind::Al,
                thickness_g_cm2: depth,
            }])
            .expect("deterministic propagate");
        rows.push(Comparison {
            depth_g_cm2: depth,
            mc_rad_day: mc.dose_rad_day,
            det_rad_day: det.dose_rad_day,
        });
    }
    Some(rows)
}

fn report(label: &str, rows: &[Comparison]) {
    eprintln!("== deterministic vs 1D MC ({label}) ==");
    for row in rows {
        let ratio = row.det_rad_day / row.mc_rad_day.max(1e-300);
        eprintln!(
            "  depth {:>6.2} g/cm²: det {:.4e}  mc {:.4e}  ratio {:.3}",
            row.depth_g_cm2, row.det_rad_day, row.mc_rad_day, ratio
        );
    }
}

// Measured 2026-07-19 (seed 1): 4000/bin → proton ratios 0.933–1.019,
// electron 0.971–0.994; 16000/bin → proton 0.954–0.993, electron 0.987–0.999.
// The ~0.95 proton dip at 2 g/cm² is systematic (dropped light-ion reaction
// products, coarse secondary placement) and inside the band.
const PROTON_BAND: (f64, f64) = (0.85, 1.15);
const ELECTRON_BAND: (f64, f64) = (0.90, 1.10);

#[test]
fn proton_sphere_matches_1d_transport() {
    pin_legacy_electron_model();
    let Some(rows) = compare_at_depths("PROTON", &proton_spectrum_rows(), &[0.5, 1.0, 2.0, 5.0])
    else {
        return;
    };
    report("proton, Al", &rows);
    for row in &rows {
        let ratio = row.det_rad_day / row.mc_rad_day.max(1e-300);
        assert!(
            (PROTON_BAND.0..=PROTON_BAND.1).contains(&ratio),
            "proton dose ratio at {} g/cm² out of band: {ratio:.3}",
            row.depth_g_cm2
        );
    }
}

/// Deterministic dose through the Al/Fe/W stack vs the 1D MC with the same
/// three SHIELD layers (deck layers are source-first: W outermost).
fn multilayer_compare(particle: &str, spectrum_rows: &str) -> Option<Comparison> {
    if !std::path::Path::new(data_dir())
        .join("em_stopping.h5")
        .is_file()
    {
        srtc_rs::testsupport::note_skip(&format!("physics libraries ({}) unavailable", data_dir()));
        return None;
    }
    let taus = multilayer_taus();
    let shields = format!(
        "SHIELD MATERIAL=TUNGSTEN THICKNESS_G_CM2={:.6} ORDER=1\n\
         SHIELD MATERIAL=IRON THICKNESS_G_CM2={:.6} ORDER=2\n\
         SHIELD MATERIAL=AL THICKNESS_G_CM2={:.6} ORDER=3\n",
        taus[2].1, taus[1].1, taus[0].1
    );
    let deck_text = deck(particle, spectrum_rows).replace("SHIELD MATERIAL=AL\n", &shields);
    let config = parse_novice_deck(&deck_text).expect("multilayer deck parses");
    assert_eq!(
        config.geometry.layers.len(),
        3,
        "three shield layers expected"
    );
    let cuts = ParticleCuts::from_transport(&config.transport);
    let detector = config.geometry.detector_material;
    let detector_areal =
        config.geometry.detector_thickness_cm * config.geometry.detector_density_g_cm3();

    let tables = PhysicsTables::load(data_dir()).expect("physics tables load");
    let specs = config.source.particle_sources().expect("source specs");
    let sources: Vec<SourceCharacteristics> = specs
        .iter()
        .map(|spec| {
            let spectrum = Spectrum::from_spec(spec).expect("spectrum");
            SourceCharacteristics::from_spectrum(&spectrum, spec.particle, 512).expect("chars")
        })
        .collect();
    let materials: Vec<MaterialKind> = taus.iter().map(|(m, _)| *m).collect();
    let det_engine =
        DeterministicEngine::build(&tables, &materials, detector, detector_areal, cuts, sources)
            .expect("deterministic engine");
    // Segments are detector-outward: Al first.
    let segments: Vec<MaterialSegment> = taus
        .iter()
        .map(|(material, tau)| MaterialSegment {
            material: *material,
            thickness_g_cm2: *tau,
        })
        .collect();
    let det = det_engine.propagate_segments(&segments).expect("propagate");

    let mc_engine = TransportEngine::new(config).expect("transport engine");
    let mc = mc_engine
        .run(RunRequest {
            shield_depth_g_cm2: 0.0, // ignored: deck layers drive the stack
            history_count: histories_per_bin(),
            sampling: HistorySamplingMode::FixedPerBin,
            seed: 1,
            debug: false,
        })
        .expect("mc run");
    Some(Comparison {
        depth_g_cm2: taus.iter().map(|(_, t)| t).sum(),
        mc_rad_day: mc.dose_rad_day,
        det_rad_day: det.dose_rad_day,
    })
}

// Measured 2026-11-28 over 10 seeds (1, 11, 23, 37, 53, 71, 89, 101, 131,
// 157) at the default 4000/bin, fresh data/processed root library:
// proton 0.988 ± 0.017 (sd over seeds), range 0.965–1.010 → 1 ± ~0.10
// (|offset| 0.012 + 4σ 0.068, rounded up).
const MULTILAYER_PROTON_BAND: (f64, f64) = (0.90, 1.10);
// Electron 0.961 ± 0.098 (range 0.832–1.175): the 1D MC brems tail through
// 1 mm W is heavy, so 4000/bin carries ~10% scatter; centre 0.96 ± 4σ.
// At 16000/bin the same 8 seeds read 0.936 ± 0.044 (~6× the runtime) —
// raise the histories, not this band, if a tighter gate is wanted.
const MULTILAYER_ELECTRON_BAND: (f64, f64) = (0.58, 1.35);

#[test]
fn multilayer_shell_al_fe_w_matches_1d_transport() {
    pin_legacy_electron_model();
    let Some(p) = multilayer_compare("PROTON", &proton_spectrum_rows()) else {
        return;
    };
    let Some(e) = multilayer_compare("ELECTRON", &electron_spectrum_rows()) else {
        return;
    };
    report("proton, Al/Fe/W 1 mm shells", std::slice::from_ref(&p));
    report("electron, Al/Fe/W 1 mm shells", std::slice::from_ref(&e));
    let p_ratio = p.det_rad_day / p.mc_rad_day.max(1e-300);
    assert!(
        (MULTILAYER_PROTON_BAND.0..=MULTILAYER_PROTON_BAND.1).contains(&p_ratio),
        "multilayer proton dose ratio out of band: {p_ratio:.3}"
    );
    let e_ratio = e.det_rad_day / e.mc_rad_day.max(1e-300);
    assert!(
        (MULTILAYER_ELECTRON_BAND.0..=MULTILAYER_ELECTRON_BAND.1).contains(&e_ratio),
        "multilayer electron dose ratio out of band: {e_ratio:.3}"
    );
}

fn spectrum_points(rows: &str) -> Vec<SpectrumPoint> {
    rows.trim()
        .lines()
        .map(|line| {
            let mut it = line.split_whitespace();
            SpectrumPoint {
                energy_mev: it.next().unwrap().parse().unwrap(),
                value: it.next().unwrap().parse().unwrap(),
            }
        })
        .collect()
}

fn adjoint_histories() -> usize {
    std::env::var("SRTC_DET_RT_ADJ_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(4000)
}

/// Seed of the adjoint runs; `SRTC_DET_RT_ADJ_SEED` overrides.
fn adjoint_seed() -> u64 {
    std::env::var("SRTC_DET_RT_ADJ_SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(7)
}

// Measured 2026-11-28 on the fresh root multigroup library (the 2026-07-19
// 1.16–1.19 was read on a stale July multigroup_coupled.h5): seeds 7, 11,
// 23, 37, 53 at 4000 histories → 1.002, 0.974, 0.975, 1.029, 0.975
// (0.991 ± 0.024; the adjoint's own RSD is 2.7%); at 32k → 0.979–1.004
// (RSD 0.9%). Agreement class: 1 ± 4σ(4k) ≈ 1 ± 0.11.
const ADJOINT_PROTON_BAND: (f64, f64) = (0.89, 1.11);
// Electrons, with the raytrace's spherical exit correction. Until 2026-12-31 this
// ran the straight-ahead engine (2.91e-4 rad/day against a 3D forward 3.2e-5 ±
// 3%), so correct physics read 7-11 and no adjoint fix could have met the band.
const ADJOINT_ELECTRON_TIGHT_BAND: (f64, f64) = (0.5, 2.0);

/// Deterministic/adjoint dose ratio through the Al/Fe/W shells for one
/// species, or None when the data libraries are absent.
fn adjoint_multilayer_ratio(
    label: &str,
    particle: srtc_rs::mc3d::ParticleType,
    rows: &str,
) -> Option<f64> {
    use srtc_rs::adjoint::MultigroupData;
    use srtc_rs::mc3d::spherical_run::run_adjoint_multilayer;
    use srtc_rs::mc3d::ParticleType;

    if !std::path::Path::new(data_dir())
        .join("em_stopping.h5")
        .is_file()
    {
        srtc_rs::testsupport::note_skip(&format!("physics libraries ({}) unavailable", data_dir()));
        return None;
    }
    if !std::path::Path::new(data_dir())
        .join("multigroup_coupled.h5")
        .is_file()
    {
        srtc_rs::testsupport::note_skip(&format!(
            "multigroup libraries ({}) unavailable",
            data_dir()
        ));
        return None;
    }
    let tables = PhysicsTables::load(data_dir()).expect("physics tables load");
    let mg = MultigroupData::load(std::path::Path::new(data_dir())).expect("multigroup load");
    let cuts = ParticleCuts::from_transport(&srtc_rs::io::TransportConfig::default());
    let detector_areal = 0.01 * MaterialKind::Si.density_g_cm3();
    let taus = multilayer_taus();
    let layers_cm: Vec<(MaterialKind, f64)> = taus
        .iter()
        .map(|(m, tau)| (*m, tau / m.density_g_cm3()))
        .collect();
    let segments: Vec<MaterialSegment> = taus
        .iter()
        .map(|(material, tau)| MaterialSegment {
            material: *material,
            thickness_g_cm2: *tau,
        })
        .collect();

    let points = spectrum_points(rows);
    let spectrum = Spectrum::from_points(points.iter().map(|p| (p.energy_mev, p.value)).collect());
    let kind = match particle {
        ParticleType::Proton => srtc_rs::physics::ParticleKind::Proton,
        _ => srtc_rs::physics::ParticleKind::Electron,
    };
    let source = SourceCharacteristics::from_spectrum(&spectrum, kind, 512).expect("chars");
    let materials: Vec<MaterialKind> = taus.iter().map(|(m, _)| *m).collect();
    let det_engine = DeterministicEngine::build(
        &tables,
        &materials,
        MaterialKind::Si,
        detector_areal,
        cuts,
        vec![source],
    )
    .expect("deterministic engine")
    .with_exit_geometry(SPHERICAL);
    let det = det_engine.propagate_segments(&segments).expect("propagate");

    let adj = run_adjoint_multilayer(
        &layers_cm,
        &points,
        particle,
        &mg,
        &tables,
        detector_areal,
        adjoint_histories(),
        adjoint_seed(),
    )
    .expect("adjoint run");

    let ratio = det.dose_rad_day / adj.dose_rad_day.max(1e-300);
    eprintln!(
        "== deterministic vs 3D adjoint ({label}, Al/Fe/W 1 mm shells) ==\n  det {:.4e}  adjoint {:.4e} ± {:.1e}  ratio {:.3}",
        det.dose_rad_day, adj.dose_rad_day, adj.dose_std_rad, ratio
    );
    Some(ratio)
}

/// Proton spectrum clipped to the multigroup hadron group range (~1 keV–50 MeV)
/// so both engines see the same transportable source.
fn adjoint_proton_rows() -> String {
    let mut rows = String::new();
    let (e_lo, e_hi, phi0, index) = (1.0_f64, 50.0_f64, 1.0e6_f64, -1.5_f64);
    for i in 0..=8 {
        let e = e_lo * (e_hi / e_lo).powf(i as f64 / 8.0);
        rows.push_str(&format!("  {:.6e} {:.6e}\n", e, phi0 * e.powf(index)));
    }
    rows
}

/// User test 3: the multilayer config vs the 3D multigroup adjoint MC.
#[test]
fn multilayer_shell_matches_3d_adjoint() {
    pin_legacy_electron_model();
    use srtc_rs::mc3d::ParticleType;
    let Some(p_ratio) =
        adjoint_multilayer_ratio("proton", ParticleType::Proton, &adjoint_proton_rows())
    else {
        return;
    };
    assert!(
        (ADJOINT_PROTON_BAND.0..=ADJOINT_PROTON_BAND.1).contains(&p_ratio),
        "proton deterministic/adjoint dose ratio out of band {ADJOINT_PROTON_BAND:?}: {p_ratio:.3}"
    );
}

/// Electrons through the same shells, both sides with their own exit model. The
/// dose is photon-carried and the adjoint's estimate heavy-tailed: 5.04e-5
/// rad/day here against 4.0 / 2.8 / 8.6 / 2.2 / 2.2e-5 over five adjoint seeds at
/// 4000 histories (ratio 0.59–2.28) and 5.6e-5 ± 20% at 32 000 (2026-12-31). Not
/// gated until the adjoint holds still.
#[test]
#[ignore = "known fault: the adjoint's photon-carried electron dose is heavy-tailed here (ratio 0.59-2.28 over five seeds), too noisy to gate"]
fn multilayer_shell_electron_adjoint_tight() {
    pin_legacy_electron_model();
    use srtc_rs::mc3d::ParticleType;
    let Some(ratio) = adjoint_multilayer_ratio(
        "electron (tight)",
        ParticleType::Electron,
        &electron_spectrum_rows(),
    ) else {
        return;
    };
    assert!(
        (ADJOINT_ELECTRON_TIGHT_BAND.0..=ADJOINT_ELECTRON_TIGHT_BAND.1).contains(&ratio),
        "electron deterministic/adjoint dose ratio out of tight band \
         {ADJOINT_ELECTRON_TIGHT_BAND:?}: {ratio:.3}"
    );
}

#[test]
fn electron_sphere_matches_1d_transport() {
    pin_legacy_electron_model();
    let Some(rows) = compare_at_depths("ELECTRON", &electron_spectrum_rows(), &[0.27, 0.54, 1.35])
    else {
        return;
    };
    report("electron, Al", &rows);
    for row in &rows {
        let ratio = row.det_rad_day / row.mc_rad_day.max(1e-300);
        assert!(
            (ELECTRON_BAND.0..=ELECTRON_BAND.1).contains(&ratio),
            "electron dose ratio at {} g/cm² out of band: {ratio:.3}",
            row.depth_g_cm2
        );
    }
}

/// The five shields of the Geant4 AE9 rows: material, file tag, density [g/cm³].
const AE9_SHIELDS: [(&str, &str, f64); 5] = [
    ("polyethylene", "pe", 0.94),
    ("aluminum", "al", 2.699),
    ("iron", "fe", 7.874),
    ("copper", "cu", 8.96),
    ("tungsten", "w", 19.3),
];

/// The AE9 electron spectrum of the Geant4 rows, the physics tables and the cuts,
/// or None without a library.
fn ae9_electron_inputs() -> Option<(Spectrum, PhysicsTables, ParticleCuts)> {
    // Five materials, so the standard library: the build-written root that
    // `data_dir()` falls back to holds only the seed materials. Same directory
    // as the 1D point gate in `dose_depth_materials.rs`.
    let dir = std::env::var("SRTC_DATA_DIR").unwrap_or_else(|_| "data/processed/jendl-5".into());
    if !std::path::Path::new(&dir).join("em_stopping.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("physics libraries ({dir}) unavailable"));
        return None;
    }
    let tables = PhysicsTables::load(&dir).expect("physics tables load");
    let cuts = ParticleCuts::from_transport(&srtc_rs::io::TransportConfig::default());
    let text = std::fs::read_to_string("geant4/sphere_dose/spectra/ae9_electron.txt")
        .expect("AE9 electron spectrum");
    let points: Vec<(f64, f64)> = text
        .lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
        .filter_map(|l| {
            let mut it = l.split_whitespace();
            Some((it.next()?.parse().ok()?, it.next()?.parse().ok()?))
        })
        .collect();
    Some((Spectrum::from_points(points), tables, cuts))
}

/// The 0.01 mm Si slab of the 1D point gate (`point_e_1d_matches_geant4_point_rows`)
/// [cm].
const POINT_DETECTOR_CM: f64 = 0.001;

/// The raytrace engine for one shield material under that spectrum.
fn ae9_electron_engine(
    spectrum: &Spectrum,
    tables: &PhysicsTables,
    cuts: ParticleCuts,
    material: MaterialKind,
    geometry: srtc_rs::io::TransportGeometry,
    detector_areal: f64,
) -> DeterministicEngine {
    let source = SourceCharacteristics::from_spectrum(
        spectrum,
        srtc_rs::physics::ParticleKind::Electron,
        512,
    )
    .expect("source characteristics");
    DeterministicEngine::build(
        tables,
        &[material],
        MaterialKind::Si,
        detector_areal,
        cuts,
        vec![source],
    )
    .expect("deterministic engine")
    .with_exit_geometry(geometry)
}

/// AE9 electron dose behind one material, deterministic engine against a
/// Geant4 reference directory under `geant4/sphere_dose/reference`. Returns
/// `(label, total, electron, photon, geant4)` per row [rad/day], or None
/// without a library.
fn ae9_electron_rows(
    reference: &str,
    geometry: srtc_rs::io::TransportGeometry,
) -> Option<Vec<(String, f64, f64, f64, f64)>> {
    let (spectrum, tables, cuts) = ae9_electron_inputs()?;
    let mut out = Vec::new();
    for (slug, tag, density) in AE9_SHIELDS {
        let material = MaterialKind::from_str(slug).expect("material");
        let rows = std::fs::read_to_string(format!(
            "geant4/sphere_dose/reference/{reference}/ae9_electron_{tag}.csv"
        ))
        .expect("Geant4 rows");
        let engine = ae9_electron_engine(
            &spectrum,
            &tables,
            cuts,
            material,
            geometry,
            POINT_DETECTOR_CM * MaterialKind::Si.density_g_cm3(),
        );
        for line in rows.lines().filter(|l| l.starts_with("e-,")) {
            let cols: Vec<&str> = line.split(',').collect();
            let mm: f64 = cols[1].parse().expect("shield_mm");
            let geant4: f64 = cols[2].parse().expect("geant4 rad/day");
            let det = engine
                .propagate_segments(&[MaterialSegment {
                    material,
                    thickness_g_cm2: mm * density / 10.0,
                }])
                .expect("propagate");
            out.push((
                format!("{tag} {mm} mm"),
                det.dose_rad_day,
                det.dose_by_species[1],
                det.dose_by_species[2],
                geant4,
            ));
        }
    }
    Some(out)
}

/// Assert each `(label, band)` row of `rows` and record it in the ledger.
fn assert_ae9_rows(what: &str, rows: &[(String, f64, f64, f64, f64)], bands: &[(&str, f64, f64)]) {
    for &(label, lo, hi) in bands {
        let (_, det, _, _, geant4) = rows
            .iter()
            .find(|r| r.0 == label)
            .unwrap_or_else(|| panic!("no Geant4 row '{label}'"));
        let ratio = det / geant4;
        let (lo, hi) = srtc_rs::testsupport::record_comparison(
            &format!("deterministic e- {label}, {what}"),
            *det,
            *geant4,
            lo,
            hi,
        );
        eprintln!("deterministic e- {label}, {what}: {det:.4e} / {geant4:.4e} = {ratio:.2}");
        assert!(
            (lo..=hi).contains(&ratio),
            "deterministic e- {label}, {what}: ratio {ratio:.2} outside {lo:.2}-{hi:.2}"
        );
    }
}

const SPHERICAL: srtc_rs::io::TransportGeometry = srtc_rs::io::TransportGeometry::Spherical4Pi;
const STRAIGHT: srtc_rs::io::TransportGeometry = srtc_rs::io::TransportGeometry::StraightAhead;

/// The raytrace's electron dose against the Geant4 POINT rows under AE9
/// (`reference/point_ae9`: centre of a sphere behind exactly R of shield, the
/// quantity a ray through R computes). With the spherical exit correction
/// (`DeterministicEngine::with_exit_geometry`, what `srtc raytrace` runs) the 15
/// rows read 0.82–1.07; straight ahead they read 1.4–24 (issue #79). The
/// engine has no random numbers, so these are exact for a given library:
///
///   PE 3 / 5 mm            1.06 / 1.01
///   Al 0.5 / 1 / 2 / 3 mm  0.95 / 0.89 / 0.82 / 1.07
///   Fe 0.3 / 0.5 / 1 mm    0.89 / 0.92 / 1.01
///   Cu 0.3 / 0.5 / 1 mm    0.94 / 0.96 / 0.99
///   W 0.2 / 0.3 / 0.5 mm   1.06 / 1.05 / 0.86
///
/// The rows and the strength fitted to them are of 2027-01-01 (single scattering);
/// with the strength before, the engine read 1.05–1.39 of them, W 0.5 mm 0.65.
#[test]
fn electron_dose_matches_geant4_point_rows() {
    let Some(rows) = ae9_electron_rows("point_ae9", SPHERICAL) else {
        return;
    };
    // The listed value ±7%: no random numbers, so only the code or the library
    // moves a row. Those whose band excludes 1 are pinned.
    let band = |label, listed: f64| (label, listed * 0.93, listed * 1.07);
    assert_ae9_rows(
        "vs Geant4 point",
        &rows,
        &[
            band("pe 3 mm", 1.06),
            band("pe 5 mm", 1.01),
            band("al 0.5 mm", 0.95),
            band("al 1 mm", 0.89),
            band("al 2 mm", 0.82),
            band("al 3 mm", 1.07),
            band("fe 0.3 mm", 0.89),
            band("fe 0.5 mm", 0.92),
            band("fe 1 mm", 1.01),
            band("cu 0.3 mm", 0.94),
            band("cu 0.5 mm", 0.96),
            band("cu 1 mm", 0.99),
            band("w 0.2 mm", 1.06),
            band("w 0.3 mm", 1.05),
            band("w 0.5 mm", 0.86),
        ],
    );
}

/// The electronics-box case: the wall stands off from the detector across a gap
/// (`reference/cavity_ae9`: the centre of an evacuated cavity in PE, Al, Fe, Cu or
/// W, gaps of 0.3 to 29 mm, AE9). An electron scattered in a wall that is far away
/// has further to go to get out than one in a ball around the detector, so the dose
/// is 0.2-0.5 of the solid one. The raytrace ignored the gap until 2026-12-22 and
/// read 1.16-4.28 of these rows. It now reads 0.88-1.19 with the 0.1 mm detector it
/// was fitted with (what the viewer sends) and 0.93-1.26 with the 0.01 mm one here.
/// The strength is fitted to these rows, so this gate holds a fit, not a prediction.
#[test]
fn electron_dose_behind_a_gap_matches_geant4_cavity_rows() {
    let Some((spectrum, tables, cuts)) = ae9_electron_inputs() else {
        return;
    };
    let rows = std::fs::read_to_string("geant4/sphere_dose/reference/cavity_ae9/ae9_electron.csv")
        .expect("Geant4 cavity rows");
    let mut out = Vec::new();
    for (slug, tag, density) in AE9_SHIELDS {
        let material = MaterialKind::from_str(slug).expect("material");
        let engine = ae9_electron_engine(
            &spectrum,
            &tables,
            cuts,
            material,
            SPHERICAL,
            POINT_DETECTOR_CM * MaterialKind::Si.density_g_cm3(),
        );
        for line in rows.lines().filter(|l| l.starts_with(&format!("{tag},"))) {
            let c: Vec<f64> = line
                .split(',')
                .skip(1)
                .map(|v| v.parse().expect("number"))
                .collect();
            let (wall, gap, geant4) = (c[0], c[1], c[3]);
            let areal = wall * density / 10.0;
            let standoff = srtc_rs::raytrace::standoff([(gap, 0.0), (wall, areal)]);
            let segment = MaterialSegment {
                material,
                thickness_g_cm2: areal,
            };
            let (det, _) = engine
                .propagate_field(&[segment], standoff)
                .expect("propagate");
            out.push((
                format!("{tag} {wall} mm behind {gap} mm"),
                det.dose_rad_day,
                det.dose_by_species[1],
                det.dose_by_species[2],
                geant4,
            ));
        }
    }
    assert_eq!(out.len(), 20, "every cavity row is compared");
    let bands: Vec<(&str, f64, f64)> = out.iter().map(|r| (r.0.as_str(), 0.80, 1.33)).collect();
    assert_ae9_rows("vs Geant4 cavity", &out, &bands);
}

/// Deeper, where bremsstrahlung photons carry the dose, against Geant4 with the
/// same detector: 0.0233 g/cm² of silicon at the centre of a 10 mm cavity
/// (`reference/thin_detector_ae9.csv`, run as a 100 µm mean chord).
///
/// The Si ball of the shell rows (radius R/10) is a different detector at these
/// depths: Geant4 reads PE 20 mm 0.130 rad/day with the ball and 0.269 with the
/// thin detector, W 5 mm 0.0284 and 0.0394. Until 2026-12-31 this test used the
/// ball and called 2.00 at PE 20 mm a transport over-read.
///
/// Al 8 mm agrees. The other six are PINNED at today's reading ±7% (no random
/// numbers): Al 2 mm 1.16 and Fe 1 mm 1.44 high, where source electrons still
/// arrive across the gap; PE 20 mm 0.83, Fe 5 mm 0.76, W 2 / 5 mm 0.42 / 0.59
/// low, where the kerma response cannot see the electrons the wall feeds the
/// silicon.
#[test]
fn deep_electron_dose_against_geant4_thin_detector_rows() {
    const DETECTOR_AREAL_G_CM2: f64 = 0.0233;
    let Some((spectrum, tables, cuts)) = ae9_electron_inputs() else {
        return;
    };
    let text = std::fs::read_to_string("geant4/sphere_dose/reference/thin_detector_ae9.csv")
        .expect("Geant4 thin-detector rows");
    let mut out = Vec::new();
    for (slug, tag, density) in AE9_SHIELDS {
        let material = MaterialKind::from_str(slug).expect("material");
        let engine = ae9_electron_engine(
            &spectrum,
            &tables,
            cuts,
            material,
            SPHERICAL,
            DETECTOR_AREAL_G_CM2,
        );
        for line in text.lines().filter(|l| l.starts_with(&format!("{tag},"))) {
            let c: Vec<f64> = line
                .split(',')
                .skip(1)
                .map(|v| v.parse().expect("number"))
                .collect();
            let (wall, gap, geant4) = (c[0], c[1], c[3]);
            assert_eq!(c[2], DETECTOR_AREAL_G_CM2, "{tag} {wall} mm");
            let areal = wall * density / 10.0;
            let (det, _) = engine
                .propagate_field(
                    &[MaterialSegment {
                        material,
                        thickness_g_cm2: areal,
                    }],
                    srtc_rs::raytrace::standoff([(gap, 0.0), (wall, areal)]),
                )
                .expect("propagate");
            out.push((
                format!("{tag} {wall} mm"),
                det.dose_rad_day,
                det.dose_by_species[1],
                det.dose_by_species[2],
                geant4,
            ));
        }
    }
    assert_eq!(out.len(), 7, "every thin-detector row is compared");
    assert_ae9_rows("vs Geant4 thin detector", &out, &[("al 8 mm", 0.94, 1.12)]);
    let pin = |label, listed: f64| (label, listed * 0.93, listed * 1.07);
    assert_ae9_rows(
        "vs Geant4 thin detector [PINNED]",
        &out,
        &[
            pin("pe 20 mm", 0.83),
            pin("al 2 mm", 1.16),
            pin("fe 1 mm", 1.44),
            pin("fe 5 mm", 0.76),
            pin("w 2 mm", 0.42),
            pin("w 5 mm", 0.59),
        ],
    );
}

/// Depths with no thin-detector row, against the Si BALL of the shell rows
/// (radius R/10). Not the same detector, so 1 is not the right answer here:
/// PINNED ±7% to hold the engine still, and no more.
#[test]
fn deep_electron_dose_pinned_against_geant4_ball_rows() {
    let Some(rows) = ae9_electron_rows("shell_ae9", SPHERICAL) else {
        return;
    };
    let pin = |label, listed: f64| (label, listed * 0.93, listed * 1.07);
    assert_ae9_rows(
        "vs Geant4 ball [PINNED, another detector]",
        &rows,
        &[
            pin("fe 10 mm", 1.05),
            pin("cu 5 mm", 1.01),
            pin("w 1 mm", 0.40),
            pin("w 10 mm", 0.93),
            pin("pe 50 mm", 1.86),
        ],
    );
}

/// What the correction is correcting: the same rows with electrons carried
/// straight ahead read 1.4× (polyethylene) to 24× (tungsten) Geant4, and every
/// one reads higher than with the correction. Kept so the uncorrected engine's
/// error stays a measured number rather than a memory.
#[test]
fn straight_ahead_electron_dose_overreads_geant4_point_rows() {
    let (Some(straight), Some(spherical)) = (
        ae9_electron_rows("point_ae9", STRAIGHT),
        ae9_electron_rows("point_ae9", SPHERICAL),
    ) else {
        return;
    };
    for (a, b) in straight.iter().zip(&spherical) {
        assert!(
            a.1 > b.1,
            "{}: straight-ahead {:.3e} not above corrected {:.3e}",
            a.0,
            a.1,
            b.1
        );
    }
    let ratio = |label: &str| {
        let r = straight.iter().find(|r| r.0 == label).expect("row");
        r.1 / r.4
    };
    for (label, lo, hi) in [
        ("al 1 mm", 1.80, 2.22),
        ("fe 1 mm", 4.6, 5.7),
        ("w 0.3 mm", 10.6, 13.1),
    ] {
        let r = ratio(label);
        assert!(
            (lo..=hi).contains(&r),
            "straight-ahead {label}: {r:.2} outside {lo}-{hi}"
        );
    }
}
