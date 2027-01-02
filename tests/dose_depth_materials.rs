//! Dose-depth regression across a Z spread: polyethylene, aluminium, iron,
//! copper, tungsten.
//!
//! ## Why a material spread
//!
//! Every dose-depth gate in this repo has been aluminium
//! (`reference_dose_depth.rs` vs Shield2Dose, `reference_adjoint_dose.rs` vs
//! Geant4), with Fe and W covered only for the **3D multigroup adjoint**
//! (`reference_fe_w_dose_depth.rs`). The 1D continuous-energy forward — the leg
//! the raytrace and the dose-depth curves in the viewer are built on — has never
//! been gated outside aluminium, and spectra checks alone cannot see it: a
//! transmitted spectrum can look right while the dose it folds to does not.
//!
//! Ungated is not the same as unknown: `docs/REFERENCE_CURVES.md` row 5 already
//! records "W e⁻ ~0.05 @2 mm (high-Z brems buildup gap)" from a hand
//! measurement in 2026-07. Nothing enforced it. This suite first measured
//! 0.07–0.09 at 0.97 and 3.86 g/cm² — against a reference later found to be
//! under-sampled; against the regenerated shell rows the 1D now reads 1.69 at
//! 0.5 mm and 1.01 at 2 mm (2027-01-01, `forward_electron_tungsten_ball_rows_are_pinned`)
//! and is pinned there. Tungsten is
//! where the dose behind the shield stops being surviving primaries and becomes
//! bremsstrahlung made inside the shield, so it indicts the radiative chain
//! rather than the electron transport aluminium validates.
//!
//! ## Coverage
//!
//! Each material is now compared against Geant4 for **both** SRTC transport
//! legs. Where another suite already owns a comparison, this one points at it
//! rather than duplicating the run:
//!
//! | material | Z/A | vs Geant4: SRTC 1D | vs Geant4: 3D adjoint |
//! |---|---|---|---|
//! | polyethylene | 0.570 | here | here |
//! | aluminium | 0.482 | here | `reference_adjoint_dose.rs` |
//! | iron | 0.466 | here | `reference_fe_w_dose_depth.rs` |
//! | copper | 0.456 | here | here |
//! | tungsten | 0.403 | here (pinned deficit) | `reference_fe_w_dose_depth.rs` |
//!
//! The polyethylene and copper references were generated for this suite
//! (`geant4/sphere_dose/reference/pe_cu_curves/`), with depths chosen so the
//! areal ladder matches the Al/Fe/W sets (0.27–4.70 g/cm²).
//!
//! **What "Geant4" means here** — 11.4.1, `FTFP_BERT_EMZ` (EM option 4),
//! G4EMLOW 8.8 / G4NDL 4.7.1 / G4PARTICLEXS 4.2. The full statement, including
//! every data library and the geometry conventions, is `geant4/GEANT4_PHYSICS.md`.
//! SRTC reads JENDL-5 through its own pipeline, so these are independent
//! evaluations rather than one data set behind two codes.
//!
//! Invariants are kept alongside the reference comparisons, because they catch a
//! different class of failure: a material table wired to the wrong composition
//! moves every depth together and can sit inside a ratio band, but it cannot keep
//! proton transmission ordered by shield Z/A across five materials.
//!
//! **Every reference here uses the shell convention** (2026-11-28,
//! `geant4/sphere_dose/reference/shell_ap9/` and `shell_ae9/`): R of shield *outside* the Si
//! detector ball, which is the question SRTC's 1D `Spherical4Pi` asks; the 3D
//! adjoint scores that ball itself since 2026-12-04 ([`adjoint_dose`]). The older solid-sphere references embed the
//! detector ball (radius max(0.1 mm, R/10)) INSIDE the R sphere, so its surface
//! sits behind only R − r_det: 0.2 mm of a "0.3 mm" shield, 0.9 R from 1 mm up.
//! That reads +7% at every depth ≥ 1 mm and +15–30% at 0.3–0.5 mm on a proton
//! curve, which was the "shallow high-Z proton deficit shared by both solvers".
//! The iron and tungsten solid rows were also 200 000-event runs, ±25% per row,
//! which put the wrong shape on the iron curve (1 mm +37%, 5 mm −17%).
//!
//! For AE9 electrons the embedded ball matters far more: the shell dose is 0.47
//! (Cu 0.3 mm) to 0.86 of the solid row, so every electron band below was
//! re-pinned against `shell_ae9/` on 2026-11-28, and the 1D `Spherical4Pi`
//! electron ramp — which had been calibrated against the solid aluminium rows —
//! was recalibrated against the aluminium shell rows the same day. The SRTC 1D
//! electron detector is now, like the protons', a Si slab of the reference ball's
//! mean chord ([`shell_e_detector_mm`]); it was a fixed 0.1 mm before.
//!
//! An independent check of the shell rows: the SRTC 3D FORWARD MC, tallying
//! energy in the Si ball of the same shell geometry (`sphere_forward_electron_probe`,
//! probe depth R + r_det), reads 0.97 / 0.92 (Al 0.5 / 1 mm), 1.00 / 1.02 (Fe),
//! 0.98 / 0.95 / 0.95 (Cu 0.3 / 0.5 / 1) and 1.02 / 1.02 (PE 3 / 5) of them. The
//! high-Z over-reads pinned below for the 1D forward and the 3D adjoint are
//! therefore theirs, not the reference's.
//!
//! Histories per bin default to a CI-sized count; raise with `SRTC_REF_HIST`.

use std::collections::HashMap;
use std::path::Path;
use std::str::FromStr;

#[cfg(feature = "geometry_3d")]
use srtc_rs::adjoint::MultigroupData;
use srtc_rs::io::{
    GeometryConfig, HistorySamplingMode, PhysicsConfig, ScoringConfig, ShieldLayer,
    SimulationConfig, SourceConfig, SpectrumPoint, TransportConfig, TransportGeometry,
};
#[cfg(feature = "geometry_3d")]
use srtc_rs::mc3d::{spherical_run::spherical_adjoint_dose_ball_cm, ParticleType};
#[cfg(feature = "geometry_3d")]
use srtc_rs::physics::PhysicsTables;
use srtc_rs::physics::{MaterialKind, ParticleKind};
use srtc_rs::transport::{RunRequest, TransportEngine};

const DATA_DIR: &str = "data/processed/jendl-5";
const SPECTRA_DIR: &str = "geant4/sphere_dose/spectra";
/// AP9 proton references for every material in the shell convention (R of
/// shield outside the detector ball) — the 1D / point-detector question.
const SHELL_REF: &str = "geant4/sphere_dose/reference/shell_ap9";
/// AE9 electron references in the same shell convention (detector ball radius
/// max(0.1, R/10) mm, R of shield outside it).
const SHELL_E_REF: &str = "geant4/sphere_dose/reference/shell_ae9";

/// Silicon slab thickness [mm] that matches a shell-reference row's detector:
/// the ball's radius is `max(0.03, shield_mm / 10)` mm, and a slab of its mean
/// chord, 4/3 of the radius, has the same volume-to-surface ratio. That matters
/// where protons stop in the detector: behind 0.3 mm of iron the 1D dose reads
/// 5.95 / 6.36 / 6.57 rad/day in a 0.1 / 0.03 / 0.01 mm slab, so the suite's
/// default 0.1 mm slab against Geant4's 0.03 mm ball read 0.90 at that row.
/// Both SRTC legs use it for the proton comparisons; deeper rows barely move.
fn shell_detector_mm(shield_mm: f64) -> f64 {
    4.0 / 3.0 * (shield_mm / 10.0).max(0.03)
}

/// The same mean-chord slab [mm] for a shell ELECTRON row, whose ball radius is
/// `max(0.1, shield_mm / 10)` mm. Electrons that stop in the ball are the
/// reason it matters: behind 5 mm of aluminium the 1D dose in a 0.67 mm slab is
/// ~0.75 of the dose in the 0.1 mm slab these comparisons used before
/// 2026-11-28 (where the reference ball has a 0.5 mm radius).
fn shell_e_detector_mm(shield_mm: f64) -> f64 {
    4.0 / 3.0 * (shield_mm / 10.0).max(0.1)
}

/// Si response-slab thickness [cm] for the ball adjoint: zero, the
/// thin-detector stopping power. The modelled ball already ranges out what
/// stops in it ([`adjoint_dose`]).
#[cfg(feature = "geometry_3d")]
const BALL_RESPONSE_CM: f64 = 0.0;

/// Radius [mm] of a shell PROTON row's Si detector ball: what the 3D adjoint
/// models, born over the ball ([`adjoint_dose`]).
#[cfg(feature = "geometry_3d")]
fn shell_ball_mm(shield_mm: f64) -> f64 {
    (shield_mm / 10.0).max(0.03)
}

/// Radius [mm] of a shell ELECTRON row's Si detector ball.
#[cfg(feature = "geometry_3d")]
fn shell_e_ball_mm(shield_mm: f64) -> f64 {
    (shield_mm / 10.0).max(0.1)
}
const DETECTOR_THICKNESS_CM: f64 = 0.01;

/// RNG seed for the 1D forward runs (`SRTC_REF_SEED`, default 1) — the bands
/// below are re-pinned over seeds 1–4 with it.
fn ref_seed() -> u64 {
    std::env::var("SRTC_REF_SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1)
}

fn ref_hist() -> u64 {
    std::env::var("SRTC_REF_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1_500)
}

/// Present in the compendium under these slugs; density from NIST.
struct Shield {
    slug: &'static str,
    density_g_cm3: f64,
}

const PE: Shield = Shield {
    slug: "polyethylene",
    density_g_cm3: 0.94,
};
const AL: Shield = Shield {
    slug: "aluminum",
    density_g_cm3: 2.699,
};
const FE: Shield = Shield {
    slug: "iron",
    density_g_cm3: 7.874,
};
const CU: Shield = Shield {
    slug: "copper",
    density_g_cm3: 8.96,
};
const W: Shield = Shield {
    slug: "tungsten",
    density_g_cm3: 19.3,
};

fn prerequisites_present() -> bool {
    if !Path::new(DATA_DIR).join("em_stopping.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("physics libraries ({DATA_DIR}) unavailable"));
        return false;
    }
    if !Path::new(SPECTRA_DIR).join("ae9_electron.txt").is_file() {
        srtc_rs::testsupport::note_skip(&format!("reference spectra ({SPECTRA_DIR}) unavailable"));
        return false;
    }
    true
}

/// `energy_MeV  differential_flux` pairs, the format the committed IRENE
/// exports for the Geant4 sphere references use — so both codes are driven by
/// one source and the comparison needs no renormalization.
fn read_spectrum(name: &str) -> Vec<SpectrumPoint> {
    let text = std::fs::read_to_string(Path::new(SPECTRA_DIR).join(name))
        .unwrap_or_else(|e| panic!("reading {SPECTRA_DIR}/{name}: {e}"));
    text.lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .filter_map(|l| {
            let mut it = l.split_whitespace();
            Some(SpectrumPoint {
                energy_mev: it.next()?.parse().ok()?,
                value: it.next()?.parse().ok()?,
            })
        })
        .collect()
}

/// 1D forward dose [rad/day] in the silicon detector behind `depth_g_cm2` of
/// `shield`, in the `Spherical4Pi` convention — an isotropic field on a solid
/// sphere with a central detector, which is the geometry the Geant4 references
/// were generated in. (`StraightAhead`, the CLI default, is a normal-incidence
/// beam and reads 2.5–3.6× hot for electrons at these depths.)
///
/// Memoized for the life of the test binary: the three invariant tests ask for
/// many of the same points (same seed, same histories, so the same dose), and
/// each is a full transport run. Concurrent requests for one point wait for a
/// single run.
fn forward_dose(
    shield: &Shield,
    particle: ParticleKind,
    spectrum: &[SpectrumPoint],
    depth_g_cm2: f64,
) -> f64 {
    use std::sync::{Arc, Mutex, OnceLock};
    type Key = (&'static str, String, u64, usize, u64);
    static MEMO: OnceLock<Mutex<HashMap<Key, Arc<OnceLock<f64>>>>> = OnceLock::new();
    let key = (
        shield.slug,
        format!("{particle:?}"),
        depth_g_cm2.to_bits(),
        spectrum.len(),
        spectrum.first().map_or(0, |p| p.value.to_bits()),
    );
    let cell = MEMO
        .get_or_init(Default::default)
        .lock()
        .unwrap()
        .entry(key)
        .or_default()
        .clone();
    *cell.get_or_init(|| {
        forward_dose_det(
            shield,
            particle,
            spectrum,
            depth_g_cm2,
            DETECTOR_THICKNESS_CM,
        )
    })
}

/// [`forward_dose`] with an explicit silicon detector-slab thickness [cm].
fn forward_dose_det(
    shield: &Shield,
    particle: ParticleKind,
    spectrum: &[SpectrumPoint],
    depth_g_cm2: f64,
    detector_cm: f64,
) -> f64 {
    forward_dose_seeded(
        shield,
        particle,
        spectrum,
        depth_g_cm2,
        detector_cm,
        ref_hist(),
        ref_seed(),
    )
}

/// [`forward_dose_det`] with the histories per bin and the seed given.
fn forward_dose_seeded(
    shield: &Shield,
    particle: ParticleKind,
    spectrum: &[SpectrumPoint],
    depth_g_cm2: f64,
    detector_cm: f64,
    histories: u64,
    seed: u64,
) -> f64 {
    let material = MaterialKind::from_str(shield.slug)
        .unwrap_or_else(|e| panic!("material {}: {e}", shield.slug));
    // Keyed by deck material NAME, as a `MATERIAL DENSITY_G_CM3=` card would be.
    let mut densities: HashMap<String, f64> = HashMap::new();
    densities.insert(shield.slug.to_string(), shield.density_g_cm3);
    let config = SimulationConfig {
        source: SourceConfig {
            particle,
            spectrum_csv: "inline".to_string(),
            spectrum_unit: "per_cm2_mev_interval".to_string(),
            spectrum_form: "differential".to_string(),
            spectrum_interpolation: "log_linear".to_string(),
            inline_spectrum: spectrum.to_vec(),
            spectra: Vec::new(),
        },
        geometry: GeometryConfig {
            shield_material: material,
            detector_material: MaterialKind::Si,
            detector_thickness_cm: detector_cm,
            layers: Vec::<ShieldLayer>::new(),
            material_densities: densities,
            detector_material_name: "SI".to_string(),
        },
        scoring: ScoringConfig {
            detector_area_cm2: 1.0,
            detector_mass_kg: None,
            ..Default::default()
        },
        physics: PhysicsConfig {
            data_dir: DATA_DIR.to_string(),
            provider: "jendl".to_string(),
            stopping_mode: "total".to_string(),
            allow_effective_charge_scaling: false,
        },
        transport: TransportConfig {
            geometry: TransportGeometry::Spherical4Pi,
            ..TransportConfig::default()
        },
        energy_groups: Default::default(),
        raytrace: None,
        raytrace_curves: Default::default(),
        raytrace_spectra: Default::default(),
        mcnp_geometry: None,
    };
    let engine = TransportEngine::new(config).expect("building the transport engine");
    engine
        .run(RunRequest::new(
            depth_g_cm2,
            histories,
            HistorySamplingMode::FixedPerBin,
            seed,
        ))
        .unwrap_or_else(|e| panic!("{} {particle:?} at {depth_g_cm2} g/cm²: {e}", shield.slug))
        .dose_rad_day
}

/// 3D multigroup adjoint dose [rad/day] in the Geant4 shell geometry: a Si
/// ball of radius `ball_mm` with `shield_mm` of `shield` outside it, the
/// adjoint born over the ball — the ball average the `shell_*` rows tally.
/// Until 2026-12-04 this was the dose at a POINT behind `shield_mm`, which
/// reads high wherever the dose falls with depth (Al AE9 1.10–1.45 of the
/// shell rows at 0.5–8 mm).
///
/// The response is the thin-detector one ([`BALL_RESPONSE_CM`]): the ball is
/// modelled, so a particle that stops in it is already scored along its whole
/// track down to rest. A Si slab cap on top (the 4/3·radius mean chord the
/// point detector needed) counts that stopping twice and read the AP9 protons
/// 0.80–0.95 in all five materials, against 0.93–1.07 uncapped (four seeds,
/// 2026-12-04).
#[cfg(feature = "geometry_3d")]
fn adjoint_dose(
    shield: &Shield,
    particle: ParticleType,
    spectrum: &[SpectrumPoint],
    shield_mm: f64,
    ball_mm: f64,
) -> f64 {
    let data = Path::new(DATA_DIR);
    let mg = MultigroupData::load(data).expect("multigroup library");
    let tables = PhysicsTables::load(data).expect("physics tables");
    let material = MaterialKind::from_str(shield.slug).expect("material");
    // Averaged over seeds: the adjoint estimator is heavy-tailed, so one seed is
    // not a control — the same reason `reference_fe_w_dose_depth.rs` averages.
    let seeds = 3u64;
    let mut sum = 0.0;
    for k in 0..seeds {
        let mc = spherical_adjoint_dose_ball_cm(
            material,
            shield_mm / 10.0,
            ball_mm / 10.0,
            spectrum,
            particle,
            &mg,
            &tables,
            data,
            BALL_RESPONSE_CM,
            adjoint_hist(particle),
            ref_seed() * 1_000 + k,
        )
        .unwrap_or_else(|e| panic!("{} adjoint at {shield_mm} mm: {e}", shield.slug));
        sum += mc.dose_rad_day;
    }
    sum / seeds as f64
}

/// Adjoint histories per seed: 2 000 for electrons, 100 000 for protons
/// (`SRTC_REF_ADJ_HIST` overrides both). The ball adjoint births protons in
/// proportion to the thin-detector response, which is largest in the
/// low-energy groups that rarely reach the source, so a few heavy histories
/// set each seed: at 2 000 the 4-base-seed spread of a 3-seed average was
/// 0.04–0.10 and a base seed read high or low at every depth at once. Per-run
/// spread over eight seeds (PE and Fe, 2026-12-04): 0.02–0.10 at 20 000,
/// 0.012–0.034 at 100 000 (2.4× the time).
#[cfg(feature = "geometry_3d")]
fn adjoint_hist(particle: ParticleType) -> usize {
    std::env::var("SRTC_REF_ADJ_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(if particle == ParticleType::Proton {
            100_000
        } else {
            2_000
        })
}

/// A Geant4 curve from `dir`/`file`, keyed by shield mm·10. Zero rows are
/// statistical holes in the reference (no scoring event in the central
/// detector), documented as upper bounds only — they are dropped, not compared.
fn geant4_curve_in(dir: &str, file: &str, particle: &str) -> HashMap<u64, f64> {
    let path = Path::new(dir).join(file);
    let Ok(text) = std::fs::read_to_string(&path) else {
        return HashMap::new();
    };
    let mut out = HashMap::new();
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let cols: Vec<&str> = line.split(',').collect();
        if cols.len() < 3 || cols[0] != particle {
            continue;
        }
        let (Ok(mm), Ok(dose)) = (cols[1].parse::<f64>(), cols[2].parse::<f64>()) else {
            continue;
        };
        if dose > 0.0 {
            out.insert((mm * 10.0).round() as u64, dose);
        }
    }
    out
}

/// The curve's dose at `mm_tenths`/10 mm; a missing row fails the test.
fn row(curve: &HashMap<u64, f64>, mm_tenths: u64) -> f64 {
    *curve
        .get(&mm_tenths)
        .unwrap_or_else(|| panic!("no Geant4 row at {mm_tenths}/10 mm"))
}

/// A shell-convention AE9 electron curve (`shell_ae9/ae9_electron_{tag}.csv`).
fn shell_e_curve(tag: &str) -> HashMap<u64, f64> {
    geant4_curve_in(SHELL_E_REF, &format!("ae9_electron_{tag}.csv"), "e-")
}

/// 1D forward AE9 electron dose behind `shield_mm` of `shield`, in a Si slab of
/// the shell reference row's mean chord ([`shell_e_detector_mm`]).
fn forward_electron_dose(shield: &Shield, spectrum: &[SpectrumPoint], shield_mm: f64) -> f64 {
    forward_dose_det(
        shield,
        ParticleKind::Electron,
        spectrum,
        shield_mm * shield.density_g_cm3 / 10.0,
        shell_e_detector_mm(shield_mm) / 10.0,
    )
}

fn assert_band(label: &str, srtc: f64, g4: f64, lo: f64, hi: f64) {
    let ratio = srtc / g4;
    let (lo, hi) =
        srtc_rs::testsupport::record_comparison(&format!("{label}, vs Geant4"), srtc, g4, lo, hi);
    eprintln!("{label}: SRTC {srtc:.4e} / Geant4 {g4:.4e} = {ratio:.3} (band {lo}-{hi})");
    assert!(
        ratio >= lo && ratio <= hi,
        "{label}: SRTC/Geant4 = {ratio:.3}, outside the guarded band [{lo}, {hi}]"
    );
}

// --- anchored against Geant4 ------------------------------------------------

/// 1D forward AP9 proton dose against the shell-convention Geant4 reference for
/// `tag`, one `(mm·10, lo, hi)` band per reference row. Floors are the measured
/// mean − max(4σ, 5%); ceilings are 1.05 since 2026-12-31, so that agreement with
/// Geant4 (rows ±1.3–3%) never fails.
fn check_forward_proton(shield: &Shield, tag: &str, bands: &[(u64, f64, f64)]) {
    let file = format!("ap9_proton_{tag}.csv");
    let curve = geant4_curve_in(SHELL_REF, &file, "proton");
    assert!(
        !curve.is_empty(),
        "no Geant4 proton reference {SHELL_REF}/{file}"
    );
    assert_eq!(
        curve.len(),
        bands.len(),
        "{file}: one band per reference row"
    );
    let spectrum = read_spectrum("ap9_proton.txt");
    for &(mm_tenths, lo, hi) in bands {
        let g4 = row(&curve, mm_tenths);
        let mm = mm_tenths as f64 / 10.0;
        let depth = mm * shield.density_g_cm3 / 10.0;
        let srtc = forward_dose_det(
            shield,
            ParticleKind::Proton,
            &spectrum,
            depth,
            shell_detector_mm(mm) / 10.0,
        );
        assert_band(
            &format!("{} proton at {mm:.1} mm ({depth:.2} g/cm²)", shield.slug),
            srtc,
            g4,
            lo,
            hi,
        );
    }
}

/// Iron and tungsten, against the shell-convention references (40M events per
/// depth, 1.5–3% standard error).
///
/// Before 2026-11-28 these compared against 200 000-event solid-sphere rows:
/// iron read 0.785 / 0.857 / 1.16 at 0.5 / 2 / 5 mm and tungsten 0.82 / 0.59 /
/// 0.83 — a shape that was the reference's noise (re-run at 2e7 events in the
/// same solid geometry the iron rows move −3 / −27 / −9 / +21 / +10% at 0.5 /
/// 1 / 2 / 5 / 10 mm, tungsten −2 / −31 / −39 / −17 / +60%) on top of the
/// embedded-detector offset (module docs).
#[test]
fn forward_proton_matches_geant4_in_iron_and_tungsten() {
    if !prerequisites_present() {
        return;
    }
    // Measured 2026-11-28, seeds 1–4 at the CI count; mean (sd): iron 0.946
    // (0.004) / 0.975 (0.010) / 0.983 (0.009) / 0.981 (0.005) / 0.976 (0.006) /
    // 0.967 (0.005) at 0.3 / 0.5 / 1 / 2 / 5 / 10 mm; tungsten 1.003 (0.010) /
    // 0.989 (0.009) / 0.978 (0.006) / 0.959 (0.015) / 0.919 (0.012) at 0.5 / 1
    // / 2 / 5 / 10 mm. The reference rows carry their own 1.5–3% standard error.
    // 2026-12-31, seeds 1–3: tungsten 10 mm 0.908 (0.017), the rest within 0.01.
    check_forward_proton(
        &FE,
        "fe",
        &[
            (3, 0.90, 1.05),
            (5, 0.925, 1.05),
            (10, 0.935, 1.05),
            (20, 0.93, 1.05),
            (50, 0.925, 1.05),
            (100, 0.915, 1.05),
        ],
    );
    check_forward_proton(
        &W,
        "w",
        &[
            (5, 0.95, 1.055),
            (10, 0.94, 1.05),
            (20, 0.925, 1.05),
            (50, 0.895, 1.05),
            (100, 0.87, 1.05),
        ],
    );
}

#[test]
fn forward_electron_matches_geant4_in_iron() {
    if !prerequisites_present() {
        return;
    }
    let spectrum = read_spectrum("ae9_electron.txt");
    let curve = shell_e_curve("fe");
    assert!(!curve.is_empty(), "no Geant4 electron reference for iron");
    // Against the reference regenerated 2026-11-24 (the old rows were 26% high
    // at 0.5 mm and 6% low at 1 mm). The 2 mm point (1.57 g/cm²) is past the
    // primary range, where the dose is bremsstrahlung; it read 0.33 against the
    // old row, which was 2.2× high.
    //
    // Measured 2026-11-28, four seeds: 1.082 (sd 0.019) at 0.5 mm, 1.211
    // (0.010) at 1 mm against the SOLID rows. Against the shell rows (detector
    // behind exactly R; 6e7 / 5e8 events, ±2.5 / 3.4%) the solid-calibrated
    // ramp read 1.72 / 1.78, and after the shell recalibration of the ramp on
    // aluminium (`spherical_4pi.rs`) 1.470 (0.022) / 1.497 (0.014): a KNOWN 1D
    // high-Z over-read, shared with copper. The 3D forward MC in the same shell
    // geometry reads 1.00 / 1.02, so it is the 1D ramp (radiation lengths only,
    // no material term), not the reference. Bands mean ± max(4σ, 5%).
    //
    // Since 2026-12-01 the 1D ramp has a material term and is fitted to the
    // Geant4 POINT rows (`point_ae9/`, gated in `point_e_1d_matches_geant4_point_rows`);
    // these shell rows tally a Si ball of radius max(0.1 mm, R/10), whose dose is
    // 1.2–1.9× below the point, so against them the point-calibrated 1D reads
    // high by about that factor. Four seeds: 1.331 (0.019) / 1.411 (0.013); against the
    // point rows the same 1D reads 0.99 / 0.92. Bands mean ± max(4σ, 5%).
    //
    // 2026-12-03: the shell rows were regenerated with variance reduction
    // (`scripts/run_shell_ae9_vr.py`: weighted log-uniform source energies and
    // bremsstrahlung splitting, ±0.6–7% at every row).
    // 1 mm moved +6% (8.89 → 9.45 rad/day). Seeds 1–4: 1.303 (0.019) / 1.330
    // (0.012). Bands mean ± max(4σ, 5%).
    //
    // 2027-01-01: bremsstrahlung losses in the 1D became separate photons and the
    // ramp was refitted to single-scattering point rows; 1.087 (sd 0.017) / 1.242 (0.014).
    // Bands mean ± 5% over eight seeds.
    for (mm, lo, hi) in [(5u64, 1.01, 1.165), (10, 1.18, 1.305)] {
        let g4 = row(&curve, mm);
        let depth = mm as f64 / 10.0 * FE.density_g_cm3 / 10.0;
        let srtc = forward_electron_dose(&FE, &spectrum, mm as f64 / 10.0);
        assert_band(
            &format!(
                "iron electron at {:.1} mm ({depth:.2} g/cm²) [ball row]",
                mm as f64 / 10.0
            ),
            srtc,
            g4,
            lo,
            hi,
        );
    }
}

/// Pinned so it cannot silently drift: behind tungsten the 1D forward electron
/// dose is 1.69 of Geant4 at 0.5 mm and 1.01 at 2 mm (ball rows, 2027-01-01).
///
/// Until 2026-11-24 this read "an order of magnitude below Geant4 at both
/// depths" (0.07–0.09) — against a reference that was itself wrong. The
/// `fe_w_curves` electron rows had been generated with 4e5–3e6 events, a
/// handful of hits each; regenerated at 1.5e8–3e8 events the tungsten points
/// fell 2.1× (0.5 mm) and 20× (2 mm). The 0.5 mm deficit is real. The 2 mm
/// point is past the primary range, all bremsstrahlung, and the reference
/// there is still only ±35% (11 scoring chunks of 300).
///
/// Re-measured 2026-11-28 over four seeds: 0.151 (sd 0.005) at 0.5 mm, 1.72
/// (sd 0.14, 8% RSD — the 1D side is noisy here too) at 2 mm. Bands are ±4σ
/// (0.5 mm: was 0.08–0.30, ~15σ; 2 mm: was 1.0–4.0, up to 16σ on the high side).
///
/// Later on 2026-11-28 Klein–Nishina Compton and pair annihilation photons moved
/// both (seed 1): 0.5 mm 0.151 → 0.131, 2 mm 1.72 → 1.215 (toward Geant4). The
/// bands are re-centred on the new values with the sds above (0.005; 8% RSD →
/// 0.10 at 2 mm), still ±4σ.
///
/// Since 2026-11-28 against the shell rows (detector behind exactly R) and a
/// mean-chord Si slab, four seeds: 0.339 (sd 0.012) at 0.5 mm — the 0.13 was
/// mostly the embedded detector's missing 0.1 mm of tungsten (the shell dose is
/// 0.39 of the solid row there; 6e8 events, ±6.5%) — and 0.960 (sd 0.142) at
/// 2 mm, where the shell row is 7 scoring chunks of 200 (±47%) and the band is
/// ±4σ of the 1D spread alone. Tungsten is ≥ 0.14 radiation lengths at both
/// depths, so the ramp is saturated and its recalibration does not move them.
///
/// 2026-12-01: the ramp's material term and its saturation moved to X = 0.155,
/// so 0.5 mm (X = 0.143) is no longer saturated, and compound radiation
/// lengths are composition-derived: 0.730 (sd 0.023) at 0.5 mm, 0.851 (0.144)
/// at 2 mm, four seeds. The shell row tallies a 0.1 mm-radius ball; the point
/// rows at 0.2 / 0.3 mm sit 1.7 / 1.9× above their ball, and there the 1D reads
/// 1.13 / 0.97 of the point. Bands mean ± max(4σ, 5%).
///
/// 2026-12-31: the 2 mm row runs 20 times the histories; at 1 500 its sd was 0.14
/// and the band 0.275–1.43. Seeds 1–4 now read 1.012 / 0.930 / 0.977 / 1.026,
/// 0.986 (sd 0.043); band mean ± 4σ. It is photon-carried, and bremsstrahlung
/// leaves about twice too wide (`mc3d::brems_angle`): the value is today's, not a
/// right answer. The `#[ignore]`d target that stood here (0.80–1.25 of this 0.1
/// mm-radius ball row) is gone: the 1D computes the point dose, 1.7–1.9 of the
/// ball in tungsten, and the point rows have their own gate
/// (`point_e_1d_matches_geant4_point_rows`).
///
/// 2027-01-01, eight seeds: 1.688 (sd 0.024) at 0.5 mm and 1.007 (0.032) at 2 mm. At
/// 0.5 mm two changes add: bremsstrahlung losses as separate photons instead of a
/// Gaussian cut at zero, which had made MeV electrons lose too much, and then
/// the refitted ramp (1.26 times). The same dose is 1.03 of the point row, so what is
/// pinned here is the distance from the ball to the point.
#[test]
fn forward_electron_tungsten_ball_rows_are_pinned() {
    if !prerequisites_present() {
        return;
    }
    let spectrum = read_spectrum("ae9_electron.txt");
    let curve = shell_e_curve("w");
    assert!(
        !curve.is_empty(),
        "no Geant4 electron reference for tungsten"
    );
    for (mm, hist_factor, lo, hi) in [(5u64, 1, 1.57, 1.81), (20, 20, 0.86, 1.16)] {
        let g4 = row(&curve, mm);
        let depth = mm as f64 / 10.0 * W.density_g_cm3 / 10.0;
        let shield_mm = mm as f64 / 10.0;
        let srtc = forward_dose_seeded(
            &W,
            ParticleKind::Electron,
            &spectrum,
            depth,
            shell_e_detector_mm(shield_mm) / 10.0,
            ref_hist() * hist_factor,
            ref_seed(),
        );
        assert_band(
            &format!(
                "tungsten electron at {:.1} mm ({depth:.2} g/cm²) [PINNED]",
                mm as f64 / 10.0
            ),
            srtc,
            g4,
            lo,
            hi,
        );
    }
}

// --- invariants, for the materials with no committed curve ------------------

#[test]
fn proton_dose_falls_monotonically_with_areal_depth_in_every_material() {
    if !prerequisites_present() {
        return;
    }
    let spectrum = read_spectrum("ap9_proton.txt");
    for shield in [&PE, &AL, &FE, &CU, &W] {
        let mut previous = f64::INFINITY;
        for depth in [0.25, 1.0, 5.0] {
            let dose = forward_dose(shield, ParticleKind::Proton, &spectrum, depth);
            assert!(
                dose.is_finite() && dose > 0.0,
                "{} proton dose at {depth} g/cm² is {dose}",
                shield.slug
            );
            assert!(
                dose < previous,
                "{} proton dose rose with depth: {dose} at {depth} g/cm² vs {previous} shallower",
                shield.slug
            );
            previous = dose;
        }
    }
}

/// Behind equal areal depth, a higher-Z shield passes MORE proton dose, because
/// mass stopping power scales with Z/A (0.570 for polyethylene down to 0.403 for
/// tungsten). This is the check that catches a material table wired to the wrong
/// composition, whatever the reference curves say.
#[test]
fn proton_transmission_orders_by_shield_z_over_a() {
    if !prerequisites_present() {
        return;
    }
    let spectrum = read_spectrum("ap9_proton.txt");
    let at = |shield: &Shield| forward_dose(shield, ParticleKind::Proton, &spectrum, 1.0);
    let (pe, al, cu, w) = (at(&PE), at(&AL), at(&CU), at(&W));
    assert!(
        pe < al,
        "polyethylene ({pe:.3}) should pass less proton dose than aluminium ({al:.3})"
    );
    assert!(
        al < cu,
        "aluminium ({al:.3}) should pass less than copper ({cu:.3})"
    );
    assert!(
        cu < w,
        "copper ({cu:.3}) should pass less than tungsten ({w:.3})"
    );
    // Measured 1.49–1.52 / 1.84–1.87 / 2.13–2.15 / 2.70–2.72 rad/day at
    // 1 g/cm² (four seeds, 2026-11-28): the spread across the whole Z range is
    // under 2×, which is the point of working in g/cm². w/pe read 1.78–1.83
    // (sd 1.2%); held to 1.70–1.95 (±~5σ) instead of the old "under 3×".
    assert!(
        (1.70..1.95).contains(&(w / pe)),
        "proton dose spread across the Z range is {:.2}×, measured 1.78–1.83 in areal density",
        w / pe
    );
}

/// Electrons attenuate far more steeply than protons over the same areal depth,
/// in every material — the basic separation between a range-limited light
/// particle and a minimum-ionizing one. Measured 2026-11-28 (four seeds):
/// protons keep 0.127–0.150 of their dose over 0.25→5 g/cm², electrons
/// 1.8e-4–3.0e-4, so e/p = 0.0012–0.0023.
#[test]
fn electrons_attenuate_far_more_steeply_than_protons() {
    if !prerequisites_present() {
        return;
    }
    let protons = read_spectrum("ap9_proton.txt");
    let electrons = read_spectrum("ae9_electron.txt");
    for shield in [&PE, &AL, &CU] {
        let p_ratio = forward_dose(shield, ParticleKind::Proton, &protons, 5.0)
            / forward_dose(shield, ParticleKind::Proton, &protons, 0.25);
        let e_ratio = forward_dose(shield, ParticleKind::Electron, &electrons, 5.0)
            / forward_dose(shield, ParticleKind::Electron, &electrons, 0.25);
        // PE 0.149, Al 0.134–0.142, Cu 0.127–0.132 (per-material sd ≤ 3%):
        // one shared band at ±~4σ of the extremes (was 0.05–0.35).
        assert!(
            (0.11..0.17).contains(&p_ratio),
            "{} proton attenuation 0.25→5 g/cm² is {p_ratio:.3}, expected 0.11–0.17",
            shield.slug
        );
        // e/p ≤ 0.0023 measured; /200 keeps a factor 2 for the noisy 5 g/cm²
        // electron dose (±15% across seeds) where /20 kept a factor 20.
        assert!(
            e_ratio < p_ratio / 200.0,
            "{} electron attenuation ({e_ratio:.2e}) should be far steeper than proton ({p_ratio:.3})",
            shield.slug
        );
    }
}

// --- polyethylene and copper, against references generated for this suite ----

/// Polyethylene and copper, against the shell-convention references.
///
/// Against the 2026-08-29 solid-sphere rows (1e6 events) copper read 0.749 /
/// 0.819 / 0.741 / 0.909 / 0.952 at 0.3 / 0.5 / 1 / 2 / 5 mm — "low like iron
/// and tungsten" — and polyethylene 0.97–1.05. The low shallow copper rows were
/// the embedded detector (its surface 0.2 mm behind a "0.3 mm" shell) and the
/// 1 / 2 mm rows 15–18% high from statistics (re-run at 1e7 events).
#[test]
fn forward_proton_matches_geant4_in_polyethylene_and_copper() {
    if !prerequisites_present() {
        return;
    }
    // Measured 2026-11-28, seeds 1–4 at the CI count; mean (sd): polyethylene
    // 0.955 (0.006) / 0.946 (0.004) / 0.934 (0.005) / 0.931 (0.008) / 0.932
    // (0.004) at 3 / 5 / 10 / 20 / 50 mm, copper 0.977 (0.009) / 0.952 (0.006)
    // / 0.985 (0.008) / 0.948 (0.005) / 0.963 (0.007) at 0.3 / 0.5 / 1 / 2 / 5
    // mm. 2026-12-31, seeds 1–3: polyethylene 0.956 / 0.945 / 0.928 / 0.917 /
    // 0.910 (sd 0.004–0.007), a little lower with depth than in November, cause
    // not looked for; copper unchanged. (Polyethylene read 0.97–1.05 against the
    // solid rows: the same +7% embedded-detector offset, on the other side of 1.)
    check_forward_proton(
        &PE,
        "pe",
        &[
            (30, 0.905, 1.05),
            (50, 0.895, 1.05),
            (100, 0.885, 1.05),
            (200, 0.88, 1.05),
            (500, 0.885, 1.05),
        ],
    );
    check_forward_proton(
        &CU,
        "cu",
        &[
            (3, 0.925, 1.05),
            (5, 0.905, 1.05),
            (10, 0.935, 1.05),
            (20, 0.9, 1.05),
            (50, 0.915, 1.05),
        ],
    );
}

/// Electrons in the two new materials, shallow only.
///
/// Deep polyethylene has its own test below: past the primary range the dose
/// is bremsstrahlung photons, a different physics path from these rows.
#[test]
fn forward_electron_matches_geant4_in_polyethylene_and_copper_shallow() {
    if !prerequisites_present() {
        return;
    }
    let spectrum = read_spectrum("ae9_electron.txt");
    // Bands re-measured 2026-11-27, when polyethylene and copper got their own
    // ESTAR stopping powers instead of 4-point placeholders / Z/A-scaled
    // aluminium: PE 1.46 / 1.20 / 1.17 → 1.03 / 1.01 / 1.24 and Cu 0.83 / 0.80 →
    // 0.99 / 1.00. Cu at 1.0 mm (0.90 g/cm², the end of the AE9 electron range)
    // went 1.09 → 1.47: the old copper stopping was 8% high at 1 MeV and stopped
    // electrons early, hiding a 1D over-penetration in high-Z shields that the
    // 3D adjoint, on the same corrected stopping, does not show (1.05). Pinned
    // KNOWN HIGH there, not tuned away.
    //
    // Re-measured 2026-11-28 over four seeds; mean (sd): PE 1.027 (0.011) /
    // 1.004 (0.015) / 1.230 (0.010), Cu 0.996 (0.013) / 0.991 (0.010) / 1.449
    // (0.022) — against the SOLID rows (2e6 events, the copper ones with the
    // detector ball inside a 0.3 mm sphere, i.e. behind 0.2 mm).
    //
    // Against the shell rows (detector behind exactly R; PE 3e7–4e8 events,
    // Cu 2.5e7–7.5e8, ±2–4%), four seeds, before → after the shell
    // recalibration of the 1D ramp: PE 1.102 → 1.007 (0.008) / 1.041 → 0.914
    // (0.004) / 1.286 → 1.099 (0.007) at 3 / 5 / 10 mm; Cu 2.065 → 1.747
    // (0.017) / 1.698 → 1.448 (0.011) / 1.996 → 1.677 (0.023) at 0.3 / 0.5 /
    // 1 mm. Polyethylene was not in the calibration and lands within 10%.
    // Copper is high at every depth, not only at the range end — the
    // "agreement" at 0.3–0.5 mm was the embedded detector's missing shield
    // cancelling the 1D high-Z over-read. The 3D forward MC in the same shell
    // geometry reads 0.95–0.98 for copper, so this is the 1D ramp's, pinned
    // KNOWN HIGH. Bands mean ± max(4σ, 5%).
    //
    // Since 2026-12-01 the 1D ramp has a material term and is fitted to the
    // Geant4 POINT rows (`point_ae9/`, gated in `point_e_1d_matches_geant4_point_rows`);
    // these shell rows tally a Si ball of radius max(0.1 mm, R/10), whose dose is
    // 1.2–1.9× below the point, so against them the point-calibrated 1D reads
    // high by about that factor. Four seeds: PE 1.417 (0.010) / 1.444 (0.007) / 1.912
    // (0.016) at 3 / 5 / 10 mm (point rows: 1.12 / 1.00 at 3 / 5 mm); Cu 1.432
    // (0.013) / 1.268 (0.010) / 1.522 (0.021) at 0.3 / 0.5 / 1 mm (point rows:
    // 1.01 / 0.91 / 1.02). Bands mean ± max(4σ, 5%).
    //
    // 2027-01-01: bremsstrahlung losses in the 1D became separate photons and the
    // ramp was refitted to single-scattering point rows; PE 1.161 / 1.159 / 1.546,
    // Cu 1.191 / 1.092 / 1.478 (sd 0.010-0.018).
    // Bands mean ± 5% over eight seeds.
    for (shield, file, depths) in [
        (
            &PE,
            "pe",
            vec![
                (30u64, 1.1, 1.22, " [ball row]"),
                (50, 1.1, 1.22, " [ball row]"),
                (100, 1.465, 1.625, " [ball row]"),
            ],
        ),
        (
            &CU,
            "cu",
            vec![
                (3u64, 1.13, 1.255, " [ball row]"),
                (5, 1.03, 1.15, " [ball row]"),
                (10, 1.4, 1.555, " [ball row]"),
            ],
        ),
    ] {
        let curve = shell_e_curve(file);
        assert!(!curve.is_empty(), "no Geant4 electron reference for {file}");
        for (mm_tenths, lo, hi, tag) in depths {
            let g4 = row(&curve, mm_tenths);
            let mm = mm_tenths as f64 / 10.0;
            let depth = mm * shield.density_g_cm3 / 10.0;
            let srtc = forward_electron_dose(shield, &spectrum, mm);
            assert_band(
                &format!(
                    "{} electron at {mm:.1} mm ({depth:.2} g/cm²){tag}",
                    shield.slug
                ),
                srtc,
                g4,
                lo,
                hi,
            );
        }
    }
}

/// Past the primary electron range in polyethylene the dose is carried by
/// bremsstrahlung photons. This was a pinned KNOWN HIGH (2.3× at 1.88 g/cm²,
/// 3.5× at 4.70) until 2026-11-25, and both halves of it were errors:
///
/// - the Geant4 reference rows were a handful of hits (regenerated at 3e8
///   events: the 20 mm row had been 2.4× low), and
/// - the 1D stack's compound photon table mixed elements by ATOM fraction on
///   disjoint energy grids (`evaluated.rs::build_photon_rows`), so PE barely
///   absorbed the soft bremsstrahlung it should — PE photon dose fell 2.9–3.5×
///   with the fix.
///
/// Measured after both: 1.00 at 20 mm, 1.25 at 50 mm. Now a gate.
///
/// Re-measured 2026-11-28 over four seeds: 1.100 (sd 0.003) at 20 mm, 1.170
/// (sd 0.055) at 50 mm. Per-depth bands, mean ± max(4σ, 5%) (was a shared
/// 0.75–1.6).
///
/// Since 2026-11-28 against the shell rows, in a Si slab of the reference
/// ball's mean chord (2.7 / 6.7 mm here, where the ball radius is 2 / 5 mm) in
/// place of the fixed 0.1 mm: 0.501 (sd 0.003) / 0.561 (0.005), four seeds. The
/// shell and solid Geant4 rows barely differ this deep (0.152 ± 9.5% vs 0.163
/// ± 8% rad/day at 20 mm); what moved is the 1D detector — its photon-carried
/// dose in a 2.7 mm slab is half that in a 0.1 mm slab. The 3D forward MC in
/// the same shell geometry does not show that: tallied in the Si ball it reads
/// 1.20 / 1.46 of Geant4 at 20 / 50 mm, and its flux folded with a thin-Si
/// response 1.12 / 1.47 — ball and thin detector agree to 7% there. Pinned
/// KNOWN LOW as a 1D thick-detector photon-dose question (the electron ramp
/// barely touches these photon-carried doses: the shell recalibration moved
/// 20 mm 0.527 → 0.501 and 50 mm not at all). Bands mean ± max(4σ, 5%).
///
/// 2026-12-01: polyethylene's radiation length is now composition-derived
/// (45.1 g/cm²; the atom-averaged Z gave 66), and 20 mm rose to 0.627 (sd
/// 0.010); 50 mm 0.557 (0.003). Four seeds, bands mean ± max(4σ, 5%).
///
/// 2026-12-02: the electron step's bremsstrahlung share is polyethylene's own
/// radiative / total stopping (Seltzer–Berger by element, as ESTAR), not the
/// "800 rule" at the atom-averaged Z = 2.7, which made 29% too little
/// bremsstrahlung at 10 MeV. 20 mm 0.627 → 0.742 (sd 0.011), 50 mm 0.557 →
/// 0.716 (0.004), seeds 1–4.
///
/// 2026-12-03: the shell rows were regenerated with variance reduction
/// (`scripts/run_shell_ae9_vr.py`, ±0.7–1.1% here); 20 mm moved 0.152 → 0.130
/// rad/day (the old row was ±10%). Seeds 1–4: 0.871 (0.013) / 0.683 (0.004).
/// Bands mean ± max(4σ, 5%).
///
/// 2027-01-01: 0.829 (0.003) / 0.677 (0.003), eight seeds; 20 mm moved with the
/// electron ramp, further from Geant4.
#[test]
fn forward_electron_deep_polyethylene_matches_geant4() {
    if !prerequisites_present() {
        return;
    }
    let spectrum = read_spectrum("ae9_electron.txt");
    let curve = shell_e_curve("pe");
    for (mm_tenths, lo, hi) in [(200u64, 0.785, 0.872), (500, 0.649, 0.717)] {
        let g4 = row(&curve, mm_tenths);
        let mm = mm_tenths as f64 / 10.0;
        let srtc = forward_electron_dose(&PE, &spectrum, mm);
        assert_band(
            &format!(
                "polyethylene electron at {mm:.1} mm (bremsstrahlung-carried) [KNOWN LOW, thick detector]"
            ),
            srtc, g4,
            lo,
            hi,
        );
    }
}

/// Aluminium closes the matrix: it is the control everything else is read
/// against, and the 1D forward had only ever been gated against Shield2Dose
/// (`reference_dose_depth.rs`), not against Geant4 directly.
#[test]
fn forward_matches_geant4_in_aluminium() {
    if !prerequisites_present() {
        return;
    }
    // Protons against the shell-convention reference (the solid-sphere one,
    // with its embedded detector, read 0.947 / 0.916 / 0.974 at 1 / 2 / 5 mm).
    // Measured 2026-11-28, seeds 1–4: 0.959 (0.009) / 0.979 (0.005) / 0.951
    // (0.005) / 0.946 (0.009) / 0.934 (0.015) at 1 / 2 / 5 / 10 / 20 mm.
    // 2026-12-31, seeds 1–3: 0.959 / 0.980 / 0.948 / 0.935 / 0.924 (0.019).
    check_forward_proton(
        &AL,
        "al",
        &[
            (10, 0.91, 1.05),
            (20, 0.93, 1.05),
            (50, 0.9, 1.05),
            (100, 0.895, 1.05),
            (200, 0.87, 1.05),
        ],
    );
    // Electrons: against the solid-sphere reference (`ae9_electron/`, detector
    // ball inside the R sphere) the ramp — calibrated on those rows — read
    // 1.006 / 0.911 / 1.012 / 1.132 at 1 / 2 / 3 / 5 mm. Against the shell rows
    // (`shell_ae9/`, 5e7–4e8 events, ±2–8%) the same ramp read 1.166 / 1.073 /
    // 1.278 / 1.256 (25–40% high where it acts), and on 2026-11-28 it was
    // recalibrated against them (`spherical_4pi.rs`, two strengths, these rows
    // plus 0.5 mm). Four seeds since: 0.997 (0.005) / 0.915 (0.006) / 1.087
    // (0.002) / 1.071 (0.018). Bands mean ± max(4σ, 5%).
    //
    // Since 2026-12-01 the 1D ramp has a material term and is fitted to the
    // Geant4 POINT rows (`point_ae9/`, gated in `point_e_1d_matches_geant4_point_rows`);
    // these shell rows tally a Si ball of radius max(0.1 mm, R/10), whose dose is
    // 1.2–1.9× below the point, so against them the point-calibrated 1D reads
    // high by about that factor. Four seeds: 1.118 (0.006) / 1.107 (0.008) / 1.428
    // (0.003) / 1.440 (0.026) at 1 / 2 / 3 / 5 mm; against the point rows
    // 0.98 / 0.92 / 1.06 at 1 / 2 / 3 mm. Bands mean ± max(4σ, 5%).
    //
    // 2026-12-03: the shell rows were regenerated with variance reduction
    // (`scripts/run_shell_ae9_vr.py`: weighted log-uniform source energies and
    // bremsstrahlung splitting, ±0.6–7% at every row).
    // 5 mm moved −11% (0.953 ± 7% → 0.851 ± 1.1%). Seeds 1–4: 1.153 (0.006) /
    // 1.169 (0.008) / 1.411 (0.003) / 1.624 (0.030). Bands mean ± max(4σ, 5%).
    //
    // 2027-01-01: bremsstrahlung losses in the 1D became separate photons and the
    // ramp was refitted to single-scattering point rows; 0.939 / 0.959 / 1.177 /
    // 1.583 (sd 0.009-0.020).
    // Bands mean ± 5% over eight seeds, up to 1.05 where the mean is below 1.
    let curve = shell_e_curve("al");
    assert!(
        !curve.is_empty(),
        "no Geant4 aluminium electron reference in {SHELL_E_REF}"
    );
    let spectrum = read_spectrum("ae9_electron.txt");
    for (mm_tenths, lo, hi) in [
        (10u64, 0.89, 1.05),
        (20, 0.895, 1.05),
        (30, 1.115, 1.24),
        (50, 1.5, 1.665),
    ] {
        let g4 = row(&curve, mm_tenths);
        let mm = mm_tenths as f64 / 10.0;
        let srtc = forward_electron_dose(&AL, &spectrum, mm);
        assert_band(
            &format!("aluminium e- at {mm:.1} mm [ball row]"),
            srtc,
            g4,
            lo,
            hi,
        );
    }
}

// --- the 3D adjoint leg, for the two materials nothing else covers -----------
//
// Aluminium is `reference_adjoint_dose.rs`; iron and tungsten are
// `reference_fe_w_dose_depth.rs`. Polyethylene and copper are here, so every
// material in the spread is compared against Geant4 on both transport legs.

/// Protons, where the adjoint is sound and the comparison is a real gate.
///
/// Against the shell-convention references since 2026-11-28. Against the old
/// solid-sphere rows (eight base seeds) it read PE 0.921 / 0.895 / 0.944 /
/// 0.879 / 0.830 at 3 / 5 / 10 / 20 / 50 mm and Cu 0.743 / 0.819 / 0.731 /
/// 0.869 / 0.899 at 0.3 / 0.5 / 1 / 2 / 5 mm: the same shape as the 1D forward,
/// because both legs score a point behind exactly R while the reference's
/// detector ball sat inside the R sphere.
#[cfg(feature = "geometry_3d")]
#[test]
fn adjoint_3d_proton_matches_geant4_in_polyethylene_and_copper() {
    if !prerequisites_present() {
        return;
    }
    let spectrum = read_spectrum("ap9_proton.txt");
    // Measured 2026-11-28 over base seeds 1–4 (SRTC_REF_SEED, each the 3-seed
    // average this test computes); mean (sd): PE 0.942 (0.007) / 0.924 (0.011)
    // / 0.905 (0.012) / 0.897 (0.009) / 0.880 (0.014) at 3 / 5 / 10 / 20 / 50
    // mm, Cu 0.958 (0.007) / 0.944 (0.006) / 0.963 (0.008) / 0.918 (0.010) /
    // 0.941 (0.013) at 0.3 / 0.5 / 1 / 2 / 5 mm. Bands mean ± max(5σ, 6%) — the
    // extra σ for the adjoint's heavy tail (see `reference_fe_w_dose_depth.rs`).
    //
    // 2026-12-04: the adjoint scores the shell rows' Si BALL with the
    // thin-detector response ([`adjoint_dose`]) instead of a point behind R,
    // at 100 000 histories. Base seeds 1–4, mean (sd); point in brackets:
    //   PE 1.009 (0.013) [0.945] / 0.998 (0.015) [0.927] / 0.982 (0.018)
    //   [0.907] / 0.970 (0.019) [0.903] / 0.964 (0.027) [0.888] at 3 / 5 / 10 /
    //   20 / 50 mm; Cu 0.998 (0.006) [0.960] / 0.980 (0.010) [0.945] / 1.006
    //   (0.015) [0.966] / 0.956 (0.017) [0.918] / 0.976 (0.024) [0.934] at
    //   0.3 / 0.5 / 1 / 2 / 5 mm. Same bands rule.
    for (shield, file, bands) in [
        (
            &PE,
            "ap9_proton_pe.csv",
            vec![
                (30u64, 0.945, 1.075),
                (50, 0.92, 1.075),
                (100, 0.89, 1.07),
                (200, 0.87, 1.07),
                (500, 0.83, 1.10),
            ],
        ),
        (
            &CU,
            "ap9_proton_cu.csv",
            vec![
                (3u64, 0.94, 1.06),
                (5, 0.92, 1.04),
                (10, 0.93, 1.085),
                (20, 0.87, 1.04),
                (50, 0.855, 1.10),
            ],
        ),
    ] {
        let curve = geant4_curve_in(SHELL_REF, file, "proton");
        assert!(!curve.is_empty(), "no Geant4 proton reference in {file}");
        assert_eq!(
            curve.len(),
            bands.len(),
            "{file}: one band per reference row"
        );
        for (mm_tenths, lo, hi) in bands {
            let g4 = row(&curve, mm_tenths);
            let mm = mm_tenths as f64 / 10.0;
            let srtc = adjoint_dose(
                shield,
                ParticleType::Proton,
                &spectrum,
                mm,
                shell_ball_mm(mm),
            );
            assert_band(
                &format!("{} adjoint proton at {mm:.1} mm", shield.slug),
                srtc,
                g4,
                lo,
                hi,
            );
        }
    }
}

/// Electrons: the deep-electron adjoint deficit, pinned in two more materials.
///
/// Measured shallow 1.13–1.30 (polyethylene) and 0.18–0.49 (copper), collapsing
/// with depth in both. Same mechanism `docs/ELECTRON_ADJOINT_CAMPAIGN_STATUS.md`
/// tracks in aluminium — the reverse walk over-scatters and fewer histories reach
/// the source — so this pins the material spread rather than gating it.
///
/// Since the 2026-11-24 adjoint electron fixes (ELECTRON_ADJOINT_CHMS_LOG.md
/// M8–M12) the deficit has mostly closed: eight base seeds on 2026-11-28 read
/// PE 0.898 (sd 0.006) / 0.970 (0.009) at 3 / 5 mm and Cu 0.660 (0.017) /
/// 0.759 (0.017) at 0.3 / 0.5 mm. Per-depth bands, mean ± max(5σ, 6%), in
/// place of a shared 0.10–1.80 (100σ+ wide, it could not see the fix land).
///
/// Those were against the SOLID rows, whose detector ball sits inside the R
/// sphere — not what this point detector computes. Against the shell rows
/// (and a Si response slab of the ball's mean chord) four base seeds on
/// 2026-11-28 read PE 1.087 (sd 0.004) / 1.170 (0.014) and Cu 1.363 (0.029) /
/// 1.315 (0.056): the "deficit" was the convention, and copper is now HIGH.
/// The 3D forward on the same multigroup data, tallied in the shell geometry's
/// Si ball, reads 0.98 / 0.95 for copper, so the excess is in the adjoint
/// leg (the same signature as iron and tungsten in
/// `reference_fe_w_dose_depth.rs`). Bands mean ± max(5σ, 6%).
///
/// 2026-12-04: that excess was the POINT. The shell rows tally a Si ball, and
/// the adjoint now scores the same ball ([`adjoint_dose`]). Four base seeds,
/// mean (sd): PE 0.942 (0.038) / 0.936 (0.033) at 3 / 5 mm, Cu 1.003 (0.051)
/// / 1.007 (0.063) at 0.3 / 0.5 mm (point: 1.065 / 1.161, 1.374 / 1.315).
/// Bands mean ± max(5σ, 6%); the ball's electron spread at 2 000 histories
/// is 4–6× the point's.
///
/// Every band now contains 1, so this is a gate, not a pinned deficit
/// (renamed 2026-12-06 from `adjoint_3d_electron_deficit_is_pinned_…`).
#[cfg(feature = "geometry_3d")]
#[test]
fn adjoint_3d_electron_matches_geant4_in_polyethylene_and_copper() {
    if !prerequisites_present() {
        return;
    }
    let spectrum = read_spectrum("ae9_electron.txt");
    for (shield, file, bands) in [
        (&PE, "pe", vec![(30u64, 0.75, 1.135), (50, 0.77, 1.10)]),
        (&CU, "cu", vec![(3u64, 0.745, 1.26), (5u64, 0.69, 1.325)]),
    ] {
        let curve = shell_e_curve(file);
        assert!(!curve.is_empty(), "no Geant4 electron reference for {file}");
        for (mm_tenths, lo, hi) in bands {
            let g4 = row(&curve, mm_tenths);
            let mm = mm_tenths as f64 / 10.0;
            let srtc = adjoint_dose(
                shield,
                ParticleType::Electron,
                &spectrum,
                mm,
                shell_e_ball_mm(mm),
            );
            assert_band(
                &format!("{} adjoint electron at {mm:.1} mm", shield.slug),
                srtc,
                g4,
                lo,
                hi,
            );
        }
    }
}

#[cfg(feature = "geometry_3d")]
#[test]
#[ignore = "target: PE/Cu adjoint electron within ±10% of Geant4 (the gate above holds ±25–35%)"]
fn adjoint_3d_electron_target_in_polyethylene_and_copper() {
    if !prerequisites_present() {
        return;
    }
    let spectrum = read_spectrum("ae9_electron.txt");
    for (shield, file, shallow_mm) in [(&PE, "pe", vec![30u64, 50]), (&CU, "cu", vec![3u64, 5])] {
        let curve = shell_e_curve(file);
        for mm_tenths in shallow_mm {
            let g4 = row(&curve, mm_tenths);
            let mm = mm_tenths as f64 / 10.0;
            let srtc = adjoint_dose(
                shield,
                ParticleType::Electron,
                &spectrum,
                mm,
                shell_e_ball_mm(mm),
            );
            assert_band(
                &format!("{} adjoint electron at {mm:.1} mm [TARGET]", shield.slug),
                srtc,
                g4,
                // Was 0.75–1.35, no tighter than the gate above; the target is
                // the gate's statistics shrinking to ±10%.
                0.90,
                1.10,
            );
        }
    }
}

// --- data producer for the public site ---------------------------------------

/// Writes the whole matrix — Geant4, SRTC 1D forward, SRTC 3D adjoint, for every
/// material and both species — as one CSV for `scripts/make_site_plots.py`.
///
/// A test rather than a script so the numbers on the site come from the same
/// vetted code path the gates use, and single-threaded/ignored so it cannot race
/// the gates for the file. Run:
///
/// ```text
/// cargo test --release --features geometry_3d --test dose_depth_materials \
///     -- --ignored emit_site_csv --nocapture
/// ```
#[cfg(feature = "geometry_3d")]
#[test]
#[ignore = "data producer for site plots; run explicitly"]
fn emit_site_csv() {
    if !prerequisites_present() {
        return;
    }
    let out = std::path::PathBuf::from(
        std::env::var("SRTC_MATERIAL_CSV")
            .unwrap_or_else(|_| "tests/comparisons/site_plots/materials_dose_depth.csv".into()),
    );
    std::fs::create_dir_all(out.parent().unwrap()).ok();
    let mut rows = String::from(
        "material,particle,shield_mm,g_cm2,geant4_rad_day,srtc_1d_rad_day,srtc_adjoint3d_rad_day\n",
    );

    let cases: [(&Shield, &str, &str); 5] = [
        (&PE, "pe", "polyethylene"),
        (&AL, "al", "aluminium"),
        (&FE, "fe", "iron"),
        (&CU, "cu", "copper"),
        (&W, "w", "tungsten"),
    ];
    for (shield, tag, label) in cases {
        for (spec_file, g4_particle, pk, pt, particle) in [
            (
                "ap9_proton.txt",
                "proton",
                ParticleKind::Proton,
                ParticleType::Proton,
                "proton",
            ),
            (
                "ae9_electron.txt",
                "e-",
                ParticleKind::Electron,
                ParticleType::Electron,
                "electron",
            ),
        ] {
            // Both species: the shell-convention references (R of shield
            // outside the detector ball), the question both SRTC legs answer.
            let (dir, file) = if particle == "proton" {
                (SHELL_REF, format!("ap9_proton_{tag}.csv"))
            } else {
                (SHELL_E_REF, format!("ae9_electron_{tag}.csv"))
            };
            let curve = geant4_curve_in(dir, &file, g4_particle);
            if curve.is_empty() {
                eprintln!("no Geant4 curve for {label} {particle} ({dir}/{file})");
                continue;
            }
            let spectrum = read_spectrum(spec_file);
            let mut depths: Vec<u64> = curve.keys().copied().collect();
            depths.sort_unstable();
            for mm_tenths in depths {
                let g4 = curve[&mm_tenths];
                let mm = mm_tenths as f64 / 10.0;
                let g_cm2 = mm * shield.density_g_cm3 / 10.0;
                let det_mm = if particle == "proton" {
                    shell_detector_mm(mm)
                } else {
                    shell_e_detector_mm(mm)
                };
                let fwd = forward_dose_det(shield, pk, &spectrum, g_cm2, det_mm / 10.0);
                let ball_mm = if particle == "proton" {
                    shell_ball_mm(mm)
                } else {
                    shell_e_ball_mm(mm)
                };
                let adj = adjoint_dose(shield, pt, &spectrum, mm, ball_mm);
                rows.push_str(&format!(
                    "{label},{particle},{mm},{g_cm2:.4},{g4:.6e},{fwd:.6e},{adj:.6e}\n"
                ));
                eprintln!(
                    "{label:13} {particle:8} {mm:5.1} mm  G4 {g4:.3e}  1D {fwd:.3e}  adj {adj:.3e}"
                );
            }
        }
    }
    std::fs::write(&out, rows).expect("writing the site CSV");
    eprintln!("wrote {}", out.display());
}

/// Geant4 POINT rows (`point_ae9/`): dose at the centre of a sphere behind exactly
/// R, from single-scattering runs with small Si balls
/// (`geant4/sphere_dose/scripts/run_point_ss_reference.py`).
const POINT_E_REF: &str = "geant4/sphere_dose/reference/point_ae9";

/// Gate: 1D `Spherical4Pi` AE9 electron dose in a thin (0.01 mm) Si slab against the
/// Geant4 POINT rows, which the correction ramp is fitted to
/// (`src/physics/geometry/spherical_4pi.rs`), so this holds a fit, not a
/// prediction. The fifteen rows read 0.88-1.14 (2027-01-01, means of eight seeds); with the ramp before,
/// 1.12-1.41 and W 0.5 mm 0.82.
#[test]
fn point_e_1d_matches_geant4_point_rows() {
    if !prerequisites_present() {
        return;
    }
    let spectrum = read_spectrum("ae9_electron.txt");
    for (shield, tag) in [
        (&PE, "pe"),
        (&AL, "al"),
        (&FE, "fe"),
        (&CU, "cu"),
        (&W, "w"),
    ] {
        let curve = geant4_curve_in(POINT_E_REF, &format!("ae9_electron_{tag}.csv"), "e-");
        assert!(!curve.is_empty(), "no Geant4 point rows for {tag}");
        let mut keys: Vec<_> = curve.keys().copied().collect();
        keys.sort_unstable();
        for k in keys {
            let mm = k as f64 / 10.0;
            let srtc = forward_dose_det(
                shield,
                ParticleKind::Electron,
                &spectrum,
                mm * shield.density_g_cm3 / 10.0,
                0.001,
            );
            assert_band(
                &format!("POINT {tag} {mm:.1} mm e-"),
                srtc,
                curve[&k],
                0.85,
                1.22,
            );
        }
    }
}
