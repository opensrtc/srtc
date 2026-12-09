//! Ionising dose in silicon behind 1 µm – 1 mm of aluminium, against Geant4.
//!
//! Reference: `geant4/sphere_dose/reference/thin_al_dose/thin_al_dose.csv`
//! (`geant4/sphere_dose/scripts/run_thin_dose.py`): a silicon ball of radius
//! max(r_min, shell/10) behind an aluminium shell in an isotropic field, with
//! r_min 7.5 µm for protons and 25 µm for electrons. Two kinds of source:
//!
//! * the trapped spectra the deeper references use (AP9 protons from 0.1 MeV,
//!   AE9 electrons from 0.04 MeV), in rad/day;
//! * single-energy lines — electrons of 10, 30 and 100 keV, protons of 0.3, 1
//!   and 3 MeV — in rad per unit fluence. The trapped spectra hold no plasma
//!   population, so the lines are what test the transport at the energies that
//!   decide the dose under micrometres of shielding.
//!
//! SRTC side, the same two legs as `dose_depth_materials.rs`:
//!
//! * 1D forward, `Spherical4Pi`, scoring in a silicon slab of the ball's mean
//!   chord (4/3 of its radius);
//! * 3D adjoint born over the same silicon ball, with the thin-detector
//!   response.
//!
//! Both codes read the same trapped-spectrum files, so nothing is
//! renormalised. A line is compared per unit fluence: the Geant4 dose is
//! divided by its two-row file's integral, and SRTC is given unit fluence at
//! the line energy — a 0.1% bin for the 1D engine, the energy group that
//! contains the line for the multigroup adjoint.
//!
//! The gate covers the trapped spectra. The lines are written to the site CSV
//! by `emit_site_csv` and not gated: a line whose range is close to the shield
//! thickness measures the last few percent of a range, which neither a point
//! detector (1D) nor a 6–16% wide energy group (adjoint) resolves.
#![cfg(feature = "geometry_3d")]

use std::collections::HashMap;
use std::path::Path;
use std::str::FromStr;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::io::{
    GeometryConfig, HistorySamplingMode, PhysicsConfig, ScoringConfig, ShieldLayer,
    SimulationConfig, SourceConfig, SpectrumPoint, TransportConfig, TransportGeometry,
};
use srtc_rs::mc3d::{spherical_run::spherical_adjoint_dose_ball_cm, ParticleType};
use srtc_rs::physics::PhysicsTables;
use srtc_rs::physics::{MaterialKind, ParticleKind};
use srtc_rs::transport::{RunRequest, TransportEngine};
use srtc_rs::validation::mono_forward_1d_3d_compare::monoenergetic_fluence;
use srtc_rs::validation::mono_forward_1d_3d_compare::monoenergetic_fluence_in_group;

const DATA_DIR: &str = "data/processed/jendl-5";
const SPECTRA_DIR: &str = "geant4/sphere_dose/spectra";
const REFERENCE: &str = "geant4/sphere_dose/reference/thin_al_dose/thin_al_dose.csv";
const AL_DENSITY_G_CM3: f64 = 2.699;

fn env_u64(name: &str, default: u64) -> u64 {
    std::env::var(name)
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(default)
}

/// One reference row.
#[derive(Debug, Clone)]
struct Row {
    source: String,
    particle: String,
    shell_um: f64,
    det_radius_um: f64,
    dose: f64,
    se: f64,
    unit: String,
}

fn reference() -> Vec<Row> {
    std::fs::read_to_string(REFERENCE)
        .unwrap_or_else(|e| panic!("{REFERENCE}: {e}"))
        .lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with("source") && !l.trim().is_empty())
        .map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            let n = |i: usize| f[i].parse::<f64>().expect("number");
            Row {
                source: f[0].into(),
                particle: f[1].into(),
                shell_um: n(2),
                det_radius_um: n(3),
                dose: n(5),
                se: n(6),
                unit: f[7].into(),
            }
        })
        .collect()
}

/// The source file each reference `source` was run with.
fn spectrum_file(source: &str) -> &'static str {
    match source {
        "ap9" => "ap9_proton.txt",
        "ae9" => "ae9_electron.txt",
        "e_10kev" => "mono_e0p01.txt",
        "e_30kev" => "mono_e0p03.txt",
        "e_100kev" => "mono_e0p1.txt",
        "p_300kev" => "mono_p0p3.txt",
        "p_1mev" => "mono_p1.txt",
        "p_3mev" => "mono_p3.txt",
        other => panic!("unknown source {other}"),
    }
}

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

/// The source SRTC is given for a reference row. A spectrum is the file as
/// tabulated. A line is unit fluence at the file's energy, as a bin 0.1% wide
/// that is zero outside ([`monoenergetic_fluence`]): the two-row file itself
/// is narrower than the energy mesh resolves.
fn srtc_source(row: &Row) -> Vec<SpectrumPoint> {
    let file = read_spectrum(spectrum_file(&row.source));
    if row.unit == "rad_cm2" {
        monoenergetic_fluence(file[0].energy_mev)
    } else {
        file
    }
}

fn prerequisites_present() -> bool {
    if !Path::new(DATA_DIR).join("em_stopping.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("physics libraries ({DATA_DIR}) unavailable"));
        return false;
    }
    if !Path::new(REFERENCE).is_file() {
        srtc_rs::testsupport::note_skip(&format!("reference ({REFERENCE}) unavailable"));
        return false;
    }
    true
}

/// 1D forward dose behind `shell_um` of aluminium in a silicon slab of
/// `detector_um`, `Spherical4Pi`, for the source as tabulated.
fn forward_dose(
    particle: ParticleKind,
    spectrum: &[SpectrumPoint],
    shell_um: f64,
    detector_um: f64,
    histories: u64,
    seed: u64,
) -> f64 {
    let material = MaterialKind::from_str("aluminum").expect("aluminum");
    let mut densities: HashMap<String, f64> = HashMap::new();
    densities.insert("aluminum".to_string(), AL_DENSITY_G_CM3);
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
            detector_thickness_cm: detector_um * 1e-4,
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
            shell_um * 1e-4 * AL_DENSITY_G_CM3,
            histories,
            HistorySamplingMode::FixedPerBin,
            seed,
        ))
        .unwrap_or_else(|e| panic!("{particle:?} at {shell_um} um: {e}"))
        .dose_rad_day
}

/// 3D adjoint dose averaged over a silicon ball of `ball_um` behind `shell_um`
/// of aluminium, mean of `seeds` runs.
#[allow(clippy::too_many_arguments)]
fn adjoint_dose(
    particle: ParticleType,
    spectrum: &[SpectrumPoint],
    shell_um: f64,
    ball_um: f64,
    mg: &MultigroupData,
    tables: &PhysicsTables,
    histories: usize,
    seeds: u64,
) -> f64 {
    let mut sum = 0.0;
    for k in 0..seeds {
        sum += spherical_adjoint_dose_ball_cm(
            MaterialKind::Al,
            shell_um * 1e-4,
            ball_um * 1e-4,
            spectrum,
            particle,
            mg,
            tables,
            Path::new(DATA_DIR),
            0.0,
            histories,
            1_000 + k,
        )
        .unwrap_or_else(|e| panic!("adjoint at {shell_um} um: {e}"))
        .dose_rad_day;
    }
    sum / seeds as f64
}

/// Depths the gate runs [µm]; the site producer below runs every row.
const GATED_UM: [f64; 4] = [1.0, 10.0, 100.0, 1000.0];

/// Band on SRTC ÷ Geant4 for a trapped-spectrum row, from four seeds at the
/// gate's history counts (2026-12-08). Range over the seeds, 1 / 10 / 100 /
/// 1000 µm:
///
/// | | 1D | 3D adjoint |
/// |---|---|---|
/// | AP9 protons | 0.98, 0.99, 0.94–0.98, 0.93–0.95 | 0.98–1.01, 0.99–1.01, 0.96–1.00, 0.96–0.99 |
/// | AE9 electrons | 1.04–1.05, 1.28–1.30, 1.12–1.17, 1.24–1.25 | 1.04–1.12, 1.12–1.28, 0.90–1.02, 0.85–0.92 |
///
/// Protons are gated as agreement. The electron bands PIN a known over-read:
/// under tens of micrometres of aluminium the dose in a µm-scale silicon
/// volume comes from electrons below about 100 keV, where both legs read
/// high (the same gap `reference_thin_cell_ddd.rs` leaves ungated). A band
/// that moves here is a change in that physics, in either direction.
fn band(particle: &str, leg: &str, shell_um: f64) -> (f64, f64) {
    let depth = GATED_UM
        .iter()
        .position(|&d| d == shell_um)
        .expect("a gated depth");
    match (particle, leg) {
        ("proton", "1d") => (0.88, 1.04),
        ("proton", _) => (0.92, 1.06),
        ("electron", "1d") => [(0.99, 1.10), (1.20, 1.38), (1.05, 1.25), (1.15, 1.33)][depth],
        ("electron", _) => [(0.97, 1.19), (1.03, 1.37), (0.82, 1.10), (0.78, 1.00)][depth],
        other => panic!("no band for {other:?}"),
    }
}

/// AP9 protons and AE9 electrons behind 1, 10, 100 and 1000 µm of aluminium:
/// both SRTC legs inside their band of the Geant4 row.
#[test]
fn trapped_spectra_match_geant4_behind_thin_aluminium() {
    if !prerequisites_present() {
        return;
    }
    let mg = MultigroupData::load(Path::new(DATA_DIR)).expect("multigroup library");
    let tables = PhysicsTables::load(Path::new(DATA_DIR)).expect("physics tables");
    let seed = env_u64("SRTC_REF_SEED", 1);
    let mut failures = Vec::new();
    let mut checked = 0;
    for row in reference() {
        if row.unit != "rad_per_day" || !GATED_UM.contains(&row.shell_um) {
            continue;
        }
        let spectrum = srtc_source(&row);
        let (pk, pt, adj_hist) = if row.particle == "proton" {
            (ParticleKind::Proton, ParticleType::Proton, 30_000)
        } else {
            (ParticleKind::Electron, ParticleType::Electron, 2_000)
        };
        let chord_um = 4.0 / 3.0 * row.det_radius_um;
        let fwd = forward_dose(
            pk,
            &spectrum,
            row.shell_um,
            chord_um,
            env_u64("SRTC_REF_HIST", 1_500),
            seed,
        );
        let adj = spherical_adjoint_dose_ball_cm(
            MaterialKind::Al,
            row.shell_um * 1e-4,
            row.det_radius_um * 1e-4,
            &spectrum,
            pt,
            &mg,
            &tables,
            Path::new(DATA_DIR),
            0.0,
            env_u64("SRTC_REF_ADJ_HIST", adj_hist) as usize,
            seed * 1_000,
        )
        .expect("adjoint run")
        .dose_rad_day;
        for (leg, name, value) in [("1d", "1D", fwd), ("adjoint", "3D adjoint", adj)] {
            let (lo, hi) = band(&row.particle, leg, row.shell_um);
            let label = format!(
                "{} behind {} um Al, Si dose: {name} / Geant4",
                row.source, row.shell_um
            );
            srtc_rs::testsupport::record_comparison(&label, value, row.dose, lo, hi);
            let r = value / row.dose;
            println!("{label}: {r:.3}");
            if !(lo..=hi).contains(&r) {
                failures.push(format!("{label}: {r:.3} outside [{lo}, {hi}]"));
            }
            checked += 1;
        }
    }
    assert_eq!(checked, 16, "expected 2 sources x 4 depths x 2 legs");
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// Writes `tests/comparisons/site_plots/thin_al_dose.csv`: every reference row
/// with both SRTC legs beside it, in the reference's unit.
#[test]
#[ignore = "data producer for site plots; run explicitly"]
fn emit_site_csv() {
    if !prerequisites_present() {
        return;
    }
    let out = std::path::PathBuf::from(
        std::env::var("SRTC_THIN_CSV")
            .unwrap_or_else(|_| "tests/comparisons/site_plots/thin_al_dose.csv".into()),
    );
    std::fs::create_dir_all(out.parent().unwrap()).ok();
    let only = std::env::var("SRTC_THIN_SOURCES").ok();
    let mg = MultigroupData::load(Path::new(DATA_DIR)).expect("multigroup library");
    let tables = PhysicsTables::load(Path::new(DATA_DIR)).expect("physics tables");
    let fwd_hist = env_u64("SRTC_REF_HIST", 4_000);
    let mut rows = String::from(
        "source,particle,shell_um,det_radius_um,unit,geant4,geant4_se,srtc_1d,srtc_adjoint3d\n",
    );
    for row in reference() {
        if let Some(list) = &only {
            if !list.split(',').any(|s| s == row.source) {
                continue;
            }
        }
        let spectrum = srtc_source(&row);
        let (pk, pt, adj_hist) = if row.particle == "proton" {
            (ParticleKind::Proton, ParticleType::Proton, 100_000)
        } else {
            (ParticleKind::Electron, ParticleType::Electron, 4_000)
        };
        let adj_hist = env_u64("SRTC_REF_ADJ_HIST", adj_hist) as usize;
        let chord_um = 4.0 / 3.0 * row.det_radius_um;
        let fwd = forward_dose(pk, &spectrum, row.shell_um, chord_um, fwd_hist, 1);
        // The multigroup adjoint holds one fluence per energy group, so a line
        // is unit fluence spread over the group that contains it (electron
        // groups are 6% wide, proton groups 16%).
        let adj_source = if row.unit == "rad_cm2" {
            let e0 = read_spectrum(spectrum_file(&row.source))[0].energy_mev;
            let al = mg
                .material(MaterialKind::Al.id())
                .expect("aluminium in the library");
            monoenergetic_fluence_in_group(al, e0, pk).expect("line inside the group mesh")
        } else {
            spectrum.clone()
        };
        let adj = adjoint_dose(
            pt,
            &adj_source,
            row.shell_um,
            row.det_radius_um,
            &mg,
            &tables,
            adj_hist,
            3,
        );
        rows.push_str(&format!(
            "{},{},{},{},{},{:.5e},{:.3e},{:.5e},{:.5e}\n",
            row.source,
            row.particle,
            row.shell_um,
            row.det_radius_um,
            row.unit,
            row.dose,
            row.se,
            fwd,
            adj
        ));
        let r = |v: f64| {
            if row.dose > 0.0 {
                v / row.dose
            } else {
                f64::NAN
            }
        };
        eprintln!(
            "{:9} {:6} um  G4 {:.3e} ± {:.1}%  1D {:.3}  adjoint {:.3}",
            row.source,
            row.shell_um,
            row.dose,
            100.0 * row.se / row.dose.max(1e-300),
            r(fwd),
            r(adj)
        );
    }
    std::fs::write(&out, rows).expect("writing the site CSV");
    eprintln!("wrote {}", out.display());
}
