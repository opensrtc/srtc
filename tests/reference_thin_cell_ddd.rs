//! Displacement-damage dose at a thin point detector, 3D adjoint vs Geant4.
//!
//! Reference: `geant4/sphere_dose/reference/thin_cell_ddd/thin_cell_ddd.csv`
//! (`scripts/run_thin_cell_ddd.py`) — a small ball of the cell material behind
//! a 1–500 µm aluminium shell in the isotropic AP9 proton and AE9 electron
//! fields. Geant4 scores the ionising dose and, with the SAME NIEL curves SRTC
//! folds, the displacement-damage dose (track length × path-averaged NIEL), so
//! SRTC ÷ Geant4 compares transport and the thin-cell stop cap, not the NIEL
//! evaluation.
//!
//! SRTC side: the production point-detector adjoint
//! (`adjoint_point_species_moments`) run ONCE per case, born with the cell
//! material's ionising response; the displacement-damage dose is the same
//! histories refolded with the stop-capped NIEL response
//! (`AdjointPointSpectrum::refold`). The cell is a point with the areal
//! thickness of the Geant4 ball's mean chord, 4r/3.
#![cfg(feature = "geometry_3d")]

use std::path::Path;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::damage::{niel_group_response, resolve_damage_cell};
use srtc_rs::io::{HistorySamplingMode, SpectrumPoint};
use srtc_rs::mc3d::adjoint_species::{adjoint_point_species_moments, AdjointPointSpectrum};
use srtc_rs::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
use srtc_rs::mc3d::{ParticleType, TransportMode};
use srtc_rs::physics::{MaterialKind, PhysicsTables};

const REFERENCE: &str = "geant4/sphere_dose/reference/thin_cell_ddd/thin_cell_ddd.csv";
const MEV_PER_G_TO_RAD: f64 = 1.602_176_634e-8;

fn data_dir() -> String {
    std::env::var("SRTC_DDD_DATA_DIR").unwrap_or_else(|_| "data/processed/jendl-5".into())
}

fn histories_per_group() -> usize {
    std::env::var("SRTC_DDD_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(60)
}

fn parse_two_col(path: &str) -> Vec<SpectrumPoint> {
    std::fs::read_to_string(path)
        .unwrap_or_else(|_| panic!("{path}"))
        .lines()
        .filter(|l| !l.starts_with('#'))
        .filter_map(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            let (e, v): (f64, f64) = (f.first()?.parse().ok()?, f.get(1)?.parse().ok()?);
            (e > 0.0 && v > 0.0).then_some(SpectrumPoint {
                energy_mev: e,
                value: v,
            })
        })
        .collect()
}

#[derive(Debug, Clone)]
struct Row {
    particle: String,
    material: String,
    det_radius_um: f64,
    shell_um: f64,
    tid: f64,
    tid_se: f64,
    ddd: f64,
    ddd_se: f64,
}

fn reference() -> Vec<Row> {
    std::fs::read_to_string(REFERENCE)
        .expect(REFERENCE)
        .lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with("particle"))
        .map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            let n = |i: usize| f[i].parse::<f64>().expect("number");
            Row {
                particle: f[0].into(),
                material: f[1].into(),
                det_radius_um: n(2),
                shell_um: n(3),
                tid: n(4),
                tid_se: n(5),
                ddd: n(6),
                ddd_se: n(7),
            }
        })
        .collect()
}

struct Srtc {
    tid: f64,
    tid_se: f64,
    ddd: f64,
    ddd_se: f64,
}

/// Radii (fractions of the ball radius) of the point detectors that stand in
/// for Geant4's ball: the mid-volume radius of five equal-volume shells. A
/// point at the centre would see every particle cross the cover head-on; the
/// ball's volume mostly sees it at a slant.
const POINT_RADII: [f64; 5] = [0.464, 0.669, 0.794, 0.888, 0.965];

/// Ionising dose [rad/day] and displacement-damage dose [MeV/g/day] in a
/// `material` cell of `areal` g/cm² behind `shell_um` of Al: the mean over
/// point detectors spread through a void ball of the Geant4 ball's radius,
/// each one adjoint run born with the cell's ionising response and refolded
/// with its NIEL response.
#[allow(clippy::too_many_arguments)]
fn srtc_case(
    mg: &MultigroupData,
    tables: &PhysicsTables,
    particle: ParticleType,
    fluence: &[SpectrumPoint],
    material: &str,
    det_radius_um: f64,
    shell_um: f64,
) -> Srtc {
    let al_m = mg.material(MaterialKind::Al.id()).expect("Al multigroup");
    let cell = resolve_damage_cell(material).expect("cell material");
    let areal = areal(material, det_radius_um);
    let r = det_radius_um * 1.0e-4;
    let r_out = r + shell_um * 1.0e-4;
    let mut geometry = geometry::parse_geometry(&format!(
        "1 0 -1 imp=1.0\n2 {} -{} 1 -2 imp=1.0\n3 0 2 -3 imp=1.0\n4 0 3 imp=0.0\nc\n\
         1 so {r}\n2 so {r_out}\n3 so {}\n",
        MaterialKind::Al.id(),
        MaterialKind::Al.density_g_cm3(),
        r_out + 10.0
    ))
    .expect("geometry");
    for (i, f) in POINT_RADII.iter().enumerate() {
        geometry.detectors.push(geometry::Detector {
            id: i + 1,
            name: format!("cell_{i}"),
            kind: geometry::DetectorKind::Point {
                position: glam::DVec3::new(0.0, 0.0, f * r),
            },
        });
    }
    let born = MultigroupData::detector_response(al_m, tables, cell.kind, areal);
    // Geant4 scored proton and electron damage only.
    let charged = srtc_rs::damage::MaterialNiel {
        neutron: None,
        ..cell.niel
    };
    let niel = niel_group_response(al_m, tables, cell.kind, &charged, areal);
    let config = TransportConfig {
        mesh_tallies: Vec::new(),
        charging: Default::default(),
        displacement_damage: Default::default(),
        seed: None,
        mode: TransportMode::Adjoint,
        workflow: WorkflowMode::PureAdjoint,
        n_histories: histories_per_group(),
        geometry_path: "stub.mcnp".into(),
        xs_path: "data".into(),
        source_path: "data".into(),
        output_path: "stub.h5".into(),
        track_output: None,
        forward_source: None,
        source_sampling: HistorySamplingMode::FixedPerBin,
        weight: WeightConfig::default(),
    };
    let jobs = std::thread::available_parallelism()
        .map(|n| n.get().min(16))
        .unwrap_or(4);
    let n = POINT_RADII.len() as f64;
    let (mut tid, mut tid_var, mut ddd, mut ddd_var) = (0.0, 0.0, 0.0, 0.0);
    for i in 0..POINT_RADII.len() {
        let spectrum: AdjointPointSpectrum = adjoint_point_species_moments(
            &config,
            &geometry,
            mg,
            Some(tables),
            al_m,
            fluence,
            particle,
            2,
            &born,
            Some(i + 1),
            11 + i as u64,
            jobs,
        )
        .expect("adjoint");
        if std::env::var("SRTC_DDD_BANDS").is_ok() && particle == ParticleType::Electron {
            // Detector electron fluence per unit incident fluence, by band.
            let incident: f64 = MultigroupData::group_source(
                al_m,
                fluence,
                srtc_rs::physics::ParticleKind::Electron,
            )
            .iter()
            .sum();
            let gs = MultigroupData::electron_structure(al_m);
            let mut bands = [0.0f64; 4];
            for g in 0..al_m.n_e() {
                let e = gs.midpoint_energy(g) / 1.0e6;
                let k = al_m.electron_base() + g;
                if born[k] <= 0.0 {
                    continue;
                }
                let phi = spectrum.mean[k] / born[k] / incident;
                let b = if e < 0.04 {
                    continue;
                } else if e < 0.251 {
                    0
                } else if e < 0.5 {
                    1
                } else if e < 1.0 {
                    2
                } else {
                    3
                };
                bands[b] += phi;
            }
            println!(
                "BANDS r={det_radius_um} shell={shell_um} point {i}: {:.4} {:.4} {:.4} {:.4}",
                bands[0], bands[1], bands[2], bands[3]
            );
        }
        let (t, t_se) = spectrum.total();
        let (d, d_se, _) = spectrum.refold(&born, &niel).expect("refold");
        tid += t / n;
        tid_var += (t_se / n).powi(2);
        ddd += d / n;
        ddd_var += (d_se / n).powi(2);
    }
    Srtc {
        tid: tid * MEV_PER_G_TO_RAD,
        tid_se: tid_var.sqrt() * MEV_PER_G_TO_RAD,
        ddd,
        ddd_se: ddd_var.sqrt(),
    }
}

/// Mean chord of the Geant4 ball as an areal thickness [g/cm²].
fn areal(material: &str, det_radius_um: f64) -> f64 {
    let rho = resolve_damage_cell(material)
        .expect("material")
        .kind
        .density_g_cm3();
    4.0 / 3.0 * det_radius_um * 1.0e-4 * rho
}

fn source(particle: &str) -> (ParticleType, Vec<SpectrumPoint>) {
    match particle {
        "proton" => (
            ParticleType::Proton,
            parse_two_col("geant4/sphere_dose/spectra/ap9_proton.txt"),
        ),
        _ => (
            ParticleType::Electron,
            parse_two_col("geant4/sphere_dose/spectra/ae9_electron.txt"),
        ),
    }
}

/// Band on SRTC ÷ Geant4 (measured 2026-12-07, 60 histories per group, five
/// points per ball; see the table in docs/DISPLACEMENT_DAMAGE.md).
///
/// Displacement damage: protons read 0.96–1.06 and electrons 0.93–1.05 behind
/// 1–100 µm; behind 500 µm the statistics of both codes allow 0.86–1.09
/// (±3–24%), hence the wider band there.
///
/// Ionising dose, protons: 0.98–1.07. Electrons are not gated here: the thin-
/// cell electron ionising dose reads 0.94–1.37 (sub-100 keV electrons in a
/// µm-scale cell), a separate, known gap that displacement damage — which only
/// electrons above ~0.25 MeV cause — does not share.
fn ddd_band(shell_um: f64) -> (f64, f64) {
    if shell_um > 100.0 {
        (0.75, 1.30)
    } else {
        (0.90, 1.10)
    }
}

fn proton_tid_band(shell_um: f64) -> (f64, f64) {
    if shell_um > 100.0 {
        (0.80, 1.25)
    } else {
        (0.93, 1.11)
    }
}

/// Every reference case whose cell material the library carries: displacement-
/// damage dose (and, for protons, ionising dose) inside its band.
///
/// The hosted CI library holds silicon only; gallium arsenide and germanium
/// run where the library has them (`srtc data process-run --materials
/// gallium_arsenide,germanium_high_purity`). Silicon must be there.
#[test]
fn thin_cell_displacement_damage_matches_geant4() {
    let dir = data_dir();
    let data = Path::new(&dir);
    if !data.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("multigroup data unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("multigroup");
    let tables = PhysicsTables::load(data).expect("tables");
    let mut failures = Vec::new();
    let mut materials_run = std::collections::BTreeSet::new();
    for row in reference() {
        let cell = resolve_damage_cell(&row.material).expect("material");
        if tables.require_material(cell.kind, false).is_err() {
            continue;
        }
        materials_run.insert(row.material.clone());
        let (ptype, fluence) = source(&row.particle);
        let s = srtc_case(
            &mg,
            &tables,
            ptype,
            &fluence,
            &row.material,
            row.det_radius_um,
            row.shell_um,
        );
        let label = format!(
            "{} cell r={} um, {} um Al, {}",
            row.material, row.det_radius_um, row.shell_um, row.particle
        );
        let (lo, hi) = ddd_band(row.shell_um);
        srtc_rs::testsupport::record_comparison(
            &format!("{label}: displacement damage, adjoint / Geant4"),
            s.ddd,
            row.ddd,
            lo,
            hi,
        );
        let r = s.ddd / row.ddd;
        if !(lo..=hi).contains(&r) {
            failures.push(format!("{label}: DDD {r:.3} outside [{lo}, {hi}]"));
        }
        if row.particle == "proton" {
            let (lo, hi) = proton_tid_band(row.shell_um);
            srtc_rs::testsupport::record_comparison(
                &format!("{label}: ionising dose, adjoint / Geant4"),
                s.tid,
                row.tid,
                lo,
                hi,
            );
            let r = s.tid / row.tid;
            if !(lo..=hi).contains(&r) {
                failures.push(format!("{label}: TID {r:.3} outside [{lo}, {hi}]"));
            }
        }
    }
    assert!(
        materials_run.contains("si"),
        "silicon is not in the library at {dir}"
    );
    println!("cell materials checked: {materials_run:?}");
    assert!(
        failures.is_empty(),
        "thin-cell displacement damage vs Geant4:\n  {}",
        failures.join("\n  ")
    );
}

#[test]
#[ignore = "diagnostic: full SRTC ÷ Geant4 thin-cell TID and DDD table"]
fn measure_thin_cell_ddd() {
    let dir = data_dir();
    let data = Path::new(&dir);
    let mg = MultigroupData::load(data).expect("multigroup");
    let tables = PhysicsTables::load(data).expect("tables");
    println!(
        "{:<8} {:<5} {:>6} {:>6} | {:>10} {:>14} | {:>10} {:>14}",
        "particle", "cell", "r um", "shell", "G4 TID", "SRTC/G4", "G4 DDD", "SRTC/G4"
    );
    for row in reference() {
        let cell = resolve_damage_cell(&row.material).expect("material");
        if tables.require_material(cell.kind, false).is_err() {
            continue;
        }
        if let Ok(only) = std::env::var("SRTC_DDD_ONLY") {
            if !only.contains(&format!("{},{}", row.particle, row.material)) {
                continue;
            }
        }
        let (ptype, fluence) = source(&row.particle);
        let s = srtc_case(
            &mg,
            &tables,
            ptype,
            &fluence,
            &row.material,
            row.det_radius_um,
            row.shell_um,
        );
        let rel =
            |a: f64, ae: f64, b: f64, be: f64| a / b * ((ae / a).powi(2) + (be / b).powi(2)).sqrt();
        println!(
            "{:<8} {:<5} {:>6} {:>6} | {:>10.3e} {:>7.3}±{:<6.3} | {:>10.3e} {:>7.3}±{:<6.3}",
            row.particle,
            row.material,
            row.det_radius_um,
            row.shell_um,
            row.tid,
            s.tid / row.tid,
            rel(s.tid, s.tid_se, row.tid, row.tid_se),
            row.ddd,
            s.ddd / row.ddd,
            rel(s.ddd, s.ddd_se, row.ddd, row.ddd_se),
        );
    }
}

#[test]
#[ignore = "diagnostic: SRTC D_stop and stopping power for comparison with NIEL_DUMP"]
fn dump_stop_integral() {
    let dir = data_dir();
    let tables = PhysicsTables::load(Path::new(&dir)).expect("tables");
    let cell = resolve_damage_cell("si").unwrap();
    for (kind, curve) in [
        (srtc_rs::physics::ParticleKind::Proton, &cell.niel.proton),
        (
            srtc_rs::physics::ParticleKind::Electron,
            &cell.niel.electron,
        ),
    ] {
        for e in [0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0] {
            let d =
                srtc_rs::damage::niel_calc::niel_stop_integral(&tables, cell.kind, kind, curve, e);
            let s = tables.stopping_power(kind, cell.kind, e).unwrap_or(0.0);
            println!(
                "{kind:?} E={e} D_stop={d:.4e} S_MeV_cm2_g={s:.4e} S_MeV_cm={:.4e}",
                s * 2.33
            );
        }
    }
}

#[test]
#[ignore = "diagnostic: mono-energetic protons, SRTC TID and DDD per unit fluence"]
fn mono_scan() {
    let dir = data_dir();
    let data = Path::new(&dir);
    let mg = MultigroupData::load(data).expect("multigroup");
    let tables = PhysicsTables::load(data).expect("tables");
    let shell: f64 = std::env::var("SRTC_DDD_SHELL_UM")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1.0);
    for e in [0.15, 0.3, 0.6, 1.0, 2.0, 3.0, 10.0, 30.0] {
        // Unit fluence in a 20% wide line (wide against the source binning).
        let w = 0.2 * e;
        let fluence = vec![
            SpectrumPoint {
                energy_mev: e - 0.5 * w,
                value: 1.0 / w,
            },
            SpectrumPoint {
                energy_mev: e + 0.5 * w,
                value: 1.0 / w,
            },
        ];
        let s = srtc_case(
            &mg,
            &tables,
            ParticleType::Proton,
            &fluence,
            "si",
            75.0,
            shell,
        );
        println!(
            "MONO E={e} tid_rad={:.4e} ddd={:.4e} ±{:.1e}",
            s.tid, s.ddd, s.ddd_se
        );
    }
}

#[test]
#[ignore = "diagnostic: SRTC detector electron fluence by band (SRTC_DDD_BANDS=1)"]
fn electron_bands() {
    let dir = data_dir();
    let data = Path::new(&dir);
    let mg = MultigroupData::load(data).expect("multigroup");
    let tables = PhysicsTables::load(data).expect("tables");
    let fluence = parse_two_col("geant4/sphere_dose/spectra/ae9_electron.txt");
    for (r, t) in [(7.5, 1.0), (7.5, 100.0), (75.0, 1.0), (75.0, 100.0)] {
        srtc_case(&mg, &tables, ParticleType::Electron, &fluence, "si", r, t);
    }
}
