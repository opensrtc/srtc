//! Thin-solar-cell 3-way comparison: SRTC 3D adjoint vs SRTC 1D forward
//! ("raytrace method": the dose-depth fold the viewer's raytrace uses) vs the
//! Geant4 forward sphere reference — TID **and displacement damage (DDD)** at
//! micrometre Al-equivalent shields (1–100 µm), AP9 protons + AE9 electrons.
//!
//! The Geant4 side runs separately (`scratchpad/thincell/run_thin.py`: sphere
//! mode, Si ball r = 75 µm — mean chord 100 µm ≈ the SRTC adjoint's
//! 0.0233 g/cm² areal — thin Al shell, isotropic boundary source, spectra
//! emitted per depth). G4 forward ≡ G4 adjoint to ~1 %
//! (docs/GEANT4_PHYSICS_AND_SELFCONSISTENCY.md), so it stands in for the
//! Geant4 adjoint at shell sizes where the RMC01 harness geometry cannot
//! shrink. G4 DDD comes from folding its emitted spectra with the SAME NIEL
//! curves (assembly script).
//!
//! Adjoint DDD uses the NEW NIEL detector response
//! (`mc3d::spherical_run::niel_detector_response`) — displacement damage
//! directly from the adjoint run, the Reverse-MC + NIEL-table method.
//!
//! Diagnostic: prints the SRTC side of the table and asserts nothing. The
//! Geant4 numbers are not loaded here; they are assembled separately.
//!   cargo test --release --features geometry_3d --test thin_cell_compare -- --ignored --nocapture
#![cfg(feature = "geometry_3d")]

use std::path::Path;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::damage::niel_calc::coulomb_niel_curve;
use srtc_rs::damage::{displacement_damage_dose_capped, MaterialNiel, NielCurve};
use srtc_rs::io::{
    GeometryConfig, HistorySamplingMode, PhysicsConfig, ScoringConfig, SimulationConfig,
    SourceConfig, SpectrumPoint, TransportConfig, TransportGeometry,
};
use srtc_rs::mc3d::spherical_run::{
    mask_response_for_primary, niel_detector_response, run_adjoint_with_response,
    spherical_adjoint_dose_mm,
};
use srtc_rs::mc3d::ParticleType;
use srtc_rs::physics::{MaterialKind, ParticleKind, PhysicsTables};
use srtc_rs::transport::{RunRequest, TransportEngine};

const DATA: &str = "data/processed/jendl-5";
const AL_RHO: f64 = 2.7;

fn parse_two_col(path: &str) -> Vec<SpectrumPoint> {
    std::fs::read_to_string(path)
        .unwrap_or_default()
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

/// Si NIEL curves matching `srtc data build-niel`: Coulomb from the runtime
/// calculator plus the JENDL MF6 nuclear term for the proton channel (when the
/// raw ENDF store is present).
fn si_niel() -> MaterialNiel {
    let mut niel = MaterialNiel {
        material_label: "Silicon".into(),
        proton: coulomb_niel_curve(MaterialKind::Si, ParticleKind::Proton).expect("p niel"),
        electron: coulomb_niel_curve(MaterialKind::Si, ParticleKind::Electron).expect("e niel"),
        neutron: None,
    };
    let repo = Path::new(env!("CARGO_MANIFEST_DIR"));
    if repo.join("data/reference/endf").is_dir() {
        let catalog = srtc_data::endf_catalog::EndfCatalog::from_repo(repo);
        let grid: Vec<f64> = niel.proton.points().iter().map(|(e, _)| *e).collect();
        if let Ok(nuc) = srtc_data::niel_nuclear::proton_nuclear_niel_for_z(&catalog, 14, &grid) {
            if !nuc.is_empty() {
                let pts: Vec<(f64, f64)> = niel
                    .proton
                    .points()
                    .iter()
                    .zip(nuc.iter())
                    .map(|(&(e, c), &(_, n))| (e, c + n))
                    .collect();
                niel.proton =
                    NielCurve::from_points(pts, "computed:si:proton(coulomb+nuclear)").unwrap();
            }
        }
    }
    niel
}

/// SRTC 1D CE forward (Spherical4Pi) — the physics behind the viewer's
/// raytrace dose-depth fold. Returns (TID rad/day, DDD MeV/g/day).
fn forward_1d(
    particle: ParticleKind,
    fluence: &[SpectrumPoint],
    depth_g_cm2: f64,
    niel: &MaterialNiel,
    histories: u64,
) -> (f64, f64) {
    let config = SimulationConfig {
        source: SourceConfig {
            particle,
            spectrum_csv: "inline".to_string(),
            spectrum_unit: "per_day_cm2_mev".to_string(),
            spectrum_form: "differential".to_string(),
            spectrum_interpolation: "log_linear".to_string(),
            inline_spectrum: fluence.to_vec(),
            spectra: Vec::new(),
        },
        geometry: GeometryConfig {
            shield_material: MaterialKind::Al,
            detector_material: MaterialKind::Si,
            detector_thickness_cm: 0.01,
            layers: Vec::new(),
            material_densities: std::collections::HashMap::new(),
            detector_material_name: "SI".to_string(),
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
        transport: TransportConfig {
            min_energy_mev: 0.01,
            geometry: TransportGeometry::Spherical4Pi,
            ..TransportConfig::default()
        },
        energy_groups: Default::default(),
        raytrace: None,
        raytrace_curves: Default::default(),
        raytrace_spectra: Default::default(),
        mcnp_geometry: None,
    };
    let engine = TransportEngine::new(config).expect("1D engine");
    let result = engine
        .run(RunRequest::new(
            depth_g_cm2,
            histories,
            HistorySamplingMode::FixedPerBin,
            100,
        ))
        .expect("1D run");
    if let Ok(dir) = std::env::var("SRTC_TC_DUMP") {
        let mut txt = String::from("particle,lo,hi,weighted_counts\n");
        for r in &result.spectrum_rows {
            if let Some(p) = r.particle {
                txt.push_str(&format!(
                    "{p},{},{},{}\n",
                    r.bin_low_mev, r.bin_high_mev, r.weighted_counts
                ));
            }
        }
        let _ = std::fs::write(format!("{dir}/srtc1d_{particle}_{depth_g_cm2:.5}.csv"), txt);
    }
    let tables = PhysicsTables::load(Path::new(DATA)).expect("tables for cap");
    let ddd = displacement_damage_dose_capped(
        &result.spectrum_rows,
        niel,
        Some((&tables, MaterialKind::Si, 0.0233)),
    );
    (result.dose_rad_day, ddd.total)
}

#[test]
#[ignore = "diagnostic: prints SRTC TID/DDD at thin shields, no reference loaded, no assertions"]
fn thin_cell_three_way() {
    let data = Path::new(DATA);
    if !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: multigroup libraries unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    let niel = si_niel();
    eprintln!(
        "NIEL curves: p '{}' · e '{}'",
        niel.proton.label(),
        niel.electron.label()
    );

    let hist_a: usize = std::env::var("SRTC_TC_HIST_A")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(4000);
    let hist_1d: u64 = std::env::var("SRTC_TC_HIST_1D")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(4000);

    for (label, spec_path, particle, ptype) in [
        (
            "AP9 proton",
            "geant4/sphere_dose/spectra/ap9_proton.txt",
            ParticleKind::Proton,
            ParticleType::Proton,
        ),
        (
            "AE9 electron",
            "geant4/sphere_dose/spectra/ae9_electron.txt",
            ParticleKind::Electron,
            ParticleType::Electron,
        ),
    ] {
        let fluence = parse_two_col(spec_path);
        if fluence.len() < 3 {
            eprintln!("skip: spectrum {spec_path} unavailable");
            continue;
        }
        eprintln!("== {label} — thin Al shell, Si detector ==");
        eprintln!(
            "{:>8} | {:>12} {:>12} | {:>12} {:>12}",
            "shell", "adj3d TID", "1d TID", "adj3d DDD", "1d DDD"
        );
        for &t_um in &[1.0_f64, 5.0, 10.0, 50.0, 100.0] {
            let t_mm = t_um / 1000.0;
            let depth_g_cm2 = t_mm / 10.0 * AL_RHO;

            let adj_tid = spherical_adjoint_dose_mm(
                t_mm, &fluence, ptype, &mg, &tables, data, 0.01, hist_a, 11,
            )
            .map(|r| r.dose_rad_day)
            .unwrap_or(f64::NAN);

            let shield_m = mg.material(MaterialKind::Al.id()).expect("al mg");
            let full =
                niel_detector_response(shield_m, &tables, &niel.proton, &niel.electron, 0.0233);
            let masked = mask_response_for_primary(shield_m, &full, ptype);
            let adj_ddd = run_adjoint_with_response(
                MaterialKind::Al,
                t_mm * 0.1,
                &fluence,
                ptype,
                &mg,
                &tables,
                data,
                masked,
                hist_a,
                11,
            )
            .map(|r| r.dose_rad_day / 1.602176634e-8) // response is MeV·cm²/g → undo rad conversion
            .unwrap_or(f64::NAN);

            let (tid_1d, ddd_1d) = forward_1d(particle, &fluence, depth_g_cm2, &niel, hist_1d);

            eprintln!(
                "{t_um:>6.0}um | {adj_tid:>12.4e} {tid_1d:>12.4e} | {adj_ddd:>12.4e} {ddd_1d:>12.4e}"
            );
        }
    }
}
