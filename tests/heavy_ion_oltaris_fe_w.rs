//! Deterministic heavy-ion transport against OLTARIS, in **iron and tungsten**.
//!
//! The sibling `heavy_ion_oltaris.rs` runs the BON2020 GCR boundary through
//! ALUMINIUM slabs, which is the only heavy-ion reference the campaign has used.
//! The OLTARIS solid-sphere exports committed under `test_spectrums/OLTARIS/`
//! carry a `HEAVY_ION_TRANSPORT/` block as well as the light-ion one the sphere
//! dose comparison reads, so Fe and W have a heavy-ion reference too — one that
//! nothing has ever been held against.
//!
//! Why these two materials are the interesting ones: SRTC's ion transport is
//! stopping power plus Tripathi/Kox attenuation with **no fragment production**.
//! The fragment deficit is a nuclear-interaction effect, so it should scale with
//! the target's nuclear size — tungsten removes far more of an ion beam per
//! g/cm² than aluminium does, and builds far more fragments. Al alone cannot
//! separate "the fragment model is missing" from "the fragment model is missing
//! *and* mis-scales with target A".
//!
//! Two species carry the question:
//!
//! - **He (alpha)** — OLTARIS builds it up from fragmenting heavies, so SRTC
//!   must under-predict it and the deficit must grow with depth and with target
//!   A. It is the fragment-production observable.
//! - **Fe56** — near the top of the spectrum and only attenuates, so it is the
//!   attenuation observable and should track OLTARIS.
//!
//! Geometry note: OLTARIS's solid sphere scores at the CENTRE, so every
//! direction sees exactly the radius. That is a 1D transport through
//! `rho * R` g/cm², which is what the deterministic engine is given here.
//!
//!   cargo test --release --test heavy_ion_oltaris_fe_w -- --ignored --nocapture

use std::path::{Path, PathBuf};

use srtc_rs::io::TransportConfig;
use srtc_rs::physics::cuts::ParticleCuts;
use srtc_rs::physics::{MaterialKind, ParticleKind, PhysicsTables};
use srtc_rs::raytrace::deterministic::{DeterministicEngine, SourceCharacteristics};
use srtc_rs::raytrace::path::MaterialSegment;
use srtc_rs::validation::oltaris_hi::{
    boundary_source_spectra, integrate_oltaris_flux, oltaris_particle_spectrum,
    parse_oltaris_hi_flux, OltarisHiFlux,
};

const DATA_DIR: &str = "data/processed/jendl-5";
const N_CHARACTERISTICS: usize = 256;

fn sphere_root() -> PathBuf {
    Path::new("test_spectrums/OLTARIS").to_path_buf()
}

/// `Fe_10mm_all_tables` -> 10.0; `W_0p5mm_all_tables` -> 0.5; `W_100p0mm...` -> 100.0.
/// Note one committed directory is spelled `W_0p2mm_aall_tables`, so the suffix is
/// matched loosely rather than exactly.
fn radius_mm_from_dirname(name: &str) -> Option<f64> {
    let body = name.split('_').nth(1)?;
    let digits = body.strip_suffix("mm")?;
    digits.replace('p', ".").parse().ok()
}

/// Every committed sphere case for a material, sorted by radius.
fn sphere_cases(material_dir: &str) -> Vec<(f64, PathBuf)> {
    let root = sphere_root().join(material_dir);
    let Ok(rd) = std::fs::read_dir(&root) else {
        return Vec::new();
    };
    let mut cases: Vec<(f64, PathBuf)> = rd
        .filter_map(|e| e.ok())
        .filter(|e| e.path().is_dir())
        .filter_map(|e| {
            let r = radius_mm_from_dirname(&e.file_name().to_string_lossy())?;
            let hi = e.path().join("HEAVY_ION_TRANSPORT");
            hi.join("hi_flux3D.dat").is_file().then_some((r, hi))
        })
        .collect();
    cases.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    cases
}

fn load_tables() -> Option<PhysicsTables> {
    if !Path::new(DATA_DIR).join("em_stopping.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("physics libraries ({DATA_DIR}) unavailable"));
        return None;
    }
    Some(PhysicsTables::load(DATA_DIR).expect("loading physics tables"))
}

struct Transmitted {
    ions: Vec<(ParticleKind, f64)>,
    // Filled for completeness; the tables printed below are ion-only.
    #[allow(dead_code)]
    proton: f64,
}

/// Transmitted integral flux per species through `tau` g/cm² of `material`.
fn transport(
    tables: &PhysicsTables,
    boundary: &OltarisHiFlux,
    material: MaterialKind,
    tau_g_cm2: f64,
) -> Transmitted {
    let sources: Vec<SourceCharacteristics> = boundary_source_spectra(boundary)
        .into_iter()
        .filter_map(|spec| {
            if matches!(
                spec.particle,
                ParticleKind::Photon | ParticleKind::Electron | ParticleKind::Neutron
            ) {
                return None;
            }
            let spectrum = srtc_rs::io::Spectrum::from_points(
                spec.points
                    .iter()
                    .map(|p| (p.energy_mev, p.value))
                    .collect(),
            );
            SourceCharacteristics::from_spectrum(&spectrum, spec.particle, N_CHARACTERISTICS).ok()
        })
        .collect();
    assert!(
        sources.len() > 5,
        "expected a multi-species GCR boundary, got {}",
        sources.len()
    );

    let detector = MaterialKind::Si;
    let engine = DeterministicEngine::build(
        tables,
        &[material],
        detector,
        detector.density_g_cm3() * 0.01,
        ParticleCuts::from_transport(&TransportConfig::default()),
        sources,
    )
    .expect("building deterministic engine");
    let result = engine
        .propagate_segments(&[MaterialSegment {
            material,
            thickness_g_cm2: tau_g_cm2,
        }])
        .expect("propagating");

    Transmitted {
        ions: engine
            .ion_kinds()
            .iter()
            .enumerate()
            .map(|(i, &kind)| (kind, result.ion_spectra[i].iter().sum::<f64>()))
            .collect(),
        proton: result.spectra[0].iter().sum(),
    }
}

fn oltaris_flux(file: &OltarisHiFlux, particle: ParticleKind) -> Option<f64> {
    (0..file.particles.len())
        .filter_map(|i| oltaris_particle_spectrum(file, i))
        .find(|s| s.particle == particle)
        .map(|s| integrate_oltaris_flux(&s.points))
}

/// The comparison, for one material.
fn run_material(material: MaterialKind, dir: &str, label: &str, max_g_cm2: f64) {
    let Some(tables) = load_tables() else { return };
    let cases = sphere_cases(dir);
    if cases.is_empty() {
        srtc_rs::testsupport::note_skip(&format!("no OLTARIS heavy-ion cases under {dir}"));
        return;
    }
    // Each case carries its OWN boundary file and their hashes all differ, so the
    // boundary is re-read per radius rather than taken from the first case (which
    // is what `oltaris_sphere_compare` assumes). If they are in fact identical the
    // cost is one extra parse; if they are not, assuming otherwise would compare
    // SRTC against a reference built from a different source spectrum.
    let rho = material.density_g_cm3();

    println!("\n=== {label} solid spheres, OLTARIS heavy-ion transport ===");
    println!("  rho = {rho} g/cm3; OLTARIS scores at the sphere CENTRE, so tau = rho*R");
    println!(
        "{:>8}{:>10}{:>14}{:>14}{:>9}{:>14}{:>14}{:>9}",
        "R [mm]", "g/cm2", "SRTC He", "OLT He", "He r", "SRTC Fe56", "OLT Fe56", "Fe r"
    );
    for (r_mm, hi_dir) in &cases {
        let tau = rho * r_mm / 10.0;
        if tau > max_g_cm2 {
            continue;
        }
        let reference =
            parse_oltaris_hi_flux(&hi_dir.join("hi_flux3D.dat")).expect("parsing reference");
        let boundary =
            parse_oltaris_hi_flux(&hi_dir.join("hi_flux.dat")).expect("parsing boundary");
        let srtc = transport(&tables, &boundary, material, tau);

        let find = |k: ParticleKind| srtc.ions.iter().find(|(kk, _)| *kk == k).map(|(_, v)| *v);
        let cells: Vec<(Option<f64>, Option<f64>)> =
            [ParticleKind::Alpha, ParticleKind::HeavyIon { z: 26, a: 56 }]
                .iter()
                .map(|&k| (find(k), oltaris_flux(&reference, k)))
                .collect();
        let fmt = |v: Option<f64>| match v {
            Some(x) => format!("{x:.4e}"),
            None => "-".to_string(),
        };
        let ratio = |a: Option<f64>, b: Option<f64>| match (a, b) {
            (Some(x), Some(y)) if y > 0.0 => format!("{:.3}", x / y),
            _ => "-".to_string(),
        };
        println!(
            "{:>8.1}{:>10.2}{:>14}{:>14}{:>9}{:>14}{:>14}{:>9}",
            r_mm,
            tau,
            fmt(cells[0].0),
            fmt(cells[0].1),
            ratio(cells[0].0, cells[0].1),
            fmt(cells[1].0),
            fmt(cells[1].1),
            ratio(cells[1].0, cells[1].1),
        );
    }
}

/// Iron spheres. Ignored: transports the full GCR boundary once per radius.
#[test]
#[ignore = "diagnostic: prints, asserts nothing; full GCR boundary transport per sphere radius"]
fn heavy_ion_vs_oltaris_iron_spheres() {
    run_material(
        MaterialKind::from_id(271).expect("Fe"),
        "Fe_solid_spheres",
        "Fe",
        40.0,
    );
}

/// Tungsten spheres — the high-A end, where a missing fragment model should cost
/// the most.
#[test]
#[ignore = "diagnostic: prints, asserts nothing; full GCR boundary transport per sphere radius"]
fn heavy_ion_vs_oltaris_tungsten_spheres() {
    run_material(
        MaterialKind::from_id(269).expect("W"),
        "W_solid_spheres",
        "W",
        40.0,
    );
}

/// Iron then tungsten, printed in the same shape so the materials can be read
/// against each other. (Aluminium is not run here: its OLTARIS comparison is
/// the gated slab suite `heavy_ion_oltaris`.)
#[test]
#[ignore = "diagnostic: prints, asserts nothing; full GCR boundary transport per depth"]
fn heavy_ion_vs_oltaris_material_trend() {
    heavy_ion_vs_oltaris_iron_spheres();
    heavy_ion_vs_oltaris_tungsten_spheres();
}
