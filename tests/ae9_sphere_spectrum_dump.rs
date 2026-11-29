//! AE9-electron sphere spectrum dump: SRTC 3D MG forward electron + photon
//! detector spectra vs depth, matched to the committed Geant4 forward
//! reference geometry (`geant4/sphere_dose/reference/ae9_electron/` —
//! solid Al sphere, central Si detector with radius depth/10, IRENE AE9
//! environment).
//!
//! `#[ignore]`d harness: writes per-depth CSVs under
//! `tests/comparisons/ae9_sphere_spectra/` for the three-way dose-depth /
//! spectrum-peak comparison table (SRTC 1D vs SRTC 3D adjoint vs Geant4
//! adjoint, with e⁻/γ peak energy + fluence tracked from the forward
//! spectra — the adjoint engines are dose-only).
//!
//! Run:
//!   cargo test --release --features geometry_3d --test ae9_sphere_spectrum_dump -- --ignored --nocapture
//! Env: SRTC_AE9_SPEC_HIST (default 40_000), SRTC_AE9_SPEC_DEPTHS (comma mm).
#![cfg(feature = "geometry_3d")]

use std::path::Path;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::io::{HistorySamplingMode, TransportGeometry};
use srtc_rs::mc3d::spherical_forward_run::solid_si_sphere_forward_mm;
use srtc_rs::mc3d::ParticleType;
use srtc_rs::physics::PhysicsTables;
use srtc_rs::validation::shield2dose::{
    parse_irene_fluence, resolve_case_files, slab_fluence_scale, SHIELD2DOSE_CASES,
};

const EXPORT_DIR: &str = "test_spectrums/350x350x53_export";
const DATA_DIR: &str = "data/processed/jendl-5";
const OUT_DIR: &str = "tests/comparisons/ae9_sphere_spectra";

/// Companion: SRTC 3D adjoint dose at arbitrary depths (fills grid points the
/// Shield2Dose depth list lacks, e.g. 5 mm, for the 3-way table).
/// Env: SRTC_AE9_ADJ_DEPTHS (comma mm, default "1,2,5,10"), SRTC_AE9_ADJ_HIST.
#[test]
#[ignore = "comparison harness: 3D adjoint dose at arbitrary depths"]
fn dump_adjoint_dose_at_depths() {
    let export = Path::new(EXPORT_DIR);
    let data = Path::new(DATA_DIR);
    if !export.is_dir() || !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: export or multigroup data unavailable");
        return;
    }
    let depths: Vec<f64> = std::env::var("SRTC_AE9_ADJ_DEPTHS")
        .ok()
        .map(|v| v.split(',').filter_map(|s| s.trim().parse().ok()).collect())
        .unwrap_or_else(|| vec![1.0, 2.0, 5.0, 10.0]);
    let hist: usize = std::env::var("SRTC_AE9_ADJ_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(4000);
    let out = tempfile::tempdir().expect("tempdir");
    let rows = srtc_rs::validation::adjoint_3d_sweep::sweep_adjoint_3d_irene(
        export,
        data,
        data,
        out.path(),
        0.01,
        TransportGeometry::Spherical4Pi,
        hist,
        1,
        false,
        &depths,
        4,
    )
    .expect("sweep");
    for r in rows {
        eprintln!(
            "ADJ {} {:.1} mm: {:.4e} rad/day",
            r.particle_label, r.shield_mm, r.adj_3d_rad
        );
    }
}

#[test]
#[ignore = "comparison harness: dumps AE9 e/γ spectra vs depth for the 3-way table"]
fn dump_ae9_sphere_spectra() {
    let export = Path::new(EXPORT_DIR);
    let data = Path::new(DATA_DIR);
    if !export.is_dir() || !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: export or multigroup data unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");

    let case = SHIELD2DOSE_CASES
        .iter()
        .find(|c| c.particle_label == "electron")
        .expect("AE9 electron case");
    let (fluence_path, _) = resolve_case_files(export, case).expect("case files");
    let fluence = parse_irene_fluence(&fluence_path).expect("AE9 fluence");
    let scale = slab_fluence_scale(TransportGeometry::Spherical4Pi);
    let scaled: Vec<_> = fluence
        .iter()
        .map(|p| srtc_rs::io::SpectrumPoint {
            energy_mev: p.energy_mev,
            value: p.value * scale,
        })
        .collect();

    let hist: usize = std::env::var("SRTC_AE9_SPEC_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(40_000);
    let depths: Vec<f64> = std::env::var("SRTC_AE9_SPEC_DEPTHS")
        .ok()
        .map(|v| v.split(',').filter_map(|s| s.trim().parse().ok()).collect())
        .unwrap_or_else(|| vec![1.0, 2.0, 5.0, 8.0]);

    std::fs::create_dir_all(OUT_DIR).expect("out dir");
    let m = mg
        .material(srtc_rs::physics::MaterialKind::Al.id())
        .expect("Al mg");
    let (e_lo, e_hi) = (0usize, m.n_e());
    let (g_lo, g_hi) = (m.n_e(), m.n_e() + m.n_g());

    for &d in &depths {
        // Geant4 reference convention: central Si radius = depth/10 (det_mm
        // column of dose_depth.csv), floored at 0.1 mm.
        let det_cm = (0.1f64.max(d / 10.0)) / 10.0;
        let r = solid_si_sphere_forward_mm(
            d,
            det_cm,
            &scaled,
            ParticleType::Electron,
            &mg,
            &tables,
            data,
            hist,
            1,
            false,
            None,
            HistorySamplingMode::FixedPerBin,
        )
        .expect("forward run");
        let name = format!("{OUT_DIR}/spectrum_{d}mm.csv");
        let mut f = std::fs::File::create(&name).expect("csv");
        use std::io::Write;
        writeln!(
            f,
            "species,e_mid_MeV,flux_per_hist,dose_rad_day={}",
            r.dose_rad_day
        )
        .unwrap();
        for (label, lo, hi) in [("e-", e_lo, e_hi), ("gamma", g_lo, g_hi)] {
            for g in lo..hi.min(r.group_energies_mev.len()) {
                writeln!(
                    f,
                    "{label},{:.6e},{:.6e}",
                    r.group_energies_mev[g],
                    r.flux_by_group.get(g).copied().unwrap_or(0.0)
                )
                .unwrap();
            }
        }
        eprintln!("{d} mm: dose {:.4e} rad/day -> {name}", r.dose_rad_day);
    }
}
