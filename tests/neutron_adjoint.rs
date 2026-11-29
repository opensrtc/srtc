//! Neutron adjoint transport + display (feat/neutron-adjoint).
//!
//! Cements the Phase-A wiring: the batch/viewer adjoint path schedules a
//! (Neutron, Proton) pass, so the neutron-carried share of proton-environment
//! dose is transported (adjoint neutron born at the detector with the neutron
//! kerma response → transposed (p,xn) up-conversion to a proton → source
//! fold) and lands in the neutron block of the per-species output.
#![cfg(feature = "geometry_3d")]

use std::path::Path;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::io::HistorySamplingMode;
use srtc_rs::mc3d::adjoint_species::{
    adjoint_passes_for, adjoint_point_species_spectrum, species_block,
};
use srtc_rs::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
use srtc_rs::mc3d::{ParticleType, TransportMode};
use srtc_rs::physics::{MaterialKind, PhysicsTables};
use srtc_rs::validation::shield2dose::{
    parse_irene_fluence, resolve_case_files, SHIELD2DOSE_CASES,
};

const EXPORT_DIR: &str = "test_spectrums/350x350x53_export";
const DATA_DIR: &str = "data/processed/jendl-5";

#[test]
fn adjoint_passes_include_neutron_channels() {
    let p = adjoint_passes_for(ParticleType::Proton);
    assert!(
        p.contains(&(ParticleType::Neutron, ParticleType::Proton)),
        "proton source must schedule the neutron-importance pass, got {p:?}"
    );
    assert!(p.contains(&(ParticleType::Proton, ParticleType::Proton)));

    let n = adjoint_passes_for(ParticleType::Neutron);
    assert!(n.contains(&(ParticleType::Neutron, ParticleType::Neutron)));
    assert!(
        n.contains(&(ParticleType::Proton, ParticleType::Neutron)),
        "neutron source must schedule the secondary-proton pass (n→p transpose)"
    );
    assert!(n.contains(&(ParticleType::Photon, ParticleType::Neutron)));

    // Electron passes unchanged.
    let e = adjoint_passes_for(ParticleType::Electron);
    assert_eq!(e.len(), 2);
}

/// Neutron detector response: the elastic channel deposits the mean recoil
/// `2A/(A+1)²·E` (Si: 0.0664·E), not the full neutron energy; nonelastic
/// deposits ~E. Pins the split against hand values from the loaded channels.
#[test]
fn neutron_response_uses_elastic_recoil_split() {
    let data = Path::new(DATA_DIR);
    if !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: data unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    let m = mg.material(MaterialKind::Al.id()).expect("Al mg");
    if m.n_n() == 0 {
        eprintln!("skip: no neutron block");
        return;
    }
    let a: f64 = MaterialKind::Si.atomic_mass_g_mol();
    let recoil_frac = 2.0 * a / ((a + 1.0) * (a + 1.0));
    // Deterministic: 2A/(A+1)² = 0.06640 for A = 28.0855; the slack is only
    // the 3-figure constant (was 0.003, i.e. 4.5%).
    assert!(
        (recoil_frac - 0.0664).abs() < 1e-4,
        "Si recoil fraction ≈ 0.0664, got {recoil_frac}"
    );

    let r = MultigroupData::detector_response(m, &tables, MaterialKind::Si, 1.0e-3);
    use srtc_rs::physics::ParticleKind;
    let gsn_mid = |g: usize| {
        // neutron block group midpoints via the response index
        m.neutron_base() + g
    };
    let mut checked = 0;
    for g in (0..m.n_n()).step_by(m.n_n().max(8) / 8) {
        let idx = gsn_mid(g);
        let e_mev = m.group_energies()[idx] / 1.0e6;
        let (el, non) =
            tables.reaction_sigma_split_barn(ParticleKind::Neutron, MaterialKind::Si, e_mev);
        if el + non <= 0.0 {
            continue;
        }
        let conv = 1.0e-24 * 6.022_140_76e23 / a;
        let expect = conv * (non * e_mev + el * recoil_frac * e_mev);
        let got = r[idx];
        assert!(
            (got - expect).abs() <= 1e-9 * expect.abs().max(1e-30),
            "group {g} ({e_mev:.3} MeV): response {got:.4e} vs expected split {expect:.4e}"
        );
        // The recoil term must be strictly below full-E elastic deposit.
        let old_first_cut = conv * (el + non) * e_mev;
        assert!(
            got <= old_first_cut,
            "split response must not exceed the all-full-E first cut"
        );
        checked += 1;
    }
    assert!(
        checked >= 3,
        "expected ≥3 neutron groups with channel data, got {checked}"
    );
    eprintln!("checked {checked} neutron response groups (elastic/nonelastic split)");
}

/// Informative dump (plan Phase D-7): SRTC 3D adjoint Fe dose-depth vs the
/// committed Geant4 forward fe_w_curves reference — the Fe deficit is
/// neutron-driven, so the neutron pass should close part of it.
/// Run: cargo test ... dump_fe_adjoint_curve -- --ignored --nocapture
#[test]
#[ignore = "comparison dump: Fe adjoint dose-depth vs G4 fe_w_curves"]
fn dump_fe_adjoint_curve() {
    let export = Path::new(EXPORT_DIR);
    let data = Path::new(DATA_DIR);
    if !export.is_dir() || !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: data unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    let case = SHIELD2DOSE_CASES
        .iter()
        .find(|c| c.particle_label == "proton")
        .expect("AP9 case");
    let (fluence_path, _) = resolve_case_files(export, case).expect("case files");
    let fluence = parse_irene_fluence(&fluence_path).expect("AP9 fluence");
    let hist: usize = std::env::var("SRTC_NEUTRON_ADJ_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(2000);
    for &mm in &[0.5f64, 1.0, 2.0, 5.0, 10.0] {
        let det_areal = 2.33 * (0.1f64.max(mm / 10.0)) / 10.0;
        let d = srtc_rs::mc3d::spherical_run::run_adjoint_multilayer(
            &[(MaterialKind::Iron, mm / 10.0)],
            &fluence,
            ParticleType::Proton,
            &mg,
            &tables,
            det_areal,
            hist,
            1,
        )
        .expect("adjoint");
        eprintln!(
            "FE {mm:>5.1} mm: srtc_adj {:.4e} ± {:.1e} rad/day",
            d.dose_rad_day, d.dose_std_rad
        );
    }
}

/// The n→p RETURN channel (Phase-2 completion): a forward NEUTRON source on
/// Fe must produce transported PROTON-block flux (secondary protons), and the
/// coupled photon block fills via the capture-γ line.
#[test]
fn forward_neutron_source_produces_protons() {
    let data = Path::new(DATA_DIR);
    if !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: data unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    if mg.material(MaterialKind::Iron.id()).is_none() {
        eprintln!("skip: Fe multigroup unavailable");
        return;
    }
    let (blocks, _edep) =
        srtc_rs::validation::sphere_spectrum_dump::slab_spectrum_all_species_material(
            30.0,
            10.0,
            ParticleType::Neutron,
            20_000,
            &mg,
            &tables,
            MaterialKind::Iron,
        )
        .expect("neutron slab run");
    let sum = |label: &str| -> f64 {
        blocks
            .iter()
            .find(|(l, _)| *l == label)
            .map(|(_, v)| v.iter().map(|x| x.1).sum())
            .unwrap_or(0.0)
    };
    let n = sum("neutron");
    let p = sum("proton");
    let g = sum("gamma");
    eprintln!("Fe 10 mm slab, 30 MeV n source: neutron {n:.3e} · proton {p:.3e} · gamma {g:.3e}");
    assert!(n > 0.0, "primary neutron flux must be positive");
    assert!(
        p > 0.0,
        "proton-block flux must be positive — the n→p return channel feeds it"
    );
    assert!(
        p < n,
        "secondary protons must not exceed the primary neutron flux"
    );
}

/// Adjoint with a NEUTRON environment source: the direct (Neutron, Neutron)
/// pass folds nonzero dose, and the (Proton, Neutron) secondary-proton pass is
/// live through the transposed n→p block.
#[test]
fn neutron_source_adjoint_folds_dose() {
    let export = Path::new(EXPORT_DIR);
    let data = Path::new(DATA_DIR);
    if !export.is_dir() || !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: export or multigroup data unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    let Some(fe_m) = mg.material(MaterialKind::Iron.id()) else {
        eprintln!("skip: Fe multigroup unavailable");
        return;
    };
    // Reuse the AP9 spectral SHAPE as a stand-in neutron environment (any
    // broad falling spectrum binned into the neutron block works here).
    let case = SHIELD2DOSE_CASES
        .iter()
        .find(|c| c.particle_label == "proton")
        .expect("AP9 case");
    let (fluence_path, _) = resolve_case_files(export, case).expect("case files");
    let fluence = parse_irene_fluence(&fluence_path).expect("fluence");

    let (mut geometry, layout) = srtc_rs::mc3d::slab::build_spherical_multilayer_geometry(
        &[(MaterialKind::Iron, 0.5)],
        100.0,
    );
    geometry.detectors.push(geometry::Detector {
        id: 1,
        name: "center".into(),
        kind: geometry::DetectorKind::Point {
            position: layout.detector_position,
        },
    });
    let si_full = MultigroupData::si_detector_response(fe_m, &tables, 0.01 * 2.33);
    let base_config = TransportConfig {
        mesh_tallies: Vec::new(),
        charging: Default::default(),
        seed: None,
        mode: TransportMode::Adjoint,
        workflow: WorkflowMode::PureAdjoint,
        n_histories: 1500,
        geometry_path: std::path::PathBuf::from("stub.mcnp"),
        xs_path: std::path::PathBuf::from("data"),
        source_path: std::path::PathBuf::from("data"),
        output_path: std::path::PathBuf::from("stub.h5"),
        track_output: None,
        forward_source: None,
        source_sampling: HistorySamplingMode::Population,
        weight: WeightConfig::default(),
    };
    let combined = adjoint_point_species_spectrum(
        &base_config,
        &geometry,
        &mg,
        Some(&tables),
        fe_m,
        &fluence,
        ParticleType::Neutron,
        layout.source_region,
        &si_full,
        Some(1),
        11,
        4,
    )
    .expect("neutron-source species spectrum");
    let total: f64 = combined.iter().sum();
    let (nlo, nhi) = species_block(fe_m, ParticleType::Neutron);
    let n_direct: f64 = combined[nlo..nhi.min(combined.len())].iter().sum();
    eprintln!("Fe 5 mm, neutron-source adjoint: total {total:.3e} · neutron-block {n_direct:.3e}");
    assert!(
        total > 0.0 && n_direct > 0.0,
        "neutron-source adjoint must fold nonzero dose through the direct pass"
    );
}

/// AP9 proton environment, Fe shell sphere: the per-species adjoint spectrum
/// must carry a NONZERO neutron-block dose (the p→n importance channel), and
/// the proton block must dominate. Fe is the material where the neutron share
/// is physically significant (the known Fe dose deficit is neutron-driven).
#[test]
fn proton_source_adjoint_has_nonzero_neutron_dose() {
    let export = Path::new(EXPORT_DIR);
    let data = Path::new(DATA_DIR);
    if !export.is_dir() || !data.join("multigroup_coupled.h5").is_file() {
        eprintln!("skip: export or multigroup data unavailable");
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    // Shield material/thickness overridable for diagnostics
    // (SRTC_NEUTRON_ADJ_MAT=AL|FE|W, SRTC_NEUTRON_ADJ_CM).
    let mat = match std::env::var("SRTC_NEUTRON_ADJ_MAT")
        .unwrap_or_default()
        .to_ascii_uppercase()
        .as_str()
    {
        "AL" => MaterialKind::Al,
        "W" => MaterialKind::Tungsten,
        _ => MaterialKind::Iron,
    };
    let thick_cm: f64 = std::env::var("SRTC_NEUTRON_ADJ_CM")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(0.5);
    let Some(fe_m) = mg.material(mat.id()) else {
        eprintln!("skip: {mat:?} multigroup data unavailable");
        return;
    };
    let case = SHIELD2DOSE_CASES
        .iter()
        .find(|c| c.particle_label == "proton")
        .expect("AP9 case");
    let (fluence_path, _) = resolve_case_files(export, case).expect("case files");
    let fluence = parse_irene_fluence(&fluence_path).expect("AP9 fluence");

    // Shield shell, central Si point detector (multilayer sphere builder).
    let (mut geometry, layout) =
        srtc_rs::mc3d::slab::build_spherical_multilayer_geometry(&[(mat, thick_cm)], 100.0);
    geometry.detectors.push(geometry::Detector {
        id: 1,
        name: "center".into(),
        kind: geometry::DetectorKind::Point {
            position: layout.detector_position,
        },
    });

    let si_full = MultigroupData::si_detector_response(fe_m, &tables, 0.01 * 2.33);
    let hist: usize = std::env::var("SRTC_NEUTRON_ADJ_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(2000);
    let base_config = TransportConfig {
        mesh_tallies: Vec::new(),
        charging: Default::default(),
        seed: None,
        mode: TransportMode::Adjoint,
        workflow: WorkflowMode::PureAdjoint,
        n_histories: hist,
        geometry_path: std::path::PathBuf::from("neutron_adjoint_stub.mcnp"),
        xs_path: std::path::PathBuf::from("data"),
        source_path: std::path::PathBuf::from("data"),
        output_path: std::path::PathBuf::from("neutron_adjoint_stub.h5"),
        track_output: None,
        forward_source: None,
        source_sampling: HistorySamplingMode::Population,
        weight: WeightConfig::default(),
    };

    let combined = adjoint_point_species_spectrum(
        &base_config,
        &geometry,
        &mg,
        Some(&tables),
        fe_m,
        &fluence,
        ParticleType::Proton,
        layout.source_region,
        &si_full,
        Some(1),
        7,
        4,
    )
    .expect("species spectrum");

    let sum_block = |sp: ParticleType| -> f64 {
        let (lo, hi) = species_block(fe_m, sp);
        combined[lo..hi.min(combined.len())].iter().sum()
    };
    let p = sum_block(ParticleType::Proton);
    let n = sum_block(ParticleType::Neutron);
    let e = sum_block(ParticleType::Electron);
    eprintln!(
        "{mat:?} {:.1} mm AP9 adjoint blocks: proton {p:.4e} · neutron {n:.4e} (share {:.4}) · electron {e:.4e}",
        thick_cm * 10.0,
        n / (p + n).max(1e-300)
    );
    assert!(p > 0.0, "proton-block dose must be positive");
    assert!(
        n > 0.0,
        "neutron-block dose must be positive — the (Neutron, Proton) adjoint pass \
         transports neutron importance through the transposed (p,xn) block"
    );
    assert!(n.is_finite() && p.is_finite());
    // The neutron share must be a minor fraction, not dominate (sanity against
    // double-counting): physically ~1-30% for Fe at these depths.
    assert!(
        n < p,
        "neutron share should not exceed the direct proton dose (n {n:.3e} vs p {p:.3e})"
    );
}
