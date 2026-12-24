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

/// Neutron detector response: the detector material's kerma factor (built per
/// nuclide, `srtc_data::kerma`) at each group midpoint, and never more than
/// the whole neutron energy on every collision, `Σ_tot·E` — the old "first
/// cut", and an upper bound kerma must respect. Until 2026-12 the response was
/// elastic recoil at the material's mean A plus the full E on every
/// non-elastic channel.
#[test]
fn neutron_response_is_the_kerma_factor() {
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
    let r = MultigroupData::detector_response(m, &tables, MaterialKind::Si, 1.0e-3);
    use srtc_rs::physics::interaction::hadronic::macroscopic_sigma_cm2_g;
    use srtc_rs::physics::ParticleKind;
    let mut checked = 0;
    for g in (0..m.n_n()).step_by(m.n_n().max(8) / 8) {
        let idx = m.neutron_base() + g;
        let e_mev = m.group_energies()[idx] / 1.0e6;
        let kerma = tables
            .neutron_kerma(MaterialKind::Si, e_mev)
            .expect("Si kerma");
        let got = r[idx];
        assert!(
            (got - kerma).abs() <= 1e-12 * kerma.abs().max(1e-30),
            "group {g} ({e_mev:.3} MeV): response {got:.4e} vs kerma {kerma:.4e}"
        );
        let all_of_e =
            macroscopic_sigma_cm2_g(&tables, ParticleKind::Neutron, MaterialKind::Si, e_mev)
                * e_mev;
        // The bound uses the 1D pointwise σ, which the library stores
        // index-decimated (400 points per table) and reads as zero in parts of
        // the eV range; the neutron mesh reaches thermal since 2026-12, so the
        // bound is checked from 1 keV up. The kerma equality above holds in
        // every group.
        assert!(
            e_mev < 1.0e-3 || got <= all_of_e * (1.0 + 1e-9),
            "group {g} ({e_mev:.3} MeV): kerma {got:.4e} exceeds sigma_tot*E {all_of_e:.4e}"
        );
        if got > 0.0 {
            checked += 1;
        }
    }
    assert!(
        checked >= 3,
        "expected >=3 neutron groups with a kerma, got {checked}"
    );
    eprintln!("checked {checked} neutron response groups against the kerma factor");
}

/// Informative dump (plan Phase D-7): prints the SRTC 3D adjoint Fe dose-depth
/// for comparison by hand with the Geant4 forward fe_w_curves reference. It
/// does not load that reference and asserts nothing; the gated Fe comparison
/// is `reference_fe_w_dose_depth::srtc_3d_adjoint_proton_fe_vs_geant4`.
/// Run: cargo test ... dump_fe_adjoint_curve -- --ignored --nocapture
#[test]
#[ignore = "diagnostic dump: prints Fe adjoint dose-depth, no reference loaded, no assertions"]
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
        displacement_damage: Default::default(),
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
        displacement_damage: Default::default(),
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
        weight: WeightConfig {
            // Off by default for a proton source since 2026-12-23.
            adjoint_neutrons: Some(true),
            ..WeightConfig::default()
        },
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
    assert!(
        n < p,
        "neutron share should not exceed the direct proton dose (n {n:.3e} vs p {p:.3e})"
    );
    // PINNED, UNVERIFIED: the neutron share n/(p+n) measured 1.0e-5 at 5 mm Fe
    // (2026-12-06, 2000 histories). An earlier comment here expected 1-30%; no
    // reference yet says which is right. The band catches an order-of-magnitude move
    // either way; replace it with a reference gate when a neutron-dose
    // reference exists.
    if mat == MaterialKind::Iron && (thick_cm - 0.5).abs() < 1e-9 && hist == 2000 {
        let share = n / (p + n);
        // 2026-12-19: that 1.0e-5 was one under-converged draw. At 64 000
        // histories the share is 1.5e-4–2.1e-4, and 2 000 histories read
        // 9e-6 or 4.9e-4 depending only on the random sequence (the per-run
        // error is 55%). The band is widened to hold both.
        assert!(
            (2.0e-6..=2.0e-3).contains(&share),
            "Fe 5 mm neutron share {share:.2e} left its pinned band [2e-6, 2e-3]"
        );
    }
}
