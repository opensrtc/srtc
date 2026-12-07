#![cfg(feature = "geometry_3d")]

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::io::SpectrumPoint;
use srtc_rs::mc3d::mgxs::{CrossSections, MultigroupXs};
use srtc_rs::mc3d::spherical_run::spherical_adjoint_dose_g_cm2;
use srtc_rs::physics::{MaterialKind, ParticleKind, PhysicsTables};
use srtc_rs::validation::shield2dose::{
    parse_irene_fluence, resolve_case_files, SHIELD2DOSE_CASES,
};
use std::path::Path;

#[test]
fn multigroup_sigma_uses_volume_macroscopic() {
    let data_dir = Path::new("data/processed/jendl-5");
    let mg = MultigroupData::load(data_dir).expect("load mg");
    let m = mg.material(MaterialKind::Al.id()).expect("Al");
    let xs = MultigroupXs::new(&mg).unwrap();
    let gi = m.hadron_base() + m.n_h() / 2;
    // xs.sigma_total uses sigma_transport (TC-corrected) when > 0, else sigma_total.
    let mass_sig = m
        .sigma_transport
        .get(gi)
        .copied()
        .filter(|&v| v > 0.0)
        .unwrap_or_else(|| m.sigma_total.get(gi).copied().unwrap_or(0.0));
    let vol_sig = xs.sigma_total(gi, MaterialKind::Al.id() as usize);
    let rho = MaterialKind::Al.density_g_cm3();
    assert!(
        (vol_sig - mass_sig * rho).abs() < 1e-12 * vol_sig.max(1.0),
        "volume macroscopic should be mass * density"
    );
    assert!(vol_sig > 0.01, "expected non-trivial hadron sigma in Al");
}

#[test]
fn irene_proton_dose_decreases_with_spherical_shield() {
    let data_dir = Path::new("data/processed/jendl-5");
    let export = Path::new("test_spectrums/350x350x53_export");
    let mg = MultigroupData::load(data_dir).expect("load mg");
    let tables = PhysicsTables::load(data_dir).unwrap();
    let case = SHIELD2DOSE_CASES
        .iter()
        .find(|c| c.particle == ParticleKind::Proton)
        .expect("proton case");
    let (fluence_path, _) = resolve_case_files(export, case).expect("irene files");
    let fluence = parse_irene_fluence(&fluence_path).expect("fluence");
    let n = 8000usize;

    let thin = spherical_adjoint_dose_g_cm2(
        0.1,
        &fluence,
        ParticleKind::Proton,
        &mg,
        &tables,
        data_dir,
        0.01,
        n,
        42,
    )
    .unwrap();
    let mid = spherical_adjoint_dose_g_cm2(
        1.0,
        &fluence,
        ParticleKind::Proton,
        &mg,
        &tables,
        data_dir,
        0.01,
        n,
        43,
    )
    .unwrap();
    let thick = spherical_adjoint_dose_g_cm2(
        10.0,
        &fluence,
        ParticleKind::Proton,
        &mg,
        &tables,
        data_dir,
        0.01,
        n,
        44,
    )
    .unwrap();

    eprintln!(
        "IRENE proton spherical 3D: 0.1={:.4e} 1.0={:.4e} 10.0={:.4e} rad/day",
        thin.dose_rad_day, mid.dose_rad_day, thick.dose_rad_day
    );
    eprintln!(
        "ratios 1/0.1={:.3}, 10/0.1={:.3}",
        mid.dose_rad_day / thin.dose_rad_day.max(1e-30),
        thick.dose_rad_day / thin.dose_rad_day.max(1e-30)
    );

    // Multigroup transport: attenuation is from Σ_tr collisions, not tabulated CSD
    // on flight segments (removed as double-count). Require clear drop at 10 g/cm².
    assert!(
        thick.dose_rad_day < thin.dose_rad_day,
        "10 g/cm2 should attenuate vs 0.1 g/cm2"
    );
    // Pinned 2026-11-28 at 0.0324 ± 0.0007 (4 seeds, sd); the old `< 0.95`
    // could not have caught a 15× loss of attenuation. Re-pinned 2026-12-07 at
    // 0.0290: the proton detector response became the energy lost slowing
    // through the 43 µm cell (it was min(dE/dx·t, E)), which raises the dose
    // behind 0.1 g/cm² by ~10% — the soft protons that cross the cell near the
    // end of their range — and leaves 10 g/cm² alone. Against Geant4 the thin-
    // shield proton dose went from 0.90–0.97 to 0.98–1.06
    // (tests/reference_thin_cell_ddd.rs).
    let att = thick.dose_rad_day / thin.dose_rad_day;
    assert!(
        (0.026..=0.032).contains(&att),
        "10 g/cm2 / 0.1 g/cm2 dose = {att:.4}, pinned at 0.0290 ± 0.0007"
    );
}

#[test]
fn monoenergetic_proton_depth_trend() {
    let data_dir = Path::new("data/processed/jendl-5");
    let mg = MultigroupData::load(data_dir).expect("load mg");
    let tables = PhysicsTables::load(data_dir).unwrap();
    let fluence = vec![SpectrumPoint {
        energy_mev: 100.0,
        value: 1.0,
    }];
    let n = 5000usize;

    let thin = spherical_adjoint_dose_g_cm2(
        0.1,
        &fluence,
        ParticleKind::Proton,
        &mg,
        &tables,
        data_dir,
        0.01,
        n,
        42,
    )
    .unwrap();
    let thick = spherical_adjoint_dose_g_cm2(
        10.0,
        &fluence,
        ParticleKind::Proton,
        &mg,
        &tables,
        data_dir,
        0.01,
        n,
        44,
    )
    .unwrap();
    // MG-only transport: allow ~15% MC scatter at 5k histories (dose ~ 1e-6 rad/day).
    assert!(
        thick.dose_rad_day <= thin.dose_rad_day * 1.15,
        "mono 100 MeV: thick ({}) should not exceed thin ({}) by much",
        thick.dose_rad_day,
        thin.dose_rad_day
    );
}
