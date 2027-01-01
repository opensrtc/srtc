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
    let (lo, hi) = srtc_rs::testsupport::record_ratio(
        "IRENE proton dose behind Al, 10 g/cm2 over 0.1 g/cm2",
        att,
        0.026,
        0.032,
    );
    assert!(
        (lo..=hi).contains(&att),
        "10 g/cm2 / 0.1 g/cm2 dose = {att:.4}, limits [{lo}, {hi}]"
    );
}

/// Protons of 95-127 MeV behind 8 g/cm² of Al, which all get through: the dose
/// RISES, by the stopping power at the exit energy, less the protons lost to
/// reactions (removal 0.0105 cm²/g, σ_R ≈ 470 mb), plus a few per cent of
/// secondaries. The source is flat over whole energy groups, which is how the
/// operator sees any spectrum.
#[test]
fn penetrating_proton_dose_follows_the_stopping_power() {
    let data_dir = Path::new("data/processed/jendl-5");
    let mg = MultigroupData::load(data_dir).expect("load mg");
    let tables = PhysicsTables::load(data_dir).unwrap();
    let bounds = &mg
        .material(MaterialKind::Al.id())
        .expect("Al")
        .group_bounds_hadron;
    let group = |e: f64| {
        bounds
            .windows(2)
            .map(|w| (w[0].min(w[1]) / 1.0e6, w[0].max(w[1]) / 1.0e6))
            .find(|&(lo, hi)| lo <= e && e < hi)
            .expect("energy group")
    };
    let edges = (group(100.0).0, group(120.0).1);
    let fluence: Vec<SpectrumPoint> = [edges.0 * (1.0 + 1e-6), edges.1 * (1.0 - 1e-6)]
        .into_iter()
        .map(|energy_mev| SpectrumPoint {
            energy_mev,
            value: 1.0,
        })
        .collect();
    let (al, si) = (MaterialKind::Al, MaterialKind::Si);
    let range = |e: f64| {
        tables
            .csda_range_g_cm2(ParticleKind::Proton, al, e)
            .expect("range")
    };
    let stopping = |e: f64| {
        tables
            .stopping_power(ParticleKind::Proton, si, e)
            .expect("stopping")
    };
    let exit_stopping = |e: f64, depth: f64| {
        let left = range(e) - depth;
        let (mut lo, mut hi) = (1.0, e);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if range(mid) < left {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        stopping(lo)
    };
    let expected = |depth: f64| {
        let mean = (0..40)
            .map(|i| {
                let e = edges.0 + (edges.1 - edges.0) * (i as f64 + 0.5) / 40.0;
                exit_stopping(e, depth)
            })
            .sum::<f64>()
            / 40.0;
        mean * (-0.0105 * depth).exp()
    };
    let dose = |depth: f64, seed: u64| {
        spherical_adjoint_dose_g_cm2(
            depth,
            &fluence,
            ParticleKind::Proton,
            &mg,
            &tables,
            data_dir,
            0.01,
            200_000,
            seed,
        )
        .unwrap()
        .dose_rad_day
    };
    let seed0: u64 = std::env::var("SRTC_REF_SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(42);
    let (thin, thick) = (dose(0.1, seed0), dose(8.0, seed0 + 100));
    assert!(thin > 0.0, "the source is empty");
    let ratio = (thick / thin) / (expected(8.0) / expected(0.1));
    eprintln!(
        "{:.1}-{:.1} MeV p, 8 / 0.1 g/cm² Al: dose ratio {:.3}, stopping × survival {:.3}, {ratio:.3}",
        edges.0,
        edges.1,
        thick / thin,
        expected(8.0) / expected(0.1)
    );
    // Five seeds: 1.055, sd 0.032. Undegraded protons would give 0.68.
    let (lo, hi) = srtc_rs::testsupport::record_ratio(
        "95-127 MeV proton dose, 8 over 0.1 g/cm2 Al, vs stopping times survival",
        ratio,
        0.92,
        1.18,
    );
    assert!(
        (lo..=hi).contains(&ratio),
        "protons behind 8 g/cm² Al: dose ratio over stopping × survival = {ratio:.3}, \
         limits [{lo}, {hi}]"
    );
}
