//! Rustino power-law spectrum debugging tests (L1.5 validation ladder).
//!
//! Adjoint-first: stratified per-group birth, flat pre-norm (uniform J), power-law post-norm.
//! Forward 3D slab and forward 1D FixedPerBin follow after adjoint gates pass.
//! Calls `validation::rustino_power_law::run_rustino_power_law_checks` (production
//! 1D/3D transport). See `docs/TEST_AUDIT.md`.

#![cfg(feature = "geometry_3d")]

fn skip_without_data() -> bool {
    let data = std::path::Path::new("data/processed/jendl-5");
    if !data.join("multigroup_coupled.h5").is_file() {
        eprintln!(
            "skip rustino_power_law_spectrum: missing {}",
            data.display()
        );
        true
    } else {
        false
    }
}

#[test]
fn rustino_power_law_spectrum_suite() {
    if skip_without_data() {
        return;
    }
    let data = std::path::Path::new("data/processed/jendl-5");
    let spec = srtc_rs::validation::rustino_power_law::PowerLawSpectrumConfig::default();
    let report = srtc_rs::validation::rustino_power_law::run_rustino_power_law_checks(
        data, &spec, 1.0, 0.01, 400, 400, 42,
    )
    .expect("power-law checks");

    eprintln!(
        "adjoint pre-norm max rel dev: {:.3}",
        report.adjoint_pre_norm_max_rel_dev
    );
    eprintln!(
        "adjoint post-norm shape err: {:.3}",
        report.adjoint_post_norm_shape_rel_err
    );
    eprintln!(
        "forward 3D shape err: {:.3}",
        report.forward_3d_shape_rel_err
    );
    eprintln!(
        "forward 1D pre-norm max rel dev: {:.3}",
        report.forward_1d_pre_norm_max_rel_dev
    );
    eprintln!(
        "forward 1D post-norm shape err: {:.3}",
        report.forward_1d_post_norm_shape_rel_err
    );

    assert!(
        report.passed,
        "rustino power-law spectrum checks failed: {:?}",
        report.failures
    );
}

#[test]
fn rustino_adjoint_flat_pre_norm() {
    if skip_without_data() {
        return;
    }
    use srtc_rs::adjoint::MultigroupData;
    use srtc_rs::mc3d::source::SourceSpectrum;
    use srtc_rs::physics::MaterialKind;
    use srtc_rs::validation::rustino_power_law::{
        max_rel_deviation_from_mean, run_adjoint_stratified_per_group, DEFAULT_FLAT_REL_TOL,
    };

    let data = std::path::Path::new("data/processed/jendl-5");
    let mg = MultigroupData::load(data).expect("mg");
    let al_m = mg.material(MaterialKind::Al.id()).expect("Al");
    let uniform = SourceSpectrum::uniform_groups(al_m, srtc_rs::mc3d::ParticleType::Rustino, None);
    let stub = data.join(".rustino_pl_test");
    let scores = run_adjoint_stratified_per_group(
        al_m,
        1.0,
        0.01,
        &uniform,
        500,
        17,
        &stub,
        srtc_rs::mc3d::ParticleType::Rustino,
    )
    .expect("adjoint stratified");
    let dev = max_rel_deviation_from_mean(&scores);
    eprintln!("adjoint stratified flatness: max rel dev = {dev:.3}");
    assert!(
        dev <= DEFAULT_FLAT_REL_TOL,
        "expected flat adjoint scores before source normalization, got max rel dev {dev:.3}"
    );
}

#[test]
fn rustino_adjoint_power_law_post_norm() {
    if skip_without_data() {
        return;
    }
    use srtc_rs::adjoint::MultigroupData;
    use srtc_rs::io::TransportGeometry;
    use srtc_rs::mc3d::source::SourceSpectrum;
    use srtc_rs::physics::MaterialKind;
    use srtc_rs::validation::rustino_power_law::{
        normalized_shape_max_rel_err, run_adjoint_stratified_per_group, PowerLawSpectrumConfig,
        DEFAULT_SHAPE_REL_TOL,
    };
    use srtc_rs::validation::shield2dose::slab_fluence_scale;

    let data = std::path::Path::new("data/processed/jendl-5");
    let spec = PowerLawSpectrumConfig::default();
    let mg = MultigroupData::load(data).expect("mg");
    let al_m = mg.material(MaterialKind::Al.id()).expect("Al");
    let scale = slab_fluence_scale(TransportGeometry::StraightAhead);
    let power = SourceSpectrum::from_power_law(
        al_m,
        spec.e_min_mev,
        spec.e_max_mev,
        spec.tabulation_points,
        spec.spectral_index,
        spec.amplitude,
        srtc_rs::mc3d::ParticleType::Rustino,
        None,
        scale,
    );
    let lo = al_m.hadron_base();
    let hi = lo + al_m.n_h();
    let expected = power.current[lo..hi].to_vec();
    let stub = data.join(".rustino_pl_test");
    let scores = run_adjoint_stratified_per_group(
        al_m,
        1.0,
        0.01,
        &power,
        500,
        23,
        &stub,
        srtc_rs::mc3d::ParticleType::Rustino,
    )
    .expect("adjoint power law");
    let err = normalized_shape_max_rel_err(&scores, &expected);
    eprintln!("adjoint power-law shape err: {err:.3}");
    assert!(
        err <= DEFAULT_SHAPE_REL_TOL,
        "adjoint post-norm shape err {err:.3} exceeds {DEFAULT_SHAPE_REL_TOL:.3}"
    );
}

#[test]
fn electron_power_law_spectrum_suite() {
    if skip_without_data() {
        return;
    }
    let data = std::path::Path::new("data/processed/jendl-5");
    let spec = srtc_rs::validation::rustino_power_law::PowerLawSpectrumConfig::default();
    let report = srtc_rs::validation::rustino_power_law::run_electron_power_law_checks(
        data, &spec, 1.0, 0.01, 400, 400, 77,
    )
    .expect("electron power-law checks");

    eprintln!(
        "electron adjoint pre-norm max rel dev: {:.3}",
        report.adjoint_pre_norm_max_rel_dev
    );
    eprintln!(
        "electron adjoint post-norm shape err: {:.3}",
        report.adjoint_post_norm_shape_rel_err
    );
    eprintln!(
        "electron forward 3D shape err: {:.3}",
        report.forward_3d_shape_rel_err
    );

    assert!(
        report.passed,
        "electron power-law spectrum checks failed: {:?}",
        report.failures
    );
}
