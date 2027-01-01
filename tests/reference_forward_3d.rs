//! Reference-curve regression: SRTC 3D forward cell tallies vs PHITS.
//!
//! The case is deliberately the simplest thing that exercises the whole chain
//! and nothing else — a monoenergetic **pencil beam** into an Al shell with a Si
//! sphere at the centre — so a disagreement is transport fidelity and not a
//! source-normalization or geometry artefact:
//!
//!   PHITS `[T-Track] mesh=reg unit=2`   ≡ MCNP **F4** cell flux
//!   PHITS `[T-Deposit] mesh=reg unit=1` ≡ MCNP **F6** cell dose
//!
//! Both are per source particle, which is the convention SRTC reports, so this
//! is a direct number-to-number check with no scale factor in between. The
//! closed-form gates in `forward_3d_normalization.rs` pin the normalization
//! itself; this test pins the *physics* against an external code.
//!
//! The PHITS outputs are committed under `tests/phits_fwd/forward3d/reference/`
//! (28 KB) — the test never invokes PHITS. Regenerate with:
//!
//! ```bash
//! python3 tests/phits_fwd/phits_forward3d_gen.py --out <dir>
//! source scripts/phits_env.sh && "$PHITS_SH" proton_100mev.inp
//! ```

#![cfg(feature = "geometry_3d")]

use std::path::Path;

const REFERENCE_DIR: &str = "tests/phits_fwd/forward3d/reference";
const DATA_DIR: &str = "data/processed/jendl-5";

fn ref_hist() -> usize {
    std::env::var("SRTC_REF_FWD3D_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(50_000)
}

/// `[T-Deposit] mesh=reg` data row: `num reg volume value rel_err`.
///
/// The volume-DEFINITION block earlier in the file has the same arity
/// (`1  10  4.1888E+00 # 10`), so a row is only accepted when all three
/// trailing fields are numeric — otherwise the `#` row matches first and the
/// whole parse fails.
fn parse_phits_deposit(path: &Path) -> Option<(f64, f64, f64)> {
    let text = std::fs::read_to_string(path).ok()?;
    for line in text.lines() {
        let f: Vec<&str> = line.split_whitespace().collect();
        if f.len() != 5 || f[0] != "1" || f[1] != "10" {
            continue;
        }
        if let (Ok(vol), Ok(val), Ok(err)) = (
            f[2].parse::<f64>(),
            f[3].parse::<f64>(),
            f[4].parse::<f64>(),
        ) {
            return Some((vol, val, err));
        }
    }
    None
}

/// `[T-Track] mesh=reg axis=eng unit=2` rows: `e_lo e_hi value rel_err`, a
/// DIFFERENTIAL flux, so integrate over the bin width to get 1/cm²/source.
fn parse_phits_track_integral(path: &Path) -> Option<f64> {
    let text = std::fs::read_to_string(path).ok()?;
    let mut total = 0.0;
    for line in text.lines() {
        let f: Vec<&str> = line.split_whitespace().collect();
        if f.len() != 4 {
            continue;
        }
        let (Ok(lo), Ok(hi), Ok(v)) = (
            f[0].parse::<f64>(),
            f[1].parse::<f64>(),
            f[2].parse::<f64>(),
        ) else {
            continue;
        };
        if hi > lo && v >= 0.0 {
            total += (hi - lo) * v;
        }
    }
    (total > 0.0).then_some(total)
}

/// Run the matched SRTC case, returning (flux [1/cm²/source], dose [MeV/g/source], density).
fn run_srtc() -> Option<(f64, f64, f64)> {
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;
    use srtc_rs::adjoint::MultigroupData;
    use srtc_rs::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
    use srtc_rs::mc3d::detector::{DetectorBank, VolumetricDetector};
    use srtc_rs::mc3d::forward_source::PencilBeamSource;
    use srtc_rs::mc3d::mgxs::{CrossSections, MultigroupXs};
    use srtc_rs::mc3d::workflow::WorkflowRunner;
    use srtc_rs::mc3d::{ParticleType, TransportMode};
    use srtc_rs::physics::PhysicsTables;

    let geometry =
        geometry::parse_geometry_file(&Path::new(REFERENCE_DIR).join("srtc_match.mcnp")).ok()?;
    let mg = MultigroupData::load(Path::new(DATA_DIR)).ok()?;
    let xs = MultigroupXs::for_coupled_all(&mg).ok()?;
    let stopping = PhysicsTables::load(Path::new(DATA_DIR)).ok();

    let n_groups = xs.n_groups();
    let mut det = VolumetricDetector::new(1, "si_sphere".to_string(), 0, n_groups);
    let v = geometry.region_volume(0, 200_000)?;
    let rho = geometry
        .regions
        .first()
        .map(|r| xs.material_density_g_cm3(r.material_id))?;
    det.region_volume = v.volume_cm3;
    det.region_mass = v.volume_cm3 * rho;

    let mut bank = DetectorBank::new();
    bank.volumetric_detectors.push(det);

    let histories = ref_hist();
    let config = TransportConfig {
        mode: TransportMode::Forward,
        workflow: WorkflowMode::PureForward,
        weight: WeightConfig {
            weight_diagnostics: false,
            ..WeightConfig::default()
        },
        n_histories: histories,
        output_path: "unused.h5".into(),
        geometry_path: "unused.mcnp".into(),
        xs_path: DATA_DIR.into(),
        source_path: DATA_DIR.into(),
        track_output: None,
        seed: None,
        forward_source: None,
        source_sampling: srtc_rs::io::HistorySamplingMode::Population,
        mesh_tallies: Vec::new(),
        charging: Default::default(),
        displacement_damage: Default::default(),
    };
    let mut runner = WorkflowRunner::new(config, geometry, Box::new(xs), stopping, bank);
    runner.forward_pencil_beam = Some(PencilBeamSource::new(
        geometry::DVec3::new(0.0, 0.0, -20.0),
        geometry::DVec3::Z,
        100.0,
        1.0,
        ParticleType::Proton,
    ));
    runner.particle_type = ParticleType::Proton;

    let mut rng = ChaCha8Rng::seed_from_u64(1);
    runner.run(&mut rng);

    let d = &runner.detectors.volumetric_detectors[0];
    let n = histories as f64;
    Some((
        d.flux.iter().sum::<f64>() / n,
        d.dose.iter().sum::<f64>() / n,
        rho,
    ))
}

fn skip_without_inputs() -> bool {
    if !Path::new(REFERENCE_DIR).join("deposit_si.out").is_file() {
        srtc_rs::testsupport::note_skip(&format!("PHITS reference missing under {REFERENCE_DIR}"));
        return true;
    }
    if !Path::new(DATA_DIR).join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("multigroup library ({DATA_DIR}) unavailable"));
        return true;
    }
    false
}

/// The scoring cell's volume must agree with PHITS's own before either tally
/// built on it means anything.
#[test]
fn scoring_cell_volume_matches_phits() {
    if skip_without_inputs() {
        return;
    }
    let (vol_phits, _, _) = parse_phits_deposit(&Path::new(REFERENCE_DIR).join("deposit_si.out"))
        .expect("parse PHITS deposit");
    let geometry = geometry::parse_geometry_file(&Path::new(REFERENCE_DIR).join("srtc_match.mcnp"))
        .expect("parse geometry");
    let v = geometry.region_volume(0, 200_000).expect("bounded region");
    let ratio = v.volume_cm3 / vol_phits;
    assert!(
        (ratio - 1.0).abs() < 0.01,
        "cell volume {} vs PHITS {vol_phits} (ratio {ratio:.4})",
        v.volume_cm3
    );
}

/// PHITS's own error is 0.04%. ±5% is what multigroup against continuous energy
/// may differ by.
#[test]
fn srtc_forward_cell_flux_matches_phits_proton_100mev() {
    if skip_without_inputs() {
        return;
    }
    let flux_phits = parse_phits_track_integral(&Path::new(REFERENCE_DIR).join("track_si.out"))
        .expect("parse PHITS track");
    let Some((flux_srtc, _, _)) = run_srtc() else {
        srtc_rs::testsupport::note_skip("could not build the SRTC case");
        return;
    };
    let ratio = flux_srtc / flux_phits;
    eprintln!("F4 cell flux SRTC/PHITS = {ratio:.4} ({flux_srtc:.4e} vs {flux_phits:.4e})");
    let (lo, hi) = srtc_rs::testsupport::record_comparison(
        "100 MeV proton beam, Si ball in an Al shell: cell flux / PHITS",
        flux_srtc,
        flux_phits,
        0.95,
        1.05,
    );
    assert!(
        (lo..=hi).contains(&ratio),
        "F4 cell flux ratio {ratio:.4} outside {lo:.4}-{hi:.4} \
         (SRTC {flux_srtc:.4e}, PHITS {flux_phits:.4e} 1/cm^2/source)"
    );
}

/// PHITS's own error is 0.04%; ±5% as for the flux.
///
/// PHITS `[T-Deposit] unit=1` is **MeV/cm³/source** while SRTC reports
/// MeV/g/source, so the comparison multiplies SRTC by the cell density — the
/// same density the transport multiplied by, read from the cross-section engine.
#[test]
fn srtc_forward_cell_dose_matches_phits_proton_100mev() {
    if skip_without_inputs() {
        return;
    }
    let (_, dose_phits, _) = parse_phits_deposit(&Path::new(REFERENCE_DIR).join("deposit_si.out"))
        .expect("parse PHITS deposit");
    let Some((_, dose_srtc_mev_g, rho)) = run_srtc() else {
        srtc_rs::testsupport::note_skip("could not build the SRTC case");
        return;
    };
    let dose_srtc = dose_srtc_mev_g * rho;
    let ratio = dose_srtc / dose_phits;
    eprintln!("F6 cell dose SRTC/PHITS = {ratio:.4} ({dose_srtc:.4e} vs {dose_phits:.4e})");
    let (lo, hi) = srtc_rs::testsupport::record_comparison(
        "100 MeV proton beam, Si ball in an Al shell: cell dose / PHITS",
        dose_srtc,
        dose_phits,
        0.95,
        1.05,
    );
    assert!(
        (lo..=hi).contains(&ratio),
        "F6 cell dose ratio {ratio:.4} outside {lo:.4}-{hi:.4} \
         (SRTC {dose_srtc:.4e}, PHITS {dose_phits:.4e} MeV/cm^3/source)"
    );
}
