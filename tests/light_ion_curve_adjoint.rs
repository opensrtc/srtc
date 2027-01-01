//! Light ions in the 3D ADJOINT go through the 1D-curve sector path
//! (`mc3d::light_ion_curve`), not 3D transport. Fast gates:
//!
//! * an adjoint run with an alpha environment carries NO light-ion groups in
//!   its adjoint source or births, and reports the curve dose, flagged;
//! * the curve is in the adjoint's own normalization (rad per the spectrum's
//!   time unit), pinned at zero shielding against Σ_g J_g·R_g·conv — what the
//!   adjoint returns for an unshielded detector in the same environment.

#![cfg(feature = "geometry_3d")]

use std::path::Path;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::io::SpectrumPoint;
use srtc_rs::mc3d::light_ion_curve as lic;
use srtc_rs::mc3d::source::SourceSpectrum;
use srtc_rs::mc3d::ParticleType;
use srtc_rs::physics::{MaterialKind, PhysicsTables};

const DATA: &str = "data/processed/jendl-5";

fn libraries() -> Option<(MultigroupData, PhysicsTables)> {
    let dir = Path::new(DATA);
    if !dir.join("multigroup_coupled.h5").is_file() || !dir.join("em_stopping.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("physics libraries ({DATA}) unavailable"));
        return None;
    }
    let mg = MultigroupData::load(dir).expect("multigroup");
    if !mg.materials[0].has_helium() {
        srtc_rs::testsupport::note_skip("multigroup library has no helium blocks (schema 1)");
        return None;
    }
    let tables = PhysicsTables::load(dir).expect("pointwise tables");
    Some((mg, tables))
}

fn curve_path_on() -> bool {
    if lic::adjoint_transports_light_ions() {
        srtc_rs::testsupport::note_skip("SRTC_ADJ_LIGHT_IONS_3D=1: curve path disabled");
        return false;
    }
    true
}

/// A narrow line at `e0` [MeV] with zero ends, unit integral.
fn line(e0: f64) -> Vec<SpectrumPoint> {
    let w = 5.0e-3 * e0;
    let phi = 1.0 / (2.0 * w);
    vec![
        SpectrumPoint {
            energy_mev: (e0 - w) * (1.0 - 1e-9),
            value: 0.0,
        },
        SpectrumPoint {
            energy_mev: e0 - w,
            value: phi,
        },
        SpectrumPoint {
            energy_mev: e0 + w,
            value: phi,
        },
        SpectrumPoint {
            energy_mev: (e0 + w) * (1.0 + 1e-9),
            value: 0.0,
        },
    ]
}

/// The adjoint source the merged-environment routes build — proton + alpha
/// fluences in one coupled vector — loses exactly its light-ion blocks, and a
/// light-ion source gets no per-species adjoint passes.
#[test]
fn adjoint_source_keeps_no_light_ion_groups() {
    use srtc_rs::mc3d::adjoint_species::adjoint_passes_for;
    let Some((mg, _)) = libraries() else {
        return;
    };
    if !curve_path_on() {
        return;
    }
    let m = mg.material(MaterialKind::Al.id()).expect("Al");
    let band = line(200.0);
    let mut src = SourceSpectrum::from_irene_fluence(m, &band, ParticleType::Proton, Some(0), 1.0);
    let p_before: f64 = src.current[m.hadron_base()..m.neutron_base()].iter().sum();
    src.add_species(m, &band, ParticleType::Alpha, 1.0);
    let li = lic::light_ion_groups(m);
    assert!(src.current[li.clone()].iter().sum::<f64>() > 0.0);
    let removed = lic::strip_light_ion_groups(m, &mut src.current);
    assert!(removed > 0.0);
    assert_eq!(src.current[li].iter().sum::<f64>(), 0.0);
    let p_after: f64 = src.current[m.hadron_base()..m.neutron_base()].iter().sum();
    assert_eq!(
        p_before, p_after,
        "the proton environment must be untouched"
    );
    for p in [
        ParticleType::Alpha,
        ParticleType::He3,
        ParticleType::Deuteron,
        ParticleType::Triton,
    ] {
        assert!(
            adjoint_passes_for(p).is_empty(),
            "{p} still has adjoint passes"
        );
    }
    assert!(!adjoint_passes_for(ParticleType::Proton).is_empty());
}

/// Units: the 1D curve at (nearly) zero shielding equals what the 3D adjoint
/// returns for an unshielded thin detector in the same environment,
/// Σ_g J_g·R_g·conv (J from `from_irene_fluence`, R the thin-detector
/// response, conv = MeV/g → rad). No conversion factor between the two.
/// (Measured 2026-11-29 in the first draft with a ±0.5% line instead of a
/// band: the curve read Φ·S exactly, but the multigroup integral held only
/// 0.60 of the line — a quadrature artifact of the narrow line, not units.)
#[test]
fn curve_is_in_the_adjoint_normalization() {
    let Some((mg, tables)) = libraries() else {
        return;
    };
    let m = mg.material(MaterialKind::Al.id()).expect("Al");
    let areal = 1.0e-3;
    // Flat 200-800 MeV alpha band (50-200 MeV/n: ~0 loss in 0.01 g/cm² Al).
    // Broad, so the multigroup integral of the fluence is exact to ~1% (a
    // ±0.5% line lands only partly in the group mesh's quadrature).
    let fluence = vec![
        SpectrumPoint {
            energy_mev: 200.0 * (1.0 - 1e-9),
            value: 0.0,
        },
        SpectrumPoint {
            energy_mev: 200.0,
            value: 1.0,
        },
        SpectrumPoint {
            energy_mev: 800.0,
            value: 1.0,
        },
        SpectrumPoint {
            energy_mev: 800.0 * (1.0 + 1e-9),
            value: 0.0,
        },
    ];
    let settings = lic::CurveSettings {
        histories_per_bin: 4_000,
        depths_g_cm2: vec![0.01, 0.02],
        ..lic::CurveSettings::default()
    };
    let curve = lic::compute_curve(
        &lic::LightIonSource {
            particle: ParticleType::Alpha,
            fluence: fluence.clone(),
        },
        Path::new(DATA),
        MaterialKind::Si,
        areal,
        &settings,
        5,
    )
    .expect("curve");
    let d1 = curve.curve.dose_at(0.01);

    let j = SourceSpectrum::from_irene_fluence(m, &fluence, ParticleType::Alpha, None, 1.0);
    let r = MultigroupData::detector_response(m, &tables, MaterialKind::Si, areal);
    let conv = srtc_rs::MEV_TO_J * 1.0e3 * srtc_rs::J_PER_KG_TO_RAD;
    let adj0: f64 = j.current.iter().zip(&r).map(|(a, b)| a * b).sum::<f64>() * conv;
    // The group integration must hold the fluence itself (∫φ dE = 600).
    let j_tot: f64 = j.current.iter().sum();
    assert!(
        (j_tot / 600.0 - 1.0).abs() < 0.02,
        "Σ J_g = {j_tot}, ∫φ dE = 600"
    );
    // Measured 2026-11-29: 0.9993.
    let ratio = d1 / adj0;
    eprintln!(
        "200-800 MeV alpha, 0.01 g/cm² Al: 1D curve {d1:.4e}, Σ J·R·conv {adj0:.4e}, {ratio:.4}"
    );
    assert!(adj0 > 0.0 && d1 > 0.0);
    let (lo, hi) = srtc_rs::testsupport::record_comparison(
        "200-800 MeV alphas, 0.01 g/cm2 Al: 1D curve dose / unshielded adjoint fold",
        d1,
        adj0,
        0.95,
        1.05,
    );
    assert!(
        (lo..=hi).contains(&ratio),
        "curve / adjoint normalization {ratio} outside [{lo}, {hi}]: the curve is not in the \
         adjoint's units"
    );
}

/// End to end through `srtc mc3d`: an adjoint run with a proton environment
/// and an alpha `[[forward_source.extra]]` scores no adjoint history in a
/// light-ion birth group, and reports the alpha dose by the curve path,
/// flagged `light_ion_method = "1d_curve_sector"`, inside the detector dose
/// and the `dose_by_species` alpha column.
#[test]
fn srtc_mc3d_adjoint_reports_the_curve_dose_for_an_alpha_extra() {
    let Some((mg, _)) = libraries() else {
        return;
    };
    if !curve_path_on() {
        return;
    }
    let m = mg.material(MaterialKind::Al.id()).expect("Al");
    let root = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let lib = root.join(DATA);
    let dir = std::env::temp_dir().join(format!("srtc_lic_adj_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(
        dir.join("g.mcnp"),
        "1 SO 1.0\n2 SO 1.1\n3 SO 2.0\n\
         10 0 -1 imp=1.0\n20 182 -2.6989 1 -2 imp=1.0\n25 0 2 -3 imp=1.0\n30 0 3 imp=0.0\n\
         FC1 TYPE POINT 0 0 0\n",
    )
    .unwrap();
    std::fs::write(
        dir.join("p.csv"),
        "energy_mev,value\n50,1e6\n100,5e5\n200,1e5\n",
    )
    .unwrap();
    std::fs::write(
        dir.join("a.csv"),
        "energy_mev,value\n50,1e5\n200,5e4\n800,1e4\n",
    )
    .unwrap();
    let cfg = dir.join("c.toml");
    std::fs::write(
        &cfg,
        format!(
            "mode = \"adjoint\"\nworkflow = \"pure_adjoint\"\nn_histories = 200\n\
             output_path = \"{d}/o.h5\"\ngeometry_path = \"{d}/g.mcnp\"\n\
             xs_path = \"{lib}\"\nsource_path = \"{lib}\"\n\
             [forward_source]\nregion_id = 2\nparticle = \"proton\"\nfluence_file = \"{d}/p.csv\"\n\
             [[forward_source.extra]]\nparticle = \"alpha\"\nfluence_file = \"{d}/a.csv\"\n\
             [weight]\nregion_importances = [1.0, 1.0, 1.0, 0.0]\n\
             detector_response_material = \"silicon\"\nweight_diagnostics = false\n",
            d = dir.display(),
            lib = lib.display(),
        ),
    )
    .unwrap();
    let tally = dir.join("tally.json");
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_srtc"))
        .args([
            "mc3d",
            "--allow-stale-data",
            "--seed",
            "3",
            "--jobs",
            "8",
            "--config",
        ])
        .arg(&cfg)
        .arg("--tally-output")
        .arg(&tally)
        .env("SRTC_LIGHT_ION_CURVE_HISTORIES", "100")
        .env("SRTC_LIGHT_ION_CURVE_PER_DECADE", "2")
        .env("SRTC_LIGHT_ION_CURVE_RAYS", "64")
        .output()
        .expect("run srtc mc3d");
    let stdout = String::from_utf8_lossy(&out.stdout);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        out.status.success(),
        "srtc mc3d failed:\n{stdout}\n{stderr}"
    );
    assert!(stdout.contains("light_ion_method"), "{stdout}");

    let v: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&tally).unwrap()).unwrap();
    assert_eq!(v["light_ion_method"], lic::METHOD);
    let det = &v["detectors"][0];
    assert_eq!(det["light_ion_method"], lic::METHOD);
    let alpha = det["light_ion_dose"]["by_species"]["alpha"]
        .as_f64()
        .expect("alpha curve dose");
    assert!(alpha > 0.0, "alpha curve dose {alpha}");
    let dose = det["dose"].as_f64().expect("dose");
    assert!(dose >= alpha, "total {dose} must include the alpha {alpha}");
    let col = v["dose_by_species"]["alpha"]
        .as_f64()
        .expect("alpha column");
    assert!(
        (col - alpha).abs() <= 1e-12 * alpha.max(1.0),
        "{col} vs {alpha}"
    );

    // No adjoint history was born (and so scored) in a light-ion group.
    let spec: Vec<f64> = v["adjoint_spectrum"]
        .as_array()
        .expect("adjoint_spectrum")
        .iter()
        .map(|x| x.as_f64().unwrap_or(0.0))
        .collect();
    let li = lic::light_ion_groups(m);
    let li_sum: f64 = spec[li.start.min(spec.len())..li.end.min(spec.len())]
        .iter()
        .map(|x| x.abs())
        .sum();
    assert_eq!(li_sum, 0.0, "adjoint scores in light-ion birth groups");
    let _ = std::fs::remove_dir_all(&dir);
}
