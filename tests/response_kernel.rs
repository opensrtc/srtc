//! The response kernel must reproduce the transport it replaces.
//!
//! The kernel exists so a spectrum can be folded instead of transported: SPAR
//! evaluates an orbit at 100 000+ points, and re-running transport per point is
//! days of work for an answer that is a matrix multiply. That trade is only
//! worth anything if the matrix and the direct run agree, so this is the gate.
//!
//! Two properties are being asserted, and they fail differently:
//!
//! * **Fold-back.** Folding the source the matrix was built from must give the
//!   dose and the proton spectrum a direct run gives. This catches a
//!   normalisation slip -- the columns are divided by their bin's flux
//!   integral, and getting that backwards scales the answer by the spectrum
//!   rather than removing it.
//! * **Independence of the build spectrum.** The columns do not move when the
//!   source is scaled, and the matrix answers for a spectrum it was not built
//!   from.
//!
//! The heavy-ion half is deterministic and asserted to round-off in
//! `src/raytrace/deterministic.rs`; only the proton half needs statistics.
//!
//! Histories default to a CI-sized count; raise with `SRTC_KERNEL_HIST`.

use std::collections::HashMap;
use std::path::Path;

use srtc_rs::io::{
    GeometryConfig, HistorySamplingMode, PhysicsConfig, ScoringConfig, SimulationConfig,
    SourceConfig, TransportConfig, TransportGeometry,
};
use srtc_rs::physics::{MaterialKind, ParticleKind};
use srtc_rs::transport::{ProtonResponse, RunRequest, TransportEngine};

/// The physics library these tests read: `SRTC_DATA_DIR` when set (CI points it
/// at the evaluated data/processed/jendl-5 build), else the `data/processed` root
/// that `cargo build` writes locally. CI sets SRTC_SKIP_DATA_BUILD=1, so that
/// root never exists on a runner and a hardcoded root made these tests skip --
/// which SRTC_REQUIRE_DATA turns into a failure.
fn data_dir() -> &'static str {
    static DIR: std::sync::OnceLock<String> = std::sync::OnceLock::new();
    DIR.get_or_init(|| std::env::var("SRTC_DATA_DIR").unwrap_or_else(|_| "data/processed".into()))
}
const SPECTRUM: &str = "test_spectrums/350kmx350kmx53deg_proton_0gcm2.csv";
const SEED: u64 = 7;

fn histories() -> u64 {
    std::env::var("SRTC_KERNEL_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(4_000)
}

fn prerequisites_present() -> bool {
    if !Path::new(data_dir()).join("em_stopping.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("physics libraries ({}) unavailable", data_dir()));
        return false;
    }
    if !Path::new(SPECTRUM).is_file() {
        srtc_rs::testsupport::note_skip(&format!("source spectrum ({SPECTRUM}) unavailable"));
        return false;
    }
    true
}

fn engine() -> TransportEngine {
    engine_from(SPECTRUM)
}

fn engine_from(spectrum_csv: &str) -> TransportEngine {
    let config = SimulationConfig {
        source: SourceConfig {
            particle: ParticleKind::Proton,
            spectrum_csv: spectrum_csv.to_string(),
            spectrum_unit: "per_day_cm2_mev".to_string(),
            spectrum_form: "differential".to_string(),
            spectrum_interpolation: "log_linear".to_string(),
            inline_spectrum: Vec::new(),
            spectra: Vec::new(),
        },
        geometry: GeometryConfig {
            shield_material: MaterialKind::Al,
            detector_material: MaterialKind::Si,
            detector_thickness_cm: 0.01,
            layers: Vec::new(),
            material_densities: HashMap::new(),
            detector_material_name: "SI".to_string(),
        },
        scoring: ScoringConfig {
            detector_area_cm2: 1.0,
            detector_mass_kg: None,
            ..Default::default()
        },
        physics: PhysicsConfig {
            data_dir: data_dir().to_string(),
            provider: "sample".to_string(),
            stopping_mode: "total".to_string(),
            allow_effective_charge_scaling: false,
        },
        transport: TransportConfig {
            min_energy_mev: 0.1,
            geometry: TransportGeometry::StraightAhead,
            ..TransportConfig::default()
        },
        energy_groups: Default::default(),
        raytrace: None,
        raytrace_curves: Default::default(),
        raytrace_spectra: Default::default(),
        mcnp_geometry: None,
    };
    TransportEngine::new(config).expect("building the transport engine")
}

fn direct_dose(engine: &TransportEngine, depth_g_cm2: f64) -> (f64, f64) {
    let result = engine
        .run(RunRequest::new(
            depth_g_cm2,
            histories(),
            HistorySamplingMode::FixedPerBin,
            SEED,
        ))
        .expect("direct run");
    (result.dose_rad_day, result.dose_std_dev_rad.unwrap_or(0.0))
}

fn response(engine: &TransportEngine, depth_g_cm2: f64) -> ProtonResponse {
    engine
        .proton_response(depth_g_cm2, histories(), SEED)
        .expect("response matrix")
}

#[test]
fn folding_the_source_back_reproduces_the_direct_run() {
    if !prerequisites_present() {
        return;
    }
    let engine = engine();

    for depth in [0.0, 1.0, 5.0] {
        let kernel = response(&engine, depth);
        let folded = kernel.fold_dose(&kernel.source_bin_integral);
        let (direct, direct_sd) = direct_dose(&engine, depth);

        assert!(direct > 0.0, "{depth} g/cm2: the direct run scored nothing");

        // Both runs now seed each history from its flat index, so the matrix
        // transports the very histories the direct run does and the fold-back is
        // an identity, not a statistical comparison: measured |folded/direct − 1|
        // ≤ 2e-15 at 0, 1 and 5 g/cm² over four seeds (2026-11-28), against a
        // direct-run RSD of 0.5–0.6%. The old max(5%, 4σ) budget was written for
        // independent streams and would pass a normalisation slip of a few
        // percent; 1e-9 leaves only float summation order. `direct_sd` stays in
        // the message as the scale a statistical difference would have.
        let tolerance = 1e-9 * direct;
        assert!(
            (folded - direct).abs() <= tolerance,
            "{depth} g/cm2: folded {folded:e} rad/day, direct {direct:e} \
             (+/- {direct_sd:e}), tolerance {tolerance:e}"
        );
    }
}

/// A matrix built from one spectrum answers for another: fold a spectrum harder
/// by √E through it and compare with transporting that spectrum. Same seeds, so
/// what is left is the two spectra's different shape inside a source bin.
#[test]
fn a_matrix_built_from_one_spectrum_answers_for_another() {
    if !prerequisites_present() {
        return;
    }
    let dir = tempfile::tempdir().expect("tempdir");
    let harder = dir.path().join("harder.csv");
    let text = std::fs::read_to_string(SPECTRUM).expect("source spectrum");
    let mut out = String::new();
    for line in text.lines() {
        let mut cells = line.splitn(2, ',');
        let (e, f) = (cells.next().unwrap_or(""), cells.next().unwrap_or(""));
        match (e.trim().parse::<f64>(), f.trim().parse::<f64>()) {
            (Ok(e), Ok(f)) => out.push_str(&format!("{e},{:e}\n", f * (e / 10.0).sqrt())),
            _ => out.push_str(&format!("{line}\n")),
        }
    }
    std::fs::write(&harder, out).expect("write spectrum");

    let base = response(&engine(), 1.0);
    let other = engine_from(harder.to_str().expect("utf-8 path"));
    let source = response(&other, 1.0).source_bin_integral;
    assert_eq!(source.len(), base.source_bin_integral.len());
    let folded = base.fold_dose(&source);
    let (direct, sd) = direct_dose(&other, 1.0);
    let own = base.fold_dose(&base.source_bin_integral);
    eprintln!(
        "harder spectrum, 1 g/cm2: folded {folded:.4e}, direct {direct:.4e} (+/- {sd:.1e}), ratio {:.4}; the build spectrum's dose {own:.4e}",
        folded / direct
    );
    let (lo, hi) = srtc_rs::testsupport::record_comparison(
        "harder proton spectrum, 1 g/cm2 Al: folded dose / transported dose",
        folded,
        direct,
        0.98,
        1.02,
    );
    assert!(
        (lo..=hi).contains(&(folded / direct)),
        "fold {folded:e} vs transport {direct:e} of a spectrum the matrix was not built from: \
         ratio outside [{lo}, {hi}]"
    );
    assert!(
        (own / direct - 1.0).abs() > 0.2,
        "the two spectra give the same dose, so nothing was tested"
    );
}

/// The transmitted proton spectrum folded back is the direct run's, bin by bin.
#[test]
fn folding_the_source_back_reproduces_the_transmitted_spectrum() {
    if !prerequisites_present() {
        return;
    }
    let engine = engine();
    let kernel = response(&engine, 1.0);
    let folded = kernel.fold_proton_spectrum(&kernel.source_bin_integral);
    let direct: Vec<(f64, f64, f64)> = engine
        .run(RunRequest::new(
            1.0,
            histories(),
            HistorySamplingMode::FixedPerBin,
            SEED,
        ))
        .expect("direct run")
        .spectrum_rows
        .iter()
        .filter(|r| r.particle == Some(ParticleKind::Proton) && !r.hi_secondary)
        .map(|r| (r.bin_low_mev, r.bin_high_mev, r.weighted_counts))
        .collect();
    assert_eq!(folded.len(), direct.len());
    let total: f64 = direct.iter().map(|d| d.2).sum();
    assert!(total > 0.0, "no protons transmitted");
    for (i, (f, (lo, hi, d))) in folded.iter().zip(&direct).enumerate() {
        assert!(
            (kernel.energy_out_edges_mev[i] - lo).abs() <= 1e-12 * lo.abs()
                && (f - d).abs() <= 1e-9 * total,
            "{lo}-{hi} MeV: folded {f:e}, direct {d:e}"
        );
    }
}

#[test]
fn the_columns_are_a_response_and_not_this_spectrums_answer() {
    if !prerequisites_present() {
        return;
    }
    // A column is per unit source flux, so it must not scale with the flux the
    // matrix happened to be built from. Build it again from the same spectrum
    // tripled: every bin integral must triple and every column must stay put.
    // Sampling is fixed per bin and seeded per history, and tripling leaves the
    // in-bin shape alone, so the columns must agree to round-off. A column
    // that tripled too means the bin integral is not being divided out and the
    // matrix is only valid for one spectrum.
    let dir = tempfile::tempdir().expect("tempdir");
    let tripled = dir.path().join("tripled.csv");
    let text = std::fs::read_to_string(SPECTRUM).expect("source spectrum");
    let mut out = String::new();
    for (i, line) in text.lines().enumerate() {
        let mut cells = line.splitn(2, ',');
        let (e, f) = (cells.next().unwrap_or(""), cells.next().unwrap_or(""));
        match f.trim().parse::<f64>() {
            Ok(v) if i > 0 => out.push_str(&format!("{e},{:e}\n", 3.0 * v)),
            _ => out.push_str(&format!("{line}\n")),
        }
    }
    std::fs::write(&tripled, out).expect("write tripled spectrum");

    let base = response(&engine(), 1.0);
    let three = response(&engine_from(tripled.to_str().expect("utf-8 path")), 1.0);
    assert_eq!(base.dose_si_rad_day.len(), three.dose_si_rad_day.len());
    let mut compared = 0;
    for (i, ((&s1, &s3), (&d1, &d3))) in base
        .source_bin_integral
        .iter()
        .zip(&three.source_bin_integral)
        .zip(base.dose_si_rad_day.iter().zip(&three.dose_si_rad_day))
        .enumerate()
    {
        assert!(
            (s3 - 3.0 * s1).abs() <= 1e-9 * s3.abs().max(1e-300),
            "bin {i}: source integral {s1:e} became {s3:e}, not tripled"
        );
        assert!(
            (d3 - d1).abs() <= 1e-9 * d1.abs().max(d3.abs()),
            "bin {i}: column {d1:e} became {d3:e} when the source tripled — the \
             column carries the build spectrum's flux"
        );
        if d1 > 0.0 {
            compared += 1;
        }
    }
    assert!(compared > 4, "only {compared} nonzero columns compared");
}

#[test]
fn more_shielding_lowers_the_folded_dose() {
    if !prerequisites_present() {
        return;
    }
    let engine = engine();
    let shallow = response(&engine, 1.0);
    let deep = response(&engine, 10.0);
    let a = shallow.fold_dose(&shallow.source_bin_integral);
    let b = deep.fold_dose(&deep.source_bin_integral);
    assert!(b < a, "10 g/cm2 folded to {b:e}, 1 g/cm2 to {a:e}");
}

#[test]
fn the_matrix_reports_how_well_sampled_each_column_is() {
    if !prerequisites_present() {
        return;
    }
    let kernel = response(&engine(), 1.0);
    assert_eq!(kernel.rel_error.len(), kernel.dose_si_rad_day.len());
    assert_eq!(
        kernel.source_bin_integral.len(),
        kernel.dose_si_rad_day.len()
    );
    assert_eq!(kernel.energy_in_mev.len(), kernel.dose_si_rad_day.len());
    assert_eq!(
        kernel.energy_in_edges_mev.len(),
        kernel.energy_in_mev.len() + 1
    );
    for (i, &e) in kernel.rel_error.iter().enumerate() {
        assert!(e.is_finite() && e >= 0.0, "bin {i}: rel_error {e}");
    }
    // a scoring column must carry a real error bar, not a placeholder zero
    let scoring = kernel
        .dose_si_rad_day
        .iter()
        .zip(&kernel.rel_error)
        .filter(|(d, _)| **d > 0.0)
        .count();
    let with_error = kernel
        .dose_si_rad_day
        .iter()
        .zip(&kernel.rel_error)
        .filter(|(d, e)| **d > 0.0 && **e > 0.0)
        .count();
    assert!(
        with_error * 2 >= scoring,
        "only {with_error} of {scoring} scoring columns carry an error"
    );
}

#[test]
fn every_row_of_the_matrix_is_the_width_of_the_output_axis() {
    if !prerequisites_present() {
        return;
    }
    let kernel = response(&engine(), 1.0);
    let n_out = kernel.energy_out_edges_mev.len().saturating_sub(1);
    assert!(n_out > 0, "no output axis");
    for (i, row) in kernel.proton.iter().enumerate() {
        assert_eq!(row.len(), n_out, "proton row {i}");
    }
    for (i, row) in kernel.neutron.iter().enumerate() {
        assert_eq!(row.len(), n_out, "neutron row {i}");
    }
    let transmitted: f64 = kernel
        .fold_proton_spectrum(&kernel.source_bin_integral)
        .iter()
        .sum();
    assert!(transmitted > 0.0, "the matrix transmitted no protons");
}

/// The file has to survive the trip to disk and back, because the consumer is
/// numpy on the other side of an HDF5 read and never sees the Rust structs.
#[test]
fn exporting_and_reading_back_preserves_the_fold() {
    if !prerequisites_present() {
        return;
    }
    let engine = engine();
    let depths = [0.0, 1.0, 5.0];
    let kernel = srtc_rs::kernel::build(
        srtc_rs::kernel::KernelInputs {
            depths_g_cm2: &depths,
            shield_material: "AL".to_string(),
            detector_material: "SI".to_string(),
            histories_per_bin: histories(),
            seed: SEED,
            ion_min_energy_mev_per_nucleon: 10.0,
            command: "cargo test".to_string(),
        },
        Some(&engine),
        None,
    )
    .expect("building the kernel");

    let dir = std::env::temp_dir().join(format!("srtc-kernel-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("temp dir");
    let path = dir.join("kernel.h5");
    kernel.write_hdf5(&path).expect("writing the kernel");

    let expected = kernel.fold_reference_proton_dose();

    let file = hdf5::File::open(&path).expect("reopening the kernel");
    let depth_axis: Vec<f64> = file
        .dataset("axes/depth_g_cm2")
        .unwrap()
        .read_raw()
        .unwrap();
    let dose = file.dataset("proton/dose_si_rad_day").unwrap();
    let source: Vec<f64> = file
        .dataset("proton/reference_source")
        .unwrap()
        .read_raw()
        .unwrap();
    let shape = dose.shape();
    let flat: Vec<f64> = dose.read_raw().unwrap();

    assert_eq!(depth_axis.len(), depths.len());
    assert_eq!(shape, vec![depths.len(), source.len()]);

    // fold exactly as a consumer would: dose[d] = sum_i K[d][i] * S[i]
    for (d, want) in expected.iter().enumerate() {
        let got: f64 = (0..source.len())
            .map(|i| flat[d * source.len() + i] * source[i])
            .sum();
        assert!(
            (got - want).abs() <= 1e-12 * want.abs().max(1e-30),
            "depth {}: read back {got:e}, in memory {want:e}",
            depth_axis[d]
        );
    }

    // the response matrix survives too, and its rows line up with the axes
    let response = file.dataset("proton/response").unwrap();
    let out_edges: Vec<f64> = file
        .dataset("axes/proton_energy_out_edges_mev")
        .unwrap()
        .read_raw()
        .unwrap();
    assert_eq!(
        response.shape(),
        vec![depths.len(), source.len(), out_edges.len() - 1]
    );

    // provenance a reader needs in order to know what it is holding
    for attr in [
        "srtc_version",
        "shield_material",
        "detector_material",
        "assumptions",
    ] {
        assert!(file.attr(attr).is_ok(), "missing attribute {attr}");
    }

    std::fs::remove_dir_all(&dir).ok();
}
