//! Reference-curve regression: SRTC **3D multigroup forward** AE9 electron dose
//! in Fe solid spheres vs the committed Geant4 forward dose-depth curves.
//!
//! `reference_fe_w_dose_depth` gates the 3D *adjoint* in these spheres; until
//! this file the forward leg was only ever read off the ignored
//! `sphere_forward_electron_probe::ae9_material_sphere_forward_and_adjoint`
//! probe, and the `docs/VALIDATION.md` row it produced went stale when the
//! 2026-11-28 forward e/γ fixes (CSD-loss electron step dose, γ→e production
//! at the full rate, photon E−E′ no longer double-counted) moved the Al sphere
//! 5–15%. This runs the same harness (`solid_si_sphere_forward_material_mm`,
//! same unscaled IRENE fluence, same `FixedPerBin` sampling, MC-transported
//! shell with the Al-only exit correction off) at the shallow, electron-carried
//! Fe points where the Geant4 rows are tight (±1% / ±5%).
//!
//! **Geometry convention: SOLID.** Like the Geant4 `sphere_dose` default "solid"
//! geometry these rows come from, `mm` is the OUTER sphere radius R and the Si
//! detector ball (radius max(0.1 mm, R/10)) is embedded inside it, so it sits
//! behind R − r_det of shield. That is the same detector the reference scored,
//! so the comparison is like for like (a shell detector behind exactly R would
//! read ~0.75× lower at these depths; see `docs/VALIDATION.md`).
//!
//! W 0.5 mm (~1.17 at 200k/bin, but ±8% per run at 10k/bin and twice Fe's cost)
//! and the deep points (Fe 2 / 5 / 10 mm, W 1–5 mm: bremsstrahlung-carried,
//! minutes at usable statistics, Geant4 rows ±13–35%) stay in the probe
//! `sphere_forward_electron_probe::ae9_material_sphere_forward_and_adjoint`.
//! ~2 min on 4 cores.
//!
//! Overrides: `SRTC_REF_FWD_FEW_HIST` (histories per spectrum bin, default
//! 10 000 at 0.5 mm, 60 000 at 1 mm), `SRTC_REF_FWD_FEW_SEED` (default 1). Worker count is
//! `SRTC_SPHERE_FWD_JOBS`; when unset this test uses every available core.
#![cfg(feature = "geometry_3d")]

use std::path::Path;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::io::HistorySamplingMode;
use srtc_rs::mc3d::spherical_forward_run::solid_si_sphere_forward_material_mm;
use srtc_rs::mc3d::ParticleType;
use srtc_rs::physics::{MaterialKind, PhysicsTables};
use srtc_rs::validation::shield2dose::parse_irene_fluence;

const REF_DIR: &str = "geant4/sphere_dose/reference/fe_w_curves";
const AE9_FLUENCE: &str =
    "test_spectrums/350x350x53_export/350x350x53.AE9.output_mean_fluenceIntv.txt";
const DATA_DIR: &str = "data/processed/jendl-5";

/// Histories per spectrum bin: the row's own count unless overridden.
fn hist_per_bin(default: usize) -> usize {
    std::env::var("SRTC_REF_FWD_FEW_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(default)
}

fn seed() -> u64 {
    std::env::var("SRTC_REF_FWD_FEW_SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1)
}

/// Geant4 dose (rad/day) at sphere radius `mm` from a committed curve.
fn geant4_rad_day(file: &str, mm: f64) -> Option<f64> {
    let text = std::fs::read_to_string(Path::new(REF_DIR).join(file)).ok()?;
    text.lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with("particle,"))
        .map(|l| l.split(',').collect::<Vec<_>>())
        .filter(|f| f.len() >= 3)
        .find(|f| f[1].parse::<f64>().is_ok_and(|r| (r - mm).abs() < 1e-6))
        .and_then(|f| f[2].parse().ok())
        .filter(|&d: &f64| d > 0.0)
}

struct Band {
    material: MaterialKind,
    file: &'static str,
    mm: f64,
    hist: usize,
    lo: f64,
    hi: f64,
}

/// Bands: mean ± max(4σ, 5%) of SRTC/Geant4 over seeds 1–4 at the default
/// 10 000 histories per bin and `SRTC_SPHERE_FWD_JOBS=4` (the worker count
/// changes the sample), with σ the larger of the seed-to-seed spread and the
/// per-run standard error. Measured 2026-11-28 on main@9362b5e (after the
/// forward e/γ fixes f534c5c and the conversion-daughter roulette d61490f):
/// Fe 0.5 mm 0.996 / 0.994 / 0.994 / 1.020 (mean 1.001, per-run σ 0.022);
/// Fe 1 mm 0.981 / 0.941 / 1.012 / 0.864 (mean 0.950, σ 0.064). At 200 000
/// per bin the same points read 0.980 ± 0.004 and 1.007 ± 0.015.
///
/// 2026-12-31: the 1 mm row runs 60 000 a bin (at 10 000 its band was
/// 0.694–1.205): 1.035 / 0.993 / 1.023 over seeds 1–3, band ± 4σ and the
/// reference's own error. See
/// `docs/VALIDATION.md` and `docs/ELECTRON_ADJOINT_CHMS_LOG.md` (M15).
const BANDS: &[Band] = &[
    Band {
        material: MaterialKind::Iron,
        file: "ae9_electron_fe.csv",
        mm: 0.5,
        hist: 10_000,
        lo: 0.913,
        hi: 1.089,
    },
    Band {
        material: MaterialKind::Iron,
        file: "ae9_electron_fe.csv",
        mm: 1.0,
        hist: 60_000,
        lo: 0.91,
        hi: 1.11,
    },
];

#[test]
fn srtc_3d_forward_ae9_electron_fe_vs_geant4() {
    let data = Path::new(DATA_DIR);
    if !data.join("multigroup_coupled.h5").is_file()
        || !Path::new(AE9_FLUENCE).is_file()
        || !Path::new(REF_DIR).is_dir()
    {
        srtc_rs::testsupport::note_skip(
            "multigroup data, AE9 export or Fe/W reference unavailable",
        );
        return;
    }
    // The harness's analytic exit correction is aluminium-specific; a Fe/W shell
    // must be MC-transported (the probe the bands were measured with sets this too).
    std::env::set_var("SRTC_SPHERE_NO_EXIT_CORR", "1");
    if std::env::var("SRTC_SPHERE_FWD_JOBS").is_err() {
        let n = std::thread::available_parallelism().map_or(1, |n| n.get());
        std::env::set_var("SRTC_SPHERE_FWD_JOBS", n.to_string());
    }
    let mg = MultigroupData::load(data).expect("multigroup library");
    let tables = PhysicsTables::load(data).expect("physics tables");
    let fluence = parse_irene_fluence(Path::new(AE9_FLUENCE)).expect("AE9 fluence");

    let mut failures = Vec::new();
    for b in BANDS {
        let g4 = geant4_rad_day(b.file, b.mm).expect("Geant4 reference row");
        let det_mm = 0.1f64.max(b.mm / 10.0);
        let r = solid_si_sphere_forward_material_mm(
            b.material,
            b.mm - det_mm,
            det_mm / 10.0,
            &fluence,
            ParticleType::Electron,
            &mg,
            &tables,
            data,
            hist_per_bin(b.hist),
            seed(),
            HistorySamplingMode::FixedPerBin,
        )
        .expect("forward sphere run");
        let ratio = r.dose_rad_day / g4;
        eprintln!(
            "fwd3d {:?} {} mm: SRTC {:.4e} ± {:.1e} rad/day, Geant4 {:.4e}, ratio {:.3} (band {:.3}–{:.3})",
            b.material, b.mm, r.dose_rad_day, r.dose_std_rad, g4, ratio, b.lo, b.hi
        );
        let (lo, hi) = srtc_rs::testsupport::record_ratio(
            &format!(
                "3D forward AE9 e-, {:?} {} mm (solid), vs Geant4",
                b.material, b.mm
            ),
            ratio,
            b.lo,
            b.hi,
        );
        if !(lo..=hi).contains(&ratio) {
            failures.push(format!(
                "{:?} {} mm: SRTC/Geant4 {ratio:.3} outside {:.3}–{:.3}",
                b.material, b.mm, lo, hi
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
