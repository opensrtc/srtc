//! Absolute forward ↔ adjoint consistency of the 3D electron transport, and the
//! geometry contract between the Geant4 sphere references and the harnesses
//! that read them (docs/ELECTRON_ADJOINT_CHMS_LOG.md M17, 2026-11-29).
//!
//! Three checks, each written after the failure it would have caught:
//!
//! 1. **Absolute reciprocity, three materials.** The adjoint is the transpose
//!    of the forward operator, so for one geometry, source and response the two
//!    must agree in ABSOLUTE terms whatever the physics fidelity. The older
//!    `electron_reciprocity` gate compares only the depth SHAPE (unit region
//!    mass) and only in aluminium, and passed at 0.99–1.02 while the point
//!    adjoint read 2–3× its own forward fold behind iron and tungsten. Here the
//!    forward electron flux in a Si ball inside R of shield is folded with the
//!    adjoint's thin-detector response and set against the adjoint born over the
//!    same ball, for mono-energetic electrons at about ⅓ and ⅔ of their range.
//!
//! 2. **Reference geometry.** Every `shell_*` reference must say
//!    `GEOMETRY=shell` with a small ball (`det_mm` ≤ max(0.1, R/10), < R), and
//!    no harness may set a
//!    POINT-detector adjoint against those ball-averaged rows: off-axis chords
//!    to the ball cross more than R of shield, so a point behind R reads the
//!    Fe rows 1.30–1.34 and W 0.5 mm 2.45 where the ball reads 0.98–1.00 and
//!    1.39 (the third geometry-convention error in this comparison, after
//!    solid-vs-shell and per-row detector size).
//!
//! 3. **Point vs ball factor.** The ratio point ÷ ball-average under AE9, pinned
//!    so the two quantities cannot be confused again silently: the point is the
//!    Shield2Dose / OLTARIS quantity (dose at the centre behind R), the ball is
//!    what the Geant4 sphere tallies.
//!
//! Run: `cargo test --release --features geometry_3d --test reciprocity_absolute_3d`.
#![cfg(feature = "geometry_3d")]

use std::path::Path;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::io::{HistorySamplingMode, SpectrumPoint};
use srtc_rs::mc3d::spherical_forward_run::solid_si_sphere_forward_material_mm_with;
use srtc_rs::mc3d::spherical_run::{particle_si_response, spherical_adjoint_electron_leg};
use srtc_rs::mc3d::ParticleType;
use srtc_rs::physics::{MaterialKind, PhysicsTables};

const DATA_DIR: &str = "data/processed/jendl-5";
const AE9_EXPORT: &str =
    "test_spectrums/350x350x53_export/350x350x53.AE9.output_mean_fluenceIntv.txt";
/// MeV/g → rad, the unit both legs report in.
const MEV_PER_G_TO_RAD: f64 = 1.602_176_634e-8;
/// Detector ball radius [cm]: the Geant4 shell rows' 0.1 mm at shallow depth.
const BALL_CM: f64 = 0.01;

fn load() -> Option<(MultigroupData, PhysicsTables)> {
    let data = Path::new(DATA_DIR);
    if !data.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip("multigroup data unavailable");
        return None;
    }
    Some((
        MultigroupData::load(data).expect("multigroup"),
        PhysicsTables::load(data).expect("tables"),
    ))
}

fn hist(var: &str, default: usize) -> usize {
    std::env::var(var)
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(default)
}

/// A narrow flat line (±2%) at `e0`: the group binning integrates the
/// spectrum, and one point integrates to zero.
fn mono_line(e0: f64) -> Vec<SpectrumPoint> {
    vec![
        SpectrumPoint {
            energy_mev: 0.98 * e0,
            value: 1.0,
        },
        SpectrumPoint {
            energy_mev: 1.02 * e0,
            value: 1.0,
        },
    ]
}

/// Forward electron flux in the Si ball behind `shield_mm` of `material`,
/// folded with the adjoint's own thin-detector electron response [rad per
/// unit fluence], with its standard error from `seeds` independent runs.
#[allow(clippy::too_many_arguments)]
fn forward_fold(
    material: MaterialKind,
    shield_mm: f64,
    fluence: &[SpectrumPoint],
    mg: &MultigroupData,
    tables: &PhysicsTables,
    detector_thickness_cm: f64,
    n: usize,
    seeds: u64,
) -> (f64, f64) {
    let m = mg.material(material.id()).expect("shield multigroup");
    let resp = particle_si_response(
        m,
        tables,
        ParticleType::Electron,
        MaterialKind::Si.density_g_cm3() * detector_thickness_cm,
    );
    // The source sits on the outer surface: R of shield outside the ball.
    let r_out = shield_mm / 10.0 + BALL_CM;
    let area = std::f64::consts::PI * r_out * r_out;
    let vals: Vec<f64> = (0..seeds)
        .map(|k| {
            let r = solid_si_sphere_forward_material_mm_with(
                material,
                shield_mm,
                BALL_CM,
                fluence,
                ParticleType::Electron,
                mg,
                tables,
                Path::new(DATA_DIR),
                n,
                1000 + k,
                HistorySamplingMode::FixedPerBin,
                false,
            )
            .expect("forward run");
            resp.iter()
                .zip(&r.flux_by_group)
                .map(|(a, b)| a * b)
                .sum::<f64>()
                * area
                * MEV_PER_G_TO_RAD
        })
        .collect();
    mean_se(&vals)
}

fn mean_se(v: &[f64]) -> (f64, f64) {
    let n = v.len() as f64;
    let m = v.iter().sum::<f64>() / n;
    if v.len() < 2 {
        return (m, f64::NAN);
    }
    let var = v.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / (n - 1.0);
    (m, (var / n).sqrt())
}

struct RecipCase {
    material: MaterialKind,
    e0_mev: f64,
    shield_mm: f64,
    /// Band on adjoint ÷ forward fold (target 1).
    lo: f64,
    hi: f64,
}

// Measured 2026-12-20 (issue #27; forward 8 × 40 000, adjoint 8 × 20 000
// histories), adjoint ÷ forward fold, mean ± σ:
//
//   Al 1 MeV 0.7 mm   1.010 ± 0.016      Fe 2 MeV 0.5 mm   0.990 ± 0.011
//   Al 1 MeV 1.4 mm   0.995 ± 0.039      Fe 2 MeV 1.0 mm   0.970 ± 0.024
//   W  2 MeV 0.25 mm  0.977 ± 0.009      W  2 MeV 0.5 mm   0.901 ± 0.051
//   W  4 MeV 0.5 mm   0.988 ± 0.018      Cu 2 MeV 0.5 mm   0.997 ± 0.011
//
// 2026-12-31, same statistics: Al 0.984 ± 0.017 and 1.016 ± 0.041, Fe 1.024 ±
// 0.011, W 0.25 mm 1.066 ± 0.012. The tungsten shift is real and open: the
// ledger's value went from 0.984 to 1.050 with #141 (random hinge and per-step
// soft/hard boundary of the electron scattering) and 1.060 with #143. The band
// is not widened for it.
//
// Until then two rows were open gaps, pinned: tungsten at a third of the
// range read 1.30–1.35 and aluminium at two thirds 0.85. Three differences
// between the adjoint and the forward electron operators made them (see
// `hot_env` in src/mc3d/track.rs): the adjoint's bremsstrahlung event fired at
// the γ→e column rate instead of the bremsstrahlung row rate, the adjoint had
// no collision straggling, and its climb toll took the radiative rate of the
// pre-step group at both ends of a step.
//
// Gated: the ⅓-range row of each material and aluminium at ⅔ (the old gap).
// Bands are 1 ± max(4σ of a four-seed run, 8%). Fe 1 mm and W 0.5 mm are left
// out for the validation time budget; W 0.5 mm is too noisy to gate usefully.
const RECIP_CASES: [RecipCase; 4] = [
    RecipCase {
        material: MaterialKind::Al,
        e0_mev: 1.0,
        shield_mm: 0.7,
        lo: 0.92,
        hi: 1.08,
    },
    RecipCase {
        material: MaterialKind::Al,
        e0_mev: 1.0,
        shield_mm: 1.4,
        lo: 0.82,
        hi: 1.18,
    },
    RecipCase {
        material: MaterialKind::Iron,
        e0_mev: 2.0,
        shield_mm: 0.5,
        lo: 0.92,
        hi: 1.08,
    },
    RecipCase {
        material: MaterialKind::Tungsten,
        e0_mev: 2.0,
        shield_mm: 0.25,
        lo: 0.92,
        hi: 1.08,
    },
];

#[test]
fn electron_forward_adjoint_absolute_reciprocity() {
    let Some((mg, tables)) = load() else { return };
    let n_fwd = hist("SRTC_RECIP_ABS_FWD", 40_000);
    let n_adj = hist("SRTC_RECIP_ABS_ADJ", 20_000);
    let seeds = hist("SRTC_RECIP_ABS_SEEDS", 4) as u64;
    let det = 4.0 / 3.0 * BALL_CM;
    let mut failures = Vec::new();
    for c in &RECIP_CASES {
        let fluence = mono_line(c.e0_mev);
        let (fwd, fwd_se) = forward_fold(
            c.material,
            c.shield_mm,
            &fluence,
            &mg,
            &tables,
            det,
            n_fwd,
            seeds,
        );
        let adj_runs: Vec<f64> = (0..seeds)
            .map(|k| {
                spherical_adjoint_electron_leg(
                    c.material,
                    c.shield_mm / 10.0,
                    Some(BALL_CM),
                    &fluence,
                    &mg,
                    &tables,
                    Path::new(DATA_DIR),
                    det,
                    n_adj,
                    2000 + k,
                )
                .expect("adjoint run")
                .dose_rad_day
            })
            .collect();
        let (adj, adj_se) = mean_se(&adj_runs);
        let ratio = adj / fwd;
        let sigma = ratio * ((adj_se / adj).powi(2) + (fwd_se / fwd).powi(2)).sqrt();
        eprintln!(
            "recip {:?} {} MeV {} mm: forward fold {:.4e} ± {:.1e}, adjoint {:.4e} ± {:.1e}, adj/fwd {:.3} ± {:.3} (band {:.2}-{:.2})",
            c.material, c.e0_mev, c.shield_mm, fwd, fwd_se, adj, adj_se, ratio, sigma, c.lo, c.hi
        );
        let (lo, hi) = srtc_rs::testsupport::record_comparison(
            &format!(
                "3D electron adjoint vs forward fold, {} {} MeV, {} mm sphere",
                c.material.name(),
                c.e0_mev,
                c.shield_mm
            ),
            adj,
            fwd,
            c.lo,
            c.hi,
        );
        if !(lo..=hi).contains(&ratio) {
            failures.push(format!(
                "{:?} {} MeV {} mm: adj/fwd {ratio:.3} outside [{:.2}, {:.2}]",
                c.material, c.e0_mev, c.shield_mm, lo, hi
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "3D electron forward/adjoint reciprocity broke:\n{}",
        failures.join("\n")
    );
}

/// Shell-convention reference files: header, detector size, and no point
/// adjoint against them.
#[test]
fn shell_references_declare_ball_geometry_and_harnesses_match() {
    let refs = Path::new("geant4/sphere_dose/reference");
    let mut checked = 0;
    let mut failures = Vec::new();
    for dir in ["shell_ae9", "shell_ap9"] {
        let before = checked;
        let Ok(entries) = std::fs::read_dir(refs.join(dir)) else {
            srtc_rs::testsupport::note_skip(&format!("{dir} unavailable"));
            continue;
        };
        for e in entries.flatten() {
            let path = e.path();
            if path.extension().and_then(|x| x.to_str()) != Some("csv") {
                continue;
            }
            let text = std::fs::read_to_string(&path).expect("read reference");
            if !text.contains("GEOMETRY=shell") {
                failures.push(format!(
                    "{}: header does not declare GEOMETRY=shell",
                    path.display()
                ));
            }
            let mut lines = text.lines().filter(|l| !l.starts_with('#'));
            let Some(header) = lines.next() else { continue };
            let cols: Vec<&str> = header.split(',').collect();
            let (Some(ci_r), Some(ci_d)) = (
                cols.iter().position(|c| *c == "shield_mm"),
                cols.iter().position(|c| *c == "det_mm"),
            ) else {
                failures.push(format!("{}: no shield_mm / det_mm columns", path.display()));
                continue;
            };
            for l in lines {
                let f: Vec<&str> = l.split(',').collect();
                let (Some(r), Some(d)) = (
                    f.get(ci_r).and_then(|v| v.parse::<f64>().ok()),
                    f.get(ci_d).and_then(|v| v.parse::<f64>().ok()),
                ) else {
                    continue;
                };
                // AE9 rows use max(0.1, R/10), AP9 rows R/10; the harnesses
                // read det_mm per row, so what must hold is a small ball, not
                // one formula.
                let cap = (r / 10.0).max(0.1);
                if !(d > 0.0 && d <= cap + 1e-9 && d < r) {
                    failures.push(format!(
                        "{}: R {r} mm has det_mm {d}, outside (0, min(R, max(0.1, R/10))]",
                        path.display()
                    ));
                }
                checked += 1;
            }
        }
        assert!(checked > before, "{dir}: no reference row read");
    }

    // A 3D harness that reads shell rows must use the ball adjoint (or a
    // forward with the ball modelled), never a point adjoint.
    const POINT_ADJOINTS: [&str; 4] = [
        "spherical_adjoint_dose_material_cm(",
        "spherical_adjoint_dose_mm(",
        "spherical_adjoint_dose_g_cm2(",
        "run_adjoint_multilayer(",
    ];
    const ALLOWED: [&str; 3] = [
        // Protons through 100-300 mm: the dose varies slowly over the ball.
        "reference_deep_proton.rs",
        // Its adjoint runs against the raytrace; the shell rows meet only the
        // raytrace, in tests labelled as another detector.
        "deterministic_raytrace.rs",
        // This file: the point-vs-ball factor test reads no reference rows.
        "reciprocity_absolute_3d.rs",
    ];
    let mut readers = 0;
    for e in std::fs::read_dir("tests").expect("tests dir").flatten() {
        let path = e.path();
        let name = path
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or_default()
            .to_string();
        if !name.ends_with(".rs") || ALLOWED.contains(&name.as_str()) {
            continue;
        }
        let src = std::fs::read_to_string(&path).expect("read test source");
        if !(src.contains("shell_ae9") || src.contains("shell_ap9")) {
            continue;
        }
        readers += 1;
        for call in POINT_ADJOINTS.iter().filter(|c| src.contains(**c)) {
            failures.push(format!(
                "tests/{name}: reads shell_* Geant4 rows (a ball average) with the POINT adjoint \
                 {call}...); use spherical_adjoint_dose_ball_cm"
            ));
        }
    }
    assert!(
        readers > 0,
        "no test reads the shell rows: the scan found nothing"
    );
    eprintln!("checked {checked} shell reference rows");
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

struct FactorCase {
    material: MaterialKind,
    shield_mm: f64,
    lo: f64,
    hi: f64,
}

// Measured 2026-11-29, AE9, electron leg only, 4 × 30 000 histories each
// geometry: Al 1 mm 1.198 ± 0.005, Fe 0.5 mm 1.357 ± 0.011; bands ± max(4σ,
// 8%). Point > ball wherever the dose falls with depth; the excess grows where
// it falls steeply (range-end electrons behind high Z).
const FACTOR_CASES: [FactorCase; 2] = [
    FactorCase {
        material: MaterialKind::Al,
        shield_mm: 1.0,
        lo: 1.1,
        hi: 1.295,
    },
    FactorCase {
        material: MaterialKind::Iron,
        shield_mm: 0.5,
        lo: 1.245,
        hi: 1.47,
    },
];

#[test]
fn point_vs_ball_geometry_factor_ae9() {
    let Some((mg, tables)) = load() else { return };
    let Ok(fluence) = srtc_rs::validation::shield2dose::parse_irene_fluence(Path::new(AE9_EXPORT))
    else {
        srtc_rs::testsupport::note_skip("AE9 export unavailable");
        return;
    };
    let n = hist("SRTC_POINT_BALL_HIST", 30_000);
    let seeds = hist("SRTC_POINT_BALL_SEEDS", 4) as u64;
    let det = 4.0 / 3.0 * BALL_CM;
    let mut failures = Vec::new();
    for c in &FACTOR_CASES {
        let run = |ball: Option<f64>, k: u64| {
            spherical_adjoint_electron_leg(
                c.material,
                c.shield_mm / 10.0,
                ball,
                &fluence,
                &mg,
                &tables,
                Path::new(DATA_DIR),
                det,
                n,
                3000 + k,
            )
            .expect("adjoint run")
            .dose_rad_day
        };
        let (point, point_se) = mean_se(&(0..seeds).map(|k| run(None, k)).collect::<Vec<_>>());
        let (ball, ball_se) = mean_se(
            &(0..seeds)
                .map(|k| run(Some(BALL_CM), k))
                .collect::<Vec<_>>(),
        );
        let f = point / ball;
        let sigma = f * ((point_se / point).powi(2) + (ball_se / ball).powi(2)).sqrt();
        eprintln!(
            "point/ball {:?} {} mm: point {:.4e} ± {:.1e}, ball {:.4e} ± {:.1e}, factor {:.3} ± {:.3} (band {:.2}-{:.2})",
            c.material, c.shield_mm, point, point_se, ball, ball_se, f, sigma, c.lo, c.hi
        );
        let (lo, hi) = srtc_rs::testsupport::record_comparison(
            &format!(
                "3D adjoint AE9 electron dose, point ÷ 0.1 mm Si ball, {} {} mm",
                c.material.name(),
                c.shield_mm
            ),
            point,
            ball,
            c.lo,
            c.hi,
        );
        if !(lo..=hi).contains(&f) {
            failures.push(format!(
                "{:?} {} mm: point/ball {f:.3} outside [{:.2}, {:.2}]",
                c.material, c.shield_mm, lo, hi
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
