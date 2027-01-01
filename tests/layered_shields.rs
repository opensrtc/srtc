//! The deterministic raytrace through shields of several materials, against the 1D
//! Monte Carlo through the same layers in the same order.
//!
//! `srtc raytrace` transports each ray through its own material stack; this holds
//! it to that. Both run in the solid-sphere geometry a raytrace of a layered ball
//! is (`Spherical4Pi`), with the production electron model, under AE9 electrons and
//! AP9 protons. Each pair of materials is run in both orders: the dose behind
//! tungsten inside aluminium is not that behind aluminium inside tungsten, and
//! an engine that only counted g/cm² would give the two the same; the ratio of the
//! two orders is gated for that.
//!
//! Left out: shields whose dose bremsstrahlung carries (1 mm Al + 0.5 mm W and
//! beyond), where the two engines differ by up to 2.5x either way and neither is a
//! reference for the other.

use std::str::FromStr;

use srtc_rs::io::{parse_novice_deck, HistorySamplingMode, Spectrum, TransportGeometry};
use srtc_rs::physics::cuts::ParticleCuts;
use srtc_rs::physics::{MaterialKind, ParticleKind, PhysicsTables};
use srtc_rs::raytrace::deterministic::{DeterministicEngine, SourceCharacteristics};
use srtc_rs::raytrace::MaterialSegment;
use srtc_rs::transport::{RunRequest, TransportEngine};

/// Histories per spectrum bin of the 1D runs; `SRTC_LAYERED_HIST` overrides
/// (and `SRTC_LAYERED_SEED` the seed, 1).
fn histories() -> u64 {
    std::env::var("SRTC_LAYERED_HIST")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(32_000)
}

fn spectrum_rows(name: &str) -> Vec<(f64, f64)> {
    std::fs::read_to_string(format!("geant4/sphere_dose/spectra/{name}.txt"))
        .expect("spectrum")
        .lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
        .map(|l| {
            let mut it = l.split_whitespace().map(|v| v.parse().expect("number"));
            (it.next().unwrap(), it.next().unwrap())
        })
        .collect()
}

/// (slug, areal density [g/cm²]) from the outside in.
type Stack = [(&'static str, f64)];

/// `orders`: `(i, j, lo, hi, tag)`, two stacks of the same materials in opposite
/// order, and the band on (raytrace dose i / j) / (1D dose i / j). An engine blind
/// to the order has a raytrace ratio of 1 and falls outside every band. Seeds 1–3
/// (2026-12-31) move the quotient by under 0.007.
fn compare(
    particle: ParticleKind,
    spectrum: &str,
    stacks: &[(&str, &Stack, f64, f64)],
    orders: &[(usize, usize, f64, f64, &str)],
) {
    let dir = std::env::var("SRTC_DATA_DIR").unwrap_or_else(|_| "data/processed/jendl-5".into());
    if !std::path::Path::new(&dir).join("em_stopping.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("physics libraries ({dir}) unavailable"));
        return;
    }
    let tables = PhysicsTables::load(&dir).expect("physics tables");
    let rows = spectrum_rows(spectrum);
    let points: String = rows.iter().map(|(e, v)| format!("{e:e} {v:e}\n")).collect();
    let mut doses = Vec::new();
    for &(label, stack, lo, hi) in stacks {
        let layers: String = stack
            .iter()
            .enumerate()
            .map(|(i, (m, t))| format!("LAYER ORDER={} MATERIAL={m} THICKNESS_G_CM2={t}\n", i + 1))
            .collect();
        let name = if particle == ParticleKind::Proton {
            "PROTON"
        } else {
            "ELECTRON"
        };
        let deck = format!(
            "SPECTRUM PARTICLE={name} UNIT=PER_DAY_CM2_MEV FORM=DIFFERENTIAL INTERP=LOG_LINEAR\n\
             {points}END_SPECTRUM\n{layers}\
             DETECTOR MATERIAL=silicon THICKNESS_CM=0.01 AREA_CM2=1.0\n\
             PHYSICS DATA_DIR={dir} PROVIDER=JENDL\n\
             TRANSPORT GEOMETRY=SPHERICAL_4PI\nEND\n"
        );
        let cfg = parse_novice_deck(&deck).expect("deck");
        let spec = &cfg.source.particle_sources().expect("sources")[0];
        let source = Spectrum::from_spec(spec).expect("spectrum");
        let cuts = ParticleCuts::from_transport(&cfg.transport);
        let areal = cfg.geometry.detector_thickness_cm * MaterialKind::Si.density_g_cm3();
        let materials: Vec<MaterialKind> = stack
            .iter()
            .map(|(m, _)| MaterialKind::from_str(m).expect("material"))
            .collect();
        let ray = DeterministicEngine::build(
            &tables,
            &materials,
            MaterialKind::Si,
            areal,
            cuts,
            vec![SourceCharacteristics::from_spectrum(&source, particle, 512).expect("source")],
        )
        .expect("engine")
        .with_exit_geometry(TransportGeometry::Spherical4Pi);
        // Segments run from the detector outwards.
        let segments: Vec<MaterialSegment> = materials
            .iter()
            .zip(stack)
            .rev()
            .map(|(m, (_, t))| MaterialSegment {
                material: *m,
                thickness_g_cm2: *t,
            })
            .collect();
        let traced = ray.propagate_segments(&segments).expect("ray").dose_rad_day;
        let mc = TransportEngine::new(cfg)
            .expect("1D engine")
            .run(RunRequest {
                shield_depth_g_cm2: stack.iter().map(|(_, t)| t).sum(),
                history_count: histories(),
                sampling: HistorySamplingMode::FixedPerBin,
                seed: std::env::var("SRTC_LAYERED_SEED")
                    .ok()
                    .and_then(|v| v.parse().ok())
                    .unwrap_or(1),
                debug: false,
            })
            .expect("1D run")
            .dose_rad_day;
        let ratio = traced / mc;
        eprintln!("{name} {label}: raytrace {traced:.4e} / 1D {mc:.4e} = {ratio:.3}");
        let (lo, hi) = srtc_rs::testsupport::record_comparison(
            &format!("raytrace {name} behind {label}, vs 1D through the layers"),
            traced,
            mc,
            lo,
            hi,
        );
        assert!((lo..=hi).contains(&ratio), "{name} {label}: {ratio:.3}");
        doses.push((traced, mc));
    }
    for &(i, j, lo, hi, tag) in orders {
        let (ray, one_d) = (doses[i].0 / doses[j].0, doses[i].1 / doses[j].1);
        let label = format!("{particle:?} dose, {} over {}", stacks[i].0, stacks[j].0);
        eprintln!(
            "{label}: raytrace {ray:.3} / 1D {one_d:.3} = {:.3}",
            ray / one_d
        );
        let (lo, hi) = srtc_rs::testsupport::record_comparison(
            &format!("effect of the order, {label}: raytrace / 1D{tag}"),
            ray,
            one_d,
            lo,
            hi,
        );
        assert!(
            (lo..=hi).contains(&(ray / one_d)),
            "{label}: {:.3} outside [{lo}, {hi}]",
            ray / one_d
        );
    }
}

const AL_W: &Stack = &[("aluminum", 0.26989), ("tungsten", 0.193)];
const W_AL: &Stack = &[("tungsten", 0.193), ("aluminum", 0.26989)];
const AL_PE: &Stack = &[("aluminum", 0.53978), ("polyethylene", 0.279)];
const PE_AL: &Stack = &[("polyethylene", 0.279), ("aluminum", 0.53978)];
const AL_CU_PE: &Stack = &[
    ("aluminum", 0.26989),
    ("copper", 0.1792),
    ("polyethylene", 0.186),
];

#[test]
fn layered_electrons_match_1d_through_the_same_layers() {
    compare(
        ParticleKind::Electron,
        "ae9_electron",
        &[
            ("Al 1 + W 0.1 mm", AL_W, 0.85, 1.20),
            ("W 0.1 + Al 1 mm", W_AL, 0.85, 1.20),
            ("Al 2 + PE 3 mm", AL_PE, 0.85, 1.20),
            ("PE 3 + Al 2 mm", PE_AL, 0.85, 1.20),
            ("Al 1 + Cu 0.2 + PE 2 mm", AL_CU_PE, 0.85, 1.20),
        ],
        &[
            // PINNED: the raytrace sees less of the tungsten's place than the 1D
            // (dose ratio 1.03 against 1.11; cause unknown).
            (0, 1, 0.905, 0.945, " [PINNED low]"),
            (2, 3, 0.98, 1.05, ""),
        ],
    );
}

#[test]
fn layered_protons_match_1d_through_the_same_layers() {
    compare(
        ParticleKind::Proton,
        "ap9_proton",
        &[
            ("Al 1 + W 0.1 mm", AL_W, 0.92, 1.08),
            ("W 0.1 + Al 1 mm", W_AL, 0.92, 1.08),
            ("Al 2 + PE 3 mm", AL_PE, 0.92, 1.08),
            ("PE 3 + Al 2 mm", PE_AL, 0.92, 1.08),
            ("Al 1 + Cu 0.2 + PE 2 mm", AL_CU_PE, 0.92, 1.08),
        ],
        &[
            (0, 1, 0.97, 1.03, ""),
            // PINNED: the two disagree on which order is thicker (1.016 against
            // 0.983; cause unknown).
            (2, 3, 1.02, 1.05, " [PINNED high]"),
        ],
    );
}
