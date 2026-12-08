//! Figure-of-merit probes for the e↔γ conversion-daughter birth roulette
//! (`SRTC_CONV_DAUGHTER_ROULETTE`, `src/mc3d/track.rs`). Not gates: each prints
//! mean ± SE, CPU-free wall time and FOM = 1/(rel_SE²·T) for one setting of the
//! switch, so an A/B is two runs of the same binary:
//!
//!   SRTC_CONV_DAUGHTER_ROULETTE=0 cargo test --release --features geometry_3d \
//!     --test conv_daughter_roulette_probe -- --ignored --nocapture --test-threads=1
//!   cargo test --release --features geometry_3d \
//!     --test conv_daughter_roulette_probe -- --ignored --nocapture --test-threads=1
//!
//! `adjoint_production_shell_fom` is also the A/B probe for the adjoint photon
//! track-length conversion estimator (`SRTC_ADJ_TL_CONV=0` vs default) and,
//! with `SRTC_ADJ_BREMS_MESH=1`, the two-step mesh reference;
//! `SRTC_FOM_CASES="al:5,al:10,fe:2,fe:10"` picks the shells.

#![cfg(feature = "geometry_3d")]

use std::path::Path;
use std::str::FromStr;
use std::time::Instant;

use geometry::DVec3;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::mc3d::config::WeightConfig;
use srtc_rs::mc3d::detector::{DetectorBank, VolumetricDetector};
use srtc_rs::mc3d::mgxs::{CrossSections, MultigroupXs};
use srtc_rs::mc3d::particle::Particle;
use srtc_rs::mc3d::track::{track_particle_3d, TrackOptions};
use srtc_rs::mc3d::{ParticleType, TransportMode};
use srtc_rs::physics::{MaterialKind, PhysicsTables};

const LIB: &str = "data/processed/jendl-5";

fn env_usize(k: &str, d: usize) -> usize {
    std::env::var(k)
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(d)
}

fn setting() -> String {
    let v = |k: &str| std::env::var(k).unwrap_or_else(|_| "default".into());
    format!(
        "roulette {} tl {} mesh {}",
        v("SRTC_CONV_DAUGHTER_ROULETTE"),
        v("SRTC_ADJ_TL_CONV"),
        v("SRTC_ADJ_BREMS_MESH")
    )
}

/// Shield slab `t` cm of `mat` (z ∈ (0, t)), a 1 mm Si slab behind it, laterally
/// bounded by a 30 cm kill sphere.
fn slab(mat: MaterialKind, t: f64) -> geometry::Geometry {
    let (id, rho) = (mat.id(), mat.density_g_cm3());
    let (si, rsi) = (MaterialKind::Si.id(), MaterialKind::Si.density_g_cm3());
    let t2 = t + 0.1;
    geometry::parse_geometry(&format!(
        "10 {id} -{rho} 1 -2 -9 imp=1.0\n20 {si} -{rsi} 2 -3 -9 imp=1.0\n\
         30 0 -1 -9 imp=1.0\n31 0 3 -9 imp=1.0\n40 0 9 imp=0.0\nc\n\
         1 pz 0\n2 pz {t}\n3 pz {t2}\n9 so 30\n"
    ))
    .expect("parse slab")
}

/// Forward photon pencil beam onto a shield; per-history energy deposited in
/// the Si slab behind it, every secondary transported.
#[test]
#[ignore = "FOM probe; run explicitly"]
fn forward_photon_si_dose_fom() {
    let path = Path::new(LIB);
    if !path.join("multigroup_coupled.h5").is_file() {
        return;
    }
    let data = MultigroupData::load(path).expect("mg");
    let tables = PhysicsTables::load(path).expect("tables");
    let w = MaterialKind::from_str("tungsten").expect("W");
    let n = env_usize("SRTC_FOM_HIST", 40_000);
    for (mat, t, e0) in [
        (w, 0.2, 1.0),
        (w, 0.2, 6.0),
        (MaterialKind::Al, 1.0, 1.0),
        (MaterialKind::Al, 3.0, 0.3),
    ] {
        let xs = MultigroupXs::for_species(&data, ParticleType::Photon).expect("xs");
        let n_total = xs.n_groups();
        let geom = slab(mat, t);
        let wcfg = WeightConfig::default();
        let o = TrackOptions {
            max_collisions: 10_000,
            ..Default::default()
        };
        let chunks = 96usize;
        let per = n.div_ceil(chunks);
        let t0 = Instant::now();
        let scores: Vec<f64> = (0..chunks)
            .into_par_iter()
            .flat_map_iter(|c| {
                let mut bank = DetectorBank::new();
                let mut vol = VolumetricDetector::new(1, "si", 1, n_total);
                vol.region_volume = 1.0;
                vol.region_mass = 1.0;
                bank.volumetric_detectors.push(vol);
                let mut rng = ChaCha8Rng::seed_from_u64(1000 + c as u64);
                let mut out = Vec::with_capacity(per);
                let mut prev = 0.0;
                for _ in 0..per {
                    let mut stack = vec![Particle::new(
                        DVec3::new(0.0, 0.0, 1e-9),
                        DVec3::Z,
                        e0,
                        ParticleType::Photon,
                        TransportMode::Forward,
                        1.0,
                    )];
                    while let Some(mut p) = stack.pop() {
                        let res = track_particle_3d(
                            &mut p,
                            &geom,
                            &xs,
                            Some(&tables),
                            &wcfg,
                            &mut bank,
                            None,
                            None,
                            &o,
                            &mut rng,
                        );
                        stack.extend(res.secondaries);
                    }
                    let cum: f64 = bank.volumetric_detectors[0].dose.iter().sum();
                    out.push(cum - prev);
                    prev = cum;
                }
                out
            })
            .collect();
        let secs = t0.elapsed().as_secs_f64();
        let m = scores.len() as f64;
        let mean = scores.iter().sum::<f64>() / m;
        let var = scores.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (m - 1.0);
        let se = (var / m).sqrt();
        let rel = se / mean;
        eprintln!(
            "FOM fwd [{}] {mat:?} {t} cm {e0} MeV γ: Si dep {mean:.5e} ± {se:.2e} (rel {rel:.4}) \
             T {secs:.2} s FOM {:.4e}",
            setting(),
            1.0 / (rel * rel * secs)
        );
    }
}

/// Production adjoint (`adjoint_point_species_spectrum`, analog photon chain),
/// AE9 electrons through a spherical shell: K independent seeds, mean ± SE of
/// the photon-carried and electron-carried dose across them.
#[test]
#[ignore = "FOM probe; run explicitly"]
fn adjoint_production_shell_fom() {
    use srtc_rs::io::HistorySamplingMode;
    use srtc_rs::mc3d::adjoint_species::adjoint_point_species_spectrum;
    use srtc_rs::mc3d::config::{TransportConfig, WorkflowMode};
    use srtc_rs::mc3d::slab::build_spherical_shell_geometry;
    use srtc_rs::mc3d::spherical_run::particle_si_response;
    use srtc_rs::validation::shield2dose::parse_irene_fluence;

    let data = Path::new(LIB);
    let fl_path =
        Path::new("test_spectrums/350x350x53_export/350x350x53.AE9.output_mean_fluenceIntv.txt");
    if !data.join("multigroup_coupled.h5").is_file() || !fl_path.is_file() {
        return;
    }
    let mg = MultigroupData::load(data).expect("mg");
    let tables = PhysicsTables::load(data).expect("tables");
    let fluence = parse_irene_fluence(fl_path).expect("AE9 fluence");
    let hist = env_usize("SRTC_FOM_HIST_ADJ", 20_000);
    let seeds = env_usize("SRTC_FOM_SEEDS", 6);
    let jobs = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1);
    let conv = 1.602_176_634e-8;
    // SRTC_FOM_CASES="al:5,al:10,fe:2,fe:10" overrides the default pair.
    let cases: Vec<(MaterialKind, f64)> = std::env::var("SRTC_FOM_CASES")
        .ok()
        .map(|v| {
            v.split(',')
                .filter_map(|c| {
                    let (m, d) = c.split_once(':')?;
                    let mat = match m.trim().to_ascii_lowercase().as_str() {
                        "fe" => MaterialKind::Iron,
                        "w" => MaterialKind::Tungsten,
                        _ => MaterialKind::Al,
                    };
                    Some((mat, d.trim().parse().ok()?))
                })
                .collect()
        })
        .unwrap_or_else(|| vec![(MaterialKind::Iron, 2.0), (MaterialKind::Al, 10.0)]);
    for (shield, mm) in cases {
        let m = mg.material(shield.id()).expect("shield mg");
        let det_mm = 0.1f64.max(mm / 10.0);
        let areal = MaterialKind::Si.density_g_cm3() * det_mm / 10.0;
        let (mut geometry, layout) = build_spherical_shell_geometry(shield, mm / 10.0, 100.0);
        geometry.detectors.push(geometry::Detector::point(
            1,
            "center",
            layout.detector_position,
        ));
        let re = particle_si_response(m, &tables, ParticleType::Electron, areal);
        let rg = particle_si_response(m, &tables, ParticleType::Photon, areal);
        let si_full: Vec<f64> = re.iter().zip(&rg).map(|(a, b)| a + b).collect();
        let config = TransportConfig {
            mesh_tallies: Vec::new(),
            charging: Default::default(),
            displacement_damage: Default::default(),
            seed: None,
            mode: TransportMode::Adjoint,
            workflow: WorkflowMode::PureAdjoint,
            n_histories: hist,
            geometry_path: "probe.mcnp".into(),
            xs_path: "data".into(),
            source_path: "data".into(),
            output_path: "probe.h5".into(),
            track_output: None,
            forward_source: None,
            source_sampling: HistorySamplingMode::Population,
            weight: WeightConfig {
                weight_diagnostics: false,
                ..WeightConfig::default()
            },
        };
        let t0 = Instant::now();
        let mut es = Vec::new();
        let mut gs = Vec::new();
        // SRTC_FOM_SEED_LIST="6,13" re-runs only those seed indices (e.g. to
        // trace an outlier's lineages with SRTC_ADJ_LINEAGE_TRACE).
        let seed_list: Vec<usize> = std::env::var("SRTC_FOM_SEED_LIST")
            .ok()
            .map(|v| v.split(',').filter_map(|x| x.trim().parse().ok()).collect())
            .unwrap_or_else(|| (0..seeds).collect());
        for s in seed_list {
            let spec = adjoint_point_species_spectrum(
                &config,
                &geometry,
                &mg,
                Some(&tables),
                m,
                &fluence,
                ParticleType::Electron,
                layout.source_region,
                &si_full,
                Some(1),
                1 + 1000 * s as u64,
                jobs,
            )
            .expect("production adjoint");
            let (e0, ne, g0, ng) = (m.electron_base(), m.n_e(), m.photon_base(), m.n_g());
            es.push(spec[e0..e0 + ne].iter().sum::<f64>() * conv);
            gs.push(spec[g0..g0 + ng].iter().sum::<f64>() * conv);
        }
        let secs = t0.elapsed().as_secs_f64();
        let fmt = |v: &[f64]| {
            v.iter()
                .map(|x| format!("{x:.2e}"))
                .collect::<Vec<_>>()
                .join(" ")
        };
        eprintln!("  per-seed e: {}", fmt(&es));
        eprintln!("  per-seed γ: {}", fmt(&gs));
        let ms = |v: &[f64]| {
            let k = v.len() as f64;
            let mean = v.iter().sum::<f64>() / k;
            let var = v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (k - 1.0);
            (mean, (var / k).sqrt())
        };
        let (me, se_e) = ms(&es);
        let (mgm, se_g) = ms(&gs);
        let tot: Vec<f64> = es.iter().zip(&gs).map(|(a, b)| a + b).collect();
        let (mt, se_t) = ms(&tot);
        let fom = |m: f64, s: f64| 1.0 / ((s / m).powi(2) * secs);
        eprintln!(
            "FOM adj [{}] {shield:?} {mm} mm ({seeds}×{hist}): e {me:.4e} ± {se_e:.1e} | \
             γ {mgm:.4e} ± {se_g:.1e} | total {mt:.4e} ± {se_t:.1e} | T {secs:.1} s | \
             FOM γ {:.3e} total {:.3e}",
            setting(),
            fom(mgm, se_g),
            fom(mt, se_t)
        );
    }
}

/// `electron_reciprocity`'s sweep (1 MeV e⁻, Al slab) at fewer histories, with
/// the adjoint leg's standard error, for the adjoint FOM.
#[test]
#[ignore = "FOM probe; run explicitly"]
fn electron_reciprocity_adjoint_fom() {
    use srtc_rs::validation::electron_reciprocity::electron_reciprocity_sweep;
    let dir = Path::new(LIB);
    if !dir.join("multigroup_coupled.h5").is_file() {
        return;
    }
    let mg = MultigroupData::load(dir).expect("mg");
    let tables = PhysicsTables::load(dir).expect("tables");
    let hist = env_usize("SRTC_FOM_HIST_RECIP", 2_000);
    let seeds = env_usize("SRTC_FOM_SEEDS", 4);
    let depths = [0.1, 1.0, 2.0];
    // FOM uses the spread over seeds; the sweep's own (stratified) `adj_se_rad`
    // is printed beside it as a cross-check of the per-run error estimate.
    let mut adj = vec![Vec::new(); depths.len()];
    let mut adj_se = vec![Vec::new(); depths.len()];
    let t0 = Instant::now();
    for s in 0..seeds {
        let rows = electron_reciprocity_sweep(
            &mg,
            &tables,
            dir,
            1.0,
            &depths,
            0.01,
            hist,
            7 + 1000 * s as u64,
            3,
        )
        .expect("sweep");
        for (i, r) in rows.iter().enumerate() {
            adj[i].push(r.adj_rad);
            adj_se[i].push(r.adj_se_rad);
        }
    }
    let secs = t0.elapsed().as_secs_f64();
    for (i, d) in depths.iter().enumerate() {
        let v = &adj[i];
        let k = v.len() as f64;
        let mean = v.iter().sum::<f64>() / k;
        let se = (v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (k - 1.0) / k).sqrt();
        let rel = se / mean;
        // Mean per-run SE, scaled to the mean of k runs, vs the seed-spread SE.
        let run_se = adj_se[i].iter().sum::<f64>() / k / k.sqrt();
        eprintln!(
            "  per-seed {d} mm: {}",
            v.iter()
                .zip(&adj_se[i])
                .map(|(x, s)| format!("{x:.4e}±{s:.1e}"))
                .collect::<Vec<_>>()
                .join(" ")
        );
        eprintln!(
            "FOM recip [{}] {d} mm ({seeds}×{hist}): adj {mean:.5e} ± {se:.2e} (rel {rel:.4}) | \
             per-run SE→mean {run_se:.2e} | T {secs:.1} s FOM {:.3e}",
            setting(),
            1.0 / (rel * rel * secs)
        );
    }
}
