//! Figure-of-merit and unbiasedness probes for the forward electron range
//! roulette (`SRTC_E_RANGE_ROULETTE`, `src/mc3d/importance.rs`). Not gates
//! (the gate is `photon_electron_production_3d` gate 6): each prints, per seed,
//! mean ± SE with the roulette off (per call, `TrackOptions::
//! electron_range_roulette = false`) and on (the process setting), the wall
//! time, FOM = 1/(rel_SE²·T), and the pooled on−off difference in σ.
//!
//!   cargo test --release --features geometry_3d --test importance_probe \
//!     -- --ignored --nocapture --test-threads=1
//!
//! The AE9 sphere probe runs through the workflow runner, so its two settings
//! are two processes (`SRTC_E_RANGE_ROULETTE=0` and default).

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
use srtc_rs::mc3d::mesh_tally::{MeshScore, MeshTally, MeshTallySpec};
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

fn mean_se(v: &[f64]) -> (f64, f64) {
    let m = v.len() as f64;
    let mean = v.iter().sum::<f64>() / m;
    let var = v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (m - 1.0);
    (mean, (var / m).sqrt())
}

/// Shield slab `t` cm of `mat` (z ∈ (0, t)), 0.5 cm vacuum gap, a small
/// 1 × 1 × 0.05 cm Si box on the axis behind it; 30 cm kill sphere.
fn pencil_geometry(mat: MaterialKind, t: f64) -> geometry::Geometry {
    let (id, rho) = (mat.id(), mat.density_g_cm3());
    let (si, rsi) = (MaterialKind::Si.id(), MaterialKind::Si.density_g_cm3());
    let z0 = t + 0.5;
    let z1 = z0 + 0.05;
    geometry::parse_geometry(&format!(
        "10 {id} -{rho} 1 -2 -9 imp=1.0\n20 {si} -{rsi} -5 imp=1.0\n\
         30 0 -9 #10 #20 imp=1.0\n40 0 9 imp=0.0\nc\n\
         1 pz 0\n2 pz {t}\n5 rpp -0.5 0.5 -0.5 0.5 {z0} {z1}\n9 so 30\n"
    ))
    .expect("parse pencil geometry")
}

/// Photon slab: `t` cm of `mat`, then 1 cm of Si; 30 cm kill sphere.
fn slab_si_geometry(mat: MaterialKind, t: f64) -> geometry::Geometry {
    let (id, rho) = (mat.id(), mat.density_g_cm3());
    let (si, rsi) = (MaterialKind::Si.id(), MaterialKind::Si.density_g_cm3());
    let t2 = t + 1.0;
    geometry::parse_geometry(&format!(
        "10 {id} -{rho} 1 -2 -9 imp=1.0\n20 {si} -{rsi} 2 -3 -9 imp=1.0\n\
         30 0 -1 -9 imp=1.0\n31 0 3 -9 imp=1.0\n40 0 9 imp=0.0\nc\n\
         1 pz 0\n2 pz {t}\n3 pz {t2}\n9 so 30\n"
    ))
    .expect("parse slab geometry")
}

/// Source of a probe pencil: a photon line, or electrons drawn from a
/// tabulated differential spectrum (piecewise-linear between points).
struct Source {
    species: ParticleType,
    /// (E_lo, E_hi, cumulative weight) per bin; a single zero-width bin is a line.
    bins: Vec<(f64, f64, f64)>,
}

impl Source {
    fn line(e0: f64) -> Self {
        Source {
            species: ParticleType::Photon,
            bins: vec![(e0, e0, 1.0)],
        }
    }

    fn spectrum(species: ParticleType, pts: &[(f64, f64)], e_min: f64) -> Self {
        let mut bins = Vec::new();
        let mut cum = 0.0;
        for w in pts.windows(2) {
            let ((e0, v0), (e1, v1)) = (w[0], w[1]);
            if e1 <= e_min {
                continue;
            }
            let lo = e0.max(e_min);
            let frac = (lo - e0) / (e1 - e0);
            let vlo = v0 + frac * (v1 - v0);
            cum += 0.5 * (vlo + v1) * (e1 - lo);
            bins.push((lo, e1, cum));
        }
        Source { species, bins }
    }

    fn sample(&self, rng: &mut ChaCha8Rng) -> f64 {
        if let [(lo, hi, _)] = self.bins[..] {
            if lo == hi {
                return lo; // a line draws nothing (keeps the photon probes' streams)
            }
        }
        let total = self.bins.last().map(|b| b.2).unwrap_or(1.0);
        let u = rand::Rng::gen::<f64>(rng) * total;
        let b = self
            .bins
            .iter()
            .find(|b| b.2 >= u)
            .unwrap_or(self.bins.last().expect("bins"));
        b.0 + rand::Rng::gen::<f64>(rng) * (b.1 - b.0)
    }
}

/// Forward photon pencil beam at `e0` onto `geom`; per-history score from
/// `score(bank)` (cumulative), every secondary transported, 96 chunks per seed.
#[allow(clippy::too_many_arguments)]
fn run_pencil(
    geom: &geometry::Geometry,
    xs: &MultigroupXs,
    tables: &PhysicsTables,
    make_bank: &(dyn Fn() -> DetectorBank + Sync),
    score: &(dyn Fn(&DetectorBank) -> f64 + Sync),
    source: &Source,
    n: usize,
    seed: u64,
    roulette: bool,
) -> (Vec<f64>, f64) {
    let wcfg = WeightConfig::default();
    let o = TrackOptions {
        max_collisions: 10_000,
        electron_range_roulette: roulette,
        ..Default::default()
    };
    let chunks = 96usize;
    let per = n.div_ceil(chunks);
    let t0 = Instant::now();
    let scores: Vec<f64> = (0..chunks)
        .into_par_iter()
        .flat_map_iter(|c| {
            let mut bank = make_bank();
            let mut rng = ChaCha8Rng::seed_from_u64(seed * 1_000_003 + c as u64);
            let mut out = Vec::with_capacity(per);
            let mut prev = 0.0;
            for _ in 0..per {
                let e0 = source.sample(&mut rng);
                let mut stack = vec![Particle::new(
                    DVec3::new(0.0, 0.0, 1e-9),
                    DVec3::Z,
                    e0,
                    source.species,
                    TransportMode::Forward,
                    1.0,
                )];
                while let Some(mut p) = stack.pop() {
                    let res = track_particle_3d(
                        &mut p,
                        geom,
                        xs,
                        Some(tables),
                        &wcfg,
                        &mut bank,
                        None,
                        None,
                        &o,
                        &mut rng,
                    );
                    stack.extend(res.secondaries);
                }
                let cum = score(&bank);
                out.push(cum - prev);
                prev = cum;
            }
            out
        })
        .collect();
    (scores, t0.elapsed().as_secs_f64())
}

/// Seeds 1–4, off vs on: per-seed lines, pooled means, Δ/σ, time and FOM.
#[allow(clippy::too_many_arguments)]
fn compare(
    label: &str,
    geom: &geometry::Geometry,
    xs: &MultigroupXs,
    tables: &PhysicsTables,
    make_bank: &(dyn Fn() -> DetectorBank + Sync),
    score: &(dyn Fn(&DetectorBank) -> f64 + Sync),
    source: &Source,
    n: usize,
) {
    let seeds = env_usize("SRTC_IMP_SEEDS", 4) as u64;
    let mut pooled = [Vec::new(), Vec::new()];
    let mut seed_means = [Vec::new(), Vec::new()];
    let mut secs = [0.0f64; 2];
    let seed0 = env_usize("SRTC_IMP_SEED0", 1) as u64;
    for seed in seed0..seed0 + seeds {
        for (k, on) in [false, true].into_iter().enumerate() {
            let (v, t) = run_pencil(geom, xs, tables, make_bank, score, source, n, seed, on);
            let (m, se) = mean_se(&v);
            eprintln!(
                "  {label} seed {seed} {}: {m:.5e} ± {se:.2e} (rel {:.4}) T {t:.2} s",
                if on { "on " } else { "off" },
                se / m
            );
            seed_means[k].push(m);
            pooled[k].extend(v);
            secs[k] += t;
        }
    }
    let (m0, s0) = mean_se(&pooled[0]);
    let (m1, s1) = mean_se(&pooled[1]);
    let fom = |m: f64, s: f64, t: f64| 1.0 / ((s / m).powi(2) * t);
    let (f0, f1) = (fom(m0, s0, secs[0]), fom(m1, s1, secs[1]));
    eprintln!(
        "IMP {label}: off {m0:.5e} ± {s0:.2e} T {:.1} s FOM {f0:.3e} | on {m1:.5e} ± {s1:.2e} \
         T {:.1} s FOM {f1:.3e} | on/off {:.4} Δ/σ {:+.2} | FOM ×{:.2} T ×{:.2}",
        secs[0],
        secs[1],
        m1 / m0,
        (m1 - m0) / (s0 * s0 + s1 * s1).sqrt(),
        f1 / f0,
        secs[0] / secs[1]
    );
    if seeds >= 3 {
        // The same comparison on the seed-to-seed scatter, which does not
        // trust the per-history variance of a heavy-tailed score.
        let (_, q0) = mean_se(&seed_means[0]);
        let (_, q1) = mean_se(&seed_means[1]);
        eprintln!(
            "IMP {label} (seed scatter): off ± {q0:.2e} on ± {q1:.2e} Δ/σ {:+.2}",
            (m1 - m0) / (q0 * q0 + q1 * q1).sqrt()
        );
    }
}

fn si_volume_bank(n_total: usize, region: usize) -> DetectorBank {
    let mut bank = DetectorBank::new();
    let mut vol = VolumetricDetector::new(1, "si", region, n_total);
    vol.region_volume = 1.0;
    vol.region_mass = 1.0;
    bank.volumetric_detectors.push(vol);
    bank
}

/// Case 1: forward photon pencil through W / Al into a small Si detector.
#[test]
#[ignore = "FOM probe; run explicitly"]
fn pencil_small_si_fom() {
    let path = Path::new(LIB);
    if !path.join("multigroup_coupled.h5").is_file() {
        return;
    }
    let data = MultigroupData::load(path).expect("mg");
    let tables = PhysicsTables::load(path).expect("tables");
    let xs = MultigroupXs::for_species(&data, ParticleType::Photon).expect("xs");
    let n_total = xs.n_groups();
    let w = MaterialKind::from_str("tungsten").expect("W");
    let n = env_usize("SRTC_IMP_HIST", 200_000);
    // SRTC_IMP_PENCIL="0,2" runs only those cases.
    let pick: Option<Vec<usize>> = std::env::var("SRTC_IMP_PENCIL")
        .ok()
        .map(|v| v.split(',').filter_map(|x| x.trim().parse().ok()).collect());
    for (i, (mat, t, e0)) in [
        (w, 0.2, 1.0),
        (w, 0.2, 6.0),
        (MaterialKind::Al, 1.0, 1.0),
        (MaterialKind::Al, 3.0, 0.3),
    ]
    .into_iter()
    .enumerate()
    {
        if pick.as_ref().is_some_and(|p| !p.contains(&i)) {
            continue;
        }
        let geom = pencil_geometry(mat, t);
        let si_region = 1; // cell 20, second listed
        assert_eq!(
            geom.regions[si_region].material_id,
            MaterialKind::Si.id() as usize
        );
        let make = move || si_volume_bank(n_total, si_region);
        let score = |b: &DetectorBank| b.volumetric_detectors[0].dose.iter().sum::<f64>();
        compare(
            &format!("pencil {mat:?} {t} cm {e0} MeV"),
            &geom,
            &xs,
            &tables,
            &make,
            &score,
            &Source::line(e0),
            n,
        );
    }
}

/// Case 2b: AE9 electrons (the spectrum above 0.5 MeV, normally incident)
/// onto Al 10 mm with a 1 cm Si slab behind it: the deep dose, much of it
/// photon-carried. Source electrons are not rouletted; the recoils of their
/// bremsstrahlung are.
#[test]
#[ignore = "FOM probe; run explicitly"]
fn ae9_slab_deep_dose_fom() {
    use srtc_rs::validation::shield2dose::parse_irene_fluence;
    let path = Path::new(LIB);
    let fl_path =
        Path::new("test_spectrums/350x350x53_export/350x350x53.AE9.output_mean_fluenceIntv.txt");
    if !path.join("multigroup_coupled.h5").is_file() || !fl_path.is_file() {
        return;
    }
    let data = MultigroupData::load(path).expect("mg");
    let tables = PhysicsTables::load(path).expect("tables");
    let xs = MultigroupXs::for_species(&data, ParticleType::Electron).expect("xs");
    let n_total = xs.n_groups();
    let fl = parse_irene_fluence(fl_path).expect("AE9 fluence");
    let pts: Vec<(f64, f64)> = fl.iter().map(|p| (p.energy_mev, p.value)).collect();
    let source = Source::spectrum(ParticleType::Electron, &pts, 0.5);
    let n = env_usize("SRTC_IMP_HIST", 200_000);
    for t in [1.0, 0.5] {
        let geom = slab_si_geometry(MaterialKind::Al, t);
        let si_region = 1;
        assert_eq!(
            geom.regions[si_region].material_id,
            MaterialKind::Si.id() as usize
        );
        let make = move || si_volume_bank(n_total, si_region);
        let score = |b: &DetectorBank| b.volumetric_detectors[0].dose.iter().sum::<f64>();
        compare(
            &format!("ae9 slab Al {t} cm"),
            &geom,
            &xs,
            &tables,
            &make,
            &score,
            &source,
            n,
        );
    }
}

/// Case 3: forward photon-source mesh tally (dose, all species) over the Si
/// slab behind an Al / W shield, and the same mesh over the whole slab stack
/// (where the roulette must not fire: bit-identical).
#[test]
#[ignore = "FOM probe; run explicitly"]
fn photon_mesh_tally_fom() {
    let path = Path::new(LIB);
    if !path.join("multigroup_coupled.h5").is_file() {
        return;
    }
    let data = MultigroupData::load(path).expect("mg");
    let tables = PhysicsTables::load(path).expect("tables");
    let xs = MultigroupXs::for_species(&data, ParticleType::Photon).expect("xs");
    let w = MaterialKind::from_str("tungsten").expect("W");
    let n = env_usize("SRTC_IMP_HIST", 200_000);
    let only_al = std::env::var("SRTC_IMP_ONLY_AL").is_ok();
    for (mat, t, e0, whole) in [
        (MaterialKind::Al, 5.0, 1.0, false),
        (w, 0.5, 2.0, false),
        (MaterialKind::Al, 5.0, 1.0, true),
    ] {
        if only_al && (mat != MaterialKind::Al || whole) {
            continue;
        }
        let geom = slab_si_geometry(mat, t);
        let spec = MeshTallySpec {
            name: "m".into(),
            origin: if whole {
                [-30.0, -30.0, 0.0]
            } else {
                [-3.0, -3.0, t]
            },
            size: if whole {
                [60.0, 60.0, t + 1.0]
            } else {
                [6.0, 6.0, 1.0]
            },
            bins: [12, 12, 5],
            score: vec![MeshScore::Dose],
            particles: Vec::new(),
        };
        let mesh = MeshTally::new(&spec, &geom, &xs).expect("mesh");
        let make = move || {
            let mut b = DetectorBank::new();
            b.mesh_tallies.push(mesh.clone());
            b
        };
        let score = |b: &DetectorBank| b.mesh_tallies[0].dose.iter().sum::<f64>();
        compare(
            &format!(
                "mesh{} {mat:?} {t} cm {e0} MeV",
                if whole { " (whole)" } else { "" }
            ),
            &geom,
            &xs,
            &tables,
            &make,
            &score,
            &Source::line(e0),
            n,
        );
    }
}

/// Case 2: AE9 electrons through the forward solid-Si-sphere harness, deep
/// (photon-carried) dose. One setting per process: run once with
/// `SRTC_E_RANGE_ROULETTE=0` and once without.
#[test]
#[ignore = "FOM probe; run explicitly, once per SRTC_E_RANGE_ROULETTE setting"]
fn ae9_forward_sphere_fom() {
    use srtc_rs::io::HistorySamplingMode;
    use srtc_rs::mc3d::spherical_forward_run::solid_si_sphere_forward_material_mm;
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
    let n = env_usize("SRTC_IMP_HIST", 20_000);
    let seeds = env_usize("SRTC_IMP_SEEDS", 4) as u64;
    let setting = std::env::var("SRTC_E_RANGE_ROULETTE").unwrap_or_else(|_| "default".into());
    let shells: Vec<(MaterialKind, f64)> =
        vec![(MaterialKind::Al, 10.0), (MaterialKind::Iron, 5.0)];
    let only_al = std::env::var("SRTC_IMP_ONLY_AL").is_ok();
    for (mat, mm) in shells {
        if only_al && mat != MaterialKind::Al {
            continue;
        }
        let det_cm = 0.1f64.max(mm / 10.0) / 10.0;
        let mut vals = Vec::new();
        let mut ses = Vec::new();
        let t0 = Instant::now();
        for seed in 1..=seeds {
            let r = solid_si_sphere_forward_material_mm(
                mat,
                mm,
                det_cm,
                &fluence,
                ParticleType::Electron,
                &mg,
                &tables,
                data,
                n,
                seed,
                HistorySamplingMode::FixedPerBin,
            )
            .expect("forward sphere");
            eprintln!(
                "  ae9 [{setting}] {mat:?} {mm} mm seed {seed}: {:.5e} ± {:.2e} rad/day",
                r.dose_rad_day, r.dose_std_rad
            );
            vals.push(r.dose_rad_day);
            ses.push(r.dose_std_rad);
        }
        let secs = t0.elapsed().as_secs_f64();
        let k = vals.len() as f64;
        let mean = vals.iter().sum::<f64>() / k;
        // Pooled SE from the per-run (per-history) errors, and the seed scatter.
        let se_runs = (ses.iter().map(|s| s * s).sum::<f64>()).sqrt() / k;
        let (_, se_seeds) = mean_se(&vals);
        eprintln!(
            "IMP ae9 [{setting}] {mat:?} {mm} mm ({seeds}×{n}): {mean:.5e} ± {se_runs:.2e} \
             (seed scatter {se_seeds:.2e}) T {secs:.1} s FOM {:.3e}",
            1.0 / ((se_runs / mean).powi(2) * secs)
        );
    }
}

/// Unbiasedness probe with no tally at all (so the roulette fires on every
/// confined electron): `e0` electrons isotropic from the centre of a `mat` ball
/// of radius `r`; per-history energy carried out of the ball (bremsstrahlung).
#[test]
#[ignore = "unbiasedness probe; run explicitly"]
fn confined_electron_escape_energy() {
    let path = Path::new(LIB);
    if !path.join("multigroup_coupled.h5").is_file() {
        return;
    }
    let data = MultigroupData::load(path).expect("mg");
    let tables = PhysicsTables::load(path).expect("tables");
    let xs = MultigroupXs::for_species(&data, ParticleType::Electron).expect("xs");
    let n = env_usize("SRTC_IMP_HIST", 400_000);
    let w = MaterialKind::from_str("tungsten").expect("W");
    for (mat, r, e0) in [(MaterialKind::Al, 1.0, 1.0), (w, 0.5, 2.0)] {
        let (id, rho) = (mat.id(), mat.density_g_cm3());
        let geom = geometry::parse_geometry(&format!(
            "10 {id} -{rho} -1 imp=1.0\n20 0 1 -9 imp=1.0\n30 0 9 imp=0.0\nc\n1 so {r}\n9 so 20\n"
        ))
        .expect("ball");
        let wcfg = WeightConfig::default();
        let mut res = Vec::new();
        for on in [false, true] {
            let o = TrackOptions {
                max_collisions: 10_000,
                electron_range_roulette: on,
                ..Default::default()
            };
            let chunks = 96usize;
            let per = n.div_ceil(chunks);
            let t0 = Instant::now();
            let v: Vec<f64> = (0..chunks)
                .into_par_iter()
                .flat_map_iter(|c| {
                    let mut bank = DetectorBank::new();
                    let mut rng =
                        ChaCha8Rng::seed_from_u64(77 + c as u64 + if on { 1_000_000 } else { 0 });
                    let mut out = Vec::with_capacity(per);
                    for _ in 0..per {
                        let mu: f64 = 2.0 * rand::Rng::gen::<f64>(&mut rng) - 1.0;
                        let phi: f64 = std::f64::consts::TAU * rand::Rng::gen::<f64>(&mut rng);
                        let s = (1.0 - mu * mu).sqrt();
                        let dir = DVec3::new(s * phi.cos(), s * phi.sin(), mu);
                        let mut stack = vec![Particle::new(
                            DVec3::ZERO,
                            dir,
                            e0,
                            ParticleType::Electron,
                            TransportMode::Forward,
                            1.0,
                        )];
                        let mut esc = 0.0;
                        while let Some(mut p) = stack.pop() {
                            let rr = track_particle_3d(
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
                            if p.weight > 0.0 && p.position.length() > r {
                                esc += p.weight * p.energy;
                            }
                            stack.extend(rr.secondaries);
                        }
                        out.push(esc);
                    }
                    out
                })
                .collect();
            let t = t0.elapsed().as_secs_f64();
            let (m, se) = mean_se(&v);
            res.push((m, se, t));
        }
        let ((m0, s0, t0), (m1, s1, t1)) = (res[0], res[1]);
        eprintln!(
            "ESC {mat:?} r {r} {e0} MeV e-: off {m0:.5e} ± {s0:.1e} ({t0:.1} s) on {m1:.5e} ± \
             {s1:.1e} ({t1:.1} s) on/off {:.4} Δ/σ {:+.2}",
            m1 / m0,
            (m1 - m0) / (s0 * s0 + s1 * s1).sqrt()
        );
    }
}
