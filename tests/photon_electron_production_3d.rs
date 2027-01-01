//! Photon → electron production in the 3D multigroup stack (forward + adjoint).
//!
//! A photon collision in the multigroup library has two parts: the like-particle
//! scatter row (Compton's scattered photon, `same = σ_C`) and the γ→e
//! production row (`cross = σ_C + σ_pe + 2·σ_pair` — the Compton recoil, the
//! photo-electron and both pair leptons), with `σ_t = σ_C + σ_pe + σ_pair`.
//! The primary takes implicit capture `w·same/σ_t`; the electrons are banked
//! as an expected-value secondary at the PRE-capture weight `w·cross/σ_t`, the
//! same construction as `bank_annihilation_photons`.
//!
//! What is gated here:
//!
//! 1. **Forward collision estimator = track-length estimator** for the γ→e
//!    production: the banked electron weight equals `Σ_g cross(g)·TL_g` on the
//!    same histories, in tungsten at 0.1, 1 and 6 MeV (photoelectric, Compton and
//!    pair dominated) and aluminium at 1 MeV. Before 2026-11-28 the electron
//!    carried Compton's rate (`same/cross` of the truth: 0.019 / 0.56 / 0.33 in W).
//! 2. **Energy balance**: a monoenergetic photon point source in a large ball;
//!    energy deposited + energy escaping = source energy. The photon used to
//!    score `E − E′` locally at every Compton scatter AND bank the recoil electron
//!    that carries the same energy.
//! 3. **Adjoint forced conversion = transposed rate**: the γ†→e† daughters an
//!    adjoint photon banks equal `Σ_g cross_adj(g)·TL_g` (the per-cm expectation
//!    `cross·w`), the adjoint mirror of gate 1 — for the collision estimator and
//!    for the default track-length estimator of adjoint photons
//!    (`SRTC_ADJ_TL_CONV`, one exit-biased daughter per flight segment).
//! 4. **Full coupled transport conserves energy**: photon and electron point
//!    sources, every secondary transported, volumetric dose + escape = E0. This
//!    also covers the forward electron's step dose, which scored
//!    `S(E_after)·ρ·step` against a CSD step that lost `S(E_before)·ρ·step`
//!    (1.72× E0 for a 0.1 MeV electron stopping in Al).
//! 5. **Daughter birth roulette is unbiased**: gates 1 and 3 bank every
//!    daughter (they check the expected-value construction); with the default
//!    `SRTC_CONV_DAUGHTER_ROULETTE` birth roulette on, the same identities hold
//!    within 4σ. Gates 2 and 4 run with it on.
//! 6. **Electron range roulette is unbiased** (`SRTC_E_RANGE_ROULETTE`,
//!    `mc3d::importance`): electrons confined to a ball contribute outside it
//!    only through bremsstrahlung; the energy escaping a bare ball (electron
//!    sources, Al and W) and the Si-shell dose around an Al ball (photon
//!    source) agree with the birth roulette on and off within 4σ. (Gates 1–5
//!    score in the ball itself, where the roulette never fires.)

#![cfg(feature = "geometry_3d")]

use std::str::FromStr;

use geometry::DVec3;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::mc3d::config::WeightConfig;
use srtc_rs::mc3d::detector::{DetectorBank, VolumetricDetector};
use srtc_rs::mc3d::mgxs::{CrossSections, MultigroupXs};
use srtc_rs::mc3d::particle::Particle;
use srtc_rs::mc3d::track::{track_particle_3d, TrackOptions};
use srtc_rs::mc3d::{ParticleType, TransportMode};
use srtc_rs::physics::{MaterialKind, PhysicsTables};

const LIB: &str = "data/processed/jendl-5";

fn library() -> Option<MultigroupData> {
    let path = std::path::Path::new(LIB);
    if !path.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("multigroup library ({LIB}) unavailable"));
        return None;
    }
    Some(MultigroupData::load(path).expect("multigroup library"))
}

fn tungsten() -> MaterialKind {
    MaterialKind::from_str("tungsten").expect("tungsten in the compendium")
}

/// A solid ball of `mat`, radius `r` cm (region 0), in a void.
fn ball(mat: MaterialKind, r: f64) -> geometry::Geometry {
    let id = mat.id();
    let rho = mat.density_g_cm3();
    let outer = r + 10.0;
    geometry::parse_geometry(&format!(
        "10 {id} -{rho} -1 imp=1.0\n20 0 1 -9 imp=1.0\n30 0 9 imp=0.0\nc\n1 so {r}\n9 so {outer}\n"
    ))
    .expect("parse ball")
}

fn opts() -> TrackOptions {
    TrackOptions {
        max_collisions: 10_000,
        ..Default::default()
    }
}

/// Gates 1 and 3 measure the expected-value conversion itself, so they bank
/// every daughter at `w·cross/σ_coll`: the birth roulette that follows it
/// (`SRTC_CONV_DAUGHTER_ROULETTE`) is a separate, unbiased game with its own
/// gate (`conversion_daughter_roulette_is_unbiased`), and on adjoint electrons'
/// photon daughters (cross/σ_coll ~ 1e-3) it multiplies this per-history
/// variance ~50×.
fn expected_value_only(o: TrackOptions) -> TrackOptions {
    TrackOptions {
        conv_daughter_roulette: false,
        ..o
    }
}

fn isotropic(rng: &mut ChaCha8Rng) -> DVec3 {
    let mu: f64 = 2.0 * rng.gen::<f64>() - 1.0;
    let phi: f64 = std::f64::consts::TAU * rng.gen::<f64>();
    let s = (1.0 - mu * mu).max(0.0).sqrt();
    DVec3::new(s * phi.cos(), s * phi.sin(), mu)
}

fn mean_se(xs: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let m = xs.iter().sum::<f64>() / n;
    let v = xs.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (n - 1.0);
    (m, (v / n).sqrt())
}

/// Per-history (banked cross-species weight, Σ cross·TL) for `primary` leptons
/// of energy `e0` and `mode` (forward: pencil beam from the surface; adjoint:
/// isotropic point at the centre). The banked weight counts the OTHER lepton:
/// electrons for a photon primary, photons for an electron primary.
#[allow(clippy::too_many_arguments)]
fn yield_pairs(
    data: &MultigroupData,
    mat: MaterialKind,
    r: f64,
    e0: f64,
    primary: ParticleType,
    mode: TransportMode,
    o: &TrackOptions,
    n: usize,
    seed: u64,
) -> (Vec<f64>, Vec<f64>) {
    let other = if primary == ParticleType::Photon {
        ParticleType::Electron
    } else {
        ParticleType::Photon
    };
    let xs = MultigroupXs::for_species(data, primary).expect("lepton xs");
    let m = mat.id() as usize;
    let n_total = xs.n_groups();
    let cross_cm1: Vec<f64> = (0..n_total)
        .map(|g| xs.reactive_macroscopic_cm1(g, m, mode).1)
        .collect();
    let geom = ball(mat, r);
    let wcfg = WeightConfig::default();
    let mut bank = DetectorBank::new();
    let mut vol = VolumetricDetector::new(1, "ball", 0, n_total);
    vol.region_volume = 1.0;
    vol.region_mass = 1.0;
    bank.volumetric_detectors.push(vol);
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let (mut banked_all, mut tl_all) = (Vec::with_capacity(n), Vec::with_capacity(n));
    let mut prev = 0.0;
    for _ in 0..n {
        let (pos, dir) = match mode {
            TransportMode::Forward => (DVec3::new(0.0, 0.0, -r + 1e-9), DVec3::Z),
            TransportMode::Adjoint => (DVec3::ZERO, isotropic(&mut rng)),
        };
        let mut p = Particle::new(pos, dir, e0, primary, mode, 1.0);
        let res = track_particle_3d(
            &mut p, &geom, &xs, None, &wcfg, &mut bank, None, None, o, &mut rng,
        );
        let banked: f64 = res
            .secondaries
            .iter()
            .filter(|s| s.particle_type == other)
            .map(|s| s.weight)
            .sum();
        let flux = &bank.volumetric_detectors[0].flux;
        let cum: f64 = (0..n_total).map(|g| cross_cm1[g] * flux[g]).sum();
        tl_all.push(cum - prev);
        prev = cum;
        banked_all.push(banked);
    }
    (banked_all, tl_all)
}

/// Energy bookkeeping of a full coupled forward history tree.
#[derive(Default, Debug)]
struct Balance {
    /// Energy deposited while the scoring particle was in a photon group
    /// (the photon collision's local deposit).
    dep_photon: f64,
    /// Energy deposited by electrons (track-length × stopping + local).
    dep_electron: f64,
    /// Energy carried out of the ball.
    escaped: f64,
    /// Energy of particles still alive when the collision cap stopped them.
    stuck: f64,
    /// The most any one history deposited.
    largest_history: f64,
}

/// Run `n` monoenergetic isotropic photons from the centre of a ball of `mat`,
/// transporting every secondary, and account for the energy.
fn energy_balance(
    data: &MultigroupData,
    tables: &PhysicsTables,
    mat: MaterialKind,
    r: f64,
    e0: f64,
    species: ParticleType,
    n: usize,
    seed: u64,
) -> Balance {
    let xs = MultigroupXs::for_species(data, species).expect("xs");
    let n_total = xs.n_groups();
    let n_e = xs.matrices_ref().n_e();
    let geom = ball(mat, r);
    let wcfg = WeightConfig::default();
    let o = opts();
    let mut bank = DetectorBank::new();
    let mut vol = VolumetricDetector::new(1, "ball", 0, n_total);
    vol.region_volume = 1.0;
    vol.region_mass = 1.0;
    bank.volumetric_detectors.push(vol);
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut bal = Balance::default();
    let mut deposited = 0.0;
    for _ in 0..n {
        let mut stack = vec![Particle::new(
            DVec3::ZERO,
            isotropic(&mut rng),
            e0,
            species,
            TransportMode::Forward,
            1.0,
        )];
        while let Some(mut p) = stack.pop() {
            let res = track_particle_3d(
                &mut p,
                &geom,
                &xs,
                Some(tables),
                &wcfg,
                &mut bank,
                None,
                None,
                &o,
                &mut rng,
            );
            if p.weight > 0.0 {
                if p.position.length() > r {
                    bal.escaped += p.weight * p.energy;
                } else {
                    bal.stuck += p.weight * p.energy;
                }
            }
            stack.extend(res.secondaries);
        }
        let so_far: f64 = bank.volumetric_detectors[0].dose.iter().sum();
        bal.largest_history = bal.largest_history.max(so_far - deposited);
        deposited = so_far;
    }
    let dose = &bank.volumetric_detectors[0].dose;
    bal.dep_electron = dose[..n_e].iter().sum::<f64>() / n as f64;
    bal.dep_photon = dose[n_e..].iter().sum::<f64>() / n as f64;
    bal.escaped /= n as f64;
    bal.stuck /= n as f64;
    bal
}

/// Photon-side energy budget: transport the photon generation only (the source
/// photon, its scattered photons and annihilation photons) and stop every
/// electron at birth, tallying the energy it carries. Returns, per source
/// photon, (photon local deposit, electron birth energy, escaped photon energy),
/// each with its per-history values for error bars. Independent of electron
/// transport, so it isolates the photon collision's bookkeeping.
fn photon_birth_balance(
    data: &MultigroupData,
    mat: MaterialKind,
    r: f64,
    e0: f64,
    n: usize,
    seed: u64,
) -> [Vec<f64>; 3] {
    let xs = MultigroupXs::for_species(data, ParticleType::Photon).expect("photon xs");
    let n_total = xs.n_groups();
    let n_e = xs.matrices_ref().n_e();
    let geom = ball(mat, r);
    let wcfg = WeightConfig::default();
    let o = opts();
    let mut bank = DetectorBank::new();
    let mut vol = VolumetricDetector::new(1, "ball", 0, n_total);
    vol.region_volume = 1.0;
    vol.region_mass = 1.0;
    bank.volumetric_detectors.push(vol);
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut out: [Vec<f64>; 3] = Default::default();
    let mut prev_dep = 0.0;
    for _ in 0..n {
        let (mut born_e, mut escaped) = (0.0, 0.0);
        let mut stack = vec![Particle::new(
            DVec3::ZERO,
            isotropic(&mut rng),
            e0,
            ParticleType::Photon,
            TransportMode::Forward,
            1.0,
        )];
        while let Some(mut p) = stack.pop() {
            let res = track_particle_3d(
                &mut p, &geom, &xs, None, &wcfg, &mut bank, None, None, &o, &mut rng,
            );
            if p.weight > 0.0 && p.position.length() > r {
                escaped += p.weight * p.energy;
            }
            for s in res.secondaries {
                if s.particle_type == ParticleType::Electron {
                    born_e += s.weight * s.energy;
                } else {
                    stack.push(s);
                }
            }
        }
        let dep_cum: f64 = bank.volumetric_detectors[0].dose[n_e..].iter().sum();
        out[0].push(dep_cum - prev_dep);
        prev_dep = dep_cum;
        out[1].push(born_e);
        out[2].push(escaped);
    }
    out
}

/// Gate 2: photon-side energy conservation. Every MeV a photon loses goes to
/// the electrons it banks (or out of the ball) and none of that is scored
/// locally as well; the one local deposit is the binding energy of a
/// photoelectric absorption, which the photo-electron does not carry.
#[test]
fn photon_energy_goes_to_electrons_once() {
    let Some(data) = library() else { return };
    for (k, (mat, r, e0)) in [
        (MaterialKind::Al, 30.0, 1.0),
        (MaterialKind::Al, 30.0, 0.1),
        (tungsten(), 5.0, 1.0),
        (tungsten(), 5.0, 6.0),
        // Just above tungsten's K edge (69.5 keV): most of the photon's energy
        // is the K-shell binding energy, which the photo-electron does not
        // carry and the collision deposits on the spot.
        (tungsten(), 5.0, 0.1),
    ]
    .into_iter()
    .enumerate()
    {
        let [dep, born, esc] = photon_birth_balance(&data, mat, r, e0, 4000, 31 + k as u64);
        let total: Vec<f64> = (0..dep.len()).map(|i| dep[i] + born[i] + esc[i]).collect();
        let (d, _) = mean_se(&dep);
        let (b, _) = mean_se(&born);
        let (x, _) = mean_se(&esc);
        let (t, st) = mean_se(&total);
        let ratio = t / e0;
        eprintln!(
            "{mat:?} r={r} cm, {e0} MeV photon: local {:.4} + electrons born {:.4} + escaped \
             {:.4} = {ratio:.4} ± {:.4} of E0",
            d / e0,
            b / e0,
            x / e0,
            st / e0
        );
        let (lo, hi) = srtc_rs::testsupport::record_ratio(
            &format!("{mat:?} {e0} MeV photon energy budget (local + e⁻ born + escaped) / E0"),
            ratio,
            0.95,
            1.05,
        );
        // Group-representative energies (the electron at its group's energy,
        // not the kernel's exact recoil) are the only non-statistical slack.
        assert!(
            (lo..=hi).contains(&ratio),
            "{mat:?} {e0} MeV: photon energy budget {ratio:.4} of E0 \
             (local {d:.4e}, electrons {b:.4e}, escaped {x:.4e})"
        );
        // The only energy a photon collision leaves on the spot is the binding
        // energy of the subshell a photoelectric absorption empties, less what
        // leaves as fluorescence: under 2 keV per absorption in aluminium. The
        // 100 keV tungsten row sits just above the 69.5 keV K edge. All of that
        // stayed until 2026-12-29 (over half of the photon's energy); 96%
        // of K vacancies now emit an X-ray, and what is left is the L and M
        // shells' and the Auger share (0.17, issue #28).
        let local_max = match (mat == MaterialKind::Al, e0 < 0.5) {
            (true, false) => 0.01,
            (true, true) => 0.03,
            (false, false) => 0.12,
            (false, true) => 0.25,
        };
        assert!(
            d / e0 < local_max,
            "{mat:?} {e0} MeV: photon collisions deposit {:.4} of E0 locally (limit {local_max})",
            d / e0
        );
        if mat != MaterialKind::Al && e0 < 0.5 {
            assert!(
                d / e0 > 0.10,
                "{mat:?} {e0} MeV: only {:.4} of E0 left as binding energy",
                d / e0
            );
        }
    }
}

/// Gate 1: forward γ→e production, collision vs track-length estimator.
#[test]
fn forward_photon_electron_yield_matches_track_length() {
    let Some(data) = library() else { return };
    let cases: [(MaterialKind, f64, f64); 4] = [
        (tungsten(), 2.0, 0.1),
        (tungsten(), 2.0, 1.0),
        (tungsten(), 2.0, 6.0),
        (MaterialKind::Al, 10.0, 1.0),
    ];
    for (k, (mat, r, e0)) in cases.into_iter().enumerate() {
        let (banked, tl) = yield_pairs(
            &data,
            mat,
            r,
            e0,
            ParticleType::Photon,
            TransportMode::Forward,
            &expected_value_only(opts()),
            20_000,
            7 + k as u64,
        );
        let diffs: Vec<f64> = banked.iter().zip(&tl).map(|(b, t)| b - t).collect();
        let (b, sb) = mean_se(&banked);
        let (t, _) = mean_se(&tl);
        let (d, sd) = mean_se(&diffs);
        let ratio = b / t;
        eprintln!(
            "{mat:?} {e0} MeV: banked γ→e {b:.5e} ± {sb:.1e}/source, Σ cross·TL {t:.5e}, \
             ratio {ratio:.4}, difference {:.1}σ",
            d / sd
        );
        let (lo, hi) = srtc_rs::testsupport::record_ratio(
            &format!("{mat:?} {e0} MeV forward γ→e banked / Σ cross·TL"),
            ratio,
            0.97,
            1.03,
        );
        assert!(
            d.abs() <= 4.0 * sd && (lo..=hi).contains(&ratio),
            "{mat:?} {e0} MeV: banked γ→e weight {b:.5e} ≠ Σ cross·ρ·TL {t:.5e} \
             (ratio {ratio:.4}, {:.1}σ)",
            d / sd
        );
    }
}

/// Gate 3: the adjoint forced conversion banks its daughter at the transposed
/// per-cm rate `cross_adj·w` — the PRE-capture weight. For adjoint photons
/// (γ†→e†, the transpose of an electron's bremsstrahlung) the post-capture
/// daughter carried an extra σ_s^adj/σ_t: the photon's own absorption charged to
/// a channel that belongs to the electron. Adjoint electrons (transposed
/// Compton/photo/pair, matrix path below the CH-MS floor) are checked too.
#[test]
fn adjoint_forced_conversion_is_the_transposed_rate() {
    let Some(data) = library() else { return };
    let no_chms = expected_value_only(TrackOptions {
        electron_chms: false,
        ..opts()
    });
    // The collision estimator (the per-call switch off) and, for photons, the
    // default track-length estimator (`SRTC_ADJ_TL_CONV`), whose identity with
    // Σ cross·TL is exact on segments that end in a collision and holds in
    // expectation on those that end on a surface (exit-biased point).
    let collision = TrackOptions {
        adj_photon_track_conversion: false,
        ..no_chms
    };
    let cases: [(MaterialKind, f64, f64, ParticleType, bool); 7] = [
        (tungsten(), 2.0, 0.1, ParticleType::Photon, false),
        (tungsten(), 2.0, 1.0, ParticleType::Photon, false),
        (MaterialKind::Al, 10.0, 1.0, ParticleType::Photon, false),
        (MaterialKind::Al, 1.0, 0.05, ParticleType::Electron, false),
        (tungsten(), 2.0, 0.1, ParticleType::Photon, true),
        (tungsten(), 2.0, 1.0, ParticleType::Photon, true),
        (MaterialKind::Al, 10.0, 1.0, ParticleType::Photon, true),
    ];
    // With the estimator switched off process-wide the track-length cases
    // would just repeat the collision ones under a wrong label.
    let tl_off = std::env::var("SRTC_ADJ_TL_CONV").is_ok_and(|v| v.trim() == "0");
    for (k, (mat, r, e0, primary, track_length)) in cases.into_iter().enumerate() {
        if track_length && tl_off {
            continue;
        }
        let o = if track_length { &no_chms } else { &collision };
        let est = if track_length { " (track-length)" } else { "" };
        let (banked, tl) = yield_pairs(
            &data,
            mat,
            r,
            e0,
            primary,
            TransportMode::Adjoint,
            o,
            20_000,
            101 + k as u64,
        );
        let diffs: Vec<f64> = banked.iter().zip(&tl).map(|(b, t)| b - t).collect();
        let (b, sb) = mean_se(&banked);
        let (t, _) = mean_se(&tl);
        let (d, sd) = mean_se(&diffs);
        let ratio = b / t;
        eprintln!(
            "adjoint{est} {primary:?} {mat:?} {e0} MeV: banked conversion {b:.5e} ± {sb:.1e}, \
             Σ cross_adj·TL {t:.5e}, ratio {ratio:.4}, difference {:.1}σ",
            d / sd
        );
        let (lo, hi) = srtc_rs::testsupport::record_ratio(
            &format!("adjoint {primary:?} {mat:?} {e0} MeV conversion banked / Σ cross·TL{est}"),
            ratio,
            0.97,
            1.03,
        );
        assert!(
            d.abs() <= 4.0 * sd && (lo..=hi).contains(&ratio),
            "adjoint {primary:?} {mat:?} {e0} MeV: banked {b:.5e} ≠ Σ cross_adj·TL {t:.5e} \
             (ratio {ratio:.4}, {:.1}σ)",
            d / sd
        );
    }
}

/// The test's own seed, or `SRTC_REF_SEED`.
fn ref_seed(default: u64) -> u64 {
    std::env::var("SRTC_REF_SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(default)
}

/// Gate 4: full coupled transport conserves energy. A monoenergetic photon or
/// electron point source in a ball (escape small): volumetric dose + escaping
/// energy = E0. Before 2026-11-28 a 1 MeV photon in 30 cm of Al deposited 2.05×
/// its energy (the photon's local `E − E′` beside the recoil electron's) and a
/// 0.1 MeV electron 1.72× (its step dose read `S(E_after)·ρ·step`, the CSD step
/// lost `S(E_before)·ρ·step`); W at 6 MeV read 0.71 (photo-electrons and pair
/// leptons at Compton's weight).
#[test]
fn coupled_transport_conserves_energy() {
    let Some(data) = library() else { return };
    let tables = PhysicsTables::load(std::path::Path::new(LIB)).expect("pointwise tables");
    let g = ParticleType::Photon;
    let e = ParticleType::Electron;
    for (mat, r, e0, sp) in [
        (MaterialKind::Al, 30.0, 1.0, g),
        (MaterialKind::Al, 30.0, 0.1, g),
        (tungsten(), 5.0, 1.0, g),
        (tungsten(), 5.0, 6.0, g),
        (MaterialKind::Al, 30.0, 1.0, e),
        (MaterialKind::Al, 30.0, 0.1, e),
        (tungsten(), 5.0, 1.0, e),
    ] {
        let b = energy_balance(&data, &tables, mat, r, e0, sp, 4000, ref_seed(99));
        let total = b.dep_photon + b.dep_electron + b.escaped + b.stuck;
        eprintln!(
            "{sp:?} {mat:?} r={r} cm, {e0} MeV: photon-local {:.4} + electron {:.4} + escaped {:.4} \
             + stuck {:.4} = {:.4} of E0",
            b.dep_photon / e0,
            b.dep_electron / e0,
            b.escaped / e0,
            b.stuck / e0,
            total / e0
        );
        let ratio = total / e0;
        // Electrons close to 0.4% or better. Photons carry the group-
        // representative slack of their secondaries: over five seeds Al 1 and
        // 0.1 MeV read 0.970, W 1 MeV 0.976 and W 6 MeV 1.030, one run
        // scattering by 0.010 (2026-12-31). 3% + 4σ. At 0.1 MeV most of the
        // 3% is `slow_electrons_deposit_all_their_energy`.
        let tol = if sp == e { 0.01 } else { 0.07 };
        let (lo, hi) = srtc_rs::testsupport::record_ratio(
            &format!("{sp:?} {mat:?} {e0} MeV full-transport energy (deposit + escape) / E0"),
            ratio,
            1.0 - tol,
            1.0 + tol,
        );
        assert!(
            (lo..=hi).contains(&ratio),
            "{sp:?} {mat:?} {e0} MeV: deposited + escaped = {ratio:.4} of E0"
        );
    }
}

/// Electrons of 5 and 10 keV stop in Al and leave all their energy there.
#[test]
#[ignore = "known fault: a stopping electron loses ~0.43 keV (5 keV: 0.917 of E0, 10 keV: 0.957, right value 1): in the lowest group csda_neighbor_element (src/mc3d/mgxs.rs) has no neighbour to exclude, so slowing down counts as absorption and its energy is not deposited"]
fn slow_electrons_deposit_all_their_energy() {
    let Some(data) = library() else { return };
    let tables = PhysicsTables::load(std::path::Path::new(LIB)).expect("pointwise tables");
    for e0 in [0.005, 0.01] {
        let b = energy_balance(
            &data,
            &tables,
            MaterialKind::Al,
            30.0,
            e0,
            ParticleType::Electron,
            4000,
            ref_seed(5),
        );
        let ratio = (b.dep_photon + b.dep_electron + b.escaped + b.stuck) / e0;
        eprintln!("electron {e0} MeV in Al: {ratio:.4} of E0");
        assert!(
            (ratio - 1.0).abs() < 0.01,
            "electron {e0} MeV: {ratio:.4} of E0"
        );
    }
}

/// Gate 4b (issue #118): a proton or light ion that stops deposits what it
/// brought in, less what reactions spend on binding or send out of the ball.
/// Until 2026-12-25 each step scored `S(E_after)·ρ·step` (30 MeV protons 1.004
/// in Al with that deficit included), the last 0.1 MeV per nucleon was dropped
/// (1 MeV protons 0.91), and one reaction product carried the weight of all.
#[test]
fn stopped_protons_and_ions_conserve_energy() {
    let Some(data) = library() else { return };
    let tables = PhysicsTables::load(std::path::Path::new(LIB)).expect("pointwise tables");
    let (p, alpha) = (ParticleType::Proton, ParticleType::Alpha);
    // (E0, lowest share of it deposited in 2 cm of Al).
    for (sp, e0, low) in [
        (p, 1.0, 0.9999),
        (p, 5.0, 0.9995),
        (p, 30.0, 0.985),
        (alpha, 40.0, 0.999),
        (alpha, 100.0, 0.985),
    ] {
        let b = energy_balance(&data, &tables, MaterialKind::Al, 2.0, e0, sp, 5_000, 7);
        let ratio = (b.dep_photon + b.dep_electron) / e0;
        let largest = b.largest_history / e0;
        eprintln!("{sp:?} {e0} MeV in Al: deposits {ratio:.4} of E0, largest history {largest:.2}");
        let (lo, hi) = srtc_rs::testsupport::record_ratio(
            &format!("{sp:?} Al {e0} MeV stopped: deposit / E0"),
            ratio,
            low,
            1.0005,
        );
        assert!(
            (lo..=hi).contains(&ratio),
            "{sp:?} {e0} MeV: {ratio:.4} of E0"
        );
        assert!(
            b.stuck == 0.0,
            "{sp:?} {e0} MeV: histories ran out of steps"
        );
        // Products are drawn from the mean spectrum, so one reaction may exceed
        // E0; a single product standing for all of them reached 8.
        assert!(
            largest < 4.0,
            "{sp:?} {e0} MeV: one history {largest:.2} E0"
        );
    }
}

/// Gate 5: the conversion-daughter birth roulette (default on) leaves gates 1
/// and 3 unbiased. Same cases, roulette on: banked weight − Σ cross·TL within
/// 4σ of zero on the same histories. Survivors carry the parent's survival
/// weight, so the per-history spread is larger than gates 1/3 (adjoint 0.05 MeV
/// electrons in Al: ~8× the standard error) and the 3% band of those gates —
/// which still holds for the photon cases — is reported, not asserted.
#[test]
fn conversion_daughter_roulette_is_unbiased() {
    let Some(data) = library() else { return };
    let no_chms = TrackOptions {
        electron_chms: false,
        ..opts()
    };
    assert!(no_chms.conv_daughter_roulette && opts().conv_daughter_roulette);
    let cases: [(
        MaterialKind,
        f64,
        f64,
        ParticleType,
        TransportMode,
        &TrackOptions,
    ); 8] = [
        (
            tungsten(),
            2.0,
            0.1,
            ParticleType::Photon,
            TransportMode::Forward,
            &opts(),
        ),
        (
            tungsten(),
            2.0,
            1.0,
            ParticleType::Photon,
            TransportMode::Forward,
            &opts(),
        ),
        (
            tungsten(),
            2.0,
            6.0,
            ParticleType::Photon,
            TransportMode::Forward,
            &opts(),
        ),
        (
            MaterialKind::Al,
            10.0,
            1.0,
            ParticleType::Photon,
            TransportMode::Forward,
            &opts(),
        ),
        (
            tungsten(),
            2.0,
            0.1,
            ParticleType::Photon,
            TransportMode::Adjoint,
            &no_chms,
        ),
        (
            tungsten(),
            2.0,
            1.0,
            ParticleType::Photon,
            TransportMode::Adjoint,
            &no_chms,
        ),
        (
            MaterialKind::Al,
            10.0,
            1.0,
            ParticleType::Photon,
            TransportMode::Adjoint,
            &no_chms,
        ),
        (
            MaterialKind::Al,
            1.0,
            0.05,
            ParticleType::Electron,
            TransportMode::Adjoint,
            &no_chms,
        ),
    ];
    for (k, (mat, r, e0, primary, mode, o)) in cases.into_iter().enumerate() {
        let (banked, tl) = yield_pairs(&data, mat, r, e0, primary, mode, o, 20_000, 501 + k as u64);
        let diffs: Vec<f64> = banked.iter().zip(&tl).map(|(b, t)| b - t).collect();
        let (b, sb) = mean_se(&banked);
        let (t, _) = mean_se(&tl);
        let (d, sd) = mean_se(&diffs);
        eprintln!(
            "roulette on, {mode:?} {primary:?} {mat:?} {e0} MeV: banked {b:.5e} ± {sb:.1e}, \
             Σ cross·TL {t:.5e}, ratio {:.4}, difference {:.1}σ",
            b / t,
            d / sd
        );
        assert!(
            d.abs() <= 4.0 * sd,
            "{mode:?} {primary:?} {mat:?} {e0} MeV with the daughter roulette: banked {b:.5e} \
             vs Σ cross·TL {t:.5e} ({:.1}σ)",
            d / sd
        );
    }
}

/// A ball of `mat` (radius `r`, region 0) inside a 0.5 cm Si shell (region 1),
/// in a void.
fn ball_in_si_shell(mat: MaterialKind, r: f64) -> geometry::Geometry {
    let (id, rho) = (mat.id(), mat.density_g_cm3());
    let (si, rsi) = (MaterialKind::Si.id(), MaterialKind::Si.density_g_cm3());
    let r2 = r + 0.5;
    let outer = r2 + 10.0;
    geometry::parse_geometry(&format!(
        "10 {id} -{rho} -1 imp=1.0\n11 {si} -{rsi} 1 -2 imp=1.0\n20 0 2 -9 imp=1.0\n\
         30 0 9 imp=0.0\nc\n1 so {r}\n2 so {r2}\n9 so {outer}\n"
    ))
    .expect("parse ball in shell")
}

/// What gate 6 scores per history.
#[derive(Clone, Copy)]
enum Gate6Score {
    /// Energy carried out of the bare ball (no tally anywhere, so every
    /// confined electron is rouletted).
    Escape,
    /// Dose in the Si shell around the ball (volumetric tally on region 1).
    ShellDose,
}

/// Per-history scores for `n` isotropic `species` sources of `e0` at the
/// centre of a `mat` ball of radius `r`, every secondary transported, run in
/// 48 independent chunks.
#[allow(clippy::too_many_arguments)]
fn gate6_scores(
    data: &MultigroupData,
    tables: &PhysicsTables,
    mat: MaterialKind,
    r: f64,
    e0: f64,
    species: ParticleType,
    what: Gate6Score,
    o: &TrackOptions,
    n: usize,
    seed: u64,
) -> Vec<f64> {
    use rayon::prelude::*;
    let xs = MultigroupXs::for_species(data, species).expect("xs");
    let geom = match what {
        Gate6Score::Escape => ball(mat, r),
        Gate6Score::ShellDose => ball_in_si_shell(mat, r),
    };
    let wcfg = WeightConfig::default();
    let chunks = 48usize;
    let per = n.div_ceil(chunks);
    (0..chunks)
        .into_par_iter()
        .flat_map_iter(|c| {
            let mut bank = DetectorBank::new();
            if matches!(what, Gate6Score::ShellDose) {
                let mut vol = VolumetricDetector::new(1, "shell", 1, xs.n_groups());
                vol.region_volume = 1.0;
                vol.region_mass = 1.0;
                bank.volumetric_detectors.push(vol);
            }
            let mut rng = ChaCha8Rng::seed_from_u64(seed * 1_000 + c as u64);
            let mut out = Vec::with_capacity(per);
            let mut prev = 0.0;
            for _ in 0..per {
                let mut source = Particle::new(
                    DVec3::ZERO,
                    isotropic(&mut rng),
                    e0,
                    species,
                    TransportMode::Forward,
                    1.0,
                );
                // The roulette plays only photon-born electrons: label the
                // electron source as one (a recoil at the centre of the ball).
                source.crossed_species = true;
                let mut stack = vec![source];
                let mut escaped = 0.0;
                while let Some(mut p) = stack.pop() {
                    let res = track_particle_3d(
                        &mut p,
                        &geom,
                        &xs,
                        Some(tables),
                        &wcfg,
                        &mut bank,
                        None,
                        None,
                        o,
                        &mut rng,
                    );
                    if p.weight > 0.0 && p.position.length() > r {
                        escaped += p.weight * p.energy;
                    }
                    stack.extend(res.secondaries);
                }
                out.push(match what {
                    Gate6Score::Escape => escaped,
                    Gate6Score::ShellDose => {
                        let cum: f64 = bank.volumetric_detectors[0].dose.iter().sum();
                        let d = cum - prev;
                        prev = cum;
                        d
                    }
                });
            }
            out
        })
        .collect()
}

/// Gate 6: the forward electron range roulette (`SRTC_E_RANGE_ROULETTE`,
/// `mc3d::importance`) is unbiased. Electrons born at the centre of a W / Al
/// ball (labelled photon-born, the only kind the roulette plays) cannot leave
/// it, so everything they contribute outside is their
/// bremsstrahlung — exactly what the roulette plays with: the energy carried
/// out of a bare ball (no tally, so every such electron is rouletted), and the
/// dose in a Si shell around an Al ball from a photon source (the realistic
/// case: Compton recoils deep in the ball rouletted, those near the shell
/// not). Roulette off (per call) vs on (the process default), independent
/// seeds, within 4σ; skipped when the process has it switched off.
#[test]
fn electron_range_roulette_is_unbiased() {
    let Some(data) = library() else { return };
    if !srtc_rs::mc3d::importance::electron_range_roulette_enabled() {
        // A configuration choice, not missing data: `note_skip` would fail
        // under SRTC_REQUIRE_DATA.
        eprintln!("skip: SRTC_E_RANGE_ROULETTE=0 (nothing to compare)");
        return;
    }
    let tables = PhysicsTables::load(std::path::Path::new(LIB)).expect("tables");
    let off = TrackOptions {
        electron_range_roulette: false,
        ..opts()
    };
    let on = opts();
    let scale = std::env::var("SRTC_GATE6_SCALE")
        .ok()
        .and_then(|v| v.parse::<f64>().ok())
        .unwrap_or(1.0);
    for (k, (mat, r, e0, species, what, n)) in [
        (
            MaterialKind::Al,
            1.0,
            1.0,
            ParticleType::Electron,
            Gate6Score::Escape,
            100_000usize,
        ),
        (
            tungsten(),
            0.5,
            2.0,
            ParticleType::Electron,
            Gate6Score::Escape,
            40_000,
        ),
        (
            MaterialKind::Al,
            3.0,
            1.0,
            ParticleType::Photon,
            Gate6Score::ShellDose,
            100_000,
        ),
    ]
    .into_iter()
    .enumerate()
    {
        let n = ((n as f64) * scale) as usize;
        let seed = 900 + 10 * k as u64;
        let t0 = std::time::Instant::now();
        let a = gate6_scores(&data, &tables, mat, r, e0, species, what, &off, n, seed);
        let ta = t0.elapsed().as_secs_f64();
        let t0 = std::time::Instant::now();
        let b = gate6_scores(&data, &tables, mat, r, e0, species, what, &on, n, seed + 1);
        let tb = t0.elapsed().as_secs_f64();
        let (ma, sa) = mean_se(&a);
        let (mb, sb) = mean_se(&b);
        let z = (mb - ma) / (sa * sa + sb * sb).sqrt();
        let label = match what {
            Gate6Score::Escape => "escaping energy",
            Gate6Score::ShellDose => "Si shell dose",
        };
        eprintln!(
            "range roulette, {species:?} {e0} MeV in {mat:?} r {r} cm, {label}: off {ma:.5e} ± \
             {sa:.1e} ({ta:.1} s), on {mb:.5e} ± {sb:.1e} ({tb:.1} s), on/off {:.4}, {z:+.2}σ, \
             FOM ×{:.2}",
            mb / ma,
            (sa * sa * ta) / (sb * sb * tb)
        );
        assert!(
            z.abs() <= 4.0,
            "{species:?} {e0} MeV in {mat:?} ({label}): roulette on {mb:.5e} vs off {ma:.5e} \
             ({z:+.2}σ)"
        );
    }
}
