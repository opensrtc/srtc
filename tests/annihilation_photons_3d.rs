//! Positron-annihilation photons in the 3D multigroup stack (forward + adjoint).
//!
//! Pair production makes two 0.511 MeV photons per event (the positron
//! annihilating at rest at the vertex). The multigroup library carries them as
//! a separate production vector `A(g) = 2·Σ_pair(g)` (format 2,
//! `MultigroupMatrices::annihilation_gamma`), and `track.rs` banks them as
//! expected-value secondaries at every photon collision: forward, two
//! back-to-back 0.511 MeV photons of weight `w·A/(2σ_coll)` each; adjoint, the
//! transpose — an adjoint photon in the 0.511 MeV group banks one adjoint
//! photon of weight `w·ΣA/σ_coll` with its origin group drawn ∝ `A(g)`.
//!
//! What is gated here, in order of independence from the implementation:
//!
//! 1. **Line strength vs analytic first collision**, against the POINTWISE pair
//!    cross section (`em_photon.h5`, a different pipeline from the multigroup
//!    build): a 6 MeV pencil beam through a thin tungsten ball must make
//!    `2·μ_pair·ρ·L·(1 − e^{−μ_t ρ L})/(μ_t ρ L)` annihilation photons per source.
//! 2. **Forward collision estimator = track-length estimator**: the banked
//!    annihilation weight must equal `Σ_g A(g)·ρ·(track length in g)` scored on
//!    the same histories — an identity in expectation, so the comparison is on
//!    the per-history difference and is tight.
//! 3. **Adjoint = transpose**: the adjoint daughters landing in each origin
//!    group must equal `A(g)·ρ·(adjoint track length in the 0.511 MeV group)`,
//!    group by group — i.e. the forward g → 0.511 rate read backwards.

#![cfg(feature = "geometry_3d")]

use std::str::FromStr;

use geometry::DVec3;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use srtc_rs::adjoint::MultigroupData;
use srtc_rs::mc3d::config::WeightConfig;
use srtc_rs::mc3d::detector::{DetectorBank, VolumetricDetector};
use srtc_rs::mc3d::mgxs::{CrossSections, MultigroupXs, ANNIHILATION_PHOTON_MEV};
use srtc_rs::mc3d::particle::Particle;
use srtc_rs::mc3d::track::{track_particle_3d, TrackOptions};
use srtc_rs::mc3d::{ParticleType, TransportMode};
use srtc_rs::physics::{MaterialKind, PhysicsTables};

const LIB: &str = "data/processed/jendl-5";
const BEAM_MEV: f64 = 6.0;

fn library() -> Option<MultigroupData> {
    let path = std::path::Path::new(LIB);
    if !path.join("multigroup_coupled.h5").is_file() {
        srtc_rs::testsupport::note_skip(&format!("multigroup library ({LIB}) unavailable"));
        return None;
    }
    let data = MultigroupData::load(path).expect("multigroup library");
    let w = tungsten().id();
    let Some(m) = data.material(w) else {
        srtc_rs::testsupport::note_skip("tungsten not in the multigroup library");
        return None;
    };
    assert!(
        m.has_annihilation(),
        "the library predates the annihilation term (format < 2): rebuild it with \
         `srtc data build-multigroup`"
    );
    Some(data)
}

fn tungsten() -> MaterialKind {
    MaterialKind::from_str("tungsten").expect("tungsten in the compendium")
}

/// A solid tungsten ball of radius `r` cm (region 0) in a void.
fn tungsten_ball(r: f64) -> geometry::Geometry {
    let id = tungsten().id();
    let rho = tungsten().density_g_cm3();
    geometry::parse_geometry(&format!(
        "10 {id} -{rho} -1 imp=1.0\n20 0 1 -9 imp=1.0\n30 0 9 imp=0.0\nc\n1 so {r}\n9 so 60.0\n"
    ))
    .expect("parse tungsten ball")
}

fn opts() -> TrackOptions {
    TrackOptions {
        max_collisions: 10_000,
        ..Default::default()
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

/// Forward annihilation photons banked by one primary (energy exactly 0.511 MeV;
/// no other forward photon secondary is born at that energy).
fn banked_forward(secs: &[Particle]) -> f64 {
    secs.iter()
        .filter(|s| {
            s.particle_type == ParticleType::Photon
                && (s.energy - ANNIHILATION_PHOTON_MEV).abs() < 1e-12
        })
        .map(|s| s.weight)
        .sum()
}

/// Gate 1: the 0.511 MeV line strength of a thin tungsten target against the
/// analytic first-collision estimate from the POINTWISE pair cross section.
#[test]
fn thin_tungsten_target_makes_two_photons_per_pair_event() {
    let Some(data) = library() else { return };
    let tables = PhysicsTables::load(std::path::Path::new(LIB)).expect("pointwise tables");
    let w = tungsten();
    let rho = w.density_g_cm3();
    let (_pe, _compton, pair) = tables
        .photon_partials_cm2_g(w, BEAM_MEV)
        .expect("tungsten photon partials");
    let mu_t = tables.photon_total_cm2_g(w, BEAM_MEV).expect("total");

    // The library's 2·Σ_pair at the beam group against the pointwise pair σ.
    let xs = MultigroupXs::for_species(&data, ParticleType::Photon).expect("photon xs");
    let g0 = xs.group_of_energy_for(BEAM_MEV, ParticleType::Photon);
    let a_lib = xs.annihilation_production_cm1(g0, w.id() as usize) / rho;
    eprintln!(
        "W @ {BEAM_MEV} MeV: library A/2 = {:.5} cm²/g, pointwise σ_pair = {pair:.5}",
        0.5 * a_lib
    );
    assert!(
        (0.5 * a_lib / pair - 1.0).abs() < 0.03,
        "library annihilation production {a_lib} is not 2·σ_pair = {}",
        2.0 * pair
    );
    // The annihilation photon lands in the photon group containing 0.511 MeV.
    let ga = xs.annihilation_group().expect("0.511 MeV photon group");
    let m = xs.matrices_ref();
    let gl = ga - m.photon_base();
    assert!(
        m.group_bounds_g[gl + 1] <= ANNIHILATION_PHOTON_MEV * 1e6
            && ANNIHILATION_PHOTON_MEV * 1e6 <= m.group_bounds_g[gl],
        "annihilation group {gl} [{:.4e}, {:.4e}] eV does not contain 0.511 MeV",
        m.group_bounds_g[gl + 1],
        m.group_bounds_g[gl]
    );

    // Pencil beam through the centre of a thin ball: chord L = 2R.
    let r = 0.05;
    let l = 2.0 * r;
    let geom = tungsten_ball(r);
    let wcfg = WeightConfig::default();
    let o = opts();
    let n = 400_000usize;
    let mut rng = ChaCha8Rng::seed_from_u64(511);
    let mut bank = DetectorBank::new();
    let mut per_history = Vec::with_capacity(n);
    for _ in 0..n {
        let mut p = Particle::new(
            DVec3::new(0.0, 0.0, -r + 1e-9),
            DVec3::Z,
            BEAM_MEV,
            ParticleType::Photon,
            TransportMode::Forward,
            1.0,
        );
        let res = track_particle_3d(
            &mut p, &geom, &xs, None, &wcfg, &mut bank, None, None, &o, &mut rng,
        );
        per_history.push(banked_forward(&res.secondaries));
    }
    let (got, se) = mean_se(&per_history);
    let tau = mu_t * rho * l;
    let expected = 2.0 * pair * rho * l * (1.0 - (-tau).exp()) / tau;
    let ratio = got / expected;
    eprintln!(
        "thin W ({l} cm, τ = {tau:.3}): annihilation photons/source = {got:.5e} ± {se:.1e}, \
         first-collision estimate {expected:.5e}, ratio {ratio:.4} ± {:.4}",
        se / expected
    );
    let (lo, hi) = srtc_rs::testsupport::record_ratio(
        "W 6 MeV thin-target 0.511 MeV line vs first-collision estimate",
        ratio,
        0.96,
        1.06,
    );
    // Bounds: statistics ≈ 0.6% (1σ); the multigroup group average vs the
    // point σ ≤ 3% (checked above); scattered photons that pair-produce again
    // inside the ball add at most τ·(their share) ≈ +2% at τ = 0.08.
    assert!(
        (lo..=hi).contains(&ratio),
        "0.511 MeV line {got:.4e} vs first-collision {expected:.4e} (ratio {ratio:.4})"
    );
}

/// Gate 2: forward — the banked annihilation weight equals Σ_g A(g)·ρ·TL_g on the
/// same histories (collision vs track-length estimator of one reaction rate).
#[test]
fn forward_banked_weight_matches_track_length_estimator() {
    let Some(data) = library() else { return };
    let xs = MultigroupXs::for_species(&data, ParticleType::Photon).expect("photon xs");
    let mat = tungsten().id() as usize;
    let n_total = xs.n_groups();
    let a_cm1: Vec<f64> = (0..n_total)
        .map(|g| xs.annihilation_production_cm1(g, mat))
        .collect();
    assert!(a_cm1.iter().any(|&a| a > 0.0), "no annihilation production");

    // A ball thick enough to collide several times (σ ≈ 0.8/cm at 6 MeV).
    let geom = tungsten_ball(2.0);
    let wcfg = WeightConfig::default();
    let o = opts();
    let mut bank = DetectorBank::new();
    let mut vol = VolumetricDetector::new(1, "ball", 0, n_total);
    vol.region_volume = 1.0;
    vol.region_mass = 1.0;
    bank.volumetric_detectors.push(vol);
    let mut rng = ChaCha8Rng::seed_from_u64(1022);
    let n = 40_000usize;
    let (mut diffs, mut banked_all, mut tl_all) = (Vec::new(), Vec::new(), Vec::new());
    let mut prev = 0.0;
    for _ in 0..n {
        let mut p = Particle::new(
            DVec3::new(0.0, 0.0, -2.0 + 1e-9),
            DVec3::Z,
            BEAM_MEV,
            ParticleType::Photon,
            TransportMode::Forward,
            1.0,
        );
        let res = track_particle_3d(
            &mut p, &geom, &xs, None, &wcfg, &mut bank, None, None, &o, &mut rng,
        );
        let banked = banked_forward(&res.secondaries);
        let flux = &bank.volumetric_detectors[0].flux;
        let cum: f64 = (0..n_total).map(|g| a_cm1[g] * flux[g]).sum();
        let tl = cum - prev;
        prev = cum;
        diffs.push(banked - tl);
        banked_all.push(banked);
        tl_all.push(tl);
    }
    let (b, sb) = mean_se(&banked_all);
    let (t, st) = mean_se(&tl_all);
    let (d, sd) = mean_se(&diffs);
    eprintln!(
        "forward W ball: banked {b:.5e} ± {sb:.1e}, track-length {t:.5e} ± {st:.1e}, \
         difference {d:.2e} ± {sd:.1e} ({:.1}σ)",
        d / sd
    );
    assert!(
        b > 0.05,
        "a 6 MeV beam through 4 cm of W must make annihilation photons"
    );
    assert!(
        d.abs() <= 4.0 * sd && (b / t - 1.0).abs() < 0.03,
        "banked annihilation weight {b:.5e} ≠ Σ A·ρ·TL {t:.5e} ({:.1}σ)",
        d / sd
    );
}

/// Gate 3: adjoint — the daughters an adjoint 0.511 MeV photon banks into each
/// origin group equal A(g)·ρ·(its track length in the 0.511 MeV group): the
/// forward g → 0.511 MeV rate, read backwards.
#[test]
fn adjoint_daughters_are_the_transposed_forward_rate() {
    let Some(data) = library() else { return };
    let xs = MultigroupXs::for_species(&data, ParticleType::Photon).expect("photon xs");
    let mat = tungsten().id() as usize;
    let n_total = xs.n_groups();
    let ga = xs.annihilation_group().expect("0.511 MeV group");
    let a_cm1: Vec<f64> = (0..n_total)
        .map(|g| xs.annihilation_production_cm1(g, mat))
        .collect();
    let a_sum: f64 = a_cm1.iter().sum();
    assert!(
        (xs.annihilation_adjoint_rate_cm1(ga, mat) / a_sum - 1.0).abs() < 1e-12,
        "adjoint column rate must be Σ_g A(g)"
    );
    assert_eq!(xs.annihilation_adjoint_rate_cm1(ga + 1, mat), 0.0);

    let r = 2.0;
    let geom = tungsten_ball(r);
    let wcfg = WeightConfig::default();
    let o = opts();
    let mut bank = DetectorBank::new();
    let mut vol = VolumetricDetector::new(1, "ball", 0, n_total);
    vol.region_volume = 1.0;
    vol.region_mass = 1.0;
    bank.volumetric_detectors.push(vol);
    let mut rng = ChaCha8Rng::seed_from_u64(2044);
    let n = 40_000usize;
    // Per-history: banked weight per origin group, and the ga track length.
    let mut by_group = vec![0.0f64; n_total];
    let mut by_group_sq = vec![0.0f64; n_total];
    let mut tl_ga = Vec::with_capacity(n);
    let mut total_diff = Vec::with_capacity(n);
    let mut prev = 0.0;
    let e_ga = xs.energy_of_group(ga);
    for _ in 0..n {
        // Uniform in the ball, isotropic, born in the 0.511 MeV group.
        let pos = loop {
            let v = DVec3::new(
                2.0 * rng.gen::<f64>() - 1.0,
                2.0 * rng.gen::<f64>() - 1.0,
                2.0 * rng.gen::<f64>() - 1.0,
            );
            if v.length() < 1.0 {
                break v * r;
            }
        };
        let dir = isotropic(&mut rng);
        let mut p = Particle::new(
            pos,
            dir,
            e_ga,
            ParticleType::Photon,
            TransportMode::Adjoint,
            1.0,
        );
        let res = track_particle_3d(
            &mut p, &geom, &xs, None, &wcfg, &mut bank, None, None, &o, &mut rng,
        );
        let mut h = vec![0.0f64; n_total];
        let mut banked = 0.0;
        for s in &res.secondaries {
            // Annihilation origins are pair-capable (> 1.022 MeV); weight-window
            // split daughters keep the parent's energy and are excluded.
            if s.particle_type == ParticleType::Photon && s.energy > 1.0 {
                let g = xs.group_of_energy_for(s.energy, ParticleType::Photon);
                h[g] += s.weight;
                banked += s.weight;
            }
        }
        for g in 0..n_total {
            by_group[g] += h[g];
            by_group_sq[g] += h[g] * h[g];
        }
        let cum = bank.volumetric_detectors[0].flux[ga];
        let tl = cum - prev;
        prev = cum;
        tl_ga.push(tl);
        total_diff.push(banked - a_sum * tl);
    }
    let (tl, _) = mean_se(&tl_ga);
    let (d, sd) = mean_se(&total_diff);
    eprintln!(
        "adjoint W ball: ga track length {tl:.4e}/source, total banked − ΣA·TL = {d:.2e} ± \
         {sd:.1e} ({:.1}σ)",
        d / sd
    );
    assert!(tl > 0.0);
    assert!(
        d.abs() <= 4.0 * sd,
        "adjoint annihilation total off the transposed rate ({:.1}σ)",
        d / sd
    );
    // Group by group, for the groups carrying most of the column.
    let nf = n as f64;
    let mut order: Vec<usize> = (0..n_total).filter(|&g| a_cm1[g] > 0.0).collect();
    order.sort_by(|&x, &y| a_cm1[y].total_cmp(&a_cm1[x]));
    for &g in order.iter().take(5) {
        let mean = by_group[g] / nf;
        let var = (by_group_sq[g] / nf - mean * mean).max(0.0);
        let se = (var / nf).sqrt();
        let expected = a_cm1[g] * tl;
        eprintln!(
            "  origin group {g} ({:.3} MeV): banked {mean:.4e} ± {se:.1e}, A·ρ·TL {expected:.4e}",
            xs.energy_of_group(g)
        );
        // `expected` carries TL's own noise, correlated with `mean`; 5σ + 3%.
        assert!(
            (mean - expected).abs() <= 5.0 * se + 0.03 * expected,
            "origin group {g}: adjoint banked {mean:.4e} vs transposed forward rate \
             {expected:.4e}"
        );
    }
}

// The γ→e production weight (the diagnostic that lived here) is gated by
// `tests/photon_electron_production_3d.rs` since its 2026-11-28 fix.
