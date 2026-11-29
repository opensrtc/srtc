//! Detector-importance variance reduction for e/γ transport: the forward
//! electron range roulette below, and [`exit_biased_point`], the sampling
//! density of the adjoint photon track-length conversion estimator
//! (`track.rs::bank_adjoint_photon_track_conversion`, `SRTC_ADJ_TL_CONV`;
//! docs/ELECTRON_ADJOINT_CHMS_LOG.md M16).
//!
//! # Range roulette of confined electrons (`SRTC_E_RANGE_ROULETTE`)
//!
//! Since the 2026-11-28 photon→electron fix every forward photon collision
//! banks a recoil electron at weight ≈ w (`track.rs`, `fwd_forced_conv`), so a
//! forward photon-source run tracks one full condensed-history electron per
//! photon collision. Most of them are born deep inside a shield, where their
//! whole CSDA range lies inside the region they were born in: the electron
//! itself can never reach a tally, and it matters only through the
//! bremsstrahlung it radiates on the way down.
//!
//! Such an electron is Russian-rouletted, once per tracking call: at birth, or
//! — for a recoil that becomes confined only after slowing down deep in a
//! shield — at the first safety-ball refresh of the tracking loop that finds
//! it confined (the safety distance is computed there anyway). It survives
//! with probability `p` at weight `w/p` and is otherwise killed. That is
//! unbiased for EVERY tally whatever `p` is and whether or not the electron
//! really is confined (E[w′] = w); the confinement test below only decides
//! where the game is played, i.e. where it can improve the figure of merit
//! instead of spending variance on electrons that do reach a detector.
//!
//! Only electrons with a photon in their ancestry (`Particle::crossed_species`)
//! are played: a photon's recoil carries a small brems yield next to the photon
//! that made it, which carries on. An electron SOURCE's own electrons are not —
//! deep behind a shield their bremsstrahlung is the signal, and rouletting it
//! costs more variance than it saves time (AE9 forward Al 10 mm sphere, and a
//! W ball's escaping brems: FOM ×0.5).
//!
//! "Confined and unscored" is decided conservatively from the geometry and the
//! tallies actually present:
//!
//! * forward multigroup electron with a photon ancestor, stopping tables
//!   present, material region;
//! * no point detector (their next-event estimator scores every collision, of
//!   every species, from anywhere) and no forward electron-moment mesh (the
//!   two-step estimator's tally, which takes every electron segment);
//! * no volumetric detector on the electron's region;
//! * the maximum path length `L` fits inside the safety ball
//!   ([`geometry::Geometry::safety_distance`], a lower bound on the distance
//!   to ANY surface), so the electron can cross no surface — hence no surface
//!   detector and no other region;
//! * no mesh tally that accepts electrons comes within `L` of the birth point.
//!
//! `L = margin · R(E) / (ρ · max(1 − f_rad(E), 0.05))`: `R` the CSDA range on
//! the total stopping power, inflated for the radiative share the discrete
//! bremsstrahlung forks carry instead of the continuous step (`f_rad` the
//! matrix-implied radiative rate over S at the birth energy, the same floor of
//! 5% the CSD step applies) and by `margin` (default 2) for Landau straggling:
//! the forward step's loss is never below ~0.55 of its mean
//! (`landau_fluctuation_mev` subtracts at most `ξ·ln(T_max/ξ)`). Forward
//! electrons never gain energy, so the birth-energy bound holds for the whole
//! track. Runs with forward δ-rays (restricted continuous stopping) are
//! excluded.
//!
//! The rouletted survivor restarts its weight window at its new weight, so the
//! roulette is not undone by the first window check (see the hook in
//! `track_particle_3d`).

use geometry::{DVec3, Geometry};

use super::detector::DetectorBank;
use super::mgxs::CrossSections;
use super::particle::Particle;
use super::{ParticleType, TransportMode, XsDatabase};
use crate::physics::MaterialKind;

/// Default survival probability of a confined forward electron.
pub const DEFAULT_RANGE_ROULETTE_SURVIVAL: f64 = 0.125;
/// Default safety margin on the CSDA path length.
pub const DEFAULT_RANGE_MARGIN: f64 = 2.0;

struct RangeRouletteEnv {
    /// Survival probability in (0, 1); `None` = off.
    survival: Option<f64>,
    margin: f64,
}

fn env() -> &'static RangeRouletteEnv {
    static ENV: std::sync::OnceLock<RangeRouletteEnv> = std::sync::OnceLock::new();
    ENV.get_or_init(|| {
        // `SRTC_E_RANGE_ROULETTE=0` disables; a number in (0, 1) is the
        // survival probability; unset (or unparsable) is the default.
        let survival = match std::env::var("SRTC_E_RANGE_ROULETTE") {
            Ok(v) => match v.trim().parse::<f64>() {
                Ok(p) if p > 0.0 && p < 1.0 => Some(p),
                Ok(_) => None,
                Err(_) => Some(DEFAULT_RANGE_ROULETTE_SURVIVAL),
            },
            Err(_) => Some(DEFAULT_RANGE_ROULETTE_SURVIVAL),
        };
        let margin = std::env::var("SRTC_E_RANGE_MARGIN")
            .ok()
            .and_then(|v| v.parse::<f64>().ok())
            .filter(|m| m.is_finite() && *m >= 1.0)
            .unwrap_or(DEFAULT_RANGE_MARGIN);
        RangeRouletteEnv { survival, margin }
    })
}

/// Whether the range roulette is on for this process (`SRTC_E_RANGE_ROULETTE`).
pub fn electron_range_roulette_enabled() -> bool {
    env().survival.is_some()
}

/// Upper bound [cm] on the distance a forward multigroup electron of energy
/// `energy` can travel from where it is in `material` before it stops (see
/// the module docs). `None` when no bound can be formed.
pub fn electron_max_path_cm(
    xs: &dyn CrossSections,
    tables: &XsDatabase,
    material: MaterialKind,
    material_id: usize,
    energy: f64,
    margin: f64,
) -> Option<f64> {
    let rho = material.density_g_cm3();
    if !(rho > 0.0) {
        return None;
    }
    let r = tables.csda_range_g_cm2(ParticleType::Electron, material, energy)?;
    let s = tables.stopping_power(ParticleType::Electron, material, energy)?;
    if !(r.is_finite() && r >= 0.0 && s > 0.0) {
        return None;
    }
    let group = xs
        .as_multigroup()?
        .group_of_energy_for(energy, ParticleType::Electron);
    let f_rad = (xs.electron_brems_radiative_rate(group, material_id) / s).clamp(0.0, 0.95);
    Some(margin * r / (rho * (1.0 - f_rad)))
}

/// Sample a point `s ∈ [0, ℓ]` on a flight segment of length `step` = ℓ from
/// the mixture `q(s) = (1−β)/ℓ + β·e^{−(ℓ−s)/λ}/(λ(1−e^{−ℓ/λ}))` — uniform
/// plus an exponential concentrated within `λ` of the segment's END — and
/// return `(s, q(s))`. A quantity with constant density `c` per cm along the
/// segment is estimated without bias by `c/q(s)` (E = c·ℓ), bounded by
/// `c·ℓ/(1−β)`. Used by the adjoint photon track-length conversion estimator
/// (`track.rs`, `SRTC_ADJ_TL_CONV`) with `λ` the daughter electron's range.
pub fn exit_biased_point(
    step: f64,
    lambda: f64,
    beta: f64,
    rng: &mut impl rand::Rng,
) -> (f64, f64) {
    let norm = 1.0 - (-step / lambda).exp();
    let s = if rng.gen::<f64>() < beta {
        let u = rng.gen::<f64>();
        let d = -lambda * (1.0 - u * norm).max(1.0e-300).ln();
        (step - d).clamp(0.0, step)
    } else {
        rng.gen::<f64>() * step
    };
    let q = (1.0 - beta) / step + beta * (-(step - s) / lambda).exp() / (lambda * norm);
    (s, q)
}

/// Distance from `p` to the axis-aligned box `[lo, hi]` (0 inside).
fn distance_to_box(p: DVec3, lo: DVec3, hi: DVec3) -> f64 {
    (lo - p).max(p - hi).max(DVec3::ZERO).length()
}

/// Survival probability for a forward electron that provably cannot reach any
/// tally present from where it is now (see the module docs), or `None` when
/// the roulette does not apply. `delta_rays` is the run's forward δ-ray
/// switch; `safety` a safety distance the caller has just computed at the
/// particle's position (queried here when `None`).
#[allow(clippy::too_many_arguments)]
pub fn confined_electron_survival(
    particle: &Particle,
    geometry: &Geometry,
    xs: &dyn CrossSections,
    stopping: Option<&XsDatabase>,
    detectors: &DetectorBank,
    region: usize,
    delta_rays: bool,
    safety: Option<f64>,
) -> Option<f64> {
    let e = env();
    let p = e.survival?;
    if particle.mode != TransportMode::Forward
        || particle.particle_type != ParticleType::Electron
        || !particle.crossed_species
        || delta_rays
        || !detectors.point_detectors.is_empty()
        || detectors.electron_moment_mesh.is_some()
        || particle.weight <= 0.0
    {
        return None;
    }
    let tables = stopping?;
    xs.as_multigroup()?;
    let reg = geometry.regions.get(region)?;
    if reg.is_void || reg.material_id == super::mgxs::VOID_MATERIAL {
        return None;
    }
    if detectors
        .volumetric_detectors
        .iter()
        .any(|d| d.region_id == region)
    {
        return None;
    }
    let material = MaterialKind::from_id(reg.material_id as u16).ok()?;
    let l = electron_max_path_cm(
        xs,
        tables,
        material,
        reg.material_id,
        particle.energy,
        e.margin,
    )?;
    // A supplied safety distance settles most calls before the mesh loop and
    // without a geometry query.
    if safety.is_some_and(|s| s <= l) {
        return None;
    }
    let pos = particle.position;
    for m in &detectors.mesh_tallies {
        if m.species
            .as_ref()
            .is_some_and(|s| !s.contains(&ParticleType::Electron))
        {
            continue;
        }
        let lo = DVec3::from_array(m.origin);
        let hi = lo
            + DVec3::new(
                m.spacing[0] * m.bins[0] as f64,
                m.spacing[1] * m.bins[1] as f64,
                m.spacing[2] * m.bins[2] as f64,
            );
        if distance_to_box(pos, lo, hi) <= l {
            return None;
        }
    }
    // Last, the (on CAD scenes expensive) safety query, unless supplied.
    let s = match safety {
        Some(s) => s,
        None => geometry.safety_distance(pos),
    };
    if s <= l {
        return None;
    }
    Some(p)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `1/q(s)` averages to `ℓ` (the estimator is unbiased) and the sampled
    /// points follow `q` (share within `λ` of the end matches its integral).
    #[test]
    fn exit_biased_point_is_unbiased() {
        use rand::SeedableRng;
        let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(7);
        for (step, lam, beta) in [(1.0, 0.01, 0.5), (0.3, 0.3, 0.5), (2.0, 0.1, 0.9)] {
            let n = 400_000;
            let (mut sum, mut sum2, mut near) = (0.0, 0.0, 0usize);
            for _ in 0..n {
                let (s, q) = exit_biased_point(step, lam, beta, &mut rng);
                assert!((0.0..=step).contains(&s) && q > 0.0);
                assert!(1.0 / q <= step / (1.0 - beta) + 1e-12);
                sum += 1.0 / q;
                sum2 += 1.0 / (q * q);
                if step - s < lam {
                    near += 1;
                }
            }
            let m = sum / n as f64;
            let se = ((sum2 / n as f64 - m * m) / n as f64).sqrt();
            assert!((m - step).abs() < 4.0 * se + 1e-12, "{m} vs {step} ± {se}");
            let norm = 1.0 - (-step / lam).exp();
            let expect = (1.0 - beta) * lam.min(step) / step
                + beta * (1.0 - (-(lam.min(step)) / lam).exp()) / norm;
            let got = near as f64 / n as f64;
            assert!((got - expect).abs() < 0.005, "{got} vs {expect}");
        }
    }

    #[test]
    fn box_distance() {
        let lo = DVec3::ZERO;
        let hi = DVec3::ONE;
        assert_eq!(distance_to_box(DVec3::splat(0.5), lo, hi), 0.0);
        assert!((distance_to_box(DVec3::new(2.0, 0.5, 0.5), lo, hi) - 1.0).abs() < 1e-12);
        assert!((distance_to_box(DVec3::new(2.0, 2.0, 0.5), lo, hi) - 2f64.sqrt()).abs() < 1e-12);
    }
}
