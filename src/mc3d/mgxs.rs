//! Macroscopic cross-section providers for 3D Monte Carlo collisions.
//!
//! [`MultigroupXs`] reads `multigroup_coupled.h5`, whose cross sections are
//! MASS-macroscopic [cm²/g]; every rate it returns is volume-macroscopic
//! [1/cm] = σ_mass × ρ, with ρ the density the multigroup file records for the
//! material, else its compendium density ([`MultigroupXs::density_of`]). Tallies normalise by the same ρ
//! ([`CrossSections::material_density_g_cm3`]).
//!
//! It splits **same-block scattering** from **cross-species production**
//! (bremsstrahlung, Compton recoil, p→n, …). Cross-group transfers sample μ
//! from the stored Legendre moments ([`sample_mu_from_moments`], rejection
//! against the truncated series), with two exceptions in
//! `sample_mu_from_transfer`: adjoint photon transfers stay isotropic, and
//! adjoint hadrons can be overridden by `SRTC_ADJ_HADRON_MU`. Within-group
//! self-scatter is isotropic and subtracts the diagonal l=1 transport
//! correction already in `sigma_transport`, so the forward peak is not counted
//! twice.
//!
//! Above 200 MeV the library's hadron blocks come from the Geant4 `hadron_he`
//! tables (`srtc-data/src/multigroup/g4_region.rs`), as the 1D library's do.

use std::collections::HashMap as StdHashMap;

use crate::fxhash::FxBuild;

/// Per-step material lookups; see [`crate::fxhash`] for why not SipHash.
type HashMap<K, V> = StdHashMap<K, V, FxBuild>;

use geometry::DVec3;
use rand::Rng;
use rand::RngCore;
use srtc_data::multigroup::legendre::p_l_all;

use crate::physics::MaterialKind;

use super::coupled::{block_range, species_of_group, species_range, CoupledMask};
use super::TransportMode;

/// Material id used for void / world regions (no interactions).
pub const VOID_MATERIAL: usize = 0;

/// Energy of a positron-annihilation photon, m_e c² [MeV].
pub const ANNIHILATION_PHOTON_MEV: f64 = srtc_data::multigroup::kernels::ELECTRON_REST_MEV;

/// Kind of multigroup collision outcome.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CollisionKind {
    /// Within-particle-block energy/angular redistribution.
    SameBlockScatter,
    /// Cross-block production (e.g. bremsstrahlung photon, Compton recoil).
    CrossSpeciesProduction,
}

/// Outcome of sampling a collision channel.
#[derive(Debug, Clone, Copy)]
pub struct CollisionSample {
    pub kind: CollisionKind,
    pub out_group: usize,
    pub mu: f64,
}

/// Legacy alias kept for analytic verification tests.
pub type ScatterSample = CollisionSample;

/// Macroscopic cross-section provider for multigroup Monte Carlo.
pub trait CrossSections: Send + Sync {
    fn n_groups(&self) -> usize;

    /// Transport-corrected total `Σ_tr` [1/cm] for collision distances.
    fn sigma_total(&self, group: usize, material_id: usize) -> f64;

    /// Reactive cross section `Σ_same + Σ_cross` [1/cm] used for implicit capture.
    fn sigma_scatter(&self, group: usize, material_id: usize, mode: TransportMode) -> f64;

    /// Like-particle transfer element to the immediate CSDA neighbour group
    /// (forward: `g→g+1` downscatter; adjoint: `g→g−1` upscatter) in volume
    /// units [1/cm]. Zero when the neighbour crosses a species-block edge or
    /// for non-multigroup implementations. The proton continuous-CSD operator
    /// split uses it to exclude the discrete CSDA channel consistently from
    /// survival biasing and channel sampling.
    fn csda_neighbor_element(
        &self,
        _group: usize,
        _material_id: usize,
        _mode: TransportMode,
    ) -> f64 {
        0.0
    }

    /// One like-particle transfer element `group → to` [1/cm] (mode-appropriate
    /// matrix); zero across a species-block edge or for non-multigroup data.
    fn same_block_element_cm1(
        &self,
        _group: usize,
        _to: usize,
        _material_id: usize,
        _mode: TransportMode,
    ) -> f64 {
        0.0
    }

    /// Sample a collision channel (same-block scatter or cross-species production).
    fn sample_collision(
        &self,
        group: usize,
        material_id: usize,
        mode: TransportMode,
        rng: &mut dyn RngCore,
    ) -> CollisionSample;

    /// Sample a collision channel when the free flight has already had a
    /// continuous channel removed from its rate.
    ///
    /// The electron (and adjoint proton) free flight is sampled at
    /// `σ_t − σ_csd`, because the CSDA downscatter is carried continuously
    /// instead. But `σ_csd` is one element of the same-block reactive sum, so
    /// branching the resulting collision on the full `same : cross` credits a
    /// channel the flight already excluded, and the realised cross-species rate
    /// comes out as `(σ_t − σ_csd)·cross/σ_t` rather than `cross`.
    ///
    /// `csd_excluded_cm1` is whatever the caller subtracted. Passing 0.0 is
    /// exactly [`sample_collision`].
    fn sample_collision_csd_excluded(
        &self,
        group: usize,
        material_id: usize,
        mode: TransportMode,
        _csd_excluded_cm1: f64,
        rng: &mut dyn RngCore,
    ) -> CollisionSample {
        self.sample_collision(group, material_id, mode, rng)
    }

    /// Mass density [g/cm³] this engine uses for `material_id`. Tally
    /// normalization (F6 dose = energy / mass) must divide by the SAME density
    /// the transport multiplied by, so it is read from here rather than
    /// re-derived by the caller.
    fn material_density_g_cm3(&self, _material_id: usize) -> f64 {
        1.0
    }

    fn group_of_energy(&self, e_mev: f64) -> usize;
    fn energy_of_group(&self, group: usize) -> f64;

    /// Back-compat wrapper.
    fn sample_scatter(
        &self,
        group: usize,
        material_id: usize,
        mode: TransportMode,
        rng: &mut dyn RngCore,
    ) -> CollisionSample {
        self.sample_collision(group, material_id, mode, rng)
    }

    /// Downcast hook for species-aware collision handling.
    fn as_multigroup(&self) -> Option<&MultigroupXs> {
        None
    }

    /// Phase 5 (`SRTC_E_DISCRETE_BREMS`): mass radiative-loss rate carried by
    /// the brems block for electron group `group` [MeV·cm²/g] — the amount to
    /// subtract from the (ESTAR-total) continuous stopping when brems forks
    /// decrement the primary discretely. Zero for non-multigroup backends.
    fn electron_brems_radiative_rate(&self, _group: usize, _material_id: usize) -> f64 {
        0.0
    }

    /// Phase 5: forward brems self-transfer row rate out of electron group
    /// `group` [1/cm] (the electron jumps down at every brems fork). Zero for
    /// non-multigroup backends.
    fn electron_brems_row_rate_cm1(&self, _group: usize, _material_id: usize) -> f64 {
        0.0
    }

    /// Phase 5: transposed (column) brems self-transfer rate INTO electron
    /// group `group` [1/cm] — the adjoint up-jump rate. Zero for
    /// non-multigroup backends.
    fn electron_brems_col_rate_cm1(&self, _group: usize, _material_id: usize) -> f64 {
        0.0
    }

    /// Phase 5: sample the origin group of a transposed brems up-jump into
    /// `group` (∝ the rate-weighted column). `None` when the channel is empty.
    fn sample_brems_origin(
        &self,
        _group: usize,
        _material_id: usize,
        _rng: &mut dyn RngCore,
    ) -> Option<usize> {
        None
    }
}

/// Rotate unit direction `u` by scattering cosine `mu` and azimuth `phi`.
pub fn rotate_direction(u: DVec3, mu: f64, phi: f64) -> DVec3 {
    let u = if u.length() < super::EPSILON {
        DVec3::Z
    } else {
        u.normalize()
    };
    let mu = mu.clamp(-1.0, 1.0);
    let sin_t = (1.0 - mu * mu).max(0.0).sqrt();
    let reference = if u.z.abs() < 0.9 { DVec3::Z } else { DVec3::X };
    let a = u.cross(reference).normalize();
    let b = u.cross(a);
    (mu * u + sin_t * (phi.cos() * a + phi.sin() * b)).normalize()
}

fn sample_mu_isotropic(rng: &mut dyn RngCore) -> f64 {
    2.0 * rng.gen::<f64>() - 1.0
}

/// `SRTC_PHOTON_ISO_SCATTER=1` forces the pre-2026-08 isotropic photon scatter.
/// Read once per process — this is on the per-collision path.
/// Adjoint photon scatter angle from the stored Legendre moments, as the
/// forward samples it (default since 2026-12-19, issue #25);
/// `SRTC_ADJ_PHOTON_MU=iso` restores isotropic.
fn adj_photon_legendre() -> bool {
    static F: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *F.get_or_init(|| std::env::var("SRTC_ADJ_PHOTON_MU").as_deref() != Ok("iso"))
}

fn photon_iso_scatter() -> bool {
    static F: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *F.get_or_init(|| {
        std::env::var("SRTC_PHOTON_ISO_SCATTER")
            .map(|v| v == "1" || v.eq_ignore_ascii_case("true"))
            .unwrap_or(false)
    })
}

fn legendre_eval(coeffs: &[f64], mu: f64) -> f64 {
    let pls = p_l_all(coeffs.len().saturating_sub(1), mu);
    let mut f = 0.0;
    for (l, &c) in coeffs.iter().enumerate() {
        f += (2.0 * l as f64 + 1.0) * 0.5 * c * pls[l];
    }
    f
}

/// Smallest and largest value of the truncated series on [-1, 1].
fn legendre_range(coeffs: &[f64]) -> (f64, f64) {
    const N: usize = 64;
    (0..=N)
        .map(|i| legendre_eval(coeffs, -1.0 + 2.0 * i as f64 / N as f64))
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), f| {
            (lo.min(f), hi.max(f))
        })
}

/// λ of the density ∝ exp(λμ) on [-1, 1] whose mean is `mean`: the root of
/// coth λ − 1/λ = mean.
fn exponential_slope(mean: f64) -> f64 {
    let m = mean.abs().min(0.9999);
    if m < 1.0e-6 {
        return 3.0 * mean;
    }
    // Within 5% everywhere; three Newton steps reach rounding error.
    let mut lambda = m * (3.0 - m * m) / (1.0 - m * m);
    for _ in 0..3 {
        let (value, slope) = if lambda < 1.0e-3 {
            (lambda / 3.0, 1.0 / 3.0)
        } else {
            let sinh = lambda.min(300.0).sinh();
            (
                1.0 / lambda.tanh() - 1.0 / lambda,
                1.0 / (lambda * lambda) - 1.0 / (sinh * sinh),
            )
        };
        lambda = (lambda - (value - m) / slope).max(1.0e-9);
    }
    lambda.copysign(mean)
}

/// Draw μ from the density ∝ exp(λμ) on [-1, 1].
fn sample_exponential_mu(lambda: f64, rng: &mut dyn RngCore) -> f64 {
    let xi = rng.gen::<f64>();
    let l = lambda.abs();
    if l < 1.0e-6 {
        return 2.0 * xi - 1.0;
    }
    let mu = 1.0 + (xi + (1.0 - xi) * (-2.0 * l).exp()).ln() / l;
    let mu = mu.clamp(-1.0, 1.0);
    if lambda < 0.0 {
        -mu
    } else {
        mu
    }
}

/// Sample μ from the maximum-entropy density with the given mean, ∝ exp(λμ).
pub(crate) fn sample_mu_with_mean(mean: f64, rng: &mut dyn RngCore) -> f64 {
    sample_exponential_mu(exponential_slope(mean), rng)
}

/// Sample μ from Legendre moments `[σ₀, σ₁, …, σ_lmax]`.
///
/// Where the truncated series is a density (nowhere negative) it is sampled as
/// it stands, by rejection. Where it goes negative, as it does for every
/// strongly forward-peaked transfer, no density has that polynomial shape;
/// the maximum-entropy density with the stored mean cosine, ∝ exp(λμ), is
/// drawn instead. The mean is exact in both cases.
///
/// Until 2026-12-25 the negative lobes were clipped. That kept 0.65 of the
/// stored mean for proton nuclear transfers and sent the electrons a photon
/// knocks out 30% less forward than Geant4 (issue #38).
#[allow(dead_code)] // also called directly by the unit tests below
pub(crate) fn sample_mu_from_moments(moments: &[f64], rng: &mut dyn RngCore) -> f64 {
    let s0 = moments.first().copied().unwrap_or(0.0);
    if s0 <= 0.0 {
        return sample_mu_isotropic(rng);
    }
    let aniso = moments[1..].iter().any(|&t| t.abs() > 1e-30 * s0);
    if moments.len() <= 1 || !aniso {
        return sample_mu_isotropic(rng);
    }
    // Normalize into a stack buffer: this runs on every anisotropic transfer
    // (billions of events in a large run) and l_max is small (3 in production),
    // so a heap Vec per event is pure allocator churn.
    let mut buf = [0.0f64; MAX_MOMENTS];
    let vec_fallback: Vec<f64>;
    let coeffs: &[f64] = if moments.len() <= MAX_MOMENTS {
        for (b, &t) in buf.iter_mut().zip(moments) {
            *b = t / s0;
        }
        &buf[..moments.len()]
    } else {
        vec_fallback = moments.iter().map(|&t| t / s0).collect();
        &vec_fallback
    };
    let (f_min, f_max) = legendre_range(coeffs);
    if f_min < 0.0 {
        return sample_exponential_mu(exponential_slope(coeffs[1]), rng);
    }
    for _ in 0..128 {
        let mu = sample_mu_isotropic(rng);
        let f = legendre_eval(coeffs, mu);
        if f > 0.0 && rng.gen::<f64>() * f_max < f {
            return mu;
        }
    }
    sample_mu_isotropic(rng)
}

/// Stack-buffer size for Legendre moment vectors (`l_max + 1` entries;
/// production libraries use `l_max = 3`). Larger orders fall back to a Vec.
const MAX_MOMENTS: usize = 8;

/// `SRTC_ADJ_HADRON_MU` override, read once per process (an `env::var` per
/// adjoint hadron collision takes the process env lock and allocates — same
/// hazard `track.rs::hot_env` documents).
#[derive(Clone, Copy, PartialEq)]
enum AdjHadronMu {
    Legendre,
    Iso,
    Straight,
}

fn adj_hadron_mu() -> AdjHadronMu {
    static MODE: std::sync::OnceLock<AdjHadronMu> = std::sync::OnceLock::new();
    *MODE.get_or_init(|| match std::env::var("SRTC_ADJ_HADRON_MU").as_deref() {
        Ok("iso") => AdjHadronMu::Iso,
        Ok("straight") => AdjHadronMu::Straight,
        _ => AdjHadronMu::Legendre,
    })
}

fn sample_mu_from_transfer(
    m: &srtc_data::MultigroupMatrices,
    mode: TransportMode,
    from: usize,
    to: usize,
    rng: &mut dyn RngCore,
) -> f64 {
    if from == to {
        // Within-group: the transport correction folds forward-peaked elastic into
        // a longer mean free path; the residual scatter source is isotropic (P₀).
        return sample_mu_isotropic(rng);
    }
    // Photon Compton DOWNSCATTER is sampled from the stored Klein–Nishina
    // Legendre moments (the `compton_photon_emissions` kernel puts them there at
    // build time), so a scattered photon keeps its physical forward peak.
    //
    // This used to force isotropic for every photon transfer, on the grounds
    // that "the multigroup model omits photoelectric absorption, so anisotropic
    // Compton in thick geometries creates a divergent EM cascade (photon weight
    // never decreases, no roulette trigger)". That premise is stale: the photon
    // block adds BOTH photoelectric and pair to `sigma_total` while adding only
    // Compton to `sigma_scatter`, so the survival ratio σ_s/σ_t is strictly below
    // 1 and photon weight does decrease at every collision. The override was
    // making all photon scattering isotropic — visible as isotropic tracks in the
    // viewer, and wrong for any angle-sensitive tally.
    //
    // Within-group (from == to) is still isotropic, handled above: that branch is
    // transport-corrected, and sampling it anisotropically would double-count the
    // forward peak already folded into `sigma_transport`.
    //
    // BOTH MODES since 2026-12-19 (issue #25). The adjoint used to scatter
    // photons isotropically, on the grounds that its angular model was
    // calibrated against the Geant4-adjoint sphere references. It is the
    // transpose of the forward operator only if it scatters through the same
    // angles: with a 300 keV photon line behind 10 mm Fe the adjoint read 0.974
    // of the forward's own fold isotropic and 1.006 from these moments (the
    // groups one scatter below the line 0.88 and 1.01), once the collision
    // weight was no longer clamped (`track.rs`). `SRTC_ADJ_PHOTON_MU=iso`
    // restores the old adjoint;
    // `SRTC_PHOTON_ISO_SCATTER=1` restores isotropic in forward mode too, for A/B.
    if from >= m.photon_base()
        && from < m.hadron_base()
        && ((mode == TransportMode::Adjoint && !adj_photon_legendre()) || photon_iso_scatter())
    {
        return sample_mu_isotropic(rng);
    }
    // Hadrons in adjoint mode. History (the default is now Legendre, below):
    //
    // sigma_transport is built with only the within-group l=1 diagonal correction
    // (T[1,g,g]), not the off-diagonal CSDA l=1 moment (T[1,g,g+1] ≈ 0.93 × T[0,g,g+1]).
    // A deterministic transport treatment folds that off-diagonal anisotropy into
    // the transport equation directly, giving a net effect equivalent to
    // near-isotropic scatter in the diffusion limit.  Legendre sampling (effective
    // mu_bar ≈ 0.62 from the rejection sampler) in the 3D MC adjoint therefore
    // reads +35–60 % against such a P₀-anchored reference.  In forward mode the
    // Legendre moments are kept because spatial transport (escape fraction) does
    // depend on angular forward-peaking.
    //
    // Electrons (not touched by this branch): the same TC mismatch causes +65 %
    // over-prediction at 0.1 mm but isotropic scatter collapses the 1.0 mm
    // result by −82 % due to the steep electron range fall-off at that depth, so
    // adjoint electrons keep the rejection sampler (mu≈0.62); the 0.1 mm
    // discrepancy is bounded in the test.
    if from >= m.hadron_base() && mode == TransportMode::Adjoint {
        // Default: Legendre moments (same as forward). The earlier isotropic
        // choice was calibrated against a P₀ deterministic reference that shared
        // the isotropy bias vs Geant4 (real protons are nearly straight); measured
        // against the certified Geant4-adjoint sphere reference (Phase 1,
        // docs/ADJOINT_FIX_STRATEGY.md), Legendre improves the thin-shield proton
        // adjoint 0.29→0.42 @1 mm and 0.94→0.98 @10 mm.
        // Env override for diagnostics: SRTC_ADJ_HADRON_MU=iso|straight|legendre
        // (cached once per process — see `adj_hadron_mu`).
        match adj_hadron_mu() {
            AdjHadronMu::Iso => return sample_mu_isotropic(rng),
            AdjHadronMu::Straight => return 1.0,
            AdjHadronMu::Legendre => {} // fall through to the moments path below
        }
    }
    let t0 = transfer_mass(m, mode, 0, from, to);
    if t0 <= 0.0 || m.l_max < 1 {
        return sample_mu_isotropic(rng);
    }
    if m.l_max < MAX_MOMENTS {
        let mut moments = [0.0f64; MAX_MOMENTS];
        for (l, mom) in moments.iter_mut().enumerate().take(m.l_max + 1) {
            *mom = transfer_mass(m, mode, l, from, to);
        }
        sample_mu_from_moments(&moments[..=m.l_max], rng)
    } else {
        let moments: Vec<f64> = (0..=m.l_max)
            .map(|l| transfer_mass(m, mode, l, from, to))
            .collect();
        sample_mu_from_moments(&moments, rng)
    }
}

/// Stored moment `l` of a transfer. Only the rate (`l = 0`) is held
/// non-negative: a negative higher moment means backward scatter, such as a
/// Compton photon that lost most of its energy. Those read as zero until
/// 2026-12-25, which turned back-scatter into near-isotropic scatter.
fn transfer_mass(
    m: &srtc_data::MultigroupMatrices,
    mode: TransportMode,
    l: usize,
    from: usize,
    to: usize,
) -> f64 {
    let t = match mode {
        TransportMode::Forward => m.forward(l, from, to),
        TransportMode::Adjoint => m.adjoint(l, from, to),
    };
    if l == 0 {
        t.max(0.0)
    } else {
        t
    }
}

/// Diagonal within-group l=1 moment removed from `sigma_transport` at build time.
fn within_group_transport_delta(m: &srtc_data::MultigroupMatrices, group: usize) -> f64 {
    (m.sigma_total[group] - m.sigma_transport[group]).max(0.0)
}

/// P₀ coupling weight aligned with the transport-corrected group collapse.
///
/// Cross-group transfers use the stored l=0 moment. Within-group self-scatter
/// subtracts the same diagonal l=1 correction applied to `sigma_transport`, so
/// removal and scatter stay consistent (see the `srtc-data::multigroup::matrices`
/// transport correction).
fn transfer_p0_coupling(
    m: &srtc_data::MultigroupMatrices,
    mode: TransportMode,
    from: usize,
    to: usize,
) -> f64 {
    let p0 = transfer_mass(m, mode, 0, from, to);
    if from == to {
        (p0 - within_group_transport_delta(m, from)).max(0.0)
    } else {
        p0.max(0.0)
    }
}

// ---------------------------------------------------------------------------
// AnalyticXs
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct AnalyticXs {
    pub sigma_t: Vec<f64>,
    pub scatter: Vec<Vec<f64>>,
    pub group_energies: Vec<f64>,
}

impl AnalyticXs {
    pub fn single_group(sigma_t: f64, sigma_s: f64) -> Self {
        Self {
            sigma_t: vec![sigma_t],
            scatter: vec![vec![sigma_s]],
            group_energies: vec![1.0],
        }
    }

    pub fn new(sigma_t: Vec<f64>, scatter: Vec<Vec<f64>>, group_energies: Vec<f64>) -> Self {
        Self {
            sigma_t,
            scatter,
            group_energies,
        }
    }
}

impl CrossSections for AnalyticXs {
    fn n_groups(&self) -> usize {
        self.sigma_t.len()
    }

    fn sigma_total(&self, group: usize, material_id: usize) -> f64 {
        if material_id == VOID_MATERIAL {
            return 0.0;
        }
        self.sigma_t.get(group).copied().unwrap_or(0.0)
    }

    fn sigma_scatter(&self, group: usize, material_id: usize, mode: TransportMode) -> f64 {
        if material_id == VOID_MATERIAL {
            return 0.0;
        }
        match mode {
            TransportMode::Forward => self
                .scatter
                .get(group)
                .map(|row| row.iter().sum())
                .unwrap_or(0.0),
            TransportMode::Adjoint => self
                .scatter
                .iter()
                .map(|row| row.get(group).copied().unwrap_or(0.0))
                .sum(),
        }
    }

    fn sample_collision(
        &self,
        group: usize,
        _material_id: usize,
        mode: TransportMode,
        rng: &mut dyn RngCore,
    ) -> CollisionSample {
        let total = self.sigma_scatter(group, 1, mode).max(super::EPSILON);
        let target = rng.gen::<f64>() * total;
        let mut acc = 0.0;
        let mut out_group = group;
        let n = self.n_groups();
        for g in 0..n {
            let w = match mode {
                TransportMode::Forward => self
                    .scatter
                    .get(group)
                    .and_then(|r| r.get(g))
                    .copied()
                    .unwrap_or(0.0),
                TransportMode::Adjoint => self
                    .scatter
                    .get(g)
                    .and_then(|r| r.get(group))
                    .copied()
                    .unwrap_or(0.0),
            };
            acc += w;
            if target <= acc {
                out_group = g;
                break;
            }
        }
        CollisionSample {
            kind: CollisionKind::SameBlockScatter,
            out_group,
            mu: sample_mu_isotropic(rng),
        }
    }

    fn group_of_energy(&self, e_mev: f64) -> usize {
        nearest_group_linear(&self.group_energies, e_mev)
    }

    fn energy_of_group(&self, group: usize) -> f64 {
        self.group_energies.get(group).copied().unwrap_or(1.0)
    }
}

// ---------------------------------------------------------------------------
// MultigroupXs
// ---------------------------------------------------------------------------

/// Precomputed per-group sampling table (E2a, docs/EFFICIENCY_CAMPAIGN.md):
/// same/cross-block P₀ sums and CUMULATIVE transfer weights in ascending
/// `to`-group order — the exact traversal order the on-the-fly code used, so
/// CDF binary search reproduces its outcomes bit-for-bit while replacing the
/// per-collision O(n_total) scans.
#[derive(Debug, Clone, Default)]
struct GroupSampleTable {
    same: f64,
    cross: f64,
    /// (to_group, cumulative weight) over same-block transfers with w > 0.
    same_cdf: Vec<(u32, f64)>,
    /// (to_group, cumulative weight) over cross-block transfers with w > 0.
    cross_cdf: Vec<(u32, f64)>,
    /// Σ_to w(to)·E(to) over both blocks [MeV·cm²/g]: the energy the
    /// transported products of a collision carry away, per unit mass path.
    out_energy: f64,
    /// The cross-block part of `out_energy` that goes to CHARGED species
    /// (everything but neutrons and photons) [MeV·cm²/g].
    charged_cross_energy: f64,
}

fn sample_from_cdf(cdf: &[(u32, f64)], target: f64, fallback: usize) -> usize {
    if cdf.is_empty() {
        return fallback;
    }
    let i = cdf.partition_point(|&(_, cum)| cum < target);
    cdf.get(i)
        .or_else(|| cdf.last())
        .map(|&(to, _)| to as usize)
        .unwrap_or(fallback)
}

/// Phase-5 per-material discrete-brems tables (`SRTC_E_DISCRETE_BREMS`).
///
/// Derived from the forward brems production block at engine construction:
/// when the fork decrements the primary by the emitted photon's group energy,
/// the electron undergoes a same-species down-transfer `g' → g` with
/// `E(g) ≈ E(g') − E_γ(to)`. These tables carry (a) the matrix-implied
/// radiative loss rate (subtracted from the ESTAR-total CSD so the mean
/// energy budget is unchanged by construction — sub-`k_min` soft photons stay
/// in the CSD automatically), and (b) the transposed (column) form of that
/// down-transfer for the adjoint up-jump, per the recipe proven in
/// `tests/discrete_brems_toy.rs`.
#[derive(Debug, Clone, Default)]
struct DiscreteBremsTables {
    /// [e-group] Σ_to T₀[g→to]·E_γ(to) [MeV·cm²/g].
    rad_rate_mass: Vec<f64>,
    /// [e-group] forward jump-out (row) rate = σ_brems mass [cm²/g].
    row_rate_mass: Vec<f64>,
    /// [e-group g] transposed (column) rate INTO g [cm²/g].
    col_rate_mass: Vec<f64>,
    /// [e-group g] cumulative (origin g', cum mass rate) over the column.
    col_cdf: Vec<Vec<(u32, f64)>>,
}

/// Positron-annihilation photon production for one material (library format
/// 2, `MultigroupMatrices::annihilation_gamma`), indexed for the tracker.
///
/// Forward, a photon in coupled group `g` makes annihilation photons at
/// `rate_mass[g] · ρ` per cm, all at 0.511 MeV. The transposed kernel has one
/// non-zero column: an ADJOINT photon in the 0.511 MeV group gains importance
/// from every pair-capable group `g` at the same `rate_mass[g] · ρ`, so its
/// total rate is `total_mass · ρ` and the origin is drawn from `cdf`.
#[derive(Debug, Clone, Default)]
struct AnnihilationTable {
    /// [coupled group] forward production [cm²/g]; zero outside the photon block.
    rate_mass: Vec<f64>,
    /// Σ_g rate_mass[g] [cm²/g] — the adjoint (column) rate of the 0.511 group.
    total_mass: f64,
    /// (coupled origin group, cumulative mass rate) for the adjoint draw.
    cdf: Vec<(u32, f64)>,
}

/// Fluorescence photon production of one material
/// (`MultigroupMatrices::fluorescence_gamma`), indexed both ways: per
/// absorbing group the outgoing groups (forward), and per outgoing group the
/// absorbing ones (the transpose, adjoint). Each entry is a cumulative mass
/// rate [cm²/g] over coupled group indices.
#[derive(Debug, Clone, Default)]
struct FluorescenceTable {
    rows: HashMap<usize, Vec<(u32, f64)>>,
    columns: HashMap<usize, Vec<(u32, f64)>>,
}

impl FluorescenceTable {
    fn side(&self, mode: TransportMode) -> &HashMap<usize, Vec<(u32, f64)>> {
        match mode {
            TransportMode::Forward => &self.rows,
            TransportMode::Adjoint => &self.columns,
        }
    }
}

pub struct MultigroupXs {
    /// Shared (`Arc`) with the loaded `MultigroupData` — a production library
    /// is ~tens of MB per material, so engines must never deep-copy it.
    materials: HashMap<usize, std::sync::Arc<srtc_data::MultigroupMatrices>>,
    /// Phase-5 discrete-brems tables per material id.
    brems_discrete: HashMap<usize, DiscreteBremsTables>,
    /// Annihilation-photon production per material id (format-2 libraries;
    /// absent for a material whose library predates the term).
    annihilation: HashMap<usize, AnnihilationTable>,
    /// Coupled index of the photon group a 0.511 MeV photon is tracked in
    /// (`group_of_energy_for`, so forward births and the adjoint trigger use
    /// one mapping). `None` when the mesh has no photon block or the coupled
    /// mask excludes it.
    annihilation_group: Option<usize>,
    /// Fluorescence production per material id (absent when the library
    /// predates it).
    fluorescence: HashMap<usize, FluorescenceTable>,
    densities_g_cm3: HashMap<usize, f64>,
    /// Precomputed at engine construction for EVERY material in the loaded
    /// library (compendium mixed materials included): `(material_id, mode)` →
    /// per-from-group sampling tables. Rebuilt when the coupled mask changes
    /// (`for_species`) since eligibility depends on it.
    sampling: HashMap<(usize, TransportMode), Vec<GroupSampleTable>>,
    group_energies_mev: Vec<f64>,
    /// Every species block of `group_energies_mev` is strictly monotone, so
    /// `group_of_energy_for` may binary-search it. Checked once at construction;
    /// a mesh that is not falls back to the linear scan.
    blocks_monotone: bool,
    n_total: usize,
    default_material: usize,
    coupled: CoupledMask,
    primary: super::ParticleType,
    /// Diagnostic: force isotropic scatter for ALL collision transfers (both
    /// forward and adjoint). Isotropic is its own transpose, so this bisects
    /// reciprocity — if forward↔adjoint shape matches under isotropic scatter,
    /// the anisotropic angular transpose is the reciprocity breaker. Env
    /// `SRTC_FORCE_ISO_SCATTER`. Not for production transport.
    force_isotropic_scatter: bool,
    /// Whether the light-ion blocks (α, ³He, d, t) take part in the ADJOINT
    /// operator. Since 2026-11-29 the production adjoint routes keep it OFF in
    /// every run: light-ion sources take the 1D-curve sector path
    /// ([`super::light_ion_curve`]) and only the diagnostic
    /// `SRTC_ADJ_LIGHT_IONS_3D=1` sets it for a light-ion source. Historically
    /// it was off unless the run had a light-ion source: in the adjoint the
    /// transposed ion→p/n production columns only lead to an adjoint ion that
    /// can fold against nothing. Left on, they competed with the adjoint
    /// proton's own continuation at every collision (the same-block branch is
    /// taken with P = same/(same+cross)) and pulled deep proton dose down —
    /// +20% raytrace/adjoint at 22 g/cm² in the truck gate (2026-11-28).
    ///
    /// The FORWARD operator always carries them: forward, a light-ion group is
    /// reached only through real production (p → α / ³He / d / t since
    /// multigroup schema 3, ion → ion), so there is nothing to exclude. The
    /// adjoint leaves out p → light-ion production in every run
    /// ([`p_to_light_ion_in`]), so this switch changes nothing for a
    /// proton-only run's physics: the dose of light ions made by protons is
    /// what every adjoint omits (docs/adjoint-multigroup.md §4).
    light_ions_live: bool,
    /// Whether neutrons are transported. On unless an adjoint run turned them
    /// off ([`Self::with_neutrons`]). Off, the adjoint operator has no neutron
    /// groups to reach, and in the forward leg of a surface-coupled run a
    /// neutron a proton makes leaves with its energy instead of being banked.
    neutrons_live: bool,
}

/// Whether proton → light-ion production (multigroup schema 3), and neutron →
/// light-ion production where the library carries it, takes part in `mode`.
///
/// FORWARD: on (`SRTC_P_TO_LIGHT_ION=0` drops it, for A/B dose measurements).
///
/// ADJOINT: off (`SRTC_ADJ_P_TO_LIGHT_ION=1` adds it, diagnostic). Its
/// transpose turns an adjoint light ion into an adjoint proton with weight
/// `w·X/σ_coll`, where `X` sums the p → ion column over EVERY proton group —
/// evaporation alphas come from all proton energies, so `X/σ_coll` is ~10–50
/// in the low alpha groups and the alpha-source adjoint's variance explodes
/// (adj ± 50% at 16 000 histories, against ± 5% without it). What the adjoint
/// therefore leaves out is the dose of light ions MADE BY PROTONS — the same
/// thing whether the run's source is protons, light ions or both, so a proton
/// environment, an alpha environment and their sum stay consistent; its size
/// is measured forward in docs/adjoint-multigroup.md §4.
pub fn p_to_light_ion_in(mode: TransportMode) -> bool {
    static FWD: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    static ADJ: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    match mode {
        TransportMode::Forward => {
            *FWD.get_or_init(|| std::env::var("SRTC_P_TO_LIGHT_ION").map_or(true, |v| v != "0"))
        }
        TransportMode::Adjoint => {
            *ADJ.get_or_init(|| std::env::var("SRTC_ADJ_P_TO_LIGHT_ION").is_ok_and(|v| v == "1"))
        }
    }
}

impl MultigroupXs {
    pub fn new(data: &crate::adjoint::MultigroupData) -> anyhow::Result<Self> {
        Self::for_species(data, super::ParticleType::Photon)
    }

    /// Fully-coupled operator: every species block reachable (`CoupledMask::All`).
    /// Use for runs whose particles span blocks — e.g. the track-recording
    /// adjoint run, which births per response group across e/γ/p/n. The
    /// default [`Self::new`] carries the historical `Leptons` mask, which
    /// silently empties the hadron and neutron sampling tables: adjoint
    /// neutrons then die at their first collision (σ_scatter = 0 → implicit
    /// capture), which is why neutron tracks never appeared in the viewer.
    pub fn for_coupled_all(data: &crate::adjoint::MultigroupData) -> anyhow::Result<Self> {
        Self::for_coupled_all_light_ions(data, false)
    }

    /// [`Self::for_coupled_all`], with the light-ion blocks live in the
    /// adjoint when the run has a light-ion (α / ³He / d / t) source — see
    /// the `light_ions_live` field.
    pub fn for_coupled_all_light_ions(
        data: &crate::adjoint::MultigroupData,
        light_ions: bool,
    ) -> anyhow::Result<Self> {
        let mut xs = Self::build(data)?;
        xs.primary = super::ParticleType::Photon;
        xs.coupled = CoupledMask::All;
        xs.light_ions_live = light_ions;
        xs.build_sampling_tables();
        Ok(xs)
    }

    /// The same operator with the light-ion blocks switched on or off in the
    /// adjoint (rebuilds the sampling tables). For a pass whose source is a
    /// light ion but whose primary is not — e.g. the adjoint (proton response,
    /// alpha source) pass.
    pub fn with_light_ions(mut self, on: bool) -> Self {
        if self.light_ions_live != on {
            self.light_ions_live = on;
            self.build_sampling_tables();
        }
        self
    }

    /// The same operator with neutron transport switched on or off — see the
    /// `neutrons_live` field. Rebuilds the sampling tables on a change.
    pub fn with_neutrons(mut self, on: bool) -> Self {
        if self.neutrons_live != on {
            self.neutrons_live = on;
            self.build_sampling_tables();
        }
        self
    }

    /// Whether neutrons are transported (see [`Self::with_neutrons`]).
    pub fn neutrons_live(&self) -> bool {
        self.neutrons_live
    }

    /// Whether the light-ion blocks take part in the adjoint operator (the run
    /// has a light-ion source) — see the `light_ions_live` field.
    pub fn light_ions_live(&self) -> bool {
        self.light_ions_live
    }

    /// True when the transfer `from → to` is part of this operator in `mode`:
    /// the coupled mask allows `to`, it is not a light-ion group of an adjoint
    /// run without a light-ion source, and it is not a proton → light-ion
    /// production entry the mode leaves out (see [`p_to_light_ion_in`]).
    fn allows(
        &self,
        m: &srtc_data::MultigroupMatrices,
        mode: TransportMode,
        from: usize,
        to: usize,
    ) -> bool {
        if !self.coupled.allows_group(m, to) {
            return false;
        }
        // No bremsstrahlung: forward e → γ, and its transpose, adjoint γ → e.
        if self.coupled == CoupledMask::LeptonsNoBrems {
            let is_e = |g: usize| g < m.n_e();
            let is_g = |g: usize| g >= m.n_e() && g < m.n_e() + m.n_g();
            let brems = match mode {
                TransportMode::Forward => is_e(from) && is_g(to),
                TransportMode::Adjoint => is_g(from) && is_e(to),
            };
            if brems {
                return false;
            }
        }
        if to >= m.alpha_base() && mode == TransportMode::Adjoint && !self.light_ions_live {
            return false;
        }
        // Neutrons off: no adjoint particle becomes a neutron. The FORWARD rows
        // keep them, so a proton reaction is still sampled at its true rate and
        // loses the energy its neutrons take; the tracker does not bank them.
        if !self.neutrons_live
            && mode == TransportMode::Adjoint
            && to >= m.neutron_base()
            && to < m.neutron_end()
        {
            return false;
        }
        // Proton or neutron → light-ion production: forward the entry is
        // nucleon (from) → ion (to); its adjoint transpose is ion (from) →
        // nucleon (to). Both nucleon blocks, hadron then neutron.
        let is_p = |g: usize| g >= m.hadron_base() && g < m.neutron_end();
        let is_ion = |g: usize| g >= m.alpha_base() && g < m.triton_end();
        let p_to_ion = match mode {
            TransportMode::Forward => is_p(from) && is_ion(to),
            TransportMode::Adjoint => is_ion(from) && is_p(to),
        };
        !p_to_ion || p_to_light_ion_in(mode)
    }

    /// Build with a coupled-particle mask matching the primary species.
    pub fn for_species(
        data: &crate::adjoint::MultigroupData,
        primary: super::ParticleType,
    ) -> anyhow::Result<Self> {
        let mut xs = Self::build(data)?;
        xs.primary = primary;
        xs.coupled = CoupledMask::from_primary(primary);
        xs.light_ions_live = super::coupled::is_light_ion(primary);
        xs.build_sampling_tables();
        Ok(xs)
    }

    /// As [`Self::for_species`], with the coupled mask given explicitly.
    pub fn for_species_masked(
        data: &crate::adjoint::MultigroupData,
        primary: super::ParticleType,
        mask: CoupledMask,
    ) -> anyhow::Result<Self> {
        let mut xs = Self::build(data)?;
        xs.primary = primary;
        xs.coupled = mask;
        xs.light_ions_live = super::coupled::is_light_ion(primary);
        xs.build_sampling_tables();
        Ok(xs)
    }

    /// Precompute the per-group sampling tables for EVERY loaded material ×
    /// both transport modes (E2a). Runs once at engine construction; depends
    /// on the coupled mask, so `for_species` calls it after setting the mask.
    /// `transfer_p0_coupling` self-corrects the within-group element, so a
    /// single ascending-`to` pass reproduces the old on-the-fly traversal.
    fn build_sampling_tables(&mut self) {
        let ids: Vec<usize> = self.materials.keys().copied().collect();
        let mut sampling = HashMap::default();
        for id in ids {
            let m = self.materials[&id].clone(); // Arc clone (borrow release)
            let m = m.as_ref();
            for mode in [TransportMode::Forward, TransportMode::Adjoint] {
                let mut per_group = Vec::with_capacity(self.n_total);
                for from in 0..self.n_total {
                    let (blo, bhi) = block_range(m, from);
                    let mut t = GroupSampleTable::default();
                    for to in 0..self.n_total {
                        if !self.allows(m, mode, from, to) {
                            continue;
                        }
                        let w = transfer_p0_coupling(m, mode, from, to);
                        if w <= 0.0 {
                            continue;
                        }
                        t.out_energy += w * self.group_energies_mev[to];
                        if to >= blo && to < bhi {
                            t.same += w;
                            t.same_cdf.push((to as u32, t.same));
                        } else {
                            t.cross += w;
                            t.cross_cdf.push((to as u32, t.cross));
                            if !matches!(
                                species_of_group(m, to),
                                super::ParticleType::Neutron | super::ParticleType::Photon
                            ) {
                                t.charged_cross_energy += w * self.group_energies_mev[to];
                            }
                        }
                    }
                    // Long-lived tables: drop push-doubling slack (up to 2×
                    // over O(materials · modes · n_total²) entries).
                    t.same_cdf.shrink_to_fit();
                    t.cross_cdf.shrink_to_fit();
                    per_group.push(t);
                }
                sampling.insert((id, mode), per_group);
            }
        }
        self.sampling = sampling;
        self.build_discrete_brems_tables();
        self.build_annihilation_tables();
        self.build_fluorescence_tables();
    }

    /// σ_t of neutron coupled `group` at lethargy fraction `position` inside
    /// it, relative to the group value (`MultigroupMatrices::neutron_fine_total`).
    /// 1 outside the neutron block, in void, and for a library without the data.
    pub fn neutron_fine_ratio(&self, group: usize, material_id: usize, position: f64) -> f64 {
        self.neutron_fine_row(group, material_id).map_or(1.0, |r| {
            r[((position * r.len() as f64) as usize).min(r.len() - 1)]
        })
    }

    /// An adjoint neutron arriving in `group` at a collision in `material_id`:
    /// `(weight factor, position)`. Forward, a neutron at position m of the group
    /// scatters out at r(m) times the group rate, so the transpose arrives at m
    /// in proportion to r(m) and carries the mean of r.
    pub fn sample_adjoint_neutron_arrival(
        &self,
        group: usize,
        material_id: usize,
        rng: &mut dyn RngCore,
    ) -> (f64, f64) {
        let Some(r) = self.neutron_fine_row(group, material_id) else {
            return (1.0, rng.gen::<f64>());
        };
        let sum: f64 = r.iter().sum();
        let mut left = rng.gen::<f64>() * sum;
        let mut bin = 0;
        while bin + 1 < r.len() && left >= r[bin] {
            left -= r[bin];
            bin += 1;
        }
        let n = r.len() as f64;
        (sum / n, (bin as f64 + rng.gen::<f64>()) / n)
    }

    fn neutron_fine_row(&self, group: usize, material_id: usize) -> Option<&[f64]> {
        if material_id == VOID_MATERIAL {
            return None;
        }
        let m = self.matrices(material_id)?;
        let (n_n, bins) = (m.n_n(), srtc_data::types::NEUTRON_FINE_BINS);
        let g = group.checked_sub(m.neutron_base())?;
        (g < n_n)
            .then(|| m.neutron_fine_total.get(g * bins..(g + 1) * bins))
            .flatten()
    }

    /// Index the per-material fluorescence production both ways.
    fn build_fluorescence_tables(&mut self) {
        let mut out = HashMap::default();
        for (&id, m) in &self.materials {
            let base = m.photon_base();
            let mut t = FluorescenceTable::default();
            for triplet in m.fluorescence_gamma.chunks_exact(3) {
                let (from, to, rate) = (
                    base + triplet[0] as usize,
                    base + triplet[1] as usize,
                    triplet[2],
                );
                if rate <= 0.0
                    || !self.coupled.allows_group(m, from)
                    || !self.coupled.allows_group(m, to)
                {
                    continue;
                }
                for (table, key, other) in [(&mut t.rows, from, to), (&mut t.columns, to, from)] {
                    let cdf = table.entry(key).or_default();
                    let so_far = cdf.last().map_or(0.0, |c: &(u32, f64)| c.1);
                    cdf.push((other as u32, so_far + rate));
                }
            }
            if !t.rows.is_empty() {
                out.insert(id, t);
            }
        }
        self.fluorescence = out;
    }

    /// Fluorescence rate [1/cm] for a photon in coupled `group`: forward, the
    /// photons its photoelectric absorptions lead to; adjoint, the transposed
    /// column of a photon in a line's group.
    pub fn fluorescence_rate_cm1(
        &self,
        group: usize,
        material_id: usize,
        mode: TransportMode,
    ) -> f64 {
        if material_id == VOID_MATERIAL {
            return 0.0;
        }
        self.fluorescence
            .get(&material_id)
            .and_then(|t| t.side(mode).get(&group))
            .and_then(|cdf| cdf.last())
            .map_or(0.0, |c| self.volume_macroscopic(c.1, material_id))
    }

    /// Draw the group at the other end of a fluorescence transfer, ∝ its rate.
    pub fn sample_fluorescence_group(
        &self,
        group: usize,
        material_id: usize,
        mode: TransportMode,
        rng: &mut dyn RngCore,
    ) -> Option<usize> {
        let cdf = self
            .fluorescence
            .get(&material_id)?
            .side(mode)
            .get(&group)?;
        let target = rng.gen::<f64>() * cdf.last()?.1;
        Some(sample_from_cdf(cdf, target, cdf[0].0 as usize))
    }

    /// Index the per-material annihilation production (cheap: n_g per
    /// material). Warns once per process when a material's library predates
    /// the term, since pair production there then emits no 0.511 MeV photons.
    fn build_annihilation_tables(&mut self) {
        static WARNED: std::sync::Once = std::sync::Once::new();
        let Some(reference) = self.materials.get(&self.default_material).cloned() else {
            return;
        };
        let (g_lo, n_g) = (reference.photon_base(), reference.n_g());
        let ga = (n_g > 0)
            .then(|| self.group_of_energy_for(ANNIHILATION_PHOTON_MEV, super::ParticleType::Photon))
            .filter(|&ga| self.coupled.allows_group(&reference, ga));
        self.annihilation_group = ga;
        let mut out = HashMap::default();
        let mut legacy: Vec<usize> = Vec::new();
        for (&id, m) in &self.materials {
            if !m.has_annihilation() {
                legacy.push(id);
                continue;
            }
            let mut t = AnnihilationTable {
                rate_mass: vec![0.0; self.n_total],
                ..Default::default()
            };
            for g in 0..n_g {
                let a = m.annihilation_production(g);
                if a > 0.0 {
                    t.rate_mass[g_lo + g] = a;
                    t.total_mass += a;
                    t.cdf.push(((g_lo + g) as u32, t.total_mass));
                }
            }
            out.insert(id, t);
        }
        self.annihilation = out;
        if !legacy.is_empty() {
            legacy.sort_unstable();
            WARNED.call_once(|| {
                eprintln!(
                    "srtc: WARNING multigroup material(s) {legacy:?} come from a library that \
                     predates the positron-annihilation term (multigroup format < 2): pair \
                     production there emits no 0.511 MeV photons. Rebuild with \
                     `srtc data build-multigroup`."
                );
            });
        }
    }

    /// Coupled index of the photon group annihilation photons are born in.
    pub fn annihilation_group(&self) -> Option<usize> {
        self.annihilation_group
    }

    /// Forward annihilation-photon production [photons/cm] for a photon in
    /// coupled `group`: `2·Σ_pair·ρ`. Zero for non-photon groups, below the pair
    /// threshold, in void, or for a legacy (format-1) material.
    pub fn annihilation_production_cm1(&self, group: usize, material_id: usize) -> f64 {
        if self.annihilation_group.is_none() || material_id == VOID_MATERIAL {
            return 0.0;
        }
        self.annihilation
            .get(&material_id)
            .and_then(|t| t.rate_mass.get(group))
            .map(|&a| self.volume_macroscopic(a, material_id))
            .unwrap_or(0.0)
    }

    /// Binding energy a photon in coupled `group` leaves at the site through
    /// photoelectric absorption [MeV/cm]: `Σ_pe·⟨E_binding⟩·ρ`
    /// (`MultigroupMatrices::photoelectric_binding`). Zero for non-photon
    /// groups, in void, or for a library built before the term existed (whose
    /// photo-electrons carry the full photon energy).
    pub fn photoelectric_binding_mev_cm1(&self, group: usize, material_id: usize) -> f64 {
        if material_id == VOID_MATERIAL {
            return 0.0;
        }
        self.matrices(material_id)
            .and_then(|m| {
                let g = group.checked_sub(m.photon_base())?;
                (g < m.n_g()).then(|| m.photoelectric_binding(g))
            })
            .map(|b| self.volume_macroscopic(b, material_id))
            .unwrap_or(0.0)
    }

    /// Transposed (adjoint) annihilation rate [1/cm] for an adjoint photon in
    /// coupled `group`: `Σ_g 2·Σ_pair(g)·ρ` in the 0.511 MeV group, else zero.
    pub fn annihilation_adjoint_rate_cm1(&self, group: usize, material_id: usize) -> f64 {
        if self.annihilation_group != Some(group) || material_id == VOID_MATERIAL {
            return 0.0;
        }
        self.annihilation
            .get(&material_id)
            .map(|t| self.volume_macroscopic(t.total_mass, material_id))
            .unwrap_or(0.0)
    }

    /// Draw the forward origin group of an adjoint annihilation transfer,
    /// ∝ `2·Σ_pair(g)` (the transposed column of the 0.511 MeV group).
    pub fn sample_annihilation_origin(
        &self,
        material_id: usize,
        rng: &mut dyn RngCore,
    ) -> Option<usize> {
        let t = self.annihilation.get(&material_id)?;
        if t.cdf.is_empty() || t.total_mass <= 0.0 {
            return None;
        }
        let target = rng.gen::<f64>() * t.total_mass;
        Some(sample_from_cdf(&t.cdf, target, t.cdf[0].0 as usize))
    }

    /// Precompute the Phase-5 discrete-brems tables (cheap: n_e × n_γ per
    /// material, once at construction; used only under `SRTC_E_DISCRETE_BREMS`
    /// but always built so diagnostics can inspect them).
    fn build_discrete_brems_tables(&mut self) {
        let ids: Vec<usize> = self.materials.keys().copied().collect();
        let mut out = HashMap::default();
        for id in ids {
            let m = self.materials[&id].clone();
            let m = m.as_ref();
            let n_e = m.n_e();
            let (g_lo, g_hi) = (m.photon_base(), m.photon_base() + m.n_g());
            let mut t = DiscreteBremsTables {
                rad_rate_mass: vec![0.0; n_e],
                row_rate_mass: vec![0.0; n_e],
                col_rate_mass: vec![0.0; n_e],
                col_cdf: vec![Vec::new(); n_e],
            };
            // Column accumulation: forward e-fork g' → (γ at `to`, e' at g).
            // Below-lowest-e landings are absorption (row deficit) — the
            // adjoint diagonal uses the FULL row rate (toy recipe).
            let e_lowest = self.group_energies_mev[n_e - 1];
            let mut cols: Vec<Vec<(u32, f64)>> = vec![Vec::new(); n_e];
            for gp in 0..n_e {
                let e_from = self.group_energies_mev[gp];
                for to in g_lo..g_hi {
                    let w = m.forward(0, gp, to);
                    if w <= 0.0 {
                        continue;
                    }
                    let k = self.group_energies_mev[to];
                    t.rad_rate_mass[gp] += w * k;
                    t.row_rate_mass[gp] += w;
                    let e_after = e_from - k;
                    if e_after > e_lowest {
                        let g = nearest_group_linear(&self.group_energies_mev[0..n_e], e_after);
                        cols[g].push((gp as u32, w));
                    }
                }
            }
            for (g, mut entries) in cols.into_iter().enumerate() {
                entries.sort_by_key(|&(gp, _)| gp);
                let mut cum = 0.0;
                let mut cdf = Vec::with_capacity(entries.len());
                for (gp, w) in entries {
                    cum += w;
                    cdf.push((gp, cum));
                }
                t.col_rate_mass[g] = cum;
                t.col_cdf[g] = cdf;
            }
            out.insert(id, t);
        }
        self.brems_discrete = out;
    }

    fn brems_tables(&self, material_id: usize) -> Option<(&DiscreteBremsTables, f64)> {
        let id = if self.brems_discrete.contains_key(&material_id) {
            material_id
        } else {
            self.default_material
        };
        let t = self.brems_discrete.get(&id)?;
        let rho = self.densities_g_cm3.get(&id).copied().unwrap_or(1.0);
        Some((t, rho))
    }

    fn table(
        &self,
        material_id: usize,
        mode: TransportMode,
        group: usize,
    ) -> Option<&GroupSampleTable> {
        self.sampling
            .get(&(material_id, mode))
            .and_then(|v| v.get(group))
    }

    fn group_index_range(&self, m: &srtc_data::MultigroupMatrices) -> (usize, usize) {
        // Each species its own block; only the rustino shares the proton
        // block. A species with no block here is an empty range.
        species_range(m, self.primary).unwrap_or((m.triton_end(), m.triton_end()))
    }

    /// Map kinetic energy to a group index in the species' own block (see
    /// [`species_range`]). A species with no block in this library (a light
    /// ion on an older schema, any z > 2 ion — refused at run setup) maps to
    /// the block edge.
    pub fn group_of_energy_for(&self, e_mev: f64, species: super::ParticleType) -> usize {
        let m = self.matrices_ref();
        let (lo, hi) = species_range(m, species).unwrap_or((m.triton_end(), m.triton_end()));
        let hi = hi.min(self.group_energies_mev.len());
        if lo >= hi {
            return lo.min(self.n_total.saturating_sub(1));
        }
        let block = &self.group_energies_mev[lo..hi];
        lo + if self.blocks_monotone {
            nearest_group_monotone(block, e_mev)
        } else {
            nearest_group_linear(block, e_mev)
        }
    }

    /// Kinetic-energy span [MeV] the multigroup mesh actually covers for
    /// `species`, as `(lowest group energy, highest group energy)`.
    ///
    /// [`Self::group_of_energy_for`] snaps anything outside this span to the
    /// nearest group **silently**. That is fine for a particle slowing past the
    /// bottom of the mesh, but a *source* above the top is transported as if it
    /// were born at the ceiling — a 1 GeV electron against a 100 MeV electron
    /// mesh moves like a 100 MeV one, with no error and no visible clue. Callers
    /// that know a birth energy up front should compare it against this.
    pub fn energy_span_for(&self, species: super::ParticleType) -> Option<(f64, f64)> {
        let m = self.matrices(self.default_material)?;
        let (lo, hi) = species_range(m, species)?;
        let hi = hi.min(self.group_energies_mev.len());
        if lo >= hi {
            return None;
        }
        let block = &self.group_energies_mev[lo..hi];
        let min = block.iter().copied().fold(f64::INFINITY, f64::min);
        let max = block.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        (min.is_finite() && max.is_finite()).then_some((min, max))
    }

    /// Inclusive `[lo, hi)` multigroup range for the primary particle species.
    pub fn primary_group_range(&self) -> (usize, usize) {
        if let Some(m) = self.matrices(self.default_material) {
            self.group_index_range(m)
        } else {
            (0, self.n_total)
        }
    }

    fn build(data: &crate::adjoint::MultigroupData) -> anyhow::Result<Self> {
        if data.materials.is_empty() {
            anyhow::bail!("multigroup data contains no materials");
        }
        let reference = &data.materials[0];
        let n_total = reference.n_total;
        let group_energies_mev: Vec<f64> = reference
            .group_energies()
            .iter()
            .map(|e_ev| e_ev / 1.0e6)
            .collect();
        let default_material = reference.material_id as usize;
        let mut materials = HashMap::default();
        let mut densities_g_cm3 = HashMap::default();
        for m in &data.materials {
            let id = m.material_id as usize;
            materials.insert(id, m.clone());
            let rho = MaterialKind::from_id(m.material_id)
                .map(|k| k.density_g_cm3())
                .unwrap_or(1.0);
            densities_g_cm3.insert(id, rho);
        }
        // Cells at a density of their own: the same per-gram data.
        for (variant, material) in crate::physics::materials::density_variants() {
            if let Some(m) = materials.get(&usize::from(material.id())).cloned() {
                materials.insert(usize::from(variant.id()), m);
                densities_g_cm3.insert(usize::from(variant.id()), variant.density_g_cm3());
            }
        }
        let blocks_monotone = {
            let (n_e, n_g, nb) = (reference.n_e(), reference.n_g(), reference.neutron_base());
            let edges = [
                0,
                n_e,
                n_e + n_g,
                nb,
                reference.neutron_end(),
                reference.he3_base(),
                reference.he3_end(),
                reference.triton_base(),
                n_total,
            ];
            edges.windows(2).all(|w| {
                let (lo, hi) = (w[0], w[1].min(group_energies_mev.len()));
                lo >= hi || {
                    let b = &group_energies_mev[lo..hi];
                    b.windows(2).all(|p| p[0] < p[1]) || b.windows(2).all(|p| p[0] > p[1])
                }
            })
        };
        Ok(Self {
            materials,
            brems_discrete: HashMap::default(),
            annihilation: HashMap::default(),
            annihilation_group: None,
            fluorescence: HashMap::default(),
            densities_g_cm3,
            sampling: HashMap::default(),
            group_energies_mev,
            blocks_monotone,
            n_total,
            default_material,
            coupled: CoupledMask::All,
            primary: super::ParticleType::Photon,
            force_isotropic_scatter: std::env::var("SRTC_FORCE_ISO_SCATTER")
                .map(|v| v == "1" || v.eq_ignore_ascii_case("true"))
                .unwrap_or(false),
            light_ions_live: false,
            neutrons_live: true,
        })
    }

    /// The material's own matrices, or `None`. Never another material's: this
    /// used to hand back the default (aluminium) for a missing id, which is how
    /// an air geometry once transported as aluminium. `srtc mc3d` refuses a
    /// geometry material the library lacks before the first history.
    fn matrices(&self, material_id: usize) -> Option<&srtc_data::MultigroupMatrices> {
        self.materials.get(&material_id).map(|a| a.as_ref())
    }

    /// Test helper: replace material matrices (e.g. brems-off override).
    #[cfg(any(test, feature = "geometry_3d"))]
    pub fn with_material(
        mut self,
        material_id: usize,
        matrices: srtc_data::MultigroupMatrices,
    ) -> Self {
        self.materials
            .insert(material_id, std::sync::Arc::new(matrices));
        // Keep the E2a precomputed tables in sync with the material set.
        self.build_sampling_tables();
        self
    }

    /// Macroscopic same-block and cross-block reactive transfer [1/cm] at `group`.
    pub fn reactive_macroscopic_cm1(
        &self,
        group: usize,
        material_id: usize,
        mode: TransportMode,
    ) -> (f64, f64) {
        let Some(m) = self.matrices(material_id) else {
            return (0.0, 0.0);
        };
        let (same, cross) = self.reactive_mass(m, group, mode);
        (
            self.volume_macroscopic(same, material_id),
            self.volume_macroscopic(cross, material_id),
        )
    }

    /// Mean energy [MeV] a forward NEUTRON collision in `group` leaves at the
    /// collision site, for a collision rate `sigma_collision_cm1`.
    ///
    /// With the material's kerma factor `kerma_mev_cm2_g` (the energy a neutron
    /// hands to ALL charged products per unit fluence per gram, from the
    /// evaluation): the kerma less the energy of the charged products this
    /// operator transports — the n → p block, and any light-ion block the
    /// neutron row feeds — which are banked and deposit it along their own
    /// tracks. What remains is the recoil nucleus and the charged products
    /// that are not transported.
    ///
    /// Without a kerma factor (`None`): the operator's energy balance,
    /// `E(g) − Σ_to σ(g→to)·E(to) / σ_coll` over every block. That is an upper
    /// bound, since it also counts the reaction's binding energy (about 8 MeV
    /// per nucleon removed), which is not deposited anywhere.
    ///
    /// Clamped at zero either way.
    pub fn neutron_collision_local_mev(
        &self,
        group: usize,
        material_id: usize,
        sigma_collision_cm1: f64,
        kerma_mev_cm2_g: Option<f64>,
    ) -> f64 {
        if material_id == VOID_MATERIAL || sigma_collision_cm1 <= 0.0 {
            return 0.0;
        }
        let Some(t) = self.table(material_id, TransportMode::Forward, group) else {
            return 0.0;
        };
        match kerma_mev_cm2_g {
            Some(k) => {
                self.volume_macroscopic((k - t.charged_cross_energy).max(0.0), material_id)
                    / sigma_collision_cm1
            }
            None => {
                let carried =
                    self.volume_macroscopic(t.out_energy, material_id) / sigma_collision_cm1;
                (self.group_energies_mev[group] - carried).max(0.0)
            }
        }
    }

    /// Energy [MeV] a nuclear reaction in coupled `group` deposits at the
    /// reaction site in `material_id` (the light-ion blocks' z ≥ 3 slow
    /// remnants, multigroup schema 3; zero otherwise, in void, or for an older
    /// library).
    pub fn nuclear_local_mev(&self, group: usize, material_id: usize) -> f64 {
        if material_id == VOID_MATERIAL {
            return 0.0;
        }
        self.matrices(material_id)
            .map(|m| m.nuclear_local(group))
            .unwrap_or(0.0)
    }

    /// Reactions that keep a proton in its group or move it to the
    /// neighbouring one (forward: down; adjoint: up), as `(group, rate [1/cm],
    /// mean cosine)`. The library stores them apart from the elastic
    /// scattering and the slowing down they share a matrix element with.
    pub fn proton_near_reactions(
        &self,
        group: usize,
        material_id: usize,
        mode: TransportMode,
    ) -> [(usize, f64, f64); 2] {
        let none = [(group, 0.0, 0.0); 2];
        let Some(m) = self.matrices(material_id) else {
            return none;
        };
        let entry = |to: usize, v: [f64; 2]| {
            (
                to,
                self.volume_macroscopic(v[0], material_id),
                if v[0] > 0.0 { v[1] / v[0] } else { 0.0 },
            )
        };
        let own = m.proton_near(group);
        let (blo, _) = block_range(m, group);
        let next = match mode {
            TransportMode::Forward => entry(group + 1, [own[2], own[3]]),
            TransportMode::Adjoint if group > blo => {
                let above = m.proton_near(group - 1);
                entry(group - 1, [above[2], above[3]])
            }
            TransportMode::Adjoint => none[1],
        };
        [entry(group, [own[0], own[1]]), next]
    }

    pub fn within_group_mu_bar(&self, group: usize, material_id: usize) -> Option<f64> {
        let m = self.matrices(material_id)?;
        let p0 = m.forward(0, group, group);
        if p0 <= 0.0 {
            return None;
        }
        Some((m.forward(1, group, group) / p0).clamp(0.0, 0.9999))
    }

    /// Sample a cross-species (production) out-group from `group` — e.g. the
    /// bremsstrahlung photon group for an electron. Used by the CH-MS path, which
    /// drives elastic scatter itself and routes only production through the matrix.
    pub fn sample_cross_out_group(
        &self,
        group: usize,
        material_id: usize,
        mode: TransportMode,
        rng: &mut dyn RngCore,
    ) -> Option<usize> {
        let m = self.matrices(material_id)?;
        let (_same, cross) = self.reactive_mass(m, group, mode);
        if cross <= 0.0 {
            return None;
        }
        Some(self.sample_out_group(m, group, mode, false, rng))
    }

    /// Macroscopic P₀ coupling from `from` to `to` [1/cm].
    pub fn coupling_macroscopic_cm1(
        &self,
        from: usize,
        to: usize,
        material_id: usize,
        mode: TransportMode,
    ) -> f64 {
        let Some(m) = self.matrices(material_id) else {
            return 0.0;
        };
        self.volume_macroscopic(transfer_p0_coupling(m, mode, from, to), material_id)
    }

    /// Coupled groups from which an ADJOINT history can still reach one of
    /// `targets` (the groups its source is non-zero in), through any chain of
    /// transfers this operator allows in `material_ids`.
    ///
    /// An adjoint history scores only when it arrives in a source group, and an
    /// adjoint lepton never loses energy, so a birth above the source's highest
    /// energy scores nothing with certainty. Edges are the non-zero adjoint
    /// transfer elements of every material, plus each group's higher-energy
    /// neighbour (the continuous climb of charged particles, which is not a
    /// collision). Read from the operator, not from a physics rule, so a
    /// channel that does raise the energy (neutron capture γ) stays reachable.
    pub fn adjoint_groups_reaching(&self, material_ids: &[usize], targets: &[bool]) -> Vec<bool> {
        let n = self.n_total;
        let mut reach: Vec<bool> = (0..n)
            .map(|g| targets.get(g).copied().unwrap_or(false))
            .collect();
        // rev[to] = groups with an adjoint edge into `to`.
        let mut rev: Vec<Vec<u32>> = vec![Vec::new(); n];
        for &id in material_ids {
            let Some(m) = self.matrices(id) else { continue };
            for from in 0..n {
                for (to, r) in rev.iter_mut().enumerate() {
                    if to != from
                        && self.allows(m, TransportMode::Adjoint, from, to)
                        && transfer_p0_coupling(m, TransportMode::Adjoint, from, to) > 0.0
                    {
                        r.push(from as u32);
                    }
                }
                if from > 0 && block_range(m, from) == block_range(m, from - 1) {
                    rev[from - 1].push(from as u32);
                }
            }
        }
        let mut stack: Vec<usize> = (0..n).filter(|&g| reach[g]).collect();
        while let Some(to) = stack.pop() {
            for &from in &rev[to] {
                let from = from as usize;
                if !reach[from] {
                    reach[from] = true;
                    stack.push(from);
                }
            }
        }
        reach
    }

    /// Sample a same-block out-group for the primary leg after cross-species production.
    pub fn sample_same_block_out_group(
        &self,
        from: usize,
        material_id: usize,
        mode: TransportMode,
        rng: &mut dyn RngCore,
    ) -> usize {
        let Some(m) = self.matrices(material_id) else {
            return from;
        };
        self.sample_out_group(m, from, mode, true, rng)
    }

    /// [`Self::sample_same_block_out_group`] among the outcomes not in `skip`
    /// (ascending), whose channels the caller carries continuously. `None` when
    /// nothing else is left. Drawn directly: a slow proton's CSDA neighbour is
    /// over 99% of its column, so redrawing until something else came up gave up
    /// most of the time below a few MeV and lost those reactions.
    pub fn sample_same_block_out_group_except(
        &self,
        from: usize,
        skip: &[usize],
        material_id: usize,
        mode: TransportMode,
        rng: &mut dyn RngCore,
    ) -> Option<usize> {
        let t = self.table(material_id, mode, from)?;
        // Cumulative interval of each skipped outcome.
        let mut gaps = Vec::with_capacity(skip.len());
        let mut left = t.same;
        for s in skip {
            if let Some(i) = t.same_cdf.iter().position(|(to, _)| *to as usize == *s) {
                let start = if i == 0 { 0.0 } else { t.same_cdf[i - 1].1 };
                gaps.push((start, t.same_cdf[i].1 - start));
                left -= t.same_cdf[i].1 - start;
            }
        }
        if left <= 1.0e-12 * t.same {
            return None;
        }
        let mut target = rng.gen::<f64>() * left;
        for (start, width) in gaps {
            if target >= start {
                target += width;
            }
        }
        Some(sample_from_cdf(&t.same_cdf, target, from)).filter(|to| !skip.contains(to))
    }

    /// Sample scatter cosine for a transfer from `from` to `to`.
    pub fn sample_transfer_mu(
        &self,
        from: usize,
        to: usize,
        material_id: usize,
        mode: TransportMode,
        rng: &mut dyn RngCore,
    ) -> f64 {
        let Some(m) = self.matrices(material_id) else {
            return sample_mu_isotropic(rng);
        };
        sample_mu_from_transfer(m, mode, from, to, rng)
    }

    /// Reference layout for species / block queries (all materials share structure).
    pub fn matrices_ref(&self) -> &srtc_data::MultigroupMatrices {
        self.materials
            .get(&self.default_material)
            .expect("multigroup reference material")
    }

    /// Density chain shared with [`Self::volume_macroscopic`]: the multigroup
    /// file first, then the compendium, then 1.0.
    pub fn density_of(&self, material_id: usize) -> f64 {
        if material_id == VOID_MATERIAL {
            return 0.0;
        }
        self.densities_g_cm3
            .get(&material_id)
            .copied()
            .or_else(|| {
                u16::try_from(material_id)
                    .ok()
                    .and_then(|id| MaterialKind::from_id(id).ok())
                    .map(|k| k.density_g_cm3())
            })
            .unwrap_or(1.0)
    }

    fn volume_macroscopic(&self, mass_macro_cm2_g: f64, material_id: usize) -> f64 {
        if material_id == VOID_MATERIAL {
            return 0.0;
        }
        // `densities_g_cm3` only covers materials actually present in the multigroup
        // file. A blanket 1.0 g/cm³ fallback once turned argon (0.00166) into a
        // ~600× overestimate of Σ; the compendium density is known for every id,
        // so `density_of` uses it, and 1.0 remains only for ids outside the
        // compendium. (`matrices()` no longer substitutes another material for a
        // missing id — it returns None.)
        mass_macro_cm2_g * self.density_of(material_id)
    }

    /// Same/cross-block reactive sums — a precomputed-table lookup (E2a); the
    /// on-the-fly fallback only runs for materials inserted without a rebuild.
    fn reactive_mass(
        &self,
        m: &srtc_data::MultigroupMatrices,
        group: usize,
        mode: TransportMode,
    ) -> (f64, f64) {
        if let Some(t) = self.table(m.material_id as usize, mode, group) {
            return (t.same, t.cross);
        }
        let mut same = 0.0;
        let mut cross = 0.0;
        let (blo, bhi) = block_range(m, group);
        for to in 0..self.n_total {
            if !self.allows(m, mode, group, to) {
                continue;
            }
            let w = transfer_p0_coupling(m, mode, group, to);
            if w <= 0.0 {
                continue;
            }
            if to >= blo && to < bhi {
                same += w;
            } else {
                cross += w;
            }
        }
        (same, cross)
    }

    fn sample_out_group(
        &self,
        m: &srtc_data::MultigroupMatrices,
        from: usize,
        mode: TransportMode,
        same_block_only: bool,
        rng: &mut dyn RngCore,
    ) -> usize {
        // E2a: precomputed CDF + binary search — identical traversal order and
        // RNG consumption to the on-the-fly versions, O(log n) per collision.
        if let Some(t) = self.table(m.material_id as usize, mode, from) {
            let (total, cdf) = if same_block_only {
                (t.same, &t.same_cdf)
            } else {
                (t.cross, &t.cross_cdf)
            };
            if total <= 0.0 {
                return from;
            }
            let target = rng.gen::<f64>() * total;
            return sample_from_cdf(cdf, target, from);
        }
        // Two-pass CDF walk with NO per-call allocation (E1); RNG consumption is
        // identical to the old Vec-building version (one `gen` after the total).
        let (blo, bhi) = block_range(m, from);
        let eligible = |to: usize| {
            if !self.allows(m, mode, from, to) {
                return false;
            }
            let in_same = to >= blo && to < bhi;
            in_same == same_block_only
        };
        let mut total = 0.0;
        let mut last_positive: Option<usize> = None;
        for to in 0..self.n_total {
            if !eligible(to) {
                continue;
            }
            let w = transfer_p0_coupling(m, mode, from, to);
            if w > 0.0 {
                total += w;
                last_positive = Some(to);
            }
        }
        if total <= 0.0 {
            return from;
        }
        let target = rng.gen::<f64>() * total;
        let mut acc = 0.0;
        for to in 0..self.n_total {
            if !eligible(to) {
                continue;
            }
            let w = transfer_p0_coupling(m, mode, from, to);
            if w > 0.0 {
                acc += w;
                if target <= acc {
                    return to;
                }
            }
        }
        last_positive.unwrap_or(from)
    }
}

impl CrossSections for MultigroupXs {
    fn n_groups(&self) -> usize {
        self.n_total
    }

    fn material_density_g_cm3(&self, material_id: usize) -> f64 {
        self.density_of(material_id)
    }

    fn sigma_total(&self, group: usize, material_id: usize) -> f64 {
        if self.primary.is_scoring_only() || material_id == VOID_MATERIAL {
            return 0.0;
        }
        // The flight rate is σ_t less the SAME within-group correction the
        // scatter side subtracts (`within_group_transport_delta`, clamped at
        // zero), so never above σ_t. Where the within-group P1 moment is
        // negative (backward elastic at an iron resonance) the stored σ_tr
        // exceeds σ_t; flying on it while the scatter side took no correction
        // made extra collisions with no extra scatter — the infinite-iron
        // neutron flux read 0.95–0.97 of the operator below 100 keV.
        let mass = self
            .matrices(material_id)
            .and_then(|m| {
                let st = m.sigma_total.get(group).copied();
                m.sigma_transport
                    .get(group)
                    .copied()
                    .filter(|&v| v > 0.0)
                    .map(|tr| st.map_or(tr, |t| tr.min(t)))
                    .or(st)
            })
            .unwrap_or(0.0);
        self.volume_macroscopic(mass, material_id)
    }

    fn sigma_scatter(&self, group: usize, material_id: usize, mode: TransportMode) -> f64 {
        if self.primary.is_scoring_only() || material_id == VOID_MATERIAL {
            return 0.0;
        }
        let Some(m) = self.matrices(material_id) else {
            return 0.0;
        };
        // Only same-block (like-particle) scatter contributes to the primary's
        // survival fraction. Cross-block production (Compton recoil electrons,
        // pair leptons, photo-electrons) represents absorption of the primary
        // photon species and must NOT enter the survival numerator.
        let (same, _cross) = self.reactive_mass(m, group, mode);
        self.volume_macroscopic(same, material_id)
    }

    fn same_block_element_cm1(
        &self,
        group: usize,
        to: usize,
        material_id: usize,
        mode: TransportMode,
    ) -> f64 {
        if material_id == VOID_MATERIAL {
            return 0.0;
        }
        let Some(m) = self.matrices(material_id) else {
            return 0.0;
        };
        let (blo, bhi) = block_range(m, group);
        if to < blo || to >= bhi {
            return 0.0;
        }
        self.volume_macroscopic(transfer_p0_coupling(m, mode, group, to), material_id)
    }

    fn csda_neighbor_element(&self, group: usize, material_id: usize, mode: TransportMode) -> f64 {
        if material_id == VOID_MATERIAL {
            return 0.0;
        }
        let Some(m) = self.matrices(material_id) else {
            return 0.0;
        };
        let to = match mode {
            TransportMode::Forward => group + 1,
            TransportMode::Adjoint => {
                if group == 0 {
                    return 0.0;
                }
                group - 1
            }
        };
        let (blo, bhi) = block_range(m, group);
        if to < blo || to >= bhi {
            return 0.0;
        }
        // Reactions that leave a proton there are collisions, not slowing down.
        let reactions = match mode {
            TransportMode::Forward => m.proton_near(group)[2],
            TransportMode::Adjoint => m.proton_near(to)[2],
        };
        let element = transfer_p0_coupling(m, mode, group, to);
        self.volume_macroscopic((element - reactions).max(0.0), material_id)
    }

    fn electron_brems_radiative_rate(&self, group: usize, material_id: usize) -> f64 {
        if material_id == VOID_MATERIAL {
            return 0.0;
        }
        self.brems_tables(material_id)
            .and_then(|(t, _)| t.rad_rate_mass.get(group).copied())
            .unwrap_or(0.0)
    }

    fn electron_brems_row_rate_cm1(&self, group: usize, material_id: usize) -> f64 {
        if material_id == VOID_MATERIAL {
            return 0.0;
        }
        self.brems_tables(material_id)
            .and_then(|(t, rho)| t.row_rate_mass.get(group).map(|r| r * rho))
            .unwrap_or(0.0)
    }

    fn electron_brems_col_rate_cm1(&self, group: usize, material_id: usize) -> f64 {
        if material_id == VOID_MATERIAL {
            return 0.0;
        }
        self.brems_tables(material_id)
            .and_then(|(t, rho)| t.col_rate_mass.get(group).map(|r| r * rho))
            .unwrap_or(0.0)
    }

    fn sample_brems_origin(
        &self,
        group: usize,
        material_id: usize,
        rng: &mut dyn RngCore,
    ) -> Option<usize> {
        if material_id == VOID_MATERIAL {
            return None;
        }
        let (t, _) = self.brems_tables(material_id)?;
        let cdf = t.col_cdf.get(group)?;
        let total = t.col_rate_mass.get(group).copied().unwrap_or(0.0);
        if cdf.is_empty() || total <= 0.0 {
            return None;
        }
        let target = rng.gen::<f64>() * total;
        let i = cdf.partition_point(|&(_, cum)| cum < target);
        cdf.get(i)
            .or_else(|| cdf.last())
            .map(|&(gp, _)| gp as usize)
    }

    fn sample_collision(
        &self,
        group: usize,
        material_id: usize,
        mode: TransportMode,
        rng: &mut dyn RngCore,
    ) -> CollisionSample {
        self.sample_collision_csd_excluded(group, material_id, mode, 0.0, rng)
    }

    fn sample_collision_csd_excluded(
        &self,
        group: usize,
        material_id: usize,
        mode: TransportMode,
        csd_excluded_cm1: f64,
        rng: &mut dyn RngCore,
    ) -> CollisionSample {
        let Some(m) = self.matrices(material_id) else {
            return CollisionSample {
                kind: CollisionKind::SameBlockScatter,
                out_group: group,
                mu: sample_mu_isotropic(rng),
            };
        };
        let (same, cross) = self.reactive_mass(m, group, mode);
        // The flight rate had `csd_excluded_cm1` removed from it, and that rate
        // is part of `same`. Remove it here too, or the branch credits a channel
        // the flight did not fly on. Clamped at zero: the electron CSD rate is a
        // stopping-based estimate rather than the matrix element, so it can
        // exceed `same` in groups where the two disagree, and a negative weight
        // here would be worse than the inconsistency it is correcting.
        //
        // `same` is MASS-macroscopic [cm²/g]; the excluded rate arrives in
        // [1/cm]. Until 2026-11-23 the two were subtracted directly, which at
        // ρ = 2.7 over-subtracted, clamped `same` to zero and turned nearly
        // every collision into a cross-species event (4–1500× the table rate
        // in the single-particle probe — the "12.6× photons" of M4).
        let same = if csd_excluded_cm1 > 0.0 {
            let rho = self.density_of(material_id).max(1.0e-30);
            (same - csd_excluded_cm1 / rho).max(0.0)
        } else {
            same
        };
        let reactive = same + cross;
        let kind = if reactive <= 0.0 {
            CollisionKind::SameBlockScatter
        } else if rng.gen::<f64>() * reactive < same {
            CollisionKind::SameBlockScatter
        } else {
            CollisionKind::CrossSpeciesProduction
        };
        let out_group = match kind {
            CollisionKind::SameBlockScatter => self.sample_out_group(m, group, mode, true, rng),
            CollisionKind::CrossSpeciesProduction => {
                self.sample_out_group(m, group, mode, false, rng)
            }
        };
        let mu = if self.force_isotropic_scatter {
            sample_mu_isotropic(rng)
        } else {
            sample_mu_from_transfer(m, mode, group, out_group, rng)
        };
        CollisionSample {
            kind,
            out_group,
            mu,
        }
    }

    fn group_of_energy(&self, e_mev: f64) -> usize {
        self.group_of_energy_for(e_mev, self.primary)
    }

    fn energy_of_group(&self, group: usize) -> f64 {
        self.group_energies_mev.get(group).copied().unwrap_or(1.0)
    }

    fn as_multigroup(&self) -> Option<&MultigroupXs> {
        Some(self)
    }
}

/// Species for a group index (requires reference material layout).
pub fn species_for_group(
    data: &crate::adjoint::MultigroupData,
    group: usize,
) -> super::ParticleType {
    let m = &data.materials[0];
    species_of_group(m, group)
}

/// Zero all electron→photon cross-block transfer rows (brems off).
pub fn zero_electron_brems(m: &srtc_data::MultigroupMatrices) -> srtc_data::MultigroupMatrices {
    let mut out = m.clone();
    let n_e = out.n_e();
    let n_g = out.n_g();
    for e in 0..n_e {
        for g in 0..n_g {
            let to = n_e + g;
            for l in 0..=out.l_max {
                out.t_forward[(l * out.n_total + e) * out.n_total + to] = 0.0;
                // `t_adjoint` is stored as the TRANSPOSE of `t_forward`
                // (`t_adjoint(l,a,b) == t_forward(l,b,a)`, built by
                // `t.transpose()` and asserted in srtc-data's matrices), so the
                // SAME physical channel is the mirrored index. Zeroing `[e][to]`
                // in both — which this did — turned off forward brems and, in the
                // adjoint, the unrelated γ→e block (Compton/pair) while leaving
                // the reverse-brems return path fully live. Any adjoint result
                // taken with "brems off" was not brems-off.
                out.t_adjoint[(l * out.n_total + to) * out.n_total + e] = 0.0;
            }
        }
    }
    out
}

/// Index of the group energy nearest `e_mev` on a **strictly monotone** mesh
/// (either direction); the lowest index wins a tie, as in
/// [`nearest_group_linear`], which defines the answer and is what this is
/// tested against. Called on every CSD step.
fn nearest_group_monotone(group_energies: &[f64], e_mev: f64) -> usize {
    let n = group_energies.len();
    if n < 2 || !e_mev.is_finite() {
        return nearest_group_linear(group_energies, e_mev);
    }
    let split = if group_energies[0] < group_energies[n - 1] {
        group_energies.partition_point(|&e| e < e_mev)
    } else {
        group_energies.partition_point(|&e| e > e_mev)
    };
    let lo = split.saturating_sub(1);
    let hi = split.min(n - 1);
    let (d_lo, d_hi) = (
        (group_energies[lo] - e_mev).abs(),
        (group_energies[hi] - e_mev).abs(),
    );
    if d_hi < d_lo {
        hi
    } else {
        lo
    }
}

fn nearest_group_linear(group_energies: &[f64], e_mev: f64) -> usize {
    if group_energies.is_empty() {
        return 0;
    }
    let mut best = 0;
    let mut best_d = f64::INFINITY;
    for (i, &e) in group_energies.iter().enumerate() {
        let d = (e - e_mev).abs();
        if d < best_d {
            best_d = d;
            best = i;
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    /// The binary search must return exactly what the linear scan returned:
    /// ascending and descending meshes, on nodes, at midpoints (ties) and
    /// outside the span.
    #[test]
    fn nearest_group_matches_the_linear_scan() {
        let asc: Vec<f64> = (0..200).map(|i| 1.0e-3 * 1.06f64.powi(i)).collect();
        let desc: Vec<f64> = asc.iter().rev().copied().collect();
        for mesh in [&asc, &desc] {
            let mut probes: Vec<f64> = vec![0.0, -1.0, 1.0e-9, 1.0e9, f64::NAN, f64::INFINITY];
            for w in mesh.windows(2) {
                probes.extend([w[0], 0.5 * (w[0] + w[1]), 0.3 * w[0] + 0.7 * w[1]]);
            }
            probes.push(mesh[mesh.len() - 1]);
            for e in probes {
                assert_eq!(
                    nearest_group_monotone(mesh, e),
                    nearest_group_linear(mesh, e),
                    "e = {e}"
                );
            }
        }
    }

    /// Phase-5 discrete-brems tables: internal consistency on the real library
    /// (skips when data is absent). The transposed column mass must equal the
    /// row mass minus the emissions that leave the electron below the lowest
    /// group, and the matrix-implied radiative rate must sit below the ESTAR-total stopping
    /// (it is the k > k_min share of it).
    #[test]
    fn discrete_brems_tables_are_consistent() {
        let dir = std::path::Path::new("data/processed/jendl-5");
        if !dir.join("multigroup_coupled.h5").is_file() {
            crate::testsupport::note_skip("multigroup unavailable");
            return;
        }
        let mg = crate::adjoint::MultigroupData::load(dir).expect("mg");
        let xs = MultigroupXs::for_species(&mg, super::super::ParticleType::Electron).expect("xs");
        let m = mg
            .material(crate::physics::MaterialKind::Al.id())
            .expect("Al");
        let id = m.material_id as usize;
        let t = xs.brems_discrete.get(&id).expect("tables built");
        let n_e = m.n_e();
        assert_eq!(t.rad_rate_mass.len(), n_e);

        let row_total: f64 = t.row_rate_mass.iter().sum();
        let col_total: f64 = t.col_rate_mass.iter().sum();
        assert!(row_total > 0.0, "brems block empty?");
        let energy = &xs.group_energies_mev;
        let (g_lo, g_hi) = (m.photon_base(), m.photon_base() + m.n_g());
        let absorbed: f64 = (0..n_e)
            .flat_map(|from| (g_lo..g_hi).map(move |to| (from, to)))
            .filter(|&(from, to)| energy[from] - energy[to] <= energy[n_e - 1])
            .map(|(from, to)| m.forward(0, from, to).max(0.0))
            .sum();
        assert!(
            absorbed > 0.0 && absorbed < 0.5 * row_total,
            "{absorbed:.3e}"
        );
        assert!(
            (col_total / (row_total - absorbed) - 1.0).abs() < 1e-9,
            "column mass {col_total:.6e} vs row mass {row_total:.6e} less {absorbed:.6e} absorbed"
        );

        // Radiative rate below total stopping in the VALIDATED regime
        // (≲20 MeV — the AE9/mono_e5 range). KNOWN FINDING (2026-07-26): above
        // ~50 MeV the matrix-implied radiative rate EXCEEDS the ESTAR total
        // (e.g. 5.87 vs 5.07 MeV·cm²/g at 87 MeV) — the JENDL brems block is
        // hot at high energy (same provenance family as the documented
        // ">2 MeV MF26 harder than G4-SB" note). The 0.05·S floor in the CSD
        // subtraction backstops it; print the profile for visibility.
        let tables = crate::physics::PhysicsTables::load(dir).expect("tables");
        for g in 2..n_e.saturating_sub(2) {
            let e = xs.group_energies_mev[g];
            let s_tot = tables
                .stopping_power(
                    crate::physics::ParticleKind::Electron,
                    crate::physics::MaterialKind::Al,
                    e,
                )
                .unwrap_or(f64::INFINITY);
            if g % (n_e.max(16) / 16) == 0 {
                let kmean = t.rad_rate_mass[g] / t.row_rate_mass[g].max(1e-300);
                eprintln!(
                    "g{g:>3} {e:>9.3} MeV: rad_matrix {:.3e} / S_total {s_tot:.3e} = {:.2} · σ_brems {:.3e} cm²/g · ⟨k⟩/E {:.3}",
                    t.rad_rate_mass[g],
                    t.rad_rate_mass[g] / s_tot,
                    t.row_rate_mass[g],
                    kmean / e
                );
            }
            if e < 20.0 {
                assert!(
                    t.rad_rate_mass[g] < s_tot,
                    "group {g} ({e:.3} MeV): matrix radiative rate {:.3e} ≥ total stopping {s_tot:.3e}",
                    t.rad_rate_mass[g]
                );
            }
        }
    }

    #[test]
    fn rotate_preserves_unit_length_and_cosine() {
        let u = DVec3::new(0.3, -0.4, 0.86602540378).normalize();
        let mu = 0.37;
        let out = rotate_direction(u, mu, 1.1);
        assert!((out.length() - 1.0).abs() < 1e-12);
        assert!((out.dot(u) - mu).abs() < 1e-9, "cos {} vs {mu}", out.dot(u));
    }

    #[test]
    fn single_group_forward_equals_adjoint() {
        let xs = AnalyticXs::single_group(0.1, 0.06);
        assert_eq!(xs.n_groups(), 1);
        assert!((xs.sigma_total(0, 1) - 0.1).abs() < 1e-12);
        let f = xs.sigma_scatter(0, 1, TransportMode::Forward);
        let a = xs.sigma_scatter(0, 1, TransportMode::Adjoint);
        assert!((f - a).abs() < 1e-12);
        assert!((f - 0.06).abs() < 1e-12);
        assert_eq!(xs.sigma_total(0, VOID_MATERIAL), 0.0);
    }

    #[test]
    fn multigroup_analytic_transpose_consistency() {
        let xs = AnalyticXs::new(
            vec![0.2, 0.3],
            vec![vec![0.05, 0.10], vec![0.0, 0.12]],
            vec![10.0, 1.0],
        );
        assert!((xs.sigma_scatter(0, 1, TransportMode::Forward) - 0.15).abs() < 1e-12);
        assert!((xs.sigma_scatter(1, 1, TransportMode::Adjoint) - 0.22).abs() < 1e-12);
    }

    #[test]
    fn analytic_scatter_sampling_stays_in_range() {
        let xs = AnalyticXs::new(
            vec![0.2, 0.3],
            vec![vec![0.05, 0.10], vec![0.0, 0.12]],
            vec![10.0, 1.0],
        );
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        for _ in 0..1000 {
            let s = xs.sample_collision(0, 1, TransportMode::Forward, &mut rng);
            assert!(s.out_group < 2);
            assert!((-1.0..=1.0).contains(&s.mu));
        }
    }

    #[test]
    fn anisotropic_moments_bias_forward_scatter() {
        // Strong P1/P2 forward peak: σ(μ) ∝ 1 + 0.9μ + 0.4(3μ²−1)/2
        let moments = [1.0, 0.9, 0.4];
        let mut rng = ChaCha8Rng::seed_from_u64(99);
        let mut sum_mu = 0.0;
        let n = 20_000;
        for _ in 0..n {
            sum_mu += sample_mu_from_moments(&moments, &mut rng);
        }
        let mean_mu = sum_mu / n as f64;
        // The P0..P2 series 1.35μ + 1.5μ² is negative on (−0.9, 0), so the
        // exponential density stands in for it, with the stored mean.
        // σ(mean) ≈ 0.1/√n = 0.0007.
        assert!(
            (mean_mu - 0.9).abs() < 0.004,
            "forward-peaked kernel must keep its mean μ of 0.9, got {mean_mu}"
        );
    }

    /// The stand-in density's mean is the requested one at every strength and
    /// sign, and the slope solver is exact.
    #[test]
    fn exponential_density_has_the_requested_mean() {
        let mut rng = ChaCha8Rng::seed_from_u64(38);
        for mean in [-0.95, -0.3, 1.0e-7, 0.05, 0.5, 0.9, 0.99, 0.999] {
            let lambda = exponential_slope(mean);
            if mean.abs() > 0.01 {
                let back = 1.0 / lambda.tanh() - 1.0 / lambda;
                assert!(
                    (back - mean).abs() < 1.0e-9,
                    "{mean}: λ {lambda} gives {back}"
                );
            }
            let n = 40_000;
            let (mut sum, mut sq) = (0.0, 0.0);
            for _ in 0..n {
                let mu = sample_exponential_mu(lambda, &mut rng);
                assert!((-1.0..=1.0).contains(&mu));
                sum += mu;
                sq += mu * mu;
            }
            let got = sum / n as f64;
            let sem = ((sq / n as f64 - got * got).max(0.0) / n as f64).sqrt();
            assert!(
                (got - mean).abs() < 5.0 * sem + 1e-9,
                "{mean}: sampled {got} ± {sem}"
            );
        }
    }

    #[test]
    fn isotropic_moments_near_zero_mean() {
        let moments = [1.0, 0.0, 0.0];
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        let mut sum_mu = 0.0;
        let n = 5_000;
        for _ in 0..n {
            sum_mu += sample_mu_from_moments(&moments, &mut rng);
        }
        let mean_mu = sum_mu / n as f64;
        // σ = (1/√3)/√5000 = 0.0082; measured 0.0031 (2026-11-28). ≈4.3σ.
        assert!(
            mean_mu.abs() < 0.035,
            "isotropic moments should give |mean μ| < 0.035, got {mean_mu}"
        );
    }

    /// The angle sampler keeps the stored mean cosine, forward and backward,
    /// weak and strong.
    ///
    /// This is the machinery every anisotropic transfer flows through. It is
    /// tested directly because the two isotropy defects fixed in 2026-08 were
    /// *upstream* of it — the sampler was fine, it was being handed isotropic
    /// moments (neutron elastic downscatter) or bypassed outright (photons) — so
    /// a sampler test alone would not have caught them, and a transport test
    /// alone would not localize them. Both levels are needed.
    #[test]
    fn legendre_sampler_keeps_the_p1_moment() {
        let n = 40_000;
        for p1 in [-0.4, 0.0, 0.2, 0.5, 0.8] {
            let moments = [1.0, p1, 0.0, 0.0];
            let mut rng = ChaCha8Rng::seed_from_u64(20260808);
            let mut sum = 0.0;
            for _ in 0..n {
                let mu = sample_mu_from_moments(&moments, &mut rng);
                assert!(
                    mu.is_finite() && (-1.0..=1.0).contains(&mu),
                    "p1={p1}: sampled μ={mu} is not a direction cosine"
                );
                sum += mu;
            }
            let mean = sum / n as f64;
            // σ ≤ (1/√3)/√40000 = 0.0029. The clipped lobe used until
            // 2026-12-25 kept about 0.65 of a strong moment.
            assert!((mean - p1).abs() < 0.012, "p1={p1}: ⟨μ⟩ {mean:.4}");
        }
    }

    /// Isotropic moments must sample a FLAT distribution, not merely a
    /// zero-mean one — a symmetric but peaked density has zero mean too.
    #[test]
    fn isotropic_moments_sample_a_flat_distribution() {
        let moments = [1.0, 0.0, 0.0, 0.0];
        let mut rng = ChaCha8Rng::seed_from_u64(4242);
        let bins = 10;
        let n = 100_000;
        let mut hist = vec![0usize; bins];
        for _ in 0..n {
            let mu = sample_mu_from_moments(&moments, &mut rng);
            let b = (((mu + 1.0) * 0.5 * bins as f64) as usize).min(bins - 1);
            hist[b] += 1;
        }
        let expected = n as f64 / bins as f64;
        for (b, &count) in hist.iter().enumerate() {
            let dev = (count as f64 - expected).abs() / expected.sqrt();
            assert!(
                dev < 5.0,
                "bin {b} holds {count}, expected ~{expected:.0} ({dev:.1}σ) —                  isotropic sampling is not flat in μ"
            );
        }
    }

    #[test]
    fn transport_corrected_self_scatter_matches_sn_self0() {
        use std::path::Path;
        let Ok(mg) = crate::adjoint::MultigroupData::load(Path::new("data/processed/jendl-5"))
        else {
            crate::testsupport::note_skip(
                "multigroup library (data/processed/jendl-5) unavailable",
            );
            return;
        };
        let m = mg
            .material(crate::physics::MaterialKind::Al.id())
            .expect("Al");
        let g = m.hadron_base(); // highest-energy hadron group; any group suffices
        let corr = (m.sigma_total[g] - m.sigma_transport[g]).max(0.0);
        let self0_sn = (m.forward(0, g, g) - corr).max(0.0);
        let self0_mc = transfer_p0_coupling(m, TransportMode::Forward, g, g);
        assert!(
            (self0_mc - self0_sn).abs() < 1e-12,
            "3D self-scatter {self0_mc} vs SN self0 {self0_sn}"
        );
    }

    #[test]
    fn cross_group_coupling_uses_uncorrected_p0() {
        use std::path::Path;
        let Ok(mg) = crate::adjoint::MultigroupData::load(Path::new("data/processed/jendl-5"))
        else {
            crate::testsupport::note_skip(
                "multigroup library (data/processed/jendl-5) unavailable",
            );
            return;
        };
        let m = mg
            .material(crate::physics::MaterialKind::Al.id())
            .expect("Al");
        let n = m.n_total;
        for from in 0..n {
            for to in 0..n {
                if from == to {
                    continue;
                }
                let w = transfer_p0_coupling(m, TransportMode::Forward, from, to);
                let p0 = m.forward(0, from, to).max(0.0);
                assert!((w - p0).abs() < 1e-12, "from={from} to={to}");
            }
        }
    }

    #[test]
    fn multigroup_photon_energy_maps_to_photon_block() {
        use std::path::Path;
        let Ok(mg) = crate::adjoint::MultigroupData::load(Path::new("data/processed/jendl-5"))
        else {
            crate::testsupport::note_skip(
                "multigroup library (data/processed/jendl-5) unavailable",
            );
            return;
        };
        let xs = MultigroupXs::for_species(&mg, super::super::ParticleType::Electron)
            .expect("electron xs");
        let m = xs.matrices_ref();
        let g_photon = xs.group_of_energy_for(1.0, super::super::ParticleType::Photon);
        assert!(
            g_photon >= m.n_e() && g_photon < m.n_e() + m.n_g(),
            "1 MeV photon should map to photon block, got {g_photon}"
        );
        let g_electron = xs.group_of_energy_for(10.0, super::super::ParticleType::Electron);
        assert!(
            g_electron < m.n_e(),
            "10 MeV electron stays in electron block"
        );
    }

    #[test]
    fn multigroup_electron_group_maps_to_electron_block() {
        use std::path::Path;
        let Ok(mg) = crate::adjoint::MultigroupData::load(Path::new("data/processed/jendl-5"))
        else {
            crate::testsupport::note_skip(
                "multigroup library (data/processed/jendl-5) unavailable",
            );
            return;
        };
        let xs = MultigroupXs::for_species(&mg, super::super::ParticleType::Electron)
            .expect("electron xs");
        let m = xs.matrices_ref();
        let g = CrossSections::group_of_energy(&xs, 1.0);
        assert!(
            g < m.n_e(),
            "1 MeV electron mapped to group {g}, n_e={}",
            m.n_e()
        );
    }

    #[test]
    fn electron_cross_species_sampling_matches_transfer_row() {
        use crate::mc3d::coupled::block_range;
        use crate::physics::MaterialKind;
        use std::path::Path;

        let Ok(mg) = crate::adjoint::MultigroupData::load(Path::new("data/processed/jendl-5"))
        else {
            crate::testsupport::note_skip(
                "multigroup library (data/processed/jendl-5) unavailable",
            );
            return;
        };
        let xs = MultigroupXs::for_species(&mg, super::super::ParticleType::Electron)
            .expect("electron xs");
        let m = xs.matrices_ref();
        let material_id = MaterialKind::Al.id() as usize;
        let from = CrossSections::group_of_energy(&xs, 10.0);
        assert!(from < m.n_e());

        let (blo, bhi) = block_range(m, from);
        let mut expected = vec![0.0; m.n_total];
        for to in 0..m.n_total {
            if to >= blo && to < bhi {
                continue;
            }
            let w = transfer_p0_coupling(m, TransportMode::Forward, from, to);
            if w > 0.0 {
                expected[to] = w;
            }
        }
        let total: f64 = expected.iter().sum();
        assert!(total > 0.0, "no cross-species coupling at 10 MeV");

        let mut rng = ChaCha8Rng::seed_from_u64(17);
        let mut hist = vec![0usize; m.n_total];
        let n = 50_000;
        for _ in 0..n {
            let sample = xs.sample_collision(from, material_id, TransportMode::Forward, &mut rng);
            if sample.kind == CollisionKind::CrossSpeciesProduction {
                hist[sample.out_group] += 1;
            }
        }
        let samples: usize = hist.iter().sum();
        assert!(samples > 0, "need cross-species samples");

        for (to, &count) in hist.iter().enumerate() {
            if expected[to] <= 0.0 {
                assert_eq!(count, 0, "unexpected out_group {to}");
                continue;
            }
            let p_exp = expected[to] / total;
            if p_exp < 0.01 {
                continue;
            }
            let p_obs = count as f64 / samples as f64;
            let err = (p_obs - p_exp).abs() / p_exp.max(1e-30);
            // Statistics-aware bound: 5σ of the multinomial relative error at
            // these sample counts, floored at 15% (small-p groups near the 1%
            // cutoff carry ~10% statistical spread at 50k draws).
            let tol = 0.15_f64.max(5.0 * ((1.0 - p_exp) / (p_exp * samples as f64)).sqrt());
            assert!(
                err < tol,
                "out_group {to}: observed {p_obs:.4} vs expected {p_exp:.4} (err {err:.3}, tol {tol:.3})"
            );
        }
    }

    #[test]
    fn brems_off_eliminates_cross_species_production() {
        use crate::physics::MaterialKind;
        use std::path::Path;

        let Ok(mg) = crate::adjoint::MultigroupData::load(Path::new("data/processed/jendl-5"))
        else {
            crate::testsupport::note_skip(
                "multigroup library (data/processed/jendl-5) unavailable",
            );
            return;
        };
        let al_m = mg.material(MaterialKind::Al.id()).expect("Al");
        let xs = MultigroupXs::for_species(&mg, super::super::ParticleType::Electron)
            .expect("electron xs")
            .with_material(MaterialKind::Al.id() as usize, zero_electron_brems(al_m));
        let material_id = MaterialKind::Al.id() as usize;
        let mut rng = ChaCha8Rng::seed_from_u64(13);
        let mut cross = 0usize;
        for g in 0..al_m.n_e() {
            if xs.sigma_scatter(g, material_id, TransportMode::Forward) <= 0.0 {
                continue;
            }
            for _ in 0..2_000 {
                let sample = xs.sample_collision(g, material_id, TransportMode::Forward, &mut rng);
                if sample.kind == CollisionKind::CrossSpeciesProduction {
                    cross += 1;
                }
            }
        }
        assert_eq!(
            cross, 0,
            "brems-off should eliminate CrossSpeciesProduction"
        );
    }

    /// `zero_electron_brems` must turn brems off in BOTH matrices, and
    /// `t_adjoint` is stored transposed.
    ///
    /// The helper zeroed index `[e][n_e+g]` in each. In `t_forward` that is
    /// forward bremsstrahlung and correct. In `t_adjoint`, which is built as
    /// `t.transpose()` with the invariant `t_adjoint(l,a,b) == t_forward(l,b,a)`,
    /// the same index is `t_forward[γ][e]` — the unrelated Compton/pair block. So
    /// "brems off" left the adjoint's reverse-brems return path fully live and
    /// silently disabled adjoint Compton instead, and every adjoint result taken
    /// under that flag was not brems-off. Four call sites relied on it, including
    /// `tests/electron_reciprocity.rs`, whose premise is an adjoint run with
    /// brems disabled.
    ///
    /// The check is on the matrices themselves rather than on sampled histories:
    /// it is an index identity, so it should fail deterministically the moment
    /// the mirrored write is dropped again.
    #[test]
    fn zeroing_brems_clears_the_transposed_adjoint_element() {
        let dd = std::path::Path::new("data/processed/jendl-5");
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries unavailable");
            return;
        }
        let Ok(mg) = crate::adjoint::MultigroupData::load(dd) else {
            crate::testsupport::note_skip(
                "multigroup library (data/processed/jendl-5) unavailable",
            );
            return;
        };
        let m = mg
            .material(crate::physics::MaterialKind::Al.id())
            .expect("Al multigroup data");
        let (n_e, n_g) = (m.n_e(), m.n_g());
        assert!(n_e > 0 && n_g > 0, "coupled layout has no lepton blocks");

        // A forward brems element that is actually populated, so the test cannot
        // pass by looking at a row that was zero to begin with.
        let mut probe = None;
        'find: for e in 0..n_e {
            for g in 0..n_g {
                if m.forward(0, e, n_e + g) > 0.0 {
                    probe = Some((e, n_e + g));
                    break 'find;
                }
            }
        }
        let (e, to) = probe.expect("no populated e→γ element in this library");
        assert!(
            m.adjoint(0, to, e) > 0.0,
            "t_adjoint must hold the transpose of forward brems at [γ][e]"
        );

        let off = zero_electron_brems(m);
        assert_eq!(off.forward(0, e, to), 0.0, "forward brems must be cleared");
        assert_eq!(
            off.adjoint(0, to, e),
            0.0,
            "the adjoint reverse-brems element [γ][e] must be cleared — clearing \
             [e][γ] instead silently disables Compton and leaves brems running"
        );
        // Every brems element is gone, and the photon→electron block (Compton,
        // photoelectric, pair) is untouched in both matrices.
        let mut made = 0.0;
        for e in 0..n_e {
            for to in n_e..n_e + n_g {
                for l in 0..=m.l_max {
                    assert_eq!((off.forward(l, e, to), off.adjoint(l, to, e)), (0.0, 0.0));
                    assert_eq!(off.forward(l, to, e), m.forward(l, to, e));
                    assert_eq!(off.adjoint(l, e, to), m.adjoint(l, e, to));
                }
                made += m.forward(0, to, e);
            }
        }
        assert!(made > 0.0, "no photon→electron production to protect");
    }
}
