//! 3D particle tracking and track/tally JSON export (Part 1.7).
//!
//! The tracking loop is a real multigroup Monte Carlo: source launch → sample a
//! collision distance from `Σ_t` → step to the nearer of the collision site or
//! the next boundary → record waypoints → detector hooks → kill in kill-regions
//! → at a collision, survival-bias by `Σ_s/Σ_t`, sample the outgoing group from
//! the (forward or transposed-adjoint) transfer matrix, and rotate the
//! direction by a sampled `(μ, φ)`. Cross sections come from a
//! [`CrossSections`] provider; optional stopping power from [`XsDatabase`]
//! drives the volumetric dose/LET tallies.
//!
//! Electrons and protons (default on) also slow down by an operator-split
//! continuous step (`apply_electron_mg_csd` / `apply_proton_mg_csd`, stopping
//! from the POINTWISE `PhysicsTables`, which is why `srtc mc3d` needs both
//! library layers): the
//! matrix's CSDA neighbour element is removed from the free-flight rate so it
//! is not counted twice, and the adjoint carries the energy-measure weight on
//! those steps and on hadron energy jumps (see `HotEnvFlags`).
//!
//! An adjoint history scores by folding against the environment
//! ([`adjoint_score_at_source`]) on first entry into a MATERIAL source region,
//! or — for a VOID source region — when it leaves the geometry (the
//! fold-at-escape rule, documented at `escape_fold` in [`track_particle_3d`]).

use geometry::{DVec3, Geometry};
use rand::Rng;

use super::coupled::{is_csd_hadron, is_light_ion, species_of_group, species_range};
use super::detector::DetectorBank;
use super::mgxs::{rotate_direction, CollisionKind, CrossSections};
use super::particle::Particle;
use super::source::{adjoint_score_at_source, SourceSpectrum};
use super::spherical_correction::SphericalExitCorrection;

/// Diagnostic counters for the safety-ball optimization (read by the runner's
/// end-of-run stats print). Collected only under `SRTC_GEOM_STATS`
/// (`geometry::walk_stats_enabled`); otherwise the step takes no clock reading
/// and touches no shared atomic.
pub static GEOM_STATS_QUERIES: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static GEOM_STATS_SKIPPED: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static GEOM_STATS_REFRESHES: std::sync::atomic::AtomicU64 =
    std::sync::atomic::AtomicU64::new(0);
/// Nanoseconds spent inside boundary queries / safety queries (relaxed sums).
pub static GEOM_STATS_QUERY_NS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static GEOM_STATS_SAFETY_NS: std::sync::atomic::AtomicU64 =
    std::sync::atomic::AtomicU64::new(0);
use std::sync::atomic::{AtomicU64, Ordering as AtomicOrdering};

/// Diagnostic counters for adjoint cross-species conversions (Phase 3,
/// docs/ADJOINT_FIX_STRATEGY.md — brems importance chain). Cheap atomics,
/// always on; read/reset via [`adjoint_conversion_counts`].
pub static ADJ_CONV_E_TO_G: AtomicU64 = AtomicU64::new(0);
pub static ADJ_CONV_G_TO_E: AtomicU64 = AtomicU64::new(0);

/// Hot-loop env flags, read ONCE per process (E1, docs/EFFICIENCY_CAMPAIGN.md:
/// `std::env::var` takes a global lock — these were being read per collision /
/// per CSD step). Diagnostics that flip them must do so before transport starts
/// (all existing probes set them from the shell, which is process-launch time).
struct HotEnvFlags {
    adj_forced_conv: bool,
    adj_conv_measure: bool,
    adj_g_measure: bool,
    /// Fold an adjoint particle against a VOID source region when it leaves the
    /// geometry from it, not when it first enters it (see `track_particle_3d`).
    /// `SRTC_ADJ_FOLD_AT_ESCAPE=0` restores fold-on-entry, for A/B only.
    adj_fold_at_escape: bool,
    /// Adjoint photon collision weight not clamped at 1 (issue #25);
    /// `SRTC_ADJ_PHOTON_UNCLAMPED=0` restores the clamp.
    adj_photon_unclamped: bool,
    adj_conv_boost: bool,
    /// `SRTC_ADJ_CONV_SPLIT=k`: split the adjoint cross-species branch
    /// deterministically into `k` daughters instead of sampling it once. 0 = off
    /// (sample, as before). See the branch in `track_particle_3d`.
    adj_conv_split: usize,
    adj_measure_window: bool,
    e_csd_measure: bool,
    p_csd_measure: bool,
    /// Branch a collision on the cross sections the free flight actually flew
    /// on. The electron (and adjoint proton) flight rate is `σ_t − σ_csd`, but
    /// the same-block/cross-species branch used the full `same`, which still
    /// contains `σ_csd` — so the realised cross-species (bremsstrahlung) rate
    /// was `(σ_t − σ_csd)·cross/σ_t`: 15–36 % of the table in aluminium.
    ///
    /// DEFAULT ON for electrons since 2026-11-23 (`SRTC_E_CSD_BRANCH_FIX=0`
    /// restores the diluted branch). Its first measurement (M4) "refuted" it at
    /// 12.6× photons; that was a units bug in the subtraction (1/cm from cm²/g,
    /// see `MultigroupXs::sample_collision_csd_excluded`) on top of a brems
    /// table that was itself 2.4–4.6× high. With both fixed the default path
    /// realises 1.06–1.19 of the table and 1.15 of the ESTAR radiation yield.
    /// Mode-symmetric.
    e_csd_branch_fix: bool,
    /// The same correction for non-electron species (adjoint protons). Opt-in
    /// (`SRTC_P_CSD_BRANCH_FIX=1`): the proton bands were validated without it
    /// and it has not been measured there.
    p_csd_branch_fix: bool,
    /// S-ratio leg of the adjoint electron CSD climb toll (S_arrival/S_birth,
    /// the analogue of the proton site's `f_s`). DEFAULT ON since the 2026-07-31
    /// landing (shallow AE9 1.39/1.27 → 1.04/1.06 vs Geant4);
    /// `SRTC_E_S_MEASURE=0` disables (diagnostic).
    e_s_measure: bool,
    /// Landau-shaped collision-loss straggling on the FORWARD MG electron CSD
    /// step (2026-07-31): rounds the deterministic range cutoff that killed
    /// dose beyond ~60% of the electron range (mono-5 sphere 0.25 of G4 @8mm).
    /// Adjoint stays deterministic (mean operator) — reciprocity-checked.
    /// `SRTC_E_3D_STRAGGLE=0` disables (diagnostic).
    e_3d_straggle: bool,
    /// The same straggling on the ADJOINT electron step (issue #27).
    /// `SRTC_ADJ_E_STRAGGLE=0` restores the deterministic climb.
    adj_e_straggle: bool,
    /// Adjoint electron climb toll with the radiative rate of the arrival
    /// group at its upper end (issue #27). `SRTC_ADJ_TOLL_RAD=0` restores the
    /// pre-step group's rate at both ends.
    adj_toll_rad: bool,
    /// Forward electron CSD step at the mid-step stopping power (issue #26).
    /// `SRTC_E_CSD_MIDPOINT=0` restores S at the pre-step energy.
    e_csd_midpoint: bool,
    /// Electron collisions below the CH-MS range never draw the CSDA
    /// neighbour element as their outcome (issue #26): the continuous step
    /// already carries that loss, and the matrix path was applying it again as
    /// a whole group jump at a diluted rate. 2 = both modes (default), 1 =
    /// forward only (`SRTC_E_CSDA_REJECT=fwd`), 0 = off (`=0`).
    e_csda_reject: u8,
    /// CH-MS magnitude from the Highland width instead of the Molière first
    /// transport cross section (diagnostic; `SRTC_E_MSC_HIGHLAND=1`).
    e_msc_highland: bool,
    /// The channel-by-channel transpose of the forward CH-MS discrete
    /// processes for adjoint electrons: bremsstrahlung removes the adjoint
    /// electron at the forward ROW rate and re-creates it, up-jumped, at the
    /// column rate; the transposed γ→e production forks an adjoint photon and
    /// costs the electron nothing. DEFAULT ON since 2026-12-20 (issue #27).
    /// The single event it replaces fired both at the γ→e column rate, which
    /// is 10–20× below the bremsstrahlung row rate at 0.5–4 MeV (W 1.3 against
    /// 28 per cm at 2 MeV), so adjoint electrons climbed at the collision-only
    /// stopping and all but skipped the radiative loss: adjoint ÷ forward 1.34
    /// for 2 MeV electrons behind 0.25 mm of tungsten. When first tried
    /// (2026-11-24, log M9) it was judged against rows that other faults then
    /// dominated. `SRTC_ADJ_CHMS_TRANSPOSE=0` restores the single event.
    adj_chms_transpose: bool,
    /// Diagnostic (`SRTC_ADJ_CONV_MATRIX_MU=1`): sample the γ†→e† conversion
    /// angle from the matrix instead of collinear.
    adj_conv_matrix_mu: bool,
    e_msc_gs: bool,
    e_msc_wentzel: bool,
    e_msc_hard_scale: f64,
    e_msc_soft_scale: f64,
    /// Scales the soft depth that sets the soft/hard boundary angle
    /// (diagnostic; `SRTC_E_MSC_CUT_SCALE`; large = the fixed 26°).
    e_msc_cut_scale: f64,
    no_safety: bool,
    /// Phase 5 (docs/ADJOINT_FIX_STRATEGY.md "Proposed next phases"): discrete
    /// stochastic brems energy loss. Subtracts the matrix-implied radiative
    /// rate from the electron CSD (the ESTAR-total table otherwise
    /// double-counts radiative loss against the CH-MS fork decrement) and
    /// adds the transposed up-jump continuation for adjoint electrons
    /// (recipe proven in tests/discrete_brems_toy.rs).
    ///
    /// DEFAULT ON since the gate measurements (deep-e 0.65→0.77 vs G4-adjoint,
    /// W mid-window exit-γ →1.00, Al >3 MeV tip halved, forward ⟨E⟩-at-depth
    /// hardened); `SRTC_E_DISCRETE_BREMS=0` restores the deterministic
    /// mean-radiative CSD (diagnostic).
    e_discrete_brems: bool,
    /// Diagnostic (shallow-drift attribution): SRTC_ADJ_FORK_CLAMP=0 removes
    /// the Phase-3h ADJOINT-side max-clamps (plain group-rep reset instead),
    /// restoring the pre-#130 adjoint energy behavior for A/B measurement.
    adj_fork_clamp: bool,
    /// Adjoint electrons fork their photons at a raised rate and lowered
    /// weight (`adjoint_fork_boost`); `SRTC_ADJ_FORK_BOOST=0` for the natural one.
    adj_fork_boost: bool,
    /// Positron-annihilation photons from pair production (library format 2):
    /// banked as expected-value secondaries at every photon collision, forward
    /// and adjoint (see `bank_annihilation_photons`). DEFAULT ON since
    /// 2026-11-28; `SRTC_ANNIHILATION=0` drops them again (A/B diagnostic).
    annihilation: bool,
    /// Forward photon → electron production as an expected-value secondary at
    /// every forward photon collision: one electron drawn from the whole γ→e row
    /// (Compton recoil + photo-electron + both pair leptons) at the PRE-capture
    /// weight `w·cross/σ_coll`, the primary then doing a same-block (Compton)
    /// collision only. The sampled branch it replaces gave the electron
    /// Compton's rate `w·same/σ_coll` whatever channel it was drawn from:
    /// banked/Σ cross·TL was 0.019 / 0.56 / 0.33 in W at 0.1 / 1 / 6 MeV
    /// (`tests/photon_electron_production_3d.rs`). DEFAULT ON since 2026-11-28;
    /// `SRTC_FWD_FORCED_CONV=0` restores the sampled branch (A/B diagnostic).
    fwd_forced_conv: bool,
    /// A forward photon collision that banks electrons deposits NOTHING locally:
    /// its energy loss E − E′ is the Compton recoil's energy, which the banked
    /// electron carries and deposits by transport. Scoring it locally as well
    /// counted it twice (a 1 MeV photon in a 30 cm Al ball deposited 2.05× its
    /// energy). Photons whose γ→e row is masked out (hadron-sector runs) keep the
    /// local deposit — there it is the only photon energy deposit. DEFAULT ON
    /// since 2026-11-28; `SRTC_PHOTON_ENERGY_TO_ELECTRONS=0` restores it.
    photon_energy_to_electrons: bool,
    /// The adjoint forced e↔γ conversion daughter at the PRE-capture weight
    /// (`w·cross/σ_coll`, per-cm expectation `cross·w`, the transpose of the
    /// forward production rate). It used the post-capture weight, an extra
    /// `min(σ_s/σ_coll, 1)` — ~1 for adjoint electrons, but for adjoint photons
    /// σ_s^adj/σ_t (the photon's own absorption charged to a conversion that is
    /// the transpose of an ELECTRON's bremsstrahlung). DEFAULT ON since
    /// 2026-11-28; `SRTC_ADJ_CONV_PRECAPTURE=0` restores the post-capture weight.
    adj_conv_precapture: bool,
    /// Score a forward multigroup electron's step dose as the energy its CSD
    /// step actually removed (and its whole residual where the step stops it),
    /// instead of `S(E_after)·ρ·step`. The CSD step loses `S(E_before)·ρ·step`,
    /// so on a long step (no CH-MS cap below 0.01 MeV) the stopping-power tally
    /// read the steeply higher post-step S and over-counted: a 0.1 MeV electron
    /// stopping in Al deposited 1.72× its energy, a 1 MeV one 1.08×; the step
    /// that stopped an electron scored nothing. With it every forward e/γ
    /// energy budget closes to ≤ 0.1% (electrons) / 3% (photons) —
    /// `tests/photon_electron_production_3d.rs`. DEFAULT ON since 2026-11-28
    /// (AE9 3D forward Al sphere 1.15/1.09/1.04/1.10/1.13 → 0.98/0.96/0.94/1.00/
    /// 1.04 of Geant4 at 0.5–5 mm; 5 MeV slab edep 1.10/1.08 → 1.04/1.04);
    /// `SRTC_E_DOSE_CSD_LOSS=0` restores the stopping-power tally.
    e_dose_csd_loss: bool,
    /// Birth roulette for the forced e↔γ conversion daughter (forward photons'
    /// electrons, adjoint electrons' photons and adjoint photons' electrons):
    /// a daughter born below `k ×` the converting particle's own roulette
    /// threshold (`weight_min`, ww_lo × its birth weight, measure-scaled in the
    /// adjoint) survives with p = w/(ww_survival_multiplier·floor) at that
    /// survival weight, exactly as `apply_weight_window` treats the primary.
    /// Unbiased (E[w′] = w) — it only trades the many light daughters, each a
    /// full CSD electron track, for fewer at the history's weight scale; without
    /// it every daughter started its own window at its own (tiny) birth weight
    /// and was never rouletted at all. `SRTC_CONV_DAUGHTER_ROULETTE=0` disables;
    /// any other number is the floor multiplier `k` (default 1).
    conv_daughter_roulette: f64,
    /// Track-length γ†→e† conversion estimator for adjoint photons
    /// (`bank_adjoint_photon_track_conversion`): the forced conversion daughter
    /// is banked once per flight segment at a sampled point instead of at each
    /// collision, with a fraction `β` of the samples placed within an electron
    /// range of a segment's exit surface. `SRTC_ADJ_TL_CONV=0` restores the
    /// collision estimator; any other number in (0, 1) is `β` (default 0.5).
    adj_tl_conv: f64,
}

fn hot_env() -> &'static HotEnvFlags {
    static FLAGS: std::sync::OnceLock<HotEnvFlags> = std::sync::OnceLock::new();
    FLAGS.get_or_init(|| {
        let on_unless_zero = |k: &str| std::env::var(k).map(|v| v != "0").unwrap_or(true);
        let on_if_one = |k: &str| std::env::var(k).map(|v| v == "1").unwrap_or(false);
        let scale = |k: &str| {
            std::env::var(k)
                .ok()
                .and_then(|v| v.parse::<f64>().ok())
                .unwrap_or(1.0)
        };
        HotEnvFlags {
            adj_forced_conv: on_unless_zero("SRTC_ADJ_FORCED_CONV"),
            adj_conv_measure: on_if_one("SRTC_ADJ_CONV_MEASURE"),
            adj_g_measure: on_if_one("SRTC_ADJ_G_MEASURE"),
            adj_fold_at_escape: on_unless_zero("SRTC_ADJ_FOLD_AT_ESCAPE"),
            adj_photon_unclamped: on_unless_zero("SRTC_ADJ_PHOTON_UNCLAMPED"),
            adj_conv_boost: on_unless_zero("SRTC_ADJ_CONV_BOOST"),
            adj_conv_split: std::env::var("SRTC_ADJ_CONV_SPLIT")
                .ok()
                .and_then(|v| v.parse().ok())
                .unwrap_or(0),
            adj_measure_window: on_unless_zero("SRTC_ADJ_MEASURE_WINDOW"),
            e_csd_measure: on_unless_zero("SRTC_E_CSD_MEASURE"),
            e_csd_branch_fix: on_unless_zero("SRTC_E_CSD_BRANCH_FIX"),
            p_csd_branch_fix: on_if_one("SRTC_P_CSD_BRANCH_FIX"),
            p_csd_measure: on_unless_zero("SRTC_P_CSD_MEASURE"),
            e_s_measure: on_unless_zero("SRTC_E_S_MEASURE"),
            e_3d_straggle: on_unless_zero("SRTC_E_3D_STRAGGLE"),
            adj_e_straggle: on_unless_zero("SRTC_ADJ_E_STRAGGLE"),
            adj_toll_rad: on_unless_zero("SRTC_ADJ_TOLL_RAD"),
            e_csd_midpoint: on_unless_zero("SRTC_E_CSD_MIDPOINT"),
            e_csda_reject: std::env::var("SRTC_E_CSDA_REJECT")
                .map(|v| match v.as_str() {
                    "0" => 0,
                    "fwd" => 1,
                    _ => 2,
                })
                .unwrap_or(2),
            e_msc_gs: on_if_one("SRTC_E_MSC_GS"),
            e_msc_highland: on_if_one("SRTC_E_MSC_HIGHLAND"),
            adj_chms_transpose: on_unless_zero("SRTC_ADJ_CHMS_TRANSPOSE"),
            adj_conv_matrix_mu: on_if_one("SRTC_ADJ_CONV_MATRIX_MU"),
            e_msc_wentzel: on_if_one("SRTC_E_MSC_WENTZEL"),
            e_msc_hard_scale: scale("SRTC_E_MSC_HARD_SCALE"),
            e_msc_soft_scale: scale("SRTC_E_MSC_SOFT_SCALE"),
            e_msc_cut_scale: scale("SRTC_E_MSC_CUT_SCALE"),
            no_safety: std::env::var_os("SRTC_MC3D_NO_SAFETY").is_some(),
            e_discrete_brems: on_unless_zero("SRTC_E_DISCRETE_BREMS"),
            adj_fork_clamp: on_unless_zero("SRTC_ADJ_FORK_CLAMP"),
            adj_fork_boost: on_unless_zero("SRTC_ADJ_FORK_BOOST"),
            annihilation: on_unless_zero("SRTC_ANNIHILATION"),
            fwd_forced_conv: on_unless_zero("SRTC_FWD_FORCED_CONV"),
            photon_energy_to_electrons: on_unless_zero("SRTC_PHOTON_ENERGY_TO_ELECTRONS"),
            adj_conv_precapture: on_unless_zero("SRTC_ADJ_CONV_PRECAPTURE"),
            e_dose_csd_loss: on_unless_zero("SRTC_E_DOSE_CSD_LOSS"),
            conv_daughter_roulette: std::env::var("SRTC_CONV_DAUGHTER_ROULETTE")
                .ok()
                .and_then(|v| v.parse::<f64>().ok())
                .filter(|k| k.is_finite() && *k >= 0.0)
                .unwrap_or(1.0),
            adj_tl_conv: match std::env::var("SRTC_ADJ_TL_CONV") {
                Ok(v) => match v.trim().parse::<f64>() {
                    Ok(b) if (0.0..1.0).contains(&b) => b,
                    Ok(_) => 0.0,
                    Err(_) => DEFAULT_ADJ_TL_CONV_BETA,
                },
                Err(_) => DEFAULT_ADJ_TL_CONV_BETA,
            },
        }
    })
}

/// Default exit-biased fraction `β` of the adjoint photon track-length
/// conversion estimator (`SRTC_ADJ_TL_CONV`).
const DEFAULT_ADJ_TL_CONV_BETA: f64 = 0.5;

/// Whether the adjoint photon track-length conversion estimator is on.
fn adj_tl_conv_on(opts: &TrackOptions) -> bool {
    opts.adj_photon_track_conversion && hot_env().adj_forced_conv && hot_env().adj_tl_conv > 0.0
}

/// (e->gamma, gamma->e) adjoint conversion counts since last reset.
pub fn adjoint_conversion_counts(reset: bool) -> (u64, u64) {
    let eg = if reset {
        ADJ_CONV_E_TO_G.swap(0, AtomicOrdering::Relaxed)
    } else {
        ADJ_CONV_E_TO_G.load(AtomicOrdering::Relaxed)
    };
    let ge = if reset {
        ADJ_CONV_G_TO_E.swap(0, AtomicOrdering::Relaxed)
    } else {
        ADJ_CONV_G_TO_E.load(AtomicOrdering::Relaxed)
    };
    (eg, ge)
}
use super::weight::{self, WeightAdjustment};
use super::{ParticleType, TransportMode, XsDatabase};

use crate::physics::MaterialKind;

/// CH-MS: cutoff cosine splitting *soft* (continuous small-angle) from *hard*
/// (analog large-angle) elastic scatter in the screened-Rutherford model.
const CHMS_MU_CUT: f64 = 0.9;
/// CH-MS: max soft transport optical depth per step, bounding the small-angle
/// Gaussian so ⟨θ²⟩ = 2·G₁_soft·s stays small enough for the approximation.
const CHMS_ANG_STEP: f64 = 0.05;
/// GS step target `G₁·s` — the smooth, resolvable regime for `sample_gs_mu` (unlike the
/// tiny `CHMS_ANG_STEP` which puts GS in the unresolved near-δ regime).
const GS_ANG_STEP: f64 = 0.5;
/// CH-MS runs down to this energy [MeV]; below it electrons take the coarse
/// matrix scattering. 0.1 until 2026-12-29, on the reasoning that such an
/// electron stops where it is. It does not at the face of a high-Z wall: the
/// 80 keV K photo-electrons a 150 keV photon frees in tungsten left it far too
/// easily, and the dose behind 0.2 mm read 1.95 of Geant4 (1.17 now). The low
/// steps cost nothing: the runs got faster.
const CHMS_E_MIN_MEV: f64 = 0.01;

/// Forward electron CSD step cap below the CH-MS range ([`CHMS_E_MIN_MEV`]):
/// the most a step may lose, as a fraction of the electron's energy (issue
/// #26). The CSD step removes `S(E_before)·ρ·step` and S climbs as the electron
/// slows, so a long step under-removes energy and carries the electron further
/// than its range — and below the CH-MS range nothing else limits the step.
/// Capped, the loss resolves the range integral the way [`PROTON_CSD_E_FRAC`]
/// does for protons. Above it the CH-MS angular cap already bounds the step.
///
/// With the mean loss taken at the mid-step stopping power
/// (`apply_electron_mg_csd`) and the CSDA element kept out of the collision
/// outcome, the track length of a 98 keV electron in silicon is the same at a
/// 1%, 5% and 20% cap (0.970 / 0.970 / 0.976 of CSDA, for 0.97 of its energy
/// deposited); uncapped it still overruns (1.17). 5% is kept: it also bounds
/// how far the collision rate and the scattering law drift along one flight.
const ELECTRON_CSD_E_FRAC: f64 = 0.05;

/// The electron CSD energy-fraction cap, and whether it was set explicitly.
/// Default: [`ELECTRON_CSD_E_FRAC`], forward electrons below the CH-MS range
/// only — the adjoint climbs by its own transpose step and is validated as it
/// is. `SRTC_E_CSD_E_FRAC=<f>` sets the fraction for both modes and inside the
/// CH-MS range too (the pre-issue-#26 diagnostic covered only that range);
/// `=0` turns the cap off.
fn electron_csd_e_frac() -> (Option<f64>, bool) {
    static V: std::sync::OnceLock<(Option<f64>, bool)> = std::sync::OnceLock::new();
    *V.get_or_init(|| match std::env::var("SRTC_E_CSD_E_FRAC") {
        Ok(v) => (
            v.parse::<f64>().ok().filter(|v| v.is_finite() && *v > 0.0),
            true,
        ),
        Err(_) => (Some(ELECTRON_CSD_E_FRAC), false),
    })
}

/// Step length at which a multigroup electron's CSD loss reaches the cap, or
/// infinity when no cap applies to it.
fn electron_csd_cap_cm(
    particle: &Particle,
    stopping: Option<&XsDatabase>,
    material_id: usize,
    multigroup: bool,
    opts: &TrackOptions,
) -> f64 {
    if particle.particle_type != ParticleType::Electron
        || !multigroup
        || opts.disable_electron_csd
        || material_id == super::mgxs::VOID_MATERIAL
    {
        return f64::INFINITY;
    }
    let (frac, both_modes) = electron_csd_e_frac();
    let Some(f) = frac else {
        return f64::INFINITY;
    };
    if particle.mode != TransportMode::Forward && !both_modes {
        return f64::INFINITY;
    }
    match (stopping, MaterialKind::from_id(material_id as u16)) {
        (Some(tables), Ok(mat)) => {
            let s = tables
                .stopping_power(ParticleType::Electron, mat, particle.energy)
                .unwrap_or(0.0)
                * mat.density_g_cm3();
            if s > 0.0 {
                f * particle.energy / s
            } else {
                f64::INFINITY
            }
        }
        _ => f64::INFINITY,
    }
}

/// [`CHMS_E_MIN_MEV`], overridable for diagnosis (`SRTC_CHMS_E_MIN=<MeV>`).
fn chms_e_min_mev() -> f64 {
    static V: std::sync::OnceLock<f64> = std::sync::OnceLock::new();
    *V.get_or_init(|| {
        std::env::var("SRTC_CHMS_E_MIN")
            .ok()
            .and_then(|v| v.parse::<f64>().ok())
            .filter(|v| v.is_finite() && *v >= 0.0)
            .unwrap_or(CHMS_E_MIN_MEV)
    })
}
/// Proton rest mass [MeV] for the Highland `βpc` in the proton CH-MS (issue #2b).
const PROTON_MASS_MEV: f64 = 938.272;
/// Below this energy [MeV] a continuous-CSD proton is stopped and deposits locally
/// (issue #2). Analogous to the electron cut; protons range out sub-mm here.
/// Helium stops at the same velocity: A × this per ion (0.4 MeV α, 0.3 MeV ³He).
const PROTON_E_MIN_MEV: f64 = 0.1;

/// Per-track collision safety cap for neutrons (see `track_particle`).
const NEUTRON_MAX_COLLISIONS: usize = 100_000;
/// Safety cap on an electron's steps (condensed scattering steps included).
const ELECTRON_MAX_STEPS: usize = 100_000;
/// Proton continuous-CSD step cap: max fractional energy loss per step, so ∫dE/S is
/// resolved (S rises steeply toward the Bragg peak). The proton MS is weak, so the
/// CH-MS angular cap alone can be ≫ the range — this energy cap is what limits the step.
const PROTON_CSD_E_FRAC: f64 = 0.02;

/// A recorded point along a particle track.
#[derive(Debug, Clone)]
pub struct TrackPoint {
    pub position: [f64; 3],
    pub region_id: usize,
    pub energy: f64,
    pub weight: f64,
    pub event: TrackEvent,
    /// Unit direction of flight after the event.
    pub direction: [f64; 3],
}

/// What happened at a [`TrackPoint`].
#[derive(Debug, Clone)]
pub enum TrackEvent {
    Source,
    BoundaryCrossing,
    Collision,
    DetectorCrossing { detector_id: usize },
    AdjointScore { detector_id: usize, score: f64 },
    Death,
}

impl TrackEvent {
    /// The viewer's lowercase-free event tag.
    fn tag(&self) -> &'static str {
        match self {
            TrackEvent::Source => "Source",
            TrackEvent::BoundaryCrossing => "BoundaryCrossing",
            TrackEvent::Collision => "Collision",
            TrackEvent::DetectorCrossing { .. } => "DetectorCrossing",
            TrackEvent::AdjointScore { .. } => "AdjointScore",
            TrackEvent::Death => "Death",
        }
    }
}

/// Result of tracking a single history.
#[derive(Debug, Clone)]
pub struct TrackResult {
    pub waypoints: Vec<TrackPoint>,
    pub secondaries: Vec<Particle>,
    pub score: f64,
    pub mode: TransportMode,
    /// Russian roulette kills applied during this history (weight window + geometry).
    pub n_vr_roulette_kills: u32,
    /// Split events that enqueued daughter secondaries.
    pub n_vr_splits: u32,
    /// The particle was born at a point no region claims, so it was killed
    /// before taking a single step. Counted per run and reported, because the
    /// symptom otherwise is a clean run with zero dose and no tracks — see
    /// `which_region` below.
    pub born_outside_geometry: bool,
}

/// Controls track recording and termination for a history.
#[derive(Debug, Clone, Copy)]
pub struct TrackOptions {
    /// Record per-waypoint track points (off by default for performance).
    pub record_tracks: bool,
    /// Cap on recorded waypoints for this history (keeps debug output bounded).
    pub max_track_points: usize,
    /// Maximum number of collisions before the history is terminated.
    pub max_collisions: usize,
    /// Cap on secondaries returned from one tracking call (optional CLI safety valve).
    pub max_secondaries_emitted: usize,
    /// Kill the history when it leaves through this surface (outward crossing).
    ///
    /// A surface source **replaces** everything outside the surface it was
    /// collected on, so during a restart the outside has to be black. Without
    /// this a particle that exits can scatter back in and be scored again — but
    /// that re-entry is already counted in the collected inward current, so the
    /// tally comes out high (6x on the `surface_coupled` reference fixture, in a
    /// medium with a scattering ratio of 0.6).
    ///
    /// `None` leaves tracking unchanged, which is every other caller.
    pub terminate_on_surface_exit: Option<usize>,
    /// Forward multigroup electron δ-ray (Møller knock-on) production. When on,
    /// the continuous slowdown uses **restricted** stopping and hard collisions
    /// (`T ≥ T_cut`) fork discrete secondary electrons, letting the surface
    /// current exceed 1 like a full e⁻ shower. Adjoint path is unaffected.
    pub electron_delta_rays: bool,
    /// Diagnostic: disable the operator-split electron CSD so energy loss is
    /// carried only by the (transposed) matrix slowdown. Used to bisect
    /// forward↔adjoint reciprocity — the operator-split CSD lives outside the
    /// transposed matrix, so disabling it isolates whether its transpose breaks
    /// reciprocity. Not for production transport.
    pub disable_electron_csd: bool,
    /// Forward electrons: screened-Rutherford condensed-history multiple
    /// scattering (Bug B). Replaces the transport-corrected isotropic within-group
    /// scatter with a continuous small-angle soft deflection plus a rare
    /// large-angle hard tail, fixing the ~45 % backscatter over-diffusion. See
    /// `electron_msc` and `docs/CONDENSED_HISTORY_MS_SCOPE.md`. Env `SRTC_E_CHMS`.
    pub electron_chms: bool,
    /// Protons and light ions: multiple Coulomb scattering as a continuous Highland
    /// deflection (`highland_split`), in place of the multigroup within-group elastic,
    /// whose angle is nuclear data and is neutralised;
    /// energy loss stays on the transfer matrix (continuous dE/dx is issue #2).
    /// Mode-symmetric. **Default ON**; opt out with `SRTC_P_CHMS=0`.
    pub proton_chms: bool,
    /// Protons: continuous-energy dE/dx (issue #2, `docs/CONTINUOUS_DEDX_SCOPE.md`).
    /// Operator-splits the proton CSDA out of the transfer matrix — subtracts its rate
    /// from the free flight, steps energy continuously (`apply_proton_mg_csd`), and
    /// skips the discrete group-jump downscatter — so ∫dE/S gives the correct range
    /// instead of the coarse group-jump. Best paired with `proton_chms` (its small step
    /// cap keeps the per-step ΔE small). Mode-symmetric. **Default ON**; opt out with `SRTC_P_CSD=0`.
    pub proton_csd: bool,
    /// Electron adjoint CSD: evaluate the stopping power at the **destination**
    /// (post-gain, higher) energy — the exact transpose of the forward step
    /// `E_high → E_high − S(E_high)·ρ·step`. The forward evaluates `S` at its pre-loss
    /// (high) energy, so the adjoint must recover the *same* `E_high` by solving
    /// `E_high = E_low + S(E_high)·ρ·step` (fixed point), NOT by evaluating `S` at the
    /// low pre-gain energy. Without this, for electrons below the stopping-power minimum
    /// (`S` rising as `E` falls) the adjoint over-gains and overshoots the mono source
    /// line. **Necessary but NOT sufficient**: A/B on the per-group reciprocity moved the
    /// 0.5 mm shape_ratio only 0.364→0.368 — the exact energy map is correct but is *not*
    /// the dominant break. The depth-growing over-prediction is the operator-split CSD's
    /// coupling with the stochastic free-flight (energy shifts by `S·ρ·L`, `L~Exp(Σ_t)`,
    /// sampled in opposite energy directions per mode); disabling CSD entirely restores
    /// reciprocity (shape_ratio→~1.0). See `docs/ELECTRON_ADJOINT_OVERPREDICTION.md`.
    /// **Default OFF** (no measurable benefit, extra stopping lookups on a hot path);
    /// enable with `SRTC_E_CSD_EXACT_ADJ=1` — kept for the eventual full CSD transpose.
    pub electron_csd_exact_adjoint: bool,
    /// Birth roulette for forced e↔γ conversion daughters (see
    /// `HotEnvFlags::conv_daughter_roulette`). **Default ON**; the process-wide
    /// off-switch is `SRTC_CONV_DAUGHTER_ROULETTE=0`. This per-call field lets a
    /// test isolate the expected-value conversion itself
    /// (`tests/photon_electron_production_3d.rs`) without touching the
    /// environment other tests in the same process read.
    pub conv_daughter_roulette: bool,
    /// Birth range roulette of forward electrons confined to an unscored region
    /// (`super::importance`). **Default ON**; the process-wide off-switch is
    /// `SRTC_E_RANGE_ROULETTE=0`. This per-call field lets a test compare both
    /// settings in one process.
    pub electron_range_roulette: bool,
    /// Track-length γ†→e† conversion estimator for adjoint photons (see
    /// `HotEnvFlags::adj_tl_conv`). **Default ON**; the process-wide
    /// off-switch is `SRTC_ADJ_TL_CONV=0`. Off per call restores the collision
    /// estimator, which `photon_electron_production_3d` gate 3 checks too.
    pub adj_photon_track_conversion: bool,
}

/// Whether electron condensed-history multiple scattering (CH-MS) is on.
///
/// DEFAULT ON since 2026-11-23 (docs/ELECTRON_ADJOINT_CHMS_LOG.md, M8): with the
/// bremsstrahlung block renormalized and the Molière+Mott split, single-particle
/// stopping depth is within ~5 % of Geant4 across Al/Si/Fe/W at 0.5–10 MeV and
/// backscatter within ~1–3 points, where the matrix-elastic walk it replaces
/// back-scatters 24–31 % of 5 MeV electrons from aluminium (Geant4: 2 %).
/// `SRTC_E_CHMS=0` restores the matrix-elastic walk (diagnostic). The one
/// reader for every caller — the workflow, `TrackOptions::default`, and the
/// validation harnesses — so they cannot disagree about the default.
pub fn electron_chms_enabled() -> bool {
    !matches!(
        std::env::var("SRTC_E_CHMS").as_deref(),
        Ok("0") | Ok("false") | Ok("FALSE") | Ok("off")
    )
}

impl Default for TrackOptions {
    fn default() -> Self {
        Self {
            record_tracks: false,
            max_track_points: 1024,
            max_collisions: 256,
            max_secondaries_emitted: super::limits::DEFAULT_MAX_SECONDARIES_PER_TRACK,
            terminate_on_surface_exit: None,
            electron_delta_rays: false,
            disable_electron_csd: false,
            electron_chms: electron_chms_enabled(),
            // Proton forward-peaking (#2b) + continuous dE/dx (#2) are ON by default:
            // validated against Geant4 (proj/path→1.0, range→1.01×). Opt out with
            // SRTC_P_CHMS=0 / SRTC_P_CSD=0 (slower-but-correct; the old isotropic +
            // group-jump transport gives proj/path≈0.3 and range≈0.26×).
            proton_chms: true,
            proton_csd: true,
            // Exact transpose of the forward electron CSD energy map (destination-energy
            // stopping). Correct but insufficient (not the dominant reciprocity break) —
            // default OFF, flag-gated for the eventual full CSD transpose. See the field doc.
            electron_csd_exact_adjoint: false,
            conv_daughter_roulette: true,
            electron_range_roulette: true,
            adj_photon_track_conversion: true,
        }
    }
}

/// Track a particle through the geometry as a multigroup Monte Carlo history,
/// routing detector hits and (optionally) recording waypoints.
///
/// * `xs` supplies macroscopic cross sections (forward or transposed-adjoint).
/// * `stopping` (optional) supplies the stopping power that drives volumetric
///   dose/LET tallies; when `None`, dose/LET contributions are zero.
pub fn track_particle_3d(
    particle: &mut Particle,
    geometry: &Geometry,
    xs: &dyn CrossSections,
    stopping: Option<&XsDatabase>,
    weight_config: &super::config::WeightConfig,
    detectors: &mut DetectorBank,
    source_spectrum: Option<&SourceSpectrum>,
    exit_correction: Option<&SphericalExitCorrection>,
    opts: &TrackOptions,
    rng: &mut impl Rng,
) -> TrackResult {
    let mut waypoints = Vec::new();
    let mut secondaries: Vec<Particle> = Vec::new();
    let mut score = 0.0;
    let mut adjoint_source_scored = false;
    // A VOID source region is where an exterior environment enters from, and an
    // adjoint particle inside it has reached that environment only if it goes
    // on to leave the geometry: the same void routinely also fills the gaps
    // between parts (every STEP assembly deck has exactly one such cell), and a
    // particle crossing a gap is still behind whatever it hits next. Folding on
    // first ENTRY, as a material source region still does, therefore counted
    // only the shielding of the part the particle started in — a detector in
    // one part of a 409-part aluminium truck read 2.5x the curve-mode raytrace,
    // and two nested 5 mm shells sharing one void cell read the 5 mm dose
    // (1.49 rad/day AP9) instead of the 10 mm one (0.98). For such a region the
    // fold is deferred to the escape itself. Where the void borders only the
    // world (a shell), every entry escapes and the two rules give the same score.
    //
    // The escape may be from ANY void cell, not only the named one: an exterior
    // environment is on the far side of the whole outer boundary, and a deck is
    // free to tile the space around its parts with several void cells. Tying
    // the fold to one of them would make the answer depend on which the caller
    // happened to name (both callers pick "the last void listed").
    let escape_fold = match (particle.mode, source_spectrum) {
        (TransportMode::Adjoint, Some(src)) if hot_env().adj_fold_at_escape => src
            .region_id
            .and_then(|r| geometry.regions.get(r))
            .map(|reg| reg.is_void && !reg.is_world)
            .unwrap_or(false),
        _ => false,
    };
    // Fold an adjoint particle that is leaving the geometry from `$from`.
    macro_rules! fold_on_escape {
        ($from:expr) => {
            if escape_fold
                && !adjoint_source_scored
                && geometry
                    .regions
                    .get($from)
                    .map(|r| r.is_void)
                    .unwrap_or(false)
            {
                if let Some(src) = source_spectrum {
                    let s = super::source::adjoint_fold(particle, src);
                    if s != 0.0 {
                        score += s;
                        // Read only where the history continues; every
                        // current call site ends it on the next line.
                        #[allow(unused_assignments)]
                        {
                            adjoint_source_scored = true;
                        }
                        record!(
                            $from,
                            TrackEvent::AdjointScore {
                                detector_id: particle.adjoint_detector_id.unwrap_or(0),
                                score: s,
                            }
                        );
                    }
                }
            }
        };
    }
    let mut n_vr_roulette_kills = 0u32;
    let mut n_vr_splits = 0u32;

    // A particle entering here with no window yet is a fresh birth (a split
    // daughter or a re-queued particle carries its parent's window).
    let fresh_birth = !particle.weight_max.is_finite();
    ensure_weight_window_bounds(particle, weight_config);

    // Waypoint recorder honouring the record flag and per-history cap.
    macro_rules! record {
        ($region:expr, $event:expr) => {
            if opts.record_tracks && waypoints.len() < opts.max_track_points {
                waypoints.push(make_point(particle, $region, $event));
            }
        };
    }

    // Safety ball (Geant4-style): within `safety_radius` of `safety_center`
    // NO surface can be crossed in any direction, so physics-capped substeps
    // shorter than the remaining safety skip the boundary search entirely.
    // `safety_last` gates refreshing: once a fresh ball comes back tiny the
    // particle is hugging a boundary and we stop paying for refreshes until a
    // crossing resets the state.
    let mut safety_center = particle.position;
    let mut safety_radius = 0.0f64;
    // Refresh gate: a fresh ball smaller than the step it was bought for is
    // wasted work, and near a boundary every refresh is like that — so one
    // failed refresh disables further refreshes until the next crossing
    // re-arms it (the far side of a boundary is a new game).
    let mut safety_refresh = true;
    // Kill switch for A/B validation: SRTC_MC3D_NO_SAFETY=1 restores the
    // query-every-step behaviour (results must be bit-identical either way).
    // Read once per process via hot_env — this runs per history AND per
    // secondary, and env::var_os allocates under the process env lock.
    let safety_enabled = !hot_env().no_safety;

    let mut region = match geometry.which_region(particle.position) {
        Some(r) => r,
        None => {
            record!(usize::MAX, TrackEvent::Death);
            return TrackResult {
                waypoints,
                secondaries,
                score,
                mode: particle.mode,
                n_vr_roulette_kills,
                n_vr_splits,
                born_outside_geometry: true,
            };
        }
    };

    record!(region, TrackEvent::Source);

    // Birth range roulette of a forward electron that cannot leave an unscored
    // region (`super::importance`): unbiased (survivor weight w/p), and the
    // survivor restarts its weight window at its new weight so the first
    // window check does not split it straight back.
    // The same test is repeated (once it has not yet fired in this call) at
    // every safety-ball refresh below, where the safety distance comes free:
    // that catches source electrons and recoils that become confined only
    // after slowing down deep inside a shield.
    let mut range_roulette_pending = opts.electron_range_roulette
        && !opts.record_tracks
        && particle.mode == TransportMode::Forward
        && particle.particle_type == ParticleType::Electron;
    if fresh_birth && range_roulette_pending {
        match electron_range_roulette(
            particle,
            geometry,
            xs,
            stopping,
            detectors,
            region,
            None,
            weight_config,
            rng,
        ) {
            Some(true) => range_roulette_pending = false,
            Some(false) => {
                n_vr_roulette_kills += 1;
                record!(region, TrackEvent::Death);
                return TrackResult {
                    waypoints,
                    secondaries,
                    score,
                    mode: particle.mode,
                    n_vr_roulette_kills,
                    n_vr_splits,
                    born_outside_geometry: false,
                };
            }
            None => {}
        }
    }

    let at_birth = waypoints.is_empty();
    let near_adjoint_birth = particle.mode == TransportMode::Adjoint
        && particle.adjoint_detector_id.is_some_and(|id| {
            detectors.point_detectors.iter().any(|d| {
                d.id == id && (d.position - particle.position).length() < d.radius + super::EPSILON
            })
        });

    if particle.mode == TransportMode::Forward {
        score += detectors.score_next_event(particle, geometry, xs);
    } else if source_spectrum.is_none() && !(at_birth && near_adjoint_birth) {
        score += detectors.score_next_event(particle, geometry, xs);
    }

    // An adjoint particle BORN in the source region has already arrived
    // (material source regions only; a void one waits for the escape).
    //
    // The entry fold further down fires on first *entry* into that region, which silently
    // does nothing for a history that starts inside it — and that is not an
    // exotic case: a coupling surface placed directly against the environment
    // births every stage-1 history there (they launch outward and are nudged to
    // the far side of the surface), so the whole boundary flux comes back zero
    // with no error. Scoring at birth is also simply correct: the importance of
    // a particle already at the source is the source itself.
    if particle.mode == TransportMode::Adjoint {
        if let Some(src) = source_spectrum {
            if src.region_id == Some(region) && !escape_fold {
                let s = adjoint_score_at_source(particle, src, geometry);
                if s != 0.0 {
                    score += s;
                    adjoint_source_scored = true;
                    record!(
                        region,
                        TrackEvent::AdjointScore {
                            detector_id: particle.adjoint_detector_id.unwrap_or(0),
                            score: s,
                        }
                    );
                }
            }
        }
    }

    let mut collisions = 0usize;
    // A neutron slowing down to thermal takes hundreds to thousands of
    // collisions (ln(1e8)/ξ ≈ 520 from 1 MeV in iron, before the within-group
    // ones); the 256 default ended such histories mid-slowing-down and DROPPED
    // them, so the infinite-iron flux read 0.83 of the operator's own solution
    // below 1 keV and 0.11 thermal (2026-12-06). The cap stays a safety valve.
    let max_collisions = if particle.particle_type == ParticleType::Neutron {
        opts.max_collisions.max(NEUTRON_MAX_COLLISIONS)
    } else {
        opts.max_collisions
    };
    // Hard safety cap on geometric steps independent of collisions.
    // An electron's condensed steps are short in a heavy metal: thousands from
    // tens of MeV down to 10 keV.
    // Without stopping tables an electron never slows down, and only the caps
    // end it: those runs keep the short ones.
    let electron_slows = stopping.is_some();
    let max_steps = if particle.particle_type == ParticleType::Electron && electron_slows {
        max_collisions.saturating_mul(8).max(ELECTRON_MAX_STEPS)
    } else {
        max_collisions.saturating_mul(8).max(128)
    };

    // Top trackable energy of this particle's own block (highest proton group for
    // a proton, highest alpha group for an alpha, ...) — the adjoint continuous-CSD
    // upper absorptive boundary (issue #2). ∞ when not multigroup.
    let max_hadron_e = xs
        .as_multigroup()
        .and_then(|mg| species_range(mg.matrices_ref(), particle.particle_type))
        .map(|(lo, _)| xs.energy_of_group(lo))
        .unwrap_or(f64::INFINITY);

    // A species with no block in this library (helium on a schema-1 library)
    // cannot be transported: it would otherwise be snapped into a neighbouring
    // species' groups. Run setup refuses such a source; this catches anything
    // that slipped past (a secondary cannot: there are no helium groups to
    // produce it from).
    if !particle.particle_type.is_scoring_only()
        && xs
            .as_multigroup()
            .is_some_and(|mg| species_range(mg.matrices_ref(), particle.particle_type).is_none())
    {
        static WARNED: std::sync::Once = std::sync::Once::new();
        WARNED.call_once(|| {
            eprintln!(
                "[mc3d] ERROR: {} has no block in this multigroup library (rebuild it with \
                 `srtc data build-multigroup`); such particles are killed, not transported \
                 as another species",
                particle.particle_type
            );
        });
        particle.weight = 0.0;
        record!(region, TrackEvent::Death);
        return TrackResult {
            waypoints,
            secondaries,
            score,
            mode: particle.mode,
            n_vr_roulette_kills,
            n_vr_splits,
            born_outside_geometry: false,
        };
    }

    // Electron GS multiple-scattering (SRTC_E_MSC_GS=1): sample the net deflection from
    // the Goudsmit–Saunderson distribution over a large step (read once per track).
    let electron_gs = hot_env().e_msc_gs;

    for step in 0..max_steps {
        if particle.is_dead() {
            break;
        }
        if collisions >= max_collisions || step + 1 == max_steps {
            // A live particle ended by the safety cap is lost weight: say so.
            static CAPPED: std::sync::Once = std::sync::Once::new();
            CAPPED.call_once(|| {
                eprintln!(
                    "[mc3d] warning: a {} history reached the per-track collision/step                      safety cap ({max_collisions} collisions) and was ended alive; its                      weight is lost (reported once)",
                    particle.particle_type
                );
            });
            break;
        }
        if geometry.is_kill_region(region) {
            record!(region, TrackEvent::Death);
            break;
        }

        let material_id = geometry.regions[region].material_id;
        let group = if let Some(mg) = xs.as_multigroup() {
            mg.group_of_energy_for(particle.energy, particle.particle_type)
        } else {
            xs.group_of_energy(particle.energy)
        };
        // The rustino is defined as zero cross section / no stopping / no
        // reactions — a straight ray that scores track length, for verifying
        // geometry, volumes and normalization against a hand calculation. The
        // multigroup library has no rustino block (it shares group indices with
        // the hadron block), so σ has to be forced to zero here or the test
        // particle silently transports as a proton.
        let scoring_only = particle.particle_type.is_scoring_only();
        let sigma_t = if scoring_only {
            0.0
        } else {
            xs.sigma_total(group, material_id)
        };

        // Electron CSD operator splitting: subtract σ_CSD from σ_t so free-flight uses
        // only the discrete-scatter rate; energy updated explicitly per step. Protons
        // (issue #2) do NOT subtract — that would desync the survival-biasing σ_scatter
        // (which still includes the CSDA same-block transfer) and kill protons at real
        // collisions. Instead the proton free-flights on the full σ_t, its energy is
        // carried continuously by apply_proton_mg_csd, and the discrete CSDA group-jump
        // is skipped (no-op) so it is not double-counted.
        let sigma_csd = if scoring_only || opts.disable_electron_csd {
            0.0
        } else {
            electron_mg_csd_cm1(particle, xs, stopping, material_id, group)
        } + if opts.proton_csd
            && is_csd_hadron(particle.particle_type)
            && particle.mode == TransportMode::Adjoint
            && xs.as_multigroup().is_some()
        {
            // ADJOINT-ONLY proton continuous-CSD operator split (2026-07-17):
            // remove the CSDA channel from the collision/flight rate, like the
            // electron split. Forward keeps the historical bookkeeping (full
            // σ_t flight + no-op CSDA draws) — its survival ratio σ_s/σ_t ≈ 1
            // is harmless and the forward slab/range agreement vs Geant4 is
            // certified; only the adjoint transpose ratio (≈0.77/collision at
            // low E) was pathological. Use the MATRIX element (forward g→g+1 —
            // σ_t is mode-independent), NOT the stopping-based estimate: any
            // mismatch leaves residual collisions whose survival numerator is
            // exactly zero (instant death — the earlier "Option A" failure).
            // The survival numerator and channel sampling below exclude the
            // mode-appropriate element consistently.
            xs.csda_neighbor_element(group, material_id, TransportMode::Forward)
        } else {
            0.0
        };

        // Forward δ-ray (Møller knock-on) production rate [1/cm], added to the
        // collision rate. A knock-on forks a secondary electron and degrades the
        // primary by the transferred energy; the soft loss is already removed by
        // the restricted CSD step. Forward + MG electrons only.
        let sigma_knock = if !scoring_only
            && opts.electron_delta_rays
            && particle.mode == TransportMode::Forward
            && particle.particle_type == ParticleType::Electron
            && xs.as_multigroup().is_some()
            && material_id != super::mgxs::VOID_MATERIAL
        {
            MaterialKind::from_id(material_id as u16)
                .map(|m| delta_ray_sigma_cm1(m, particle.energy))
                .unwrap_or(0.0)
        } else {
            0.0
        };
        // `sigma_collision` is the matrix-interaction rate (used for implicit
        // capture); `sigma_sample` also includes the δ-ray knock-on rate and
        // governs the free flight.
        let sigma_collision = (sigma_t - sigma_csd).max(0.0);

        // Screened-Rutherford condensed-history MSC (electrons, both modes): the soft
        // within-group elastic scatter becomes a continuous small-angle deflection,
        // so the discrete free-flight rate drops to the rare hard-elastic tail plus
        // cross-species (brems forward / conversion adjoint). Elastic scatter is
        // mode-symmetric; the reverse-CSD energy gain is handled separately and is
        // already reciprocal (matches Geant4 Inv_eIon). See `electron_msc` and
        // `docs/ADJOINT_ELECTRON_SINGLE_TRACK.md`.
        let msc = if !scoring_only
            && opts.electron_chms
            && particle.particle_type == ParticleType::Electron
            && particle.energy > chms_e_min_mev()
            && material_id != super::mgxs::VOID_MATERIAL
        {
            xs.as_multigroup().and_then(|mg| {
                let mat = MaterialKind::from_id(material_id as u16).ok()?;
                let mut split = if hot_env().e_msc_highland {
                    // Diagnostic (`SRTC_E_MSC_HIGHLAND=1`): the pre-2026-11-23
                    // model — Highland width as the magnitude, library μ̄ for
                    // the screened-Rutherford shape.
                    let mub = mg.within_group_mu_bar(group, material_id)?;
                    let x0_cm = crate::physics::geometry::common::radiation_length_g_cm2(mat)
                        / mat.density_g_cm3();
                    let etot = particle.energy + 0.511;
                    let pc = (etot * etot - 0.511 * 0.511).max(0.0).sqrt();
                    let beta = if etot > 0.0 { pc / etot } else { 0.0 };
                    if !(x0_cm > 0.0 && beta > 0.0 && pc > 0.0 && mub > 0.0 && mub < 1.0) {
                        return None;
                    }
                    let g1_highland = (13.6 / (beta * pc)).powi(2) / x0_cm;
                    super::electron_msc::msc_split(mub, g1_highland, CHMS_MU_CUT)
                } else {
                    // Partial-wave cross sections, summed over the material's
                    // elements.
                    super::electron_msc::moliere_msc_split_per_step(
                        mat.elements()
                            .iter()
                            .map(|e| (e.z as f64, e.atom_density_atoms_b_cm)),
                        particle.energy,
                        CHMS_MU_CUT,
                        CHMS_ANG_STEP * hot_env().e_msc_cut_scale,
                    )?
                };
                // Diagnostic knobs: scale the hard-tail rate and the soft-angle
                // transport XS independently. Default 1.0 (no change).
                split.sigma_hard_cm1 *= hot_env().e_msc_hard_scale;
                split.g1_soft_cm1 *= hot_env().e_msc_soft_scale;
                Some(split)
            })
        } else {
            None
        };
        // The electron slows down along the step (forward) or climbs (adjoint),
        // and its scattering strength follows: `exp(msc_growth · s)`.
        let msc_growth = match (stopping, MaterialKind::from_id(material_id as u16)) {
            (Some(tables), Ok(mat)) if msc.is_some() && !opts.disable_electron_csd => {
                let s = tables
                    .stopping_power(ParticleType::Electron, mat, particle.energy)
                    .unwrap_or(0.0);
                let radiated = electron_discrete_brems_rad(xs, particle, material_id, group);
                let loss = (s - radiated.max(0.0)).max(0.05 * s) * mat.density_g_cm3();
                super::electron_msc::strength_growth(
                    particle.energy,
                    match particle.mode {
                        TransportMode::Forward => -loss,
                        TransportMode::Adjoint => loss,
                    },
                )
            }
            _ => 0.0,
        };
        let chms_cross = if msc.is_some() {
            xs.as_multigroup()
                .map(|mg| {
                    mg.reactive_macroscopic_cm1(group, material_id, particle.mode)
                        .1
                })
                .unwrap_or(0.0)
        } else {
            0.0
        };
        // Forks are made `fork_boost` times too often, each at `1/fork_boost`
        // of the weight (see `adjoint_fork_boost`).
        let fork_boost = if chms_cross > 0.0 && hot_env().adj_chms_transpose {
            adjoint_fork_boost(particle, stopping, material_id, chms_cross)
        } else {
            1.0
        };
        let chms_cross = chms_cross * fork_boost;

        // Protons and light ions: multiple Coulomb scattering as a continuous
        // Highland deflection, applied over every step below. Their matrix
        // elements carry energy loss and nuclear reactions, not this angle.
        let ion_msc = if opts.proton_chms && material_id != super::mgxs::VOID_MATERIAL {
            highland_split(particle, material_id, stopping)
        } else {
            None
        };
        // Adjoint CH-MS, exact transpose (`SRTC_ADJ_CHMS_TRANSPOSE=0` to restore):
        // forward, an electron in `group` radiates at the brems ROW rate and
        // continues at E − k, so its adjoint is removed at that row rate and
        // re-created, up-jumped, at the COLUMN rate. `chms_cross` is a
        // different thing in this mode — the transposed γ→e production column,
        // a pure gain that forks an adjoint photon. The legacy path ran both
        // through one event at the `chms_cross` rate.
        let chms_adj_brems = if msc.is_some()
            && particle.mode == TransportMode::Adjoint
            && hot_env().adj_chms_transpose
            && xs.electron_brems_col_rate_cm1(group, material_id) > 0.0
        {
            xs.electron_brems_row_rate_cm1(group, material_id)
        } else {
            0.0
        };
        let sigma_sample = match msc {
            Some(split) => split.sigma_hard_cm1 + chms_cross + chms_adj_brems + sigma_knock,
            None => sigma_collision + sigma_knock,
        };

        // Sample a collision distance from σ_sample (infinite when pure CSD or void).
        // Neutrons fly on σ_t at their place inside the group, so they stream
        // through the windows between resonances (issue #31). Only the flight
        // changes: every ratio a collision uses is the group's, because the
        // partial cross sections share the same shape.
        let fine_ratio = match xs.as_multigroup() {
            Some(mg) if particle.particle_type == ParticleType::Neutron => {
                let position = *particle.group_position.get_or_insert_with(|| rng.gen());
                mg.neutron_fine_ratio(group, material_id, position)
            }
            _ => 1.0,
        };
        let sigma_sample = sigma_sample * fine_ratio;
        // Adjoint: collisions come at `fine_ratio` times the group rate, but the
        // transposed kernel's gains depend on where the neutron ARRIVES
        // (`sample_adjoint_neutron_arrival`), not on where it was.
        let adjoint_fine = match particle.mode {
            TransportMode::Adjoint => fine_ratio.max(1.0e-12),
            TransportMode::Forward => 1.0,
        };
        let mut collision_distance = if let Some(split) = msc {
            // Hard scatters at a rate that changes along the path, against the
            // other channels at theirs: the first to come.
            let mut flight = |rate: f64, growth: f64| {
                let xi: f64 = rng.gen::<f64>().max(super::EPSILON);
                super::electron_msc::path_for_depth(-xi.ln(), rate, growth)
            };
            flight(split.sigma_hard_cm1, msc_growth)
                .min(flight(sigma_sample - split.sigma_hard_cm1, 0.0))
        } else if sigma_sample > 0.0 {
            let xi: f64 = rng.gen::<f64>().max(super::EPSILON);
            -xi.ln() / sigma_sample
        } else {
            f64::INFINITY
        };
        // CH-MS: cap the step so each continuous soft deflection stays small-angle.
        // A capped step carries no discrete collision — only CSD + soft scatter.
        let chms_soft_only = if let Some(split) = msc {
            // GS wants a large step (G₁·s ≈ GS_ANG_STEP) so the distribution is smooth;
            // the Gaussian CH-MS wants a small step (G₁·s ≈ CHMS_ANG_STEP).
            let s_ang = if electron_gs {
                GS_ANG_STEP / split.g1_total_cm1.max(super::EPSILON)
            } else {
                super::electron_msc::path_for_depth(
                    CHMS_ANG_STEP,
                    split.g1_soft_cm1.max(super::EPSILON),
                    msc_growth,
                )
            };
            // Electron CSD energy-fraction cap inside the CH-MS range: only when
            // set explicitly (`SRTC_E_CSD_E_FRAC=<f>`, the diagnostic). The
            // angular cap above already keeps these steps short, and capping
            // them further cost 6–10% of the 0° flux behind 5 cm of Al under a
            // 50 MeV beam (`reference_phits_angular`, 1.06 → 0.96 of PHITS).
            // A step it shortens is soft-only, like an angular-capped one.
            let s_e = if electron_csd_e_frac().1 {
                electron_csd_cap_cm(
                    particle,
                    stopping,
                    material_id,
                    xs.as_multigroup().is_some(),
                    opts,
                )
            } else {
                f64::INFINITY
            };
            let s_cap = s_ang.min(s_e);
            if s_cap < collision_distance {
                collision_distance = s_cap;
                true
            } else {
                false
            }
        } else {
            false
        };
        // Below the CH-MS range the same cap is the only limit on an electron's
        // step (issue #26). A step it shortens is CSD-only: no discrete
        // collision at its end, and the next step samples afresh, which the
        // exponential's lack of memory allows.
        let electron_csd_capped = if msc.is_none() {
            let s_e = electron_csd_cap_cm(
                particle,
                stopping,
                material_id,
                xs.as_multigroup().is_some(),
                opts,
            );
            if s_e < collision_distance {
                collision_distance = s_e;
                true
            } else {
                false
            }
        } else {
            false
        };
        // Proton CH-MS: same small-angle step cap so each soft deflection stays valid.
        // A capped step is soft-only (deflect + move, no discrete collision).
        let mut ion_soft_only = if let Some(split) = ion_msc {
            let s_ang = CHMS_ANG_STEP / split.g1_soft_cm1.max(super::EPSILON);
            if s_ang < collision_distance {
                collision_distance = s_ang;
                true
            } else {
                false
            }
        } else {
            false
        };
        // Proton continuous dE/dx: energy-fraction step cap (ΔE ≤ f·E). The MS cap above
        // can be ≫ the range, so this is what resolves the range integral / Bragg peak.
        // Helium the same, on its own (ASTAR) stopping.
        if opts.proton_csd
            && is_csd_hadron(particle.particle_type)
            && material_id != super::mgxs::VOID_MATERIAL
        {
            if let (Some(tables), Ok(mat)) = (stopping, MaterialKind::from_id(material_id as u16)) {
                let s = tables
                    .stopping_power(particle.particle_type, mat, particle.energy)
                    .unwrap_or(0.0)
                    * mat.density_g_cm3();
                if s > 0.0 {
                    let s_e = PROTON_CSD_E_FRAC * particle.energy / s;
                    if s_e < collision_distance {
                        collision_distance = s_e;
                        ion_soft_only = true;
                    }
                }
            }
        }

        // Boundary distance — behind the safety ball. A capped step strictly
        // inside the ball provably cannot reach any surface, so the (expensive
        // on CAD scenes) boundary search is skipped and a synthetic miss keeps
        // the exact same collision-branch decision the real query would give.
        let geom_stats = geometry::walk_stats_enabled();
        let mut remaining_safety = safety_radius - (particle.position - safety_center).length();
        if safety_enabled
            && safety_refresh
            && collision_distance.is_finite() // an unbounded step can never fit any ball
            && collision_distance >= remaining_safety
        {
            let t0 = geom_stats.then(std::time::Instant::now);
            let s = geometry.safety_distance(particle.position);
            if let Some(t0) = t0 {
                GEOM_STATS_SAFETY_NS.fetch_add(
                    t0.elapsed().as_nanos() as u64,
                    std::sync::atomic::Ordering::Relaxed,
                );
                GEOM_STATS_REFRESHES.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            }
            safety_center = particle.position;
            safety_radius = s;
            remaining_safety = s;
            if s <= collision_distance {
                safety_refresh = false;
            }
            if range_roulette_pending {
                match electron_range_roulette(
                    particle,
                    geometry,
                    xs,
                    stopping,
                    detectors,
                    region,
                    Some(s),
                    weight_config,
                    rng,
                ) {
                    Some(true) => range_roulette_pending = false,
                    Some(false) => {
                        n_vr_roulette_kills += 1;
                        record!(region, TrackEvent::Death);
                        break;
                    }
                    None => {}
                }
            }
        }
        let hit = if safety_enabled && collision_distance < remaining_safety {
            if geom_stats {
                GEOM_STATS_SKIPPED.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            }
            geometry::BoundaryHit::miss()
        } else {
            let t0 = geom_stats.then(std::time::Instant::now);
            let h = geometry.distance_to_boundary(particle.position, particle.direction, region);
            if let Some(t0) = t0 {
                GEOM_STATS_QUERIES.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                GEOM_STATS_QUERY_NS.fetch_add(
                    t0.elapsed().as_nanos() as u64,
                    std::sync::atomic::Ordering::Relaxed,
                );
            }
            h
        };

        if !(hit.distance.is_finite()) && !collision_distance.is_finite() {
            // Nowhere to go (no boundary, no collision): terminate safely.
            record!(region, TrackEvent::Death);
            break;
        }

        if hit.distance.is_finite() && collision_distance >= hit.distance {
            // Reach the boundary before colliding. Deposit over the traversed
            // segment, then handle the crossing.
            let step = hit.distance;
            if !apply_continuous_energy_loss(
                particle,
                stopping,
                material_id,
                step,
                EnergyLossStepKind::Boundary,
                xs.as_multigroup().is_some(),
                &mut secondaries,
                rng,
            ) {
                record!(region, TrackEvent::Death);
                break;
            }
            let pre_csd = (particle.energy, particle.weight);
            if xs.as_multigroup().is_some()
                && !opts.disable_electron_csd
                && !apply_electron_mg_csd(
                    particle,
                    stopping,
                    material_id,
                    step,
                    opts.electron_delta_rays,
                    opts.electron_csd_exact_adjoint,
                    electron_discrete_brems_rad(xs, particle, material_id, group),
                    &|e_mev| electron_brems_rad_at(xs, material_id, e_mev),
                    rng,
                )
            {
                deposit_stopped_residual(
                    particle, pre_csd, geometry, xs, stopping, detectors, region, step,
                );
                record!(region, TrackEvent::Death);
                break;
            }
            // Proton continuous dE/dx (issue #2): step energy by S·ρ·step each step.
            if opts.proton_csd
                && xs.as_multigroup().is_some()
                && !apply_proton_mg_csd(particle, stopping, material_id, step, max_hadron_e)
            {
                deposit_stopped_residual(
                    particle, pre_csd, geometry, xs, stopping, detectors, region, step,
                );
                record!(region, TrackEvent::Death);
                break;
            }
            // Adjoint photon against a volumetric photon source: score the
            // source along the flight segment (see `PhotonVolumeSource`).
            if particle.mode == TransportMode::Adjoint
                && particle.particle_type == ParticleType::Photon
            {
                if let Some(src) = source_spectrum.and_then(|s| s.photon_volume_source.as_ref()) {
                    score += particle.weight
                        * src.track_integral(
                            particle.position,
                            particle.direction,
                            step,
                            group,
                            material_id,
                        );
                }
            }
            deposit_volume_csd(
                particle,
                geometry,
                xs,
                stopping,
                detectors,
                region,
                step,
                csd_step_loss(particle, pre_csd, xs, opts),
                Some(pre_csd.0),
            );
            n_vr_roulette_kills += bank_adjoint_photon_track_conversion(
                particle,
                xs,
                stopping,
                group,
                material_id,
                step,
                true,
                opts,
                weight_config,
                &mut secondaries,
                rng,
            );
            particle.position += particle.direction * (step + super::EPSILON);

            // CH-MS: continuous soft (small-angle) elastic deflection over the step,
            // applied after the crossing so it tilts the direction into the next region.
            if let Some(mut split) = msc {
                split.g1_soft_cm1 *= super::electron_msc::mean_strength(msc_growth, step);
                apply_soft_msc(
                    particle,
                    geometry,
                    StepEnd::Crossed {
                        surface: hit.surface_id,
                        normal: hit.surface_normal,
                    },
                    &split,
                    step,
                    electron_gs,
                    rng,
                );
            }
            if ion_msc.is_some() {
                // Past the boundary: the lateral offset may not leave the
                // cell just entered (see `apply_highland_msc`).
                apply_highland_msc(
                    particle,
                    geometry,
                    StepEnd::Crossed {
                        surface: hit.surface_id,
                        normal: hit.surface_normal,
                    },
                    material_id,
                    stopping,
                    step,
                    pre_csd.0,
                    rng,
                );
            }

            // Detector crossings on this surface.
            let crossed = geometry.check_detector_crossings(
                particle.position,
                particle.direction,
                step,
                hit.surface_id,
            );
            for det_id in crossed {
                let s = detectors.score_boundary(
                    particle,
                    geometry,
                    xs,
                    hit.surface_id.unwrap_or(usize::MAX),
                    hit.surface_normal,
                    particle.direction,
                );
                score += s;
                record!(
                    region,
                    TrackEvent::DetectorCrossing {
                        detector_id: det_id
                    }
                );
            }

            // Surface-source restart: the collected current already accounts for
            // everything outside, so leaving is the end of the history.
            if let Some(kill) = opts.terminate_on_surface_exit {
                if hit.surface_id == Some(kill) && particle.direction.dot(hit.surface_normal) > 0.0
                {
                    record!(region, TrackEvent::Death);
                    break;
                }
            }

            match hit.next_region_id {
                None => {
                    fold_on_escape!(region);
                    record!(region, TrackEvent::Death);
                    break;
                }
                Some(next) => {
                    // Confirm the far-side region is one the particle stays in
                    // past the surface tolerance (see `Geometry::region_ahead`).
                    // A sub-tolerance clip back into the region just left is no
                    // crossing at all; into a third region, that is the one
                    // entered; into nothing, the history ends as it would for
                    // `next_region_id == None`.
                    let next = match geometry.region_ahead(particle.position, particle.direction) {
                        Some(ahead) if ahead == next => next,
                        Some(ahead) if ahead == region => {
                            safety_radius = 0.0;
                            safety_refresh = true;
                            continue;
                        }
                        Some(ahead) => ahead,
                        None => {
                            fold_on_escape!(region);
                            record!(region, TrackEvent::Death);
                            break;
                        }
                    };
                    // Geometry-importance weight adjustment across the boundary.
                    let imp_old = weight_config.importance(region);
                    let imp_new = weight_config.importance(next);
                    // Into the world (or any zero-importance cell): the history
                    // ends on the next line, so this is the escape.
                    if imp_new <= 0.0 || geometry.regions[next].is_world {
                        fold_on_escape!(region);
                    }
                    let adj = weight::geometry_importance_adjustment(
                        particle.weight,
                        imp_old,
                        imp_new,
                        particle.mode,
                        rng,
                    );
                    if !apply_weight_adjustment(
                        particle,
                        adj,
                        &mut secondaries,
                        opts.max_secondaries_emitted,
                        &mut n_vr_splits,
                        &mut n_vr_roulette_kills,
                    ) {
                        record!(next, TrackEvent::Death);
                        break;
                    }
                    if !apply_weight_window(
                        particle,
                        weight_config,
                        &mut secondaries,
                        opts.max_secondaries_emitted,
                        rng,
                        &mut n_vr_splits,
                        &mut n_vr_roulette_kills,
                    ) {
                        record!(region, TrackEvent::Death);
                        break;
                    }
                    let prev_region = region;
                    region = next;
                    record!(region, TrackEvent::BoundaryCrossing);
                    // New region: re-arm the safety ball (a tiny stale radius
                    // must not keep refreshes disabled on the far side).
                    safety_radius = 0.0;
                    safety_refresh = true;

                    if let Some(corr) = exit_correction {
                        let applies = match particle.mode {
                            TransportMode::Adjoint => {
                                corr.applies_on_adjoint_crossing(prev_region, next)
                            }
                            TransportMode::Forward => {
                                corr.applies_on_forward_crossing(prev_region, next)
                            }
                        };
                        if applies {
                            let t = corr.transmission(particle.particle_type, particle.energy);
                            particle.weight *= t;
                            if particle.weight <= 0.0 {
                                record!(region, TrackEvent::Death);
                                break;
                            }
                            if !apply_weight_window(
                                particle,
                                weight_config,
                                &mut secondaries,
                                opts.max_secondaries_emitted,
                                rng,
                                &mut n_vr_splits,
                                &mut n_vr_roulette_kills,
                            ) {
                                record!(region, TrackEvent::Death);
                                break;
                            }
                        }
                    }

                    // Adjoint: score on first entry into the physical source region.
                    if particle.mode == TransportMode::Adjoint {
                        if let Some(src) = source_spectrum {
                            if !adjoint_source_scored
                                && !escape_fold
                                && src.region_id == Some(next)
                                && Some(prev_region) != src.region_id
                            {
                                let s = adjoint_score_at_source(particle, src, geometry);
                                if s != 0.0 {
                                    score += s;
                                    adjoint_source_scored = true;
                                    record!(
                                        next,
                                        TrackEvent::AdjointScore {
                                            detector_id: particle.adjoint_detector_id.unwrap_or(0),
                                            score: s,
                                        }
                                    );
                                }
                            }
                        }
                    }
                }
            }
        } else {
            // Collide before the boundary. Deposit over the traversed segment.
            let step = collision_distance;
            if !apply_continuous_energy_loss(
                particle,
                stopping,
                material_id,
                step,
                EnergyLossStepKind::Collision,
                xs.as_multigroup().is_some(),
                &mut secondaries,
                rng,
            ) {
                record!(region, TrackEvent::Death);
                break;
            }
            let pre_csd = (particle.energy, particle.weight);
            if xs.as_multigroup().is_some()
                && !opts.disable_electron_csd
                && !apply_electron_mg_csd(
                    particle,
                    stopping,
                    material_id,
                    step,
                    opts.electron_delta_rays,
                    opts.electron_csd_exact_adjoint,
                    electron_discrete_brems_rad(xs, particle, material_id, group),
                    &|e_mev| electron_brems_rad_at(xs, material_id, e_mev),
                    rng,
                )
            {
                deposit_stopped_residual(
                    particle, pre_csd, geometry, xs, stopping, detectors, region, step,
                );
                record!(region, TrackEvent::Death);
                break;
            }
            // Proton continuous dE/dx (issue #2): step energy by S·ρ·step each step.
            if opts.proton_csd
                && xs.as_multigroup().is_some()
                && !apply_proton_mg_csd(particle, stopping, material_id, step, max_hadron_e)
            {
                deposit_stopped_residual(
                    particle, pre_csd, geometry, xs, stopping, detectors, region, step,
                );
                record!(region, TrackEvent::Death);
                break;
            }
            // Adjoint photon against a volumetric photon source: score the
            // source along the flight segment (see `PhotonVolumeSource`).
            if particle.mode == TransportMode::Adjoint
                && particle.particle_type == ParticleType::Photon
            {
                if let Some(src) = source_spectrum.and_then(|s| s.photon_volume_source.as_ref()) {
                    score += particle.weight
                        * src.track_integral(
                            particle.position,
                            particle.direction,
                            step,
                            group,
                            material_id,
                        );
                }
            }
            deposit_volume_csd(
                particle,
                geometry,
                xs,
                stopping,
                detectors,
                region,
                step,
                csd_step_loss(particle, pre_csd, xs, opts),
                Some(pre_csd.0),
            );
            n_vr_roulette_kills += bank_adjoint_photon_track_conversion(
                particle,
                xs,
                stopping,
                group,
                material_id,
                step,
                false,
                opts,
                weight_config,
                &mut secondaries,
                rng,
            );
            particle.position += particle.direction * step;

            // Proton CH-MS: soft forward-peaked deflection over the step. A capped
            // (soft-only) step carries no discrete interaction — deflect and re-sample;
            // otherwise fall through to the normal collision (CSDA downscatter / nuclear).
            //
            // The `continue` must NOT be gated on the MS split existing: at low
            // proton energies the matrix has no within-group elastic element, the
            // CH-MS split is None, and a CSD-capped step then fell through into
            // the collision handler — whose survival numerator is zero for the
            // pure-CSDA groups — killing every low-energy proton on its first
            // step (the thin-shield adjoint collapse, 2026-07-17).
            if ion_msc.is_some() {
                apply_highland_msc(
                    particle,
                    geometry,
                    StepEnd::Inside {
                        region,
                        clear: (safety_center, safety_radius),
                    },
                    material_id,
                    stopping,
                    step,
                    pre_csd.0,
                    rng,
                );
            }
            if ion_soft_only {
                continue;
            }

            // CH-MS forward electron: soft continuous deflection every step; discrete
            // interactions are only the rare hard-elastic tail or bremsstrahlung.
            if let Some(mut split) = msc {
                split.g1_soft_cm1 *= super::electron_msc::mean_strength(msc_growth, step);
                apply_soft_msc(
                    particle,
                    geometry,
                    StepEnd::Inside {
                        region,
                        clear: (safety_center, safety_radius),
                    },
                    &split,
                    step,
                    electron_gs,
                    rng,
                );
                if chms_soft_only {
                    // Capped step: continuous scatter only, no discrete interaction.
                    continue;
                }
                // The channels' rates where the electron is now.
                split.sigma_hard_cm1 *= (msc_growth * step).min(30.0).exp();
                let matrix_rate = split.sigma_hard_cm1 + chms_cross + chms_adj_brems;
                let denom = (matrix_rate + sigma_knock).max(super::EPSILON);
                let pick = rng.gen::<f64>() * denom;
                // A hard scatter only turns the electron. There is about one per
                // condensed step, hundreds in a history, so it does not count
                // towards the collision cap; `max_steps` still bounds them.
                if pick >= split.sigma_hard_cm1 || !electron_slows {
                    collisions += 1;
                }
                if sigma_knock > 0.0 && pick >= matrix_rate {
                    knock_on(
                        particle,
                        &mut secondaries,
                        opts.max_secondaries_emitted,
                        rng,
                    );
                    record!(region, TrackEvent::Collision);
                    if particle.energy <= cuts_electron_min() {
                        particle.weight = 0.0;
                        record!(region, TrackEvent::Death);
                        break;
                    }
                    continue;
                }
                if particle.mode == TransportMode::Adjoint
                    && hot_env().adj_chms_transpose
                    && pick >= split.sigma_hard_cm1
                {
                    // Adjoint discrete channels, each the transpose of ONE forward
                    // process (default; see `adj_chms_transpose`).
                    if pick < split.sigma_hard_cm1 + chms_cross {
                        // Transposed γ→e production (Compton / photo / pair
                        // electron). Forward, making that electron costs the
                        // electron field nothing, so here it is a pure gain:
                        // fork the adjoint photon (expected weight per cm =
                        // w·cross) and carry on.
                        if let Some(mg) = xs.as_multigroup() {
                            if let Some(out_group) =
                                mg.sample_cross_out_group(group, material_id, particle.mode, rng)
                            {
                                let sec_kind = species_of_group(mg.matrices_ref(), out_group);
                                if sec_kind == ParticleType::Photon {
                                    ADJ_CONV_E_TO_G.fetch_add(1, AtomicOrdering::Relaxed);
                                }
                                let mu_x = mg.sample_transfer_mu(
                                    group,
                                    out_group,
                                    material_id,
                                    particle.mode,
                                    rng,
                                );
                                let phi_x = rng.gen::<f64>() * std::f64::consts::TAU;
                                enqueue_cross_species_secondary(
                                    &mut secondaries,
                                    particle,
                                    particle.position,
                                    rotate_direction(particle.direction, mu_x, phi_x),
                                    xs.energy_of_group(out_group),
                                    sec_kind,
                                    particle.weight / fork_boost,
                                    opts.max_secondaries_emitted,
                                );
                            }
                        }
                    } else {
                        // Transposed brems self-transfer: fired at the forward row
                        // rate, continue up-jumped with P = col/row (weight-neutral;
                        // the deficit is true absorption — forward landings below
                        // the cut), origin ∝ the rate-weighted column.
                        let row = chms_adj_brems;
                        let col = xs.electron_brems_col_rate_cm1(group, material_id);
                        let p_cont = col / row.max(super::EPSILON);
                        let (accept, boost) = if p_cont <= 1.0 {
                            (rng.gen::<f64>() < p_cont, 1.0)
                        } else {
                            (true, p_cont)
                        };
                        let origin = accept
                            .then(|| xs.sample_brems_origin(group, material_id, rng))
                            .flatten();
                        match origin {
                            Some(origin) => {
                                particle.energy = xs.energy_of_group(origin).max(particle.energy);
                                particle.weight *= boost;
                            }
                            None => {
                                particle.weight = 0.0;
                                record!(region, TrackEvent::Death);
                                break;
                            }
                        }
                    }
                } else if pick < split.sigma_hard_cm1 {
                    // Hard elastic single scatter: large-angle, energy/group unchanged
                    // (mode-symmetric).
                    let mu = super::electron_msc::sample_hard_mu(&split, rng);
                    let phi = rng.gen::<f64>() * std::f64::consts::TAU;
                    particle.direction = rotate_direction(particle.direction, mu, phi);
                } else if let Some(mg) = xs.as_multigroup() {
                    // Cross-species production. Forward: bremsstrahlung — emit a photon
                    // secondary and degrade the electron (it continues). Adjoint: the
                    // production transposes to a conversion — the adjoint electron is
                    // consumed and a single coupled-species secondary is born with the
                    // full weight (mirrors the non-CH-MS adjoint cross path).
                    if let Some(out_group) =
                        mg.sample_cross_out_group(group, material_id, particle.mode, rng)
                    {
                        let out_energy = xs.energy_of_group(out_group);
                        match particle.mode {
                            TransportMode::Forward => {
                                // Emitted at the Tsai angle about the electron
                                // (`brems_angle`), not along it.
                                let cos_t =
                                    super::brems_angle::emission_cos_theta(particle.energy, rng);
                                let photon_dir = rotate_direction(
                                    particle.direction,
                                    cos_t,
                                    rng.gen::<f64>() * std::f64::consts::TAU,
                                );
                                enqueue_cross_species_secondary(
                                    &mut secondaries,
                                    particle,
                                    particle.position,
                                    photon_dir,
                                    out_energy,
                                    ParticleType::Photon,
                                    particle.weight,
                                    opts.max_secondaries_emitted,
                                );
                                particle.energy = (particle.energy - out_energy).max(0.0);
                                if particle.energy <= cuts_electron_min() {
                                    particle.weight = 0.0;
                                    record!(region, TrackEvent::Death);
                                    break;
                                }
                            }
                            TransportMode::Adjoint => {
                                let sec_kind = species_of_group(mg.matrices_ref(), out_group);
                                enqueue_cross_species_secondary(
                                    &mut secondaries,
                                    particle,
                                    particle.position,
                                    particle.direction,
                                    out_energy,
                                    sec_kind,
                                    particle.weight,
                                    opts.max_secondaries_emitted,
                                );
                                // Phase 5 (SRTC_E_DISCRETE_BREMS): the forward CH-MS
                                // brems fork keeps the primary alive at E − k, so
                                // its transpose must CONTINUE the adjoint electron
                                // as an up-jump, not kill it. This event fired at
                                // the forward row rate (`cross`); the transposed
                                // gain rate is the column rate, so continue with
                                // P = col/cross (weight-neutral; deficit = true
                                // absorption — below-cut forward landings), origin
                                // ∝ the rate-weighted column, requantized to the
                                // origin representative (which starts a new
                                // measure leg — tests/discrete_brems_toy.rs).
                                let mut resurrected = false;
                                if hot_env().e_discrete_brems
                                    && particle.particle_type == ParticleType::Electron
                                {
                                    let row = xs.electron_brems_row_rate_cm1(group, material_id);
                                    let col = xs.electron_brems_col_rate_cm1(group, material_id);
                                    if row > 0.0 && col > 0.0 {
                                        let p_cont = col / row;
                                        let (accept, boost) = if p_cont <= 1.0 {
                                            (rng.gen::<f64>() < p_cont, 1.0)
                                        } else {
                                            (true, p_cont)
                                        };
                                        if accept {
                                            if let Some(origin) =
                                                xs.sample_brems_origin(group, material_id, rng)
                                            {
                                                particle.energy =
                                                    xs.energy_of_group(origin).max(particle.energy);
                                                particle.weight *= boost;
                                                resurrected = true;
                                            }
                                        }
                                    }
                                }
                                if !resurrected {
                                    particle.weight = 0.0;
                                    record!(region, TrackEvent::Death);
                                    break;
                                }
                            }
                        }
                    }
                }
                record!(region, TrackEvent::Collision);
                continue;
            }
            if electron_csd_capped {
                // Capped CSD step below the CH-MS range: slowing down only.
                continue;
            }
            collisions += 1;

            // Forward δ-ray knock-on: with probability σ_knock/σ_sample this
            // collision is a hard Møller interaction — fork a secondary electron
            // (energy T from the Møller spectrum, knock-on emission angle) and
            // degrade the primary by T. Skip the matrix interaction; the primary
            // survives, so no implicit-capture absorption applies.
            if sigma_knock > 0.0 && rng.gen::<f64>() * sigma_sample < sigma_knock {
                knock_on(
                    particle,
                    &mut secondaries,
                    opts.max_secondaries_emitted,
                    rng,
                );
                record!(region, TrackEvent::Collision);
                if particle.energy <= cuts_electron_min() {
                    particle.weight = 0.0;
                    record!(region, TrackEvent::Death);
                    break;
                }
                continue;
            }

            // A neutron leaves this collision somewhere else in its group.
            particle.group_position = None;

            // Positron annihilation (pair production's two 0.511 MeV photons):
            // a separate production channel, banked here at the PRE-capture
            // weight — before implicit capture turns the pair removal into a
            // weight loss, so the primary's survival stays Compton-only and the
            // annihilation photons carry their own rate. Forward and adjoint.
            if particle.particle_type == ParticleType::Photon && hot_env().annihilation {
                if let Some(mg) = xs.as_multigroup() {
                    bank_annihilation_photons(
                        particle,
                        mg,
                        group,
                        material_id,
                        sigma_collision,
                        &mut secondaries,
                        opts.max_secondaries_emitted,
                        rng,
                    );
                    bank_fluorescence_photon(
                        particle,
                        mg,
                        group,
                        material_id,
                        sigma_collision,
                        &mut secondaries,
                        opts.max_secondaries_emitted,
                        rng,
                    );
                    // The binding energy of the subshell a photoelectric
                    // absorption empties, less what the fluorescence photons
                    // above take: the photo-electron banked below does not
                    // carry it and Auger electrons are not transported, so it
                    // is deposited here, in expectation
                    // (`w·Σ_pe⟨E_b⟩/σ_coll` per collision, pre-capture weight,
                    // like the annihilation photons above). Forward only: an
                    // adjoint photon's dose is its detector response.
                    if particle.mode == TransportMode::Forward && sigma_collision > 0.0 {
                        let local =
                            mg.photoelectric_binding_mev_cm1(group, material_id) / sigma_collision;
                        if local > 0.0 {
                            deposit_inelastic_energy(
                                particle, geometry, xs, detectors, region, local,
                            );
                            detectors.score_mesh_point(particle, particle.position, local);
                        }
                    }
                }
            }

            // Survival biasing (implicit capture): multiply the weight by the
            // mode-appropriate scatter fraction Σ_s/Σ_t and always scatter.
            // Use σ_collision (σ_t − σ_csd) so CSD-split electrons see σ_s/σ_collision.
            // σ_s still includes the CSD transfer row, so the ratio is clamped to
            // 1.0 for electrons (adjoint electrons have no true absorption sink).
            let sigma_s = xs.sigma_scatter(group, material_id, particle.mode);

            // FORCED e↔γ conversion (forward photons; adjoint electrons and
            // photons — Phase 3, docs/ADJOINT_FIX_STRATEGY.md). Instead of
            // sampling the cross block, bank ONE converted secondary at every
            // collision with its expected weight `w·cross/σ_coll`, `w` the
            // weight BEFORE implicit capture and the weight window, so the
            // conversion carries exactly its per-cm rate `cross·w` (collisions
            // happen at σ_coll per cm) — the construction
            // `bank_annihilation_photons` uses. The primary's collision is then
            // same-block only (below). Restricted to e/γ so the validated hadron
            // paths are untouched.
            //
            // Forward photons: `cross` is the whole γ→e row (Compton recoil +
            // photo-electron + 2·pair), while capture leaves the primary
            // `w·σ_C/σ_t`; the sampled branch gave the electron that Compton
            // weight whatever channel it was drawn from (SRTC_FWD_FORCED_CONV=0).
            //
            // Adjoint: roulette-sampling the cross block (P ≈ cross/(same+cross)
            // ~ 1e-3 per collision) almost never samples the adjoint
            // bremsstrahlung importance chain e→γ→e — at 10 mm AE9 the
            // crossed-lineage fold was ~1e-6 of the direct fold while the
            // physical deep dose is γ-carried (variance catastrophe, not just
            // rate bias). SRTC_ADJ_FORCED_CONV=0 disables.
            // Adjoint hadrons take the same expected-value branch. At a collision
            // (rate σ_coll = σ_t − CSDA) the transposed operator moves weight
            // `w·S/σ_coll` along the block (S its non-CSDA column) and
            // `w·X/σ_coll` into the others: the daughter carries the second, the
            // primary continues with the first. No energy-ratio factor on either:
            // the matrix elements are already integrated over the group arrived
            // in, unlike the continuous step's stopping power. Until 2026-12-25
            // one was applied, which made up for an older, sampled branch that
            // overweighted the other species, and left secondary protons and
            // neutrons below 100 MeV at 0.01–0.3 of a forward run.
            let forced_adj_hadron = particle.mode == TransportMode::Adjoint
                && (is_csd_hadron(particle.particle_type)
                    || particle.particle_type == ParticleType::Neutron)
                && xs.as_multigroup().is_some()
                && material_id != super::mgxs::VOID_MATERIAL;
            let forced_adj_conv = (particle.mode == TransportMode::Adjoint
                && matches!(
                    particle.particle_type,
                    ParticleType::Electron | ParticleType::Photon
                )
                && xs.as_multigroup().is_some()
                && hot_env().adj_forced_conv)
                || forced_adj_hadron;
            let forced_fwd_conv = particle.mode == TransportMode::Forward
                && particle.particle_type == ParticleType::Photon
                && xs.as_multigroup().is_some()
                && hot_env().fwd_forced_conv;
            // Forward photon whose collision produces electrons: they carry its
            // energy loss, so nothing is deposited locally (see the flag).
            let mut photon_energy_carried = false;
            if particle.mode == TransportMode::Forward
                && particle.particle_type == ParticleType::Photon
                && hot_env().photon_energy_to_electrons
            {
                if let Some(mg) = xs.as_multigroup() {
                    photon_energy_carried = mg
                        .reactive_macroscopic_cm1(group, material_id, particle.mode)
                        .1
                        > 0.0;
                }
            }
            // Adjoint photons under the track-length estimator bank their
            // conversion along the flight (above), not here; the collision
            // stays same-block only.
            let tl_photon = forced_adj_conv
                && particle.particle_type == ParticleType::Photon
                && adj_tl_conv_on(opts);
            if (forced_adj_conv || forced_fwd_conv) && !tl_photon {
                let mg = xs.as_multigroup().expect("checked above");
                let (_same, cross) = mg.reactive_macroscopic_cm1(group, material_id, particle.mode);
                if cross > 0.0 && sigma_collision > 0.0 {
                    if let Some(out) =
                        mg.sample_cross_out_group(group, material_id, particle.mode, rng)
                    {
                        let sec_kind = species_of_group(mg.matrices_ref(), out);
                        if particle.mode == TransportMode::Adjoint {
                            match (particle.particle_type, sec_kind) {
                                (ParticleType::Electron, ParticleType::Photon) => {
                                    ADJ_CONV_E_TO_G.fetch_add(1, AtomicOrdering::Relaxed);
                                }
                                (ParticleType::Photon, ParticleType::Electron) => {
                                    ADJ_CONV_G_TO_E.fetch_add(1, AtomicOrdering::Relaxed);
                                }
                                _ => {}
                            }
                        }
                        let mu_x =
                            mg.sample_transfer_mu(group, out, material_id, particle.mode, rng);
                        // γ†→e† is the transpose of forward brems, and the forward
                        // CH-MS fork emits its photon ALONG the electron (the
                        // matrix carries no usable angular moment for this block
                        // — sampled, it is isotropic: ⟨μ⟩ = −0.01). An isotropic
                        // return sends half the converted electrons back toward
                        // the detector, and in a shell geometry that is most of
                        // the brems chain: Fe 10 mm AE9 0.010 → 0.124 of Geant4,
                        // W 2 mm 0.65 → 1.15, Al 10 mm 0.155 → 0.25 (M9).
                        // SRTC_ADJ_CONV_MATRIX_MU=1 restores the matrix angle.
                        // The forward γ→e electron keeps the matrix angle (the
                        // Compton-recoil / photo-electron / pair-lepton cosines
                        // the kernels store), as the sampled branch did.
                        // Not 0° since 2026-12-05: the forward emits at the Tsai
                        // angle about the electron (`brems_angle`), so its
                        // transpose converts at that angle, sampled at the
                        // electron's energy.
                        let mu_x = if particle.mode == TransportMode::Adjoint
                            && opts.electron_chms
                            && particle.particle_type == ParticleType::Photon
                            && sec_kind == ParticleType::Electron
                            && !hot_env().adj_conv_matrix_mu
                        {
                            super::brems_angle::emission_cos_theta(mg.energy_of_group(out), rng)
                        } else {
                            mu_x
                        };
                        let phi_x = rng.gen::<f64>() * std::f64::consts::TAU;
                        let dir_x = rotate_direction(particle.direction, mu_x, phi_x);
                        // Phase 3b PROBE (env-gated OFF): conversion-jump measure.
                        // The e↔γ conversion hops between groups of different ΔE;
                        // the fold-measure ledger (Phase 2 law) needs the
                        // ΔE_from/ΔE_to ratio carried at every inter-group hop.
                        // SRTC_ADJ_CONV_MEASURE=1 enables.
                        let conv_measure = if particle.mode == TransportMode::Adjoint
                            && hot_env().adj_conv_measure
                        {
                            (group_width_mev(mg, group) / group_width_mev(mg, out))
                                .clamp(1.0e-6, 10.0)
                        } else {
                            1.0
                        };
                        // SRTC_ADJ_CONV_PRECAPTURE=0 (diagnostic): the historical
                        // adjoint daughter, which was emitted after implicit
                        // capture and so carried its survival factor too.
                        let capture = if particle.mode == TransportMode::Adjoint
                            && !hot_env().adj_conv_precapture
                        {
                            (sigma_s / sigma_collision).clamp(0.0, 1.0)
                        } else {
                            1.0
                        };
                        let arrival = match (particle.mode, sec_kind, xs.as_multigroup()) {
                            (TransportMode::Adjoint, ParticleType::Neutron, Some(mg)) => {
                                Some(mg.sample_adjoint_neutron_arrival(out, material_id, rng))
                            }
                            _ => None,
                        };
                        let w_x = particle.weight * capture * conv_measure * cross
                            / (sigma_collision * adjoint_fine)
                            * arrival.map_or(1.0, |a| a.0);
                        let e_x = xs.energy_of_group(out);
                        if particle.mode == TransportMode::Forward
                            && !super::limits::secondary_energy_is_trackable(e_x)
                        {
                            // Below the trackable floor the electron is not
                            // banked; its energy stays here.
                            if photon_energy_carried && particle.weight > 0.0 {
                                deposit_inelastic_energy(
                                    particle,
                                    geometry,
                                    xs,
                                    detectors,
                                    region,
                                    e_x * w_x / particle.weight,
                                );
                            }
                        } else if let Some(w_x) = conv_daughter_birth_roulette(
                            w_x,
                            // Let through the light photons a first-generation
                            // adjoint electron forks, as above the CH-MS range.
                            particle.weight_min
                                / adjoint_fork_boost(particle, stopping, material_id, cross),
                            opts.conv_daughter_roulette,
                            weight_config,
                            rng,
                        ) {
                            enqueue_cross_species_secondary(
                                &mut secondaries,
                                particle,
                                particle.position,
                                dir_x,
                                e_x,
                                sec_kind,
                                w_x,
                                opts.max_secondaries_emitted,
                            );
                            if let (Some(a), Some(sec)) = (arrival, secondaries.last_mut()) {
                                if sec.particle_type == ParticleType::Neutron {
                                    sec.group_position = Some(a.1);
                                }
                            }
                        } else {
                            n_vr_roulette_kills += 1;
                        }
                    }
                }
            }
            // Proton continuous-CSD operator split: the CSDA channel is carried
            // continuously (apply_proton_mg_csd + the measure factor), so its
            // matrix element must leave the survival numerator — otherwise the
            // adjoint pays the transpose CSDA weight toll (σ_s^adj/σ_t ≈ 0.77
            // per collision at low E, S falling with E) WITHOUT taking the
            // jump, and roulette kills every long climb (the thin-shield
            // proton collapse: A/F(16 MeV)/A/F(100 MeV) ≈ 2e-4 before this).
            let proton_csd_split = opts.proton_csd
                && is_csd_hadron(particle.particle_type)
                && particle.mode == TransportMode::Adjoint
                && xs.as_multigroup().is_some()
                && material_id != super::mgxs::VOID_MATERIAL;
            let mut forward_nuclear_event = false;
            let mut nuclear_products = 1.0f64;
            // Forward neutrons: the (n,xn) multiplicity, applied to the
            // SCATTERED neutron after the outcome is drawn (see below).
            let fwd_neutron = particle.mode == TransportMode::Forward
                && particle.particle_type == ParticleType::Neutron
                && xs.as_multigroup().is_some();
            let mut fwd_neutron_factor = 1.0f64;
            // Helium takes the same split: its block has no within-group
            // element, so every non-CSDA collision is an ion-table reaction.
            let forward_proton_nuclear = opts.proton_csd
                && is_csd_hadron(particle.particle_type)
                && particle.mode == TransportMode::Forward
                && material_id != super::mgxs::VOID_MATERIAL;
            let survival = if proton_csd_split {
                let csda_el = xs.csda_neighbor_element(group, material_id, particle.mode);
                // The cross channel was banked above with its own expected weight,
                // and this numerator — the non-CSDA same-block rate — is exact.
                let ratio = (sigma_s - csda_el).max(0.0) / sigma_collision.max(1.0e-30);
                Ok(particle.weight * ratio)
            } else if let (true, Some(mg)) = (forward_proton_nuclear, xs.as_multigroup()) {
                // Forward protons: split the collision into NON-nuclear (the
                // within-group elastic and the CSDA neighbour — both carried
                // continuously: angle by CH-MS, energy by the CSD step) and
                // NUCLEAR (everything else in σ_t: a non-elastic reaction that
                // removes the primary). A nuclear collision is taken with
                // probability σ_nuc/σ_t and replaced by products sampled from
                // the production row, production/σ_nuc of them on average (the
                // multiplicities), each at the primary's weight. Non-nuclear
                // collisions leave the weight alone.
                //
                // The clamped same/σ_t it replaces treated the (p,xp) entries
                // as like-particle scatter: the primary was transferred down at
                // σ_nonel × y_p (removal ~1.6x too fast: 300 MeV pencil 0.68
                // surviving 24 g/cm² Al vs ~0.79). The unclamped row/σ_t on
                // every collision was unbiased but drifted the weight on every
                // CSDA collision and blew up the run time.
                let near = mg.proton_near_reactions(group, material_id, particle.mode);
                let self_el =
                    xs.same_block_element_cm1(group, group, material_id, particle.mode) - near[0].1;
                let nb = xs.csda_neighbor_element(group, material_id, particle.mode);
                let sig_nuc = (sigma_collision - self_el - nb).max(0.0);
                let (same, cross) = mg.reactive_macroscopic_cm1(group, material_id, particle.mode);
                let production = (same - self_el - nb).max(0.0) + cross;
                if sig_nuc > 0.0
                    && production > 0.0
                    && rng.gen::<f64>() * sigma_collision.max(1.0e-30) < sig_nuc
                {
                    forward_nuclear_event = true;
                    nuclear_products = (production / sig_nuc).min(50.0);
                    Ok(particle.weight)
                } else {
                    Ok(particle.weight)
                }
            } else if particle.mode == TransportMode::Adjoint
                && particle.particle_type == ParticleType::Neutron
            {
                // Adjoint neutrons: the cross channel was banked above; the same-block numerator is exact
                // and not clamped at 1 ((n,xn) multiplicity can exceed it).
                Ok(particle.weight
                    * (sigma_s / (sigma_collision * adjoint_fine).max(1.0e-30)).max(0.0))
            } else if fwd_neutron {
                // Forward neutrons: the same-block row carries the (n,xn)
                // MULTIPLICITY — ν ≈ 1.2 per collision at 14 MeV in iron, ≈ 2.5
                // per MT5 reaction at 100 MeV — so σ_s/σ_t exceeds 1 and is the
                // expected number of neutrons out. `implicit_capture` clamps it
                // at 1, which deleted every extra neutron: until 2026-12-06 the
                // infinite-iron flux read 0.81 of the operator's own solution
                // below 5 MeV (tests/neutron_transport_consistency.rs) and the
                // scattered field behind 10 cm of iron 0.17–0.5 of PHITS.
                //
                // The factor waits for the outcome: the weight window runs in
                // between, and splitting a ×ν weight at the incident state
                // cloned neutrons that never scattered (100 MeV in infinite
                // iron: MC/operator 1.28, the source group itself 1.07).
                fwd_neutron_factor = (sigma_s / sigma_collision.max(1.0e-30)).max(0.0);
                Ok(particle.weight)
            } else if particle.mode == TransportMode::Adjoint
                && particle.particle_type == ParticleType::Photon
                && xs.as_multigroup().is_some()
                && hot_env().adj_photon_unclamped
            {
                // Adjoint photons: the numerator is the IN-scatter (column) sum,
                // which exceeds σ_t where forward photons pile up — every
                // high-energy photon backscatters into 0.2–0.26 MeV, so in iron
                // the ratio is 1.25 at 0.27 MeV. `implicit_capture` clamps it at
                // 1, which removed that weight at each collision there: a
                // 300 keV photon line behind 10 mm Fe read 0.84 of its forward
                // fold in the groups one Compton scatter below the line, with
                // both directions scattering isotropically (issue #25).
                Ok(particle.weight * (sigma_s / sigma_collision.max(1.0e-30)).max(0.0))
            } else {
                weight::implicit_capture(particle.weight, sigma_s, sigma_collision, particle.mode)
            };
            match survival {
                Ok(new_w) => {
                    // An adjoint hadron collision multiplies the weight by S/σ_coll,
                    // S the in-scatter from every energy above: 4.6 in the lowest
                    // neutron group, hundreds for a slow proton in hydrogen. The
                    // factor is the same at every such collision, so the window goes
                    // with it. Splitting on it made copies that split again at
                    // their next collision, millions deep for a neutron worth 1e-9
                    // of its history.
                    if forced_adj_hadron && particle.weight > 0.0 {
                        let f = new_w / particle.weight;
                        particle.weight_min *= f;
                        if particle.weight_max.is_finite() {
                            particle.weight_max *= f;
                        }
                    }
                    particle.weight = new_w;
                }
                Err(_) => {
                    particle.weight = 0.0;
                    record!(region, TrackEvent::Death);
                    break;
                }
            }
            // Forward neutrons take the window AFTER the scatter (below): a
            // clone made here would carry on with the pre-collision energy and
            // direction, i.e. skip the collision it was weighted for.
            if !fwd_neutron
                && !apply_weight_window(
                    particle,
                    weight_config,
                    &mut secondaries,
                    opts.max_secondaries_emitted,
                    rng,
                    &mut n_vr_splits,
                    &mut n_vr_roulette_kills,
                )
            {
                record!(region, TrackEvent::Death);
                break;
            }

            if particle.mode == TransportMode::Forward && xs.as_multigroup().is_none() {
                if let Some(tables) = stopping {
                    if let Some(local_dep) = try_hadronic_reaction(
                        particle,
                        material_id,
                        tables,
                        sigma_t,
                        &mut secondaries,
                        opts.max_secondaries_emitted,
                        rng,
                    ) {
                        if local_dep > 0.0 {
                            deposit_inelastic_energy(
                                particle, geometry, xs, detectors, region, local_dep,
                            );
                        }
                        record!(region, TrackEvent::Collision);
                        particle.weight = 0.0;
                        record!(region, TrackEvent::Death);
                        break;
                    }
                }
            }

            if particle.mode == TransportMode::Forward {
                score += detectors.score_next_event(particle, geometry, xs);
            } else if source_spectrum.is_none() {
                score += detectors.score_next_event(particle, geometry, xs);
            }

            // Forced conversion (above): the converted secondary is already
            // banked with its expected weight, so the primary's collision is
            // same-block by construction.
            // A reaction that leaves a proton in this group or the neighbour
            // slowing down leads to (`proton_near_reactions`).
            let mut near_reaction = false;
            let near = match xs.as_multigroup() {
                Some(mg) if proton_csd_split || forward_proton_nuclear => {
                    mg.proton_near_reactions(group, material_id, particle.mode)
                }
                _ => [(group, 0.0, 0.0); 2],
            };
            let near_rate = near[0].1 + near[1].1;
            // One of the two, for `at` uniform in [0, near_rate).
            let near_sample = |at: f64, rng: &mut dyn rand::RngCore| {
                let (out_group, _, mean) = near[usize::from(at >= near[0].1)];
                super::mgxs::CollisionSample {
                    kind: CollisionKind::SameBlockScatter,
                    out_group,
                    mu: super::mgxs::sample_mu_with_mean(mean, rng),
                }
            };
            let sample = if forced_adj_conv || forced_fwd_conv {
                let mg = xs.as_multigroup().expect("checked above");
                let mut out_group =
                    mg.sample_same_block_out_group(group, material_id, particle.mode, rng);
                if proton_csd_split {
                    // Conditional-given-not-CSDA within the same block (the cross
                    // channels were already expected-value spawned above).
                    let skip: Vec<usize> = csda_neighbor_group(group, particle.mode)
                        .into_iter()
                        .collect();
                    out_group = mg
                        .sample_same_block_out_group_except(
                            group,
                            &skip,
                            material_id,
                            particle.mode,
                            rng,
                        )
                        // Nothing but CSDA in this group: a no-op.
                        .unwrap_or(group);
                }
                // The block's column is the near reactions, the elastic part of
                // this group's own element, and the rest.
                let at = if near_rate > 0.0 {
                    let left = sigma_s
                        - xs.csda_neighbor_element(group, material_id, particle.mode)
                            .max(0.0);
                    rng.gen::<f64>() * left
                } else {
                    f64::INFINITY
                };
                if at < near_rate {
                    near_reaction = true;
                    near_sample(at, rng)
                } else {
                    if near_rate > 0.0 {
                        let own =
                            xs.same_block_element_cm1(group, group, material_id, particle.mode);
                        let mut skip = vec![group];
                        skip.extend(csda_neighbor_group(group, particle.mode));
                        out_group = if at < near_rate + (own - near[0].1).max(0.0) {
                            group
                        } else {
                            mg.sample_same_block_out_group_except(
                                group,
                                &skip,
                                material_id,
                                particle.mode,
                                rng,
                            )
                            .unwrap_or(group)
                        };
                    }
                    let mu =
                        mg.sample_transfer_mu(group, out_group, material_id, particle.mode, rng);
                    super::mgxs::CollisionSample {
                        kind: CollisionKind::SameBlockScatter,
                        out_group,
                        mu,
                    }
                }
            } else {
                // Electrons: on by default. Other species (the adjoint proton
                // flight also excludes σ_csd) keep the historical branch unless
                // SRTC_P_CSD_BRANCH_FIX=1 — their bands were validated with it.
                let branch_fix = if particle.particle_type == ParticleType::Electron {
                    hot_env().e_csd_branch_fix
                } else {
                    hot_env().p_csd_branch_fix
                };
                let csd_excluded = if branch_fix { sigma_csd } else { 0.0 };
                let mut sample = xs.sample_collision_csd_excluded(
                    group,
                    material_id,
                    particle.mode,
                    csd_excluded,
                    rng,
                );
                if forward_proton_nuclear && !forward_nuclear_event {
                    // Non-nuclear forward proton collision: elastic angle and
                    // CSDA energy are both carried continuously — a no-op here.
                    sample = super::mgxs::CollisionSample {
                        kind: CollisionKind::SameBlockScatter,
                        out_group: group,
                        mu: 1.0,
                    };
                } else if forward_proton_nuclear && forward_nuclear_event {
                    // Nuclear: draw a product from what is left without the
                    // elements (self, CSDA neighbour) the split already took.
                    let mg = xs.as_multigroup().expect("multigroup proton split");
                    let mode = particle.mode;
                    let skip: Vec<usize> = std::iter::once(group)
                        .chain(csda_neighbor_group(group, mode))
                        .collect();
                    let (same, cross) = mg.reactive_macroscopic_cm1(group, material_id, mode);
                    let carried: f64 = skip
                        .iter()
                        .map(|&to| xs.same_block_element_cm1(group, to, material_id, mode))
                        .sum();
                    let same = (same - carried).max(0.0);
                    let draw = |rng: &mut dyn rand::RngCore| {
                        let at = rng.gen::<f64>() * (near_rate + same + cross);
                        if at < near_rate {
                            return Some((near_sample(at, rng), true));
                        }
                        let (kind, out_group) = if at < near_rate + same {
                            mg.sample_same_block_out_group_except(
                                group,
                                &skip,
                                material_id,
                                mode,
                                rng,
                            )
                            .map(|to| (CollisionKind::SameBlockScatter, to))
                        } else {
                            mg.sample_cross_out_group(group, material_id, mode, rng)
                                .map(|to| (CollisionKind::CrossSpeciesProduction, to))
                        }?;
                        let mu = mg.sample_transfer_mu(group, out_group, material_id, mode, rng);
                        let out = super::mgxs::CollisionSample {
                            kind,
                            out_group,
                            mu,
                        };
                        Some((out, false))
                    };
                    // As many products as the reaction makes on average, each
                    // drawn on its own at the primary's weight. One product
                    // carrying all of that weight put up to 50 copies of the
                    // same proton in one history (single 30 MeV histories
                    // depositing 8 times their energy, issue #118). The history
                    // goes on as the first; the rest are banked.
                    let n_products = (nuclear_products + rng.gen::<f64>()) as usize;
                    for _ in 1..n_products {
                        let Some((extra, _)) = draw(rng) else {
                            break;
                        };
                        let species = species_of_group(mg.matrices_ref(), extra.out_group);
                        // Neutrons switched off: they leave with their energy.
                        if species == ParticleType::Neutron && !mg.neutrons_live() {
                            continue;
                        }
                        let azimuth = rng.gen::<f64>() * std::f64::consts::TAU;
                        let mut energy = xs.energy_of_group(extra.out_group);
                        if species == particle.particle_type {
                            energy = energy.min(particle.energy);
                        }
                        enqueue_cross_species_secondary(
                            &mut secondaries,
                            particle,
                            particle.position,
                            rotate_direction(particle.direction, extra.mu, azimuth),
                            energy,
                            species,
                            particle.weight,
                            opts.max_secondaries_emitted,
                        );
                    }
                    if let Some((first, near)) = draw(rng) {
                        sample = first;
                        near_reaction = near;
                    }
                    // Light ions: the reaction's z ≥ 3 slow remnants have no
                    // block; their kinetic energy is deposited here, at the
                    // pre-reaction weight (one reaction per nuclear event).
                    deposit_light_ion_local_nuclear(
                        particle,
                        geometry,
                        xs,
                        detectors,
                        region,
                        group,
                        material_id,
                    );
                    if n_products == 0 {
                        particle.weight = 0.0;
                    }
                }
                sample
            };
            // Electron CSD operator split: the continuous step carries the CSDA
            // neighbour element, so a collision must not apply it again. The
            // flight rate and the same/cross branch already exclude it; the
            // same-block outcome did not, and drew it at
            // σ_csda/(σ_other + σ_csda) per collision — a group jump (3–6% of
            // the energy) on top of the full continuous loss. Below the CH-MS
            // range that shortened the track of a 98 keV electron in silicon
            // to 0.85–0.88 of what the energy it deposited implies (issue #26).
            // Redraw from the other same-block elements, as the proton split does.
            let mut sample = sample;
            let reject_mode = hot_env().e_csda_reject;
            if particle.particle_type == ParticleType::Electron
                && sigma_csd > 0.0
                && (reject_mode == 2
                    || (reject_mode == 1 && particle.mode == TransportMode::Forward))
                && matches!(sample.kind, CollisionKind::SameBlockScatter)
            {
                if let (Some(mg), Some(neighbor)) = (
                    xs.as_multigroup(),
                    csda_neighbor_group(group, particle.mode),
                ) {
                    if sample.out_group == neighbor {
                        let mut out_group = neighbor;
                        for _ in 0..128 {
                            out_group = mg.sample_same_block_out_group(
                                group,
                                material_id,
                                particle.mode,
                                rng,
                            );
                            if out_group != neighbor {
                                break;
                            }
                        }
                        if out_group == neighbor {
                            out_group = group; // pure-CSDA group: a no-op elastic
                        }
                        sample.out_group = out_group;
                        sample.mu = mg.sample_transfer_mu(
                            group,
                            out_group,
                            material_id,
                            particle.mode,
                            rng,
                        );
                    }
                }
            }
            // Phase 5 (SRTC_E_DISCRETE_BREMS), non-CH-MS adjoint electrons under
            // forced conversion: the transposed discrete-brems up-jump. The
            // forward matrix-path fork now decrements the primary (below), so
            // the adjoint primary must gain by the transposed kernel: with
            // P = col/σ_coll override the same-block continuation with a jump
            // to the column-sampled origin (weight-neutral); otherwise carry
            // the row/col rate asymmetry as the survival reweight
            // (1 − row/σ)/(1 − p) — the toy-proven recipe. The conversion
            // secondary was already spawned with its expected weight above, so
            // overriding the same-block draw is clean.
            if hot_env().e_discrete_brems
                && hot_env().adj_forced_conv
                && particle.mode == TransportMode::Adjoint
                && particle.particle_type == ParticleType::Electron
                && sigma_collision > 0.0
            {
                let col = xs.electron_brems_col_rate_cm1(group, material_id);
                let row = xs.electron_brems_row_rate_cm1(group, material_id);
                let p = (col / sigma_collision).min(0.9);
                let mut jumped = false;
                if p > 0.0 && rng.gen::<f64>() < p {
                    if let Some(origin) = xs.sample_brems_origin(group, material_id, rng) {
                        // SameBlockScatter with μ = 1 reuses the existing
                        // adjoint clamp (energy_of_group(origin).max(E)) and
                        // leaves the direction unchanged — the fork preserves
                        // direction.
                        sample = super::mgxs::CollisionSample {
                            kind: CollisionKind::SameBlockScatter,
                            out_group: origin,
                            mu: 1.0,
                        };
                        jumped = true;
                    }
                }
                if !jumped {
                    let surv =
                        ((1.0 - (row / sigma_collision).min(0.9)) / (1.0 - p)).clamp(0.0, 4.0);
                    particle.weight *= surv;
                }
            }
            let e_before_collision = particle.energy;
            // Phase 5: energy handed to a secondary at a discrete fork — excluded
            // from the local inelastic deposit (the secondary carries it away).
            let mut carried_off_mev = 0.0;
            let phi = rng.gen::<f64>() * std::f64::consts::TAU;
            let out_dir = rotate_direction(particle.direction, sample.mu, phi);

            // ── Deterministic cross-species branching (SRTC_ADJ_CONV_SPLIT=k) ──
            //
            // The adjoint cross-species conversion is normally SAMPLED with
            // P = cross/(same+cross), and it consumes the primary. For the
            // (Photon, Electron) brems pass that is ruinous: a photon born at the
            // detector only scores if it converts to an electron and reaches an
            // electron source, almost none do, and the survivors carry the whole
            // estimate. Measured over 20 000 histories the pass had an effective
            // sample size of 1.4–7.7 — one to eight histories deciding the answer
            // at every depth, which is why it moved 4.2× for 4× the histories.
            //
            // With this on, every collision does BOTH: `k` conversion daughters
            // each carrying w·P_cross·boost/k, and the primary continues in-block
            // with w·(1−P_cross) instead of being killed with probability P_cross.
            // The expectation is unchanged — E[converted weight] was
            // P_cross · w·boost and is now the same sum, deterministically — so
            // this trades sampling variance for cost, which is what splitting is
            // for. Adjoint only; the forward path already forks rather than
            // choosing, and its Compton boost assumes exclusive selection.
            let conv_split = hot_env().adj_conv_split;
            let mut split_did_convert = false;
            if conv_split > 0 && particle.mode == TransportMode::Adjoint {
                if let Some(mg) = xs.as_multigroup() {
                    let (same, cross) =
                        mg.reactive_macroscopic_cm1(group, material_id, particle.mode);
                    let denom = same + cross;
                    if cross > 0.0 && denom > 0.0 {
                        let p_cross = cross / denom;
                        // The sampled path's `adj_conv_boost` must NOT be reused
                        // here, and getting that wrong is a 32× error. That boost
                        // is (same+cross)/min(same, σ_coll), calibrated for
                        // "convert once, then the primary dies": it is paid at
                        // most once per history. Under deterministic branching
                        // the primary survives every collision and would be paid
                        // it at each one, compounding. Measured: with the boost
                        // reused, the 1 mm photon pass reads 2.02e8 against the
                        // sampled path's 6.20e6; with the boost off the two agree
                        // (1.17e7 vs 1.45e7, inside their error bars).
                        //
                        // The factor this path needs follows from the rate it has
                        // to reproduce. Collisions occur at σ_coll per cm and each
                        // now emits w·P_cross·f, so the converted weight per cm is
                        // σ_coll·w·cross/(same+cross)·f. The transposed kernel
                        // rate is `cross`, so f = (same+cross)/σ_coll.
                        let boost = (denom / sigma_collision.max(1.0e-30)).clamp(0.0, 1.0e3);
                        let k = conv_split.max(1);
                        let w_each = particle.weight * p_cross * boost / k as f64;
                        if w_each > 0.0 {
                            for _ in 0..k {
                                // Each daughter samples its own out-group, so the
                                // split also averages over the transfer kernel
                                // rather than betting the estimate on one draw.
                                let Some(og) = mg.sample_cross_out_group(
                                    group,
                                    material_id,
                                    particle.mode,
                                    rng,
                                ) else {
                                    continue;
                                };
                                let sec_kind = species_of_group(mg.matrices_ref(), og);
                                let mu_c = mg.sample_transfer_mu(
                                    group,
                                    og,
                                    material_id,
                                    particle.mode,
                                    rng,
                                );
                                let dir_c = rotate_direction(
                                    particle.direction,
                                    mu_c,
                                    rng.gen::<f64>() * std::f64::consts::TAU,
                                );
                                match (particle.particle_type, sec_kind) {
                                    (ParticleType::Electron, ParticleType::Photon) => {
                                        ADJ_CONV_E_TO_G.fetch_add(1, AtomicOrdering::Relaxed);
                                    }
                                    (ParticleType::Photon, ParticleType::Electron) => {
                                        ADJ_CONV_G_TO_E.fetch_add(1, AtomicOrdering::Relaxed);
                                    }
                                    _ => {}
                                }
                                enqueue_cross_species_secondary(
                                    &mut secondaries,
                                    particle,
                                    particle.position,
                                    dir_c,
                                    xs.energy_of_group(og),
                                    sec_kind,
                                    w_each,
                                    opts.max_secondaries_emitted,
                                );
                            }
                            // The primary keeps only the non-converting share and
                            // always continues in-block below.
                            particle.weight *= 1.0 - p_cross;
                            split_did_convert = true;
                        }
                    }
                }
            }
            if particle.mode == TransportMode::Adjoint
                && particle.particle_type == ParticleType::Neutron
                && matches!(sample.kind, CollisionKind::SameBlockScatter)
            {
                if let Some(mg) = xs.as_multigroup() {
                    let (factor, position) =
                        mg.sample_adjoint_neutron_arrival(sample.out_group, material_id, rng);
                    particle.weight *= factor;
                    particle.group_position = Some(position);
                }
            }
            // With the branch handled deterministically, a sampled cross-species
            // outcome must not fire as well or the channel is counted twice.
            let sample = if split_did_convert
                && matches!(sample.kind, CollisionKind::CrossSpeciesProduction)
            {
                crate::mc3d::mgxs::CollisionSample {
                    kind: CollisionKind::SameBlockScatter,
                    out_group: xs
                        .as_multigroup()
                        .map(|mg| {
                            mg.sample_same_block_out_group(group, material_id, particle.mode, rng)
                        })
                        .unwrap_or(sample.out_group),
                    mu: sample.mu,
                }
            } else {
                sample
            };
            if fwd_neutron {
                // Local deposit, at the weight that ARRIVED at the collision:
                // the material's kerma less what the transported charged
                // products carry. The neutron's own E − E′ is the recoil for
                // elastic scattering, but in a non-elastic reaction it leaves
                // with the protons, photons and extra neutrons — which are
                // banked and deposit it themselves — or goes into binding
                // energy. Depositing it here read 10–14× Geant4 in a thin
                // silicon layer (issue #32).
                if let Some(mg) = xs.as_multigroup() {
                    let kerma = stopping.and_then(|tables| {
                        let mat = MaterialKind::from_id(material_id as u16).ok()?;
                        tables.neutron_kerma(mat, particle.energy)
                    });
                    let local =
                        mg.neutron_collision_local_mev(group, material_id, sigma_collision, kerma);
                    deposit_inelastic_energy(particle, geometry, xs, detectors, region, local);
                }
                particle.weight *= fwd_neutron_factor;
            }

            match sample.kind {
                CollisionKind::SameBlockScatter => {
                    // Within-block scatter: species is conserved. Do NOT call
                    // species_of_group here — all hadron groups map to Proton,
                    // which would silently relabel a neutron.
                    //
                    // Adjoint upper-energy boundary: the highest-energy hadron group
                    // (hadron_base) has no adjoint exit paths — the only available
                    // scatter is elastic within-group (zero energy change, direction
                    // change only).  This creates an infinite random-walk at constant
                    // energy until the particle exits geometrically, giving a
                    // thickness-independent dose floor for thick shields.  Kill the
                    // particle here instead: it has "escaped" the top of the
                    // trackable energy range, equivalent to an absorptive upper
                    // boundary condition.  For thin shields the top group is only
                    // reached after the particle has long since exited ballistically,
                    // so this path is never triggered there.
                    // Same absorptive upper boundary for the top NEUTRON group:
                    // an adjoint neutron at neutron_base() has no upscatter exit
                    // either and would random-walk at constant energy.
                    // Likewise the top alpha / ³He group.
                    let at_top_hadron_in_adjoint = particle.mode == TransportMode::Adjoint
                        && sample.out_group == group
                        && xs
                            .as_multigroup()
                            .map(|mg| {
                                let m = mg.matrices_ref();
                                group == m.hadron_base()
                                    || (m.n_n() > 0 && group == m.neutron_base())
                                    || (m.n_alpha() > 0 && group == m.alpha_base())
                                    || (m.n_he3() > 0 && group == m.he3_base())
                                    || (m.n_deuteron() > 0 && group == m.deuteron_base())
                                    || (m.n_triton() > 0 && group == m.triton_base())
                            })
                            .unwrap_or(false);
                    if at_top_hadron_in_adjoint {
                        particle.weight = 0.0;
                    } else {
                        // CH-MS forward-peaking (protons issue #2b; electrons here): all
                        // angle comes from the per-step Highland soft deflection, so the
                        // matrix scatter is energy-only — skip the (isotropic within-group
                        // / Legendre downscatter) direction change that otherwise makes
                        // forward-peaked charged particles diffuse. For electrons the
                        // isotropic within-group scatter (`mgxs.rs` from==to) over-produces
                        // backscatter (η≈0.46 vs physical ~0.05–0.10); neutralising it and
                        // letting `apply_soft_msc` carry the angle drops η toward physical.
                        // Other species keep the matrix direction change.
                        let forward_peaking = (opts.proton_chms
                            && is_csd_hadron(particle.particle_type))
                            || (opts.electron_chms
                                && particle.particle_type == ParticleType::Electron);
                        // A nuclear reaction that leaves a proton in another group
                        // is not slowing down: the proton leaves at the angle the
                        // library stores for that transfer (issue #44).
                        let nuclear_transfer = is_csd_hadron(particle.particle_type)
                            && (near_reaction
                                || sample.out_group != group
                                    && Some(sample.out_group)
                                        != csda_neighbor_group(group, particle.mode));
                        if !forward_peaking || nuclear_transfer {
                            particle.direction = out_dir;
                        }
                        // An elastic *within-group* scatter (out_group == group) is
                        // direction-only ("zero energy change" — see the note above);
                        // resetting the energy to the group-representative value would
                        // discard the sub-group continuous energy the operator-split
                        // electron CSD accumulated this step, so the electron would
                        // lose only ~one group per scatter instead of S·ρ·path and
                        // over-range ~3×. On a real group change (out_group != group)
                        // move to the new group, but clamp toward the CSD-drifted
                        // energy so the matrix snap can never *reverse* the continuous
                        // loss/gain: forward energy may only fall, adjoint only rise
                        // (energy_of_group returns a group-representative that can sit
                        // on the wrong side of the drifted value). No-op for species
                        // without continuous CSD (protons/photons/neutrons), whose
                        // energy already equals energy_of_group(group).
                        //
                        // Under proton continuous dE/dx (issue #2) the group-jump
                        // downscatter IS the CSDA — it is now carried continuously by
                        // apply_proton_mg_csd, so skip the discrete energy snap (its rate
                        // is already subtracted from the free flight) to avoid
                        // double-counting; the residual same-block scatter is angle-only.
                        // Only the CSDA neighbour draw is the slowing-down jump the
                        // continuous step already carries. Any other out-group is a
                        // real nuclear transfer — the (p,xp) secondaries a
                        // non-elastic reaction leaves — and must change the energy.
                        // Skipping every proton out-group kept the primary at full
                        // energy through nuclear reactions, which (with non-elastic
                        // stored as "survive one group down") left multigroup
                        // protons with no nuclear removal at all.
                        let proton_continuous_csd = opts.proton_csd
                            && is_csd_hadron(particle.particle_type)
                            && !near_reaction
                            && Some(sample.out_group) == csda_neighbor_group(group, particle.mode);
                        if sample.out_group != group && !proton_continuous_csd {
                            let g_e = xs.energy_of_group(sample.out_group);
                            let e_prev = particle.energy;
                            let nuclear_proton_transfer =
                                opts.proton_csd && is_csd_hadron(particle.particle_type);
                            particle.energy = match particle.mode {
                                TransportMode::Forward => g_e.min(particle.energy),
                                TransportMode::Adjoint => {
                                    if hot_env().adj_fork_clamp {
                                        g_e.max(particle.energy)
                                    } else {
                                        g_e // diagnostic: pre-clamp behavior
                                    }
                                }
                            };
                            // The energy a nuclear transfer removes leaves with the
                            // reaction's other products (sampled separately as
                            // p→n / p→γ production), not as local deposit.
                            if nuclear_proton_transfer && particle.mode == TransportMode::Forward {
                                carried_off_mev = (e_prev - particle.energy).max(0.0);
                            }
                            // Phase 3b PROBE (env-gated OFF): γ-leg lattice measure.
                            // The adjoint photon climbs the ilog lattice by sampling
                            // transposed Compton elements as probabilities — the toy's
                            // Channel-B structure, whose law requires the E_birth/E_arr
                            // stay-weight (per-jump e_prev/e_new telescopes to it).
                            // Candidate for the ~2× hot deep-electron residual.
                            // SRTC_ADJ_G_MEASURE=1 enables.
                            if particle.mode == TransportMode::Adjoint
                                && particle.particle_type == ParticleType::Photon
                                && particle.energy > 0.0
                                && e_prev > 0.0
                                && hot_env().adj_g_measure
                            {
                                let f = (e_prev / particle.energy).clamp(1.0e-6, 1.0);
                                particle.weight *= f;
                                particle.weight_min *= f;
                                if particle.weight_max.is_finite() {
                                    particle.weight_max *= f;
                                }
                            }
                        }
                    }
                }
                CollisionKind::CrossSpeciesProduction => {
                    let sec_kind = xs
                        .as_multigroup()
                        .map(|mg| species_of_group(mg.matrices_ref(), sample.out_group))
                        .unwrap_or(particle.particle_type);
                    if particle.mode == TransportMode::Forward {
                        if let Some(mg) = xs.as_multigroup() {
                            let (same, cross) =
                                mg.reactive_macroscopic_cm1(group, material_id, particle.mode);
                            // Photon→electron here is ONLY the SRTC_FWD_FORCED_CONV=0
                            // diagnostic: by default the forced conversion banks the
                            // electron before capture and the photon never samples
                            // the cross block. This legacy fork boosts the electron
                            // by (same+cross)/cross so its expectation is the
                            // post-capture weight w·same/σ_t — Compton's rate. That is
                            // right only where Compton dominates the γ→e row (cross ≈
                            // same); photo-electrons and pair leptons are drawn from
                            // the row at that rate too, i.e. under-weighted by
                            // σ_C/cross (0.019 / 0.56 / 0.33 in W at 0.1 / 1 / 6 MeV).
                            //
                            // Bremsstrahlung (electron→photon): exclusive event. Dominant
                            // same-block scatter is elastic/inelastic (different physics),
                            // so P_MC(brem selected) already equals the physical brem rate.
                            // No boost needed: w_γ = particle.weight, so:
                            //   E[brem per collision] = P(brem) × particle.weight  ✓
                            // Boosting here gives w_γ × 100, overcounting by 100×.
                            let w_secondary = if cross > 0.0 {
                                match (particle.particle_type, sec_kind) {
                                    (ParticleType::Photon, ParticleType::Electron) => {
                                        particle.weight * (same + cross) / cross
                                    }
                                    // A forward neutron forks: it scatters on
                                    // every collision (weight w₀·same/σ_c, set
                                    // above) and the cross channel fires with
                                    // probability cross/(same+cross), so its
                                    // product needs w₀·(same+cross)/σ_c for an
                                    // expectation of w₀·cross/σ_c. It carried
                                    // the neutron's own weight: n→γ and n→p
                                    // read same/(same+cross) of the operator
                                    // (0.63–0.72 for photons in iron).
                                    (ParticleType::Neutron, _) if fwd_neutron && same > 0.0 => {
                                        particle.weight * (same + cross) / same
                                    }
                                    _ => particle.weight,
                                }
                            } else {
                                0.0
                            };
                            // Bremsstrahlung leaves at the Tsai angle about the
                            // electron; the e→γ block's own angle is isotropic.
                            let out_dir = if particle.particle_type == ParticleType::Electron
                                && sec_kind == ParticleType::Photon
                                && super::brems_angle::tsai_on()
                            {
                                rotate_direction(
                                    particle.direction,
                                    super::brems_angle::sample_cos_theta(particle.energy, rng),
                                    rng.gen::<f64>() * std::f64::consts::TAU,
                                )
                            } else {
                                out_dir
                            };
                            // Neutrons switched off (the forward leg of an
                            // adjoint run): they leave with their energy.
                            let banked = sec_kind != ParticleType::Neutron || mg.neutrons_live();
                            if w_secondary > 0.0 && banked {
                                enqueue_cross_species_secondary(
                                    &mut secondaries,
                                    particle,
                                    particle.position,
                                    out_dir,
                                    xs.energy_of_group(sample.out_group),
                                    sec_kind,
                                    w_secondary,
                                    opts.max_secondaries_emitted,
                                );
                            }
                            // Phase 5 (SRTC_E_DISCRETE_BREMS): the brems fork is
                            // energy-conserving — the primary loses exactly the
                            // emitted photon's energy and keeps its direction
                            // (deflection is O(m/E)); no same-block resample.
                            // Mirrors the CH-MS fork path, which already does
                            // this decrement.
                            if opts.proton_csd && is_csd_hadron(particle.particle_type) {
                                // A proton (or helium) non-elastic reaction that produced this
                                // neutron/photon CONSUMES the primary: the secondary
                                // (weighted by the row/σ_t survival above) replaces
                                // it. Forking it while the primary carried on was
                                // the absorption bookkeeping of photon→electron, and
                                // for protons double-counted the reaction.
                                carried_off_mev = particle.energy;
                                particle.weight = 0.0;
                            } else if hot_env().e_discrete_brems
                                && particle.particle_type == ParticleType::Electron
                                && sec_kind == ParticleType::Photon
                            {
                                let k = xs.energy_of_group(sample.out_group).min(particle.energy);
                                carried_off_mev = k;
                                particle.energy -= k;
                                if particle.energy <= cuts_electron_min() {
                                    particle.weight = 0.0;
                                }
                            } else {
                                let eg = mg.sample_same_block_out_group(
                                    group,
                                    material_id,
                                    particle.mode,
                                    rng,
                                );
                                let phi_e = rng.gen::<f64>() * std::f64::consts::TAU;
                                let mu_e = mg.sample_transfer_mu(
                                    group,
                                    eg,
                                    material_id,
                                    particle.mode,
                                    rng,
                                );
                                particle.direction =
                                    rotate_direction(particle.direction, mu_e, phi_e);
                                // Clamp like the same-block scatter path: the group
                                // representative can sit ABOVE the CSD-drifted
                                // continuous energy, and an unclamped reset lets the
                                // primary regain energy at every production fork —
                                // the end-of-range hard-tail source (primaries
                                // arriving past 5 mm with >3 MeV, kinematically
                                // impossible under CSD; the >3 MeV exit-γ excess was
                                // 1.6–1.7× G4, material-independently).
                                particle.energy = match particle.mode {
                                    TransportMode::Forward => {
                                        xs.energy_of_group(eg).min(particle.energy)
                                    }
                                    TransportMode::Adjoint => {
                                        if hot_env().adj_fork_clamp {
                                            xs.energy_of_group(eg).max(particle.energy)
                                        } else {
                                            xs.energy_of_group(eg) // diagnostic
                                        }
                                    }
                                };
                                // Primary continues in the same block: species is
                                // conserved. species_of_group returns Proton for all
                                // hadron groups, so do not call it here.
                            }
                        } else {
                            enqueue_cross_species_secondary(
                                &mut secondaries,
                                particle,
                                particle.position,
                                out_dir,
                                xs.energy_of_group(sample.out_group),
                                sec_kind,
                                particle.weight,
                                opts.max_secondaries_emitted,
                            );
                        }
                    } else {
                        // Adjoint cross-species is a conversion, not a fork: the adjoint
                        // primary is consumed and a single secondary of the coupled species
                        // is born. (Forward bremsstrahlung e→e'+γ transposes to adjoint
                        // photon→electron; forward Compton γ→γ'+e transposes to adjoint
                        // electron→photon.) Kill the primary.
                        //
                        // Rate restoration (Phase 3, docs/ADJOINT_FIX_STRATEGY.md): the
                        // conversion must carry the transposed-kernel rate `cross` [1/cm].
                        // It is selected once per matrix collision (rate σ_coll = σ_t −
                        // σ_CSD) with P = cross/(same+cross), after an implicit-capture
                        // factor min(same/σ_coll, 1) — so the per-cm expectation is
                        // min(same, σ_coll)·cross/(same+cross) instead of `cross`. Boost
                        // the converted weight by (same+cross)/min(same, σ_coll) to
                        // restore it. For CSD-split electrons (same ≫ σ_coll) this is
                        // ≈5× in Al — the deep-electron brems-chain starvation measured
                        // by `adjoint_electron_conversion_rate_diagnostic`; for photons
                        // it is ≈1. SRTC_ADJ_CONV_BOOST=0 disables (diagnostic).
                        let boost = if hot_env().adj_conv_boost {
                            xs.as_multigroup()
                                .map(|mg| {
                                    let (same, cross) = mg.reactive_macroscopic_cm1(
                                        group,
                                        material_id,
                                        particle.mode,
                                    );
                                    let denom = same.min(sigma_collision).max(1.0e-30);
                                    ((same + cross) / denom).clamp(1.0, 1.0e3)
                                })
                                .unwrap_or(1.0)
                        } else {
                            1.0
                        };
                        match (particle.particle_type, sec_kind) {
                            (ParticleType::Electron, ParticleType::Photon) => {
                                ADJ_CONV_E_TO_G.fetch_add(1, AtomicOrdering::Relaxed);
                            }
                            (ParticleType::Photon, ParticleType::Electron) => {
                                ADJ_CONV_G_TO_E.fetch_add(1, AtomicOrdering::Relaxed);
                            }
                            _ => {}
                        }
                        let e_out = xs.energy_of_group(sample.out_group);
                        enqueue_cross_species_secondary(
                            &mut secondaries,
                            particle,
                            particle.position,
                            out_dir,
                            e_out,
                            sec_kind,
                            particle.weight * boost,
                            opts.max_secondaries_emitted,
                        );
                        particle.weight = 0.0;
                    }
                }
            }

            let inelastic_mev = (e_before_collision - particle.energy - carried_off_mev).max(0.0);
            if inelastic_mev > 0.0 && !photon_energy_carried && !fwd_neutron {
                deposit_inelastic_energy(particle, geometry, xs, detectors, region, inelastic_mev);
            }

            record!(region, TrackEvent::Collision);
            if fwd_neutron
                && particle.weight > 0.0
                && !apply_weight_window(
                    particle,
                    weight_config,
                    &mut secondaries,
                    opts.max_secondaries_emitted,
                    rng,
                    &mut n_vr_splits,
                    &mut n_vr_roulette_kills,
                )
            {
                record!(region, TrackEvent::Death);
                break;
            }
        }
    }

    TrackResult {
        waypoints,
        secondaries,
        score,
        mode: particle.mode,
        n_vr_roulette_kills,
        n_vr_splits,
        born_outside_geometry: false,
    }
}

/// Initialise per-particle weight-window bounds from birth weight when unset.
fn ensure_weight_window_bounds(
    particle: &mut Particle,
    weight_config: &super::config::WeightConfig,
) {
    if particle.weight_max.is_finite() {
        return;
    }
    let target = particle.weight_birth.max(super::EPSILON);
    particle.weight_min = weight_config.roulette_threshold(target);
    particle.weight_max = weight_config.split_threshold(target);
}

/// Range roulette of a forward electron that cannot leave an unscored region
/// (`super::importance`; `safety` is a fresh safety distance when the caller
/// has one). `None`: the game does not apply here. `Some(true)`: survived at
/// `w/p`, with its weight window restarted at the new weight (else the first
/// window check would split it straight back). `Some(false)`: killed.
#[allow(clippy::too_many_arguments)]
fn electron_range_roulette(
    particle: &mut Particle,
    geometry: &Geometry,
    xs: &dyn CrossSections,
    stopping: Option<&XsDatabase>,
    detectors: &DetectorBank,
    region: usize,
    safety: Option<f64>,
    weight_config: &super::config::WeightConfig,
    rng: &mut impl Rng,
) -> Option<bool> {
    let p = super::importance::confined_electron_survival(
        particle, geometry, xs, stopping, detectors, region, safety,
    )?;
    if rng.gen::<f64>() < p {
        particle.weight /= p;
        particle.weight_birth = particle.weight;
        particle.weight_max = f64::INFINITY;
        ensure_weight_window_bounds(particle, weight_config);
        Some(true)
    } else {
        particle.weight = 0.0;
        Some(false)
    }
}

/// Clone the primary at the current phase-space point for a split daughter.
fn split_daughter(parent: &Particle, weight: f64) -> Particle {
    let mut p = parent.clone();
    p.weight = weight;
    p
}

/// Apply roulette / split / kill from a [`WeightAdjustment`], enqueueing daughters.
fn apply_weight_adjustment(
    particle: &mut Particle,
    adj: WeightAdjustment,
    secondaries: &mut Vec<Particle>,
    max_secondaries: usize,
    n_splits: &mut u32,
    n_roulette_kills: &mut u32,
) -> bool {
    match adj {
        WeightAdjustment::Killed => {
            *n_roulette_kills += 1;
            particle.weight = 0.0;
            false
        }
        WeightAdjustment::Continue { new_weight } => {
            particle.weight = new_weight;
            true
        }
        WeightAdjustment::Split {
            n_daughters,
            daughter_weight,
        } => {
            particle.weight = daughter_weight;
            if n_daughters > 1 {
                *n_splits += 1;
                for _ in 1..n_daughters {
                    if super::limits::secondary_cap_reached(secondaries.len(), max_secondaries) {
                        break;
                    }
                    secondaries.push(split_daughter(particle, daughter_weight));
                }
            }
            true
        }
    }
}

/// How many times more often than nature an adjoint electron forks a photon.
///
/// An electron that reached the detector was often made by a photon. Followed
/// backwards it has to fork that photon within its own short range, which
/// happens to about one in a hundred, so a few histories carried the whole
/// photon-borne dose (issue #114). Here the rate is raised to one expected fork
/// per range and each photon carries the correspondingly smaller weight. The
/// electron itself is untouched by a fork, so the mean does not depend on this
/// factor, whatever it is computed from.
///
/// Only first-generation electrons: one that itself came from a photon would
/// multiply the photons at every generation. `SRTC_ADJ_FORK_BOOST=0` gives the
/// natural rate (diagnostic).
fn adjoint_fork_boost(
    particle: &Particle,
    stopping: Option<&XsDatabase>,
    material_id: usize,
    cross_cm1: f64,
) -> f64 {
    if particle.mode != TransportMode::Adjoint
        || particle.particle_type != ParticleType::Electron
        || particle.crossed_species
        || !hot_env().adj_fork_boost
        || cross_cm1 <= 0.0
    {
        return 1.0;
    }
    let range_cm = stopping
        .zip(MaterialKind::from_id(material_id as u16).ok())
        .and_then(|(t, m)| {
            t.csda_range_g_cm2(ParticleType::Electron, m, particle.energy)
                .map(|r| r / m.density_g_cm3())
        })
        .unwrap_or(0.0);
    if range_cm > 0.0 {
        (1.0 / (cross_cm1 * range_cm)).clamp(1.0, 1.0e3)
    } else {
        1.0
    }
}

/// Birth roulette for a forced e↔γ conversion daughter of weight `w`
/// (`SRTC_CONV_DAUGHTER_ROULETTE`, see the flag): below `k · parent_weight_min`
/// it survives with probability `w / survival` at `survival =
/// ww_survival_multiplier · k · parent_weight_min` — the converting particle's
/// own roulette (`apply_weight_window`), so the daughter joins the history's
/// weight scale instead of opening a window at its own birth weight. Unbiased:
/// E[w′] = w. Returns the weight to bank, or `None` if rouletted away.
fn conv_daughter_birth_roulette(
    w: f64,
    parent_weight_min: f64,
    enabled: bool,
    weight_config: &super::config::WeightConfig,
    rng: &mut impl Rng,
) -> Option<f64> {
    if !enabled {
        return Some(w);
    }
    let floor = hot_env().conv_daughter_roulette * parent_weight_min;
    if !(floor > 0.0 && floor.is_finite()) || w >= floor {
        return Some(w);
    }
    let survival = weight_config.ww_survival_multiplier.max(1.0) * floor;
    match weight::russian_roulette(w, floor, survival, rng) {
        WeightAdjustment::Continue { new_weight } => Some(new_weight),
        _ => None,
    }
}

/// Weight-window Russian roulette (E1) and splitting (E2) after weight updates.
fn apply_weight_window(
    particle: &mut Particle,
    weight_config: &super::config::WeightConfig,
    secondaries: &mut Vec<Particle>,
    max_secondaries: usize,
    rng: &mut impl Rng,
    n_splits: &mut u32,
    n_roulette_kills: &mut u32,
) -> bool {
    if particle.weight_max.is_finite() && particle.weight > particle.weight_max {
        let adj = weight::splitting(
            particle.weight,
            particle.weight_max,
            particle.weight_birth.max(super::EPSILON),
        );
        if !apply_weight_adjustment(
            particle,
            adj,
            secondaries,
            max_secondaries,
            n_splits,
            n_roulette_kills,
        ) {
            return false;
        }
    }
    if particle.weight_min > 0.0 && particle.weight < particle.weight_min {
        let survival = weight_config.ww_survival_multiplier * particle.weight_min;
        let adj = weight::russian_roulette(particle.weight, particle.weight_min, survival, rng);
        if !apply_weight_adjustment(
            particle,
            adj,
            secondaries,
            max_secondaries,
            n_splits,
            n_roulette_kills,
        ) {
            return false;
        }
    }
    true
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum EnergyLossStepKind {
    Boundary,
    Collision,
}

/// CSDA removal rate [cm⁻¹] for a charged particle in multigroup mode.
///
/// Returns S(E_g) × ρ / ΔE_g where S is the NIST stopping power [MeV cm²/g],
/// ρ is the material density [g/cm³], and ΔE_g = E_g − E_{g+1} is the group
/// energy width. Used for CSD operator splitting: σ_collision = σ_t − σ_csd.
/// The CSDA neighbour group for `group` in `mode` (forward: one group down in
/// energy; adjoint: one group up), or `None` at the top-of-block edge.
fn csda_neighbor_group(group: usize, mode: TransportMode) -> Option<usize> {
    match mode {
        TransportMode::Forward => Some(group + 1),
        TransportMode::Adjoint => group.checked_sub(1),
    }
}

fn mg_csd_cm1(
    particle_type: ParticleType,
    xs: &dyn super::mgxs::CrossSections,
    stopping: Option<&XsDatabase>,
    material_id: usize,
    group: usize,
    energy: f64,
) -> f64 {
    if xs.as_multigroup().is_none() {
        return 0.0;
    }
    if material_id == super::mgxs::VOID_MATERIAL {
        return 0.0;
    }
    let Some(tables) = stopping else { return 0.0 };
    let Ok(material) = MaterialKind::from_id(material_id as u16) else {
        return 0.0;
    };
    let e_g = xs.energy_of_group(group);
    let e_g1 = xs.energy_of_group(group + 1);
    let delta_e = (e_g - e_g1).max(0.0);
    if delta_e <= 0.0 {
        return 0.0;
    }
    let mut s = tables
        .stopping_power(particle_type, material, energy)
        .unwrap_or(0.0);
    // Phase 5: with discrete brems energy loss active, the fork carries the
    // radiative share — remove the matrix-implied radiative rate from the
    // continuous channel so the mean loss budget is unchanged (see
    // `electron_discrete_brems_rad`).
    if particle_type == ParticleType::Electron && hot_env().e_discrete_brems {
        s = (s - xs.electron_brems_radiative_rate(group, material_id)).max(0.05 * s);
    }
    s * material.density_g_cm3() / delta_e
}

fn electron_mg_csd_cm1(
    particle: &Particle,
    xs: &dyn super::mgxs::CrossSections,
    stopping: Option<&XsDatabase>,
    material_id: usize,
    group: usize,
) -> f64 {
    if particle.particle_type != ParticleType::Electron {
        return 0.0;
    }
    mg_csd_cm1(
        ParticleType::Electron,
        xs,
        stopping,
        material_id,
        group,
        particle.energy,
    )
}

/// Apply explicit CSD energy step for MG electrons (operator-splitting approach).
///
/// Forward: E decreases by S×ρ×step; kill if below cut.
/// Adjoint: E increases by S×ρ×step (reverse time — electrons come from lower
/// energy in the past); no kill on energy gain.
/// Returns false only when a forward electron drops below the energy cut.
/// Phase-5 helper: the mass radiative rate to subtract from the electron CSD
/// under `SRTC_E_DISCRETE_BREMS` (0.0 otherwise). Matrix-implied (Σ over the
/// brems block of T₀·E_γ), so removing it here and losing the same energy at
/// the discrete forks is mean-neutral by construction; sub-`k_min` soft
/// photons stay in the continuous channel automatically.
fn electron_discrete_brems_rad(
    xs: &dyn super::mgxs::CrossSections,
    particle: &Particle,
    material_id: usize,
    group: usize,
) -> f64 {
    if particle.particle_type != ParticleType::Electron || !hot_env().e_discrete_brems {
        return 0.0;
    }
    xs.electron_brems_radiative_rate(group, material_id)
}

/// The same rate for the electron group holding `e_mev`.
fn electron_brems_rad_at(
    xs: &dyn super::mgxs::CrossSections,
    material_id: usize,
    e_mev: f64,
) -> f64 {
    if !hot_env().e_discrete_brems {
        return 0.0;
    }
    match xs.as_multigroup() {
        Some(mg) => xs.electron_brems_radiative_rate(
            mg.group_of_energy_for(e_mev, ParticleType::Electron),
            material_id,
        ),
        None => 0.0,
    }
}

/// Standard-normal via Box-Muller.
fn sample_standard_normal(rng: &mut impl Rng) -> f64 {
    let u1: f64 = rng.gen::<f64>().max(1e-300);
    let u2: f64 = rng.gen();
    (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
}

/// Zero-mean Landau-shaped collision fluctuation [MeV] (see the 1D twin in
/// src/transport/mod.rs::sample_electron_collision_fluctuation).
fn landau_fluctuation_mev(rng: &mut impl Rng, xi_mev: f64, energy_mev: f64) -> f64 {
    let t_max = 0.5 * energy_mev;
    if xi_mev <= 0.0 || t_max <= xi_mev {
        return 0.0;
    }
    let n_mean = 1.0 - xi_mev / t_max;
    let limit = (-n_mean).exp();
    let (mut k, mut p) = (0u32, 1.0f64);
    loop {
        p *= rng.gen::<f64>();
        if p <= limit || k > 64 {
            break;
        }
        k += 1;
    }
    let mut tail = 0.0f64;
    for _ in 0..k {
        let u: f64 = rng.gen();
        tail += xi_mev * t_max / (t_max - u * (t_max - xi_mev));
    }
    tail - xi_mev * (t_max / xi_mev).ln() + xi_mev * sample_standard_normal(rng)
}

/// The electron counterpart of [`apply_proton_mg_csd`]: one operator-split
/// continuous slowing-down step of length `step` [cm], ΔE = S·ρ·step with S the
/// pointwise ESTAR-total electron stopping [MeV cm²/g]. Forward loses energy,
/// adjoint gains it; `delta_rays` (forward only) restricts S to the soft part,
/// and `rad_rate_mass` removes the radiative share carried by the discrete
/// brems forks. Returns false when the particle is killed.
fn apply_electron_mg_csd(
    particle: &mut Particle,
    stopping: Option<&XsDatabase>,
    material_id: usize,
    step: f64,
    delta_rays: bool,
    exact_adjoint: bool,
    rad_rate_mass: f64,
    rad_at: &dyn Fn(f64) -> f64,
    rng: &mut impl Rng,
) -> bool {
    if particle.particle_type != ParticleType::Electron {
        return true;
    }
    if material_id == super::mgxs::VOID_MATERIAL || step <= 0.0 {
        return true;
    }
    let Some(tables) = stopping else { return true };
    let Ok(material) = MaterialKind::from_id(material_id as u16) else {
        return true;
    };
    let restricted = delta_rays && particle.mode == TransportMode::Forward;
    let stopping_at = |e_mev: f64, rad_rate_mass: f64| {
        let mut s = tables
            .stopping_power(ParticleType::Electron, material, e_mev)
            .unwrap_or(0.0);
        // Forward δ-ray mode: hard collisions become discrete secondaries, so the
        // continuous slowdown only removes the soft (restricted) part. Adjoint keeps
        // full stopping (no forward δ-ray production to compensate).
        if restricted {
            s = restricted_collision_stopping(material, e_mev, s);
        }
        // Phase 5: the discrete forks carry the radiative share (both modes — the
        // adjoint must climb at the same collision-only rate for reciprocity).
        if rad_rate_mass > 0.0 {
            s = (s - rad_rate_mass).max(0.05 * s);
        }
        s
    };
    let s = stopping_at(particle.energy, rad_rate_mass);
    let rho_step = material.density_g_cm3() * step;
    let mut de = s * rho_step;
    // Forward: the mean loss at the MID-step stopping power (issue #26). S
    // climbs as the electron slows, so S at the pre-step energy under-removes
    // energy in proportion to the step's fractional loss and lets the electron
    // overrun its range; the midpoint rule's error is second order in it. The
    // adjoint keeps its own validated climb.
    if particle.mode == TransportMode::Forward && hot_env().e_csd_midpoint {
        let e_mid = (particle.energy - 0.5 * de).max(cuts_electron_min());
        // `rad_rate_mass` is the radiative stopping at the PRE-step energy.
        // Radiative stopping goes as E, so taking that fixed rate off the
        // total at a lower energy removes collisional loss with it (50 MeV in
        // Al, a 10% step: 5% of the continuous loss). Scale it to the midpoint.
        let rad_mid = rad_rate_mass * e_mid / particle.energy;
        de = stopping_at(e_mid, rad_mid) * rho_step;
    }
    match particle.mode {
        TransportMode::Forward => {
            // Landau-shaped collision straggling (same construction as the 1D
            // stack, PR #176): restricted Gaussian (sigma = xi) + Poisson
            // 1/T^2 tail on [xi, E/2] with the tail's analytic mean
            // subtracted — zero-mean, CSDA mean loss preserved exactly.
            let loss = if hot_env().e_3d_straggle {
                let xi = crate::physics::geometry::common::electron_landau_xi_mev(
                    material,
                    material.density_g_cm3() * step,
                );
                // The tail stops where the discrete knock-ons take over.
                let e_top = if restricted {
                    particle
                        .energy
                        .min(2.0 * srtc_data::multigroup::moller::DELTA_RAY_CUT_MEV)
                } else {
                    particle.energy
                };
                let t_max = 0.5 * e_top;
                let fluctuation = if restricted && xi >= t_max {
                    // Many collisions below the cut in this step: Gaussian,
                    // with the variance ξ·T_max of the 1/T² spectrum.
                    (xi * t_max).sqrt() * sample_standard_normal(rng)
                } else {
                    landau_fluctuation_mev(rng, xi, e_top)
                };
                (de + fluctuation).clamp(0.0, particle.energy)
            } else {
                de
            };
            particle.energy = (particle.energy - loss).max(0.0);
            if particle.energy <= cuts_electron_min() {
                particle.weight = 0.0;
                return false;
            }
        }
        TransportMode::Adjoint => {
            let e_low = particle.energy;
            let e_high = if exact_adjoint {
                // Exact transpose of the forward step. The forward does
                //   E_high → E_high − S(E_high)·ρ·step,
                // evaluating S at its (high) pre-loss energy. To recover the *same*
                // E_high from E_low = particle.energy, solve the implicit fixed point
                //   E_high = E_low + S(E_high)·ρ·step
                // (S at the destination energy). Iterating a few times converges fast
                // since S varies slowly over one ΔE. `de` (S at E_low) seeds it.
                let rho_step = material.density_g_cm3() * step;
                let mut e_high = particle.energy + de;
                for _ in 0..4 {
                    let mut s_dest = tables
                        .stopping_power(ParticleType::Electron, material, e_high)
                        .unwrap_or(s);
                    if rad_rate_mass > 0.0 {
                        s_dest = (s_dest - rad_rate_mass).max(0.05 * s_dest);
                    }
                    e_high = particle.energy + s_dest * rho_step;
                }
                e_high
            } else {
                e_low + de
            };
            // The forward's collision straggling, mirrored (issue #27): the
            // forward step loses ΔE + f with f the zero-mean Landau-shaped
            // fluctuation, so its transpose gains ΔE + f. Without it the
            // adjoint is the mean-loss operator and under-reads past about
            // half the range, where the forward dose is carried by electrons
            // that lost less than the mean (Al 1 MeV at 1.4 mm: 0.85 of the
            // forward fold; 1.03 with it). The measure toll below telescopes
            // over whatever energy the step lands on.
            let e_high = if hot_env().adj_e_straggle && hot_env().e_3d_straggle {
                let xi = crate::physics::geometry::common::electron_landau_xi_mev(
                    material,
                    material.density_g_cm3() * step,
                );
                (e_high + landau_fluctuation_mev(rng, xi, e_high)).max(e_low)
            } else {
                e_high
            };
            particle.energy = e_high;
            // Phase-2 experiment (docs/ADJOINT_FIX_STRATEGY.md): energy-MEASURE
            // Jacobian. The adjoint source fold contracts with group-INTEGRATED
            // current[g] at a continuous arrival energy; on the ilog mesh the
            // group width scales ∝ E, so the density↔integral measure mismatch
            // accumulates as Π(E_low/E_high) = E_birth/E_arrival over the climb.
            // Per-step E_low/E_high telescopes to the exact factor.
            // DEFAULT ON (Phase 2 landing, docs/ADJOINT_FIX_STRATEGY.md): validated
            // three ways — production e⁻ 5.15→0.95 @1 mm vs Geant4, the analytic
            // toy (0.994–1.019), and the proton internal slope probe (0.59→0.90).
            // SRTC_E_CSD_MEASURE=0 disables (diagnostic).
            if hot_env().e_csd_measure && e_high > 0.0 && e_low > 0.0 {
                // S-ratio leg of the climb toll (2026-07-31 landing): the full
                // discrete-chain toll is (E_birth/E_arr)·(S_arr/S_birth), same as
                // the proton site. The S-ratio is only negligible above ~0.5 MeV
                // where Al stopping is flat; AE9 adjoint electrons are born at
                // 0.05–0.3 MeV where stopping is 2–4× the arrival value (measured:
                // shallow AE9 1.39/1.27 → 1.04/1.06 vs Geant4). Both ends use the
                // same rad-subtracted stopping as the climb itself — a raw
                // numerator over an rad-subtracted denominator compounds to an
                // exponential weight inflation over deep climbs (the retired
                // SRTC_E_CSD_JACOBIAN diagnostic had that mismatch, no window
                // coupling, and asymmetric clamps; at 3 mm it never terminated).
                // SRTC_E_S_MEASURE=0 disables (diagnostic).
                let f_s = if hot_env().e_s_measure && s > 0.0 {
                    let mut s_high = tables
                        .stopping_power(ParticleType::Electron, material, e_high)
                        .unwrap_or(s);
                    if rad_rate_mass > 0.0 {
                        // The radiative rate of the group the step LANDS in
                        // (issue #27). It is tabulated per group, so with the
                        // pre-step group's rate at both ends the product of
                        // these ratios over a climb skipped the step in
                        // S − rad at every group boundary it crossed and did
                        // not telescope to S_c(arrival)/S_c(birth): the
                        // weight came out high by about Δrad/S_c, 10% for a
                        // climb to 2 MeV in tungsten and 25% to 4 MeV.
                        let r = if hot_env().adj_toll_rad {
                            rad_at(e_high)
                        } else {
                            rad_rate_mass
                        };
                        s_high = (s_high - r).max(0.05 * s_high);
                    }
                    if s_high > 0.0 {
                        (s_high / s).clamp(1.0e-3, 1.0e3)
                    } else {
                        1.0
                    }
                } else {
                    1.0
                };
                let f = (e_low / e_high).clamp(1.0e-6, 1.0) * f_s;
                particle.weight *= f;
                // Phase 3b (docs/ADJOINT_FIX_STRATEGY.md): the measure decay is
                // DETERMINISTIC — carry the weight window with it, else roulette
                // fires all along the climb and the few survivors carry boosted
                // weights into the steep source fold (the measured heavy tail:
                // deep AE9 ratio wobbled 0.5–3.5 across seeds, single crossed
                // folds ~17% of the channel). SRTC_ADJ_MEASURE_WINDOW=0 disables.
                if hot_env().adj_measure_window {
                    particle.weight_min *= f;
                    if particle.weight_max.is_finite() {
                        particle.weight_max *= f;
                    }
                }
            }
        }
    }
    true
}

/// Diagnostic: drop the S-ratio leg of the adjoint proton climb toll
/// (`SRTC_P_S_MEASURE=0`), keeping the E-ratio the analytic toy derived.
fn proton_s_ratio_off() -> bool {
    static OFF: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *OFF.get_or_init(|| std::env::var("SRTC_P_S_MEASURE").as_deref() == Ok("0"))
}

/// Apply the continuous CSD energy step for MG protons (issue #2, continuous dE/dx).
/// Forward: E −= S·ρ·step (kill below the proton floor); adjoint: E += S·ρ·step
/// (reverse — the proton came from higher energy in the past). Replaces the discrete
/// transfer-matrix CSDA downscatter, which is subtracted from the free-flight rate and
/// skipped as an energy change when `proton_csd` is active. S is evaluated at the
/// actual energy each (small, CH-MS-capped) step, so ∫dE/S gives the correct range —
/// unlike the group-jump discretization. S [MeV cm²/g] is the POINTWISE proton
/// stopping (`PhysicsTables`), ρ the compendium density. Returns false when a
/// forward proton stops.
///
/// Helium (α, ³He) takes the same step on its own stopping
/// (`PhysicsTables::stopping_power`: the ASTAR alpha curve, ³He at equal
/// velocity), stopping at the same velocity as a proton (A × the proton floor).
fn apply_proton_mg_csd(
    particle: &mut Particle,
    stopping: Option<&XsDatabase>,
    material_id: usize,
    step: f64,
    max_energy_mev: f64,
) -> bool {
    if !is_csd_hadron(particle.particle_type) {
        return true;
    }
    let kind = particle.particle_type;
    let e_floor = PROTON_E_MIN_MEV * kind.mass_number();
    if material_id == super::mgxs::VOID_MATERIAL || step <= 0.0 {
        return true;
    }
    let Some(tables) = stopping else { return true };
    let Ok(material) = MaterialKind::from_id(material_id as u16) else {
        return true;
    };
    let s = tables
        .stopping_power(kind, material, particle.energy)
        .unwrap_or(0.0);
    let de = s * material.density_g_cm3() * step;
    match particle.mode {
        TransportMode::Forward => {
            particle.energy = (particle.energy - de).max(0.0);
            if particle.energy <= e_floor {
                particle.weight = 0.0;
                return false;
            }
        }
        TransportMode::Adjoint => {
            let e_low = particle.energy;
            particle.energy += de;
            // Phase-2 experiment: energy-measure Jacobian, same as the electron CSD
            // (see apply_electron_mg_csd / docs/ADJOINT_FIX_STRATEGY.md). Per-step
            // E_low/E_high telescopes to E_birth/E_arrival — the ilog group-width
            // ratio the group-integrated source fold omits.
            // DEFAULT ON (Phase 2 landing): internal slope probe 0.59→0.90.
            // SRTC_P_CSD_MEASURE=0 disables (diagnostic).
            if hot_env().p_csd_measure && particle.energy > 0.0 && e_low > 0.0 {
                // Full toll of the discrete adjoint CSDA chain this replaces:
                // per-collision σ_s^adj/σ_t = [S(E_above)/S(E)]·[ΔE/ΔE_above],
                // telescoping to (E_birth/E_arr)·(S_arr/S_birth) over the climb
                // (log groups: ΔE ∝ E). The E-ratio is the group-width part;
                // the S-ratio is first-order for protons (S ∝ E^-0.8 — a
                // 6.5→15 MeV climb is ×0.52); the electron site applies the
                // same two-leg toll (S-ratio matters there below ~0.5 MeV).
                let s_high = tables
                    .stopping_power(kind, material, particle.energy)
                    .unwrap_or(s);
                let f_s = if s > 0.0 && s_high > 0.0 && !proton_s_ratio_off() {
                    (s_high / s).clamp(1.0e-3, 1.0e3)
                } else {
                    1.0
                };
                let f = (e_low / particle.energy).clamp(1.0e-6, 1.0) * f_s;
                particle.weight *= f;
                // Deterministic measure decay carries the window (see the
                // electron site above). SRTC_ADJ_MEASURE_WINDOW=0 disables.
                if hot_env().adj_measure_window {
                    particle.weight_min *= f;
                    if particle.weight_max.is_finite() {
                        particle.weight_max *= f;
                    }
                }
            }
            // Kill above the top trackable hadron energy — the adjoint proton has
            // "escaped" the top of the range (same absorptive upper boundary as
            // `at_top_hadron_in_adjoint`); without it the gain runs unbounded to
            // max_steps. (A destination-midpoint S evaluation was tried for the deep
            // reciprocity drift and made no difference — the drift is the pre-existing
            // general adjoint under-attenuation, not the reverse-CSD S evaluation.)
            if particle.energy >= max_energy_mev {
                particle.weight = 0.0;
                return false;
            }
        }
    }
    true
}

/// Apply the CH-MS continuous soft (small-angle) elastic deflection over a path
/// `step` [cm] by rotating the direction by the sampled net polar cosine and a
/// uniform azimuth, and move the particle to where the step ends if the turn
/// came somewhere along it. At 20–50 MeV one step is about a centimetre of
/// aluminium: flown straight, with the deflection at its end, a 20 MeV beam
/// spread 0.6 of Geant4's width by half energy (2026-12-29).
fn apply_soft_msc(
    particle: &mut Particle,
    geometry: &Geometry,
    end: StepEnd,
    split: &super::electron_msc::MscSplit,
    step: f64,
    gs: bool,
    rng: &mut impl Rng,
) {
    // `gs` (electron SRTC_E_MSC_GS): sample the net deflection from the Goudsmit–Saunderson
    // distribution over the (large) step — the exact MS distribution, which composes
    // correctly (per-step GS convolves to GS(total)), unlike the Gaussian/Wentzel that
    // central-limit to isotropic (η≈0.5). See docs/ELECTRON_BACKSCATTER_DIAG.md.
    // Otherwise: the small-angle Gaussian, or (SRTC_E_MSC_WENTZEL=1) the full Wentzel.
    let mu = if gs {
        super::electron_msc::sample_gs_from_split(split, step, &mut *rng)
    } else if hot_env().e_msc_wentzel {
        super::electron_msc::sample_soft_mu_wentzel(split, step, &mut *rng)
    } else {
        super::electron_msc::sample_soft_mu(split, step, &mut *rng)
    };
    if mu < 1.0 {
        let phi = rng.gen::<f64>() * std::f64::consts::TAU;
        let flight = particle.direction;
        particle.direction = rotate_direction(flight, mu, phi);
        // Turned at a uniformly random point of the step instead of at its end
        // (PENELOPE's random hinge): sideways that is `⟨y²⟩ = s²σ²/3` and
        // `⟨yθ⟩ = sσ²/2`, forwards it is short by `s (1 − cos θ) / 2`.
        let turned = rng.gen::<f64>() * step;
        let offset = (particle.direction - flight) * turned;
        shift_sideways(particle, geometry, end, flight, offset);
    }
}

/// Electrons per gram for a material: `N_A · Z/A` (effective, mass-averaged).
fn material_electrons_per_gram(material: MaterialKind) -> f64 {
    use srtc_data::multigroup::moller::AVOGADRO;
    AVOGADRO * material.effective_z() / material.atomic_mass_g_mol().max(1.0e-12)
}

/// Macroscopic Møller knock-on (δ-ray) production cross section [1/cm] for an
/// electron of kinetic energy `e_mev` (hard transfers `T ≥ T_cut`).
fn delta_ray_sigma_cm1(material: MaterialKind, e_mev: f64) -> f64 {
    use srtc_data::multigroup::moller as m;
    const BARN_TO_CM2: f64 = 1.0e-24;
    material_electrons_per_gram(material)
        * m::moller_xs_per_electron(e_mev, m::DELTA_RAY_CUT_MEV)
        * BARN_TO_CM2
        * material.density_g_cm3()
}

/// Restricted collision stopping [MeV cm²/g] = `S_total − S_hard`, the soft-only
/// energy loss left to the continuous slowdown once hard δ-rays are discrete.
fn restricted_collision_stopping(material: MaterialKind, e_mev: f64, s_total: f64) -> f64 {
    use srtc_data::multigroup::moller as m;
    const BARN_TO_CM2: f64 = 1.0e-24;
    let s_hard = material_electrons_per_gram(material)
        * m::moller_hard_energy_loss_per_electron(e_mev, m::DELTA_RAY_CUT_MEV, 16)
        * BARN_TO_CM2;
    (s_total - s_hard).max(0.0)
}

/// One hard Møller collision: bank the knocked-on electron at its kinematic
/// angle and take its energy and momentum from the primary.
fn knock_on(
    particle: &mut Particle,
    secondaries: &mut Vec<Particle>,
    max_emitted: usize,
    rng: &mut impl Rng,
) {
    use srtc_data::multigroup::moller::delta_ray_cosine;
    let e_mev = particle.energy;
    let t = sample_delta_ray_energy(e_mev, rng).min(0.5 * e_mev);
    let azimuth = rng.gen::<f64>() * std::f64::consts::TAU;
    let incident = particle.direction;
    enqueue_cross_species_secondary(
        secondaries,
        particle,
        particle.position,
        rotate_direction(incident, delta_ray_cosine(e_mev, t), azimuth),
        t,
        ParticleType::Electron,
        particle.weight,
        max_emitted,
    );
    // A secondary electron for the range roulette (`importance`), as a recoil
    // from a photon is.
    if let Some(delta) = secondaries.last_mut() {
        delta.crossed_species = true;
    }
    particle.energy = (e_mev - t).max(0.0);
    // The same formula gives the angle of either outgoing electron.
    particle.direction = rotate_direction(
        incident,
        delta_ray_cosine(e_mev, particle.energy),
        azimuth + std::f64::consts::PI,
    );
}

/// Sample a δ-ray kinetic energy `T ∈ [T_cut, E/2]` [MeV] from the Møller
/// spectrum by rejection (the DCS is monotonically falling, peaked at `T_cut`).
fn sample_delta_ray_energy(e_mev: f64, rng: &mut impl Rng) -> f64 {
    use srtc_data::multigroup::moller as m;
    let tcut = m::DELTA_RAY_CUT_MEV;
    let xmin = tcut / e_mev;
    let xmax = 0.5;
    if xmin >= xmax {
        return tcut;
    }
    let f_max = m::moller_dcs_dx(e_mev, xmin).max(1.0e-30);
    for _ in 0..128 {
        let x = xmin + (xmax - xmin) * rng.gen::<f64>();
        let f = m::moller_dcs_dx(e_mev, x);
        if rng.gen::<f64>() * f_max < f {
            return x * e_mev;
        }
    }
    xmin * e_mev
}

/// Continuous slowing using tabulated stopping power.
///
/// * **Charged species** — energy loss scales weight on **boundary** segments only;
///   collision substeps already include multigroup removal.
/// * **Multigroup electrons and hadrons** — CSD is handled via explicit operator
///   splitting in the main loop; skip here to avoid double-counting and to ensure
///   adjoint hadrons gain energy (not lose it) on boundary steps.
fn apply_continuous_energy_loss(
    particle: &mut Particle,
    stopping: Option<&XsDatabase>,
    material_id: usize,
    step: f64,
    step_kind: EnergyLossStepKind,
    multigroup_mode: bool,
    _secondaries: &mut Vec<Particle>,
    _rng: &mut impl Rng,
) -> bool {
    if multigroup_mode {
        if particle.particle_type == ParticleType::Electron {
            // CSD handled by apply_electron_mg_csd in the main loop.
            return true;
        }
        if particle.particle_type.is_charged() {
            // Proton/hadron CSDA is handled by the transfer matrix (T[g,g+1] downscatter
            // in forward, T[g+1,g] upscatter in adjoint via transpose). Skipping here
            // also prevents always-decreasing energy in adjoint mode.
            return true;
        }
        match step_kind {
            EnergyLossStepKind::Collision => return true,
            EnergyLossStepKind::Boundary => {}
        }
    }
    if particle.particle_type.is_scoring_only() {
        return true;
    }
    if step <= 0.0 || material_id == super::mgxs::VOID_MATERIAL {
        return true;
    }
    let Some(tables) = stopping else {
        return true;
    };
    let Ok(material) = MaterialKind::from_id(material_id as u16) else {
        return true;
    };

    let particle_type = particle.particle_type;
    // Multigroup collisions already include removal; continuous slowing on
    // collision substeps double-counts for charged leptons and hadrons.
    if particle_type.is_charged() && step_kind == EnergyLossStepKind::Collision {
        return true;
    }
    if !particle_type.is_charged() {
        return true;
    }

    let dedx = tables
        .stopping_power(particle_type, material, particle.energy)
        .unwrap_or(0.0)
        * material.density_g_cm3();
    if dedx <= 0.0 {
        return true;
    }
    let loss = dedx * step;
    if loss <= 0.0 {
        return true;
    }

    match particle_type {
        crate::physics::ParticleKind::Electron => {
            let survival = ((particle.energy - loss).max(0.0) / particle.energy).clamp(0.0, 1.0);
            particle.weight *= survival;
            particle.energy -= loss.min(particle.energy);
            if particle.energy <= cuts_electron_min() || particle.weight <= 0.0 {
                particle.weight = 0.0;
                return false;
            }
        }
        _ => {
            let survival = ((particle.energy - loss).max(0.0) / particle.energy).clamp(0.0, 1.0);
            particle.weight *= survival;
            particle.energy -= loss.min(particle.energy);
            if particle.energy <= 1.0e-6 || particle.weight <= 0.0 {
                particle.weight = 0.0;
                return false;
            }
        }
    }
    true
}

fn cuts_electron_min() -> f64 {
    crate::physics::cuts::ParticleCuts::from_transport(&crate::io::TransportConfig::default())
        .electron_energy_cut_mev
}

/// Energy a forward multigroup charged particle's continuous slowing-down step
/// actually removed, `E_before − E_after`, to score as that step's dose. The
/// step loses `S(E_before)·ρ·step`; scoring `S(E_after)·ρ·step` instead gives a
/// slowing particle more dose than it lost (protons and light ions +0.4–0.8%
/// at 10–30 MeV until issue #118). `None` (the stopping-power estimator) for
/// everything else, and for electrons with `SRTC_E_DOSE_CSD_LOSS=0`.
fn csd_step_loss(
    particle: &Particle,
    pre_csd: (f64, f64),
    xs: &dyn CrossSections,
    opts: &TrackOptions,
) -> Option<f64> {
    let slowed = if particle.particle_type == ParticleType::Electron {
        hot_env().e_dose_csd_loss && !opts.disable_electron_csd
    } else {
        opts.proton_csd && is_csd_hadron(particle.particle_type)
    };
    (slowed && particle.mode == TransportMode::Forward && xs.as_multigroup().is_some())
        .then(|| (pre_csd.0 - particle.energy).max(0.0))
}

/// A forward multigroup electron, proton or light ion the CSD step just stopped
/// at its energy cut: its whole remaining energy (this step's loss plus the
/// sub-cut residual) is deposited here. Under `SRTC_E_DOSE_CSD_LOSS=0` the step
/// that stops an electron scores nothing.
#[allow(clippy::too_many_arguments)]
fn deposit_stopped_residual(
    particle: &Particle,
    pre_csd: (f64, f64),
    geometry: &Geometry,
    xs: &dyn CrossSections,
    stopping: Option<&XsDatabase>,
    detectors: &mut DetectorBank,
    region: usize,
    step: f64,
) {
    let hadron = is_csd_hadron(particle.particle_type);
    if !(particle.mode == TransportMode::Forward
        && (hadron
            || (hot_env().e_dose_csd_loss && particle.particle_type == ParticleType::Electron))
        && xs.as_multigroup().is_some())
    {
        return;
    }
    let mut p = particle.clone();
    p.energy = pre_csd.0;
    p.weight = pre_csd.1;
    deposit_volume_csd(
        &p,
        geometry,
        xs,
        stopping,
        detectors,
        region,
        step,
        Some(pre_csd.0),
        None,
    );
}

/// Deposit a track-length segment into any volumetric detector covering
/// `region`, computing the energy loss and LET from the stopping power
/// (`loss_override` replaces the energy loss, keeping the LET).
#[allow(clippy::too_many_arguments)]
fn deposit_volume_csd(
    particle: &Particle,
    geometry: &Geometry,
    xs: &dyn CrossSections,
    stopping: Option<&XsDatabase>,
    detectors: &mut DetectorBank,
    region: usize,
    step: f64,
    loss_override: Option<f64>,
    e_from: Option<f64>,
) {
    if step <= 0.0 {
        return;
    }
    // Lineage-split diagnostic (end-of-range attribution): tally only primary-
    // lineage (=1) or only cross-species-descendant (=2) particles.
    {
        static ONLY: std::sync::OnceLock<u8> = std::sync::OnceLock::new();
        let only = *ONLY.get_or_init(|| {
            std::env::var("SRTC_TALLY_LINEAGE")
                .ok()
                .and_then(|v| v.parse().ok())
                .unwrap_or(0)
        });
        if (only == 1 && particle.crossed_species) || (only == 2 && !particle.crossed_species) {
            return;
        }
    }
    // Fast path: nothing to score. A mesh tally is independent of the CSG
    // regions, so it keeps this segment alive even when no volumetric detector
    // covers `region`.
    if let Some(mesh) = &mut detectors.electron_moment_mesh {
        let material_id = geometry.regions[region].material_id;
        if particle.mode == TransportMode::Forward
            && particle.particle_type == ParticleType::Electron
            && material_id != super::mgxs::VOID_MATERIAL
        {
            mesh.score(
                particle.position,
                particle.direction,
                step,
                particle.weight,
                particle.energy,
                material_id,
            );
        }
    }
    let has_volume_detector = detectors
        .volumetric_detectors
        .iter()
        .any(|d| d.region_id == region);
    if !has_volume_detector && detectors.mesh_tallies.is_empty() {
        return;
    }
    let material_id = geometry.regions[region].material_id;
    // Scoring-only test particles (the rustino) carry track length but deposit
    // nothing. Without this the stopping-power lookup below falls back to a
    // charged-hadron dE/dx and the "zero-interaction" particle tallies dose.
    let (energy_loss, let_mev_cm2_mg) = if particle.particle_type.is_scoring_only() {
        (0.0, 0.0)
    } else {
        match stopping {
            Some(tables) if material_id != super::mgxs::VOID_MATERIAL => {
                match MaterialKind::from_id(material_id as u16) {
                    Ok(material) => {
                        let s_mass = tables
                            .stopping_power(particle.particle_type, material, particle.energy)
                            .unwrap_or(0.0); // [MeV·cm²/g]
                        let density = material.density_g_cm3();
                        let energy_loss = s_mass * density * step; // [MeV]
                        let let_val = s_mass / 1000.0; // [MeV·cm²/g] -> [MeV·cm²/mg]
                        (energy_loss, let_val)
                    }
                    Err(_) => (0.0, 0.0),
                }
            }
            _ => (0.0, 0.0),
        }
    };
    let energy_loss = loss_override.unwrap_or(energy_loss);
    let _ = xs;
    // `particle.position` is still the START of the step here — the tracking
    // loop advances it after this call — which is exactly what the mesh walk
    // needs.
    detectors.score_mesh_segment(
        particle,
        particle.position,
        particle.direction,
        step,
        energy_loss,
    );
    if has_volume_detector {
        if let Some(parts) = csd_step_by_group(particle, xs, stopping, material_id, e_from) {
            // A forward electron CSD step that crossed group boundaries: its
            // track length and deposit go to the groups it slowed through.
            let mut p = particle.clone();
            let last = parts.len() - 1;
            for (k, &(e_group, f_len, f_loss)) in parts.iter().enumerate() {
                p.energy = e_group;
                detectors.score_volume(
                    &p,
                    geometry,
                    xs,
                    region,
                    step * f_len,
                    energy_loss * f_loss,
                    // The LET tally counts steps, not length: once per step.
                    if k == last { let_mev_cm2_mg } else { 0.0 },
                );
            }
        } else {
            detectors.score_volume(
                particle,
                geometry,
                xs,
                region,
                step,
                energy_loss,
                let_mev_cm2_mg,
            );
        }
    }
}

/// Split of one forward multigroup electron CSD step, which took the electron
/// from `e_from` down to `particle.energy`, over the energy groups it slowed
/// through: `(group energy, share of the track length, share of the energy
/// lost)` per group, top group first. `None` when the step stayed in one group
/// (or is not such a step), and the caller scores it whole.
///
/// The tally used to score the whole step in the group of the POST-step
/// energy, which shifts a slowing-down spectrum down by up to a step's loss and
/// empties the top of a line: a 98 keV photoelectron's first 5% step scored
/// nothing above 93 keV (issue #26). For a continuous slowing down
/// `dℓ = dE / (S·ρ)`, so a group's share of the length is its share of the
/// energy interval over its stopping power; the deposit divides by energy.
/// Group edges are the midpoints of neighbouring group energies, which is how
/// `group_of_energy_for` assigns an energy.
fn csd_step_by_group(
    particle: &Particle,
    xs: &dyn CrossSections,
    stopping: Option<&XsDatabase>,
    material_id: usize,
    e_from: Option<f64>,
) -> Option<Vec<(f64, f64, f64)>> {
    let e_hi = e_from?;
    let e_lo = particle.energy;
    if particle.mode != TransportMode::Forward
        || particle.particle_type != ParticleType::Electron
        || !(e_hi > e_lo && e_lo > 0.0)
    {
        return None;
    }
    let mg = xs.as_multigroup()?;
    let g_hi = mg.group_of_energy_for(e_hi, ParticleType::Electron);
    let g_lo = mg.group_of_energy_for(e_lo, ParticleType::Electron);
    if g_hi == g_lo {
        return None;
    }
    let (first, last) = (g_hi.min(g_lo), g_hi.max(g_lo));
    let material = MaterialKind::from_id(material_id as u16).ok()?;
    let tables = stopping?;
    let mut parts = Vec::with_capacity(last - first + 1);
    let mut len_norm = 0.0;
    for g in first..=last {
        let e_g = xs.energy_of_group(g);
        // The group's own interval (edges only toward groups the step
        // reached), clipped to the step's below.
        let (mut lo_edge, mut hi_edge) = (f64::NEG_INFINITY, f64::INFINITY);
        for other in [
            g.checked_sub(1).filter(|&o| o >= first),
            Some(g + 1).filter(|&o| o <= last),
        ]
        .into_iter()
        .flatten()
        {
            let e_o = xs.energy_of_group(other);
            let edge = 0.5 * (e_g + e_o);
            if e_o > e_g {
                hi_edge = hi_edge.min(edge);
            } else {
                lo_edge = lo_edge.max(edge);
            }
        }
        let de = (hi_edge.min(e_hi) - lo_edge.max(e_lo)).max(0.0);
        let s = tables
            .stopping_power(ParticleType::Electron, material, e_g)
            .unwrap_or(0.0);
        let w = if s > 0.0 { de / s } else { de };
        len_norm += w;
        parts.push((e_g, w, de / (e_hi - e_lo)));
    }
    if !(len_norm > 0.0) {
        return None;
    }
    parts.iter_mut().for_each(|p| p.1 /= len_norm);
    Some(parts)
}

/// Score localized energy deposition (e.g. photon inelastic scatter) without track length.
fn deposit_inelastic_energy(
    particle: &Particle,
    geometry: &Geometry,
    xs: &dyn CrossSections,
    detectors: &mut DetectorBank,
    region: usize,
    energy_loss_mev: f64,
) {
    if energy_loss_mev <= 0.0 {
        return;
    }
    if !detectors
        .volumetric_detectors
        .iter()
        .any(|d| d.region_id == region)
    {
        return;
    }
    let _ = detectors.score_volume(particle, geometry, xs, region, 0.0, energy_loss_mev, 0.0);
}

/// Rest mass [MeV] and charge number of a proton or light ion (α, ³He, d, t);
/// `None` for anything else.
fn highland_mass_charge(p: ParticleType) -> Option<(f64, f64)> {
    use srtc_data::multigroup::helium as ion;
    match p {
        ParticleType::Proton => Some((PROTON_MASS_MEV, 1.0)),
        ParticleType::Alpha => Some((ion::ALPHA_MASS_MEV, 2.0)),
        ParticleType::He3 => Some((ion::HELION_MASS_MEV, 2.0)),
        ParticleType::Deuteron => Some((ion::DEUTERON_MASS_MEV, 1.0)),
        ParticleType::Triton => Some((ion::TRITON_MASS_MEV, 1.0)),
        _ => None,
    }
}

/// Proton and light-ion multiple Coulomb scattering as a continuous Highland deflection
/// (Highland 1975, in the PDG form of Lynch & Dahl 1991): after a path `x` the
/// projected-angle width is
///
/// ```text
/// θ₀(x) = (13.6 MeV / βcp) · z · √(x/X₀) · [1 + 0.038 · ln(x z² / (X₀ β²))]
/// ```
///
/// and the space angle `⟨θ²⟩ = 2θ₀²`. The bracket is not additive over steps,
/// so the per-step variance is the DERIVATIVE of θ₀² along the path,
///
/// ```text
/// dθ₀²/dx = (13.6 z / βcp)² / X₀ · (f² + 0.076 f),   f = 1 + 0.038 ln(x z²/(X₀β²)),
/// ```
///
/// evaluated at the path the ion has travelled since its birth (from the CSDA
/// range table: `x = |R(E_birth) − R(E)|`, floored at 10⁻³ X₀, Highland's own
/// lower validity limit — the floor changes θ₀² by < 0.1%). Summed over steps
/// at constant βcp this reproduces the Highland width at every depth; with
/// energy loss it is the usual "Highland with the local βcp" approximation.
/// It is returned as a soft-only split (`σ_hard = 0`, `G₁ = dθ₀²/dx`), which
/// `apply_soft_msc` turns into a Gaussian with `⟨θ²⟩ = 2·G₁·s` per step,
/// through the same path and CH-MS step cap as the proton's soft deflection.
/// This is their only angular deflection besides nuclear reactions.
/// Mode-symmetric (the adjoint uses the path since ITS birth).
///
/// Protons came here on 2026-12-25 (issue #117). They used to take the Highland
/// strength through the electrons' soft/hard split at the mean cosine of the
/// library's within-group proton element. That element is nuclear data: where it
/// is absent (57 of 100 groups in Al) they flew straight, and elsewhere the
/// "hard" share was dropped, leaving 0.04–0.5 of Geant4's sideways spread.
fn highland_split(
    particle: &Particle,
    material_id: usize,
    stopping: Option<&XsDatabase>,
) -> Option<super::electron_msc::MscSplit> {
    let (mass, z) = highland_mass_charge(particle.particle_type)?;
    let mat = MaterialKind::from_id(material_id as u16).ok()?;
    let x0_mass = crate::physics::geometry::common::radiation_length_g_cm2(mat);
    let x0_cm = x0_mass / mat.density_g_cm3();
    let etot = particle.energy + mass;
    let pc = (etot * etot - mass * mass).max(0.0).sqrt();
    let beta = if etot > 0.0 { pc / etot } else { 0.0 };
    if !(x0_cm > 0.0 && beta > 0.0 && pc > 0.0) {
        return None;
    }
    // Path since birth, in radiation lengths, from the range table.
    let travelled = stopping
        .and_then(|t| {
            let r = |e: f64| t.csda_range_g_cm2(particle.particle_type, mat, e);
            Some((r(particle.birth_energy_mev)? - r(particle.energy)?).abs() / x0_mass)
        })
        .unwrap_or(0.0)
        .max(1.0e-3);
    let f = (1.0 + 0.038 * (travelled * z * z / (beta * beta)).ln()).max(0.0);
    let g1 = (13.6 * z / (beta * pc)).powi(2) / x0_cm * (f * f + 0.076 * f);
    (g1.is_finite() && g1 > 0.0).then_some(super::electron_msc::MscSplit {
        hard_law: None,
        eta: 1.0e-6,
        sigma_hard_cm1: 0.0,
        g1_soft_cm1: g1,
        mu_cut: CHMS_MU_CUT,
        mu_bar: 1.0,
        g1_total_cm1: g1,
    })
}

/// Highland θ₀² [rad², projected] after a path of `x` radiation lengths at
/// `13.6·z/βcp = k`: `k²·x·f²`, `f = 1 + 0.038 ln(x z²/β²)`, continued linearly
/// below Highland's validity floor `x = 10⁻³` (continuous there).
fn highland_theta0_sq(k: f64, z: f64, beta: f64, x: f64) -> f64 {
    let x_floor = 1.0e-3;
    let f = |x: f64| (1.0 + 0.038 * (x * z * z / (beta * beta)).ln()).max(0.0);
    if x <= x_floor {
        k * k * x.max(0.0) * f(x_floor).powi(2)
    } else {
        k * k * x * f(x).powi(2)
    }
}

/// Where a step that is about to be deflected ended.
#[derive(Debug, Clone, Copy)]
enum StepEnd {
    /// In the interior of `region`, inside a ball `(centre, radius)` that no
    /// surface reaches (radius 0 when none is known).
    Inside { region: usize, clear: (DVec3, f64) },
    /// Just past this surface, whose normal is `normal`.
    Crossed {
        surface: Option<usize>,
        normal: DVec3,
    },
}

/// Apply one CSD step's proton or light-ion multiple scattering after the particle has
/// moved `step` [cm] (`e_before` = its energy at the start of the step): the
/// projected-angle variance is the exact Highland increment
/// `θ₀²(x₁) − θ₀²(x₀)` over the step (x = path since birth in radiation
/// lengths, from the range table), and the lateral displacement is drawn
/// CORRELATED with the deflection, per plane `θ = σ a`,
/// `y = s σ (a/2 + b/(2√3))` (a, b standard normal): `⟨y²⟩ = s²σ²/3`,
/// `⟨yθ⟩ = sσ²/2` — the Fermi–Eyges moments of a continuous Gaussian walk
/// over the step, so one long step through a thin layer still gives the
/// Highland lateral width `θ₀·x/√3` (deflecting only at the end of the step
/// gives none). On a boundary step the offset is taken along the surface. It is
/// dropped if it would still move the particle into another cell.
#[allow(clippy::too_many_arguments)]
fn apply_highland_msc(
    particle: &mut Particle,
    geometry: &Geometry,
    end: StepEnd,
    material_id: usize,
    stopping: Option<&XsDatabase>,
    step: f64,
    e_before: f64,
    rng: &mut impl Rng,
) {
    let Some((mass, z)) = highland_mass_charge(particle.particle_type) else {
        return;
    };
    let Ok(mat) = MaterialKind::from_id(material_id as u16) else {
        return;
    };
    if step <= 0.0 {
        return;
    }
    let x0_mass = crate::physics::geometry::common::radiation_length_g_cm2(mat);
    let rho = mat.density_g_cm3();
    let e_mid = 0.5 * (e_before + particle.energy).max(0.0);
    let etot = e_mid + mass;
    let pc = (etot * etot - mass * mass).max(0.0).sqrt();
    let beta = if etot > 0.0 { pc / etot } else { 0.0 };
    if !(x0_mass > 0.0 && beta > 0.0 && pc > 0.0) {
        return;
    }
    let k = 13.6 * z / (beta * pc);
    let x0 = stopping
        .and_then(|t| {
            let r = |e: f64| t.csda_range_g_cm2(particle.particle_type, mat, e);
            Some((r(particle.birth_energy_mev)? - r(e_before)?).abs() / x0_mass)
        })
        .unwrap_or(0.0);
    let x1 = x0 + step * rho / x0_mass;
    let var = (highland_theta0_sq(k, z, beta, x1) - highland_theta0_sq(k, z, beta, x0)).max(0.0);
    if !(var.is_finite() && var > 0.0) {
        return;
    }
    let sigma = var.sqrt();
    let d = particle.direction;
    let helper = if d.x.abs() < 0.9 { DVec3::X } else { DVec3::Y };
    let u = d.cross(helper).normalize();
    let v = d.cross(u);
    let (a1, b1) = (sample_standard_normal(rng), sample_standard_normal(rng));
    let (a2, b2) = (sample_standard_normal(rng), sample_standard_normal(rng));
    let (tu, tv) = (sigma * a1, sigma * a2);
    let c = 1.0 / (2.0 * 3f64.sqrt());
    let offset = (u * (0.5 * a1 + c * b1) + v * (0.5 * a2 + c * b2)) * (step * sigma);
    let new_dir = (d + u * tu.tan() + v * tv.tan()).normalize();
    if new_dir.is_finite() {
        particle.direction = new_dir;
    }
    shift_sideways(particle, geometry, end, d, offset);
}

/// Move a particle by the sideways `offset` its scattering gave it within a
/// step flown along `flight`, unless that would carry it into another cell.
fn shift_sideways(
    particle: &mut Particle,
    geometry: &Geometry,
    end: StepEnd,
    flight: DVec3,
    mut offset: DVec3,
) {
    if let StepEnd::Crossed { normal, .. } = end {
        // Slide along the flight direction back onto the surface: the walk that
        // drifted sideways met the surface there. Left as it is, half of all
        // offsets behind a tilted flight point back into the cell just left and
        // would be dropped.
        let along = flight.dot(normal);
        if along.abs() > 1.0e-3 {
            offset -= flight * (offset.dot(normal) / along);
        }
    }
    let moved = particle.position + offset;
    // Never let the offset carry the particle into another cell. Asking which
    // cell a point is in is the dearest query on a CAD model, so it is the last
    // resort.
    let keep = match end {
        StepEnd::Inside { region, clear } => {
            (moved - clear.0).length() < clear.1 || geometry.which_region(moved) == Some(region)
        }
        // Along a flat facet or plane it cannot; on a curved surface it must
        // stay on the side just entered. The caller then looks up the cell.
        StepEnd::Crossed { surface, .. } => match surface.and_then(|i| geometry.surfaces.get(i)) {
            Some(geometry::Surface::Mesh(_)) => true,
            Some(surf) => (surf.evaluate(moved) > 0.0) == (surf.evaluate(particle.position) > 0.0),
            None => false,
        },
    };
    if keep && moved.is_finite() {
        particle.position = moved;
    }
}

/// Forward light-ion nuclear reaction: deposit, at the reaction site, the
/// kinetic energy of the reaction's z ≥ 3 slow remnants — the fragments the
/// multigroup library has no block for (`nuclear_local_mev`, Geant4 ion
/// tables' `slow_remnant_energy_mev`). Their ranges are microns (a ~1 MeV/u
/// Mg/Na recoil goes ~5 µm in Al), far below any geometry or tally scale, so
/// local deposition is exact to that resolution. Scored into the volumetric
/// detectors of the region AND any mesh tally (a point deposit), unlike
/// `deposit_inelastic_energy`, which only reaches volumetric detectors.
/// Zero for a library before multigroup schema 3, and for every other species.
#[allow(clippy::too_many_arguments)]
fn deposit_light_ion_local_nuclear(
    particle: &Particle,
    geometry: &Geometry,
    xs: &dyn CrossSections,
    detectors: &mut DetectorBank,
    region: usize,
    group: usize,
    material_id: usize,
) {
    if particle.mode != TransportMode::Forward || !is_light_ion(particle.particle_type) {
        return;
    }
    let Some(mg) = xs.as_multigroup() else {
        return;
    };
    let e_local = mg.nuclear_local_mev(group, material_id);
    if e_local <= 0.0 {
        return;
    }
    if detectors
        .volumetric_detectors
        .iter()
        .any(|d| d.region_id == region)
    {
        let _ = detectors.score_volume(particle, geometry, xs, region, 0.0, e_local, 0.0);
    }
    detectors.score_mesh_point(particle, particle.position, e_local);
}

/// Enqueue a cross-species secondary (brems photon, Compton recoil, nuclear γ, …).
///
/// Adjoint: full survivor weight (production source). Forward: caller passes the
/// channel-weighted production weight (coupling / Σ_reactive).
/// Representative group width [MeV] at `g`, staying inside `g`'s species block
/// (ilog meshes: ΔE from the nearest same-block neighbor).
fn group_width_mev(mg: &super::mgxs::MultigroupXs, g: usize) -> f64 {
    let m = mg.matrices_ref();
    let sp = species_of_group(m, g);
    let e = mg.energy_of_group(g);
    let neighbor = if g + 1 < m.n_total && species_of_group(m, g + 1) == sp {
        mg.energy_of_group(g + 1)
    } else if g > 0 && species_of_group(m, g - 1) == sp {
        mg.energy_of_group(g - 1)
    } else {
        return e.max(1.0e-12);
    };
    (e - neighbor).abs().max(1.0e-12)
}

/// Diagnostic (SRTC_BIRTH_SPECTRUM_DUMP=<path>): energy/weight of every
/// cross-species secondary birth (e.g. forward brems photons), appended as
/// CSV — attribution instrument for production-vs-exit spectral shifts.
fn dump_secondary_birth(species: ParticleType, energy_mev: f64, weight: f64) {
    use std::io::Write as _;
    static PATH: std::sync::OnceLock<Option<String>> = std::sync::OnceLock::new();
    let Some(path) = PATH.get_or_init(|| std::env::var("SRTC_BIRTH_SPECTRUM_DUMP").ok()) else {
        return;
    };
    if let Ok(mut f) = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(path)
    {
        let _ = writeln!(f, "{species:?},{energy_mev},{weight}");
    }
}

fn enqueue_cross_species_secondary(
    secondaries: &mut Vec<Particle>,
    primary: &Particle,
    position: DVec3,
    direction: DVec3,
    energy: f64,
    species: ParticleType,
    weight: f64,
    max_emitted: usize,
) {
    if weight <= 0.0 || !super::limits::secondary_species_energy_is_trackable(species, energy) {
        return;
    }
    if super::limits::secondary_cap_reached(secondaries.len(), max_emitted) {
        return;
    }
    dump_secondary_birth(species, energy, weight);
    let mut sec = Particle::new(position, direction, energy, species, primary.mode, weight);
    sec.adjoint_detector_id = primary.adjoint_detector_id;
    sec.hi_lineage = primary.hi_lineage;
    sec.crossed_species = primary.crossed_species || species != primary.particle_type;
    secondaries.push(sec);
}

/// Bank the positron-annihilation photons of pair production at a photon
/// collision (expected value, so no channel is sampled and nothing else about
/// the collision changes).
///
/// Collisions happen at `σ_coll` per cm and pair events at `Σ_pair` per cm, so
/// banking `w·A/σ_coll` of annihilation-photon weight per collision, with
/// `A = 2·Σ_pair·ρ` from the library, reproduces the true production of two
/// 0.511 MeV photons per pair event exactly. `w` is the weight BEFORE implicit
/// capture: the pair channel is part of what capture removes from the primary.
///
/// - **Forward**: a photon in a pair-capable group emits two photons at
///   0.511 MeV, back to back in an isotropic direction (annihilation at rest,
///   at the vertex — the 1D stack's `pair_production.rs`), each `w·A/(2σ_coll)`.
/// - **Adjoint**: the transposed kernel. An adjoint photon in the 0.511 MeV
///   group gains importance from every group `g` the forward kernel feeds it
///   from, at `A(g)` per cm: one adjoint photon of weight `w·ΣA/σ_coll`, origin
///   group drawn ∝ `A(g)`, isotropic (the transpose of an isotropic emission).
///   Being a group-to-group transpose, it carries no energy-measure factor —
///   the same convention as the e↔γ conversions.
#[allow(clippy::too_many_arguments)]
fn bank_annihilation_photons(
    particle: &Particle,
    mg: &super::mgxs::MultigroupXs,
    group: usize,
    material_id: usize,
    sigma_collision: f64,
    secondaries: &mut Vec<Particle>,
    max_emitted: usize,
    rng: &mut impl Rng,
) {
    if sigma_collision <= 0.0 || particle.weight <= 0.0 {
        return;
    }
    match particle.mode {
        TransportMode::Forward => {
            let rate = mg.annihilation_production_cm1(group, material_id);
            if rate <= 0.0 {
                return;
            }
            let w_each = particle.weight * rate / (2.0 * sigma_collision);
            let u = isotropic_direction(rng);
            for dir in [u, -u] {
                enqueue_cross_species_secondary(
                    secondaries,
                    particle,
                    particle.position,
                    dir,
                    super::mgxs::ANNIHILATION_PHOTON_MEV,
                    ParticleType::Photon,
                    w_each,
                    max_emitted,
                );
            }
        }
        TransportMode::Adjoint => {
            let rate = mg.annihilation_adjoint_rate_cm1(group, material_id);
            if rate <= 0.0 {
                return;
            }
            let Some(origin) = mg.sample_annihilation_origin(material_id, rng) else {
                return;
            };
            enqueue_cross_species_secondary(
                secondaries,
                particle,
                particle.position,
                isotropic_direction(rng),
                mg.energy_of_group(origin),
                ParticleType::Photon,
                particle.weight * rate / sigma_collision,
                max_emitted,
            );
        }
    }
}

/// Fluorescence after photoelectric absorption (issue #28): one photon per
/// collision, isotropic, with its expected weight `w·R/σ_coll`, where `R` is the
/// production rate of the photon's group and `w` the weight before implicit
/// capture, as [`bank_annihilation_photons`] does. Forward, `R` is the row of the
/// absorbing group and the photon starts in a line's group; adjoint, `R` is the
/// column of a line's group and the photon starts in an absorbing one. The
/// kernel is isotropic, so its transpose is too.
#[allow(clippy::too_many_arguments)]
fn bank_fluorescence_photon(
    particle: &Particle,
    mg: &super::mgxs::MultigroupXs,
    group: usize,
    material_id: usize,
    sigma_collision: f64,
    secondaries: &mut Vec<Particle>,
    max_emitted: usize,
    rng: &mut impl Rng,
) {
    if sigma_collision <= 0.0 || particle.weight <= 0.0 {
        return;
    }
    let rate = mg.fluorescence_rate_cm1(group, material_id, particle.mode);
    if rate <= 0.0 {
        return;
    }
    let Some(to) = mg.sample_fluorescence_group(group, material_id, particle.mode, rng) else {
        return;
    };
    enqueue_cross_species_secondary(
        secondaries,
        particle,
        particle.position,
        isotropic_direction(rng),
        mg.energy_of_group(to),
        ParticleType::Photon,
        particle.weight * rate / sigma_collision,
        max_emitted,
    );
}

/// Track-length γ†→e† conversion estimator for an adjoint photon flight
/// segment of length `step` from `particle.position` (`SRTC_ADJ_TL_CONV`).
///
/// The forced conversion's expected daughter weight is `w·cross` per cm of
/// flight (the transposed production rate; `w` is constant along a flight). The
/// collision estimator realises it at collision sites, uniformly in collisions
/// — but behind a thick shield almost all of the photon-carried dose comes from
/// conversions within an ELECTRON range of the outer surface (an adjoint
/// electron of 70 keV must escape through ~40 µm of Al), which it hits once in
/// thousands of histories: one such event carried 10× the rest of a run's
/// photon-carried dose (production adjoint, AE9 Al 10 mm;
/// docs/ELECTRON_ADJOINT_CHMS_LOG.md M16).
///
/// Here one daughter is banked per segment: out-group `g′` drawn from the
/// cross row as before, then the point `s ∈ [0, ℓ]` from
/// `q(s) = (1−β)/ℓ + β·e^{−(ℓ−s)/λ}/(λ(1−e^{−ℓ/λ}))`, `λ` the daughter's CSDA
/// range (capped at ℓ), with weight `w·cross/q(s)`. Unbiased for any `q`
/// (E = w·cross·ℓ per segment, the per-cm expectation of the collision
/// estimator; gate 3 of `photon_electron_production_3d`), and bounded
/// (≤ w·cross·ℓ/(1−β)). The exit-biased part is used only on segments that end
/// on a surface: the converted adjoint electron leaves ALONG the photon (see
/// the collinear note in the collision path), so `ℓ − s` is exactly the path it
/// has to cover to that surface. Returns the birth-roulette kills.
#[allow(clippy::too_many_arguments)]
fn bank_adjoint_photon_track_conversion(
    particle: &Particle,
    xs: &dyn CrossSections,
    stopping: Option<&XsDatabase>,
    group: usize,
    material_id: usize,
    step: f64,
    ends_on_surface: bool,
    opts: &TrackOptions,
    weight_config: &super::config::WeightConfig,
    secondaries: &mut Vec<Particle>,
    rng: &mut impl Rng,
) -> u32 {
    if particle.mode != TransportMode::Adjoint
        || particle.particle_type != ParticleType::Photon
        || !adj_tl_conv_on(opts)
        || material_id == super::mgxs::VOID_MATERIAL
        || !(step > 0.0 && step.is_finite())
        || particle.weight <= 0.0
    {
        return 0;
    }
    let Some(mg) = xs.as_multigroup() else {
        return 0;
    };
    let (_same, cross) = mg.reactive_macroscopic_cm1(group, material_id, particle.mode);
    if !(cross > 0.0) {
        return 0;
    }
    let Some(out) = mg.sample_cross_out_group(group, material_id, particle.mode, rng) else {
        return 0;
    };
    let sec_kind = species_of_group(mg.matrices_ref(), out);
    let e_x = xs.energy_of_group(out);
    // Exit-biased share: only toward a surface, and only with a range to bias by.
    let lambda = if ends_on_surface && sec_kind == ParticleType::Electron {
        stopping
            .zip(MaterialKind::from_id(material_id as u16).ok())
            .and_then(|(t, m)| {
                t.csda_range_g_cm2(ParticleType::Electron, m, e_x)
                    .map(|r| r / m.density_g_cm3())
            })
            .filter(|l| l.is_finite() && *l > 0.0)
            .map(|l| l.min(step))
    } else {
        None
    };
    let (s, q) = match lambda {
        Some(lam) => super::importance::exit_biased_point(step, lam, hot_env().adj_tl_conv, rng),
        None => (rng.gen::<f64>() * step, 1.0 / step),
    };
    let conv_measure = if hot_env().adj_conv_measure {
        (group_width_mev(mg, group) / group_width_mev(mg, out)).clamp(1.0e-6, 10.0)
    } else {
        1.0
    };
    let w_x = particle.weight * conv_measure * cross / q;
    if sec_kind == ParticleType::Electron {
        ADJ_CONV_G_TO_E.fetch_add(1, AtomicOrdering::Relaxed);
    }
    let mu_x = if opts.electron_chms
        && sec_kind == ParticleType::Electron
        && !hot_env().adj_conv_matrix_mu
    {
        // The transpose of the forward Tsai emission angle (`brems_angle`).
        super::brems_angle::emission_cos_theta(mg.energy_of_group(out), rng)
    } else {
        mg.sample_transfer_mu(group, out, material_id, particle.mode, rng)
    };
    let dir_x = rotate_direction(
        particle.direction,
        mu_x,
        rng.gen::<f64>() * std::f64::consts::TAU,
    );
    match conv_daughter_birth_roulette(
        w_x,
        particle.weight_min,
        opts.conv_daughter_roulette,
        weight_config,
        rng,
    ) {
        Some(w_x) => {
            enqueue_cross_species_secondary(
                secondaries,
                particle,
                particle.position + particle.direction * s,
                dir_x,
                e_x,
                sec_kind,
                w_x,
                opts.max_secondaries_emitted,
            );
            0
        }
        None => 1,
    }
}

/// Sample a unit vector isotropically over the sphere.
fn isotropic_direction(rng: &mut impl Rng) -> DVec3 {
    let u = rng.gen::<f64>();
    let v = rng.gen::<f64>();
    let phi = std::f64::consts::TAU * u;
    let cos_theta = 2.0 * v - 1.0;
    let sin_theta = (1.0 - cos_theta * cos_theta).max(0.0).sqrt();
    DVec3::new(sin_theta * phi.cos(), sin_theta * phi.sin(), cos_theta)
}

/// Compete a tabulated hadronic reaction against the multigroup collision rate.
///
/// Returns localized energy deposited below tracking cuts when a discrete reaction
/// fires; the primary is consumed by the caller.
fn try_hadronic_reaction(
    particle: &Particle,
    material_id: usize,
    tables: &XsDatabase,
    sigma_mg_total: f64,
    secondaries: &mut Vec<Particle>,
    max_emitted: usize,
    rng: &mut impl Rng,
) -> Option<f64> {
    let projectile = particle.particle_type;
    if projectile.is_scoring_only() {
        return None;
    }
    match projectile {
        ParticleType::Electron | ParticleType::Photon => return None,
        _ => {}
    }
    let Ok(material) = MaterialKind::from_id(material_id as u16) else {
        return None;
    };
    let sigma_react = crate::physics::interaction::hadronic::macroscopic_sigma_cm2_g(
        tables,
        projectile,
        material,
        particle.energy,
    );
    if sigma_react <= 0.0 {
        return None;
    }
    let denom = sigma_react + sigma_mg_total.max(1e-30);
    if rng.gen::<f64>() >= sigma_react / denom {
        return None;
    }

    let cuts =
        crate::physics::cuts::ParticleCuts::from_transport(&crate::io::TransportConfig::default());
    let min_e = cuts.tracking_threshold_mev(projectile);
    let mut products = Vec::new();
    crate::physics::interaction::hadronic::sample_reaction(
        tables,
        projectile,
        material,
        particle.energy,
        particle.weight,
        min_e,
        rng,
        &mut products,
    );
    if products.is_empty() {
        return None;
    }

    let mut local_deposit = 0.0;
    for sec in products {
        if sec.energy_mev <= cuts.tracking_threshold_mev(sec.kind) && sec.deposited_mev <= 0.0 {
            local_deposit += sec.energy_mev * sec.weight;
            continue;
        }
        enqueue_cross_species_secondary(
            secondaries,
            particle,
            particle.position,
            isotropic_direction(rng),
            sec.energy_mev,
            sec.kind,
            sec.weight,
            max_emitted,
        );
        local_deposit += sec.deposited_mev * sec.weight;
    }
    Some(local_deposit)
}

fn make_point(p: &Particle, region_id: usize, event: TrackEvent) -> TrackPoint {
    TrackPoint {
        position: [p.position.x, p.position.y, p.position.z],
        region_id,
        energy: p.energy,
        weight: p.weight,
        event,
        direction: p.direction.to_array(),
    }
}

/// Lowercase viewer name for a particle type.
fn particle_type_name(t: ParticleType) -> String {
    t.to_string()
}

/// Serialise tracks to the web viewer's JSON schema.
///
/// `tracks[i]` is the waypoint list for track `i`; `particle_types[i]` and
/// `detector_ids[i]` describe that track. Shorter metadata slices default
/// gracefully.
pub fn export_tracks_json<S: AsRef<[TrackPoint]>>(
    tracks: &[S],
    particle_types: &[ParticleType],
    detector_ids: &[Option<usize>],
) -> String {
    let mut buf = Vec::new();
    if write_tracks_json(&mut buf, tracks, particle_types, detector_ids).is_err() {
        return "{\"tracks\":[]}".to_string();
    }
    String::from_utf8(buf).unwrap_or_else(|_| "{\"tracks\":[]}".to_string())
}

/// Stream tracks to `w` in the web viewer's JSON schema without materialising
/// a `serde_json::Value` DOM (the dump can be tens of MB of waypoints; the DOM
/// form cost ~10× that transiently). Same output as [`export_tracks_json`].
pub fn write_tracks_json<W: std::io::Write, S: AsRef<[TrackPoint]>>(
    w: W,
    tracks: &[S],
    particle_types: &[ParticleType],
    detector_ids: &[Option<usize>],
) -> serde_json::Result<()> {
    use serde::ser::SerializeSeq;
    use serde::{Serialize, Serializer};

    #[derive(Serialize)]
    struct PointView {
        pos: [f64; 3],
        energy: f64,
        weight: f64,
        event: &'static str,
        dir: [f64; 3],
    }

    struct PointsView<'a>(&'a [TrackPoint]);
    impl Serialize for PointsView<'_> {
        fn serialize<Sr: Serializer>(&self, s: Sr) -> Result<Sr::Ok, Sr::Error> {
            let mut seq = s.serialize_seq(Some(self.0.len()))?;
            for tp in self.0 {
                seq.serialize_element(&PointView {
                    pos: tp.position,
                    energy: tp.energy,
                    weight: tp.weight,
                    event: tp.event.tag(),
                    dir: tp.direction,
                })?;
            }
            seq.end()
        }
    }

    #[derive(Serialize)]
    struct TrackDoc<'a> {
        particle_type: String,
        adjoint_detector_id: Option<usize>,
        reached_source: bool,
        track_points: PointsView<'a>,
    }

    #[derive(Serialize)]
    struct Root<'a> {
        tracks: Vec<TrackDoc<'a>>,
    }

    let docs: Vec<TrackDoc> = tracks
        .iter()
        .enumerate()
        .map(|(i, points)| {
            let points = points.as_ref();
            let ptype = particle_types
                .get(i)
                .copied()
                .unwrap_or(ParticleType::Photon);
            // An adjoint pseudo-particle "reached the source" (and contributed to
            // detector dose) iff it scored on entering the source region — i.e. it
            // has an AdjointScore waypoint. The viewer uses this to show only the
            // dose-carrying importance paths.
            let reached_source = points
                .iter()
                .any(|tp| matches!(tp.event, TrackEvent::AdjointScore { .. }));
            TrackDoc {
                particle_type: particle_type_name(ptype),
                adjoint_detector_id: detector_ids.get(i).copied().flatten(),
                reached_source,
                track_points: PointsView(points),
            }
        })
        .collect();

    serde_json::to_writer_pretty(w, &Root { tracks: docs })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The conversion-daughter birth roulette is weight-conserving in
    /// expectation, leaves daughters at or above the floor alone, and does
    /// nothing when disabled.
    #[test]
    fn conv_daughter_birth_roulette_is_unbiased() {
        use rand::SeedableRng;
        let cfg = super::super::config::WeightConfig::default();
        let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(5);
        // Parent window floor 0.25 (birth weight 1): survival weight 0.5.
        let wmin = 0.25;
        assert_eq!(
            conv_daughter_birth_roulette(0.3, wmin, true, &cfg, &mut rng),
            Some(0.3)
        );
        assert_eq!(
            conv_daughter_birth_roulette(1e-3, wmin, false, &cfg, &mut rng),
            Some(1e-3)
        );
        for w in [1e-4, 1e-2, 0.2] {
            let n = 2_000_000;
            let (mut sum, mut survivors) = (0.0, 0usize);
            for _ in 0..n {
                if let Some(x) = conv_daughter_birth_roulette(w, wmin, true, &cfg, &mut rng) {
                    if hot_env().conv_daughter_roulette == 1.0 {
                        assert!((x - 0.5).abs() < 1e-12, "survivor weight {x}");
                    }
                    sum += x;
                    survivors += 1;
                }
            }
            let mean = sum / n as f64;
            // Binomial: SE of the mean = survival_w·sqrt(p(1−p)/n).
            let p = survivors as f64 / n as f64;
            let se = (w / p.max(1e-12)) * (p * (1.0 - p) / n as f64).sqrt();
            assert!(
                (mean - w).abs() <= 4.0 * se.max(1e-15),
                "w {w}: E[w′] {mean} (±{se})"
            );
        }
    }

    #[test]
    fn tracks_json_has_expected_shape() {
        let track = vec![
            TrackPoint {
                position: [0.0, 0.0, 0.0],
                region_id: 0,
                energy: 1.0,
                weight: 1.0,
                event: TrackEvent::Source,
                direction: [0.0, 0.0, 1.0],
            },
            TrackPoint {
                position: [0.0, 0.0, 5.0],
                region_id: 1,
                energy: 0.9,
                weight: 0.8,
                event: TrackEvent::Collision,
                direction: [0.0, 0.0, 1.0],
            },
        ];
        let json = export_tracks_json(&[track], &[ParticleType::Photon], &[Some(1)]);
        let parsed: serde_json::Value = serde_json::from_str(&json).unwrap();
        let tracks = parsed["tracks"].as_array().unwrap();
        assert_eq!(tracks.len(), 1);
        assert_eq!(tracks[0]["particle_type"], "photon");
        assert_eq!(tracks[0]["adjoint_detector_id"], 1);
        let pts = tracks[0]["track_points"].as_array().unwrap();
        assert_eq!(pts.len(), 2);
        assert_eq!(pts[0]["event"], "Source");
        assert_eq!(pts[1]["event"], "Collision");
        assert_eq!(pts[0]["pos"], serde_json::json!([0.0, 0.0, 0.0]));
        // No AdjointScore waypoint ⇒ did not reach the source.
        assert_eq!(tracks[0]["reached_source"], false);
    }

    #[test]
    fn adjoint_score_waypoint_marks_reached_source() {
        let track = vec![
            TrackPoint {
                position: [0.0, 0.0, 0.0],
                region_id: 0,
                energy: 1.0,
                weight: 1.0,
                event: TrackEvent::Source,
                direction: [0.0, 0.0, 1.0],
            },
            TrackPoint {
                position: [0.0, 0.0, 9.0],
                region_id: 2,
                energy: 0.5,
                weight: 0.4,
                event: TrackEvent::AdjointScore {
                    detector_id: 3,
                    score: 0.7,
                },
                direction: [0.0, 0.0, 1.0],
            },
        ];
        let json = export_tracks_json(&[track], &[ParticleType::Electron], &[Some(3)]);
        let parsed: serde_json::Value = serde_json::from_str(&json).unwrap();
        assert_eq!(parsed["tracks"][0]["reached_source"], true);
    }

    #[test]
    fn null_detector_id_serialises_as_null() {
        let track = vec![TrackPoint {
            position: [1.0, 2.0, 3.0],
            region_id: 0,
            energy: 1.0,
            weight: 1.0,
            event: TrackEvent::Death,
            direction: [0.0, 0.0, 1.0],
        }];
        let json = export_tracks_json(&[track], &[ParticleType::Neutron], &[None]);
        let parsed: serde_json::Value = serde_json::from_str(&json).unwrap();
        assert!(parsed["tracks"][0]["adjoint_detector_id"].is_null());
    }

    /// The rustino crosses ten mean free paths untouched; a proton in the same
    /// cross sections collides.
    #[test]
    fn rustino_ignores_cross_sections_that_stop_a_proton() {
        use crate::mc3d::config::WeightConfig;
        use crate::mc3d::detector::DetectorBank;
        use crate::mc3d::mgxs::AnalyticXs;
        use crate::mc3d::slab::build_shield_slab_geometry;
        use crate::physics::ParticleKind;
        use geometry::DVec3;
        use rand::SeedableRng;
        use rand_chacha::ChaCha8Rng;

        let (geometry, _layout) = build_shield_slab_geometry(1.0, 0.01, 0.5);
        let xs = AnalyticXs::single_group(10.0, 6.0);
        let (energy, weight) = (42.0, 3.5);
        let track = |kind: ParticleKind| {
            let mut particle = Particle::new(
                DVec3::new(0.0, 0.0, -0.25),
                DVec3::Z,
                energy,
                kind,
                TransportMode::Forward,
                weight,
            );
            let opts = TrackOptions {
                record_tracks: true,
                ..Default::default()
            };
            track_particle_3d(
                &mut particle,
                &geometry,
                &xs,
                None,
                &WeightConfig::default(),
                &mut DetectorBank::new(),
                None,
                None,
                &opts,
                &mut ChaCha8Rng::seed_from_u64(99),
            )
            .waypoints
        };
        let collided = |points: &[TrackPoint]| {
            points
                .iter()
                .any(|wp| matches!(wp.event, TrackEvent::Collision))
        };

        // Uncollided with probability e⁻¹⁰.
        assert!(collided(&track(ParticleKind::Proton)), "control: proton");

        let rustino = track(ParticleKind::Rustino);
        assert!(!collided(&rustino), "rustino must not collide");
        for wp in &rustino {
            assert_eq!((wp.energy, wp.weight), (energy, weight), "{:?}", wp.event);
        }
        let crossings = rustino
            .iter()
            .filter(|wp| matches!(wp.event, TrackEvent::BoundaryCrossing))
            .count();
        assert!(crossings >= 2, "into the shield and out of it: {crossings}");
    }

    #[test]
    fn cross_species_secondary_inherits_hi_lineage() {
        use super::super::particle::Particle;
        use super::super::{ParticleType, TransportMode};
        let primary = Particle {
            position: DVec3::ZERO,
            direction: DVec3::Z,
            energy: 100.0,
            particle_type: ParticleType::HeavyIon { z: 26, a: 56 },
            mode: TransportMode::Forward,
            weight: 1.0,
            weight_birth: 1.0,
            birth_energy_mev: 100.0,
            weight_correction: 1.0,
            weight_min: 0.0,
            weight_max: f64::INFINITY,
            adjoint_detector_id: None,
            surface_source_bin: None,
            hi_lineage: true,
            crossed_species: false,
            track_species: None,
            group_position: None,
        };
        // ...and one made by a proton does not get it.
        let proton = Particle {
            particle_type: ParticleType::Proton,
            hi_lineage: false,
            ..primary
        };
        for (parent, lineage) in [(&primary, true), (&proton, false)] {
            let mut secondaries = Vec::new();
            enqueue_cross_species_secondary(
                &mut secondaries,
                parent,
                DVec3::ZERO,
                DVec3::X,
                10.0,
                ParticleType::Neutron,
                1.0,
                8,
            );
            assert_eq!(secondaries.len(), 1);
            assert_eq!(secondaries[0].hi_lineage, lineage);
            assert_eq!(secondaries[0].particle_type, ParticleType::Neutron);
        }
    }
}
