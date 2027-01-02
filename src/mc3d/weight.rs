//! Variance reduction: weight windows, Russian roulette, splitting, geometry
//! importance, implicit capture, and adjoint weight bookkeeping (Part 4.2).
//!
//! This module is pure, real, and unit-tested — it needs no physics tables. The
//! cross sections passed in are supplied by the caller; here we only do the
//! standard variance-reduction math.

use rand::Rng;

use super::TransportMode;

/// The decision returned by a variance-reduction operation.
#[derive(Debug, Clone, PartialEq)]
pub enum WeightAdjustment {
    /// Particle survives with an (possibly unchanged) adjusted weight.
    Continue { new_weight: f64 },
    /// Particle is terminated.
    Killed,
    /// Particle is replaced by `n_daughters` copies each carrying
    /// `daughter_weight`.
    Split {
        n_daughters: usize,
        daughter_weight: f64,
    },
}

/// Errors from weight operations that depend on physical inputs.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum WeightError {
    /// Total cross section was non-positive, so a survival/capture fraction is
    /// undefined.
    NonPositiveTotalXs,
}

impl std::fmt::Display for WeightError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            WeightError::NonPositiveTotalXs => {
                write!(
                    f,
                    "total cross section must be positive for implicit capture"
                )
            }
        }
    }
}

impl std::error::Error for WeightError {}

/// Russian roulette.
///
/// When `weight < threshold` the particle is rouletted: it is killed with
/// probability `1 - weight/survival_weight` and otherwise promoted to
/// `survival_weight` (weight-conserving in expectation). When `weight >=
/// threshold` the particle simply continues unchanged.
///
/// `survival_weight` is clamped to be at least `weight` so the survival
/// probability stays in `[0, 1]`.
pub fn russian_roulette(
    weight: f64,
    threshold: f64,
    survival_weight: f64,
    rng: &mut impl Rng,
) -> WeightAdjustment {
    if weight >= threshold {
        return WeightAdjustment::Continue { new_weight: weight };
    }
    let survival_weight = survival_weight.max(weight.max(0.0));
    if survival_weight <= 0.0 {
        return WeightAdjustment::Killed;
    }
    let survival_prob = (weight / survival_weight).clamp(0.0, 1.0);
    if rng.gen::<f64>() < survival_prob {
        WeightAdjustment::Continue {
            new_weight: survival_weight,
        }
    } else {
        WeightAdjustment::Killed
    }
}

/// Geometry splitting.
///
/// When `weight > threshold` the particle is split into
/// `ceil(weight / split_weight)` daughters, each carrying `weight / n` so total
/// weight is conserved. Otherwise the particle continues unchanged.
pub fn splitting(weight: f64, threshold: f64, split_weight: f64) -> WeightAdjustment {
    if weight <= threshold || split_weight <= 0.0 {
        return WeightAdjustment::Continue { new_weight: weight };
    }
    let n = (weight / split_weight).ceil().max(1.0) as usize;
    if n <= 1 {
        return WeightAdjustment::Continue { new_weight: weight };
    }
    WeightAdjustment::Split {
        n_daughters: n,
        daughter_weight: weight / n as f64,
    }
}

/// Geometry importance adjustment at a region boundary.
///
/// The importance *ratio* drives the decision. In **Forward** mode the natural
/// ratio is `importance_new / importance_old`: moving into a more important
/// region (ratio > 1) splits the particle, moving into a less important region
/// (ratio < 1) rouletted it.
///
/// In **Adjoint** mode the role of importance is conceptually reversed — adjoint
/// pseudo-particles stream from detector back to source, so "downstream"
/// importance grows in the opposite geometric direction. We therefore invert
/// the ratio (`importance_old / importance_new`). This keeps the variance
/// reduction pushing adjoint particles toward the physical source region.
pub fn geometry_importance_adjustment(
    weight: f64,
    importance_old: f64,
    importance_new: f64,
    mode: TransportMode,
    rng: &mut impl Rng,
) -> WeightAdjustment {
    // Entering a zero-importance region kills the particle in both modes.
    if importance_new <= 0.0 {
        return WeightAdjustment::Killed;
    }
    if importance_old <= 0.0 {
        return WeightAdjustment::Continue { new_weight: weight };
    }

    let ratio = match mode {
        TransportMode::Forward => importance_new / importance_old,
        // Adjoint: importance direction reversed (documented above).
        TransportMode::Adjoint => importance_old / importance_new,
    };

    if ratio > 1.0 {
        // More important: split to populate it, into daughters of weight/ratio.
        // A fractional ratio is made up by chance (2.4: three daughters 40% of
        // the time, else two), so the mean weight carried on is the whole weight.
        let daughter_weight = weight / ratio;
        let n = ratio.floor() as usize + usize::from(rng.gen::<f64>() < ratio.fract());
        if n <= 1 {
            return WeightAdjustment::Continue {
                new_weight: daughter_weight,
            };
        }
        WeightAdjustment::Split {
            n_daughters: n,
            daughter_weight,
        }
    } else if ratio < 1.0 {
        // Less important: roulette with survival probability = ratio.
        if rng.gen::<f64>() < ratio {
            WeightAdjustment::Continue {
                new_weight: weight / ratio,
            }
        } else {
            WeightAdjustment::Killed
        }
    } else {
        WeightAdjustment::Continue { new_weight: weight }
    }
}

/// Implicit capture (survival biasing).
///
/// Instead of killing the particle on absorption, multiply its weight by the
/// non-absorption (scatter) fraction `sigma_scatter / sigma_total` and always
/// let it scatter. Returns the new weight, or [`WeightError::NonPositiveTotalXs`]
/// if `sigma_total <= 0`.
///
/// In adjoint mode the same survival-biasing structure applies; the adjoint
/// cross sections must already be the transposed/adjoint values supplied by the
/// caller (see [`adjoint_collision_weight`]).
pub fn implicit_capture(
    weight: f64,
    sigma_scatter: f64,
    sigma_total: f64,
    _mode: TransportMode,
) -> Result<f64, WeightError> {
    if sigma_total <= 0.0 {
        return Err(WeightError::NonPositiveTotalXs);
    }
    // NOTE: the adjoint survival σ_s^adj (in-scatter)/σ_t never exceeds 1 for the
    // electron groups (verified: SRTC_ADJ_MULTIPLY experiment left the adjoint dose
    // byte-identical), so the [0,1] clamp is NOT the reciprocity break — the residual is
    // the σ_s^in≠σ_s^out survival asymmetry vs the transport-corrected σ_t denominator.
    let scatter_fraction = (sigma_scatter / sigma_total).clamp(0.0, 1.0);
    Ok(weight * scatter_fraction)
}

/// Initial weight of an adjoint pseudo-particle born at a detector.
///
/// `W† = detector_response(E) * flux_normalisation / source_strength`. With a
/// non-positive `source_strength` we fall back to `1.0` normalisation so we
/// never divide by zero.
pub fn adjoint_initial_weight(
    detector_response_at_energy: f64,
    flux_normalisation: f64,
    source_strength: f64,
) -> f64 {
    let denom = if source_strength > 0.0 {
        source_strength
    } else {
        1.0
    };
    detector_response_at_energy * flux_normalisation / denom
}

/// Adjoint collision weight update.
///
/// Mirrors implicit capture for adjoint transport: multiply by the adjoint
/// scatter/total ratio. Guards against a non-positive total.
pub fn adjoint_collision_weight(weight: f64, adj_sigma_scatter: f64, adj_sigma_total: f64) -> f64 {
    if adj_sigma_total <= 0.0 {
        return weight;
    }
    weight * (adj_sigma_scatter / adj_sigma_total).clamp(0.0, 1.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    fn rng() -> ChaCha8Rng {
        ChaCha8Rng::seed_from_u64(42)
    }

    #[test]
    fn roulette_above_threshold_continues_unchanged() {
        let mut r = rng();
        let adj = russian_roulette(1.0, 0.25, 2.0, &mut r);
        assert_eq!(adj, WeightAdjustment::Continue { new_weight: 1.0 });
    }

    #[test]
    fn roulette_below_threshold_promotes_or_kills() {
        let mut r = rng();
        // Survivors are promoted to survival_weight; killed are Killed.
        let mut survived = 0u32;
        let mut killed = 0u32;
        for _ in 0..10_000 {
            match russian_roulette(0.1, 0.25, 1.0, &mut r) {
                WeightAdjustment::Continue { new_weight } => {
                    assert!((new_weight - 1.0).abs() < 1e-12);
                    survived += 1;
                }
                WeightAdjustment::Killed => killed += 1,
                other => panic!("unexpected {other:?}"),
            }
        }
        // Survival probability = 0.1/1.0 = 0.1. Expectation conserved:
        // survived * 1.0 ~= 10000 * 0.1.
        let mean_weight = survived as f64 * 1.0 / 10_000.0;
        // Binomial σ = √(0.1·0.9/10000) = 0.003; measured 0.0976 (2026-11-28).
        assert!((mean_weight - 0.1).abs() < 0.013, "mean {mean_weight}");
        assert!(killed > 0 && survived > 0);
    }

    #[test]
    fn splitting_conserves_weight() {
        match splitting(3.2, 1.0, 1.0) {
            WeightAdjustment::Split {
                n_daughters,
                daughter_weight,
            } => {
                assert_eq!(n_daughters, 4); // ceil(3.2/1.0)
                assert!((n_daughters as f64 * daughter_weight - 3.2).abs() < 1e-12);
            }
            other => panic!("expected split, got {other:?}"),
        }
    }

    #[test]
    fn splitting_below_threshold_continues() {
        assert_eq!(
            splitting(0.5, 1.0, 1.0),
            WeightAdjustment::Continue { new_weight: 0.5 }
        );
    }

    #[test]
    fn importance_forward_splits_into_more_important() {
        let mut r = rng();
        match geometry_importance_adjustment(2.0, 1.0, 3.0, TransportMode::Forward, &mut r) {
            WeightAdjustment::Split {
                n_daughters,
                daughter_weight,
            } => {
                assert_eq!(n_daughters, 3);
                assert!((daughter_weight - 2.0 / 3.0).abs() < 1e-12);
            }
            other => panic!("expected split, got {other:?}"),
        }
    }

    /// The adjoint inverts the ratio: moving 1 → 3 is a roulette that one in
    /// three survives with three times the weight, and 3 → 1 splits in three.
    #[test]
    fn importance_adjoint_is_reversed() {
        let mut r = rng();
        let (n, mut survived) = (30_000, 0);
        for _ in 0..n {
            match geometry_importance_adjustment(2.0, 1.0, 3.0, TransportMode::Adjoint, &mut r) {
                WeightAdjustment::Continue { new_weight } => {
                    assert!((new_weight - 6.0).abs() < 1e-12, "{new_weight}");
                    survived += 1;
                }
                WeightAdjustment::Killed => {}
                other => panic!("unexpected {other:?}"),
            }
        }
        // σ = √(1/3·2/3/30000) = 0.0027.
        let fraction = survived as f64 / n as f64;
        assert!((fraction - 1.0 / 3.0).abs() < 0.011, "survival {fraction}");
        match geometry_importance_adjustment(2.0, 3.0, 1.0, TransportMode::Adjoint, &mut r) {
            WeightAdjustment::Split {
                n_daughters,
                daughter_weight,
            } => {
                assert_eq!(n_daughters, 3);
                assert!((daughter_weight - 2.0 / 3.0).abs() < 1e-12);
            }
            other => panic!("expected split, got {other:?}"),
        }
    }

    /// Splitting must hand on the whole weight at any importance ratio.
    #[test]
    fn importance_splitting_conserves_weight_at_any_ratio() {
        let mut r = rng();
        for mode in [TransportMode::Forward, TransportMode::Adjoint] {
            for ratio in [1.5, 2.4, 2.5] {
                let (old, new) = match mode {
                    TransportMode::Forward => (1.0, ratio),
                    TransportMode::Adjoint => (ratio, 1.0),
                };
                // A mean over draws, so a random daughter count passes too.
                let n = 40_000;
                let carried = (0..n)
                    .map(
                        |_| match geometry_importance_adjustment(2.0, old, new, mode, &mut r) {
                            WeightAdjustment::Split {
                                n_daughters,
                                daughter_weight,
                            } => n_daughters as f64 * daughter_weight,
                            WeightAdjustment::Continue { new_weight } => new_weight,
                            WeightAdjustment::Killed => 0.0,
                        },
                    )
                    .sum::<f64>()
                    / n as f64;
                assert!(
                    (carried / 2.0 - 1.0).abs() < 0.01,
                    "{mode:?} ratio {ratio}: {} of the weight",
                    carried / 2.0
                );
            }
        }
    }

    #[test]
    fn importance_zero_kills() {
        let mut r = rng();
        assert_eq!(
            geometry_importance_adjustment(1.0, 1.0, 0.0, TransportMode::Forward, &mut r),
            WeightAdjustment::Killed
        );
    }

    #[test]
    fn implicit_capture_multiplies_by_scatter_fraction() {
        let w = implicit_capture(1.0, 0.8, 1.0, TransportMode::Forward).unwrap();
        assert!((w - 0.8).abs() < 1e-12);
    }

    #[test]
    fn implicit_capture_errors_on_zero_total() {
        assert_eq!(
            implicit_capture(1.0, 0.0, 0.0, TransportMode::Forward),
            Err(WeightError::NonPositiveTotalXs)
        );
    }

    #[test]
    fn adjoint_initial_weight_handles_zero_source() {
        assert!((adjoint_initial_weight(2.0, 3.0, 0.0) - 6.0).abs() < 1e-12);
        assert!((adjoint_initial_weight(2.0, 3.0, 2.0) - 3.0).abs() < 1e-12);
    }

    #[test]
    fn adjoint_collision_weight_guards_total() {
        assert!((adjoint_collision_weight(1.0, 0.5, 1.0) - 0.5).abs() < 1e-12);
        assert_eq!(adjoint_collision_weight(1.0, 0.5, 0.0), 1.0);
    }
}
