//! Internal (deep-dielectric) charging: electron current density at a detector.
//!
//! The electrons that penetrate a spacecraft's shielding and arrive inside it
//! deposit charge in whatever dielectric they stop in. Whether that charge builds
//! toward an electrostatic discharge is set, to first order, by the **current
//! density** arriving at the location — conventionally quoted in pA/cm².
//!
//! This module is the fold that turns a transported electron spectrum into that
//! number:
//!
//! ```text
//! J [pA/cm²] = Σ over electron groups of  fluence(E) [#/cm²] · q_e  ÷  (averaging_days · 86400 s)
//! ```
//!
//! ## What this is, and what it is not
//!
//! It is the **incident** current density: the rate at which electron charge
//! arrives at a point. It is *not* a net trapped-charge rate — nothing here models
//! which electrons stop inside a given dielectric thickness and which pass through,
//! and there is no field solver, no conductivity, and no leakage. A real
//! internal-charging assessment (DICTAT, NUMIT, FLUMIC-class) takes a current
//! density like this one as its *input*. This is the transport half of that.
//!
//! No threshold is applied. The number is reported and the comparison against
//! whatever criterion a program uses is left to the reader — deliberately, because
//! the handbook figures in circulation ("0.1 pA/cm²") are order-of-magnitude
//! screening values whose derivation assumes a particular accumulation time and
//! dielectric, and stamping a pass/fail on a transport result would imply more than
//! the transport knows.
//!
//! ## Units, and the averaging window
//!
//! A current is a rate, so this fold only means anything against a span of time.
//!
//! When the source spectrum is a **flux**, SRTC's per-day convention supplies that
//! span for free: the transported per-group weights already carry the external
//! fluence integral (the same convention that makes the dose tally come out in
//! rad/day — see `docs/DISPLACEMENT_DAMAGE.md`), so the arriving fluence *is* a
//! per-day rate and the current is that rate divided by 86400 s.
//!
//! When the source spectrum is a **fluence** — already time-integrated, which is
//! what SRTC does with a spectrum the user marked that way — there is no such span
//! in the numbers, and one has to be supplied. `averaging_days` is it: the window
//! the fluence was accumulated over, so the result is the *average* current density
//! across that window. Getting this wrong is not subtle; a 5-year mission fluence
//! divided by one day overstates the current by ~1800×.
//!
//! There is no safe default for that case, which is why `averaging_days` is an
//! explicit argument rather than an assumption buried here. A flux source passes
//! `1.0` and gets the per-day rate; a fluence source must pass its real duration.
//!
//! Following the `flux_note` precedent in `io::hi_env`, the conversion factor, the
//! energy cut and the averaging window are always *reported* alongside the value
//! rather than applied silently — a unit factor nobody can see is how a result ends
//! up wrong by orders of magnitude with nothing to point at.

use serde::Serialize;

use crate::{ELEMENTARY_CHARGE_C, SECONDS_PER_DAY};

/// Current density [pA/cm²] produced by a fluence rate of 1 #/(cm²·day).
///
/// `q_e [C] × 1e12 [pA/A] ÷ 86400 [s/day]` = 1.854371e-12. Derived from the SI
/// constants rather than written as a literal, so there is exactly one place the
/// arithmetic lives.
pub const PA_CM2_PER_PER_CM2_DAY: f64 = ELEMENTARY_CHARGE_C * 1.0e12 / SECONDS_PER_DAY;

/// Default lower energy cut [MeV] for the charging integral.
///
/// 100 keV is the conventional dividing line between the surface-charging regime
/// (thermal/plasma electrons, which stop in the outer surface and are a NASCAP-class
/// problem — see `docs/PLASMA_SPECTRA.md`) and the penetrating electrons that drive
/// deep-dielectric charging. It is also comfortably above the 3D multigroup
/// transport's ~1 keV floor, so the integral is not sensitive to where that floor
/// happens to sit.
pub const DEFAULT_EMIN_MEV: f64 = 0.1;

/// Default averaging window [days].
///
/// One day is right — and only right — for SRTC's native per-day flux convention,
/// where the arriving fluence already *is* a daily rate. It is the wrong answer for
/// a time-integrated fluence source, which is why callers that can tell the
/// difference must pass the real duration instead of leaning on this.
pub const DEFAULT_AVERAGING_DAYS: f64 = 1.0;

/// Electron current density at one detector, with the assumptions that produced it.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ChargingResult {
    /// Incident electron current density [pA/cm²], averaged over `averaging_days`.
    pub current_pa_cm2: f64,
    /// The integrated electron fluence behind it [#/cm²], accumulated over the
    /// averaging window — the transport result before any unit conversion, so a
    /// reader can redo the arithmetic. For the per-day flux convention
    /// (`averaging_days = 1`) this is the daily fluence.
    pub electron_fluence_per_cm2: f64,
    /// Window the fluence was accumulated over [days], which the current is
    /// averaged across. 1.0 for a per-day flux source.
    pub averaging_days: f64,
    /// Lower energy cut actually applied [MeV].
    pub emin_mev: f64,
    /// How many electron groups were above the cut and contributed.
    pub groups_used: usize,
    /// Human-readable statement of the conversion and the cut — the `flux_note`
    /// pattern from `io::hi_env`. Always carried with the value.
    pub note: String,
}

/// Fold a transported spectrum's electron block into an incident current density.
///
/// `flux` is the coupled per-group fluence rate [#/cm²/day] in SRTC's combined-group
/// order (electron, then photon, then hadron, then neutron), and `energy_mev` the
/// matching per-group midpoint energies — exactly the `flux` and `groups.energy_mev`
/// arrays the 3D tally writes. Only the leading `n_electron` entries are read; the
/// photon, hadron and neutron blocks carry no charge current and are ignored.
///
/// `averaging_days` is the span the arriving fluence was accumulated over — 1.0 for
/// SRTC's per-day flux convention, the real mission duration for a time-integrated
/// fluence source. See the module docs.
///
/// Returns `None` when there is no electron block to fold, when the two slices are
/// too short to cover it, or when `averaging_days` is not a positive finite number —
/// a missing answer rather than a zero or an infinity, because zero current, "this
/// run tallied no electrons" and "nobody said over what time" are different claims.
pub fn electron_current_density(
    flux: &[f64],
    energy_mev: &[f64],
    n_electron: usize,
    emin_mev: f64,
    averaging_days: f64,
) -> Option<ChargingResult> {
    if n_electron == 0 || flux.len() < n_electron || energy_mev.len() < n_electron {
        return None;
    }
    if !averaging_days.is_finite() || averaging_days <= 0.0 {
        return None;
    }
    let emin = emin_mev.max(0.0);
    let mut fluence = 0.0;
    let mut groups_used = 0usize;
    for g in 0..n_electron {
        let e = energy_mev[g];
        let phi = flux[g];
        // Guard the tally rather than trusting it: a NaN from an empty-statistics
        // group would otherwise poison the whole sum silently.
        if !e.is_finite() || !phi.is_finite() || e < emin || phi <= 0.0 {
            continue;
        }
        fluence += phi;
        groups_used += 1;
    }
    let current = fluence * PA_CM2_PER_PER_CM2_DAY / averaging_days;
    let window = if averaging_days == 1.0 {
        "over 1 day (per-day flux convention)".to_string()
    } else {
        format!("averaged over {averaging_days} days")
    };
    Some(ChargingResult {
        current_pa_cm2: current,
        electron_fluence_per_cm2: fluence,
        averaging_days,
        emin_mev: emin,
        groups_used,
        note: format!(
            "incident electron current density: fluence #/cm² × q_e ÷ ({averaging_days} \
             × 86400 s) → pA/cm² (factor {PA_CM2_PER_PER_CM2_DAY:.6e} per #/(cm²·day)), \
             {window}; electron groups below {emin:.4} MeV excluded; incident current \
             only — no deposition, conductivity or leakage model, and no threshold applied"
        ),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Pin the conversion constant against SI, computed by hand here rather than
    /// from anything the module does.
    ///
    /// `src/raytrace/let_spectrum.rs` carries the cautionary tale for why: an
    /// earlier LET conversion was 56× wrong because the assertion and the
    /// implementation made the same scaling mistake, so the test agreed with the bug.
    /// The expected value below is written out from `q_e = 1.602176634e-19 C`
    /// (exact by the SI definition), `1e12 pA/A` and `86400 s/day` and nothing else.
    #[test]
    fn conversion_constant_matches_si_definition() {
        let expected = 1.602_176_634e-19 * 1.0e12 / 86_400.0;
        assert!(
            (PA_CM2_PER_PER_CM2_DAY - expected).abs() / expected < 1e-9,
            "pA/cm² per #/(cm²·day) is {PA_CM2_PER_PER_CM2_DAY:.9e}, expected \
             {expected:.9e}. If this changed deliberately, update the documented \
             factor in docs/INTERNAL_CHARGING.md too."
        );
        // The reference point quoted in the docs.
        let j = 1.0e10 * PA_CM2_PER_PER_CM2_DAY;
        assert!(
            (j - 0.018_543_71).abs() < 1e-7,
            "1e10 e/cm²/day should be 0.0185 pA/cm², got {j:.6}"
        );
    }

    #[test]
    fn folds_electron_block_above_the_cut() {
        // 3 electron groups, then a photon group that must not contribute.
        let energy = [0.05, 0.5, 5.0, 1.0];
        let flux = [1.0e9, 2.0e9, 3.0e9, 9.9e12];
        let r = electron_current_density(&flux, &energy, 3, 0.1, 1.0).unwrap();
        // The 0.05 MeV group is below the cut.
        let expected_fluence = 2.0e9 + 3.0e9;
        assert!((r.electron_fluence_per_cm2 - expected_fluence).abs() / expected_fluence < 1e-9);
        let expected = expected_fluence * 1.602_176_634e-19 * 1.0e12 / 86_400.0;
        assert!(
            (r.current_pa_cm2 - expected).abs() / expected < 1e-9,
            "got {} expected {expected}",
            r.current_pa_cm2
        );
        assert_eq!(r.groups_used, 2);
        assert_eq!(r.emin_mev, 0.1);
        assert_eq!(r.averaging_days, 1.0);
    }

    /// The whole point of the window: the same arriving fluence spread over a longer
    /// span is a proportionally smaller average current. A mission fluence charged
    /// against one day is the failure mode this exists to prevent.
    #[test]
    fn averaging_window_divides_the_current() {
        let flux = [4.0e9, 6.0e9];
        let energy = [0.5, 2.0];
        let one = electron_current_density(&flux, &energy, 2, 0.1, 1.0).unwrap();
        let five_years = electron_current_density(&flux, &energy, 2, 0.1, 1825.0).unwrap();
        // Fluence is a transport result and does not move with the window.
        assert_eq!(
            one.electron_fluence_per_cm2,
            five_years.electron_fluence_per_cm2
        );
        let ratio = one.current_pa_cm2 / five_years.current_pa_cm2;
        assert!((ratio - 1825.0).abs() / 1825.0 < 1e-9, "ratio was {ratio}");
        assert_eq!(five_years.averaging_days, 1825.0);
        assert!(
            five_years.note.contains("averaged over 1825 days"),
            "{}",
            five_years.note
        );
    }

    /// A window of zero, a negative one, or a NaN is a caller that does not know the
    /// duration. That must be a missing answer, never an infinite current.
    #[test]
    fn a_nonpositive_window_has_no_answer() {
        for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(
                electron_current_density(&[1.0e9, 1.0e9], &[0.5, 2.0], 2, 0.1, bad).is_none(),
                "averaging_days = {bad} should produce no result"
            );
        }
    }

    #[test]
    fn cut_is_reported_in_the_note() {
        let r = electron_current_density(&[1.0e9, 1.0e9], &[0.5, 2.0], 2, 1.25, 1.0).unwrap();
        assert!(r.note.contains("1.2500 MeV"), "note was: {}", r.note);
        assert!(
            r.note.contains("no threshold applied"),
            "note was: {}",
            r.note
        );
        assert!(
            r.note.contains("per-day flux convention"),
            "note was: {}",
            r.note
        );
        assert_eq!(r.groups_used, 1);
    }

    /// Only the electron block carries current: the same flux vector read with a
    /// zero-length electron block must produce no answer at all, not a zero.
    #[test]
    fn other_species_blocks_never_contribute() {
        assert!(electron_current_density(&[1.0e12; 4], &[1.0; 4], 0, 0.1, 1.0).is_none());
        // A block longer than the data is a malformed tally, not an empty one.
        assert!(electron_current_density(&[1.0e9], &[1.0], 4, 0.1, 1.0).is_none());
    }

    /// A run that tallied electrons but none above the cut is a real zero — it
    /// must report, not vanish, so the user can see the cut is doing the work.
    #[test]
    fn all_groups_below_the_cut_is_a_reported_zero() {
        let r = electron_current_density(&[1.0e9, 2.0e9], &[0.01, 0.02], 2, 0.1, 1.0).unwrap();
        assert_eq!(r.current_pa_cm2, 0.0);
        assert_eq!(r.groups_used, 0);
    }

    /// Non-finite entries in a sparsely-sampled group must not poison the sum.
    #[test]
    fn non_finite_groups_are_skipped() {
        let r = electron_current_density(&[f64::NAN, 2.0e9], &[0.5, 1.0], 2, 0.1, 1.0).unwrap();
        assert!(r.current_pa_cm2.is_finite());
        assert_eq!(r.groups_used, 1);
    }
}
