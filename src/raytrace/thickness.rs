//! Solid-angle distribution of shield thickness, expressed in mm of aluminum.
//!
//! The dose runner reports only mean/min/max areal depth, which cannot answer
//! "how much of the sky is thinly shielded?" — the question that decides whether
//! a detector position is acceptable. This module casts the same 4π ray fan the
//! dose estimate uses, converts each ray's areal depth to an aluminum-equivalent
//! thickness, and bins the rays by solid angle.
//!
//! "Aluminum equivalent" here is areal density restated as a length of Al:
//! τ[g/cm²] ÷ ρ_Al, the same convention the dose-depth curves use for their
//! depth axis (see [`crate::raytrace::curve`]). It deliberately ignores the
//! Z-dependence of the stopping power — two materials with equal areal density
//! are not equally good shields — so it is a geometry screen, not a dose claim.

use anyhow::Result;
use rayon::prelude::*;

use crate::physics::MaterialKind;

use super::runner::RaytraceRunner;

/// Aluminum density [g/cm³] used for the mm-Al conversion. Matches
/// `curve::default_curve_density` so the two agree on what "1 mm Al" means.
pub fn al_density_g_cm3() -> f64 {
    MaterialKind::Al.density_g_cm3()
}

/// Areal density [g/cm²] equivalent to 1 mm of aluminum (≈0.26989).
pub fn g_cm2_per_mm_al() -> f64 {
    al_density_g_cm3() * 0.1
}

/// Collapse IEEE negative zero onto positive zero.
///
/// A ray that leaves the model without crossing material can arrive here as
/// `-0.0`, which is numerically identical to `0.0` but formats as
/// `-0.000000e0` and reads like a negative thickness — a physically impossible
/// value that invites a bug hunt for something that is not there.
fn norm_zero(v: f64) -> f64 {
    if v == 0.0 {
        0.0
    } else {
        v
    }
}

/// One bin of the solid-angle-vs-thickness histogram.
#[derive(Debug, Clone, PartialEq)]
pub struct ThicknessBin {
    pub al_equiv_mm_low: f64,
    pub al_equiv_mm_high: f64,
    pub solid_angle_sr: f64,
    /// Fraction of 4π in this bin.
    pub solid_angle_frac: f64,
    /// Fraction of 4π at or below `al_equiv_mm_high`.
    pub cumulative_frac: f64,
}

/// Solid-angle distribution of aluminum-equivalent shield thickness seen from a
/// detector point.
#[derive(Debug, Clone, PartialEq)]
pub struct ThicknessDistribution {
    pub n_rays: usize,
    pub bins: Vec<ThicknessBin>,
    pub min_al_equiv_mm: f64,
    pub max_al_equiv_mm: f64,
    /// Solid-angle-weighted mean.
    pub mean_al_equiv_mm: f64,
}

impl ThicknessDistribution {
    /// Fraction of 4π shielded by less than `mm` of aluminum equivalent.
    ///
    /// Interpolated within the straddling bin, so the answer does not jump when
    /// the bin edges move.
    pub fn fraction_below(&self, mm: f64) -> f64 {
        if mm <= self.min_al_equiv_mm {
            return 0.0;
        }
        if mm > self.max_al_equiv_mm {
            return 1.0;
        }
        let mut below = 0.0;
        for bin in &self.bins {
            if mm >= bin.al_equiv_mm_high {
                below = bin.cumulative_frac;
                continue;
            }
            if mm <= bin.al_equiv_mm_low {
                break;
            }
            // Straddled: assume the bin's solid angle is uniform across it.
            let span = bin.al_equiv_mm_high - bin.al_equiv_mm_low;
            let frac_in = if span > 0.0 {
                (mm - bin.al_equiv_mm_low) / span
            } else {
                1.0
            };
            return below + frac_in * bin.solid_angle_frac;
        }
        below
    }

    /// Aluminum-equivalent thickness below which `q` of 4π lies (q ∈ [0, 1]).
    pub fn quantile_mm(&self, q: f64) -> f64 {
        if q <= 0.0 {
            return self.min_al_equiv_mm;
        }
        if q >= 1.0 {
            return self.max_al_equiv_mm;
        }
        let mut prev = 0.0;
        for bin in &self.bins {
            if bin.cumulative_frac >= q {
                let span = bin.cumulative_frac - prev;
                let frac_in = if span > 0.0 { (q - prev) / span } else { 0.0 };
                return bin.al_equiv_mm_low
                    + frac_in * (bin.al_equiv_mm_high - bin.al_equiv_mm_low);
            }
            prev = bin.cumulative_frac;
        }
        self.max_al_equiv_mm
    }

    pub fn to_csv(&self) -> String {
        let mut s = String::from(
            "al_equiv_mm_low,al_equiv_mm_high,solid_angle_sr,solid_angle_frac,cumulative_frac\n",
        );
        for b in &self.bins {
            s.push_str(&format!(
                "{:.6},{:.6},{:.6e},{:.6e},{:.6e}\n",
                b.al_equiv_mm_low,
                b.al_equiv_mm_high,
                b.solid_angle_sr,
                b.solid_angle_frac,
                b.cumulative_frac
            ));
        }
        s
    }
}

/// Cast the runner's ray fan and bin the per-ray aluminum-equivalent thickness
/// by solid angle. `n_bins` spans min→max thickness linearly.
pub fn thickness_distribution(
    runner: &RaytraceRunner<'_>,
    n_bins: usize,
) -> Result<ThicknessDistribution> {
    let rays = runner.grid.weighted_directions();
    let per_ray: Vec<(f64, f64)> = rays
        .par_iter()
        .map(|ray| {
            runner.path_depth_along_ray(ray).map(|d| {
                (
                    norm_zero(d.total_g_cm2 / g_cm2_per_mm_al()),
                    ray.solid_angle_weight,
                )
            })
        })
        .collect::<Result<Vec<_>>>()?;

    let total_sr: f64 = per_ray.iter().map(|(_, w)| w).sum();
    if per_ray.is_empty() || total_sr <= 0.0 {
        return Ok(ThicknessDistribution {
            n_rays: 0,
            bins: Vec::new(),
            min_al_equiv_mm: 0.0,
            max_al_equiv_mm: 0.0,
            mean_al_equiv_mm: 0.0,
        });
    }

    let min = per_ray
        .iter()
        .map(|(t, _)| *t)
        .fold(f64::INFINITY, f64::min);
    let max = per_ray
        .iter()
        .map(|(t, _)| *t)
        .fold(f64::NEG_INFINITY, f64::max);
    let mean = per_ray.iter().map(|(t, w)| t * w).sum::<f64>() / total_sr;

    let n_bins = n_bins.max(1);
    // A degenerate span (every ray identical) still gets one finite-width bin so
    // the CSV and the quantiles stay well-formed.
    let span = if max > min { max - min } else { 1.0 };
    let width = span / n_bins as f64;
    let mut acc = vec![0.0f64; n_bins];
    for (t, w) in &per_ray {
        let idx = (((t - min) / width).floor() as isize).clamp(0, n_bins as isize - 1) as usize;
        acc[idx] += w;
    }

    let mut bins = Vec::with_capacity(n_bins);
    let mut cumulative = 0.0;
    for (i, sr) in acc.into_iter().enumerate() {
        let frac = sr / total_sr;
        cumulative += frac;
        bins.push(ThicknessBin {
            al_equiv_mm_low: min + i as f64 * width,
            al_equiv_mm_high: min + (i + 1) as f64 * width,
            solid_angle_sr: sr,
            solid_angle_frac: frac,
            cumulative_frac: cumulative,
        });
    }

    Ok(ThicknessDistribution {
        n_rays: per_ray.len(),
        bins,
        min_al_equiv_mm: min,
        max_al_equiv_mm: max,
        mean_al_equiv_mm: mean,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn uniform(min: f64, max: f64, n_bins: usize) -> ThicknessDistribution {
        // Hand-built flat distribution over [min, max] for the pure-math helpers.
        let width = (max - min) / n_bins as f64;
        let frac = 1.0 / n_bins as f64;
        let mut cumulative = 0.0;
        let bins = (0..n_bins)
            .map(|i| {
                cumulative += frac;
                ThicknessBin {
                    al_equiv_mm_low: min + i as f64 * width,
                    al_equiv_mm_high: min + (i + 1) as f64 * width,
                    solid_angle_sr: frac * 4.0 * std::f64::consts::PI,
                    solid_angle_frac: frac,
                    cumulative_frac: cumulative,
                }
            })
            .collect();
        ThicknessDistribution {
            n_rays: n_bins,
            bins,
            min_al_equiv_mm: min,
            max_al_equiv_mm: max,
            mean_al_equiv_mm: 0.5 * (min + max),
        }
    }

    #[test]
    fn one_mm_al_is_the_expected_areal_density() {
        assert!((g_cm2_per_mm_al() - 0.26989).abs() < 1e-5);
    }

    /// A clear line of sight reports zero thickness, never `-0.0` — which is
    /// numerically the same but prints as `-0.000000e0` and reads as a
    /// physically impossible negative thickness.
    #[test]
    fn negative_zero_is_normalised_away() {
        assert!(norm_zero(-0.0).is_sign_positive());
        assert_eq!(format!("{:.6e}", norm_zero(-0.0)), "0.000000e0");
        // Real values pass through untouched, sign included.
        assert_eq!(norm_zero(-3.5), -3.5);
        assert_eq!(norm_zero(3.5), 3.5);
    }

    #[test]
    fn fraction_below_interpolates_within_a_bin() {
        let d = uniform(0.0, 10.0, 10);
        assert!((d.fraction_below(0.0) - 0.0).abs() < 1e-12);
        assert!((d.fraction_below(10.0) - 1.0).abs() < 1e-12);
        assert!((d.fraction_below(5.0) - 0.5).abs() < 1e-12);
        // Halfway through the second bin -> 15% of the sky.
        assert!((d.fraction_below(1.5) - 0.15).abs() < 1e-12);
    }

    #[test]
    fn fraction_below_saturates_outside_the_range() {
        let d = uniform(2.0, 6.0, 4);
        assert_eq!(d.fraction_below(1.0), 0.0);
        assert_eq!(d.fraction_below(99.0), 1.0);
    }

    #[test]
    fn quantile_inverts_fraction_below() {
        let d = uniform(0.0, 10.0, 10);
        for q in [0.05, 0.25, 0.5, 0.9] {
            let mm = d.quantile_mm(q);
            assert!((d.fraction_below(mm) - q).abs() < 1e-9, "q={q} mm={mm}");
        }
    }

    #[test]
    fn csv_has_a_header_and_one_row_per_bin() {
        let csv = uniform(0.0, 4.0, 4).to_csv();
        let lines: Vec<_> = csv.lines().collect();
        assert_eq!(lines.len(), 5);
        assert!(lines[0].starts_with("al_equiv_mm_low,"));
    }
}
