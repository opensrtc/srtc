//! Deterministic 4π ray grid with uniform azimuth and cosine (μ) polar spacing.

use std::f64::consts::PI;

use glam::DVec3;

/// Azimuth × polar ray quadrature over the full sphere.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RayGrid {
    pub n_azimuth: usize,
    pub n_polar: usize,
}

/// One ray direction with its solid-angle weight [sr].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WeightedDirection {
    pub direction: DVec3,
    pub solid_angle_weight: f64,
}

impl RayGrid {
    pub fn new(n_azimuth: usize, n_polar: usize) -> Self {
        Self { n_azimuth, n_polar }
    }

    /// Total number of rays (`n_azimuth * n_polar`).
    pub fn n_rays(&self) -> usize {
        self.n_azimuth.saturating_mul(self.n_polar)
    }

    /// Build unit directions with equal solid-angle weights summing to 4π.
    ///
    /// Polar angle uses midpoint bins uniform in μ = cos θ:
    ///   μᵢ = -1 + (i + ½) · 2/n_polar
    /// Azimuth uses midpoint bins uniform in φ ∈ [0, 2π):
    ///   φⱼ = (j + ½) · 2π/n_azimuth
    pub fn weighted_directions(&self) -> Vec<WeightedDirection> {
        if self.n_azimuth == 0 || self.n_polar == 0 {
            return Vec::new();
        }
        let d_mu = 2.0 / self.n_polar as f64;
        let d_phi = 2.0 * PI / self.n_azimuth as f64;
        let mut rays = Vec::with_capacity(self.n_rays());
        for i in 0..self.n_polar {
            let mu = -1.0 + (i as f64 + 0.5) * d_mu;
            let sin_theta = (1.0 - mu * mu).max(0.0).sqrt();
            for j in 0..self.n_azimuth {
                let phi = (j as f64 + 0.5) * d_phi;
                let direction = DVec3::new(sin_theta * phi.cos(), sin_theta * phi.sin(), mu);
                rays.push(WeightedDirection {
                    direction,
                    solid_angle_weight: d_mu * d_phi,
                });
            }
        }
        rays
    }

    /// Solid-angle weight for a single ray (all rays share the same weight).
    pub fn solid_angle_weight_per_ray(&self) -> f64 {
        if self.n_azimuth == 0 || self.n_polar == 0 {
            return 0.0;
        }
        4.0 * PI / self.n_rays() as f64
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn solid_angle_weights_sum_to_four_pi() {
        let grid = RayGrid::new(180, 90);
        let rays = grid.weighted_directions();
        assert_eq!(rays.len(), 180 * 90);
        let sum: f64 = rays.iter().map(|r| r.solid_angle_weight).sum();
        assert!((sum - 4.0 * PI).abs() < 1e-10, "weight sum {sum} vs 4π");
        for r in &rays {
            assert!((r.direction.length() - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn cosine_polar_bins_are_midpoint_uniform_in_mu() {
        let grid = RayGrid::new(4, 4);
        let rays = grid.weighted_directions();
        let mut mu_values: Vec<f64> = rays.iter().map(|r| r.direction.z).collect();
        mu_values.sort_by(|a, b| b.partial_cmp(a).unwrap());
        mu_values.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
        let expected = [0.75, 0.25, -0.25, -0.75];
        assert_eq!(mu_values.len(), expected.len());
        for (got, exp) in mu_values.iter().zip(expected.iter()) {
            assert!((got - exp).abs() < 1e-12, "μ {got} vs {exp}");
        }
    }

    #[test]
    fn azimuth_bins_evenly_spaced() {
        let grid = RayGrid::new(8, 1);
        let rays = grid.weighted_directions();
        let step = 2.0 * PI / 8.0;
        for (i, ray) in rays.iter().enumerate() {
            let phi = ray.direction.y.atan2(ray.direction.x);
            let phi = if phi < 0.0 { phi + 2.0 * PI } else { phi };
            let expected = (i as f64 + 0.5) * step;
            assert!((phi - expected).abs() < 1e-12, "φ {phi} vs {expected}");
        }
    }
}
