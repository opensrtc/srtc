use crate::physics::interpolate::interpolate_logx_linear_y_sorted;

/// One reaction channel's σ(E): `(energy [MeV], sigma [barn])` sorted by
/// energy. Energy is the projectile's total kinetic energy (not per nucleon).
#[derive(Debug, Clone, PartialEq)]
pub struct ReactionChannelCurve {
    pub channel: String,
    pub points: Vec<(f64, f64)>,
}

impl ReactionChannelCurve {
    pub fn sigma_barn_at(&self, energy_mev: f64) -> Option<f64> {
        // Do not extrapolate above the table's maximum energy — return None so
        // the channel drops out. When every channel has dropped out the total σ
        // is zero and `interaction::hadronic` falls through to the analytic
        // fallback (charged projectiles) or no reaction (neutrons). Below the
        // first point the interpolator clamps to the first σ.
        if let Some(&(max_e, _)) = self.points.last() {
            if energy_mev > max_e {
                return None;
            }
        }
        interpolate_logx_linear_y_sorted(&self.points, energy_mev).filter(|&sigma| sigma > 0.0)
    }
}
