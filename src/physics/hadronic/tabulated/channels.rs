use crate::physics::interpolate::LogCurve;

/// One reaction channel's σ(E): `(energy [MeV], sigma [barn])` sorted by
/// energy. Energy is the projectile's total kinetic energy (not per nucleon).
#[derive(Debug, Clone, PartialEq)]
pub struct ReactionChannelCurve {
    pub channel: String,
    pub points: LogCurve,
}

impl ReactionChannelCurve {
    /// `ln_energy` is `energy_mev.ln()`: a step asks every channel of a pair.
    pub fn sigma_barn_at(&self, energy_mev: f64, ln_energy: f64) -> Option<f64> {
        // Do not extrapolate above the table's maximum energy — return None so
        // the channel drops out. When every channel has dropped out the total σ
        // is zero and `interaction::hadronic` falls through to the analytic
        // fallback (charged projectiles) or no reaction (neutrons). Below the
        // first point the interpolator clamps to the first σ.
        if energy_mev > self.points.last_x()? {
            return None;
        }
        self.points
            .at_ln(energy_mev, ln_energy)
            .filter(|&sigma| sigma > 0.0)
    }
}
