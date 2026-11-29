use crate::data::nist::NistStoppingPoint;
use crate::physics::interpolate::interpolate_logx_linear_y;
use crate::physics::types::{MaterialKind, ParticleKind};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StoppingMode {
    Total,
    Collision,
}

#[derive(Debug, Clone)]
pub struct StoppingProvider {
    mode: StoppingMode,
    rows: Vec<NistStoppingPoint>,
}

impl StoppingProvider {
    pub fn new(mode: StoppingMode, rows: Vec<NistStoppingPoint>) -> Self {
        Self { mode, rows }
    }

    pub fn stopping_power(
        &self,
        particle: ParticleKind,
        material: MaterialKind,
        energy_mev: f64,
    ) -> Option<f64> {
        let points: Vec<(f64, f64)> = self
            .rows
            .iter()
            .filter(|r| r.particle == particle && r.material == material)
            .map(|r| {
                let y = match self.mode {
                    StoppingMode::Total => r.total_mev_cm2_g,
                    StoppingMode::Collision => r.collision_mev_cm2_g,
                };
                (r.energy_mev, y)
            })
            .collect();
        interpolate_logx_linear_y(&points, energy_mev)
    }
}
