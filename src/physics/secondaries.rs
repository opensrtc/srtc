use crate::physics::types::ParticleKind;

#[derive(Debug, Clone, Copy)]
pub struct Secondary {
    pub kind: ParticleKind,
    pub energy_mev: f64,
    pub weight: f64,
    pub deposited_mev: f64,
}
