use rand::Rng;

use crate::physics::cuts::ParticleCuts;
use crate::physics::lepton::electron::mechanisms::bremsstrahlung;
use crate::physics::secondaries::Secondary;
use crate::physics::types::{MaterialKind, ParticleKind};

pub fn sample<R: Rng>(
    electron: &mut (ParticleKind, f64, f64),
    material: MaterialKind,
    step_g_cm2: f64,
    energy_loss_mev: f64,
    cuts: ParticleCuts,
    rng: &mut R,
    out: &mut Vec<Secondary>,
) {
    bremsstrahlung::sample(
        electron,
        material,
        step_g_cm2,
        energy_loss_mev,
        cuts,
        rng,
        out,
    );
}
