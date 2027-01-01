//! Thin-slab detector scoring for the 1D engine: the energy [MeV × weight] a
//! particle reaching the detector deposits in a slab of `areal_g_cm2` of the
//! detector material.
//!
//! * Protons and ions: one step, `min(S(E)·ρt, E)` at the entry energy.
//! * Electrons: CSDA through the slab (all collision loss if the range is
//!   shorter), with bremsstrahlung photons followed by the photon cascade.
//! * Photons: an analog cascade (free flight against total μ; photoelectric
//!   deposits its expected local energy; Compton and pair secondaries are
//!   followed for up to `DETECTOR_MAX_GENERATIONS`).
//! * Neutrons: the material's kerma factor `k(E)` over the slab, `k·ρt`,
//!   attenuated as `(1 − e^{−Σρt})/(Σρt)` for a slab thick enough to matter
//!   (`PhysicsTables::neutron_kerma`, built per nuclide by `srtc_data::kerma`).

use rand::Rng;

use crate::physics::cuts::ParticleCuts;
use crate::physics::lepton::electron::mechanisms::bremsstrahlung;
use crate::physics::lepton::photon::mechanisms::{compton, pair_production, photoelectric};
use crate::physics::lepton::photon::PhotonProcess;
use crate::physics::secondaries::Secondary;
use crate::physics::tables::PhysicsTables;
use crate::physics::types::{MaterialKind, ParticleKind};

const DETECTOR_STEP_FRACTION: f64 = 0.2;
const DETECTOR_MAX_STEPS: usize = 96;
const DETECTOR_MAX_GENERATIONS: usize = 5;

#[derive(Debug, Clone, Default)]
pub struct DetectorScore {
    pub deposits: Vec<(ParticleKind, f64)>,
    pub escaped: Vec<Secondary>,
}

impl DetectorScore {
    pub fn total_edep_mev(&self) -> f64 {
        self.deposits.iter().map(|(_, edep)| *edep).sum()
    }
}

pub fn score_particle<R: Rng>(
    tables: &PhysicsTables,
    particle: &mut (ParticleKind, f64, f64),
    material: MaterialKind,
    areal_g_cm2: f64,
    cuts: ParticleCuts,
    rng: &mut R,
) -> DetectorScore {
    let mut score = DetectorScore::default();
    if areal_g_cm2 <= 0.0 {
        return score;
    }

    if cuts.is_cut(tables, particle.0, material, particle.1) {
        capture_kinetic_energy(&mut score, *particle);
        *particle = (particle.0, 0.0, 0.0);
        return score;
    }

    match particle.0 {
        ParticleKind::Photon => {
            score = score_photon_cascade(tables, *particle, material, areal_g_cm2, cuts, rng);
        }
        kind if kind.is_charged() => {
            let mut state = *particle;
            let mut brems_photons = Vec::new();
            let edep = if kind == ParticleKind::Electron {
                score_electron_slab(
                    tables,
                    &mut state,
                    material,
                    areal_g_cm2,
                    cuts,
                    rng,
                    &mut brems_photons,
                )
            } else {
                score_heavy_charged_slab(tables, &mut state, kind, material, areal_g_cm2)
            };
            deposit(&mut score, kind, edep);
            for photon in brems_photons {
                let mut cascade = score_photon_cascade(
                    tables,
                    (ParticleKind::Photon, photon.energy_mev, photon.weight),
                    material,
                    areal_g_cm2,
                    cuts,
                    rng,
                );
                score.deposits.append(&mut cascade.deposits);
                score.escaped.append(&mut cascade.escaped);
            }
        }
        kind => {
            let sigma = hadronic::macroscopic_sigma_cm2_g(tables, kind, material, particle.1);
            let tau = sigma * areal_g_cm2;
            let attenuation = if tau > 1.0e-9 {
                (1.0 - (-tau).exp()) / tau
            } else {
                1.0
            };
            let kerma =
                match kind {
                    ParticleKind::Neutron => tables
                        .neutron_kerma(material, particle.1)
                        .unwrap_or_else(|| {
                            panic!(
                                "no neutron kerma for {material:?}: rebuild the pointwise library"
                            )
                        }),
                    // Rustino, the scoring-only test particle, deposits nothing.
                    _ => 0.0,
                };
            deposit(
                &mut score,
                kind,
                kerma * areal_g_cm2 * attenuation * particle.2,
            );
        }
    }

    *particle = (particle.0, 0.0, 0.0);
    score
}

fn score_heavy_charged_slab(
    tables: &PhysicsTables,
    state: &mut (ParticleKind, f64, f64),
    kind: ParticleKind,
    material: MaterialKind,
    areal_g_cm2: f64,
) -> f64 {
    let dedx = tables
        .stopping_power(kind, material, state.1)
        .unwrap_or(0.0);
    if dedx <= 0.0 {
        return 0.0;
    }
    let loss = (dedx * areal_g_cm2).min(state.1);
    state.1 -= loss;
    loss * state.2
}

fn score_electron_slab<R: Rng>(
    tables: &PhysicsTables,
    state: &mut (ParticleKind, f64, f64),
    material: MaterialKind,
    areal_g_cm2: f64,
    cuts: ParticleCuts,
    rng: &mut R,
    brems_photons: &mut Vec<Secondary>,
) -> f64 {
    let energy_in = state.1;
    if energy_in <= 0.0 {
        return 0.0;
    }

    let csda_range = tables
        .csda_range_g_cm2(ParticleKind::Electron, material, energy_in)
        .unwrap_or(f64::INFINITY);

    if csda_range <= areal_g_cm2 {
        let weight = state.2;
        let (collision_loss, radiative_loss) =
            bremsstrahlung::split_continuous_loss(tables, material, energy_in, energy_in);
        state.1 = 0.0;
        let mut brems_state = (ParticleKind::Electron, energy_in, weight);
        bremsstrahlung::sample(
            &mut brems_state,
            material,
            areal_g_cm2.min(csda_range.max(1.0e-12)),
            radiative_loss,
            cuts,
            rng,
            brems_photons,
        );
        return collision_loss * weight;
    }

    let dedx = tables
        .stopping_power(ParticleKind::Electron, material, energy_in)
        .unwrap_or(0.0);
    if dedx <= 0.0 {
        return 0.0;
    }
    let raw_loss = (dedx * areal_g_cm2).min(energy_in);
    let (collision_loss, radiative_loss) =
        bremsstrahlung::split_continuous_loss(tables, material, energy_in, raw_loss);
    state.1 -= collision_loss + radiative_loss;

    bremsstrahlung::sample(
        state,
        material,
        areal_g_cm2,
        radiative_loss,
        cuts,
        rng,
        brems_photons,
    );

    collision_loss * state.2
}

fn score_photon_cascade<R: Rng>(
    tables: &PhysicsTables,
    primary: (ParticleKind, f64, f64),
    material: MaterialKind,
    areal_g_cm2: f64,
    cuts: ParticleCuts,
    rng: &mut R,
) -> DetectorScore {
    let mut score = DetectorScore::default();
    let mut stack = vec![(primary, areal_g_cm2, 0usize)];
    let mut global_steps = 0usize;

    while let Some((mut state, mut remaining, cascade_depth)) = stack.pop() {
        if cascade_depth >= DETECTOR_MAX_GENERATIONS {
            capture_kinetic_energy(&mut score, state);
            continue;
        }

        if cuts.is_cut(tables, state.0, material, state.1) {
            capture_kinetic_energy(&mut score, state);
            continue;
        }

        match state.0 {
            kind if kind.is_charged() => {
                let mut local_steps = 0usize;
                while remaining > 1.0e-8
                    && cuts.is_trackable(tables, kind, material, state.1)
                    && local_steps < DETECTOR_MAX_STEPS
                    && global_steps < DETECTOR_MAX_STEPS * 4
                {
                    local_steps += 1;
                    global_steps += 1;
                    let dedx = tables
                        .stopping_power(kind, material, state.1)
                        .unwrap_or(0.0);
                    if dedx <= 0.0 {
                        break;
                    }
                    let step_g_cm2 =
                        (state.1 * DETECTOR_STEP_FRACTION / dedx).clamp(1.0e-8, remaining);
                    let raw_loss = (dedx * step_g_cm2).min(state.1);
                    let (collision_loss, radiative_loss) =
                        bremsstrahlung::split_continuous_loss(tables, material, state.1, raw_loss);
                    state.1 -= collision_loss + radiative_loss;
                    remaining -= step_g_cm2;
                    deposit(&mut score, kind, collision_loss * state.2);

                    if kind == ParticleKind::Electron {
                        let mut secondaries = Vec::new();
                        bremsstrahlung::sample(
                            &mut state,
                            material,
                            step_g_cm2,
                            radiative_loss,
                            cuts,
                            rng,
                            &mut secondaries,
                        );
                        for secondary in secondaries {
                            stack.push((
                                (secondary.kind, secondary.energy_mev, secondary.weight),
                                remaining,
                                cascade_depth + 1,
                            ));
                        }
                    }

                    if cuts.is_cut(tables, kind, material, state.1) {
                        capture_kinetic_energy(&mut score, state);
                        break;
                    }
                }
                // A charged secondary that reaches the far face deposits its
                // whole remaining energy here rather than escaping — a
                // local-deposition (kerma-like) choice that over-counts for a
                // detector thinner than the secondary's range.
                if remaining <= 1.0e-8 {
                    capture_kinetic_energy(&mut score, state);
                }
            }
            ParticleKind::Photon => {
                let sigma = tables.photon_total_cm2_g(material, state.1).unwrap_or(0.0);
                if sigma <= 0.0 {
                    continue;
                }
                let free_flight = -rng.gen::<f64>().max(1.0e-16).ln() / sigma;
                if free_flight >= remaining {
                    if cuts.is_trackable(tables, ParticleKind::Photon, material, state.1) {
                        score.escaped.push(Secondary {
                            kind: ParticleKind::Photon,
                            energy_mev: state.1,
                            weight: state.2,
                            deposited_mev: 0.0,
                        });
                    } else {
                        capture_kinetic_energy(&mut score, state);
                    }
                    continue;
                }
                remaining -= free_flight;
                let mut secondaries = Vec::new();
                let local_edep = sample_photon_interaction(
                    tables,
                    material,
                    state.1,
                    state.2,
                    cuts,
                    rng,
                    &mut secondaries,
                );
                if local_edep > 0.0 {
                    deposit(&mut score, ParticleKind::Photon, local_edep);
                }
                for secondary in secondaries {
                    stack.push((
                        (secondary.kind, secondary.energy_mev, secondary.weight),
                        remaining,
                        cascade_depth + 1,
                    ));
                }
            }
            _ => {}
        }
    }

    score
}

fn capture_kinetic_energy(score: &mut DetectorScore, state: (ParticleKind, f64, f64)) {
    if state.2 > 0.0 && state.1 > 0.0 {
        deposit(score, state.0, state.1 * state.2);
    }
}

fn deposit(score: &mut DetectorScore, kind: ParticleKind, edep_mev: f64) {
    if edep_mev.is_finite() && edep_mev > 0.0 {
        score.deposits.push((kind, edep_mev));
    }
}

fn sample_photon_interaction<R: Rng>(
    tables: &PhysicsTables,
    material: MaterialKind,
    energy_mev: f64,
    weight: f64,
    cuts: ParticleCuts,
    rng: &mut R,
    out: &mut Vec<Secondary>,
) -> f64 {
    out.clear();
    let Some(process) = tables.sample_photon_process(material, energy_mev, rng) else {
        return 0.0;
    };
    match process {
        PhotonProcess::Photoelectric => photoelectric::expected_edep_mev(energy_mev) * weight,
        PhotonProcess::Compton => {
            compton::interact(energy_mev, weight, cuts, rng, out);
            0.0
        }
        PhotonProcess::PairProduction => {
            pair_production::interact(energy_mev, weight, cuts, rng, out);
            0.0
        }
    }
}

use crate::physics::interaction::hadronic;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::TransportConfig;
    use rand::SeedableRng;

    fn default_cuts() -> ParticleCuts {
        ParticleCuts::from_transport(&TransportConfig::default())
    }

    /// 80 keV photons on 0.0233 g/cm² of silicon: the mean deposit is the
    /// chance to interact times the mean energy an interaction leaves.
    #[test]
    fn photon_deposit_matches_the_energy_transfer() {
        let Ok(tables) = PhysicsTables::load("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        let areal = MaterialKind::Si.density_g_cm3() * 0.01;
        let e = 0.08;
        let mut rng = rand::rngs::StdRng::seed_from_u64(1);
        let n = 1_000_000;
        let (mut sum, mut sq) = (0.0, 0.0);
        for _ in 0..n {
            let mut particle = (ParticleKind::Photon, e, 1.0);
            let edep = score_particle(
                &tables,
                &mut particle,
                MaterialKind::Si,
                areal,
                default_cuts(),
                &mut rng,
            )
            .total_edep_mev();
            sum += edep;
            sq += edep * edep;
        }
        let mean = sum / n as f64;
        let sem = ((sq / n as f64 - mean * mean) / n as f64).sqrt();
        let mu = tables.photon_total_cm2_g(MaterialKind::Si, e).unwrap();
        let want =
            (1.0 - (-mu * areal).exp()) * tables.photon_expected_edep_mev(MaterialKind::Si, e);
        // A scattered photon that interacts again adds under 1%.
        assert!(
            (mean - want).abs() < 4.0 * sem + 0.01 * want,
            "mean deposit {mean:.4e} ± {sem:.1e} MeV vs {want:.4e}"
        );
    }

    #[test]
    fn electron_bremsstrahlung_photons_add_detector_dose() {
        let Ok(tables) = PhysicsTables::load("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        let areal = MaterialKind::Si.density_g_cm3() * 0.05;
        let mut saw_photon_edep = false;
        for seed in 0..64 {
            let mut rng = rand::rngs::StdRng::seed_from_u64(seed);
            let mut particle = (ParticleKind::Electron, 10.0, 1.0);
            let score = score_particle(
                &tables,
                &mut particle,
                MaterialKind::Si,
                areal,
                default_cuts(),
                &mut rng,
            );
            let photon_edep: f64 = score
                .deposits
                .iter()
                .filter(|(kind, _)| *kind == ParticleKind::Photon)
                .map(|(_, edep)| *edep)
                .sum();
            if photon_edep > 0.0 {
                saw_photon_edep = true;
                break;
            }
        }
        assert!(saw_photon_edep, "expected bremsstrahlung photon buildup");
    }

    #[test]
    fn cut_electron_deposits_remaining_energy() {
        let Ok(tables) = PhysicsTables::load("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        let mut rng = rand::rngs::StdRng::seed_from_u64(1);
        let mut particle = (ParticleKind::Electron, 0.002, 1.0);
        let areal = MaterialKind::Si.density_g_cm3() * 0.01;
        let score = score_particle(
            &tables,
            &mut particle,
            MaterialKind::Si,
            areal,
            default_cuts(),
            &mut rng,
        );
        assert!((score.total_edep_mev() - 0.002).abs() < 1e-12);
    }
}
