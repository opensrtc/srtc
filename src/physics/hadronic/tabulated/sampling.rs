use rand::Rng;

use super::channels::ReactionChannelCurve;

/// `(channel, σ [barn])` for every channel open at `energy_mev`.
pub fn reaction_channels_at_energy(
    curves: &[ReactionChannelCurve],
    energy_mev: f64,
) -> Vec<(String, f64)> {
    let ln_energy = energy_mev.ln();
    curves
        .iter()
        .filter_map(|curve| {
            curve
                .sigma_barn_at(energy_mev, ln_energy)
                .map(|sigma| (curve.channel.clone(), sigma))
        })
        .collect()
}

/// Sum of σ [barn] over the channels open at `energy_mev`.
pub fn total_sigma_barn(curves: &[ReactionChannelCurve], energy_mev: f64) -> f64 {
    let ln_energy = energy_mev.ln();
    curves
        .iter()
        .filter_map(|curve| curve.sigma_barn_at(energy_mev, ln_energy))
        .sum()
}

/// Pick one open channel with probability σᵢ/Σσ (one uniform draw, walked in
/// the curves' canonical name order so a seed always picks the same channel).
pub fn sample_channel<'a, R: Rng>(
    curves: &'a [ReactionChannelCurve],
    energy_mev: f64,
    rng: &mut R,
) -> Option<&'a str> {
    let total = total_sigma_barn(curves, energy_mev);
    if total <= 0.0 {
        return None;
    }
    let ln_energy = energy_mev.ln();
    let mut pick = rng.gen::<f64>() * total;
    for curve in curves {
        let Some(sigma) = curve.sigma_barn_at(energy_mev, ln_energy) else {
            continue;
        };
        if pick <= sigma {
            return Some(curve.channel.as_str());
        }
        pick -= sigma;
    }
    None
}
