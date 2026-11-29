//! Electron bremsstrahlung for the 1D engine and the deterministic raytrace.
//!
//! * [`split_continuous_loss`] divides a CSDA step's total loss into collision
//!   and radiative parts with the Rossi "800 rule",
//!   `S_rad/S_col ≈ (Z_eff + 1.2)·E/800` (E in MeV). The pointwise library
//!   carries only TOTAL electron stopping (ESTAR collision + radiative summed
//!   when the library is built), so the split is analytic rather than ESTAR's.
//! * [`sample`] emits the radiative part of a step as ONE photon drawn from a
//!   `dN/dk ∝ 1/k` spectrum between the photon cut (at least 0.1 keV) and E,
//!   weighted so its expected energy equals the radiative loss. No angular
//!   distribution: the photon continues along the 1D depth axis.

use rand::Rng;

use crate::physics::cuts::ParticleCuts;
use crate::physics::secondaries::Secondary;
use crate::physics::types::{MaterialKind, ParticleKind};

/// Emit the radiative loss `energy_loss_mev` [MeV] of one step as a weighted
/// photon (pushed to `out`, which is cleared first). `_material` is unused:
/// the spectrum shape is material independent.
pub fn sample<R: Rng>(
    electron: &mut (ParticleKind, f64, f64),
    _material: MaterialKind,
    step_g_cm2: f64,
    energy_loss_mev: f64,
    cuts: ParticleCuts,
    rng: &mut R,
    out: &mut Vec<Secondary>,
) {
    out.clear();
    if electron.0 != ParticleKind::Electron
        || electron.1 <= cuts.electron_energy_cut_mev
        || step_g_cm2 <= 0.0
        || energy_loss_mev <= 0.0
    {
        return;
    }

    // `energy_loss_mev` is the radiative portion of the continuous step already split
    // from collision loss by the caller.
    let radiative_budget = energy_loss_mev;
    if radiative_budget <= 0.0 {
        return;
    }

    let max_photon_energy = electron.1;
    let min_photon_energy = cuts.photon_energy_cut_mev.max(1.0e-4);
    if max_photon_energy <= min_photon_energy {
        return;
    }

    let photon_energy = sample_bremsstrahlung_energy(rng, min_photon_energy, max_photon_energy);
    // Bethe-Heitler photon number spectrum is dN/dk ~ 1/k. Sampling the energy
    // log-uniformly already reproduces that shape (sample frequency ~ 1/k), so
    // the weight must be the *constant* that conserves the radiative energy
    // budget over the [k_min, k_max] band rather than budget/k (which would
    // distort the represented spectrum to dN/dk ~ 1/k^2 and over-soften it,
    // collapsing deep-shield photon penetration).
    let log_span = (max_photon_energy / min_photon_energy).ln();
    let band_energy = max_photon_energy - min_photon_energy;
    if log_span <= 0.0 || band_energy <= 0.0 {
        return;
    }
    let photon_weight = electron.2 * radiative_budget * log_span / band_energy;
    if photon_weight <= 0.0 {
        return;
    }

    out.push(Secondary {
        kind: ParticleKind::Photon,
        energy_mev: photon_energy,
        weight: photon_weight,
        deposited_mev: 0.0,
    });
}

fn sample_bremsstrahlung_energy<R: Rng>(
    rng: &mut R,
    min_energy_mev: f64,
    max_energy_mev: f64,
) -> f64 {
    let log_min = min_energy_mev.ln();
    let log_max = max_energy_mev.ln();
    rng.gen_range(log_min..log_max).exp()
}

fn radiative_fraction(material: MaterialKind, energy_mev: f64) -> f64 {
    // Radiative / collision stopping-power ratio ≈ (Z+1.2)·E/800 (Rossi "800
    // rule", E in MeV); radiative/total = r/(1+r). This replaces the earlier
    // E/(E+E_c) form (E_c = 610/(Z+1.24)): that used the PDG *critical energy*,
    // where S_rad=S_col, in a linear-in-E interpolation that badly over-estimates
    // the radiative fraction at E << E_c — ~1.3× per step and ~2× in integrated
    // radiation yield vs ESTAR (Al ~7.8% → ~6% at 7 MeV). The excess bremsstrahlung
    // inflated deep-shield brem dose (exposed once photon attenuation was fixed) and
    // starved the local collision dose of primary electrons at intermediate depths.
    let z = material.effective_z().max(1.0);
    let r = (z + 1.2) * energy_mev / 800.0;
    (r / (1.0 + r)).clamp(0.0, 0.8)
}

/// Split total continuous energy loss [MeV] into `(collision, radiative)`
/// at the step's entry energy (radiative share capped at 0.8).
pub fn split_continuous_loss(
    material: MaterialKind,
    energy_mev: f64,
    total_loss_mev: f64,
) -> (f64, f64) {
    if total_loss_mev <= 0.0 {
        return (0.0, 0.0);
    }
    let radiative = total_loss_mev * radiative_fraction(material, energy_mev);
    (total_loss_mev - radiative, radiative)
}

pub fn radiation_length_g_cm2(material: MaterialKind) -> f64 {
    let z = material.effective_z().clamp(1.0, 92.0);
    let a = material.atomic_mass_g_mol().max(1.0);
    let log_term = (287.0 / z.sqrt()).ln().max(1.0);
    (716.4 * a / (z * (z + 1.0) * log_term)).clamp(0.1, 1.0e4)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    fn test_cuts() -> ParticleCuts {
        ParticleCuts {
            min_energy_mev: 0.01,
            ion_min_energy_mev_per_nucleon: 0.0, // no ions in a brems test
            electron_energy_cut_mev: 0.01,
            electron_range_cut_um: 0.0,
            photon_energy_cut_mev: 0.01,
        }
    }

    /// The represented bremsstrahlung number spectrum must follow the
    /// Bethe-Heitler `dN/dk ~ 1/k` shape, i.e. `k * dN/dk` is roughly flat
    /// across the band. A `1/k^2` regression (the previous behaviour) would
    /// make `k * dN/dk ~ 1/k` and fall steeply with energy.
    #[test]
    fn bremsstrahlung_number_spectrum_is_one_over_k() {
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        let cuts = test_cuts();
        let electron_energy = 10.0_f64;
        let n_bins = 6;
        let kmin = cuts.photon_energy_cut_mev;
        let kmax = electron_energy;
        let log_lo = kmin.ln();
        let log_hi = kmax.ln();
        let mut weight_per_bin = vec![0.0_f64; n_bins];
        let mut out = Vec::new();
        let mut total_energy = 0.0;
        let budget = 0.05;
        let samples = 200_000;
        for _ in 0..samples {
            let mut electron = (ParticleKind::Electron, electron_energy, 1.0);
            sample(
                &mut electron,
                MaterialKind::Al,
                0.01,
                budget,
                cuts,
                &mut rng,
                &mut out,
            );
            for s in &out {
                total_energy += s.weight * s.energy_mev;
                let frac = (s.energy_mev.ln() - log_lo) / (log_hi - log_lo);
                let bin = ((frac * n_bins as f64) as usize).min(n_bins - 1);
                weight_per_bin[bin] += s.weight;
            }
        }
        // Energy conservation: mean radiated energy per call ~ budget.
        let mean_energy = total_energy / samples as f64;
        // Measured 0.9964–1.0044 of the budget over 4 seeds (sd 0.35%,
        // 2026-11-28); 2% is ~5σ, the old 10% ~30σ.
        assert!(
            (mean_energy - budget).abs() / budget < 0.02,
            "radiated energy per step should match budget: {mean_energy:.4e} vs {budget:.4e}"
        );

        // k * dN/dk in each equal-log bin: dN/dk = W_bin / (k_hi - k_lo),
        // multiplied by bin midpoint -> roughly constant for a 1/k spectrum.
        let mut k_dndk = Vec::new();
        for bin in 0..n_bins {
            let lo = (log_lo + (bin as f64 / n_bins as f64) * (log_hi - log_lo)).exp();
            let hi = (log_lo + ((bin + 1) as f64 / n_bins as f64) * (log_hi - log_lo)).exp();
            let kmid = (lo * hi).sqrt();
            k_dndk.push(kmid * weight_per_bin[bin] / (hi - lo));
        }
        let max = k_dndk.iter().cloned().fold(0.0_f64, f64::max);
        let min = k_dndk.iter().cloned().fold(f64::INFINITY, f64::min);
        // Measured max/min 1.015–1.024 over 4 seeds (2026-11-28: per-bin
        // scatter ~0.5%). A 1/k² regression spreads these bins by orders of
        // magnitude, so 1.06 loses nothing against it and also sees a slope of a
        // few percent per bin, which 1.6 could not.
        assert!(
            min > 0.0 && max / min < 1.06,
            "k*dN/dk should be flat for a 1/k spectrum, got {k_dndk:?}"
        );
    }
}
