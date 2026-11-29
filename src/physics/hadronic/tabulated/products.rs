use rand::Rng;

use crate::physics::hadronic::tables::{interp_curve, EmissionSpectra, YieldCurve};
use crate::physics::types::{ParticleKind, ProductRow};

/// Spawn secondary particles from a reaction's product rows.
///
/// `projectile` and `projectile_energy_mev` are the kind and energy the table
/// was read at (after [`HadronicTables::resolve`]); yields and spectra are
/// interpolated at that energy. Output rows are `(kind, energy [MeV], weight)`,
/// every energy floored at `min_energy_mev` rather than dropped.
///
/// Three refinements apply when the channel carries the data for a product:
/// - **Yield** `y(E)` (absolute multiplicity, e.g. proton→neutron): the product
///   is emitted with `weight = parent_weight × y(E)` — a true multiplicity that
///   can exceed 1 (high-energy spallation cascade). Products without a yield
///   keep the weight-conserving split (parent weight shared by relative
///   `multiplicity`).
/// - **Emission spectrum**: the secondary energy is sampled from the MF6 LAW=7
///   angle-integrated distribution at the nearest tabulated incident energy,
///   instead of the crude `energy_fraction × E`. A velocity-scaled spectrum (ion channels) samples
///   x = (E'/A')/(E/A) and returns E' = x · (E/A) · A', using `projectile`'s A.
/// - **Heavy fragments** (`HeavyIon` products with a yield curve, the ion
///   channels' projectile fragments): ONE is drawn per reaction with probability
///   yᵢ(E)/Σy and weight `parent × Σy`, at `energy_fraction × E`. The mean count
///   of every fragment species is the same as spawning each with weight yᵢ, but
///   a reaction makes one heavy track instead of dozens of fractional ones that
///   would each react again.
///
/// [`HadronicTables::resolve`]: crate::physics::hadronic::HadronicTables::resolve
#[allow(clippy::too_many_arguments)]
pub fn spawn_products<R: Rng>(
    projectile: ParticleKind,
    products: &[ProductRow],
    yields: &[(ParticleKind, YieldCurve)],
    emission: &[(ParticleKind, EmissionSpectra)],
    projectile_energy_mev: f64,
    weight: f64,
    min_energy_mev: f64,
    rng: &mut R,
    out: &mut Vec<(ParticleKind, f64, f64)>,
) {
    out.clear();
    let yield_for = |p: ParticleKind| -> Option<&YieldCurve> {
        yields.iter().find(|(prod, _)| *prod == p).map(|(_, c)| c)
    };
    let spectrum_for = |p: ParticleKind| -> Option<&EmissionSpectra> {
        emission.iter().find(|(prod, _)| *prod == p).map(|(_, s)| s)
    };

    // Normalisation for the weight-split group excludes products that carry an
    // absolute yield curve (those use their true multiplicity instead).
    let split_norm: f64 = products
        .iter()
        .filter(|p| yield_for(p.product).is_none())
        .map(|p| p.multiplicity.max(0.0))
        .sum();

    let projectile_a = f64::from(projectile.to_ion().a.max(1));
    let is_fragment = |p: &ProductRow| {
        matches!(p.product, ParticleKind::HeavyIon { .. }) && yield_for(p.product).is_some()
    };

    // Heavy fragments: one categorical draw per reaction.
    let fragment_yields: Vec<(usize, f64)> = products
        .iter()
        .enumerate()
        .filter(|(_, p)| is_fragment(p))
        .map(|(i, p)| {
            let y = yield_for(p.product).map_or(0.0, |c| interp_curve(c, projectile_energy_mev));
            (i, y.max(0.0))
        })
        .collect();
    let total_fragments: f64 = fragment_yields.iter().map(|(_, y)| y).sum();
    if total_fragments > 0.0 {
        let mut pick = rng.gen::<f64>() * total_fragments;
        let mut chosen = fragment_yields.last().map(|(i, _)| *i);
        for &(i, y) in &fragment_yields {
            if pick < y {
                chosen = Some(i);
                break;
            }
            pick -= y;
        }
        if let Some(i) = chosen {
            let p = &products[i];
            let energy = (projectile_energy_mev * p.energy_fraction).max(min_energy_mev);
            out.push((p.product, energy, weight * total_fragments));
        }
    }

    for product in products {
        if is_fragment(product) {
            continue;
        }
        // Secondary energy: sample the MF6 emission spectrum when present,
        // otherwise fall back to the tabulated energy fraction.
        let energy_mev = spectrum_for(product.product)
            .and_then(|s| {
                let v = s.sample(projectile_energy_mev, rng)?;
                if s.velocity_scaled {
                    // A' = 1 for photons and neutrons (`to_ion`), which is what
                    // the ion tables mean: γ is tabulated as E'/(E/A).
                    let a_out = f64::from(product.product.to_ion().a.max(1));
                    Some(v * projectile_energy_mev / projectile_a * a_out)
                } else {
                    Some(v)
                }
            })
            .unwrap_or(projectile_energy_mev * product.energy_fraction)
            .max(min_energy_mev);

        if let Some(curve) = yield_for(product.product) {
            // Absolute energy-dependent multiplicity.
            let y = interp_curve(curve, projectile_energy_mev).max(0.0);
            if y > 0.0 {
                out.push((product.product, energy_mev, weight * y));
            }
        } else if split_norm > 0.0 {
            let share = product.multiplicity.max(0.0) / split_norm;
            if share > 0.0 {
                out.push((product.product, energy_mev, weight * share));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::physics::hadronic::tables::EmissionSpectra;
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    fn row(product: ParticleKind, energy_fraction: f64) -> ProductRow {
        ProductRow {
            channel: "ion_6_12_Al_g4ion".into(),
            product,
            multiplicity: 1.0,
            energy_fraction,
        }
    }

    #[test]
    fn one_heavy_fragment_per_reaction_preserves_mean_yields() {
        // Two fragment species with yields 0.3 and 0.1: each reaction emits
        // exactly one heavy track of weight 0.4, and over many reactions the
        // species split 3:1 — the same mean counts as spawning both.
        let b11 = ParticleKind::HeavyIon { z: 5, a: 11 };
        let be9 = ParticleKind::HeavyIon { z: 4, a: 9 };
        let products = vec![row(b11, 0.9), row(be9, 0.7)];
        let yields = vec![
            (b11, vec![(1.0, 0.3), (1e6, 0.3)]),
            (be9, vec![(1.0, 0.1), (1e6, 0.1)]),
        ];
        let carbon = ParticleKind::HeavyIon { z: 6, a: 12 };
        let mut rng = ChaCha8Rng::seed_from_u64(3);
        let (mut n_b, mut n_be, mut out) = (0.0, 0.0, Vec::new());
        let n = 40_000;
        for _ in 0..n {
            spawn_products(
                carbon,
                &products,
                &yields,
                &[],
                1200.0,
                1.0,
                0.0,
                &mut rng,
                &mut out,
            );
            assert_eq!(out.len(), 1, "exactly one heavy fragment per reaction");
            let (kind, e, w) = out[0];
            assert!((w - 0.4).abs() < 1e-12);
            if kind == b11 {
                n_b += w;
                assert!((e - 1080.0).abs() < 1e-9);
            } else {
                n_be += w;
            }
        }
        // Binomial scatter of each mean: 0.4·sqrt(0.75·0.25/n) = 8.7e-4 at
        // n = 40 000; measured |dev| ≤ 5.5e-4 over 4 seeds (2026-11-28). 3.5e-3
        // is 4σ (the old 0.01 was 11σ, and 10% of the Be-9 yield).
        assert!(
            (n_b / n as f64 - 0.3).abs() < 3.5e-3,
            "B-11 {}",
            n_b / n as f64
        );
        assert!(
            (n_be / n as f64 - 0.1).abs() < 3.5e-3,
            "Be-9 {}",
            n_be / n as f64
        );
    }

    #[test]
    fn velocity_scaled_spectra_follow_the_projectile_speed() {
        // A spectrum peaked at x = 1 must give an alpha 4 × (E/A) at any E,
        // even when the only tabulated incident energy is far away.
        let mut spectra = EmissionSpectra::from_points(&[
            (1200.0, 0.99, 0.0),
            (1200.0, 1.0, 1.0),
            (1200.0, 1.01, 0.0),
        ]);
        spectra.velocity_scaled = true;
        let carbon = ParticleKind::HeavyIon { z: 6, a: 12 };
        let products = vec![row(ParticleKind::Alpha, 0.5)];
        let yields = vec![(ParticleKind::Alpha, vec![(1.0, 1.0), (1e6, 1.0)])];
        let emission = vec![(ParticleKind::Alpha, spectra)];
        let mut rng = ChaCha8Rng::seed_from_u64(9);
        let mut out = Vec::new();
        for e in [600.0, 1200.0, 6000.0] {
            spawn_products(
                carbon, &products, &yields, &emission, e, 1.0, 0.0, &mut rng, &mut out,
            );
            let (_, ea, _) = out[0];
            let expect = 4.0 * e / 12.0;
            // The emission spectrum is a triangle on x = 0.99–1.01, so the
            // deviation is bounded by 1% by construction (measured up to 0.998%
            // over 4 seeds, 2026-11-28); 1.25% leaves room for interpolation.
            assert!(
                (ea / expect - 1.0).abs() < 0.0125,
                "E={e}: alpha {ea} vs {expect}"
            );
        }
    }

    #[test]
    fn ion_spelling_parses() {
        use std::str::FromStr;
        assert_eq!(
            ParticleKind::from_str("ion:26:56").unwrap(),
            ParticleKind::HeavyIon { z: 26, a: 56 }
        );
        assert_eq!(
            ParticleKind::from_str("ion:2:4").unwrap(),
            ParticleKind::Alpha
        );
        assert!(ParticleKind::from_str("ion:0:1").is_err());
        assert!(ParticleKind::from_str("ion:6").is_err());
    }
}
