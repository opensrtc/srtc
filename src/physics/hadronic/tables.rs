//! [`HadronicTables`]: the runtime form of `hadronic.h5` — per (projectile,
//! material) reaction channels with σ(E), each channel's product rows, and
//! optional absolute yield curves and secondary-energy spectra.
//!
//! Yields and spectra come from ENDF MF6 for evaluated channels and from the
//! Geant4 databases for the `_g4he` (p, n > 200 MeV) and `_g4ion` (light and
//! heavy ion) channels; see the `hadronic` module docs.

use rand::Rng;
use std::collections::HashMap;

use crate::physics::interpolate::LogCurve;
use crate::physics::tables::MaterialScope;
use crate::physics::types::{MaterialKind, ParticleKind, ProductRow, ReactionRow};

use super::tabulated::{
    channels::ReactionChannelCurve, reaction_channels_at_energy, sample_channel, total_sigma_barn,
};

/// Energy-dependent secondary yield curve: `(energy_MeV, multiplicity per
/// reaction)` pairs, sorted by projectile energy. Sourced from ENDF MF6
/// product yields (e.g. proton→neutron) or the Geant4 `_g4he` / `_g4ion`
/// multiplicities.
pub type YieldCurve = Vec<(f64, f64)>;

/// Per-channel absolute secondary yields keyed by product particle.
pub type ChannelYields = Vec<(ParticleKind, YieldCurve)>;

/// Angle-integrated emission spectra for one product (ENDF MF6 LAW=7, or the
/// Geant4 dN/dE' / dN/dx tables): per incident energy, the secondary-energy
/// CDF used to sample an emitted energy.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct EmissionSpectra {
    /// Sorted by incident energy; each entry is `(E_in, [(E', cdf∈[0,1])])`.
    incidents: Vec<(f64, Vec<(f64, f64)>)>,
    /// When true the secondary axis is the VELOCITY RATIO
    /// x = (E'/A') / (E/A) rather than E' in MeV, and [`spawn_products`]
    /// turns a sampled x into E' = x · (E/A) · A' at the actual incident
    /// energy. Ion channels (`*_g4ion`) are written this way: a projectile
    /// fragment sits at x ≈ 1 at every energy, so the nearest tabulated
    /// incident energy gives the right fragment energy instead of one that is
    /// off by the grid spacing. So are the neutron elastic and discrete
    /// inelastic channels (`*_elastic`, `*_inelastic`; x = E'/E), where the
    /// whole energy loss is a few percent of E.
    ///
    /// [`spawn_products`]: crate::physics::hadronic::tabulated::products::spawn_products
    pub velocity_scaled: bool,
}

impl EmissionSpectra {
    /// Build from `(incident_mev, secondary_mev, density)` points: group by
    /// incident energy, integrate the density into a normalised CDF over E'.
    pub fn from_points(points: &[(f64, f64, f64)]) -> Self {
        let mut by_incident: std::collections::BTreeMap<u64, Vec<(f64, f64)>> =
            std::collections::BTreeMap::new();
        for &(e_in, e_p, dens) in points {
            // Key incident energy stably (keV resolution) to group duplicates.
            let key = (e_in * 1.0e3).round() as u64;
            by_incident.entry(key).or_default().push((e_p, dens));
        }
        let mut incidents = Vec::new();
        for (key, mut dist) in by_incident {
            dist.sort_by(|a, b| a.0.total_cmp(&b.0));
            // Cumulative trapezoidal integral → CDF.
            let mut cdf = Vec::with_capacity(dist.len());
            let mut acc = 0.0;
            cdf.push((dist[0].0, 0.0));
            for w in dist.windows(2) {
                let (e0, f0) = w[0];
                let (e1, f1) = w[1];
                acc += 0.5 * (f0 + f1) * (e1 - e0);
                cdf.push((e1, acc));
            }
            if acc > 0.0 {
                for p in &mut cdf {
                    p.1 /= acc;
                }
                incidents.push((key as f64 / 1.0e3, cdf));
            }
        }
        incidents.sort_by(|a, b| a.0.total_cmp(&b.0));
        Self {
            incidents,
            velocity_scaled: false,
        }
    }

    pub fn is_empty(&self) -> bool {
        self.incidents.is_empty()
    }

    /// Sample a secondary energy [MeV] at the given incident energy by inverse-CDF
    /// transform, using the nearest tabulated incident energy.
    pub fn sample<R: Rng>(&self, incident_mev: f64, rng: &mut R) -> Option<f64> {
        if self.incidents.is_empty() {
            return None;
        }
        let cdf = &self
            .incidents
            .iter()
            .min_by(|a, b| {
                (a.0 - incident_mev)
                    .abs()
                    .total_cmp(&(b.0 - incident_mev).abs())
            })?
            .1;
        if cdf.len() < 2 {
            return cdf.first().map(|p| p.0);
        }
        let u: f64 = rng.gen::<f64>();
        for w in cdf.windows(2) {
            let (e0, c0) = w[0];
            let (e1, c1) = w[1];
            if u <= c1 {
                if c1 == c0 {
                    return Some(e0);
                }
                return Some(e0 + (e1 - e0) * (u - c0) / (c1 - c0));
            }
        }
        Some(cdf[cdf.len() - 1].0)
    }
}

/// σ(E) points per (projectile, target material, channel), in file order.
pub type ReactionPoints = HashMap<(ParticleKind, MaterialKind, String), Vec<(f64, f64)>>;

/// Per-channel emission spectra keyed by product particle.
pub type ChannelEmission = Vec<(ParticleKind, EmissionSpectra)>;

/// Reaction data for every (projectile, material) pair in the library.
///
/// Heavy-ion lookups go through [`Self::resolve`] so a fragment isotope with no
/// table of its own reads its same-Z neighbour. Every public query except
/// [`Self::sample_reaction`] and [`Self::curves_for`] resolves internally.
#[derive(Debug, Clone, Default)]
pub struct HadronicTables {
    reaction_curves: HashMap<(ParticleKind, MaterialKind), Vec<ReactionChannelCurve>>,
    products: HashMap<String, Vec<ProductRow>>,
    /// channel → [(product, yield curve)] absolute energy-dependent multiplicities.
    yields: HashMap<String, ChannelYields>,
    /// channel → [(product, emission spectra)] secondary-energy distributions.
    emission: HashMap<String, ChannelEmission>,
    /// Z → mass number of the tabulated heavy-ion projectile for that Z. An
    /// isotope without its own table (a fragment such as ⁵³Mn) reads the same-Z
    /// table at equal energy per nucleon; see [`Self::resolve`].
    ion_isotope_by_z: HashMap<u8, u16>,
    scope: MaterialScope,
}

/// Linear interpolation of a sorted `(energy, value)` curve, clamped to
/// endpoints (constant extrapolation below the first and above the last point).
pub fn interp_curve(curve: &[(f64, f64)], energy_mev: f64) -> f64 {
    if curve.is_empty() {
        return 0.0;
    }
    if energy_mev <= curve[0].0 {
        return curve[0].1;
    }
    for w in curve.windows(2) {
        let (e0, y0) = w[0];
        let (e1, y1) = w[1];
        if energy_mev <= e1 {
            if e1 == e0 {
                return y0;
            }
            return y0 + (y1 - y0) * (energy_mev - e0) / (e1 - e0);
        }
    }
    curve[curve.len() - 1].1
}

impl HadronicTables {
    pub fn from_rows(reactions: Vec<ReactionRow>, product_rows: Vec<ProductRow>) -> Self {
        Self::from_rows_with_yields(reactions, product_rows, HashMap::new(), HashMap::new())
    }

    pub fn from_rows_with_yields(
        reactions: Vec<ReactionRow>,
        product_rows: Vec<ProductRow>,
        yields: HashMap<String, ChannelYields>,
        emission: HashMap<String, ChannelEmission>,
    ) -> Self {
        let mut products: HashMap<String, Vec<ProductRow>> = HashMap::new();
        for row in product_rows {
            products.entry(row.channel.clone()).or_default().push(row);
        }

        let mut reaction_points = ReactionPoints::new();
        for row in reactions {
            reaction_points
                .entry((row.projectile, row.target, row.channel.clone()))
                .or_default()
                .push((row.energy_mev, row.sigma_barn));
        }
        Self::from_grouped(reaction_points, products, yields, emission)
    }

    /// Build from rows already grouped by channel (`library::load_hadronic`).
    pub(super) fn from_grouped(
        reaction_points: ReactionPoints,
        products: HashMap<String, Vec<ProductRow>>,
        yields: HashMap<String, ChannelYields>,
        emission: HashMap<String, ChannelEmission>,
    ) -> Self {
        let mut reaction_curves: HashMap<(ParticleKind, MaterialKind), Vec<ReactionChannelCurve>> =
            HashMap::new();
        for ((projectile, target, channel), mut points) in reaction_points {
            points.sort_by(|a, b| a.0.total_cmp(&b.0));
            reaction_curves
                .entry((projectile, target))
                .or_default()
                .push(ReactionChannelCurve {
                    channel,
                    points: LogCurve::new(&points),
                });
        }
        // E4 determinism (docs/EFFICIENCY_CAMPAIGN.md): the loop above iterates a
        // HashMap, so the channel order inside each curve list followed the
        // per-process SipHash seed — reaction sampling walks this list with RNG,
        // which made the 1D proton dose flip between whole-run values on the
        // same binary. Pin a canonical order.
        for curves in reaction_curves.values_mut() {
            curves.sort_by(|a, b| a.channel.cmp(&b.channel));
        }

        // Ion channels carry velocity-ratio spectra (see `EmissionSpectra`), and
        // so do the two-body neutron channels: their tables are x = E'/E
        // (`srtc_data::evaluated::neutron_two_body_spectra`), for which a
        // neutron's velocity ratio is the same number.
        let mut emission = emission;
        for (channel, list) in emission.iter_mut() {
            if channel.ends_with("_g4ion")
                || channel.ends_with("_elastic")
                || channel.ends_with("_inelastic")
            {
                for (_, spectra) in list.iter_mut() {
                    spectra.velocity_scaled = true;
                }
            }
        }
        // One tabulated isotope per Z is assumed (`ion_frag` tabulates the
        // principal GCR isotope of each Z). If two were present, the one kept
        // here would depend on HashMap iteration order.
        let mut ion_isotope_by_z = HashMap::new();
        for (projectile, _) in reaction_curves.keys() {
            if let ParticleKind::HeavyIon { z, a } = *projectile {
                ion_isotope_by_z.insert(z, a);
            }
        }

        Self {
            reaction_curves,
            products,
            yields,
            emission,
            ion_isotope_by_z,
            scope: MaterialScope::default(),
        }
    }

    /// Tables of a run that reads no reactions: asking for one panics.
    pub(crate) fn without_data(scope: &MaterialScope) -> Self {
        Self {
            scope: scope.clone(),
            ..Self::default()
        }
    }

    /// Mark tables read for `scope`. `ion_isotope_by_z` is the whole library's:
    /// the isotope that stands for a Z does not depend on what a run loads.
    pub(super) fn with_scope(
        mut self,
        scope: &MaterialScope,
        ion_isotope_by_z: HashMap<u8, u16>,
    ) -> Self {
        self.scope = scope.clone();
        self.ion_isotope_by_z = ion_isotope_by_z;
        self
    }

    fn curves(
        &self,
        projectile: ParticleKind,
        target: MaterialKind,
    ) -> Option<&Vec<ReactionChannelCurve>> {
        let found = self.reaction_curves.get(&(projectile, target.library()));
        if found.is_none() {
            self.scope.assert_holds_reactions(target);
        }
        found
    }

    /// The projectile whose table answers for `projectile` on `target`, and the
    /// energy to read it at. Every kind with its own table maps to itself. A
    /// heavy-ion isotope without one (fragments are any isotope) maps to the
    /// tabulated isotope of the same Z at the same energy PER NUCLEON, so its
    /// reaction rate and products are those of its nearest neighbour.
    pub fn resolve(
        &self,
        projectile: ParticleKind,
        target: MaterialKind,
        energy_mev: f64,
    ) -> (ParticleKind, f64) {
        if self.curves(projectile, target).is_some() {
            return (projectile, energy_mev);
        }
        if let ParticleKind::HeavyIon { z, a } = projectile {
            if let Some(&a_tab) = self.ion_isotope_by_z.get(&z) {
                let tab = ParticleKind::HeavyIon { z, a: a_tab };
                if self.curves(tab, target).is_some() {
                    return (tab, energy_mev * f64::from(a_tab) / f64::from(a));
                }
            }
        }
        (projectile, energy_mev)
    }

    /// `(channel, σ [barn])` for every channel open at `energy_mev` [MeV].
    pub fn reaction_channels(
        &self,
        projectile: ParticleKind,
        target: MaterialKind,
        energy_mev: f64,
    ) -> Vec<(String, f64)> {
        let (projectile, energy_mev) = self.resolve(projectile, target, energy_mev);
        let Some(curves) = self.curves(projectile, target) else {
            return Vec::new();
        };
        reaction_channels_at_energy(curves, energy_mev)
    }

    /// Whether the library carries evaluated reaction data for `projectile` on
    /// `target` (any channel at any energy).
    pub fn has_target(&self, projectile: ParticleKind, target: MaterialKind) -> bool {
        let (projectile, _) = self.resolve(projectile, target, 1.0);
        self.curves(projectile, target)
            .is_some_and(|c| !c.is_empty())
    }

    /// Total tabulated reaction σ [barn per atom]; 0 when no table answers
    /// (the caller then decides whether to use the analytic fallback).
    pub fn reaction_sigma_total_barn(
        &self,
        projectile: ParticleKind,
        target: MaterialKind,
        energy_mev: f64,
    ) -> f64 {
        let (projectile, energy_mev) = self.resolve(projectile, target, energy_mev);
        let Some(curves) = self.curves(projectile, target) else {
            return 0.0;
        };
        total_sigma_barn(curves, energy_mev)
    }

    pub fn sample_reaction_products<R: Rng>(
        &self,
        projectile: ParticleKind,
        target: MaterialKind,
        energy_mev: f64,
        rng: &mut R,
    ) -> Option<&[ProductRow]> {
        let (projectile, energy_mev) = self.resolve(projectile, target, energy_mev);
        let curves = self.curves(projectile, target)?;
        let channel = sample_channel(curves, energy_mev, rng)?;
        self.products.get(channel).map(Vec::as_slice)
    }

    /// Sample a reaction channel and return its product rows together with any
    /// absolute energy-dependent yields (e.g. proton→neutron from MF6) and
    /// emission spectra.
    ///
    /// Does NOT apply [`Self::resolve`]: pass the already-resolved projectile
    /// and energy (as `interaction::hadronic::sample_reaction` does), or an
    /// untabulated isotope finds no curves and returns `None`.
    #[allow(clippy::type_complexity)]
    pub fn sample_reaction<R: Rng>(
        &self,
        projectile: ParticleKind,
        target: MaterialKind,
        energy_mev: f64,
        rng: &mut R,
    ) -> Option<(
        &[ProductRow],
        &[(ParticleKind, YieldCurve)],
        &[(ParticleKind, EmissionSpectra)],
    )> {
        let curves = self.curves(projectile, target)?;
        let channel = sample_channel(curves, energy_mev, rng)?;
        let products = self.products.get(channel).map(Vec::as_slice).unwrap_or(&[]);
        let yields = self.yields.get(channel).map(Vec::as_slice).unwrap_or(&[]);
        let emission = self.emission.get(channel).map(Vec::as_slice).unwrap_or(&[]);
        Some((products, yields, emission))
    }

    /// Panics unless `other` holds exactly the same numbers. The product order
    /// inside a channel's yields and spectra is not compared: they are looked
    /// up by product, and that order used to follow the hash seed.
    #[cfg(test)]
    pub(super) fn assert_same(&self, other: &Self) {
        fn same_lists<T: PartialEq>(
            what: &str,
            a: &HashMap<String, Vec<(ParticleKind, T)>>,
            b: &HashMap<String, Vec<(ParticleKind, T)>>,
        ) {
            assert_eq!(a.len(), b.len(), "{what}: channel count");
            for (channel, list) in a {
                let theirs = &b[channel];
                assert_eq!(list.len(), theirs.len(), "{what} of {channel}");
                for (p, x) in list {
                    assert!(
                        theirs.iter().any(|(q, y)| p == q && x == y),
                        "{what} of {channel}: {p:?} differs"
                    );
                }
            }
        }
        assert!(
            self.reaction_curves == other.reaction_curves,
            "reaction curves differ"
        );
        assert!(self.products == other.products, "product rows differ");
        same_lists("yields", &self.yields, &other.yields);
        same_lists("emission", &self.emission, &other.emission);
        assert_eq!(self.ion_isotope_by_z, other.ion_isotope_by_z);
    }

    /// These tables hold exactly `full`'s data for the materials in their scope.
    #[cfg(test)]
    pub(crate) fn assert_part_of(&self, full: &Self) {
        let mut wanted = full.reaction_curves.clone();
        wanted.retain(|(_, m), _| self.scope.holds(*m));
        assert!(!wanted.is_empty(), "no reactions to compare");
        assert!(self.reaction_curves == wanted, "reaction curves differ");
        assert_eq!(self.ion_isotope_by_z, full.ion_isotope_by_z);
        // Particles of a channel come in any order.
        fn part<T: PartialEq>(a: Option<&Vec<T>>, b: Option<&Vec<T>>) -> bool {
            let (a, b) = (a.map_or(&[][..], |v| v), b.map_or(&[][..], |v| v));
            a.len() == b.len() && a.iter().all(|x| b.contains(x))
        }
        for c in wanted.values().flatten().map(|curve| &curve.channel) {
            assert!(self.products.get(c) == full.products.get(c), "{c}");
            assert!(part(self.yields.get(c), full.yields.get(c)), "{c}");
            assert!(part(self.emission.get(c), full.emission.get(c)), "{c}");
        }
    }

    pub fn channel_products(&self, channel: &str) -> &[ProductRow] {
        self.products.get(channel).map(Vec::as_slice).unwrap_or(&[])
    }

    pub fn curves_for(
        &self,
        projectile: ParticleKind,
        target: MaterialKind,
    ) -> Option<&[ReactionChannelCurve]> {
        self.curves(projectile, target).map(Vec::as_slice)
    }
}

#[cfg(test)]
mod ratio_spectra_tests {
    use super::*;

    /// Two-body neutron channels are stored as x = E'/E and must be read as
    /// ratios; every other evaluated channel's spectrum is E' in MeV.
    #[test]
    fn two_body_neutron_channels_are_ratio_spectra() {
        let spectrum = || {
            vec![(
                ParticleKind::Neutron,
                EmissionSpectra::from_points(&[(1.0, 0.98, 1.0), (1.0, 1.0, 1.0)]),
            )]
        };
        let emission: HashMap<String, ChannelEmission> = [
            "neutron_fe_elastic",
            "neutron_fe_inelastic",
            "neutron_fe_misc",
            "neutron_fe_mt91",
        ]
        .into_iter()
        .map(|c| (c.to_string(), spectrum()))
        .collect();
        let tables =
            HadronicTables::from_rows_with_yields(Vec::new(), Vec::new(), HashMap::new(), emission);
        for (channel, ratio) in [
            ("neutron_fe_elastic", true),
            ("neutron_fe_inelastic", true),
            ("neutron_fe_misc", false),
            ("neutron_fe_mt91", false),
        ] {
            assert_eq!(
                tables.emission[channel][0].1.velocity_scaled, ratio,
                "{channel}"
            );
        }
    }
}
