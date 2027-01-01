//! Dose response of a point detector that stands for a real one of finite size.
//!
//! A point adjoint is born with "dose per unit fluence" for every particle that
//! can arrive. For photons that used to be the kerma: all the energy they hand
//! to electrons. Kerma is the dose only when as many electrons enter the
//! detector as leave it, which fails in three ways (issue #114):
//!
//! - behind iron or tungsten the wall sends in far more electrons than silicon
//!   would, 2–7 times the kerma dose in a 100 µm detector;
//! - those same electrons are followed by the electron pass (adjoint electron →
//!   photon → electron), so adding a kerma counts energy twice;
//! - a detector millimetres across shades its own inside from 10–30 keV photons.
//!
//! So the photon response here is only what a photon deposits by interacting
//! INSIDE the detector, and every electron that arrives, whatever made it, is
//! scored by the electron response. Together they are the whole dose, each
//! joule once, with no equilibrium assumed.
//!
//! The detector is a ball whose mean chord is `detector_areal_g_cm2`, in an
//! isotropic field. Against Geant4 with such a ball (100 µm of silicon, trapped
//! electrons) see `tests/adjoint_electron_deep_dose.rs`.

use crate::adjoint::MultigroupData;
use crate::physics::lepton::photon::mechanisms::{compton, pair_production};
use crate::physics::{MaterialKind, ParticleKind, PhysicsTables};
use srtc_data::MultigroupMatrices;

/// Share of its energy an electron too slow to cross a detector takes back out
/// with it: `(Z, share)`, isotropic field on a ball. This and
/// [`CROSSING_CURVE`] are Geant4 11.4 (FTFP_BERT_EMZ) results for 50 keV–5 MeV
/// electrons on bare balls of polyethylene, water, Al, Si, Fe, Cu, GaAs, CdTe
/// and W with mean chords of 0.0233 and 0.155 g/cm² (2026-12-25). `Z` is the
/// material's scattering charge. The share is the same at every energy and size
/// where the electron stops.
const ELECTRON_ALBEDO: [(f64, f64); 9] = [
    (4.75, 0.111),
    (6.6, 0.137),
    (13.0, 0.223),
    (14.0, 0.233),
    (26.0, 0.335),
    (29.0, 0.352),
    (32.0, 0.368),
    (50.0, 0.444),
    (74.0, 0.505),
];

/// Deposit against the most an electron of its energy can leave,
/// `x = S·chord / (1 − albedo)E → y = deposit / (1 − albedo)E`, S the collision
/// stopping power. One curve serves all nine materials. Fast electrons leave
/// less than `x` (their knock-on electrons escape), slowing ones more (their
/// path bends).
const CROSSING_CURVE: [(f64, f64); 14] = [
    (0.01, 0.0079),
    (0.023, 0.0208),
    (0.046, 0.0418),
    (0.1, 0.096),
    (0.155, 0.148),
    (0.19, 0.195),
    (0.32, 0.35),
    (0.66, 0.74),
    (1.0, 0.865),
    (1.28, 0.91),
    (2.3, 0.96),
    (3.2, 0.97),
    (6.6, 0.99),
    (20.0, 1.0),
];

/// Midpoint nodes in radius and in direction cosine.
const NODES: usize = 24;

/// Linear in `ln x` through `table`, held at its ends.
fn interpolate(table: &[(f64, f64)], x: f64) -> f64 {
    let i = table
        .partition_point(|(tx, _)| *tx <= x)
        .clamp(1, table.len() - 1);
    let ((x0, y0), (x1, y1)) = (table[i - 1], table[i]);
    y0 + ((x / x0).ln() / (x1 / x0).ln()).clamp(0.0, 1.0) * (y1 - y0)
}

/// Energy an arriving electron of `e_mev` leaves in the ball per unit fluence
/// [MeV·cm²/g]. Follows the Geant4 runs it is read from within 15%, nearly
/// everywhere within 8%. The older `min(S·t, E)` reads 1.3 times Geant4 for
/// every electron that stops in silicon and twice in tungsten.
pub fn electron_response(
    tables: &PhysicsTables,
    material: MaterialKind,
    mean_chord_g_cm2: f64,
    e_mev: f64,
) -> f64 {
    let chord = mean_chord_g_cm2.max(1.0e-30);
    let total = tables
        .stopping_power(ParticleKind::Electron, material, e_mev)
        .unwrap_or(0.0);
    let radiated = tables
        .electron_radiative_fraction(material, e_mev)
        .unwrap_or(0.0);
    let collision = total * (1.0 - radiated);
    if collision <= 0.0 {
        return 0.0;
    }
    let z = material.electron_constants().scattering_z();
    let most = (1.0 - interpolate(&ELECTRON_ALBEDO, z)) * e_mev / chord;
    let x = collision / most;
    let ratios = CROSSING_CURVE.map(|(x, y)| (x, y / x));
    let y = if x >= 1.0 {
        interpolate(&CROSSING_CURVE, x)
    } else {
        x * interpolate(&ratios, x)
    };
    most * y
}

/// [`MultigroupData::detector_response`] with the electron and photon groups
/// replaced by what each leaves in a detector of this size.
pub fn point_detector_response(
    m: &MultigroupMatrices,
    tables: &PhysicsTables,
    material: MaterialKind,
    detector_areal_g_cm2: f64,
) -> Vec<f64> {
    let mut r = MultigroupData::detector_response(m, tables, material, detector_areal_g_cm2);
    let groups = MultigroupData::electron_structure(m);
    for g in 0..m.n_e() {
        r[m.electron_base() + g] = electron_response(
            tables,
            material,
            detector_areal_g_cm2,
            groups.midpoint_energy(g) / 1.0e6,
        );
    }
    let groups = MultigroupData::photon_structure(m);
    for g in 0..m.n_g() {
        r[m.photon_base() + g] = photon_response(
            tables,
            material,
            detector_areal_g_cm2,
            groups.midpoint_energy(g) / 1.0e6,
        );
    }
    r
}

/// Energy a photon of `e_mev` leaves in the ball per unit fluence [MeV·cm²/g].
///
/// `mean chord = 4R/3`, everything in g/cm². At radius `ρ` the isotropic field
/// is attenuated over the way in; the electrons made there leave behind what
/// they lose on a straight way out. A scattered photon is taken to leave.
/// Within 5% of Geant4 for bare silicon balls of 0.023 and 0.155 g/cm² from
/// 20 keV to 3 MeV, but 17% high at 300 keV in the smaller.
pub fn photon_response(
    tables: &PhysicsTables,
    material: MaterialKind,
    mean_chord_g_cm2: f64,
    e_mev: f64,
) -> f64 {
    let radius = 0.75 * mean_chord_g_cm2.max(0.0);
    let Some((photo, compton_mu, pair)) = tables.photon_partials_cm2_g(material, e_mev) else {
        return 0.0;
    };
    let mu = photo + compton_mu + pair;
    if !(radius > 0.0 && mu > 0.0) {
        return 0.0;
    }
    // (cm²/g, electron energy, electrons) of each interaction.
    let pair_electron = 0.5 * (e_mev - pair_production::THRESHOLD_MEV).max(0.0);
    let channels = [
        (photo, e_mev, 1.0),
        (compton_mu, compton::expected_edep_mev(e_mev), 1.0),
        (pair, pair_electron, 2.0),
    ];
    let node = |k: usize| (k as f64 + 0.5) / NODES as f64;
    let mut sum = 0.0;
    for i in 0..NODES {
        // Nodes crowd towards the surface, where soft photons all stop.
        let u = node(i);
        let (x, dx) = (1.0 - u * u, 2.0 * u);
        let rho = radius * x;
        // Distance to the surface along direction cosine c from the radius.
        let ways: [f64; NODES] = std::array::from_fn(|k| {
            let c = 2.0 * node(k) - 1.0;
            -rho * c
                + (radius * radius - rho * rho * (1.0 - c * c))
                    .max(0.0)
                    .sqrt()
        });
        let reach = ways.iter().map(|d| (-mu * d).exp()).sum::<f64>() / NODES as f64;
        let kept: f64 = channels
            .iter()
            .filter(|(coefficient, energy, _)| *coefficient > 0.0 && *energy > 0.0)
            .map(|(coefficient, energy, electrons)| {
                let left = |d: &f64| {
                    let out =
                        tables.energy_after_g_cm2(ParticleKind::Electron, material, *energy, *d);
                    // Below the range table's floor the electron stops here.
                    energy - out.unwrap_or(0.0).min(*energy)
                };
                let mean = ways.iter().map(left).sum::<f64>() / NODES as f64;
                coefficient * electrons * mean
            })
            .sum();
        sum += 3.0 * x * x * dx * reach * kept;
    }
    sum / NODES as f64
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tables() -> Option<PhysicsTables> {
        PhysicsTables::load("data/processed/jendl-5").ok()
    }

    /// Limits with a known answer: a ball that stops every electron but is thin
    /// to the photons gets the kerma; a vanishing ball gets nothing; one opaque
    /// to its photons absorbs them all, π R² of beam per unit fluence.
    #[test]
    fn photon_response_has_the_right_limits() {
        let Some(t) = tables() else {
            crate::testsupport::note_skip("no jendl-5 library");
            return;
        };
        let si = MaterialKind::Si;
        let kerma =
            |e: f64| t.photon_total_cm2_g(si, e).unwrap() * t.photon_expected_edep_mev(si, e);
        // 100 keV electrons range 0.02 g/cm²; μ is 0.18 cm²/g.
        let r = photon_response(&t, si, 0.4, 0.1) / kerma(0.1);
        assert!((0.88..1.0).contains(&r), "100 keV, 0.4 g/cm²: {r}");
        let thin = photon_response(&t, si, 1.0e-6, 1.0) / kerma(1.0);
        assert!(thin < 1.0e-3, "a vanishing detector: {thin}");
        let (chord, e) = (3.0, 0.01); // μ = 34 cm²/g: a hundred mean free paths
        let opaque = photon_response(&t, si, chord, e);
        let beam = e / chord; // E · πR² / (4/3 πR³) = E / mean chord
        assert!((opaque / beam - 1.0).abs() < 0.1, "{opaque} vs {beam}");
        // Arriving electrons: Geant4's deposit on bare silicon balls.
        for (chord, e, geant4) in [
            (0.0233, 0.05, 1.583),
            (0.0233, 0.1, 2.850),
            (0.0233, 1.0, 1.389),
            (0.155, 0.2, 0.9487),
            (0.155, 1.0, 1.557),
        ] {
            let r = electron_response(&t, si, chord, e) / geant4;
            assert!(
                (0.92..1.08).contains(&r),
                "{e} MeV electron, {chord} g/cm²: {r}"
            );
        }
        // More detector, less of each electron lost.
        let grow: Vec<f64> = [0.003, 0.01, 0.03, 0.1]
            .iter()
            .map(|c| photon_response(&t, si, *c, 0.5))
            .collect();
        assert!(grow.windows(2).all(|w| w[1] > w[0]), "{grow:?}");
    }
}
