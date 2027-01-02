//! Shared physics helpers used by all 1-D geometry models.
//!
//! These routines compute electron scattering angles, range fractions,
//! areal-depth sums, and radiation-length conversions. They are kept here so
//! each geometry file can import exactly what it needs without duplicating
//! physics logic.
use crate::io::ShieldLayer;
use crate::physics::{MaterialKind, ParticleKind, PhysicsTables};

// ---------------------------------------------------------------------------
// Gauss-Legendre quadrature on [0, 1] (8-point rule)
// ---------------------------------------------------------------------------

/// GL8 nodes on [0, 1], derived from the standard [-1, 1] rule via μ = (1+t)/2.
pub const GL8_NODES: [f64; 8] = [
    0.019855071751231884, // (1 - 0.9602898564975363) / 2
    0.101666761293186700, // (1 - 0.7966664774136267) / 2
    0.237233795041835520, // (1 - 0.5255324099163290) / 2
    0.408282678752174990, // (1 - 0.1834234663688475) / 2
    0.591717321247825010, // (1 + 0.1834234663688475) / 2
    0.762766204958164480, // (1 + 0.5255324099163290) / 2
    0.898333238706813300, // (1 + 0.7966664774136267) / 2
    0.980144928248768116, // (1 + 0.9602898564975363) / 2
];

/// GL8 weights on [0, 1], equal to the standard [-1, 1] weights divided by 2.
pub const GL8_WEIGHTS: [f64; 8] = [
    0.050614268145188130, // 0.1012285362903763 / 2
    0.111190517226687250, // 0.2223810344533745 / 2
    0.156853322938943650, // 0.3137066458778873 / 2
    0.181341891689181100, // 0.3626837833783620 / 2
    0.181341891689181100,
    0.156853322938943650,
    0.111190517226687250,
    0.050614268145188130,
];

// ---------------------------------------------------------------------------
// Material helpers
// ---------------------------------------------------------------------------

/// Radiation length X₀ (g cm⁻²) estimated from the Tsai formula.
pub fn radiation_length_g_cm2(material: MaterialKind) -> f64 {
    material.electron_constants().radiation_length_g_cm2
}

// ---------------------------------------------------------------------------
// Layer aggregates
// ---------------------------------------------------------------------------

/// Total areal depth (g cm⁻²) summed over all shield layers.
pub fn total_areal_depth(layers: &[ShieldLayer]) -> f64 {
    layers.iter().map(|l| l.thickness_g_cm2).sum()
}

/// Scattering-to-stopping charge of a whole stack: each layer's
/// Σ w Z(Z+1)/A and Σ w Z/A weighted by its areal thickness, then
/// [`ElectronConstants::scattering_z`](crate::physics::materials::ElectronConstants::scattering_z)
/// of the totals — the element's Z for a one-element shield.
pub fn stack_scattering_z(layers: &[ShieldLayer]) -> f64 {
    let (mut za, mut zz1a) = (0.0, 0.0);
    for l in layers {
        let c = l.material.electron_constants();
        za += l.thickness_g_cm2 * c.z_over_a;
        zz1a += l.thickness_g_cm2 * c.zz1_over_a;
    }
    if za > 0.0 {
        zz1a / za - 1.0
    } else {
        0.0
    }
}

/// Whether a stack is one the `Spherical4Pi` electron correction was not made for:
/// two materials, each at least 5% of its g/cm², whose scattering charges differ by
/// 1.5 times or more. The correction sees the stack's sums, not which layer faces
/// the detector, and there Geant4 disagrees by up to 1.8 times either way
/// (`geant4/sphere_dose/reference/layered_ae9`). Aluminium beside silicon, or iron
/// beside copper, is not mixed.
pub fn is_mixed_shield(layers: impl Iterator<Item = (MaterialKind, f64)> + Clone) -> bool {
    let total: f64 = layers.clone().map(|(_, t)| t).sum();
    let (mut lo, mut hi) = (f64::INFINITY, 0.0f64);
    for (material, t) in layers {
        if t > 0.0 && t >= 0.05 * total {
            let z = material.electron_constants().scattering_z();
            lo = lo.min(z);
            hi = hi.max(z);
        }
    }
    hi >= 1.5 * lo
}

/// What `srtc run` and `srtc raytrace` say about [`is_mixed_shield`].
pub const MIXED_SHIELD_WARNING: &str =
    "electron dose behind layers of light and heavy materials: this engine does not see their \
     order. Against Geant4 (layered spheres, trapped electrons) it reads 0.7 to 1.8 times the \
     right dose, usually low with the heavy layer inside and high with it outside. \
     Use the 3D adjoint (`srtc mc3d`) for these";

/// Total shield thickness in units of the material radiation length X₀.
pub fn total_radiation_lengths(layers: &[ShieldLayer]) -> f64 {
    layers
        .iter()
        .map(|l| l.thickness_g_cm2 / radiation_length_g_cm2(l.material))
        .sum()
}

/// Fraction of a multi-material stack's path that a CSDA electron of
/// `energy_mev` covers before ranging out, each layer's path being its areal
/// thickness times `detour` (the multiple-scattering path lengthening).
///
/// The electron is marched layer by layer through each layer's OWN range table
/// (`PhysicsTables::energy_after_g_cm2`): it enters layer k with the energy the
/// previous layers left it, and if layer k's path exceeds its remaining range
/// in that material it stops there. The result is `1.0` when it crosses the
/// whole stack, otherwise (path covered) / (total path). For one layer this is
/// exactly `R(E) / (t·detour)`, the single-material factor.
///
/// This replaced `remaining_electron_range_g_cm2`, which took the range in the
/// LAST layer's material (aluminium when the stack was empty) and compared it
/// with the areal depth summed over every layer — so an Al + W stack was
/// charged as if all of it were tungsten, or all aluminium.
///
/// A layer whose material has no range table falls back to `E / S(E)` there.
pub fn electron_stack_range_fraction(
    tables: &PhysicsTables,
    layers: &[ShieldLayer],
    energy_mev: f64,
    detour: f64,
) -> f64 {
    let total: f64 = layers.iter().map(|l| l.thickness_g_cm2 * detour).sum();
    if total <= 0.0 {
        return 1.0;
    }
    let mut e = energy_mev;
    let mut covered = 0.0;
    for layer in layers {
        let path = layer.thickness_g_cm2 * detour;
        if path <= 0.0 {
            continue;
        }
        let p = ParticleKind::Electron;
        let range = tables
            .csda_range_g_cm2(p, layer.material, e)
            .unwrap_or_else(|| {
                tables
                    .stopping_power(p, layer.material, e)
                    .map(|dedx| e / dedx.max(1e-12))
                    .unwrap_or(0.0)
            });
        if range <= path {
            return ((covered + range) / total).clamp(0.0, 1.0);
        }
        covered += path;
        e = tables
            .energy_after_g_cm2(p, layer.material, e, path)
            .unwrap_or_else(|| {
                // No table: linear slowing-down at this layer's entry dE/dx.
                tables
                    .stopping_power(p, layer.material, e)
                    .map(|dedx| (e - dedx * path).max(0.0))
                    .unwrap_or(0.0)
            });
        if e <= 0.0 {
            return (covered / total).clamp(0.0, 1.0);
        }
    }
    1.0
}

// ---------------------------------------------------------------------------
// Electron multiple scattering
// ---------------------------------------------------------------------------

/// Highland RMS projected scattering angle (radians) for the given total
/// radiation-length traversal.
pub fn highland_theta0_rad(kinetic_energy_mev: f64, radiation_lengths: f64) -> f64 {
    if kinetic_energy_mev <= 0.0 || radiation_lengths <= 0.0 {
        return 0.0;
    }
    const ELECTRON_MASS_MEV: f64 = 0.510_998_95;
    let momentum_mev_c =
        (kinetic_energy_mev * (kinetic_energy_mev + 2.0 * ELECTRON_MASS_MEV)).sqrt();
    let beta = momentum_mev_c / (kinetic_energy_mev + ELECTRON_MASS_MEV);
    if beta <= 0.0 || momentum_mev_c <= 0.0 {
        return 0.0;
    }
    let correction = (1.0 + 0.038 * radiation_lengths.ln()).max(0.2);
    (13.6 / (beta * momentum_mev_c) * radiation_lengths.sqrt() * correction).max(0.0)
}

/// Projected RMS multiple-scattering angle for electrons traversing `layers`.
///
/// The JENDL-derived elastic transport cross section gives
/// `theta0 = sqrt(Σ_layers σ_tr · ρx)`, but this over-estimates the scattering
/// angle by ~1.5-1.9× at 2-6 MeV vs the standard Highland multiple-scattering
/// formula (they converge above ~10 MeV). Left uncapped it over-applies the
/// Spherical4Pi angular-acceptance penalty and under-predicts the primary-electron
/// dose at intermediate depths by ~2×. Cap the data-derived angle at the validated
/// Highland estimate; fall back to Highland when elastic data are unavailable.
pub fn electron_scatter_theta0_rad(
    tables: &PhysicsTables,
    energy_mev: f64,
    layers: &[ShieldLayer],
) -> f64 {
    let highland = highland_theta0_rad(energy_mev, total_radiation_lengths(layers));
    let mut tau = 0.0;
    let mut have_data = true;
    for layer in layers {
        match tables.electron_transport_cm2_g(layer.material, energy_mev) {
            Some(sigma_tr) => tau += sigma_tr * layer.thickness_g_cm2,
            None => {
                have_data = false;
                break;
            }
        }
    }
    if have_data && tau > 0.0 {
        return tau.sqrt().min(highland);
    }
    highland
}

/// Fraction of a Gaussian beam (σ = `theta0_rad`) that falls within the
/// acceptance cone `acceptance_rad`.
pub fn gaussian_angle_acceptance(theta0_rad: f64, acceptance_rad: f64) -> f64 {
    if theta0_rad <= 0.0 {
        return 1.0;
    }
    (1.0 - (-(acceptance_rad * acceptance_rad) / (2.0 * theta0_rad * theta0_rad)).exp())
        .clamp(0.0, 1.0)
}

// ---------------------------------------------------------------------------
// Core electron transmission at a fixed angle
// ---------------------------------------------------------------------------

/// Physical ceiling on the electron path-length detour factor. Empirically
/// bounded to ~1.2–2; the cap prevents divergence at low energy where the
/// multiple-scattering optical depth is large.
pub const ELECTRON_DETOUR_MAX: f64 = 2.0;

// ---------------------------------------------------------------------------
// In-transport electron dispersion (1D CE stack)
// ---------------------------------------------------------------------------

/// In-transport electron dispersion for the 1D CE stack: per-step MS detour on
/// the depth advance plus energy-loss straggling. Default ON;
/// `SRTC_E_1D_DISPERSION=0` reverts to the deterministic straight-path CSDA
/// (diagnostic). Straggling alone keeps paths straight, so the semi-analytic
/// exit correction keeps its range/path factor; only the separately gated
/// angular walk ([`electron_walk_enabled`]) drops it (see
/// [`electron_geometry_transmission_full`]).
pub fn electron_dispersion_enabled() -> bool {
    use std::sync::OnceLock;
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| {
        std::env::var("SRTC_E_1D_DISPERSION")
            .map(|v| v != "0")
            .unwrap_or(true)
    })
}

/// The MS angular-walk leg of the dispersion (depth advance from a sampled
/// per-particle direction walk + albedo kill + analytic range-factor drop).
/// Separately gated: the Gaussian walk over-scatters below ~1 MeV where
/// Highland kicks reach ~1 rad per crossing (small-angle theory misused in
/// the transport-equilibrium regime), collapsing AE9 transmission ~7×.
/// Default OFF — straggling-only is the validated default; `SRTC_E_1D_WALK=1`
/// enables the walk for diagnostics.
pub fn electron_walk_enabled() -> bool {
    use std::sync::OnceLock;
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| {
        electron_dispersion_enabled()
            && std::env::var("SRTC_E_1D_WALK")
                .map(|v| v == "1")
                .unwrap_or(false)
    })
}

/// Highland θ₀² increment for an electron path step `dx_g_cm2` (no log
/// correction — the quadratic increments must be additive along the track).
pub fn electron_theta0_sq_increment(
    material: MaterialKind,
    kinetic_energy_mev: f64,
    dx_g_cm2: f64,
) -> f64 {
    if kinetic_energy_mev <= 0.0 || dx_g_cm2 <= 0.0 {
        return 0.0;
    }
    const ELECTRON_MASS_MEV: f64 = 0.510_998_95;
    let momentum = (kinetic_energy_mev * (kinetic_energy_mev + 2.0 * ELECTRON_MASS_MEV)).sqrt();
    let beta = momentum / (kinetic_energy_mev + ELECTRON_MASS_MEV);
    if beta <= 0.0 || momentum <= 0.0 {
        return 0.0;
    }
    let t = 13.6 / (beta * momentum);
    t * t * dx_g_cm2 / radiation_length_g_cm2(material)
}

/// Rotate a direction cosine μ by a scattering polar angle `delta` with
/// azimuth `phi` (spherical composition): μ' = μ·cosδ + √(1−μ²)·sinδ·cosφ.
/// Repeated application isotropizes the direction — the correct diffusive
/// limit — unlike accumulating plane angles, which walks unboundedly to a
/// clamp. Per-particle sampling (rather than a mean detour applied to all) is
/// what preserves survivor selection: transmitted electrons are the ones that
/// happened to scatter less.
pub fn rotate_direction_cosine(mu: f64, delta: f64, phi: f64) -> f64 {
    let s = (1.0 - mu * mu).max(0.0).sqrt();
    (mu * delta.cos() + s * delta.sin() * phi.cos()).clamp(-1.0, 1.0)
}

/// Landau scale ξ [MeV] for an electron path step `dx_g_cm2`:
/// ξ = 0.1534·(Z/A)·dx (the Rutherford tail intensity — the number of
/// collision transfers above T is ξ/T). Collision straggling is sampled in
/// transport as a restricted Gaussian (σ = ξ, sub-ξ transfers) plus a
/// Poisson-sampled 1/T² tail on [ξ, T_max] — the decomposition that keeps the
/// Landau ASYMMETRY (most-probable loss < mean) which a symmetric Gaussian
/// per step CLT-washes away; the 2026-07-31 Gaussian first cut read ~0.79 of
/// Geant4 at 0.5 mm because it under-counted shallow survivors.
pub fn electron_landau_xi_mev(material: MaterialKind, dx_g_cm2: f64) -> f64 {
    if dx_g_cm2 <= 0.0 {
        return 0.0;
    }
    let z_over_a = material.electron_constants().z_over_a;
    0.1534 * z_over_a * dx_g_cm2
}

/// Forward electron transmission through `layers` for a particle that accepts
/// all angles within `acceptance_rad` (typically π/2 for InfiniteSlab).
///
/// Combines the Gaussian angular-acceptance fraction and a range/path-length
/// cutoff factor.  The `layers` may be pre-scaled (e.g. by 1/cosθ) by the
/// caller to evaluate oblique incidence.
pub fn electron_geometry_transmission_full(
    tables: &PhysicsTables,
    energy_mev: f64,
    layers: &[ShieldLayer],
    acceptance_rad: f64,
) -> f64 {
    let theta0 = electron_scatter_theta0_rad(tables, energy_mev, layers);
    let angular = gaussian_angle_acceptance(theta0, acceptance_rad);
    // With the in-transport angular walk the MS detour lengthens the
    // transported path and near-threshold electrons range out inside the
    // shield, so the analytic range/path factor would double-count — keep
    // angular only. (Straggling-only dispersion keeps the full analytic
    // factor: paths are still straight.)
    if electron_walk_enabled() {
        return angular.clamp(0.0, 1.0);
    }
    let detour = (1.0 + theta0 * theta0).sqrt().min(ELECTRON_DETOUR_MAX);
    // Per-layer range march (each layer's own material); see
    // `electron_stack_range_fraction`.
    let range_factor = electron_stack_range_fraction(tables, layers, energy_mev, detour);
    (angular * range_factor).clamp(0.0, 1.0)
}

/// Sample the path-length multiplier (effective_depth / nominal_depth) for a
/// single particle drawn from the hemisphere.
///
/// Returns `1.0 / μ` where μ = cosθ is drawn from the cosine-weighted
/// distribution p(μ) = 2μ on [0, 1].  This is the foundation for future
/// HZETRN-style look-up tables.  Values are clamped to `[1.0, max_multiplier]`
/// to avoid infinite oblique paths.
pub fn sample_path_length_multiplier(mu: f64, max_multiplier: f64) -> f64 {
    if mu <= 0.0 {
        return max_multiplier;
    }
    (1.0 / mu).min(max_multiplier)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn layer(order: usize, material: MaterialKind, t: f64) -> ShieldLayer {
        ShieldLayer {
            order,
            material,
            thickness_g_cm2: t,
        }
    }

    fn tables() -> Option<PhysicsTables> {
        PhysicsTables::load("data/processed")
            .map_err(|_| {
                crate::testsupport::note_skip("physics libraries (data/processed) unavailable")
            })
            .ok()
    }

    #[test]
    fn single_layer_range_fraction_is_range_over_path() {
        let Some(tb) = tables() else { return };
        let (e, t, d) = (1.0, 0.3, 1.2);
        let r = tb
            .csda_range_g_cm2(ParticleKind::Electron, MaterialKind::Al, e)
            .unwrap();
        let f = electron_stack_range_fraction(&tb, &[layer(0, MaterialKind::Al, t)], e, d);
        assert!(
            (f - (r / (t * d)).min(1.0)).abs() < 1e-12,
            "{f} vs {}",
            r / (t * d)
        );
        assert_eq!(
            electron_stack_range_fraction(&tb, &[layer(0, MaterialKind::Al, 0.01)], e, d),
            1.0
        );
    }

    #[test]
    fn splitting_a_layer_leaves_the_range_fraction_unchanged() {
        let Some(tb) = tables() else { return };
        let w = MaterialKind::from_id(269).unwrap();
        for m in [MaterialKind::Al, w] {
            let whole = electron_stack_range_fraction(&tb, &[layer(0, m, 0.8)], 1.5, 1.1);
            let split =
                electron_stack_range_fraction(&tb, &[layer(0, m, 0.3), layer(1, m, 0.5)], 1.5, 1.1);
            assert!((whole - split).abs() < 1e-9, "{m:?}: {whole} vs {split}");
        }
    }

    #[test]
    fn a_two_material_stack_marches_through_each_material() {
        // Al then W: the electron must slow down in aluminium's table, then
        // range out in tungsten's. The old code read the range in the last
        // layer's material only and compared it with the summed depth.
        let Some(tb) = tables() else { return };
        let w = MaterialKind::from_id(269).unwrap();
        let p = ParticleKind::Electron;
        let (e, d) = (1.0, 1.0);
        let (t_al, t_w) = (0.2, 0.6);
        let e1 = tb.energy_after_g_cm2(p, MaterialKind::Al, e, t_al).unwrap();
        assert!(e1 > 0.0, "1 MeV electron should cross 0.2 g/cm² Al");
        let r_w = tb.csda_range_g_cm2(p, w, e1).unwrap();
        assert!(r_w < t_w, "and stop in 0.6 g/cm² W (range {r_w})");
        let expect = (t_al + r_w) / (t_al + t_w);
        let stack = [layer(0, MaterialKind::Al, t_al), layer(1, w, t_w)];
        let f = electron_stack_range_fraction(&tb, &stack, e, d);
        assert!((f - expect).abs() < 1e-9, "{f} vs {expect}");
        // what the last-layer shortcut would have said
        let last_layer = tb.csda_range_g_cm2(p, w, e).unwrap() / (t_al + t_w);
        assert!(
            (f - last_layer).abs() > 1e-3,
            "march {f} vs last-layer {last_layer}"
        );
        // and order matters
        let reversed = [layer(0, w, t_w), layer(1, MaterialKind::Al, t_al)];
        assert!((electron_stack_range_fraction(&tb, &reversed, e, d) - f).abs() > 1e-3);
    }

    #[test]
    fn gl8_weights_sum_to_one() {
        let sum: f64 = GL8_WEIGHTS.iter().sum();
        assert!(
            (sum - 1.0).abs() < 1e-14,
            "GL8 weights should sum to 1, got {sum}"
        );
    }

    #[test]
    fn gl8_nodes_in_unit_interval() {
        for (i, &mu) in GL8_NODES.iter().enumerate() {
            assert!(mu > 0.0 && mu < 1.0, "GL8 node[{i}] = {mu} outside (0, 1)");
        }
    }

    #[test]
    fn gaussian_angle_acceptance_full_hemisphere() {
        // Tiny theta0: almost all particles in forward hemisphere
        let a = gaussian_angle_acceptance(0.001, std::f64::consts::FRAC_PI_2);
        assert!(a > 0.999, "tiny theta0 should give acceptance ≈ 1, got {a}");
    }

    #[test]
    fn gaussian_angle_acceptance_zero_theta0() {
        assert_eq!(gaussian_angle_acceptance(0.0, 1.0), 1.0);
    }

    #[test]
    fn highland_theta0_zero_for_zero_inputs() {
        assert_eq!(highland_theta0_rad(0.0, 1.0), 0.0);
        assert_eq!(highland_theta0_rad(1.0, 0.0), 0.0);
    }

    #[test]
    fn sample_path_length_multiplier_normal_incidence() {
        let m = sample_path_length_multiplier(1.0, 50.0);
        assert!((m - 1.0).abs() < 1e-14);
    }

    #[test]
    fn sample_path_length_multiplier_clamps_at_zero_mu() {
        let m = sample_path_length_multiplier(0.0, 50.0);
        assert_eq!(m, 50.0);
    }
}
