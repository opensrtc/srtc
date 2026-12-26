//! Displacement-damage detector response over the coupled group space.
//!
//! A point detector in the adjoint is a thin cell of a stated material and
//! areal thickness `t` [g/cm²]. A charged particle arriving with energy `E`
//! slows through it along the continuous-slowing-down path, leaving with
//! `E_out = R⁻¹(R(E) − t)` (zero if it ranges out), and spends
//!
//! ```text
//! D(E, t) = ∫ from E_out to E of NIEL(E′)/S(E′) dE′      [MeV]
//! ```
//!
//! of non-ionising energy on the way. The response per unit fluence is
//! `D(E, t) / t` [MeV·cm²/g]. It is NIEL(E) for a particle that barely slows,
//! the whole stopping budget ÷ t for one that stops, and — the case a plain
//! `min(NIEL·t, D_stop)` cap misses by up to 2× — more than NIEL(E)·t for one
//! that crosses the cell while slowing through the steep low-energy rise of
//! NIEL (a 3 MeV proton in a 100 µm silicon cell).
//!
//! Folding fluence with the response gives displacement-damage dose in MeV/g —
//! per day with SRTC's per-day source normalisation.

use srtc_data::MultigroupMatrices;

use super::niel::MaterialNiel;
use super::niel_calc::{niel_path_integral, niel_stop_integral};
use crate::adjoint::data::MultigroupData;
use crate::physics::{MaterialKind, ParticleKind, PhysicsTables};

/// Displacement-damage response [MeV·cm²/g] of a cell of `detector` material
/// and `areal_g_cm2` thickness to a particle arriving with `e_mev`: the
/// non-ionising energy it spends crossing (or stopping in) the cell, per unit
/// areal thickness.
pub fn cell_niel_response(
    tables: &PhysicsTables,
    detector: MaterialKind,
    particle: ParticleKind,
    niel: &super::NielCurve,
    areal_g_cm2: f64,
    e_mev: f64,
) -> f64 {
    let t = areal_g_cm2.max(1.0e-30);
    // A cell that takes under 2% of the particle's energy is the thin limit,
    // NIEL(E): there the path integral runs over a rounding-level interval,
    // and for a point detector (t → 0) it is noise over zero.
    let dedx = tables
        .stopping_power(particle, detector, e_mev)
        .unwrap_or(0.0);
    if dedx * t < 0.02 * e_mev {
        return niel.eval(e_mev);
    }
    match tables.energy_after_g_cm2(particle, detector, e_mev, t) {
        Some(e_out) => niel_path_integral(tables, detector, particle, niel, e_out, e_mev) / t,
        // No range table for this particle in this material: the two limits.
        None => niel
            .eval(e_mev)
            .min(niel_stop_integral(tables, detector, particle, niel, e_mev) / t),
    }
}

/// Displacement-damage response over the coupled groups of `m`: the electron
/// block from `niel.electron`, the proton block from `niel.proton`, the neutron
/// block from `niel.neutron` where there is one (its damage is local: no cell to
/// cross), zero elsewhere (photons displace only through the electrons they set
/// in motion, which the electron block scores; light-ion damage functions are
/// not built). Each group takes the lethargy average of
/// [`cell_niel_response`] over four points inside it.
///
/// `detector` supplies the stopping power and range, so it must be in the
/// pointwise library (`PhysicsTables::require_material`).
pub fn niel_group_response(
    m: &MultigroupMatrices,
    tables: &PhysicsTables,
    detector: MaterialKind,
    niel: &MaterialNiel,
    areal_g_cm2: f64,
) -> Vec<f64> {
    let mut r = vec![0.0; m.n_total];
    let mut fill = |gs: srtc_data::multigroup::groups::GroupStructure,
                    base: usize,
                    n: usize,
                    kind: ParticleKind,
                    curve: &super::NielCurve| {
        for g in 0..n {
            let nodes = gs.within_group_nodes(g, 4);
            let width: f64 = nodes.iter().map(|(_, du)| du).sum();
            let sum: f64 = nodes
                .iter()
                .map(|&(e_ev, du)| {
                    du * cell_niel_response(
                        tables,
                        detector,
                        kind,
                        curve,
                        areal_g_cm2,
                        e_ev / 1.0e6,
                    )
                })
                .sum();
            r[base + g] = if width > 0.0 { sum / width } else { 0.0 };
        }
    };
    fill(
        MultigroupData::electron_structure(m),
        m.electron_base(),
        m.n_e(),
        ParticleKind::Electron,
        &niel.electron,
    );
    fill(
        MultigroupData::hadron_structure(m),
        m.hadron_base(),
        m.n_h(),
        ParticleKind::Proton,
        &niel.proton,
    );
    if let (Some(curve), true) = (&niel.neutron, m.n_n() > 0) {
        let gs = MultigroupData::neutron_structure(m);
        for g in 0..m.n_n() {
            let nodes = gs.within_group_nodes(g, 4);
            let width: f64 = nodes.iter().map(|(_, du)| du).sum();
            let sum: f64 = nodes
                .iter()
                .map(|&(e_ev, du)| du * curve.eval(e_ev / 1.0e6))
                .sum();
            r[m.neutron_base() + g] = if width > 0.0 { sum / width } else { 0.0 };
        }
    }
    r
}

/// A cell material resolved for displacement damage: the compendium material
/// that supplies its stopping power, and its NIEL curves.
pub struct DamageCell {
    pub name: String,
    pub kind: MaterialKind,
    pub niel: MaterialNiel,
}

/// Resolve a `[displacement_damage] materials` entry.
///
/// The semiconductor short names (`si`, `gaas`, `ge`, `sic`, `sio2`) take the
/// shipped curves (Coulomb + nuclear, `data/niel/`) and their compendium
/// material; any other compendium or user material takes the curve computed
/// from its own composition ([`MaterialNiel::computed`]).
pub fn resolve_damage_cell(name: &str) -> anyhow::Result<DamageCell> {
    use super::niel::Material;
    use anyhow::Context;
    use std::str::FromStr;
    if let Ok(m) = Material::from_str(name) {
        let slug = match m {
            Material::Si => "silicon",
            Material::GaAs => "gallium_arsenide",
            Material::Ge => "germanium_high_purity",
            Material::SiC => "silicon_carbide_hexagonal",
            Material::SiO2 => "silicon_dioxide_silica",
            Material::GaN => anyhow::bail!(
                "gallium nitride is not in the material compendium, so its stopping power \
                 (needed for the stop cap) is unavailable; add it as a user material and \
                 name that"
            ),
        };
        let kind = MaterialKind::from_str(slug)
            .map_err(|e| anyhow::anyhow!("compendium material '{slug}': {e}"))?;
        return Ok(DamageCell {
            name: m.name().to_string(),
            kind,
            niel: MaterialNiel::builtin(m)?,
        });
    }
    let kind = MaterialKind::from_str(name).map_err(|e| {
        anyhow::anyhow!("displacement-damage material '{name}': {e} (use a compendium or user material name/slug)")
    })?;
    Ok(DamageCell {
        name: kind.slug().to_string(),
        kind,
        niel: MaterialNiel::computed(kind)
            .with_context(|| format!("computing NIEL for '{name}'"))?,
    })
}
