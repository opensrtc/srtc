//! The stopping-power database every physics library is built from.
//!
//! `data/reference/stopping/` holds total mass stopping powers [MeV cm²/g] for
//! protons, alphas and electrons, against the particle's total kinetic energy
//! [MeV] (alpha too: not per nucleon):
//!
//! * `materials.csv` — every compendium material (ids 0–410);
//! * `elements.csv` — every element Z = 1–98, plus each element's electron
//!   radiative stopping alone (`electron_radiative`), for the user-material path;
//! * `material_match.csv` — which Geant4 NIST material (and so which mean
//!   excitation energy) each compendium entry was computed as.
//!
//! They are written by `geant4/stopping_tables` from Geant4's implementation of
//! ICRU 49 / PSTAR / ASTAR for hadrons and ESTAR (Berger–Seltzer collision plus
//! Seltzer–Berger radiative) for electrons — the stopping powers of the
//! databases themselves, reproduced to within 1.5% of the NIST curves for Al,
//! Si, Fe and W across 1 keV – 2 GeV.
//!
//! A material outside the compendium (a user-defined one) has no row, and is
//! built from its elemental composition by Bragg additivity over the element
//! tables, `S(E) = Σ w_i S_i(E)` — what NIST itself does for compounds it has
//! not measured.
//!
//! Nothing here is derived from another material. The libraries used to fill
//! every material without seed data with aluminium's curve scaled by Z/A, which
//! read copper's proton stopping 19% high at 10 MeV and 38% high at 1 MeV, and
//! gave polyethylene and water four-point placeholder electron curves.

use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};

use crate::types::{CompendiumMaterial, ElementFraction, StoppingRow};

/// Particles the database tabulates.
pub const PARTICLES: &[&str] = &["proton", "alpha", "electron"];

pub fn database_dir(repo: &Path) -> PathBuf {
    repo.join("data/reference/stopping")
}

type Curves<K> = HashMap<(K, String), Vec<(f64, f64)>>;

fn read_curves<K: std::str::FromStr + std::hash::Hash + Eq>(path: &Path) -> Result<Curves<K>> {
    let mut reader =
        csv::Reader::from_path(path).with_context(|| format!("opening {}", path.display()))?;
    let mut out: Curves<K> = HashMap::new();
    for (i, row) in reader.records().enumerate() {
        let row = row?;
        let key: K = row
            .get(0)
            .unwrap_or_default()
            .parse()
            .map_err(|_| anyhow::anyhow!("{} line {}: bad key", path.display(), i + 2))?;
        let particle = row.get(1).unwrap_or_default().to_string();
        let e: f64 = row.get(2).unwrap_or("nan").parse()?;
        let s: f64 = row.get(3).unwrap_or("nan").parse()?;
        // Radiative stopping is legitimately zero at the lowest energies.
        let floor_ok = if particle == "electron_radiative" {
            s >= 0.0
        } else {
            s > 0.0
        };
        if !(e.is_finite() && s.is_finite() && e > 0.0 && floor_ok) {
            bail!(
                "{} line {}: non-physical row ({e}, {s})",
                path.display(),
                i + 2
            );
        }
        out.entry((key, particle)).or_default().push((e, s));
    }
    for c in out.values_mut() {
        c.sort_by(|a, b| a.0.total_cmp(&b.0));
    }
    Ok(out)
}

/// Every element's curves, keyed by (Z, particle).
pub fn element_curves(repo: &Path) -> Result<Curves<u32>> {
    read_curves(&database_dir(repo).join("elements.csv"))
}

/// Every compendium material's curves, keyed by (material id, particle).
pub fn material_curves(repo: &Path) -> Result<Curves<u16>> {
    read_curves(&database_dir(repo).join("materials.csv"))
}

fn to_rows(material_id: u16, particle: &str, curve: &[(f64, f64)]) -> Vec<StoppingRow> {
    curve
        .iter()
        .map(|&(e, s)| StoppingRow {
            material_id,
            particle: particle.to_string(),
            energy_mev: e,
            dedx_mev_cm2_g: s,
        })
        .collect()
}

/// Weight-fraction mix of one particle's element curves, `Σ wᵢ Sᵢ(E)`. The
/// element curves share one energy grid per particle (the generator writes them
/// that way); a grid mismatch is an error, not an interpolation.
fn element_mix(
    material_id: u16,
    particle: &str,
    fractions: &[&ElementFraction],
    elements: &Curves<u32>,
) -> Result<Vec<(f64, f64)>> {
    if fractions.is_empty() {
        bail!("material {material_id} has no elemental composition to build stopping from");
    }
    let total_w: f64 = fractions.iter().map(|f| f.weight_fraction).sum();
    if !(total_w > 0.0) {
        bail!("material {material_id}: weight fractions sum to {total_w}");
    }
    let mut mix: Option<Vec<(f64, f64)>> = None;
    for f in fractions {
        let curve = elements
            .get(&(f.z, particle.to_string()))
            .with_context(|| format!("no {particle} stopping for Z = {} in the database", f.z))?;
        let w = f.weight_fraction / total_w;
        match &mut mix {
            None => mix = Some(curve.iter().map(|&(e, s)| (e, w * s)).collect()),
            Some(m) => {
                if m.len() != curve.len() {
                    bail!("element grids differ for {particle} (Z = {})", f.z);
                }
                for (acc, &(e, s)) in m.iter_mut().zip(curve) {
                    if ((acc.0 - e) / e).abs() > 1e-9 {
                        bail!("element grids differ for {particle} (Z = {})", f.z);
                    }
                    acc.1 += w * s;
                }
            }
        }
    }
    Ok(mix.unwrap_or_default())
}

/// Electron RADIATIVE stopping alone (`electron_radiative`) for one material:
/// the weight-fraction sum of its elements' Seltzer–Berger radiative stopping,
/// which is how ESTAR builds a compound's (radiative stopping is additive over
/// atoms; only the collision part needs the compound's own I and density
/// effect). The 1D electron step splits its continuous loss into collision and
/// bremsstrahlung by this over the total, per material
/// (`PhysicsTables::electron_radiative_fraction`).
fn radiative_rows(
    material_id: u16,
    fractions: &[&ElementFraction],
    elements: &Curves<u32>,
) -> Result<Vec<StoppingRow>> {
    let mix = element_mix(material_id, "electron_radiative", fractions, elements)?;
    Ok(to_rows(material_id, "electron_radiative", &mix))
}

/// Bragg additivity over the element tables. The element curves share one
/// energy grid per particle (the generator writes them that way), so the mix is
/// a pointwise weighted sum; a grid mismatch is an error, not an interpolation.
pub fn bragg_rows(
    material_id: u16,
    fractions: &[&ElementFraction],
    density_g_cm3: f64,
    elements: &Curves<u32>,
) -> Result<Vec<StoppingRow>> {
    let mut rows = Vec::new();
    for &particle in ["proton", "alpha", "electron_radiative"].iter() {
        let mix = element_mix(material_id, particle, fractions, elements)?;
        if particle == "electron_radiative" {
            // Electron total = the compound's own collision stopping (its density
            // effect and mean excitation energy, as ESTAR computes a compound) +
            // radiative stopping, which is additive over elements.
            let col = CompoundCollision::new(fractions, density_g_cm3);
            let total: Vec<(f64, f64)> = mix.iter().map(|&(e, rad)| (e, col.at(e) + rad)).collect();
            rows.extend(to_rows(material_id, "electron", &total));
        }
        rows.extend(to_rows(material_id, particle, &mix));
    }
    Ok(rows)
}

/// Electron collision mass stopping power of a compound, by the ICRU 37 /
/// ESTAR method: Berger–Seltzer formula with the compound's mean excitation
/// energy (Bragg rule over ICRU 37 condensed-phase atomic values) and the
/// Sternheimer–Peierls density-effect parameters for its own density.
///
/// Only a user-defined material reaches this: every compendium material is
/// tabulated directly. Against those tables (compounds the same path can be
/// run on) it agrees to within a few percent; `user_path_matches_the_compendium`
/// measures it.
pub struct CompoundCollision {
    z_over_a: f64,
    i_mev: f64,
    c_bar: f64,
    x0: f64,
    x1: f64,
    a: f64,
}

const ME: f64 = 0.510_998_95;

impl CompoundCollision {
    pub fn new(fractions: &[&ElementFraction], density_g_cm3: f64) -> Self {
        let total_w: f64 = fractions
            .iter()
            .map(|f| f.weight_fraction)
            .sum::<f64>()
            .max(1e-300);
        let gas = density_g_cm3 < 0.01;
        let mut zoa = 0.0;
        let mut ln_i = 0.0;
        for f in fractions {
            let w = f.weight_fraction / total_w;
            let a = crate::evaluated::element_atomic_mass(f.z);
            let za = f.z as f64 / a;
            let i_ev = if gas {
                crate::multigroup::bragg::mean_excitation_ev(f.z)
            } else {
                // ICRU 37 Table 5.1: bound-atom values in condensed compounds.
                match f.z {
                    1 => 19.2,
                    6 => 81.0,
                    7 => 82.0,
                    8 => 106.0,
                    9 => 112.0,
                    17 => 180.0,
                    z => 1.13 * crate::multigroup::bragg::mean_excitation_ev(z),
                }
            };
            zoa += w * za;
            ln_i += w * za * i_ev.ln();
        }
        // Bragg rule for I: ln I = Σ wᵢ (Z/A)ᵢ ln Iᵢ / Σ wᵢ (Z/A)ᵢ (ICRU 37 eq. 4.4).
        let i_ev = (ln_i / zoa).exp();
        // Plasma energy [eV] = 28.816 sqrt(rho Z/A).
        let plasma_ev = 28.816 * (density_g_cm3 * zoa).sqrt();
        let c_bar = 2.0 * (i_ev / plasma_ev).ln() + 1.0;
        // Sternheimer–Peierls (1971) rules for x₀, x₁ from C̄ and I; the
        // cubic coefficient `a` makes δ continuous at x₁.
        let (x0, x1) = if gas {
            match c_bar {
                c if c < 10.0 => (1.6, 4.0),
                c if c < 10.5 => (1.7, 4.0),
                c if c < 11.0 => (1.8, 4.0),
                c if c < 11.5 => (1.9, 4.0),
                c if c < 12.25 => (2.0, 4.0),
                c if c < 13.804 => (2.0, 5.0),
                c => (0.326 * c - 2.5, 5.0),
            }
        } else if i_ev < 100.0 {
            if c_bar < 3.681 {
                (0.2, 2.0)
            } else {
                (0.326 * c_bar - 1.0, 2.0)
            }
        } else if c_bar < 5.215 {
            (0.2, 3.0)
        } else {
            (0.326 * c_bar - 1.5, 3.0)
        };
        let a = (c_bar - 4.606 * x0) / (x1 - x0).powi(3);
        Self {
            z_over_a: zoa,
            i_mev: i_ev * 1e-6,
            c_bar,
            x0,
            x1,
            a,
        }
    }

    fn delta(&self, beta_gamma: f64) -> f64 {
        let x = beta_gamma.log10();
        if x >= self.x1 {
            4.606 * x - self.c_bar
        } else if x >= self.x0 {
            4.606 * x - self.c_bar + self.a * (self.x1 - x).powi(3)
        } else {
            0.0
        }
    }

    /// Collision mass stopping power [MeV cm²/g] at kinetic energy `e` [MeV]:
    /// the Rohrlich–Carlson electron formula with the Møller F⁻(τ) term
    /// (ICRU 37 eq. 2.1); 0.1535375 = 2π N_A r_e² m_e c² [MeV cm²/mol].
    pub fn at(&self, e: f64) -> f64 {
        let tau = e / ME;
        let gamma = tau + 1.0;
        let beta_sq = 1.0 - 1.0 / (gamma * gamma);
        let f_minus = 1.0 - beta_sq
            + (tau * tau / 8.0 - (2.0 * tau + 1.0) * std::f64::consts::LN_2) / (gamma * gamma);
        let i_over = self.i_mev / ME;
        let bracket = (tau * tau * (tau + 2.0) / (2.0 * i_over * i_over)).ln() + f_minus
            - self.delta((beta_sq.sqrt() * gamma).max(1e-12));
        (0.153_537_5 * self.z_over_a / beta_sq * bracket).max(0.0)
    }
}

/// Stopping rows for every material in `materials`: the database curve for a
/// compendium id, Bragg additivity over the elements for anything else. Fails
/// rather than guess when a material has neither.
pub fn stopping_rows(
    repo: &Path,
    materials: &[CompendiumMaterial],
    elements: &[ElementFraction],
) -> Result<Vec<StoppingRow>> {
    let db = material_curves(repo)?;
    let mut el: Option<Curves<u32>> = None;
    let mut by_material: BTreeMap<u16, Vec<&ElementFraction>> = BTreeMap::new();
    for f in elements {
        by_material.entry(f.material_id).or_default().push(f);
    }
    let mut rows = Vec::new();
    for m in materials {
        let have = PARTICLES
            .iter()
            .all(|p| db.contains_key(&(m.id, (*p).to_string())));
        if el.is_none() {
            el = Some(element_curves(repo)?);
        }
        let fr = by_material.get(&m.id).cloned().unwrap_or_default();
        if have {
            for &p in PARTICLES {
                rows.extend(to_rows(m.id, p, &db[&(m.id, p.to_string())]));
            }
            rows.extend(
                radiative_rows(m.id, &fr, el.as_ref().unwrap())
                    .with_context(|| format!("radiative stopping for {} ({})", m.id, m.name))?,
            );
            continue;
        }
        rows.extend(
            bragg_rows(m.id, &fr, m.density_g_cm3, el.as_ref().unwrap())
                .with_context(|| format!("stopping for material {} ({})", m.id, m.name))?,
        );
    }
    Ok(rows)
}

/// Stopping rows for the given material ids only (see [`stopping_rows`]).
pub fn stopping_rows_for_ids(
    repo: &Path,
    materials: &[CompendiumMaterial],
    elements: &[ElementFraction],
    ids: &[u16],
) -> Result<Vec<StoppingRow>> {
    let db = material_curves(repo)?;
    let mut el: Option<Curves<u32>> = None;
    let mut rows = Vec::new();
    for &id in ids {
        if el.is_none() {
            el = Some(element_curves(repo)?);
        }
        let fr: Vec<&ElementFraction> = elements.iter().filter(|f| f.material_id == id).collect();
        if PARTICLES
            .iter()
            .all(|p| db.contains_key(&(id, (*p).to_string())))
        {
            for &p in PARTICLES {
                rows.extend(to_rows(id, p, &db[&(id, p.to_string())]));
            }
            rows.extend(
                radiative_rows(id, &fr, el.as_ref().unwrap())
                    .with_context(|| format!("radiative stopping for material {id}"))?,
            );
            continue;
        }
        let density = materials
            .iter()
            .find(|m| m.id == id)
            .map(|m| m.density_g_cm3)
            .with_context(|| {
                format!("material {id} is in neither the compendium nor the user materials")
            })?;
        rows.extend(
            bragg_rows(id, &fr, density, el.as_ref().unwrap())
                .with_context(|| format!("stopping for material {id}"))?,
        );
    }
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn repo() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..")
    }

    fn at(curve: &[(f64, f64)], e: f64) -> f64 {
        for w in curve.windows(2) {
            let ((e0, s0), (e1, s1)) = (w[0], w[1]);
            if e0 <= e && e <= e1 {
                let t = (e / e0).ln() / (e1 / e0).ln();
                return (s0.ln() + t * (s1 / s0).ln()).exp();
            }
        }
        f64::NAN
    }

    /// The database against NIST's own published values for aluminium
    /// (PSTAR / ESTAR total stopping, MeV cm²/g).
    #[test]
    fn aluminium_matches_pstar_and_estar() {
        let db = material_curves(&repo()).unwrap();
        let p = &db[&(182, "proton".to_string())];
        let e = &db[&(182, "electron".to_string())];
        for (energy, nist) in [(1.0, 172.0), (10.0, 33.76), (100.0, 5.678), (1000.0, 1.75)] {
            let r = at(p, energy) / nist;
            assert!((0.98..=1.02).contains(&r), "proton {energy} MeV: {r:.4}");
        }
        for (energy, nist) in [(0.1, 3.185), (1.0, 1.486), (10.0, 1.921), (100.0, 5.561)] {
            let r = at(e, energy) / nist;
            assert!((0.98..=1.02).contains(&r), "electron {energy} MeV: {r:.4}");
        }
    }

    /// Copper is its own material, not scaled aluminium: PSTAR Cu 10 MeV is
    /// 27.0 MeV cm²/g, where Z/A-scaled Al read 32.0.
    #[test]
    fn copper_is_copper() {
        let db = material_curves(&repo()).unwrap();
        let r = at(&db[&(27, "proton".to_string())], 10.0) / 27.0;
        assert!(
            (0.97..=1.03).contains(&r),
            "Cu proton 10 MeV: {r:.4} of PSTAR"
        );
    }

    /// The user-material path (Bragg additivity over the element tables for
    /// hadrons; the compound collision formula plus additive radiative for
    /// electrons), run on every multi-element compendium material and compared
    /// with that material's own database curve. This is the accuracy a
    /// user-defined material gets.
    #[test]
    fn user_path_matches_the_compendium() {
        let r = repo();
        let (materials, elements) = crate::compendium::load_compendium(
            &r.join("data/compendium/materials.csv"),
            &r.join("data/compendium/material_elements.csv"),
        )
        .unwrap();
        let el = element_curves(&r).unwrap();
        let db = material_curves(&r).unwrap();
        let mut worst: Vec<(f64, String)> = Vec::new();
        let mut devs: HashMap<&str, Vec<f64>> = HashMap::new();
        for m in materials.iter().filter(|m| m.id < 411) {
            let fr: Vec<&ElementFraction> =
                elements.iter().filter(|f| f.material_id == m.id).collect();
            if fr.len() < 2 {
                continue;
            }
            let rows = bragg_rows(m.id, &fr, m.density_g_cm3, &el).unwrap();
            for particle in ["proton", "electron"] {
                let mix: Vec<(f64, f64)> = rows
                    .iter()
                    .filter(|x| x.particle == particle)
                    .map(|x| (x.energy_mev, x.dedx_mev_cm2_g))
                    .collect();
                for e in [1.0, 10.0, 100.0] {
                    let d = (at(&mix, e) / at(&db[&(m.id, particle.to_string())], e) - 1.0).abs();
                    devs.entry(particle).or_default().push(d);
                    worst.push((d, format!("{} {particle} {e} MeV", m.name)));
                }
            }
        }
        worst.sort_by(|a, b| b.0.total_cmp(&a.0));
        for (d, w) in worst.iter().take(8) {
            eprintln!("  {:+.1}%  {w}", 100.0 * d);
        }
        for (p, mut v) in devs {
            v.sort_by(|a, b| a.total_cmp(b));
            let med = v[v.len() / 2];
            let p95 = v[(v.len() * 95) / 100];
            eprintln!(
                "{p}: median |dev| {:.1}%, 95th {:.1}% over {} points",
                100.0 * med,
                100.0 * p95,
                v.len()
            );
            assert!(med < 0.01, "{p}: median deviation {med:.3}");
            assert!(p95 < 0.04, "{p}: 95th-percentile deviation {p95:.3}");
        }
    }

    #[test]
    fn every_compendium_material_has_all_particles() {
        let r = repo();
        let (materials, elements) = crate::compendium::load_compendium(
            &r.join("data/compendium/materials.csv"),
            &r.join("data/compendium/material_elements.csv"),
        )
        .unwrap();
        let rows = stopping_rows(&r, &materials, &elements).unwrap();
        for m in &materials {
            for p in PARTICLES {
                assert!(
                    rows.iter()
                        .any(|r| r.material_id == m.id && r.particle == *p),
                    "material {} ({}) has no {p} stopping",
                    m.id,
                    m.name
                );
            }
        }
    }
}
