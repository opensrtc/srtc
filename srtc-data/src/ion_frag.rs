//! Light-ion and heavy-ion nuclear reactions for the 1D ion transport, from
//! `data/reference/ion_frag` (written by `geant4/ion_tables`, FTFP_BERT_EMZ).
//!
//! Per projectile (d, t, ³He, ⁴He and the principal GCR isotope of each
//! Z = 3–28) and kinetic energy per nucleon (10 MeV/n – 10 GeV/n):
//!
//! - `xs.csv`: inelastic cross section per atom [barn] on every element Z = 1–92;
//! - `yields.csv`, `spectra.csv`: per inelastic reaction on each of a set of
//!   target elements, the multiplicity of n, p, d, t, ³He, α and γ and each
//!   one's dN/dx on 60 log bins of the velocity ratio x = (E'/A')/(E/A)
//!   (γ: E'/(E/A)), 10⁻⁴ – 10;
//! - `frags.csv`: yield and mean x of every projectile-like fragment (x > 0.5)
//!   other than the light products above (Li and up, plus ⁶He-type exotics;
//!   a surviving projectile counts as its own species), as `ion:Z:A`.
//!
//! Library energies are TOTAL kinetic energy [MeV] = (E/A) · A_projectile.
//! The incident grid has 16 log points 10 MeV/n – 10 GeV/n plus a flat
//! continuation to 100 GeV/n. Below 10 MeV/n the runtime holds the first
//! point's σ; there is no evaluated channel to overlap, and A ≥ 2 ions are
//! cut at 10 MeV/n by default anyway.
//!
//! Each material gets one `<projectile>_<material>_g4ion` channel: σ is the
//! atom-fraction sum over its elements; product data are weighted per reaction
//! (fᵢσᵢ/σ) after interpolating each element between the two tabulated targets
//! that bracket it in A^(1/3) (the geometric scaling of nuclear overlap). The
//! runtime samples light products independently (velocity-scaled spectra) and
//! draws one heavy fragment per reaction
//! (`spawn_products` in the main crate).
//!
//! Light-product spectrum rows store the velocity ratio x in the
//! `secondary_mev` column, NOT an energy; the runtime scales it by E/A. Heavy
//! fragments get no spectrum: one fixed energy fraction (`mean x · A_f/A_p`,
//! yield-weighted over energy) per fragment species.
//!
//! Like `hadron_he`, this feeds the pointwise (1D) library; the 3D multigroup
//! library reads the alpha, ³He, deuteron and triton rows too, for its
//! light-ion blocks (`multigroup::helium`), including the per-reaction
//! `slow_remnant_energy_mev` it deposits locally ([`IonFrag::material_remnant_energy`]),
//! and has no block for heavier ions.
//!
//! Before this the 1D ion model was a placeholder: an ad-hoc σ, a fixed 0.75
//! leading fragment + 0.15 α + 0.10 p per reaction, and every light ion
//! absorbed outright — so it made no ²H, ³H or ³He at all.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use anyhow::{bail, Context, Result};

use crate::hadron_he::MaterialRows;
use crate::types::{ElementFraction, Mf6LawRow, Mf6SpectrumRow, ProductRow, ReactionRow};

const LIGHT: [&str; 7] = [
    "neutron", "proton", "deuteron", "triton", "he3", "alpha", "photon",
];
/// x-bin edges of `spectra.csv`.
fn x_edges() -> Vec<f64> {
    (0..=60)
        .map(|i| 1.0e-4 * 10f64.powf(i as f64 / 12.0))
        .collect()
}
/// Energy per nucleon the top values continue flat to [MeV/n].
const FLAT_TOP_MEV_PER_N: f64 = 1.0e5;

/// Mass number of a projectile spelled as in the database.
pub fn projectile_mass(tag: &str) -> Option<u16> {
    match tag {
        "deuteron" => Some(2),
        "triton" | "he3" => Some(3),
        "alpha" => Some(4),
        t => t.strip_prefix("ion:")?.split(':').nth(1)?.parse().ok(),
    }
}

type Key = (String, u32); // (projectile, target Z)

#[derive(Debug, Default)]
pub struct IonFrag {
    /// (projectile, Z) → [(E/A MeV/n, inelastic σ barn/atom)], every element.
    xs: BTreeMap<Key, Vec<(f64, f64)>>,
    /// (projectile, target Z) → product → [(E/A, multiplicity per reaction)]
    yields: BTreeMap<Key, BTreeMap<String, Vec<(f64, f64)>>>,
    /// (projectile, target Z) → product → [(E/A, dN/dx per bin of `x_edges`)]
    spectra: BTreeMap<Key, BTreeMap<String, Vec<(f64, Vec<f64>)>>>,
    /// (projectile, target Z) → fragment → [(E/A, yield per reaction, mean x)]
    frags: BTreeMap<Key, BTreeMap<String, Vec<(f64, f64, f64)>>>,
    /// (projectile, target Z) → [(E/A, kinetic energy per reaction [MeV] of
    /// the slow target remnants and other untabulated non-pion products)] —
    /// the generator's `slow_remnant_energy_mev` rows.
    remnant: BTreeMap<Key, Vec<(f64, f64)>>,
    /// Target elements the product tables were generated on, sorted.
    targets: Vec<u32>,
}

pub fn db_dir(repo: &Path) -> std::path::PathBuf {
    repo.join("data/reference/ion_frag")
}

impl IonFrag {
    pub fn load(repo: &Path) -> Result<Self> {
        let dir = db_dir(repo);
        let read = |name: &str| -> Result<csv::Reader<std::fs::File>> {
            let path = dir.join(name);
            csv::ReaderBuilder::new()
                .has_headers(true)
                .from_path(&path)
                .with_context(|| {
                    format!(
                        "ion reaction database {} missing (generate with geant4/ion_tables)",
                        path.display()
                    )
                })
        };
        let mut db = IonFrag::default();
        for rec in read("xs.csv")?.records() {
            let r = rec?;
            db.xs
                .entry((r[0].to_string(), r[1].parse()?))
                .or_default()
                .push((r[2].parse()?, r[3].parse()?));
        }
        let mut targets = BTreeSet::new();
        for rec in read("yields.csv")?.records() {
            let r = rec?;
            if &r[3] == "slow_remnant_energy_mev" {
                db.remnant
                    .entry((r[0].to_string(), r[1].parse()?))
                    .or_default()
                    .push((r[2].parse()?, r[4].parse()?));
                continue;
            }
            if !LIGHT.contains(&&r[3]) {
                continue;
            }
            let zt: u32 = r[1].parse()?;
            targets.insert(zt);
            db.yields
                .entry((r[0].to_string(), zt))
                .or_default()
                .entry(r[3].to_string())
                .or_default()
                .push((r[2].parse()?, r[4].parse()?));
        }
        let nb = x_edges().len() - 1;
        for rec in read("spectra.csv")?.records() {
            let r = rec?;
            let d: Vec<f64> = r[4]
                .split_whitespace()
                .map(str::parse)
                .collect::<std::result::Result<_, _>>()?;
            if d.len() != nb {
                bail!("ion spectra.csv: {} bins, expected {nb}", d.len());
            }
            db.spectra
                .entry((r[0].to_string(), r[1].parse()?))
                .or_default()
                .entry(r[3].to_string())
                .or_default()
                .push((r[2].parse()?, d));
        }
        for rec in read("frags.csv")?.records() {
            let r = rec?;
            db.frags
                .entry((r[0].to_string(), r[1].parse()?))
                .or_default()
                .entry(r[3].to_string())
                .or_default()
                .push((r[2].parse()?, r[4].parse()?, r[5].parse()?));
        }
        for v in db.xs.values_mut() {
            v.sort_by(|a, b| a.0.total_cmp(&b.0));
        }
        for m in db.yields.values_mut() {
            m.values_mut()
                .for_each(|v| v.sort_by(|a, b| a.0.total_cmp(&b.0)));
        }
        for m in db.spectra.values_mut() {
            m.values_mut()
                .for_each(|v| v.sort_by(|a, b| a.0.total_cmp(&b.0)));
        }
        for v in db.remnant.values_mut() {
            v.sort_by(|a, b| a.0.total_cmp(&b.0));
        }
        for m in db.frags.values_mut() {
            m.values_mut()
                .for_each(|v| v.sort_by(|a, b| a.0.total_cmp(&b.0)));
        }
        db.targets = targets.into_iter().collect();
        if db.xs.is_empty() || db.targets.is_empty() {
            bail!("ion reaction database {} is empty", dir.display());
        }
        Ok(db)
    }

    /// Projectiles in the database, in a stable order.
    pub fn projectiles(&self) -> Vec<String> {
        let set: BTreeSet<String> = self.xs.keys().map(|(p, _)| p.clone()).collect();
        set.into_iter().collect()
    }

    fn grid(&self, projectile: &str) -> Vec<f64> {
        self.xs
            .iter()
            .find(|((p, _), _)| p == projectile)
            .map(|(_, v)| v.iter().map(|x| x.0).collect())
            .unwrap_or_default()
    }

    /// The two tabulated targets bracketing element `z` in A^(1/3), with the
    /// interpolation weight of the upper one.
    fn bracket(&self, z: u32) -> (u32, u32, f64) {
        let cube = |z: u32| crate::evaluated::element_atomic_mass(z).cbrt();
        let t = &self.targets;
        if z <= t[0] {
            return (t[0], t[0], 0.0);
        }
        if z >= *t.last().unwrap() {
            let l = *t.last().unwrap();
            return (l, l, 0.0);
        }
        let i = t.partition_point(|&v| v < z);
        let (lo, hi) = (t[i - 1], t[i]);
        if hi == z {
            return (z, z, 0.0);
        }
        let w = (cube(z) - cube(lo)) / (cube(hi) - cube(lo));
        (lo, hi, w.clamp(0.0, 1.0))
    }

    /// Per-reaction kinetic energy [MeV] that `projectile` reactions in a
    /// material leave in slow target remnants (z ≥ 3 at x ≤ 0.5, and anything
    /// else neither light, pion nor projectile-like) — the energy no light-ion
    /// block carries. `(total projectile kinetic energy [MeV], MeV per
    /// reaction)` at the generator energies, weighted per reaction (fᵢσᵢ/σ)
    /// and interpolated between bracketing targets exactly like the yields.
    pub fn material_remnant_energy(
        &self,
        projectile: &str,
        fractions: &[&ElementFraction],
    ) -> Vec<(f64, f64)> {
        let Some(a_p) = projectile_mass(projectile) else {
            return Vec::new();
        };
        let a_p = f64::from(a_p);
        let grid = self.grid(projectile);
        let parts: Vec<(f64, u32)> = fractions
            .iter()
            .filter(|f| f.atom_fraction > 0.0)
            .filter(|f| self.xs.contains_key(&(projectile.to_string(), f.z)))
            .map(|f| (f.atom_fraction, f.z))
            .collect();
        if parts.is_empty() || grid.is_empty() {
            return Vec::new();
        }
        let key = |z: u32| (projectile.to_string(), z);
        let sig = |z: u32, e: f64| interp(&self.xs[&key(z)], e);
        let tot = |e: f64| parts.iter().map(|(f, z)| f * sig(*z, e)).sum::<f64>();
        let rem = |zt: u32, e: f64| self.remnant.get(&key(zt)).map_or(0.0, |c| interp(c, e));
        grid.iter()
            .map(|&epn| {
                let t = tot(epn).max(f64::MIN_POSITIVE);
                let e_rem: f64 = parts
                    .iter()
                    .map(|(f, z)| {
                        let (lo, hi, w) = self.bracket(*z);
                        f * sig(*z, epn) / t * ((1.0 - w) * rem(lo, epn) + w * rem(hi, epn))
                    })
                    .sum();
                (epn * a_p, e_rem)
            })
            .collect()
    }

    /// Rows for one projectile in one material.
    pub fn material_rows(
        &self,
        projectile: &str,
        material_id: u16,
        label: &str,
        fractions: &[&ElementFraction],
    ) -> MaterialRows {
        let mut out = MaterialRows::default();
        let Some(a_p) = projectile_mass(projectile) else {
            return out;
        };
        let a_p = f64::from(a_p);
        let grid = self.grid(projectile);
        // Elements without a σ table are dropped silently (hadron_he warns);
        // xs.csv covers Z = 1–92, so only Z > 92 can be missing.
        let parts: Vec<(f64, u32)> = fractions
            .iter()
            .filter(|f| f.atom_fraction > 0.0)
            .filter(|f| self.xs.contains_key(&(projectile.to_string(), f.z)))
            .map(|f| (f.atom_fraction, f.z))
            .collect();
        if parts.is_empty() || grid.is_empty() {
            return out;
        }
        let key = |z: u32| (projectile.to_string(), z);
        let sig = |z: u32, e: f64| interp(&self.xs[&key(z)], e);
        let sig_mat = |e: f64| parts.iter().map(|(f, z)| f * sig(*z, e)).sum::<f64>();
        let weights = |e: f64| -> Vec<(f64, u32)> {
            let tot = sig_mat(e).max(f64::MIN_POSITIVE);
            parts
                .iter()
                .map(|(f, z)| (f * sig(*z, e) / tot, *z))
                .collect()
        };
        // Per-target-element value interpolated between bracketing targets.
        let at_element = |z: u32, f: &dyn Fn(u32) -> f64| -> f64 {
            let (lo, hi, w) = self.bracket(z);
            (1.0 - w) * f(lo) + w * f(hi)
        };

        let channel = format!("{}_{}_g4ion", projectile.replace(':', "_"), label);
        let top = *grid.last().unwrap();
        let mut epns = grid.clone();
        epns.push(FLAT_TOP_MEV_PER_N);
        for &epn in &epns {
            out.reactions.push(ReactionRow {
                projectile: projectile.to_string(),
                target_id: material_id,
                energy_mev: epn * a_p,
                channel: channel.clone(),
                sigma_barn: sig_mat(epn.min(top)),
            });
        }

        // Light products: yields and velocity-ratio spectra.
        let edges = x_edges();
        for prod in LIGHT {
            let yld = |zt: u32, e: f64| {
                self.yields
                    .get(&key(zt))
                    .and_then(|m| m.get(prod))
                    .map_or(0.0, |c| interp(c, e))
            };
            let ys: Vec<(f64, f64)> = epns
                .iter()
                .map(|&epn| {
                    let e = epn.min(top);
                    let y = weights(e)
                        .iter()
                        .map(|(w, z)| w * at_element(*z, &|zt| yld(zt, e)))
                        .sum();
                    (epn * a_p, y)
                })
                .collect();
            if ys.iter().all(|p| p.1 <= 0.0) {
                continue;
            }
            out.products.push(ProductRow {
                channel: channel.clone(),
                product: prod.to_string(),
                multiplicity: 1.0,
                energy_fraction: 0.5,
            });
            for (e, y) in ys {
                out.yields.push(Mf6LawRow {
                    channel: channel.clone(),
                    product: prod.to_string(),
                    law: 7,
                    energy_mev: e,
                    value: y,
                });
            }
            // Spectra at the generator energies only: in x the shapes change
            // slowly with energy, so the runtime's nearest-incident-row
            // sampling (`EmissionSpectra::sample`) is a good shape anywhere.
            for &epn in &grid {
                let spec_at = |zt: u32| -> Option<Vec<f64>> {
                    let tab = self.spectra.get(&key(zt))?.get(prod)?;
                    tab.iter()
                        .find(|(e, _)| (*e / epn - 1.0).abs() < 1e-6)
                        .map(|(_, s)| s.clone())
                };
                let mut mix = vec![0.0; edges.len() - 1];
                for (w, z) in weights(epn) {
                    let (lo, hi, wt) = self.bracket(z);
                    for (zt, wz) in [(lo, 1.0 - wt), (hi, wt)] {
                        if wz <= 0.0 {
                            continue;
                        }
                        let Some(s) = spec_at(zt) else { continue };
                        let n: f64 = s
                            .iter()
                            .enumerate()
                            .map(|(b, d)| d * (edges[b + 1] - edges[b]))
                            .sum();
                        if n > 0.0 {
                            let y = yld(zt, epn);
                            for (b, d) in s.iter().enumerate() {
                                mix[b] += w * wz * y * d / n;
                            }
                        }
                    }
                }
                let Some(first) = mix.iter().position(|d| *d > 0.0) else {
                    continue;
                };
                let last = mix.iter().rposition(|d| *d > 0.0).unwrap();
                for (b, d) in mix.iter().enumerate().take(last + 1).skip(first) {
                    out.spectra.push(Mf6SpectrumRow {
                        channel: channel.clone(),
                        product: prod.to_string(),
                        incident_mev: epn * a_p,
                        // velocity ratio x, not MeV: see the module docs
                        secondary_mev: (edges[b] * edges[b + 1]).sqrt(),
                        density: *d,
                    });
                }
            }
        }

        // Heavy fragments: yield curve + fixed energy fraction (mean x · A_f/A_p:
        // the fragment's share of the projectile's total kinetic energy, with
        // mean x averaged over the sparse energy grid, weighted by yield).
        let mut names = BTreeSet::new();
        for (_, z) in &parts {
            let (lo, hi, _) = self.bracket(*z);
            for zt in [lo, hi] {
                if let Some(m) = self.frags.get(&key(zt)) {
                    names.extend(m.keys().cloned());
                }
            }
        }
        for name in names {
            let Some(a_f) = name.split(':').nth(2).and_then(|s| s.parse::<f64>().ok()) else {
                continue;
            };
            let frag = |zt: u32, e: f64| -> (f64, f64) {
                self.frags
                    .get(&key(zt))
                    .and_then(|m| m.get(&name))
                    .map_or((0.0, 0.0), |c| {
                        let y = interp(&c.iter().map(|p| (p.0, p.1)).collect::<Vec<_>>(), e);
                        let x = interp(&c.iter().map(|p| (p.0, p.2)).collect::<Vec<_>>(), e);
                        (y, x)
                    })
            };
            let (mut ysum, mut xsum) = (0.0, 0.0);
            let mut ypts = Vec::new();
            // Fragment yields vary slowly with energy, and there are ~100
            // species per heavy projectile: every third generator point (plus
            // the top and the flat continuation) keeps the library ~3x smaller
            // for these rows with no visible change in the yield curves.
            let sparse: Vec<f64> = epns
                .iter()
                .enumerate()
                .filter(|(i, &e)| i % 3 == 0 || e >= top)
                .map(|(_, &e)| e)
                .collect();
            for &epn in &sparse {
                let e = epn.min(top);
                let mut y = 0.0;
                for (w, z) in weights(e) {
                    let yy = at_element(z, &|zt| frag(zt, e).0);
                    let xx = at_element(z, &|zt| frag(zt, e).1);
                    y += w * yy;
                    ysum += w * yy;
                    xsum += w * yy * xx;
                }
                ypts.push((epn * a_p, y));
            }
            if ysum <= 0.0 {
                continue;
            }
            let mean_x = xsum / ysum;
            out.products.push(ProductRow {
                channel: channel.clone(),
                product: name.clone(),
                multiplicity: 1.0,
                energy_fraction: mean_x * a_f / a_p,
            });
            for (e, y) in ypts {
                out.yields.push(Mf6LawRow {
                    channel: channel.clone(),
                    product: name.clone(),
                    law: 7,
                    energy_mev: e,
                    value: y,
                });
            }
        }
        out
    }
}

/// Linear in y, logarithmic in E (ENDF INT=3), clamped at both ends.
fn interp(curve: &[(f64, f64)], e: f64) -> f64 {
    if curve.is_empty() {
        return 0.0;
    }
    if e <= curve[0].0 {
        return curve[0].1;
    }
    for w in curve.windows(2) {
        let ((e0, y0), (e1, y1)) = (w[0], w[1]);
        if e <= e1 {
            return y0 + (y1 - y0) * (e / e0).ln() / (e1 / e0).ln();
        }
    }
    curve[curve.len() - 1].1
}

#[cfg(test)]
mod tests {
    use super::*;

    fn repo() -> std::path::PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("..")
    }

    fn al() -> ElementFraction {
        ElementFraction {
            material_id: 182,
            element: "Al".into(),
            z: 13,
            weight_fraction: 1.0,
            atom_fraction: 1.0,
            atom_density_atoms_b_cm: 0.06,
        }
    }

    #[test]
    fn projectile_masses_parse() {
        assert_eq!(projectile_mass("alpha"), Some(4));
        assert_eq!(projectile_mass("ion:26:56"), Some(56));
        assert_eq!(projectile_mass("he3"), Some(3));
        assert_eq!(projectile_mass("pion"), None);
    }

    #[test]
    fn carbon_on_aluminium_is_physical() {
        let Ok(db) = IonFrag::load(&repo()) else {
            return;
        };
        let a = al();
        let rows = db.material_rows("ion:6:12", 182, "Al", &[&a]);
        // σ(¹²C + Al) is ~1.3–1.5 b over 100 MeV/n – 1 GeV/n.
        for r in rows
            .reactions
            .iter()
            .filter(|r| (1200.0..12_000.0).contains(&r.energy_mev))
        {
            assert!(
                (1.2..1.6).contains(&r.sigma_barn),
                "σ {} at {}",
                r.sigma_barn,
                r.energy_mev
            );
        }
        // Light fragments are made; boron and beryllium fragments come out near
        // the projectile's velocity.
        for p in ["deuteron", "triton", "he3", "alpha"] {
            assert!(
                rows.yields.iter().any(|y| y.product == p && y.value > 0.01),
                "no {p}"
            );
        }
        let b11 = rows
            .products
            .iter()
            .find(|p| p.product == "ion:5:11")
            .expect("¹¹B fragment");
        let x = b11.energy_fraction * 12.0 / 11.0;
        assert!((0.85..1.1).contains(&x), "¹¹B velocity ratio {x}");
        // Nothing heavier than the projectile.
        assert!(rows
            .products
            .iter()
            .filter_map(|p| p.product.strip_prefix("ion:"))
            .all(|s| s.split(':').nth(1).unwrap().parse::<u32>().unwrap() <= 12));
    }

    /// Slow-remnant energy of an alpha on aluminium: a few MeV per reaction at
    /// 10 MeV/n, under ~20 MeV through 1 GeV/n (the light-ion block top is
    /// 2 GeV/n).
    #[test]
    fn alpha_on_aluminium_remnant_energy_is_physical() {
        let Ok(db) = IonFrag::load(&repo()) else {
            return;
        };
        let a = al();
        let r = db.material_remnant_energy("alpha", &[&a]);
        assert_eq!(r.len(), 16);
        assert!((r[0].0 - 40.0).abs() < 1e-6, "{:?}", r[0]);
        assert!((3.0..8.0).contains(&r[0].1), "{:?}", r[0]);
        for (e, mev) in &r {
            if *e <= 4.0 * 1000.0 + 1.0 {
                assert!((1.0..20.0).contains(mev), "{e} MeV: {mev}");
            }
        }
        assert!(db.material_remnant_energy("pion", &[&a]).is_empty());
    }

    #[test]
    fn target_interpolation_is_bracketed() {
        let Ok(db) = IonFrag::load(&repo()) else {
            return;
        };
        let (lo, hi, w) = db.bracket(14); // Si between Al and Fe
        assert_eq!((lo, hi), (13, 26));
        assert!((0.0..0.3).contains(&w), "{w}");
        assert_eq!(db.bracket(13), (13, 13, 0.0));
    }
}
