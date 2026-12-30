//! Proton and neutron nuclear data above the 200 MeV top of the evaluated
//! (JENDL-5 / ENDF) hadron sublibraries, from `data/reference/hadron_he`.
//!
//! The database is written by `geant4/hadron_tables` (FTFP_BERT_EMZ): per
//! element Z = 1–92 and projectile, the inelastic cross section, the mean
//! multiplicity of each light product (n, p, d, t, ³He, α, γ) per inelastic
//! reaction, and each product's dN/dE' [1/MeV per reaction] on a fixed log grid
//! of secondary energy (0.1 MeV – 10 GeV, 10 bins per decade). The incident
//! grid is 150 MeV plus 25 log-spaced points 200 MeV – 10 GeV; only the points
//! at and above 200 MeV are used here. `cosines.csv` gives the mean cosine to
//! the beam of the products in each spectrum bin; only the 3D library reads it
//! (the 1D engine flies nuclear products straight on).
//!
//! Without it the transport fell back above 200 MeV to the heavy-ion model
//! (Tripathi σ + abrasion), which runs 10–40% high in σ for nucleons and absorbs
//! the nucleon outright with no fast secondaries: the root cause of the 1D
//! deep-proton deficit against OLTARIS (0.50 at 100 g/cm² Al).
//!
//! Each material gets one channel `<projectile>_<label>_g4he` starting just above
//! 200 MeV (the evaluated channels stop at 200 MeV, so the two never overlap):
//! σ_mat = Σ fᵢ σᵢ over atom fractions; multiplicities and spectra are weighted
//! per reaction, fᵢ σᵢ / σ_mat. Above 10 GeV σ and the yields continue flat at
//! their 10 GeV values (to 1 TeV); no spectrum rows are written above 10 GeV,
//! so the runtime (nearest incident row) uses the 10 GeV spectra there.
//! Pions (≈10% of the energy at 1 GeV) are not transported by the 1D engine.
//!
//! It feeds both libraries: the POINTWISE one (`hadronic.h5`, 1D engine) here,
//! and since 2026-12 the 3D multigroup one through `multigroup::g4_region`
//! (every hadron production table and the non-elastic σ above 200 MeV; the
//! light-ion production read it before). The multigroup build's own
//! parameterised spallation extension is gone.

use std::collections::BTreeMap;
use std::path::Path;

use anyhow::{bail, Context, Result};

use crate::types::{ElementFraction, Mf6LawRow, Mf6SpectrumRow, ProductRow, ReactionRow};

/// Evaluated data end here; the channel starts just above it.
pub const EVALUATED_TOP_MEV: f64 = 200.0;
/// Flat continuation of the top (10 GeV) values out to this energy.
const FLAT_TOP_MEV: f64 = 1.0e6;
/// Incident-energy step of the spectra written to the library (log ratio).
const SPECTRUM_STEP_RATIO: f64 = 1.04;

const PRODUCTS: [&str; 7] = [
    "neutron", "proton", "deuteron", "triton", "he3", "alpha", "gamma",
];

/// Library product name for a database product name.
fn library_product(p: &str) -> &str {
    if p == "gamma" {
        "photon"
    } else {
        p
    }
}

/// Secondary-energy bin edges [MeV] the generator histograms on.
fn spectrum_edges() -> Vec<f64> {
    (0..=50)
        .map(|i| 0.1 * 10f64.powf(i as f64 / 10.0))
        .collect()
}

type Key = (String, u32);

#[derive(Debug, Default)]
pub struct HadronHe {
    /// (projectile, Z) → [(E MeV, inelastic σ barn/atom)]
    xs: BTreeMap<Key, Vec<(f64, f64)>>,
    /// (projectile, Z) → product → [(E MeV, multiplicity per inelastic reaction)]
    yields: BTreeMap<Key, BTreeMap<String, Vec<(f64, f64)>>>,
    /// (projectile, Z) → product → [(E MeV, dN/dE' [1/MeV] per bin of
    /// `spectrum_edges`)]
    spectra: BTreeMap<Key, BTreeMap<String, Vec<(f64, Vec<f64>)>>>,
    /// The same, each bin multiplied by its products' mean cosine: the
    /// quantity that adds up between energies and elements.
    currents: BTreeMap<Key, BTreeMap<String, Vec<(f64, Vec<f64>)>>>,
}

pub fn db_dir(repo: &Path) -> std::path::PathBuf {
    repo.join("data/reference/hadron_he")
}

impl HadronHe {
    pub fn load(repo: &Path) -> Result<Self> {
        let dir = db_dir(repo);
        let mut db = HadronHe::default();
        let read = |name: &str| -> Result<csv::Reader<std::fs::File>> {
            let path = dir.join(name);
            csv::ReaderBuilder::new()
                .has_headers(true)
                .from_path(&path)
                .with_context(|| {
                    format!(
                        "high-energy hadron database {} missing (generate with geant4/hadron_tables)",
                        path.display()
                    )
                })
        };
        for rec in read("xs.csv")?.records() {
            let r = rec?;
            let key = (r[0].to_string(), r[1].parse()?);
            db.xs
                .entry(key)
                .or_default()
                .push((r[2].parse()?, r[3].parse()?));
        }
        for rec in read("yields.csv")?.records() {
            let r = rec?;
            if !PRODUCTS.contains(&&r[3]) {
                continue;
            }
            let key = (r[0].to_string(), r[1].parse()?);
            db.yields
                .entry(key)
                .or_default()
                .entry(r[3].to_string())
                .or_default()
                .push((r[2].parse()?, r[4].parse()?));
        }
        let nb = spectrum_edges().len() - 1;
        for (name, table) in [
            ("spectra.csv", &mut db.spectra),
            ("cosines.csv", &mut db.currents),
        ] {
            for rec in read(name)?.records() {
                let r = rec?;
                let bins: Vec<f64> = r[4]
                    .split_whitespace()
                    .map(str::parse)
                    .collect::<std::result::Result<_, _>>()?;
                if bins.len() != nb {
                    bail!("{name}: {} bins, expected {nb}", bins.len());
                }
                let key = (r[0].to_string(), r[1].parse()?);
                table
                    .entry(key)
                    .or_default()
                    .entry(r[3].to_string())
                    .or_default()
                    .push((r[2].parse()?, bins));
            }
        }
        for v in db.xs.values_mut() {
            v.sort_by(|a, b| a.0.total_cmp(&b.0));
        }
        for m in db.yields.values_mut() {
            for v in m.values_mut() {
                v.sort_by(|a, b| a.0.total_cmp(&b.0));
            }
        }
        for m in db.spectra.values_mut().chain(db.currents.values_mut()) {
            for v in m.values_mut() {
                v.sort_by(|a, b| a.0.total_cmp(&b.0));
            }
        }
        for (key, products) in &mut db.currents {
            for (product, rows) in products {
                let spectra = db.spectra.get(key).and_then(|m| m.get(product));
                let same_rows = |s: &&Vec<(f64, Vec<f64>)>| {
                    s.len() == rows.len() && s.iter().zip(rows.iter()).all(|(a, b)| a.0 == b.0)
                };
                let Some(spectra) = spectra.filter(same_rows) else {
                    bail!("cosines.csv and spectra.csv list different {product} rows for {key:?}");
                };
                for ((_, mu), (_, density)) in rows.iter_mut().zip(spectra) {
                    mu.iter_mut().zip(density).for_each(|(m, d)| *m *= d);
                }
            }
        }
        if db.xs.is_empty() {
            bail!("high-energy hadron database {} is empty", dir.display());
        }
        Ok(db)
    }

    /// Generator incident grid above the evaluated top, shared by all elements.
    fn grid(&self, projectile: &str) -> Vec<f64> {
        let mut g: Vec<f64> = self
            .xs
            .iter()
            .find(|((p, _), _)| p == projectile)
            .map(|(_, v)| v.iter().map(|x| x.0).collect())
            .unwrap_or_default();
        g.retain(|&e| e >= EVALUATED_TOP_MEV - 1e-9);
        g
    }

    /// Rows for one material: the `_g4he` channel's σ, products, yields and spectra.
    pub fn material_rows(
        &self,
        projectile: &str,
        material_id: u16,
        label: &str,
        fractions: &[&ElementFraction],
    ) -> MaterialRows {
        let mut out = MaterialRows::default();
        let parts: Vec<(f64, u32)> = fractions
            .iter()
            .filter(|f| f.atom_fraction > 0.0)
            .filter_map(|f| {
                let key = (projectile.to_string(), f.z);
                if self.xs.contains_key(&key) {
                    Some((f.atom_fraction, f.z))
                } else {
                    eprintln!(
                        "srtc-data: no high-energy {projectile} data for Z={} (material {material_id}) — skipped above {EVALUATED_TOP_MEV} MeV",
                        f.z
                    );
                    None
                }
            })
            .collect();
        let grid = self.grid(projectile);
        if parts.is_empty() || grid.is_empty() {
            return out;
        }
        let channel = format!("{projectile}_{label}_g4he");
        let sig = |z: u32, e: f64| interp(&self.xs[&(projectile.to_string(), z)], e);
        let sig_mat = |e: f64| parts.iter().map(|(f, z)| f * sig(*z, e)).sum::<f64>();

        // σ: generator grid, first point nudged above the evaluated top, plus
        // the flat continuation.
        let mut sig_pts: Vec<(f64, f64)> = grid
            .iter()
            .map(|&e| {
                let at = if e <= EVALUATED_TOP_MEV {
                    EVALUATED_TOP_MEV * (1.0 + 1e-6)
                } else {
                    e
                };
                (at, sig_mat(e))
            })
            .collect();
        let top = *grid.last().unwrap();
        sig_pts.push((FLAT_TOP_MEV, sig_mat(top)));
        // The runtime clamps a channel curve to its first value below its first
        // point, so a leading zero at the evaluated top keeps this channel from
        // adding to the evaluated ones below 200 MeV.
        let leading_zero = std::iter::once((EVALUATED_TOP_MEV, 0.0));
        for (e, s) in leading_zero.chain(sig_pts.iter().copied()) {
            out.reactions.push(ReactionRow {
                projectile: projectile.to_string(),
                target_id: material_id,
                energy_mev: e,
                channel: channel.clone(),
                sigma_barn: s,
            });
        }

        // Per-reaction weights of each element at energy e.
        let weights = |e: f64| -> Vec<(f64, u32)> {
            let tot = sig_mat(e).max(f64::MIN_POSITIVE);
            parts
                .iter()
                .map(|(f, z)| (f * sig(*z, e) / tot, *z))
                .collect()
        };
        let edges = spectrum_edges();
        for prod in PRODUCTS {
            let lib = library_product(prod);
            let yield_at = |z: u32, e: f64| -> f64 {
                self.yields
                    .get(&(projectile.to_string(), z))
                    .and_then(|m| m.get(prod))
                    .map_or(0.0, |c| interp(c, e))
            };
            let mut ypts: Vec<(f64, f64)> = sig_pts
                .iter()
                .map(|&(at, _)| {
                    let e = at.min(top).max(EVALUATED_TOP_MEV);
                    let y = weights(e).iter().map(|(w, z)| w * yield_at(*z, e)).sum();
                    (at, y)
                })
                .collect();
            if ypts.iter().all(|p| p.1 <= 0.0) {
                continue;
            }
            // Every product carries a yield curve and spectra, so the runtime
            // never uses the nominal multiplicity / energy fraction here.
            out.products.push(ProductRow {
                channel: channel.clone(),
                product: lib.to_string(),
                multiplicity: 1.0,
                energy_fraction: 0.5,
            });
            for (e, y) in ypts.drain(..) {
                out.yields.push(Mf6LawRow {
                    channel: channel.clone(),
                    product: lib.to_string(),
                    law: 7,
                    energy_mev: e,
                    value: y,
                });
            }
            // Spectra on a dense incident grid (ratio 1.04, vs 1.18 for the
            // generator): each element's spectrum interpolated bin by bin in
            // log E between its two bracketing generator points, then mixed.
            // The upper neighbour can populate bins above E; those bins are
            // dropped when the rows are written below, and the bin containing
            // E has its representative energy clamped to E.
            let spec_at = |z: u32, e: f64| -> Option<(Vec<f64>, Vec<f64>)> {
                let key = (projectile.to_string(), z);
                let spectrum = self.spectra.get(&key)?.get(prod)?;
                let current = self.currents.get(&key)?.get(prod)?;
                Some((interp_spectrum(spectrum, e), interp_spectrum(current, e)))
            };
            let mut e = EVALUATED_TOP_MEV;
            while e <= top * (1.0 + 1e-9) {
                let mut mix = vec![0.0; edges.len() - 1];
                let mut mix_current = vec![0.0; edges.len() - 1];
                for (w, z) in weights(e) {
                    let y = yield_at(z, e);
                    if let Some((s, current)) = spec_at(z, e) {
                        // Normalise each element's spectrum to its own multiplicity
                        // so the mix is a per-reaction density.
                        let n: f64 = s
                            .iter()
                            .enumerate()
                            .map(|(b, d)| d * (edges[b + 1] - edges[b]))
                            .sum();
                        if n > 0.0 {
                            for (b, d) in s.iter().enumerate() {
                                mix[b] += w * y * d / n;
                                mix_current[b] += w * y * current[b] / n;
                            }
                        }
                    }
                }
                let at = if e <= EVALUATED_TOP_MEV {
                    EVALUATED_TOP_MEV * (1.0 + 1e-6)
                } else {
                    e
                };
                if mix.iter().any(|d| *d > 0.0) {
                    for (b, d) in mix.iter().enumerate() {
                        let lo = edges[b];
                        if lo > e {
                            break;
                        }
                        out.spectra.push(Mf6SpectrumRow {
                            channel: channel.clone(),
                            product: lib.to_string(),
                            incident_mev: at,
                            secondary_mev: (lo * edges[b + 1]).sqrt().min(e),
                            density: *d,
                        });
                        out.cosines.push(if *d > 0.0 {
                            (mix_current[b] / d).clamp(-1.0, 1.0)
                        } else {
                            0.0
                        });
                    }
                }
                e *= SPECTRUM_STEP_RATIO;
            }
        }
        out
    }
}

#[derive(Debug, Default)]
pub struct MaterialRows {
    pub reactions: Vec<ReactionRow>,
    pub products: Vec<ProductRow>,
    pub yields: Vec<Mf6LawRow>,
    pub spectra: Vec<Mf6SpectrumRow>,
    /// Mean cosine to the beam of each row of `spectra`; empty where the
    /// source has no angles (`ion_frag`).
    pub cosines: Vec<f64>,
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
            let t = (e / e0).ln() / (e1 / e0).ln();
            return y0 + t * (y1 - y0);
        }
    }
    curve[curve.len() - 1].1
}

/// Bin-by-bin version of [`interp`] for a table of spectra.
fn interp_spectrum(tab: &[(f64, Vec<f64>)], e: f64) -> Vec<f64> {
    if e <= tab[0].0 {
        return tab[0].1.clone();
    }
    for w in tab.windows(2) {
        let ((e0, s0), (e1, s1)) = (&w[0], &w[1]);
        if e <= *e1 {
            let t = (e / e0).ln() / (e1 / e0).ln();
            return s0.iter().zip(s1).map(|(a, b)| a + t * (b - a)).collect();
        }
    }
    tab[tab.len() - 1].1.clone()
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
    fn aluminium_cross_section_joins_jendl_and_rises_to_measured() {
        let Ok(db) = HadronHe::load(&repo()) else {
            return;
        };
        let a = al();
        let rows = db.material_rows("proton", 182, "al", &[&a]);
        let s = |e: f64| {
            interp(
                &rows
                    .reactions
                    .iter()
                    .map(|r| (r.energy_mev, r.sigma_barn))
                    .collect::<Vec<_>>(),
                e,
            )
        };
        // JENDL-5 p+Al nonelastic is 0.407 b at 200 MeV; measured σ_R ≈ 0.44–0.46 b at 1 GeV.
        assert!((s(200.1) - 0.407).abs() < 0.03, "σ(200) = {}", s(200.1));
        assert!(
            (0.43..0.48).contains(&s(1000.0)),
            "σ(1 GeV) = {}",
            s(1000.0)
        );
        // Nothing below the evaluated top except the leading zero.
        assert!(rows
            .reactions
            .iter()
            .all(|r| r.energy_mev > EVALUATED_TOP_MEV
                || (r.energy_mev == EVALUATED_TOP_MEV && r.sigma_barn == 0.0)));
    }

    #[test]
    fn secondary_energy_does_not_exceed_incident_budget() {
        let Ok(db) = HadronHe::load(&repo()) else {
            return;
        };
        let a = al();
        let rows = db.material_rows("proton", 182, "al", &[&a]);
        let edges = spectrum_edges();
        for e in [250.0, 1000.0, 5000.0] {
            // Energy carried by the light products per reaction, Σ ∫ E' dN/dE',
            // must stay below E (binding, recoil and pions take the rest) and
            // carry most of it below the pion threshold region.
            let inc = rows
                .spectra
                .iter()
                .map(|r| r.incident_mev)
                .min_by(|a, b| (a - e).abs().total_cmp(&(b - e).abs()))
                .unwrap();
            let mut carried = 0.0;
            for r in rows.spectra.iter().filter(|r| r.incident_mev == inc) {
                let b = ((10.0 * (r.secondary_mev / 0.1).log10()).floor() as usize).min(49);
                let b = if edges[b] > r.secondary_mev { b - 1 } else { b };
                carried += r.density * (edges[b + 1] - edges[b]) * r.secondary_mev;
            }
            let frac = carried / inc;
            assert!(
                (0.45..1.05).contains(&frac),
                "light products carry {frac:.2} of {inc:.0} MeV"
            );
        }
    }
}
