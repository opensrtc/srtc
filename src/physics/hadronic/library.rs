//! Fast reader for `hadronic.h5`.
//!
//! The file is column-oriented: 13 million rows whose channel and product are
//! small integer codes into a list of labels. `srtc_data::load_libraries` turns
//! every row into a struct owning two `String`s, which was 60% of the start-up
//! of every run (some 25 million string copies). This reader keeps the codes,
//! groups rows by them, and only then builds the curves, so a label is copied
//! once per curve.
//!
//! The result is the same [`HadronicTables`]: rows keep their file order inside
//! a group, which is what the stable sorts and the CDF integration in
//! [`EmissionSpectra::from_points`] see (`matches_the_row_reader`).

use anyhow::{ensure, Context, Result};
use hdf5::types::VarLenUnicode;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::path::Path;
use std::str::FromStr;

use super::tables::{
    ChannelEmission, ChannelYields, EmissionSpectra, HadronicTables, ReactionPoints,
};
use crate::physics::tables::MaterialScope;
use crate::physics::types::{MaterialKind, ParticleKind, ProductRow};

/// A string column: one code per row into `labels`, which are distinct.
struct Labels {
    codes: Vec<u32>,
    labels: Vec<String>,
}

impl Labels {
    /// Reads both layouts `srtc_data` writes: codes plus `<name>_labels` (since
    /// 2026-12-09), or one string per row before that.
    fn read(group: &hdf5::Group, name: &str) -> Result<Self> {
        let strings =
            |name: &str| -> Result<Vec<VarLenUnicode>> { Ok(group.dataset(name)?.read_raw()?) };
        let labels_name = format!("{name}_labels");
        let (codes, raw) = if group.link_exists(&labels_name) {
            (
                Some(group.dataset(name)?.read_raw::<u32>()?),
                strings(&labels_name)?,
            )
        } else {
            (None, strings(name)?)
        };
        // Give equal strings one code, so a group is one label.
        let mut index: HashMap<&str, u32> = HashMap::new();
        let mut labels = Vec::new();
        let distinct: Vec<u32> = raw
            .iter()
            .map(|s| {
                *index.entry(s.as_str()).or_insert_with(|| {
                    labels.push(s.as_str().to_string());
                    labels.len() as u32 - 1
                })
            })
            .collect();
        let codes = match codes {
            None => distinct,
            Some(mut codes) => {
                for c in &mut codes {
                    *c = *distinct.get(*c as usize).with_context(|| {
                        format!("{name}: code {c} outside its {} labels", distinct.len())
                    })?;
                }
                codes
            }
        };
        Ok(Self { codes, labels })
    }

    /// Per label, the particle it names (`None` for one this build does not
    /// know, whose rows are skipped).
    fn particles(&self) -> Vec<Option<ParticleKind>> {
        self.labels
            .iter()
            .map(|l| ParticleKind::from_str(l).ok())
            .collect()
    }
}

/// Row indices grouped by key, groups in order of first appearance and rows in
/// file order. Consecutive rows nearly always share a key, so runs are looked
/// up once.
fn group_rows<K: Copy + Eq + std::hash::Hash>(
    n: usize,
    key: impl Fn(usize) -> Option<K>,
) -> Groups<K> {
    let mut index: HashMap<K, usize> = HashMap::new();
    let mut groups: Vec<(K, Vec<std::ops::Range<usize>>)> = Vec::new();
    let mut start = 0;
    while start < n {
        let k = key(start);
        let mut end = start + 1;
        while end < n && key(end) == k {
            end += 1;
        }
        if let Some(k) = k {
            let g = *index.entry(k).or_insert_with(|| {
                groups.push((k, Vec::new()));
                groups.len() - 1
            });
            groups[g].1.push(start..end);
        }
        start = end;
    }
    groups
}

/// Rows in groups, as [`group_rows`] gives them.
type Groups<K> = Vec<(K, Vec<std::ops::Range<usize>>)>;

/// The rows of a float column that some group needs. The columns are most of
/// the file and a run on two materials needs a few percent of them, in
/// contiguous blocks (rows are written material by material).
struct Floats {
    /// `(first row, values)`, ascending and apart.
    blocks: Vec<(usize, Vec<f64>)>,
}

impl Floats {
    fn read<K>(group: &hdf5::Group, name: &str, n: usize, groups: &Groups<K>) -> Result<Self> {
        /// Rows closer than this are read together: a chunk of the file, which
        /// is decompressed whole anyway.
        const CHUNK: usize = 65_536;
        let data = group.dataset(name)?;
        ensure!(
            data.size() == n,
            "{name}: {} rows, expected {n}",
            data.size()
        );
        let mut rows: Vec<_> = groups.iter().flat_map(|g| g.1.iter().cloned()).collect();
        rows.sort_by_key(|r| r.start);
        let mut spans: Vec<std::ops::Range<usize>> = Vec::new();
        for r in rows {
            match spans.last_mut() {
                Some(s) if r.start < s.end + CHUNK => s.end = s.end.max(r.end),
                _ => spans.push(r),
            }
        }
        let blocks = spans
            .into_iter()
            .map(|s| {
                let values = data.read_slice_1d::<f64, _>(s.start..s.end)?;
                Ok((s.start, values.to_vec()))
            })
            .collect::<Result<_>>()?;
        Ok(Self { blocks })
    }

    /// The values of one of the groups' row ranges.
    fn rows(&self, r: &std::ops::Range<usize>) -> &[f64] {
        let (start, values) = &self.blocks[self.blocks.partition_point(|b| b.0 <= r.start) - 1];
        &values[r.start - start..r.end - start]
    }
}

/// Load the materials of `hadronic.h5` in `scope` into their runtime tables.
pub fn load_hadronic(path: &Path, scope: &MaterialScope) -> Result<HadronicTables> {
    let file = hdf5::File::open(path).with_context(|| format!("opening {}", path.display()))?;

    let g = file.group("reactions")?;
    let projectile = Labels::read(&g, "projectile")?;
    let channel = Labels::read(&g, "channel")?;
    let n = channel.codes.len();
    let target: Vec<u16> = g.dataset("target_id")?.read_raw()?;
    ensure!(
        projectile.codes.len() == n && target.len() == n,
        "reactions: columns of different lengths"
    );
    let kinds = projectile.particles();
    // Materials this process does not know (another session's user-defined
    // materials) are skipped.
    let top = target.iter().copied().max().unwrap_or(0);
    let materials: Vec<Option<MaterialKind>> =
        (0..=top).map(|id| MaterialKind::from_id(id).ok()).collect();
    // Keyed by the particle, not its label: two labels may name one particle.
    let mut groups = group_rows(n, |i| {
        Some((
            kinds[projectile.codes[i] as usize]?,
            materials[target[i] as usize]?,
            channel.codes[i],
        ))
    });
    let mut ion_isotope_by_z = HashMap::new();
    for ((p, _, _), _) in &groups {
        if let ParticleKind::HeavyIon { z, a } = *p {
            ion_isotope_by_z.insert(z, a);
        }
    }
    groups.retain(|((_, m, _), _)| scope.holds(*m));
    // A channel belongs to one material, so these are all the run can sample.
    let sampled: HashSet<String> = groups
        .iter()
        .map(|((_, _, c), _)| channel.labels[*c as usize].clone())
        .collect();
    let wanted = |labels: &Labels| -> Vec<bool> {
        let everything = scope.is_everything();
        let keep = |l: &String| everything || sampled.contains(l);
        labels.labels.iter().map(keep).collect()
    };
    let energy = Floats::read(&g, "energy_mev", n, &groups)?;
    let sigma = Floats::read(&g, "sigma_barn", n, &groups)?;
    let reactions: ReactionPoints = groups
        .into_iter()
        .map(|((p, m, c), rows)| {
            let points = rows
                .iter()
                .flat_map(|r| {
                    energy
                        .rows(r)
                        .iter()
                        .copied()
                        .zip(sigma.rows(r).iter().copied())
                })
                .collect();
            ((p, m, channel.labels[c as usize].clone()), points)
        })
        .collect();

    let g = file.group("products")?;
    let channel = Labels::read(&g, "channel")?;
    let product = Labels::read(&g, "product")?;
    let n = channel.codes.len();
    ensure!(
        product.codes.len() == n,
        "products: columns differ in length"
    );
    let want = wanted(&channel);
    let groups = group_rows(n, |i| {
        let c = channel.codes[i];
        want[c as usize].then_some(c)
    });
    let multiplicity = Floats::read(&g, "multiplicity", n, &groups)?;
    let fraction = Floats::read(&g, "energy_fraction", n, &groups)?;
    let kinds = product.particles();
    let mut products: HashMap<String, Vec<ProductRow>> = HashMap::new();
    for (c, rows) in groups {
        let label = &channel.labels[c as usize];
        let rows: Vec<ProductRow> = rows
            .iter()
            .flat_map(|r| {
                let values = multiplicity.rows(r).iter().zip(fraction.rows(r));
                r.clone().zip(values)
            })
            .filter_map(|(i, (&multiplicity, &energy_fraction))| {
                Some(ProductRow {
                    channel: label.clone(),
                    product: kinds[product.codes[i] as usize]?,
                    multiplicity,
                    energy_fraction,
                })
            })
            .collect();
        if !rows.is_empty() {
            products.insert(label.clone(), rows);
        }
    }

    // Absolute energy-dependent secondary yields (ENDF MF6, e.g. proton→neutron).
    let g = file.group("mf6")?;
    let channel = Labels::read(&g, "channel")?;
    let product = Labels::read(&g, "product")?;
    let n = channel.codes.len();
    ensure!(product.codes.len() == n, "mf6: columns differ in length");
    let want = wanted(&channel);
    let kinds = product.particles();
    let groups = group_rows(n, |i| {
        let c = channel.codes[i];
        want[c as usize].then_some(())?;
        Some((c, kinds[product.codes[i] as usize]?))
    });
    let energy = Floats::read(&g, "energy_mev", n, &groups)?;
    let value = Floats::read(&g, "value", n, &groups)?;
    let mut yields: HashMap<String, ChannelYields> = HashMap::new();
    for ((c, p), rows) in groups {
        let mut curve: Vec<(f64, f64)> = rows
            .iter()
            .flat_map(|r| {
                energy
                    .rows(r)
                    .iter()
                    .copied()
                    .zip(value.rows(r).iter().copied())
            })
            .collect();
        curve.sort_by(|a, b| a.0.total_cmp(&b.0));
        yields
            .entry(channel.labels[c as usize].clone())
            .or_default()
            .push((p, curve));
    }

    // MF6 LAW=7 emission spectra (absent in libraries older than the group).
    let mut emission: HashMap<String, ChannelEmission> = HashMap::new();
    if file.link_exists("mf6_spectra") {
        let g = file.group("mf6_spectra")?;
        let channel = Labels::read(&g, "channel")?;
        let product = Labels::read(&g, "product")?;
        let n = channel.codes.len();
        ensure!(
            product.codes.len() == n,
            "mf6_spectra: columns differ in length"
        );
        let want = wanted(&channel);
        let kinds = product.particles();
        let groups = group_rows(n, |i| {
            let c = channel.codes[i];
            want[c as usize].then_some(())?;
            Some((c, kinds[product.codes[i] as usize]?))
        });
        let incident = Floats::read(&g, "incident_mev", n, &groups)?;
        let secondary = Floats::read(&g, "secondary_mev", n, &groups)?;
        let density = Floats::read(&g, "density", n, &groups)?;
        // Mostly allocation, so a few threads are quicker than many: 96 spent
        // 100 CPU-seconds in the kernel and finished later than 4.
        let min_len = groups.len().div_ceil(4).max(1);
        let spectra: Vec<_> = groups
            .into_par_iter()
            .with_min_len(min_len)
            .map(|(key, rows)| {
                let points: Vec<(f64, f64, f64)> = rows
                    .iter()
                    .flat_map(|r| {
                        let energies = incident.rows(r).iter().zip(secondary.rows(r));
                        energies
                            .zip(density.rows(r))
                            .map(|((&i, &s), &d)| (i, s, d))
                    })
                    .collect();
                (key, EmissionSpectra::from_points(&points))
            })
            .collect();
        for ((c, p), s) in spectra {
            if !s.is_empty() {
                emission
                    .entry(channel.labels[c as usize].clone())
                    .or_default()
                    .push((p, s));
            }
        }
    }

    Ok(
        HadronicTables::from_grouped(reactions, products, yields, emission)
            .with_scope(scope, ion_isotope_by_z),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::physics::types::ReactionRow;

    /// The tables as built row by row from `srtc_data::load_libraries`, the way
    /// every run read them before this reader existed.
    fn by_rows(dir: &Path) -> HadronicTables {
        let b = srtc_data::load_libraries(dir).expect("load rows");
        let reactions = b
            .reactions
            .iter()
            .filter_map(|r| {
                Some(ReactionRow {
                    projectile: ParticleKind::from_str(&r.projectile).ok()?,
                    target: MaterialKind::from_id(r.target_id).ok()?,
                    energy_mev: r.energy_mev,
                    channel: r.channel.clone(),
                    sigma_barn: r.sigma_barn,
                })
            })
            .collect();
        let products = b
            .products
            .iter()
            .filter_map(|r| {
                Some(ProductRow {
                    channel: r.channel.clone(),
                    product: ParticleKind::from_str(&r.product).ok()?,
                    multiplicity: r.multiplicity,
                    energy_fraction: r.energy_fraction,
                })
            })
            .collect();
        let mut points: HashMap<(String, ParticleKind), Vec<(f64, f64)>> = HashMap::new();
        for r in &b.mf6 {
            if let Ok(p) = ParticleKind::from_str(&r.product) {
                points
                    .entry((r.channel.clone(), p))
                    .or_default()
                    .push((r.energy_mev, r.value));
            }
        }
        let mut yields: HashMap<String, ChannelYields> = HashMap::new();
        for ((c, p), mut curve) in points {
            curve.sort_by(|a, b| a.0.total_cmp(&b.0));
            yields.entry(c).or_default().push((p, curve));
        }
        let mut points: HashMap<(String, ParticleKind), Vec<(f64, f64, f64)>> = HashMap::new();
        for r in &b.mf6_spectra {
            if let Ok(p) = ParticleKind::from_str(&r.product) {
                points.entry((r.channel.clone(), p)).or_default().push((
                    r.incident_mev,
                    r.secondary_mev,
                    r.density,
                ));
            }
        }
        let mut emission: HashMap<String, ChannelEmission> = HashMap::new();
        for ((c, p), points) in points {
            let s = EmissionSpectra::from_points(&points);
            if !s.is_empty() {
                emission.entry(c).or_default().push((p, s));
            }
        }
        HadronicTables::from_rows_with_yields(reactions, products, yields, emission)
    }

    /// Every curve, product row, yield and CDF equal to the last bit, on the
    /// build's own small library and on JENDL-5 where it is installed.
    #[test]
    fn matches_the_row_reader() {
        let mut checked = 0;
        for dir in ["data/processed", "data/processed/jendl-5"] {
            let dir = Path::new(dir);
            if !dir.join("hadronic.h5").is_file() {
                continue;
            }
            let fast = load_hadronic(&dir.join("hadronic.h5"), &MaterialScope::default())
                .expect("load columns");
            fast.assert_same(&by_rows(dir));
            checked += 1;
        }
        if checked == 0 {
            crate::testsupport::note_skip("no hadronic.h5 in data/processed or its jendl-5");
        }
    }

    /// Rows of one group may be interleaved with another's, and rows without a
    /// key are dropped; file order survives inside a group.
    #[test]
    fn grouping_keeps_file_order() {
        let keys = [Some(7), Some(7), Some(3), None, Some(7), Some(3)];
        let groups: Vec<(i32, Vec<usize>)> = group_rows(keys.len(), |i| keys[i])
            .into_iter()
            .map(|(k, r)| (k, r.into_iter().flatten().collect()))
            .collect();
        assert_eq!(groups, vec![(7, vec![0, 1, 4]), (3, vec![2, 5])]);
    }
}
