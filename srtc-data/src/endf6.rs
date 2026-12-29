//! ENDF-6 file access for the evaluated and multigroup builds: zipped `.dat`
//! reading, MF3 / MF23 TAB1 sections with their declared interpolation laws
//! (`XsTable`, `interp_tab1`), unit conversions (eV → MeV, barn → cm²/g) and
//! the storage-boundary thinning `subsample_tab1`.

use anyhow::{bail, Context, Result};
use std::fs::File;
use std::io::Read;
use std::path::Path;

use crate::endf::parse_endf_float;

#[derive(Debug, Clone)]
pub struct Tab1Section {
    pub mf: u32,
    pub mt: u32,
    /// MF3: the mass-difference Q value [eV] (CONT C1). 0 where not given.
    pub qm: f64,
    /// MF3: the reaction Q value [eV] (CONT C2), which for a level reaction
    /// includes the level's excitation. 0 where not given.
    pub qi: f64,
    /// MF3: the breakup flag LR (CONT L2). Non-zero when the residual of a
    /// level reaction breaks up (e.g. 23 = (n,n′3α) for C-12's 9.64 MeV
    /// level); QM is then the Q of the complete breakup.
    pub lr: u32,
    pub points: Vec<(f64, f64)>,
    /// ENDF interpolation regions as `(upper energy, INT law)`, ascending.
    ///
    /// Stored by **energy** rather than by the file's `NBT` point index,
    /// because `subsample_tab1` may thin the point list and would invalidate
    /// indices. Empty means the law was unavailable; callers then fall back to
    /// lin-lin.
    pub interp: Vec<(f64, u32)>,
}

/// Evaluate an ENDF TAB1 table at `x`, honouring its interpolation law.
///
/// The law matters where a table is sparse. Al-27's MF3 capture background is
/// three points over eight decades — `(1e-5, 5.4323)`, `(0.0253, 0.108955)`,
/// `(1e3, 0.000309)` — whose first segment is the 1/v law (ln-ln slope
/// -0.4989). Interpolating that as linear-in-log-E, which is what this code
/// used to do everywhere, put 0.86 barn just below thermal against a true 0.24.
///
/// ENDF-102 laws: 1 histogram, 2 lin-lin, 3 lin-log (y linear in ln x),
/// 4 log-lin (ln y linear in x), 5 log-log. Law 6 (Gamow) is rare in MF3 and
/// falls back to lin-lin. A law needing a log of a non-positive value also
/// falls back to lin-lin, since cross-section tables legitimately contain zeros
/// and background tables contain negatives.
pub fn interp_tab1(points: &[(f64, f64)], interp: &[(f64, u32)], x: f64) -> f64 {
    if points.is_empty() {
        return 0.0;
    }
    if x <= points[0].0 {
        return points[0].1;
    }
    let last = points.len() - 1;
    if x >= points[last].0 {
        return points[last].1;
    }
    let i = match points.binary_search_by(|(px, _)| px.total_cmp(&x)) {
        Ok(i) => return points[i].1,
        Err(i) => i,
    };
    let (x0, y0) = points[i - 1];
    let (x1, y1) = points[i];
    if x1 == x0 {
        return y0;
    }
    // Law governing the region this segment falls in.
    let law = interp
        .iter()
        .find(|(upper, _)| x <= *upper)
        .map(|(_, law)| *law)
        .unwrap_or(2);

    let lin = || y0 + (y1 - y0) * (x - x0) / (x1 - x0);
    match law {
        1 => y0,
        3 if x0 > 0.0 && x1 > 0.0 => y0 + (y1 - y0) * (x / x0).ln() / (x1 / x0).ln(),
        4 if y0 > 0.0 && y1 > 0.0 => y0 * (y1 / y0).powf((x - x0) / (x1 - x0)),
        5 if x0 > 0.0 && x1 > 0.0 && y0 > 0.0 && y1 > 0.0 => {
            y0 * (y1 / y0).powf((x / x0).ln() / (x1 / x0).ln())
        }
        _ => lin(),
    }
}

impl Tab1Section {
    /// Evaluate this section at `x`, honouring its interpolation law.
    pub fn eval(&self, x: f64) -> f64 {
        interp_tab1(&self.points, &self.interp, x)
    }

    /// This section's points and law as a standalone table.
    pub fn table(&self) -> XsTable {
        XsTable::new(self.points.clone(), self.interp.clone())
    }
}

/// A cross-section table together with the ENDF interpolation law that governs
/// it, so consumers cannot silently interpolate it the wrong way.
#[derive(Debug, Clone, Default)]
pub struct XsTable {
    pub points: Vec<(f64, f64)>,
    /// `(upper energy, INT law)` regions, ascending. Empty means lin-lin.
    pub interp: Vec<(f64, u32)>,
}

impl XsTable {
    pub fn new(points: Vec<(f64, f64)>, interp: Vec<(f64, u32)>) -> Self {
        Self { points, interp }
    }

    /// Table with no declared law; interpolates lin-lin. Use for tables this
    /// crate synthesises rather than reads from a file.
    pub fn lin_lin(points: Vec<(f64, f64)>) -> Self {
        Self {
            points,
            interp: Vec::new(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }

    /// Evaluate at `x`, honouring the interpolation law.
    pub fn at(&self, x: f64) -> f64 {
        interp_tab1(&self.points, &self.interp, x)
    }
}

#[derive(Debug, Clone, Default)]
pub struct PhotonCrossSections {
    pub photoelectric_barn: XsTable,
    pub compton_barn: XsTable,
    pub pair_barn: XsTable,
    /// Per-subshell photoionization (MT534–572), in file order. Their sum is
    /// MT522 above the K edge; empty when the evaluation carries none.
    pub subshells: Vec<PhotoSubshell>,
}

/// Photoionization of one atomic subshell: its binding energy and its cross
/// section, which is zero below that energy (the table starts at the edge, and
/// [`XsTable::at`] holds the first value below it — use [`Self::at`]).
#[derive(Debug, Clone)]
pub struct PhotoSubshell {
    /// ENDF MT: 534 = K, 535–537 = L1–L3, …
    pub mt: u32,
    pub binding_ev: f64,
    pub barn: XsTable,
}

impl PhotoSubshell {
    /// Cross section [barn] at `e_ev`; zero below the edge.
    pub fn at(&self, e_ev: f64) -> f64 {
        if e_ev < self.binding_ev {
            0.0
        } else {
            self.barn.at(e_ev)
        }
    }
}

/// Point budget for a table that gets **stored** in a runtime HDF5 library.
///
/// This used to be applied at parse time to every TAB1 table, which meant the
/// build-time consumers — the multigroup collapse and the MF2 resonance
/// reconstruction, neither of which stores points — read a decimated grid for
/// no reason. Measured cost of that (2026-07-29, declared-law group values,
/// capped vs uncapped): Fe-56 capture 380% in the 1.16-1.34 keV group and 28%
/// aggregate, Fe-56 total 132%/9.0%, Al-27 elastic 59%/7.0%, Si-28 total
/// 57%/6.2%, all biased HIGH because `subsample_tab1` decimates by index and
/// smears narrow resonances. Lifting it cost no measurable time or memory:
/// 1.69 s / 166 MB against 1.70 s / 166 MB over Al/Fe/W/Si, n and p.
///
/// It stays where a point list becomes rows in `hadronic.h5` / `em_photon.h5`,
/// since that grid is the runtime library's size and lookup cost. The value is
/// unchanged from the historical parse-time cap, so those two libraries are
/// bit-identical across this move; whether 400 is the right budget for the 1D
/// continuous-energy path is a separate question from whether the build-time
/// physics should have been decimated at all.
pub const STORED_TAB1_POINTS: usize = 400;

pub fn read_dat_from_zip(zip_path: &Path) -> Result<String> {
    let file = File::open(zip_path).with_context(|| format!("opening {}", zip_path.display()))?;
    let mut archive = zip::ZipArchive::new(file)
        .with_context(|| format!("reading zip {}", zip_path.display()))?;
    for index in 0..archive.len() {
        let mut entry = archive.by_index(index)?;
        if entry.is_dir() {
            continue;
        }
        let name = entry.name()?.to_string();
        if !name.ends_with(".dat") {
            continue;
        }
        let mut bytes = Vec::new();
        entry.read_to_end(&mut bytes)?;
        return Ok(String::from_utf8_lossy(&bytes).into_owned());
    }
    bail!("no .dat entry in {}", zip_path.display())
}

pub fn parse_mf3_sections(text: &str) -> Vec<Tab1Section> {
    parse_tab1_sections(text, 3)
}

pub fn parse_mf23_photon_sections(text: &str) -> PhotonCrossSections {
    let sections = parse_tab1_sections(text, 23);
    let mut out = PhotonCrossSections::default();
    for section in sections {
        let table = XsTable::new(section.points.clone(), section.interp.clone());
        match section.mt {
            // MT522 = total photoionization (sum of all subshells) — the actual
            // absorption cross section. MT501 (total) and MT502 (coherent) are
            // NOT photoelectric; reading MT501 here was a prior bug that caused
            // sigma_total to be ~2× the true value.
            522 => out.photoelectric_barn = table,
            504 => out.compton_barn = table,
            516 => out.pair_barn = table,
            // MT534–572: photoionization of one subshell (K, L1, L2, …). The
            // section's C1 is EPE, that subshell's binding energy [eV], which
            // is also its first tabulated energy.
            534..=572 if section.qm > 0.0 => out.subshells.push(PhotoSubshell {
                mt: section.mt,
                binding_ev: section.qm,
                barn: table,
            }),
            _ => {}
        }
    }
    out
}

fn parse_tab1_sections(text: &str, target_mf: u32) -> Vec<Tab1Section> {
    // ENDF-6 TAB1 layout for each MT section:
    //   HEAD record  (line 1): ZA, AWR, L1, L2, 0, 0   — MF/MT in cols 70-74
    //   CONT record  (line 2): C1, C2, L1, L2, NR, NP  — NR=interp regions, NP=data pairs
    //   Interp table (ceil(NR/3) lines): NBT/INT pairs, 3 pairs per line
    //   Data         (ceil(NP/3) lines): (energy,sigma) pairs, 3 pairs per line
    let lines: Vec<String> = text.lines().map(|line| format!("{line:<80}")).collect();
    let mut sections = Vec::new();
    let mut index = 0usize;
    while index < lines.len() {
        let Some((mf, mt)) = record_mf_mt(&lines[index]) else {
            index += 1;
            continue;
        };
        if mf != target_mf || mt == 0 {
            index += 1;
            continue;
        }
        // HEAD record — advance to CONT
        index += 1;
        if index >= lines.len() {
            break;
        }
        // CONT record: C1, C2 (MF3: QM, QI), then NR at field 4, NP at field 5
        let cont_float = |field: usize| {
            lines[index]
                .get(field * 11..(field + 1) * 11)
                .and_then(|v| parse_endf_float(v).ok())
                .unwrap_or(0.0)
        };
        let (qm, qi) = (cont_float(0), cont_float(1));
        let lr = read_int_field(&lines[index], 3) as u32;
        let nr = read_int_field(&lines[index], 4);
        let np = read_np(&lines[index]);
        index += 1;
        // Interpolation table: NR (NBT, INT) pairs, 3 pairs per line.
        let interp_lines = nr.div_ceil(3);
        let mut nbt_int: Vec<(usize, u32)> = Vec::with_capacity(nr);
        for k in 0..interp_lines {
            let li = index + k;
            if li >= lines.len() {
                break;
            }
            for pair in 0..3 {
                if nbt_int.len() >= nr {
                    break;
                }
                let nbt = read_int_field(&lines[li], pair * 2);
                let int = read_int_field(&lines[li], pair * 2 + 1) as u32;
                if nbt > 0 && int > 0 {
                    nbt_int.push((nbt, int));
                }
            }
        }
        index += interp_lines;
        if index >= lines.len() {
            break;
        }
        // Collect NP (energy, sigma) data pairs, 3 per line
        let mut points = Vec::new();
        while points.len() < np && index < lines.len() {
            let line = &lines[index];
            if let Some((next_mf, next_mt)) = record_mf_mt(line) {
                if next_mf != mf || next_mt != mt {
                    break;
                }
            }
            append_tab1_pairs(line, np - points.len(), &mut points);
            index += 1;
        }
        if !points.is_empty() {
            // Convert NBT point indices to energy bounds, so a caller that
            // thins the list later cannot invalidate them.
            let interp: Vec<(f64, u32)> = nbt_int
                .iter()
                .filter_map(|&(nbt, int)| points.get(nbt.saturating_sub(1)).map(|(e, _)| (*e, int)))
                .collect();
            sections.push(Tab1Section {
                mf,
                mt,
                qm,
                qi,
                lr,
                points,
                interp,
            });
        }
    }
    sections
}

fn read_np(line: &str) -> usize {
    let n1 = read_int_field(line, 4);
    let n2 = read_int_field(line, 5);
    if n2 > 0 {
        n2
    } else {
        n1.max(1)
    }
}

fn read_int_field(line: &str, field_index: usize) -> usize {
    let start = field_index * 11;
    let end = start + 11;
    if end > line.len() {
        return 0;
    }
    let token = line[start..end].trim();
    if token.is_empty() {
        return 0;
    }
    token.parse::<f64>().map(|v| v as usize).unwrap_or(0)
}

fn record_mf_mt(line: &str) -> Option<(u32, u32)> {
    if line.len() < 75 {
        return None;
    }
    let mf = line[70..72].trim().parse().ok()?;
    let mt = line[72..75].trim().parse().ok()?;
    Some((mf, mt))
}

fn append_tab1_pairs(line: &str, remaining: usize, points: &mut Vec<(f64, f64)>) {
    // Add at most min(remaining, 3) pairs from this line
    let limit = remaining.min(3);
    for pair_index in 0..limit {
        let start = pair_index * 22;
        if start + 22 > line.len() {
            break;
        }
        let energy = parse_endf_float(&line[start..start + 11]).unwrap_or(0.0);
        let value = parse_endf_float(&line[start + 11..start + 22]).unwrap_or(0.0);
        points.push((energy, value));
    }
}

/// Widest energy ratio [`subsample_tab1`] leaves between two kept points
/// where the evaluation itself has points in between: ten per decade.
pub const STORED_TAB1_MAX_RATIO: f64 = 1.258_925_411_794_167_2; // 10^(1/10)

/// Thin a point list to about `max_points` by index, for tables about to be
/// stored.
///
/// Decimation by index preserves neither peaks nor integrals, so call it only
/// at a storage boundary (see [`STORED_TAB1_POINTS`]) — never before physics
/// reads the table.
///
/// Two guarantees on top of the index decimation, both because an index step
/// sized for a resonance-dense table spans decades where the same table is
/// sparse:
/// - the LAST point is always kept. The decimation stops one step short of
///   it, and every consumer reads a table as zero past its last point, so a
///   table's top was silently cut: JENDL-5 Fe-56 elastic (19 004 points,
///   step 47) ended at 16 MeV instead of 200, and natural iron's elastic σ
///   read 0.08 b from 16 to 150 MeV (Fe-54/57/58 alone) against ~1 b.
/// - no two kept points are further apart than [`STORED_TAB1_MAX_RATIO`] in
///   energy where the evaluation has points between them: the sparse high-
///   energy tail keeps its shape instead of one straight line over a decade.
///
/// The result can therefore run a little over `max_points` (by at most ten
/// points per decade of the table's range). Interior values are averages of
/// the full curve, not point samples ([`hat_averaged`]).
pub fn subsample_tab1(points: &[(f64, f64)], max_points: usize) -> Vec<(f64, f64)> {
    if points.len() <= max_points {
        return points.to_vec();
    }
    let mut filtered: Vec<(f64, f64)> = points
        .iter()
        .copied()
        .filter(|(energy, value)| *energy > 0.0 && value.is_finite())
        .collect();
    if filtered.is_empty() {
        return points.to_vec();
    }
    filtered.sort_by(|a, b| a.0.total_cmp(&b.0));
    filtered.dedup_by(|a, b| (a.0 - b.0).abs() < 1e-12);
    if filtered.len() <= max_points {
        return filtered;
    }
    let last = filtered.len() - 1;
    let step = filtered.len() as f64 / max_points as f64;
    let mut index: Vec<usize> = Vec::with_capacity(max_points + 1);
    let mut cursor = 0.0;
    while index.len() < max_points {
        let i = (cursor as usize).min(last);
        if index.last() != Some(&i) {
            index.push(i);
        }
        cursor += step;
    }
    if index.last() != Some(&last) {
        index.push(last);
    }
    let mut kept: Vec<usize> = Vec::with_capacity(index.len());
    for w in index.windows(2) {
        let (a, b) = (w[0], w[1]);
        kept.push(a);
        // Fill the gap: keep the last original point before the ratio from the
        // previously kept one would be exceeded.
        let mut prev = a;
        for k in a + 1..b {
            if filtered[k + 1].0 > filtered[prev].0 * STORED_TAB1_MAX_RATIO {
                kept.push(k);
                prev = k;
            }
        }
    }
    kept.push(last);
    hat_averaged(&filtered, &kept)
}

/// How far below a step its lower side is stored [eV]: the storage key is
/// whole eV, and truncation can take one of them.
const STEP_SHIFT_EV: f64 = 2.0;

/// Lowest energy [eV] at which [`thin_tab1_keeping_steps`] keeps a step; below
/// it [`STEP_SHIFT_EV`] is no longer small against the energy.
const STEP_MIN_EV: f64 = 1.0e3;

/// [`subsample_tab1`], keeping the table's steps. ENDF writes a discontinuity
/// as two points at one energy: at 20 MeV every JENDL-5 neutron evaluation
/// ends its partial channels ((20, σ), (20, 0)) and starts MT5 ((20, 0),
/// (20, σ)); photoabsorption steps at each edge. A stored table has one value
/// per energy, and keeping either side alone turned the step into a ramp down
/// to the previous point, up to 1 MeV below 20: the 1D library's neutron total
/// read 8-24% low there (issue #42). Here each side is thinned on its own and
/// the lower one ends [`STEP_SHIFT_EV`] below the step.
pub fn thin_tab1_keeping_steps(points: &[(f64, f64)], max_points: usize) -> Vec<(f64, f64)> {
    let mut out: Vec<(f64, f64)> = Vec::new();
    let mut start = 0;
    for i in 1..points.len() {
        let ((e0, v0), (e1, v1)) = (points[i - 1], points[i]);
        let below = if i >= 2 {
            points[i - 2].0
        } else {
            f64::NEG_INFINITY
        };
        let step = e0 == e1 && v0 != v1 && e0 >= STEP_MIN_EV && below < e0 - 2.0 * STEP_SHIFT_EV;
        if !step {
            continue;
        }
        let mut side = subsample_tab1(&points[start..i], max_points);
        if let Some(last) = side.last_mut() {
            last.0 -= STEP_SHIFT_EV;
        }
        out.extend(side);
        start = i;
    }
    out.extend(subsample_tab1(&points[start..], max_points));
    out
}

/// The values at the kept points `kept` (indices into `points`, ascending,
/// first and last included) as hat-function averages of the full curve:
/// `v_j = ∫ σ(E) φ_j(E) dE / ∫ φ_j(E) dE`, with φ_j the linear hat on the
/// kept grid. Each original segment lies inside one kept interval, where σ
/// and φ are both linear, so Simpson's rule is exact.
///
/// Picking the point values instead (as this did until 2026-12) aliases a
/// resonance region: a reconstructed MF2 grid is densest at the peaks, so
/// the picked points sat on peaks — natural iron's capture averaged 1.8 b
/// over 10–100 keV for ~0.02 b. The averages keep the curve's integral over
/// every kept interval pair; first and last points stay exact (a threshold,
/// the evaluation's top).
fn hat_averaged(points: &[(f64, f64)], kept: &[usize]) -> Vec<(f64, f64)> {
    let m = kept.len();
    let mut num = vec![0.0; m];
    let mut den = vec![0.0; m];
    for j in 0..m - 1 {
        let (x0, x1) = (points[kept[j]].0, points[kept[j + 1]].0);
        let h = x1 - x0;
        if h <= 0.0 {
            continue;
        }
        den[j] += 0.5 * h;
        den[j + 1] += 0.5 * h;
        for k in kept[j]..kept[j + 1] {
            let ((a, fa), (b, fb)) = (points[k], points[k + 1]);
            let (mid, fm) = (0.5 * (a + b), 0.5 * (fa + fb));
            let w = (b - a) / 6.0;
            let lo = |x: f64| (x1 - x) / h; // φ_j
            let hi = |x: f64| (x - x0) / h; // φ_{j+1}
            num[j] += w * (fa * lo(a) + 4.0 * fm * lo(mid) + fb * lo(b));
            num[j + 1] += w * (fa * hi(a) + 4.0 * fm * hi(mid) + fb * hi(b));
        }
    }
    kept.iter()
        .enumerate()
        .map(|(j, &i)| {
            let (e, v) = points[i];
            if j == 0 || j == m - 1 || den[j] <= 0.0 {
                (e, v)
            } else {
                (e, num[j] / den[j])
            }
        })
        .collect()
}

pub fn barn_to_cm2_g(sigma_barn: f64, atomic_mass_g_mol: f64) -> f64 {
    const AVOGADRO: f64 = 6.022_140_76e23;
    sigma_barn * 1.0e-24 * AVOGADRO / atomic_mass_g_mol.max(1.0e-12)
}

pub fn energy_ev_to_mev(energy_ev: f64) -> f64 {
    energy_ev / 1.0e6
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    /// A double point stays a step: the lower side keeps its value right up to
    /// it, whether or not the table is long enough to be thinned (#42).
    #[test]
    fn a_step_survives_thinning() {
        let e20 = 20.0e6;
        let short = vec![
            (18.0e6, 0.3),
            (19.0e6, 0.3),
            (e20, 0.3),
            (e20, 0.0),
            (22.0e6, 0.0),
        ];
        let long: Vec<(f64, f64)> = (0..5000)
            .map(|i| (1.0e6 + 19.0e6 * i as f64 / 4999.0, 0.3))
            .chain([(e20, 0.0), (200.0e6, 0.0)])
            .collect();
        for table in [short, long] {
            let kept = thin_tab1_keeping_steps(&table, 400);
            assert!(kept.windows(2).all(|w| w[0].0 < w[1].0), "ascending");
            for (e, want) in [(19.99e6, 0.3), (20.0e6, 0.0), (21.0e6, 0.0)] {
                let got = interp_tab1(&kept, &[], e);
                assert!((got - want).abs() < 1e-9, "{e}: {got} for {want}");
            }
        }
        // Starting from zero (MT5): nothing below the step.
        let kept = thin_tab1_keeping_steps(&[(1e-5, 0.0), (e20, 0.0), (e20, 0.9), (2e8, 0.5)], 400);
        assert_eq!(interp_tab1(&kept, &[], 19.99e6), 0.0);
        assert_eq!(interp_tab1(&kept, &[], e20), 0.9);
    }

    #[test]
    fn parse_jendl_al_proton_elastic_if_present() {
        let zip = PathBuf::from("../data/reference/endf/jendl-5/p/p_013-AL-27_1325.zip");
        if !zip.exists() {
            return;
        }
        let text = read_dat_from_zip(&zip).expect("read zip");
        let sections = parse_mf3_sections(&text);
        let elastic = sections.iter().find(|section| section.mt == 2);
        assert!(elastic.is_some(), "expected MF3 MT=2 section");
        assert!(elastic.unwrap().points.len() > 10);
    }
}

/// # Test category: ENDF TAB1 interpolation laws
///
/// Invariants tested:
/// - Each ENDF-102 law (1 histogram, 2 lin-lin, 3 lin-log, 4 log-lin,
///   5 log-log) evaluates to its defining form.
/// - A law requiring a log of a non-positive value degrades to lin-lin rather
///   than producing NaN — required, because backgrounds go negative.
/// - The 1/v capture case that motivated honouring the law at all.
#[cfg(test)]
mod interp_tests {
    use super::*;

    const PTS: [(f64, f64); 2] = [(1.0, 10.0), (10.0, 1.0)];

    fn law(l: u32) -> Vec<(f64, u32)> {
        vec![(f64::INFINITY, l)]
    }

    #[test]
    fn endpoints_and_clamping_are_law_independent() {
        for l in 1..=5 {
            assert_eq!(interp_tab1(&PTS, &law(l), 0.5), 10.0, "law {l} below range");
            assert_eq!(
                interp_tab1(&PTS, &law(l), 100.0),
                1.0,
                "law {l} above range"
            );
            assert_eq!(interp_tab1(&PTS, &law(l), 1.0), 10.0, "law {l} at a node");
        }
    }

    #[test]
    fn histogram_law_holds_the_left_value() {
        assert_eq!(interp_tab1(&PTS, &law(1), 5.0), 10.0);
    }

    #[test]
    fn lin_lin_is_linear_in_x() {
        // Midpoint in x is midpoint in y.
        let v = interp_tab1(&PTS, &law(2), 5.5);
        assert!((v - 5.5).abs() < 1e-12, "{v}");
    }

    #[test]
    fn lin_log_is_linear_in_ln_x() {
        // Geometric midpoint in x is the arithmetic midpoint in y.
        let v = interp_tab1(&PTS, &law(3), 10f64.sqrt());
        assert!((v - 5.5).abs() < 1e-12, "{v}");
    }

    #[test]
    fn log_lin_is_geometric_in_y_at_the_x_midpoint() {
        let v = interp_tab1(&PTS, &law(4), 5.5);
        assert!((v - 10f64.sqrt()).abs() < 1e-12, "{v}");
    }

    #[test]
    fn log_log_is_a_power_law() {
        // (1,10) -> (10,1) with log-log is exactly y = 10/x.
        for x in [1.5, 2.0, 5.0, 7.5] {
            let v = interp_tab1(&PTS, &law(5), x);
            assert!((v - 10.0 / x).abs() < 1e-12, "x={x} v={v}");
        }
    }

    #[test]
    fn log_laws_degrade_to_linear_on_non_positive_values() {
        // Fe-56's capture background is negative at thermal; a log law there
        // must not produce NaN.
        let pts = [(1.0, -0.5), (10.0, 0.5)];
        for l in [4u32, 5] {
            let v = interp_tab1(&pts, &law(l), 5.5);
            assert!(v.is_finite(), "law {l} produced {v}");
            assert!(
                (v - 0.0).abs() < 1e-12,
                "law {l} should fall back to linear: {v}"
            );
        }
    }

    #[test]
    fn log_log_reproduces_the_one_over_v_capture_law() {
        // The case that motivated this: Al-27's MF3 capture background, whose
        // first segment has an ln-ln slope of -0.4989 (the 1/v law). Read
        // log-linearly it was badly wrong just below thermal.
        let pts = [(1.0e-5, 5.4323), (0.0253, 0.108955)];
        let at = |l: u32, x: f64| interp_tab1(&pts[..], &law(l), x);
        let e: f64 = 0.0126; // one octave below thermal
        let exact =
            5.4323 * (0.108955f64 / 5.4323).powf((e / 1.0e-5).ln() / (0.0253f64 / 1.0e-5).ln());
        assert!((at(5, e) - exact).abs() < 1e-12);
        // The historical lin-log reading is high by more than 50% here.
        let lin_log = at(3, e);
        assert!(
            lin_log / exact > 1.5,
            "lin-log should be visibly wrong on a 1/v segment: {lin_log} vs {exact}"
        );
    }

    #[test]
    fn regions_select_the_law_by_energy() {
        // Al-27 MT102 declares log-log below 20 MeV and lin-lin above.
        let pts = [(1.0, 10.0), (10.0, 1.0), (100.0, 0.1)];
        let regions = vec![(10.0, 5u32), (100.0, 2u32)];
        // Below the boundary: power law.
        let v1 = interp_tab1(&pts, &regions, 5.0);
        assert!((v1 - 10.0 / 5.0).abs() < 1e-12, "{v1}");
        // Above it: straight line between (10,1) and (100,0.1).
        let v2 = interp_tab1(&pts, &regions, 55.0);
        let expect = 1.0 + (0.1 - 1.0) * (55.0 - 10.0) / (100.0 - 10.0);
        assert!((v2 - expect).abs() < 1e-12, "{v2} vs {expect}");
    }
}
