//! Thick-target spallation benchmark: SRTC multigroup p→n production spectrum
//! vs a PHITS `[T-Track]` neutron spectrum, for a mono-energetic proton beam on a
//! thick Fe/W target. Validates and calibrates the p→n source — Phase 2 (≤200 MeV)
//! and the Phase 3 spallation extension above the ~200 MeV evaluation cap.
//!
//! See `docs/phits-spallation-benchmark.md`. The SRTC side is the first-collision
//! production spectrum; PHITS `[T-Track]` is transported flux — so the **spectral
//! shape** (evaporation peak + cascade-tail hardness) is the primary comparison.

use anyhow::{bail, Context, Result};
use std::path::{Path, PathBuf};
use std::process::Command;

use crate::adjoint::MultigroupData;
use crate::physics::MaterialKind;

/// One `(energy_mev, value)` spectrum point.
type Spectrum = Vec<(f64, f64)>;

/// SRTC multigroup proton→neutron **production** spectrum for the proton group
/// nearest `energy_mev`: differential `dY/dE` [1/MeV] over the neutron groups.
pub fn srtc_pn_production(
    mg_data_dir: &Path,
    material: MaterialKind,
    energy_mev: f64,
) -> Result<Spectrum> {
    let mg = MultigroupData::load(mg_data_dir)?;
    let m = mg
        .material(material.id())
        .with_context(|| format!("material {} not in multigroup", material))?;
    let n_h = m.n_h();
    let n_n = m.n_n();
    if n_n == 0 {
        bail!("multigroup library has no neutron block (n_n == 0); rebuild after Phase 1b");
    }
    let energies = m.group_energies(); // eV, combined space
    let hb = m.hadron_base();
    let nb = m.neutron_base();
    let e_ev = energy_mev * 1.0e6;

    // Proton group whose midpoint is nearest the requested energy.
    let gp = (0..n_h)
        .min_by(|&a, &b| {
            (energies[hb + a] - e_ev)
                .abs()
                .total_cmp(&(energies[hb + b] - e_ev).abs())
        })
        .context("no hadron groups")?;

    // Neutron-group bounds → widths for the differential.
    let nb_bounds = &m.group_bounds_neutron;
    let mut out = Spectrum::new();
    for gn in 0..n_n {
        let prod = m.forward(0, hb + gp, nb + gn); // p→n l=0 production rate
        if prod <= 0.0 {
            continue;
        }
        let e_mev = energies[nb + gn] / 1.0e6;
        let width_mev = if gn + 1 < nb_bounds.len() {
            (nb_bounds[gn] - nb_bounds[gn + 1]).abs() / 1.0e6
        } else {
            e_mev
        };
        if width_mev > 0.0 {
            out.push((e_mev, prod / width_mev));
        }
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(out)
}

/// Generate a spallation deck via the committed Python generator and run PHITS,
/// returning the parsed `[T-Track]` neutron spectrum `(energy_mev, flux)`.
pub fn run_phits_spallation(
    phits_sh: &Path,
    material: MaterialKind,
    energy_mev: f64,
    maxcas: u64,
    work_dir: &Path,
) -> Result<Spectrum> {
    std::fs::create_dir_all(work_dir)?;
    let mat = match material {
        MaterialKind::Iron => "Fe",
        MaterialKind::Tungsten => "W",
        _ => bail!("spallation benchmark supports Fe or W"),
    };
    // Generate the deck OUTSIDE work_dir: run_phits_deck copies the deck into
    // work_dir, and copying a file onto itself would truncate it.
    let deck = std::env::temp_dir().join(format!("srtc_spall_{}.inp", std::process::id()));
    let status = Command::new("python3")
        .arg("tests/phits_fwd/phits_spallation_gen.py")
        .arg("--energy-mev")
        .arg(energy_mev.to_string())
        .arg("--material")
        .arg(mat)
        .arg("--maxcas")
        .arg(maxcas.to_string())
        .arg("--out")
        .arg(&deck)
        .status()
        .context("running phits_spallation_gen.py")?;
    if !status.success() {
        bail!("deck generator failed");
    }
    super::phits_compare::run_phits_deck(phits_sh, &deck, work_dir)?;
    let _ = std::fs::remove_file(&deck);
    // Prefer the T-Product PRODUCTION spectrum (output=nuclear) — apples-to-apples
    // with SRTC's p→n production; fall back to the transported-flux track tally.
    let product = work_dir.join("neutron_product.out");
    if product.is_file() {
        parse_phits_track(&product)
    } else {
        parse_phits_track(&work_dir.join("neutron_track.out"))
    }
}

/// Parse a PHITS `[T-Track]` energy-spectrum output into `(e_mid_mev, flux)`.
pub fn parse_phits_track(path: &Path) -> Result<Spectrum> {
    let text =
        std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut out = Spectrum::new();
    let mut in_data = false;
    for line in text.lines() {
        let t = line.trim();
        // The data block follows the `#  e-lower  e-upper  ...` header.
        if t.starts_with('#') && t.to_lowercase().contains("e-lower") {
            in_data = true;
            continue;
        }
        if !in_data {
            continue;
        }
        if t.is_empty() || t.starts_with('#') || t.starts_with('[') {
            continue;
        }
        let nums: Vec<f64> = t
            .split_whitespace()
            .filter_map(|s| s.parse::<f64>().ok())
            .collect();
        if nums.len() >= 3 {
            let (elo, ehi, flux) = (nums[0], nums[1], nums[2]);
            if ehi > elo && flux >= 0.0 {
                out.push(((elo * ehi).sqrt(), flux));
            }
        }
    }
    if out.is_empty() {
        bail!("no spectrum rows parsed from {}", path.display());
    }
    Ok(out)
}

/// Normalize a spectrum to unit trapezoidal integral (shape comparison).
fn normalize(s: &Spectrum) -> Spectrum {
    let mut integ = 0.0;
    for w in s.windows(2) {
        integ += 0.5 * (w[0].1 + w[1].1) * (w[1].0 - w[0].0);
    }
    if integ <= 0.0 {
        return s.clone();
    }
    s.iter().map(|&(e, v)| (e, v / integ)).collect()
}

/// Fraction of the normalized spectrum's integral above `emin_mev` (cascade-tail
/// hardness metric).
fn fraction_above(s: &Spectrum, emin_mev: f64) -> f64 {
    let n = normalize(s);
    let mut acc = 0.0;
    for w in n.windows(2) {
        if w[0].0 >= emin_mev {
            acc += 0.5 * (w[0].1 + w[1].1) * (w[1].0 - w[0].0);
        }
    }
    acc
}

/// Run the full comparison: SRTC p→n production vs PHITS neutron spectrum. Writes a
/// tidy-long overlay CSV and returns `(srtc, phits)` normalized spectra.
#[allow(clippy::too_many_arguments)]
pub fn run_spallation_compare(
    phits_sh: &Path,
    mg_data_dir: &Path,
    material: MaterialKind,
    energy_mev: f64,
    maxcas: u64,
    output: &Path,
) -> Result<()> {
    let srtc = srtc_pn_production(mg_data_dir, material, energy_mev)?;
    let phits = run_phits_spallation(phits_sh, material, energy_mev, maxcas, output)?;

    std::fs::create_dir_all(output)?;
    let mut w = crate::provenance::csv_writer(output.join("spallation_overlay.csv"))?;
    w.write_record(["source", "energy_MeV", "value_norm"])?;
    for (e, v) in &normalize(&srtc) {
        w.write_record(["srtc_pn", &e.to_string(), &v.to_string()])?;
    }
    for (e, v) in &normalize(&phits) {
        w.write_record(["phits", &e.to_string(), &v.to_string()])?;
    }
    w.flush()?;

    println!(
        "{} {:.0} MeV proton — normalized neutron PRODUCTION spectrum shape:",
        material, energy_mev
    );
    println!(
        "  Both columns are p→n PRODUCTION (SRTC multigroup vs PHITS [T-Product]\n  \
         output=nuclear) — a like-for-like comparison. A large SRTC excess in the\n  \
         high bands means the p→n emission (Phase 3 cascade tail) is too hard vs the\n  \
         evaporation-dominated physical spectrum; see docs/phits-spallation-benchmark.md."
    );
    println!("{:>12}  {:>14}  {:>14}", "band (MeV)", "SRTC", "PHITS");
    for (lo, label) in [(1.0, ">1"), (20.0, ">20"), (100.0, ">100")] {
        println!(
            "{:>12}  {:>14.3}  {:>14.3}",
            label,
            fraction_above(&srtc, lo),
            fraction_above(&phits, lo)
        );
    }
    eprintln!(
        "Overlay written to {}",
        output.join("spallation_overlay.csv").display()
    );
    Ok(())
}

/// Default PHITS launcher (delegates to the existing helper).
pub fn default_phits_sh() -> PathBuf {
    super::phits_compare::default_phits_sh()
}
