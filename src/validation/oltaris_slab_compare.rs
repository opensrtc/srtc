//! OLTARIS Al-slab boundary-spectrum comparison (1D forward MC).
//!
//! OLTARIS transports the IRENE AP9 proton spectrum through an aluminium slab and
//! reports the transmitted **boundary flux** for neutrons and protons on a
//! 100-point energy grid (`li_flux.dat`, LIGHT_ION_TRANSPORT). This harness runs
//! the SRTC 1-D forward MC with the same AP9 source through the matching slab
//! thickness and compares the transmitted proton and neutron spectra.
//!
//! Two normalizations are emitted per the user's request:
//! - **absolute**: SRTC differential flux [particles/(MeV·day·cm²)] vs OLTARIS,
//!   using the same per-day-cm² source normalization as `compare-oltaris` dose.
//! - **shape**: each spectrum normalized to unit integral, isolating
//!   cross-section / active-physics differences from absolute-flux mismatches.
//!
//! Energy unit note: OLTARIS reports MeV/amu for nucleons; for protons and
//! neutrons amu≈1, so the grid is effectively MeV.

use anyhow::{Context, Result};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use crate::io::HistorySamplingMode;
use crate::physics::ParticleKind;
use crate::transport::{ParticleSpectrumRow, RunRequest, TransportEngine};

const AL_DENSITY_G_CM3: f64 = 2.7;
const TARIS_N_ENERGY: usize = 100;
/// `li_flux_database.dat` is Energy[100] × Particle[66] × Depth[2], flux ordered
/// energy-fastest then particle then depth: idx = (depth*66 + particle)*100 + e.
const DB_N_PARTICLES: usize = 66;
const DB_N_DEPTH: usize = 2;
/// 0-based particle indices in the TARIS 66-particle list.
const DB_NEUTRON_IDX: usize = 7;
const DB_PROTON_IDX: usize = 8;
/// Depth index 1 is the slab back face (transmitted); index 0 is the front face.
const DB_TRANSMITTED_DEPTH: usize = 1;

/// Parsed OLTARIS slab flux: shared energy grid, transmitted (back-face)
/// neutron+proton, and the incident (front-face) proton used as the SRTC source.
pub struct SlabFlux {
    pub energies_mev: Vec<f64>,
    pub neutron: Vec<f64>,
    pub proton: Vec<f64>,
    /// Front-face (depth-0) proton spectrum — OLTARIS's incident condition.
    pub incident_proton: Vec<f64>,
}

/// Parse the **transmitted** (back-face) neutron+proton flux from a slab
/// `li_flux_database.dat` (Energy × Particle × Depth).
///
/// Layout: energy dims `1 100` + 100 values; particle dims `1 66` + labels;
/// depth dims `1 2` + `[0, thickness_cm]`; flux dims `1 100 1 66 1 2` + 13200
/// values, ordered energy-fastest then particle then depth. Depth index 1 is the
/// slab back face (transmitted flux).
pub fn parse_taris_slab_flux(path: &Path) -> Result<SlabFlux> {
    let text = std::fs::read_to_string(path).with_context(|| format!("read {}", path.display()))?;
    let mut lines = text.lines();

    // --- energy array: first `1 100` dims line, then 100 values ---
    let mut energies = Vec::with_capacity(TARIS_N_ENERGY);
    let mut in_energy = false;
    for line in &mut lines {
        let trimmed = line.trim();
        if trimmed.starts_with('C') || trimmed.is_empty() {
            continue;
        }
        if !in_energy {
            let parts: Vec<&str> = trimmed.split_whitespace().collect();
            if parts.len() == 2 && parts[0] == "1" && parts[1] == "100" {
                in_energy = true;
            }
            continue;
        }
        for tok in trimmed.split_whitespace() {
            if let Ok(v) = tok.parse::<f64>() {
                energies.push(v);
                if energies.len() == TARIS_N_ENERGY {
                    break;
                }
            }
        }
        if energies.len() == TARIS_N_ENERGY {
            break;
        }
    }
    anyhow::ensure!(
        energies.len() == TARIS_N_ENERGY,
        "expected {TARIS_N_ENERGY} energies in {}, got {}",
        path.display(),
        energies.len()
    );

    // --- flux array: find the 6-token data dims line `1 100 1 66 1 2` ---
    for line in &mut lines {
        let trimmed = line.trim();
        if trimmed.starts_with('C') || trimmed.is_empty() {
            continue;
        }
        let parts: Vec<&str> = trimmed.split_whitespace().collect();
        if parts.len() == 6
            && parts[0] == "1"
            && parts[1] == TARIS_N_ENERGY.to_string()
            && parts[2] == "1"
            && parts[3] == DB_N_PARTICLES.to_string()
            && parts[4] == "1"
            && parts[5] == DB_N_DEPTH.to_string()
        {
            break;
        }
    }

    let n_total = TARIS_N_ENERGY * DB_N_PARTICLES * DB_N_DEPTH;
    let mut data = Vec::with_capacity(n_total);
    for line in &mut lines {
        let trimmed = line.trim();
        if trimmed.starts_with('C') || trimmed.is_empty() {
            continue;
        }
        for tok in trimmed.split_whitespace() {
            if let Ok(v) = tok.parse::<f64>() {
                data.push(v);
                if data.len() == n_total {
                    break;
                }
            }
        }
        if data.len() == n_total {
            break;
        }
    }
    anyhow::ensure!(
        data.len() == n_total,
        "expected {n_total} flux values in {}, got {}",
        path.display(),
        data.len()
    );

    // Block for a given (depth, particle).
    let block = |depth: usize, particle: usize| {
        let start = (depth * DB_N_PARTICLES + particle) * TARIS_N_ENERGY;
        data[start..start + TARIS_N_ENERGY].to_vec()
    };
    Ok(SlabFlux {
        energies_mev: energies,
        neutron: block(DB_TRANSMITTED_DEPTH, DB_NEUTRON_IDX),
        proton: block(DB_TRANSMITTED_DEPTH, DB_PROTON_IDX),
        incident_proton: block(0, DB_PROTON_IDX),
    })
}

/// Log-log interpolation of a tabulated `(energy, flux)` spectrum at `e`.
/// Returns 0 outside the tabulated range or where flux is non-positive.
fn interp_loglog(energies: &[f64], flux: &[f64], e: f64) -> f64 {
    let n = energies.len().min(flux.len());
    if n < 2 || e <= 0.0 || e < energies[0] || e > energies[n - 1] {
        return 0.0;
    }
    // Find bracketing indices (energies are ascending).
    let hi = match energies[..n].iter().position(|&x| x >= e) {
        Some(0) => return flux[0].max(0.0),
        Some(i) => i,
        None => return 0.0,
    };
    let lo = hi - 1;
    let (e0, e1) = (energies[lo], energies[hi]);
    let (f0, f1) = (flux[lo], flux[hi]);
    if f0 <= 0.0 || f1 <= 0.0 || e0 <= 0.0 {
        // Linear fallback when log is undefined.
        let t = (e - e0) / (e1 - e0);
        return (f0 + t * (f1 - f0)).max(0.0);
    }
    let t = (e / e0).ln() / (e1 / e0).ln();
    (f0.ln() + t * (f1.ln() - f0.ln())).exp()
}

/// SRTC transmitted differential spectrum for one particle, as `(e_mid, diff_flux)`
/// points (one per non-empty log bin). `diff_flux` = weighted_counts / bin_width
/// [particles/(MeV·day·cm²)] under the per-day-cm² source normalization.
fn srtc_differential(rows: &[ParticleSpectrumRow], particle: ParticleKind) -> Vec<(f64, f64)> {
    rows.iter()
        .filter(|r| r.particle == Some(particle) && !r.hi_secondary)
        .filter_map(|r| {
            let width = r.bin_high_mev - r.bin_low_mev;
            if width <= 0.0 || r.bin_low_mev <= 0.0 {
                return None;
            }
            let e_mid = (r.bin_low_mev * r.bin_high_mev).sqrt();
            Some((e_mid, r.weighted_counts / width))
        })
        .collect()
}

/// Trapezoidal integral of a `(energy, value)` spectrum over its tabulated range.
fn trapz(points: &[(f64, f64)]) -> f64 {
    if points.len() < 2 {
        return 0.0;
    }
    points
        .windows(2)
        .map(|w| 0.5 * (w[0].1 + w[1].1) * (w[1].0 - w[0].0))
        .sum()
}

/// Trapezoidal integral of `(energies, flux)` over `E >= floor_mev`.
///
/// The floor matches SRTC's neutron/proton transport cutoff so the comparison is
/// energy-range-consistent: OLTARIS thick-slab spectra carry a large thermalized
/// population below the cutoff (e.g. 92% of the 200 mm neutron flux is <0.1 MeV)
/// that SRTC does not transport, so it must be excluded for an apples-to-apples
/// integral.
fn trapz_xy(energies: &[f64], flux: &[f64], floor_mev: f64) -> f64 {
    let n = energies.len().min(flux.len());
    if n < 2 {
        return 0.0;
    }
    (0..n - 1)
        .filter(|&i| energies[i] >= floor_mev)
        .map(|i| 0.5 * (flux[i] + flux[i + 1]) * (energies[i + 1] - energies[i]))
        .sum()
}

/// One comparison row (per SRTC energy bin, per particle).
struct SpectrumRow {
    e_mev: f64,
    oltaris: f64,
    srtc: f64,
    oltaris_shape: f64,
    srtc_shape: f64,
}

fn build_rows(
    srtc_pts: &[(f64, f64)],
    olt_e: &[f64],
    olt_flux: &[f64],
    floor_mev: f64,
) -> Vec<SpectrumRow> {
    let srtc_int = trapz(srtc_pts).max(f64::MIN_POSITIVE);
    let olt_int = trapz_xy(olt_e, olt_flux, floor_mev).max(f64::MIN_POSITIVE);
    srtc_pts
        .iter()
        .map(|&(e, srtc)| {
            let oltaris = interp_loglog(olt_e, olt_flux, e);
            SpectrumRow {
                e_mev: e,
                oltaris,
                srtc,
                oltaris_shape: oltaris / olt_int,
                srtc_shape: srtc / srtc_int,
            }
        })
        .collect()
}

/// Discover `Al_*mm_slab_all_tables` subdirs and parse their thickness (mm).
fn discover_slab_cases(oltaris_dir: &Path) -> Result<Vec<(f64, PathBuf)>> {
    let mut cases: Vec<(f64, PathBuf)> = std::fs::read_dir(oltaris_dir)
        .with_context(|| format!("read dir {}", oltaris_dir.display()))?
        .filter_map(|e| e.ok())
        .filter_map(|e| {
            let path = e.path();
            let name = path.file_name()?.to_string_lossy().to_string();
            // e.g. "Al_1p00mm_slab_all_tables" → 1.00
            let rest = name.strip_prefix("Al_")?;
            let mm_pos = rest.find("mm")?;
            let num = rest[..mm_pos].replace('p', ".");
            let mm: f64 = num.parse().ok()?;
            let flux = path
                .join("LIGHT_ION_TRANSPORT")
                .join("li_flux_database.dat");
            flux.is_file().then_some((mm, flux))
        })
        .collect();
    cases.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    anyhow::ensure!(
        !cases.is_empty(),
        "no Al_*mm_slab_all_tables/LIGHT_ION_TRANSPORT/li_flux_database.dat under {}",
        oltaris_dir.display()
    );
    Ok(cases)
}

/// Run the OLTARIS Al-slab proton+neutron boundary-spectrum comparison.
pub fn compare_oltaris_slab(
    oltaris_dir: &Path,
    config: &Path,
    output: &Path,
    histories_per_bin: u64,
    seed: u64,
) -> Result<()> {
    let base_cfg = crate::io::read_config(config)
        .with_context(|| format!("reading slab config {}", config.display()))?;
    // SRTC transport cutoff — exclude OLTARIS flux below it from the integral
    // comparison (thick-slab thermal neutrons SRTC does not transport).
    let floor_mev = base_cfg.transport.min_energy_mev;
    let cases = discover_slab_cases(oltaris_dir)?;
    std::fs::create_dir_all(output).with_context(|| format!("creating {}", output.display()))?;

    let summary_path = output.join("oltaris_slab_summary.csv");
    let mut summary = crate::provenance::csv_writer(&summary_path)?;
    summary.write_record([
        "shield_mm_al",
        "shield_g_cm2",
        "particle",
        "oltaris_integral_flux",
        "srtc_integral_flux",
        "integral_ratio_srtc_oltaris",
        "histories",
    ])?;

    println!(
        "{:>8} {:>9} {:>9} {:>14} {:>14} {:>8}",
        "Al mm", "g/cm2", "particle", "OLT ∫flux", "SRTC ∫flux", "ratio"
    );
    println!("{}", "-".repeat(70));

    for (mm, flux_path) in &cases {
        let g_cm2 = mm / 10.0 * AL_DENSITY_G_CM3;
        let olt = parse_taris_slab_flux(flux_path)?;

        // Drive SRTC's forward MC from OLTARIS's own incident (front-face) proton
        // spectrum so the incident condition matches by construction; the
        // comparison then isolates transport + cross-section physics.
        let mut cfg = base_cfg.clone();
        cfg.source.particle = ParticleKind::Proton;
        cfg.source.spectrum_csv = "inline".to_string();
        cfg.source.spectrum_unit = "per_day_cm2_mev".to_string();
        cfg.source.inline_spectrum = olt
            .energies_mev
            .iter()
            .zip(&olt.incident_proton)
            .map(|(&energy_mev, &value)| crate::io::SpectrumPoint { energy_mev, value })
            .collect();
        let engine = TransportEngine::new(cfg)?;

        let result = engine.run(RunRequest {
            shield_depth_g_cm2: g_cm2,
            history_count: histories_per_bin,
            sampling: HistorySamplingMode::FixedPerBin,
            seed,
            debug: false,
        })?;

        for (particle, olt_flux, label) in [
            (ParticleKind::Proton, &olt.proton, "proton"),
            (ParticleKind::Neutron, &olt.neutron, "neutron"),
        ] {
            let srtc_pts = srtc_differential(&result.spectrum_rows, particle);
            let rows = build_rows(&srtc_pts, &olt.energies_mev, olt_flux, floor_mev);
            let srtc_int = trapz(&srtc_pts);
            let olt_int = trapz_xy(&olt.energies_mev, olt_flux, floor_mev);
            let ratio = if olt_int > 0.0 {
                srtc_int / olt_int
            } else {
                f64::NAN
            };

            println!(
                "{:8.2} {:9.4} {:>9} {:14.4e} {:14.4e} {:8.3}",
                mm, g_cm2, label, olt_int, srtc_int, ratio
            );

            summary.write_record([
                mm.to_string(),
                g_cm2.to_string(),
                label.to_string(),
                olt_int.to_string(),
                srtc_int.to_string(),
                ratio.to_string(),
                result.histories.to_string(),
            ])?;

            // Per-thickness, per-particle spectrum CSV.
            let spec_path = output.join(format!("spectrum_{label}_{mm:.2}mm.csv"));
            write_spectrum_csv(&spec_path, &rows)?;
        }
    }

    summary.flush()?;
    write_markdown(&output.join("oltaris_slab_summary.md"), &summary_path)?;
    eprintln!("Wrote {}", summary_path.display());
    eprintln!("Wrote per-thickness spectra under {}", output.display());
    Ok(())
}

fn write_spectrum_csv(path: &Path, rows: &[SpectrumRow]) -> Result<()> {
    let mut w = crate::provenance::csv_writer(path)?;
    w.write_record([
        "energy_mev",
        "oltaris_flux",
        "srtc_flux",
        "ratio_srtc_oltaris",
        "oltaris_flux_shapenorm",
        "srtc_flux_shapenorm",
    ])?;
    for r in rows {
        let ratio = if r.oltaris > 0.0 {
            r.srtc / r.oltaris
        } else {
            f64::NAN
        };
        w.write_record([
            r.e_mev.to_string(),
            r.oltaris.to_string(),
            r.srtc.to_string(),
            ratio.to_string(),
            r.oltaris_shape.to_string(),
            r.srtc_shape.to_string(),
        ])?;
    }
    w.flush()?;
    Ok(())
}

fn write_markdown(md_path: &Path, summary_csv: &Path) -> Result<()> {
    let mut rdr = crate::provenance::csv_reader_builder().from_path(summary_csv)?;
    let mut out = String::new();
    writeln!(
        out,
        "# OLTARIS Al-slab boundary spectrum vs SRTC 1D forward MC\n\n\
         Transmitted proton & neutron boundary flux through an Al slab (IRENE AP9 \
         source, `infinite_slab` 2π geometry). Integral flux [particles/(day·cm²)] \
         over the OLTARIS energy grid; per-energy spectra (absolute + shape-normalized) \
         are written to `spectrum_<particle>_<mm>mm.csv`.\n\n\
         | Al (mm) | g/cm² | particle | OLTARIS ∫flux | SRTC ∫flux | SRTC/OLTARIS |\n\
         |--------:|------:|:--------:|--------------:|-----------:|-------------:|"
    )?;
    for rec in rdr.records() {
        let rec = rec?;
        writeln!(
            out,
            "| {} | {:.4} | {} | {:.4e} | {:.4e} | {:.3} |",
            rec.get(0).unwrap_or(""),
            rec.get(1).unwrap_or("0").parse::<f64>().unwrap_or(0.0),
            rec.get(2).unwrap_or(""),
            rec.get(3).unwrap_or("0").parse::<f64>().unwrap_or(0.0),
            rec.get(4).unwrap_or("0").parse::<f64>().unwrap_or(0.0),
            rec.get(5).unwrap_or("0").parse::<f64>().unwrap_or(0.0),
        )?;
    }
    std::fs::write(md_path, crate::provenance::stamp(md_path, &out))
        .with_context(|| format!("writing {}", md_path.display()))?;
    Ok(())
}
