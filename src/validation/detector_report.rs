//! Multi-detector adjoint dose report in the `examples/example_result.txt` layout.
//!
//! For every point detector in the geometry, run a per-species pure-adjoint pass
//! (`adjoint_full_species`) for each source spectrum, and read the per-particle dose
//! from the adjoint score binned by birth group (species × energy). This gives, for
//! each detector, the dose broken down **by particle** and **by source**, plus the
//! per-particle dose-contribution spectrum — and optionally a NIEL (displacement)
//! section folding the same spectra with a material's NIEL curve.
//!
//! This replaces the viewer's Workflow-B path (where one of two detectors is only a
//! source anchor and never scores dose) with an "every detector reports" batch.

use std::fmt::Write as _;
use std::path::Path;

use crate::mc3d::ParticleType;

/// The four scored particle species, in the report's column order.
pub const SPECIES: [ParticleType; 4] = [
    ParticleType::Proton,
    ParticleType::Electron,
    ParticleType::Neutron,
    ParticleType::Photon,
];

/// Dose (rad) split by depositing particle species.
#[derive(Debug, Clone, Copy, Default)]
pub struct SpeciesDose {
    pub proton: f64,
    pub electron: f64,
    pub neutron: f64,
    pub photon: f64,
}

impl SpeciesDose {
    pub fn add(&mut self, other: &SpeciesDose) {
        self.proton += other.proton;
        self.electron += other.electron;
        self.neutron += other.neutron;
        self.photon += other.photon;
    }
    fn row(&self) -> String {
        format!(
            "{:.6e},{:.6e},{:.6e},{:.6e}",
            self.proton, self.electron, self.neutron, self.photon
        )
    }
}

/// One particle's dose-contribution spectrum at a detector: `(energy_MeV, value)`.
#[derive(Debug, Clone, Default)]
pub struct ParticleSpectrum {
    pub points: Vec<(f64, f64)>,
}

/// Per-detector results: total (summed over sources), per-source dose, per-particle spectra.
#[derive(Debug, Clone)]
pub struct DetectorReport {
    pub name: String,
    pub total: SpeciesDose,
    /// `(source_label, dose)` for each source.
    pub by_source: Vec<(String, SpeciesDose)>,
    /// Per-species DOSE-CONTRIBUTION spectrum (proton/electron/neutron/photon, in
    /// `SPECIES` order): `(E_MeV, rad/day contributed by that birth group)`.
    pub spectra: [ParticleSpectrum; 4],
    /// Per-species DIFFERENTIAL FLUX spectrum at the detector,
    /// `(E_MeV, 1/cm²/MeV/day)`.
    ///
    /// Distinct from `spectra`, and the distinction matters: the adjoint's native
    /// output is a dose contribution per birth group, which is what `spectra`
    /// carries. Comparing that against a forward code's transmitted spectrum
    /// (Geant4, OLTARIS) is a category error — different quantity, different
    /// units — so the flux is recovered here, at the one place that has the
    /// silicon dose response the score was folded through:
    ///     flux[g] = (score[g] / conv) / response[g] / ΔE_g
    /// The `/ΔE_g` is what makes it differential and therefore directly
    /// comparable; without it the shape carries the group mesh, not the physics.
    pub flux_spectra: [ParticleSpectrum; 4],
}

/// One dose-or-NIEL section (the report has a dose section and an optional NIEL one).
#[derive(Debug, Clone)]
pub struct ReportSection {
    /// Source labels in column order for the "By Source" block.
    pub source_labels: Vec<String>,
    pub detectors: Vec<DetectorReport>,
}

/// The full report: header + dose section + optional NIEL section.
#[derive(Debug, Clone)]
pub struct FullReport {
    pub version: String,
    pub input_path: String,
    pub multipliers_present: String,
    /// Whether the run transported neutrons; if not, its neutron columns are 0
    /// because nothing was calculated, and the header says so.
    pub neutrons: bool,
    /// Caveats about this run, one line each in the header.
    pub warnings: Vec<String>,
    pub dose: ReportSection,
    pub niel: Option<ReportSection>,
}

const HEADER: &str = "Detector Number, proton dose, electron Dose, neutron Dose, photon Dose";

/// Per-group energy widths [MeV] over the full coupled mesh (e, γ, hadron,
/// neutron blocks in that order), matching `group_energies()` index for index.
///
/// Needed to turn a per-GROUP quantity into a DIFFERENTIAL one. Without the
/// divide the spectrum's shape encodes the group mesh — log-spaced bins have
/// width proportional to E — which reads as a clean 1/E error against any code
/// that reports true differential flux.
fn group_widths_mev(m: &srtc_data::MultigroupMatrices) -> Vec<f64> {
    use crate::adjoint::MultigroupData;
    let mut out = Vec::with_capacity(m.n_total);
    for (gs, n) in [
        (MultigroupData::electron_structure(m), m.n_e()),
        (MultigroupData::photon_structure(m), m.n_g()),
        (MultigroupData::hadron_structure(m), m.n_h()),
        (MultigroupData::neutron_structure(m), m.n_n()),
    ] {
        for g in 0..n {
            let (lo, hi) = gs.group_bounds(g);
            out.push((hi - lo).abs() / 1.0e6);
        }
    }
    out
}

fn write_section(out: &mut String, sec: &ReportSection, spectra: bool) {
    let _ = writeln!(out, "#Detectors Total Dose:");
    let _ = writeln!(out, "{HEADER}");
    for (i, d) in sec.detectors.iter().enumerate() {
        let _ = writeln!(out, "Det{}, {}", i + 1, d.total.row());
    }
    let _ = writeln!(out, "\n\n#Detector Dose By Source");
    for (s, label) in sec.source_labels.iter().enumerate() {
        let _ = writeln!(out, "{label}:");
        let _ = writeln!(out, "{HEADER}");
        for (i, d) in sec.detectors.iter().enumerate() {
            let dose = d
                .by_source
                .get(s)
                .map(|(_, v)| v)
                .copied()
                .unwrap_or_default();
            let _ = writeln!(out, "Det{}, {}", i + 1, dose.row());
        }
        let _ = writeln!(out);
    }
    if spectra {
        let _ = writeln!(out, "#Spectrum Results");
        for (i, d) in sec.detectors.iter().enumerate() {
            let _ = writeln!(out, "Det{}:", i + 1);
            for (sp, name) in ["Proton", "Electron", "Neutron", "Photon"]
                .iter()
                .enumerate()
            {
                let _ = writeln!(out, "{name} Spectrum");
                for (e, v) in &d.spectra[sp].points {
                    let _ = writeln!(out, "  {e:.6e},{v:.6e}");
                }
            }
            let _ = writeln!(out);
        }
        // Separate section, not extra columns above: the dose-contribution
        // spectrum and the differential flux are different quantities in
        // different units, and any consumer that conflates them produces a
        // plausible-looking wrong comparison. Emitted only when non-empty so
        // older readers see exactly what they saw before.
        if sec
            .detectors
            .iter()
            .any(|d| d.flux_spectra.iter().any(|s| !s.points.is_empty()))
        {
            let _ = writeln!(out, "#Flux Spectrum Results (1/cm^2/MeV/day)");
            for (i, d) in sec.detectors.iter().enumerate() {
                let _ = writeln!(out, "Det{}:", i + 1);
                for (sp, name) in ["Proton", "Electron", "Neutron", "Photon"]
                    .iter()
                    .enumerate()
                {
                    let _ = writeln!(out, "{name} Flux Spectrum");
                    for (e, v) in &d.flux_spectra[sp].points {
                        let _ = writeln!(out, "  {e:.6e},{v:.6e}");
                    }
                }
                let _ = writeln!(out);
            }
        }
    }
}

/// Render the report in the `example_result.txt` layout.
pub fn render(report: &FullReport) -> String {
    let mut out = String::new();
    let _ = writeln!(out, "SRTC Version #: {}", report.version);
    let _ = writeln!(out, "Input file location: {}", report.input_path);
    let _ = writeln!(out, "Multipliers Present: {}", report.multipliers_present);
    if !report.neutrons {
        let _ = writeln!(
            out,
            "Neutrons: not included (neutron columns are 0; run with --adjoint-neutrons)"
        );
    }
    for w in &report.warnings {
        let _ = writeln!(out, "WARNING: {w}");
    }
    let _ = writeln!(out);
    write_section(&mut out, &report.dose, true);
    if let Some(niel) = &report.niel {
        let _ = writeln!(out, "#NIEL Section (If applicable)\n");
        write_section(&mut out, niel, true);
    }
    out
}

/// Write the report to `path`.
pub fn write_report(report: &FullReport, path: &Path) -> anyhow::Result<()> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent).ok();
    }
    std::fs::write(path, render(report))?;
    Ok(())
}

/// A named source spectrum for the batch (label, particle, IRENE fluence file).
#[derive(Debug, Clone)]
pub struct SourceInput {
    pub label: String,
    pub particle: ParticleType,
    pub fluence_file: std::path::PathBuf,
    /// Environment source region (where the adjoint pass scores). `None` auto-selects
    /// the outermost non-world region — the shell the external environment enters.
    pub region_id: Option<usize>,
}

/// Run the per-detector × per-source adjoint batch and build the dose section.
/// One pure-adjoint `full_species` pass per (source, detector); per-particle dose is
/// the adjoint score summed over each species block, converted to rad.
#[cfg(feature = "geometry_3d")]
/// `seed` offsets every per-detector stream (detector `i` uses `seed + 16 i`),
/// so seed 1 reproduces the streams this command always used. `jobs` caps the
/// worker threads (default: every available core). `adjoint_neutrons` overrides
/// the config's `[weight] adjoint_neutrons` when given.
pub fn run_batch(
    config_path: &Path,
    sources: &[SourceInput],
    niel_material: Option<&str>,
    output: &Path,
    json_output: Option<&Path>,
    seed: u64,
    jobs: Option<usize>,
    adjoint_neutrons: Option<bool>,
) -> anyhow::Result<()> {
    use crate::adjoint::MultigroupData;
    use crate::mc3d::adjoint_species::{
        adjoint_point_species_moments, point_adjoint_response, resolve_adjoint_neutrons,
        strip_neutron_groups,
    };
    use crate::mc3d::config::TransportConfig;
    use crate::physics::{MaterialKind, PhysicsTables};
    use crate::provenance::DataLayer;
    use crate::validation::shield2dose::parse_irene_fluence;
    use anyhow::Context;

    let mut base_config = TransportConfig::from_file(config_path)
        .map_err(|e| anyhow::anyhow!("loading {}: {e}", config_path.display()))?;
    // One answer for the whole report: a neutron source turns them on for every
    // source, so the columns mean the same thing in every row.
    let neutrons = resolve_adjoint_neutrons(
        adjoint_neutrons.or(base_config.weight.adjoint_neutrons),
        sources.iter().map(|s| s.particle),
    )?;
    crate::mc3d::adjoint_species::require_neutron_data(neutrons, &base_config.xs_path)?;
    base_config.weight.adjoint_neutrons = Some(neutrons);
    let base_config = base_config;
    let mut geometry = geometry::parse_geometry_file(&base_config.geometry_path)
        .map_err(|e| anyhow::anyhow!("parsing geometry: {e:?}"))?;
    crate::cell_materials::require_cell_materials(&geometry, |_| false)
        .with_context(|| format!("geometry {}", base_config.geometry_path.display()))?;
    let deck_text = std::fs::read_to_string(&base_config.geometry_path)
        .with_context(|| format!("reading {}", base_config.geometry_path.display()))?;
    crate::cell_materials::require_own_written_densities(&deck_text, &geometry)
        .with_context(|| format!("geometry {}", base_config.geometry_path.display()))?;
    let geometry_material_ids = crate::cell_materials::material_ids(&geometry);
    crate::library_coverage::require_built(
        &base_config.xs_path,
        &geometry_material_ids,
        &[DataLayer::Multigroup, DataLayer::Pointwise],
    )?;
    // Only the materials this report can look up: the geometry's, plus
    // aluminium, whose matrices carry the group structure the response, the
    // species blocks and the NIEL fold are read from (every material shares the
    // mesh). The silicon response itself comes from the pointwise tables.
    let mut wanted = geometry_material_ids;
    wanted.push(MaterialKind::Al.id());
    let mg = MultigroupData::load_only(&base_config.xs_path, &wanted)?;
    crate::cell_density::apply_cell_densities(&mut geometry)
        .with_context(|| format!("geometry {}", base_config.geometry_path.display()))?;
    let tables = PhysicsTables::load(&base_config.xs_path)
        .context("stopping tables required for dose response")?;
    let al_m = mg
        .material(MaterialKind::Al.id())
        .ok_or_else(|| anyhow::anyhow!("Al multigroup data missing"))?;
    let areal = base_config.weight.detector_areal_g_cm2.unwrap_or(1.0e-3);
    let mut si_full = point_adjoint_response(al_m, &tables, MaterialKind::Si, areal);
    if !neutrons {
        strip_neutron_groups(al_m, &mut si_full);
    }
    let si_full = si_full;

    // Species block bounds in the coupled group layout.
    let (ne, ng, nh, nn) = (al_m.n_e(), al_m.n_g(), al_m.n_h(), al_m.n_n());
    let block = |p: ParticleType| -> (usize, usize) {
        match p {
            ParticleType::Electron => (0, ne),
            ParticleType::Photon => (ne, ne + ng),
            ParticleType::Proton => (ne + ng, ne + ng + nh),
            ParticleType::Neutron => (ne + ng + nh, ne + ng + nh + nn),
            _ => (0, 0),
        }
    };
    let conv = crate::MEV_TO_J * 1.0e3 * crate::J_PER_KG_TO_RAD;

    // Point detectors define the report rows.
    let point_ids: Vec<(usize, String)> = geometry
        .detectors
        .iter()
        .filter_map(|d| match d.kind {
            geometry::DetectorKind::Point { .. } => Some((d.id, d.name.clone())),
            _ => None,
        })
        .collect();
    anyhow::ensure!(!point_ids.is_empty(), "no point detectors in the geometry");

    let make_reports = || -> Vec<DetectorReport> {
        point_ids
            .iter()
            .map(|(_, name)| DetectorReport {
                name: name.clone(),
                total: SpeciesDose::default(),
                by_source: Vec::new(),
                spectra: Default::default(),
                flux_spectra: Default::default(),
            })
            .collect()
    };
    let mut reports = make_reports();
    // Raw per-group scores for the machine-readable report (`--json`).
    let mut json_sources = Vec::new();
    let mut json_scores = Vec::new();

    // Optional NIEL (displacement-damage) section: reuse the dose adjoint passes.
    // The per-group flux is score/si_response, so DDD[g] = flux[g]·R_niel[g], with
    // R_niel the cell's displacement-damage response (`damage::niel_group_response`:
    // the non-ionising energy a particle spends slowing through a cell of this
    // material and the detector's areal thickness). Any compendium or user
    // material. Neutron damage only when the run transports neutrons; the photon
    // column stays 0.
    let niel: Option<Vec<f64>> = match niel_material {
        Some(m) => {
            let cell = crate::damage::resolve_damage_cell(m)?;
            tables.require_material(cell.kind, false)?;
            Some(crate::damage::niel_group_response(
                al_m, &tables, cell.kind, &cell.niel, areal,
            ))
        }
        None => None,
    };
    let mut niel_reports = if niel.is_some() {
        make_reports()
    } else {
        Vec::new()
    };

    let set_species = |d: &mut SpeciesDose, p: ParticleType, v: f64| match p {
        ParticleType::Proton => d.proton = v,
        ParticleType::Electron => d.electron = v,
        ParticleType::Neutron => d.neutron = v,
        ParticleType::Photon => d.photon = v,
        _ => {}
    };

    // Outermost non-world region: where the external environment enters and the
    // adjoint pass scores. Used when a source doesn't pin an explicit region.
    let default_source_region = (0..geometry.regions.len())
        .rev()
        .find(|&i| !geometry.regions[i].is_world)
        .unwrap_or(0);

    for src in sources {
        if crate::mc3d::light_ion_curve::uses_curve_in_adjoint(src.particle) {
            eprintln!(
                "[detector-report] warning: {} source skipped — the 3D adjoint does not \
                 transport light ions (their dose is the 1D-curve sector estimate `srtc mc3d` \
                 adds, `mc3d::light_ion_curve`), and this report has no light-ion columns",
                src.particle
            );
            continue;
        }
        let fluence = parse_irene_fluence(&src.fluence_file)
            .with_context(|| format!("parsing fluence {}", src.fluence_file.display()))?;
        let source_region = src.region_id.unwrap_or(default_source_region);
        let json_source_index = json_sources.len();
        json_sources.push(super::detector_report_json::JsonSource {
            label: src.label.clone(),
            particle: src.particle.to_string(),
            region_id: source_region,
        });
        for (di, (det_id, _)) in point_ids.iter().enumerate() {
            // Per-species adjoint dose at this detector (validated single-species passes).
            let moments = adjoint_point_species_moments(
                &base_config,
                &geometry,
                &mg,
                Some(&tables),
                al_m,
                &fluence,
                src.particle,
                source_region,
                &si_full,
                Some(*det_id),
                // Was a hard-coded `1 + 16 i`: `--seed` and the config's
                // `seed` were silently ignored, so every seed reproduced the
                // same answer and no spread was ever measurable here.
                seed.wrapping_add(di as u64 * 16),
                jobs.unwrap_or_else(|| {
                    std::thread::available_parallelism()
                        .map(|n| n.get())
                        .unwrap_or(1)
                }),
            )?;
            if json_output.is_some() {
                json_scores.push(super::detector_report_json::JsonScore {
                    detector: di,
                    source: json_source_index,
                    seed: seed.wrapping_add(di as u64 * 16),
                    score_mev_per_g: moments.mean.clone(),
                    score_var: moments.var.clone(),
                });
            }
            let combined = moments.mean;
            let per_group: Vec<f64> = combined.iter().map(|s| s * conv).collect();
            let energies = al_m.group_energies();

            let mut dose = SpeciesDose::default();
            let mut ddd = SpeciesDose::default();
            let mut per_species_spectrum: [Vec<(f64, f64)>; 4] = Default::default();
            let mut flux_spectrum: [Vec<(f64, f64)>; 4] = Default::default();
            let mut ddd_spectrum: [Vec<(f64, f64)>; 4] = Default::default();
            // Group widths [MeV] for the differential divide. Taken from the same
            // material's stored bounds so the mesh can never drift from the score.
            let widths_mev = group_widths_mev(al_m);
            for (si, sp) in SPECIES.iter().enumerate() {
                let (lo, hi) = block(*sp);
                let hi = hi.min(per_group.len());
                if lo >= hi {
                    continue;
                }
                let d: f64 = per_group[lo..hi].iter().sum();
                set_species(&mut dose, *sp, d);
                for g in lo..hi {
                    if per_group[g] != 0.0 {
                        let e_mev = energies[g] / 1.0e6;
                        per_species_spectrum[si].push((e_mev, per_group[g]));
                        // Differential flux at the detector: undo the dose
                        // response the adjoint score was folded through, then
                        // divide by the group width. This is the quantity a
                        // forward code reports as a transmitted spectrum, and the
                        // only one that may be plotted against Geant4/OLTARIS.
                        let r = si_full.get(g).copied().unwrap_or(0.0);
                        let dw = widths_mev.get(g).copied().unwrap_or(0.0);
                        if r > 0.0 && dw > 0.0 {
                            flux_spectrum[si].push((e_mev, (per_group[g] / conv) / r / dw));
                        }
                    }
                }
                // DDD: flux[g] = score/si_response; DDD[g] = flux[g]·NIEL(E_g).
                if let Some(response) = &niel {
                    let mut dsum = 0.0;
                    for g in lo..hi {
                        let r = si_full.get(g).copied().unwrap_or(0.0);
                        if r > 0.0 && per_group[g] != 0.0 {
                            let e_mev = energies[g] / 1.0e6;
                            let flux = (per_group[g] / conv) / r;
                            let contrib = flux * response.get(g).copied().unwrap_or(0.0);
                            dsum += contrib;
                            if contrib != 0.0 {
                                ddd_spectrum[si].push((e_mev, contrib));
                            }
                        }
                    }
                    set_species(&mut ddd, *sp, dsum);
                }
            }
            reports[di].total.add(&dose);
            reports[di].by_source.push((src.label.clone(), dose));
            for si in 0..4 {
                if reports[di].spectra[si].points.is_empty() {
                    reports[di].spectra[si].points = std::mem::take(&mut per_species_spectrum[si]);
                }
                if reports[di].flux_spectra[si].points.is_empty() {
                    reports[di].flux_spectra[si].points = std::mem::take(&mut flux_spectrum[si]);
                }
            }
            if niel.is_some() {
                niel_reports[di].total.add(&ddd);
                niel_reports[di].by_source.push((src.label.clone(), ddd));
                for si in 0..4 {
                    if niel_reports[di].spectra[si].points.is_empty() {
                        niel_reports[di].spectra[si].points = std::mem::take(&mut ddd_spectrum[si]);
                    }
                }
            }
        }
    }

    // Would neutrons matter at these detectors? Only a proton environment makes any.
    let shielding: Vec<_> = if sources.iter().any(|s| s.particle == ParticleType::Proton) {
        use crate::mc3d::neutron_advice;
        let density = |id: usize| {
            u16::try_from(id)
                .ok()
                .and_then(|id| MaterialKind::from_id(id).ok())
                .map_or(0.0, |m| m.density_g_cm3())
        };
        geometry
            .detectors
            .iter()
            .filter_map(|d| match d.kind {
                geometry::DetectorKind::Point { position } => {
                    neutron_advice::measure(&geometry, d.id, &d.name, &[position], &density)
                }
                _ => None,
            })
            .collect()
    } else {
        Vec::new()
    };
    let mut run_warnings = crate::mc3d::neutron_advice::warnings(
        &shielding,
        neutrons,
        niel.is_some(),
        !srtc_data::library_omits_neutrons(&base_config.xs_path),
    );
    for src in sources {
        let spectrum = parse_irene_fluence(&src.fluence_file)?;
        run_warnings.extend(MultigroupData::source_above_mesh(
            al_m,
            &spectrum,
            src.particle,
        ));
    }
    for w in &run_warnings {
        eprintln!("[detector-report] WARNING: {w}");
    }
    let source_labels: Vec<String> = sources.iter().map(|s| s.label.clone()).collect();
    let dose = ReportSection {
        source_labels: source_labels.clone(),
        detectors: reports,
    };
    let niel_section = niel.as_ref().map(|_| ReportSection {
        source_labels,
        detectors: niel_reports,
    });
    let report = FullReport {
        version: env!("CARGO_PKG_VERSION").to_string(),
        input_path: config_path.display().to_string(),
        multipliers_present: niel_material
            .map(|m| format!("NIEL ({m})"))
            .unwrap_or_else(|| "None".to_string()),
        neutrons,
        warnings: run_warnings.clone(),
        dose,
        niel: niel_section,
    };
    write_report(&report, output)?;
    println!("[detector-report] wrote {}", output.display());
    if let Some(json_path) = json_output {
        use super::detector_report_json as j;
        let detectors = geometry
            .detectors
            .iter()
            .filter_map(|d| match d.kind {
                geometry::DetectorKind::Point { position } => Some(j::JsonDetector {
                    id: d.id,
                    name: d.name.clone(),
                    position_cm: [position.x, position.y, position.z],
                }),
                _ => None,
            })
            .collect();
        j::JsonReport {
            schema: j::SCHEMA,
            srtc_version: env!("CARGO_PKG_VERSION").to_string(),
            srtc_commit: crate::provenance::git_commit().to_string(),
            config: config_path.display().to_string(),
            seed,
            n_histories: base_config.n_histories,
            adjoint_neutrons: neutrons,
            warnings: run_warnings.clone(),
            neutron_advice: (!shielding.is_empty())
                .then(|| crate::mc3d::neutron_advice::to_json(&shielding)),
            rad_per_mev_per_g: conv,
            groups: j::groups_of(al_m),
            response: j::JsonResponse {
                material: "silicon".to_string(),
                areal_g_cm2: areal,
                mev_cm2_per_g: si_full.clone(),
            },
            detectors,
            sources: json_sources,
            scores: json_scores,
        }
        .write(json_path)?;
        println!("[detector-report] wrote {}", json_path.display());
    }
    // Geometry query accounting (SRTC_GEOM_STATS=1), as `srtc mc3d` prints it.
    #[cfg(feature = "geometry_3d")]
    if geometry::walk_stats_enabled() {
        use std::sync::atomic::Ordering::Relaxed;
        let q = crate::mc3d::track::GEOM_STATS_QUERIES.load(Relaxed);
        let probes = geometry::WALK_PROBES.load(Relaxed);
        println!(
            "[detector-report] geometry: boundary queries {q} · probes {probes} ({:.2} per query, {:.1}s) · \
             seeding {:.1}s · containment winding {:.1}s parity {:.1}s (thread-seconds)",
            probes as f64 / q.max(1) as f64,
            geometry::WALK_PROBE_NS.load(Relaxed) as f64 * 1e-9,
            geometry::WALK_SEED_NS.load(Relaxed) as f64 * 1e-9,
            geometry::CONTAIN_WINDING_NS.load(Relaxed) as f64 * 1e-9,
            geometry::CONTAIN_PARITY_NS.load(Relaxed) as f64 * 1e-9,
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn render_matches_expected_layout() {
        let det = DetectorReport {
            name: "d1".into(),
            total: SpeciesDose {
                proton: 1.0,
                electron: 2.0,
                neutron: 0.0,
                photon: 0.5,
            },
            by_source: vec![(
                "Proton Source1".into(),
                SpeciesDose {
                    proton: 1.0,
                    electron: 0.0,
                    neutron: 0.0,
                    photon: 0.0,
                },
            )],
            spectra: Default::default(),
            flux_spectra: Default::default(),
        };
        let sec = ReportSection {
            source_labels: vec!["Proton Source1".into()],
            detectors: vec![det],
        };
        let report = FullReport {
            version: "test".into(),
            input_path: "x.toml".into(),
            neutrons: true,
            warnings: Vec::new(),
            multipliers_present: "None".into(),
            dose: sec,
            niel: None,
        };
        let text = render(&report);
        assert!(text.contains("#Detectors Total Dose:"));
        assert!(text.contains(HEADER));
        // Proton, electron, neutron, photon: the total and its one source.
        let rows: Vec<&str> = text
            .lines()
            .filter(|line| line.starts_with("Det1,"))
            .collect();
        for want in [
            "1.000000e0,2.000000e0,0.000000e0,5.000000e-1",
            "1.000000e0,0.000000e0,0.000000e0,0.000000e0",
        ] {
            assert!(rows.iter().any(|row| row.contains(want)), "{rows:?}");
        }
        assert!(text.contains("Proton Source1:"));
        assert!(text.contains("#Spectrum Results"));
        assert!(!text.contains("#NIEL Section"));
    }
}
