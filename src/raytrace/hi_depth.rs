//! Heavy-ion depth sweep: transported per-species flux and LET spectra vs depth.
//!
//! The 1D counterpart of the deterministic raytrace — one slab of one material per
//! depth, straight-ahead, which for heavy ions is close to exact because lateral
//! straggle is negligible. Products:
//!
//! - **flux vs depth**, per species, on the transport energy grid. Per-species
//!   rather than summed so LET can later be recomputed in an arbitrary target
//!   material without re-transporting (material-specific LET is a planned follow-up;
//!   this file is the input it will need).
//! - **LET vs depth**, differential and integral-above, in silicon.
//!
//! ## The minimum-energy cut
//!
//! `min_energy_mev_per_nucleon` (default 10) is both the engine's ion transport
//! cutoff and the tally cut, in the spirit of CREME96 excluding ultra-short
//! tracks (see `build_hi_engine`). Source points below it are dropped, and an
//! ion that slows below it leaves the state: one entering at 20 MeV/n and
//! leaving at 12 MeV/n still counts, one leaving at 8 MeV/n does not.
//!
//! **On the shipped BON2020 boundary environment this cut barely touches the
//! ions**: Fe-56 behind 20 g/cm² of Al does not move between cuts of 1 and
//! 50 MeV/n. Protons move by a few percent — the 1–50 MeV secondary protons that
//! proton reactions in the shield have made since the >200 MeV proton tables
//! went in (2026-11-28; before them the change was 0.07%). Two reasons the ions
//! do not move, both worth knowing before reading anything into the parameter:
//!
//! - The environment itself starts at **10.99 MeV/n** for Fe-56 (lower points carry
//!   zero flux and are dropped by the reader), so a 10 MeV/n cut has almost nothing
//!   to remove at the surface.
//! - Slow heavy ions never reach depth to be cut. Fe-56 at 11 MeV/n has a range of
//!   ~0.03 g/cm², so it ranges out far short of the shield thicknesses of interest;
//!   the ions arriving at depth are the fast ones.
//!
//! The knob therefore earns its keep for environments that extend lower than BON2020
//! does (a CREME96 spectrum reaching 0.1 MeV/n), and for thin targets where slow ions
//! survive to the tally. It is not currently what limits the top of the LET spectrum:
//! that is set by the environment's own low-energy limit, and Fe-56 tops out at
//! ~4.6×10³ keV/µm here either way.
//!
//! Fragments are not produced (see `deterministic.rs`), so flux at depth is a lower
//! bound for heavy species and misses the light ions fragmentation makes.

use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};

use crate::io::hi_env::{load_hi_environment, HiEnvFormat};
use crate::io::Spectrum;
use crate::physics::cuts::ParticleCuts;
use crate::physics::{MaterialKind, ParticleKind, PhysicsTables};

use super::deterministic::{DeterministicEngine, SourceCharacteristics};
use super::let_spectrum::{let_si_kev_um, LetGrid};
use super::path::MaterialSegment;

/// Characteristics per source species. The GCR spectrum spans ~5 decades.
const CHARACTERISTICS: usize = 256;

/// Everything needed to transport a heavy-ion environment through a depth
/// ladder. Shared by the standalone `hi-depth-sweep` subcommand and by
/// `dose-depth-curve`, which folds the same sweep into its curve file so a
/// mission's ion dose and LET spectra come out of one action.
#[derive(Debug, Clone)]
pub struct HiDepthOptions {
    /// Heavy-ion environment file (OLTARIS BON2020 or CREME96).
    pub environment: PathBuf,
    /// Force a format instead of detecting it from the file's content.
    pub format: Option<HiEnvFormat>,
    /// Species to transport by file name (`Fe56`, `alpha`, …); empty = all.
    pub species: Vec<String>,
    pub material: MaterialKind,
    /// Depths [g/cm²], ascending. A leading 0 gives the unshielded environment.
    pub depths_g_cm2: Vec<f64>,
    pub min_energy_mev_per_nucleon: f64,
    pub detector_material: MaterialKind,
    pub detector_thickness_cm: f64,
}

impl HiDepthOptions {
    /// The materials whose tables the sweep reads.
    pub fn materials(&self) -> [MaterialKind; 2] {
        [self.material, self.detector_material]
    }
}

pub struct HiDepthSweepOptions {
    pub common: HiDepthOptions,
    pub data_dir: PathBuf,
    /// Output directory for the CSVs.
    pub out: PathBuf,
}

/// One transported species at one depth.
struct SpeciesAtDepth {
    kind: ParticleKind,
    name: String,
    /// Bin-integrated fluence [#/cm²/day] on the engine's fine grid.
    fluence: Vec<f64>,
}

/// One species' tallied result at one depth, after the min-energy cut.
#[derive(Debug, Clone)]
pub struct HiSpeciesTally {
    pub name: String,
    pub z: u8,
    pub a: u16,
    /// Energy-integrated flux [#/cm²/day].
    pub integral_flux: f64,
    /// Dose in the detector material [rad/day].
    pub dose_rad_day: f64,
    /// Flux-weighted mean silicon LET [keV/µm].
    pub mean_let_kev_um: f64,
    /// Surviving (bin_low_MeV, bin_high_MeV, fluence [#/cm²/day]) bins — only
    /// those with flux, so a 30-species × 10-depth sweep does not carry a mostly
    /// empty grid per species.
    pub bins: Vec<(f64, f64, f64)>,
}

/// Everything tallied at one depth.
#[derive(Debug, Clone)]
pub struct HiDepthPoint {
    pub depth_g_cm2: f64,
    pub species: Vec<HiSpeciesTally>,
    /// Per-LET-bin flux [#/cm²/day], summed over species, on [`LetGrid`].
    pub let_flux: Vec<f64>,
    /// Integral flux above each LET bin's lower edge [#/cm²/day].
    pub let_integral_above: Vec<f64>,
}

impl HiDepthPoint {
    /// Total heavy-ion dose at this depth [rad/day], summed over species.
    pub fn total_dose_rad_day(&self) -> f64 {
        self.species.iter().map(|s| s.dose_rad_day).sum()
    }
}

/// A whole environment transported through a depth ladder.
#[derive(Debug, Clone)]
pub struct HiDepthSweep {
    pub format: HiEnvFormat,
    /// The unit convention the environment file was read under (see
    /// `io::hi_env`) — reported, never assumed silently.
    pub flux_note: String,
    pub let_grid: LetGrid,
    pub points: Vec<HiDepthPoint>,
    /// Species actually transported, in engine order.
    pub species_names: Vec<String>,
}

/// Transport the environment through the depth ladder and tally per-species
/// flux, dose and silicon LET at each depth.
///
/// Split out from `run_hi_depth_sweep` (which writes CSVs) so `dose-depth-curve`
/// can fold the same numbers into its curve file — the ion dose column and the
/// LET-vs-depth section there are these results, not a second implementation.
/// The engine, names and provenance a heavy-ion depth sweep needs.
///
/// Split out of [`compute_hi_depth`] so the transmission-table export builds
/// the source stack exactly the same way. Two functions each assembling their
/// own sources from the same file would be two chances to disagree about the
/// species filter or the min-energy cut.
pub struct HiEngine {
    pub engine: DeterministicEngine,
    /// Every transported species, protons first when one was requested.
    pub species_names: Vec<String>,
    /// Ion species only, in `engine.ion_kinds()` order.
    pub ion_names: Vec<String>,
    pub has_proton_source: bool,
    pub format: HiEnvFormat,
    pub flux_note: String,
}

/// Read the environment and build the deterministic engine for it.
pub fn build_hi_engine(tables: &PhysicsTables, opts: &HiDepthOptions) -> Result<HiEngine> {
    if opts.depths_g_cm2.is_empty() {
        bail!("heavy-ion depth sweep needs at least one depth");
    }
    if !(opts.min_energy_mev_per_nucleon >= 0.0) {
        bail!("--min-energy-mev-per-nucleon must be >= 0");
    }

    // Sources straight from the environment file: the reader converts the
    // per-nucleon axis to total MeV and divides the differential flux by A,
    // whichever of the two supported formats the file is in.
    let parsed = load_hi_environment(&opts.environment, opts.format)?;
    let wanted: Vec<String> = opts
        .species
        .iter()
        .map(|s| s.to_ascii_lowercase())
        .collect();
    let mut sources = Vec::new();
    // (kind, file name) pairs. Keyed by kind rather than by position because the
    // engine's ion list excludes the light species that ride binned states, so any
    // index-based pairing between the two is off by however many of those there are.
    let mut names: Vec<(ParticleKind, String)> = Vec::new();
    for spec in &parsed.species {
        if !wanted.is_empty() && !wanted.contains(&spec.name.to_ascii_lowercase()) {
            continue;
        }
        // Neutral and leptonic components are not part of a LET product and the
        // binned-state species are covered by the dose-depth curve path.
        if matches!(
            spec.particle,
            ParticleKind::Photon | ParticleKind::Electron | ParticleKind::Neutron
        ) {
            continue;
        }
        let spectrum = Spectrum::from_points(
            spec.points
                .iter()
                .map(|p| (p.energy_mev, p.value))
                .collect(),
        );
        match SourceCharacteristics::from_spectrum(&spectrum, spec.particle, CHARACTERISTICS) {
            Ok(source) => {
                sources.push(source);
                names.push((spec.particle, spec.name.clone()));
            }
            Err(err) => eprintln!("srtc: skipping heavy-ion species {} ({err:#})", spec.name),
        }
    }
    if sources.is_empty() {
        bail!(
            "no transportable species in {} (requested: {})",
            opts.environment.display(),
            if opts.species.is_empty() {
                "all".to_string()
            } else {
                opts.species.join(",")
            }
        );
    }

    let detector_areal = opts.detector_thickness_cm * opts.detector_material.density_g_cm3();
    // The one knob drives BOTH the transport cutoff and the tally cut below.
    // Before this it was a tally cut only: ions were ground all the way down to
    // the generic hadron floor and then discarded at scoring, which cost the
    // work and — for anything that reached the detector at all — let
    // stopped-in-place ions into the LET histogram of any other consumer of the
    // same engine (the deterministic raytrace had no ion cut whatsoever).
    let transport = crate::io::TransportConfig {
        ion_min_energy_mev_per_nucleon: opts.min_energy_mev_per_nucleon,
        ..Default::default()
    };
    let engine = DeterministicEngine::build(
        tables,
        &[opts.material],
        opts.detector_material,
        detector_areal,
        ParticleCuts::from_transport(&transport),
        sources,
    )?;

    // Map each engine ion index back to the file's species name for the CSVs.
    let name_of = |kind: ParticleKind| -> String {
        names
            .iter()
            .find(|(k, _)| *k == kind)
            .map(|(_, n)| n.clone())
            .unwrap_or_else(|| kind.to_string())
    };
    let ion_names: Vec<String> = engine.ion_kinds().iter().map(|k| name_of(*k)).collect();
    // Protons ride the engine's light-species state rather than its ion list, so
    // they are reported from `spectra[0]` below — but ONLY when a proton source
    // was actually built. Without this the light state is tallied regardless and
    // an all-zero `proton` row appears in every product of an ions-only
    // selection (`--species Fe56`), reading as "protons were transported and
    // none arrived" rather than "protons were not requested".
    let has_proton_source = names.iter().any(|(k, _)| *k == ParticleKind::Proton);
    let mut species_names = Vec::new();
    if has_proton_source {
        species_names.push(name_of(ParticleKind::Proton));
    }
    species_names.extend(ion_names.iter().cloned());

    Ok(HiEngine {
        engine,
        species_names,
        ion_names,
        has_proton_source,
        format: parsed.format,
        flux_note: parsed.flux_note,
    })
}

pub fn compute_hi_depth(tables: &PhysicsTables, opts: &HiDepthOptions) -> Result<HiDepthSweep> {
    let HiEngine {
        engine,
        species_names,
        ion_names,
        has_proton_source,
        format,
        flux_note,
    } = build_hi_engine(tables, opts)?;
    let grid = engine.grid();
    let let_grid = LetGrid::default();
    let name_of = |kind: ParticleKind| -> String {
        if kind == ParticleKind::Proton {
            return species_names
                .first()
                .cloned()
                .unwrap_or_else(|| kind.to_string());
        }
        engine
            .ion_kinds()
            .iter()
            .position(|k| *k == kind)
            .and_then(|i| ion_names.get(i).cloned())
            .unwrap_or_else(|| kind.to_string())
    };

    let mut points = Vec::with_capacity(opts.depths_g_cm2.len());
    for &depth in &opts.depths_g_cm2 {
        let result = if depth > 0.0 {
            engine.propagate_segments(&[MaterialSegment {
                material: opts.material,
                thickness_g_cm2: depth,
            }])?
        } else {
            engine.direct()?
        };

        // Protons ride the light-species state; ions have their own rows.
        let mut per_species: Vec<SpeciesAtDepth> = Vec::new();
        if has_proton_source {
            per_species.push(SpeciesAtDepth {
                kind: ParticleKind::Proton,
                name: name_of(ParticleKind::Proton),
                fluence: result.spectra[0].clone(),
            });
        }
        for (i, kind) in engine.ion_kinds().iter().enumerate() {
            per_species.push(SpeciesAtDepth {
                kind: *kind,
                name: ion_names[i].clone(),
                fluence: result.ion_spectra[i].clone(),
            });
        }

        let mut let_hist = vec![0.0; let_grid.n_bins()];
        let mut tallies = Vec::with_capacity(per_species.len());
        for sp in &per_species {
            let ion = sp.kind.to_ion();
            let a = (ion.a as f64).max(1.0);
            let mut integral = 0.0;
            let mut let_weighted = 0.0;
            let mut bins = Vec::new();
            for (b, &fluence) in sp.fluence.iter().enumerate() {
                if fluence <= 0.0 {
                    continue;
                }
                let e = grid.mid(b);
                // The cut, at the tally: energy per nucleon of what ARRIVES.
                if e / a < opts.min_energy_mev_per_nucleon {
                    continue;
                }
                integral += fluence;
                bins.push((grid.low(b), grid.high(b), fluence));
                if let Some(l) = let_si_kev_um(tables, sp.kind, e) {
                    if let Some(bin) = let_grid.bin_of(l) {
                        let_hist[bin] += fluence;
                    }
                    let_weighted += fluence * l;
                }
            }
            let dose = if sp.kind == ParticleKind::Proton {
                result.dose_by_species[0]
            } else {
                engine
                    .ion_kinds()
                    .iter()
                    .position(|k| *k == sp.kind)
                    .map(|i| result.dose_by_ion[i])
                    .unwrap_or(0.0)
            };
            tallies.push(HiSpeciesTally {
                name: sp.name.clone(),
                z: ion.z,
                a: ion.a,
                integral_flux: integral,
                dose_rad_day: dose,
                mean_let_kev_um: if integral > 0.0 {
                    let_weighted / integral
                } else {
                    0.0
                },
                bins,
            });
        }

        let integral_above = let_grid.integral_above(&let_hist);
        points.push(HiDepthPoint {
            depth_g_cm2: depth,
            species: tallies,
            let_flux: let_hist,
            let_integral_above: integral_above,
        });
    }

    Ok(HiDepthSweep {
        format,
        flux_note,
        let_grid,
        points,
        species_names,
    })
}

pub fn run_hi_depth_sweep(opts: HiDepthSweepOptions) -> Result<()> {
    let tables = PhysicsTables::load_for(&opts.data_dir, &opts.common.materials())
        .with_context(|| format!("loading physics tables from {}", opts.data_dir.display()))?;
    let sweep = compute_hi_depth(&tables, &opts.common)?;

    std::fs::create_dir_all(&opts.out)
        .with_context(|| format!("creating {}", opts.out.display()))?;

    let mut flux_csv =
        String::from("depth_g_cm2,species,z,a,bin_low_MeV,bin_high_MeV,fluence_per_cm2_day\n");
    let mut let_csv = String::from(
        "depth_g_cm2,let_low_keV_um,let_high_keV_um,flux_per_cm2_day,integral_flux_above_per_cm2_day\n",
    );
    let mut summary_csv = String::from(
        "depth_g_cm2,species,z,a,integral_flux_per_cm2_day,dose_rad_day,mean_let_keV_um\n",
    );

    for point in &sweep.points {
        let depth = point.depth_g_cm2;
        for sp in &point.species {
            for (lo, hi, fluence) in &sp.bins {
                flux_csv.push_str(&format!(
                    "{:.6e},{},{},{},{:.6e},{:.6e},{:.6e}\n",
                    depth, sp.name, sp.z, sp.a, lo, hi, fluence,
                ));
            }
            summary_csv.push_str(&format!(
                "{:.6e},{},{},{},{:.6e},{:.6e},{:.6e}\n",
                depth, sp.name, sp.z, sp.a, sp.integral_flux, sp.dose_rad_day, sp.mean_let_kev_um,
            ));
        }
        for b in 0..sweep.let_grid.n_bins() {
            if point.let_flux[b] <= 0.0 && point.let_integral_above[b] <= 0.0 {
                continue;
            }
            let_csv.push_str(&format!(
                "{:.6e},{:.6e},{:.6e},{:.6e},{:.6e}\n",
                depth,
                sweep.let_grid.low(b),
                sweep.let_grid.high(b),
                point.let_flux[b],
                point.let_integral_above[b],
            ));
        }
    }

    write(&opts.out.join("flux_vs_depth.csv"), &flux_csv)?;
    write(&opts.out.join("let_vs_depth.csv"), &let_csv)?;
    write(&opts.out.join("summary_vs_depth.csv"), &summary_csv)?;
    eprintln!(
        "srtc hi-depth-sweep: {} species × {} depths (>= {} MeV/n, {}) → {}",
        sweep.species_names.len(),
        opts.common.depths_g_cm2.len(),
        opts.common.min_energy_mev_per_nucleon,
        sweep.flux_note,
        opts.out.display()
    );
    Ok(())
}

fn write(path: &Path, text: &str) -> Result<()> {
    std::fs::write(path, text).with_context(|| format!("writing {}", path.display()))
}

#[cfg(test)]
mod tests {
    use super::*;

    const ENV: &str = "test_spectrums/oltaris_bon2020_hi/spectrums/hi_flux_boundary.dat";

    fn sweep(out: &str, cut: f64, species: &[&str], depths: Vec<f64>) -> Option<PathBuf> {
        if !Path::new(ENV).is_file()
            || !Path::new("data/processed/jendl-5/em_stopping.h5").is_file()
        {
            eprintln!("skip: environment or physics libraries unavailable");
            return None;
        }
        let dir = std::env::temp_dir().join(format!("{out}_{}", std::process::id()));
        run_hi_depth_sweep(HiDepthSweepOptions {
            common: HiDepthOptions {
                environment: PathBuf::from(ENV),
                format: None,
                species: species.iter().map(|s| s.to_string()).collect(),
                material: MaterialKind::Al,
                depths_g_cm2: depths,
                min_energy_mev_per_nucleon: cut,
                detector_material: MaterialKind::Si,
                detector_thickness_cm: 0.01,
            },
            data_dir: PathBuf::from("data/processed/jendl-5"),
            out: dir.clone(),
        })
        .expect("sweep runs");
        Some(dir)
    }

    /// Rows must be labelled with the species they describe.
    ///
    /// The first version of this paired the file's species names against the
    /// engine's ion list by index — but that list excludes protons, so every label
    /// was shifted by one and `alpha` rows were reported as `proton`. The Z/A
    /// columns were right the whole time, which is what makes this worth pinning:
    /// the mistake was invisible unless you cross-checked name against Z.
    #[test]
    fn species_labels_match_their_z_and_a() {
        let Some(dir) = sweep(
            "hi_labels",
            10.0,
            &["proton", "alpha", "C12", "Fe56"],
            vec![0.0],
        ) else {
            return;
        };
        let text = std::fs::read_to_string(dir.join("summary_vs_depth.csv")).unwrap();
        let expected = [
            ("proton", 1, 1),
            ("alpha", 2, 4),
            ("C12", 6, 12),
            ("Fe56", 26, 56),
        ];
        for line in text.lines().skip(1) {
            let f: Vec<&str> = line.split(',').collect();
            let (name, z, a) = (
                f[1],
                f[2].parse::<u32>().unwrap(),
                f[3].parse::<u32>().unwrap(),
            );
            let (_, ez, ea) = expected
                .iter()
                .find(|(n, _, _)| *n == name)
                .unwrap_or_else(|| panic!("unexpected species '{name}'"));
            assert_eq!((z, a), (*ez, *ea), "{name} mislabelled as Z={z} A={a}");
        }
        assert_eq!(text.lines().count(), 5, "one header + four species");
    }

    /// Mean LET must scale with z² between species at the same depth — the
    /// invariant that catches a mis-scaled ion stopping power.
    #[test]
    fn mean_let_rises_with_charge() {
        let Some(dir) = sweep("hi_let", 10.0, &["proton", "Fe56"], vec![0.0]) else {
            return;
        };
        let text = std::fs::read_to_string(dir.join("summary_vs_depth.csv")).unwrap();
        let mut lets = std::collections::HashMap::new();
        for line in text.lines().skip(1) {
            let f: Vec<&str> = line.split(',').collect();
            lets.insert(f[1].to_string(), f[6].parse::<f64>().unwrap());
        }
        let ratio = lets["Fe56"] / lets["proton"];
        // z² = 676; the measured value is higher because the two species have
        // different spectral shapes, so the flux-weighted means sample different
        // parts of the 1/β² curve. Measured 739 before and 722 after the >200
        // MeV proton tables (2026-11-28; deterministic). 650–800 holds z², both
        // readings and ~±10% of the current one, and still fails any z²/A or
        // A²/z² mis-scaling by orders of magnitude (was 500–1100).
        assert!(
            (650.0..800.0).contains(&ratio),
            "Fe/proton mean-LET ratio {ratio:.0} should be near z² = 676"
        );
    }

    /// The cut is a tally cut. On this environment it cannot touch the heavy ions
    /// (they arrive at depth fast) and removes only the few percent of the proton
    /// flux that secondary protons put below 50 MeV — see the module docs.
    #[test]
    fn energy_cut_is_nearly_inert_on_bon2020() {
        // `sweep` needs BOTH the environment file and the physics libraries, and
        // returns None when either is missing. Guarding on the environment alone —
        // as this test used to — passes on a runner that has the environment but no
        // libraries, and the unwrap below then panics on the None. That is CI's
        // configuration exactly (SRTC_SKIP_DATA_BUILD=1), so the test failed there
        // while passing on any machine with data/processed populated. Deferring to
        // `sweep`'s own answer keeps the two conditions from drifting again.
        // Integral flux at 20 g/cm² per species for one cut.
        let integrals = |cut: f64, tag: &str| -> Option<std::collections::HashMap<String, f64>> {
            let dir = sweep(tag, cut, &["proton", "Fe56"], vec![20.0])?;
            let text = std::fs::read_to_string(dir.join("summary_vs_depth.csv")).unwrap();
            Some(
                text.lines()
                    .skip(1)
                    .map(|l| {
                        let f: Vec<&str> = l.split(',').collect();
                        (f[1].to_string(), f[4].parse::<f64>().unwrap())
                    })
                    .collect(),
            )
        };
        let (Some(loose), Some(tight)) =
            (integrals(1.0, "hi_cut_lo"), integrals(50.0, "hi_cut_hi"))
        else {
            return; // sweep already explained the skip
        };
        // Fe-56 at depth is all fast: the cut removes nothing.
        let fe = (loose["Fe56"] - tight["Fe56"]) / loose["Fe56"];
        assert!(
            fe.abs() < 1e-3,
            "a 1 → 50 MeV/n cut moved Fe-56 by {:.3}%",
            100.0 * fe
        );
        // Protons: the cut removes exactly the 1–50 MeV part of the flux at
        // depth, which since the >200 MeV proton tables (2026-11-28) holds the
        // secondary protons those reactions make — a few percent, not zero.
        let p = (loose["proton"] - tight["proton"]) / loose["proton"];
        assert!(
            (0.0..0.05).contains(&p),
            "a 1 → 50 MeV/n cut changed proton flux at 20 g/cm² by {:.2}%",
            100.0 * p
        );
    }

    /// The CREME96 reader feeds the same transport path as BON2020: a sweep run
    /// straight off a CREME96 file must produce correctly-labelled species with
    /// the right Z/A, not just parse. Guards the seam between `io::hi_env` and
    /// the deterministic engine's ion list.
    #[test]
    fn creme96_environments_transport_like_bon2020_ones() {
        const CREME: &str = "test_spectrums/creme96/format_example.flx";
        if !Path::new(CREME).is_file()
            || !Path::new("data/processed/jendl-5/em_stopping.h5").is_file()
        {
            eprintln!("skip: environment or physics libraries unavailable");
            return;
        }
        let dir = std::env::temp_dir().join(format!("hi_creme_{}", std::process::id()));
        run_hi_depth_sweep(HiDepthSweepOptions {
            common: HiDepthOptions {
                environment: PathBuf::from(CREME),
                format: None, // detected from content
                species: vec!["proton".into(), "Fe56".into()],
                material: MaterialKind::Al,
                depths_g_cm2: vec![0.0, 5.0],
                min_energy_mev_per_nucleon: 10.0,
                detector_material: MaterialKind::Si,
                detector_thickness_cm: 0.01,
            },
            data_dir: PathBuf::from("data/processed/jendl-5"),
            out: dir.clone(),
        })
        .expect("CREME96 sweep runs");

        let text = std::fs::read_to_string(dir.join("summary_vs_depth.csv")).unwrap();
        let rows: Vec<Vec<&str>> = text
            .lines()
            .skip(1)
            .map(|l| l.split(',').collect())
            .collect();
        assert_eq!(rows.len(), 4, "two species × two depths");
        let fe = rows
            .iter()
            .find(|r| r[1] == "Fe56")
            .expect("Fe56 transported");
        assert_eq!((fe[2], fe[3]), ("26", "56"));
        // Fe LET is z²-ish above the proton's; the same invariant the BON2020
        // test pins, re-checked here because the CREME96 path builds the ion
        // from an element symbol rather than from an OLTARIS particle name.
        let proton = rows.iter().find(|r| r[1] == "proton").unwrap();
        let ratio = fe[6].parse::<f64>().unwrap() / proton[6].parse::<f64>().unwrap();
        assert!(
            ratio > 100.0,
            "Fe/proton mean-LET ratio {ratio:.0} is far too low"
        );
    }

    /// An ions-only selection must not report a phantom all-zero proton row —
    /// protons ride the engine's light-species state, which is tallied whether or
    /// not a proton source was ever built.
    #[test]
    fn an_ions_only_selection_reports_no_proton_row() {
        let Some(dir) = sweep("hi_no_proton", 10.0, &["Fe56"], vec![0.0]) else {
            return;
        };
        let text = std::fs::read_to_string(dir.join("summary_vs_depth.csv")).unwrap();
        assert_eq!(text.lines().count(), 2, "one header + Fe56 only:\n{text}");
        assert!(text.lines().nth(1).unwrap().contains("Fe56"));
    }

    /// Ion flux falls with depth (this engine makes no ion fragments, so nothing
    /// can add any). The GCR proton flux is allowed to RISE: proton reactions in
    /// the shield make secondary protons (the >200 MeV tables since 2026-11-28),
    /// and OLTARIS's BON2020 proton flux rises from 4.95e4 at 0.1 g/cm² to
    /// 6.80e4 at 20 g/cm² of Al. Bounded so a runaway source still fails.
    #[test]
    fn ion_flux_falls_and_proton_flux_builds_up_with_depth() {
        let Some(dir) = sweep("hi_depth", 10.0, &["proton", "Fe56"], vec![0.0, 5.0, 20.0]) else {
            return;
        };
        let text = std::fs::read_to_string(dir.join("summary_vs_depth.csv")).unwrap();
        let mut by_species: std::collections::HashMap<String, Vec<f64>> = Default::default();
        for line in text.lines().skip(1) {
            let f: Vec<&str> = line.split(',').collect();
            by_species
                .entry(f[1].to_string())
                .or_default()
                .push(f[4].parse().unwrap());
        }
        let fe = &by_species["Fe56"];
        assert!(
            fe.windows(2).all(|w| w[1] <= w[0]),
            "Fe56 must fall: {fe:?}"
        );
        let p = &by_species["proton"];
        assert!(
            p[2] >= p[0] && p[2] < 1.5 * p[0],
            "proton flux should build up modestly with depth: {p:?}"
        );
    }
}
