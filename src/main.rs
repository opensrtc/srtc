use anyhow::{Context, Result};
use clap::{Parser, Subcommand};

/// Default depth ladder for `hi-depth-sweep`, also the sentinel that tells the
/// handler `--depths-mm` may override it (clap cannot distinguish "defaulted"
/// from "passed the default value").
const HI_SWEEP_DEFAULT_DEPTHS: &str = "0,0.1,0.5,1,2,5,10,20";
use srtc_rs::adjoint::MultigroupData;
use srtc_rs::damage::{
    displacement_damage_dose, DddResult, Material, MaterialNiel, NielCurve,
    BUILTIN_REFERENCE_WARNING,
};
use srtc_rs::data::download::fetch_source_with_manifest_dir;
use srtc_rs::data::manifest::DataManifest;
use srtc_rs::data::pipeline::process_manifest;
use srtc_rs::debug::{collect_run_material_ids, write_debug_artifacts, DEBUG_HISTORIES_PER_BIN};
use srtc_rs::io::hi_env::HiEnvFormat;
use srtc_rs::io::{
    parse_novice_deck, read_config, read_oltaris_dose, HistorySamplingMode, SimulationConfig,
    Spectrum, SpectrumPoint, TransportGeometry, TransportMethod,
};
use srtc_rs::library_coverage::{require_built, BuildLock};
use srtc_rs::parallel::default_jobs;
use srtc_rs::physics::geometry::common::{is_mixed_shield, MIXED_SHIELD_WARNING};
use srtc_rs::physics::{MaterialKind, ParticleKind, PhysicsTables};
use srtc_rs::provenance;
use srtc_rs::tally::ParticleDoseRow;
use srtc_rs::transport::{ParticleSpectrumRow, RunRequest, RunResult, TransportEngine};
use srtc_rs::validation::shield2dose::{compare_shield2dose, dose_for_particle};
#[cfg(test)]
use srtc_rs::validation::shield2dose::{shield2dose_config, AL_DENSITY_G_CM3, SHIELD2DOSE_CASES};
use srtc_rs::MGY_TO_RAD;
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};

mod worker;

/// Seed used when neither `--seed` nor a config's `seed` supplies one.
const DEFAULT_SEED: u64 = 1;

/// Halton samples used to estimate a volumetric detector's region volume. The
/// box is the region's own AABB, so a convex cell converges to well under 1%
/// here and the cost is a few milliseconds.
#[cfg(feature = "geometry_3d")]
const VOLUME_MC_SAMPLES: usize = 200_000;

#[derive(Debug, Parser)]
#[command(name = "srtc")]
#[command(about = "1D Monte Carlo space radiation transport")]
#[command(
    after_help = "MCNP-style run:\n  srtc -i examples/fwd_transport/oltaris_al_si.deck -o output/run1/results.out\n\nAnalysis subcommands:\n  srtc compare-oltaris\n  srtc compare-oltaris-hi\n  srtc compare-shield2dose\n  srtc compare-all\n  srtc compare-spherical-4pi\n  srtc compare-transport-modes\n  srtc compare-forward-1d-3d\n  srtc compare-mono-forward-1d-3d\n  srtc compare-rustino-forward-1d-3d\n  srtc compare-phits\n  srtc compare-sphere-exit-spectrum\n  srtc compare-electron-phits-forward\n  srtc compare-slab-geometries\n  srtc data process"
)]
struct Cli {
    /// Input deck or TOML config (MCNP-style shortcut when no subcommand is given).
    #[arg(short = 'i', long = "input", global = true)]
    input: Option<PathBuf>,

    /// Output file or directory. Parent folders are created as needed.
    #[arg(short = 'o', long = "output", global = true)]
    output: Option<PathBuf>,

    /// Monte Carlo histories sampled in each external spectrum energy bin.
    #[arg(
        long = "histories-per-bin",
        alias = "histories",
        default_value_t = 5_000,
        value_parser = clap::value_parser!(u64).range(1..),
        global = true
    )]
    histories_per_bin: u64,

    /// RNG seed. Optional so a subcommand can tell "not given" (fall back to a
    /// config's own `seed`) from an explicit `--seed 1`.
    #[arg(long, global = true)]
    seed: Option<u64>,

    /// Parallel worker threads for compare-shield2dose and data build-multigroup
    /// (default: available CPU count).
    #[arg(long = "jobs", alias = "threads", global = true)]
    jobs: Option<usize>,

    #[arg(long, default_value_t = 1.0, global = true)]
    depth_g_cm2: f64,

    #[arg(long, global = true)]
    spectrum_csv: Option<PathBuf>,

    /// Print a line to stderr after each completed Monte Carlo history.
    #[arg(long, global = true)]
    progress: bool,

    /// Debug physics: 100 histories/bin, dump multigroup xs + physics catalog + MC interaction counts.
    #[arg(long, global = true)]
    debug: bool,

    /// Override deck history sampling: `fixed_per_bin` (default) or `population`.
    #[arg(long, global = true, value_parser = clap::value_parser!(HistorySamplingMode))]
    sampling: Option<HistorySamplingMode>,

    /// Transport against a physics library this build has disowned.
    ///
    /// A run normally refuses when the library it is about to read was built by
    /// different cross-section code, or when its files no longer hash to what was
    /// recorded beside them. Both mean the numbers are not the physics this
    /// binary describes. Set for a deliberate comparison against an older
    /// library; also readable as `SRTC_ALLOW_STALE_DATA=1`.
    #[arg(long = "allow-stale-data", global = true)]
    allow_stale_data: bool,

    /// Build the materials a run needs and the library lacks, then run.
    ///
    /// Without it such a run is refused, naming the materials. A build takes
    /// several minutes for each, needs the raw nuclear data, and changes the
    /// library for every later run; also readable as `SRTC_BUILD_MISSING=1`.
    #[arg(long = "build-missing", global = true)]
    build_missing: bool,

    #[command(subcommand)]
    command: Option<Command>,
}

#[derive(Debug, Subcommand)]
enum Command {
    /// Run one transport case (legacy positional config path).
    Run {
        config: PathBuf,
        #[arg(long)]
        spectrum_output: Option<PathBuf>,
    },
    /// Generate a raytrace dose-depth curve from a source spectrum via 1D forward MC.
    ///
    /// Sweeps shield depths and writes a CSV (`depth (mm Aluminum), dose
    /// (rad/day)`) usable by `RAYTRACE_CURVE` / the viewer Raytrace tab. Pass
    /// `--spectrum-csv`/`--particle` once per source (e.g. trapped protons,
    /// trapped electrons, solar protons); the per-depth doses are **summed** into
    /// one mission curve. The two flags are matched by position.
    #[command(name = "dose-depth-curve")]
    DoseDepthCurve {
        /// Source spectrum CSV (two columns: energy_MeV, flux). Repeatable.
        #[arg(long)]
        spectrum_csv: Vec<PathBuf>,
        /// Primary particle per source: proton | electron. Repeatable; matched to
        /// `--spectrum-csv` by position.
        #[arg(long)]
        particle: Vec<String>,
        /// Shield material name (must resolve in the material table).
        #[arg(long, default_value = "AL")]
        material: String,
        /// Shield density [g/cm³] for the mm ↔ g/cm² depth conversion (default:
        /// the density of `--material`).
        #[arg(long)]
        density: Option<f64>,
        /// Processed physics library dir.
        #[arg(long, default_value = "data/processed")]
        data_dir: PathBuf,
        /// Comma-separated shield depths in mm of the shield material.
        #[arg(long, default_value = "0,0.5,1,2,3,5,8,10,15,20,30,50")]
        depths_mm: String,
        /// Comma-separated shield depths in g/cm² (overrides --depths-mm when set).
        #[arg(long)]
        depths_g_cm2: Option<String>,
        /// Spectrum flux unit card value (e.g. PER_DAY_CM2_MEV).
        #[arg(long, default_value = "PER_DAY_CM2_MEV")]
        unit: String,
        /// Output CSV path.
        #[arg(long)]
        out: PathBuf,
        /// Also tally per-depth per-particle spectrum (proton→proton+neutron,
        /// electron→electron+photon) and append it to the same `--out` file, as
        /// a second section, for charging / SEE.
        #[arg(long, default_value_t = false)]
        spectra: bool,
        /// Also give the displacement-damage dose at every depth, in a part of
        /// this material: `si`, `gaas`, `ge`, `sic`, `sio2`, or any material the
        /// physics library holds. Adds `niel_proton`, `niel_electron`,
        /// `niel_neutron` and `niel_total` columns (MeV/g). Neutrons are those
        /// the shield makes, so they need a library with neutron data; heavy-ion
        /// damage is not included.
        #[arg(long)]
        damage_material: Option<String>,
        /// Thickness of that part [µm]. It matters: a particle that stops in the
        /// part does less damage than its arrival energy suggests.
        #[arg(long, default_value_t = 100.0)]
        damage_thickness_um: f64,
        /// Your own proton damage (NIEL) function for that part, instead of the
        /// calculated one: CSV of energy_MeV, MeV·cm²/g. Without
        /// `--damage-material` the part is the detector material.
        #[arg(long)]
        niel_proton_csv: Option<PathBuf>,
        /// Same as `--niel-proton-csv`, for electrons.
        #[arg(long)]
        niel_electron_csv: Option<PathBuf>,
        /// Whether the source spectrum is a rate (flux — dose labeled rad/day)
        /// or already time-integrated (fluence — dose labeled rad, a one-shot
        /// total, not a daily rate). Takes an explicit true/false value.
        #[arg(long, action = clap::ArgAction::Set, default_value_t = true)]
        rate: bool,
        /// Detector material name (must resolve in the material table). Default SI.
        #[arg(long, default_value = "SI")]
        detector_material: String,
        /// 1D transport geometry. Default matches the historical raytrace-curve
        /// convention (a normal-incidence beam); Spherical4Pi matches an isotropic
        /// point source at the center of a solid shielding sphere (the convention the
        /// 3D adjoint point-detector uses), for apples-to-apples comparisons against
        /// sphere-geometry 3D results.
        #[arg(long, default_value_t = TransportGeometry::StraightAhead)]
        transport_geometry: TransportGeometry,
        /// Heavy-ion (GCR) environment file — OLTARIS BON2020 or CREME96. When
        /// given, the same depth ladder is also transported for every selected
        /// ion species, adding a `heavy_ion` dose column (included in the total)
        /// and `# HI` / `# LET` sections to the SAME curve file, so one action
        /// produces the whole mission's dose-vs-depth and LET-vs-depth.
        #[arg(long)]
        hi_environment: Option<PathBuf>,
        /// Force the heavy-ion environment's format (`oltaris` | `creme96`)
        /// instead of detecting it from the file's content.
        #[arg(long)]
        hi_format: Option<String>,
        /// Comma-separated heavy-ion species to transport (`Fe56,O16,alpha`);
        /// default every species in the file.
        #[arg(long)]
        hi_species: Option<String>,
        /// Heavy-ion tally cut: drop arriving ions below this energy per
        /// nucleon (CREME96-style). See `hi-depth-sweep` for why it is nearly
        /// inert on BON2020.
        #[arg(long, default_value_t = 10.0)]
        hi_min_energy_mev_per_nucleon: f64,
    },
    /// Trace every event of a single primary history for physics debugging.
    ///
    /// Follows one proton/neutron/electron/photon through a homogeneous slab and
    /// writes a detailed log of each continuous step (dE/dx, energy losses) and each
    /// discrete reaction (cross section, products), with analytic cross-checks
    /// (CSDA range vs simulated path, dE/dx vs NIST).
    #[command(name = "debug-trace")]
    DebugTrace {
        /// Primary particle: proton | neutron | electron | photon.
        #[arg(long, default_value = "proton")]
        particle: String,
        /// Primary kinetic energy [MeV].
        #[arg(long)]
        energy: f64,
        /// Slab material (e.g. Al, Si, Fe, W).
        #[arg(long, default_value = "Al")]
        material: String,
        /// Slab thickness [g/cm²]. Default: auto (≈1.5× CSDA range for charged
        /// particles so they stop in the slab; 50 g/cm² for neutron/photon).
        #[arg(long)]
        thickness: Option<f64>,
        /// Config supplying physics tables / cuts / data_dir.
        #[arg(long, default_value = "examples/fwd_transport/oltaris_al_si.toml")]
        config: PathBuf,
        #[arg(long, default_value_t = 1u64)]
        seed: u64,
        /// Output trace file (default: debug/trace_<particle>_<energy>MeV.txt).
        #[arg(long)]
        output: Option<PathBuf>,
    },
    /// Launch single adjoint histories and dump each reverse walk, for
    /// SRTC-vs-Geant4 physics debugging.
    ///
    /// One adjoint electron per history, born at the detector and aimed at the
    /// source through `--shield-mm` of aluminium. Emits one JSON object per
    /// history (`docs/ADJOINT_ELECTRON_SINGLE_TRACK.md` schema) — the same
    /// schema the Geant4 adjoint app writes, so `scripts/adjoint_track_diff.py`
    /// can compare the two walks step for step.
    ///
    /// With `--n` above 1 it also reports population statistics: the score
    /// fraction (how often the reverse walk reaches the source at all), the
    /// detour ratio, and the reverse energy-gain rate. Those are the three
    /// ingredients the track-level diagnosis separates.
    #[cfg(feature = "geometry_3d")]
    #[command(name = "debug-adjoint-track")]
    DebugAdjointTrack {
        /// Kinetic energy the adjoint particle is born with at the detector [MeV].
        #[arg(long, default_value_t = 0.3)]
        seed_energy: f64,
        /// Mono source energy at the source region [MeV]; scoring fires when the
        /// reverse walk reaches that group. Ignored when `--source-lo/--source-hi`
        /// give a band.
        #[arg(long, default_value_t = 1.0)]
        source_energy: f64,
        /// Source band low edge [MeV]. With `--source-hi`, the source region
        /// carries a flat band instead of one line — which is what makes the
        /// score fraction a transport measurement rather than a test of whether
        /// the walk happened to land in one group.
        #[arg(long)]
        source_lo: Option<f64>,
        /// Source band high edge [MeV].
        #[arg(long)]
        source_hi: Option<f64>,
        /// Aluminium shield thickness [mm].
        #[arg(long, default_value_t = 2.0)]
        shield_mm: f64,
        /// Shield material behind the detector [mm]. The plain slab ends at the
        /// detector, so a reverse history that turns around and crosses it is
        /// killed — an artifact of the harness, not the transport, since the
        /// production sphere lets that excursion carry on through material. Give
        /// this to measure the reverse walk without that penalty.
        #[arg(long, default_value_t = 0.0)]
        backing_mm: f64,
        /// Number of independent histories (each gets its own RNG seed).
        #[arg(long, default_value_t = 1)]
        n: usize,
        /// First RNG seed; history k uses `seed + k`.
        #[arg(long, default_value_t = 42u64)]
        seed: u64,
        /// Processed physics library dir.
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
        /// Write JSONL here (default: stdout).
        #[arg(long)]
        output: Option<PathBuf>,
        /// Omit the per-step arrays, keeping only the per-history summary — for
        /// large batches where only the statistics are wanted.
        #[arg(long)]
        summary_only: bool,
    },
    CompareOltaris {
        #[arg(long, default_value = "examples/fwd_transport/oltaris_al_si.toml")]
        config: PathBuf,
        #[arg(long, default_value = "test_spectrums/350x350x53deg_Dose_vs_Depth.csv")]
        depths: PathBuf,
        #[arg(long, default_value = "test_spectrums")]
        spectra_dir: PathBuf,
        #[arg(long, default_value = "tests/comparisons/oltaris/1d")]
        output: PathBuf,
        /// Also run the 3D solid-sphere forward MC at each depth and write its
        /// transported proton spectrum for overlay (requires --features geometry_3d).
        #[arg(long, default_value_t = false)]
        emit_3d: bool,
        /// Processed continuous-energy library dir (3D stopping tables).
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
        /// Processed multigroup library dir (3D coupled cross sections).
        #[arg(long, default_value = "data/processed/jendl-5")]
        mg_data_dir: PathBuf,
        /// Histories for the 3D forward run at each depth (--emit-3d).
        #[arg(long = "histories-3d", default_value_t = 20_000)]
        histories_3d: usize,
    },
    #[command(
        name = "compare-oltaris-slab",
        about = "OLTARIS Al-slab transmitted proton+neutron boundary spectrum vs SRTC 1D forward MC"
    )]
    CompareOltarisSlab {
        /// Directory containing `Al_*mm_slab_all_tables/` OLTARIS cases.
        #[arg(long, default_value = "test_spectrums/OLTARIS/Al_slabs")]
        oltaris_dir: PathBuf,
        /// Deck/TOML defining the AP9 proton source + Al/Si geometry.
        #[arg(long, default_value = "examples/fwd_transport/oltaris_al_si.toml")]
        config: PathBuf,
        #[arg(long, default_value = "tests/comparisons/oltaris_slab")]
        output: PathBuf,
    },
    /// Dump a multi-species heavy-ion environment file as JSON, one entry per
    /// species, optionally with each point's silicon LET.
    ///
    /// Exists so the web viewer can show and filter a heavy-ion environment
    /// without reimplementing either the BON2020 format or — more importantly —
    /// stopping power in TypeScript. `viewer-server` deliberately does not link
    /// srtc-rs (it would drag in the build.rs data pipeline), so it subprocesses
    /// this, the same way it already subprocesses `data build-niel`.
    /// Transport a heavy-ion environment through a depth ladder and write
    /// per-species flux vs depth plus LET vs depth.
    #[command(
        name = "hi-depth-sweep",
        about = "Heavy-ion flux and silicon-LET spectra vs shield depth (1D, deterministic)"
    )]
    HiDepthSweep {
        /// Heavy-ion environment file (OLTARIS BON2020 or CREME96 format).
        #[arg(long)]
        environment: PathBuf,
        /// Force the environment file's format instead of detecting it from
        /// the file's content (`oltaris` | `creme96`).
        #[arg(long)]
        format: Option<String>,
        /// Comma-separated species names to transport (`Fe56,O16,alpha`); default all.
        #[arg(long)]
        species: Option<String>,
        /// Shield material name.
        #[arg(long, default_value = "AL")]
        material: String,
        /// Shield density [g/cm³] for the mm → g/cm² conversion (default: the
        /// density of `--material`).
        #[arg(long)]
        density: Option<f64>,
        /// Comma-separated depths in g/cm² (a leading 0 gives the unshielded environment).
        #[arg(long, default_value = HI_SWEEP_DEFAULT_DEPTHS)]
        depths_g_cm2: String,
        /// Comma-separated depths in mm of the shield material (converted with
        /// `--density`); ignored when `--depths-g-cm2` is given explicitly.
        #[arg(long)]
        depths_mm: Option<String>,
        /// Tally cut: drop arriving particles below this energy per nucleon, in the
        /// spirit of CREME96 excluding ultra-short tracks. NOTE this truncates the
        /// high-LET end of every spectrum, since LET rises as an ion slows.
        #[arg(long, default_value_t = 10.0)]
        min_energy_mev_per_nucleon: f64,
        #[arg(long, default_value = "SI")]
        detector_material: String,
        #[arg(long, default_value_t = 0.01)]
        detector_thickness_cm: f64,
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
        /// Output directory for flux_vs_depth.csv / let_vs_depth.csv /
        /// summary_vs_depth.csv.
        #[arg(long)]
        out: PathBuf,
    },
    /// Export the transport operator itself, so a spectrum can be folded
    /// instead of transported.
    #[command(
        name = "export-kernel",
        about = "Response kernel (proton matrix + heavy-ion transmission table) vs shield depth"
    )]
    ExportKernel {
        /// Proton source spectrum CSV. The matrix is normalised per unit source
        /// flux, so this sets the energy axis and the sampling, not the answer.
        #[arg(long)]
        spectrum_csv: Option<PathBuf>,
        /// Flux unit card value for `--spectrum-csv`.
        #[arg(long, default_value = "PER_DAY_CM2_MEV")]
        unit: String,
        /// Heavy-ion environment file (OLTARIS BON2020 or CREME96).
        #[arg(long)]
        environment: Option<PathBuf>,
        /// Force the heavy-ion file's format instead of detecting it.
        #[arg(long)]
        format: Option<String>,
        /// Comma-separated heavy-ion species; default every species in the file.
        #[arg(long)]
        species: Option<String>,
        #[arg(long, default_value = "AL")]
        material: String,
        /// Comma-separated shield depths in g/cm².
        #[arg(
            long,
            default_value = "0,0.05,0.1,0.2,0.3,0.4,0.5,0.75,1,2,3,4,5,7.5,10,20,30,40,50,75,100"
        )]
        depths_g_cm2: String,
        /// Heavy-ion tally cut: drop arriving ions below this energy per nucleon.
        #[arg(long, default_value_t = 10.0)]
        ion_min_energy_mev_per_nucleon: f64,
        #[arg(long, default_value = "SI")]
        detector_material: String,
        #[arg(long, default_value_t = 0.01)]
        detector_thickness_cm: f64,
        #[arg(long, default_value = "data/processed")]
        data_dir: PathBuf,
        /// Output HDF5 path.
        #[arg(long)]
        out: PathBuf,
    },
    #[command(
        name = "hi-environment",
        about = "Dump a heavy-ion environment file (OLTARIS BON2020 or CREME96) as JSON, with optional silicon LET"
    )]
    HiEnvironment {
        /// BON2020-format boundary/transmitted flux file, or a CREME96 flux table.
        #[arg(long)]
        file: PathBuf,
        /// Force the file's format instead of detecting it (`oltaris` | `creme96`).
        #[arg(long)]
        format: Option<String>,
        /// Also emit LET_Si [keV/µm] per point (needs the physics libraries).
        #[arg(long, default_value_t = false)]
        with_let: bool,
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
    },
    #[command(
        name = "compare-oltaris-hi",
        about = "OLTARIS BON2020 heavy-ion boundary flux vs transmitted flux (1D forward MC)"
    )]
    CompareOltarisHi {
        #[arg(long, default_value = "test_spectrums/oltaris_bon2020_hi/spectrums")]
        spectrum_dir: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
        #[arg(long, default_value = "tests/comparisons/oltaris/hi")]
        output: PathBuf,
        #[arg(long, default_value_t = 0.01)]
        detector_thickness_cm: f64,
        #[arg(long, default_value_t = 0.01)]
        min_energy_mev: f64,
        #[arg(long, default_value_t = TransportGeometry::StraightAhead)]
        transport_geometry: TransportGeometry,
    },
    #[command(
        name = "compare-oltaris-spheres",
        about = "OLTARIS solid-sphere proton dose vs srtc 3D MC adjoint (Fe and W, requires geometry_3d)"
    )]
    CompareOltarisSpheres {
        /// Directory containing Fe or W sphere case subdirectories.
        #[arg(long, default_value = "test_spectrums/OLTARIS/Fe_solid_spheres")]
        oltaris_dir: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        mg_data_dir: PathBuf,
        #[arg(long, default_value_t = 0.01)]
        detector_thickness_cm: f64,
        #[arg(long = "histories", default_value_t = 50_000)]
        n_histories: usize,
        #[arg(long, default_value_t = 1u64)]
        seed: u64,
        #[arg(long, default_value_t = 0)]
        jobs: usize,
        /// Shield material: Fe or W (detected from --oltaris-dir name if not set).
        #[arg(long)]
        material: Option<String>,
        /// Write CSV to this path instead of printing to stdout.
        #[arg(long)]
        csv_out: Option<PathBuf>,
    },
    /// 1D forward secondary-neutron spectrum vs OLTARIS solid-sphere centre flux.
    ///
    /// The 3D multigroup lumps all hadrons into one block, so a separate neutron
    /// spectrum is only available from the continuous-energy 1D forward. Drives the
    /// OLTARIS boundary (AP9) proton fluence through the sphere-radius areal depth of
    /// Fe/W (spherical_4pi) and compares the transmitted neutron dΦ/dE to OLTARIS.
    #[command(name = "compare-oltaris-neutron")]
    CompareOltarisNeutron {
        /// Directory containing Fe or W sphere case subdirectories.
        #[arg(long, default_value = "test_spectrums/OLTARIS/Fe_solid_spheres")]
        oltaris_dir: PathBuf,
        /// Base 1D forward config (physics/transport settings; material+source overridden).
        #[arg(long, default_value = "examples/fwd_transport/oltaris_al_si.toml")]
        config: PathBuf,
        #[arg(long = "histories-per-bin", default_value_t = 20_000u64)]
        histories_per_bin: u64,
        #[arg(long, default_value_t = 1u64)]
        seed: u64,
        #[arg(long, default_value = "tests/comparisons/oltaris/neutron")]
        output: PathBuf,
        /// Shield material: Fe or W (detected from --oltaris-dir name if not set).
        #[arg(long)]
        material: Option<String>,
    },
    /// Thick-target spallation benchmark: SRTC multigroup p→n production vs a PHITS
    /// neutron spectrum for a mono-energetic proton beam on thick Fe/W. Validates
    /// and calibrates the Phase 2/3 p→n source (needs PHITS installed).
    #[command(name = "compare-phits-spallation")]
    ComparePhitsSpallation {
        #[arg(long = "energy-mev", default_value_t = 500.0)]
        energy_mev: f64,
        /// Target material: Fe or W.
        #[arg(long, default_value = "Fe")]
        material: String,
        #[arg(long = "histories", default_value_t = 50_000u64)]
        histories: u64,
        #[arg(long, default_value = "data/processed/jendl-5")]
        mg_data_dir: PathBuf,
        /// PHITS launcher (phits.sh); defaults to the packaged install path.
        #[arg(long)]
        phits_sh: Option<PathBuf>,
        #[arg(long, default_value = "tests/comparisons/phits_spallation")]
        output: PathBuf,
    },
    /// Self-consistency check of the multigroup neutron cross sections: Σ_total →
    /// mean free path, free-flight convergence over many histories, and reaction
    /// branching vs the transfer-matrix ratios.
    #[command(name = "validate-neutron-mfp")]
    ValidateNeutronMfp {
        #[arg(long, default_value = "Fe")]
        material: String,
        #[arg(long = "histories", default_value_t = 1_000_000usize)]
        histories: usize,
        #[arg(long, default_value = "data/processed/jendl-5")]
        mg_data_dir: PathBuf,
        #[arg(long, default_value_t = 1u64)]
        seed: u64,
    },
    /// Multi-detector adjoint dose report (examples/example_result.txt layout): for
    /// every point detector, per-species dose broken down by source spectrum, plus
    /// per-particle spectra. One pure-adjoint full-species pass per (source × detector).
    #[cfg(feature = "geometry_3d")]
    #[command(name = "detector-report")]
    DetectorReport {
        /// mc3d config TOML (geometry_path + xs_path + point detectors).
        #[arg(long)]
        config: PathBuf,
        /// Source: `label:particle:fluence_file[:region]`, repeatable
        /// (e.g. --source "Proton Source1:proton:spectra/p.csv:0").
        #[arg(long = "source", required = true)]
        sources: Vec<String>,
        /// Optional NIEL material for the second (displacement) section (si/gaas/gan/sic/sio2).
        #[arg(long)]
        niel: Option<String>,
        #[arg(long, default_value = "detector_report.txt")]
        output: PathBuf,
        /// Also write the run as JSON (schema `srtc.detector_report/1`): the raw
        /// adjoint score per birth group for every detector and source, with the
        /// group mesh and the response it was born with. This is what the `srtc`
        /// Python package reads.
        #[arg(long)]
        json: Option<PathBuf>,
        /// Transport neutrons in an adjoint run (default: off, unless a source is
        /// a neutron spectrum). Same as `[weight] adjoint_neutrons = true`.
        #[arg(long)]
        adjoint_neutrons: bool,
    },
    #[command(name = "compare-shield2dose")]
    CompareShield2Dose {
        #[arg(long, default_value = "test_spectrums/350x350x53_export")]
        export_dir: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
        #[arg(long, default_value = "tests/comparisons/shield2dose")]
        output: PathBuf,
        #[arg(long, default_value_t = 0.01)]
        detector_thickness_cm: f64,
        #[arg(long, default_value_t = TransportGeometry::Spherical4Pi)]
        transport_geometry: TransportGeometry,
    },
    #[command(
        name = "compare-all",
        about = "Shield2Dose vs. SRTC forward MC (proton + electron)"
    )]
    CompareAll {
        #[arg(long, default_value = "test_spectrums/350x350x53_export")]
        export_dir: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
        #[arg(
            long,
            default_value = "data/processed/jendl-5",
            help = "Directory containing multigroup_coupled.h5"
        )]
        mg_data_dir: PathBuf,
        #[arg(long, default_value = "tests/comparisons/triple")]
        output: PathBuf,
        #[arg(long, default_value_t = 0.01)]
        detector_thickness_cm: f64,
        #[arg(long, default_value_t = TransportGeometry::Spherical4Pi)]
        transport_geometry: TransportGeometry,
    },
    #[command(
        name = "compare-spherical-4pi",
        about = "4π OLTARIS + Shield2Dose vs SRTC 1D Spherical4Pi and 3D Al sphere (requires geometry_3d)"
    )]
    CompareSpherical4Pi {
        #[arg(long, default_value = "test_spectrums/350x350x53_export")]
        shield2dose_export: PathBuf,
        #[arg(long, default_value = "examples/fwd_transport/oltaris_al_si.toml")]
        oltaris_config: PathBuf,
        #[arg(long, default_value = "test_spectrums/350x350x53deg_Dose_vs_Depth.csv")]
        oltaris_depths: PathBuf,
        #[arg(long, default_value = "test_spectrums/oltaris_bon2020_hi/spectrums")]
        oltaris_hi_spectrum_dir: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        mg_data_dir: PathBuf,
        #[arg(long, default_value = "tests/comparisons/spherical_4pi")]
        output: PathBuf,
        #[arg(long, default_value_t = 0.01)]
        detector_thickness_cm: f64,
        #[arg(long = "mc3d-histories", default_value_t = 20_000)]
        mc3d_histories: usize,
        #[arg(long, help = "All Shield2Dose depths (default: 5-point summary)")]
        all_depths: bool,
    },
    #[command(
        name = "compare-transport-modes",
        about = "1D forward MC vs 3D adjoint MC (IRENE 350 km, requires geometry_3d)"
    )]
    CompareTransportModes {
        #[arg(long, default_value = "test_spectrums/350x350x53_export")]
        export_dir: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
        #[arg(
            long,
            default_value = "data/processed/jendl-5",
            help = "Directory containing multigroup_coupled.h5"
        )]
        mg_data_dir: PathBuf,
        #[arg(long, default_value = "tests/comparisons/transport_modes")]
        output: PathBuf,
        #[arg(long, default_value_t = 0.01)]
        detector_thickness_cm: f64,
        #[arg(long, default_value_t = TransportGeometry::Spherical4Pi)]
        transport_geometry: TransportGeometry,
        /// Histories per 3D adjoint MC run (each shield depth; electrons scale up at depth).
        #[arg(long = "mc3d-histories", default_value_t = 20_000)]
        mc3d_histories: usize,
        /// Compare every Shield2Dose depth (24 points); default is a 5-point summary grid.
        #[arg(long)]
        all_depths: bool,
    },
    #[command(
        name = "compare-forward-1d-3d",
        about = "1D Spherical4Pi forward vs 3D forward MC (Si sphere + Al shells, requires geometry_3d)"
    )]
    CompareForward1d3d {
        #[arg(long, default_value = "test_spectrums/350x350x53_export")]
        export_dir: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        mg_data_dir: PathBuf,
        #[arg(long, default_value = "tests/comparisons/forward_1d_3d")]
        output: PathBuf,
        #[arg(long, default_value_t = 0.01)]
        detector_thickness_cm: f64,
        #[arg(long = "mc3d-histories", default_value_t = 20_000)]
        mc3d_histories: usize,
        #[arg(long, help = "All Shield2Dose depths (default: 5-point summary)")]
        all_depths: bool,
        #[arg(
            long,
            help = "Print tables from existing forward_1d_3d_compare.csv in --output (skip MC)"
        )]
        tables_only: bool,
    },
    #[command(
        name = "compare-mono-forward-1d-3d",
        about = "Mono-energetic 1D Spherical4Pi vs 3D solid-Si-sphere forward (requires geometry_3d)"
    )]
    CompareMonoForward1d3d {
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        mg_data_dir: PathBuf,
        #[arg(long, default_value = "tests/comparisons/mono_forward_1d_3d")]
        output: PathBuf,
        #[arg(long, default_value = "proton")]
        particle: String,
        #[arg(long, default_value_t = 100.0)]
        energy_mev: f64,
        #[arg(long, default_value_t = 0.01)]
        detector_thickness_cm: f64,
        #[arg(long = "mc3d-histories", default_value_t = 20_000)]
        mc3d_histories: usize,
        /// Comma-separated Al depths [mm] (default: 0.1,1,10,50,100).
        #[arg(long)]
        depths_mm: Option<String>,
        #[arg(long)]
        phits_sh: Option<PathBuf>,
        /// Skip PHITS void-geometry transport (still writes decks when `--phits-sh` is set).
        #[arg(long)]
        skip_phits: bool,
        /// Skip rustino zero-σ weighting preflight (default: run preflight).
        #[arg(long)]
        skip_rustino_preflight: bool,
    },
    #[command(
        name = "compare-rustino-forward-1d-3d",
        about = "Rustino zero-σ 1D Spherical4Pi vs 3D solid-Si-sphere forward (requires geometry_3d)"
    )]
    CompareRustinoForward1d3d {
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        mg_data_dir: PathBuf,
        #[arg(long, default_value = "tests/comparisons/rustino_forward_1d_3d")]
        output: PathBuf,
        #[arg(long, default_value_t = 100.0)]
        energy_mev: f64,
        #[arg(long, default_value_t = 0.01)]
        detector_thickness_cm: f64,
        #[arg(long = "mc3d-histories", default_value_t = 20_000)]
        mc3d_histories: usize,
        /// Comma-separated Al depths [mm] (default: 0.1,1,10).
        #[arg(long)]
        depths_mm: Option<String>,
        #[arg(long, env = "SRTC_PHITS_BIN", default_value = "phits.sh")]
        phits_sh: PathBuf,
        /// Skip PHITS void-geometry transport runs (still writes decks).
        #[arg(long)]
        skip_phits: bool,
    },
    #[cfg(feature = "geometry_3d")]
    #[command(
        name = "compare-library-selection",
        about = "3D adjoint dose vs depth in Al for protons, electrons, and brem photons across nuclear data libraries (requires geometry_3d)"
    )]
    CompareLibrarySelection {
        #[arg(long, default_value = "test_spectrums/350x350x53_export")]
        export_dir: PathBuf,
        /// Pointwise physics tables directory (NIST stopping; library-independent).
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
        /// Base directory for per-library multigroup HDF5 files.
        /// Each library is built into a subdirectory (jendl-5/, jeff-4.0/, etc.).
        #[arg(long, default_value = "data/processed")]
        processed_base: PathBuf,
        #[arg(long, default_value = "tests/comparisons/library_compare")]
        output: PathBuf,
        /// Histories per energy bin for the 3D adjoint MC (FixedPerBin).
        /// Default 100 gives ~20 000 total particles per depth.
        #[arg(long = "mc3d-histories", default_value_t = 100)]
        mc3d_histories: usize,
        /// Comma-separated Al depths [mm] (default: all Shield2Dose depths).
        #[arg(long)]
        depths_mm: Option<String>,
        /// Comma-separated libraries to compare (default: jendl5,jeff40,endf8,tendl2025,composite).
        /// Options: jendl5, jeff40, tendl2025, endf8, composite.
        #[arg(long)]
        libraries: Option<String>,
    },
    #[cfg(feature = "geometry_3d")]
    #[command(
        name = "compare-step-sphere-dose",
        about = "STEP-imported Al sphere forward dose vs the committed Geant4 solid-sphere reference (requires geometry_3d)"
    )]
    CompareStepSphereDose {
        /// Geant4 reference dose_depth.csv (geant4/sphere_dose/reference/<field>/dose_depth.csv).
        #[arg(long)]
        reference: PathBuf,
        /// IRENE differential-fluence spectrum (energy_MeV  flux).
        #[arg(long)]
        spectrum: PathBuf,
        /// proton | electron.
        #[arg(long, default_value = "proton")]
        particle: String,
        /// Directory of per-depth STEP sphere artifacts (sphere_<mm>mm.geo/geometry.h5).
        #[arg(long)]
        geo_dir: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        mg_data_dir: PathBuf,
        /// Forward MC histories per depth (FixedPerBin stratified).
        #[arg(long = "mc3d-histories", default_value_t = 200_000)]
        histories: usize,
        /// Also run the SRTC 1D Spherical4Pi continuous-energy forward (the
        /// OLTARIS/Shield2Dose-validated anchor) as an extra column. Slower.
        #[arg(long)]
        with_1d: bool,
        /// 1D forward histories per depth (only used with --with-1d).
        #[arg(long, default_value_t = 20_000)]
        histories_1d: u64,
        /// Output comparison CSV.
        #[arg(long)]
        out: PathBuf,
    },
    #[cfg(feature = "geometry_3d")]
    #[command(
        name = "slab-spectrum-dump",
        about = "SRTC 3D forward slab spectra (all species) + Si edep for a mono pencil beam — the SRTC column of the SRTC/Geant4/PHITS slab 3-way (requires geometry_3d)"
    )]
    SlabSpectrumDump {
        /// Mono source energy [MeV].
        #[arg(long)]
        energy_mev: f64,
        /// proton | electron | photon.
        #[arg(long, default_value = "proton")]
        particle: String,
        /// Comma-separated Al slab thicknesses [mm].
        #[arg(long)]
        thicknesses_mm: String,
        /// Histories per depth.
        #[arg(long, default_value_t = 100_000)]
        histories: usize,
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        mg_data_dir: PathBuf,
        /// Output directory: writes spectrum_<mm>mm.csv per depth + dose_depth.csv.
        #[arg(long)]
        out_dir: PathBuf,
    },
    #[command(
        name = "compare-phits",
        about = "PHITS 3.33 forward reference decks vs SRTC mc3d (JENDL-5; requires geometry_3d for SRTC column)"
    )]
    ComparePhits {
        #[arg(long, default_value = "tests/phits_fwd")]
        examples_dir: PathBuf,
        #[arg(long, default_value = "tests/comparisons/phits/compare")]
        output: PathBuf,
        #[arg(long, env = "SRTC_PHITS_BIN", default_value = "phits.sh")]
        phits_sh: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        mg_data_dir: PathBuf,
        #[arg(long, default_value = "test_spectrums/350x350x53_export")]
        export_dir: PathBuf,
        /// Skip PHITS subprocess (read existing `phits_runs/`).
        #[arg(long)]
        skip_phits: bool,
        /// Run SRTC only (no PHITS outputs required; PHITS column is NaN).
        #[arg(long)]
        srtc_only: bool,
        /// Skip SRTC mc3d runs (PHITS-only report).
        #[arg(long)]
        skip_srtc: bool,
        /// Limit to specific case ids from manifest.toml (repeatable).
        #[arg(long = "case")]
        cases: Vec<String>,
        /// Override SRTC history count for cluster cases (default: depth-dependent from PHITS decks).
        #[arg(long = "mc-histories")]
        mc_histories: Option<usize>,
        /// Cap coupled-secondary LIFO stack depth per history (long cluster / EGS runs).
        #[arg(long)]
        max_secondary_stack: Option<usize>,
        /// Write periodic detector HDF5 tally checkpoints during SRTC transport.
        #[arg(long)]
        tally_checkpoint_dir: Option<PathBuf>,
        /// Checkpoint interval in histories (default 5000 when tally dir is set).
        #[arg(long, default_value_t = 5000)]
        tally_checkpoint_interval: usize,
    },
    #[cfg(feature = "geometry_3d")]
    #[command(
        name = "compare-electron-phits-forward",
        about = "5 MeV electron Al thickness sweep: PHITS slab decks vs SRTC mc3d (unlimited coupled secondaries)"
    )]
    CompareElectronPhitsForward {
        #[arg(long, default_value = "tests/phits_fwd")]
        phits_fwd: PathBuf,
        #[arg(long, default_value = "tests/comparisons/electron_phits_forward")]
        output: PathBuf,
        #[arg(long, env = "SRTC_PHITS_BIN", default_value = "phits.sh")]
        phits_sh: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        mg_data_dir: PathBuf,
        #[arg(long, default_value_t = 5.0)]
        energy_mev: f64,
        /// Comma-separated Al thicknesses [mm] (default: 0.1,1,3,10,20,37).
        #[arg(long)]
        thicknesses_mm: Option<String>,
        /// SRTC primary histories per case (default 5000; PHITS maxcas stays higher).
        #[arg(long = "srtc-histories")]
        srtc_histories: Option<usize>,
        #[arg(long)]
        skip_phits: bool,
        #[arg(long)]
        skip_srtc: bool,
    },
    #[cfg(feature = "geometry_3d")]
    #[command(
        name = "compare-sphere-exit-spectrum",
        about = "Isotropic point source in solid sphere: exit spectrum PHITS vs SRTC (+ rustino void gate)"
    )]
    CompareSphereExitSpectrum {
        #[arg(long, default_value = "tests/phits_fwd")]
        phits_fwd: PathBuf,
        #[arg(long, default_value = "tests/comparisons/sphere_exit_spectrum")]
        output: PathBuf,
        #[arg(long, env = "SRTC_PHITS_BIN", default_value = "phits.sh")]
        phits_sh: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        mg_data_dir: PathBuf,
        #[arg(long, default_value_t = 1.0)]
        radius_cm: f64,
        #[arg(long, default_value_t = 5.0)]
        energy_mev: f64,
        #[arg(long, default_value = "electron")]
        particle: String,
        #[arg(long)]
        rustino_void: bool,
        #[arg(long)]
        suite: bool,
        #[arg(
            long,
            help = "Sweep sphere radius for fixed energy/particle (5 MeV e- Al by default)"
        )]
        radius_sweep: bool,
        #[arg(
            long,
            help = "Batch all four species × six radii (24 cases) in one parallel run"
        )]
        species_thickness_sweep: bool,
        #[arg(
            long,
            value_delimiter = ',',
            default_value = "0.1,0.3,0.5,1.0,2.0,5.0",
            help = "Radii [cm] for --radius-sweep"
        )]
        radii_cm: Vec<f64>,
        #[arg(long, default_value_t = 5000)]
        srtc_histories: usize,
        #[arg(long, default_value_t = 5000)]
        phits_maxcas: usize,
        #[arg(long)]
        skip_phits: bool,
        #[arg(long)]
        skip_srtc: bool,
        #[arg(
            long,
            help = "Zero electron→photon brems rows in Al multigroup (diagnostic)"
        )]
        brems_off: bool,
        #[arg(long, default_value = "Al", help = "Sphere material: Al, Fe, W, Si")]
        material: String,
    },
    #[command(
        name = "compare-slab-geometries",
        about = "Shield2Dose finite vs semi-infinite slab references vs SRTC forward MC"
    )]
    CompareSlabGeometries {
        #[arg(
            long,
            help = "IRENE export with `# Shielding geometry: FiniteSlab` (auto-discovered under search-base when omitted)"
        )]
        finite_export_dir: Option<PathBuf>,
        #[arg(
            long,
            help = "IRENE export with `# Shielding geometry: SemiInfiniteSlab` (auto-discovered under search-base when omitted)"
        )]
        infinite_export_dir: Option<PathBuf>,
        #[arg(long, default_value = "test_spectrums")]
        search_base: PathBuf,
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
        #[arg(
            long,
            help = "Optional multigroup data dir (enables adjoint column in output)"
        )]
        mg_data_dir: Option<PathBuf>,
        #[arg(long, default_value = "tests/comparisons/slab_geometries")]
        output: PathBuf,
        #[arg(
            long,
            help = "Rewrite slab_compare.md from existing slab_compare.csv in --output (skip MC)"
        )]
        markdown_only: bool,
        #[arg(long, default_value_t = 0.01)]
        detector_thickness_cm: f64,
    },
    /// Fold a transported proton/electron spectrum with a NIEL curve to get the
    /// displacement-damage dose (DDD) for a semiconductor. Reads a spectrum CSV
    /// written by a run (`shield_depth_g_cm2,particle,bin_low_MeV,bin_high_MeV,weighted_counts`).
    #[command(name = "displacement-damage")]
    DisplacementDamage {
        /// Transported spectrum CSV (from a run's `*_spectrum.csv`).
        #[arg(long)]
        spectrum: PathBuf,
        /// Target semiconductor: si, gaas, ge, gan.
        #[arg(long, default_value = "si")]
        material: String,
        /// Override the built-in proton NIEL curve with a CSV
        /// (`energy_MeV,niel_MeV_cm2_per_g`; e.g. an SR-NIEL export).
        #[arg(long)]
        niel_csv: Option<PathBuf>,
        /// Override the built-in electron NIEL curve with a CSV.
        #[arg(long)]
        niel_electron_csv: Option<PathBuf>,
        /// Optional output CSV for the DDD breakdown (default: stdout only).
        #[arg(short = 'o', long)]
        output: Option<PathBuf>,
    },
    Data {
        #[command(subcommand)]
        command: DataCommand,
    },
    /// Describe this build as JSON: version, commit, compiled features, output
    /// schemas, and the material catalogue with every name it resolves. With
    /// `--data-dir`, also which materials that physics library holds. Scripts
    /// (the `srtc` Python package) read this instead of guessing.
    #[command(name = "info")]
    Info {
        /// Physics library to report on (e.g. `data/processed/jendl-5`).
        #[arg(long)]
        data_dir: Option<PathBuf>,
        /// Leave out the material catalogue (version check only).
        #[arg(long)]
        no_materials: bool,
    },
    /// Stay running and keep the physics libraries loaded between commands.
    /// Reads one JSON request per line on standard input,
    /// `{"args": [...], "cwd": "...", "stdout": "<file>", "stderr": "<file>"}`,
    /// runs `srtc <args>` as a separate invocation would, and answers each with
    /// one line, `{"returncode": N}`. For scripts that make many runs (the
    /// `srtc` Python package's `Engine(keep_loaded=True)`); `docs/user-manual.md`.
    #[command(name = "worker")]
    Worker,
    /// Solid-angle ray-trace dose estimate from a tabulated dose-depth curve.
    #[command(name = "raytrace")]
    Raytrace {
        /// Input deck with a `RAYTRACE` card (or `TRANSPORT METHOD=RAYTRACE`).
        #[arg(short = 'i', long = "input")]
        input: PathBuf,
        /// Output CSV path (default: stdout).
        #[arg(short = 'o', long = "output")]
        output: Option<PathBuf>,
    },
    /// 3D Monte Carlo transport (forward/adjoint/Workflow B) on a CSG geometry.
    /// Optionally writes debug particle tracks (`tracks.json`) and a tally
    /// (`tally.json`) for the web viewer.
    #[cfg(feature = "geometry_3d")]
    Mc3d {
        /// Transport config TOML (see `transport_config.toml`).
        #[arg(long, default_value = "transport_config.toml")]
        config: PathBuf,
        /// Write a viewer `tracks.json` here (enables track recording).
        #[arg(long)]
        track_output: Option<PathBuf>,
        /// Write a viewer `tally.json` here (defaults next to tracks).
        #[arg(long)]
        tally_output: Option<PathBuf>,
        /// Directory for mesh-tally VTK ImageData (`<name>.vti`) files.
        /// Defaults alongside `--tally-output`.
        #[arg(long)]
        vtk_dir: Option<PathBuf>,
        /// Enable debug track recording (implied by `--track-output`).
        #[arg(long)]
        debug: bool,
        /// Cap on the number of recorded tracks for debug output.
        #[arg(long, default_value_t = 2000)]
        max_tracks: usize,
        /// Forward runs: trace this many primary histories in full (the primary
        /// and every secondary it spawns). Without it, tracks are sampled by a
        /// per-species quota, which truncates cascades mid-history.
        #[arg(long)]
        trace_histories: Option<usize>,
        /// Override the number of histories from the config.
        #[arg(long = "mc-histories")]
        histories: Option<usize>,
        /// Cap coupled-secondary LIFO stack depth per history.
        #[arg(long)]
        max_secondary_stack: Option<usize>,
        /// Write periodic detector HDF5 tally checkpoints during transport.
        #[arg(long)]
        tally_checkpoint_dir: Option<PathBuf>,
        /// Checkpoint interval in histories (default 5000 when tally dir is set).
        #[arg(long, default_value_t = 5000)]
        tally_checkpoint_interval: usize,
        /// Transport neutrons in an adjoint run (default: off, unless a source is
        /// a neutron spectrum). Same as `[weight] adjoint_neutrons = true`.
        #[arg(long)]
        adjoint_neutrons: bool,
    },
    /// Run several 3D configs in one process. Each folder holds a `config.toml`
    /// and gets its own `tally.json`, the same as `srtc mc3d` run inside it; runs
    /// that share a geometry and a physics library read them once.
    #[cfg(feature = "geometry_3d")]
    #[command(name = "mc3d-batch")]
    Mc3dBatch {
        /// Run folders, in order.
        #[arg(required = true)]
        run_dirs: Vec<PathBuf>,
        /// Also write each run's particle tracks to `tracks.json` in its folder.
        #[arg(long)]
        tracks: bool,
        /// Cap on the number of recorded tracks per run.
        #[arg(long, default_value_t = 2000)]
        max_tracks: usize,
    },
}

#[derive(Debug, Subcommand)]
enum DataCommand {
    #[command(about = "fetch enabled manifest sources")]
    Fetch {
        #[arg(long, default_value = "data/manifests/default.toml")]
        manifest: PathBuf,
    },
    Process {
        #[arg(long, default_value = "data/manifests/default.toml")]
        manifest: PathBuf,
        #[arg(long)]
        out: Option<PathBuf>,
    },
    #[command(
        name = "process-run",
        about = "Build evaluated pointwise HDF5 for run materials from a nuclear data library"
    )]
    RunLibrary {
        #[arg(long, value_delimiter = ',', default_value = "Al,Si")]
        materials: Vec<String>,
        #[arg(long, default_value = "data/processed/jendl-5")]
        out: PathBuf,
        /// Nuclear data library to use.
        /// Options: jendl5, jeff40, tendl2025, endf8, composite.
        /// composite cascades JENDL-5 → JEFF-4.0 → ENDF-B-VIII.1 → TENDL-2025,
        /// using the first library that has data for each nuclide.
        /// Default: the library `--out` was built from, else jendl5.
        #[arg(long)]
        library: Option<String>,
        /// Charged particles only: build without the neutron sublibrary
        /// (`fetch_physics_data.sh` default). Neutrons made by proton reactions
        /// are not transported and their dose is not counted; neutron sources
        /// are refused. Default: what `--out` was built as, else with neutrons.
        #[arg(long)]
        charged_only: bool,
        /// Write ONLY the listed materials. By default the materials already in
        /// `<out>/run_materials.txt` are rebuilt alongside them: the pointwise
        /// files are rewritten wholesale, so without the union "add one material"
        /// silently dropped every other one from the library.
        #[arg(long)]
        replace: bool,
    },
    /// Build BOTH layers for the listed materials, adding them to `--out`:
    /// `process-run` (pointwise, 1D) then `build-multigroup` (3D forward and
    /// adjoint), each merging with what the library already holds. One command so
    /// the viewer can offer "build this material" as a single job.
    #[command(
        name = "build-material",
        about = "Add materials to both library layers (process-run + build-multigroup, merging)"
    )]
    BuildMaterial {
        #[arg(long, value_delimiter = ',')]
        materials: Vec<String>,
        #[arg(long, default_value = "data/processed/jendl-5")]
        out: PathBuf,
        /// Default: the library `--out` was built from, else jendl5.
        #[arg(long)]
        library: Option<String>,
        /// Charged particles only: build without the neutron sublibrary
        /// (`fetch_physics_data.sh` default). Neutrons made by proton reactions
        /// are not transported and their dose is not counted; neutron sources
        /// are refused. Default: what `--out` was built as, else with neutrons.
        #[arg(long)]
        charged_only: bool,
    },
    /// Make sure the raw evaluations are on this machine
    /// (`scripts/fetch_evaluations.py`, from each evaluator's own server,
    /// checksum-verified; a no-op when they already are), then
    /// `build-material`. The one `srtc` command that goes online, and only
    /// when asked: a transport run never does.
    #[command(
        name = "add-material",
        about = "Download the raw data a material needs and add it to both library layers"
    )]
    AddMaterial {
        /// Compendium names, slugs or ids, comma separated (e.g. `Kapton,Titanium`).
        #[arg(long, value_delimiter = ',', required = true)]
        materials: Vec<String>,
        #[arg(long, default_value = "data/processed/jendl-5")]
        out: PathBuf,
        /// Default: the library `--out` was built from, else jendl5.
        #[arg(long)]
        library: Option<String>,
        /// Charged particles only: build without the neutron sublibrary
        /// (`fetch_physics_data.sh` default). Neutrons made by proton reactions
        /// are not transported and their dose is not counted; neutron sources
        /// are refused. Default: what `--out` was built as, else with neutrons.
        #[arg(long)]
        charged_only: bool,
        /// Folder holding browser downloads of JENDL-5 (default ~/Downloads).
        #[arg(long)]
        from_dir: Option<PathBuf>,
        /// Fetch the raw data and stop, without building.
        #[arg(long)]
        fetch_only: bool,
    },
    #[command(
        name = "build-multigroup",
        about = "Build coupled multigroup forward+adjoint matrices (multigroup_coupled.h5)"
    )]
    BuildMultigroup {
        #[arg(long, value_delimiter = ',', default_value = "Al,Si")]
        materials: Vec<String>,
        #[arg(long, default_value = "data/processed/jendl-5")]
        out: PathBuf,
        #[arg(long, default_value_t = 200)]
        n_groups_e: usize,
        #[arg(long, default_value_t = 200)]
        n_groups_g: usize,
        #[arg(long, default_value_t = 100)]
        n_groups_hadron: usize,
        /// Electron group energy range [MeV].
        #[arg(long, default_value_t = 1.0e-3)]
        e_min_e: f64,
        #[arg(long, default_value_t = 100.0)]
        e_max_e: f64,
        /// Photon group energy range [MeV].
        #[arg(long, default_value_t = 1.0e-3)]
        e_min_g: f64,
        #[arg(long, default_value_t = 100.0)]
        e_max_g: f64,
        /// Hadron group energy range [MeV].
        #[arg(long, default_value_t = 1.0e-3)]
        e_min_h: f64,
        #[arg(long, default_value_t = 2000.0)]
        e_max_h: f64,
        #[arg(long, default_value_t = 3)]
        l_max: usize,
        /// Nuclear data library to use.
        /// Options: jendl5, jeff40, tendl2025, endf8, composite.
        /// composite cascades JENDL-5 → JEFF-4.0 → ENDF-B-VIII.1 → TENDL-2025,
        /// using the first library that has data for each nuclide.
        /// Default: the library `--out` was built from, else jendl5.
        #[arg(long)]
        library: Option<String>,
        /// Charged particles only: build without the neutron sublibrary
        /// (`fetch_physics_data.sh` default). Neutrons made by proton reactions
        /// are not transported and their dose is not counted; neutron sources
        /// are refused. Default: what `--out` was built as, else with neutrons.
        #[arg(long)]
        charged_only: bool,
        /// Keep the materials already present in the output HDF5 (with a
        /// compatible group mesh) instead of overwriting the file with only the
        /// requested set. This is the default; the flag is kept so existing
        /// scripts that pass it explicitly keep working.
        ///
        /// It did not used to be the default, and that cost a real library: a
        /// `--materials Al,Si,Fe,W` rebuild silently took a 47-material file
        /// down to 4, because `run_materials.txt` tracks only the *pointwise*
        /// material set and nothing warned that the other 43 were about to go.
        /// The stale-stamp recovery path (rebuild every material the stamp has
        /// disowned, below) also lives inside the merge branch, so the safe
        /// behaviour was the one you had to know to ask for.
        #[arg(long, default_value_t = true)]
        merge: bool,
        /// Overwrite the output HDF5 with ONLY the requested materials,
        /// discarding every other material already in it. Destructive.
        #[arg(long, default_value_t = false)]
        no_merge: bool,
    },
    #[command(
        name = "build-niel",
        about = "Compute displacement-damage NIEL curves (Coulomb + ENDF nuclear term) for DDD semiconductors or compendium materials"
    )]
    BuildNiel {
        /// Comma-separated DDD semiconductor names (si, gaas, ge, gan, sic,
        /// sio2: their stoichiometry) or compendium material names/slugs (any
        /// material, including runtime user materials via SRTC_USER_MATERIALS_DIR).
        #[arg(long, value_delimiter = ',', default_value = "silicon")]
        materials: Vec<String>,
        /// Output directory for `<slug>_proton.csv` / `<slug>_electron.csv`.
        #[arg(long, default_value = "data/niel")]
        out: PathBuf,
        /// Instead of material curves, write the per-element proton
        /// nuclear-inelastic NIEL table (Z = 1–92, every element with a proton
        /// evaluation) to this path. It is what lets a host without the raw
        /// ENDF store compute the full proton curve of any material; the
        /// shipped copy is `data/niel/proton_nuclear_elements.csv`.
        #[arg(long)]
        element_table: Option<PathBuf>,
        /// Likewise for neutrons, all reactions; ships as
        /// `data/niel/neutron_elements.csv`.
        #[arg(long)]
        neutron_table: Option<PathBuf>,
    },
    #[command(
        name = "status",
        about = "Report a physics library's per-layer provenance, and whether this binary can rebuild it, as JSON"
    )]
    Status {
        /// Physics library directory to inspect.
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
    },
    #[command(
        name = "coverage",
        about = "Report, as JSON, which of the given materials a physics library cannot run, and whether this binary can build them"
    )]
    Coverage {
        /// Compendium or user material names, slugs or ids, comma separated.
        #[arg(long, value_delimiter = ',', required = true)]
        materials: Vec<String>,
        #[arg(long, default_value = "data/processed/jendl-5")]
        data_dir: PathBuf,
        /// Only the layer the 1D engine and the ray trace read; the 3D engines
        /// read both.
        #[arg(long)]
        pointwise_only: bool,
    },
    #[command(
        name = "xs-provenance",
        about = "Report which nuclide evaluation backs each material, per particle"
    )]
    XsProvenance {
        /// Compendium material names/slugs. Empty means every material.
        #[arg(long, value_delimiter = ',')]
        materials: Vec<String>,
        /// CSV output path. Omit to print the summary only.
        #[arg(long)]
        out: Option<PathBuf>,
        /// Nuclear data library selection.
        /// Options: jendl5, jeff40, tendl2025, endf8, composite.
        #[arg(long, default_value = "jendl5")]
        library: String,
    },
    #[command(
        name = "endf-files",
        about = "List, as JSON, the raw evaluation files a library build reads for each element"
    )]
    EndfFiles {
        /// Elements by atomic number or symbol (e.g. `7,Fe,82`). Empty means
        /// every element with a tabulated natural composition.
        #[arg(long, value_delimiter = ',')]
        elements: Vec<String>,
        /// Nuclear data library selection (sets the fallback cascade).
        /// Options: jendl5, jeff40, tendl2025, endf8, composite.
        #[arg(long, default_value = "jendl5")]
        library: String,
    },
    Inspect {
        #[arg(long, default_value = "data/processed")]
        data_dir: PathBuf,
        #[arg(long)]
        particle: ParticleKind,
        #[arg(long)]
        material: MaterialKind,
    },
}

#[derive(Debug, Clone)]
struct RunOutputPaths {
    dir: PathBuf,
    summary: PathBuf,
    dose_csv: PathBuf,
    spectrum_csv: PathBuf,
    ddd_csv: PathBuf,
    multipliers_csv: PathBuf,
}

#[derive(Debug, Clone)]
struct RunOptions {
    input: PathBuf,
    output: Option<PathBuf>,
    histories_per_bin: u64,
    seed: u64,
    depth_g_cm2: f64,
    spectrum_csv: Option<PathBuf>,
    legacy_spectrum_output: Option<PathBuf>,
    echo_csv_to_stdout: bool,
    debug: bool,
    sampling: Option<HistorySamplingMode>,
    /// Transport even if the physics library this build reads has been disowned.
    allow_stale_data: bool,
}

struct DoseDepthCurveOptions {
    spectrum_csv: Vec<PathBuf>,
    particle: Vec<String>,
    material: String,
    density: Option<f64>,
    data_dir: PathBuf,
    depths_mm: String,
    depths_g_cm2: Option<String>,
    unit: String,
    out: PathBuf,
    spectra: bool,
    damage_material: Option<String>,
    damage_thickness_um: f64,
    niel_proton_csv: Option<PathBuf>,
    niel_electron_csv: Option<PathBuf>,
    rate: bool,
    histories_per_bin: u64,
    seed: u64,
    detector_material: String,
    transport_geometry: TransportGeometry,
    hi_environment: Option<PathBuf>,
    hi_format: Option<String>,
    hi_species: Option<String>,
    hi_min_energy_mev_per_nucleon: f64,
}

/// Sweep 1D forward dose vs shield depth for one or more (particle, spectrum)
/// sources and write a raytrace-format dose-depth curve
/// (`depth (mm <material>), dose (rad/day)`). Per-depth doses are summed across
/// sources, so trapped protons + electrons + solar protons combine into one
/// mission curve.
fn dose_depth_curve(opts: DoseDepthCurveOptions) -> Result<()> {
    let density = shield_density(&opts.material, opts.density)?;
    if opts.spectrum_csv.is_empty() {
        anyhow::bail!("dose-depth-curve needs at least one --spectrum-csv");
    }
    if opts.spectrum_csv.len() != opts.particle.len() {
        anyhow::bail!(
            "each --spectrum-csv needs a matching --particle ({} spectra vs {} particles)",
            opts.spectrum_csv.len(),
            opts.particle.len()
        );
    }

    // Depth sweep as (mm, g/cm²) pairs. --depths-g-cm2 overrides --depths-mm.
    let depth_points: Vec<(f64, f64)> = if let Some(g) = opts.depths_g_cm2.as_deref() {
        parse_depth_list(g)?
            .into_iter()
            .map(|g| (g / density * 10.0, g))
            .collect()
    } else {
        parse_depth_list(&opts.depths_mm)?
            .into_iter()
            .map(|mm| (mm, mm / 10.0 * density))
            .collect()
    };
    if depth_points.is_empty() {
        anyhow::bail!("dose-depth-curve needs at least one depth");
    }

    let data_abs = opts
        .data_dir
        .canonicalize()
        .with_context(|| format!("data dir not found: {}", opts.data_dir.display()))?;
    let mat = opts.material.to_ascii_uppercase();

    let damage = DamagePart::resolve(&opts, &data_abs)?;
    // Neutrons come last in `DamagePart::PARTICLES`: no column where the library
    // has no data for them, because a zero would read as "no damage".
    let neutron_data = !srtc_data::library_omits_neutrons(&data_abs);
    let damage_columns = DamagePart::PARTICLES.len() - usize::from(!neutron_data);
    let need_spectrum_tally = opts.spectra || damage.is_some();

    // Build one forward engine per source (reused across all depths). Secondary
    // spectra are tallied per input: proton→neutron, electron→photon.
    let mut engines: Vec<(String, TransportEngine, HistorySamplingMode)> =
        Vec::with_capacity(opts.spectrum_csv.len());
    for (csv, particle) in opts.spectrum_csv.iter().zip(opts.particle.iter()) {
        let spectrum_abs = csv
            .canonicalize()
            .with_context(|| format!("spectrum CSV not found: {}", csv.display()))?;
        let deck = dose_depth_deck(
            &particle.to_uppercase(),
            &mat,
            &spectrum_abs.display().to_string(),
            &opts.unit,
            &data_abs.display().to_string(),
            &opts.detector_material,
            opts.transport_geometry,
        );
        let mut config = parse_novice_deck(&deck)
            .with_context(|| format!("assembling forward deck for {particle}"))?;
        if need_spectrum_tally {
            config.transport.extra_spectrum_tally_particles = secondary_tally_particles(particle);
        }
        let sampling = config.transport.sampling;
        build_missing_if_asked(
            &data_abs,
            &collect_run_material_ids(&config)?,
            &[provenance::DataLayer::Pointwise],
        )?;
        let engine = TransportEngine::new(config)
            .with_context(|| format!("building forward engine for {particle}"))?;
        engines.push((particle.clone(), engine, sampling));
    }

    eprintln!(
        "srtc dose-depth-curve: {} source(s) [{}], {} depths in {mat}, {} histories/bin{}",
        engines.len(),
        opts.particle.join("+"),
        depth_points.len(),
        opts.histories_per_bin,
        if opts.spectra {
            " (+spectra vs depth)"
        } else {
            ""
        }
    );

    // Canonical depositing-particle order — proton/electron primaries plus
    // the secondaries their nuclear/radiative interactions produce (neutron
    // from proton spallation/capture, photon from electron bremsstrahlung),
    // so e.g. a proton-only mission still breaks its dose into proton +
    // neutron contributions rather than lumping everything under "proton".
    const PARTICLE_ORDER: [ParticleKind; 4] = [
        ParticleKind::Proton,
        ParticleKind::Neutron,
        ParticleKind::Electron,
        ParticleKind::Photon,
    ];

    struct DepthRow {
        mm: f64,
        total: f64,
        per_particle: std::collections::BTreeMap<&'static str, f64>,
        /// Heavy-ion (GCR) dose at this depth [rad/day], summed over the
        /// transported species. `None` when no `--hi-environment` was given.
        heavy_ion: Option<f64>,
        /// Displacement-damage dose [MeV/g] by [`DamagePart::PARTICLES`].
        damage: Option<[f64; 3]>,
    }
    let mut rows: Vec<DepthRow> = Vec::with_capacity(depth_points.len());
    // (depth_g_cm2, particle, bin_low_MeV, bin_high_MeV, differential fluence) —
    // only collected when `opts.spectra`, appended as a second section below.
    let mut spectra_rows: Vec<(f64, &'static str, f64, f64, f64)> = Vec::new();

    for &(mm, depth_g_cm2) in &depth_points {
        let mut total = 0.0;
        let mut per_particle: std::collections::BTreeMap<&'static str, f64> =
            std::collections::BTreeMap::new();
        // particle → summed (bin_low, bin_high, weighted_counts) across sources.
        let mut spec_acc: std::collections::BTreeMap<&'static str, Vec<(f64, f64, f64)>> =
            std::collections::BTreeMap::new();
        let mut depth_damage = damage.as_ref().map(|_| [0.0; 3]);
        for (particle, engine, sampling) in &engines {
            let result = engine.run(RunRequest {
                shield_depth_g_cm2: depth_g_cm2,
                history_count: opts.histories_per_bin,
                sampling: *sampling,
                seed: opts.seed,
                debug: false,
            })?;
            total += result.dose_rad_day;
            // Break this source's dose down by the particle kind that actually
            // deposited it (proton/neutron/electron/photon), not just its own
            // primary species — this is what surfaces e.g. neutron dose from a
            // proton source's nuclear reactions as its own curve.
            for row in &result.dose_rows {
                let Some(kind) = row.particle else { continue };
                let Some(name) = particle_file_name(Some(kind)) else {
                    continue;
                };
                *per_particle.entry(name).or_insert(0.0) += row.dose_rad;
            }
            if engines.len() > 1 {
                eprintln!(
                    "  {mm:>7.2} mm  {particle:>8}  {:.4e} rad/day",
                    result.dose_rad_day
                );
            }
            if let (Some(part), Some(sum)) = (&damage, depth_damage.as_mut()) {
                let d = part.dose(&result.spectrum_rows);
                for (s, (kind, _)) in sum.iter_mut().zip(DamagePart::PARTICLES) {
                    *s += d.particle_ddd(kind);
                }
            }
            if need_spectrum_tally {
                // This source contributes only its designated outputs
                // (proton→proton+neutron, electron→electron+photon), so a mission
                // of several sources keeps each particle field from its origin.
                let outputs = source_particle_outputs(particle);
                for row in &result.spectrum_rows {
                    if row.hi_secondary {
                        continue;
                    }
                    let Some(name) = particle_file_name(row.particle) else {
                        continue;
                    };
                    if !outputs.contains(&name) {
                        continue;
                    }
                    let bins = spec_acc.entry(name).or_default();
                    if let Some(slot) = bins.iter_mut().find(|(lo, hi, _)| {
                        (*lo - row.bin_low_mev).abs() < 1e-9
                            && (*hi - row.bin_high_mev).abs() < 1e-9
                    }) {
                        slot.2 += row.weighted_counts;
                    } else {
                        bins.push((row.bin_low_mev, row.bin_high_mev, row.weighted_counts));
                    }
                }
            }
        }
        eprintln!("  {mm:>7.2} mm  ({depth_g_cm2:.3} g/cm²)  total {total:.4e} rad/day");

        if opts.spectra {
            for (name, mut bins) in spec_acc {
                bins.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
                for (lo, hi, counts) in bins {
                    let width = (hi - lo).max(1e-12);
                    // Differential fluence dN/dE for downstream plotting/interpolation.
                    spectra_rows.push((depth_g_cm2, name, lo, hi, counts / width));
                }
            }
        }

        rows.push(DepthRow {
            mm,
            total,
            per_particle,
            heavy_ion: None,
            damage: depth_damage,
        });
    }

    // Heavy-ion (GCR) leg of the same mission, on the SAME depth ladder.
    //
    // Ions used to be a separate `hi-depth-sweep` invocation writing its own
    // directory of CSVs, which meant the curve a raytrace actually reads carried
    // no ion dose at all — a GCR contribution silently missing from every
    // curve-mode result. Folding it in here is what makes "generate the mission
    // curve" produce one file with everything in it: ion dose per depth (below,
    // as its own column inside the total), per-species integral flux and dose
    // (`# HI`), and the silicon LET spectrum per depth (`# LET`).
    let hi_sweep = match opts.hi_environment.as_deref() {
        Some(env) => {
            let shield: MaterialKind = mat.parse().map_err(|_| {
                anyhow::anyhow!(
                    "--hi-environment needs a shield material the ion transport knows \
                     (got {mat:?}); heavy ions are transported by the deterministic \
                     stopping-power engine, which uses the element/compound table"
                )
            })?;
            let detector: MaterialKind = opts.detector_material.parse().map_err(|_| {
                anyhow::anyhow!("invalid detector material {:?}", opts.detector_material)
            })?;
            let tables =
                PhysicsTables::load_for(&data_abs, &[shield, detector]).with_context(|| {
                    format!(
                        "loading physics tables from {} (heavy-ion leg)",
                        data_abs.display()
                    )
                })?;
            let sweep = srtc_rs::raytrace::compute_hi_depth(
                &tables,
                &srtc_rs::raytrace::HiDepthOptions {
                    environment: env.to_path_buf(),
                    format: parse_hi_format(opts.hi_format.as_deref())?,
                    species: parse_species_list(opts.hi_species.as_deref()),
                    material: shield,
                    depths_g_cm2: depth_points.iter().map(|(_, g)| *g).collect(),
                    min_energy_mev_per_nucleon: opts.hi_min_energy_mev_per_nucleon,
                    detector_material: detector,
                    // Matches DETECTOR THICKNESS_CM in `dose_depth_deck`, so the
                    // ion dose is scored in the same detector as the rest.
                    detector_thickness_cm: 0.01,
                },
            )?;
            eprintln!(
                "  + heavy ions: {} species, {} ({})",
                sweep.species_names.len(),
                sweep.format.as_str(),
                sweep.flux_note
            );
            for point in &sweep.points {
                eprintln!(
                    "  {:>7.3} g/cm²  heavy-ion {:.4e} rad/day",
                    point.depth_g_cm2,
                    point.total_dose_rad_day()
                );
            }
            Some(sweep)
        }
        None => None,
    };
    // A heavy-ion environment is ALWAYS a rate (both readers normalize to a
    // per-day flux), so its dose can only join the total when the light-species
    // sources are rates too. Against a fluence source — already time-integrated,
    // with no mission duration anywhere in this calculation — summing the two
    // would produce a number that is neither a rate nor a total. The column is
    // still written, honestly labelled rad/day, just left out of the sum.
    let hi_in_total = opts.rate;
    if let Some(sweep) = &hi_sweep {
        // Same ladder, same order — `compute_hi_depth` was handed exactly the
        // depths built above, so a mismatch here is a bug, not a data case.
        anyhow::ensure!(
            sweep.points.len() == rows.len(),
            "heavy-ion sweep returned {} depths for a {}-depth curve",
            sweep.points.len(),
            rows.len()
        );
        if !hi_in_total {
            eprintln!(
                "  ! heavy-ion dose is a rate (rad/day) but the source spectra are a fluence \
                 (--rate false): the heavy_ion column is reported separately and NOT added to \
                 the total, which would otherwise mix a rate with a one-shot exposure"
            );
        }
        for (row, point) in rows.iter_mut().zip(&sweep.points) {
            let dose = point.total_dose_rad_day();
            row.heavy_ion = Some(dose);
            if hi_in_total {
                row.total += dose;
            }
        }
    }

    if let Some(parent) = opts.out.parent() {
        fs::create_dir_all(parent).ok();
    }
    let mat_label = title_case(&mat);
    // Only break out particle columns that actually deposit dose anywhere in
    // the curve (e.g. an electron-only mission with no HI/proton source never
    // shows an all-zero proton column); a single-particle curve with no
    // secondaries collapses to just the total, keeping the plain two-column
    // format `dose_depth_curve`'s existing readers expect.
    let particle_types: Vec<&'static str> = PARTICLE_ORDER
        .iter()
        .filter_map(|k| particle_file_name(Some(*k)))
        .filter(|name| {
            rows.iter()
                .any(|r| r.per_particle.get(name).copied().unwrap_or(0.0) > 0.0)
        })
        .collect();
    let show_particles = particle_types.len() > 1;
    // "rad/day" only for a genuine rate (flux) source; an already-integrated
    // (fluence) source's dose is a one-shot total — "rad", not a daily rate.
    let dose_unit = if opts.rate { "rad/day" } else { "rad" };
    let niel_unit_suffix = if opts.rate { "/day" } else { "" };

    let mut csv = String::new();
    csv.push_str(&format!("depth (mm {mat_label}), dose ({dose_unit})"));
    if show_particles {
        for p in &particle_types {
            csv.push_str(&format!(", {p} ({dose_unit})"));
        }
    }
    // Ions are their own column but ARE part of the total above, so a raytrace
    // that folds this curve gets the GCR contribution without doing anything
    // extra — that is the point of generating them together.
    if hi_sweep.is_some() {
        // Always rad/day, whatever the light sources' basis is (see hi_in_total).
        csv.push_str(", heavy_ion (rad/day)");
        if !hi_in_total {
            csv.push_str(" [not in total]");
        }
    }
    if damage.is_some() {
        let names = DamagePart::PARTICLES.map(|(_, name)| name);
        for p in names[..damage_columns].iter().chain(&["total"]) {
            csv.push_str(&format!(", niel_{p} (MeV/g{niel_unit_suffix})"));
        }
    }
    csv.push('\n');
    for row in &rows {
        csv.push_str(&format!("{},{:.6e}", row.mm, row.total));
        if show_particles {
            for p in &particle_types {
                csv.push_str(&format!(
                    ",{:.6e}",
                    row.per_particle.get(p).copied().unwrap_or(0.0)
                ));
            }
        }
        if let Some(v) = row.heavy_ion {
            csv.push_str(&format!(",{v:.6e}"));
        }
        if let Some(d) = row.damage {
            // The total is of the columns shown: without neutron data the engine
            // still makes some neutrons, from no data worth reporting.
            let shown = &d[..damage_columns];
            for v in shown.iter().chain(&[shown.iter().sum()]) {
                csv.push_str(&format!(",{v:.6e}"));
            }
        }
        csv.push('\n');
    }

    // Spectrum-vs-depth (SEE/charging) appended as a second section in the SAME
    // file, rather than a directory of small per-(depth, particle) files —
    // `depth (mm ...)` above marks the main table; a blank line + `# SPECTRA`
    // marks where this section starts.
    let hi_spectra = opts.spectra
        && hi_sweep.as_ref().is_some_and(|s| {
            s.points
                .iter()
                .any(|p| p.species.iter().any(|sp| !sp.bins.is_empty()))
        });
    if opts.spectra && (!spectra_rows.is_empty() || hi_spectra) {
        csv.push('\n');
        csv.push_str("# SPECTRA depth_g_cm2,particle,bin_low_MeV,bin_high_MeV,fluence\n");
        for (depth_g_cm2, particle, lo, hi, fluence) in &spectra_rows {
            csv.push_str(&format!(
                "{depth_g_cm2:.6},{particle},{lo:.6e},{hi:.6e},{fluence:.6e}\n"
            ));
        }
        // Heavy ions join the same section, one `particle` per ion species — so
        // the curve viewer's per-depth spectrum picker and the raytrace's
        // spectrum-vs-depth reader see them the same way they see
        // proton/electron, with no second file format to teach either one.
        //
        // The `ion_` prefix is load-bearing, not decoration: an environment's
        // OWN proton (and alpha) rows would otherwise share the `proton` name
        // with the trapped-proton source above, and the two have different
        // energy grids. `materialize_spectra_dir` groups by (particle, depth),
        // so they would be concatenated into one file per depth and the
        // raytrace's reader would reject the result as a bin-count mismatch.
        if let Some(sweep) = &hi_sweep {
            for point in &sweep.points {
                for sp in &point.species {
                    for (lo, hi, fluence) in &sp.bins {
                        let width = (hi - lo).max(1e-12);
                        csv.push_str(&format!(
                            "{:.6},ion_{},{lo:.6e},{hi:.6e},{:.6e}\n",
                            point.depth_g_cm2,
                            sp.name,
                            fluence / width,
                        ));
                    }
                }
            }
        }
    }

    // Heavy-ion products, each its own `#`-marked section of the same file:
    // `# HI` is the per-species summary (which ion carries the flux, the dose
    // and the mean LET at each depth) and `# LET` is the silicon LET spectrum
    // vs depth — the SEE product, differential and integral-above per bin.
    if let Some(sweep) = &hi_sweep {
        csv.push('\n');
        csv.push_str(&format!("# HI_SOURCE {}\n", sweep.flux_note));
        csv.push_str(
            "# HI depth_g_cm2,species,z,a,integral_flux_per_cm2_day,dose_rad_day,mean_let_keV_um\n",
        );
        for point in &sweep.points {
            for sp in &point.species {
                csv.push_str(&format!(
                    "{:.6},{},{},{},{:.6e},{:.6e},{:.6e}\n",
                    point.depth_g_cm2,
                    sp.name,
                    sp.z,
                    sp.a,
                    sp.integral_flux,
                    sp.dose_rad_day,
                    sp.mean_let_kev_um,
                ));
            }
        }

        csv.push('\n');
        csv.push_str(
            "# LET depth_g_cm2,let_low_keV_um,let_high_keV_um,flux_per_cm2_day,integral_flux_above_per_cm2_day\n",
        );
        for point in &sweep.points {
            for b in 0..sweep.let_grid.n_bins() {
                if point.let_flux[b] <= 0.0 && point.let_integral_above[b] <= 0.0 {
                    continue;
                }
                csv.push_str(&format!(
                    "{:.6},{:.6e},{:.6e},{:.6e},{:.6e}\n",
                    point.depth_g_cm2,
                    sweep.let_grid.low(b),
                    sweep.let_grid.high(b),
                    point.let_flux[b],
                    point.let_integral_above[b],
                ));
            }
        }
    }

    fs::write(&opts.out, &csv).with_context(|| format!("writing curve {}", opts.out.display()))?;
    eprintln!("wrote dose-depth curve to {}", opts.out.display());
    if opts.spectra {
        eprintln!(
            "  + spectrum-vs-depth section ({} rows)",
            spectra_rows.len()
        );
    }
    if let Some(part) = &damage {
        eprintln!("  + displacement damage in {}", part.describe());
        if !neutron_data {
            eprintln!(
                "  WARNING: damage by neutrons is not included: this physics library has no \
                 neutron data. Behind more than about 20 g/cm2 they do most of the damage; \
                 build the full library with ./scripts/fetch_physics_data.sh --neutrons"
            );
        }
    }
    if let Some(sweep) = &hi_sweep {
        eprintln!(
            "  + heavy-ion dose column ({}) and # HI / # LET sections ({} species)",
            if hi_in_total {
                "in the total"
            } else {
                "separate from the total"
            },
            sweep.species_names.len()
        );
    }
    Ok(())
}

/// Secondary particles to also tally the spectrum of, per primary input.
fn secondary_tally_particles(particle: &str) -> Vec<ParticleKind> {
    match particle.to_ascii_lowercase().as_str() {
        "proton" => vec![ParticleKind::Neutron],
        "electron" => vec![ParticleKind::Photon],
        _ => Vec::new(),
    }
}

/// Spectrum-vs-depth outputs a source contributes: proton→proton+neutron,
/// electron→electron+photon.
fn source_particle_outputs(particle: &str) -> &'static [&'static str] {
    match particle.to_ascii_lowercase().as_str() {
        "proton" => &["proton", "neutron"],
        "electron" => &["electron", "photon"],
        _ => &[],
    }
}

/// Filename-safe lowercase name for the particles we emit spectrum-vs-depth for.
fn particle_file_name(kind: Option<ParticleKind>) -> Option<&'static str> {
    match kind {
        Some(ParticleKind::Proton) => Some("proton"),
        Some(ParticleKind::Neutron) => Some("neutron"),
        Some(ParticleKind::Electron) => Some("electron"),
        Some(ParticleKind::Photon) => Some("photon"),
        _ => None,
    }
}

/// `srtc data build-niel --neutron-table`.
fn write_neutron_niel_table(path: &Path) -> Result<()> {
    use rayon::prelude::*;
    use srtc_rs::damage::neutron_niel::{energy_bins, neutron_niel_for_z};
    let repo = Path::new(env!("CARGO_MANIFEST_DIR"));
    anyhow::ensure!(
        repo.join("data/reference/endf").is_dir(),
        "--neutron-table needs the raw ENDF store (data/reference/endf)"
    );
    let cat = srtc_data::endf_catalog::EndfCatalog::from_repo(repo);
    let columns: Vec<(u32, Result<Vec<f64>>)> = (2..=83u32)
        .into_par_iter()
        .map(|z| (z, neutron_niel_for_z(&cat, z)))
        .collect();
    let mut kept = Vec::new();
    for (z, c) in columns {
        match c {
            Ok(v) if v.iter().any(|x| *x > 0.0) => kept.push((z, v)),
            Ok(_) => eprintln!("  Z={z}: no damage"),
            Err(e) => eprintln!("  Z={z}: {e:#}"),
        }
    }
    let mut text = String::from(
        "# Neutron displacement-damage NIEL per element [MeV cm2/g of that element], all reactions:\n\
         # JENDL-5 cross sections and recoil spectra of every natural isotope, Lindhard-Robinson\n\
         # partition, bin averages in ln E. A material is the weight-fraction sum of its elements.\n\
         # Generated by `srtc data build-niel --neutron-table`; src/damage/neutron_niel.rs.\n",
    );
    text.push_str("energy_MeV");
    for (z, _) in &kept {
        text.push_str(&format!(",Z{z}"));
    }
    text.push('\n');
    for (i, e) in energy_bins().1.iter().enumerate() {
        text.push_str(&format!("{e:.6e}"));
        for (_, col) in &kept {
            text.push_str(&format!(",{:.4e}", col[i]));
        }
        text.push('\n');
    }
    fs::write(path, text).with_context(|| format!("writing {}", path.display()))?;
    println!("wrote {} ({} elements)", path.display(), kept.len());
    Ok(())
}

/// The part a dose-depth curve reports displacement damage in: a thin cell of
/// `kind`, as the 3D adjoint's `[displacement_damage]` cell.
struct DamagePart {
    kind: MaterialKind,
    niel: MaterialNiel,
    thickness_um: f64,
    tables: PhysicsTables,
}

impl DamagePart {
    const PARTICLES: [(ParticleKind, &'static str); 3] = [
        (ParticleKind::Proton, "proton"),
        (ParticleKind::Electron, "electron"),
        (ParticleKind::Neutron, "neutron"),
    ];

    /// `None` when the curve was not asked for damage.
    fn resolve(opts: &DoseDepthCurveOptions, data_dir: &Path) -> Result<Option<Self>> {
        let csvs = (&opts.niel_proton_csv, &opts.niel_electron_csv);
        if opts.damage_material.is_none() && csvs.0.is_none() && csvs.1.is_none() {
            return Ok(None);
        }
        anyhow::ensure!(
            opts.damage_thickness_um > 0.0,
            "--damage-thickness-um must be positive"
        );
        let name = opts
            .damage_material
            .as_deref()
            .unwrap_or(&opts.detector_material);
        let mut cell = srtc_rs::damage::resolve_damage_cell(name)?;
        if let Some(p) = csvs.0 {
            cell.niel.proton = NielCurve::from_csv(p)?;
        }
        if let Some(p) = csvs.1 {
            cell.niel.electron = NielCurve::from_csv(p)?;
        }
        let tables = PhysicsTables::load_for(data_dir, &[cell.kind])
            .with_context(|| format!("loading {} for the damage part", data_dir.display()))?;
        tables.require_material(cell.kind, false)?;
        Ok(Some(Self {
            kind: cell.kind,
            niel: cell.niel,
            thickness_um: opts.damage_thickness_um,
            tables,
        }))
    }

    fn areal_g_cm2(&self) -> f64 {
        self.thickness_um * 1.0e-4 * self.kind.density_g_cm3()
    }

    fn dose(&self, rows: &[srtc_rs::transport::ParticleSpectrumRow]) -> DddResult {
        srtc_rs::damage::displacement_damage_dose_capped(
            rows,
            &self.niel,
            Some((&self.tables, self.kind, self.areal_g_cm2())),
        )
    }

    fn describe(&self) -> String {
        format!(
            "{} um of {} (proton NIEL: {}; electron NIEL: {})",
            self.thickness_um,
            self.kind.slug(),
            self.niel.proton.label(),
            self.niel.electron.label()
        )
    }
}

/// Forward deck mirroring examples/fwd_transport/oltaris_al_si.deck: a bare
/// `SHIELD MATERIAL=<mat>` (no thickness) leaves the layer stack empty, so each
/// run's shield depth is driven entirely by `shield_depth_g_cm2`.
/// `srtc debug-adjoint-track` — single adjoint histories as JSONL, plus batch
/// statistics on stderr.
///
/// The reverse walk has three separable ingredients — energy gain (CSD),
/// scattering, and whether the history ever reaches the source to score. A dose
/// number folds all three together; this prints them apart, in the same schema
/// the Geant4 adjoint app emits, which is what makes the two comparable at all.
#[cfg(feature = "geometry_3d")]
#[allow(clippy::too_many_arguments)]
fn debug_adjoint_track(
    seed_energy: f64,
    source_energy: f64,
    source_lo: Option<f64>,
    source_hi: Option<f64>,
    shield_mm: f64,
    backing_mm: f64,
    n: usize,
    seed: u64,
    data_dir: &Path,
    output: Option<&Path>,
    summary_only: bool,
) -> Result<()> {
    use srtc_rs::io::SpectrumPoint;
    use srtc_rs::validation::adjoint_electron_track::{
        dump_adjoint_electron_track_backed, summarize_batch, summarize_track_in_shield,
        track_to_json,
    };

    // A flat band when both edges are given, else the single line.
    let source_points: Vec<SpectrumPoint> = match (source_lo, source_hi) {
        (Some(lo), Some(hi)) if hi > lo => vec![
            SpectrumPoint {
                energy_mev: lo,
                value: 1.0,
            },
            SpectrumPoint {
                energy_mev: hi,
                value: 1.0,
            },
        ],
        _ => vec![SpectrumPoint {
            energy_mev: source_energy,
            value: 1.0,
        }],
    };

    let mg = MultigroupData::load(data_dir)
        .with_context(|| format!("loading multigroup data from {}", data_dir.display()))?;
    let tables = PhysicsTables::load(data_dir)
        .with_context(|| format!("loading physics tables from {}", data_dir.display()))?;

    let mut lines = String::new();
    let mut summaries = Vec::with_capacity(n);
    for k in 0..n.max(1) {
        let s = seed + k as u64;
        let steps = dump_adjoint_electron_track_backed(
            seed_energy,
            &source_points,
            shield_mm,
            backing_mm,
            &mg,
            &tables,
            s,
        )?;
        // Measured over the in-shield walk only: the free flight to the world
        // boundary after a history escapes is straight vacuum and would swamp
        // both the detour ratio and the energy-gain rate.
        let summary = summarize_track_in_shield(k, s, &steps, 0.0);
        lines.push_str(&track_to_json(
            "srtc",
            &summary,
            &steps,
            seed_energy,
            source_energy,
            shield_mm,
            !summary_only,
        ));
        lines.push('\n');
        summaries.push(summary);
    }

    match output {
        Some(p) => {
            if let Some(dir) = p.parent() {
                fs::create_dir_all(dir).ok();
            }
            fs::write(p, &lines).with_context(|| format!("writing {}", p.display()))?;
            eprintln!(
                "srtc debug-adjoint-track: wrote {} history(ies) -> {}",
                n,
                p.display()
            );
        }
        None => print!("{lines}"),
    }

    let stats = summarize_batch(&summaries);
    let src_desc = match (source_lo, source_hi) {
        (Some(lo), Some(hi)) if hi > lo => format!("source band {lo:.3}-{hi:.3} MeV"),
        _ => format!("source {source_energy:.3} MeV (mono)"),
    };
    eprintln!(
        "\n=== SRTC adjoint e-  seed {:.3} MeV -> {} through {:.2} mm Al{}  (n={}) ===",
        seed_energy,
        src_desc,
        shield_mm,
        if backing_mm > 0.0 {
            format!(" (+{backing_mm:.2} mm backing)")
        } else {
            String::new()
        },
        stats.n
    );
    eprintln!(
        "  left the shield             : {}/{}  = {:.3}",
        stats.escaped,
        stats.n,
        stats.escaped as f64 / stats.n.max(1) as f64
    );
    eprintln!(
        "  reached the source (scored) : {}/{}  = {:.3}",
        stats.scored, stats.n, stats.score_fraction
    );
    // No fixed Geant4 number here: its own detour runs 1.0-1.6 depending on
    // energy and thickness (scripts/adjoint_track_sweep.py), so quoting one
    // constant would mislead. Compare against a matched run instead.
    eprintln!(
        "  mean detour (path/displacement) : {:.3}",
        stats.mean_detour
    );
    eprintln!(
        "  mean reverse gain    : {:.4} MeV/mm",
        stats.mean_gain_mev_per_mm
    );
    eprintln!(
        "  mean path / steps    : {:.3} mm / {:.1}",
        stats.mean_path_mm, stats.mean_steps
    );
    Ok(())
}

fn dose_depth_deck(
    particle: &str,
    mat: &str,
    spectrum: &str,
    unit: &str,
    data_dir: &str,
    detector_material: &str,
    geometry: TransportGeometry,
) -> String {
    let geometry = geometry.to_string().to_ascii_uppercase();
    format!(
        "TITLE DOSE_DEPTH_CURVE\n\
         MATERIAL NAME=AL Z=13 A=26.9815385 DENSITY_G_CM3=2.699\n\
         MATERIAL NAME=SI Z=14 A=28.085 DENSITY_G_CM3=2.33\n\
         SPECTRUM PARTICLE={particle} FILE={spectrum} UNIT={unit} FORM=DIFFERENTIAL INTERP=LOG_LINEAR\n\
         SHIELD MATERIAL={mat}\n\
         DETECTOR MATERIAL={detector_material} THICKNESS_CM=0.01 AREA_CM2=1.0\n\
         PHYSICS DATA_DIR={data_dir} PROVIDER=SAMPLE STOPPING=TOTAL EFFECTIVE_CHARGE_SCALING=NO\n\
         TRANSPORT EMIN_MEV=0.001 MAX_STEPS=10000000 STEP_FRACTION=0.03 GEOMETRY={geometry}\n\
         END\n"
    )
}

/// Human-readable material label for the curve header. Maps element symbols and
/// otherwise capitalizes a slug (`polyethylene_non_borated` → `Polyethylene non
/// borated`).
fn title_case(mat: &str) -> String {
    match mat.to_ascii_uppercase().as_str() {
        "AL" | "ALUMINUM" => return "Aluminum".to_string(),
        "SI" | "SILICON" => return "Silicon".to_string(),
        "FE" | "IRON" => return "Iron".to_string(),
        "W" | "TUNGSTEN" => return "Tungsten".to_string(),
        _ => {}
    }
    // Unknown names that already carry uppercase (chemical formulas, compendium
    // codes like "XY" or "SiO2") pass through unchanged; only lowercase /
    // underscore slugs get prettified.
    if !mat.contains('_') && mat.chars().any(|ch| ch.is_ascii_uppercase()) {
        return mat.to_string();
    }
    let lower = mat.replace('_', " ").to_ascii_lowercase();
    let mut c = lower.chars();
    match c.next() {
        Some(first) => first.to_ascii_uppercase().to_string() + c.as_str(),
        None => lower,
    }
}

fn parse_depth_list(s: &str) -> Result<Vec<f64>> {
    s.split(',')
        .map(|part| {
            let depth = part
                .trim()
                .parse::<f64>()
                .with_context(|| format!("invalid depth {:?} in {s:?}", part.trim()))?;
            anyhow::ensure!(
                depth.is_finite() && depth >= 0.0,
                "shield depths must be 0 or more, got {depth} in {s:?}"
            );
            Ok(depth)
        })
        .collect()
}

/// The density that turns mm of `material` into g/cm²: the one asked for, else
/// the material's own. Both depth sweeps used aluminium's for every material
/// until 2026-12-31 (#148).
fn shield_density(material: &str, asked: Option<f64>) -> Result<f64> {
    let density = match asked {
        Some(d) => d,
        None => <MaterialKind as std::str::FromStr>::from_str(material)
            .map_err(|_| anyhow::anyhow!("invalid material {material:?}"))?
            .density_g_cm3(),
    };
    anyhow::ensure!(
        density.is_finite() && density > 0.0,
        "--density must be positive (mm↔g/cm² conversion), got {density}"
    );
    Ok(density)
}

/// Refuse to transport against a physics library this build has disowned.
///
/// The viewer already gates its physics jobs this way (`require_current_data`,
/// a 409). The CLI did not, so `srtc run` and `srtc mc3d` would read a library
/// built by superseded cross-section code and report the result as physics —
/// the failure mode that once had a two-day-old `hadronic.h5` reading as a
/// regression. Only the layers the run actually reads are checked.
/// Refuse a 3D run whose `xs_path` holds no physics library.
///
/// The on-demand material build that follows in `run_mc3d` exists to ADD a
/// material to a library. Pointed at a path with no library it used to build a
/// small one there from whatever inputs it found and transport on it, with one
/// warning that dose tallies would be zero: a `srtc mc3d` started from the
/// wrong directory read electrons at 14.7× PHITS (issue #34).
#[cfg(feature = "geometry_3d")]
fn require_physics_library(xs_path: &Path, config_path: &Path) -> Result<()> {
    let missing: Vec<&str> = ["multigroup_coupled.h5", "em_stopping.h5"]
        .into_iter()
        .filter(|f| !xs_path.join(f).is_file())
        .collect();
    if missing.is_empty() {
        return Ok(());
    }
    let looked_in = std::path::absolute(xs_path).unwrap_or_else(|_| xs_path.to_path_buf());
    let relative_note = if xs_path.is_relative() {
        format!(
            " `xs_path = \"{}\"` in {} is relative, and relative paths are taken from the \
             directory srtc is started in, not from the config file's.",
            xs_path.display(),
            config_path.display(),
        )
    } else {
        String::new()
    };
    anyhow::bail!(
        "no physics library at {}: {} not found.{relative_note} Run from the directory the \
         path is relative to, or point xs_path at a library. To build one on this machine: \
         `./scripts/fetch_physics_data.sh` (see its --help).",
        looked_in.display(),
        missing.join(" and "),
    )
}

/// With `--build-missing`, add the materials among `ids` that the library at
/// `dir` cannot give this run.
fn build_missing_if_asked(dir: &Path, ids: &[u16], layers: &[provenance::DataLayer]) -> Result<()> {
    if !std::env::var("SRTC_BUILD_MISSING").is_ok_and(|v| v != "0" && !v.is_empty()) {
        return Ok(());
    }
    let missing = srtc_rs::library_coverage::unbuilt(dir, ids, layers)?;
    if missing.is_empty() {
        return Ok(());
    }
    // Where nothing can be built, the refusal that follows names the materials.
    if let (false, reason, _) = build_capability(dir) {
        eprintln!(
            "srtc: --build-missing: nothing can be built here: {}",
            reason.unwrap_or_default()
        );
        return Ok(());
    }
    // Another run may be building the same material: wait, then look again.
    let _lock = match BuildLock::acquire(dir) {
        Ok(lock) => lock,
        Err(e) => {
            eprintln!("srtc: --build-missing: {e:#}");
            return Ok(());
        }
    };
    let missing = srtc_rs::library_coverage::unbuilt(dir, ids, layers)?;
    if missing.is_empty() {
        return Ok(());
    }
    let materials: Vec<String> = missing.into_iter().map(|m| m.slug).collect();
    eprintln!(
        "srtc: --build-missing: adding {} to {}",
        materials.join(", "),
        dir.display()
    );
    run_data_command(
        DataCommand::BuildMaterial {
            materials,
            out: dir.to_path_buf(),
            library: None,
            charged_only: false,
        },
        default_jobs(),
    )
}

fn check_physics_data(
    dir: &Path,
    needed: &[provenance::DataLayer],
    allow_stale: bool,
) -> Result<()> {
    let verdict = srtc_rs::provenance::require_current_layers(dir, needed);
    match (verdict, allow_stale) {
        (Ok(()), _) => Ok(()),
        // --allow-stale-data still says what is wrong. Silencing a refusal is a
        // reason to print the reason, not to drop it: the run continues, and the
        // numbers it produces carry this caveat.
        (Err(e), true) => {
            eprintln!("[data] warning: transporting against disowned data anyway\n{e:#}");
            Ok(())
        }
        (Err(e), false) => Err(e),
    }
}

fn main() -> Result<()> {
    let result = run_cli();
    if let Err(err) = &result {
        if let Some(hint) = missing_raw_data_hint(err) {
            eprintln!("{hint}");
        }
    }
    result
}

/// What to do when a build stopped for want of raw evaluated data: the raw
/// store was removed, or the library was copied here from another machine.
fn missing_raw_data_hint(err: &anyhow::Error) -> Option<String> {
    let needs_raw = err.chain().any(|cause| {
        let text = cause.to_string();
        text.contains("evaluation for any naturally occurring isotope")
            || text.contains("no ENDF zip for folder")
    });
    needs_raw.then(|| {
        "srtc: that material is not in the installed library, and this machine does not have \
         the raw evaluated data to build it.\n\
         \x20     Add it with:      srtc data add-material --materials <name or id>\n\
         \x20     (fetches the raw data from the evaluator first; see docs/user-manual.md)"
            .to_string()
    })
}

fn run_cli() -> Result<()> {
    run_parsed(Cli::parse())
}

fn run_parsed(cli: Cli) -> Result<()> {
    if cli.progress {
        std::env::set_var("SRTC_PROGRESS", "1");
    }
    if cli.build_missing {
        std::env::set_var("SRTC_BUILD_MISSING", "1");
    }
    // The env var exists for the callers that assemble an argv they do not own —
    // the viewer subprocesses `srtc`, and a container sets policy once for every
    // command it runs rather than per invocation.
    let allow_stale_data = cli.allow_stale_data
        || std::env::var("SRTC_ALLOW_STALE_DATA").is_ok_and(|v| v != "0" && !v.is_empty());

    match cli.command {
        Some(Command::Run {
            config,
            spectrum_output,
        }) => {
            let input = cli.input.unwrap_or(config);
            let echo_csv_to_stdout = cli.output.is_none();
            run_case(RunOptions {
                input,
                output: cli.output,
                histories_per_bin: cli.histories_per_bin,
                seed: cli.seed.unwrap_or(DEFAULT_SEED),
                depth_g_cm2: cli.depth_g_cm2,
                spectrum_csv: cli.spectrum_csv,
                legacy_spectrum_output: spectrum_output,
                echo_csv_to_stdout,
                debug: cli.debug,
                sampling: cli.sampling,
                allow_stale_data,
            })?;
        }
        Some(Command::DoseDepthCurve {
            spectrum_csv,
            particle,
            material,
            density,
            data_dir,
            depths_mm,
            unit,
            out,
            depths_g_cm2,
            spectra,
            damage_material,
            damage_thickness_um,
            niel_proton_csv,
            niel_electron_csv,
            rate,
            detector_material,
            transport_geometry,
            hi_environment,
            hi_format,
            hi_species,
            hi_min_energy_mev_per_nucleon,
        }) => dose_depth_curve(DoseDepthCurveOptions {
            spectrum_csv,
            particle,
            material,
            density,
            data_dir,
            depths_mm,
            depths_g_cm2,
            unit,
            out,
            spectra,
            damage_material,
            damage_thickness_um,
            niel_proton_csv,
            niel_electron_csv,
            rate,
            histories_per_bin: cli.histories_per_bin,
            seed: cli.seed.unwrap_or(DEFAULT_SEED),
            detector_material,
            transport_geometry,
            hi_environment,
            hi_format,
            hi_species,
            hi_min_energy_mev_per_nucleon,
        })?,
        Some(Command::DebugTrace {
            particle,
            energy,
            material,
            thickness,
            config,
            seed,
            output,
        }) => debug_trace(
            &particle, energy, &material, thickness, &config, seed, output,
        )?,
        #[cfg(feature = "geometry_3d")]
        Some(Command::DebugAdjointTrack {
            seed_energy,
            source_energy,
            source_lo,
            source_hi,
            shield_mm,
            backing_mm,
            n,
            seed,
            data_dir,
            output,
            summary_only,
        }) => debug_adjoint_track(
            seed_energy,
            source_energy,
            source_lo,
            source_hi,
            shield_mm,
            backing_mm,
            n,
            seed,
            &data_dir,
            output.as_deref(),
            summary_only,
        )?,
        Some(Command::CompareOltaris {
            config,
            depths,
            spectra_dir,
            output,
            emit_3d,
            data_dir,
            mg_data_dir,
            histories_3d,
        }) => compare_oltaris(
            &config,
            &depths,
            &spectra_dir,
            cli.histories_per_bin,
            cli.seed.unwrap_or(DEFAULT_SEED),
            &output,
            emit_3d,
            &data_dir,
            &mg_data_dir,
            histories_3d,
        )?,
        Some(Command::CompareOltarisSlab {
            oltaris_dir,
            config,
            output,
        }) => srtc_rs::validation::oltaris_slab_compare::compare_oltaris_slab(
            &oltaris_dir,
            &config,
            &output,
            cli.histories_per_bin,
            cli.seed.unwrap_or(DEFAULT_SEED),
        )?,
        Some(Command::ExportKernel {
            spectrum_csv,
            unit,
            environment,
            format,
            species,
            material,
            depths_g_cm2,
            ion_min_energy_mev_per_nucleon,
            detector_material,
            detector_thickness_cm,
            data_dir,
            out,
        }) => {
            if spectrum_csv.is_none() && environment.is_none() {
                anyhow::bail!(
                    "export-kernel needs --spectrum-csv (protons), --environment \
                     (heavy ions), or both"
                );
            }
            let depths = parse_depth_list(&depths_g_cm2)?;
            if depths.is_empty() {
                anyhow::bail!("export-kernel needs at least one depth");
            }
            let data_abs = data_dir
                .canonicalize()
                .with_context(|| format!("data dir not found: {}", data_dir.display()))?;
            let mat = material.to_ascii_uppercase();
            let shield = <MaterialKind as std::str::FromStr>::from_str(&material)
                .map_err(|_| anyhow::anyhow!("invalid material {material:?}"))?;

            // The proton engine is assembled by the same deck path
            // dose-depth-curve uses, so the kernel and the curve cannot disagree
            // about units, interpolation or the detector.
            let proton_engine = match spectrum_csv.as_ref() {
                Some(csv) => {
                    let spectrum_abs = csv
                        .canonicalize()
                        .with_context(|| format!("spectrum CSV not found: {}", csv.display()))?;
                    let deck = dose_depth_deck(
                        "PROTON",
                        &mat,
                        &spectrum_abs.display().to_string(),
                        &unit,
                        &data_abs.display().to_string(),
                        &detector_material,
                        TransportGeometry::default(),
                    );
                    let mut config = parse_novice_deck(&deck)
                        .context("assembling the proton deck for export-kernel")?;
                    // the matrix carries a neutron block, so the secondaries
                    // proton spallation makes have to be tallied
                    config.transport.extra_spectrum_tally_particles =
                        secondary_tally_particles("proton");
                    Some(
                        TransportEngine::new(config)
                            .context("building the proton engine for export-kernel")?,
                    )
                }
                None => None,
            };

            let hi = match environment.as_ref() {
                Some(file) => {
                    let opts = srtc_rs::raytrace::HiDepthOptions {
                        environment: file.clone(),
                        format: parse_hi_format(format.as_deref())?,
                        species: parse_species_list(species.as_deref()),
                        material: shield,
                        depths_g_cm2: depths.clone(),
                        min_energy_mev_per_nucleon: ion_min_energy_mev_per_nucleon,
                        detector_material: <MaterialKind as std::str::FromStr>::from_str(
                            &detector_material,
                        )
                        .map_err(|_| anyhow::anyhow!("invalid material {detector_material:?}"))?,
                        detector_thickness_cm,
                    };
                    let tables =
                        srtc_rs::physics::PhysicsTables::load_for(&data_abs, &opts.materials())
                            .with_context(|| {
                                format!("loading physics tables from {}", data_abs.display())
                            })?;
                    let engine = srtc_rs::raytrace::build_hi_engine(&tables, &opts)
                        .context("building the heavy-ion engine for export-kernel")?;
                    Some((engine, tables))
                }
                None => None,
            };

            let kernel = srtc_rs::kernel::build(
                srtc_rs::kernel::KernelInputs {
                    depths_g_cm2: &depths,
                    shield_material: mat.clone(),
                    detector_material: detector_material.to_ascii_uppercase(),
                    histories_per_bin: cli.histories_per_bin,
                    seed: cli.seed.unwrap_or(1),
                    ion_min_energy_mev_per_nucleon,
                    command: std::env::args().collect::<Vec<_>>().join(" "),
                },
                proton_engine.as_ref(),
                hi.as_ref().map(|(e, t)| (e, shield, t)),
            )?;

            kernel.write_hdf5(&out)?;

            let n_proton_in = kernel
                .proton
                .first()
                .map(|r| r.energy_in_mev.len())
                .unwrap_or(0);
            eprintln!(
                "srtc export-kernel: {} depths, proton {}x{} in/out, {} ion species \
                 in {} rows -> {}",
                kernel.depths_g_cm2.len(),
                n_proton_in,
                kernel
                    .proton
                    .first()
                    .map(|r| r.energy_out_edges_mev.len().saturating_sub(1))
                    .unwrap_or(0),
                kernel.ion_names.len(),
                kernel.ion_rows.len(),
                out.display()
            );
        }
        Some(Command::HiEnvironment {
            file,
            format,
            with_let,
            data_dir,
        }) => run_hi_environment(
            &file,
            parse_hi_format(format.as_deref())?,
            with_let,
            &data_dir,
        )?,
        Some(Command::HiDepthSweep {
            environment,
            format,
            species,
            material,
            density,
            depths_g_cm2,
            depths_mm,
            min_energy_mev_per_nucleon,
            detector_material,
            detector_thickness_cm,
            data_dir,
            out,
        }) => {
            let parse_list = |s: &str| -> Result<Vec<f64>> {
                let mut v = parse_depth_list(s)?;
                v.sort_by(f64::total_cmp);
                v.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
                Ok(v)
            };
            let density = shield_density(&material, density)?;
            // mm only applies when the caller did not spell out g/cm² depths.
            let depths = match depths_mm.as_deref() {
                Some(mm) if depths_g_cm2 == HI_SWEEP_DEFAULT_DEPTHS => parse_list(mm)?
                    .into_iter()
                    .map(|d| d * 0.1 * density)
                    .collect(),
                _ => parse_list(&depths_g_cm2)?,
            };
            srtc_rs::raytrace::run_hi_depth_sweep(srtc_rs::raytrace::HiDepthSweepOptions {
                common: srtc_rs::raytrace::HiDepthOptions {
                    environment,
                    format: parse_hi_format(format.as_deref())?,
                    species: parse_species_list(species.as_deref()),
                    material: <MaterialKind as std::str::FromStr>::from_str(&material)
                        .map_err(|_| anyhow::anyhow!("invalid material {material:?}"))?,
                    depths_g_cm2: depths,
                    min_energy_mev_per_nucleon,
                    detector_material: <MaterialKind as std::str::FromStr>::from_str(
                        &detector_material,
                    )
                    .map_err(|_| anyhow::anyhow!("invalid material {detector_material:?}"))?,
                    detector_thickness_cm,
                },
                data_dir,
                out,
            })?;
        }
        Some(Command::CompareOltarisHi {
            spectrum_dir,
            data_dir,
            output,
            detector_thickness_cm,
            min_energy_mev,
            transport_geometry,
        }) => {
            srtc_rs::validation::oltaris_hi::compare_oltaris_hi(
                &spectrum_dir,
                &data_dir,
                &output,
                detector_thickness_cm,
                cli.histories_per_bin,
                cli.seed.unwrap_or(DEFAULT_SEED),
                min_energy_mev,
                transport_geometry,
            )?;
        }
        // Every binding below is consumed only by the `geometry_3d` arm; with the
        // feature off this arm just prints and exits.
        #[cfg_attr(not(feature = "geometry_3d"), allow(unused_variables))]
        Some(Command::CompareOltarisSpheres {
            oltaris_dir,
            data_dir,
            mg_data_dir,
            detector_thickness_cm,
            n_histories,
            seed,
            jobs,
            material,
            csv_out,
        }) => {
            #[cfg(not(feature = "geometry_3d"))]
            {
                eprintln!("compare-oltaris-spheres requires --features geometry_3d");
                std::process::exit(1);
            }
            #[cfg(feature = "geometry_3d")]
            {
                use srtc_rs::physics::MaterialKind;
                let mat = match material.as_deref() {
                    Some("Fe") | Some("fe") | Some("iron") => MaterialKind::Iron,
                    Some("W") | Some("w") | Some("tungsten") => MaterialKind::Tungsten,
                    None => {
                        let dir_str = oltaris_dir.to_string_lossy().to_lowercase();
                        if dir_str.contains("/w_") || dir_str.ends_with("/w") {
                            MaterialKind::Tungsten
                        } else {
                            MaterialKind::Iron
                        }
                    }
                    Some(other) => {
                        eprintln!("Unknown material: {other}; use Fe or W");
                        std::process::exit(1);
                    }
                };
                let nj = if jobs == 0 {
                    rayon::current_num_threads()
                } else {
                    jobs
                };
                let rows = srtc_rs::validation::oltaris_sphere_compare::run_oltaris_sphere_compare(
                    mat,
                    &oltaris_dir,
                    &data_dir,
                    &mg_data_dir,
                    detector_thickness_cm,
                    n_histories,
                    seed,
                    nj,
                )?;
                println!(
                    "{}",
                    srtc_rs::validation::oltaris_sphere_compare::format_table(&rows)
                );
                if let Some(path) = csv_out {
                    let mut f = std::fs::File::create(&path)?;
                    use std::io::Write;
                    writeln!(
                        f,
                        "material,radius_mm,oltaris_rad_day,mc_3d_rad_day,mc_3d_std_rad,rel_3d_pct"
                    )?;
                    for r in &rows {
                        writeln!(
                            f,
                            "{:?},{},{},{},{},{}",
                            r.material,
                            r.radius_mm,
                            r.oltaris_rad_day,
                            r.mc_3d_rad_day,
                            r.mc_3d_std_rad,
                            r.rel_3d_vs_oltaris_pct,
                        )?;
                    }
                    eprintln!("CSV written to {}", path.display());
                } else {
                    srtc_rs::validation::oltaris_sphere_compare::print_csv(&rows);
                }
            }
        }
        Some(Command::CompareOltarisNeutron {
            oltaris_dir,
            config,
            histories_per_bin,
            seed,
            output,
            material,
        }) => {
            #[cfg(not(feature = "geometry_3d"))]
            {
                let _ = (
                    &oltaris_dir,
                    &config,
                    histories_per_bin,
                    seed,
                    &output,
                    &material,
                );
                eprintln!("compare-oltaris-neutron requires --features geometry_3d");
                std::process::exit(1);
            }
            #[cfg(feature = "geometry_3d")]
            {
                use srtc_rs::io::HistorySamplingMode;
                use srtc_rs::physics::{MaterialKind, ParticleKind};
                use srtc_rs::transport::{RunRequest, TransportEngine};
                use srtc_rs::validation::oltaris_sphere_compare::{
                    parse_taris_boundary_flux, parse_taris_neutron_flux,
                };

                let mat = match material.as_deref() {
                    Some("W") | Some("w") | Some("tungsten") => MaterialKind::Tungsten,
                    Some("Fe") | Some("fe") | Some("iron") | None => MaterialKind::Iron,
                    Some(other) => {
                        eprintln!("Unknown material: {other}; use Fe or W");
                        std::process::exit(1);
                    }
                };
                let density = mat.density_g_cm3();

                // Discover radius case directories (e.g. Fe_10mm_all_tables).
                let mut cases: Vec<(f64, PathBuf)> = std::fs::read_dir(&oltaris_dir)
                    .with_context(|| format!("read dir {}", oltaris_dir.display()))?
                    .filter_map(|e| e.ok())
                    .filter(|e| e.path().is_dir())
                    .filter_map(|e| {
                        let name = e.file_name().to_string_lossy().to_string();
                        let rest = name.split_once('_')?.1;
                        let mm = rest.find("mm")?;
                        let r = rest[..mm].replace('p', ".").parse::<f64>().ok()?;
                        let f3 = e.path().join("LIGHT_ION_TRANSPORT").join("li_flux3D.dat");
                        f3.exists().then_some((r, e.path()))
                    })
                    .collect();
                cases.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
                anyhow::ensure!(
                    !cases.is_empty(),
                    "no OLTARIS cases in {}",
                    oltaris_dir.display()
                );

                // AP9 boundary proton fluence (same input OLTARIS used) = SRTC source.
                let bdy = cases[0].1.join("LIGHT_ION_TRANSPORT").join("li_flux.dat");
                let boundary = parse_taris_boundary_flux(&bdy)
                    .with_context(|| format!("parse boundary flux {}", bdy.display()))?;

                // Build the 1D forward engine: base config with the sphere material as the
                // shield and the AP9 boundary flux as an inline proton source.
                let mut cfg = read_config(&config)?;
                cfg.geometry.shield_material = mat;
                cfg.source.particle = ParticleKind::Proton;
                cfg.source.spectrum_csv = "inline".into();
                cfg.source.inline_spectrum = boundary.clone();
                cfg.source.spectra.clear();
                let engine = TransportEngine::new(cfg)?;

                std::fs::create_dir_all(&output)?;
                let mut summary = provenance::csv_writer(output.join("neutron_integral.csv"))?;
                summary.write_record([
                    "radius_mm",
                    "shield_g_cm2",
                    "srtc_n_gt_0p1",
                    "oltaris_n_gt_0p1",
                    "ratio_gt_0p1",
                    "srtc_n_gt_1",
                    "oltaris_n_gt_1",
                    "ratio_gt_1",
                ])?;
                // OLTARIS neutrons peak near ~0.06 MeV (thermal/epithermal), below SRTC's
                // 0.1 MeV transport+tally floor, so the >0.1 MeV integral is dominated by
                // the low-E cut; the >1 MeV (fast) integral is the like-for-like comparison.
                println!(
                    "{:>9}  {:>10}  {:>8}  {:>8}",
                    "radius_mm", "Fe_g/cm2", "r(>0.1)", "r(>1MeV)"
                );
                println!("{}", "-".repeat(42));

                for (i, (radius_mm, case_dir)) in cases.iter().enumerate() {
                    let depth_g_cm2 = (radius_mm / 10.0) * density;
                    let result = engine.run(RunRequest {
                        shield_depth_g_cm2: depth_g_cm2,
                        history_count: histories_per_bin,
                        sampling: HistorySamplingMode::FixedPerBin,
                        seed: seed + i as u64,
                        debug: false,
                    })?;
                    // SRTC transmitted neutron differential dΦ/dE.
                    let srtc: Vec<(f64, f64)> = result
                        .spectrum_rows
                        .iter()
                        .filter(|r| r.particle == Some(ParticleKind::Neutron) && !r.hi_secondary)
                        .filter(|r| r.bin_low_mev > 0.0 && r.bin_high_mev > r.bin_low_mev)
                        .map(|r| {
                            (
                                (r.bin_low_mev * r.bin_high_mev).sqrt(),
                                r.weighted_counts / (r.bin_high_mev - r.bin_low_mev),
                            )
                        })
                        .collect();
                    // OLTARIS centre-point neutron differential.
                    let f3 = case_dir.join("LIGHT_ION_TRANSPORT").join("li_flux3D.dat");
                    let (olt_e, olt_f) = parse_taris_neutron_flux(&f3)
                        .with_context(|| format!("parse {}", f3.display()))?;
                    let olt_xy: Vec<(f64, f64)> =
                        olt_e.iter().cloned().zip(olt_f.iter().cloned()).collect();

                    // Integral neutron flux above the SRTC floor (0.1 MeV) and above 1 MeV.
                    let srtc_int = integrate_xy(&srtc, 0.1);
                    let olt_int = integrate_xy(&olt_xy, 0.1);
                    let ratio = if olt_int > 0.0 {
                        srtc_int / olt_int
                    } else {
                        0.0
                    };
                    let srtc_fast = integrate_xy(&srtc, 1.0);
                    let olt_fast = integrate_xy(&olt_xy, 1.0);
                    let ratio_fast = if olt_fast > 0.0 {
                        srtc_fast / olt_fast
                    } else {
                        0.0
                    };
                    println!(
                        "{:>9.1}  {:>10.3}  {:>8.3}  {:>8.3}",
                        radius_mm, depth_g_cm2, ratio, ratio_fast
                    );
                    summary.write_record([
                        radius_mm.to_string(),
                        depth_g_cm2.to_string(),
                        srtc_int.to_string(),
                        olt_int.to_string(),
                        ratio.to_string(),
                        srtc_fast.to_string(),
                        olt_fast.to_string(),
                        ratio_fast.to_string(),
                    ])?;

                    // Tidy-long overlay for plotting.
                    let ov_path = output.join(format!("neutron_overlay_{radius_mm}mm.csv"));
                    let mut ov = provenance::csv_writer(&ov_path)?;
                    ov.write_record(["source", "energy_MeV", "flux_diff"])?;
                    for (e, f) in &srtc {
                        ov.write_record(["srtc_1d", &e.to_string(), &f.to_string()])?;
                    }
                    for (e, f) in &olt_xy {
                        if *f > 0.0 {
                            ov.write_record(["oltaris", &e.to_string(), &f.to_string()])?;
                        }
                    }
                    ov.flush()?;
                }
                summary.flush()?;
                eprintln!("Neutron overlays + summary written to {}", output.display());
            }
        }
        Some(Command::ComparePhitsSpallation {
            energy_mev,
            material,
            histories,
            mg_data_dir,
            phits_sh,
            output,
        }) => {
            use srtc_rs::physics::MaterialKind;
            use srtc_rs::validation::phits_spallation_compare as spall;
            let mat = match material.to_lowercase().as_str() {
                "fe" | "iron" => MaterialKind::Iron,
                "w" | "tungsten" => MaterialKind::Tungsten,
                other => {
                    eprintln!("Unknown material: {other}; use Fe or W");
                    std::process::exit(1);
                }
            };
            let phits = phits_sh.unwrap_or_else(spall::default_phits_sh);
            spall::run_spallation_compare(
                &phits,
                &mg_data_dir,
                mat,
                energy_mev,
                histories,
                &output,
            )?;
        }
        Some(Command::ValidateNeutronMfp {
            material,
            histories,
            mg_data_dir,
            seed,
        }) => {
            use srtc_rs::physics::MaterialKind;
            let mat = match material.to_lowercase().as_str() {
                "fe" | "iron" => MaterialKind::Iron,
                "w" | "tungsten" => MaterialKind::Tungsten,
                "al" | "aluminum" | "aluminium" => MaterialKind::Al,
                "si" | "silicon" => MaterialKind::Si,
                other => {
                    eprintln!("Unknown material: {other}");
                    std::process::exit(1);
                }
            };
            srtc_rs::validation::neutron_mfp_check::run(&mg_data_dir, mat, histories, seed)?;
        }
        #[cfg(feature = "geometry_3d")]
        Some(Command::SlabSpectrumDump {
            energy_mev,
            particle,
            thicknesses_mm,
            histories,
            data_dir,
            mg_data_dir,
            out_dir,
        }) => {
            use std::fmt::Write as _;
            use std::str::FromStr;
            let particle = ParticleKind::from_str(&particle)
                .map_err(|_| anyhow::anyhow!("invalid particle {particle:?}"))?;
            let depths = parse_depth_list(&thicknesses_mm)?;
            let mg = srtc_rs::adjoint::MultigroupData::load(&mg_data_dir)?;
            let tables = srtc_rs::physics::PhysicsTables::load(&data_dir)?;
            std::fs::create_dir_all(&out_dir)?;
            let mut dose_csv = String::from("particle,shield_mm,edep_mev_per_src,n_histories\n");
            for &t in &depths {
                let (species, edep) =
                    srtc_rs::validation::sphere_spectrum_dump::slab_spectrum_all_species(
                        energy_mev, t, particle, histories, &mg, &tables,
                    )?;
                let ttag = format!("{t}").replace('.', "p");
                let path = out_dir.join(format!("spectrum_{ttag}mm.csv"));
                let mut s = String::from("species,e_mid_MeV,tracklen_cm_per_src\n");
                for (label, spec) in &species {
                    for (e, f) in spec {
                        writeln!(s, "{label},{e:.6e},{f:.6e}")?;
                    }
                }
                std::fs::write(&path, &s)?;
                writeln!(dose_csv, "{particle:?},{t},{edep:.6e},{histories}")?;
                eprintln!("  {t} mm: edep {edep:.4e} MeV/src -> {}", path.display());
            }
            std::fs::write(out_dir.join("dose_depth.csv"), &dose_csv)?;
            eprintln!("wrote {}/dose_depth.csv", out_dir.display());
        }
        #[cfg(feature = "geometry_3d")]
        Some(Command::CompareStepSphereDose {
            reference,
            spectrum,
            particle,
            geo_dir,
            data_dir,
            mg_data_dir,
            histories,
            with_1d,
            histories_1d,
            out,
        }) => {
            use std::str::FromStr;
            let particle = ParticleKind::from_str(&particle)
                .map_err(|_| anyhow::anyhow!("invalid particle {particle:?}"))?;
            srtc_rs::validation::step_sphere_dose_compare::compare_step_sphere_dose(
                &reference,
                &spectrum,
                particle,
                &geo_dir,
                &data_dir,
                &mg_data_dir,
                histories,
                cli.seed.unwrap_or(DEFAULT_SEED),
                with_1d,
                histories_1d,
                &out,
            )?;
        }
        #[cfg(feature = "geometry_3d")]
        Some(Command::DetectorReport {
            config,
            sources,
            niel,
            output,
            json,
            adjoint_neutrons,
        }) => {
            use srtc_rs::mc3d::ParticleType;
            use srtc_rs::validation::detector_report::{run_batch, SourceInput};
            let parse_particle = |s: &str| -> ParticleType {
                match s.trim().to_ascii_lowercase().as_str() {
                    "proton" | "p" => ParticleType::Proton,
                    "electron" | "e" => ParticleType::Electron,
                    "neutron" | "n" => ParticleType::Neutron,
                    "photon" | "gamma" | "g" => ParticleType::Photon,
                    other => {
                        eprintln!("detector-report: unknown source particle '{other}'");
                        std::process::exit(1);
                    }
                }
            };
            let mut source_inputs = Vec::new();
            for s in &sources {
                // label:particle:fluence_file[:region]
                let parts: Vec<&str> = s.splitn(4, ':').collect();
                if parts.len() < 3 {
                    eprintln!(
                        "detector-report: --source must be label:particle:fluence_file[:region]"
                    );
                    std::process::exit(1);
                }
                source_inputs.push(SourceInput {
                    label: parts[0].to_string(),
                    particle: parse_particle(parts[1]),
                    fluence_file: PathBuf::from(parts[2]),
                    region_id: parts.get(3).and_then(|r| r.parse().ok()),
                });
            }
            if let Ok(run) = srtc_rs::mc3d::config::TransportConfig::from_file(&config) {
                if let Ok(geometry) = geometry::parse_geometry_file(&run.geometry_path) {
                    build_missing_if_asked(
                        &run.xs_path,
                        &srtc_rs::cell_materials::material_ids(&geometry),
                        &[
                            provenance::DataLayer::Multigroup,
                            provenance::DataLayer::Pointwise,
                        ],
                    )?;
                }
            }
            run_batch(
                &config,
                &source_inputs,
                niel.as_deref(),
                &output,
                json.as_deref(),
                cli.seed.unwrap_or(DEFAULT_SEED),
                cli.jobs,
                adjoint_neutrons.then_some(true),
            )?;
        }
        Some(Command::CompareShield2Dose {
            export_dir,
            data_dir,
            output,
            detector_thickness_cm,
            transport_geometry,
        }) => compare_shield2dose(
            &export_dir,
            &data_dir,
            &output,
            detector_thickness_cm,
            transport_geometry,
            cli.histories_per_bin,
            cli.seed.unwrap_or(DEFAULT_SEED),
            cli.jobs.unwrap_or_else(default_jobs),
        )?,
        Some(Command::CompareAll {
            export_dir,
            data_dir,
            mg_data_dir,
            output,
            detector_thickness_cm,
            transport_geometry,
        }) => srtc_rs::validation::triple_compare::compare_all(
            &export_dir,
            &data_dir,
            &mg_data_dir,
            &output,
            detector_thickness_cm,
            transport_geometry,
            cli.histories_per_bin,
            cli.seed.unwrap_or(DEFAULT_SEED),
            cli.jobs.unwrap_or_else(default_jobs),
        )?,
        Some(Command::CompareSpherical4Pi {
            shield2dose_export,
            oltaris_config,
            oltaris_depths,
            oltaris_hi_spectrum_dir,
            data_dir,
            mg_data_dir,
            output,
            detector_thickness_cm,
            mc3d_histories,
            all_depths,
        }) => srtc_rs::validation::spherical_4pi_compare::compare_spherical_4pi(
            &shield2dose_export,
            &oltaris_config,
            &oltaris_depths,
            &oltaris_hi_spectrum_dir,
            &data_dir,
            &mg_data_dir,
            &output,
            detector_thickness_cm,
            cli.histories_per_bin,
            mc3d_histories,
            cli.seed.unwrap_or(DEFAULT_SEED),
            cli.jobs.unwrap_or_else(default_jobs),
            all_depths,
        )?,
        Some(Command::CompareTransportModes {
            export_dir,
            data_dir,
            mg_data_dir,
            output,
            detector_thickness_cm,
            transport_geometry,
            mc3d_histories,
            all_depths,
        }) => srtc_rs::validation::transport_modes_compare::compare_transport_modes(
            &export_dir,
            &data_dir,
            &mg_data_dir,
            &output,
            detector_thickness_cm,
            transport_geometry,
            cli.histories_per_bin,
            mc3d_histories,
            cli.seed.unwrap_or(DEFAULT_SEED),
            cli.jobs.unwrap_or_else(default_jobs),
            all_depths,
        )?,
        Some(Command::CompareForward1d3d {
            export_dir,
            data_dir,
            mg_data_dir,
            output,
            detector_thickness_cm,
            mc3d_histories,
            all_depths,
            tables_only,
        }) => srtc_rs::validation::forward_1d_3d_compare::compare_forward_1d_3d(
            &export_dir,
            &data_dir,
            &mg_data_dir,
            &output,
            detector_thickness_cm,
            cli.histories_per_bin,
            mc3d_histories,
            cli.seed.unwrap_or(DEFAULT_SEED),
            cli.jobs.unwrap_or_else(default_jobs),
            all_depths,
            tables_only,
        )?,
        Some(Command::CompareMonoForward1d3d {
            data_dir,
            mg_data_dir,
            output,
            particle,
            energy_mev,
            detector_thickness_cm,
            mc3d_histories,
            depths_mm,
            phits_sh,
            skip_phits,
            skip_rustino_preflight,
        }) => {
            use std::str::FromStr;
            let particle = ParticleKind::from_str(&particle)
                .map_err(|_| anyhow::anyhow!("invalid particle {particle:?}"))?;
            let depths: Vec<f64> = depths_mm
                .as_deref()
                .map(parse_depth_list)
                .transpose()?
                .unwrap_or_else(|| {
                    srtc_rs::validation::mono_forward_1d_3d_compare::default_depths_mm().to_vec()
                });
            if !skip_rustino_preflight {
                #[cfg(feature = "geometry_3d")]
                {
                    let gate_depths: Vec<f64> = depths.iter().copied().take(3).collect();
                    srtc_rs::validation::rustino_gate::enforce_rustino_preflight(
                        &srtc_rs::validation::rustino_gate::RustinoGateConfig::forward(
                            &data_dir,
                            &mg_data_dir,
                            energy_mev,
                            detector_thickness_cm,
                            &gate_depths,
                            cli.histories_per_bin,
                            mc3d_histories,
                            cli.seed.unwrap_or(DEFAULT_SEED),
                        ),
                    )?;
                }
            }
            let phits_sh = std::env::var_os("PHITS_SH").map(PathBuf::from).or(phits_sh);
            srtc_rs::validation::mono_forward_1d_3d_compare::compare_mono_forward_1d_3d(
                &data_dir,
                &mg_data_dir,
                &output,
                particle,
                energy_mev,
                detector_thickness_cm,
                cli.histories_per_bin,
                mc3d_histories,
                cli.seed.unwrap_or(DEFAULT_SEED),
                &depths,
                phits_sh.as_deref(),
                skip_phits,
            )?;
        }
        Some(Command::CompareRustinoForward1d3d {
            data_dir,
            mg_data_dir,
            output,
            energy_mev,
            detector_thickness_cm,
            mc3d_histories,
            depths_mm,
            phits_sh,
            skip_phits,
        }) => {
            let depths: Vec<f64> = depths_mm
                .as_deref()
                .map(parse_depth_list)
                .transpose()?
                .unwrap_or_else(|| {
                    srtc_rs::validation::rustino_forward_1d_3d_compare::default_depths_mm().to_vec()
                });
            let phits_sh = std::env::var_os("PHITS_SH")
                .map(PathBuf::from)
                .unwrap_or(phits_sh);
            srtc_rs::validation::rustino_forward_1d_3d_compare::compare_rustino_forward_1d_3d(
                &data_dir,
                &mg_data_dir,
                &output,
                energy_mev,
                detector_thickness_cm,
                cli.histories_per_bin,
                mc3d_histories,
                cli.seed.unwrap_or(DEFAULT_SEED),
                &depths,
                Some(phits_sh.as_path()),
                skip_phits,
            )?;
        }
        #[cfg(feature = "geometry_3d")]
        Some(Command::CompareLibrarySelection {
            export_dir,
            data_dir,
            processed_base,
            output,
            mc3d_histories,
            depths_mm,
            libraries,
        }) => {
            let depths: Vec<f64> = depths_mm
                .as_deref()
                .map(parse_depth_list)
                .transpose()?
                .unwrap_or_default();
            let libs: Vec<srtc_data::LibrarySelection> = libraries
                .as_deref()
                .map(|s| {
                    s.split(',')
                        .map(|tok| {
                            tok.trim()
                                .parse::<srtc_data::LibrarySelection>()
                                .with_context(|| format!("unknown library {:?}", tok))
                        })
                        .collect::<Result<Vec<_>>>()
                })
                .transpose()?
                .unwrap_or_else(|| {
                    srtc_rs::validation::library_compare::DEFAULT_LIBRARIES.to_vec()
                });
            srtc_rs::validation::library_compare::compare_library_dose_depth(
                &export_dir,
                &data_dir,
                &processed_base,
                &output,
                mc3d_histories,
                cli.seed.unwrap_or(DEFAULT_SEED),
                cli.jobs.unwrap_or_else(default_jobs),
                &libs,
                &depths,
            )?;
        }
        Some(Command::ComparePhits {
            examples_dir,
            output,
            phits_sh,
            data_dir,
            mg_data_dir,
            export_dir,
            skip_phits,
            srtc_only,
            skip_srtc,
            cases,
            mc_histories,
            max_secondary_stack,
            tally_checkpoint_dir,
            tally_checkpoint_interval,
        }) => {
            let phits_sh = std::env::var_os("PHITS_SH")
                .map(PathBuf::from)
                .unwrap_or(phits_sh);
            let runtime = srtc_rs::validation::phits_compare::PhitsMc3dRuntime {
                max_secondary_stack,
                tally_checkpoint_dir,
                tally_checkpoint_interval,
            };
            srtc_rs::validation::phits_compare::compare_phits(
                &examples_dir,
                &output,
                &phits_sh,
                &mg_data_dir,
                &data_dir,
                &export_dir,
                !skip_phits,
                !skip_srtc,
                srtc_only,
                if cases.is_empty() {
                    None
                } else {
                    Some(cases.as_slice())
                },
                cli.seed.unwrap_or(DEFAULT_SEED),
                cli.jobs.unwrap_or_else(default_jobs),
                mc_histories,
                &runtime,
            )?;
        }
        #[cfg(feature = "geometry_3d")]
        Some(Command::CompareElectronPhitsForward {
            phits_fwd,
            output,
            phits_sh,
            data_dir,
            mg_data_dir,
            energy_mev,
            thicknesses_mm,
            srtc_histories,
            skip_phits,
            skip_srtc,
        }) => {
            let phits_sh = std::env::var_os("PHITS_SH")
                .map(PathBuf::from)
                .unwrap_or(phits_sh);
            let thicknesses: Vec<f64> = thicknesses_mm
                .as_deref()
                .map(parse_depth_list)
                .transpose()?
                .unwrap_or_else(|| {
                    srtc_rs::validation::electron_phits_forward_compare::DEFAULT_THICKNESSES_MM
                        .to_vec()
                });
            srtc_rs::validation::electron_phits_forward_compare::compare_electron_phits_forward(
                &phits_fwd,
                &output,
                &phits_sh,
                &mg_data_dir,
                &data_dir,
                energy_mev,
                &thicknesses,
                cli.seed.unwrap_or(DEFAULT_SEED),
                cli.jobs.unwrap_or_else(default_jobs),
                srtc_histories,
                skip_phits,
                skip_srtc,
            )?;
        }
        #[cfg(feature = "geometry_3d")]
        Some(Command::CompareSphereExitSpectrum {
            phits_fwd,
            output,
            phits_sh,
            data_dir,
            mg_data_dir,
            radius_cm,
            energy_mev,
            particle,
            rustino_void,
            suite,
            radius_sweep,
            species_thickness_sweep,
            radii_cm,
            srtc_histories,
            phits_maxcas,
            skip_phits,
            skip_srtc,
            brems_off,
            material,
        }) => {
            use srtc_rs::mc3d::ParticleType;
            use srtc_rs::physics::MaterialKind;
            let phits_sh = std::env::var_os("PHITS_SH")
                .map(PathBuf::from)
                .unwrap_or(phits_sh);
            let jobs = cli.jobs.unwrap_or_else(default_jobs);
            let mat_kind: MaterialKind = material.parse().map_err(|e| anyhow::anyhow!("{e}"))?;
            if suite {
                srtc_rs::validation::sphere_exit_spectrum_compare::run_default_suite(
                    &phits_fwd,
                    &output,
                    &phits_sh,
                    &mg_data_dir,
                    &data_dir,
                    cli.seed.unwrap_or(DEFAULT_SEED),
                    skip_phits,
                    skip_srtc,
                    jobs,
                    brems_off,
                )?;
            } else if species_thickness_sweep {
                srtc_rs::validation::sphere_exit_spectrum_compare::compare_sphere_exit_species_thickness_sweep(
                    &phits_fwd,
                    &output,
                    &phits_sh,
                    &mg_data_dir,
                    &data_dir,
                    srtc_histories,
                    phits_maxcas,
                    cli.seed.unwrap_or(DEFAULT_SEED),
                    skip_phits,
                    skip_srtc,
                    jobs,
                    brems_off,
                )?;
            } else if radius_sweep {
                let primary = match particle.to_lowercase().as_str() {
                    "electron" | "e-" => ParticleType::Electron,
                    "photon" | "gamma" => ParticleType::Photon,
                    "proton" | "p" => ParticleType::Proton,
                    "neutron" | "n" => ParticleType::Neutron,
                    other => anyhow::bail!("unknown particle {other}"),
                };
                srtc_rs::validation::sphere_exit_spectrum_compare::compare_sphere_exit_radius_sweep(
                    &phits_fwd,
                    &output,
                    &phits_sh,
                    &mg_data_dir,
                    &data_dir,
                    energy_mev,
                    &radii_cm,
                    primary,
                    srtc_histories,
                    phits_maxcas,
                    cli.seed.unwrap_or(DEFAULT_SEED),
                    skip_phits,
                    skip_srtc,
                    jobs,
                    brems_off,
                    mat_kind,
                )?;
            } else {
                let primary = match particle.to_lowercase().as_str() {
                    "electron" | "e-" => ParticleType::Electron,
                    "photon" | "gamma" => ParticleType::Photon,
                    "proton" | "p" => ParticleType::Proton,
                    "neutron" | "n" => ParticleType::Neutron,
                    other => anyhow::bail!("unknown particle {other}"),
                };
                srtc_rs::validation::sphere_exit_spectrum_compare::compare_sphere_exit_spectrum(
                    &phits_fwd,
                    &output,
                    &phits_sh,
                    &mg_data_dir,
                    &data_dir,
                    energy_mev,
                    radius_cm,
                    rustino_void,
                    primary,
                    srtc_histories,
                    phits_maxcas,
                    cli.seed.unwrap_or(DEFAULT_SEED),
                    skip_phits,
                    skip_srtc,
                    true,
                    brems_off,
                    mat_kind,
                )?;
            }
        }
        Some(Command::CompareSlabGeometries {
            finite_export_dir,
            infinite_export_dir,
            search_base,
            data_dir,
            mg_data_dir,
            output,
            markdown_only,
            detector_thickness_cm,
        }) => {
            srtc_rs::validation::slab_compare::compare_slab_geometries(
                finite_export_dir.as_deref(),
                infinite_export_dir.as_deref(),
                &search_base,
                &data_dir,
                mg_data_dir.as_deref(),
                &output,
                detector_thickness_cm,
                cli.histories_per_bin,
                cli.seed.unwrap_or(DEFAULT_SEED),
                cli.jobs.unwrap_or_else(default_jobs),
                markdown_only,
            )?;
        }
        Some(Command::DisplacementDamage {
            spectrum,
            material,
            niel_csv,
            niel_electron_csv,
            output,
        }) => {
            run_displacement_damage_command(
                &spectrum,
                &material,
                niel_csv.as_deref(),
                niel_electron_csv.as_deref(),
                output.as_deref(),
            )?;
        }
        Some(Command::Data { command }) => {
            run_data_command(command, cli.jobs.unwrap_or_else(default_jobs))?
        }
        Some(Command::Info {
            data_dir,
            no_materials,
        }) => {
            let mut info = serde_json::json!({
                "schema": "srtc.info/1",
                "srtc_version": env!("CARGO_PKG_VERSION"),
                "srtc_commit": srtc_rs::provenance::git_commit(),
                "features": { "geometry_3d": cfg!(feature = "geometry_3d") },
                "schemas": {
                    "info": "srtc.info/1",
                    "detector_report": "srtc.detector_report/1",
                },
            });
            if !no_materials {
                let materials: Vec<serde_json::Value> = srtc_rs::physics::materials::materials()
                    .iter()
                    .map(|m| {
                        serde_json::json!({
                            "id": m.id,
                            "name": m.name,
                            "slug": m.slug,
                            "density_g_cm3": m.density_g_cm3,
                        })
                    })
                    .collect();
                let aliases: serde_json::Map<String, serde_json::Value> =
                    srtc_rs::physics::materials::material_aliases()
                        .into_iter()
                        .map(|(key, id)| (key, serde_json::json!(id)))
                        .collect();
                info["materials"] = serde_json::json!(materials);
                info["material_aliases"] = serde_json::Value::Object(aliases);
            }
            if let Some(dir) = data_dir {
                // Which materials each layer of the library holds. A layer that
                // cannot be read is reported as null, not as an error: "is this
                // library usable" is exactly what the caller is asking.
                let usable = |layer| {
                    srtc_rs::library_coverage::usable_ids(&dir, layer)
                        .ok()
                        .flatten()
                };
                info["library"] = serde_json::json!({
                    "data_dir": dir.display().to_string(),
                    "multigroup_material_ids": usable(provenance::DataLayer::Multigroup),
                    "pointwise_material_ids": usable(provenance::DataLayer::Pointwise),
                });
            }
            println!("{}", serde_json::to_string_pretty(&info)?);
        }
        Some(Command::Worker) => worker::serve()?,
        Some(Command::Raytrace { input, output }) => {
            run_raytrace_command(&input, output.as_deref())?;
        }
        #[cfg(feature = "geometry_3d")]
        Some(Command::Mc3d {
            config,
            track_output,
            tally_output,
            vtk_dir,
            debug,
            max_tracks,
            trace_histories,
            histories,
            max_secondary_stack,
            tally_checkpoint_dir,
            tally_checkpoint_interval,
            adjoint_neutrons,
        }) => {
            run_mc3d_command(Mc3dOptions {
                config,
                track_output,
                tally_output,
                vtk_dir,
                debug: debug || cli.debug,
                max_tracks,
                trace_histories,
                histories,
                seed: cli.seed,
                max_secondary_stack,
                tally_checkpoint_dir,
                tally_checkpoint_interval,
                adjoint_neutrons,
                jobs: cli.jobs.unwrap_or_else(default_jobs),
                allow_stale_data,
            })?;
        }
        #[cfg(feature = "geometry_3d")]
        Some(Command::Mc3dBatch {
            run_dirs,
            tracks,
            max_tracks,
        }) => {
            let jobs = cli.jobs.unwrap_or_else(default_jobs);
            run_mc3d_batch(&run_dirs, tracks, |track_output| Mc3dOptions {
                config: "config.toml".into(),
                track_output,
                tally_output: Some("tally.json".into()),
                vtk_dir: None,
                debug: tracks || cli.debug,
                max_tracks,
                trace_histories: None,
                histories: None,
                seed: cli.seed,
                max_secondary_stack: None,
                tally_checkpoint_dir: None,
                tally_checkpoint_interval: 5000,
                adjoint_neutrons: false,
                jobs,
                allow_stale_data,
            })?;
        }
        None => {
            let input = cli
                .input
                .context("missing input deck; use -i/--input or `srtc run <deck>`")?;
            let echo_csv_to_stdout = cli.output.is_none();
            run_case(RunOptions {
                input,
                output: cli.output,
                histories_per_bin: cli.histories_per_bin,
                seed: cli.seed.unwrap_or(DEFAULT_SEED),
                depth_g_cm2: cli.depth_g_cm2,
                spectrum_csv: cli.spectrum_csv,
                legacy_spectrum_output: None,
                echo_csv_to_stdout,
                debug: cli.debug,
                sampling: cli.sampling,
                allow_stale_data,
            })?;
        }
    }
    Ok(())
}

fn run_case(options: RunOptions) -> Result<()> {
    let mut cfg = read_config(&options.input)?;
    if let Some(path) = options.spectrum_csv {
        cfg.source.spectrum_csv = path.to_string_lossy().to_string();
    }

    match cfg.transport.method {
        TransportMethod::Mc3dForward => {
            anyhow::bail!(
                "transport method MC3D_FORWARD uses the 3D Monte Carlo engine; run:\n  \
                 cargo run --features geometry_3d -- mc3d --config examples/mc3d_forward/slab_space.toml\n\
                 See examples/README.md and docs/mc3d-3d-transport.md"
            );
        }
        TransportMethod::Mc3dAdjoint => {
            anyhow::bail!(
                "transport method MC3D_ADJOINT uses the 3D Monte Carlo engine; run:\n  \
                 cargo run --features geometry_3d -- mc3d --config examples/mc3d_adjoint/mc3d_demo.toml\n\
                 See examples/README.md and docs/mc3d-3d-transport.md"
            );
        }
        TransportMethod::Raytrace => {
            return run_raytrace_from_config(&cfg, None, options.output.as_deref());
        }
        _ => {}
    }

    build_missing_if_asked(
        Path::new(&cfg.physics.data_dir),
        &collect_run_material_ids(&cfg)?,
        &[provenance::DataLayer::Pointwise],
    )?;

    // 1D forward MC reads the pointwise tables and nothing else, so a stale
    // multigroup file beside them is none of this run's business.
    check_physics_data(
        Path::new(&cfg.physics.data_dir),
        &[provenance::DataLayer::Pointwise],
        options.allow_stale_data,
    )?;

    let sampling = options.sampling.unwrap_or(cfg.transport.sampling);
    let mut history_count = cfg.transport.histories.unwrap_or(options.histories_per_bin);
    if options.debug {
        eprintln!("srtc debug: using {DEBUG_HISTORIES_PER_BIN} histories per spectrum bin");
        history_count = DEBUG_HISTORIES_PER_BIN;
    } else {
        match sampling {
            HistorySamplingMode::FixedPerBin => eprintln!(
                "srtc: forward MC with {history_count} histories per spectrum bin ({sampling})"
            ),
            HistorySamplingMode::Population => eprintln!(
                "srtc: forward MC with {history_count} total sampled histories per primary ({sampling})"
            ),
        }
    }

    let layers = &cfg.geometry.layers;
    if cfg.transport.geometry == TransportGeometry::Spherical4Pi
        && cfg
            .source
            .particle_sources()?
            .iter()
            .any(|s| s.particle == ParticleKind::Electron)
        && is_mixed_shield(layers.iter().map(|l| (l.material, l.thickness_g_cm2)))
    {
        eprintln!("srtc: warning: {MIXED_SHIELD_WARNING}");
    }

    let engine = TransportEngine::new(cfg.clone())?;
    let result = engine.run(RunRequest {
        shield_depth_g_cm2: options.depth_g_cm2,
        history_count,
        sampling,
        seed: options.seed,
        debug: options.debug,
    })?;

    let paths = resolve_run_output(&options.input, options.output.as_deref(), options.debug)?;
    write_run_outputs(
        &paths,
        &options.input,
        &cfg,
        options.depth_g_cm2,
        history_count,
        sampling,
        options.seed,
        &result,
    )?;

    if options.debug {
        let material_ids = collect_run_material_ids(&cfg)?;
        let mg = MultigroupData::load(Path::new(&cfg.physics.data_dir))?;
        write_debug_artifacts(
            &cfg,
            engine.tables(),
            &mg,
            &material_ids,
            result.debug_stats.as_ref(),
            result.debug_spectrum_samples.as_ref(),
            sampling,
            history_count,
            &paths.dir,
        )?;
    }

    if let Some(path) = options.legacy_spectrum_output {
        write_spectrum_rows(&path, options.depth_g_cm2, &result.spectrum_rows)?;
        eprintln!("Wrote {}", path.display());
    }

    if options.echo_csv_to_stdout {
        print_dose_csv_row(options.depth_g_cm2, &result);
    }

    eprintln!("Wrote {}", paths.summary.display());
    eprintln!("Wrote {}", paths.dose_csv.display());
    eprintln!("Wrote {}", paths.spectrum_csv.display());
    Ok(())
}

fn resolve_run_output(input: &Path, output: Option<&Path>, debug: bool) -> Result<RunOutputPaths> {
    let (mut dir, stem) = output_stem(input, output);
    if debug {
        dir = append_debug_suffix(dir);
    }
    let paths = RunOutputPaths {
        dir: dir.clone(),
        summary: dir.join(format!("{stem}.out")),
        dose_csv: dir.join(format!("{stem}_dose.out")),
        spectrum_csv: dir.join(format!("{stem}_spectrum.out")),
        ddd_csv: dir.join(format!("{stem}_ddd.csv")),
        multipliers_csv: dir.join(format!("{stem}_multipliers.csv")),
    };

    fs::create_dir_all(&paths.dir)
        .with_context(|| format!("creating output directory {}", paths.dir.display()))?;
    Ok(paths)
}

fn append_debug_suffix(dir: PathBuf) -> PathBuf {
    let name = dir.file_name().and_then(|s| s.to_str()).unwrap_or("run");
    if name.ends_with("_debug") {
        dir
    } else {
        dir.with_file_name(format!("{name}_debug"))
    }
}

fn output_stem(input: &Path, output: Option<&Path>) -> (PathBuf, String) {
    match output {
        None => {
            let stem = input
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("run")
                .to_string();
            (PathBuf::from("output").join(&stem), stem)
        }
        Some(path) if looks_like_output_file(path) => {
            let dir = path
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .unwrap_or(Path::new("."))
                .to_path_buf();
            let stem = path
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("results")
                .to_string();
            (dir, stem)
        }
        Some(path) => {
            let stem = path
                .file_name()
                .and_then(|s| s.to_str())
                .unwrap_or("run")
                .to_string();
            (path.to_path_buf(), stem)
        }
    }
}

fn looks_like_output_file(path: &Path) -> bool {
    path.extension()
        .and_then(|ext| ext.to_str())
        .is_some_and(|ext| {
            matches!(
                ext.to_ascii_lowercase().as_str(),
                "out" | "txt" | "csv" | "dat" | "log"
            )
        })
}

fn write_run_outputs(
    paths: &RunOutputPaths,
    input: &Path,
    cfg: &SimulationConfig,
    depth_g_cm2: f64,
    history_count: u64,
    sampling: HistorySamplingMode,
    seed: u64,
    result: &RunResult,
) -> Result<()> {
    write_dose_csv(&paths.dose_csv, depth_g_cm2, result)?;
    write_spectrum_rows(&paths.spectrum_csv, depth_g_cm2, &result.spectrum_rows)?;
    write_ddd_for_run(paths, cfg, depth_g_cm2, result)?;
    write_multipliers_for_run(paths, cfg, depth_g_cm2, result)?;
    write_summary_out(
        &paths.summary,
        input,
        cfg,
        depth_g_cm2,
        history_count,
        sampling,
        seed,
        result,
        paths,
    )
}

fn write_summary_out(
    path: &Path,
    input: &Path,
    cfg: &SimulationConfig,
    depth_g_cm2: f64,
    history_count: u64,
    sampling: HistorySamplingMode,
    seed: u64,
    result: &RunResult,
    paths: &RunOutputPaths,
) -> Result<()> {
    let mut file = fs::File::create(path)
        .with_context(|| format!("writing summary output {}", path.display()))?;

    writeln!(file, "SRTC-RS run summary")?;
    writeln!(file, "====================")?;
    writeln!(file)?;
    writeln!(file, "Input file: {}", input.display())?;
    writeln!(file, "Output directory: {}", paths.dir.display())?;
    writeln!(file, "Shield depth (g/cm2): {depth_g_cm2:.6}")?;
    writeln!(file, "History count: {history_count}")?;
    writeln!(file, "History sampling: {sampling}")?;
    match sampling {
        HistorySamplingMode::FixedPerBin if cfg.transport.method == TransportMethod::MonteCarlo => {
            writeln!(
                file,
                "  (forward MC: {history_count} stratified histories in each spectrum energy bin; energy sampled within bin)"
            )?;
        }
        HistorySamplingMode::Population if cfg.transport.method == TransportMethod::MonteCarlo => {
            writeln!(
                file,
                "  (forward MC: {history_count} total histories per primary; bins chosen proportional to integrated fluence)"
            )?;
        }
        _ => {}
    }
    writeln!(file, "Total MC histories: {}", result.histories)?;
    writeln!(file, "Random seed: {seed}")?;
    writeln!(file, "Transport method: {}", cfg.transport.method)?;
    writeln!(file)?;
    writeln!(file, "Primary sources:")?;
    for spec in cfg.source.particle_sources()? {
        if spec.spectrum_csv.is_empty() || spec.spectrum_csv.eq_ignore_ascii_case("inline") {
            writeln!(
                file,
                "  {} inline ({} tabulated points)",
                spec.particle,
                spec.inline_spectrum.len()
            )?;
        } else {
            writeln!(file, "  {} file: {}", spec.particle, spec.spectrum_csv)?;
        }
    }
    if cfg.geometry.layers.is_empty() {
        writeln!(file, "Shield material: {}", cfg.geometry.shield_material)?;
    } else {
        writeln!(file, "Shield stack:")?;
        for layer in &cfg.geometry.layers {
            writeln!(
                file,
                "  order={} material={} thickness_g_cm2={:.6}",
                layer.order, layer.material, layer.thickness_g_cm2
            )?;
        }
    }
    writeln!(
        file,
        "Detector: {} thickness_cm={:.6} area_cm2={:.6}",
        cfg.geometry.detector_material,
        cfg.geometry.detector_thickness_cm,
        cfg.scoring.detector_area_cm2
    )?;
    writeln!(file, "Transport geometry: {}", cfg.transport.geometry)?;
    if !cfg.geometry.material_densities.is_empty() {
        writeln!(file, "Material densities (g/cm3):")?;
        for (name, density) in &cfg.geometry.material_densities {
            writeln!(file, "  {name}: {density:.6}")?;
        }
    }
    writeln!(file)?;
    writeln!(file, "Tallies")?;
    writeln!(file, "-------")?;
    write_dose_summary(&mut file, result)?;
    writeln!(file)?;
    writeln!(file, "Output files")?;
    writeln!(file, "------------")?;
    writeln!(file, "Summary: {}", paths.summary.display())?;
    writeln!(file, "Dose: {}", paths.dose_csv.display())?;
    writeln!(file, "Spectrum: {}", paths.spectrum_csv.display())?;
    Ok(())
}

fn write_dose_summary(file: &mut fs::File, result: &RunResult) -> Result<()> {
    let std_dev = result
        .dose_std_dev_rad
        .map(|v| format!("{v:.6e}"))
        .unwrap_or_else(|| "nan".to_string());
    writeln!(
        file,
        "Total dose (rad/day): {:.6e}  std_dev: {std_dev}",
        result.dose_rad_day
    )?;
    for particle in [
        ParticleKind::Proton,
        ParticleKind::Neutron,
        ParticleKind::Electron,
        ParticleKind::Photon,
    ] {
        writeln!(
            file,
            "{particle} dose (rad/day): {:.6e}  std_dev: {}",
            dose_for_particle(&result.dose_rows, particle),
            std_dev_for_particle(&result.dose_rows, particle)
        )?;
    }
    writeln!(
        file,
        "Proton peak energy (MeV): {:.6}",
        result.proton_peak_mev.unwrap_or(0.0)
    )?;
    Ok(())
}

fn write_dose_csv(path: &Path, depth_g_cm2: f64, result: &RunResult) -> Result<()> {
    let mut writer = provenance::csv_writer(path)?;
    writer.write_record([
        "depth_g_cm2",
        "dose_rad_day",
        "dose_std_dev_rad",
        "proton_dose_rad_day",
        "proton_dose_std_dev_rad",
        "neutron_dose_rad_day",
        "neutron_dose_std_dev_rad",
        "electron_dose_rad_day",
        "electron_dose_std_dev_rad",
        "photon_dose_rad_day",
        "photon_dose_std_dev_rad",
        "proton_peak_MeV",
        "histories",
    ])?;
    writer.write_record([
        depth_g_cm2.to_string(),
        result.dose_rad_day.to_string(),
        result
            .dose_std_dev_rad
            .map(|v| v.to_string())
            .unwrap_or_else(|| "nan".to_string()),
        dose_for_particle(&result.dose_rows, ParticleKind::Proton).to_string(),
        std_dev_for_particle(&result.dose_rows, ParticleKind::Proton),
        dose_for_particle(&result.dose_rows, ParticleKind::Neutron).to_string(),
        std_dev_for_particle(&result.dose_rows, ParticleKind::Neutron),
        dose_for_particle(&result.dose_rows, ParticleKind::Electron).to_string(),
        std_dev_for_particle(&result.dose_rows, ParticleKind::Electron),
        dose_for_particle(&result.dose_rows, ParticleKind::Photon).to_string(),
        std_dev_for_particle(&result.dose_rows, ParticleKind::Photon),
        result.proton_peak_mev.unwrap_or(0.0).to_string(),
        result.histories.to_string(),
    ])?;
    writer.flush()?;
    Ok(())
}

fn print_dose_csv_row(depth_g_cm2: f64, result: &RunResult) {
    println!("depth_g_cm2,dose_rad_day,dose_std_dev_rad,proton_dose_rad_day,proton_dose_std_dev_rad,neutron_dose_rad_day,neutron_dose_std_dev_rad,electron_dose_rad_day,electron_dose_std_dev_rad,photon_dose_rad_day,photon_dose_std_dev_rad,proton_peak_MeV,histories");
    let std_dev = result
        .dose_std_dev_rad
        .map(|v| format!("{v:.6e}"))
        .unwrap_or_else(|| "nan".to_string());
    println!(
        "{depth_g_cm2:.6},{:.6e},{std_dev},{:.6e},{},{:.6e},{},{:.6e},{},{:.6e},{},{:.6},{}",
        result.dose_rad_day,
        dose_for_particle(&result.dose_rows, ParticleKind::Proton),
        std_dev_for_particle(&result.dose_rows, ParticleKind::Proton),
        dose_for_particle(&result.dose_rows, ParticleKind::Neutron),
        std_dev_for_particle(&result.dose_rows, ParticleKind::Neutron),
        dose_for_particle(&result.dose_rows, ParticleKind::Electron),
        std_dev_for_particle(&result.dose_rows, ParticleKind::Electron),
        dose_for_particle(&result.dose_rows, ParticleKind::Photon),
        std_dev_for_particle(&result.dose_rows, ParticleKind::Photon),
        result.proton_peak_mev.unwrap_or(0.0),
        result.histories
    );
}

fn run_raytrace_command(input: &Path, output: Option<&Path>) -> Result<()> {
    let cfg = read_config(input)?;
    run_raytrace_from_config(&cfg, input.parent(), output)
}

fn run_raytrace_from_config(
    cfg: &SimulationConfig,
    deck_dir: Option<&Path>,
    output: Option<&Path>,
) -> Result<()> {
    use srtc_rs::io::RaytraceMode;
    use srtc_rs::raytrace::{load_curve_for_config, RaytraceRunner};

    let rt_cfg = cfg
        .raytrace
        .as_ref()
        .context("deck missing RAYTRACE card (or TRANSPORT METHOD=RAYTRACE)")?;

    if rt_cfg.mode == RaytraceMode::Spectrum {
        // Spectrum mode transports the deck's SOURCE spectra through every ray's
        // own material segments with the per-material tables, exactly as dose
        // mode does, and writes the fan-averaged transmitted spectra. It used to
        // read a precomputed spectrum-vs-depth table (normally aluminium) at each
        // ray's TOTAL areal density, which treats every material in the scene
        // as the table's material. A configured table is no longer used.
        if rt_cfg.spectrum_curve.is_some() || rt_cfg.spectrum_curve_name.is_some() {
            eprintln!(
                "srtc raytrace: MODE=SPECTRUM now transports the SOURCE spectra through each \
                 material's own tables; the spectrum-vs-depth table on the RAYTRACE card is \
                 not used (it assumes one material at the ray's total g/cm²)"
            );
        }
        let runner = RaytraceRunner::from_config(
            rt_cfg,
            &cfg.geometry,
            &cfg.geometry.layers,
            None,
            cfg.mcnp_geometry.as_ref(),
            deck_dir,
        )?;
        return run_deterministic_raytrace(
            cfg,
            rt_cfg,
            &runner,
            None,
            output,
            RaytraceOutput::Spectrum(rt_cfg.spectrum_particle),
        );
    }

    // Dose mode is ALWAYS the per-material deterministic transport: each ray is
    // walked through its own material segments with that material's range and
    // attenuation tables, interpolated through each segment's thickness. The
    // classic estimator — read one dose-depth curve (an aluminium one, in
    // practice) at the ray's total areal density — treats every material as
    // aluminium of equal g/cm², and is no longer a dose method. A configured
    // curve still rides along as the `curve_dose_rad_day` cross-check column;
    // `DETERMINISTIC=1` on the deck is accepted and now redundant.
    let curve = srtc_rs::raytrace::resolve_curve_path(rt_cfg, &cfg.raytrace_curves)
        .ok()
        .map(|_| load_curve_for_config(rt_cfg, &cfg.raytrace_curves, &cfg.geometry))
        .transpose()?;
    let runner = RaytraceRunner::from_config(
        rt_cfg,
        &cfg.geometry,
        &cfg.geometry.layers,
        curve.as_ref(),
        cfg.mcnp_geometry.as_ref(),
        deck_dir,
    )?;

    run_deterministic_raytrace(
        cfg,
        rt_cfg,
        &runner,
        curve.as_ref(),
        output,
        RaytraceOutput::Dose,
    )
}

/// Which table a deterministic raytrace writes as its primary output.
#[derive(Clone, Copy)]
enum RaytraceOutput {
    /// `MODE=DOSE` (default): the dose row; spectra, LET and thickness as sidecars.
    Dose,
    /// `MODE=SPECTRUM`: the fan-averaged transmitted spectra (only the given
    /// particle when `SPECTRUM_PARTICLE`/`SPECTRUM=` names one, every species
    /// otherwise); the dose row moves to a `.dose.csv` sidecar.
    Spectrum(Option<srtc_rs::physics::ParticleKind>),
}

/// Exit geometry of the raytrace's deterministic engine. A raytrace is a 4π
/// fan from a detector inside its shielding, so electrons and photons take the
/// 1D `Spherical4Pi` exit correction on every ray; without it electrons go
/// straight ahead and read 1.1–44× Geant4 (issue #79,
/// `docs/RAYTRACE_DETERMINISTIC.md`). `SRTC_RAYTRACE_STRAIGHT_AHEAD=1` restores
/// the uncorrected engine, for diagnosis only.
fn raytrace_exit_geometry() -> srtc_rs::io::TransportGeometry {
    if std::env::var("SRTC_RAYTRACE_STRAIGHT_AHEAD").is_ok_and(|v| v == "1") {
        eprintln!(
            "srtc raytrace: SRTC_RAYTRACE_STRAIGHT_AHEAD=1 — electrons carried straight \
             ahead with no scattering correction; electron dose is an over-estimate"
        );
        srtc_rs::io::TransportGeometry::StraightAhead
    } else {
        srtc_rs::io::TransportGeometry::Spherical4Pi
    }
}

/// Deterministic spectrum-transport raytrace (`RAYTRACE … DETERMINISTIC=1`):
/// per-ray material stacks × precomputed CSDA/attenuation tables → transmitted
/// per-species spectra + thin-slab detector dose. The classic curve-lookup dose
/// rides along as `curve_dose_rad_day` when a curve is configured.
fn run_deterministic_raytrace(
    cfg: &SimulationConfig,
    rt_cfg: &srtc_rs::io::RaytraceConfig,
    runner: &srtc_rs::raytrace::RaytraceRunner<'_>,
    curve: Option<&srtc_rs::raytrace::DoseDepthCurve>,
    output: Option<&Path>,
    primary: RaytraceOutput,
) -> Result<()> {
    use srtc_rs::io::Spectrum;
    use srtc_rs::physics::cuts::ParticleCuts;
    use srtc_rs::physics::PhysicsTables;
    use srtc_rs::raytrace::{
        DeterministicEngine, SourceCharacteristics, DEFAULT_CHARACTERISTICS, SPECIES,
    };

    // Every material the rays cross must be in the library before the run.
    {
        let data_dir = Path::new(&cfg.physics.data_dir);
        let mut ids: Vec<u16> = runner.scene_materials().iter().map(|m| m.id()).collect();
        ids.push(cfg.geometry.detector_material.id());
        let layers = [provenance::DataLayer::Pointwise];
        build_missing_if_asked(data_dir, &ids, &layers)?;
        require_built(data_dir, &ids, &layers)?;
    }
    let mut materials: Vec<MaterialKind> = runner.scene_materials().to_vec();
    materials.push(cfg.geometry.detector_material);
    let tables = PhysicsTables::load_for(&cfg.physics.data_dir, &materials).with_context(|| {
        format!(
            "loading physics libraries from '{}' — the raytrace needs \
             PHYSICS DATA_DIR=<data/processed/jendl-5>",
            cfg.physics.data_dir
        )
    })?;
    let specs = cfg.source.particle_sources()?;
    let mut sources = Vec::new();
    for spec in &specs {
        let spectrum = Spectrum::from_spec(spec)?;
        sources.push(SourceCharacteristics::from_spectrum(
            &spectrum,
            spec.particle,
            DEFAULT_CHARACTERISTICS,
        )?);
    }
    let cuts = ParticleCuts::from_transport(&cfg.transport);
    let detector = cfg.geometry.detector_material;
    let detector_areal = cfg.geometry.detector_thickness_cm * cfg.geometry.detector_density_g_cm3();
    let engine = DeterministicEngine::build(
        &tables,
        &runner.scene_materials(),
        detector,
        detector_areal,
        cuts,
        sources,
    )?
    .with_exit_geometry(raytrace_exit_geometry());
    let fan = runner.run_deterministic(&engine)?;
    let averaged = &fan.averaged;
    if let Some(n) = runner.detector_normal {
        eprintln!(
            "srtc raytrace (deterministic): flat detector, normal ({:.3}, {:.3}, {:.3}) — each \
             ray crosses DETECTOR THICKNESS_CM / |cos| of it",
            n.x, n.y, n.z
        );
    }

    let ion_note = if engine.ion_kinds().is_empty() {
        String::new()
    } else {
        format!(", ion {:.3e}", averaged.dose_ion())
    };
    eprintln!(
        "srtc raytrace (deterministic): dose {:.6e} rad/day (p {:.3e}, e {:.3e}, γ {:.3e}, n {:.3e}{}); {} rays, {} distinct paths",
        averaged.dose_rad_day,
        averaged.dose_by_species[0],
        averaged.dose_by_species[1],
        averaged.dose_by_species[2],
        averaged.dose_by_species[3],
        ion_note,
        fan.n_rays,
        fan.unique_paths,
    );

    if fan.mixed_shield_dose_share > 0.1 {
        eprintln!(
            "srtc raytrace: warning: {:.0}% of this dose is {}",
            100.0 * fan.mixed_shield_dose_share,
            MIXED_SHIELD_WARNING
        );
    }

    let (curve_depth_unit, curve_dose_unit) = curve
        .map(|c| (c.units().depth.clone(), c.units().dose.clone()))
        .unwrap_or_else(|| ("-".to_string(), "-".to_string()));
    let curve_dose = fan
        .curve_dose_rad_day
        .map(|d| format!("{d:.6e}"))
        .unwrap_or_default();
    // Solid-angle distribution of shield thickness in mm-Al equivalent: how much
    // of the sky is thinly shielded, which mean/min/max alone cannot answer.
    let thickness = srtc_rs::raytrace::thickness_distribution(runner, 200)?;
    eprintln!(
        "srtc raytrace (deterministic): Al-equivalent shielding — min {:.3} mm, p05 {:.3} mm, \
         median {:.3} mm, mean {:.3} mm; {:.3}% of 4π below 1 mm",
        thickness.min_al_equiv_mm,
        thickness.quantile_mm(0.05),
        thickness.quantile_mm(0.50),
        thickness.mean_al_equiv_mm,
        100.0 * thickness.fraction_below(1.0),
    );

    let csv = format!(
        "dose_rad_day,dose_unit,n_rays,mean_depth_g_cm2,min_depth_g_cm2,max_depth_g_cm2,n_azimuth,n_polar,geometry,curve_depth_unit,curve_dose_unit,method,curve_dose_rad_day,dose_proton,dose_electron,dose_photon,dose_neutron,dose_ion,unique_paths,frac_below_1mm_al,min_al_equiv_mm,p05_al_equiv_mm,p50_al_equiv_mm,mean_al_equiv_mm,mixed_shield_dose_share\n\
         {:.6e},rad/day,{},{:.6e},{:.6e},{:.6e},{},{},{:?},{},{},deterministic,{},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.4}\n",
        averaged.dose_rad_day,
        fan.n_rays,
        fan.mean_depth_g_cm2,
        fan.min_depth_g_cm2,
        fan.max_depth_g_cm2,
        rt_cfg.n_azimuth,
        rt_cfg.n_polar,
        rt_cfg.geometry,
        curve_depth_unit,
        curve_dose_unit,
        curve_dose,
        averaged.dose_by_species[0],
        averaged.dose_by_species[1],
        averaged.dose_by_species[2],
        averaged.dose_by_species[3],
        averaged.dose_ion(),
        fan.unique_paths,
        thickness.fraction_below(1.0),
        thickness.min_al_equiv_mm,
        thickness.quantile_mm(0.05),
        thickness.quantile_mm(0.50),
        thickness.mean_al_equiv_mm,
        fan.mixed_shield_dose_share,
    );

    let mut spectra_csv = String::from("particle,bin_low_MeV,bin_high_MeV,fluence\n");
    let grid = engine.grid();
    for sp in SPECIES {
        let spectrum = &averaged.spectra[sp.index()];
        if spectrum.iter().all(|v| *v <= 0.0) {
            continue;
        }
        for (b, fluence) in spectrum.iter().enumerate() {
            spectra_csv.push_str(&format!(
                "{},{:.6e},{:.6e},{:.6e}\n",
                sp.kind(),
                grid.low(b),
                grid.high(b),
                fluence,
            ));
        }
    }
    // Ion rows use the same schema; the particle column is already free-form
    // (`ParticleKind`'s Display renders heavy ions as e.g. `Fe56`).
    for (idx, kind) in engine.ion_kinds().iter().enumerate() {
        let spectrum = &averaged.ion_spectra[idx];
        if spectrum.iter().all(|v| *v <= 0.0) {
            continue;
        }
        for (b, fluence) in spectrum.iter().enumerate() {
            spectra_csv.push_str(&format!(
                "{},{:.6e},{:.6e},{:.6e}\n",
                kind,
                grid.low(b),
                grid.high(b),
                fluence,
            ));
        }
    }

    // LET spectrum: differential (per bin) and integral (at or above the bin's
    // lower edge). Silicon, keV/µm — see `raytrace::let_spectrum`. Only written
    // when something charged actually arrived.
    let let_grid = engine.let_grid();
    let let_csv = if averaged.let_diff.iter().any(|v| *v > 0.0) {
        let integral = let_grid.integral_above(&averaged.let_diff);
        let mut s = String::from(
            "let_low_keV_um,let_high_keV_um,flux_per_cm2_day,integral_flux_above_per_cm2_day\n",
        );
        for b in 0..let_grid.n_bins() {
            if averaged.let_diff[b] <= 0.0 && integral[b] <= 0.0 {
                continue;
            }
            s.push_str(&format!(
                "{:.6e},{:.6e},{:.6e},{:.6e}\n",
                let_grid.low(b),
                let_grid.high(b),
                averaged.let_diff[b],
                integral[b],
            ));
        }
        Some(s)
    } else {
        None
    };

    if let RaytraceOutput::Spectrum(only) = primary {
        // The spectrum-mode schema: one row per bin per species, with the fan
        // statistics repeated on every row (as the table-lookup mode wrote).
        let mut out = String::from(
            "particle,bin_low_MeV,bin_high_MeV,fluence,n_rays,mean_depth_g_cm2,min_depth_g_cm2,max_depth_g_cm2,n_azimuth,n_polar,geometry\n",
        );
        let rows = SPECIES
            .iter()
            .map(|sp| (sp.kind(), &averaged.spectra[sp.index()]))
            .chain(
                engine
                    .ion_kinds()
                    .iter()
                    .enumerate()
                    .map(|(i, k)| (*k, &averaged.ion_spectra[i])),
            );
        let mut wrote = false;
        for (kind, spectrum) in rows {
            if only.is_some_and(|p| p != kind) || spectrum.iter().all(|v| *v <= 0.0) {
                continue;
            }
            wrote = true;
            for (b, fluence) in spectrum.iter().enumerate() {
                out.push_str(&format!(
                    "{},{:.6e},{:.6e},{:.6e},{},{:.6e},{:.6e},{:.6e},{},{},{:?}\n",
                    kind,
                    grid.low(b),
                    grid.high(b),
                    fluence,
                    fan.n_rays,
                    fan.mean_depth_g_cm2,
                    fan.min_depth_g_cm2,
                    fan.max_depth_g_cm2,
                    rt_cfg.n_azimuth,
                    rt_cfg.n_polar,
                    rt_cfg.geometry,
                ));
            }
        }
        if !wrote {
            anyhow::bail!(
                "MODE=SPECTRUM: nothing of {} reached the detector (check the SOURCE spectra \
                 and SPECTRUM_PARTICLE)",
                only.map_or("any species".to_string(), |p| p.to_string())
            );
        }
        match output {
            Some(path) => {
                if let Some(parent) = path.parent() {
                    if !parent.as_os_str().is_empty() {
                        fs::create_dir_all(parent)?;
                    }
                }
                fs::write(path, &out)?;
                eprintln!("srtc raytrace: wrote spectrum {}", path.display());
                let dose_path = path.with_extension("dose.csv");
                fs::write(&dose_path, &csv)?;
                eprintln!("srtc raytrace: wrote dose {}", dose_path.display());
                if let Some(let_csv) = &let_csv {
                    fs::write(path.with_extension("let.csv"), let_csv)?;
                }
                fs::write(path.with_extension("thickness.csv"), thickness.to_csv())?;
            }
            None => print!("{out}"),
        }
        return Ok(());
    }

    if let Some(path) = output {
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent)?;
            }
        }
        fs::write(path, &csv)?;
        eprintln!("srtc raytrace: wrote {}", path.display());
        let spec_path = path.with_extension("spectra.csv");
        fs::write(&spec_path, &spectra_csv)?;
        eprintln!("srtc raytrace: wrote spectra {}", spec_path.display());
        if let Some(let_csv) = &let_csv {
            let let_path = path.with_extension("let.csv");
            fs::write(&let_path, let_csv)?;
            eprintln!("srtc raytrace: wrote LET spectrum {}", let_path.display());
        }
        let thickness_path = path.with_extension("thickness.csv");
        fs::write(&thickness_path, thickness.to_csv())?;
        eprintln!(
            "srtc raytrace: wrote thickness distribution {}",
            thickness_path.display()
        );
    } else {
        print!("{csv}");
    }
    Ok(())
}

/// `--format oltaris|creme96` → an explicit format, `None` → detect from content.
fn parse_hi_format(value: Option<&str>) -> Result<Option<HiEnvFormat>> {
    value
        .map(str::trim)
        .filter(|s| !s.is_empty() && !s.eq_ignore_ascii_case("auto"))
        .map(<HiEnvFormat as std::str::FromStr>::from_str)
        .transpose()
}

/// `--species Fe56,O16,alpha` → the names to keep; empty/absent → all of them.
fn parse_species_list(value: Option<&str>) -> Vec<String> {
    value
        .map(|s| {
            s.split(',')
                .map(|t| t.trim().to_string())
                .filter(|t| !t.is_empty())
                .collect()
        })
        .unwrap_or_default()
}

/// Dump a heavy-ion environment file as JSON on stdout.
///
/// Shape: `{ "file", "format", "flux_note", "species": [{ "name", "z", "a",
/// "particle", "points": [{ "energy_mev", "value", "let_si_kev_um"? }],
/// "integral" }] }`. Energies are TOTAL MeV (both supported formats write a
/// per-nucleon axis; `io::hi_env` converts, dividing the differential flux by A
/// to match), which is what `SPECTRUM` cards and the transport engines expect.
///
/// `format`/`flux_note` say which reader ran and under what unit convention the
/// file was interpreted — for CREME96 that convention carries a ~10² conversion
/// factor, so it is reported rather than assumed silently.
///
/// `--with-let` adds silicon LET per point so the viewer can plot flux against
/// LET. That deliberately lives here rather than in the front end: LET is
/// stopping power, and there is exactly one stopping-power implementation.
fn run_hi_environment(
    file: &Path,
    format: Option<HiEnvFormat>,
    with_let: bool,
    data_dir: &Path,
) -> Result<()> {
    use srtc_rs::io::hi_env::{integrate_flux, load_hi_environment};

    let parsed = load_hi_environment(file, format)?;
    // Stopping-only: LET is dE/dx and nothing else, and this runs on the viewer's
    // interactive path (every environment selection subprocesses it). Loading the
    // full library set here read and parsed 67 MB — 96% of the command's runtime —
    // to answer a question that needs 2.7 MB of `em_stopping.h5`.
    let tables = if with_let {
        Some(
            PhysicsTables::load_stopping_only(data_dir).with_context(|| {
                format!(
                    "loading stopping tables from {} (needed for --with-let)",
                    data_dir.display()
                )
            })?,
        )
    } else {
        None
    };

    let mut species = Vec::new();
    for spectrum in &parsed.species {
        let ion = spectrum.particle.to_ion();
        let points: Vec<serde_json::Value> = spectrum
            .points
            .iter()
            .map(|p| {
                let mut obj = serde_json::json!({
                    "energy_mev": p.energy_mev,
                    "value": p.value,
                });
                if let Some(tables) = &tables {
                    if let Some(l) =
                        srtc_rs::raytrace::let_si_kev_um(tables, spectrum.particle, p.energy_mev)
                    {
                        obj["let_si_kev_um"] = serde_json::json!(l);
                    }
                }
                obj
            })
            .collect();
        species.push(serde_json::json!({
            "name": spectrum.name,
            "z": ion.z,
            "a": ion.a,
            "particle": spectrum.particle.to_string(),
            "integral": integrate_flux(&spectrum.points),
            "points": points,
        }));
    }

    let out = serde_json::json!({
        "file": file.display().to_string(),
        "format": parsed.format.as_str(),
        "flux_note": parsed.flux_note,
        "energy_unit": "MeV (total, not per nucleon)",
        "flux_unit": "#/cm²/MeV/day",
        "species": species,
    });
    println!("{}", serde_json::to_string(&out)?);
    Ok(())
}

/// Options for the feature-gated 3D Monte Carlo subcommand.
#[cfg(feature = "geometry_3d")]
struct Mc3dOptions {
    config: PathBuf,
    track_output: Option<PathBuf>,
    tally_output: Option<PathBuf>,
    vtk_dir: Option<PathBuf>,
    debug: bool,
    max_tracks: usize,
    /// Forward runs: number of primary histories to trace in full (primary +
    /// whole secondary cascade). `None` keeps the legacy per-species quota.
    trace_histories: Option<usize>,
    histories: Option<usize>,
    /// `None` ⇒ `--seed` was not given, so the config's own `seed` applies.
    seed: Option<u64>,
    max_secondary_stack: Option<usize>,
    tally_checkpoint_dir: Option<PathBuf>,
    tally_checkpoint_interval: usize,
    /// `--adjoint-neutrons`: transport neutrons in an adjoint run.
    adjoint_neutrons: bool,
    jobs: usize,
    /// Transport even if the physics library this build reads has been disowned.
    allow_stale_data: bool,
}

/// Run the 3D Monte Carlo workflow, optionally writing debug tracks + tally.
#[cfg(feature = "geometry_3d")]
/// Coupled multigroup structure for the tally JSON: per-group midpoint energy [MeV] and
/// linear width [MeV], plus block sizes. Combined-group order is electron, then photon,
/// then hadron (matching the flux vector), so the viewer can plot flux by species.
fn group_structure_json(mg: &MultigroupData) -> serde_json::Value {
    use serde_json::json;
    // Every material of a library is on the same group mesh, so any of them
    // gives the layout. A library without aluminium used to give `null` (#35).
    let Some(m) = mg
        .material(srtc_rs::physics::MaterialKind::Al.id())
        .or_else(|| mg.materials.first().map(|m| m.as_ref()))
    else {
        return json!(null);
    };
    let mut energy: Vec<f64> = Vec::new();
    let mut width: Vec<f64> = Vec::new();
    for (gs, n) in [
        (MultigroupData::electron_structure(m), m.n_e()),
        (MultigroupData::photon_structure(m), m.n_g()),
        (MultigroupData::hadron_structure(m), m.n_h()),
        (MultigroupData::neutron_structure(m), m.n_n()),
        (MultigroupData::alpha_structure(m), m.n_alpha()),
        (MultigroupData::he3_structure(m), m.n_he3()),
        (MultigroupData::deuteron_structure(m), m.n_deuteron()),
        (MultigroupData::triton_structure(m), m.n_triton()),
    ] {
        for g in 0..n {
            let (lo, hi) = gs.group_bounds(g);
            energy.push(gs.midpoint_energy(g) / 1.0e6);
            width.push((hi - lo).abs() / 1.0e6);
        }
    }
    json!({
        "energy_mev": energy,
        "width_mev": width,
        "n_electron": m.n_e(),
        "n_photon": m.n_g(),
        "n_hadron": m.n_h(),
        "n_neutron": m.n_n(),
        "n_alpha": m.n_alpha(),
        "n_he3": m.n_he3(),
        "n_deuteron": m.n_deuteron(),
        "n_triton": m.n_triton(),
    })
}

/// Fold every detector's electron block into an incident charging current density
/// and attach it to the tally JSON as a per-detector `charging` object.
///
/// Applied to any detector that tallied a flux spectrum, not just point detectors:
/// the fold is a sum over a vector the run already produced, and a volumetric
/// detector's average electron flux is a legitimate (if coarser) charging figure for
/// the cell. A detector with no flux array — a pure-adjoint point detector, whose
/// score is dose and whose `flux` is empty — gets no `charging` key rather than a
/// zero, because "no electrons" and "this run does not estimate flux here" are
/// different statements.
#[cfg(feature = "geometry_3d")]
fn attach_charging(
    v: &mut serde_json::Value,
    mg: &MultigroupData,
    emin_mev: f64,
    averaging_days: f64,
) {
    let Some(m) = mg.material(srtc_rs::physics::MaterialKind::Al.id()) else {
        return;
    };
    let n_electron = m.n_e();
    let energy: Vec<f64> = match v["groups"]["energy_mev"].as_array() {
        Some(a) => a.iter().filter_map(serde_json::Value::as_f64).collect(),
        None => return,
    };
    let Some(dets) = v["detectors"].as_array_mut() else {
        return;
    };
    for d in dets {
        let flux: Vec<f64> = match d["flux"].as_array() {
            Some(a) => a.iter().filter_map(serde_json::Value::as_f64).collect(),
            None => continue,
        };
        if let Some(c) = srtc_rs::charging::electron_current_density(
            &flux,
            &energy,
            n_electron,
            emin_mev,
            averaging_days,
        ) {
            d["charging"] = serde_json::json!(c);
        }
    }
}

/// Top of the multigroup energy mesh [MeV] for `species`, from the reference
/// (Al) material. Every material in a library shares the group structure.
#[cfg(feature = "geometry_3d")]
fn multigroup_ceiling_mev(
    mg: &MultigroupData,
    species: srtc_rs::physics::ParticleKind,
) -> Option<f64> {
    let m = mg.material(srtc_rs::physics::MaterialKind::Al.id())?;
    let (gs, _, n) = MultigroupData::species_block(m, species).ok()?;
    (n > 0).then(|| {
        (0..n)
            .map(|g| {
                let (lo, hi) = gs.group_bounds(g);
                lo.max(hi) / 1.0e6
            })
            .fold(f64::NEG_INFINITY, f64::max)
    })
}

/// Whether an already-read multigroup library can serve `material_ids` as is:
/// non-empty, every material on the first one's group mesh with a neutron block
/// the size of the hadron block, and every id present. The same conditions
/// `srtc_data`'s coverage check applies (it derives the expected mesh from the
/// first material too) — restated here so `run_mc3d_command` can decide from
/// the read it already has instead of paying for two more.
#[cfg(feature = "geometry_3d")]
fn multigroup_library_covers(
    materials: &[srtc_data::MultigroupMatrices],
    material_ids: &[u16],
) -> bool {
    let Some(first) = materials.first() else {
        return false;
    };
    let mesh_ok = |b: &[f64]| b.len() >= 2 && b[0] > b[b.len() - 1] && b[b.len() - 1] > 0.0;
    mesh_ok(&first.group_bounds_e)
        && mesh_ok(&first.group_bounds_g)
        && mesh_ok(&first.group_bounds_hadron)
        && materials.iter().all(|m| {
            m.n_h() == first.n_h()
                && m.n_e() == first.n_e()
                && m.n_g() == first.n_g()
                && m.n_n() == first.n_n()
                // Light-ion blocks (helium: schema 2, d / t: schema 3) on the
                // proton mesh, like neutrons.
                && m.n_alpha() == first.n_h()
                && m.n_he3() == first.n_h()
                && m.n_deuteron() == first.n_h()
                && m.n_triton() == first.n_h()
        })
        && material_ids
            .iter()
            .all(|id| materials.iter().any(|m| m.material_id == *id))
}

/// What a 3D run reads before its first history: the geometry with its meshes, and
/// the parts of the physics library it uses. Several seconds on a CAD model, so
/// `srtc mc3d-batch` keeps it from one run to the next.
#[cfg(feature = "geometry_3d")]
struct Mc3dInputs {
    /// Text of the deck `geometry` was read from.
    deck: String,
    /// Its folder, when the deck names a mesh file relative to it.
    deck_dir: Option<PathBuf>,
    xs_path: PathBuf,
    geometry: geometry::Geometry,
    mg: srtc_rs::adjoint::MultigroupData,
    stopping: srtc_rs::physics::PhysicsTables,
}

#[cfg(feature = "geometry_3d")]
impl Mc3dInputs {
    /// Whether these are the inputs `config` asks for. The deck is compared by its
    /// text, so runs that each carry their own copy of one deck share it.
    fn serves(&self, config: &srtc_rs::mc3d::config::TransportConfig) -> Result<bool> {
        if self.xs_path != config.xs_path {
            return Ok(false);
        }
        let responses = mc3d_response_materials(config);
        if !responses.into_iter().all(|m| self.stopping.holds(m)) {
            return Ok(false);
        }
        let (deck, deck_dir) = read_mc3d_deck(&config.geometry_path)?;
        Ok(deck == self.deck && deck_dir == self.deck_dir)
    }
}

/// The materials a 3D run's dose and damage responses are folded for, which need
/// not be in its geometry. A name that is not a material is reported where the
/// response is built.
#[cfg(feature = "geometry_3d")]
fn mc3d_response_materials(
    config: &srtc_rs::mc3d::config::TransportConfig,
) -> Vec<srtc_rs::physics::MaterialKind> {
    let dose = config.weight.detector_response_material.iter();
    let dose = dose.filter_map(|m| m.parse().ok());
    let damage = config.displacement_damage.materials.iter();
    let damage = damage.filter_map(|m| srtc_rs::damage::resolve_damage_cell(m).ok());
    dose.chain(damage.map(|cell| cell.kind)).collect()
}

/// A deck's text, and its folder when that decides which mesh files it means.
#[cfg(feature = "geometry_3d")]
fn read_mc3d_deck(path: &Path) -> Result<(String, Option<PathBuf>)> {
    let deck =
        fs::read_to_string(path).with_context(|| format!("reading geometry {}", path.display()))?;
    let relative_mesh = deck
        .split_whitespace()
        .filter_map(|w| w.strip_prefix("file="))
        .any(|f| !Path::new(f.trim_matches('"')).is_absolute());
    let dir = if relative_mesh {
        path.canonicalize()?.parent().map(PathBuf::from)
    } else {
        None
    };
    Ok((deck, dir))
}

/// Read and check everything in [`Mc3dInputs`], building multigroup data for a
/// material the library lacks.
#[cfg(feature = "geometry_3d")]
fn load_mc3d_inputs(
    config: &srtc_rs::mc3d::config::TransportConfig,
    opts: &Mc3dOptions,
) -> Result<Mc3dInputs> {
    use srtc_rs::adjoint::MultigroupData;
    let (deck, deck_dir) = read_mc3d_deck(&config.geometry_path)?;
    let mut geometry = geometry::parse_geometry_file(&config.geometry_path).map_err(|e| {
        anyhow::anyhow!("parsing geometry {}: {e:?}", config.geometry_path.display())
    })?;
    srtc_rs::cell_materials::require_cell_materials(&geometry, |_| false)
        .with_context(|| format!("geometry {}", config.geometry_path.display()))?;
    srtc_rs::cell_materials::require_own_written_densities(&deck, &geometry)
        .with_context(|| format!("geometry {}", config.geometry_path.display()))?;

    // A library that is not there is refused before anything can build one.
    require_physics_library(&config.xs_path, &opts.config)?;

    // Every material the geometry uses must be in the library before the run:
    // `MultigroupXs::matrices` would otherwise use the DEFAULT material's cross
    // sections, so an argon sphere was once transported as aluminium.
    // Material 0 is void, which has no cross sections by definition.
    let geometry_material_ids = srtc_rs::cell_materials::material_ids(&geometry);
    // The check reads HEADERS only (ids and meshes); the engine below then loads
    // just the materials this run uses. With the 79-material standard library a
    // full read decoded 3.4 GB of matrices to transport a two-material demo, 34 s
    // and 10.9 GB peak (docs/EFFICIENCY_CAMPAIGN.md P2, finding 2).
    let mg_file = config.xs_path.join("multigroup_coupled.h5");
    let layers = [
        provenance::DataLayer::Multigroup,
        provenance::DataLayer::Pointwise,
    ];
    build_missing_if_asked(&config.xs_path, &geometry_material_ids, &layers)?;
    require_built(&config.xs_path, &geometry_material_ids, &layers)?;
    if !geometry_material_ids.is_empty() {
        let library = srtc_data::read_multigroup_headers(&mg_file)?;
        anyhow::ensure!(
            multigroup_library_covers(&library, &geometry_material_ids),
            "the materials in {} are not all on one energy mesh, or were built by an older \
             version. Rebuild it: `./scripts/refresh_physics_data.sh`",
            mg_file.display()
        );
    }

    // Both layers, because a 3D run reads both: multigroup carries the transport
    // operator, and the pointwise tables below drive the volumetric dose and LET
    // tallies. Checked here rather than at the top of the command so the
    // on-demand material build above gets its chance first — it re-stamps the
    // multigroup layer, and refusing a run that was about to fix itself would be
    // a gate arguing with a repair.
    // Macroscopic cross sections from the coupled multigroup matrices, plus the
    // stopping-power tables that drive volumetric dose/LET.
    //
    // Only the materials this run can touch: the geometry's, plus aluminium, the
    // reference material the tally JSON's group structure, the charging fold,
    // the NIEL response and the mesh ceiling are read from (every material
    // shares the mesh). Anything else is never looked up.
    let mut wanted = geometry_material_ids.clone();
    wanted.push(srtc_rs::physics::MaterialKind::Al.id());
    let load = || -> (Result<MultigroupData>, Result<PhysicsTables>) {
        let mg = match MultigroupData::load_only(&mg_file, &wanted) {
            Ok(mg) if !geometry_material_ids.is_empty() => Ok(mg),
            _ => MultigroupData::load(&config.xs_path),
        };
        let mut materials = mc3d_response_materials(config);
        let ids = wanted.iter().copied();
        materials.extend(ids.filter_map(|id| srtc_rs::physics::MaterialKind::from_id(id).ok()));
        (mg, PhysicsTables::load_for_3d(&config.xs_path, &materials))
    };
    // Hashing the library takes seconds, as long as loading it, so the two run
    // side by side. Nothing loaded is used, and no load error is reported,
    // until the check has passed: a truncated file must be named as that.
    let (check, (mg, stopping)) = std::thread::scope(|s| {
        let check = s.spawn(|| {
            check_physics_data(
                &config.xs_path,
                &[
                    provenance::DataLayer::Multigroup,
                    provenance::DataLayer::Pointwise,
                ],
                opts.allow_stale_data,
            )
        });
        let loaded = load();
        let check = check
            .join()
            .unwrap_or_else(|panic| std::panic::resume_unwind(panic));
        (check, loaded)
    });
    check?;
    let mg = mg?;

    // Refuse to transport a material the library does not have.
    //
    // `MultigroupXs::matrices` falls back to the DEFAULT material when an id is
    // missing, so a geometry made of air was silently transported as aluminium
    // and reported a dose as if nothing were wrong. On a developer machine the
    // on-demand build above covers this; in the deployed container it cannot —
    // the raw ENDF inputs are deliberately not in the image (7.2 GB), so
    // `synthesis_inputs_available` is false and the build is skipped with a
    // warning. A warning is not enough for an answer that is wrong rather than
    // imprecise: fail the run and name the material.
    {
        let missing: Vec<u16> = geometry_material_ids
            .iter()
            .copied()
            .filter(|id| mg.material(*id).is_none())
            .collect();
        if !missing.is_empty() {
            let names: Vec<String> = missing
                .iter()
                .map(|id| match srtc_rs::physics::MaterialKind::from_id(*id) {
                    Ok(m) => format!("{id} ({m:?})"),
                    Err(_) => id.to_string(),
                })
                .collect();
            anyhow::bail!(
                "the geometry uses material(s) {} which have no multigroup data in \
                 {}. Transporting them would silently substitute the DEFAULT \
                 material's cross sections — a wrong answer, not an imprecise one — \
                 so this run is refused. Fix: `srtc data build-multigroup \
                 --materials <slug> --merge --out {}` (needs the raw nuclear data, \
                 which is not present in the container image), or pick a material \
                 the library already carries.",
                names.join(", "),
                config.xs_path.display(),
                config.xs_path.display(),
            );
        }
    }
    // `require_physics_library` has already established the file exists, so a
    // failure here is a library that cannot be read. It used to be a warning
    // that dose and LET tallies would be zero, on a run that then reported them.
    let stopping = stopping.with_context(|| {
        format!(
            "reading the stopping-power tables in {}",
            config.xs_path.display()
        )
    })?;
    srtc_rs::cell_density::apply_cell_densities(&mut geometry)
        .with_context(|| format!("geometry {}", config.geometry_path.display()))?;
    Ok(Mc3dInputs {
        deck,
        deck_dir,
        xs_path: config.xs_path.clone(),
        geometry,
        mg,
        stopping,
    })
}

/// Run several 3D configs in one process, each from its own folder, exactly as
/// `srtc mc3d --config config.toml --tally-output tally.json` would run there.
/// Runs that share a deck and a library read them once.
///
/// Both output streams carry `[mc3d-batch] run k/N start` and `... done` lines
/// (k from 1), so a caller can tell which run a line belongs to and collect each
/// result as it lands. The first failure stops the batch.
#[cfg(feature = "geometry_3d")]
fn run_mc3d_batch(
    run_dirs: &[PathBuf],
    tracks: bool,
    options: impl Fn(Option<PathBuf>) -> Mc3dOptions,
) -> Result<()> {
    let start = std::env::current_dir()?;
    let total = run_dirs.len();
    let mark = |k: usize, what: &str| {
        println!("[mc3d-batch] run {k}/{total} {what}");
        eprintln!("[mc3d-batch] run {k}/{total} {what}");
    };
    let mut shared = None;
    for (i, dir) in run_dirs.iter().enumerate() {
        // The paths in a config are relative to where it is run from.
        std::env::set_current_dir(start.join(dir))
            .with_context(|| format!("entering run folder {}", dir.display()))?;
        mark(i + 1, "start");
        run_mc3d_shared(options(tracks.then(|| "tracks.json".into())), &mut shared)
            .with_context(|| format!("run {}/{total} in {}", i + 1, dir.display()))?;
        mark(i + 1, "done");
    }
    Ok(())
}

#[cfg(feature = "geometry_3d")]
fn run_mc3d_command(opts: Mc3dOptions) -> Result<()> {
    run_mc3d_shared(opts, &mut None)
}

/// One 3D run. `shared` holds the inputs of the run before, used again when this
/// run asks for the same ones, and is left holding this run's.
#[cfg(feature = "geometry_3d")]
fn run_mc3d_shared(opts: Mc3dOptions, shared: &mut Option<Mc3dInputs>) -> Result<()> {
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;
    use srtc_rs::io::TransportGeometry;
    use srtc_rs::mc3d::config::TransportConfig;
    use srtc_rs::mc3d::detector::{
        DetectorBank, PointDetector, SurfaceDetector, VolumetricDetector,
    };
    use srtc_rs::mc3d::mgxs::MultigroupXs;
    use srtc_rs::mc3d::run_options::Mc3dRuntimeOptions;
    use srtc_rs::mc3d::spherical_correction::SphericalExitCorrection;
    use srtc_rs::mc3d::workflow::{export_tally_json, WorkflowRunner};

    let mut config = TransportConfig::from_file(&opts.config)
        .map_err(|e| anyhow::anyhow!("loading {}: {e}", opts.config.display()))?;
    if let Some(h) = opts.histories {
        anyhow::ensure!(h > 0, "--mc-histories must be 1 or more, got 0");
        config.n_histories = h;
    }

    let inputs = match shared.take() {
        Some(kept) if kept.serves(&config)? => kept,
        _ => load_mc3d_inputs(&config, &opts)?,
    };
    // Cheap copies: meshes and matrices are shared behind `Arc`.
    let geometry = inputs.geometry.clone();
    let mg = inputs.mg.clone();
    let stopping = Some(inputs.stopping.clone());
    *shared = Some(inputs);

    // Refuse a source species the library has no block for — helium on a
    // multigroup schema-1 library, a deuteron or triton before schema 3, and
    // every z > 2 ion (the 3D stack has no heavy-ion transport; the 1D engine
    // does). They used to be placed in, and transported as, the proton block:
    // no z², proton stopping and range, proton response.
    if let (Some(m), Some(fwd)) = (mg.materials.first(), config.forward_source.as_ref()) {
        for p in std::iter::once(fwd.particle).chain(fwd.extra.iter().map(|e| e.particle)) {
            srtc_rs::mc3d::coupled::require_species_range(m, p)
                .with_context(|| format!("{} in {}", p, config.xs_path.display()))?;
        }
    }

    // A charged-particle library has no neutron interaction at all: a neutron
    // source (an albedo-neutron environment, say) would cross every material and
    // score nothing, which reads as "no dose" rather than "no data". Refuse it.
    if srtc_data::library_omits_neutrons(&config.xs_path) {
        if let Some(fwd) = config.forward_source.as_ref() {
            if std::iter::once(fwd.particle)
                .chain(fwd.extra.iter().map(|e| e.particle))
                .any(|p| p == srtc_rs::mc3d::ParticleType::Neutron)
            {
                anyhow::bail!(
                    "this run has a neutron source, but {} is a charged-particle library \
                     (built without neutron data). Build the full library: \
                     ./scripts/fetch_physics_data.sh --neutrons",
                    config.xs_path.display()
                );
            }
        }
    }

    // Neutrons in the 3D ADJOINT: off unless asked for or the source is one.
    // Forward runs always transport them. Written back resolved, so every route
    // below reads one answer.
    let adjoint_run = config.mode == srtc_rs::mc3d::TransportMode::Adjoint;
    if opts.adjoint_neutrons {
        if adjoint_run {
            config.weight.adjoint_neutrons = Some(true);
        } else {
            eprintln!(
                "[mc3d] --adjoint-neutrons ignored: a forward run always transports neutrons"
            );
        }
    }
    let neutrons = if adjoint_run {
        let on = srtc_rs::mc3d::adjoint_species::resolve_adjoint_neutrons(
            config.weight.adjoint_neutrons,
            config.forward_source.iter().flat_map(|f| {
                std::iter::once(f.particle).chain(f.extra.iter().map(|e| e.particle))
            }),
        )?;
        srtc_rs::mc3d::adjoint_species::require_neutron_data(on, &config.xs_path)?;
        println!(
            "[mc3d] neutrons: {}",
            if on {
                "transported"
            } else {
                "NOT transported (default for the adjoint; --adjoint-neutrons turns them on)"
            }
        );
        config.weight.adjoint_neutrons = Some(on);
        on
    } else {
        let on = config.weight.forward_neutrons;
        if !on {
            anyhow::ensure!(
                !config.forward_source.iter().any(|f| {
                    f.particle == srtc_rs::mc3d::ParticleType::Neutron
                        || f.extra
                            .iter()
                            .any(|e| e.particle == srtc_rs::mc3d::ParticleType::Neutron)
                }),
                "this forward run has a neutron source but forward_neutrons = false"
            );
            println!("[mc3d] neutrons: NOT transported ([weight] forward_neutrons = false)");
        }
        on
    };

    // Light ions (alpha, He-3, d, t) in the 3D ADJOINT: not transported. Their
    // environments are taken out of the adjoint source and the adjoint
    // light-ion operator stays off; their dose is a 1D dose-depth curve read
    // over a 4pi ray fan at each scored detector (`mc3d::light_ion_curve`),
    // added after the run. FORWARD runs keep transporting them. The diagnostic
    // `SRTC_ADJ_LIGHT_IONS_3D=1` restores the old adjoint behaviour.
    let curve_light_ions = config.mode == srtc_rs::mc3d::TransportMode::Adjoint
        && !srtc_rs::mc3d::light_ion_curve::adjoint_transports_light_ions();
    let has_light_ion_source = config.forward_source.as_ref().is_some_and(|fwd| {
        srtc_rs::mc3d::coupled::is_light_ion(fwd.particle)
            || fwd
                .extra
                .iter()
                .any(|e| srtc_rs::mc3d::coupled::is_light_ion(e.particle))
    });
    // The light-ion blocks are live in the adjoint only under the diagnostic
    // flag (forward they always are; this switch does not touch forward).
    let adj_light_ions_live = has_light_ion_source && !curve_light_ions;
    // The species the adjoint transports as its primary: the declared one, or,
    // when that is a light ion taking the curve path, the first environment
    // that is not. `None` with a source = only light-ion environments, so
    // there is nothing to transport and the run is the curve dose alone.
    let transported_primary: Option<srtc_rs::mc3d::ParticleType> =
        config.forward_source.as_ref().and_then(|fwd| {
            std::iter::once(fwd.particle)
                .chain(fwd.extra.iter().map(|e| e.particle))
                .find(|p| !(curve_light_ions && srtc_rs::mc3d::coupled::is_light_ion(*p)))
        });
    let light_ion_only_adjoint =
        curve_light_ions && config.forward_source.is_some() && transported_primary.is_none();
    if light_ion_only_adjoint {
        println!(
            "[mc3d] adjoint run with light-ion environments only: no 3D transport; the \
             dose is the 1D-curve sector estimate (light_ion_method = \"{}\")",
            srtc_rs::mc3d::light_ion_curve::METHOD
        );
    }

    // A single-species pure-adjoint point-detector *dose* run (e.g. a Silicon point
    // detector with a `[forward_source]`) transports in the source particle's block —
    // matching the validated spherical adjoint (`spherical_run`). But when recording
    // tracks we use the full coupled cross sections so the secondary cascade (proton /
    // electron → bremsstrahlung photon → knock-on electron …) is produced and each
    // secondary is drawn under its own species filter. Everything else (surface→forward,
    // pure_forward) always uses the coupled cross sections.
    //
    // The workflow is checked, not assumed: a surface-coupled run given the
    // single-species block transported electrons and photons on the proton
    // operator and lost ~99% of its photons, and only with tracks off (#168).
    let recording_tracks = opts.debug || opts.track_output.is_some();
    // Full-species adjoint (batch) births per particle type and transports coupled, so the
    // score bins into per-species dose — it must not use the single-species block.
    let single_species = config.mode == srtc_rs::mc3d::TransportMode::Adjoint
        && matches!(
            config.workflow,
            srtc_rs::mc3d::config::WorkflowMode::PureAdjoint
        )
        && !recording_tracks
        && !config.weight.adjoint_full_species;
    let xs: Box<dyn srtc_rs::mc3d::mgxs::CrossSections> = match (
        &config.weight.detector_response_material,
        &config.forward_source,
    ) {
        (Some(_), Some(fwd)) if single_species => {
            let primary = transported_primary.unwrap_or(fwd.particle);
            println!(
                "[mc3d] cross sections: {primary:?} block (single-species pure-adjoint point)"
            );
            Box::new(
                MultigroupXs::for_species(&mg, primary)?
                    .with_light_ions(adj_light_ions_live)
                    .with_neutrons(neutrons),
            )
        }
        _ => {
            // Track-recording / full-species / forward coupled runs: use the
            // ALL-blocks mask. `MultigroupXs::new` carries the historical
            // Leptons mask, which empties the hadron/neutron sampling
            // tables — adjoint neutrons died at their first collision in
            // the track run, so neutron tracks never reached the viewer.
            //
            // The light-ion blocks take part in the ADJOINT only under the
            // diagnostic flag with a light-ion source (see
            // `MultigroupXs::light_ions_live`); forward they always do.
            Box::new(
                MultigroupXs::for_coupled_all_light_ions(&mg, adj_light_ions_live)?
                    .with_neutrons(neutrons),
            )
        }
    };
    let n_groups = xs.n_groups();

    // Build the detector bank from the geometry's detector descriptors.
    let mut bank = DetectorBank::new();
    for d in &geometry.detectors {
        match d.kind {
            geometry::DetectorKind::Point { position } => bank
                .point_detectors
                .push(PointDetector::new(d.id, d.name.clone(), position, n_groups)),
            geometry::DetectorKind::Surface { surface_id } => bank.surface_detectors.push(
                SurfaceDetector::new(d.id, d.name.clone(), surface_id, n_groups),
            ),
            geometry::DetectorKind::Volume { region_id } => {
                let mut det = VolumetricDetector::new(d.id, d.name.clone(), region_id, n_groups);
                det.configure_spatial(&geometry, 4, 4, 4);
                // F4 divides track length by volume and F6 divides deposited
                // energy by mass. Both default to 1.0, so without this the run
                // reports raw sums (cm and MeV) rather than per-cm³ / per-g.
                match geometry.region_volume(region_id, VOLUME_MC_SAMPLES) {
                    Some(v) if v.volume_cm3 > 0.0 => {
                        // Read the density from the SAME engine the transport
                        // uses. Deck material numbers are compendium ids, not Z,
                        // and the multigroup file can override the compendium —
                        // re-deriving it here would silently disagree with the
                        // Sigma the histories were tracked against.
                        let rho = geometry
                            .regions
                            .get(region_id)
                            .map(|r| xs.material_density_g_cm3(r.material_id))
                            .unwrap_or(0.0);
                        det.region_volume = v.volume_cm3;
                        det.region_mass = v.volume_cm3 * rho;
                        det.region_volume_rel_err = v.rel_err;
                        println!(
                            "[mc3d] detector {} (region {region_id}): V = {:.4e} cm³ \
                             ± {:.1}%, ρ = {rho:.3} g/cm³, m = {:.4e} g",
                            d.name,
                            v.volume_cm3,
                            100.0 * v.rel_err,
                            det.region_mass
                        );
                        if v.rel_err > 0.05 {
                            eprintln!(
                                "[mc3d] warning: detector {} volume is only known to {:.1}% \
                                 ({} of {} samples landed in region {region_id}); flux and dose \
                                 inherit that uncertainty",
                                d.name,
                                100.0 * v.rel_err,
                                v.hits,
                                v.samples
                            );
                        }
                    }
                    // A detector region with no volume can never score, and a
                    // run that reported it spent its whole history budget
                    // proving that: the detector sat inside another cell, lost
                    // the first-match containment test, and came back with dose
                    // 0.0 while the tally reported the 1.0 cm³ placeholder as
                    // though it were a measurement. The viewer's emitter now
                    // cuts GUI shapes around a detector cell, but a hand-written
                    // deck can still overlap one, so fail before transporting a
                    // single history rather than divide by a placeholder.
                    Some(v) => {
                        anyhow::bail!(
                            "detector {} encloses no volume: {} of {} sample points landed in \
                             region {region_id}. Containment resolves by first match, so an \
                             overlapping cell most likely shadows it; exclude the detector from \
                             the cell around it with `#<cell>`.",
                            d.name,
                            v.hits,
                            v.samples
                        );
                    }
                    None => {
                        anyhow::bail!(
                            "detector {} scores region {region_id}, which has no finite bounding \
                             box. A volume detector has to be bounded for flux (per-cm³) and \
                             dose (per-g) to mean anything.",
                            d.name
                        );
                    }
                }
                bank.volumetric_detectors.push(det);
            }
        }
    }
    println!(
        "[mc3d] geometry: {} surfaces, {} regions, {} detectors; {} energy groups",
        geometry.surfaces.len(),
        geometry.regions.len(),
        geometry.detectors.len(),
        n_groups
    );

    // Build a material dose-response for point detectors (e.g. Silicon) so a
    // pure-adjoint point-detector run scores dose (not just fluence). Mirrors the
    // validated spherical adjoint path (`spherical_run::particle_si_response`).
    if let Some(mat) = config.weight.detector_response_material.clone() {
        let particle = transported_primary
            .or(config.forward_source.as_ref().map(|f| f.particle))
            .unwrap_or(srtc_rs::mc3d::ParticleType::Proton);
        let areal = config.weight.detector_areal_g_cm2.unwrap_or(1.0e-3);
        let tables = stopping.as_ref().ok_or_else(|| {
            anyhow::anyhow!("detector_response_material set but stopping tables are missing")
        })?;
        let ref_m = mg
            .material(srtc_rs::physics::MaterialKind::Al.id())
            .ok_or_else(|| anyhow::anyhow!("Al multigroup data missing for detector response"))?;
        // Any compendium (or SRTC_USER_MATERIALS_DIR) material the pointwise
        // library carries works: the response folds the detector material's own
        // stopping and photon tables (`require_material` below refuses one it
        // does not carry, rather than borrow aluminium's).
        let det_kind = <srtc_rs::physics::MaterialKind as std::str::FromStr>::from_str(&mat)
            .map_err(|e| {
                anyhow::anyhow!(
                    "detector_response_material '{mat}': {e} (use a compendium or user \
                     material name/slug)"
                )
            })?;
        tables.require_material(det_kind, false)?;
        // A light-ion source's response carries the detector material's local
        // nuclear kerma (the transpose of the forward slow-remnant deposit) —
        // only when the adjoint transports light ions (diagnostic flag).
        let light_ions = adj_light_ions_live;
        config.weight.detector_response = match (config.weight.adjoint_full_species, light_ions) {
            // All coupled groups: adjoint particles born per particle type + energy bin.
            (true, false) => {
                srtc_rs::adjoint::MultigroupData::detector_response(ref_m, tables, det_kind, areal)
            }
            (true, true) => srtc_rs::adjoint::MultigroupData::detector_response_in(
                &mg, ref_m, tables, det_kind, areal,
            ),
            (false, false) => srtc_rs::mc3d::spherical_run::particle_response(
                ref_m, tables, det_kind, particle, areal,
            ),
            (false, true) => srtc_rs::mc3d::spherical_run::particle_response_with_local_kerma(
                &mg, ref_m, tables, det_kind, particle, areal,
            ),
        };
        // No adjoint births in the light-ion groups: their environments are
        // not in the adjoint source (the curve path scores them).
        if curve_light_ions {
            srtc_rs::mc3d::light_ion_curve::strip_light_ion_groups(
                ref_m,
                &mut config.weight.detector_response,
            );
        }
        if !neutrons {
            srtc_rs::mc3d::adjoint_species::strip_neutron_groups(
                ref_m,
                &mut config.weight.detector_response,
            );
        }
        println!(
            "[mc3d] detector response: {mat} (particle {particle:?}, areal {areal:.1e} g/cm², full_species={})",
            config.weight.adjoint_full_species
        );
    }

    // Full dose response (all coupled groups) for the tally, so the viewer can turn a
    // point detector's per-group flux into per-species dose (dose = Σ flux·response).
    // Uses the configured response material (default silicon).
    let si_response_full: Option<Vec<f64>> = stopping.as_ref().and_then(|tables| {
        let areal = config.weight.detector_areal_g_cm2.unwrap_or(1.0e-3);
        let det = config
            .weight
            .detector_response_material
            .as_deref()
            .and_then(|m| <srtc_rs::physics::MaterialKind as std::str::FromStr>::from_str(m).ok())
            .unwrap_or(srtc_rs::physics::MaterialKind::Si);
        mg.material(srtc_rs::physics::MaterialKind::Al.id())
            .map(|m| {
                let point_dose = config.mode == srtc_rs::mc3d::TransportMode::Adjoint
                    && config.weight.adjoint_full_species;
                let mut r = if point_dose {
                    srtc_rs::mc3d::adjoint_species::point_adjoint_response(m, tables, det, areal)
                } else {
                    srtc_rs::adjoint::MultigroupData::detector_response(m, tables, det, areal)
                };
                if !neutrons {
                    srtc_rs::mc3d::adjoint_species::strip_neutron_groups(m, &mut r);
                }
                r
            })
    });

    let want_tracks = recording_tracks;
    // Full-species adjoint dose is recomputed via validated single-species passes
    // (issue #23); keep clones the moved-in geometry/stopping would otherwise consume.
    // Track recording no longer disables the species-pass dose: the coupled run still
    // executes for the track visuals, while dose comes from the species passes.
    let species_adjoint =
        config.mode == srtc_rs::mc3d::TransportMode::Adjoint && config.weight.adjoint_full_species;
    let run_coupled = (!species_adjoint || want_tracks) && !light_ion_only_adjoint;
    let geometry_for_species = if species_adjoint {
        Some(geometry.clone())
    } else {
        None
    };
    let stopping_for_species = if species_adjoint {
        stopping.clone()
    } else {
        None
    };
    let mut runner = WorkflowRunner::new(config.clone(), geometry, xs, stopping, bank);
    runner.n_jobs = opts.jobs.max(1);
    // Cartesian mesh tallies live on the detector bank so every flight segment
    // reaches them through the same hook the volumetric detectors use.
    for spec in &config.mesh_tallies {
        let mesh = srtc_rs::mc3d::mesh_tally::MeshTally::new(spec, &runner.geometry, &*runner.xs)?;
        println!(
            "[mc3d] mesh tally '{}': {}x{}x{} voxels of {:.4} cm³ over origin {:?} size {:?}{}",
            mesh.name,
            mesh.bins[0],
            mesh.bins[1],
            mesh.bins[2],
            mesh.voxel_volume_cm3,
            spec.origin,
            spec.size,
            match &mesh.species {
                Some(list) => format!(" (species {list:?})"),
                None => String::new(),
            }
        );
        runner.detectors.mesh_tallies.push(mesh);
    }
    let mut runtime = Mc3dRuntimeOptions::default();
    if let Some(cap) = opts.max_secondary_stack {
        runtime = runtime.with_max_secondary_stack(cap);
    }
    if let Some(dir) = opts.tally_checkpoint_dir {
        runtime = runtime.with_tally_checkpoints(dir, opts.tally_checkpoint_interval);
    }
    runtime.apply_to_runner(&mut runner);
    // Beam sources (point / pencil / surface): monoenergetic, one primary per
    // history, weight 1 — so every tally is already "per source particle".
    if let Some(fwd) = &config.forward_source {
        use srtc_rs::mc3d::config::ForwardSourceKind;
        use srtc_rs::mc3d::forward_source::{
            GeometrySurfaceSource, IsotropicPointSource, PencilBeamSource,
        };
        let vec3 = |v: Option<[f64; 3]>| {
            v.map(|c| geometry::DVec3::new(c[0], c[1], c[2]))
                .unwrap_or(geometry::DVec3::ZERO)
        };
        // validate() has already guaranteed the required keys are present.
        let energy = fwd.energy_mev.unwrap_or_default();
        // A birth energy above the top of the species' group mesh is snapped to
        // the ceiling group by `group_of_energy_for`, silently: the run then
        // transports (say) a 1 GeV electron exactly as it would a 100 MeV one,
        // and only the deposited energy still reflects what was asked for. Say so
        // loudly — this is a wrong answer, not a coarse one.
        // Scoring-only particles (the rustino) never look up a cross section, so
        // the group mesh cannot clamp them and the ceiling is meaningless.
        if fwd.kind != ForwardSourceKind::Region && !fwd.particle.is_scoring_only() {
            if let Some(ceiling) = multigroup_ceiling_mev(&mg, fwd.particle) {
                if energy > ceiling * 1.001 {
                    eprintln!(
                        "[mc3d] WARNING: {:?} source at {energy} MeV is above the {ceiling:.4} MeV \
                         top of the {:?} multigroup mesh in {}. Transport is clamped to the \
                         ceiling group — the result is NOT a {energy} MeV run. Rebuild the \
                         library with a higher {:?} ceiling, or lower the source energy.",
                        fwd.particle,
                        fwd.particle,
                        config.xs_path.display(),
                        fwd.particle,
                    );
                }
            }
        }
        match fwd.kind {
            ForwardSourceKind::Region => {}
            ForwardSourceKind::Point => {
                let pos = vec3(fwd.position);
                runner.forward_isotropic_point = Some(
                    IsotropicPointSource::new(pos, energy, 1.0, fwd.particle)
                        .with_spread(fwd.spread),
                );
                runner.particle_type = fwd.particle;
                println!(
                    "[mc3d] isotropic point source: {pos:?} {energy} MeV {:?}",
                    fwd.particle
                );
            }
            ForwardSourceKind::Pencil => {
                let pos = vec3(fwd.position);
                let dir = vec3(fwd.direction);
                runner.forward_pencil_beam = Some(
                    PencilBeamSource::new(pos, dir, energy, 1.0, fwd.particle)
                        .with_spread(fwd.spread),
                );
                runner.particle_type = fwd.particle;
                println!(
                    "[mc3d] pencil beam: {pos:?} -> {dir:?} {energy} MeV {:?}",
                    fwd.particle
                );
            }
            ForwardSourceKind::Surface => {
                let surface_id = fwd.surface_id.unwrap_or_default();
                let src = GeometrySurfaceSource::new(
                    &runner.geometry,
                    surface_id,
                    fwd.radius_cm.unwrap_or(0.0),
                    fwd.hemisphere,
                    fwd.along_normal,
                    energy,
                    1.0,
                    fwd.particle,
                )?
                .with_spread(fwd.spread);
                println!(
                    "[mc3d] surface source: surface {surface_id} area {:.4} cm² \
                     {energy} MeV {:?} ({:?} hemisphere, along_normal={})",
                    src.area_cm2(),
                    fwd.particle,
                    fwd.hemisphere,
                    fwd.along_normal
                );
                runner.forward_surface_source = Some(src);
                runner.particle_type = fwd.particle;
            }
        }
    }

    // pi R^2 of a forward environment source's launch sphere, for tally.json.
    let mut environment_area_cm2: Option<f64> = None;
    // Light-ion environments of an adjoint run, for the 1D-curve sector dose.
    let mut light_ion_sources: Vec<srtc_rs::mc3d::light_ion_curve::LightIonSource> = Vec::new();
    if let Some(fwd) = config
        .forward_source
        .as_ref()
        .filter(|f| f.kind == srtc_rs::mc3d::config::ForwardSourceKind::Region)
    {
        use srtc_rs::mc3d::source::SourceSpectrum;
        use srtc_rs::validation::shield2dose::parse_fluence_csv;
        let scale = fwd.effective_fluence_scale();
        let spectrum = if let Some(fluence_path) = &fwd.fluence_file {
            let al_m = mg
                .material(srtc_rs::physics::MaterialKind::Al.id())
                .ok_or_else(|| anyhow::anyhow!("Al multigroup data missing"))?;
            let fluence = parse_fluence_csv(fluence_path).with_context(|| {
                format!("parsing forward_source fluence {}", fluence_path.display())
            })?;
            SourceSpectrum::from_irene_fluence(
                al_m,
                &fluence,
                fwd.particle,
                Some(fwd.region_id),
                scale,
            )
        } else if config.source_path.is_file() {
            let mut spec = SourceSpectrum::from_hdf5(&config.source_path).map_err(|e| {
                anyhow::anyhow!(
                    "loading forward source HDF5 {}: {e}",
                    config.source_path.display()
                )
            })?;
            spec.region_id = Some(fwd.region_id);
            spec.scale_current(scale);
            spec
        } else {
            anyhow::bail!(
                "forward_source requires fluence_file or an existing source_path HDF5 ({})",
                config.source_path.display()
            );
        };
        // Additional species sharing the same source region. Their coupled
        // blocks are disjoint, so they merge into one source vector — a single
        // pass then transports every species the environment supplies, instead
        // of one run per species summed afterwards.
        let mut spectrum = spectrum;
        for env in &fwd.extra {
            let fluence = parse_fluence_csv(&env.fluence_file).with_context(|| {
                format!(
                    "parsing forward_source.extra fluence {}",
                    env.fluence_file.display()
                )
            })?;
            let m = mg
                .material(srtc_rs::physics::MaterialKind::Al.id())
                .ok_or_else(|| anyhow::anyhow!("Al multigroup data missing"))?;
            spectrum.add_species(m, &fluence, env.particle, scale);
            println!(
                "[mc3d] + environment: {:?} from {}",
                env.particle,
                env.fluence_file.display()
            );
        }
        if curve_light_ions {
            // The adjoint does not transport light ions: take their
            // environments out of the source vector, and keep the fluences
            // (with the same fluence_scale) for the curve path.
            let al_m = mg
                .material(srtc_rs::physics::MaterialKind::Al.id())
                .ok_or_else(|| anyhow::anyhow!("Al multigroup data missing"))?;
            let removed =
                srtc_rs::mc3d::light_ion_curve::strip_light_ion_groups(al_m, &mut spectrum.current);
            let mut envs: Vec<(srtc_rs::mc3d::ParticleType, &std::path::Path)> = Vec::new();
            if let Some(f) = fwd.fluence_file.as_deref() {
                envs.push((fwd.particle, f));
            }
            envs.extend(
                fwd.extra
                    .iter()
                    .map(|e| (e.particle, e.fluence_file.as_path())),
            );
            for (particle, path) in envs {
                if !srtc_rs::mc3d::coupled::is_light_ion(particle) {
                    continue;
                }
                let fluence = parse_fluence_csv(path)
                    .with_context(|| format!("parsing light-ion fluence {}", path.display()))?
                    .into_iter()
                    .map(|p| srtc_rs::io::SpectrumPoint {
                        energy_mev: p.energy_mev,
                        value: p.value * scale,
                    })
                    .collect();
                light_ion_sources
                    .push(srtc_rs::mc3d::light_ion_curve::LightIonSource { particle, fluence });
            }
            if removed > 0.0 && light_ion_sources.is_empty() {
                eprintln!(
                    "[mc3d] warning: the adjoint source carried light-ion strength ({removed:.4e}) \
                     with no fluence file to build a 1D curve from (an HDF5 source); the 3D \
                     adjoint does not transport light ions, so that dose is NOT in this result"
                );
            }
        }
        // An HDF5 source can carry neutrons its declared `particle` does not name.
        if !neutrons {
            if let Some(m) = mg.material(srtc_rs::physics::MaterialKind::Al.id()) {
                anyhow::ensure!(
                    !spectrum
                        .current
                        .iter()
                        .take(m.neutron_end())
                        .skip(m.neutron_base())
                        .any(|&j| j > 0.0),
                    "the source {} carries neutrons, which this adjoint run does not transport; \
                     set [weight] adjoint_neutrons = true or pass --adjoint-neutrons",
                    config.source_path.display()
                );
            }
        }
        runner.source_spectrum = Some(spectrum);
        runner.forward_source_region = Some(fwd.region_id);
        runner.particle_type = transported_primary.unwrap_or(fwd.particle);
        // A forward run launches the environment from a sphere just enclosing
        // every material region (cosine-inward, the source every Geant4 sphere
        // comparison uses), not uniformly through the named void's volume — see
        // `exterior_environment_sphere`. An infinite slab has no such sphere and
        // keeps the volume source; SRTC_FWD_REGION_VOLUME=1 restores it anywhere,
        // for A/B only. The adjoint only folds in this region: no change there.
        let legacy_volume = std::env::var("SRTC_FWD_REGION_VOLUME").as_deref() == Ok("1");
        let region_void = runner
            .geometry
            .regions
            .get(fwd.region_id)
            .map(|r| r.is_void && !r.is_world)
            .unwrap_or(false);
        let exterior = if config.mode == srtc_rs::mc3d::TransportMode::Forward
            && fwd.transport_geometry != Some(TransportGeometry::InfiniteSlab)
            && region_void
            && !legacy_volume
        {
            let imp = |id: usize| config.weight.importance(id);
            Some(
                srtc_rs::mc3d::adjoint_species::exterior_environment_sphere(&runner.geometry, imp)
                    .context("forward environment source")?,
            )
        } else {
            None
        };
        if let Some((center, radius)) = exterior {
            runner.forward_exterior_radius = Some(radius);
            runner.forward_exterior_center = center;
            let area = std::f64::consts::PI * radius * radius;
            println!(
                "[mc3d] environment source: isotropic field launched from the sphere \
                 R = {radius:.4} cm about ({:.4}, {:.4}, {:.4}) enclosing every material \
                 region; particle {:?} fluence_scale={scale:.4}. Tallies are per source \
                 particle; x pi R^2 = {area:.6e} cm^2 gives them per unit environment \
                 fluence (rad/day for a per-day spectrum, after MeV/g -> rad)",
                center.x, center.y, center.z, fwd.particle
            );
            environment_area_cm2 = Some(area);
        } else {
            println!(
                "[mc3d] white-boundary forward source: region {} particle {:?} fluence_scale={scale:.4}",
                fwd.region_id, fwd.particle
            );
        }
        // The semi-analytic exit correction stands in for shield scattering. The
        // adjoint transports that scattering itself, so applying it there counts the
        // loss twice: electron dose behind 0.5-2 mm of aluminium read 0.53-0.75 of
        // the same run without it. The sphere harness dropped it from the adjoint
        // for the same reason; SRTC_ADJ_EXIT_CORR=1 restores it, for diagnosis.
        let exit_correction_applies = config.mode == srtc_rs::mc3d::TransportMode::Forward
            || std::env::var("SRTC_ADJ_EXIT_CORR").is_ok_and(|v| v == "1");
        if fwd.transport_geometry == Some(TransportGeometry::Spherical4Pi)
            && !exit_correction_applies
            && fwd.shield_mm.is_some()
        {
            println!(
                "[mc3d] shield_mm is not used in an adjoint run: the shield's scattering is \
                 transported, not corrected for"
            );
        }
        if fwd.transport_geometry == Some(TransportGeometry::Spherical4Pi)
            && exit_correction_applies
        {
            if let Some(shield_mm) = fwd.shield_mm {
                if let Some(tables) = runner.stopping.clone() {
                    let inner = fwd.inner_region.unwrap_or(0);
                    let shield = fwd.shield_region.unwrap_or(1);
                    runner.exit_correction = Some(SphericalExitCorrection::al_shell_mm(
                        shield_mm, inner, shield, tables,
                    ));
                    println!(
                        "[mc3d] spherical 4π exit correction: {shield_mm} mm Al (shield region {shield} → inner {inner})"
                    );
                } else {
                    eprintln!(
                        "[mc3d] warning: shield_mm={shield_mm} but stopping tables missing; \
                         spherical exit correction disabled"
                    );
                }
            }
        }
    }
    if want_tracks {
        runner.enable_tracking(opts.max_tracks, 1024);
        // Forward runs have one primary species, so "the first N primaries and
        // their cascades" is both what a user asks for and unambiguous. Adjoint
        // births span all four coupled blocks in group order, so they keep the
        // per-species quota — a history-ordered cap there shows only electrons.
        let trace = opts
            .trace_histories
            .filter(|_| config.mode == srtc_rs::mc3d::TransportMode::Forward);
        if let Some(n) = trace {
            runner.trace_first_histories(n);
            println!(
                "[mc3d] debug track recording enabled: first {n} primary histories \
                 in full (hard cap {} tracks)",
                opts.max_tracks
            );
        } else {
            println!(
                "[mc3d] debug track recording enabled (cap {} tracks, per-species quota)",
                opts.max_tracks
            );
        }
    }

    let seed = opts.seed.or(config.seed).unwrap_or(DEFAULT_SEED);
    println!(
        "[mc3d] seed {seed}{}",
        match (opts.seed, config.seed) {
            (Some(_), _) => " (--seed)",
            (None, Some(_)) => " (config)",
            _ => " (default)",
        }
    );
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    // Full-species adjoint recomputes dose via single-species passes below, so the
    // expensive coupled run (which scores ~zero for non-photon blocks) is skipped —
    // unless tracks were requested, in which case it still runs for the visuals.
    let result = if !run_coupled {
        srtc_rs::mc3d::workflow::WorkflowResult {
            mode: srtc_rs::mc3d::TransportMode::Adjoint,
            detector_results: Vec::new(),
            weight_diag: Default::default(),
            cpu_time_s: 0.0,
            fom: 0.0,
            adjoint_spectrum: Vec::new(),
            adjoint_spectrum_var: Vec::new(),
            boundary_flux: None,
            warnings: Vec::new(),
        }
    } else {
        runner.run(&mut rng)
    };
    let conv = srtc_rs::MEV_TO_J * 1.0e3 * srtc_rs::J_PER_KG_TO_RAD; // MeV/g → rad

    // Full-species adjoint: the single coupled run scores ~zero for the proton/electron
    // blocks (issue #23). Recompute the per-group dose (rad) at the point detector via the
    // validated single-species passes. `None` for single-species or track-recording runs.
    // Variance of each group of `species_per_group` [rad²], and the
    // displacement-damage dose per `[displacement_damage]` material, folded
    // over the same histories.
    let mut species_per_group_var: Option<Vec<f64>> = None;
    let mut displacement_damage: Vec<serde_json::Value> = Vec::new();
    let species_per_group: Option<Vec<f64>> = match (
        species_adjoint.then_some(()),
        &geometry_for_species,
        &config.forward_source,
        &si_response_full,
    ) {
        (Some(()), Some(geom), Some(fwd), Some(si_full)) if fwd.fluence_file.is_some() => {
            use srtc_rs::validation::shield2dose::parse_irene_fluence;
            let al_m = mg
                .material(srtc_rs::physics::MaterialKind::Al.id())
                .ok_or_else(|| anyhow::anyhow!("Al multigroup data missing"))?;
            let fluence = parse_irene_fluence(fwd.fluence_file.as_ref().unwrap())?;
            let spectrum = srtc_rs::mc3d::adjoint_species::adjoint_point_species_moments(
                &config,
                geom,
                &mg,
                stopping_for_species.as_ref(),
                al_m,
                &fluence,
                fwd.particle,
                fwd.region_id,
                si_full,
                config.weight.adjoint_point_detector_id,
                seed,
                opts.jobs.max(1),
            )?;
            species_per_group_var = Some(spectrum.var.iter().map(|v| v * conv * conv).collect());
            let dd = &config.displacement_damage;
            if !dd.materials.is_empty() {
                anyhow::ensure!(
                    dd.materials.len() == 1
                        || (dd.niel_proton_csv.is_none() && dd.niel_electron_csv.is_none()),
                    "[displacement_damage] niel_*_csv applies to exactly one material"
                );
                let tables = stopping_for_species.as_ref().ok_or_else(|| {
                    anyhow::anyhow!("[displacement_damage] needs the stopping tables")
                })?;
                let areal = dd
                    .detector_areal_g_cm2
                    .or(config.weight.detector_areal_g_cm2)
                    .unwrap_or(1.0e-3);
                for name in &dd.materials {
                    let mut cell = srtc_rs::damage::resolve_damage_cell(name)?;
                    if let Some(p) = &dd.niel_proton_csv {
                        cell.niel.proton = srtc_rs::damage::NielCurve::from_csv(p)?;
                    }
                    if let Some(p) = &dd.niel_electron_csv {
                        cell.niel.electron = srtc_rs::damage::NielCurve::from_csv(p)?;
                    }
                    tables.require_material(cell.kind, false)?;
                    let mut response = srtc_rs::damage::niel_group_response(
                        al_m, tables, cell.kind, &cell.niel, areal,
                    );
                    if !neutrons {
                        srtc_rs::mc3d::adjoint_species::strip_neutron_groups(al_m, &mut response);
                    }
                    if !dd.particles.is_empty() {
                        for p in &dd.particles {
                            anyhow::ensure!(
                                p == "proton" || p == "electron" || p == "neutron",
                                "[displacement_damage] particles: unknown '{p}'"
                            );
                        }
                        let keep = |p: &str| dd.particles.iter().any(|x| x == p);
                        if !keep("electron") {
                            response[al_m.electron_base()..al_m.electron_base() + al_m.n_e()]
                                .fill(0.0);
                        }
                        if !keep("proton") {
                            response[al_m.hadron_base()..al_m.hadron_base() + al_m.n_h()].fill(0.0);
                        }
                        if !keep("neutron") {
                            srtc_rs::mc3d::adjoint_species::strip_neutron_groups(
                                al_m,
                                &mut response,
                            );
                        }
                    }
                    let (value, unc, per_group) = spectrum.refold(si_full, &response)?;
                    let block = |base: usize, n: usize| -> f64 {
                        per_group
                            .get(base..base + n)
                            .map(|s| s.iter().sum())
                            .unwrap_or(0.0)
                    };
                    println!(
                        "[mc3d] displacement damage in {}: {value:.4e} ± {unc:.2e} MeV/g \
                         (cell {areal:.3e} g/cm²)",
                        cell.name
                    );
                    displacement_damage.push(serde_json::json!({
                        "material": cell.name,
                        "detector_areal_g_cm2": areal,
                        "ddd_mev_per_g": value,
                        "ddd_unc_mev_per_g": unc,
                        "by_species": {
                            "electron": block(al_m.electron_base(), al_m.n_e()),
                            "proton": block(al_m.hadron_base(), al_m.n_h()),
                            // null, not 0: "not calculated" is not "no damage".
                            "neutron": neutrons.then(|| block(al_m.neutron_base(), al_m.n_n())),
                        },
                        "niel_proton": cell.niel.proton.label(),
                        "niel_electron": cell.niel.electron.label(),
                        "per_group": per_group,
                    }));
                }
            }
            Some(spectrum.mean.iter().map(|s| s * conv).collect())
        }
        _ => None,
    };

    // For adjoint runs the point-detector dose is the adjoint estimate — the mean score
    // at the physical source — which lives in the diagnostics, not the detector's forward
    // tally. Surface it as the point detector's dose in the tally JSON.
    use srtc_rs::mc3d::detector::DetectorType;
    use srtc_rs::mc3d::workflow::DetectorResult;
    let mut detector_results = result.detector_results.clone();
    // Species-adjoint (or a light-ion-only adjoint) skipped the coupled run, so
    // synthesize the detector rows: point rows, and for a light-ion-only run the
    // volume rows too (surface coupling scores there).
    if (species_adjoint || light_ion_only_adjoint) && detector_results.is_empty() {
        {
            let geom = &runner.geometry;
            detector_results = geom
                .detectors
                .iter()
                .filter_map(|d| match d.kind {
                    geometry::DetectorKind::Point { .. } => Some((d, DetectorType::Point)),
                    geometry::DetectorKind::Volume { .. } if light_ion_only_adjoint => {
                        Some((d, DetectorType::Volumetric))
                    }
                    _ => None,
                })
                .map(|(d, detector_type)| DetectorResult {
                    detector_id: d.id,
                    detector_name: d.name.clone(),
                    detector_type,
                    flux: Vec::new(),
                    flux_unc: Vec::new(),
                    flux_total: 0.0,
                    flux_total_unc: 0.0,
                    dose: None,
                    dose_unc: None,
                    let_spectrum: None,
                    region_volume_cm3: None,
                    region_mass_g: None,
                    region_volume_rel_err: None,
                })
                .collect();
        }
    }
    if config.mode == srtc_rs::mc3d::TransportMode::Adjoint {
        let (dose, unc) = if let Some(pg) = &species_per_group {
            let var: f64 = species_per_group_var
                .as_ref()
                .map(|v| v.iter().sum())
                .unwrap_or(0.0);
            (pg.iter().sum::<f64>(), var.max(0.0).sqrt())
        } else {
            let n = config.n_histories.max(1) as f64;
            let mean = result.weight_diag.adjoint_score_sum / n;
            let var = (result.weight_diag.adjoint_score_sq_sum / n - mean * mean).max(0.0);
            (mean * conv, (var / n).sqrt() * conv)
        };
        // Put the volume tally in the same unit as everything else here. See
        // `normalise_dose_units` for why an unconverted one is not cosmetic.
        srtc_rs::mc3d::workflow::normalise_dose_units(
            &config.workflow,
            &mut detector_results,
            conv,
        );

        // Score the requested point detector (batch: one run per detector), else the first.
        // A surface-coupled run answers for its volume and scores no point: its
        // point detectors keep no dose, rather than a 0 that reads as a result (#171).
        let scores_a_point = !matches!(
            config.workflow,
            srtc_rs::mc3d::config::WorkflowMode::SurfaceCoupled { .. }
        );
        let target = config.weight.adjoint_point_detector_id;
        if let Some(pt) = detector_results.iter_mut().find(|d| {
            scores_a_point
                && d.detector_type == DetectorType::Point
                && target.map(|id| d.detector_id == id).unwrap_or(true)
        }) {
            pt.dose = Some(dose);
            pt.dose_unc = Some(unc);
        }
    }

    // Light-ion dose of an adjoint run: 1D dose-depth curve per light-ion
    // environment, read over a 4pi ray fan at each scored detector, added into
    // that detector's dose (`mc3d::light_ion_curve`). Same unit as the adjoint
    // dose above — rad per the environment's time unit — with no conversion:
    // see the module's Units note.
    let light_ion_report: Option<(
        serde_json::Value,
        Vec<srtc_rs::mc3d::light_ion_curve::DetectorLightIonDose>,
    )> = if curve_light_ions && !light_ion_sources.is_empty() {
        use srtc_rs::mc3d::light_ion_curve as lic;
        use srtc_rs::mc3d::workflow::WorkflowMode;
        let settings = lic::CurveSettings::from_env();
        let det_kind = config
            .weight
            .detector_response_material
            .as_deref()
            .and_then(|m| <srtc_rs::physics::MaterialKind as std::str::FromStr>::from_str(m).ok())
            .unwrap_or(srtc_rs::physics::MaterialKind::Si);
        let areal = config.weight.detector_areal_g_cm2.unwrap_or(1.0e-3);
        let geom = &runner.geometry;
        let site_of = |id: usize| -> Option<lic::DetectorSite> {
            geom.detectors
                .iter()
                .find(|d| d.id == id)
                .map(|d| match d.kind {
                    geometry::DetectorKind::Point { position } => {
                        lic::DetectorSite::Point(position)
                    }
                    geometry::DetectorKind::Volume { region_id } => {
                        lic::DetectorSite::Region(region_id)
                    }
                    geometry::DetectorKind::Surface { .. } => {
                        lic::DetectorSite::Point(geometry::DVec3::ZERO)
                    }
                })
        };
        // Which result rows carry an adjoint dose, and where to read the curve.
        let targets: Vec<(usize, lic::DetectorSite)> = match &config.workflow {
            WorkflowMode::PureAdjoint => {
                let target = config.weight.adjoint_point_detector_id;
                detector_results
                    .iter()
                    .find(|d| {
                        d.detector_type == DetectorType::Point
                            && target.map(|id| d.detector_id == id).unwrap_or(true)
                    })
                    .and_then(|d| {
                        // A volume-born pure adjoint answers for that region.
                        let site = config
                            .weight
                            .adjoint_volume_detector_id
                            .and_then(site_of)
                            .or_else(|| site_of(d.detector_id))?;
                        Some((d.detector_id, site))
                    })
                    .into_iter()
                    .collect()
            }
            WorkflowMode::SurfaceCoupled {
                volume_detector_id, ..
            } => site_of(*volume_detector_id)
                .map(|s| (*volume_detector_id, s))
                .into_iter()
                .collect(),
            _ => {
                eprintln!(
                    "[mc3d] warning: light-ion environments are not transported by the 3D \
                     adjoint, and workflow {:?} has no absolute dose to add the 1D-curve \
                     estimate to; their dose is NOT in this result",
                    config.workflow
                );
                Vec::new()
            }
        };
        if targets.is_empty() {
            None
        } else {
            let mut curves = Vec::with_capacity(light_ion_sources.len());
            for (i, src) in light_ion_sources.iter().enumerate() {
                let c = lic::compute_curve(
                    src,
                    &config.xs_path,
                    det_kind,
                    areal,
                    &settings,
                    seed.wrapping_add(0x11_0000 + 1_000 * i as u64),
                )?;
                println!(
                    "[mc3d] light-ion curve ({}): {:?} environment, 1D Spherical4Pi, {} depths \
                     {:.3}-{:.1} g/cm2 Al, detector {det_kind:?} {areal:.1e} g/cm2, \
                     ion cut {} MeV/n, {} histories/bin",
                    lic::METHOD,
                    src.particle,
                    settings.depths_g_cm2.len(),
                    settings.depths_g_cm2[0],
                    settings.depths_g_cm2[settings.depths_g_cm2.len() - 1],
                    settings.ion_emin_mev_per_nucleon,
                    settings.histories_per_bin,
                );
                curves.push(c);
            }
            let xs = &runner.xs;
            let density = |id: usize| xs.material_density_g_cm3(id);
            let doses: Vec<lic::DetectorLightIonDose> = targets
                .iter()
                .map(|&(id, site)| {
                    lic::detector_dose(geom, id, site, &curves, &density, &settings, seed)
                })
                .collect();
            for d in &doses {
                let li = d.total();
                if let Some(row) = detector_results
                    .iter_mut()
                    .find(|r| r.detector_id == d.detector_id)
                {
                    row.dose = Some(row.dose.unwrap_or(0.0) + li);
                }
                let parts: Vec<String> = d
                    .by_species
                    .iter()
                    .map(|(p, v)| format!("{} {v:.4e}", lic::species_key(*p)))
                    .collect();
                println!(
                    "[mc3d] detector {}: + light-ion dose {li:.4e} ({}) — light_ion_method = \
                     \"{}\" ({} point(s) x {} rays), NOT transported; no light-ion flux/spectra",
                    d.detector_id,
                    parts.join(", "),
                    lic::METHOD,
                    d.n_points,
                    d.n_rays
                );
            }
            Some((lic::report_json(&settings, &curves, &doses), doses))
        }
    } else {
        if curve_light_ions && has_light_ion_source && light_ion_sources.is_empty() {
            eprintln!(
                "[mc3d] warning: the light-ion environment is not a region source with a \
                 fluence file, so no 1D curve was built; light ions are not transported by \
                 the 3D adjoint and their dose is NOT in this result"
            );
        }
        None
    };

    // Would neutrons matter where this adjoint run scored? Only a proton
    // environment makes any here.
    let proton_adjoint = adjoint_run
        && config.forward_source.iter().any(|f| {
            f.particle == srtc_rs::mc3d::ParticleType::Proton
                || f.extra
                    .iter()
                    .any(|e| e.particle == srtc_rs::mc3d::ParticleType::Proton)
        });
    let neutron_advice = if proton_adjoint {
        use srtc_rs::mc3d::{light_ion_curve::region_sample_points, neutron_advice, workflow};
        let geom = &runner.geometry;
        let scored = match &config.workflow {
            workflow::WorkflowMode::SurfaceCoupled {
                volume_detector_id, ..
            }
            | workflow::WorkflowMode::AdjointSurfaceForward {
                volume_detector_id, ..
            } => Some(*volume_detector_id),
            _ => config
                .weight
                .adjoint_volume_detector_id
                .or(config.weight.adjoint_point_detector_id)
                .or_else(|| {
                    geom.detectors
                        .iter()
                        .find(|d| matches!(d.kind, geometry::DetectorKind::Point { .. }))
                        .map(|d| d.id)
                }),
        };
        let xs = &runner.xs;
        let density = |id: usize| xs.material_density_g_cm3(id);
        geom.detectors
            .iter()
            .filter(|d| Some(d.id) == scored)
            .filter_map(|d| {
                let points = match d.kind {
                    geometry::DetectorKind::Point { position } => vec![position],
                    geometry::DetectorKind::Volume { region_id } => {
                        region_sample_points(geom, region_id, 8, seed)
                    }
                    geometry::DetectorKind::Surface { .. } => Vec::new(),
                };
                neutron_advice::measure(geom, d.id, &d.name, &points, &density)
            })
            .collect::<Vec<_>>()
    } else {
        Vec::new()
    };
    let mut run_warnings = srtc_rs::mc3d::neutron_advice::warnings(
        &neutron_advice,
        neutrons,
        !config.displacement_damage.materials.is_empty(),
        !srtc_data::library_omits_neutrons(&config.xs_path),
    );
    if let Some((m, fwd)) = mg.materials.first().zip(config.forward_source.as_ref()) {
        for (particle, file) in fwd
            .fluence_file
            .iter()
            .map(|f| (fwd.particle, f))
            .chain(fwd.extra.iter().map(|e| (e.particle, &e.fluence_file)))
        {
            let spectrum = srtc_rs::validation::shield2dose::parse_fluence_csv(file)?;
            run_warnings.extend(MultigroupData::source_above_mesh(m, &spectrum, particle));
        }
    }
    for w in &run_warnings {
        eprintln!("[mc3d] WARNING: {w}");
    }
    // The workflow printed its own as they arose.
    run_warnings.extend(result.warnings.iter().cloned());

    // Tally JSON (defaults next to the track output when given). Attach the coupled
    // group structure (per-group energy + width + block sizes) so the viewer can plot
    // the transported flux by particle species (electron / photon / proton).
    let tally_json = {
        let base = export_tally_json(&detector_results);
        match serde_json::from_str::<serde_json::Value>(&base) {
            Ok(mut v) => {
                v["groups"] = group_structure_json(&mg);
                if adjoint_run {
                    v["adjoint_neutrons"] = serde_json::json!(neutrons);
                    if !neutron_advice.is_empty() {
                        v["neutron_advice"] =
                            srtc_rs::mc3d::neutron_advice::to_json(&neutron_advice);
                    }
                    if !run_warnings.is_empty() {
                        v["warnings"] = serde_json::json!(run_warnings);
                    }
                    // A pure adjoint's surfaces were crossed by adjoint histories.
                    if matches!(
                        config.workflow,
                        srtc_rs::mc3d::workflow::WorkflowMode::PureAdjoint
                    ) {
                        for d in v["detectors"].as_array_mut().into_iter().flatten() {
                            if d["detector_type"] == "surface" {
                                d["units"]["flux"] =
                                    serde_json::json!("adjoint weight crossing the surface");
                            }
                        }
                    }
                    if let Some(b) = &result.boundary_flux {
                        // `rel_err` is part of every detector's error; null: unknown.
                        v["boundary_flux"] = serde_json::json!({
                            "current": b.current,
                            "rel_err": b.rel_err,
                            "reused": b.reused,
                        });
                    }
                } else if !neutrons {
                    v["forward_neutrons"] = serde_json::json!(false);
                }
                // Per-source tallies x this = per unit environment fluence.
                if let Some(a) = environment_area_cm2 {
                    v["environment_area_cm2"] = serde_json::json!(a);
                }
                if let Some(resp) = &si_response_full {
                    v["response"] = serde_json::json!(resp);
                }
                // Internal (deep-dielectric) charging: fold each detector's electron
                // block into an incident current density [pA/cm²]. Done here rather
                // than in `export_tally_json` because the fold needs the coupled group
                // structure, which only this scope has — `export_tally_json` stays a
                // pure serialiser of `DetectorResult`.
                if config.charging.enabled {
                    attach_charging(
                        &mut v,
                        &mg,
                        config.charging.emin_mev,
                        config.charging.averaging_days,
                    );
                }
                // Pure-adjoint per-species dose + dose-contribution spectrum (rad), from the
                // adjoint score binned by birth group (species × energy at the detector).
                // Full-species uses the single-species-pass recompute (issue #23).
                let per_group_opt: Option<Vec<f64>> = species_per_group.clone().or_else(|| {
                    (config.mode == srtc_rs::mc3d::TransportMode::Adjoint
                        && !result.adjoint_spectrum.is_empty())
                    .then(|| {
                        let n = config.n_histories.max(1) as f64;
                        result
                            .adjoint_spectrum
                            .iter()
                            .map(|s| s / n * conv)
                            .collect()
                    })
                });
                if let Some(per_group) = per_group_opt {
                    if let Some(m) = mg.material(srtc_rs::physics::MaterialKind::Al.id()) {
                        let (ne, ng, nh, nn) = (m.n_e(), m.n_g(), m.n_h(), m.n_n());
                        let sum = |lo: usize, hi: usize| -> f64 {
                            per_group.get(lo..hi).map(|s| s.iter().sum()).unwrap_or(0.0)
                        };
                        let mut by = serde_json::json!({
                            "electron": sum(0, ne),
                            "photon": sum(ne, ne + ng),
                            "proton": sum(ne + ng, ne + ng + nh),
                            // null, not 0: "not calculated" is not "no dose".
                            "neutron": neutrons.then(|| sum(ne + ng + nh, ne + ng + nh + nn)),
                        });
                        if m.has_helium() {
                            by["alpha"] = serde_json::json!(sum(m.alpha_base(), m.he3_base()));
                            by["he3"] = serde_json::json!(sum(m.he3_base(), m.he3_end()));
                        }
                        if m.has_hydrogen_ions() {
                            by["deuteron"] =
                                serde_json::json!(sum(m.deuteron_base(), m.triton_base()));
                            by["triton"] = serde_json::json!(sum(m.triton_base(), m.triton_end()));
                        }
                        v["dose_by_species"] = by;
                    }
                    v["adjoint_spectrum"] = serde_json::json!(per_group);
                }
                if !displacement_damage.is_empty() {
                    v["displacement_damage"] = serde_json::json!(displacement_damage);
                }
                // Light-ion dose by the 1D-curve sector path, flagged everywhere it
                // lands so it is never read as transported dose.
                if let Some((report, doses)) = &light_ion_report {
                    v["light_ion_dose"] = report.clone();
                    v["light_ion_method"] =
                        serde_json::json!(srtc_rs::mc3d::light_ion_curve::METHOD);
                    if let Some(dets) = v["detectors"].as_array_mut() {
                        for det in dets.iter_mut() {
                            let id = det["detector_id"].as_u64().map(|x| x as usize);
                            if let Some(d) = doses.iter().find(|d| Some(d.detector_id) == id) {
                                det["light_ion_method"] =
                                    serde_json::json!(srtc_rs::mc3d::light_ion_curve::METHOD);
                                det["light_ion_dose"] = d.to_json();
                            }
                        }
                    }
                    // `dose_by_species` describes the pure adjoint's scored point:
                    // put the curve dose in its light-ion columns.
                    if matches!(
                        config.workflow,
                        srtc_rs::mc3d::workflow::WorkflowMode::PureAdjoint
                    ) {
                        if let (Some(by), Some(d)) =
                            (v["dose_by_species"].as_object_mut(), doses.first())
                        {
                            for (p, dose) in &d.by_species {
                                let k = srtc_rs::mc3d::light_ion_curve::species_key(*p);
                                let prev = by.get(k).and_then(|x| x.as_f64()).unwrap_or(0.0);
                                by.insert(k.to_string(), serde_json::json!(prev + dose));
                            }
                        }
                    }
                }
                serde_json::to_string_pretty(&v).unwrap_or(base)
            }
            Err(_) => base,
        }
    };
    let tally_path = opts.tally_output.clone().or_else(|| {
        opts.track_output
            .as_ref()
            .map(|p| p.with_file_name("tally.json"))
    });
    if let Some(p) = &tally_path {
        if let Some(parent) = p.parent() {
            fs::create_dir_all(parent).ok();
        }
        fs::write(p, tally_json)?;
        println!("[mc3d] wrote tally -> {}", p.display());
    }

    // Mesh tallies -> VTK ImageData for ParaView, plus a per-detector summary.
    if !runner.detectors.mesh_tallies.is_empty() {
        let histories = config.n_histories.max(1) as u64;
        let vtk_dir = opts.vtk_dir.clone().unwrap_or_else(|| {
            tally_path
                .as_ref()
                .and_then(|p| p.parent().map(PathBuf::from))
                .unwrap_or_else(|| PathBuf::from("."))
        });
        for mesh in &mut runner.detectors.mesh_tallies {
            mesh.histories = histories;
            let path = srtc_rs::mc3d::vtk::write_mesh_tally(&vtk_dir, mesh)?;
            let (flux, _) = mesh.per_source(srtc_rs::mc3d::mesh_tally::MeshScore::Flux);
            let peak = flux.iter().copied().fold(0.0_f64, f64::max);
            println!(
                "[mc3d] wrote mesh '{}' ({} voxels, peak flux {peak:.4e} /cm²/source) -> {}",
                mesh.name,
                mesh.n_voxels(),
                path.display()
            );
        }
    }

    // Per-detector summary CSV: the "simple averages" deliverable.
    if let Some(p) = tally_path.as_ref() {
        let dir = p.parent().unwrap_or(std::path::Path::new("."));
        let mut csv = String::from(
            "detector_id,detector_name,region_volume_cm3,region_volume_rel_err,\
region_mass_g,avg_flux_per_source_cm2,avg_flux_rel_err,avg_dose_per_source_mev_g,\
avg_dose_rel_err\n",
        );
        let mut rows = 0usize;
        for d in &result.detector_results {
            if d.detector_type != srtc_rs::mc3d::detector::DetectorType::Volumetric {
                continue;
            }
            let flux = d.flux_total;
            let flux_unc = d.flux_total_unc;
            let rel = |v: f64, u: f64| if v > 0.0 { u / v } else { 0.0 };
            csv.push_str(&format!(
                "{},{},{:.6e},{:.4e},{:.6e},{:.6e},{:.4e},{:.6e},{:.4e}\n",
                d.detector_id,
                d.detector_name,
                d.region_volume_cm3.unwrap_or(f64::NAN),
                d.region_volume_rel_err.unwrap_or(f64::NAN),
                d.region_mass_g.unwrap_or(f64::NAN),
                flux,
                rel(flux, flux_unc),
                d.dose.unwrap_or(0.0),
                rel(d.dose.unwrap_or(0.0), d.dose_unc.unwrap_or(0.0)),
            ));
            rows += 1;
        }
        if rows > 0 {
            let out = dir.join("forward_summary.csv");
            fs::write(&out, csv)?;
            println!(
                "[mc3d] wrote summary ({rows} detectors) -> {}",
                out.display()
            );
        }
    }

    // Track JSON for the viewer.
    if want_tracks {
        let path = opts
            .track_output
            .clone()
            .unwrap_or_else(|| PathBuf::from("tracks.json"));
        if let Some(parent) = path.parent() {
            fs::create_dir_all(parent).ok();
        }
        let track_file = std::io::BufWriter::new(fs::File::create(&path)?);
        runner
            .write_tracks_json(track_file)
            .map_err(|e| anyhow::anyhow!("writing {}: {e}", path.display()))?;
        println!(
            "[mc3d] wrote {} tracks -> {}",
            runner.recorded_tracks.len(),
            path.display()
        );
    }

    // Totals readout: flux alongside dose. `dose` alone was the only scalar a
    // finished run reported, so the F4 (flux) half of every volumetric tally was
    // invisible unless you opened the 600-group array yourself.
    {
        // `detector_results`, NOT `result.detector_results`. The former is the
        // clone that unit normalisation and the per-species rebuild act on and
        // that the tally export reads; printing the original meant the console
        // and tally.json disagreed on the same quantity.
        let vols: Vec<_> = detector_results
            .iter()
            .filter(|d| d.detector_type == srtc_rs::mc3d::detector::DetectorType::Volumetric)
            .collect();
        if !vols.is_empty() {
            let rel = |v: f64, u: f64| if v > 0.0 { 100.0 * u / v } else { 0.0 };
            // A coupled run is folded against the environment, so its tallies are
            // absolute in the environment's own units — not per source particle,
            // and its dose has already been converted out of MeV/g by
            // `normalise_dose_units`. Printing the forward heading over it is how
            // a reader talks themselves into the wrong unit.
            let coupled = matches!(
                config.workflow,
                srtc_rs::mc3d::config::WorkflowMode::SurfaceCoupled { .. }
            );
            let (heading, dose_unit) = if coupled {
                (
                    "--- per-detector totals (absolute, environment units) ---",
                    "rad",
                )
            } else {
                ("--- per-detector totals (per source particle) ---", "MeV/g")
            };
            println!("{heading}");
            for d in vols {
                println!(
                    "detector {:>3} {}: flux = {:.5e} 1/cm^2 (±{:.2}%), dose = {:.5e} {dose_unit} (±{:.2}%)",
                    d.detector_id,
                    d.detector_name,
                    d.flux_total,
                    rel(d.flux_total, d.flux_total_unc),
                    d.dose.unwrap_or(0.0),
                    rel(d.dose.unwrap_or(0.0), d.dose_unc.unwrap_or(0.0)),
                );
            }
        }
    }

    println!(
        "[mc3d] mode={:?} detectors={} FOM={:.3e} cpu={:.2}s",
        result.mode,
        result.detector_results.len(),
        result.fom,
        result.cpu_time_s
    );
    {
        use std::sync::atomic::Ordering::Relaxed;
        let q = srtc_rs::mc3d::track::GEOM_STATS_QUERIES.load(Relaxed);
        let sk = srtc_rs::mc3d::track::GEOM_STATS_SKIPPED.load(Relaxed);
        let rf = srtc_rs::mc3d::track::GEOM_STATS_REFRESHES.load(Relaxed);
        if q + sk > 0 && std::env::var_os("SRTC_GEOM_STATS").is_some() {
            let qns = srtc_rs::mc3d::track::GEOM_STATS_QUERY_NS.load(Relaxed);
            let sns = srtc_rs::mc3d::track::GEOM_STATS_SAFETY_NS.load(Relaxed);
            println!(
                "[mc3d] geometry: boundary queries {q} ({:.2}s) · safety-skipped {sk} \
                 ({:.1}%) · safety refreshes {rf} ({:.2}s)",
                qns as f64 * 1e-9,
                100.0 * sk as f64 / (q + sk) as f64,
                sns as f64 * 1e-9,
            );
            println!(
                "[mc3d] query breakdown: candidates {:.2}s · seeding {:.2}s · probes {} ({:.2}s)",
                geometry::WALK_CAND_NS.load(Relaxed) as f64 * 1e-9,
                geometry::WALK_SEED_NS.load(Relaxed) as f64 * 1e-9,
                geometry::WALK_PROBES.load(Relaxed),
                geometry::WALK_PROBE_NS.load(Relaxed) as f64 * 1e-9,
            );
            println!(
                "[mc3d] containment: parity {:.2}s · winding {:.2}s",
                geometry::CONTAIN_PARITY_NS.load(Relaxed) as f64 * 1e-9,
                geometry::CONTAIN_WINDING_NS.load(Relaxed) as f64 * 1e-9,
            );
        }
    }
    Ok(())
}

/// Whether this binary can build into the library at `data_dir`, why not, and the
/// checkout it would build from.
fn build_capability(data_dir: &Path) -> (bool, Option<String>, &'static Path) {
    let repo = Path::new(env!("CARGO_MANIFEST_DIR"));
    // The condition `srtc_data::synthesis_inputs_available` tests, spelled
    // out here rather than re-exported from that crate: everything under
    // `srtc-data/src` is hashed into the cross-section digest
    // (scripts/data_version.sh), so adding even a `pub use` there disowns
    // every built library — 184 MB of jendl-5 and a multi-hour rebuild —
    // over a line that changes no physics.
    //
    // Both halves are needed: the compendium says WHAT a material is, the
    // raw ENDF evaluations (data/reference/endf, ~32 GB, never shipped in
    // an image or a data release) are what either layer is built FROM.
    // Testing only the compendium reported a checkout without the ENDF
    // store as able to rebuild, and the job then failed.
    let has_compendium = repo.join("data/compendium/materials.csv").is_file();
    // The raw files of the library THIS directory was built from; each
    // sublibrary may come from any library in its search order (TENDL-2025
    // takes electrons and photons from ENDF/B-VIII.1).
    let library = library_for(data_dir, None).unwrap_or_else(|_| "jendl5".into());
    let selection = library
        .parse::<srtc_data::LibrarySelection>()
        .unwrap_or_default();
    let store_name = selection.search_order()[0];
    let endf_root = repo.join("data/reference/endf");
    let endf_dir = endf_root.join(store_name);
    // A charged-particle library is rebuilt without the neutron sublibrary.
    let omits_neutrons = srtc_data::library_omits_neutrons(data_dir);
    let subs: &[&str] = if omits_neutrons {
        &["photo", "e", "p"]
    } else {
        &["photo", "e", "p", "n"]
    };
    let has_endf = subs.iter().all(|sub| {
        selection
            .search_order()
            .iter()
            .any(|lib| endf_root.join(lib).join(sub).is_dir())
    });
    let can_rebuild = has_compendium && has_endf;
    let cannot_rebuild_reason = if !has_compendium {
        Some(format!(
            "this srtc binary was built from {}, which is not on this machine \
             (a deployed image carries the libraries, not the source checkout)",
            repo.display()
        ))
    } else if !has_endf {
        Some(format!(
            "no raw {store_name} evaluations under {} ({}); fetch them with \
             scripts/fetch_evaluations.py --library {store_name}{}",
            endf_dir.display(),
            subs.join("/"),
            if omits_neutrons {
                " --charged-only"
            } else {
                ""
            }
        ))
    } else {
        None
    };
    (can_rebuild, cannot_rebuild_reason, repo)
}

fn run_data_command(command: DataCommand, jobs: usize) -> Result<()> {
    // One build at a time into a library: each rewrites the whole of it.
    let _lock = match &command {
        DataCommand::BuildMaterial { out, .. }
        | DataCommand::RunLibrary { out, .. }
        | DataCommand::BuildMultigroup { out, .. } => Some(BuildLock::acquire(out)?),
        _ => None,
    };
    match command {
        DataCommand::Fetch { manifest } => {
            let manifest_path = manifest.clone();
            let manifest = DataManifest::load(&manifest)?;
            let manifest_dir = manifest_path
                .parent()
                .unwrap_or_else(|| Path::new("data/manifests"));
            for source in manifest.enabled_sources() {
                eprintln!(
                    "fetching {} -> {}",
                    source.name,
                    source.cache_file.display()
                );
                fetch_source_with_manifest_dir(source, manifest_dir)?;
            }
        }
        DataCommand::Process { manifest, out } => {
            let manifest = DataManifest::load(&manifest)?;
            let out = out.unwrap_or_else(|| manifest.processed_dir.clone());
            process_manifest(&manifest, &out)?;
            eprintln!("processed data written to {}", out.display());
        }
        DataCommand::BuildMaterial {
            materials,
            out,
            library,
            charged_only,
        } => {
            if materials.is_empty() {
                anyhow::bail!("build-material requires --materials");
            }
            let list = materials.join(",");
            let out_s = out.display().to_string();
            let library = library_for(&out, library.as_deref())?;
            let neutrons = neutrons_for(&out, charged_only)?;
            for sub in ["process-run", "build-multigroup"] {
                let mut argv = vec![
                    "srtc",
                    "data",
                    sub,
                    "--materials",
                    &list,
                    "--out",
                    &out_s,
                    "--library",
                    &library,
                ];
                if !neutrons {
                    argv.push("--charged-only");
                }
                let cli = Cli::try_parse_from(argv)
                    .with_context(|| format!("building the {sub} step"))?;
                let Some(Command::Data { command }) = cli.command else {
                    unreachable!("argv names the data subcommand");
                };
                eprintln!("build-material: {sub} --materials {list}");
                run_data_command(command, jobs)?;
            }
        }
        DataCommand::AddMaterial {
            materials,
            out,
            library,
            charged_only,
            from_dir,
            fetch_only,
        } => {
            let repo = Path::new(env!("CARGO_MANIFEST_DIR"));
            let script = repo.join("scripts/fetch_evaluations.py");
            if !script.is_file() {
                anyhow::bail!(
                    "add-material needs a source checkout: {} is not there",
                    script.display()
                );
            }
            // Fail on a bad name before anything is downloaded.
            let names: Vec<&str> = materials.iter().map(String::as_str).collect();
            srtc_data::resolve_run_material_ids(repo, &names)?;
            let library = library_for(&out, library.as_deref())?;
            let store_name = library_store_name(&library)?;
            let neutrons = neutrons_for(&out, charged_only)?;
            let mut fetch = std::process::Command::new("python3");
            fetch
                .current_dir(repo)
                .arg(&script)
                .arg("--library")
                .arg(store_name);
            if !neutrons {
                fetch.arg("--charged-only");
            }
            if let Some(dir) = &from_dir {
                fetch.arg("--downloads").arg(dir);
            }
            eprintln!("add-material: making sure the raw {store_name} evaluations are here");
            let status = fetch
                .status()
                .with_context(|| format!("running {}", script.display()))?;
            // 4 = some nuclide is in no library: reported, and not fatal.
            if !status.success() && status.code() != Some(4) {
                anyhow::bail!(
                    "the raw evaluations could not be fetched (see above); nothing was built"
                );
            }
            if !fetch_only {
                run_data_command(
                    DataCommand::BuildMaterial {
                        materials,
                        out,
                        library: Some(library),
                        charged_only: !neutrons,
                    },
                    jobs,
                )?;
            }
        }
        DataCommand::RunLibrary {
            materials,
            out,
            library,
            charged_only,
            replace,
        } => {
            let repo = Path::new(env!("CARGO_MANIFEST_DIR"));
            let names: Vec<&str> = materials.iter().map(String::as_str).collect();
            if names.is_empty() {
                anyhow::bail!(
                    "process-run requires at least one material name (--materials Al,Si)"
                );
            }
            let library = library_for(&out, library.as_deref())?;
            let lib_sel = library
                .parse::<srtc_data::LibrarySelection>()
                .with_context(|| format!("invalid --library value {:?}", library))?;
            let mut material_ids = srtc_data::resolve_run_material_ids(repo, &names)?;
            if !replace {
                let existing = existing_run_material_ids(&out);
                let added = material_ids
                    .iter()
                    .filter(|id| !existing.contains(id))
                    .count();
                for id in existing {
                    // A user material whose definition is gone (deleted, or
                    // another account's) cannot be built again. Its data is left
                    // out; a run that needs it is told it is not built.
                    if srtc_rs::physics::MaterialKind::from_id(id).is_err() {
                        eprintln!(
                            "process-run: material {id} is no longer defined; leaving it out"
                        );
                        continue;
                    }
                    if !material_ids.contains(&id) {
                        material_ids.push(id);
                    }
                }
                eprintln!(
                    "process-run: {added} new material(s); rebuilding {} in total with those \
                     already in {} (--replace writes only the listed ones)",
                    material_ids.len(),
                    out.display()
                );
            }
            let neutrons = neutrons_for(&out, charged_only)?;
            srtc_data::process_run_libraries_with_selection(
                repo,
                &material_ids,
                &out,
                lib_sel,
                neutrons,
            )?;
            srtc_rs::provenance::write_data_stamp_layer(
                &out,
                srtc_rs::provenance::DataLayer::Pointwise,
            );
            srtc_rs::library_coverage::record_recipes(
                &out,
                srtc_rs::provenance::DataLayer::Pointwise,
                &material_ids,
            )?;
            eprintln!(
                "evaluated run library written to {} (xs sources {})",
                out.display(),
                srtc_rs::provenance::xs_source_version()
            );
        }
        DataCommand::BuildMultigroup {
            materials,
            out,
            n_groups_e,
            n_groups_g,
            n_groups_hadron,
            e_min_e,
            e_max_e,
            e_min_g,
            e_max_g,
            e_min_h,
            e_max_h,
            l_max,
            library,
            charged_only,
            merge,
            no_merge,
        } => {
            // `--no-merge` is the only way to ask for the destructive behaviour,
            // so it wins over the (now default-on) `--merge`.
            let merge = merge && !no_merge;
            let repo = Path::new(env!("CARGO_MANIFEST_DIR"));
            let names: Vec<&str> = materials.iter().map(String::as_str).collect();
            if names.is_empty() {
                anyhow::bail!(
                    "build-multigroup requires at least one material (--materials Al,Si)"
                );
            }
            let library = library_for(&out, library.as_deref())?;
            let lib_sel = library
                .parse::<srtc_data::LibrarySelection>()
                .with_context(|| format!("invalid --library value {:?}", library))?;
            let material_ids = srtc_data::resolve_run_material_ids(repo, &names)?;
            let energy_groups = srtc_data::EnergyGroupConfig {
                hadron: Some(srtc_data::EnergyGroupSpec::log_uniform(
                    e_min_h,
                    Some(e_max_h),
                    n_groups_hadron,
                )),
                electron: Some(srtc_data::EnergyGroupSpec::log_uniform(
                    e_min_e,
                    Some(e_max_e),
                    n_groups_e,
                )),
                photon: Some(srtc_data::EnergyGroupSpec::log_uniform(
                    e_min_g,
                    Some(e_max_g),
                    n_groups_g,
                )),
                neutron: None,
            };
            let mut cfg = srtc_data::MultigroupBuildConfig::from_energy_groups(
                out.clone(),
                &energy_groups,
                srtc_data::SpectrumEnergyCaps::default(),
                l_max,
                jobs,
            );
            cfg.library = lib_sel;
            cfg.neutrons = neutrons_for(&out, charged_only)?;
            let mut build_ids = material_ids.clone();
            // Mesh-compatible materials already in the file. `build_multigroup`
            // rewrites the file wholesale, so under `--merge` these have to come
            // along; the question is only whether they are REUSED verbatim or
            // rebuilt from the evaluations. Reusing turns "add one material"
            // from O(library) into O(1) — measured 71 s → 30 s on a 13-material
            // library, and flat rather than growing as materials accumulate.
            // Headers only (ids and mesh); the build copies each reused
            // material's matrices one at a time instead of holding them all.
            let mut reuse: Vec<u16> = Vec::new();
            let existing = out.join("multigroup_coupled.h5");
            if merge {
                if existing.is_file() {
                    if let Ok(loaded) = srtc_data::read_multigroup_headers(&existing) {
                        let eg = &cfg.energy_groups;
                        // Reuse only when the stamp says the existing tables came
                        // from THIS cross-section code; a mismatch means mixing
                        // two versions of the physics into one library, which
                        // nothing downstream could detect.
                        let stamp_ok =
                            std::fs::read_to_string(out.join(srtc_rs::provenance::DATA_STAMP_FILE))
                                .ok()
                                .and_then(|t| {
                                    t.lines()
                                        .filter_map(|l| l.split_once('='))
                                        .find(|(k, _)| k.trim() == "xs_source_version")
                                        .map(|(_, v)| {
                                            v.trim().trim_matches('"')
                                                == srtc_rs::provenance::xs_source_version()
                                        })
                                })
                                .unwrap_or(false);
                        for m in loaded {
                            let compatible = m.n_h() == eg.expected_n_h()
                                && m.n_e() == eg.expected_n_e()
                                && m.n_g() == eg.expected_n_g()
                                && m.n_n() == eg.expected_n_n();
                            if !compatible || build_ids.contains(&m.material_id) {
                                continue;
                            }
                            // A schema-1/2 material (no helium, or no d / t
                            // blocks) has a different coupled size: rebuild it
                            // — never reuse it verbatim beside schema-3 ones,
                            // and never drop it.
                            let current_schema = m.n_alpha() == eg.expected_n_h()
                                && m.n_he3() == eg.expected_n_h()
                                && m.n_deuteron() == eg.expected_n_h()
                                && m.n_triton() == eg.expected_n_h();
                            if stamp_ok && current_schema {
                                reuse.push(m.material_id);
                            } else {
                                build_ids.push(m.material_id);
                            }
                        }
                    }
                }
                build_ids.sort_unstable();
            } else {
                // Destructive path: say out loud what is about to be lost. Silence
                // here is what let a 47-material library become a 4-material one
                // with an exit code of 0.
                if let Ok(loaded) = srtc_data::read_multigroup_headers(&existing) {
                    let dropped: Vec<u16> = loaded
                        .iter()
                        .map(|m| m.material_id)
                        .filter(|id| !build_ids.contains(id))
                        .collect();
                    if !dropped.is_empty() {
                        eprintln!(
                            "srtc: --no-merge: DISCARDING {} material(s) already in {} \
                             (keeping only the {} requested). Dropped ids: {:?}",
                            dropped.len(),
                            existing.display(),
                            build_ids.len(),
                            dropped
                        );
                    }
                }
            }
            let built = srtc_data::build_multigroup_incremental(
                repo,
                &build_ids,
                (!reuse.is_empty()).then_some(srtc_data::MultigroupReuse {
                    from: &existing,
                    ids: &reuse,
                }),
                &cfg,
            )?;
            // Confirm the file reads back (headers: every material present).
            let path = out.join("multigroup_coupled.h5");
            let loaded = srtc_data::read_multigroup_headers(&path)?;
            srtc_rs::provenance::write_data_stamp_layer(
                &out,
                srtc_rs::provenance::DataLayer::Multigroup,
            );
            // Only what was built now: a reused material keeps its own record.
            srtc_rs::library_coverage::record_recipes(
                &out,
                srtc_rs::provenance::DataLayer::Multigroup,
                &build_ids,
            )?;
            eprintln!(
                "build-multigroup: wrote {} material(s), reloaded {} from {} (xs sources {})",
                built.len(),
                loaded.len(),
                path.display(),
                srtc_rs::provenance::xs_source_version()
            );
        }
        DataCommand::BuildNiel {
            materials,
            out,
            element_table,
            neutron_table,
        } => {
            use srtc_rs::damage::niel_calc::coulomb_niel_curve_for;
            if let Some(path) = neutron_table {
                return write_neutron_niel_table(&path);
            }
            if let Some(path) = element_table {
                let repo = Path::new(env!("CARGO_MANIFEST_DIR"));
                anyhow::ensure!(
                    repo.join("data/reference/endf").is_dir(),
                    "--element-table needs the raw ENDF store (data/reference/endf)"
                );
                let cat = srtc_data::endf_catalog::EndfCatalog::from_repo(repo);
                let grid = srtc_rs::damage::niel_calc::energy_grid(ParticleKind::Proton);
                let mut columns: Vec<(u32, Vec<f64>)> = Vec::new();
                for z in 1..=92u32 {
                    match srtc_data::niel_nuclear::proton_nuclear_niel_for_z(&cat, z, &grid) {
                        Ok(v) if v.iter().any(|(_, n)| *n > 0.0) => {
                            columns.push((z, v.iter().map(|(_, n)| *n).collect()));
                        }
                        _ => eprintln!("  Z={z}: no proton nuclear term"),
                    }
                }
                let mut text = String::from(
                    "# Proton nuclear-inelastic NIEL per element [MeV cm2/g of that element]:\n\
                     # ENDF MF6 MT5 recoil spectra of every natural isotope, Lindhard-Robinson\n\
                     # partition (Akkerman 2001 sec. 6.2 method). A material's nuclear term is the\n\
                     # weight-fraction sum of its elements' columns (Bragg additivity).\n\
                     # Generated by `srtc data build-niel --element-table`.\n",
                );
                text.push_str("energy_MeV");
                for (z, _) in &columns {
                    text.push_str(&format!(",Z{z}"));
                }
                text.push('\n');
                for (i, e) in grid.iter().enumerate() {
                    text.push_str(&format!("{e}"));
                    for (_, col) in &columns {
                        text.push_str(&format!(",{:.4e}", col[i]));
                    }
                    text.push('\n');
                }
                fs::write(&path, text).with_context(|| format!("writing {}", path.display()))?;
                println!("wrote {} ({} elements)", path.display(), columns.len());
                return Ok(());
            }
            fs::create_dir_all(&out).with_context(|| format!("creating {}", out.display()))?;
            // Nuclear (hadronic-inelastic) term needs the raw ENDF store — a
            // source checkout. Without it the proton curve is Coulomb-only, and
            // the CSV header says so.
            let repo = Path::new(env!("CARGO_MANIFEST_DIR"));
            let catalog = repo
                .join("data/reference/endf")
                .is_dir()
                .then(|| srtc_data::endf_catalog::EndfCatalog::from_repo(repo));
            for name in &materials {
                // A DDD semiconductor name (si, gaas, ge, gan, sic, sio2) takes
                // its stoichiometry; anything else is a compendium material.
                let (elements, display, slug, basis) =
                    match name.parse::<srtc_rs::damage::Material>() {
                        Ok(m) => (
                            m.elements(),
                            m.name().to_string(),
                            m.name().to_string(),
                            "stoichiometric composition",
                        ),
                        Err(_) => {
                            let kind: MaterialKind = name
                                .parse()
                                .with_context(|| format!("unknown material '{name}'"))?;
                            (
                                kind.elements().to_vec(),
                                kind.name().to_string(),
                                kind.slug().to_string(),
                                "compendium composition",
                            )
                        }
                    };
                for particle in [ParticleKind::Proton, ParticleKind::Electron] {
                    let curve = coulomb_niel_curve_for(&elements, particle, &display, &slug)
                        .with_context(|| format!("computing NIEL for {name} ({particle})"))?;
                    let mut points: Vec<(f64, f64)> = curve.points().to_vec();
                    let nuclear_note;
                    if particle == ParticleKind::Proton {
                        if let Some(cat) = &catalog {
                            let grid: Vec<f64> = points.iter().map(|(e, _)| *e).collect();
                            let mut nuclear = vec![0.0_f64; grid.len()];
                            let mut covered = Vec::new();
                            let mut missing = Vec::new();
                            for el in &elements {
                                match srtc_data::niel_nuclear::proton_nuclear_niel_for_z(
                                    cat, el.z, &grid,
                                ) {
                                    Ok(v) if !v.is_empty() => {
                                        for (i, (_, n)) in v.iter().enumerate() {
                                            nuclear[i] += el.weight_fraction * n;
                                        }
                                        covered.push(el.element.clone());
                                    }
                                    _ => missing.push(el.element.clone()),
                                }
                            }
                            if !covered.is_empty() {
                                for (i, p) in points.iter_mut().enumerate() {
                                    p.1 += nuclear[i];
                                }
                            }
                            nuclear_note = format!(
                                "Proton curve = Coulomb + NUCLEAR-INELASTIC (ENDF MF6 MT5 recoil\n# spectra of every natural isotope; Akkerman 2001 sec. 6.2 method) for\n# elements [{}]{}",
                                covered.join(","),
                                if missing.is_empty() {
                                    ".".to_string()
                                } else {
                                    format!("; Coulomb-only for [{}] (no evaluation).", missing.join(","))
                                }
                            );
                        } else {
                            // No raw ENDF store (a deployed server, a bundle): the
                            // shipped per-element table carries the same term.
                            let (with_nuclear, missing) =
                                srtc_rs::damage::add_proton_nuclear_term(&curve, &elements)?;
                            points = with_nuclear.points().to_vec();
                            nuclear_note = format!(
                                "Proton curve = Coulomb + NUCLEAR-INELASTIC from the shipped per-element\n# table (data/niel/proton_nuclear_elements.csv){}",
                                if missing.is_empty() {
                                    ".".to_string()
                                } else {
                                    format!("; Coulomb-only for [{}] (no evaluation).", missing.join(","))
                                }
                            );
                        }
                    } else {
                        nuclear_note = "Electron curves are complete physics.".to_string();
                    }
                    let plabel = match particle {
                        ParticleKind::Proton => "proton",
                        _ => "electron",
                    };
                    let thresholds = elements
                        .iter()
                        .map(|el| {
                            format!(
                                "{} {} eV",
                                el.element,
                                srtc_rs::damage::niel_calc::displacement_threshold_ev(el.z)
                            )
                        })
                        .collect::<Vec<_>>()
                        .join(", ");
                    let path = out.join(format!("{slug}_{plabel}.csv"));
                    let mut text = format!(
                        "# NIEL for {plabel}s in {display} — COMPUTED\n# Akkerman 2001 formalism: screened relativistic Rutherford / MFM,\n# Lindhard-Robinson partition, Bragg additivity over the {basis}.\n# Displacement thresholds: {thresholds}.\n# {nuclear_note}\n# Generated by `srtc data build-niel`; see docs/NIEL_EXPLORATION.md.\nenergy_MeV,niel_MeV_cm2_per_g\n",
                    );
                    for (e, v) in &points {
                        text.push_str(&format!("{e},{v:.4e}\n"));
                    }
                    fs::write(&path, text)
                        .with_context(|| format!("writing {}", path.display()))?;
                    eprintln!("build-niel: wrote {}", path.display());
                }
            }
        }
        DataCommand::Coverage {
            materials,
            data_dir,
            pointwise_only,
        } => {
            let mut ids = Vec::with_capacity(materials.len());
            for name in &materials {
                // A number is an id, whatever is or is not defined under it.
                match name.trim().parse::<u16>() {
                    Ok(id) => ids.push(id),
                    Err(_) => ids.push(
                        name.parse::<srtc_rs::physics::MaterialKind>()
                            .with_context(|| format!("unknown material '{name}'"))?
                            .id(),
                    ),
                }
            }
            let mut layers = vec![provenance::DataLayer::Pointwise];
            if !pointwise_only {
                layers.push(provenance::DataLayer::Multigroup);
            }
            let missing = srtc_rs::library_coverage::unbuilt(&data_dir, &ids, &layers)?;
            let (can_build, reason, _) = build_capability(&data_dir);
            let out = serde_json::json!({
                "schema": "srtc.coverage/1",
                "data_dir": data_dir.display().to_string(),
                "missing": missing.iter().map(|m| m.to_json()).collect::<Vec<_>>(),
                "can_build": can_build,
                "cannot_build_reason": reason,
            });
            println!("{}", serde_json::to_string_pretty(&out)?);
        }
        DataCommand::Status { data_dir } => {
            // Everything a caller needs to decide what to DO about a stale
            // library, in one place: which layer is behind, what that layer
            // blocks, the command that fixes it, and — the part no message could
            // previously answer — whether this binary is even able to run that
            // command. A deployed runtime image has the pre-built HDF5 but not
            // the source checkout the synthesis reads, so `can_rebuild` is false
            // there and the only remedy is reloading the volume from a host that
            // can. Offering a rebuild button that always fails is worse than
            // saying so.
            let (can_rebuild, cannot_rebuild_reason, repo) = build_capability(&data_dir);
            let omits_neutrons = srtc_data::library_omits_neutrons(&data_dir);
            let expected = srtc_rs::provenance::xs_source_version();
            let layers = srtc_rs::provenance::read_data_layers(&data_dir);
            let mut out = serde_json::json!({
                "data_dir": data_dir.display().to_string(),
                "expected_version": expected,
                "can_rebuild": can_rebuild,
                "cannot_rebuild_reason": cannot_rebuild_reason,
                // "evaluated", or "omitted" for a charged-particle library.
                "neutron_data": if omits_neutrons { "omitted" } else { "evaluated" },
                "source_repo": repo.display().to_string(),
                "srtc_commit": srtc_rs::provenance::git_commit(),
            });
            match layers {
                None => {
                    out["status"] = serde_json::json!("unknown");
                    out["layers"] = serde_json::json!([]);
                }
                Some(layers) => {
                    use srtc_rs::provenance::LayerState;
                    let mut worst = "current";
                    let rows: Vec<serde_json::Value> = layers
                        .iter()
                        .map(|(layer, state)| {
                            let (label, found) = match state {
                                LayerState::Absent => ("absent", None),
                                LayerState::Current => ("current", Some(expected.to_string())),
                                LayerState::Stale { found } => ("stale", Some(found.clone())),
                                LayerState::Unstamped => ("unstamped", None),
                            };
                            if !state.usable() {
                                worst = if label == "stale" {
                                    "stale"
                                } else {
                                    "unstamped"
                                };
                            }
                            // The second, independent reading: the version keys
                            // say which code built a layer, `content` says
                            // whether these are still the bytes it built.
                            use srtc_rs::provenance::ContentState;
                            let content = match provenance::read_layer_content(&data_dir, *layer) {
                                ContentState::Match => "match",
                                ContentState::Mismatch { .. } => "mismatch",
                                ContentState::NotRecorded => "not_recorded",
                                ContentState::Absent => "absent",
                            };
                            // Deliberately NOT folded into `worst`: the
                            // top-level `status` is a closed vocabulary the
                            // viewer's typed client switches on
                            // (current/stale/unstamped/unknown), and widening it
                            // from here would emit a value the GUI cannot read.
                            // The per-layer field carries the finding instead.
                            serde_json::json!({
                                "layer": layer.name(),
                                "status": label,
                                "found_version": found,
                                "content": content,
                                "digest": provenance::layer_content_digest(&data_dir, *layer),
                                "read_by": layer.read_by(),
                                "rebuild_command": layer.rebuild_command(&data_dir),
                            })
                        })
                        .collect();
                    // A directory holding NO layer is not a current library — it
                    // is no library. "Every present layer is current" is vacuously
                    // true there, which reported a missing directory as `current`.
                    // `unstamped` is the closed-vocabulary value that means "cannot
                    // be verified, refuse" to the viewer.
                    if layers.iter().all(|(_, s)| matches!(s, LayerState::Absent)) {
                        worst = "unstamped";
                    }
                    out["status"] = serde_json::json!(worst);
                    out["layers"] = serde_json::json!(rows);
                }
            }
            println!("{}", serde_json::to_string_pretty(&out)?);
        }
        DataCommand::XsProvenance {
            materials,
            out,
            library,
        } => {
            let repo = Path::new(env!("CARGO_MANIFEST_DIR"));
            let lib_sel = library
                .parse::<srtc_data::LibrarySelection>()
                .with_context(|| format!("invalid --library value {:?}", library))?;
            let material_ids = if materials.is_empty() {
                Vec::new()
            } else {
                let names: Vec<&str> = materials.iter().map(String::as_str).collect();
                srtc_data::resolve_run_material_ids(repo, &names)?
            };
            let rows = srtc_data::material_provenance(repo, &material_ids, lib_sel)?;
            print!("{}", srtc_data::summarize_provenance(&rows));
            if let Some(path) = out {
                srtc_data::write_provenance_csv(&rows, &path)?;
                eprintln!(
                    "xs-provenance: wrote {} rows to {}",
                    rows.len(),
                    path.display()
                );
            }
        }
        DataCommand::EndfFiles { elements, library } => {
            // The publish/fetch scripts package exactly this, so a fetched element
            // can never differ from what `process-run` / `build-multigroup` read:
            // both go through `EndfCatalog::resolve_element`, the one seam every
            // stack shares, for the only four sublibraries a build reads.
            let repo = Path::new(env!("CARGO_MANIFEST_DIR"));
            let endf_root = repo.join("data/reference/endf");
            let lib_sel = library
                .parse::<srtc_data::LibrarySelection>()
                .with_context(|| format!("invalid --library value {:?}", library))?;
            let catalog = srtc_data::endf_catalog::EndfCatalog::for_selection(repo, lib_sel);
            let zs: Vec<u32> = if elements.is_empty() {
                srtc_data::isotopes::tabulated_elements()
            } else {
                elements
                    .iter()
                    .map(|e| {
                        e.trim()
                            .parse::<u32>()
                            .ok()
                            .or_else(|| {
                                (1..=118).find(|&z| {
                                    srtc_data::endf_catalog::element_symbol(z)
                                        .eq_ignore_ascii_case(e.trim())
                                })
                            })
                            .with_context(|| format!("unknown element {e:?}"))
                    })
                    .collect::<Result<_>>()?
            };
            let mut out = Vec::new();
            for z in zs {
                let mut files = Vec::new();
                let mut missing = Vec::new();
                for folder in ["p", "n", "e", "photo"] {
                    match catalog.resolve_element(folder, z) {
                        Ok(shares) => {
                            for s in shares {
                                let rel = s.path.strip_prefix(&endf_root).unwrap_or(&s.path);
                                files.push(serde_json::json!({
                                    "sublibrary": folder,
                                    "a": s.a,
                                    "atom_share": s.atom_share,
                                    "library": s.library,
                                    "path": rel.to_string_lossy(),
                                }));
                            }
                        }
                        Err(e) => missing.push(serde_json::json!({
                            "sublibrary": folder,
                            "reason": format!("{e:#}"),
                        })),
                    }
                }
                out.push(serde_json::json!({
                    "z": z,
                    "symbol": srtc_data::endf_catalog::element_symbol(z),
                    "files": files,
                    "missing": missing,
                }));
            }
            println!("{}", serde_json::to_string_pretty(&out)?);
        }
        DataCommand::Inspect {
            data_dir,
            particle,
            material,
        } => {
            let tables = PhysicsTables::load_for(&data_dir, &[material])?;
            for energy in [1.0, 10.0, 100.0, 1000.0] {
                let stopping = tables
                    .stopping_power(particle, material, energy)
                    .unwrap_or(0.0);
                let sigma = if particle == ParticleKind::Photon {
                    tables.photon_total_cm2_g(material, energy).unwrap_or(0.0)
                } else {
                    let channels = tables.reaction_channels(particle, material, energy);
                    channels.iter().map(|(_, v)| *v).sum()
                };
                println!("{particle},{material},{energy:.3},{stopping:.6e},{sigma:.6e}");
            }
        }
    }
    Ok(())
}

/// Rough CSDA range [g/cm²] by integrating 1/S(E) — used to size the auto slab so a
/// charged particle stops inside it.
fn csda_range_estimate(
    tables: &PhysicsTables,
    kind: ParticleKind,
    material: MaterialKind,
    e0: f64,
    e_cut: f64,
) -> Option<f64> {
    if e0 <= e_cut {
        return Some(0.0);
    }
    let n = 300;
    let (ln_lo, ln_hi) = (e_cut.max(1e-4).ln(), e0.ln());
    let d = (ln_hi - ln_lo) / n as f64;
    let mut range = 0.0;
    let mut prev: Option<(f64, f64)> = None;
    for i in 0..=n {
        let e = (ln_lo + d * i as f64).exp();
        let s = tables.stopping_power(kind, material, e)?;
        if s <= 0.0 {
            continue;
        }
        let inv = 1.0 / s;
        if let Some((e_p, inv_p)) = prev {
            range += 0.5 * (inv + inv_p) * (e - e_p);
        }
        prev = Some((e, inv));
    }
    (range > 0.0).then_some(range)
}

fn debug_trace(
    particle: &str,
    energy_mev: f64,
    material: &str,
    thickness: Option<f64>,
    config: &Path,
    seed: u64,
    output: Option<PathBuf>,
) -> Result<()> {
    use std::str::FromStr;
    let kind = ParticleKind::from_str(particle).map_err(|_| {
        anyhow::anyhow!("invalid particle {particle:?} (use proton|neutron|electron|photon)")
    })?;
    let mat = MaterialKind::from_str(material)
        .map_err(|_| anyhow::anyhow!("invalid material {material:?}"))?;
    let cfg = read_config(config)?;
    let e_cut = cfg.transport.min_energy_mev;
    let engine = TransportEngine::with_materials(cfg, &[mat])?;

    let is_charged = !matches!(kind, ParticleKind::Neutron | ParticleKind::Photon);
    let thickness_g_cm2 = thickness.unwrap_or_else(|| {
        if is_charged {
            csda_range_estimate(engine.tables(), kind, mat, energy_mev, e_cut)
                .map(|r| 1.5 * r)
                .unwrap_or(50.0)
        } else {
            50.0
        }
    });

    let trace = engine.trace_single(kind, energy_mev, mat, thickness_g_cm2, seed);
    let out = output.unwrap_or_else(|| {
        PathBuf::from(format!(
            "debug/trace_{particle}_{energy_mev}MeV_{material}.txt"
        ))
    });
    trace.write_report(&out, engine.tables(), e_cut)?;
    eprintln!(
        "Traced {} {} MeV through {:.4} g/cm² {} ({} events) -> {}",
        particle,
        energy_mev,
        thickness_g_cm2,
        material,
        trace.events.len(),
        out.display()
    );
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn compare_oltaris(
    config: &Path,
    depths: &Path,
    spectra_dir: &Path,
    histories_per_bin: u64,
    seed: u64,
    output: &Path,
    emit_3d: bool,
    data_dir: &Path,
    mg_data_dir: &Path,
    histories_3d: usize,
) -> Result<()> {
    let cfg = read_config(config)?;
    // Incident fluence (config source spectrum) — reused to drive the optional 3D run
    // so the 1D, 3D and OLTARIS transported spectra share one incident condition.
    let incident: Vec<SpectrumPoint> = Spectrum::from_source(&cfg.source)?
        .points
        .into_iter()
        .map(|(energy_mev, value)| SpectrumPoint { energy_mev, value })
        .collect();
    let engine = TransportEngine::new(cfg)?;
    let rows = read_oltaris_dose(depths)?;
    fs::create_dir_all(output).with_context(|| format!("creating {}", output.display()))?;
    let csv_path = output.join("dose_comparison.csv");
    let spectra_path = output.join("particle_spectra.csv");
    let mut writer = provenance::csv_writer(&csv_path)?;
    let mut spectra_writer = provenance::csv_writer(&spectra_path)?;
    writer.write_record([
        "depth_g_cm2",
        "oltaris_dose_rad_day",
        "rust_mc_dose_rad_day",
        "rust_mc_dose_std_dev_rad",
        "rust_mc_proton_dose_rad_day",
        "rust_mc_proton_dose_std_dev_rad",
        "rust_mc_neutron_dose_rad_day",
        "rust_mc_neutron_dose_std_dev_rad",
        "rust_mc_electron_dose_rad_day",
        "rust_mc_electron_dose_std_dev_rad",
        "rust_mc_photon_dose_rad_day",
        "rust_mc_photon_dose_std_dev_rad",
        "ratio",
        "oltaris_peak_MeV",
        "rust_mc_peak_MeV",
        "histories",
    ])?;
    spectra_writer.write_record([
        "shield_depth_g_cm2",
        "particle",
        "bin_low_MeV",
        "bin_high_MeV",
        "weighted_counts",
    ])?;

    println!(
        "{:>8}  {:>12}  {:>12}  {:>10}  {:>10}  {:>10}  {:>10}",
        "g/cm2", "OLT dose", "Rust dose", "MC std dev", "ratio", "OLT peak", "MC peak"
    );
    println!("{}", "-".repeat(86));

    for (i, row) in rows.iter().filter(|r| r.depth_g_cm2 > 0.0).enumerate() {
        let result = engine.run(RunRequest {
            shield_depth_g_cm2: row.depth_g_cm2,
            history_count: histories_per_bin,
            sampling: HistorySamplingMode::FixedPerBin,
            seed: seed + i as u64,
            debug: false,
        })?;
        let olt_dose_rad = row.dose_mgy_day * MGY_TO_RAD;
        let ratio = if olt_dose_rad > 0.0 {
            result.dose_rad_day / olt_dose_rad
        } else {
            0.0
        };
        let olt_peak = oltaris_spectrum_peak(spectra_dir, row.depth_g_cm2).unwrap_or(0.0);
        let mc_peak = result.proton_peak_mev.unwrap_or(0.0);
        let std_dev = result.dose_std_dev_rad.unwrap_or(f64::NAN);
        println!(
            "{:8.4}  {:12.4e}  {:12.4e}  {:10.3e}  {:10.3e}  {:10.3}  {:10.3}",
            row.depth_g_cm2, olt_dose_rad, result.dose_rad_day, std_dev, ratio, olt_peak, mc_peak
        );
        writer.write_record([
            row.depth_g_cm2.to_string(),
            olt_dose_rad.to_string(),
            result.dose_rad_day.to_string(),
            std_dev.to_string(),
            dose_for_particle(&result.dose_rows, ParticleKind::Proton).to_string(),
            std_dev_for_particle(&result.dose_rows, ParticleKind::Proton),
            dose_for_particle(&result.dose_rows, ParticleKind::Neutron).to_string(),
            std_dev_for_particle(&result.dose_rows, ParticleKind::Neutron),
            dose_for_particle(&result.dose_rows, ParticleKind::Electron).to_string(),
            std_dev_for_particle(&result.dose_rows, ParticleKind::Electron),
            dose_for_particle(&result.dose_rows, ParticleKind::Photon).to_string(),
            std_dev_for_particle(&result.dose_rows, ParticleKind::Photon),
            ratio.to_string(),
            olt_peak.to_string(),
            mc_peak.to_string(),
            result.histories.to_string(),
        ])?;

        let spectrum_path = output.join(format!("spectrum_{:.4}gcm2.csv", row.depth_g_cm2));
        write_spectrum_rows(&spectrum_path, row.depth_g_cm2, &result.spectrum_rows)?;
        for spectrum_row in &result.spectrum_rows {
            spectra_writer.write_record([
                row.depth_g_cm2.to_string(),
                particle_label(spectrum_row.particle),
                spectrum_row.bin_low_mev.to_string(),
                spectrum_row.bin_high_mev.to_string(),
                spectrum_row.weighted_counts.to_string(),
            ])?;
        }

        // --- overlay-ready transported proton spectra (1D / 3D / OLTARIS) ---
        let mut sources: Vec<(&str, Vec<(f64, f64)>)> =
            vec![("srtc_1d", proton_curve_1d(&result.spectrum_rows))];

        if emit_3d {
            let shield_mm = row.depth_g_cm2 / MaterialKind::Al.density_g_cm3() * 10.0;
            let seed_3d = seed.wrapping_add(1_000).wrapping_add(i as u64);
            match srtc_rs::validation::oltaris_spectrum_compare::proton_transported_spectrum_3d(
                shield_mm,
                0.1,
                &incident,
                mg_data_dir,
                data_dir,
                histories_3d,
                seed_3d,
            ) {
                Ok(curve_3d) => sources.push(("srtc_3d", curve_3d)),
                Err(e) => eprintln!(
                    "[3d] skipped {:.4} g/cm² ({:.3} mm Al): {e}",
                    row.depth_g_cm2, shield_mm
                ),
            }
        }

        if let Some(olt_path) = oltaris_spectrum_path(spectra_dir, row.depth_g_cm2) {
            sources.push(("oltaris", Spectrum::load(&olt_path)?.points));
        }

        let overlay_path = output.join(format!("overlay_{:.4}gcm2.csv", row.depth_g_cm2));
        write_overlay_spectra(&overlay_path, row.depth_g_cm2, &sources)?;
    }
    writer.flush()?;
    spectra_writer.flush()?;
    eprintln!("Wrote {}", csv_path.display());
    eprintln!("Wrote {}", spectra_path.display());
    eprintln!(
        "Wrote per-depth overlay spectra (overlay_*gcm2.csv, sources: srtc_1d{}, oltaris) to {}",
        if emit_3d { ", srtc_3d" } else { "" },
        output.display()
    );
    Ok(())
}

/// Path to the OLTARIS transported proton spectrum for `depth` [g/cm²], if present.
fn oltaris_spectrum_path(dir: &Path, depth: f64) -> Option<PathBuf> {
    let path = if depth == 0.0 {
        dir.join("350kmx350kmx53deg_proton_0gcm2.csv")
    } else {
        let label = format!("{depth:.1}").replace('.', "p");
        dir.join(format!("350kmx350kmx53deg_proton_{label}gcm2.csv"))
    };
    path.is_file().then_some(path)
}

fn oltaris_spectrum_peak(dir: &Path, depth: f64) -> Option<f64> {
    Spectrum::load(&oltaris_spectrum_path(dir, depth)?)
        .ok()?
        .peak_energy()
}

/// Write one tidy overlay CSV per depth, stacking every source (srtc_1d / srtc_3d /
/// oltaris) in long format. All sources are **differential** flux dΦ/dE per MeV
/// (SRTC per-bin/per-group flux is width-normalized before it gets here), so
/// `flux_native` curves are shape-comparable on a common y-quantity. Absolute
/// normalizations still differ (per day·cm² vs per source particle), so
/// `flux_unit_norm` rescales each source's curve to unit sum for pure shape
/// comparison; plot either grouped by `source`.
fn write_overlay_spectra(
    path: &Path,
    depth_g_cm2: f64,
    sources: &[(&str, Vec<(f64, f64)>)],
) -> Result<()> {
    let mut writer = provenance::csv_writer(path)?;
    writer.write_record([
        "source",
        "shield_depth_g_cm2",
        "energy_MeV",
        "flux_native",
        "flux_unit_norm",
    ])?;
    for (source, curve) in sources {
        let total: f64 = curve.iter().map(|(_, f)| *f).sum();
        for (e, f) in curve {
            let norm = if total > 0.0 { f / total } else { 0.0 };
            writer.write_record([
                source.to_string(),
                depth_g_cm2.to_string(),
                e.to_string(),
                f.to_string(),
                norm.to_string(),
            ])?;
        }
    }
    writer.flush()?;
    Ok(())
}

/// SRTC 1D transported proton spectrum as differential flux `(energy_mev, dΦ/dE)`
/// at bin midpoints. The tally stores the **per-bin** weight sum on a log-spaced
/// grid; dividing by the bin width (E_hi − E_lo) converts it to a differential
/// flux per MeV so it is directly comparable to OLTARIS (which is differential).
/// Without this the log-widening bins inflate high energies and the apparent peak
/// shifts far too hard.
/// Trapezoidal integral of a differential spectrum `(energy, dΦ/dE)` above `emin`.
///
/// Called only from the `geometry_3d` comparison arms.
#[cfg_attr(not(feature = "geometry_3d"), allow(dead_code))]
fn integrate_xy(xy: &[(f64, f64)], emin_mev: f64) -> f64 {
    let mut pts: Vec<(f64, f64)> = xy
        .iter()
        .cloned()
        .filter(|(e, f)| *e >= emin_mev && f.is_finite() && *f >= 0.0)
        .collect();
    pts.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    let mut acc = 0.0;
    for w in pts.windows(2) {
        let (e0, f0) = w[0];
        let (e1, f1) = w[1];
        acc += 0.5 * (f0 + f1) * (e1 - e0);
    }
    acc
}

fn proton_curve_1d(rows: &[ParticleSpectrumRow]) -> Vec<(f64, f64)> {
    rows.iter()
        .filter(|r| r.particle == Some(ParticleKind::Proton))
        .filter(|r| r.bin_low_mev > 0.0 && r.bin_high_mev > r.bin_low_mev)
        .map(|r| {
            let width = r.bin_high_mev - r.bin_low_mev;
            (
                (r.bin_low_mev * r.bin_high_mev).sqrt(),
                r.weighted_counts / width,
            )
        })
        .collect()
}

fn write_spectrum_rows(path: &Path, depth_g_cm2: f64, rows: &[ParticleSpectrumRow]) -> Result<()> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).with_context(|| format!("creating {}", parent.display()))?;
        }
    }
    let mut writer = provenance::csv_writer(path)?;
    writer.write_record([
        "shield_depth_g_cm2",
        "particle",
        "bin_low_MeV",
        "bin_high_MeV",
        "weighted_counts",
    ])?;
    for row in rows {
        writer.write_record([
            depth_g_cm2.to_string(),
            particle_label(row.particle),
            row.bin_low_mev.to_string(),
            row.bin_high_mev.to_string(),
            row.weighted_counts.to_string(),
        ])?;
    }
    writer.flush()?;
    Ok(())
}

/// When the run's scoring config names a `ddd_material`, fold the transported
/// proton/electron spectrum with the material's NIEL curves and write
/// `<stem>_ddd.csv`. No-op when `ddd_material` is unset.
fn write_ddd_for_run(
    paths: &RunOutputPaths,
    cfg: &SimulationConfig,
    depth_g_cm2: f64,
    result: &RunResult,
) -> Result<()> {
    let Some(material) = cfg.scoring.ddd_material.as_deref() else {
        return Ok(());
    };
    let proton_csv = cfg.scoring.ddd_niel_proton_csv.as_deref().map(Path::new);
    let electron_csv = cfg.scoring.ddd_niel_electron_csv.as_deref().map(Path::new);
    let niel = resolve_material_niel(material, proton_csv, electron_csv)?;
    // Stop cap for the finite detector: a particle whose range ends inside the
    // cell deposits its residual non-ionizing energy, not NIEL·areal. Without
    // it, soft spectra behind µm shields overcount stopping protons ~5× (the
    // thin-solar-cell finding, docs/NIEL_EXPLORATION.md §7).
    let detector = cfg.geometry.detector_material;
    let tables = PhysicsTables::load_for(Path::new(&cfg.physics.data_dir), &[detector]).ok();
    let areal = cfg.geometry.detector_thickness_cm * cfg.geometry.detector_material.density_g_cm3();
    let ddd = match &tables {
        Some(t) => srtc_rs::damage::displacement_damage_dose_capped(
            &result.spectrum_rows,
            &niel,
            Some((t, cfg.geometry.detector_material, areal)),
        ),
        None => displacement_damage_dose(&result.spectrum_rows, &niel),
    };
    if ddd.used_builtin_reference {
        eprintln!("{BUILTIN_REFERENCE_WARNING}");
    }
    write_ddd_csv(&paths.ddd_csv, depth_g_cm2, &ddd)?;
    eprintln!(
        "Displacement-damage dose ({}): total {:.6e} MeV/g/day -> {}",
        ddd.material_label.clone(),
        ddd.total,
        paths.ddd_csv.display()
    );
    Ok(())
}

/// When the run's scoring config lists `MULTIPLIER` cards, fold the transported
/// fluence with each one (PHITS-`[Multiplier]`-style) and write
/// `<stem>_multipliers.csv`. No-op when none are set.
fn write_multipliers_for_run(
    paths: &RunOutputPaths,
    cfg: &SimulationConfig,
    depth_g_cm2: f64,
    result: &RunResult,
) -> Result<()> {
    use srtc_rs::damage::{
        fold_multiplier, MultiplierSpec, ResponseSource, BIO_DOSE_REFERENCE_WARNING,
        BUILTIN_REFERENCE_WARNING,
    };
    if cfg.scoring.multipliers.is_empty() {
        return Ok(());
    }
    let mut results = Vec::new();
    let mut warn_bio = false;
    let mut warn_niel = false;
    for deck in &cfg.scoring.multipliers {
        let particle = parse_response_particle(&deck.particle)?;
        let source = parse_response_source(&deck.response)?;
        let spec = MultiplierSpec {
            name: deck.name.clone(),
            particle,
            source,
        };
        let m = spec.resolve()?;
        let r = fold_multiplier(&result.spectrum_rows, &m);
        if r.coarse_reference {
            match &spec.source {
                ResponseSource::BioDose => warn_bio = true,
                _ => warn_niel = true,
            }
        }
        results.push(r);
    }
    if warn_bio {
        eprintln!("{BIO_DOSE_REFERENCE_WARNING}");
    }
    if warn_niel {
        eprintln!("{BUILTIN_REFERENCE_WARNING}");
    }
    let mut w = provenance::csv_writer(&paths.multipliers_csv)?;
    w.write_record([
        "shield_depth_g_cm2",
        "name",
        "particle",
        "folded_value",
        "coarse_reference",
    ])?;
    for r in &results {
        w.write_record([
            depth_g_cm2.to_string(),
            r.name.clone(),
            format!("{}", r.particle),
            format!("{:.6e}", r.value),
            r.coarse_reference.to_string(),
        ])?;
    }
    w.flush()?;
    eprintln!(
        "Response multipliers ({}) -> {}",
        results.len(),
        paths.multipliers_csv.display()
    );
    Ok(())
}

/// Parse a `MULTIPLIER PARTICLE=` token into a `ParticleKind`.
fn parse_response_particle(s: &str) -> Result<ParticleKind> {
    Ok(match s.trim().to_ascii_lowercase().as_str() {
        "proton" | "p" => ParticleKind::Proton,
        "neutron" | "n" => ParticleKind::Neutron,
        "electron" | "e" => ParticleKind::Electron,
        "photon" | "gamma" | "g" => ParticleKind::Photon,
        other => anyhow::bail!(
            "MULTIPLIER: unsupported particle '{other}' (proton/neutron/electron/photon)"
        ),
    })
}

/// Parse a `response` string into a `ResponseSource`:
/// `bio_dose` | `ddd:<material>` | `file:<path>` | `pairs:e1:v1,e2:v2,…`.
fn parse_response_source(s: &str) -> Result<srtc_rs::damage::ResponseSource> {
    use srtc_rs::damage::{Material, ResponseSource};
    let s = s.trim();
    if s.eq_ignore_ascii_case("bio_dose") || s.eq_ignore_ascii_case("dose_equivalent") {
        return Ok(ResponseSource::BioDose);
    }
    if let Some(mat) = s.strip_prefix("ddd:") {
        let material: Material = mat.parse()?;
        return Ok(ResponseSource::Ddd(material));
    }
    if let Some(path) = s.strip_prefix("file:") {
        return Ok(ResponseSource::File(path.to_string()));
    }
    if let Some(pairs) = s.strip_prefix("pairs:") {
        let mut pts = Vec::new();
        for pair in pairs.split(',') {
            let (e, v) = pair
                .split_once(':')
                .with_context(|| format!("MULTIPLIER pairs entry '{pair}' must be energy:value"))?;
            pts.push((e.trim().parse::<f64>()?, v.trim().parse::<f64>()?));
        }
        return Ok(ResponseSource::Inline(pts));
    }
    anyhow::bail!(
        "MULTIPLIER: unrecognized response '{s}' (bio_dose | ddd:<mat> | file:<csv> | pairs:e:v,…)"
    )
}

/// Build a material's NIEL curves, applying optional per-channel CSV overrides.
/// A supplied CSV suppresses the built-in-reference warning for that channel.
fn resolve_material_niel(
    material: &str,
    proton_csv: Option<&Path>,
    electron_csv: Option<&Path>,
) -> Result<MaterialNiel> {
    // Precedence: curated built-in tables (the 6-material enum) → computed
    // first-principles Coulomb curves for any other compendium material
    // (incl. runtime user materials) → per-channel CSV overrides always win.
    let mut niel = match material.parse::<Material>() {
        Ok(m) => MaterialNiel::builtin(m)?,
        Err(_) => {
            let kind = material
                .parse::<srtc_rs::physics::MaterialKind>()
                .with_context(|| {
                    format!("DDD material '{material}' is neither a curated NIEL material (si/gaas/ge/gan/sic/sio2) nor a compendium material")
                })?;
            // Prefer `srtc data build-niel` artifacts (Coulomb + JENDL nuclear
            // term) when present in data/niel; else compute Coulomb-only here.
            let built_p = Path::new("data/niel").join(format!("{}_proton.csv", kind.slug()));
            let built_e = Path::new("data/niel").join(format!("{}_electron.csv", kind.slug()));
            if built_p.is_file() && built_e.is_file() {
                eprintln!(
                    "note: NIEL for '{material}' loaded from build-niel artifacts in data/niel"
                );
                MaterialNiel {
                    material_label: kind.name().to_string(),
                    proton: NielCurve::from_csv(&built_p)?,
                    electron: NielCurve::from_csv(&built_e)?,
                    neutron: Some(srtc_rs::damage::neutron_niel_curve(
                        kind.elements(),
                        kind.name(),
                    )?),
                }
            } else {
                eprintln!(
                    "note: NIEL for '{material}' computed from first principles (Coulomb-elastic; \
                     proton curve quantitative below ~30 MeV — run `srtc data build-niel` for the \
                     nuclear term; see docs/NIEL_EXPLORATION.md)"
                );
                MaterialNiel::computed(kind)?
            }
        }
    };
    if let Some(path) = proton_csv {
        niel.proton = NielCurve::from_csv(path)?;
    }
    if let Some(path) = electron_csv {
        niel.electron = NielCurve::from_csv(path)?;
    }
    Ok(niel)
}

/// Parse a run's spectrum CSV (`shield_depth_g_cm2,particle,bin_low_MeV,bin_high_MeV,weighted_counts`)
/// into proton/electron spectrum rows for DDD folding. Non-proton/electron and
/// `total` rows are skipped. Returns `(depth_g_cm2, rows)`.
fn parse_particle_spectrum_csv(path: &Path) -> Result<(f64, Vec<ParticleSpectrumRow>)> {
    let mut reader = provenance::csv_reader_builder()
        .from_path(path)
        .with_context(|| format!("opening spectrum CSV {}", path.display()))?;
    let mut rows = Vec::new();
    let mut depth = 0.0_f64;
    for rec in reader.records() {
        let rec = rec?;
        let particle = match rec.get(1).unwrap_or("").trim() {
            "proton" => ParticleKind::Proton,
            "electron" => ParticleKind::Electron,
            _ => continue,
        };
        let get = |i: usize| rec.get(i).unwrap_or("").trim().parse::<f64>();
        let (Ok(d), Ok(low), Ok(high), Ok(w)) = (get(0), get(2), get(3), get(4)) else {
            continue;
        };
        depth = d;
        rows.push(ParticleSpectrumRow {
            particle: Some(particle),
            bin_low_mev: low,
            bin_high_mev: high,
            weighted_counts: w,
            hi_secondary: false,
        });
    }
    if rows.is_empty() {
        anyhow::bail!(
            "no proton/electron spectrum rows found in {}",
            path.display()
        );
    }
    Ok((depth, rows))
}

/// `srtc displacement-damage` — fold a transported spectrum with a NIEL curve.
fn run_displacement_damage_command(
    spectrum: &Path,
    material: &str,
    niel_csv: Option<&Path>,
    niel_electron_csv: Option<&Path>,
    output: Option<&Path>,
) -> Result<()> {
    let niel = resolve_material_niel(material, niel_csv, niel_electron_csv)?;
    let (depth_g_cm2, rows) = parse_particle_spectrum_csv(spectrum)?;
    let ddd = displacement_damage_dose(&rows, &niel);
    if ddd.used_builtin_reference {
        eprintln!("{BUILTIN_REFERENCE_WARNING}");
    }
    print_ddd_summary(&ddd, depth_g_cm2, spectrum);
    if let Some(path) = output {
        write_ddd_csv(path, depth_g_cm2, &ddd)?;
        eprintln!("Wrote DDD breakdown to {}", path.display());
    }
    Ok(())
}

fn print_ddd_summary(ddd: &DddResult, depth_g_cm2: f64, source: &Path) {
    let proton = ddd.particle_ddd(ParticleKind::Proton);
    let electron = ddd.particle_ddd(ParticleKind::Electron);
    println!("Displacement-damage dose (NIEL scaling)");
    println!("  material:        {}", ddd.material_label);
    println!("  spectrum:        {}", source.display());
    println!("  shield depth:    {depth_g_cm2:.4} g/cm^2");
    println!("  proton  DDD:     {proton:.6e} MeV/g/day");
    println!("  electron DDD:    {electron:.6e} MeV/g/day");
    println!("  total   DDD:     {:.6e} MeV/g/day", ddd.total);
    if ddd.used_builtin_reference {
        println!("  note:            built-in COMPUTED NIEL (see data/niel/README.md)");
    }
}

/// Write a provenance-stamped CSV of the DDD breakdown.
fn write_ddd_csv(path: &Path, depth_g_cm2: f64, ddd: &DddResult) -> Result<()> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).with_context(|| format!("creating {}", parent.display()))?;
        }
    }
    let mut out = format!("{}\n", provenance::provenance_comment());
    out.push_str(
        "material,shield_depth_g_cm2,particle,ddd_MeV_per_g_per_day,builtin_reference_niel\n",
    );
    let name = ddd.material_label.as_str();
    let builtin = ddd.used_builtin_reference;
    for particle in [
        ParticleKind::Proton,
        ParticleKind::Electron,
        ParticleKind::Neutron,
    ] {
        out.push_str(&format!(
            "{name},{depth_g_cm2:.6},{particle},{:.6e},{builtin}\n",
            ddd.particle_ddd(particle),
        ));
    }
    out.push_str(&format!(
        "{name},{depth_g_cm2:.6},total,{:.6e},{builtin}\n",
        ddd.total,
    ));
    fs::write(path, out).with_context(|| format!("writing DDD CSV {}", path.display()))?;
    Ok(())
}

fn particle_label(particle: Option<ParticleKind>) -> String {
    match particle {
        None => "total".to_string(),
        Some(kind) => kind.to_string(),
    }
}

fn std_dev_for_particle(rows: &[ParticleDoseRow], particle: ParticleKind) -> String {
    rows.iter()
        .find(|row| row.particle == Some(particle))
        .and_then(|row| row.std_dev_rad)
        .map(|value| format!("{value:.6e}"))
        .unwrap_or_else(|| "nan".to_string())
}

#[cfg(test)]
mod tests {
    /// A tally's group layout does not depend on aluminium being loaded: any
    /// material of the library gives the same one (#35).
    #[test]
    fn group_structure_needs_no_aluminium() {
        use srtc_rs::physics::MaterialKind;
        let library = std::path::Path::new("data/processed/jendl-5/multigroup_coupled.h5");
        if !library.is_file() {
            srtc_rs::testsupport::note_skip(
                "data/processed/jendl-5 multigroup library unavailable",
            );
            return;
        }
        let with_al = MultigroupData::load_only(library, &[MaterialKind::Al.id()]).unwrap();
        let without = MultigroupData::load_only(library, &[MaterialKind::Si.id()]).unwrap();
        assert!(without.material(MaterialKind::Al.id()).is_none());
        let groups = group_structure_json(&without);
        assert!(
            groups["energy_mev"]
                .as_array()
                .is_some_and(|e| !e.is_empty()),
            "{groups}"
        );
        assert_eq!(groups, group_structure_json(&with_al));
    }

    use super::*;

    #[test]
    fn neutrons_for_keeps_a_library_one_kind() {
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path();
        // No library yet: the flag decides.
        assert!(neutrons_for(out, false).unwrap());
        assert!(!neutrons_for(out, true).unwrap());
        // A charged-only library stays charged-only, flag or not.
        srtc_data::write_pointwise_provider_evaluated(out, "JENDL-5", false);
        assert!(!neutrons_for(out, false).unwrap());
        assert!(!neutrons_for(out, true).unwrap());
        // A full library refuses --charged-only rather than mixing the two.
        srtc_data::write_pointwise_provider_evaluated(out, "JENDL-5", true);
        assert!(neutrons_for(out, false).unwrap());
        let err = neutrons_for(out, true).unwrap_err().to_string();
        assert!(err.contains("mix"), "{err}");
    }

    #[test]
    fn dose_depth_deck_leaves_layers_empty_so_depth_is_driven() {
        // The critical property: no fixed layers, so each run's shield depth comes
        // from `shield_depth_g_cm2` (see TransportEngine::layers_for_request).
        let deck = dose_depth_deck(
            "PROTON",
            "AL",
            "/tmp/spectrum.csv",
            "PER_DAY_CM2_MEV",
            "/tmp/data",
            "SI",
            TransportGeometry::StraightAhead,
        );
        let cfg = parse_novice_deck(&deck).expect("dose-depth deck parses");
        assert!(
            cfg.geometry.layers.is_empty(),
            "shield must be a single depth-driven layer, got {:?}",
            cfg.geometry.layers
        );
    }

    #[test]
    fn dose_depth_deck_spherical_geometry_parses() {
        let deck = dose_depth_deck(
            "PROTON",
            "AL",
            "/tmp/spectrum.csv",
            "PER_DAY_CM2_MEV",
            "/tmp/data",
            "SI",
            TransportGeometry::Spherical4Pi,
        );
        let cfg = parse_novice_deck(&deck).expect("dose-depth deck parses");
        assert_eq!(cfg.transport.geometry, TransportGeometry::Spherical4Pi);
    }

    #[test]
    fn dose_depth_curve_material_labels() {
        assert_eq!(title_case("AL"), "Aluminum");
        assert_eq!(title_case("XY"), "XY");
    }

    #[test]
    fn spectrum_source_outputs_map_by_input_particle() {
        assert_eq!(source_particle_outputs("proton"), &["proton", "neutron"]);
        assert_eq!(source_particle_outputs("ELECTRON"), &["electron", "photon"]);
        assert!(source_particle_outputs("alpha").is_empty());
        assert_eq!(
            secondary_tally_particles("proton"),
            vec![ParticleKind::Neutron]
        );
        assert_eq!(
            secondary_tally_particles("electron"),
            vec![ParticleKind::Photon]
        );
        assert_eq!(
            particle_file_name(Some(ParticleKind::Photon)),
            Some("photon")
        );
        assert_eq!(particle_file_name(None), None);
    }

    #[test]
    fn output_file_path_uses_stem_prefixed_companion_files() {
        let paths = resolve_run_output(
            Path::new("examples/fwd_transport/oltaris_al_si.deck"),
            Some(Path::new("output/run1/results.out")),
            false,
        )
        .unwrap();
        assert_eq!(paths.dir, PathBuf::from("output/run1"));
        assert_eq!(paths.summary, PathBuf::from("output/run1/results.out"));
        assert_eq!(
            paths.dose_csv,
            PathBuf::from("output/run1/results_dose.out")
        );
        assert_eq!(
            paths.spectrum_csv,
            PathBuf::from("output/run1/results_spectrum.out")
        );
    }

    #[test]
    fn output_directory_uses_directory_name_as_stem() {
        let paths = resolve_run_output(
            Path::new("examples/fwd_transport/oltaris_al_si.deck"),
            Some(Path::new("output/custom_case")),
            false,
        )
        .unwrap();
        assert_eq!(paths.dir, PathBuf::from("output/custom_case"));
        assert_eq!(
            paths.summary,
            PathBuf::from("output/custom_case/custom_case.out")
        );
        assert_eq!(
            paths.dose_csv,
            PathBuf::from("output/custom_case/custom_case_dose.out")
        );
    }

    #[test]
    fn default_output_directory_uses_input_stem() {
        let paths = resolve_run_output(
            Path::new("examples/fwd_transport/oltaris_al_si.deck"),
            None,
            false,
        )
        .unwrap();
        assert_eq!(paths.dir, PathBuf::from("output/oltaris_al_si"));
        assert_eq!(
            paths.summary,
            PathBuf::from("output/oltaris_al_si/oltaris_al_si.out")
        );
    }

    #[test]
    fn debug_output_directory_appends_debug_suffix() {
        let paths = resolve_run_output(
            Path::new("examples/fwd_transport/oltaris_al_si.deck"),
            Some(Path::new("output/al_1gcm2/results.out")),
            true,
        )
        .unwrap();
        assert_eq!(paths.dir, PathBuf::from("output/al_1gcm2_debug"));
        assert_eq!(
            paths.summary,
            PathBuf::from("output/al_1gcm2_debug/results.out")
        );
        assert_eq!(
            paths.dose_csv,
            PathBuf::from("output/al_1gcm2_debug/results_dose.out")
        );
    }

    #[test]
    fn default_debug_output_directory_appends_debug_suffix() {
        let paths = resolve_run_output(
            Path::new("examples/fwd_transport/oltaris_al_si.deck"),
            None,
            true,
        )
        .unwrap();
        assert_eq!(paths.dir, PathBuf::from("output/oltaris_al_si_debug"));
    }

    #[test]
    #[ignore = "diagnostic: prints AE9 electron doses, asserts nothing; run with cargo test probe_shield2dose_ae9 -- --ignored --nocapture"]
    fn probe_shield2dose_ae9_electron_depths() {
        let export_dir = Path::new("test_spectrums/350x350x53_export");
        let fluence = srtc_rs::validation::shield2dose::parse_irene_fluence(
            &export_dir.join("350x350x53.AE9.output_mean_fluenceIntv.txt"),
        )
        .unwrap();
        let case = &SHIELD2DOSE_CASES[1];
        let config = shield2dose_config(
            *case,
            &fluence,
            Path::new("data/processed"),
            0.01,
            0.04,
            TransportGeometry::Spherical4Pi,
        );
        let engine = TransportEngine::new(config).unwrap();
        for (index, mm) in [0.1_f64, 0.4, 2.0, 3.0, 8.0].into_iter().enumerate() {
            let shield_g_cm2 = mm * AL_DENSITY_G_CM3 / 10.0;
            let result = engine
                .run(RunRequest::new(
                    shield_g_cm2,
                    2_000,
                    HistorySamplingMode::FixedPerBin,
                    11 + index as u64,
                ))
                .unwrap();
            let electron_rad = dose_for_particle(&result.dose_rows, ParticleKind::Electron);
            let photon_rad = dose_for_particle(&result.dose_rows, ParticleKind::Photon);
            println!(
                "{mm:.1} mm: {:.4e} rad/day (e-={electron_rad:.4e}, γ={photon_rad:.4e})",
                result.dose_rad_day
            );
        }
    }
}

/// Compendium ids in `<dir>/run_materials.txt`, the pointwise library's run set
/// (empty when there is no library there yet).
/// The evaluated library to build `out` from, so that adding a material never
/// mixes two libraries in one directory: `--library` when given, else what
/// `<out>/pointwise_provider.toml` records, else the directory's own name
/// (`data/processed/endf-b-viii.1`), else JENDL-5. A `--library` that
/// contradicts what the directory was built from is refused.
fn library_for(out: &Path, given: Option<&str>) -> Result<String> {
    let recorded = std::fs::read_to_string(out.join("pointwise_provider.toml"))
        .ok()
        .and_then(|t| {
            t.lines()
                .filter_map(|l| l.split_once('='))
                .find(|(k, _)| k.trim() == "pointwise_source")
                .map(|(_, v)| v.trim().trim_matches('"').to_ascii_lowercase())
        })
        .filter(|label| !label.is_empty())
        .map(|label| {
            if label.starts_with("composite") {
                "composite".to_string()
            } else {
                label
            }
        })
        .and_then(|label| {
            label
                .parse::<srtc_data::LibrarySelection>()
                .ok()
                .map(|sel| (label, sel))
        });
    let by_name = out.file_name().and_then(|n| n.to_str()).and_then(|n| {
        n.parse::<srtc_data::LibrarySelection>()
            .ok()
            .map(|s| (n.to_string(), s))
    });
    match (given, recorded) {
        (Some(g), Some((label, sel))) => {
            let want = g
                .parse::<srtc_data::LibrarySelection>()
                .with_context(|| format!("invalid --library value {g:?}"))?;
            if want != sel {
                anyhow::bail!(
                    "{} was built from {} (pointwise_provider.toml); building it from {g} \
                     would mix two libraries in one directory. Use another --out for {g}.",
                    out.display(),
                    label
                );
            }
            Ok(g.to_string())
        }
        (Some(g), None) => Ok(g.to_string()),
        (None, Some((label, _))) => Ok(label),
        (None, None) => Ok(by_name.map(|(n, _)| n).unwrap_or_else(|| "jendl5".into())),
    }
}

/// Whether to build `out` with neutron data, so adding a material never mixes a
/// charged-particle library with a full one: a library that records
/// `neutron_data = "omitted"` stays charged-only; one built with neutrons
/// (including every library from before the key existed) refuses
/// `--charged-only`; a directory with no library yet follows the flag.
fn neutrons_for(out: &Path, charged_only: bool) -> Result<bool> {
    let provider = out.join(srtc_data::POINTWISE_PROVIDER_FILE);
    if !provider.is_file() {
        return Ok(!charged_only);
    }
    if srtc_data::library_omits_neutrons(out) {
        return Ok(false);
    }
    if charged_only {
        anyhow::bail!(
            "{} was built with neutron data; building into it --charged-only would mix the \
             two in one library. Use another --out for a charged-particle library.",
            out.display()
        );
    }
    Ok(true)
}

/// The `data/reference/endf/<name>` store (and `scripts/fetch_evaluations.py
/// --library` name) of a library selection.
fn library_store_name(library: &str) -> Result<&'static str> {
    let sel = library
        .parse::<srtc_data::LibrarySelection>()
        .with_context(|| format!("invalid --library value {library:?}"))?;
    Ok(sel.search_order()[0])
}

fn existing_run_material_ids(dir: &Path) -> Vec<u16> {
    std::fs::read_to_string(dir.join("run_materials.txt"))
        .unwrap_or_default()
        .split(',')
        .filter_map(|s| s.trim().parse().ok())
        .collect()
}
