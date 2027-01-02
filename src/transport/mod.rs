//! The 1D forward Monte Carlo ([`TransportEngine`]): continuous-energy
//! transport of a source spectrum through an ordered stack of shield layers to
//! a thin detector slab.
//!
//! **Geometry.** Depth only. Layers are crossed in `order` (outermost first)
//! and a particle carries `(layer index, g/cm² left in that layer)`; there is
//! no lateral position. Angular effects enter through
//! [`geometry::sample_incidence_cosine`] (a per-history path stretch for
//! `InfiniteSlab`) and a semi-analytic exit transmission for electrons and
//! photons (`apply_geometry_exit_correction`).
//!
//! **Per step** (`transport_history`): a charged particle loses `S(E)·Δx`, with
//! `S` from [`PhysicsTables::stopping_power`] [MeV·cm²/g] and a step of
//! `step_fraction · E / S`; the distance to a discrete interaction is sampled
//! against `interaction::hadronic::macroscopic_sigma_cm2_g` [cm²/g] at the
//! step's start energy (photons: total attenuation). Electrons add
//! Landau-shaped collision and Gaussian radiative straggling, split their loss
//! into collision and radiative parts, and emit bremsstrahlung photons; charged
//! hadrons emit a heuristic δ-ray. Secondaries go on a stack and are
//! transported the same way from where they were born.
//!
//! **Scoring.** A particle that leaves the last layer is spectrum-tallied and
//! scored by `interaction::detector::score_particle` (thin-slab response in the
//! detector material); whatever escapes the detector is discarded. History
//! weights carry the source spectrum's integral (`Spectrum::sample_in_bin` /
//! `sample_population`), so the dose is absolute — rad/day for a source given
//! per cm² per day.
//!
//! **Not modelled:** lateral transport and backscatter (beyond the optional
//! electron angular walk's albedo kill), pions and other mesons, and particles
//! escaping the detector slab. Nuclear-data coverage and its limits are in the
//! `physics::hadronic` module docs.

use anyhow::{bail, Result};
use rand::Rng;
use rand_chacha::rand_core::SeedableRng;
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;

use crate::debug::{HistoryDebug, McInteractionStats, SpectrumSampleStats};
use crate::io::{HistorySamplingMode, ShieldLayer, SimulationConfig, Spectrum, TransportConfig};
use crate::parallel;
use crate::physics::geometry;
use crate::physics::interaction::{self, Secondary};
use crate::physics::lepton::electron::mechanisms::bremsstrahlung;
use crate::physics::ParticleCuts;
use crate::physics::{MaterialKind, ParticleKind, PhysicsTables};
use crate::tally::{merge_spectrum_tallies, ParticleDoseRow, ParticleDoseTallies, SpectrumTally};

mod progress;

pub use progress::progress_enabled;
use progress::HistoryProgress;

#[derive(Debug, Clone)]
pub struct Particle {
    pub kind: ParticleKind,
    pub energy_mev: f64,
    pub weight: f64,
    /// Descendant of a heavy-ion primary history (debug tally routing).
    pub hi_lineage: bool,
}

#[derive(Debug, Clone)]
pub struct RunRequest {
    pub shield_depth_g_cm2: f64,
    /// Per-bin count when [`HistorySamplingMode::FixedPerBin`], or total count when
    /// [`HistorySamplingMode::Population`].
    pub history_count: u64,
    pub sampling: HistorySamplingMode,
    pub seed: u64,
    /// When true, collect per-interaction MC statistics (see `RunResult::debug_stats`).
    #[doc(alias = "debug-physics")]
    pub debug: bool,
}

impl RunRequest {
    pub fn new(
        shield_depth_g_cm2: f64,
        history_count: u64,
        sampling: HistorySamplingMode,
        seed: u64,
    ) -> Self {
        Self {
            shield_depth_g_cm2,
            history_count,
            sampling,
            seed,
            debug: false,
        }
    }
}

#[derive(Debug, Clone)]
pub struct RunResult {
    pub dose_rad_day: f64,
    pub dose_std_dev_rad: Option<f64>,
    pub dose_rows: Vec<ParticleDoseRow>,
    pub proton_peak_mev: Option<f64>,
    pub histories: u64,
    pub spectrum_rows: Vec<ParticleSpectrumRow>,
    pub debug_stats: Option<McInteractionStats>,
    pub debug_spectrum_samples: Option<SpectrumSampleStats>,
}

#[derive(Debug, Clone)]
pub struct ParticleSpectrumRow {
    pub particle: Option<ParticleKind>,
    pub bin_low_mev: f64,
    pub bin_high_mev: f64,
    pub weighted_counts: f64,
    /// Secondaries from a heavy-ion primary history (separate debug tally).
    pub hi_secondary: bool,
}

pub struct TransportEngine {
    config: SimulationConfig,
    tables: PhysicsTables,
    primary_sources: PrimarySourceMix,
    detector_areal_g_cm2: f64,
    detector_material: MaterialKind,
}

/// The proton half of a response kernel: what one unit of source flux in each
/// energy bin becomes at one depth.
///
/// Transport is linear in the source spectrum -- a history born in bin `i`
/// knows nothing about the other bins -- so a run that keeps its tallies
/// separated by birth bin is not one answer, it is the operator that produces
/// every answer. Folding a new spectrum afterwards is a matrix multiply, which
/// is the difference between a per-orbit-point dose costing seconds of
/// transport and costing a dot product.
///
/// Columns are **per unit integrated source flux in the bin**, so
///
/// ```text
/// dose(depth) = sum_i dose_si_rad_day[i] * S_i        S_i = integral of phi dE over bin i
/// ```
///
/// which makes the matrix independent of the spectrum it happened to be built
/// with.
#[derive(Debug, Clone)]
pub struct ProtonResponse {
    pub depth_g_cm2: f64,
    /// Source bin midpoints [MeV], geometric.
    pub energy_in_mev: Vec<f64>,
    /// Source bin edges [MeV], `energy_in_mev.len() + 1` of them.
    pub energy_in_edges_mev: Vec<f64>,
    /// Transmitted spectrum bin edges [MeV].
    pub energy_out_edges_mev: Vec<f64>,
    /// `[n_in][n_out]` transmitted proton fluence per unit source.
    pub proton: Vec<Vec<f64>>,
    /// `[n_in][n_out]` neutrons from proton spallation, same normalisation.
    pub neutron: Vec<Vec<f64>>,
    /// `[n_in]` detector dose per unit source [rad/day].
    pub dose_si_rad_day: Vec<f64>,
    /// `[n_in]` integrated source flux the matrix was built from.
    ///
    /// Not needed to use the matrix -- the columns are normalised to be
    /// independent of it -- but kept because folding it back must reproduce the
    /// run the matrix came from, which is the cheapest self-test a consumer can
    /// run before trusting the file.
    pub source_bin_integral: Vec<f64>,
    /// `[n_in]` relative standard error of the dose column.
    ///
    /// Not decoration. A collapsed kernel hides which columns were sampled
    /// badly, and a consumer folding a spectrum that peaks exactly where the
    /// matrix is noisiest deserves to be told.
    pub rel_error: Vec<f64>,
    pub histories_per_bin: u64,
}

impl TransportEngine {
    /// Build [`ProtonResponse`] at one depth.
    ///
    /// One run, not one per bin: `HistorySamplingMode::FixedPerBin` already
    /// partitions histories by source bin and every history already carries the
    /// bin it was born in, so all this adds is keeping the tallies apart
    /// instead of summing them. The normal transport path is untouched.
    ///
    /// Each column carries its own statistics rather than sharing the whole
    /// run's, so this wants noticeably more histories per bin than a summed
    /// answer at the same precision would.
    pub fn proton_response(
        &self,
        depth_g_cm2: f64,
        histories_per_bin: u64,
        seed: u64,
    ) -> Result<ProtonResponse> {
        if histories_per_bin == 0 {
            bail!("a response matrix needs at least one history per bin");
        }

        let Some((_, spectrum, _)) = self
            .primary_sources
            .entries
            .iter()
            .find(|(kind, _, _)| *kind == ParticleKind::Proton)
        else {
            bail!("no proton source: a proton response matrix needs one");
        };

        // Only the bins the source actually populates are transported, which is
        // the same filter `history_plan` applies -- an empty bin has no flux to
        // be a response to, and its column is zero by construction.
        let live: Vec<usize> = (0..spectrum.interval_count())
            .filter(|&i| spectrum.bin_integral(i) > 0.0)
            .collect();
        if live.is_empty() {
            bail!("the proton source spectrum integrates to zero in every bin");
        }

        let mass_kg = self.config.scoring.detector_mass_kg(&self.config.geometry);
        let layers = self.layers_for_request(depth_g_cm2);
        let cuts = ParticleCuts::from_transport(&self.config.transport);
        let max_steps = self.config.transport.max_steps_per_history;
        let step_fraction = self.config.transport.step_fraction;
        let separate_hi = self.config.transport.separate_hi_secondary_tally;
        let progress = HistoryProgress::new(live.len() as u64 * histories_per_bin, depth_g_cm2);

        let fresh = || {
            (
                ParticleDoseTallies::new(mass_kg),
                particle_spectrum_tallies_for(
                    &self.primary_sources.entries,
                    &self.config.transport.extra_spectrum_tally_particles,
                    &self.config.transport,
                ),
                if separate_hi {
                    particle_spectrum_tallies_for(
                        &self.primary_sources.entries,
                        &self.config.transport.extra_spectrum_tally_particles,
                        &self.config.transport,
                    )
                } else {
                    Vec::new()
                },
                McInteractionStats::default(),
                SpectrumSampleStats::default(),
            )
        };

        // One task per source bin. The bins are independent by construction --
        // that is the property being exported -- so there is no merge order to
        // get wrong, and the per-history seeding is a pure function of the
        // history's flat index, so the result does not depend on the schedule.
        let columns: Vec<Result<ResponseColumn>> = live
            .par_iter()
            .map(|&bin_index| {
                let mut acc = fresh();
                for local in 0..histories_per_bin {
                    let job = HistoryJob {
                        primary_kind: ParticleKind::Proton,
                        bin_index,
                        flat_index: bin_index as u64 * histories_per_bin + local,
                    };
                    self.run_one_history(
                        &job,
                        histories_per_bin,
                        HistorySamplingMode::FixedPerBin,
                        &layers,
                        cuts,
                        max_steps,
                        step_fraction,
                        seed,
                        false,
                        &progress,
                        &mut acc,
                    );
                }

                // Divide out the bin's own flux so the column is a response,
                // not this spectrum's answer in that bin.
                let scale = spectrum.bin_integral(bin_index);
                if !(scale > 0.0) {
                    bail!("bin {bin_index} integrates to {scale}");
                }

                let dose = acc.0.total_dose_rad(1.0, 1);
                let rel_error = acc
                    .0
                    .total_std_dev_rad()
                    .map(|se| se * histories_per_bin as f64)
                    .filter(|_| dose > 0.0)
                    .map(|sd| sd / dose)
                    .unwrap_or(0.0);

                let rows_for = |kind: ParticleKind| -> (Vec<f64>, Vec<f64>) {
                    match acc.1.iter().find(|(k, _)| *k == kind) {
                        Some((_, tally)) => {
                            let rows = tally.rows();
                            let mut edges = Vec::with_capacity(rows.len() + 1);
                            let mut values = Vec::with_capacity(rows.len());
                            for (lo, hi, counts) in rows {
                                if edges.is_empty() {
                                    edges.push(lo);
                                }
                                edges.push(hi);
                                values.push(counts / scale);
                            }
                            (edges, values)
                        }
                        None => (Vec::new(), Vec::new()),
                    }
                };

                let (edges, proton) = rows_for(ParticleKind::Proton);
                let (_, neutron) = rows_for(ParticleKind::Neutron);

                Ok(ResponseColumn {
                    bin_index,
                    energy_out_edges_mev: edges,
                    proton,
                    neutron,
                    dose_si_rad_day: dose / scale,
                    rel_error,
                })
            })
            .collect();

        let mut resolved = Vec::with_capacity(columns.len());
        for column in columns {
            resolved.push(column?);
        }
        resolved.sort_by_key(|c| c.bin_index);

        let energy_out_edges_mev = resolved
            .iter()
            .find(|c| !c.energy_out_edges_mev.is_empty())
            .map(|c| c.energy_out_edges_mev.clone())
            .unwrap_or_default();
        let n_out = energy_out_edges_mev.len().saturating_sub(1);

        let mut energy_in_edges_mev = Vec::with_capacity(resolved.len() + 1);
        let mut energy_in_mev = Vec::with_capacity(resolved.len());
        let mut proton = Vec::with_capacity(resolved.len());
        let mut neutron = Vec::with_capacity(resolved.len());
        let mut dose_si_rad_day = Vec::with_capacity(resolved.len());
        let mut rel_error = Vec::with_capacity(resolved.len());
        let mut source_bin_integral = Vec::with_capacity(resolved.len());

        for column in &resolved {
            let lo = spectrum.points[column.bin_index].0;
            let hi = spectrum.points[column.bin_index + 1].0;
            if energy_in_edges_mev.is_empty() {
                energy_in_edges_mev.push(lo);
            }
            energy_in_edges_mev.push(hi);
            // geometric, because a spectrum falling over decades is not well
            // represented at the arithmetic centre of its bin
            energy_in_mev.push((lo * hi).sqrt());

            let pad = |mut v: Vec<f64>| {
                v.resize(n_out, 0.0);
                v
            };
            proton.push(pad(column.proton.clone()));
            neutron.push(pad(column.neutron.clone()));
            dose_si_rad_day.push(column.dose_si_rad_day);
            rel_error.push(column.rel_error);
            source_bin_integral.push(spectrum.bin_integral(column.bin_index));
        }

        Ok(ProtonResponse {
            depth_g_cm2,
            energy_in_mev,
            energy_in_edges_mev,
            energy_out_edges_mev,
            proton,
            neutron,
            dose_si_rad_day,
            rel_error,
            source_bin_integral,
            histories_per_bin,
        })
    }
}

/// One source bin's worth of transported result, before the columns are
/// assembled into the matrix.
struct ResponseColumn {
    bin_index: usize,
    energy_out_edges_mev: Vec<f64>,
    proton: Vec<f64>,
    neutron: Vec<f64>,
    dose_si_rad_day: f64,
    rel_error: f64,
}

impl ProtonResponse {
    /// Fold a source spectrum through the matrix.
    ///
    /// `source` is the integrated flux in each source bin, in the same order as
    /// [`Self::energy_in_mev`] -- exactly what `Spectrum::bin_integral` gives.
    /// This is the operation the whole export exists to make cheap: whatever
    /// the transport cost to build, a fold is `n_in` multiply-adds.
    pub fn fold_dose(&self, source: &[f64]) -> f64 {
        self.dose_si_rad_day
            .iter()
            .zip(source)
            .map(|(k, s)| k * s)
            .sum()
    }

    /// Fold a source spectrum into a transmitted proton spectrum.
    pub fn fold_proton_spectrum(&self, source: &[f64]) -> Vec<f64> {
        let n_out = self.energy_out_edges_mev.len().saturating_sub(1);
        let mut out = vec![0.0; n_out];
        for (row, s) in self.proton.iter().zip(source) {
            if *s == 0.0 {
                continue;
            }
            for (o, r) in out.iter_mut().zip(row) {
                *o += r * s;
            }
        }
        out
    }
}

struct HistoryJob {
    primary_kind: ParticleKind,
    bin_index: usize,
    flat_index: u64,
}

/// The histories of a run in order, worked out as they are needed: a list with
/// an entry for each took 40 bytes a history.
struct HistoryPlan {
    /// `(primary, bin, flat index one past its last history)`.
    blocks: Vec<(ParticleKind, usize, u64)>,
}

impl HistoryPlan {
    fn len(&self) -> u64 {
        self.blocks.last().map_or(0, |b| b.2)
    }

    fn jobs(&self, range: std::ops::Range<u64>) -> impl Iterator<Item = HistoryJob> + '_ {
        let mut block = self.blocks.partition_point(|b| b.2 <= range.start);
        range.map(move |flat_index| {
            while self.blocks[block].2 <= flat_index {
                block += 1;
            }
            let (primary_kind, bin_index, _) = self.blocks[block];
            HistoryJob {
                primary_kind,
                bin_index,
                flat_index,
            }
        })
    }
}

/// Minimum history count before the parallel transport path is used.
const PARALLEL_HISTORY_THRESHOLD: u64 = 256;

/// Trapezoid ∫φ dE over `[lo, hi]` of a tabulated differential spectrum.
fn trapz(points: &[(f64, f64)], lo: f64, hi: f64) -> f64 {
    if hi <= lo {
        return 0.0;
    }
    let mut acc = 0.0;
    for w in points.windows(2) {
        let (e0, f0) = w[0];
        let (e1, f1) = w[1];
        let a = e0.max(lo);
        let b = e1.min(hi);
        if b > a {
            acc += 0.5 * (f0 + f1) * (b - a);
        }
    }
    acc
}

struct PrimarySourceMix {
    entries: Vec<(ParticleKind, Spectrum, f64)>,
}

impl PrimarySourceMix {
    fn from_config(config: &SimulationConfig) -> Result<Self> {
        let specs = config.source.particle_sources()?;
        let mut entries = Vec::with_capacity(specs.len());
        for spec in specs {
            let spectrum = Spectrum::from_spec(&spec)?;
            let weight = spectrum.integral();
            if weight <= 0.0 {
                let from = if spec.inline_spectrum.is_empty() {
                    spec.spectrum_csv.as_str()
                } else {
                    "inline"
                };
                bail!(
                    "{} source spectrum integral must be positive: {from} has {} usable \
                     point(s), and at least two with a positive energy and flux are needed",
                    spec.particle,
                    spectrum.points.len()
                );
            }
            entries.push((spec.particle, spectrum, weight));
        }
        Ok(Self { entries })
    }

    fn total_histories(&self, history_count: u64, sampling: HistorySamplingMode) -> u64 {
        if history_count == 0 {
            return 0;
        }
        match sampling {
            HistorySamplingMode::FixedPerBin => self
                .entries
                .iter()
                .map(|(_, spectrum, _)| spectrum.interval_count() as u64 * history_count)
                .sum(),
            HistorySamplingMode::Population => self.entries.len() as u64 * history_count,
        }
    }
}

impl TransportEngine {
    pub fn config(&self) -> &SimulationConfig {
        &self.config
    }

    pub fn tables(&self) -> &PhysicsTables {
        &self.tables
    }

    pub fn new(config: SimulationConfig) -> Result<Self> {
        Self::with_materials(config, &[])
    }

    /// [`Self::new`], with the tables of `extra` materials loaded besides those
    /// the configuration names.
    pub fn with_materials(config: SimulationConfig, extra: &[MaterialKind]) -> Result<Self> {
        require_built_materials(&config)?;
        let geometry = &config.geometry;
        let mut materials = vec![geometry.shield_material, geometry.detector_material];
        materials.extend(geometry.layers.iter().map(|l| l.material));
        materials.extend(extra);
        let tables = PhysicsTables::load_for(&config.physics.data_dir, &materials)?;
        // Every material this run transports through must have its own data.
        tables.require_material(config.geometry.shield_material, true)?;
        for layer in &config.geometry.layers {
            tables.require_material(layer.material, true)?;
        }
        tables.require_material(config.geometry.detector_material, false)?;
        let primary_sources = PrimarySourceMix::from_config(&config)?;
        if tables.neutrons_omitted()
            && primary_sources
                .entries
                .iter()
                .any(|(kind, _, _)| *kind == ParticleKind::Neutron)
        {
            anyhow::bail!(
                "this run has a neutron source, but {} is a charged-particle library \
                 (built without neutron data). Build the full library: \
                 ./scripts/fetch_physics_data.sh --neutrons",
                config.physics.data_dir
            );
        }
        // Loud floor accounting (plasma spectra reach eV–keV): the sampler only
        // draws inside the tabulated spectrum, but anything born at or below
        // `min_energy_mev` is cut immediately — report the silently-lost share.
        for (kind, spectrum, _) in &primary_sources.entries {
            let floor = config.transport.min_energy_mev;
            let pts = &spectrum.points;
            if let (Some(first), Some(last)) = (pts.first(), pts.last()) {
                if first.0 < floor {
                    let total = trapz(pts, first.0, last.0);
                    let below = trapz(pts, first.0, floor.min(last.0));
                    if total > 0.0 && below > 0.01 * total {
                        eprintln!(
                            "warning: {:.1}% of the {kind} source fluence lies below the \
                             transport floor min_energy_mev = {floor} MeV and will be cut at \
                             birth (spectrum starts at {:.3e} MeV). Lower `min_energy_mev` \
                             (tables reach 1 keV) or accept the truncation.",
                            100.0 * below / total,
                            first.0,
                        );
                    }
                }
            }
        }
        let detector_areal_g_cm2 =
            config.geometry.detector_density_g_cm3() * config.geometry.detector_thickness_cm;
        Ok(Self {
            detector_material: config.geometry.detector_material,
            detector_areal_g_cm2,
            config,
            tables,
            primary_sources,
        })
    }
}

/// Refuse a run on a material the pointwise library has not been built for. It
/// used to be built here, on the way to the run.
fn require_built_materials(config: &SimulationConfig) -> Result<()> {
    crate::library_coverage::require_built(
        std::path::Path::new(&config.physics.data_dir),
        &crate::debug::collect_run_material_ids(config)?,
        &[crate::provenance::DataLayer::Pointwise],
    )
}

impl TransportEngine {
    /// Trace a **single** primary history of `particle` at `energy_mev` through a
    /// homogeneous slab of `material` (`thickness_g_cm2`), recording every
    /// continuous step and discrete reaction. Runs the production transport path,
    /// so the trace reflects exactly what the simulation does. See `srtc debug-trace`.
    pub fn trace_single(
        &self,
        particle: ParticleKind,
        energy_mev: f64,
        material: MaterialKind,
        thickness_g_cm2: f64,
        seed: u64,
    ) -> crate::debug::EventTrace {
        use crate::debug::{EventTrace, HistoryDebug};
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let layers = [ShieldLayer {
            order: 1,
            material,
            thickness_g_cm2,
        }];
        let cuts = ParticleCuts::from_transport(&self.config.transport);
        let mut dose = ParticleDoseTallies::new(1.0);
        let mut spectra: [(ParticleKind, SpectrumTally); 0] = [];
        let mut hi_spectra: Option<&mut [(ParticleKind, SpectrumTally)]> = None;
        let mut stack: Vec<(Particle, usize, f64)> = vec![(
            Particle {
                kind: particle,
                energy_mev,
                weight: 1.0,
                hi_lineage: particle.is_heavy_ion(),
            },
            0,
            thickness_g_cm2,
        )];
        let mut reaction_buffer: Vec<Particle> = Vec::with_capacity(8);
        let mut trace = EventTrace::new(particle, energy_mev, material, thickness_g_cm2, seed);
        let mut throwaway = McInteractionStats::default();
        let mut history_debug = Some(HistoryDebug {
            primary: particle,
            bin: 0,
            stats: &mut throwaway,
            trace: Some(&mut trace),
        });
        self.transport_history(
            &mut stack,
            &mut reaction_buffer,
            &layers,
            cuts,
            self.config.transport.max_steps_per_history,
            self.config.transport.step_fraction,
            &mut rng,
            &mut dose,
            &mut spectra,
            &mut hi_spectra,
            &mut history_debug,
        );
        trace
    }

    pub fn run(&self, request: RunRequest) -> Result<RunResult> {
        let total_histories = self
            .primary_sources
            .total_histories(request.history_count, request.sampling);
        let jobs = parallel::resolve_jobs(None, total_histories.max(1) as usize);
        if jobs <= 1 || total_histories < PARALLEL_HISTORY_THRESHOLD {
            self.run_sequential(request)
        } else {
            self.run_parallel(request, jobs)
        }
    }

    fn run_sequential(&self, request: RunRequest) -> Result<RunResult> {
        let mut rng = ChaCha8Rng::seed_from_u64(request.seed);
        let mut dose =
            ParticleDoseTallies::new(self.config.scoring.detector_mass_kg(&self.config.geometry));
        let separate_hi = self.config.transport.separate_hi_secondary_tally;
        let mut spectra = particle_spectrum_tallies_for(
            &self.primary_sources.entries,
            &self.config.transport.extra_spectrum_tally_particles,
            &self.config.transport,
        );
        let mut hi_spectra = if separate_hi {
            particle_spectrum_tallies_for(
                &self.primary_sources.entries,
                &self.config.transport.extra_spectrum_tally_particles,
                &self.config.transport,
            )
        } else {
            Vec::new()
        };
        let layers = self.layers_for_request(request.shield_depth_g_cm2);
        let cuts = ParticleCuts::from_transport(&self.config.transport);
        let max_steps = self.config.transport.max_steps_per_history;
        let step_fraction = self.config.transport.step_fraction;
        let mut stack: Vec<(Particle, usize, f64)> = Vec::with_capacity(16);
        let mut reaction_buffer: Vec<Particle> = Vec::with_capacity(8);

        let total_histories = self
            .primary_sources
            .total_histories(request.history_count, request.sampling);
        let progress = HistoryProgress::new(total_histories, request.shield_depth_g_cm2);
        let mut debug_stats = request.debug.then(McInteractionStats::default);
        let mut spectrum_samples = request.debug.then(SpectrumSampleStats::default);
        for (primary_kind, spectrum, _) in &self.primary_sources.entries {
            match request.sampling {
                HistorySamplingMode::FixedPerBin => {
                    for bin_index in 0..spectrum.interval_count() {
                        if spectrum.bin_integral(bin_index) <= 0.0 {
                            continue;
                        }
                        for _ in 0..request.history_count {
                            let Some((energy_mev, history_weight)) =
                                spectrum.sample_in_bin(bin_index, request.history_count, &mut rng)
                            else {
                                continue;
                            };
                            let mut hi_ref = if separate_hi {
                                Some(&mut hi_spectra as &mut [(ParticleKind, SpectrumTally)])
                            } else {
                                None
                            };
                            self.run_one_sampled_history(
                                &mut stack,
                                &mut reaction_buffer,
                                &layers,
                                cuts,
                                max_steps,
                                step_fraction,
                                &mut rng,
                                &mut dose,
                                &mut spectra,
                                &mut hi_ref,
                                *primary_kind,
                                energy_mev,
                                history_weight,
                                bin_index,
                                request.debug,
                                debug_stats.as_mut(),
                                spectrum_samples.as_mut(),
                            );
                            progress.note(*primary_kind, bin_index, energy_mev);
                        }
                    }
                }
                HistorySamplingMode::Population => {
                    for _ in 0..request.history_count {
                        let Some((energy_mev, history_weight)) =
                            spectrum.sample_population(request.history_count, &mut rng)
                        else {
                            continue;
                        };
                        let bin_index = spectrum.bin_index_for_energy(energy_mev).unwrap_or(0);
                        let mut hi_ref = if separate_hi {
                            Some(&mut hi_spectra as &mut [(ParticleKind, SpectrumTally)])
                        } else {
                            None
                        };
                        self.run_one_sampled_history(
                            &mut stack,
                            &mut reaction_buffer,
                            &layers,
                            cuts,
                            max_steps,
                            step_fraction,
                            &mut rng,
                            &mut dose,
                            &mut spectra,
                            &mut hi_ref,
                            *primary_kind,
                            energy_mev,
                            history_weight,
                            bin_index,
                            request.debug,
                            debug_stats.as_mut(),
                            spectrum_samples.as_mut(),
                        );
                        progress.note(*primary_kind, bin_index, energy_mev);
                    }
                }
            }
        }

        let mut spectrum_rows = Vec::new();
        for (particle, tally) in &spectra {
            spectrum_rows.extend(spectrum_rows_for_particle(Some(*particle), tally, false));
        }
        spectrum_rows.extend(summed_spectrum_rows(&spectra));
        for (particle, tally) in &hi_spectra {
            spectrum_rows.extend(spectrum_rows_for_particle(Some(*particle), tally, true));
        }
        // Stratified weights already sum to the external spectrum integral over the
        // full batch (each bin contributes H samples with weight φ×jacobian/H).
        let dose_rows = dose.rows(1.0, 1);

        Ok(RunResult {
            dose_rad_day: dose.total_dose_rad(1.0, 1),
            dose_std_dev_rad: dose
                .total_std_dev_rad()
                .map(|se_mean| se_mean * total_histories as f64),
            dose_rows,
            proton_peak_mev: spectra
                .iter()
                .find(|(particle, _)| *particle == ParticleKind::Proton)
                .and_then(|(_, tally)| tally.peak_energy()),
            histories: total_histories,
            spectrum_rows,
            debug_stats: if request.debug { debug_stats } else { None },
            debug_spectrum_samples: if request.debug {
                spectrum_samples
            } else {
                None
            },
        })
    }

    fn run_parallel(&self, request: RunRequest, jobs: usize) -> Result<RunResult> {
        let layers = self.layers_for_request(request.shield_depth_g_cm2);
        let cuts = ParticleCuts::from_transport(&self.config.transport);
        let max_steps = self.config.transport.max_steps_per_history;
        let step_fraction = self.config.transport.step_fraction;
        let mass_kg = self.config.scoring.detector_mass_kg(&self.config.geometry);
        let plan = self.history_plan(request.history_count, request.sampling);
        let total_histories = plan.len();
        let progress = HistoryProgress::new(total_histories, request.shield_depth_g_cm2);

        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(jobs)
            .build()
            .map_err(|err| anyhow::anyhow!("building rayon thread pool: {err}"))?;

        let separate_hi = self.config.transport.separate_hi_secondary_tally;
        // E4 determinism (docs/EFFICIENCY_CAMPAIGN.md): partial tallies are
        // combined in FIXED chunk order — rayon's `reduce` merged them in a
        // scheduler-dependent tree, so the float accumulation order (and thus
        // the final dose bits) varied run-to-run on the same binary.
        let identity = || {
            (
                ParticleDoseTallies::new(mass_kg),
                particle_spectrum_tallies_for(
                    &self.primary_sources.entries,
                    &self.config.transport.extra_spectrum_tally_particles,
                    &self.config.transport,
                ),
                if separate_hi {
                    particle_spectrum_tallies_for(
                        &self.primary_sources.entries,
                        &self.config.transport.extra_spectrum_tally_particles,
                        &self.config.transport,
                    )
                } else {
                    Vec::new()
                },
                McInteractionStats::default(),
                SpectrumSampleStats::default(),
            )
        };
        let chunk_size = total_histories.div_ceil(jobs.max(1) as u64 * 8).max(1);
        let partials: Vec<_> = pool.install(|| {
            (0..total_histories.div_ceil(chunk_size))
                .into_par_iter()
                .map(|chunk| {
                    // Accumulators are per-CHUNK (E4): the per-history variant
                    // allocated fresh spectrum-tally vectors for every history.
                    let mut acc = identity();
                    let start = chunk * chunk_size;
                    for job in plan.jobs(start..(start + chunk_size).min(total_histories)) {
                        self.run_one_history(
                            &job,
                            request.history_count,
                            request.sampling,
                            &layers,
                            cuts,
                            max_steps,
                            step_fraction,
                            request.seed,
                            request.debug,
                            &progress,
                            &mut acc,
                        );
                    }
                    acc
                })
                .collect()
        });
        let (dose, spectra, hi_spectra, debug_stats, spectrum_samples) = {
            let mut acc = identity();
            for part in partials {
                acc.0.merge(&part.0);
                merge_spectrum_tallies(&mut acc.1, &part.1);
                if separate_hi {
                    merge_spectrum_tallies(&mut acc.2, &part.2);
                }
                acc.3.merge(&part.3);
                acc.4.merge(&part.4);
            }
            acc
        };

        let mut spectrum_rows = Vec::new();
        for (particle, tally) in &spectra {
            spectrum_rows.extend(spectrum_rows_for_particle(Some(*particle), tally, false));
        }
        spectrum_rows.extend(summed_spectrum_rows(&spectra));
        for (particle, tally) in &hi_spectra {
            spectrum_rows.extend(spectrum_rows_for_particle(Some(*particle), tally, true));
        }
        let dose_rows = dose.rows(1.0, 1);

        Ok(RunResult {
            dose_rad_day: dose.total_dose_rad(1.0, 1),
            dose_std_dev_rad: dose
                .total_std_dev_rad()
                .map(|se_mean| se_mean * total_histories as f64),
            dose_rows,
            proton_peak_mev: spectra
                .iter()
                .find(|(particle, _)| *particle == ParticleKind::Proton)
                .and_then(|(_, tally)| tally.peak_energy()),
            histories: total_histories,
            spectrum_rows,
            debug_stats: if request.debug {
                Some(debug_stats)
            } else {
                None
            },
            debug_spectrum_samples: if request.debug {
                Some(spectrum_samples)
            } else {
                None
            },
        })
    }

    fn history_plan(&self, history_count: u64, sampling: HistorySamplingMode) -> HistoryPlan {
        let mut blocks = Vec::new();
        let mut end = 0_u64;
        let mut add = |kind: ParticleKind, bin: usize| {
            if history_count > 0 {
                end += history_count;
                blocks.push((kind, bin, end));
            }
        };
        for (primary_kind, spectrum, _) in &self.primary_sources.entries {
            match sampling {
                HistorySamplingMode::FixedPerBin => {
                    for bin_index in 0..spectrum.interval_count() {
                        if spectrum.bin_integral(bin_index) > 0.0 {
                            add(*primary_kind, bin_index);
                        }
                    }
                }
                HistorySamplingMode::Population => {
                    if spectrum.integral() > 0.0 {
                        add(*primary_kind, 0);
                    }
                }
            }
        }
        HistoryPlan { blocks }
    }

    fn run_one_sampled_history<R: Rng>(
        &self,
        stack: &mut Vec<(Particle, usize, f64)>,
        reaction_buffer: &mut Vec<Particle>,
        layers: &[ShieldLayer],
        cuts: ParticleCuts,
        max_steps: usize,
        step_fraction: f64,
        rng: &mut R,
        dose: &mut ParticleDoseTallies,
        spectra: &mut [(ParticleKind, SpectrumTally)],
        hi_spectra: &mut Option<&mut [(ParticleKind, SpectrumTally)]>,
        primary_kind: ParticleKind,
        energy_mev: f64,
        history_weight: f64,
        bin_index: usize,
        debug: bool,
        debug_stats: Option<&mut McInteractionStats>,
        spectrum_samples: Option<&mut SpectrumSampleStats>,
    ) {
        let _ = debug;
        if let Some(samples) = spectrum_samples {
            samples.record(primary_kind, bin_index, energy_mev, history_weight);
        }
        for (_, tally) in spectra.iter_mut() {
            tally.begin_history();
        }
        if let Some(hi) = hi_spectra.as_deref_mut() {
            for (_, tally) in hi.iter_mut() {
                tally.begin_history();
            }
        }
        let hi_lineage = primary_kind.is_heavy_ion();
        stack.clear();
        stack.push((
            Particle {
                kind: primary_kind,
                energy_mev,
                weight: history_weight,
                hi_lineage,
            },
            0,
            first_layer_thickness(layers),
        ));
        let mut history_debug = debug_stats.map(|stats| HistoryDebug {
            primary: primary_kind,
            bin: bin_index,
            stats,
            trace: None,
        });
        self.transport_history(
            stack,
            reaction_buffer,
            layers,
            cuts,
            max_steps,
            step_fraction,
            rng,
            dose,
            spectra,
            hi_spectra,
            &mut history_debug,
        );
        dose.finish_history(1.0);
        for (_, tally) in spectra.iter_mut() {
            tally.finish_history();
        }
        if let Some(hi) = hi_spectra.as_deref_mut() {
            for (_, tally) in hi.iter_mut() {
                tally.finish_history();
            }
        }
    }

    fn spectrum_for(&self, primary_kind: ParticleKind) -> &Spectrum {
        self.primary_sources
            .entries
            .iter()
            .find(|(kind, _, _)| *kind == primary_kind)
            .map(|(_, spectrum, _)| spectrum)
            .unwrap_or_else(|| panic!("missing spectrum for {primary_kind}"))
    }

    #[allow(clippy::too_many_arguments)]
    fn run_one_history(
        &self,
        job: &HistoryJob,
        history_count: u64,
        sampling: HistorySamplingMode,
        layers: &[ShieldLayer],
        cuts: ParticleCuts,
        max_steps: usize,
        step_fraction: f64,
        seed: u64,
        debug: bool,
        progress: &HistoryProgress,
        acc: &mut (
            ParticleDoseTallies,
            Vec<(ParticleKind, SpectrumTally)>,
            Vec<(ParticleKind, SpectrumTally)>,
            McInteractionStats,
            SpectrumSampleStats,
        ),
    ) {
        let mut rng =
            ChaCha8Rng::seed_from_u64(seed.wrapping_add(job.flat_index.wrapping_mul(1_000_003)));
        let separate_hi = self.config.transport.separate_hi_secondary_tally;
        let (dose, spectra, hi_spectra, debug_stats, spectrum_samples) =
            (&mut acc.0, &mut acc.1, &mut acc.2, &mut acc.3, &mut acc.4);
        let mut stack: Vec<(Particle, usize, f64)> = Vec::with_capacity(16);
        let mut reaction_buffer: Vec<Particle> = Vec::with_capacity(8);
        let spectrum = self.spectrum_for(job.primary_kind);

        let sample = match sampling {
            HistorySamplingMode::FixedPerBin => {
                spectrum.sample_in_bin(job.bin_index, history_count, &mut rng)
            }
            HistorySamplingMode::Population => spectrum.sample_population(history_count, &mut rng),
        };
        if let Some((energy_mev, history_weight)) = sample {
            let record_bin = match sampling {
                HistorySamplingMode::FixedPerBin => job.bin_index,
                HistorySamplingMode::Population => spectrum
                    .bin_index_for_energy(energy_mev)
                    .unwrap_or(job.bin_index),
            };
            let mut hi_ref = if separate_hi {
                Some(hi_spectra.as_mut_slice() as &mut [(ParticleKind, SpectrumTally)])
            } else {
                None
            };
            self.run_one_sampled_history(
                &mut stack,
                &mut reaction_buffer,
                layers,
                cuts,
                max_steps,
                step_fraction,
                &mut rng,
                dose,
                spectra,
                &mut hi_ref,
                job.primary_kind,
                energy_mev,
                history_weight,
                record_bin,
                debug,
                if debug { Some(debug_stats) } else { None },
                if debug { Some(spectrum_samples) } else { None },
            );
            progress.note(job.primary_kind, record_bin, energy_mev);
        }
    }

    /// Standard-normal sample via Box–Muller (no `rand_distr` dependency).
    fn sample_standard_normal<R: Rng>(rng: &mut R) -> f64 {
        let u1: f64 = rng.gen::<f64>().max(1e-300);
        let u2: f64 = rng.gen();
        (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
    }

    /// Poisson sample via Knuth's product method (means here are ≲1).
    fn sample_poisson<R: Rng>(rng: &mut R, mean: f64) -> u32 {
        if mean <= 0.0 {
            return 0;
        }
        let limit = (-mean).exp();
        let mut k = 0u32;
        let mut p = 1.0f64;
        loop {
            p *= rng.gen::<f64>();
            if p <= limit || k > 64 {
                return k;
            }
            k += 1;
        }
    }

    /// Zero-mean Landau-shaped collision-straggling fluctuation [MeV] for an
    /// electron step: restricted Gaussian (σ = ξ, transfers below ξ) plus a
    /// Poisson-sampled Rutherford/Møller 1/T² tail on [ξ, E/2], with the
    /// tail's analytic mean ξ·ln(T_max/ξ) subtracted so the CSDA mean loss is
    /// preserved exactly. Most steps draw slightly BELOW the mean loss
    /// (most-probable < mean — the Landau asymmetry) balanced by rare large
    /// δ-ray-like transfers; the sampled transfers are not tracked as
    /// secondaries (same bookkeeping as the continuous model they perturb).
    fn sample_electron_collision_fluctuation<R: Rng>(
        rng: &mut R,
        xi_mev: f64,
        energy_mev: f64,
    ) -> f64 {
        let t_max = 0.5 * energy_mev;
        if xi_mev <= 0.0 || t_max <= xi_mev {
            return 0.0;
        }
        let n_mean = 1.0 - xi_mev / t_max; // ξ·(1/ξ − 1/T_max)
        let k = Self::sample_poisson(rng, n_mean);
        let mut tail = 0.0f64;
        for _ in 0..k {
            let u: f64 = rng.gen();
            // Inverse CDF of pdf ∝ 1/T² on [ξ, T_max].
            tail += xi_mev * t_max / (t_max - u * (t_max - xi_mev));
        }
        let tail_mean = xi_mev * (t_max / xi_mev).ln();
        tail - tail_mean + xi_mev * Self::sample_standard_normal(rng)
    }

    /// Radiative loss [MeV] of one electron step whose mean is `mean_mev`, as
    /// separate photons. The fraction y of the energy `energy_mev` that a photon
    /// takes follows dN/dy ∝ (4/3·(1−y) + y²)/y (Bethe–Heitler, full
    /// screening), and ∫y·dN = `mean_mev`/`energy_mev` sets how many there are;
    /// photons below y₀ = 10⁻³ are taken at their mean. A symmetric Gaussian of
    /// the same variance is far wider than the mean loss of a step: cut off at
    /// zero, it raised the mean loss of 5 MeV electrons by a third.
    fn sample_electron_radiative_loss<R: Rng>(rng: &mut R, mean_mev: f64, energy_mev: f64) -> f64 {
        const Y0: f64 = 1.0e-3;
        if mean_mev <= 0.0 || energy_mev <= 0.0 {
            return 0.0;
        }
        let soft = mean_mev * (4.0 / 3.0 * Y0 - 2.0 / 3.0 * Y0 * Y0 + Y0.powi(3) / 3.0);
        let photons =
            mean_mev / energy_mev * (4.0 / 3.0 * (-Y0.ln() - (1.0 - Y0)) + 0.5 * (1.0 - Y0 * Y0));
        let mut loss = soft;
        for _ in 0..Self::sample_poisson(rng, photons) {
            loss += energy_mev
                * loop {
                    let y = Y0.powf(rng.gen::<f64>());
                    if rng.gen::<f64>() * 4.0 / 3.0 < 4.0 / 3.0 * (1.0 - y) + y * y {
                        break y;
                    }
                };
        }
        loss
    }

    fn transport_history<R: Rng>(
        &self,
        stack: &mut Vec<(Particle, usize, f64)>,
        reaction_buffer: &mut Vec<Particle>,
        layers: &[ShieldLayer],
        cuts: ParticleCuts,
        max_steps_per_history: usize,
        step_fraction: f64,
        rng: &mut R,
        dose: &mut ParticleDoseTallies,
        spectra: &mut [(ParticleKind, SpectrumTally)],
        hi_spectra: &mut Option<&mut [(ParticleKind, SpectrumTally)]>,
        debug: &mut Option<HistoryDebug<'_>>,
    ) {
        let mut steps = 0usize;
        // Diagnostic hook: SRTC_DISABLE_HADRONIC=1 suppresses hadronic reactions for
        // charged hadrons (proton/ion) so primaries only slow down continuously — used
        // to separate the transmitted primary spectrum from nuclear-secondary protons.
        let disable_hadronic = std::env::var_os("SRTC_DISABLE_HADRONIC").is_some();
        let path_cosine = geometry::sample_incidence_cosine(self.config.transport.geometry, rng);
        let e_dispersion = geometry::common::electron_dispersion_enabled();
        let e_walk = geometry::common::electron_walk_enabled();

        while let Some((mut particle, mut layer_index, mut remaining_g_cm2)) = stack.pop() {
            let mut reacted = false;
            let mut truncated = false;
            let mut traversed_g_cm2 = 0.0f64;
            // Electron MS angular walk state (direction cosine along the
            // depth axis) and the depth budget at track/layer entry (albedo
            // kill bound).
            let mut walk_mu = 1.0f64;
            let mut entry_remaining_g_cm2 = remaining_g_cm2;
            // Shield still between this particle's BIRTH point and the detector
            // side: its own layer's remainder plus every layer behind it. For a
            // primary entering at the outer face this is the full stack; for a
            // secondary born inside the shield it is only the part it must
            // actually cross. The geometry exit correction needs the latter —
            // see `apply_geometry_exit_correction`.
            let birth_depth_g_cm2 = remaining_g_cm2
                + layers
                    .iter()
                    .skip(layer_index + 1)
                    .map(|l| l.thickness_g_cm2)
                    .sum::<f64>();
            let track_material = layers.get(layer_index).map(|l| l.material);
            let track_sources = track_material
                .map(|m| self.trace_source_labels(particle.kind, m, particle.energy_mev));
            if let Some(t) = debug.as_mut().and_then(|d| d.trace.as_mut()) {
                t.push(crate::debug::TraceEvent::TrackBegin {
                    kind: particle.kind,
                    energy_mev: particle.energy_mev,
                    weight: particle.weight,
                });
                if let (Some(m), Some((stopping_source, reaction_source))) =
                    (track_material, track_sources)
                {
                    t.push(crate::debug::TraceEvent::DataSources {
                        kind: particle.kind,
                        material: m,
                        stopping_source,
                        reaction_source,
                    });
                }
            }
            while layer_index < layers.len()
                && cuts.is_trackable(
                    &self.tables,
                    particle.kind,
                    layers[layer_index].material,
                    particle.energy_mev,
                )
                && steps < max_steps_per_history
            {
                let material = layers[layer_index].material;
                while remaining_g_cm2 > 0.0
                    && cuts.is_trackable(&self.tables, particle.kind, material, particle.energy_mev)
                    && steps < max_steps_per_history
                {
                    steps += 1;
                    let sigma_mass = if disable_hadronic
                        && !matches!(particle.kind, ParticleKind::Electron | ParticleKind::Photon)
                    {
                        0.0
                    } else {
                        self.total_sigma_mass_cm2_g(particle.kind, material, particle.energy_mev)
                    };
                    let reaction_path = if sigma_mass > 0.0 {
                        -rng.gen::<f64>().max(1e-16).ln() / sigma_mass
                    } else {
                        f64::INFINITY
                    };
                    // Current direction cosine of the electron's MS angular
                    // walk (1.0 until dispersion kicks accumulate). The step
                    // budget must be the slant PATH to the nearest boundary —
                    // clamping to the remaining DEPTH would collapse to
                    // micro-steps whenever the walk points sideways.
                    let walk_cosine = if particle.kind == ParticleKind::Electron && e_walk {
                        walk_mu
                    } else {
                        1.0
                    };
                    let depth_cosine = path_cosine * walk_cosine;
                    let step_budget = if particle.kind == ParticleKind::Electron && e_walk {
                        if depth_cosine > 1e-3 {
                            remaining_g_cm2 / depth_cosine
                        } else if depth_cosine < -1e-3 {
                            // Path to re-exit the entry face (albedo).
                            ((entry_remaining_g_cm2 - remaining_g_cm2) / (-depth_cosine)).max(1e-4)
                        } else {
                            1e6
                        }
                    } else if depth_cosine < 1.0 {
                        // Oblique incidence (`InfiniteSlab`): the budget is the
                        // slant PATH to the far face, as for the walk above.
                        // Capping it at the remaining DEPTH shrank the depth by
                        // (1 - cosine) a step for ever: below cosine 0.5 the
                        // last subnormal never rounds to zero, so every history
                        // steeper than 60 degrees ran to MAX_STEPS and was
                        // dropped -- a quarter of the current (2026-12-12).
                        remaining_g_cm2 / depth_cosine
                    } else {
                        remaining_g_cm2
                    };
                    let (step_g_cm2, dedx) = self.continuous_step_with_dedx(
                        particle.kind,
                        material,
                        particle.energy_mev,
                        step_budget,
                        step_fraction,
                    );
                    let actual_step = step_g_cm2.min(reaction_path).min(step_budget);
                    let e_in = particle.energy_mev;
                    // Energy the step would end at without straggling: the
                    // hardest photon an electron emits in it.
                    let mut photon_endpoint_mev = particle.energy_mev;
                    let (_collision_loss, radiative_loss) = if particle.kind.is_charged()
                        && dedx > 0.0
                    {
                        let effective = actual_step.min(step_budget);
                        let mean_loss = (dedx * effective).min(particle.energy_mev);
                        photon_endpoint_mev -= mean_loss;
                        if particle.kind == ParticleKind::Electron {
                            let (collision, radiative) = bremsstrahlung::split_continuous_loss(
                                &self.tables,
                                material,
                                particle.energy_mev,
                                mean_loss,
                            );
                            // Energy-loss straggling (SRTC_E_1D_DISPERSION=0
                            // disables) about the CSDA mean: Landau-shaped
                            // collision fluctuation (restricted Gaussian +
                            // Poisson 1/T² tail) plus discrete bremsstrahlung.
                            // The photons themselves are emitted at the mean
                            // radiative loss, by weight (`bremsstrahlung::sample`).
                            let loss = if e_dispersion {
                                let xi =
                                    geometry::common::electron_landau_xi_mev(material, effective);
                                collision
                                    + Self::sample_electron_collision_fluctuation(
                                        rng,
                                        xi,
                                        particle.energy_mev,
                                    )
                                    + Self::sample_electron_radiative_loss(
                                        rng,
                                        radiative,
                                        particle.energy_mev,
                                    )
                            } else {
                                mean_loss
                            }
                            .clamp(0.0, particle.energy_mev);
                            particle.energy_mev -= loss;
                            (loss - radiative, radiative)
                        } else {
                            particle.energy_mev -= mean_loss;
                            (mean_loss, 0.0)
                        }
                    } else {
                        (0.0, 0.0)
                    };
                    // MS angular random walk: each electron accumulates its
                    // own Gaussian Highland kicks per axis (applied after the
                    // move — one-step lag). Forward-walkers punch through,
                    // heavy scatterers stall and range out, back-walkers leave
                    // through the front face (albedo kill below) — survivor
                    // selection the deterministic mean-detour model cannot
                    // express.
                    if particle.kind == ParticleKind::Electron && e_walk {
                        let sigma_axis = geometry::common::electron_theta0_sq_increment(
                            material,
                            e_in,
                            actual_step,
                        )
                        .sqrt();
                        let dx = sigma_axis * Self::sample_standard_normal(rng);
                        let dy = sigma_axis * Self::sample_standard_normal(rng);
                        let delta = (dx * dx + dy * dy).sqrt().min(std::f64::consts::PI);
                        let phi = std::f64::consts::TAU * rng.gen::<f64>();
                        walk_mu = geometry::common::rotate_direction_cosine(walk_mu, delta, phi);
                    }
                    remaining_g_cm2 -= actual_step * depth_cosine;
                    // Rounding residue of an oblique last step is the far face.
                    if remaining_g_cm2 > 0.0 && remaining_g_cm2 < 1.0e-13 {
                        remaining_g_cm2 = 0.0;
                    }
                    // Albedo: an electron that has random-walked back out the
                    // face it entered is lost to the detector side.
                    if particle.kind == ParticleKind::Electron
                        && e_walk
                        && remaining_g_cm2 > entry_remaining_g_cm2 + 1e-12
                    {
                        particle.energy_mev = 0.0;
                        particle.weight = 0.0;
                        reacted = true;
                        break;
                    }
                    traversed_g_cm2 += actual_step;
                    if let Some(t) = debug.as_mut().and_then(|d| d.trace.as_mut()) {
                        t.push(crate::debug::TraceEvent::Step {
                            step: steps,
                            kind: particle.kind,
                            material,
                            path_g_cm2: traversed_g_cm2,
                            e_in,
                            e_out: particle.energy_mev,
                            step_g_cm2: actual_step,
                            dedx_mev_cm2_g: dedx,
                            sigma_reaction_mass_cm2_g: sigma_mass,
                            collision_loss: _collision_loss,
                            radiative_loss,
                        });
                    }

                    // An electron that ends the step below its cut still emits
                    // the step's photons.
                    let stopped =
                        cuts.is_cut(&self.tables, particle.kind, material, particle.energy_mev);
                    if stopped && particle.kind != ParticleKind::Electron {
                        particle.energy_mev = 0.0;
                        reacted = true;
                        break;
                    }

                    reaction_buffer.clear();
                    if particle.kind.is_charged()
                        && particle.kind != ParticleKind::Electron
                        && _collision_loss > 0.0
                    {
                        // Heuristic δ-ray source, not a Møller cross section:
                        // every step emits one electron of weight 0.025·w
                        // carrying 0.025 of the step's collision loss (capped
                        // at 5% of E). Its energy is already inside the CSDA
                        // loss just subtracted, so nothing is removed twice.
                        // The deterministic raytrace mirrors these constants
                        // (`DELTA_RAY_FRACTION`, `MC_STEP_FRACTION`).
                        const DELTA_RAY_FRACTION: f64 = 0.025;
                        let delta_e =
                            (_collision_loss * DELTA_RAY_FRACTION).min(particle.energy_mev * 0.05);
                        if delta_e >= cuts.electron_energy_cut_mev {
                            reaction_buffer.push(Particle {
                                kind: ParticleKind::Electron,
                                energy_mev: delta_e,
                                weight: particle.weight * DELTA_RAY_FRACTION,
                                hi_lineage: particle.hi_lineage,
                            });
                            if let Some(t) = debug.as_mut().and_then(|d| d.trace.as_mut()) {
                                t.push(crate::debug::TraceEvent::Secondary {
                                    origin: "delta_ray".into(),
                                    kind: ParticleKind::Electron,
                                    e_mev: delta_e,
                                    weight: particle.weight * DELTA_RAY_FRACTION,
                                });
                            }
                        }
                    }
                    let hi_lineage = particle.hi_lineage;
                    self.sample_bremsstrahlung_into(
                        &particle,
                        photon_endpoint_mev,
                        material,
                        actual_step,
                        radiative_loss,
                        cuts,
                        rng,
                        reaction_buffer,
                        hi_lineage,
                    );
                    if !reaction_buffer.is_empty() {
                        if let Some(ctx) = debug.as_mut() {
                            ctx.record(
                                "bremsstrahlung",
                                "ENDF electron evaluations + analytic 1/k photon spectrum",
                                particle.weight,
                            );
                        }
                        if let Some(t) = debug.as_mut().and_then(|d| d.trace.as_mut()) {
                            for s in reaction_buffer.iter() {
                                t.push(crate::debug::TraceEvent::Secondary {
                                    origin: "bremsstrahlung".into(),
                                    kind: s.kind,
                                    e_mev: s.energy_mev,
                                    weight: s.weight,
                                });
                            }
                        }
                    }
                    for secondary in reaction_buffer.drain(..) {
                        stack.push((secondary, layer_index, remaining_g_cm2));
                    }
                    if stopped {
                        particle.energy_mev = 0.0;
                        reacted = true;
                        break;
                    }

                    if reaction_path <= actual_step + f64::EPSILON
                        && cuts.is_trackable(
                            &self.tables,
                            particle.kind,
                            material,
                            particle.energy_mev,
                        )
                    {
                        if particle.kind == ParticleKind::Photon {
                            self.sample_photon_interaction_into(
                                &particle,
                                material,
                                cuts,
                                rng,
                                reaction_buffer,
                                debug,
                            );
                        } else {
                            self.sample_reaction_into(
                                &particle,
                                material,
                                cuts,
                                rng,
                                reaction_buffer,
                                debug,
                            );
                        }
                        for secondary in reaction_buffer.drain(..) {
                            stack.push((secondary, layer_index, remaining_g_cm2));
                        }
                        reacted = true;
                        break;
                    }
                }
                if reacted {
                    break;
                }
                // The inner loop also stops when the history's step budget runs
                // out. That is not a layer exit: the particle is still inside the
                // shield with shield left to cross. Advancing the layer here used
                // to carry it to the exit test below and score it on the detector
                // at whatever energy it had -- deep (several hundred g/cm²) proton
                // histories exhausted MAX_STEPS and put a spurious, roughly
                // log-flat proton spectrum down to the cutoff on the detector.
                // Drop it instead (and say so once).
                if steps >= max_steps_per_history && remaining_g_cm2 > 0.0 {
                    truncated = true;
                    warn_step_cap(max_steps_per_history);
                    break;
                }
                layer_index += 1;
                remaining_g_cm2 = layers
                    .get(layer_index)
                    .map(|layer| layer.thickness_g_cm2)
                    .unwrap_or(0.0);
                entry_remaining_g_cm2 = remaining_g_cm2;
            }

            // Energy the primary leaves transport with, captured before the exit
            // detector scoring can deposit/zero it (so the trace's END shows the
            // physical exit energy).
            let track_end_energy = particle.energy_mev;

            if !reacted
                && !truncated
                && layer_index >= layers.len()
                && cuts.is_trackable(
                    &self.tables,
                    particle.kind,
                    self.detector_material,
                    particle.energy_mev,
                )
            {
                self.apply_geometry_exit_correction(&mut particle, layers, birth_depth_g_cm2);
                if particle.weight <= 0.0 {
                    continue;
                }
                let tally_pool: Option<&mut [(ParticleKind, SpectrumTally)]> =
                    if particle.hi_lineage {
                        hi_spectra.as_deref_mut()
                    } else {
                        Some(spectra)
                    };
                if let Some(pool) = tally_pool {
                    if let Some((_, tally)) = pool
                        .iter_mut()
                        .find(|(candidate, _)| *candidate == particle.kind)
                    {
                        tally.score(particle.energy_mev, particle.weight);
                    }
                }
                self.score_detector(&mut particle, rng, dose, cuts, path_cosine);
            }

            if let Some(t) = debug.as_mut().and_then(|d| d.trace.as_mut()) {
                let reason = if reacted && particle.energy_mev <= 0.0 {
                    "stopped"
                } else if reacted {
                    "reacted"
                } else if truncated {
                    "step_cap"
                } else if layer_index >= layers.len() {
                    "exited"
                } else {
                    "ranged_out"
                };
                t.push(crate::debug::TraceEvent::TrackEnd {
                    kind: particle.kind,
                    reason: reason.into(),
                    e_mev: track_end_energy,
                    path_g_cm2: traversed_g_cm2,
                });
            }
        }
    }

    /// Apply the geometry's semi-analytic exit transmission to a particle
    /// reaching the detector side.
    ///
    /// `birth_depth_g_cm2` is the shield that lay between this particle's birth
    /// point and the detector — the full stack for a primary, less for a
    /// secondary born inside the shield.
    ///
    /// That distinction is the whole point. The electron model asks "what
    /// fraction of electrons of this energy survive crossing this much shield",
    /// which is built for a primary entering at the outer face. Applying it to a
    /// SECONDARY with the full thickness charges that electron for shielding it
    /// was never behind, and beyond the primary CSDA range it multiplies by
    /// essentially zero. Measured on a 5 MeV mono beam into Al (CSDA range
    /// 2.6 g/cm²), the transmitted electron flux fell to 1.7 at 10 g/cm² while
    /// the bremsstrahlung photon field that creates those electrons was still
    /// 4.4e4 — and Geant4 puts the electron flux around 1e5. Only electrons were
    /// affected: the photon model is a flat cone factor with no depth term, and
    /// every other species returns 1.0.
    fn apply_geometry_exit_correction(
        &self,
        particle: &mut Particle,
        layers: &[ShieldLayer],
        birth_depth_g_cm2: f64,
    ) {
        let geo = self.config.transport.geometry;
        let transmission = match particle.kind {
            ParticleKind::Electron => {
                let total: f64 = layers.iter().map(|l| l.thickness_g_cm2).sum();
                // Primaries keep the exact `layers` stack, so every calibration
                // of this model against the Geant4 sphere reference is preserved
                // bit for bit; only a genuinely shallower birth builds a
                // shortened stack.
                if birth_depth_g_cm2 >= total - 1e-12 {
                    geometry::electron_transmission(geo, particle.energy_mev, layers, &self.tables)
                } else if birth_depth_g_cm2 <= 0.0 {
                    1.0
                } else {
                    // The shield actually between the birth point and the
                    // detector: the detector-side `birth_depth` of the stack,
                    // layer by layer. Until 2026-11-28 this was ONE layer of
                    // the last layer's material, so an electron born in, say,
                    // the aluminium of an Al/W stack was charged tungsten.
                    let crossed = detector_side_tail(layers, birth_depth_g_cm2);
                    geometry::electron_transmission(
                        geo,
                        particle.energy_mev,
                        &crossed,
                        &self.tables,
                    )
                }
            }
            ParticleKind::Photon => geometry::photon_transmission(geo, layers),
            _ => 1.0,
        };
        particle.weight *= transmission;
    }

    fn layers_for_request(&self, shield_depth_g_cm2: f64) -> Vec<ShieldLayer> {
        if self.config.geometry.layers.is_empty() {
            vec![ShieldLayer {
                order: 1,
                material: self.config.geometry.shield_material,
                thickness_g_cm2: shield_depth_g_cm2,
            }]
        } else {
            let mut layers = self.config.geometry.layers.clone();
            if layers.iter().any(|layer| layer.order > 0) {
                layers.sort_by_key(|layer| layer.order);
            }
            layers
        }
    }

    fn score_detector<R: Rng>(
        &self,
        particle: &mut Particle,
        rng: &mut R,
        dose: &mut ParticleDoseTallies,
        cuts: ParticleCuts,
        path_cosine: f64,
    ) {
        // The detector is a layer parallel to the shield. A history that came
        // in at an angle (`InfiniteSlab`; the other geometries have cosine 1)
        // crosses it at the same angle, through thickness / cosine. Scoring the
        // nominal thickness instead read a crossing particle's dose low by the
        // mean of 1/cosine over the cosine-law current, a factor of 2
        // (2026-12-12, against the Geant4 finite-slab rows). The deposit is
        // still divided by the layer's own mass.
        let mut state = (particle.kind, particle.energy_mev, particle.weight);
        let score = interaction::detector::score_particle(
            &self.tables,
            &mut state,
            self.detector_material,
            self.detector_areal_g_cm2 / path_cosine,
            cuts,
            rng,
        );
        for (kind, edep) in score.deposits {
            dose.deposit(kind, edep);
        }
        // Escaped detector secondaries are discarded: the 1D model has no volume behind
        // the sensitive slab, and re-queuing them re-scored dose without added shielding.
        particle.energy_mev = 0.0;
        particle.weight = 0.0;
    }

    fn continuous_step_with_dedx(
        &self,
        particle: ParticleKind,
        material: MaterialKind,
        energy_mev: f64,
        remaining_g_cm2: f64,
        step_fraction: f64,
    ) -> (f64, f64) {
        if !particle.is_charged() {
            return (remaining_g_cm2.min(1.0), 0.0);
        }
        if remaining_g_cm2 <= 1e-5 {
            return (remaining_g_cm2, 0.0);
        }
        let dedx = self
            .tables
            .stopping_power(particle, material, energy_mev)
            .unwrap_or(0.0);
        if dedx <= 0.0 {
            return (remaining_g_cm2.min(0.01), 0.0);
        }
        let step = energy_mev * step_fraction / dedx;
        (step.clamp(1e-5, remaining_g_cm2), dedx)
    }

    fn total_sigma_mass_cm2_g(
        &self,
        projectile: ParticleKind,
        target: MaterialKind,
        energy_mev: f64,
    ) -> f64 {
        if projectile.is_scoring_only() {
            return 0.0;
        }
        interaction::hadronic::macroscopic_sigma_cm2_g(&self.tables, projectile, target, energy_mev)
    }

    /// Provenance strings for the physics data driving `kind` in `material` at
    /// `energy_mev` — the continuous-stopping table (None for neutral particles)
    /// and the discrete-reaction cross-section source. Used by the event trace so
    /// each track's numbers name the table they came from.
    fn trace_source_labels(
        &self,
        kind: ParticleKind,
        material: MaterialKind,
        energy_mev: f64,
    ) -> (Option<String>, String) {
        let stopping = match kind {
            ParticleKind::Electron => {
                Some("em_stopping.h5 (ESTAR via data/reference/stopping)".to_string())
            }
            ParticleKind::Photon | ParticleKind::Neutron => None,
            k if k.is_charged() => Some(
                "em_stopping.h5 NIST PSTAR proton reference + ion scaling (tables.rs)".to_string(),
            ),
            _ => None,
        };
        let reaction = if kind == ParticleKind::Photon {
            "em_photon.h5 MF23 (JENDL photo partials, per material)".to_string()
        } else {
            hadronic_physics_source(&self.tables, kind, material, energy_mev).to_string()
        };
        (stopping, reaction)
    }

    fn sample_bremsstrahlung_into<R: Rng>(
        &self,
        particle: &Particle,
        max_photon_mev: f64,
        material: MaterialKind,
        step_g_cm2: f64,
        energy_loss_mev: f64,
        cuts: ParticleCuts,
        rng: &mut R,
        out: &mut Vec<Particle>,
        hi_lineage: bool,
    ) {
        out.clear();
        if particle.kind != ParticleKind::Electron || energy_loss_mev <= 0.0 {
            return;
        }
        let mut electron = (particle.kind, max_photon_mev, particle.weight);
        let mut secondaries = Vec::new();
        interaction::electron::sample(
            &mut electron,
            material,
            step_g_cm2,
            energy_loss_mev,
            cuts,
            rng,
            &mut secondaries,
        );
        append_particles(out, &secondaries, hi_lineage);
    }

    fn sample_photon_interaction_into<R: Rng>(
        &self,
        particle: &Particle,
        material: MaterialKind,
        cuts: ParticleCuts,
        rng: &mut R,
        out: &mut Vec<Particle>,
        debug: &mut Option<HistoryDebug<'_>>,
    ) {
        out.clear();
        if particle.energy_mev <= cuts.photon_energy_cut_mev {
            return;
        }
        let Some(process) = self
            .tables
            .sample_photon_process(material, particle.energy_mev, rng)
        else {
            return;
        };
        let (interaction, source) = photon_process_label(process);
        if let Some(ctx) = debug.as_mut() {
            ctx.record(interaction, source, particle.weight);
        }
        let mut secondaries = Vec::new();
        use crate::physics::lepton::photon::mechanisms::{compton, pair_production, photoelectric};
        use crate::physics::lepton::photon::PhotonProcess;
        match process {
            PhotonProcess::Photoelectric => {
                photoelectric::interact(
                    particle.energy_mev,
                    particle.weight,
                    cuts.photon_energy_cut_mev,
                    rng,
                    &mut secondaries,
                );
            }
            PhotonProcess::Compton => {
                compton::interact(
                    particle.energy_mev,
                    particle.weight,
                    cuts,
                    rng,
                    &mut secondaries,
                );
            }
            PhotonProcess::PairProduction => {
                pair_production::interact(
                    particle.energy_mev,
                    particle.weight,
                    cuts,
                    rng,
                    &mut secondaries,
                );
            }
        }
        if let Some(t) = debug.as_mut().and_then(|d| d.trace.as_mut()) {
            let channel_sigmas = self
                .tables
                .photon_partials_cm2_g(material, particle.energy_mev)
                .map(|(pe, compton, pair)| {
                    vec![
                        ("photoelectric".to_string(), pe),
                        ("Compton".to_string(), compton),
                        ("pair".to_string(), pair),
                    ]
                })
                .unwrap_or_default();
            t.push(crate::debug::TraceEvent::Reaction {
                kind: particle.kind,
                material,
                e_mev: particle.energy_mev,
                interaction: interaction.into(),
                source: source.into(),
                sigma_mass_cm2_g: self
                    .tables
                    .photon_total_cm2_g(material, particle.energy_mev)
                    .unwrap_or(0.0),
                channel_sigmas,
                products: secondaries
                    .iter()
                    .map(|s| (s.kind, s.energy_mev, s.weight))
                    .collect(),
            });
        }
        append_particles(out, &secondaries, particle.hi_lineage);
    }

    fn sample_reaction_into<R: Rng>(
        &self,
        particle: &Particle,
        material: MaterialKind,
        cuts: ParticleCuts,
        rng: &mut R,
        out: &mut Vec<Particle>,
        debug: &mut Option<HistoryDebug<'_>>,
    ) {
        out.clear();
        if let Some(ctx) = debug.as_mut() {
            ctx.record(
                "hadronic_reaction",
                hadronic_physics_source(&self.tables, particle.kind, material, particle.energy_mev),
                particle.weight,
            );
        }
        let mut secondaries = Vec::new();
        interaction::hadronic::sample_reaction(
            &self.tables,
            particle.kind,
            material,
            particle.energy_mev,
            particle.weight,
            cuts.min_energy_mev,
            rng,
            &mut secondaries,
        );
        if let Some(t) = debug.as_mut().and_then(|d| d.trace.as_mut()) {
            t.push(crate::debug::TraceEvent::Reaction {
                kind: particle.kind,
                material,
                e_mev: particle.energy_mev,
                interaction: "hadronic_reaction".into(),
                source: hadronic_physics_source(
                    &self.tables,
                    particle.kind,
                    material,
                    particle.energy_mev,
                )
                .into(),
                sigma_mass_cm2_g: interaction::hadronic::macroscopic_sigma_cm2_g(
                    &self.tables,
                    particle.kind,
                    material,
                    particle.energy_mev,
                ),
                channel_sigmas: Vec::new(),
                products: secondaries
                    .iter()
                    .map(|s| (s.kind, s.energy_mev, s.weight))
                    .collect(),
            });
        }
        append_particles(out, &secondaries, particle.hi_lineage);
    }
}

fn append_particles(out: &mut Vec<Particle>, secondaries: &[Secondary], hi_lineage: bool) {
    out.extend(secondaries.iter().map(|secondary| Particle {
        kind: secondary.kind,
        energy_mev: secondary.energy_mev,
        weight: secondary.weight,
        hi_lineage,
    }));
}

fn photon_process_label(
    process: crate::physics::lepton::photon::PhotonProcess,
) -> (&'static str, &'static str) {
    use crate::physics::lepton::photon::PhotonProcess;
    match process {
        PhotonProcess::Photoelectric => (
            "photoelectric",
            "em_photon.h5 JENDL MF23 photoelectric (per material)",
        ),
        PhotonProcess::Compton => ("Compton", "em_photon.h5 JENDL MF23 Compton (per material)"),
        PhotonProcess::PairProduction => (
            "pair_production",
            "em_photon.h5 JENDL MF23 pair production (per material)",
        ),
    }
}

fn hadronic_physics_source(
    tables: &PhysicsTables,
    projectile: ParticleKind,
    target: MaterialKind,
    energy_mev: f64,
) -> &'static str {
    if tables.reaction_sigma_total_barn(projectile, target, energy_mev) > 0.0 {
        if energy_mev > 200.0 && matches!(projectile, ParticleKind::Proton | ParticleKind::Neutron)
        {
            "Geant4 tables above 200 MeV in hadronic.h5 (data/reference/hadron_he)"
        } else {
            "JENDL tabulated hadronic.h5 (MF3 channels + product tables)"
        }
    } else {
        "analytic Tripathi total sigma + abrasion fragmentation (fallback.rs)"
    }
}

fn first_layer_thickness(layers: &[ShieldLayer]) -> f64 {
    layers
        .first()
        .map(|layer| layer.thickness_g_cm2)
        .unwrap_or(0.0)
}

fn spectrum_rows_for_particle(
    particle: Option<ParticleKind>,
    tally: &SpectrumTally,
    hi_secondary: bool,
) -> Vec<ParticleSpectrumRow> {
    tally
        .rows()
        .into_iter()
        .map(
            |(bin_low_mev, bin_high_mev, weighted_counts)| ParticleSpectrumRow {
                particle,
                bin_low_mev,
                bin_high_mev,
                weighted_counts,
                hi_secondary,
            },
        )
        .collect()
}

fn particle_spectrum_tallies_for(
    sources: &[(ParticleKind, Spectrum, f64)],
    extra_particles: &[ParticleKind],
    transport: &TransportConfig,
) -> Vec<(ParticleKind, SpectrumTally)> {
    let emin = transport.spectrum_tally_emin_mev.unwrap_or(0.1);
    let emax = transport.spectrum_tally_emax_mev.unwrap_or(1747.498);
    let bins = transport.spectrum_tally_bins.unwrap_or(96);
    let mut particles = vec![
        ParticleKind::Proton,
        ParticleKind::Neutron,
        ParticleKind::Electron,
        ParticleKind::Photon,
    ];
    for (kind, _, _) in sources {
        if !particles.contains(kind) {
            particles.push(*kind);
        }
    }
    for kind in extra_particles {
        if !particles.contains(kind) {
            particles.push(*kind);
        }
    }
    particles
        .into_iter()
        .map(|particle| (particle, SpectrumTally::log_bins(emin, emax, bins)))
        .collect()
}

fn summed_spectrum_rows(tallies: &[(ParticleKind, SpectrumTally)]) -> Vec<ParticleSpectrumRow> {
    let Some((_, first)) = tallies.first() else {
        return Vec::new();
    };
    let mut rows = first.rows();
    for (_, tally) in tallies.iter().skip(1) {
        for (sum, (_, _, value)) in rows.iter_mut().zip(tally.rows()) {
            sum.2 += value;
        }
    }
    rows.into_iter()
        .map(
            |(bin_low_mev, bin_high_mev, weighted_counts)| ParticleSpectrumRow {
                particle: None,
                bin_low_mev,
                bin_high_mev,
                weighted_counts,
                hi_secondary: false,
            },
        )
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::{
        GeometryConfig, PhysicsConfig, ScoringConfig, SimulationConfig, SourceConfig,
        SpectrumPoint, TransportConfig, TransportGeometry,
    };
    use std::collections::HashMap;

    fn monoenergetic_config(
        particle: ParticleKind,
        shield: MaterialKind,
        detector: MaterialKind,
        energy_mev: f64,
    ) -> SimulationConfig {
        SimulationConfig {
            source: SourceConfig {
                particle,
                spectrum_csv: "inline".to_string(),
                spectrum_unit: "per_history".to_string(),
                spectrum_form: "differential".to_string(),
                spectrum_interpolation: "log_linear".to_string(),
                inline_spectrum: vec![
                    SpectrumPoint {
                        energy_mev,
                        value: 1.0,
                    },
                    SpectrumPoint {
                        energy_mev: energy_mev * 1.001,
                        value: 1.0,
                    },
                ],
                spectra: Vec::new(),
            },
            geometry: GeometryConfig {
                shield_material: shield,
                detector_material: detector,
                detector_thickness_cm: 0.01,
                layers: Vec::new(),
                material_densities: HashMap::new(),
                detector_material_name: String::new(),
            },
            scoring: ScoringConfig {
                detector_area_cm2: 1.0,
                detector_mass_kg: None,
                ..Default::default()
            },
            physics: PhysicsConfig {
                data_dir: "data/processed".to_string(),
                provider: "sample".to_string(),
                stopping_mode: "total".to_string(),
                allow_effective_charge_scaling: false,
            },
            transport: TransportConfig {
                min_energy_mev: 0.1,
                ..TransportConfig::default()
            },
            energy_groups: Default::default(),
            raytrace: None,
            raytrace_curves: Default::default(),
            raytrace_spectra: Default::default(),
            mcnp_geometry: None,
        }
    }

    const RAD_PER_MEV_PER_G: f64 = 1.602_176_634e-8;

    fn run_shielded(
        shield: MaterialKind,
        depth_g_cm2: f64,
        seed: u64,
        energy_mev: f64,
        histories_per_bin: u64,
    ) -> RunResult {
        let config =
            monoenergetic_config(ParticleKind::Proton, shield, MaterialKind::Si, energy_mev);
        let engine = TransportEngine::new(config).expect("transport engine");
        engine
            .run(RunRequest::new(
                depth_g_cm2,
                histories_per_bin,
                HistorySamplingMode::FixedPerBin,
                seed,
            ))
            .expect("transport run")
    }

    #[derive(Debug, Clone)]
    struct DoseSample {
        mean_rad_day: f64,
        std_dev_rad: Option<f64>,
    }

    impl From<RunResult> for DoseSample {
        fn from(result: RunResult) -> Self {
            Self {
                mean_rad_day: result.dose_rad_day,
                std_dev_rad: result.dose_std_dev_rad,
            }
        }
    }

    #[derive(Debug, Clone)]
    struct PairedRatioStats {
        ratios: Vec<f64>,
        al_samples: Vec<DoseSample>,
        other_samples: Vec<DoseSample>,
    }

    impl PairedRatioStats {
        fn mean_ratio(&self) -> f64 {
            self.ratios.iter().sum::<f64>() / self.ratios.len() as f64
        }

        fn sample_rel_err(&self) -> f64 {
            let n = self.ratios.len() as f64;
            if n < 2.0 {
                return f64::INFINITY;
            }
            let mean = self.mean_ratio();
            if mean <= 0.0 {
                return f64::INFINITY;
            }
            let variance = self.ratios.iter().map(|r| (r - mean).powi(2)).sum::<f64>() / (n - 1.0);
            variance.sqrt() / (mean * n.sqrt())
        }

        fn combined_run_rel_err(&self) -> f64 {
            let mut sum_sq = 0.0;
            let mut count = 0.0;
            for (a, b) in self.al_samples.iter().zip(&self.other_samples) {
                if let (Some(ra), Some(rb)) = (a.std_dev_rad, b.std_dev_rad) {
                    if a.mean_rad_day > 0.0 && b.mean_rad_day > 0.0 {
                        let ra_rel = ra / a.mean_rad_day;
                        let rb_rel = rb / b.mean_rad_day;
                        sum_sq += ra_rel * ra_rel + rb_rel * rb_rel;
                        count += 1.0;
                    }
                }
            }
            if count > 0.0 {
                (sum_sq / count).sqrt()
            } else {
                f64::INFINITY
            }
        }
    }

    fn paired_dose_ratios(
        reference: MaterialKind,
        other: MaterialKind,
        depth_g_cm2: f64,
        energy_mev: f64,
        seeds: &[u64],
        histories: u64,
    ) -> PairedRatioStats {
        let mut ratios = Vec::with_capacity(seeds.len());
        let mut al_samples = Vec::with_capacity(seeds.len());
        let mut other_samples = Vec::with_capacity(seeds.len());
        for &seed in seeds {
            let al = DoseSample::from(run_shielded(
                reference,
                depth_g_cm2,
                seed,
                energy_mev,
                histories,
            ));
            let other = DoseSample::from(run_shielded(
                other,
                depth_g_cm2,
                seed,
                energy_mev,
                histories,
            ));
            assert!(al.mean_rad_day > 0.0, "reference dose should be positive");
            ratios.push(other.mean_rad_day / al.mean_rad_day);
            al_samples.push(al);
            other_samples.push(other);
        }
        PairedRatioStats {
            ratios,
            al_samples,
            other_samples,
        }
    }

    fn assert_ratio_within(
        stats: &PairedRatioStats,
        expected: f64,
        physics_tolerance: f64,
        sigma: f64,
        label: &str,
    ) {
        let mean = stats.mean_ratio();
        let paired_rse = stats.sample_rel_err();
        let run_rse = stats.combined_run_rel_err();
        let mc_tolerance = sigma * paired_rse.max(run_rse);
        let lo = expected - physics_tolerance - mc_tolerance;
        let hi = expected + physics_tolerance + mc_tolerance;
        let ratios = &stats.ratios;
        assert!(
            mean >= lo && mean <= hi,
            "{label}: mean ratio {mean:.6} outside [{lo:.6}, {hi:.6}] \
             (expected {expected} ± physics {physics_tolerance} ± {sigma}σ MC). \
             paired RSE={paired_rse:.3e}, per-run RSE={run_rse:.3e}, ratios={ratios:?}"
        );
    }

    #[allow(dead_code)] // symmetric helper to assert_ratio_within; kept for future one-sided checks
    fn assert_ratio_at_most(
        stats: &PairedRatioStats,
        upper: f64,
        physics_tolerance: f64,
        sigma: f64,
        label: &str,
    ) {
        let mean = stats.mean_ratio();
        let paired_rse = stats.sample_rel_err();
        let run_rse = stats.combined_run_rel_err();
        let mc_tolerance = sigma * paired_rse.max(run_rse);
        let limit = upper + physics_tolerance + mc_tolerance;
        let ratios = &stats.ratios;
        assert!(
            mean <= limit,
            "{label}: mean ratio {mean:.6} exceeds limit {limit:.6} \
             (upper {upper} + physics {physics_tolerance} + {sigma}σ MC). \
             paired RSE={paired_rse:.3e}, per-run RSE={run_rse:.3e}, ratios={ratios:?}"
        );
    }

    /// A history that runs out of steps inside the shield must not score its
    /// in-flight particle on the detector. With a 50-step budget nothing can
    /// legitimately cross 300 g/cm² of aluminium (a neutron moves at most
    /// 1 g/cm² per step, a proton loses a fixed fraction per step), so the
    /// detector dose must be exactly zero. Before the fix the truncated
    /// particle was carried to the exit test and scored at its current energy.
    #[test]
    fn step_cap_truncation_is_not_scored() {
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        }
        let mut config = monoenergetic_config(
            ParticleKind::Proton,
            MaterialKind::Al,
            MaterialKind::Si,
            400.0,
        );
        config.transport.max_steps_per_history = 50;
        let engine = TransportEngine::new(config).expect("transport engine");
        let result = engine
            .run(RunRequest::new(
                300.0,
                2000,
                HistorySamplingMode::FixedPerBin,
                7,
            ))
            .expect("transport run");
        assert_eq!(
            result.dose_rad_day, 0.0,
            "step-capped histories scored {} rad/day on the detector",
            result.dose_rad_day
        );
        assert!(STEP_CAP_TRUNCATIONS.load(std::sync::atomic::Ordering::Relaxed) > 0);
    }

    #[test]
    fn equal_areal_metal_shielding_is_similar_to_aluminium() {
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        }
        const DEPTH_G_CM2: f64 = 2.0;
        const ENERGY_MEV: f64 = 50.0;
        const HISTORIES: u64 = 30_000;
        const SEEDS: &[u64] = &[42, 43, 44, 45, 46];

        let fe = paired_dose_ratios(
            MaterialKind::Al,
            MaterialKind::Iron,
            DEPTH_G_CM2,
            ENERGY_MEV,
            SEEDS,
            HISTORIES,
        );
        let w = paired_dose_ratios(
            MaterialKind::Al,
            MaterialKind::Tungsten,
            DEPTH_G_CM2,
            ENERGY_MEV,
            SEEDS,
            HISTORIES,
        );

        // Pinned at the measured ratios (2026-11-28; 4 seed sets × 5 paired seeds:
        // Fe/Al 0.9077–0.9083, W/Al 0.7832–0.7838, per-run RSE ~0.1%). The old
        // band, 1.0 ± 0.25, had drifted to within 5% of failing for tungsten
        // while being ~250σ wide; ±0.03 is a physics-change tolerance, the 3σ MC
        // term on top of it is ~0.003.
        assert_ratio_within(&fe, 0.908, 0.03, 3.0, "iron vs aluminium");
        assert_ratio_within(&w, 0.783, 0.03, 3.0, "tungsten vs aluminium");
    }

    #[test]
    fn lower_z_materials_stop_protons_more_per_g_cm2() {
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        }
        let tables = PhysicsTables::load("data/processed").unwrap();
        let areal_g_cm2 = 0.5;
        let steps = 12;
        for (material, reference, name) in [
            (MaterialKind::Polyethylene, MaterialKind::Al, "polyethylene"),
            (MaterialKind::Water, MaterialKind::Al, "water"),
        ] {
            let mut shielded = 100.0;
            let mut reference_energy = 100.0;
            for _ in 0..steps {
                let dedx = tables
                    .stopping_power(ParticleKind::Proton, material, shielded)
                    .unwrap();
                let ref_dedx = tables
                    .stopping_power(ParticleKind::Proton, reference, reference_energy)
                    .unwrap();
                shielded -= (dedx * areal_g_cm2).min(shielded);
                reference_energy -= (ref_dedx * areal_g_cm2).min(reference_energy);
            }
            assert!(
                shielded < reference_energy,
                "{name} should remove more proton energy than aluminium at equal areal steps"
            );
        }
    }

    #[test]
    fn polyethylene_dose_of_protons_it_nearly_stops_is_pinned_low() {
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        }
        const DEPTH_G_CM2: f64 = 2.0;
        const ENERGY_MEV: f64 = 50.0;
        const HISTORIES: u64 = 30_000;
        const SEEDS: &[u64] = &[100, 101, 102, 103, 104];

        let pe = paired_dose_ratios(
            MaterialKind::Al,
            MaterialKind::Polyethylene,
            DEPTH_G_CM2,
            ENERGY_MEV,
            SEEDS,
            HISTORIES,
        );

        // 2 g/cm² is just under the 50 MeV proton range in polyethylene and
        // well under that in aluminium (2.9 g/cm²), so the protons leave at 8
        // against 26 MeV, and the thin detector sees 2.54 times the dose when
        // reactions are off.
        //
        // PINNED KNOWN GAP. Both libraries read far lower, because both hold a
        // placeholder for elastic scattering in polyethylene, which takes 10%
        // of a proton's energy each time: 0.28 b per atom in the seed library
        // (2.08, 2026-11-28; 4 × 5 seeds, per-run RSE 0.18%), 0.67 b in the
        // evaluated one (1.96, 2026-12-31), against about 0.1 b
        // (`polyethylene_proton_elastic_is_a_nuclear_cross_section`). Expect
        // about 2.5 when that is fixed.
        let tables = PhysicsTables::load("data/processed").expect("tables");
        let elastic: f64 = tables
            .reaction_channels(ParticleKind::Proton, MaterialKind::Polyethylene, 100.0)
            .iter()
            .filter(|(name, _)| name.contains("_elastic"))
            .map(|(_, sigma)| sigma)
            .sum();
        let expected = if elastic > 0.45 { 1.96 } else { 2.08 };
        assert_ratio_within(
            &pe,
            expected,
            0.06,
            3.0,
            &format!("polyethylene vs aluminium, {elastic:.2} b elastic"),
        );
    }

    #[test]
    fn water_detector_scores_proton_dose() {
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        }
        let config = monoenergetic_config(
            ParticleKind::Proton,
            MaterialKind::Al,
            MaterialKind::Water,
            50.0,
        );
        let engine = TransportEngine::new(config).expect("transport engine");
        let result = engine
            .run(RunRequest::new(
                0.0,
                10_000,
                HistorySamplingMode::FixedPerBin,
                11,
            ))
            .expect("transport run");
        // No shield: fluence × water's stopping power at 50 MeV (Geant4's PSTAR).
        let want = 0.05 * 12.38 * RAD_PER_MEV_PER_G;
        assert!(
            (result.dose_rad_day / want - 1.0).abs() < 0.02,
            "{:.4e} rad vs {want:.4e}",
            result.dose_rad_day
        );
        let std_dev = result
            .dose_std_dev_rad
            .expect("water detector dose should have MC standard deviation");
        assert!(
            std_dev > 0.0 && std_dev.is_finite(),
            "expected positive finite std dev, got {std_dev}"
        );
    }

    #[test]
    fn electron_transport_scores_bremsstrahlung_photon_dose() {
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        }
        let config = monoenergetic_config(
            ParticleKind::Electron,
            MaterialKind::Al,
            MaterialKind::Si,
            10.0,
        );
        let engine = TransportEngine::new(config).expect("transport engine");
        let result = engine
            .run(RunRequest::new(
                0.5,
                5_000,
                HistorySamplingMode::FixedPerBin,
                77,
            ))
            .expect("transport run");
        let photon_dose = result
            .dose_rows
            .iter()
            .find(|row| row.particle == Some(ParticleKind::Photon))
            .unwrap()
            .dose_rad;
        assert!(
            photon_dose > 0.0,
            "expected non-zero bremsstrahlung photon dose, got {photon_dose}"
        );
    }

    /// An unshielded 10 MeV neutron beam scores fluence × silicon's kerma
    /// factor; a library built without neutrons refuses the source.
    #[test]
    fn neutron_source_scores_kerma_or_is_refused() {
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        }
        let config = monoenergetic_config(
            ParticleKind::Neutron,
            MaterialKind::Al,
            MaterialKind::Si,
            10.0,
        );
        let tables = PhysicsTables::load("data/processed").expect("tables");
        let engine = TransportEngine::new(config);
        if tables.neutrons_omitted() {
            let err = engine.err().expect("no neutron data").to_string();
            assert!(err.contains("charged-particle library"), "{err}");
            return;
        }
        let result = engine
            .expect("transport engine")
            .run(RunRequest::new(
                0.0,
                2_000,
                HistorySamplingMode::FixedPerBin,
                88,
            ))
            .expect("transport run");
        let neutron_dose = result
            .dose_rows
            .iter()
            .find(|row| row.particle == Some(ParticleKind::Neutron))
            .unwrap()
            .dose_rad;
        // 0.05826 MeV cm²/g: silicon at 10 MeV in the JENDL-5 kerma tables.
        let want = 0.01 * 0.05826 * RAD_PER_MEV_PER_G;
        assert!(
            (neutron_dose / want - 1.0).abs() < 0.02,
            "{neutron_dose:.4e} rad vs {want:.4e}"
        );
    }

    /// Exit counts of one species as `(bin centre, weight)`.
    fn exit_spectrum(result: &RunResult, kind: ParticleKind) -> Vec<(f64, f64)> {
        result
            .spectrum_rows
            .iter()
            .filter(|row| row.particle == Some(kind) && !row.hi_secondary)
            .map(|row| {
                (
                    (row.bin_low_mev * row.bin_high_mev).sqrt(),
                    row.weighted_counts,
                )
            })
            .collect()
    }

    fn fine_spectrum(config: &mut SimulationConfig, emin: f64, emax: f64) {
        config.transport.spectrum_tally_emin_mev = Some(emin);
        config.transport.spectrum_tally_emax_mev = Some(emax);
        config.transport.spectrum_tally_bins = Some(5_000);
    }

    /// 5 MeV electrons behind 0.1 g/cm² of aluminium.
    fn five_mev_electrons_behind_thin_aluminium() -> Option<RunResult> {
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return None;
        }
        let mut config = monoenergetic_config(
            ParticleKind::Electron,
            MaterialKind::Al,
            MaterialKind::Water,
            5.0,
        );
        fine_spectrum(&mut config, 0.1, 6.0);
        let engine = TransportEngine::new(config).expect("transport engine");
        let request = RunRequest::new(0.1, 20_000, HistorySamplingMode::FixedPerBin, 21);
        Some(engine.run(request).expect("transport run"))
    }

    #[test]
    fn electrons_cross_thin_aluminium_and_score() {
        let Some(result) = five_mev_electrons_behind_thin_aluminium() else {
            return;
        };
        let exit = exit_spectrum(&result, ParticleKind::Electron);
        let crossed: f64 = exit.iter().map(|(_, w)| w).sum();
        // The source is 0.005 electrons/cm²; the range is 3.1 g/cm².
        assert!((crossed / 0.005 - 1.0).abs() < 0.01, "crossed {crossed}");
        let electron_dose = result
            .dose_rows
            .iter()
            .find(|row| row.particle == Some(ParticleKind::Electron))
            .unwrap()
            .dose_rad;
        assert!(electron_dose > 0.0 && electron_dose <= result.dose_rad_day);
    }

    /// Straggling spreads the loss and must leave its mean at the stopping
    /// tables' value.
    #[test]
    fn electron_straggling_keeps_the_mean_loss() {
        let Some(result) = five_mev_electrons_behind_thin_aluminium() else {
            return;
        };
        let exit = exit_spectrum(&result, ParticleKind::Electron);
        let crossed: f64 = exit.iter().map(|(_, w)| w).sum();
        let mean = exit.iter().map(|(e, w)| e * w).sum::<f64>() / crossed;
        let born = 5.0025;
        let tables = PhysicsTables::load("data/processed").expect("tables");
        let after = tables
            .energy_after_g_cm2(ParticleKind::Electron, MaterialKind::Al, born, 0.1)
            .expect("range table");
        let (lost, want) = (born - mean, born - after);
        // 0.22 MeV of spread over 20000 histories is 1% of the loss.
        assert!(
            (lost / want - 1.0).abs() < 0.05,
            "lost {lost} vs {want} MeV"
        );
    }

    #[test]
    fn parallel_transport_matches_sequential() {
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        }
        let config = monoenergetic_config(
            ParticleKind::Proton,
            MaterialKind::Al,
            MaterialKind::Si,
            50.0,
        );
        let engine = TransportEngine::new(config).expect("transport engine");
        let request = RunRequest::new(1.0, 2_000, HistorySamplingMode::FixedPerBin, 123);
        let sequential = engine.run_sequential(request.clone()).expect("sequential");
        let parallel = engine.run_parallel(request, 96).expect("parallel run");

        // The two paths seed differently (the ignored test in
        // `tests/reproducibility.rs`), so these are independent samples. On the
        // evaluated library one run scatters by 0.5% and the difference by
        // 0.7%; over 25 seeds of 40000 histories it averages 0.05% ± 0.03%
        // (2026-12-31). 3% is 4σ.
        assert!(
            (parallel.dose_rad_day / sequential.dose_rad_day - 1.0).abs() < 0.03,
            "parallel dose {:.6e} vs sequential {:.6e}",
            parallel.dose_rad_day,
            sequential.dose_rad_day
        );
    }

    /// Behind 0.2 g/cm² of aluminium the 4π geometry passes on each exiting
    /// electron its tabulated transmission of the straight-ahead weight.
    #[test]
    fn spherical_4pi_geometry_reduces_primary_electron_transmission() {
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        }
        let depth = 0.2;
        let run = |geometry: TransportGeometry| {
            let mut config = monoenergetic_config(
                ParticleKind::Electron,
                MaterialKind::Al,
                MaterialKind::Si,
                1.0,
            );
            config.transport.geometry = geometry;
            fine_spectrum(&mut config, 0.1, 1.1);
            let engine = TransportEngine::new(config).unwrap();
            let request = RunRequest::new(depth, 20_000, HistorySamplingMode::FixedPerBin, 22);
            let result = engine.run_sequential(request).unwrap();
            (exit_spectrum(&result, ParticleKind::Electron), engine)
        };
        let (straight, engine) = run(TransportGeometry::StraightAhead);
        let (spherical, _) = run(TransportGeometry::Spherical4Pi);
        let layers = [ShieldLayer {
            order: 1,
            material: MaterialKind::Al,
            thickness_g_cm2: depth,
        }];
        let sum = |rows: &[(f64, f64)]| rows.iter().map(|(_, w)| w).sum::<f64>();
        let want: f64 = straight
            .iter()
            .filter(|(_, w)| *w > 0.0)
            .map(|(e, w)| {
                w * geometry::electron_transmission(
                    TransportGeometry::Spherical4Pi,
                    *e,
                    &layers,
                    &engine.tables,
                )
            })
            .sum();
        let (straight, spherical) = (sum(&straight), sum(&spherical));
        eprintln!("4π / straight {:.4}", spherical / straight);
        assert!(
            (spherical / want - 1.0).abs() < 0.005,
            "{spherical} vs {want}"
        );
        assert!(spherical < 0.95 * straight, "{spherical} vs {straight}");
    }

    /// 1 MeV photons through 5 g/cm² of aluminium: exp(−μ·5) of them, 0.736, keep
    /// their energy, and the per-species outputs add up to the total.
    #[test]
    fn photon_transport_attenuates_and_keeps_particle_outputs_separate() {
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        }
        let mut config = monoenergetic_config(
            ParticleKind::Photon,
            MaterialKind::Al,
            MaterialKind::Si,
            1.0,
        );
        config.geometry.detector_thickness_cm = 1.0;
        fine_spectrum(&mut config, 0.01, 1.1);
        let engine = TransportEngine::new(config).expect("transport engine");
        let n = 20_000;
        let result = engine
            .run(RunRequest::new(
                5.0,
                n,
                HistorySamplingMode::FixedPerBin,
                31,
            ))
            .expect("transport run");
        assert!(result.dose_rad_day > 0.0);
        // The source is 0.001 photons/cm² between 1 and 1.001 MeV; bins are
        // 0.1% wide.
        let uncollided = exit_spectrum(&result, ParticleKind::Photon)
            .iter()
            .filter(|(e, _)| *e > 0.999)
            .map(|(_, w)| w)
            .sum::<f64>()
            / 0.001;
        let mu = engine
            .tables
            .photon_total_cm2_g(MaterialKind::Al, 1.0005)
            .expect("aluminium attenuation");
        let want = (-5.0 * mu).exp();
        let sigma = (want * (1.0 - want) / n as f64).sqrt();
        assert!(
            (uncollided - want).abs() < 4.5 * sigma,
            "uncollided {uncollided} vs {want} ± {sigma}"
        );
        let particle_sum: f64 = result
            .dose_rows
            .iter()
            .filter(|row| row.particle.is_some())
            .map(|row| row.dose_rad)
            .sum();
        assert!((particle_sum - result.dose_rad_day).abs() < result.dose_rad_day * 1e-12);
        assert!(result
            .spectrum_rows
            .iter()
            .any(|row| row.particle == Some(ParticleKind::Photon)));
        assert!(result
            .spectrum_rows
            .iter()
            .any(|row| row.particle.is_none()));
    }

    #[test]
    fn rustino_traverses_al_shield_without_interactions() {
        if !crate::processed_libraries_present() {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        }
        use crate::io::Spectrum;

        let energy_mev = 50.0;
        let n_hist = 64_u64;
        let config = monoenergetic_config(
            ParticleKind::Rustino,
            MaterialKind::Al,
            MaterialKind::Si,
            energy_mev,
        );
        let spectrum = Spectrum::from_source(&config.source).expect("spectrum");
        let mut weight_rng = ChaCha8Rng::seed_from_u64(123);
        let expected_scored: f64 = (0..n_hist)
            .filter_map(|_| spectrum.sample_population(n_hist, &mut weight_rng))
            .map(|(_, w)| w)
            .sum();

        let engine = TransportEngine::new(config).expect("transport engine");
        let shield_g_cm2 = MaterialKind::Al.density_g_cm3() * 1.0;
        let result = engine
            .run(RunRequest::new(
                shield_g_cm2,
                n_hist,
                HistorySamplingMode::Population,
                123,
            ))
            .expect("transport run");
        let rustino_rows: Vec<_> = result
            .spectrum_rows
            .iter()
            .filter(|row| row.particle == Some(ParticleKind::Rustino))
            .collect();
        assert!(
            !rustino_rows.is_empty(),
            "rustino should reach detector spectrum"
        );
        let scored: f64 = rustino_rows.iter().map(|row| row.weighted_counts).sum();
        assert!(
            (scored - expected_scored).abs() < 1e-9 * expected_scored.max(1.0),
            "expected scored weight {expected_scored}, got {scored}"
        );
        assert!(
            result.dose_rows.iter().all(|row| {
                row.particle != Some(ParticleKind::Rustino) || row.dose_rad.abs() < 1e-30
            }),
            "rustino should not deposit dose in the detector slab"
        );
    }
}

/// The detector-side `depth_g_cm2` of an ordered shield stack (outermost layer
/// first, detector after the last): whole layers from the detector side, plus
/// the detector-side part of the layer the depth ends in. Orders are
/// renumbered from 1 in the same outer-to-inner sense. A depth at or beyond the
/// stack's total returns the whole stack.
pub(crate) fn detector_side_tail(layers: &[ShieldLayer], depth_g_cm2: f64) -> Vec<ShieldLayer> {
    let mut tail = Vec::new();
    let mut left = depth_g_cm2;
    for layer in layers.iter().rev() {
        if left <= 0.0 {
            break;
        }
        let take = layer.thickness_g_cm2.min(left);
        if take > 0.0 {
            tail.push(ShieldLayer {
                order: 0,
                material: layer.material,
                thickness_g_cm2: take,
            });
        }
        left -= take;
    }
    tail.reverse();
    for (i, layer) in tail.iter_mut().enumerate() {
        layer.order = i + 1;
    }
    tail
}

#[cfg(test)]
mod detector_side_tail_tests {
    use super::*;

    fn layer(material: MaterialKind, t: f64) -> ShieldLayer {
        ShieldLayer {
            order: 0,
            material,
            thickness_g_cm2: t,
        }
    }

    /// Al (2) then Si (5), detector behind the Si: 6 g/cm² from the detector is
    /// 1 of Al and all 5 of Si; 3 g/cm² is Si only; 10 is the whole stack.
    #[test]
    fn takes_the_detector_side_of_the_stack() {
        let stack = [layer(MaterialKind::Al, 2.0), layer(MaterialKind::Si, 5.0)];
        let t = detector_side_tail(&stack, 6.0);
        assert_eq!(t.len(), 2);
        assert_eq!((t[0].material, t[0].order), (MaterialKind::Al, 1));
        assert!((t[0].thickness_g_cm2 - 1.0).abs() < 1e-12);
        assert_eq!((t[1].material, t[1].order), (MaterialKind::Si, 2));
        assert!((t[1].thickness_g_cm2 - 5.0).abs() < 1e-12);

        let t = detector_side_tail(&stack, 3.0);
        assert_eq!(t.len(), 1);
        assert_eq!(t[0].material, MaterialKind::Si);
        assert!((t[0].thickness_g_cm2 - 3.0).abs() < 1e-12);

        let t = detector_side_tail(&stack, 10.0);
        let total: f64 = t.iter().map(|l| l.thickness_g_cm2).sum();
        assert!((total - 7.0).abs() < 1e-12);
    }
}

/// Tracks dropped because their history hit `MAX_STEPS` with shield still to
/// cross (see `transport_history`). Counted for tests and diagnostics.
pub static STEP_CAP_TRUNCATIONS: std::sync::atomic::AtomicU64 =
    std::sync::atomic::AtomicU64::new(0);

fn warn_step_cap(max_steps: usize) {
    static ONCE: std::sync::Once = std::sync::Once::new();
    STEP_CAP_TRUNCATIONS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    ONCE.call_once(|| {
        eprintln!(
            "warning: a history reached MAX_STEPS={max_steps} inside the shield; \
             its in-flight particles are dropped, not scored. Raise MAX_STEPS if \
             this repeats (deep shields)."
        );
    });
}
