//! Workflow orchestration (Part 3).
//!
//! Dispatches the four run modes ([`WorkflowMode`]) — pure adjoint, the legacy
//! adjoint→surface→forward Workflow B, two-step surface coupling
//! (`surface_coupled`), and pure forward — wiring sources, the multigroup
//! tracking loop, and the detector bank together. Optionally records particle
//! tracks for debug/viewer output, distinguishing forward and adjoint passes.
//!
//! Normalisation, which differs by mode:
//! - pure forward: tallies are per source particle (flux 1/cm²/source, dose
//!   MeV/g/source); a spherical exterior source is converted to per unit
//!   incident fluence by the caller (× πR², see `spherical_forward_run`).
//! - pure adjoint: the score is `W† · J_g` folded at the environment, so it is
//!   absolute in the environment spectrum's own units.
//! - surface coupled: stage 1 measures the absolute inward current on the
//!   coupling surface; stage 2 launches every history with that whole current
//!   as its weight, so volume tallies are absolute in the environment's units
//!   (per day for AP9/AE9), and dose is converted to rad by
//!   [`normalise_dose_units`].

use std::time::Instant;

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;

use crate::io::HistorySamplingMode;

use super::config::TransportConfig;
pub use super::config::WorkflowMode;
use super::coupled::species_of_group;
use super::detector::{
    DetectorBank, DetectorType, SurfaceSource, SurfaceSourceStats, N_ANGLE_BINS,
};
use super::diagnostics::WeightDiagnostics;
use super::forward_source::{
    nonzero_groups_in_range, stratified_group_weight, stratified_history_count,
    GeometrySurfaceSource, PencilBeamSource, PlanarSurfaceSource, SphericalExteriorSource,
    WhiteBoundarySource,
};
use super::mgxs::CrossSections;
use super::particle::Particle;
use super::source::AdjointSource;
use super::source::SourceSpectrum;
use super::spherical_correction::SphericalExitCorrection;
use super::track::{track_particle_3d, TrackOptions, TrackPoint};
use super::{limits, ParticleType, TransportMode, XsDatabase};

use geometry::{DVec3, Geometry, SurfaceSampler};

/// Per-detector result extracted after a run.
#[derive(Debug, Clone)]
pub struct DetectorResult {
    pub detector_id: usize,
    pub detector_name: String,
    pub detector_type: DetectorType,
    /// Per energy group: track-length flux [1/cm²] of a volume detector, and
    /// for a surface detector the NUMBER of particles crossing it, both ways
    /// and not divided by its area.
    pub flux: Vec<f64>,
    pub flux_unc: Vec<f64>,
    /// `flux` summed over every energy group — the scalar total that pairs with
    /// `dose`. Kept as its own field because consumers that strip the 600-group
    /// `flux` array (the viewer job result does) would otherwise have no way to
    /// report a total flux at all.
    pub flux_total: f64,
    /// Standard error of `flux_total`, from each history's total over the
    /// groups. NOT the `flux_unc` added in quadrature: one history scores many
    /// groups. `dose_unc` is formed the same way.
    pub flux_total_unc: f64,
    pub dose: Option<f64>,
    pub dose_unc: Option<f64>,
    pub let_spectrum: Option<Vec<f64>>,
    /// Volumetric detectors only — the normalization `flux` and `dose` were
    /// divided by, and its Monte-Carlo uncertainty. Reported so a consumer can
    /// see whether a suspicious number is transport or a badly-resolved volume.
    pub region_volume_cm3: Option<f64>,
    pub region_mass_g: Option<f64>,
    pub region_volume_rel_err: Option<f64>,
}

/// The full result of a workflow run.
#[derive(Debug, Clone)]
pub struct WorkflowResult {
    pub mode: TransportMode,
    pub detector_results: Vec<DetectorResult>,
    pub weight_diag: WeightDiagnostics,
    pub cpu_time_s: f64,
    pub fom: f64,
    /// Pure-adjoint only: adjoint score summed by the birth coupled group (species ×
    /// energy). Σ over a species block / n_histories = that species' dose contribution;
    /// the array itself (÷ n_histories) is the per-group dose-contribution spectrum.
    pub adjoint_spectrum: Vec<f64>,
    /// Pure-adjoint only: variance of `adjoint_spectrum[g] / n_histories`, from
    /// the per-birth-group score moments. Groups are born independently
    /// (fixed-per-bin) or treated as such (population sampling, where the sum
    /// over groups slightly over-states the variance of the total), so the
    /// variance of any re-weighted fold Σ c_g·spectrum[g]/n is Σ c_g²·var[g].
    pub adjoint_spectrum_var: Vec<f64>,
    /// Surface-coupled only: what stage 2 was launched from.
    pub boundary_flux: Option<BoundaryFlux>,
    /// Caveats of the run that belong with its numbers (`tally.json` `warnings`).
    pub warnings: Vec<String>,
}

/// The inward current a surface-coupled run launched stage 2 from.
#[derive(Debug, Clone)]
pub struct BoundaryFlux {
    /// Particles entering through the surface, in the environment's units.
    pub current: f64,
    /// Relative standard error of `current`, which the detector errors include;
    /// `None` when it was read from a file that does not hold it.
    pub rel_err: Option<f64>,
    /// Read from a cached file rather than collected by this run.
    pub reused: bool,
}

/// A recorded particle track for debug/viewer output.
#[derive(Debug, Clone)]
pub struct RecordedTrack {
    pub points: Vec<TrackPoint>,
    pub particle_type: ParticleType,
    pub adjoint_detector_id: Option<usize>,
}

/// Per-thread mutable accumulators for a parallel batch of pure-adjoint histories,
/// merged back into the runner when the batch completes.
struct AdjointWorker {
    detectors: DetectorBank,
    hi_detectors: DetectorBank,
    adjoint_spectrum: Vec<f64>,
    /// Σ score² and birth count per birth group (variance of the spectrum).
    adjoint_spectrum_sq: Vec<f64>,
    adjoint_births: Vec<u64>,
    diag: WeightDiagnostics,
    secondaries_dropped: u64,
    born_outside_geometry: u64,
    max_stack_depth: usize,
    /// Reusable per-history particle stack (avoids a fresh Vec per history).
    history_stack: Vec<Particle>,
}

impl AdjointWorker {
    /// Add another adjoint worker's scores to this one's.
    fn absorb(&mut self, w: &Self) {
        self.detectors.merge_history_stats(&w.detectors);
        self.hi_detectors.merge_history_stats(&w.hi_detectors);
        for (s, o) in self.adjoint_spectrum.iter_mut().zip(&w.adjoint_spectrum) {
            *s += o;
        }
        let sq = self.adjoint_spectrum_sq.iter_mut();
        for (s, o) in sq.zip(&w.adjoint_spectrum_sq) {
            *s += o;
        }
        for (s, o) in self.adjoint_births.iter_mut().zip(&w.adjoint_births) {
            *s += o;
        }
        self.secondaries_dropped += w.secondaries_dropped;
        self.born_outside_geometry += w.born_outside_geometry;
        self.max_stack_depth = self.max_stack_depth.max(w.max_stack_depth);
        self.diag.merge(&w.diag);
    }
}

/// Most batches an adjoint pass is cut into, and the fewest births in one.
///
/// Births are ordered by energy group and their cost varies by orders of
/// magnitude, so one batch per thread left most threads idle behind the
/// slowest. Each batch has its own random stream, and their number depends
/// only on the births: any `--jobs` above 1 gives the same answer.
const ADJOINT_BATCHES: usize = 1024;
const ADJOINT_MIN_BATCH: usize = 8;

fn adjoint_chunk_len(births: usize) -> usize {
    births.div_ceil(ADJOINT_BATCHES).max(ADJOINT_MIN_BATCH)
}

/// Orchestrates a configured run.
pub struct WorkflowRunner {
    pub config: TransportConfig,
    pub geometry: Geometry,
    /// Macroscopic cross sections (multigroup in production, analytic in tests).
    pub xs: Box<dyn CrossSections>,
    /// Optional stopping-power tables driving volumetric dose/LET.
    pub stopping: Option<XsDatabase>,
    pub detectors: DetectorBank,
    /// Per-history track options.
    pub track_opts: TrackOptions,
    /// Cap on the number of recorded tracks (debug output stays bounded).
    pub max_recorded_tracks: usize,
    /// Two-stage (pilot + Neyman) birth allocation for a Population-mode pure
    /// adjoint run. Off by default; `SRTC_ADJ_ADAPTIVE=1` / `=0` overrides
    /// either way. A caller turns it on for a pass whose score is carried by a
    /// small, response-unlikely set of birth groups (the wall-electron photon
    /// pass: most Si electron-response births are keV electrons that never
    /// convert). Unbiased: stage 2 draws from 0.9·optimal + 0.1·response, the
    /// pilot is discarded and each birth carries response/q.
    pub adaptive_population: bool,
    /// When set, record the first `n` primary histories **in full** — the primary
    /// plus every secondary it spawns — instead of filling a per-species quota.
    /// This is what a forward run wants: "show me the first N primaries and their
    /// cascades". Adjoint runs leave it `None` and keep the per-species budget,
    /// because adjoint births legitimately span all four coupled blocks and a
    /// history-ordered cap would show only the electron block.
    pub trace_full_histories: Option<usize>,
    /// Primary histories recorded so far under `trace_full_histories`.
    traced_histories: usize,
    /// Collected tracks when recording is enabled.
    pub recorded_tracks: Vec<RecordedTrack>,
    /// Forward source spectrum for adjoint scoring at the physical source.
    pub source_spectrum: Option<SourceSpectrum>,
    /// Particle species for this run (proton, electron, …).
    pub particle_type: ParticleType,
    /// When set, adjoint primaries are sampled in the hemisphere toward this vector.
    pub adjoint_direction_toward: Option<DVec3>,
    /// Spherical 4π inner-shell correction (electrons/photons at shield → detector).
    pub exit_correction: Option<SphericalExitCorrection>,
    /// Void region for white-boundary forward primaries (`pure_forward` workflow).
    pub forward_source_region: Option<usize>,
    /// When set, launch forward primaries on this exterior sphere (inward hemisphere).
    pub forward_exterior_radius: Option<f64>,
    /// Centre of that sphere (the origin by default).
    pub forward_exterior_center: DVec3,
    /// Monodirectional pencil beam for normalization / conservation tests.
    pub forward_pencil_beam: Option<PencilBeamSource>,
    /// Isotropic 4π point source at a fixed location (sphere center benchmarks).
    pub forward_isotropic_point: Option<super::forward_source::IsotropicPointSource>,
    /// Planar cosine / isotropic hemisphere source for angular distribution tests.
    pub forward_planar_source: Option<PlanarSurfaceSource>,
    /// Emission from a surface that exists in the geometry (`kind = "surface"`).
    pub forward_surface_source: Option<GeometrySurfaceSource>,
    /// Optional cap on pending secondaries per history (default: unlimited).
    pub max_secondary_stack: usize,
    /// Peak secondary stack depth seen in the current/last run.
    pub secondary_stack_max_depth: usize,
    /// Secondaries skipped in the current/last run (below 1 keV and/or explicit stack cap).
    pub secondaries_dropped: u64,
    /// Particles born at a point no region claims, in the current/last run. They
    /// are killed before their first step, so a run whose SOURCE sits outside the
    /// geometry scores nothing at all — reported in `finish` rather than left as
    /// a silent zero.
    pub born_outside_geometry: u64,
    /// Optional directory for periodic HDF5 tally snapshots mid-run.
    pub tally_checkpoint_dir: Option<std::path::PathBuf>,
    /// Write a tally checkpoint every N histories when `tally_checkpoint_dir` is set.
    pub tally_checkpoint_interval: usize,
    /// Inclusive `[lo, hi)` multigroup range for stratified forward source sampling.
    pub source_group_range: Option<(usize, usize)>,
    /// Separate detector bank for secondaries spawned from heavy-ion primaries.
    pub hi_secondary_detectors: DetectorBank,
    /// When true, HI-lineage histories score into [`Self::hi_secondary_detectors`].
    pub separate_hi_secondary_tally: bool,
    /// Pure-adjoint accumulator: adjoint score by birth group (length `n_groups`).
    pub adjoint_spectrum: Vec<f64>,
    /// Σ score² and birth count per birth group, and whether the births were
    /// stratified by group (fixed-per-bin) rather than sampled (population).
    adjoint_spectrum_sq: Vec<f64>,
    adjoint_births: Vec<u64>,
    adjoint_stratified: bool,
    /// Worker threads for the pure-adjoint history loop (1 = sequential).
    pub n_jobs: usize,
    /// Reusable per-history particle stack for the sequential path.
    history_stack: Vec<Particle>,
    /// See [`WorkflowResult::boundary_flux`] and [`WorkflowResult::warnings`].
    boundary_flux: Option<BoundaryFlux>,
    warnings: Vec<String>,
}

impl WorkflowRunner {
    pub fn new(
        config: TransportConfig,
        geometry: Geometry,
        xs: Box<dyn CrossSections>,
        stopping: Option<XsDatabase>,
        detectors: DetectorBank,
    ) -> Self {
        let hi_secondary_detectors = detectors.clone();
        let n_groups = xs.n_groups();
        Self {
            config,
            geometry,
            xs,
            stopping,
            detectors,
            track_opts: TrackOptions {
                // Forward electron δ-ray production gate. Off by default;
                // SRTC_ELECTRON_DELTA=1 enables it for A/B validation without a
                // recompile of every harness call site.
                electron_delta_rays: env_flag("SRTC_ELECTRON_DELTA", false),
                disable_electron_csd: env_flag("SRTC_DISABLE_E_CSD", false),
                // Exact transpose of the forward electron CSD energy map. Correct but
                // insufficient (not the dominant reciprocity break) — default OFF, opt IN
                // with SRTC_E_CSD_EXACT_ADJ=1 for the eventual full CSD transpose work.
                electron_csd_exact_adjoint: env_flag("SRTC_E_CSD_EXACT_ADJ", false),
                electron_chms: super::track::electron_chms_enabled(),
                // Proton forward-peaking (#2b) + continuous dE/dx (#2): ON by default
                // (validated vs Geant4). Opt out with SRTC_P_CHMS=0 / SRTC_P_CSD=0.
                proton_chms: env_flag("SRTC_P_CHMS", true),
                proton_csd: env_flag("SRTC_P_CSD", true),
                ..Default::default()
            },
            max_recorded_tracks: 0,
            adaptive_population: false,
            trace_full_histories: None,
            traced_histories: 0,
            recorded_tracks: Vec::new(),
            source_spectrum: None,
            particle_type: ParticleType::Photon,
            adjoint_direction_toward: None,
            exit_correction: None,
            forward_source_region: None,
            forward_exterior_radius: None,
            forward_exterior_center: DVec3::ZERO,
            forward_pencil_beam: None,
            forward_isotropic_point: None,
            forward_planar_source: None,
            forward_surface_source: None,
            max_secondary_stack: limits::DEFAULT_MAX_SECONDARY_STACK,
            secondary_stack_max_depth: 0,
            secondaries_dropped: 0,
            born_outside_geometry: 0,
            tally_checkpoint_dir: None,
            tally_checkpoint_interval: 0,
            source_group_range: None,
            hi_secondary_detectors,
            separate_hi_secondary_tally: true,
            adjoint_spectrum: vec![0.0; n_groups],
            adjoint_spectrum_sq: vec![0.0; n_groups],
            adjoint_births: vec![0; n_groups],
            adjoint_stratified: false,
            n_jobs: 1,
            history_stack: Vec::new(),
            boundary_flux: None,
            warnings: Vec::new(),
        }
    }

    /// Print a surface-coupling warning and keep it with the result.
    fn warn_coupled(&mut self, text: String) {
        eprintln!("[surface-coupled] warning: {text}");
        self.warnings.push(text);
    }

    fn reset_memory_counters(&mut self) {
        self.secondary_stack_max_depth = 0;
        self.secondaries_dropped = 0;
        self.born_outside_geometry = 0;
        self.boundary_flux = None;
        self.warnings.clear();
    }

    /// Enable track recording for debug/viewer output.
    pub fn enable_tracking(&mut self, max_tracks: usize, max_points_per_track: usize) {
        self.track_opts.record_tracks = true;
        self.track_opts.max_track_points = max_points_per_track;
        self.max_recorded_tracks = max_tracks;
    }

    /// Trace the first `n` primary histories in full (primary + whole secondary
    /// cascade). `max_recorded_tracks` stays in force as a memory backstop.
    pub fn trace_first_histories(&mut self, n: usize) {
        self.trace_full_histories = Some(n);
    }

    /// Whether any track recording is still possible (parallel-path gate).
    fn recording(&self) -> bool {
        self.track_opts.record_tracks && self.recorded_tracks.len() < self.max_recorded_tracks
    }

    /// Whether more tracks may still be recorded for `species`.
    ///
    /// The cap is budgeted PER SPECIES (max/4): adjoint births run in group
    /// order (e → γ → p → n), so a purely global cap fills with the early
    /// blocks and starves protons/neutrons — the viewer then shows no
    /// neutron tracks at all even though neutron transport is live.
    fn recording_for(&self, species: super::ParticleType) -> bool {
        if !self.track_opts.record_tracks || self.recorded_tracks.len() >= self.max_recorded_tracks
        {
            return false;
        }
        let budget = (self.max_recorded_tracks / 4).max(1);
        self.recorded_tracks
            .iter()
            .filter(|t| t.particle_type == species)
            .count()
            < budget
    }

    /// Claim the history about to run for full-cascade tracing.
    ///
    /// Returns true for the first `trace_full_histories` primaries only; once a
    /// history is claimed, every particle in it — primary and secondaries alike —
    /// is recorded, so the viewer shows complete cascades rather than a
    /// species-quota sample truncated mid-history.
    fn claim_history_trace(&mut self) -> bool {
        let Some(limit) = self.trace_full_histories else {
            return false;
        };
        if !self.track_opts.record_tracks
            || self.traced_histories >= limit
            || self.recorded_tracks.len() >= self.max_recorded_tracks
        {
            return false;
        }
        self.traced_histories += 1;
        true
    }

    /// Track one primary history and return its adjoint/forward score contribution.
    pub fn run_single_history(
        &mut self,
        particle: super::particle::Particle,
        rng: &mut impl Rng,
    ) -> f64 {
        let mut diag = WeightDiagnostics::new();
        self.run_history(particle, rng, &mut diag)
    }

    /// Track one history (and any coupled secondaries), recording the primary
    /// track when debug output is enabled.
    fn run_history(
        &mut self,
        particle: Particle,
        rng: &mut impl Rng,
        diag: &mut WeightDiagnostics,
    ) -> f64 {
        self.detectors.begin_history();
        if self.separate_hi_secondary_tally {
            self.hi_secondary_detectors.begin_history();
        }
        // Forward runs trace whole histories: the decision is made once, here, so
        // every particle below belongs to the same cascade. Adjoint runs leave
        // `trace_full_histories` unset and fall back to the per-species budget.
        let trace_whole_history = self.claim_history_trace();
        // Reuse the runner's stack allocation across histories (drained empty
        // by the loop below).
        let mut stack = std::mem::take(&mut self.history_stack);
        stack.push(particle);
        let mut total_score = 0.0;
        while let Some(mut p) = stack.pop() {
            self.secondary_stack_max_depth = self.secondary_stack_max_depth.max(stack.len() + 1);
            // Record the primary *and* its secondaries (until the global track cap) so
            // debug track output shows the full cascade — a proton/electron adjoint that
            // spawns a bremsstrahlung photon, a photon that spawns a knock-on electron,
            // etc. Each is recorded under its own species (`track_species` is only set on
            // the primary, so secondaries keep their true `particle_type`).
            // Label the recorded track by birth block (adjoint) when set; transport is
            // unaffected — `track_species` is display-only.
            let ptype = p.track_species.unwrap_or(p.particle_type);
            let record = if self.trace_full_histories.is_some() {
                trace_whole_history && self.recorded_tracks.len() < self.max_recorded_tracks
            } else {
                self.recording_for(ptype)
            };
            let mut opts = self.track_opts;
            opts.record_tracks = record;
            let adj = p.adjoint_detector_id;
            let stopping = self.stopping.as_ref();
            let hi_lineage = p.hi_lineage;
            let detectors = if hi_lineage && self.separate_hi_secondary_tally {
                &mut self.hi_secondary_detectors
            } else {
                &mut self.detectors
            };
            let res = track_particle_3d(
                &mut p,
                &self.geometry,
                self.xs.as_ref(),
                stopping,
                &self.config.weight,
                detectors,
                self.source_spectrum.as_ref(),
                self.exit_correction.as_ref(),
                &opts,
                rng,
            );
            total_score += res.score;
            if res.born_outside_geometry {
                self.born_outside_geometry += 1;
            }
            for _ in 0..res.n_vr_roulette_kills {
                diag.record_roulette_kill();
            }
            for _ in 0..res.n_vr_splits {
                diag.record_split();
            }
            for sec in res.secondaries {
                if !limits::secondary_is_trackable(&sec) {
                    self.secondaries_dropped += 1;
                    continue;
                }
                if limits::secondary_cap_reached(stack.len(), self.max_secondary_stack) {
                    self.secondaries_dropped += 1;
                    continue;
                }
                stack.push(sec);
            }
            if record && !res.waypoints.is_empty() {
                self.recorded_tracks.push(RecordedTrack {
                    points: res.waypoints,
                    particle_type: ptype,
                    adjoint_detector_id: adj,
                });
            }
        }
        self.history_stack = stack; // drained empty; keep the allocation
        for (det_id, score) in self.detectors.finish_history() {
            diag.detector_mut(det_id).record(score);
        }
        if self.separate_hi_secondary_tally {
            let _ = self.hi_secondary_detectors.finish_history();
        }
        total_score
    }

    /// Diagnostic (SRTC_ADJ_SPECTRUM_DUMP=<path>): per-birth-group score sums,
    /// birth counts, and the spectrum-vs-diag sum consistency — for localizing
    /// sequential-vs-parallel estimator differences.
    fn dump_adjoint_spectrum_with_diag(
        spectrum: &[f64],
        births: &[usize],
        label: &str,
        diag_score_sum: f64,
    ) {
        let Ok(path) = std::env::var("SRTC_ADJ_SPECTRUM_DUMP") else {
            return;
        };
        let spec_sum: f64 = spectrum.iter().sum();
        eprintln!(
            "[dump {label}] spectrum_sum = {spec_sum:e} · diag_score_sum = {diag_score_sum:e} · ratio {:.4}",
            diag_score_sum / spec_sum
        );
        let mut counts = vec![0u32; spectrum.len()];
        for &g in births {
            if let Some(c) = counts.get_mut(g) {
                *c += 1;
            }
        }
        let mut out = format!("# {label}\ngroup,count,score_sum\n");
        for (g, (&s, &c)) in spectrum.iter().zip(counts.iter()).enumerate() {
            if c > 0 || s != 0.0 {
                out.push_str(&format!("{g},{c},{s:e}\n"));
            }
        }
        // Append (the reference sweep makes several runner calls per test).
        use std::io::Write as _;
        if let Ok(mut f) = std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(path)
        {
            let _ = f.write_all(out.as_bytes());
        }
    }

    /// Fresh per-thread accumulators for a parallel batch of pure-adjoint histories.
    fn new_adjoint_worker(&self) -> AdjointWorker {
        AdjointWorker {
            detectors: self.detectors.clone(),
            hi_detectors: self.hi_secondary_detectors.clone(),
            adjoint_spectrum: vec![0.0; self.adjoint_spectrum.len()],
            adjoint_spectrum_sq: vec![0.0; self.adjoint_spectrum.len()],
            adjoint_births: vec![0; self.adjoint_spectrum.len()],
            diag: WeightDiagnostics::new(),
            secondaries_dropped: 0,
            born_outside_geometry: 0,
            max_stack_depth: 0,
            history_stack: Vec::new(),
        }
    }

    /// Fold a finished worker's tallies back into the runner (and `diag`).
    fn merge_adjoint_worker(&mut self, w: AdjointWorker, diag: &mut WeightDiagnostics) {
        self.detectors.merge_history_stats(&w.detectors);
        if self.separate_hi_secondary_tally {
            self.hi_secondary_detectors
                .merge_history_stats(&w.hi_detectors);
        }
        for (s, o) in self
            .adjoint_spectrum
            .iter_mut()
            .zip(w.adjoint_spectrum.iter())
        {
            *s += o;
        }
        for (s, o) in self
            .adjoint_spectrum_sq
            .iter_mut()
            .zip(w.adjoint_spectrum_sq.iter())
        {
            *s += o;
        }
        for (s, o) in self.adjoint_births.iter_mut().zip(w.adjoint_births.iter()) {
            *s += o;
        }
        self.secondaries_dropped += w.secondaries_dropped;
        self.born_outside_geometry += w.born_outside_geometry;
        self.secondary_stack_max_depth = self.secondary_stack_max_depth.max(w.max_stack_depth);
        diag.merge(&w.diag);
    }

    /// Worker-based copy of [`Self::run_history`]: read-only `&self`, writes into `w`, and
    /// never records tracks (the parallel path is for dose/spectrum, not track debugging).
    fn run_history_worker(
        &self,
        particle: Particle,
        rng: &mut impl Rng,
        w: &mut AdjointWorker,
    ) -> f64 {
        w.detectors.begin_history();
        if self.separate_hi_secondary_tally {
            w.hi_detectors.begin_history();
        }
        // Reuse the worker's stack allocation across histories (it is empty
        // when a history ends — the loop drains it).
        let mut stack = std::mem::take(&mut w.history_stack);
        // Diagnostic (`SRTC_ADJ_LINEAGE_TRACE=<score>`): carry each particle's
        // ancestry (species, birth energy, birth weight) beside the stack and
        // print it for every particle whose own score exceeds the threshold —
        // the instrument that located the heavy-tailed adjoint e↔γ weights.
        let trace = lineage_trace_threshold();
        let mut lineages: Vec<Vec<(ParticleType, f64, f64)>> = Vec::new();
        if trace.is_some() {
            lineages.push(vec![(
                particle.particle_type,
                particle.energy,
                particle.weight,
            )]);
        }
        stack.push(particle);
        let mut total_score = 0.0;
        let mut opts = self.track_opts;
        opts.record_tracks = false;
        while let Some(mut p) = stack.pop() {
            let lineage = if trace.is_some() {
                lineages.pop().unwrap_or_default()
            } else {
                Vec::new()
            };
            w.max_stack_depth = w.max_stack_depth.max(stack.len() + 1);
            let hi_lineage = p.hi_lineage;
            let detectors = if hi_lineage && self.separate_hi_secondary_tally {
                &mut w.hi_detectors
            } else {
                &mut w.detectors
            };
            let res = track_particle_3d(
                &mut p,
                &self.geometry,
                self.xs.as_ref(),
                self.stopping.as_ref(),
                &self.config.weight,
                detectors,
                self.source_spectrum.as_ref(),
                self.exit_correction.as_ref(),
                &opts,
                rng,
            );
            total_score += res.score;
            if let Some(th) = trace {
                if res.score.abs() > th {
                    let chain: Vec<String> = lineage
                        .iter()
                        .map(|(t, e, wt)| format!("{t:?}@{e:.3}MeV w={wt:.3e}"))
                        .collect();
                    eprintln!(
                        "[lineage] score {:.4e} by {:?} (E_end {:.3} MeV, w_end {:.3e}): {}",
                        res.score,
                        p.particle_type,
                        p.energy,
                        p.weight,
                        chain.join(" -> ")
                    );
                }
            }
            if res.born_outside_geometry {
                w.born_outside_geometry += 1;
            }
            for _ in 0..res.n_vr_roulette_kills {
                w.diag.record_roulette_kill();
            }
            for _ in 0..res.n_vr_splits {
                w.diag.record_split();
            }
            for sec in res.secondaries {
                if !limits::secondary_is_trackable(&sec)
                    || limits::secondary_cap_reached(stack.len(), self.max_secondary_stack)
                {
                    w.secondaries_dropped += 1;
                    continue;
                }
                if trace.is_some() {
                    let mut l = lineage.clone();
                    l.push((sec.particle_type, sec.energy, sec.weight));
                    lineages.push(l);
                }
                stack.push(sec);
            }
        }
        w.history_stack = stack; // drained empty; keep the allocation
        for (det_id, score) in w.detectors.finish_history() {
            w.diag.detector_mut(det_id).record(score);
        }
        if self.separate_hi_secondary_tally {
            let _ = w.hi_detectors.finish_history();
        }
        total_score
    }

    /// Run `births` (group ids, each already weighted by the response) across `n_jobs`
    /// rayon workers, folding their tallies + adjoint-score-by-group back into the runner.
    /// Returns the total number of histories run.
    fn run_adjoint_births_parallel(
        &mut self,
        births: &[usize],
        response: &[f64],
        n_hpg: usize,
        base_diag: &mut WeightDiagnostics,
        rng: &mut impl Rng,
    ) {
        let chunk = adjoint_chunk_len(births.len());
        // Deterministic per-chunk seeds derived from the caller's rng.
        let seeds: Vec<u64> = (0..births.len().div_ceil(chunk))
            .map(|_| rng.gen())
            .collect();
        let source = self.point_adjoint_source();
        // Shared progress: chunks start in (group) order, so a global count
        // of completed births maps to the current group (÷ n_hpg) for the status bar.
        let total = births.len();
        let ng = total.checked_div(n_hpg).unwrap_or(total);
        let done = std::sync::atomic::AtomicUsize::new(0);
        let mut sum = self.new_adjoint_worker();
        crate::parallel::run_in_order(
            seeds.len(),
            self.n_jobs,
            |i| {
                let mut wr = ChaCha8Rng::seed_from_u64(seeds[i]);
                let mut w = self.new_adjoint_worker();
                for &g in births.chunks(chunk).nth(i).unwrap_or(&[]) {
                    let wgt = response.get(g).copied().unwrap_or(1.0);
                    // Birth each group as ITS OWN species, exactly like the
                    // sequential path — before this fix the parallel path birthed
                    // every response group as `particle_type`, so e.g. the
                    // neutron block of a proton response was transported as
                    // protons (audit finding: 4.4σ dose shift vs sequential).
                    let birth_ptype = self.adjoint_ptype(g);
                    let mut p = source.sample_particle(
                        g,
                        &self.config.weight,
                        &self.geometry,
                        self.xs.as_ref(),
                        birth_ptype,
                        self.adjoint_direction_toward,
                        &mut wr,
                    );
                    p.track_species = Some(birth_ptype);
                    p.weight = wgt;
                    p.weight_birth = wgt;
                    w.diag.record_weight(p.weight);
                    let s = self.run_history_worker(p, &mut wr, &mut w);
                    w.diag.record_adjoint_score(s);
                    if let Some(slot) = w.adjoint_spectrum.get_mut(g) {
                        *slot += s;
                        w.adjoint_spectrum_sq[g] += s * s;
                        w.adjoint_births[g] += 1;
                    }
                    let d = done.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1;
                    if n_hpg > 0 && d.is_multiple_of(n_hpg) {
                        adjoint_group_progress(d / n_hpg, ng, self.adjoint_ptype(g), total, d);
                    }
                }
                w
            },
            |w| sum.absorb(&w),
        );
        self.merge_adjoint_worker(sum, base_diag);
    }

    /// Pilot pass for the E3 adaptive allocator: runs `n_pilot` histories per
    /// group into THROWAWAY workers (nothing merged into the runner) and
    /// returns per-group (score sum, score sq-sum). Scores carry the plain
    /// response weight — they are used only to estimate per-group σ.
    fn adjoint_pilot_moments(
        &self,
        births: &[usize],
        weights: &[f64],
        rng: &mut impl Rng,
    ) -> (Vec<f64>, Vec<f64>, Vec<u32>) {
        let chunk = adjoint_chunk_len(births.len());
        let seeds: Vec<u64> = (0..births.len().div_ceil(chunk))
            .map(|_| rng.gen())
            .collect();
        let source = self.point_adjoint_source();
        let ng = self.adjoint_spectrum.len();
        let mut sums = vec![0.0; ng];
        let mut sqs = vec![0.0; ng];
        let mut cnts = vec![0u32; ng];
        crate::parallel::run_in_order(
            seeds.len(),
            self.n_jobs,
            |i| {
                let mut wr = ChaCha8Rng::seed_from_u64(seeds[i]);
                let mut w = self.new_adjoint_worker();
                let mut sums = vec![0.0; ng];
                let mut sqs = vec![0.0; ng];
                let mut cnts = vec![0u32; ng];
                for &g in births.chunks(chunk).nth(i).unwrap_or(&[]) {
                    let wgt = weights.get(g).copied().unwrap_or(1.0);
                    let birth_ptype = self.adjoint_ptype(g);
                    let mut p = source.sample_particle(
                        g,
                        &self.config.weight,
                        &self.geometry,
                        self.xs.as_ref(),
                        birth_ptype,
                        self.adjoint_direction_toward,
                        &mut wr,
                    );
                    p.weight = wgt;
                    p.weight_birth = wgt;
                    let s = self.run_history_worker(p, &mut wr, &mut w);
                    sums[g] += s;
                    sqs[g] += s * s;
                    cnts[g] += 1;
                }
                (sums, sqs, cnts)
            },
            |(a, b, c): (Vec<f64>, Vec<f64>, Vec<u32>)| {
                for i in 0..ng {
                    sums[i] += a[i];
                    sqs[i] += b[i];
                    cnts[i] += c[i];
                }
            },
        );
        (sums, sqs, cnts)
    }

    /// E3 (docs/EFFICIENCY_CAMPAIGN.md): two-stage Neyman allocation for the
    /// fixed-per-bin adjoint. A pilot (n/5 per group, discarded from the
    /// estimate) measures per-group score σ; the remaining budget is allocated
    /// ∝ max(σ_g, 0.2·σ̄₊) with ≥1 history per group, and each stage-2 birth
    /// carries weight response[g]·(n_hpg/n_g) so every downstream tally
    /// normalizes exactly as the uniform scheme (unbiased by construction).
    /// `SRTC_ADJ_ADAPTIVE=0` restores uniform allocation.
    fn adaptive_group_counts(
        nonzero: &[usize],
        sums: &[f64],
        sqs: &[f64],
        n_pilot: usize,
        budget: usize,
    ) -> Vec<usize> {
        let np = n_pilot as f64;
        let sigmas: Vec<f64> = nonzero
            .iter()
            .map(|&g| {
                let mean = sums[g] / np;
                ((sqs[g] / np - mean * mean).max(0.0)).sqrt()
            })
            .collect();
        let pos: Vec<f64> = sigmas.iter().copied().filter(|&x| x > 0.0).collect();
        if pos.is_empty() {
            // No signal anywhere in the pilot — fall back to uniform.
            let per = (budget / nonzero.len().max(1)).max(1);
            return vec![per; nonzero.len()];
        }
        let floor = 0.2 * pos.iter().sum::<f64>() / pos.len() as f64;
        let weights: Vec<f64> = sigmas.iter().map(|&x| x.max(floor)).collect();
        let wsum: f64 = weights.iter().sum();
        // Largest-remainder rounding with a hard minimum of 1 per group.
        let mut counts: Vec<usize> = weights
            .iter()
            .map(|w| ((w / wsum) * budget as f64).floor().max(1.0) as usize)
            .collect();
        let mut used: usize = counts.iter().sum();
        let mut order: Vec<usize> = (0..counts.len()).collect();
        order.sort_by(|&a, &b| {
            let ra = (weights[a] / wsum) * budget as f64 - counts[a] as f64;
            let rb = (weights[b] / wsum) * budget as f64 - counts[b] as f64;
            rb.partial_cmp(&ra).unwrap_or(std::cmp::Ordering::Equal)
        });
        let mut i = 0;
        while used < budget && !order.is_empty() {
            counts[order[i % order.len()]] += 1;
            used += 1;
            i += 1;
        }
        counts
    }

    /// Species block (electron / photon / proton / neutron / alpha / ³He) that coupled group
    /// `group` belongs to — the species a history born in that group is
    /// transported as. Every birth site uses it (pure adjoint, Workflow B,
    /// both surface-coupled stages), so a response or boundary flux spanning
    /// several blocks births each group as its own species; with a
    /// single-species operator it simply returns that species. Also labels
    /// recorded tracks. Falls back to `particle_type` without multigroup block
    /// data.
    fn adjoint_ptype(&self, group: usize) -> ParticleType {
        self.xs
            .as_ref()
            .as_multigroup()
            .map(|mg| species_of_group(mg.matrices_ref(), group))
            .unwrap_or(self.particle_type)
    }

    /// Whether this run transports neutrons (always, without multigroup data).
    fn neutrons_live(&self) -> bool {
        self.xs
            .as_ref()
            .as_multigroup()
            .is_none_or(|mg| mg.neutrons_live())
    }

    /// Run the configured workflow.
    pub fn run(&mut self, rng: &mut impl Rng) -> WorkflowResult {
        match self.config.workflow.clone() {
            WorkflowMode::PureAdjoint => self.run_pure_adjoint(rng),
            WorkflowMode::AdjointSurfaceForward {
                surface_detector_id,
                volume_detector_id,
                surface_source_path,
                forward_per_adjoint,
            } => self.run_adjoint_surface_forward(
                surface_detector_id,
                volume_detector_id,
                surface_source_path,
                forward_per_adjoint,
                rng,
            ),
            WorkflowMode::SurfaceCoupled {
                surface_detector_id,
                volume_detector_id,
                surface_source_path,
                forward_per_adjoint,
                reuse_surface_source,
            } => self.run_surface_coupled(
                surface_detector_id,
                volume_detector_id,
                surface_source_path,
                forward_per_adjoint,
                reuse_surface_source,
                rng,
            ),
            WorkflowMode::PureForward => self.run_pure_forward(rng),
        }
    }

    /// Zero the birth response of every group that cannot reach the source
    /// (`MultigroupXs::adjoint_groups_reaching`): those histories score nothing
    /// with certainty, so dropping them changes no expectation and spends the
    /// histories where a score is possible. Under a 300 keV photon line most
    /// response-weighted births sat above the line (issue #25).
    /// `SRTC_ADJ_REACH_MASK=0` turns it off.
    fn mask_unreachable_births(&self, response: &mut [f64]) {
        if std::env::var("SRTC_ADJ_REACH_MASK").as_deref() == Ok("0") {
            return;
        }
        let (Some(src), Some(mg)) = (self.source_spectrum.as_ref(), self.xs.as_multigroup()) else {
            return;
        };
        // A volumetric photon source scores along the flight, not at arrival.
        if src.photon_volume_source.is_some() || src.current.len() != response.len() {
            return;
        }
        let targets: Vec<bool> = src.current.iter().map(|&j| j > 0.0).collect();
        if !targets.iter().any(|&t| t) {
            return;
        }
        let mut materials: Vec<usize> = self
            .geometry
            .regions
            .iter()
            .map(|r| r.material_id)
            .collect();
        materials.sort_unstable();
        materials.dedup();
        let reach = mg.adjoint_groups_reaching(&materials, &targets);
        let (mut kept, mut dropped) = (0usize, 0usize);
        for (r, ok) in response.iter_mut().zip(&reach) {
            if *r > 0.0 {
                if *ok {
                    kept += 1;
                } else {
                    *r = 0.0;
                    dropped += 1;
                }
            }
        }
        if dropped > 0 {
            println!(
                "[workflow] adjoint births: {dropped} of {} response groups cannot reach the source and are not born",
                kept + dropped
            );
        }
    }

    fn run_pure_adjoint(&mut self, rng: &mut impl Rng) -> WorkflowResult {
        let start = Instant::now();
        self.reset_memory_counters();
        let mut diag = WeightDiagnostics::new();

        let source = self.point_adjoint_source();
        let mut response = self.config.weight.detector_response.clone();
        self.mask_unreachable_births(&mut response);
        let n_hpg = self.config.n_histories;

        match self.config.source_sampling {
            HistorySamplingMode::FixedPerBin => {
                self.adjoint_stratified = true;
                let nonzero: Vec<usize> = response
                    .iter()
                    .enumerate()
                    .filter(|(_, &r)| r > 0.0)
                    .map(|(g, _)| g)
                    .collect();
                let total = nonzero.len() * n_hpg;
                // Parallelize across threads for the (track-free) dose/spectrum run; fall
                // back to the sequential loop when recording tracks or single-threaded.
                let parallel = self.n_jobs > 1 && !self.recording();
                println!(
                    "[workflow] pure adjoint (fixed-per-bin): {} groups × {} histories = {} ({} thread{})",
                    nonzero.len(),
                    n_hpg,
                    total,
                    if parallel { self.n_jobs } else { 1 },
                    if parallel && self.n_jobs > 1 { "s" } else { "" },
                );
                let adaptive = parallel
                    && n_hpg >= 10
                    && nonzero.len() >= 4
                    && std::env::var("SRTC_ADJ_ADAPTIVE")
                        .map(|v| v != "0")
                        .unwrap_or(true);
                if adaptive {
                    // E3 two-stage Neyman allocation (docs/EFFICIENCY_CAMPAIGN.md).
                    let n_pilot = (n_hpg / 5).max(2);
                    let pilot_births: Vec<usize> = nonzero
                        .iter()
                        .flat_map(|&g| std::iter::repeat_n(g, n_pilot))
                        .collect();
                    let (sums, sqs, _cnts) =
                        self.adjoint_pilot_moments(&pilot_births, &response, rng);
                    let budget = nonzero.len() * (n_hpg - n_pilot);
                    let counts =
                        Self::adaptive_group_counts(&nonzero, &sums, &sqs, n_pilot, budget);
                    // Each stage-2 birth carries response·(n_hpg/n_g): downstream
                    // sums normalize exactly like the uniform scheme.
                    let mut scaled = response.clone();
                    for (i, &g) in nonzero.iter().enumerate() {
                        scaled[g] = response[g] * n_hpg as f64 / counts[i].max(1) as f64;
                    }
                    let births: Vec<usize> = nonzero
                        .iter()
                        .zip(counts.iter())
                        .flat_map(|(&g, &c)| std::iter::repeat_n(g, c))
                        .collect();
                    println!(
                        "[workflow] adaptive allocation: pilot {} × {} groups, stage-2 {} histories (uniform would be {})",
                        n_pilot,
                        nonzero.len(),
                        births.len(),
                        nonzero.len() * n_hpg,
                    );
                    self.run_adjoint_births_parallel(&births, &scaled, n_hpg, &mut diag, rng);
                } else if parallel {
                    let births: Vec<usize> = nonzero
                        .iter()
                        .flat_map(|&g| std::iter::repeat_n(g, n_hpg))
                        .collect();
                    self.run_adjoint_births_parallel(&births, &response, n_hpg, &mut diag, rng);
                } else {
                    let ng = nonzero.len();
                    let mut idx = 0usize;
                    for (gi, &g) in nonzero.iter().enumerate() {
                        adjoint_group_progress(gi + 1, ng, self.adjoint_ptype(g), total, idx);
                        let w = response[g];
                        // Birth each group as ITS OWN species (== particle_type in the
                        // single-species path; correct per-group species for full_species,
                        // so the source fold gates by the right species and cross-species
                        // sources don't leak into the wrong dose block).
                        let birth_ptype = self.adjoint_ptype(g);
                        for _ in 0..n_hpg {
                            let mut p = source.sample_particle(
                                g,
                                &self.config.weight,
                                &self.geometry,
                                self.xs.as_ref(),
                                birth_ptype,
                                self.adjoint_direction_toward,
                                rng,
                            );
                            p.track_species = Some(birth_ptype);
                            p.weight = w;
                            p.weight_birth = w;
                            diag.record_weight(p.weight);
                            let s = self.run_history(p, rng, &mut diag);
                            diag.record_adjoint_score(s);
                            // Bin the score by birth group (species × energy at the detector):
                            // Σ over a species block / n_hpg = that species' dose contribution.
                            if let Some(slot) = self.adjoint_spectrum.get_mut(g) {
                                *slot += s;
                                self.adjoint_spectrum_sq[g] += s * s;
                                self.adjoint_births[g] += 1;
                            }
                            maybe_progress(idx, total, "adjoint");
                            maybe_tally_checkpoint(self, idx, total);
                            idx += 1;
                        }
                    }
                }
                diag.n_histories_run = n_hpg as u64;
            }
            HistorySamplingMode::Population => {
                // E3 (docs/EFFICIENCY_CAMPAIGN.md): the Population adjoint runs on
                // the parallel births machinery — groups sampled ∝ response from
                // the caller's RNG (deterministic), histories executed across
                // workers with the SAME per-history weight ΣR as the sequential
                // sampler (identical estimator; only worker RNG streams differ).
                //
                // ADAPTIVE importance sampling (pilot σ → Neyman mixture) is
                // implemented below but OPT-IN (`SRTC_ADJ_ADAPTIVE=1`): measured
                // NEGATIVE on the heavy-tailed deep-electron/proton workloads —
                // tiny-pilot second moments mis-rank the groups and the (R/q)
                // weights amplify the missed tails (FOM 588 → 75 on W3). See the
                // campaign doc's E3 results.
                // DEFAULT ON (root-caused 2026-07-16): the suspected worker-path
                // divergence dissolved under an 18-seed A/B (SEQ 0.572±0.009 vs
                // PAR 0.552±0.009 → 1.6σ) with exact internal consistency and
                // matching per-group means — the apparent 200-hist pin failures
                // were single draws of a heavy-tailed estimator whose dose is
                // carried by ~6 high-E birth groups. The one REAL defect found
                // en route (all births transported as the primary species) was
                // fixed in the E4 audit. `SRTC_ADJ_PARALLEL=0` restores the
                // sequential sampler (bit-compatible with the historical stream).
                let parallel_pop = self.n_jobs > 1
                    && !self.recording()
                    && n_hpg >= 50
                    && std::env::var("SRTC_ADJ_PARALLEL")
                        .map(|v| v != "0")
                        .unwrap_or(true);
                let adaptive = parallel_pop
                    && std::env::var("SRTC_ADJ_ADAPTIVE")
                        .map(|v| v == "1")
                        .unwrap_or(self.adaptive_population);
                if parallel_pop && !adaptive {
                    let r_sum: f64 = response.iter().map(|v| v.max(0.0)).sum();
                    if r_sum > 0.0 {
                        let births: Vec<usize> = (0..n_hpg)
                            .map(|_| sample_group_from_response(&response, rng))
                            .collect();
                        let weights = vec![r_sum; response.len()];
                        println!(
                            "[workflow] pure adjoint (parallel): {} histories ({} threads)",
                            n_hpg, self.n_jobs
                        );
                        self.run_adjoint_births_parallel(&births, &weights, 0, &mut diag, rng);
                        diag.n_histories_run = n_hpg as u64;
                        Self::dump_adjoint_spectrum_with_diag(
                            &self.adjoint_spectrum,
                            &births,
                            "parallel",
                            diag.adjoint_score_sum,
                        );
                        return self.finish(diag, start, TransportMode::Adjoint);
                    }
                }
                if adaptive {
                    let r_sum: f64 = response.iter().map(|v| v.max(0.0)).sum();
                    if r_sum > 0.0 {
                        let ngr = response.len();
                        let n_pilot = (n_hpg / 5).max(20);
                        let pilot_births: Vec<usize> = (0..n_pilot)
                            .map(|_| sample_group_from_response(&response, rng))
                            .collect();
                        let pilot_w = vec![r_sum; ngr];
                        let (sums, sqs, cnts) =
                            self.adjoint_pilot_moments(&pilot_births, &pilot_w, rng);
                        // q ∝ R_g·sqrt(E[s²|g])/w — the per-history scores already
                        // carry w=ΣR, so sqrt(m2_g) ∝ R-independent shape × ΣR;
                        // fold R_g in via the pilot's own visit distribution: the
                        // Neyman component uses sqrt(m2_g) weighted by q_resp.
                        let q_resp: Vec<f64> =
                            response.iter().map(|v| v.max(0.0) / r_sum).collect();
                        let mut q_opt: Vec<f64> = (0..ngr)
                            .map(|g| {
                                if cnts[g] == 0 {
                                    return 0.0;
                                }
                                let m2 = (sqs[g] / cnts[g] as f64).max(0.0);
                                q_resp[g] * m2.sqrt()
                            })
                            .collect();
                        let qo_sum: f64 = q_opt.iter().sum();
                        let n2 = n_hpg - n_pilot;
                        if qo_sum > 0.0 && n2 > 0 {
                            for q in q_opt.iter_mut() {
                                *q /= qo_sum;
                            }
                            let q: Vec<f64> =
                                (0..ngr).map(|g| 0.9 * q_opt[g] + 0.1 * q_resp[g]).collect();
                            // Stage-2 births sampled from q (sequential draws keep
                            // the caller's RNG stream deterministic).
                            let births: Vec<usize> = (0..n2)
                                .map(|_| sample_group_from_response(&q, rng))
                                .collect();
                            let scale = n_hpg as f64 / n2 as f64;
                            let weights: Vec<f64> = (0..ngr)
                                .map(|g| {
                                    if q[g] > 0.0 {
                                        (response[g].max(0.0) / q[g]) * scale
                                    } else {
                                        0.0
                                    }
                                })
                                .collect();
                            println!(
                                "[workflow] pure adjoint (adaptive IS): pilot {n_pilot} + stage-2 {n2} histories"
                            );
                            self.run_adjoint_births_parallel(&births, &weights, 0, &mut diag, rng);
                            let _ = sums;
                            diag.n_histories_run = n_hpg as u64;
                            return self.finish(diag, start, TransportMode::Adjoint);
                        }
                        // Degenerate pilot (no scores anywhere): fall through to
                        // the sequential sampler with the full budget.
                    }
                }
                println!("[workflow] pure adjoint: {} histories", n_hpg);
                let mut birth_log: Vec<usize> = Vec::new();
                for i in 0..n_hpg {
                    let group = sample_group_from_response(&response, rng);
                    birth_log.push(group);
                    // Birth as the group's own species (see FixedPerBin note above).
                    let birth_ptype = self.adjoint_ptype(group);
                    let mut p = source.sample_particle(
                        group,
                        &self.config.weight,
                        &self.geometry,
                        self.xs.as_ref(),
                        birth_ptype,
                        self.adjoint_direction_toward,
                        rng,
                    );
                    p.track_species = Some(birth_ptype);
                    // Importance sampling over energy groups: p(g) ∝ R(g), w₀ = Σ R.
                    if !response.is_empty() {
                        let r_sum: f64 = response.iter().map(|v| v.max(0.0)).sum();
                        if r_sum > 0.0 {
                            p.weight = r_sum;
                            p.weight_birth = p.weight;
                        }
                    }
                    diag.record_weight(p.weight);
                    let s = self.run_history(p, rng, &mut diag);
                    diag.record_adjoint_score(s);
                    if let Some(slot) = self.adjoint_spectrum.get_mut(group) {
                        *slot += s;
                        self.adjoint_spectrum_sq[group] += s * s;
                        self.adjoint_births[group] += 1;
                    }
                    maybe_progress(i, n_hpg, "adjoint");
                    maybe_tally_checkpoint(self, i, n_hpg);
                }
                diag.n_histories_run = n_hpg as u64;
                Self::dump_adjoint_spectrum_with_diag(
                    &self.adjoint_spectrum,
                    &birth_log,
                    "sequential",
                    diag.adjoint_score_sum,
                );
            }
        }

        self.finish(diag, start, TransportMode::Adjoint)
    }

    fn run_adjoint_surface_forward(
        &mut self,
        surface_detector_id: usize,
        volume_detector_id: usize,
        surface_source_path: std::path::PathBuf,
        forward_per_adjoint: usize,
        rng: &mut impl Rng,
    ) -> WorkflowResult {
        let start = Instant::now();
        self.reset_memory_counters();
        let mut diag = WeightDiagnostics::new();

        // --- Step 1: adjoint pass to the surface detector ---
        println!(
            "[workflow B] Step 1: adjoint transport to surface detector {surface_detector_id}"
        );
        let source = self.point_adjoint_source();
        for i in 0..self.config.n_histories {
            let group = sample_group_from_response(&self.config.weight.detector_response, rng);
            // Birth species from the GROUP's block, not the run's primary — a
            // response spanning multiple blocks (e.g. proton + neutron kerma)
            // must birth each group as its own species. Mirrors the parallel
            // path (the audited 4.4σ all-groups-as-primary bug).
            let birth_species = self.adjoint_ptype(group);
            let mut p = source.sample_particle(
                group,
                &self.config.weight,
                &self.geometry,
                self.xs.as_ref(),
                birth_species,
                self.adjoint_direction_toward,
                rng,
            );
            p.track_species = Some(birth_species);
            diag.record_weight(p.weight);
            let s = self.run_history(p, rng, &mut diag);
            diag.record_adjoint_score(s);
            maybe_progress(i, self.config.n_histories, "adjoint");
            maybe_tally_checkpoint(self, i, self.config.n_histories);
        }

        // --- Collect + write the surface source ---
        println!("[workflow B] collecting surface source from detector {surface_detector_id}");
        let surface_source: Option<SurfaceSource> = self
            .detectors
            .surface_detectors
            .iter()
            .find(|d| d.id == surface_detector_id)
            .map(|d| d.export_as_surface_source())
            .or_else(|| self.detectors.collect_surface_sources().into_iter().next());

        if let Some(src) = &surface_source {
            println!(
                "[workflow B] writing surface source -> {}",
                surface_source_path.display()
            );
            if let Err(e) = src.write_hdf5(&surface_source_path) {
                eprintln!("[workflow B] warning: failed to write surface source: {e}");
            }
        } else {
            eprintln!("[workflow B] warning: no surface source produced");
        }

        // --- Step 2: forward pass from the surface source ---
        println!(
            "[workflow B] Step 2: forward transport from surface source into volume detector {volume_detector_id} ({forward_per_adjoint} forward per adjoint)"
        );
        if let Some(src) = &surface_source {
            let surface = self
                .geometry
                .surfaces
                .get(src.surface_id)
                .cloned()
                .unwrap_or(geometry::Surface::Pz(0.0));
            let n_forward = self
                .config
                .n_histories
                .saturating_mul(forward_per_adjoint.max(1));
            let src = src.clone();
            for i in 0..n_forward {
                let sampled = src.sample(&surface, &self.geometry, rng);
                let mut p = Particle::new(
                    sampled.position,
                    sampled.direction,
                    self.xs.energy_of_group(sampled.energy_group),
                    sampled.particle_type,
                    TransportMode::Forward,
                    sampled.weight / n_forward.max(1) as f64,
                );
                p.surface_source_bin = Some((sampled.angle_bin, sampled.energy_group));
                diag.record_weight(p.weight);
                self.run_history(p, rng, &mut diag);
                maybe_progress(i, n_forward, "forward");
                maybe_tally_checkpoint(self, i, n_forward);
            }
        }

        println!("[workflow B] collecting forward results");
        diag.n_histories_run = self.config.n_histories as u64;
        self.finish(diag, start, TransportMode::Forward)
    }

    /// Two-step surface coupling (see [`WorkflowMode::SurfaceCoupled`]).
    ///
    /// Stage 1 collects the boundary flux crossing the coupling surface by
    /// reverse transport from it; stage 2 re-emits that flux inward and tallies
    /// the volume-averaged flux and dose in the volume detector.
    ///
    /// The two stages are deliberately separable: stage 1's product is written
    /// to disk and can be reused, because the outside of the problem does not
    /// change when the inside does.
    fn run_surface_coupled(
        &mut self,
        surface_detector_id: usize,
        volume_detector_id: usize,
        surface_source_path: std::path::PathBuf,
        forward_per_adjoint: usize,
        reuse_surface_source: bool,
        rng: &mut impl Rng,
    ) -> WorkflowResult {
        let start = Instant::now();
        self.reset_memory_counters();
        let mut diag = WeightDiagnostics::new();

        let Some(surface_id) = self
            .detectors
            .surface_detectors
            .iter()
            .find(|d| d.id == surface_detector_id)
            .map(|d| d.surface_id)
        else {
            eprintln!(
                "[surface-coupled] error: no surface detector {surface_detector_id} in the deck \
                 (add `FC{surface_detector_id} TYPE SURFACE surf_id=<n>`); nothing to couple on"
            );
            return self.finish(diag, start, TransportMode::Forward);
        };
        if !self
            .detectors
            .volumetric_detectors
            .iter()
            .any(|d| d.id == volume_detector_id)
        {
            eprintln!(
                "[surface-coupled] error: no volume detector {volume_detector_id} in the deck \
                 (add `FC{volume_detector_id} TYPE VOLUME region_id=<n>`); nothing to score in"
            );
            return self.finish(diag, start, TransportMode::Forward);
        }

        // A coupling surface has to be a real region boundary. A surface that
        // appears in no region tree is never reported as a crossing by the
        // tracker, so stage 2's black-boundary restart silently does not
        // happen — particles leave, scatter back in, and are counted twice
        // against an inward current that already included them. Nothing else
        // about the run looks wrong.
        if !surface_bounds_a_region(&self.geometry, surface_id) {
            eprintln!(
                "[surface-coupled] error: surface {surface_id} bounds no cell, so it is not a \
                 boundary the tracker can see. Couple on a surface that separates two cells \
                 (a part's own boundary does); a surface only referenced by an FC card is \
                 geometrically inert."
            );
            return self.finish(diag, start, TransportMode::Forward);
        }

        // Track budget, split across the two stages. Recording is off unless the
        // caller asked for it (`--track-output`), but when it is on both legs
        // have to be visible: stage 1 runs first and would otherwise fill the
        // whole cap with adjoint tracks, leaving the forward leg — the one that
        // actually reaches the scoring volume — invisible in the viewer.
        // Adjoint tracks carry the surface detector's id and render dashed;
        // forward tracks carry none.
        let full_track_cap = self.max_recorded_tracks;
        if self.track_opts.record_tracks {
            self.max_recorded_tracks = (full_track_cap / 2).max(1);
        }

        let cached = reuse_surface_source
            .then(|| SurfaceSource::from_hdf5(&surface_source_path).ok())
            .flatten();
        let reused = cached.is_some();
        let surface_source = match cached {
            Some(mut src) => {
                println!(
                    "[surface-coupled] stage 1: reusing boundary flux from {} ({:.4e} total)",
                    surface_source_path.display(),
                    src.total_weight
                );
                // The cached file may predate inward coupling, or have been
                // written as an exit spectrum. It is being used as a coupling
                // source here, so it fires inward regardless of what it says.
                src.emit_inward = true;
                src.surface_id = surface_id;
                // It may also have been collected with the other neutron setting.
                let neutron_groups: Vec<usize> = (0..src.energy_groups)
                    .filter(|&g| self.adjoint_ptype(g) == ParticleType::Neutron)
                    .collect();
                let carried: f64 = src
                    .spectrum
                    .iter()
                    .flat_map(|bin| neutron_groups.iter().filter_map(|&g| bin.get(g)))
                    .sum();
                if !self.neutrons_live() && carried > 0.0 {
                    src.drop_groups(&neutron_groups);
                    println!(
                        "[surface-coupled] neutrons are off: dropped the neutron part of the \
                         cached boundary flux"
                    );
                } else if self.neutrons_live() && !neutron_groups.is_empty() && carried == 0.0 {
                    eprintln!(
                        "[surface-coupled] warning: neutrons are on, but the cached boundary flux \
                         carries none (it was probably collected with neutrons off); set \
                         reuse_surface_source = false to collect it again"
                    );
                }
                src
            }
            None => {
                let src =
                    self.collect_boundary_flux(surface_id, surface_detector_id, &mut diag, rng);
                if let Err(e) = src.write_hdf5(&surface_source_path) {
                    eprintln!("[surface-coupled] warning: could not cache boundary flux: {e}");
                } else {
                    println!(
                        "[surface-coupled] cached boundary flux -> {}",
                        surface_source_path.display()
                    );
                }
                src
            }
        };

        self.boundary_flux = Some(BoundaryFlux {
            current: surface_source.total_weight,
            rel_err: surface_source.total_rel_err(),
            reused,
        });
        match &surface_source.stats {
            Some(stats) => {
                if let Some(text) = undersampled_warning(stats) {
                    self.warn_coupled(text);
                }
            }
            None => self.warn_coupled(format!(
                "the statistical error of the boundary flux is unknown: {} was written without \
                 it. The stated errors cover the forward stage only, and the true ones may be \
                 much larger. Set reuse_surface_source = false to collect it again.",
                surface_source_path.display()
            )),
        }

        // Stage 2 gets the rest of the track budget.
        self.max_recorded_tracks = full_track_cap;

        // Clear stage 1 out of the detectors before the forward leg scores.
        //
        // Results are means over `history_flux.n_histories`, which counts every
        // history the tracking loop saw — including stage 1's adjoint ones,
        // which have no business in a forward volume tally. Left in, they
        // divide the answer by `n2 / (n1 + n2)`: measured 0.6720 against a
        // vacuum environment where the exact answer is known, which is
        // 240000/360000 to three digits. Together with the 4pi confusion this
        // is the whole of the "convention factor" that looked like a units
        // mismatch — 4pi x 0.8 = 10.05, against 9.9 measured.
        self.detectors.reset_all();
        if self.separate_hi_secondary_tally {
            self.hi_secondary_detectors.reset_all();
        }

        if !(surface_source.total_weight > 0.0) {
            eprintln!(
                "[surface-coupled] warning: the boundary flux on surface {surface_id} is zero — \
                 no adjoint history reached the environment. Check that the source region is \
                 reachable from the surface and that the detector response is non-empty; the \
                 forward stage has nothing to launch."
            );
            return self.finish(diag, start, TransportMode::Forward);
        }

        // --- Stage 2: forward from the surface, inward, into the volume ---
        let n_forward = self
            .config
            .n_histories
            .saturating_mul(forward_per_adjoint.max(1));
        println!(
            "[surface-coupled] stage 2: {n_forward} forward histories from surface {surface_id} \
             into volume detector {volume_detector_id}"
        );
        let surface = self
            .geometry
            .surfaces
            .get(surface_id)
            .cloned()
            .unwrap_or(geometry::Surface::Pz(0.0));
        // The surface source replaces everything outside it, so during stage 2
        // the outside is black: a particle that leaves through the coupling
        // surface is done. Letting it scatter back in double-counts, because
        // that re-entry is already part of the inward current stage 1 measured.
        let restore_kill = self.track_opts.terminate_on_surface_exit;
        self.track_opts.terminate_on_surface_exit = Some(surface_id);

        // Each history carries the WHOLE boundary flux, not a 1/n share of it.
        //
        // The volumetric tally is reported as a mean over histories
        // (`history_flux` / n, see `finish`), so it already divides by n. Giving
        // each particle w = W/n divides by n a second time and the answer comes
        // out n times too small — with n = 8000 that is a four-order-of-magnitude
        // error that still looks like a plausible dose.
        //
        // With w = W the per-history mean estimates W · E[chord] / V directly,
        // which is the absolute volume-averaged flux in the environment's own
        // units (per day for AP9/AE9), not the per-source-particle convention
        // the pure-forward modes report.
        let per_history = surface_source.total_weight;
        // The stated errors are those of both stages: stage 2's own, plus what
        // stage 1's error in each cell does to the answer (`variance::SourceCells`).
        if let Some(stats) = &surface_source.stats {
            self.detectors
                .track_source(&std::sync::Arc::from(stats.rel_var.as_slice()));
        }
        for i in 0..n_forward {
            let sampled = surface_source.sample(&surface, &self.geometry, rng);
            // Species comes from the coupled group, not from the source's single
            // `particle_type` field: one boundary flux spans the electron,
            // photon, proton and neutron blocks, and `SurfaceDetector::score`
            // only ever kept the last species it saw. Launching all four blocks
            // as one species is the 4.4σ all-groups-as-primary bug in another
            // costume.
            let species = self.adjoint_ptype(sampled.energy_group);
            let mut p = Particle::new(
                sampled.position,
                sampled.direction,
                self.xs.energy_of_group(sampled.energy_group),
                species,
                TransportMode::Forward,
                per_history,
            );
            p.surface_source_bin = Some((sampled.angle_bin, sampled.energy_group));
            p.track_species = Some(species);
            diag.record_weight(p.weight);
            let cell = surface_source.cell_index(sampled.angle_bin, sampled.energy_group);
            self.detectors.set_source_cell(cell);
            self.run_history(p, rng, &mut diag);
            maybe_progress(i, n_forward, "forward");
            maybe_tally_checkpoint(self, i, n_forward);
        }

        self.track_opts.terminate_on_surface_exit = restore_kill;
        diag.n_histories_run = n_forward as u64;
        self.finish(diag, start, TransportMode::Forward)
    }

    /// Stage 1: the forward angular flux crossing `surface_id`, resolved in
    /// energy group **and** polar angle, by reverse transport from the surface.
    ///
    /// Reciprocity applied directly: an adjoint history born on the surface,
    /// launched into a polar-angle bin about the outward normal and folded
    /// against the environment where it arrives, estimates the forward angular
    /// flux arriving at that angle. Running it in reverse costs one pass over
    /// the geometry *outside* the surface, instead of transporting the whole
    /// environment inward and keeping the fraction that reaches the part.
    ///
    /// The angular bins are not an optional refinement. An earlier version
    /// binned energy only and assumed the boundary flux was isotropic, which
    /// fixes the scalar-flux-to-inward-current conversion at `phi/4`. At an
    /// interior surface the flux is not isotropic — it is radially peaked, more
    /// so the further out the surface sits, where the true factor approaches
    /// `phi/2` — so the answer moved by ~2x when the coupling surface was moved.
    /// `the_answer_does_not_depend_on_where_the_coupling_surface_is` is the
    /// regression that pins it.
    fn collect_boundary_flux(
        &mut self,
        surface_id: usize,
        surface_detector_id: usize,
        diag: &mut WeightDiagnostics,
        rng: &mut impl Rng,
    ) -> SurfaceSource {
        let n_groups = self.xs.n_groups();
        let response = self.config.weight.detector_response.clone();
        let _ = &response;
        let neutrons = self.neutrons_live();
        let Some(groups) = boundary_flux_birth_groups(
            n_groups,
            self.source_spectrum.as_ref().map(|s| s.current.as_slice()),
            |g| {
                let species = self.adjoint_ptype(g);
                !super::light_ion_curve::uses_curve_in_adjoint(species)
                    && (neutrons || species != ParticleType::Neutron)
            },
        ) else {
            eprintln!(
                "[surface-coupled] warning: no energy group carries source strength — the \
                 boundary flux will be empty"
            );
            return empty_surface_source(surface_id, n_groups);
        };
        let area = match self
            .geometry
            .surfaces
            .get(surface_id)
            .and_then(SurfaceSampler::new)
        {
            Some(sampler) => sampler.area(),
            None => {
                eprintln!(
                    "[surface-coupled] error: surface {surface_id} is unbounded, so it has no \
                     area to normalise a boundary current against. Couple on a closed surface \
                     (a sphere, RPP/BOX, RCC or a STEP mesh part)."
                );
                return empty_surface_source(surface_id, n_groups);
            }
        };

        let source = AdjointSource::AtSurfaceDetector {
            detector_id: surface_detector_id,
            surface_id,
        };
        // Unit birth weight: this pass measures the flux itself, not a
        // response-weighted dose, so the detector response must not enter it.
        let mut unit = self.config.weight.clone();
        unit.adjoint_source_weight = Some(1.0);

        let cells: Vec<(usize, usize)> = groups
            .iter()
            .flat_map(|&g| (0..N_ANGLE_BINS).map(move |a| (g, a)))
            .collect();

        // Two-stage Neyman allocation over (group, angle) cells. Splitting the
        // budget evenly starves a wide spectrum — 2000 histories over 68 groups
        // was 29 apiece, and re-collecting moved the total by ~20% — and the
        // cells differ by orders of magnitude in both how much flux they carry
        // and how erratically they deliver it. Each cell's estimate is its own
        // independent mean, so reallocating between them changes the variance
        // and cannot bias the result.
        let budget = self.config.n_histories.max(cells.len());
        let uniform = (budget / cells.len()).max(1);
        let n_pilot = (uniform / 5).max(2);

        let mut sum = vec![0.0f64; cells.len()];
        let mut sum_sq = vec![0.0f64; cells.len()];
        let mut count = vec![0usize; cells.len()];
        let mut pilot_sum = vec![0.0f64; cells.len()];
        let mut pilot_sq = vec![0.0f64; cells.len()];

        let mu_edges: Vec<f64> = (0..=N_ANGLE_BINS)
            .map(|a| a as f64 / N_ANGLE_BINS as f64)
            .collect();

        let run_cell = |me: &mut Self, idx: usize, n: usize, rng: &mut _, diag: &mut _| {
            let (g, a) = cells[idx];
            let species = me.adjoint_ptype(g);
            let (lo, hi) = (mu_edges[a], mu_edges[a + 1]);
            let mut acc = 0.0;
            let mut sq = 0.0;
            for _ in 0..n {
                let Some(mut p) = source.sample_particle_in_angle_bin(
                    g,
                    &unit,
                    &me.geometry,
                    me.xs.as_ref(),
                    species,
                    lo,
                    hi,
                    rng,
                ) else {
                    continue;
                };
                p.track_species = Some(species);
                let s = me.run_history(p, rng, diag);
                acc += s;
                sq += s * s;
            }
            (acc, sq)
        };

        for idx in 0..cells.len() {
            let (acc, sq) = run_cell(self, idx, n_pilot, rng, diag);
            pilot_sum[idx] = acc;
            pilot_sq[idx] = sq;
            sum[idx] += acc;
            sum_sq[idx] += sq;
            count[idx] += n_pilot;
        }
        let remaining = budget.saturating_sub(n_pilot * cells.len());
        if remaining > 0 {
            let all: Vec<usize> = (0..cells.len()).collect();
            let counts =
                Self::adaptive_group_counts(&all, &pilot_sum, &pilot_sq, n_pilot, remaining);
            for (&idx, &n) in all.iter().zip(counts.iter()) {
                let (acc, sq) = run_cell(self, idx, n, rng, diag);
                sum[idx] += acc;
                sum_sq[idx] += sq;
                count[idx] += n;
            }
        }

        // Per-bin score, converted to the inward current that bin carries.
        //
        // The adjoint fold (`adjoint_score_at_source`) contracts against
        // `SourceSpectrum::current`, which is an omnidirectional SCALAR flux.
        // So a bin's mean score is a scalar flux, not an angular flux per
        // steradian, and the angular flux it stands for is `phi_scalar / 4pi`.
        // Skipping that division inflates every coupled answer by exactly 4pi —
        // measured at 12.5664 against a known vacuum environment before the
        // division went in (`stage_one_in_vacuum_recovers_the_environment`).
        //
        // The current is then the projection onto the surface,
        //   I = A * integral over the bin of mu * phi_ang dOmega
        //     = A * (phi_scalar / 4pi) * pi * (mu_hi^2 - mu_lo^2)
        //     = A * phi_scalar * (mu_hi^2 - mu_lo^2) / 4,
        // whose sum over a full hemisphere is the familiar A * phi / 4.
        let mut spectrum = vec![vec![0.0f64; n_groups]; N_ANGLE_BINS];
        // Var(mean)/mean² of each cell from its own histories' whole scores; the
        // geometric factors below are exact, so the current has the same.
        let mut rel_var = vec![0.0f64; n_groups * N_ANGLE_BINS];
        let mut total = 0.0;
        for (idx, &(g, a)) in cells.iter().enumerate() {
            if count[idx] == 0 {
                continue;
            }
            let phi_scalar = sum[idx] / count[idx] as f64;
            let projected = 0.25 * (mu_edges[a + 1].powi(2) - mu_edges[a].powi(2));
            let current = area * phi_scalar.max(0.0) * projected;
            spectrum[a][g] = current;
            total += current;
            let n = count[idx] as f64;
            if sum[idx] > 0.0 && n > 1.0 {
                let spread = (n * sum_sq[idx] / (sum[idx] * sum[idx]) - 1.0).max(0.0);
                rel_var[a * n_groups + g] = spread / (n - 1.0);
            }
        }

        let spent: usize = count.iter().sum();
        println!(
            "[surface-coupled] stage 1: boundary flux on surface {surface_id} (area \
             {area:.4e} cm²) by reverse transport — {} group{} × {N_ANGLE_BINS} angle bins, \
             {spent} histories ({n_pilot} pilot each, rest by variance)",
            groups.len(),
            if groups.len() == 1 { "" } else { "s" },
        );
        if total > 0.0 {
            for row in &mut spectrum {
                for v in row.iter_mut() {
                    *v /= total;
                }
            }
        }
        let source = SurfaceSource {
            surface_id,
            energy_groups: n_groups,
            angle_bins: N_ANGLE_BINS,
            spectrum,
            total_weight: total,
            // Placeholder: one boundary flux spans every species block, and
            // stage 2 takes each history's species from its group
            // (`adjoint_ptype`), never from this field.
            particle_type: ParticleType::Photon,
            emit_inward: true,
            stats: Some(SurfaceSourceStats {
                rel_var,
                histories: spent as u64,
                cells: cells.len() as u64,
            }),
        };
        println!(
            "[surface-coupled] inward current collected: {total:.4e} (±{:.2}%)",
            100.0 * source.total_rel_err().unwrap_or(0.0)
        );
        source
    }

    /// How many worker chunks a parallel forward run of `planned` histories
    /// gets, or `None` to run it sequentially.
    ///
    /// Sequential when one job is asked for, and whenever the run needs
    /// something only the sequential loop does: recording tracks, or writing
    /// tally checkpoints mid-run. Each chunk owns a full detector bank, so the
    /// count is also capped to keep the mesh tallies' copies under ~2 GB.
    fn forward_parallel_chunks(&self, planned: usize) -> Option<usize> {
        if self.n_jobs <= 1
            || planned < 2
            || self.track_opts.record_tracks
            || self.trace_full_histories.is_some()
            || (self.tally_checkpoint_dir.is_some() && self.tally_checkpoint_interval > 0)
        {
            return None;
        }
        let mesh_bytes: usize = self
            .detectors
            .mesh_tallies
            .iter()
            // Six arrays: score, its squares and the running history, for each
            // of flux and dose.
            .map(|m| 6 * 8 * m.n_voxels())
            .sum();
        let by_memory = (2usize << 30).checked_div(mesh_bytes).unwrap_or(usize::MAX);
        // Four chunks per job evens out histories of very different length
        // (a source group that ranges out next to one that showers).
        let chunks = (self.n_jobs * 4).min(by_memory).min(planned);
        (chunks >= 2).then_some(chunks)
    }

    /// Run `planned` forward histories over rayon workers and return their
    /// tallies for [`Self::merge_forward_workers`].
    ///
    /// `sample(i, rng)` births history `i`. Histories are cut into `chunks`
    /// contiguous runs, each with its own RNG stream seeded from `rng` and its
    /// own zeroed tallies, returned in chunk order — so the result is fixed
    /// by (seed, job count) and independent of thread scheduling, exactly as
    /// the adjoint's parallel arm is. It is a different sample from the
    /// sequential loop's, with the same expectation.
    fn forward_workers(
        &self,
        planned: usize,
        chunks: usize,
        rng: &mut impl Rng,
        sample: &(dyn Fn(usize, &mut ChaCha8Rng) -> Option<Particle> + Sync),
    ) -> Vec<AdjointWorker> {
        let chunk = planned.div_ceil(chunks.max(1)).max(1);
        let starts: Vec<usize> = (0..planned).step_by(chunk).collect();
        let seeds: Vec<u64> = starts.iter().map(|_| rng.gen()).collect();
        println!(
            "[workflow] pure forward (parallel): {} threads, {} chunks",
            self.n_jobs,
            starts.len()
        );
        let done = std::sync::atomic::AtomicUsize::new(0);
        let step = (planned / 10).max(1);
        let run = || -> Vec<AdjointWorker> {
            starts
                .par_iter()
                .zip(seeds.par_iter())
                .map(|(&start, &seed)| {
                    let mut wr = ChaCha8Rng::seed_from_u64(seed);
                    let mut w = self.new_forward_worker();
                    for i in start..(start + chunk).min(planned) {
                        if let Some(p) = sample(i, &mut wr) {
                            w.diag.record_weight(p.weight);
                            self.run_history_worker(p, &mut wr, &mut w);
                        }
                        let d = done.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        if d.is_multiple_of(step) {
                            println!("[forward] {}/{} ({}%)", d, planned, d * 100 / planned);
                        }
                    }
                    w
                })
                .collect()
        };
        // There are more chunks than jobs, so they run on a pool of exactly
        // `n_jobs` threads: on the machine-wide pool every core would take one
        // and `--jobs N` ran up to 4N threads (#113). The chunks keep their own
        // random streams, so which thread runs one does not change the result.
        match rayon::ThreadPoolBuilder::new()
            .num_threads(self.n_jobs.max(1))
            .build()
        {
            Ok(pool) => pool.install(run),
            Err(_) => run(),
        }
    }

    /// Fold finished forward chunks back into the runner, in chunk order.
    fn merge_forward_workers(&mut self, workers: Vec<AdjointWorker>, diag: &mut WeightDiagnostics) {
        for w in workers {
            self.detectors.merge_tallies(&w.detectors);
            if self.separate_hi_secondary_tally {
                self.hi_secondary_detectors.merge_tallies(&w.hi_detectors);
            }
            self.secondaries_dropped += w.secondaries_dropped;
            self.born_outside_geometry += w.born_outside_geometry;
            self.secondary_stack_max_depth = self.secondary_stack_max_depth.max(w.max_stack_depth);
            diag.merge(&w.diag);
        }
    }

    /// Fresh accumulators for one parallel forward chunk: zeroed banks, so the
    /// whole of what the chunk scores can be added back.
    fn new_forward_worker(&self) -> AdjointWorker {
        AdjointWorker {
            detectors: self.detectors.zeroed_clone(),
            hi_detectors: self.hi_secondary_detectors.zeroed_clone(),
            adjoint_spectrum: Vec::new(),
            adjoint_spectrum_sq: Vec::new(),
            adjoint_births: Vec::new(),
            diag: WeightDiagnostics::new(),
            secondaries_dropped: 0,
            born_outside_geometry: 0,
            max_stack_depth: 0,
            history_stack: Vec::new(),
        }
    }

    /// The parallel arm of [`Self::run_pure_forward`]: the same source
    /// dispatch, each source wrapped as a by-index sampler. Returns `false`
    /// when no source is configured (the sequential arm reports that).
    fn run_pure_forward_parallel(
        &mut self,
        planned: usize,
        chunks: usize,
        diag: &mut WeightDiagnostics,
        rng: &mut impl Rng,
    ) -> bool {
        let this: &Self = self;
        let (geometry, xs) = (&this.geometry, this.xs.as_ref());
        let fixed = matches!(
            this.config.source_sampling,
            HistorySamplingMode::FixedPerBin
        );
        let hpg = this.config.n_histories.max(1);
        let range = this.source_stratify_range();
        // FixedPerBin: history i belongs to the (i / hpg)-th non-empty group,
        // in the order the sequential loop visits them.
        let strata = |spec: &SourceSpectrum| -> Vec<(usize, f64)> {
            nonzero_groups_in_range(&spec.current, range.0, range.1)
                .into_iter()
                .map(|g| (g, stratified_group_weight(&spec.current, g, hpg)))
                .collect()
        };
        let workers = if let Some(pencil) = this.forward_pencil_beam.as_ref() {
            this.forward_workers(planned, chunks, rng, &|_, r| pencil.sample_particle_rng(r))
        } else if let Some(point) = this.forward_isotropic_point.as_ref() {
            this.forward_workers(planned, chunks, rng, &|_, r| point.sample_particle(r))
        } else if let Some(surface) = this.forward_surface_source.as_ref() {
            this.forward_workers(planned, chunks, rng, &|_, r| surface.sample_particle(r))
        } else if let Some(planar) = this.forward_planar_source.as_ref() {
            this.forward_workers(planned, chunks, rng, &|_, r| planar.sample_particle(r))
        } else if let (Some(spec), Some(radius)) =
            (this.source_spectrum.as_ref(), this.forward_exterior_radius)
        {
            let src = SphericalExteriorSource::new(radius, spec.clone(), this.particle_type)
                .centered_at(this.forward_exterior_center);
            if fixed {
                let strata = strata(&src.spectrum);
                let n = strata.len() * hpg;
                if n == 0 {
                    eprintln!(
                        "[workflow] warning: spherical exterior source produced no primaries"
                    );
                }
                this.forward_workers(n, chunks, rng, &|i, r| {
                    let (g, w) = strata[i / hpg];
                    src.sample_particle_in_group(xs, g, w, r)
                })
            } else {
                this.forward_workers(planned, chunks, rng, &|_, r| src.sample_particle(xs, r))
            }
        } else if let (Some(spec), Some(region)) =
            (this.source_spectrum.as_ref(), this.forward_source_region)
        {
            let src = WhiteBoundarySource::new(region, spec.clone(), this.particle_type);
            if fixed {
                let strata = strata(&src.spectrum);
                let n = strata.len() * hpg;
                if n == 0 {
                    eprintln!("[workflow] warning: white-boundary source produced no primaries");
                }
                this.forward_workers(n, chunks, rng, &|i, r| {
                    let (g, w) = strata[i / hpg];
                    src.sample_particle_in_group(geometry, xs, g, w, r)
                })
            } else {
                this.forward_workers(planned, chunks, rng, &|_, r| {
                    src.sample_particle(geometry, xs, r)
                })
            }
        } else {
            return false;
        };
        self.merge_forward_workers(workers, diag);
        true
    }

    fn run_pure_forward(&mut self, rng: &mut impl Rng) -> WorkflowResult {
        let start = Instant::now();
        self.reset_memory_counters();
        let mut diag = WeightDiagnostics::new();
        let planned = self.planned_forward_histories();
        println!(
            "[workflow] pure forward: {} histories ({:?} sampling)",
            planned, self.config.source_sampling
        );

        if let Some(chunks) = self.forward_parallel_chunks(planned) {
            if self.run_pure_forward_parallel(planned, chunks, &mut diag, rng) {
                diag.n_histories_run = planned as u64;
                return self.finish(diag, start, TransportMode::Forward);
            }
        }

        if let Some(pencil) = self.forward_pencil_beam.clone() {
            for i in 0..planned {
                if let Some(p) = pencil.sample_particle_rng(rng) {
                    diag.record_weight(p.weight);
                    self.run_history(p, rng, &mut diag);
                }
                maybe_progress(i, planned, "forward");
                maybe_tally_checkpoint(self, i, planned);
            }
        } else if let Some(point) = self.forward_isotropic_point.clone() {
            for i in 0..planned {
                if let Some(p) = point.sample_particle(rng) {
                    diag.record_weight(p.weight);
                    self.run_history(p, rng, &mut diag);
                }
                maybe_progress(i, planned, "forward");
                maybe_tally_checkpoint(self, i, planned);
            }
        } else if let Some(surface) = self.forward_surface_source.clone() {
            for i in 0..planned {
                if let Some(p) = surface.sample_particle(rng) {
                    diag.record_weight(p.weight);
                    self.run_history(p, rng, &mut diag);
                }
                maybe_progress(i, planned, "forward");
                maybe_tally_checkpoint(self, i, planned);
            }
        } else if let Some(planar) = self.forward_planar_source.clone() {
            for i in 0..planned {
                if let Some(p) = planar.sample_particle(rng) {
                    diag.record_weight(p.weight);
                    self.run_history(p, rng, &mut diag);
                }
                maybe_progress(i, planned, "forward");
                maybe_tally_checkpoint(self, i, planned);
            }
        } else if let (Some(spec), Some(radius)) =
            (self.source_spectrum.as_ref(), self.forward_exterior_radius)
        {
            let src = SphericalExteriorSource::new(radius, spec.clone(), self.particle_type)
                .centered_at(self.forward_exterior_center);
            let ran = self.run_spherical_exterior_forward(&src, planned, rng, &mut diag);
            if ran == 0 {
                eprintln!("[workflow] warning: spherical exterior source produced no primaries");
            }
        } else if let (Some(spec), Some(region)) =
            (self.source_spectrum.as_ref(), self.forward_source_region)
        {
            let src = WhiteBoundarySource::new(region, spec.clone(), self.particle_type);
            let ran = self.run_white_boundary_forward(&src, planned, rng, &mut diag);
            if ran == 0 {
                eprintln!("[workflow] warning: white-boundary source produced no primaries");
            }
        } else {
            eprintln!(
                "[workflow] error: pure_forward requires [forward_source], source_spectrum, \
                 pencil beam, isotropic point, surface source, planar source, or \
                 spherical exterior source"
            );
        }
        diag.n_histories_run = planned as u64;
        self.finish(diag, start, TransportMode::Forward)
    }

    fn source_stratify_range(&self) -> (usize, usize) {
        if let Some(range) = self.source_group_range {
            return range;
        }
        let n = self
            .source_spectrum
            .as_ref()
            .map(|s| s.current.len())
            .unwrap_or_else(|| self.xs.n_groups());
        (0, n)
    }

    fn planned_forward_histories(&self) -> usize {
        match self.config.source_sampling {
            HistorySamplingMode::FixedPerBin => {
                let spec = match self.source_spectrum.as_ref() {
                    Some(s) => s,
                    None => return self.config.n_histories,
                };
                let range = self.source_stratify_range();
                stratified_history_count(&spec.current, range, self.config.n_histories)
            }
            HistorySamplingMode::Population => self.config.n_histories,
        }
    }

    fn run_spherical_exterior_forward(
        &mut self,
        src: &SphericalExteriorSource,
        planned: usize,
        rng: &mut impl Rng,
        diag: &mut WeightDiagnostics,
    ) -> usize {
        match self.config.source_sampling {
            HistorySamplingMode::FixedPerBin => {
                let range = self.source_stratify_range();
                let hpg = self.config.n_histories;
                let mut i = 0usize;
                for g in nonzero_groups_in_range(&src.spectrum.current, range.0, range.1) {
                    let w = stratified_group_weight(&src.spectrum.current, g, hpg);
                    for _ in 0..hpg {
                        let particle = src.sample_particle_in_group(self.xs.as_ref(), g, w, rng);
                        if let Some(p) = particle {
                            diag.record_weight(p.weight);
                            self.run_history(p, rng, diag);
                        }
                        maybe_progress(i, planned, "forward");
                        maybe_tally_checkpoint(self, i, planned);
                        i += 1;
                    }
                }
                i
            }
            HistorySamplingMode::Population => {
                for i in 0..planned {
                    let particle = src.sample_particle(self.xs.as_ref(), rng);
                    if let Some(p) = particle {
                        diag.record_weight(p.weight);
                        self.run_history(p, rng, diag);
                    }
                    maybe_progress(i, planned, "forward");
                    maybe_tally_checkpoint(self, i, planned);
                }
                planned
            }
        }
    }

    fn run_white_boundary_forward(
        &mut self,
        src: &WhiteBoundarySource,
        planned: usize,
        rng: &mut impl Rng,
        diag: &mut WeightDiagnostics,
    ) -> usize {
        match self.config.source_sampling {
            HistorySamplingMode::FixedPerBin => {
                let range = self.source_stratify_range();
                let hpg = self.config.n_histories;
                let mut i = 0usize;
                for g in nonzero_groups_in_range(&src.spectrum.current, range.0, range.1) {
                    let w = stratified_group_weight(&src.spectrum.current, g, hpg);
                    for _ in 0..hpg {
                        let particle = src.sample_particle_in_group(
                            &self.geometry,
                            self.xs.as_ref(),
                            g,
                            w,
                            rng,
                        );
                        if let Some(p) = particle {
                            diag.record_weight(p.weight);
                            self.run_history(p, rng, diag);
                        }
                        maybe_progress(i, planned, "forward");
                        maybe_tally_checkpoint(self, i, planned);
                        i += 1;
                    }
                }
                i
            }
            HistorySamplingMode::Population => {
                for i in 0..planned {
                    let particle = src.sample_particle(&self.geometry, self.xs.as_ref(), rng);
                    if let Some(p) = particle {
                        diag.record_weight(p.weight);
                        self.run_history(p, rng, diag);
                    }
                    maybe_progress(i, planned, "forward");
                    maybe_tally_checkpoint(self, i, planned);
                }
                planned
            }
        }
    }

    /// Build a point adjoint source from the first point detector (falling back
    /// to the origin).
    fn point_adjoint_source(&self) -> AdjointSource {
        // A volume detector answers for its whole region, so its adjoint source
        // has to fill that region rather than sit at a point inside it. Checked
        // first: when both are configured the volume is the more specific ask.
        if let Some(id) = self.config.weight.adjoint_volume_detector_id {
            if let Some(d) = self
                .detectors
                .volumetric_detectors
                .iter()
                .find(|d| d.id == id)
            {
                return AdjointSource::AtVolumetricDetector {
                    detector_id: d.id,
                    region_id: d.region_id,
                };
            }
            eprintln!(
                "[workflow] warning: adjoint_volume_detector_id = {id} names no volume \
                 detector in this deck; falling back to a point source"
            );
        }
        // Birth at the configured point detector (batch: one adjoint run per detector),
        // else the first one.
        let target = self.config.weight.adjoint_point_detector_id;
        let chosen = target
            .and_then(|id| self.detectors.point_detectors.iter().find(|d| d.id == id))
            .or_else(|| self.detectors.point_detectors.first());
        if let Some(d) = chosen {
            AdjointSource::AtPointDetector {
                detector_id: d.id,
                position: d.position,
            }
        } else {
            AdjointSource::AtPointDetector {
                detector_id: 0,
                position: DVec3::ZERO,
            }
        }
    }

    /// Serialise recorded tracks to the viewer's JSON schema.
    pub fn tracks_json(&self) -> String {
        let tracks: Vec<&[TrackPoint]> = self
            .recorded_tracks
            .iter()
            .map(|t| t.points.as_slice())
            .collect();
        let types: Vec<ParticleType> = self
            .recorded_tracks
            .iter()
            .map(|t| t.particle_type)
            .collect();
        let ids: Vec<Option<usize>> = self
            .recorded_tracks
            .iter()
            .map(|t| t.adjoint_detector_id)
            .collect();
        super::track::export_tracks_json(&tracks, &types, &ids)
    }

    /// Stream recorded tracks to `w` (same schema as [`Self::tracks_json`])
    /// without holding the whole JSON text in memory.
    pub fn write_tracks_json<W: std::io::Write>(&self, w: W) -> serde_json::Result<()> {
        let tracks: Vec<&[TrackPoint]> = self
            .recorded_tracks
            .iter()
            .map(|t| t.points.as_slice())
            .collect();
        let types: Vec<ParticleType> = self
            .recorded_tracks
            .iter()
            .map(|t| t.particle_type)
            .collect();
        let ids: Vec<Option<usize>> = self
            .recorded_tracks
            .iter()
            .map(|t| t.adjoint_detector_id)
            .collect();
        super::track::write_tracks_json(w, &tracks, &types, &ids)
    }

    fn finish(
        &mut self,
        mut diag: WeightDiagnostics,
        start: Instant,
        mode: TransportMode,
    ) -> WorkflowResult {
        let cpu_time_s = start.elapsed().as_secs_f64();
        diag.elapsed_s = cpu_time_s;
        diag.secondary_stack_max_depth = self.secondary_stack_max_depth;
        diag.secondaries_dropped = self.secondaries_dropped;
        if diag.secondaries_dropped > 0 {
            let cap_note = if limits::secondary_cap_enabled(self.max_secondary_stack) {
                format!("stack cap {}", self.max_secondary_stack)
            } else {
                "below 1 keV tracking cut".to_string()
            };
            eprintln!(
                "[workflow] warning: skipped {} coupled secondaries ({cap_note}); \
                 peak stack depth {}",
                diag.secondaries_dropped, diag.secondary_stack_max_depth,
            );
        }

        if self.born_outside_geometry > 0 {
            eprintln!(
                "[workflow] warning: {} particles were born outside every region and \
                 killed at birth — check the source position against the geometry \
                 (a point with no cell, e.g. beyond the world sphere, transports \
                 nothing and scores nothing)",
                self.born_outside_geometry,
            );
        }

        let detector_results = self.collect_results(&mut diag);
        let fom = representative_fom(&detector_results, cpu_time_s);
        diag.record_fom_sample(diag.n_histories_run, fom);

        if self.config.weight.weight_diagnostics {
            diag.print_summary();
        }

        WorkflowResult {
            mode,
            detector_results,
            weight_diag: diag,
            cpu_time_s,
            fom,
            adjoint_spectrum: self.adjoint_spectrum.clone(),
            adjoint_spectrum_var: self.adjoint_spectrum_variance(),
            boundary_flux: self.boundary_flux.clone(),
            warnings: self.warnings.clone(),
        }
    }

    /// Variance of `adjoint_spectrum[g] / n_histories` per birth group.
    fn adjoint_spectrum_variance(&self) -> Vec<f64> {
        let n = self.config.n_histories.max(1) as f64;
        let total: u64 = self.adjoint_births.iter().sum();
        self.adjoint_spectrum
            .iter()
            .zip(&self.adjoint_spectrum_sq)
            .zip(&self.adjoint_births)
            .map(|((&sum, &sq), &births)| {
                if births == 0 {
                    return 0.0;
                }
                let k = births as f64;
                if self.adjoint_stratified {
                    // k independent births of this group: Var(Σs) = k·s².
                    if births < 2 {
                        return 0.0;
                    }
                    let sample_var = ((sq - sum * sum / k) / (k - 1.0)).max(0.0);
                    k * sample_var / (n * n)
                } else {
                    // N i.i.d. histories, this group's score zero in the others.
                    let big_n = total.max(1) as f64;
                    let mean = sum / big_n;
                    (sq / big_n - mean * mean).max(0.0) / big_n * (big_n / n).powi(2)
                }
            })
            .collect()
    }

    /// Extract per-detector results from the bank.
    fn collect_results(&self, _diag: &mut WeightDiagnostics) -> Vec<DetectorResult> {
        let mut out = Vec::new();
        for d in &self.detectors.point_detectors {
            let n = d.history_fluence.n_histories;
            let (flux, flux_unc) = if n > 0 {
                d.history_fluence.mean_and_sem()
            } else {
                fallback_mean_unc(&d.fluence, &d.fluence_sq, self.config.n_histories)
            };
            let (flux_total, flux_total_unc) = total_and_unc(&flux, &flux_unc, &d.history_fluence);
            out.push(DetectorResult {
                detector_id: d.id,
                detector_name: d.name.clone(),
                detector_type: DetectorType::Point,
                flux,
                flux_unc,
                flux_total,
                flux_total_unc,
                dose: None,
                dose_unc: None,
                let_spectrum: None,
                region_volume_cm3: None,
                region_mass_g: None,
                region_volume_rel_err: None,
            });
        }
        for d in &self.detectors.surface_detectors {
            let n = d.history_current.n_histories;
            let (flux, flux_unc) = if n > 0 {
                d.history_current.mean_and_sem()
            } else {
                let combined: Vec<f64> = d.current_tally[0]
                    .iter()
                    .zip(d.current_tally[1].iter())
                    .map(|(a, b)| a + b)
                    .collect();
                let combined_sq: Vec<f64> = d.current_sq[0]
                    .iter()
                    .zip(d.current_sq[1].iter())
                    .map(|(a, b)| a + b)
                    .collect();
                fallback_mean_unc(&combined, &combined_sq, self.config.n_histories)
            };
            let (flux_total, flux_total_unc) = total_and_unc(&flux, &flux_unc, &d.history_current);
            out.push(DetectorResult {
                detector_id: d.id,
                detector_name: d.name.clone(),
                detector_type: DetectorType::Surface,
                flux,
                flux_unc,
                flux_total,
                flux_total_unc,
                dose: None,
                dose_unc: None,
                let_spectrum: None,
                region_volume_cm3: None,
                region_mass_g: None,
                region_volume_rel_err: None,
            });
        }
        for d in &self.detectors.volumetric_detectors {
            let n = d.history_flux.n_histories;
            let (flux, flux_unc) = if n > 0 {
                d.history_flux.mean_and_sem()
            } else {
                fallback_mean_unc(&d.flux, &d.flux_sq, self.config.n_histories)
            };
            let (dose_per_hist, dose_sem) = if n > 0 {
                d.history_dose.mean_and_sem()
            } else {
                fallback_mean_unc(&d.dose, &d.dose_sq, self.config.n_histories)
            };
            let dose_total: f64 = dose_per_hist.iter().sum();
            let (_, dose_unc) = total_and_unc(&dose_per_hist, &dose_sem, &d.history_dose);
            let (flux_total, flux_total_unc) = total_and_unc(&flux, &flux_unc, &d.history_flux);
            out.push(DetectorResult {
                detector_id: d.id,
                detector_name: d.name.clone(),
                detector_type: DetectorType::Volumetric,
                flux,
                flux_unc,
                flux_total,
                flux_total_unc,
                dose: Some(dose_total),
                dose_unc: Some(dose_unc),
                let_spectrum: Some(d.let_tally.clone()),
                region_volume_cm3: Some(d.region_volume),
                region_mass_g: Some(d.region_mass),
                region_volume_rel_err: Some(d.region_volume_rel_err),
            });
        }
        out
    }
}

/// Sum a per-group tally into a scalar total, with the error of that total from
/// the per-history totals. Without history batches the per-group errors are
/// combined in quadrature, which ignores that one history scores many groups.
fn total_and_unc(
    v: &[f64],
    unc: &[f64],
    history: &crate::variance::HistoryBatchStats,
) -> (f64, f64) {
    let sem = history
        .total_sem()
        .unwrap_or_else(|| crate::variance::combined_sem(unc));
    (v.iter().sum(), sem)
}

/// Legacy event-level fallback when no per-history batches were recorded.
fn fallback_mean_unc(sum: &[f64], sq: &[f64], n_histories: usize) -> (Vec<f64>, Vec<f64>) {
    crate::variance::mean_and_sem(sum, sq, n_histories.max(1) as u64)
}

fn representative_fom(results: &[DetectorResult], time_s: f64) -> f64 {
    for r in results {
        if r.flux_total > 0.0 {
            let rel = r.flux_total_unc / r.flux_total;
            return WeightDiagnostics::figure_of_merit(rel, time_s);
        }
    }
    0.0
}

/// Short lowercase species name for progress/report lines.
fn species_name(p: ParticleType) -> &'static str {
    match p {
        ParticleType::Electron => "electron",
        ParticleType::Photon => "photon",
        ParticleType::Proton => "proton",
        ParticleType::Neutron => "neutron",
        ParticleType::Alpha => "alpha",
        ParticleType::He3 => "he3",
        ParticleType::Deuteron => "deuteron",
        ParticleType::Triton => "triton",
        _ => "other",
    }
}

/// Read a boolean transport switch from the environment.
///
/// `1`/`true` turn a switch on and `0`/`false` turn it off, whichever way its
/// default points; anything else (including an unset variable) leaves the
/// default in place. These are A/B validation gates, so a typo must not silently
/// flip production physics.
fn env_flag(name: &str, default: bool) -> bool {
    match std::env::var(name) {
        Ok(v) if v == "1" || v.eq_ignore_ascii_case("true") => true,
        Ok(v) if v == "0" || v.eq_ignore_ascii_case("false") => false,
        _ => default,
    }
}

/// Emit a group-level adjoint progress line the viewer parses into an X/N status bar:
/// `[adjoint] group <k>/<ng> particle=<sp> (<pct>%)`. `done`/`total` are births.
fn adjoint_group_progress(k: usize, ng: usize, sp: ParticleType, total: usize, done: usize) {
    let pct = (done * 100).checked_div(total).unwrap_or(0);
    println!(
        "[adjoint] group {}/{} particle={} ({}%)",
        k,
        ng,
        species_name(sp),
        pct
    );
}

fn maybe_progress(i: usize, total: usize, label: &str) {
    if total == 0 {
        return;
    }
    let step = (total / 10).max(1);
    if i.is_multiple_of(step) {
        println!("[{label}] {}/{} ({}%)", i, total, i * 100 / total);
    }
}

fn maybe_tally_checkpoint(runner: &WorkflowRunner, completed: usize, total: usize) {
    let Some(dir) = runner.tally_checkpoint_dir.as_ref() else {
        return;
    };
    let interval = runner.tally_checkpoint_interval;
    if interval == 0 {
        return;
    }
    let done = completed + 1;
    if !done.is_multiple_of(interval) && done != total {
        return;
    }
    if std::fs::create_dir_all(dir).is_err() {
        return;
    }
    let path = dir.join(format!("tally_{done:08}.h5"));
    match runner.detectors.write_all_hdf5(&path) {
        Ok(()) => {
            let latest = dir.join("tally_latest.h5");
            let _ = std::fs::copy(&path, &latest);
            eprintln!(
                "[workflow] tally checkpoint {}/{} -> {}",
                done,
                total,
                path.display()
            );
        }
        Err(e) => eprintln!("[workflow] tally checkpoint failed: {e}"),
    }
}

/// Sample a birth group from the detector response vector (importance sampling).
/// A boundary flux carrying no weight — the shape a caller can still sample
/// without special-casing, and which the zero-weight guard rejects.
/// True when `surface_id` appears in any region's boolean tree.
///
/// Surfaces are id-indexed and a deck may declare one that no cell references.
/// Such a surface still parses, still has geometry, and can still be sampled —
/// but the region walker never intersects it, so nothing that depends on
/// *crossing* it can work.
fn surface_bounds_a_region(geometry: &Geometry, surface_id: usize) -> bool {
    fn walk(node: &geometry::RegionNode, target: usize) -> bool {
        match node {
            geometry::RegionNode::Halfspace { surface_id, .. } => *surface_id == target,
            geometry::RegionNode::Intersection(cs) | geometry::RegionNode::Union(cs) => {
                cs.iter().any(|c| walk(c, target))
            }
            geometry::RegionNode::Complement(c) => walk(c, target),
        }
    }
    geometry.regions.iter().any(|r| walk(&r.tree, surface_id))
}

/// Put every detector result in this run into the SAME dose unit.
///
/// The adjoint modes report absolute dose (rad, or rad/day when the environment
/// is a rate). The surface-coupled workflow's volume tally does not: leg 2 is a
/// FORWARD track-length dose, so it leaves `finish` in MeV/g — the convention
/// the pure-forward modes report in and keep.
///
/// Mixing them is not a cosmetic problem. Both land in the same `dose` field of
/// the same `tally.json`, and every consumer labels that field the same way, so
/// an unconverted volume result is exported as rad/day while being MeV/g/day —
/// overstating it by `1/conv` = 6.2e7. That reached a user: a coupled run read
/// 2.35e8 "rad/day" against 1.70 rad from the point-detector adjoint on the same
/// shield.
///
/// `conv` is MeV/g → rad. Only volumetric results of a coupled run are touched,
/// so pure-forward runs keep their per-source-particle units.
pub fn normalise_dose_units(workflow: &WorkflowMode, results: &mut [DetectorResult], conv: f64) {
    if !matches!(workflow, WorkflowMode::SurfaceCoupled { .. }) {
        return;
    }
    for d in results
        .iter_mut()
        .filter(|d| d.detector_type == DetectorType::Volumetric)
    {
        d.dose = d.dose.map(|v| v * conv);
        d.dose_unc = d.dose_unc.map(|v| v * conv);
    }
}

/// Which energy groups stage 1 births adjoint histories in.
///
/// **Every group**, provided the environment carries strength somewhere — not
/// just the groups the environment itself supplies.
///
/// This used to be `nonzero_groups_in_range(&source.current)`, on the reasoning
/// that sampling groups the source is zero in spends histories to learn a zero.
/// That is true of the group a history *arrives* in, which the fold handles, and
/// false of the group it is *born* in. The boundary flux crossing the surface
/// exists in every species the geometry can produce, not only the ones the
/// environment emits: behind 8 mm of Al an AE9 electron environment reaches the
/// detector largely as bremsstrahlung, so suppressing photon births dropped the
/// coupled dose to 0.22x the direct adjoint (and 0.14x Geant4).
///
/// Nothing else in the suite could see it. Surface-placement invariance still
/// held perfectly — both placements were wrong the same way — and the two
/// closed-form gates run in vacuum and in a single group, where there is no
/// secondary species to lose.
///
/// Zero-carrying groups are not free, but they are cheap: the pilot measures them
/// at the floor allocation and the Neyman stage spends almost nothing more.
///
/// `None` means the environment is empty everywhere, so there is nothing to
/// collect at all.
///
/// `keep(g)` drops groups no birth may be made in: the light-ion groups, which
/// the 3D adjoint no longer transports (their dose is the 1D curve + sector
/// fold of [`super::light_ion_curve`]) — births there would only spend
/// histories reverse-walking species whose environment has been taken out of
/// the source. Strength in dropped groups does not count either.
fn boundary_flux_birth_groups(
    n_groups: usize,
    source: Option<&[f64]>,
    keep: impl Fn(usize) -> bool,
) -> Option<Vec<usize>> {
    let has_strength = match source {
        Some(current) => nonzero_groups_in_range(current, 0, n_groups)
            .into_iter()
            .any(&keep),
        None => false,
    };
    has_strength.then(|| (0..n_groups).filter(|&g| keep(g)).collect())
}

fn empty_surface_source(surface_id: usize, energy_groups: usize) -> SurfaceSource {
    SurfaceSource {
        surface_id,
        energy_groups,
        angle_bins: N_ANGLE_BINS,
        spectrum: vec![vec![0.0; energy_groups]; N_ANGLE_BINS],
        total_weight: 0.0,
        particle_type: ParticleType::Photon,
        emit_inward: true,
        stats: Some(SurfaceSourceStats {
            rel_var: vec![0.0; energy_groups * N_ANGLE_BINS],
            histories: 0,
            cells: 0,
        }),
    }
}

/// Says so when stage 1's budget could not support its cell count.
///
/// `n_histories` is a stage-1 budget SPREAD over (group x angle) cells, not a
/// count of histories through the problem, and the difference is easy to miss: a
/// run left at a default of 200 gets two histories per cell and returns noise
/// that looks like an answer. Seen in the field — 200 vs 20000 on the same
/// geometry moved the dose 28%.
fn undersampled_warning(stats: &SurfaceSourceStats) -> Option<String> {
    let (spent, cells) = (stats.histories, stats.cells);
    if spent >= 20 * cells {
        return None;
    }
    let per_cell = spent as f64 / cells as f64;
    Some(format!(
        "only {per_cell:.0} histories per (group × angle) cell ({spent} over {cells} cells). \
         `n_histories` is stage 1's budget SPREAD over those cells, so this is undersampled and \
         the boundary flux — and every number downstream of it — is unreliable. Raise \
         n_histories to at least {} for ~20 per cell.",
        20 * cells,
    ))
}

fn sample_group_from_response(response: &[f64], rng: &mut impl Rng) -> usize {
    if response.is_empty() {
        return 0;
    }
    let total: f64 = response.iter().map(|v| v.max(0.0)).sum();
    if total <= 0.0 {
        return 0;
    }
    let target = rng.gen::<f64>() * total;
    let mut acc = 0.0;
    for (g, &r) in response.iter().enumerate() {
        acc += r.max(0.0);
        if target <= acc {
            return g;
        }
    }
    response.len().saturating_sub(1)
}

/// Serialise detector results to the tally JSON the viewer consumes.
pub fn export_tally_json(results: &[DetectorResult]) -> String {
    use serde_json::{json, Value};

    let detectors: Vec<Value> = results
        .iter()
        .map(|r| {
            let dtype = match r.detector_type {
                DetectorType::Point => "point",
                DetectorType::Surface => "surface",
                DetectorType::Volumetric => "volumetric",
            };
            json!({
                "detector_id": r.detector_id,
                "detector_name": r.detector_name,
                "detector_type": dtype,
                "flux": r.flux,
                "flux_unc": r.flux_unc,
                // Scalar group-sum companions to `dose`/`dose_unc`. Emitted
                // separately because consumers that drop the per-group arrays
                // (the viewer strips them from the job result) still need a
                // total-flux readout.
                "flux_total": r.flux_total,
                "flux_total_unc": r.flux_total_unc,
                "dose": r.dose,
                "dose_unc": r.dose_unc,
                "let_spectrum": r.let_spectrum,
                // Normalization the tally was divided by, so a consumer can
                // tell a transport result from a badly-resolved cell, and the
                // units are not left to be inferred. A surface's `flux` is a
                // count of crossings: no area, and not a flux.
                "region_volume_cm3": r.region_volume_cm3,
                "region_mass_g": r.region_mass_g,
                "region_volume_rel_err": r.region_volume_rel_err,
                "units": match r.detector_type {
                    DetectorType::Volumetric => {
                        json!({ "flux": "1/cm^2/source", "dose": "MeV/g/source" })
                    }
                    DetectorType::Surface => {
                        json!({ "flux": "particles crossing the surface" })
                    }
                    DetectorType::Point => Value::Null,
                },
            })
        })
        .collect();

    serde_json::to_string_pretty(&json!({ "detectors": detectors }))
        .unwrap_or_else(|_| "{\"detectors\":[]}".to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A coupling surface has to bound a cell. One a deck declares but no cell
    /// references still parses and still has geometry — but the region walker
    /// never intersects it, so the black-boundary restart silently does not
    /// happen and re-entries are counted twice against a current that already
    /// included them. Nothing else about such a run looks wrong, which is why
    /// it is refused up front.
    #[test]
    fn a_surface_no_cell_references_is_not_a_boundary() {
        use geometry::{Region, RegionNode, Sense, Surface};
        let surfaces = vec![
            Surface::Pz(f64::INFINITY),
            Surface::So(1.0), // 1: bounds the cell below
            Surface::So(2.0), // 2: declared, referenced by nothing
        ];
        let regions = vec![Region {
            id: 0,
            name: "ball".into(),
            material_id: 1,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: RegionNode::Halfspace {
                surface_id: 1,
                sense: Sense::Negative,
            },
        }];
        let g = geometry::Geometry::new(surfaces, regions, Vec::new());
        assert!(
            surface_bounds_a_region(&g, 1),
            "surface 1 bounds the only cell"
        );
        assert!(
            !surface_bounds_a_region(&g, 2),
            "surface 2 is referenced by no cell and must not read as a boundary"
        );
        assert!(
            !surface_bounds_a_region(&g, 99),
            "a surface that does not exist"
        );
    }

    /// Nested and complemented trees still resolve — an assembly interior void
    /// complements every part, and a shelled shape intersects two halfspaces.
    #[test]
    fn surface_boundary_search_walks_nested_trees() {
        use geometry::{Region, RegionNode, Sense, Surface};
        let neg = |s| RegionNode::Halfspace {
            surface_id: s,
            sense: Sense::Negative,
        };
        let pos = |s| RegionNode::Halfspace {
            surface_id: s,
            sense: Sense::Positive,
        };
        let surfaces = vec![Surface::Pz(f64::INFINITY); 5];
        let regions = vec![Region {
            id: 0,
            name: "shell".into(),
            material_id: 1,
            density: None,
            importance: 1.0,
            is_void: false,
            is_world: false,
            tree: RegionNode::Intersection(vec![
                neg(1),
                pos(2),
                RegionNode::Complement(Box::new(neg(3))),
            ]),
        }];
        let g = geometry::Geometry::new(surfaces, regions, Vec::new());
        for sid in [1, 2, 3] {
            assert!(
                surface_bounds_a_region(&g, sid),
                "surface {sid} is in the tree"
            );
        }
        assert!(
            !surface_bounds_a_region(&g, 4),
            "surface 4 is not in the tree"
        );
    }

    /// Stage 1 must birth across EVERY species block, not only the block the
    /// environment emits into.
    ///
    /// An electron-only environment still produces photons in the shield, and
    /// behind 8 mm of Al those carry most of the dose. Restricting births to the
    /// source's own groups dropped the coupled answer to 0.22x the direct adjoint
    /// — while surface-placement invariance kept passing, because both placements
    /// were wrong identically.
    #[test]
    fn stage_one_births_span_every_group_not_just_the_environments() {
        // An environment occupying ONE block, as an electron-only AE9 spectrum does.
        let n = 600;
        let mut current = vec![0.0; n];
        for g in 10..40 {
            current[g] = 1.0e6;
        }
        let groups = boundary_flux_birth_groups(n, Some(&current), |_| true)
            .expect("an environment with strength must yield birth groups");
        assert_eq!(
            groups.len(),
            n,
            "births cover only {} of {n} groups — the species blocks the environment \
             does not emit into are exactly where the secondary boundary flux lives",
            groups.len()
        );
        assert_eq!(groups.first(), Some(&0));
        assert_eq!(groups.last(), Some(&(n - 1)));
    }

    /// An environment with no strength anywhere has nothing to collect, and says
    /// so rather than running a full sweep to measure zeros.
    #[test]
    fn an_empty_environment_yields_no_birth_groups() {
        assert!(boundary_flux_birth_groups(600, Some(&vec![0.0; 600]), |_| true).is_none());
        assert!(boundary_flux_birth_groups(600, None, |_| true).is_none());
    }

    /// Light-ion groups (the 3D adjoint no longer transports light ions) get
    /// no stage-1 births, and strength only there is no environment at all.
    #[test]
    fn stage_one_skips_excluded_light_ion_groups() {
        let n = 100;
        let light = 80..100;
        let keep = |g: usize| !light.contains(&g);
        let mut current = vec![0.0; n];
        current[10] = 1.0;
        current[90] = 5.0;
        let groups = boundary_flux_birth_groups(n, Some(&current), keep).expect("births");
        assert_eq!(groups.len(), 80);
        assert!(groups.iter().all(|g| !light.contains(g)));
        let mut only_light = vec![0.0; n];
        only_light[90] = 5.0;
        assert!(boundary_flux_birth_groups(n, Some(&only_light), keep).is_none());
    }

    fn dummy_result(id: usize, kind: DetectorType, dose: f64) -> DetectorResult {
        DetectorResult {
            detector_id: id,
            detector_name: format!("d{id}"),
            detector_type: kind,
            flux: vec![],
            flux_unc: vec![],
            flux_total: 0.0,
            flux_total_unc: 0.0,
            dose: Some(dose),
            dose_unc: Some(0.1 * dose),
            let_spectrum: None,
            region_volume_cm3: None,
            region_mass_g: None,
            region_volume_rel_err: None,
        }
    }

    fn coupled() -> WorkflowMode {
        WorkflowMode::SurfaceCoupled {
            surface_detector_id: 1,
            volume_detector_id: 2,
            surface_source_path: std::path::PathBuf::from("b.h5"),
            forward_per_adjoint: 1,
            reuse_surface_source: false,
        }
    }

    /// A coupled run's volume tally is a forward track-length dose in MeV/g,
    /// while everything else in an adjoint run is already rad. They share one
    /// `dose` field and one label, so leaving the conversion off overstates the
    /// volume result by 6.2e7 — which is what a user saw as 2.35e8 "rad/day"
    /// beside 1.70 rad from the point detector on the same shield.
    #[test]
    fn coupled_volume_dose_is_converted_to_rad() {
        let conv = 1.602e-8;
        let mut results = vec![
            dummy_result(1, DetectorType::Volumetric, 1.0e8),
            dummy_result(2, DetectorType::Point, 1.7),
        ];
        normalise_dose_units(&coupled(), &mut results, conv);
        assert!(
            (results[0].dose.unwrap() - 1.0e8 * conv).abs() < 1e-12,
            "volume dose was not converted: {:?}",
            results[0].dose
        );
        assert!(
            (results[0].dose_unc.unwrap() - 1.0e7 * conv).abs() < 1e-12,
            "the uncertainty must be converted with the value"
        );
        assert_eq!(
            results[1].dose,
            Some(1.7),
            "a point detector's adjoint dose is already rad and must not be scaled again"
        );
    }

    /// Pure-forward really is per source particle, and must keep MeV/g.
    #[test]
    fn forward_volume_dose_keeps_its_own_units() {
        let mut results = vec![dummy_result(1, DetectorType::Volumetric, 3.5)];
        normalise_dose_units(&WorkflowMode::PureForward, &mut results, 1.602e-8);
        assert_eq!(results[0].dose, Some(3.5));
        normalise_dose_units(&WorkflowMode::PureAdjoint, &mut results, 1.602e-8);
        assert_eq!(results[0].dose, Some(3.5));
    }

    /// An empty boundary flux must still be a well-formed source: the zero-weight
    /// guard rejects it, and nothing downstream should have to special-case its
    /// shape first.
    #[test]
    fn an_empty_boundary_flux_is_well_formed() {
        let src = empty_surface_source(3, 7);
        assert_eq!(src.surface_id, 3);
        assert_eq!(src.energy_groups, 7);
        assert_eq!(src.angle_bins, N_ANGLE_BINS);
        assert_eq!(src.spectrum.len(), N_ANGLE_BINS);
        assert!(src.spectrum.iter().all(|r| r.len() == 7));
        assert_eq!(src.total_weight, 0.0);
        assert!(src.emit_inward, "a coupling source has to fire inward");
    }

    use crate::mc3d::config::{TransportConfig, WeightConfig, WorkflowMode};
    use crate::mc3d::detector::N_ANGLE_BINS;
    use crate::mc3d::detector::{DetectorBank, SurfaceDetector, SurfaceSide};
    use crate::mc3d::forward_source::{
        expected_hemisphere_bin_fraction, HemisphereDistribution, PencilBeamSource,
        PlanarSurfaceSource,
    };
    use crate::mc3d::mgxs::AnalyticXs;
    use crate::mc3d::slab::{build_void_box_geometry, build_void_z_slab_geometry};
    use crate::mc3d::TransportMode;
    use crate::physics::ParticleKind;
    use geometry::DVec3;
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    #[test]
    fn pencil_beam_void_box_conserves_flux() {
        let side = 1.0;
        let (geometry, layout) = build_void_box_geometry(side);
        let n_groups = 1;
        let mut bank = DetectorBank::new();
        let mut exit = SurfaceDetector::new(1, "exit_z", layout.exit_surface_id, n_groups);
        exit.n_sides = SurfaceSide::Outward;
        bank.surface_detectors.push(exit);

        let beam_weight = 2.5;
        let config = TransportConfig {
            mesh_tallies: Vec::new(),
            charging: Default::default(),
            displacement_damage: Default::default(),
            seed: None,
            mode: TransportMode::Forward,
            workflow: WorkflowMode::PureForward,
            n_histories: 500,
            geometry_path: std::path::PathBuf::from("void_box.mcnp"),
            xs_path: std::path::PathBuf::from("data"),
            source_path: std::path::PathBuf::from("data"),
            output_path: std::path::PathBuf::from("void_box.h5"),
            track_output: None,
            forward_source: None,
            source_sampling: HistorySamplingMode::Population,
            weight: WeightConfig::default(),
        };
        let xs = AnalyticXs::single_group(0.0, 0.0);
        let mut runner = WorkflowRunner::new(config, geometry, Box::new(xs), None, bank);
        runner.forward_pencil_beam = Some(PencilBeamSource::new(
            DVec3::new(0.5, 0.5, 0.1),
            DVec3::Z,
            10.0,
            beam_weight,
            ParticleKind::Photon,
        ));

        let mut rng = ChaCha8Rng::seed_from_u64(42);
        let result = runner.run(&mut rng);

        let surface = result
            .detector_results
            .iter()
            .find(|r| r.detector_name == "exit_z")
            .expect("exit surface detector result");
        let scored_flux: f64 = surface.flux.iter().sum();
        assert!(
            (scored_flux - beam_weight).abs() < 1.0e-12,
            "flux tally {scored_flux} should equal source weight {beam_weight}"
        );
        assert_eq!(
            runner.detectors.surface_detectors[0].n_scores, 500,
            "every pencil particle should cross the exit face once"
        );
        let mean_weight = result.weight_diag.weight_sum / result.weight_diag.n_histories_run as f64;
        assert!(
            (mean_weight - beam_weight).abs() < 1.0e-12,
            "mean primary weight should match the pencil beam"
        );
    }

    fn run_planar_angular_test(dist: HemisphereDistribution, seed: u64) {
        let (geometry, layout) = build_void_z_slab_geometry(1.0);
        let n_groups = 1;
        let mut bank = DetectorBank::new();
        let mut exit = SurfaceDetector::new(1, "exit_z", layout.exit_surface_id, n_groups);
        exit.n_sides = SurfaceSide::Outward;
        bank.surface_detectors.push(exit);

        let n_histories = 80_000;
        let weight = 1.0;
        let config = TransportConfig {
            mesh_tallies: Vec::new(),
            charging: Default::default(),
            displacement_damage: Default::default(),
            seed: None,
            mode: TransportMode::Forward,
            workflow: WorkflowMode::PureForward,
            n_histories,
            geometry_path: std::path::PathBuf::from("void_z_slab.mcnp"),
            xs_path: std::path::PathBuf::from("data"),
            source_path: std::path::PathBuf::from("data"),
            output_path: std::path::PathBuf::from("void_box.h5"),
            track_output: None,
            forward_source: None,
            source_sampling: HistorySamplingMode::Population,
            weight: WeightConfig::default(),
        };
        let xs = AnalyticXs::single_group(0.0, 0.0);
        let mut runner = WorkflowRunner::new(config, geometry, Box::new(xs), None, bank);
        runner.forward_planar_source = Some(PlanarSurfaceSource::new(
            DVec3::new(0.0, 0.0, 0.1),
            DVec3::Z,
            dist,
            10.0,
            weight,
            ParticleKind::Photon,
        ));

        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let _result = runner.run(&mut rng);

        let det = &runner.detectors.surface_detectors[0];
        let total: f64 = det.angular_tally.iter().map(|row| row[0]).sum();
        // Unit weights, so each bin count is binomial: 4σ of that bin. The old
        // flat 12% (cosine) was 3.4σ on bin 0 (800 counts) and 15σ on bin 9;
        // largest deviation on the default seeds is 1.7σ (2026-11-28).
        for (bin, row) in det.angular_tally.iter().enumerate() {
            let observed = row[0];
            let frac = expected_hemisphere_bin_fraction(dist, bin, N_ANGLE_BINS);
            let expected = frac * total;
            let sigma = (expected * (1.0 - frac)).sqrt();
            let dev = (observed - expected).abs() / sigma.max(1e-30);
            assert!(
                dev <= 4.0,
                "{dist:?} bin {bin}: observed {observed:.1}, expected {expected:.1} ({dev:.1}σ)"
            );
        }
        assert!(
            (total - n_histories as f64 * weight).abs() < 1.0e-6,
            "all primaries should reach the exit face in vacuum"
        );
    }

    #[test]
    fn cosine_planar_source_matches_exit_angular_tally() {
        run_planar_angular_test(HemisphereDistribution::Cosine, 1001);
    }

    #[test]
    fn isotropic_planar_source_matches_exit_angular_tally() {
        run_planar_angular_test(HemisphereDistribution::Isotropic, 2002);
    }

    #[test]
    fn tally_json_roundtrips() {
        let results = vec![DetectorResult {
            detector_id: 3,
            detector_name: "FC3".to_string(),
            detector_type: DetectorType::Volumetric,
            flux: vec![1.0, 2.0],
            flux_unc: vec![0.1, 0.2],
            flux_total: 3.0,
            flux_total_unc: 0.2236,
            dose: Some(0.5),
            dose_unc: Some(0.05),
            let_spectrum: Some(vec![0.0; 100]),
            region_volume_cm3: Some(4.0),
            region_mass_g: Some(9.32),
            region_volume_rel_err: Some(0.002),
        }];
        let json = export_tally_json(&results);
        let parsed: serde_json::Value = serde_json::from_str(&json).unwrap();
        let dets = parsed["detectors"].as_array().unwrap();
        assert_eq!(dets.len(), 1);
        assert_eq!(dets[0]["detector_type"], "volumetric");
        assert_eq!(dets[0]["dose"], 0.5);
        assert_eq!(dets[0]["flux"][1], 2.0);
        assert_eq!(dets[0]["flux_total"], 3.0);
    }

    #[test]
    fn mean_and_sem_zero_histories() {
        let (m, u) = crate::variance::mean_and_sem(&[1.0, 2.0], &[1.0, 4.0], 0);
        assert_eq!(m, vec![0.0, 0.0]);
        assert_eq!(u, vec![0.0, 0.0]);
    }

    /// The reported total error comes from whole histories (issue #119), and
    /// from the bins only when no history was recorded.
    #[test]
    fn detector_total_error_uses_whole_histories() {
        use crate::variance::{mean_and_sem, HistoryBatchStats};
        let mut h = HistoryBatchStats::new(2);
        let empty = h.clone();
        for v in [0.0, 1.0, 0.0, 1.0] {
            h.record_history(&[v, v]);
        }
        let (mean, sem) = mean_and_sem(&h.sum, &h.sum_sq, h.n_histories);
        let (total, unc) = total_and_unc(&mean, &sem, &h);
        assert!((total - 1.0).abs() < 1e-12 && (unc - 0.5).abs() < 1e-12);
        let (_, quadrature) = total_and_unc(&mean, &sem, &empty);
        assert!((quadrature - 0.125f64.sqrt()).abs() < 1e-12);
    }

    #[test]
    fn surface_detector_flux_unc_positive_for_variable_histories() {
        use crate::mc3d::detector::{DetectorBank, SurfaceDetector, SurfaceSide};
        use crate::variance::HistoryBatchStats;

        let n_groups = 4;
        let mut stats = HistoryBatchStats::new(n_groups);
        for delta in [
            vec![1.0, 0.0, 0.0, 0.0],
            vec![0.0, 1.0, 0.0, 0.0],
            vec![0.0, 0.0, 1.0, 0.0],
            vec![0.0, 0.0, 0.0, 1.0],
        ] {
            stats.record_history(&delta);
        }
        let (_, sem) = crate::variance::mean_and_sem(&stats.sum, &stats.sum_sq, stats.n_histories);
        assert!(sem.iter().all(|u| *u > 0.0));

        let mut bank = DetectorBank::new();
        let mut det = SurfaceDetector::new(1, "exit", 0, n_groups);
        det.n_sides = SurfaceSide::Outward;
        bank.surface_detectors.push(det);
        bank.begin_history();
        bank.surface_detectors[0].current_tally[1][0] += 1.0;
        bank.finish_history();
        bank.begin_history();
        bank.surface_detectors[0].current_tally[1][1] += 1.0;
        bank.finish_history();
        assert_eq!(bank.surface_detectors[0].history_current.n_histories, 2);
        // Each history crossed once: the total is 1 both times, its error zero,
        // where the per-group errors in quadrature gave 0.5.
        assert_eq!(
            bank.surface_detectors[0].history_current.total_sem(),
            Some(0.0)
        );
    }
}

/// `SRTC_ADJ_LINEAGE_TRACE=<score>` (diagnostic, read once): print the ancestry
/// of every adjoint particle whose own score exceeds `<score>`.
fn lineage_trace_threshold() -> Option<f64> {
    static T: std::sync::OnceLock<Option<f64>> = std::sync::OnceLock::new();
    *T.get_or_init(|| {
        std::env::var("SRTC_ADJ_LINEAGE_TRACE")
            .ok()
            .and_then(|v| v.parse::<f64>().ok())
            .filter(|t| t.is_finite())
    })
}
