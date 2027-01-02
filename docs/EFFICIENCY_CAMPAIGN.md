# SRTC efficiency campaign — 1D forward MC + 3D adjoint MC

**Goal:** raise the figure of merit `FOM = 1 / (σ_rel² · T_wall)` of the two
production engines by ≥10× on the flagship workloads **without moving any
physics answer**: every phase must keep the physics reference suites green
(`reference_adjoint_dose` incl. the LIVE deep-electron target, `reference_dose_depth`,
`reference_slab_spectra`, `reference_oltaris_spectra`, `adjoint_regression`), and
mechanical phases must additionally prove **bit-identical results at fixed seed**.

Companion to `docs/ADJOINT_FIX_STRATEGY.md` (accuracy campaign, 2026-07:
phases 0–3d landed; this campaign must not regress those results).

## Accuracy contract (checked every phase)

1. **Mechanical phases (E1, E2a):** fixed-seed output identity — the flagship
   workloads' dose values byte-compare against the pre-phase run. No statistical
   argument needed.
2. **Sampling-change phases (E2b, E3, E4):** same expectation, different RNG
   stream — validated by (a) all physics reference bands green, (b) the FOM
   harness's dose agreeing with the baseline within 2σ of combined statistics,
   (c) 5-seed spread of the deep-electron target unchanged or tighter.
3. FOM measured single-config (fixed `--jobs`), reporting wall time, dose,
   batch-statistics relative error, and FOM; committed as JSON so gains are
   auditable per phase.

> ⚠ **The committed `bench_fom/*.json` baselines are stale as an accuracy gate.**
> Every one records `W1_1d_forward_ae9_electron = 18.3615`; current code gives
> **30.43**, a 65 % shift. W1 is 1D forward transport and touches no geometry
> code — this is the forward-electron physics that landed since (Landau
> collision straggling and the S-ratio recalibration), not a regression. But the
> accuracy contract above says mechanical phases "byte-compare against the
> pre-phase run", and against these files everything now looks catastrophically
> broken. Until they are re-baselined, validate a change with a **same-code
> A/B** — run the harness with the change reverted in the working tree and
> compare the two JSONs — rather than against a committed baseline. That is how
> `cf6024b` was gated.

## Measured baselines (2026-07-15, 96-core, post PR #118)

| workload | config | wall | peak RSS |
|---|---|---|---|
| W1 1D fwd AE9 e⁻ Al | dose-depth-curve, 1/5/10 mm, 4 000 hist/bin | 9.93 s | 60 MB |
| W2 1D fwd AP9 p Al | same | 0.38 s | 59 MB |
| W3 3D adjoint deep e⁻ | 10 mm AE9, 1 000 hist (FixedPerBin × response groups) | 8.46 s | 707 MB |
| W4 3D adjoint p pinned | 1+10 mm AP9, 200 hist | 4.90 s | 1.22 GB |

Notable ratios: 1D electron histories cost ~26× proton histories (CSD step
count on the fine mesh). Adjoint memory 0.7–1.2 GB is out of proportion to the
workload (coupled 600-group data + per-depth reload suspected). Hardware `perf`
is locked down on this host (`perf_event_paranoid=4`); profiles below are from
code inspection + scaling runs — E0 adds cycle-accurate numbers if the sysctl
is opened (`sudo sysctl kernel.perf_event_paranoid=1`).

## Hot spots (code inspection, verified line references)

1. **Per-collision / per-step `std::env::var` reads** (`src/mc3d/track.rs`:
   `SRTC_ADJ_FORCED_CONV` per collision; `SRTC_E_CSD_MEASURE` +
   `SRTC_ADJ_MEASURE_WINDOW` per CSD group-crossing; `SRTC_ADJ_CONV_MEASURE`,
   `SRTC_ADJ_G_MEASURE`, `SRTC_ADJ_CONV_BOOST` at conversion sites). Each is a
   global-lock + string lookup in the hottest loops — introduced during the
   accuracy campaign, trivially cacheable (`OnceLock<bool>` read once per
   process).
2. **`reactive_mass` is O(n_total = 600)** (`src/mc3d/mgxs.rs:603`) and runs
   ~3–4× per collision (σ_scatter → once, sample_collision → once,
   forced-conversion `reactive_macroscopic_cm1` → once, sample_cross/same
   out-group → `sample_out_group` another full 600-scan **plus a `Vec`
   allocation per call** (`mgxs.rs:644`)). All of it is static per
   `(material, mode, group)` — precomputable once per run.
3. **FixedPerBin uniform response-bin allocation** (3D adjoint): every response
   group gets the same history count although the folded contribution spans
   orders of magnitude; most histories are spent where they contribute ~nothing.
4. **1D electron stepping**: per-step log-search interpolation of stopping
   power + fine-mesh CSD stepping dominates the 26× electron/proton cost gap.
5. **Memory**: `MultigroupData` appears to be reloaded per sweep depth
   (0.7–1.2 GB peaks) — audit and share one load per process.

## Phases

### E0 — FOM harness + committed baselines (prereq)
`tests/bench_fom.rs` (env-gated `SRTC_BENCH=1`, `#[ignore]` by default): runs
W1–W4 at fixed seed/jobs, computes batch-statistics σ_rel and FOM, writes
`tests/comparisons/bench_fom/<git-sha>.json` and prints a table. Commit the
post-#118 baseline JSON. (Optional: enable `perf` and attach flamegraphs.)

### E1 — zero-risk mechanical wins (target 1.3–2×, bit-identical)
- Cache all hot-loop env flags in `OnceLock` statics (one read per process).
- Remove the per-call `Vec` in `sample_out_group` (iterate twice or reuse a
  thread-local buffer).
- Hoist repeated `xs.as_multigroup()` / `matrices()` map lookups out of the
  collision block.
- Audit `MultigroupData` loads per sweep (share one instance; expect the
  1.2 GB peak to drop toward ~300 MB).
Gate: byte-identical W1–W4 doses at fixed seed + FOM table.

### E2 — precomputed transfer tables (target 3–10× on 3D MG)
- **E2a (identical sampling):** per `(material, mode, group)` precompute
  `same`, `cross`, and the *ordered cumulative* arrays that
  `sample_out_group` currently rebuilds per collision. Same traversal order ⇒
  same RNG consumption ⇒ bit-identical gate as E1.
- **E2b (alias tables):** replace linear CDF walks with O(1) alias sampling
  (changes RNG mapping — statistical gate). Also precompute μ̄/Legendre
  sampling tables per transfer.
Expected to dominate: collisions drop from ~2 400 × 600-element scans per
history to O(1) lookups.

### E3 — adjoint history allocation (target 2–5× FOM on deep targets)
Replace uniform FixedPerBin with **two-stage adaptive allocation**: a 10 %
pilot pass measures per-response-bin contribution variance, the remaining 90 %
of histories are allocated ∝ σ·√cost per bin (Neyman allocation), with weights
corrected so the estimator stays unbiased. Guardrails: reference bands + 5-seed
deep-target spread. (The Phase-3b moment instrumentation already provides the
per-bin variance hooks.)

### E4 — 1D electron stepping (target 2–4× on W1)
- Memoized stopping-power segment per particle (electrons cross interpolation
  segments slowly — cache the last index instead of a fresh log-search each
  step).
- Adaptive CSD step: cap energy loss per step at a fraction of the local group
  width instead of a fixed fine step everywhere.
- Spectrum-bin importance sampling for steep source spectra (AE9 soft bins
  dominate cost but not dose).
Gate: reference_dose_depth + slab spectra bands; FOM on W1/W2.

### E5 (stretch) — deep-shield importance maps
Depth-graded weight windows for the adjoint (importance ∝ measured
transmission), and a track-length source-fold estimator. Only if E2/E3 leave
the deep-electron FOM short of the 10× goal.

## Results

### E0 + E1 (2026-07-15, PR pending)

E0 harness landed (`tests/bench_fom.rs`, `SRTC_BENCH=1` + `--ignored`; JSON per
git-sha under `tests/comparisons/bench_fom/`). E1 mechanical wins:

- all hot-loop env flags cached in a `OnceLock` (`hot_env()`, track.rs) — they
  were read per collision / per CSD crossing;
- `sample_out_group` rewritten as a two-pass CDF walk with no per-call `Vec`
  (identical RNG consumption);
- the spherical harnesses cloned the caller's `PhysicsTables` instead of
  re-reading HDF5 per depth (3 sites).

| workload | FOM before | FOM after | gain |
|---|---|---|---|
| W1 1D fwd AE9 e⁻ | 7.92e3 | 8.24e3 | 1.04× (noise) |
| W2 1D fwd AP9 p | 1.38e5 | 1.40e5 | 1.0× |
| W3 3D adjoint deep e⁻ | 1.35e2 | **3.68e2** | **2.7×** |
| W4 3D adjoint p | 5.83e1 | **2.45e2** | **4.2×** |

Gate: W1–W4 batch doses byte-identical to the pre-E1 baseline at fixed seeds;
full physics tier green. **Finding:** the 1D proton engine is intermittently
non-deterministic run-to-run (one batch of eight differed between identical
binaries — order-dependent float reduction suspected); logged as an E4 work
item (deterministic reduction), it predates this campaign.

### E2a (2026-07-15) — precomputed transfer tables, all materials at run start

Per user directive, `MultigroupXs` now precomputes at construction — for **every
material in the loaded library** (compendium mixed materials included) × both
transport modes × every group — the same/cross-block P₀ sums and the cumulative
transfer CDFs in ascending `to`-order (the exact on-the-fly traversal order).
`reactive_mass` becomes a lookup; `sample_out_group` becomes one `gen` + a CDF
binary search. Tables rebuild on `with_material` inserts. Cost: one O(n²) pass
per material×mode at startup (~ms), ~10 MB for 4 materials.

| workload | FOM baseline | E1 | E2a | total gain |
|---|---|---|---|---|
| W3 3D adjoint deep e⁻ | 1.35e2 | 3.68e2 | **6.10e2** | **4.5×** |
| W4 3D adjoint p | 5.83e1 | 2.45e2 | **3.23e2** | **5.5×** |
| W1 / W2 1D forward | — | — | — | ~1× (untouched) |

Gate: W1/W3/W4 batch doses byte-identical to the pre-E1 baseline; physics tier
green. **W2 finding sharpened:** the 1D proton dose flips coherently between two
whole-run values across processes — per-process `HashMap` iteration order
(SipHash `RandomState`) somewhere in the proton path is the suspected mechanism
(fix candidate: `BTreeMap`/seeded hasher — E4).

### E3 (2026-07-15) — Population adjoint: parallel wins, adaptive IS refuted

Two findings, one of each kind:

1. **Adaptive importance sampling over response groups = NEGATIVE RESULT.** The
   two-stage Neyman scheme (pilot ∝ response → q = 0.9·q_Neyman + 0.1·q_resp,
   unbiased by construction) measured FOM 588 → **75** on W3: with heavy-tailed
   per-history scores, tiny-pilot second moments mis-rank the groups and the
   R/q weights amplify exactly the tails the pilot missed. Kept **opt-in**
   (`SRTC_ADJ_ADAPTIVE=1`) for smooth-response problems; the FixedPerBin
   variant (stage-2 weight `response·n_hpg/n_g`, ≥1/group) ships alongside
   with the same default-off caveat.
2. **Parallel Population sampling = the win.** The sequential Population loop
   now runs on the births machinery: groups drawn ∝ response from the caller's
   RNG (deterministic), histories executed across workers at the same ΣR
   weight — the identical estimator, only worker RNG streams differ. The
   spherical harness gains `n_jobs = available cores` (`SRTC_SPHERE_JOBS`
   overrides).

| workload | FOM baseline | E1 | E2a | E3 | total gain |
|---|---|---|---|---|---|
| W3 3D adjoint deep e⁻ | 1.35e2 | 3.68e2 | 6.10e2 | **1.65e3** | **12.2× — campaign goal met** |
| W4 3D adjoint p | 5.83e1 | 2.45e2 | 3.23e2 | **3.83e2** | **6.6×** |

Side effect: the full `reference_adjoint_dose` suite dropped 34.6 s → **4.9 s**.
Gates: statistical (estimator changed) — full physics tier green, live deep
target green, deep 3-seed spread unchanged (0.90/1.25/1.32), W3/W4 doses within
2.2σ of baseline.

### E4 (2026-07-15) — 1D determinism fixed; per-history tally allocation hoisted

The identity-gate finding is fully resolved — TWO nondeterminism sources in the
1D engine, both fixed:

1. **Scheduler-dependent float reduction:** `TransportEngine::run` combined
   per-history tallies with rayon `reduce` (nondeterministic tree order).
   Now: fixed-size chunks (`par_chunks`), ordered `collect`, sequential fold —
   bit-stable regardless of thread scheduling.
2. **Per-process reaction-channel order:** `HadronicTables` built each
   `(projectile, target)` channel list by iterating a `HashMap`, so the order
   followed the per-process SipHash seed; reaction sampling walks that list
   with RNG → the bimodal whole-run dose flips. Channel lists are now sorted.

Verified: 6/6 identical W2 doses across repeat runs (previously flipping).
Bonus: `run_one_history` no longer allocates spectrum-tally vectors per
history — accumulators are per-chunk.

FOM effects neutral-to-noise (W1 7.6e3, W2 1.3e5, W3 1.15e3, W4 2.4e2 — W3/W4
wobble is machine noise at these <1 s walls). Physics tier green. **Remaining
E4 item (open):** the 26× electron-vs-proton per-history cost in the 1D
stepping loop — needs cycle profiling (`perf_event_paranoid` unlock) to
attribute between stepping and the photon cascade before optimizing.

## Accuracy audit (2026-07-15, closing E4 — PR #123)

Recomputed baselines at the final campaign state (bench JSON
`tests/comparisons/bench_fom/bc3c30d.json`; audit finalized in the E4 merge
commit). **Dose identity vs the pre-campaign baseline `3fe0b42`:**

| workload | baseline dose | final dose | verdict |
|---|---|---|---|
| W1 1D fwd AE9 e⁻ | 1.83615e1 | 1.83615e1 | **byte-identical** |
| W2 1D fwd AP9 p | 4.45478e0 | 4.45506e0 | deterministically pinned (the two values were the pre-existing bimodal HashMap-order modes, 0.006 % apart; canonical channel order now fixes one) |
| W3 3D adjoint deep e⁻ | 2.82518e0 | 2.82518e0 | **byte-identical** |
| W4 3D adjoint p | 2.22603e0 | 2.22603e0 | **byte-identical** |

Audited FOM (same-physics, deterministic default path): W1 7.8e3 (1.0×) ·
W2 1.36e5 (1.0×) · W3 **6.2e2 (4.6×)** · W4 **3.3e2 (5.7×)**. Full physics
tier green; sequential-mode reference pins reproduce the Phase-3d values
bit-for-bit (proton 0.380/0.667).

**Audit finding → parallel Population demoted to OPT-IN** (`SRTC_ADJ_PARALLEL=1`):
with high-statistics cross-checks, the parallel worker path agreed with the
sequential estimator for electrons (1.7σ) and for the W4 5 mm proton after the
birth-species fix (1.4σ), but still diverges for proton responses at the
1/10 mm reference pins (0.211/0.438 vs 0.380/0.667) — a residual behavioral
drift between `run_history_worker` and `run_history` to be root-caused before
the parallel path (and its 12×/6.6× FOM) can be the default. The audit also
caught and fixed a REAL pre-existing bug in the parallel births machinery:
every response group was birthed as the primary species (the neutron block of
a proton response transported as protons; 4.4σ dose shift) — now per-group
species, matching the sequential/validated semantics.

### Parallel-path root cause closed (2026-07-16)

The E4-audit "worker-path divergence" was **root-caused to statistics, not
code**: an 18-seed A/B on the 10 mm proton pin gives SEQ 0.572 ± 0.009 vs PAR
0.552 ± 0.009 (**1.6σ**); per-birth-group mean scores match; spectrum-vs-diag
sums are exactly consistent in both modes; electrons and 5 mm protons agree at
high stats. The dose is carried by ~6 high-E birth groups (~150 births each at
20 k histories), so 200–3 000-history draws swing ±10–20 % — the original
"failures" were single draws against bands calibrated on the other stream's
seed-1 values. (The one REAL defect found by this line of inquiry — all
parallel births transported as the primary species — was fixed in the E4
audit.)

Landed: `SRTC_ADJ_PARALLEL` **default ON** (opt-out `=0`), restoring
W3 FOM ≈ 1.06e3 at the honest converged statistics (≈ **8× cumulative**; the
12× figure was measured against the lower-statistics baseline configuration).
Reference pins hardened against single-draw noise: 1 000-history floors +
bands re-centered on 18-seed means (p 0.20–0.45 / 0.40–0.75), deep-electron
5 000-history floor. Side discovery recorded in the accuracy campaign: the
deep-electron ratio converges to ≈ 1.32 (Phase-3d's 1.02 was a favorable
draw) — see docs/ADJOINT_FIX_STRATEGY.md.

## Execution notes

- One PR per phase, each with: the FOM table (before/after), the accuracy-gate
  evidence, and updated baseline JSON.
- Phases are ordered by (risk × leverage); E1+E2a are safe to land quickly,
  E2b/E3/E4 carry statistical gates.
- Out of scope: GPU/SIMD ports, viewer/server performance.

## M1 — memory pass (2026-07-26)

A dedicated allocation/retention audit across the calculation and display
paths; all physics reference suites green after the changes (lib 303,
`adjoint_regression`, `reference_adjoint_dose` 5/5 pinned+target bands at the
same ratios). Landed:

**Transport hot loop (src/mc3d):**
- Detector per-history snapshot churn eliminated (`detector.rs`): `snap_* =
  x.clone()` → `copy_from_slice` into the retained buffer, and the per-history
  delta Vecs folded in place via `HistoryBatchStats::record_history_delta`
  (bit-identical math; equivalence unit-tested in `variance.rs`). Was ~6 fresh
  4.8 kB allocations per history per bank at 600 groups (~60 M allocations /
  ~290 GB allocator traffic over 10 M histories).
- `mgxs.rs`: per-scatter-event `Vec` allocations for Legendre moments/coeffs →
  stack buffers (`MAX_MOMENTS = 8`, Vec fallback above); `SRTC_ADJ_HADRON_MU`
  env read (process env lock + String per adjoint hadron collision) → cached
  `OnceLock`, mirroring `track.rs::hot_env`. `SRTC_MC3D_NO_SAFETY` (read per
  history AND per secondary) moved into `hot_env`.
- Multigroup library sharing: `MultigroupData.materials` is now
  `Vec<Arc<MultigroupMatrices>>` and `MultigroupXs` holds `Arc`s — engines no
  longer deep-copy ~tens-of-MB-per-material matrices (was ~161 MB duplicated
  per engine build, ×4 for the per-species adjoint passes). Sampling-table
  CDFs `shrink_to_fit` (up to 2× push-doubling slack over
  O(materials·modes·n_total²) entries).
- Per-history particle stack hoisted and reused (sequential + worker paths in
  `workflow.rs`), matching the 1D engine's existing pattern.
- Track export (`track.rs`/`workflow.rs`/`main.rs`): the tens-of-MB track dump
  was built as a full `serde_json::Value` DOM plus a deep copy of every point
  plus one pretty `String` (~10× the payload transiently). Now streams via
  typed serde (`write_tracks_json`) through a `BufWriter`; no point clones.
  Output schema unchanged (shape tests in `track.rs` still pass).

**Viewer server (crates/viewer-server):**
- Job registry now evicts terminal jobs beyond `SRTC_JOB_HISTORY_CAP`
  (default 50), oldest-first, never touching running jobs (`jobs.rs`; 4 unit
  tests). Previously every job's result JSON + up to 200 kB of log lived for
  the process lifetime.
- The tens-of-MB `tracks.json` / `tally.json` parses moved off the Tokio
  workers into `spawn_blocking` (they stalled the whole server).
- STEP mesh caches bounded (`scene.rs`): `SELECTIONS` evicts stale-mtime
  generations of the same path on re-import (was a monotonic leak);
  prototype cache is a 12-entry LRU; `MeshDisplay/SceneModel` share prototypes
  via `Arc` instead of deep-copying (vertex data was resident 3×). JSON shape
  cemented by test.

**Web viewer (web/):**
- Track retention re-keyed per run (`trackBuffer.ts`): batches REPLACE the
  previous run instead of appending forever; idempotent `(runId, batchId)`
  delivery fixes a remount loop that re-appended the same job's tracks on
  every Adjoint-tab visit; discard wired to the legend ✕ (mirrors the
  spectra-on-demand lifecycle) and a 2 000-track hard cap backstops it.

Remaining (deliberately deferred, in impact order): typed/streaming parse of
track dumps in the server (currently still a full `Value` inflate, just off
the async workers); HTML report export builds ~4 simultaneous copies of the
stringified scene (`App.tsx` — strip `mesh_protos`/render arrays from the
report payload); mesh geometry ships as JSON number arrays (3–4× wire blowup,
retained in JS alongside the GPU copy — binary side-channel would fix); voxel
mesh path has no triangle budget unlike prototypes; `DetectorBank` clone per
rayon worker (×2 with the HI bank) is inherent to the reduce pattern but the
HI bank could be lazy.

## P2 — engine audit after CH-MS went default (2026-11-24, branch `perf/engine-speedup`)

Audit only: nothing below is implemented yet. Profiles are sampled stacks (gdb
driven by SIGINT, since `perf_event_paranoid=4` still locks hardware perf);
shares are of active transport samples and carry a few points of sampling
noise. Estimated gains are read off those shares, not measured.

### Matched timing against Geant4

Mono 5 MeV e⁻, 5 mm Al sphere, 0.5 mm Si detector, 200 000 histories, **one
thread each**: SRTC 3D forward 18.5 s, Geant4 `sphere_dose` (FTFP_BERT_EMZ)
24.5 s. Per history per core the forward engine is already at parity. The
perceived gap is everything around that:

| measurement | result |
|---|---|
| 3D forward, 800k histories, `SRTC_JOBS` = 8 / 32 / 96 | 69.3 / 68.8 / 68.9 s wall, user = wall |
| `srtc mc3d` adjoint demo, 10 / 1000 / 10000 histories-per-bin | 9.7 s wall each (27.9 s cold cache) |
| AE9 10 mm adjoint, 50k histories, 96 threads | 5.3 s wall, 8.7 s CPU |

### Findings, ranked

| # | where | what | evidence | est. gain | risk |
|---|---|---|---|---|---|
| 1 | `workflow.rs` `run_pure_forward` (1563), `run_spherical_exterior_forward` (1662), forward leg of `run_adjoint_surface_forward` | **3D forward is single-threaded.** Only the adjoint has `par_chunks` paths (550–634). Geant4 runs the same case on every core | scaling table above | up to ~cores× on forward | RNG stream changes (seed per history, as the adjoint parallel arm does) → statistical gate, re-pin fixed-seed tests |
| 2 | `srtc-data/src/multigroup/generate.rs:202–248`, `src/adjoint/data.rs:37`, `src/main.rs:4415/4429` | **`multigroup_coupled.h5` is fully read and gunzipped 3–4× per process** (`energy_groups_from_library`, `multigroup_covers_materials`, `MultigroupData::load`, …), every material each time, plus a SHA-256 of the tree and `PhysicsTables::load` | 36% of demo wall in `H5Dread`/`inflate`, 5.6% SHA-256, 7% tables; wall independent of history count | ~9 s → ~2 s fixed cost per run (every viewer job pays it) | low, but `generate.rs`/`hdf5/` live under `srtc-data/src` — **editing them disowns the library** (184 MB rebuild). Do the read-once/caching on the `src/` side, or batch with another data change |
| 3 | `track.rs` ~660–680 (proton MSC) → `electron_msc::msc_split` → `sr_eta_from_mubar` | 90-iteration bisection with a `ln` per iteration, **every flight step**, for a quantity fixed per (material, group) | 28.5% of demo wall = ~65% of its transport | ~2.5× on proton/Highland-path transport | bit-identical if cached per (material, group) |
| 4 | `track.rs` 596–635 `moliere_msc_split` | Molière+Mott split recomputed per electron step (element loop, `cbrt`, logs); depends on energy only through the group if evaluated at group energy | 6–8% forward e⁻ | ~1.06× | tiny shift if tabulated on the group mesh rather than at the exact energy; statistical gate |
| 5 | `mgxs.rs:1335` `nearest_group` | linear scan of up to 200 group energies per call, called per CSD step via `group_of_energy_for` | 11–13% forward e⁻, 8% adjoint | ~1.1× | bit-identical with binary search + neighbour compare (watch exact ties) |
| 6 | `mgxs.rs:207–262` `sample_mu_from_moments` | `legendre_max` evaluates the series 67× per sampled angle, then rejection-samples (≤128 tries, `p_l_all` each) | 10% forward e⁻ | ~1.1× | precomputed `f_max` per (material, mode, group pair) is bit-identical; a tabulated CDF is not |
| 7 | `geometry.rs:228` `walk_crossings` + `track.rs:775–797` | per-query `BinaryHeap` + SmallVecs built even for a two-sphere scene; `Instant::now()` twice per step; `which_region` linear find | `distance_to_boundary` 23–29% of transport on a 2-surface geometry; `Instant` 8% in one sample set | ~1.15–1.25× | fast path for all-quadric regions is bit-identical if tie order is kept |
| 8 | `track.rs:24–30` `GEOM_STATS_*` | five process-global atomics `fetch_add`ed every step by every worker → one cache line bouncing across all threads | not visible single-threaded; cost appears only when #1 lands or in 96-thread adjoint | unknown until measured in parallel | none (thread-local counters, summed at end) |
| 9 | `mgxs.rs:582–590`, `tables.rs:21–23` | `HashMap<usize,…>` / `HashMap<(ParticleKind, MaterialKind),…>` with SipHash looked up per step (`materials`, `densities`, `sampling`, `brems_discrete`, `stopping_curves`) | 5.5% forward e⁻, ~8% adjoint (sip + hashbrown) | ~1.06× | bit-identical (dense `Vec` by material id) |
| 10 | `tables.rs:243` `stopping_power` via `mg_csd_cm1` | hash lookup + log-search interpolation per CSD step | 8% forward e⁻ | ~1.06× | bit-identical if the search is replaced by an index hint; a per-group table is not |
| 11 | adjoint variance (not CPU) | deep AE9 adjoint is decided by a handful of high-weight photon histories; `SRTC_ADJ_CONV_SPLIT` moves Fe 10 mm 0.011 → 0.157 (k=4) → 0.023 (k=16) | `ELECTRON_ADJOINT_CHMS_LOG.md` M10 | FOM, not wall | this is the accuracy campaign's open item — a real FOM gain needs the weight tail tamed at its source |

Order to land: **1** (largest by far for forward users), **3 + 5 + 9** together
as one bit-identical mechanical PR, **2**, then **6/7/10**, and **8** measured
once the forward is parallel. The committed `bench_fom` baselines are stale
(see the warning at the top), so each needs a same-code A/B.

### P2 results (2026-11-24)

Landed: findings 1, 2, 3, 5, 9, the bracket half of 10, and the timer/atomic
half of 7 and 8. Not landed: 4, 6, the geometry fast path of 7, 11.

| workload | before | after |
|---|---|---|
| forward mono 5 MeV e⁻ sphere, 200k histories, 1 thread | 18.5 s | 12.8 s (same numbers) |
| same, 800k histories × 2 depths, 96 threads | 55.5 s (sequential) | 3.6 s |
| `mc3d` 100 MeV proton pencil example, 20k histories, end to end | 14.5 s | 2.7 s at `--jobs 96` (transport 8.3 s → 0.28 s) |
| `mc3d` adjoint demo, end to end | 9.7 s | 3.6 s (same numbers; transport 3.68 → 1.10 s CPU) |
| AE9 forward sphere probe, 6 depths × 20k/bin | 11 min 6 s | 23 s with `SRTC_SPHERE_FWD_JOBS=96` |

**Mechanical changes — results unchanged.** Eight reference suites
(`reference_dose_depth`, `reference_adjoint_dose`, `reference_fe_w_dose_depth`,
`reference_forward_3d`, `reference_slab_spectra`, `reference_oltaris_spectra`,
`deterministic_raytrace`, `heavy_ion_oltaris`) print the same 5-digit values
before and after; `nearest_group_matches_the_linear_scan` and
`bracket_search_matches_the_full_scan` hold the two searches to the scans they
replaced, bit for bit.

- `electron_msc::sr_eta_from_mubar` memoised per thread on the μ̄ bit pattern.
- `mgxs::group_of_energy_for` binary-searches a mesh verified monotone at
  construction (`blocks_monotone`), linear scan otherwise.
- `interpolate_logx_linear_y_sorted` starts its window scan at the bracket.
- `fxhash::FxBuild` on the per-step maps in `MultigroupXs` and
  `PhysicsTables::{stopping_curves, electron_transport}`.
- `geometry::walk_stats_enabled()` — no `Instant` readings or shared atomics per
  step unless `SRTC_GEOM_STATS` is set.
- `run_mc3d_command` reads `multigroup_coupled.h5` once instead of five times
  when the library already covers the geometry (`multigroup_library_covers`);
  no `srtc-data/src` edit, so no library is disowned.

**Parallel forward — a different sample, same expectation.**
`WorkflowRunner::run_pure_forward` now runs every forward source kind over
rayon when `n_jobs > 1`, unless tracks are being recorded or tally checkpoints
written (those stay sequential). Histories are cut into `4 × n_jobs` contiguous
chunks (fewer if mesh tallies would exceed ~2 GB of per-chunk copies), each with
its own ChaCha8 stream and a zeroed `DetectorBank`, merged in chunk order by the
new `DetectorBank::merge_tallies` — which carries every raw accumulator, where
the adjoint's `merge_history_stats` carries only the per-history statistics.
Fixed by (seed, job count); independent of scheduling.

Evidence that it is unbiased:

- `forward_3d_normalization::parallel_forward_reproduces_the_sequential_tallies`
  — a deterministic pencil beam in a void must give the same volumetric flux,
  flux², score count and mesh voxels at 1 and 6 jobs, to 1e-9.
- 100 MeV proton pencil example, dose MeV/g: sequential 3.941 / 3.957 (seeds
  1 / 2, ±0.006), parallel 3.934 / 3.953.
- AE9 forward sphere ÷ Geant4, sequential vs six parallel samples (job counts
  96/80/64/48/40/32): 0.5 mm 1.102 vs 1.090–1.112; 1 mm 1.048 vs 1.016–1.105;
  2 mm 0.998 vs 0.984–1.078; 3 mm 1.057 vs 1.031–1.112; 5 mm 0.992 vs
  0.952–1.099.

Two things that run showed and this campaign did not fix:

- The probe's printed standard error is about **half** the real sample-to-sample
  spread (3 mm: printed 0.011–0.014, six samples scatter with σ ≈ 0.028).
- 96 threads cost 2.4× the CPU of one for the same histories (134 s vs 55 s
  user). Wall time is still 15× better, but scaling is far from linear —
  allocator traffic and hyperthreads are the first suspects; unmeasured.

`srtc mc3d` picks the parallel arm up through `--jobs` (default: all cores), so
**a forward `mc3d` run at fixed seed now returns a different sample than it did
before**; `--jobs 1` reproduces the old one. The sphere harnesses stay
sequential unless `SRTC_SPHERE_FWD_JOBS` is set, so their baselines are
untouched. The forward legs of `adjoint_surface_forward` and `surface_coupled`
have their own loops and are still sequential.

## P3 — adjoint on CAD decks with many detectors (2026-11-27)

Measured on the Scania all-parts deck (560 mesh instances, 2.1 M triangles, AP9
protons, `detector-report`, 96 threads on 48 physical cores). Profiles are gdb
stack samples with the debugger as parent (`ptrace_scope=1` blocks attaching).

| change | measurement | output |
|---|---|---|
| Tally bank holds only the detector a pass is born from (`adjoint_point_species_spectrum`) | 100 detectors × 400 histories/group: 1073 s → 344 s wall, 81 757 → 19 559 CPU-s | byte-identical |
| Per-thread memo of the last 8 exact winding-containment answers (`TriMesh::contains`) | 1 detector × 2000/group: 24.4 → 21.0 s wall, 1258 → 1005 CPU-s | byte-identical |
| Both | 100 detectors × 400: **1073 s → 279 s wall (3.9×), 81 757 → 15 723 CPU-s (5.2×)** | byte-identical; all 124 ledger ratios unchanged |

**Follow-up the same day.** Leaf triangles' solid angles are summed with one
`atan2` per leaf (the argument of the product of `den + i·num`, counting passes
through ±π) instead of one per triangle: 100 detectors × 400 goes 279 s →
**264 s wall, 15 723 → 14 911 CPU-s**, byte-identical, all 124 ledger ratios
unchanged; `leaf_solid_angle_matches_the_per_triangle_sum` holds it to the plain
sum. Probes per boundary query measured at **1.02** (`SRTC_GEOM_STATS=1` on
`detector-report`), so no probe is wasted — the remaining cost is the
evaluation itself (~34 µs each).

**Tried and removed: reusing an answer between the two post-crossing probes.**
`region_ahead` probes 1e-10 cm past the walk's own probe; reusing the mesh's
answer when no triangle lies between the points saved 7% CPU but changed one
detector in 100 (its neutron column, 1.1%), and restricting reuse to answers
0.05 clear of the 0.5 threshold did not restore identity. A ray test over a
1e-10 cm segment at coordinates of hundreds of cm is inside ~100 ulp and cannot
be trusted to see a triangle; a rule resting on it is not sound.

**The bank.** Every point detector in the deck went into each pass's
`DetectorBank`, which is snapshotted and differenced on every history
(n_groups per detector): per-detector CPU was 180 s in an 8-detector deck and
818 s in a 100-detector one for identical physics, and grows with the deck.

**The memo.** One `which_region` asks the same (mesh, point) question more
than once — the part's own cell, then the vacuum cell's complement of every
part — and a probe just past a crossing always lands in a boundary voxel, where
the answer is the hierarchical winding sum.

**Tried and dropped.** Dealing births round-robin across workers (contiguous
group-ordered chunks looked unbalanced: 62% of thread samples parked) raised CPU
1235 → 1501 s with no wall change. The machine is 48 cores × 2 threads; "52 of
96 effective" was the physical cores already saturated. Gating the containment
timers behind `SRTC_GEOM_STATS` was not measurable (kept, harmless).

**What is left**, from the post-change profile of active samples: exact winding
containment in `distance_to_boundary`'s probes 33%, in `region_ahead` 8%, other
containment ~19%, `safety_distance` ~17%, ray intersection ~13%. The winding
test runs only for parts the importer flagged non-watertight. Cutting it further
means resolving a crossing from the triangle hit rather than a point probe — a
correctness change, not a mechanical one. Fixed cost per run is ~6 s (mesh and
library load), serial.

## P4 — startup, raytrace arithmetic, nearest surface (2026-12-24)

Changes chosen for giving the same results to the last bit. Measured on a
48-core machine with the 79-material JENDL-5 library; "truck" is a 560-part CAD
assembly, one point detector.

| run | wall before | after | CPU before | after |
|---|---|---|---|---|
| raytrace, Al sphere | 9.8 s | 2.3 s | 7 s | 2 s |
| raytrace, truck, 2,592 rays | 18.0 s | 7.0 s | 408 s | 179 s |
| raytrace, truck, 64,800 rays | 58.2 s | 24.0 s | 4,204 s | 1,778 s |
| adjoint protons, sphere | 13.6 s | 4.5 s | 24 s | 19 s |
| adjoint protons, truck | 25.6 s | 14.1 s | 346 s | 284 s |
| adjoint electrons, truck | 61.8 s | 41.8 s | 501 s | 397 s |

- **`hadronic.h5` reader** (`physics/hadronic/library.rs`). The old route built
  13 million rows, each owning two `String`s, then grouped them by those
  strings. The new one groups by the integer codes the file already stores.
  Peak memory of a sphere raytrace: 3.9 → 0.7 GB. `matches_the_row_reader` holds
  every number equal to the old route's. The reader is on the `src/` side:
  editing `srtc-data/src` disowns every built library.
- **Library hash alongside the load** (`srtc mc3d`). Both take seconds; nothing
  loaded is used until the hash has passed, and a mismatch is still refused.
- **Winding grid in parallel** (`TriMesh::build_winding_voxel_grid`): one large
  part was evaluated on one thread.
- **Raytrace energy grid**: the logs of its bin edges, and the fine bins under
  each coarse one, are worked out once instead of per bin per path step.
- **Nearest surface** (`TriMesh::distance_to_surface_within`): each part's
  search starts from the nearest distance found so far, not from infinity.

Not taken here because results move: surface-area triangle trees (dose +0.1%),
smaller work chunks (another random sample), and resolving the next part from
the triangle hit (a correctness change; see P3).

## P5 — triangle trees, work batches, mesh loading (2026-12-24)

Default `--jobs` (80) on a 48-core, 96-thread machine. "Truck" is 560 parts,
"assembly" 1,680; doses are the mean of 10–12 seeds before and after.

| adjoint run | wall before | after | CPU before | after | dose after / before |
|---|---|---|---|---|---|
| Al sphere, protons | 4.1 s | 3.7 s | 22 s | 26 s | 1.000 ± 0.001 |
| truck, protons | 12.5 s | 8.4 s | 376 s | 278 s | 1.001 ± 0.002 |
| truck, electrons, 2,000/group | 62.3 s | 26.0 s | 1,854 s | 1,550 s | 1.11 ± 0.14 |
| assembly, protons | 28.6 s | 9.1 s | 335 s | 378 s | 0.996 ± 0.007 |
| assembly, electrons | 23.4 s | 7.4 s | 283 s | 268 s | 0.999 ± 0.033 |

- **Work batches** (`workflow.rs::adjoint_chunk_len`, `parallel::run_in_order`).
  Births are ordered by energy group, so one batch per job left most threads
  waiting for the slowest. An adjoint pass is now cut into up to 1,024 batches
  that threads take in turn. The number depends only on the births: any
  `--jobs` above 1 gives the same answer for a seed (it used to give another
  sample for each value), and no more than `--jobs` threads work at once. This is not
  the round-robin dealing dropped in P3, which kept one share per worker.
- **Triangle trees** (`TriMesh::split`) are cut where box area × triangle count
  is least, not at the median. Containment of parts that are not watertight can
  change within the approximation of the winding sum: against an exact sum on
  88,000 points around the truck's 22 such parts, 13 fell on the wrong side
  (11 with the median trees).
- **Mesh loading** (`mesh_io::load_trimeshes`). Every placed part reopened the
  artifact and reread its whole instance table. Read once, the assembly's
  startup goes 16.6 → 3.9 s, with identical results.


## P6 — library loading for adjoint reports (2026-12-27, issue #126)

`srtc detector-report` (what the Python package's `srtc.adjoint` runs) read
every material of `multigroup_coupled.h5` and then built sampling tables for
each of them, once per detector and source. Two detectors, protons and
electrons, 200 histories per group, two-material model, 79-material library,
`--jobs 16`:

| | wall | peak memory |
|---|---|---|
| before | 41.7 s | 7.7 GB |
| geometry's materials + Al only (`MultigroupData::load_only`) | 4.6 s | 0.9 GB |
| the same request to a running `srtc worker`, second time on | 1.7 s | — |

Reports are byte-identical in all three. `srtc mc3d` already read selectively;
it now shares `load_only`.

- **`srtc worker`** (`src/worker.rs`) turns on the per-process library cache
  and serves commands from standard input, so only the first run reads a
  library. The multigroup cache is per material (`library_cache::cached_part`),
  so a long-lived worker holds what its runs used and no more. Python:
  `Engine(keep_loaded=True)`; 12 short adjoint runs 40 s -> 12 s.
- **What is left per run in a worker** (one history, one source): ~0.08 s
  cloning the cached pointwise tables, and ~0.22 s per detector of pass setup
  (0.05 s of it the sampling tables, rebuilt for every detector and source).
  For a 400-detector board that setup is the next cost to remove.

## P7 — memory: load only the run's materials, small per-history state (2027-01-02)

Every result is unchanged, digit for digit: 23 commands (`run`, `raytrace`,
`dose-depth-curve` with heavy ions and damage, `hi-depth-sweep`, `debug-trace`,
`data inspect`, and `mc3d` forward, adjoint and surface-coupled) were run with the
binary before and after and every output file compared.

| Change | Where |
|---|---|
| A run reads the materials it names, plus silicon (LET is in silicon), not all 79 | `PhysicsTables::load_for`; `load_for_3d` also leaves out the nuclear reactions, which 3D takes from the multigroup matrices |
| Tallies record the bins a history scored in, instead of copying and scanning every bin after each history | `variance::HistoryTouched`, `tally`, `mc3d/detector.rs` |
| The list of histories is computed, not stored | `transport::HistoryPlan` |
| Curves keep `ln E` beside each node, so a lookup takes one logarithm instead of three; a photon lookup reads two rows of one table instead of four tables | `interpolate::LogCurve`, `PhotonTables` |

A lookup in a material that was not loaded **panics**. The lookups answer "no data"
as zero stopping or no interaction, so returning that would be a wrong dose.

| | Peak memory before → after | Time before → after |
|---|---|---|
| 1D, short run | 735 → 195 MB | 3.0 → 1.25 s |
| Raytrace | 735 → 195 MB | 2.4 → 0.7 s |
| Dose-depth curve, heavy ions and damage | 1400 → 220 MB | 7.3 → 1.8 s |
| 3D forward / adjoint, short run | 1240 → 566 MB | 3.9 → 3.0 s |

1D transport alone, one core, loading subtracted: protons 3.6 → 2.5 s, electrons
4.6 → 3.6 s, alloy stack 8.3 → 6.5 s (21–29% less).

**3D table layout left alone.** From 1 to 48 cores the CPU time per history rises
about 10% (adjoint) to 20% (forward), which the all-core clock speed accounts for, and
memory does not grow with threads. 3D is not waiting for shared cache.

What is left in the 195 MB is mostly the index columns of `hadronic.h5` (one table of
10 million rows for every material), read whole to find a run's rows. Grouping that file
by material would remove it, but changes the library format.
