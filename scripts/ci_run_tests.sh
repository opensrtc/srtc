#!/usr/bin/env bash
# CI test orchestration for SRTC. See docs/CI.md.
#
# Usage:
#   ./scripts/ci_run_tests.sh fast          # compile + unit/rustino tests (no ENDF)
#   ./scripts/ci_run_tests.sh cad           # only the CAD part of fast (builds OpenCASCADE)
#   ./scripts/ci_run_tests.sh physics       # requires ENDF + multigroup; production regressions
#   ./scripts/ci_run_tests.sh all           # fast then physics
#   ./scripts/ci_run_tests.sh gaps          # tests ignored for a known fault: which pass now?
#
# SRTC_CI_SHARD=K/N runs only shard K of the physics tier (hosted CI runs the N
# shards as parallel jobs; see `shard_of` below). Unset, the tier runs whole.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

MODE="${1:-all}"
CARGO="${CARGO:-cargo}"
RELEASE=(--release)
FEATURES=(--features geometry_3d)
MG_OUT="${SRTC_DATA_DIR:-data/processed/jendl-5}"
SRTC_BIN="${SRTC_BIN:-./target/release/srtc}"

# ---- A pass must mean something ran ----------------------------------------
#
# A test that finds its input missing prints "skip: ..." and returns, and cargo
# then counts it as passed and hides the message. On 2027-01-01 about 90 of the
# 513 library unit tests were passing in hosted CI that way. So every test
# command goes through `checked`, which shows the messages and reads them.
#
# With SRTC_REQUIRE_DATA=1 (the physics tier in CI) or STRICT_SKIPS=1, a skip that is not in
# EXPECTED_SKIPS fails, and so does a command that ran no test at all. Without
# it, skips are counted and listed at the end.
NOT_RUN=()
SKIP_LINE='^[[:space:]]*(skip|skipping)[[:space:]:]|[;,:] skipp(ing|ed)$'

# Skips that are right in every hosted run, as an extended regex on the message.
EXPECTED_SKIPS=(
  'skip: no library here'                # testsupport's test of the skip itself
  'skip: Scania import'                  # a private CAD model, never committed
  'skip: full four-library ENDF store'   # raw evaluations that may not be re-hosted
)

# grep whose "no match" is not an error, but whose errors are: a bad pattern in
# EXPECTED_SKIPS must not excuse every skip.
lines_matching() { local rc=0; grep "$@" || rc=$?; [[ "$rc" -le 1 ]]; }

# checked <name> <command...>: run a cargo test command (its arguments must
# include --show-output) and judge what it ran as well as its exit status.
checked() {
  local name="$1" log rc=0 pattern skips unexpected count
  shift
  log="$(mktemp)"
  "$@" 2>&1 | tee "$log" || rc=$?
  # "srtc...: " starts a message of the program under test, not of a test.
  skips="$(lines_matching -E "$SKIP_LINE" "$log" | lines_matching -vE '^[[:space:]]*srtc(-data|-cad)?: ')" || return 1
  unexpected="$skips"
  for pattern in "${EXPECTED_SKIPS[@]}"; do
    unexpected="$(lines_matching -vE "$pattern" <<<"$unexpected")" || return 1
  done
  count="$(sed -n 's/^test result: [a-zA-Z]*\. \([0-9]*\) passed; \([0-9]*\) failed.*/\1 \2/p' "$log" \
             | awk '{n += $1 + $2} END {print n + 0}')"
  rm -f "$log"
  while IFS= read -r pattern; do
    [[ -z "$pattern" ]] || NOT_RUN+=("${name}: ${pattern}")
  done < <(grep -v 'no library here' <<<"$skips" | grep . | sed 's/^[[:space:]]*//' | sort | uniq -c | sed 's/^ *//')
  [[ "$rc" == 0 ]] || return "$rc"
  if [[ "$count" == 0 ]]; then
    echo "error: ${name} ran no tests" >&2
    return 1
  fi
  if [[ -n "$unexpected" && "${STRICT_SKIPS:-${SRTC_REQUIRE_DATA:-0}}" == "1" ]]; then
    echo "error: ${name} passed, but these tests returned without testing anything:" >&2
    sort <<<"$unexpected" | uniq -c >&2
    return 1
  fi
}

report_not_run() {
  [[ ${#NOT_RUN[@]} -gt 0 ]] || return 0
  echo "==> counted as passed, but NOT RUN here (number of tests: why):"
  printf '      %s\n' "${NOT_RUN[@]}"
}

run_fast() {
  echo "==> [fast] uninstall script (throwaway HOME)"
  "$(dirname "$0")/uninstall_test.sh"

  echo "==> [fast] library download script (no network)"
  "$(dirname "$0")/refresh_physics_data_test.sh"

  echo "==> [fast] build 1D release"
  $CARGO build "${RELEASE[@]}"

  echo "==> [fast] build 3D release"
  $CARGO build "${RELEASE[@]}" "${FEATURES[@]}"

  echo "==> [fast] srtc-data unit tests"
  checked srtc-data $CARGO test -p srtc-data --lib --test bragg_stopping -- --show-output

  echo "==> [fast] geometry crate tests (incl. mesh-solid tracking equivalence)"
  checked geometry $CARGO test -p geometry --features mesh_hdf5 --lib --tests -- --show-output

  echo "==> [fast] analytic 3D adjoint reciprocity (AnalyticXs, no ENDF)"
  checked adjoint_verification \
    $CARGO test "${RELEASE[@]}" "${FEATURES[@]}" --test adjoint_verification -- --show-output

  # The ones that need a physics library do nothing here on a fresh checkout;
  # the physics tier runs them (run_unit_tests_with_library).
  echo "==> [fast] in-crate unit tests (lib + bins)"
  checked "srtc-rs unit tests" \
    $CARGO test "${RELEASE[@]}" "${FEATURES[@]}" --lib --bins -- --show-output

  # `--lib --bins` above covers srtc-rs only.
  echo "==> [fast] viewer-server unit tests"
  checked "viewer-server unit tests" \
    $CARGO test "${RELEASE[@]}" -p viewer-server --lib --bins -- --show-output

  # The viewer's HTTP contract: per-user path containment, and the saved-record
  # CRUD the mission-profile panel depends on. Needs no ENDF and runs in
  # milliseconds, but `--lib --bins` above skips integration targets, so without
  # this line api_smoke.rs never runs anywhere.
  echo "==> [fast] viewer-server API smoke (auth, containment, mission profiles)"
  checked api_smoke $CARGO test "${RELEASE[@]}" -p viewer-server --test api_smoke -- --show-output

  # Every committed example parses, and every file it names is there. Needs no
  # physics library for three of its four checks, which is the point: the
  # README's own quick start once pointed at a directory a fresh clone does not
  # have, and nothing in the suite read the examples/ tree.
  echo "==> [fast] committed examples parse and resolve their inputs"
  checked examples_smoke \
    $CARGO test "${RELEASE[@]}" "${FEATURES[@]}" --test examples_smoke -- --show-output

  # `srtc worker` (the process the Python package keeps running between runs):
  # the request protocol, exit statuses and output files. No physics library.
  echo "==> [fast] srtc worker answers requests as separate runs would"
  checked worker_cli $CARGO test "${RELEASE[@]}" "${FEATURES[@]}" --test worker_cli -- --show-output

  run_cad_tests
  run_web_tests
}

# srtc-cad: STEP import, the artifact schema, and CSG-vs-STEP ray-trace parity.
#
# Excluded until now because nothing depends on srtc-cad, so `cargo build` never
# reaches it — which is exactly how a mesh-shell leak reached main. cf6024b hinted
# the crossed surface's side into the boundary probe and made rays skip the
# re-entry through a thin shell's inner surface; every tier was green while
# raytrace_csg_vs_step, the only test that casts rays through an imported shell,
# was never run. It is reverted, but the blind spot is the point.
#
# COST: the first build compiles a static OpenCASCADE (~15 min). It installs to
# target/OCCT and survives everything short of `cargo clean`, so subsequent runs
# pay seconds. CI must cache the target dir for this to be affordable — see the
# `crates/srtc-cad` workspace entry in .github/workflows/ci.yml.
# Tests that are ignored because SRTC is known to be wrong there: their reason
# says "known", "target" or "OPEN", or says when to un-ignore them. One line each:
# "<test target, or lib> <test name>".
known_gap_tests() {
  awk '
    FNR == 1 { reason = "" }
    /^[[:space:]]*#\[ignore/ {
      reason = $0
      while (reason !~ /\]/ && (getline more) > 0) reason = reason more
    }
    reason != "" && /^[[:space:]]*(async )?fn / {
      if (reason ~ /"(known|target|tight target|OPEN)|un-?ignore|flips green/) {
        name = $0; sub(/^[[:space:]]*(async )?fn /, "", name); sub(/[^A-Za-z0-9_].*/, "", name)
        where = FILENAME; sub(/^.*\//, "", where); sub(/\.rs$/, "", where)
        print (FILENAME ~ /^src\// ? "lib" : where), name
      }
      reason = ""
    }' tests/*.rs $(git ls-files 'src/*.rs')
}

# Run them and name each one that passes now, so that it is un-ignored. They are
# expected to fail, which fails nothing here; not being able to run them does.
run_known_gaps() {
  local target name log passing=() open=0
  log="$(mktemp)"
  $CARGO test "${RELEASE[@]}" "${FEATURES[@]}" --no-run
  while read -r target name; do
    local where=(--test "$target")
    [[ "$target" == lib ]] && where=(--lib)
    echo "==> [gaps] ${target} ${name}"
    $CARGO test "${RELEASE[@]}" "${FEATURES[@]}" "${where[@]}" -- \
      --ignored --show-output "$name" </dev/null >"$log" 2>&1 || true
    if ! grep -qE "^test (.*::)?${name} \.\.\." "$log"; then
      cat "$log"; echo "error: could not run ${target} ${name}" >&2; return 1
    fi
    if grep -qE "^test (.*::)?${name} \.\.\. ok" "$log" && ! grep -qE "$SKIP_LINE" "$log"; then
      passing+=("${target} ${name}")
    else
      open=$((open + 1))
    fi
  done < <(known_gap_tests)
  rm -f "$log"
  echo "==> ${open} known gap(s) still open"
  for name in ${passing[@]+"${passing[@]}"}; do
    echo "::warning title=Known gap closed::${name} passes now: un-ignore it, and tighten the band that pinned it"
  done
}

run_cad_tests() {
  # Hosted CI gives this its own job (.github/workflows/ci.yml :: cad), so the
  # unit job must not pay the OCCT build a second time.
  if [[ "${SRTC_CI_SKIP_CAD:-0}" == "1" ]]; then
    echo "==> [fast] srtc-cad tests SKIPPED (SRTC_CI_SKIP_CAD=1; own CI job)"
    return 0
  fi
  echo "==> [fast] srtc-cad tests (STEP import, CSG-vs-STEP ray parity)"
  echo "    first run builds static OpenCASCADE (~15 min); cached in target/OCCT after"
  # Read on Apple silicon only; the script says why.
  CARGO_TARGET_AARCH64_APPLE_DARWIN_RUNNER="$PWD/scripts/cad_test_runner.sh" \
    checked srtc-cad $CARGO test "${RELEASE[@]}" -p srtc-cad -- --show-output

  # The production thickness report over an imported cube and sphere. It needs the
  # srtc-cad binary, which only this tier builds: in the physics tier it printed
  # "skipping" and passed in every hosted run (issue #166). SRTC_REQUIRE_DATA
  # makes a missing binary a failure.
  echo "==> [cad] thickness report over imported parts vs closed form"
  $CARGO build "${RELEASE[@]}" -p srtc-cad
  STRICT_SKIPS=1 checked step_csg_chord_equivalence \
    $CARGO test "${RELEASE[@]}" "${FEATURES[@]}" --test step_csg_chord_equivalence -- --show-output

  # The viewer's scene tests over an imported assembly skip without one.
  echo "==> [cad] viewer scenes over an imported assembly"
  local asm=examples/step/as1_assembly
  [[ -f "${asm}.geo/geometry.h5" ]] || ./target/release/srtc-cad import "${asm}.stp" --out "${asm}.geo"
  STRICT_SKIPS=1 checked "viewer-server scene tests" \
    $CARGO test "${RELEASE[@]}" -p viewer-server --lib scene:: -- --show-output
}

# Viewer frontend unit tests (web/src/*.test.ts) — the geometry transform math
# lives there: group/assembly frame composition, Euler <-> matrix, and the
# project version rules. A mistake there MOVES geometry silently instead of
# failing, so it belongs in the same gate as the Rust tests.
#
# Self-skips without npm or an install: this tier is run on Rust-only boxes and a
# missing toolchain must not read as a test failure. The authoritative gate is the
# `web` job in .github/workflows/ci.yml, which always installs Node.
run_web_tests() {
  local web="${ROOT}/web"
  # Hosted CI gives this its own job (.github/workflows/ci.yml :: web), which
  # always installs Node and is the authoritative gate.
  if [[ "${SRTC_CI_SKIP_WEB:-0}" == "1" ]]; then
    echo "==> [fast] web unit tests SKIPPED (SRTC_CI_SKIP_WEB=1; own CI job)"
    return 0
  fi
  if ! command -v npm >/dev/null 2>&1; then
    echo "==> [fast] web unit tests SKIPPED (no npm on PATH)"
    return 0
  fi
  if [[ ! -d "${web}/node_modules" ]]; then
    echo "==> [fast] web unit tests SKIPPED (run 'cd web && npm install' first)"
    return 0
  fi
  # vitest 4 requires Node >= 20 (web/.nvmrc pins 22). A box still on the distro
  # Node 18 would otherwise fail here with an opaque `styleText` import error that
  # reads like a broken test rather than a stale toolchain.
  local need major
  need="$(tr -dc '0-9' < "${web}/.nvmrc" 2>/dev/null || echo 22)"
  major="$(node -p 'process.versions.node.split(".")[0]' 2>/dev/null || echo 0)"
  if (( major < 20 )); then
    echo "==> [fast] web unit tests SKIPPED (node v${major}, need >= 20; web/.nvmrc pins ${need})"
    return 0
  fi
  echo "==> [fast] web unit tests (transform/tree geometry math)"
  (cd "${web}" && npm test --silent)
}

# Materials the physics tier needs in multigroup_coupled.h5.
#
# Al/Si carry the historical regressions; Fe/W drive reference_fe_w_dose_depth;
# water and polyethylene exist for nist_photon_attenuation, which needs
# COMPOUNDS — a pure-element check cannot detect a mixture-weighting error,
# since atom and weight fractions coincide when a=w=1.
# Hydrogen/Oxygen/graphite are the elemental references for the exact
# Bragg-additivity invariant in nist_photon_attenuation.
# Copper (2026-12-02): dose_depth_materials' 3D adjoint arms run in polyethylene
# and copper. Absent here, both tests built it on demand at the same time and
# rewrote multigroup_coupled.h5 under each other -- the same race described for
# POINTWISE_MATERIALS below.
MG_MATERIALS="Al,Si,Iron,Tungsten,water,polyethylene,Hydrogen,Oxygen,graphite,copper"

# Materials the physics tier needs in the POINTWISE libraries (hadronic.h5,
# em_*.h5), which back the 1D continuous-energy stack — a different set of files
# from multigroup_coupled.h5, and a different transport path.
#
# Fe/Si/Al drive reference_oltaris_spectra and reference_dose_depth. Every other
# entry is here for ONE reason: a material absent from this list is built ON
# DEMAND at run time, and that rebuild REWRITES em_stopping.h5 in place. libtest
# runs a target's tests in parallel, so several tests wanting the same missing
# material race each other on the same file and HDF5 refuses:
#
#     creating data/processed/jendl-5/em_stopping.h5
#     H5Fcreate(): unable to create file: unable to truncate a file which is
#     already open
#
# W was added when deterministic_raytrace's Al/Fe/W multilayer hit this.
# Copper and polyethylene were added on 2026-11-23 when dose_depth_materials hit
# it too: 6 of its 12 tests failed together, all at the same line, and it reads
# as a transport failure rather than as a missing material. It had been masked by
# a developer library that happened to accumulate both over time -- a pointwise
# rebuild narrowed it to exactly this list and the latent gap surfaced. CI, which
# always builds from this list, would have hit it on its first physics run.
#
# Water, Hydrogen, Oxygen and graphite were added on 2026-12-02 for
# nist_photon_attenuation's pointwise arm: water vs NIST XCOM, and weight-fraction
# additivity of water and polyethylene against their elements (H, O, and the
# reactor-grade graphite the test uses for C). Without them the test asked to skip,
# which SRTC_REQUIRE_DATA turns into a failure. Their ENDF files were already in
# the minimal set; the pointwise build grows by ~5 s.
POINTWISE_MATERIALS="Fe,Si,Al,W,copper,polyethylene,water,Hydrogen,Oxygen,graphite"

# Inputs whose edits change what the physics libraries CONTAIN. A library file
# older than any of these was generated by different code and cannot be trusted.
#
# Deliberately explicit rather than `data/`: data/reference/endf is the 32 GB raw
# ENDF tree, and walking it would cost more than the rebuild this guards.
XS_SOURCE_PATHS=(
  srtc-data/src
  data/manifests
  data/compendium
  data/reference/isotopes.csv
  data/reference/stopping
  data/reference/hadron_he
  data/reference/ion_frag
  data/evaluations.json
)

# Echo the first XS source newer than library file $1 (empty when it is current).
# A missing library counts as stale so callers can treat both alike.
xs_source_newer_than() {
  local witness="$1"
  if [[ ! -f "$witness" ]]; then
    echo "<missing>"
    return
  fi
  find "${XS_SOURCE_PATHS[@]}" -type f -newer "$witness" -print -quit 2>/dev/null
}

# True when `srtc data status` reads layer $1 current with matching content. The
# stamp is the authority; the mtime test below is only for libraries that predate it
# or were built in place by a developer. A DOWNLOADED library always has file times
# older than a fresh checkout's sources, so without this every CI run would try to
# rebuild it -- from raw evaluations CI does not have.
layer_stamped_current() {
  "${SRTC_BIN}" data status --data-dir "${MG_OUT}" 2>/dev/null | python3 -c '
import json, sys
d = json.load(sys.stdin)
ok = [l for l in d.get("layers", []) if l["layer"] == sys.argv[1]
      and l["status"] == "current" and l.get("content") == "match"]
sys.exit(0 if ok else 1)' "$1"
}

# The pointwise libraries are refreshed by NOTHING otherwise, and a stale copy
# fails the tier in a way that reads as a physics regression in the branch under
# test. On 2026-07-28 a two-day-old hadronic.h5 put reference_oltaris_spectra's
# Fe fast-neutron production at 0.193 against a 0.55-1.05 band; regenerating gave
# 0.754, identically on the branch and on main, so no code was ever involved.
#
# It survives because nothing invalidates it: build.rs writes the data/processed
# ROOT, not this per-library subdir, so `cargo build` never touches it even
# though rerun-if-changed=srtc-data fires; and require_multigroup below only
# refreshes multigroup_coupled.h5. Rebuilding multigroup therefore proves
# nothing about the path these tests actually take.
#
# Scoped to a library that EXISTS. Absent is not stale: CI sets
# SRTC_SKIP_DATA_BUILD=1 and fetches only the Al/Si/Fe ENDF subset, so the
# pointwise libraries are intentionally never built there, and every test that
# needs them self-skips on a missing em_stopping.h5. Regenerating on absence
# would (a) ask a runner with no W evaluation to build W — build_photon_rows
# propagates that error where build_hadronic_rows skips it, so the whole tier
# aborts — and (b) un-skip tests CI has no data to run.
require_pointwise() {
  [[ -f "${MG_OUT}/hadronic.h5" ]] || return 0
  layer_stamped_current pointwise && return 0

  local stale
  stale="$(xs_source_newer_than "${MG_OUT}/hadronic.h5")"
  [[ -n "$stale" ]] || return 0

  echo "==> [physics] pointwise library is older than ${stale} — regenerating (~7 s)"
  "${SRTC_BIN}" data process-run --materials "${POINTWISE_MATERIALS}" --out "${MG_OUT}" \
    --library jendl5
}

require_multigroup() {
  if [[ ! -f "${MG_OUT}/multigroup_coupled.h5" ]]; then
    echo "error: missing ${MG_OUT}/multigroup_coupled.h5" >&2
    echo "Run: ${SRTC_BIN} data build-multigroup --materials ${MG_MATERIALS} --out ${MG_OUT}" >&2
    exit 1
  fi

  if layer_stamped_current multigroup; then
    [[ "$RAW_STORE" == 1 ]] || return 0   # no raw evaluations: nothing to top up from
    "${SRTC_BIN}" data build-multigroup --materials "${MG_MATERIALS}" --out "${MG_OUT}" \
      --merge >/dev/null 2>&1 || true
    return 0
  fi

  # Same staleness trap as the pointwise libraries, and the one that bites when
  # editing srtc-data/src/multigroup/: --merge below rebuilds only what is
  # MISSING, so a library predating a mixing.rs change is silently kept and the
  # tier scores cross sections the branch no longer produces. Rebuild without
  # --merge in that case, and hard-fail if it cannot: the whole point is that
  # continuing would test data the code disowns.
  local stale
  stale="$(xs_source_newer_than "${MG_OUT}/multigroup_coupled.h5")"
  if [[ -n "$stale" ]]; then
    echo "==> [physics] multigroup library is older than ${stale} — rebuilding (~15 s)"
    "${SRTC_BIN}" data build-multigroup --materials "${MG_MATERIALS}" --out "${MG_OUT}"
    return
  fi

  # Current, so this is only a top-up for a newly added test material. Materials
  # build on demand in ~1 s each; tolerate failure, since the library is known to
  # be code-current and a missing material fails its own test loudly.
  "${SRTC_BIN}" data build-multigroup --materials "${MG_MATERIALS}" --out "${MG_OUT}" \
    --merge >/dev/null 2>&1 || true
}

# Refuse to run the physics tier against engineering seed tables.
#
# `cargo build` writes a library from data/xs_sample alone; it is structurally
# valid and is not physics. The reference-curve bands would be measuring
# fixtures, and the tier would go green on them.
require_real_data() {
  local marker="${MG_OUT}/pointwise_provider.toml"
  # Match the ASSIGNMENT, not the string anywhere in the file: the marker's own
  # comment block documents every provider value, `xs_sample_seed` included, so a
  # bare `grep -q xs_sample_seed` matches that legend and condemns every library.
  # It did -- this guard rejected a freshly built evaluated JENDL-5 library.
  if [[ -f "$marker" ]] && grep -qE '^[[:space:]]*pointwise_provider[[:space:]]*=[[:space:]]*"xs_sample_seed"' "$marker"; then
    echo "error: ${MG_OUT} holds engineering seed tables, not evaluated data." >&2
    echo "Run: ./scripts/fetch_physics_data.sh" >&2
    exit 1
  fi
}

# What the library under test can support. Hosted CI runs on the PUBLISHED library
# (scripts/refresh_physics_data.sh --download): charged particles only
# (neutron_data = "omitted") and no raw evaluations on disk. The tests that need
# neutron transport, or that read the raw evaluations themselves, are then skipped
# BY NAME, and said so, rather than failing; everything else runs exactly as on a
# full library. The full tier -- neutrons and the raw-data pipeline tests included
# -- runs on a developer's full library, and every data change must pass it before
# merge (./scripts/validation_ledger.py run; docs/DEVELOPING.md).
CHARGED_ONLY=0
RAW_STORE=0
if [[ -f "${MG_OUT}/pointwise_provider.toml" ]] \
   && grep -qE '^[[:space:]]*neutron_data[[:space:]]*=[[:space:]]*"omitted"' "${MG_OUT}/pointwise_provider.toml"; then
  CHARGED_ONLY=1
fi
# The neutron sublibrary is what the raw-data tests read (resonances, MF3 grids,
# the provenance resolver); the charged-particle store alone does not cover them.
[[ -d data/reference/endf/jendl-5/n ]] && RAW_STORE=1

# target:test-name-substring pairs that need neutron transport. Measured: these are
# exactly the tests that fail on a charged-particle library (2026-12-11, 18 tests in
# 12 targets); every other test in those targets still runs.
NEUTRON_TESTS=(
  forward_3d_angular_distributions:downscatter_cosines_match_the_libraries_own_moments
  hadron_xs_collapse:neutron_group_totals_are_the_collapse_of_the_pointwise_evaluation
  adjoint_neutron_switch:neutrons_can_be_switched_on
  adjoint_neutron_polyethylene:neutrons_behind_thick_polyethylene_match_geant4
  adjoint_secondary_hadrons:secondary_hadron_fluence_matches_the_forward_run
  adjoint_secondary_hadrons:hard_proton_dose_matches_geant4
  reference_damage_curve:adjoint_damage_behind_deep_shields_matches_geant4
  adjoint_neutron_switch:a_forward_pass_can_leave_neutrons_out
  adjoint_neutron_switch:a_reused_boundary_flux_without_its_neutrons_keeps_the_scale
  neutron_adjoint:forward_neutron_source_produces_protons
  neutron_adjoint:neutron_response_is_the_kerma_factor
  neutron_adjoint:neutron_source_adjoint_folds_dose
  neutron_adjoint:proton_source_adjoint_has_nonzero_neutron_dose
  neutron_thermal_absorption:thermal_absorption_matches_the_2200_m_per_s_values_across_z
  neutron_light_ion_measurements:light_ion_production_by_96_mev_neutrons_against_measurement
  neutron_transport_consistency:iron_infinite_medium_14_mev_photons_match_the_operator
  neutron_transport_consistency:iron_infinite_medium_1_mev_matches_the_operator
  neutron_transport_consistency:iron_infinite_medium_14_mev_matches_the_operator
  neutron_transport_consistency:iron_infinite_medium_100_mev_matches_the_operator
  neutron_transport_consistency:tracker_neutron_rates_equal_the_operator
  reference_oltaris_spectra:srtc_1d_fast_neutron_production_matches_oltaris_fe
  reference_oltaris_spectra:srtc_1d_fast_neutron_production_matches_oltaris_tungsten
  reference_phits_angular:secondary_emission_angles_match_phits_or_known_gaps
  reference_phits_neutron_iron:isotropic_neutron_field_behind_10cm_iron_matches_phits
  reference_phits_neutron_iron:pencil_beam_neutron_field_behind_10cm_iron_matches_phits
  reference_slab_species_shape:proton_100_mev_species_behind_aluminium_match_geant4
  reference_slab_spectra:srtc_3d_slab_proton_100mev_matches_geant4
  scatter_angular_validation:forward_photon_and_neutron_scatter_are_anisotropic
  species_production:low_energy_proton_and_neutron_secondaries_match_the_library
  species_production:species_fluence_behind_thin_slabs_pinned_vs_geant4
)
# Integration targets that read the raw evaluations rather than the built library.
RAW_TARGETS=(xs_provenance)
SKIPPED=()

# The library unit tests, on a library. In the fast tier of a hosted run there is
# none, and those that need one return at once. About 65 of them read
# data/processed itself, which hosted CI never builds: there, the pointwise files of
# the library under test are linked in for this step and taken out again.
# Two processes, to fit a 16 GB runner: spherical_run alone holds 13.5 GB.
LINKED=()
remove_links() { [[ ${#LINKED[@]} -eq 0 ]] || rm -f "${LINKED[@]}"; LINKED=(); }
trap remove_links EXIT
run_unit_tests_with_library() {
  local root=data/processed f rc=0
  if [[ ! -f "$root/hadronic.h5" ]]; then
    local lib; lib="$(cd "$MG_OUT" && pwd)" || return 1
    for f in "$lib"/*; do
      [[ "${f##*/}" == multigroup_coupled.h5 || -e "$root/${f##*/}" ]] && continue
      ln -s "$f" "$root/${f##*/}" && LINKED+=("$root/${f##*/}")
    done
  fi
  checked "unit tests (spherical_run)" $CARGO test "${RELEASE[@]}" "${FEATURES[@]}" --lib -- \
    --show-output --test-threads=1 mc3d::spherical_run || rc=1
  checked "unit tests (all others)" $CARGO test "${RELEASE[@]}" "${FEATURES[@]}" --lib -- \
    --show-output --test-threads=2 --skip mc3d::spherical_run || rc=1
  remove_links
  return "$rc"
}

# `--skip` arguments for target $1 on this library (none on a full one).
skip_args() {
  local t="$1" pair
  [[ "$CHARGED_ONLY" == 1 ]] || return 0
  for pair in "${NEUTRON_TESTS[@]}"; do
    [[ "${pair%%:*}" == "$t" ]] && printf -- '--skip\n%s\n' "${pair#*:}"
  done
  return 0
}

# Run a srtc-data test target that reads the raw evaluations, or record its skip.
raw_data_test() {
  local t="$1"
  if [[ "$RAW_STORE" == 1 ]]; then
    checked "$t" $CARGO test "${RELEASE[@]}" -p srtc-data --test "$t" -- --show-output
  else
    echo "    skipped: no raw evaluations on disk (data/reference/endf/jendl-5/n)"
    SKIPPED+=("srtc-data/$t (no raw evaluations)")
  fi
}

# Physics targets that failed. The tier runs every target and fails at the end,
# naming them all: it used to stop at the first, so on 2026-12-31 one stale band
# early in the list kept the nightly from running anything after it (issue #176).
FAILED=()
keep_going() {
  local name="$1"; shift
  if ! "$@"; then
    echo "==> [physics] FAILED: ${name} (continuing with the other targets)"
    FAILED+=("$name")
  fi
}

# ---- Physics shards -------------------------------------------------------
#
# Hosted CI runs the physics tier as PHYSICS_SHARDS parallel jobs, because one
# 4-core runner took 87 of its 90 minutes to run the targets one after another
# (2026-12-12) and the next test added timed the job out. Nothing is dropped and
# no statistics are lowered: every target runs in exactly one shard, at the same
# histories as before.
#
# A target not named here lands in the LAST shard, so a new test runs without
# anyone remembering this table. Name one here only to rebalance. Measured on
# ubuntu-24.04 (4 cores), 2026-12-29, seconds; the job adds ~2 min of setup:
#
#   1  reference_thin_cell_ddd 1686                                   ~29 min
#   2  reference_fe_w_dose_depth 973 (1785 on 2026-12-30)             ~32 min
#   3  dose_depth_materials 648, and seven targets of 60-140 s        ~22 min
#   4  adjoint_electron_deep_dose 756, dose_depth_thin_shield 367,
#      photon_wall_electrons_3d 274, heavy_ion_oltaris 152            ~27 min
#   5  reference_mono_spectra 448, adjoint_csd_toy 100 (over 750 and
#      not finished on 2026-12-30), and the library unit tests
#   6  every other target, none over 170 s, and the backscatter guard ~25 min
#
# Shard 4 was split off the last one on 2026-12-29, when that one reached its
# 45-minute limit with every test it had run passing. Shard 5 was split off
# shard 2 on 2026-12-30 for the same reason: electrons cost about 1.3x the CPU
# since issue #142, and hosted machines vary.
PHYSICS_SHARDS=6
shard_of() {
  case "$1" in
    reference_thin_cell_ddd) echo 1 ;;
    reference_fe_w_dose_depth) echo 2 ;;
    dose_depth_materials | helium_3d | adjoint_escape_fold | reference_fe_w_forward_3d \
      | species_production | reference_adjoint_dose | thin_slab_point_detector \
      | photon_electron_production_3d) echo 3 ;;
    adjoint_electron_deep_dose | dose_depth_thin_shield | photon_wall_electrons_3d \
      | heavy_ion_oltaris) echo 4 ;;
    reference_mono_spectra | adjoint_csd_toy) echo 5 ;;
    *) echo "$PHYSICS_SHARDS" ;;
  esac
}

# SHARD is 0 for the whole tier, else the shard to run. The N in K/N must be this
# script's own count: a workflow still asking for the old number of shards would
# otherwise leave one unrun and go green.
SHARD=0
if [[ -n "${SRTC_CI_SHARD:-}" ]]; then
  if [[ ! "${SRTC_CI_SHARD}" =~ ^([0-9]+)/([0-9]+)$ ]]; then
    echo "error: SRTC_CI_SHARD must be K/N, got '${SRTC_CI_SHARD}'" >&2
    exit 1
  fi
  SHARD="${BASH_REMATCH[1]}"
  if [[ "${BASH_REMATCH[2]}" != "$PHYSICS_SHARDS" ]]; then
    echo "error: SRTC_CI_SHARD=${SRTC_CI_SHARD}, but the physics tier has ${PHYSICS_SHARDS} shards." >&2
    echo "Update the shard matrix in .github/workflows/ci.yml to match." >&2
    exit 1
  fi
  if (( SHARD < 1 || SHARD > PHYSICS_SHARDS )); then
    echo "error: SRTC_CI_SHARD=${SRTC_CI_SHARD}: no such shard" >&2
    exit 1
  fi
fi

# True when the steps that belong to no test target (the raw-data pipeline tests,
# the backscatter guard) run here: the whole tier, or its last shard.
in_last_shard() { [[ "$SHARD" == 0 || "$SHARD" == "$PHYSICS_SHARDS" ]]; }

# The library unit tests go to the shard with the most room.
in_unit_test_shard() { [[ "$SHARD" == 0 || "$SHARD" == 5 ]]; }

# Target $1 on a charged-particle library, with the `--skip` arguments that
# follow. A target with nothing left is not run, rather than reported as passed
# with no tests.
run_what_is_left() {
  local t="$1" all ignored; shift
  local list=($CARGO test "${RELEASE[@]}" "${FEATURES[@]}" --test "$t" -- --list "$@")
  if ! all="$("${list[@]}" 2>/dev/null)" || ! ignored="$("${list[@]}" --ignored 2>/dev/null)"; then
    echo "error: could not list the tests of ${t}" >&2
    FAILED+=("$t")
    return 0
  fi
  if [[ "$(grep -c ': test$' <<<"$all")" == "$(grep -c ': test$' <<<"$ignored")" ]]; then
    echo "    NOT RUN: nothing in ${t} runs without neutrons"
    return 0
  fi
  keep_going "$t" checked "$t" \
    $CARGO test "${RELEASE[@]}" "${FEATURES[@]}" --test "$t" -- --show-output "$@"
}

run_physics() {
  if [[ "$SHARD" != 0 ]]; then
    echo "==> [physics] shard ${SHARD} of ${PHYSICS_SHARDS}"
  fi
  # Each test binary loads the physics libraries once instead of once per test
  # (~8 s a test); keyed on the files' size and mtime, so never stale.
  export SRTC_LIBRARY_CACHE=1
  if [[ "$CHARGED_ONLY" == 1 ]]; then
    echo "==> [physics] ${MG_OUT} is a CHARGED-PARTICLE library: ${#NEUTRON_TESTS[@]} neutron tests skipped by name"
  fi
  if [[ "$RAW_STORE" == 0 ]]; then
    echo "==> [physics] no raw evaluations on disk: the raw-data pipeline tests are skipped"
  fi

  echo "==> [physics] ensure physics libraries are current with srtc-data"
  require_real_data
  require_pointwise
  require_multigroup

  # Weight-fraction mixing of the hadron block, asserted as exact Bragg
  # additivity for water against pure H and pure O. Needs the raw ENDF tree, so
  # it belongs here and not in the fast tier — it self-skips without ENDF, which
  # in the fast tier would mean silently asserting nothing. This is the ONLY
  # coverage of hadron mixing for compounds: every other hadron test uses a pure
  # element, where atom and weight fractions coincide.
  if in_last_shard; then
    echo "==> [physics] hadron mixing Bragg-additivity"
    keep_going hadron_mixing_additivity raw_data_test hadron_mixing_additivity
  fi

  # MF2 resolved-resonance reconstruction, checked against the 2200 m/s capture
  # cross sections. Inside the resonance region MF3 is only a background (often
  # negative), so reading it alone gave ~zero cross section — aluminium read
  # 1.4e-4 barn from 1 to 90 keV. Needs the raw ENDF tree.
  if in_last_shard; then
    echo "==> [physics] MF2 resonance reconstruction vs literature"
    keep_going resonance_reconstruction raw_data_test resonance_reconstruction
  fi

  # Build-time physics must read the evaluation's own grid. A point cap applied
  # before the collapse (rather than at the HDF5 storage boundary) moved Fe-56
  # capture 380% in a group; the reconstruction grid is built from MF3 MT1, so
  # capping the total starves elastic and capture as well. Needs the raw ENDF.
  if in_last_shard; then
    echo "==> [physics] TAB1 grid fidelity (no decimation before the collapse)"
    keep_going tab1_grid_fidelity raw_data_test tab1_grid_fidelity
  fi

  # Existing integration targets exercised on the minimal (Al/Si) multigroup build.
  # The 1D-deterministic-adjoint targets were removed with that solver; their
  # successors (mono_forward_1d_3d, electron_reciprocity) are PHITS-reference /
  # long-running and are not part of this fast regression gate.
  local tests=(
    production_transport_entrypoints
    scatter_angular_validation
    electron_coupling
    adjoint_rustino_conservation
    rustino_gate
    # Adjoint regression guards distilled from the electron-adjoint investigation
    # (matrix transpose exactness, σ_scatter convention, true-mono source). Fast; the
    # open CSD-transpose target inside is #[ignore]d until fixed. See
    # docs/ELECTRON_PHYSICS_HANDOFF.md.
    adjoint_regression
    # Reference-curve regression: SRTC 1D forward vs the committed Shield2Dose
    # (IRENE) dose-depth export, banded ratios per depth (~10 s at CI statistics;
    # SRTC_REF_HIST overrides histories/bin). See docs/REFERENCE_CURVES.md.
    reference_dose_depth
    # SRTC 3D adjoint vs the committed Geant4-adjoint solid-sphere dose reference:
    # pinned bands at today's known deviations (+ #[ignore] flip-green targets).
    # ~12 s at CI statistics; SRTC_REF_ADJ_HIST overrides. docs/REFERENCE_CURVES.md.
    reference_adjoint_dose
    # SRTC 3D adjoint, AP9 protons deep in Al (100/200 mm gated, 300 mm pinned)
    # vs the committed Geant4 ap9_proton_deep curve. ~6 s. The gate for the
    # 2026-11-25 proton nuclear-removal + hadron jump-measure fix.
    reference_deep_proton
    # The adjoint folds the environment where a history LEAVES the geometry, so
    # shielding beyond a void gap is counted: two nested 5 mm Al shells sharing
    # one void cell (the layout of every STEP assembly deck) must read the same
    # AP9 dose as one 10 mm shell. Fold-on-entry read 1.52x there. ~8 s.
    adjoint_escape_fold
    # Neutrons in the 3D adjoint are off unless asked for: no neutron is born,
    # reached or scored, in the point route and both legs of a surface-coupled
    # run, and the tally says "not calculated". ~65 s, mostly loading data.
    adjoint_neutron_switch
    # A forward region source launches the environment from a sphere enclosing
    # every material region: per-source flux x pi R^2 in an empty ball equals
    # the environment fluence, and an assembly-layout void gives the same dose as
    # a separate source shell (the volume source read 4.6x apart there). ~5 s.
    forward_environment_source
    # SRTC 3D adjoint in Fe and W solid spheres vs the committed Geant4 Fe/W
    # dose-depth curves. The only gate that exercises multigroup nuclide
    # selection in the materials where it matters most (Fe-54/W-178 before the
    # Phase 1 fix); electron arms pin known-bad physics as a Phase 2 control.
    # ~3 s; SRTC_REF_FEW_HIST / SRTC_REF_FEW_HIST_E override.
    reference_fe_w_dose_depth
    # SRTC 3D FORWARD AE9 electron dose in Fe solid spheres (0.5 / 1 mm, Si ball
    # embedded as in Geant4's default solid geometry) vs the same Geant4 curves.
    # The only gate on the forward e/γ chain outside aluminium. ~2 min on 4
    # cores; SRTC_REF_FWD_FEW_HIST / SRTC_REF_FWD_FEW_SEED override.
    reference_fe_w_forward_3d
    # Forward electron CSD step (issue #26): on one forward run, the electron
    # track-length fold Σ φ_g·S(E_g) matches the deposited dose (PE 3 mm, Al 2 mm,
    # AE9). Uncapped steps read 1.11–1.14. ~50 s on 4 cores.
    forward_electron_csd_step
    # CAD-scale consistency: curve-mode raytrace vs 3D adjoint in 12 parts of an
    # all-aluminium STEP truck assembly, banded around the published 100-detector
    # study. Skips without the gitignored test_geometry/ import. ~100 s.
    scania_truck_all_parts
    # Multigroup photon sigma_total vs NIST XCOM mass attenuation. The one check
    # against an authoritative external number with no modelling in between, and
    # the only one that covers COMPOUNDS — atom/weight fraction weighting
    # coincides for pure elements, so Al/Si/Fe/W cannot detect a mixture error.
    # Sub-second; needs water + polyethylene in the library (see MG_MATERIALS).
    # Electron collision/bremsstrahlung split vs NIST ESTAR radiative/total
    # (Al/Si/Fe/W 10 keV–1 GeV, water at 10 MeV): each material's own radiative
    # stopping, not the atom-averaged-Z 800 rule. Seconds.
    electron_radiative_split
    nist_photon_attenuation
    # Which nuclide evaluation backs each material. Asserts Al-27 / Fe-56 / W-184
    # (the multigroup build resolved Al-26, Fe-54 and W-178 before Phase 1) and
    # pins the element sets that have no proton evaluation. Cheap; guards the
    # single resolver every transport stack shares. See docs/XS_LIBRARY_PLAN.md.
    xs_provenance
    # SRTC 3D forward slab (mono pencil) vs the committed Geant4 slab references:
    # proton edep+spectrum agreement bands; electron known-MG deviation pinned.
    # ~9 s at CI statistics; SRTC_REF_SLAB_HIST overrides. docs/REFERENCE_CURVES.md.
    reference_slab_spectra
    # Thin-target (~1 g/cm² Al/Fe/W) secondary-species production for p/n
    # pencil beams: 3D leakage and light-ion energy balance vs the multigroup
    # library's own T_forward, the 1D neutron yield vs both, and per-species Si
    # fluence vs committed Geant4 thin_* references. Localizes a production or
    # processing bug in seconds; pins the 20 MeV proton and neutron-beam deficits
    # with #[ignore]d targets. ~70 s on 24 threads.
    species_production
    # The 3D Monte Carlo against its OWN neutron operator: infinite-iron flux at
    # 1 / 14 / 100 MeV and the photons it makes, band by band (catches a
    # tracker that samples collision rates, multiplicities or secondary
    # weights differently from the cross sections). ~6 min.
    neutron_transport_consistency
    # 100 MeV neutrons through 10 cm of iron vs committed PHITS tallies, pencil
    # and isotropic, by energy band and species. ~2 min.
    reference_phits_neutron_iron
    # SRTC 1D secondary fast-neutron (>1 MeV) production vs the committed OLTARIS
    # Fe solid-sphere centre flux. ~4 s; SRTC_REF_OLT_HIST overrides.
    reference_oltaris_spectra
    # Deterministic raytrace engine vs 1D forward MC (Al sphere + Al/Fe/W
    # multilayer) and vs the 3D multigroup adjoint (multilayer shells; electron
    # pinned at the known deep-electron adjoint deficit, tight target
    # #[ignore]d). ~8 s; SRTC_DET_RT_HIST / SRTC_DET_RT_ADJ_HIST override.
    deterministic_raytrace
    # The raytrace through shields of several materials, both orders, vs the 1D
    # MC through the same layers. SRTC_LAYERED_HIST overrides.
    layered_shields
    # SRTC 3D forward cell tallies (F4 flux / F6 dose) vs committed PHITS 3.33
    # region tallies for a 100 MeV proton pencil beam. Also gates the scoring
    # cell's Monte-Carlo volume against PHITS's own. ~45 s;
    # SRTC_REF_FWD3D_HIST overrides. docs/REFERENCE_CURVES.md row 6.
    reference_forward_3d
    # Closed-form normalization gates for the forward F4/F6 and mesh tallies
    # (void geometry, no physics). Sub-second and needs no libraries.
    forward_3d_normalization
    # Angular-distribution gates for 3D forward transport: Compton downscatter vs
    # Klein-Nishina integrated in the test, neutron downscatter vs the library's
    # own stored moments, within-group scatter pinned isotropic (transport
    # correction), and an end-to-end deflection check on recorded tracks. Forward
    # photon and neutron scatter were BOTH silently isotropic until 2026-08 and
    # nothing in the suite noticed. ~3 s. docs/JENDL5_USAGE_AUDIT.md section 4.
    forward_3d_angular_distributions
    # 1D forward dose-depth across a Z spread — polyethylene, aluminium, iron,
    # copper, tungsten — against the committed Geant4 Fe/W curves where they
    # exist and against physics invariants (monotonic falloff, transmission
    # ordered by shield Z/A) where they do not. Every other dose-depth gate is
    # aluminium-only, and running the spread is what surfaced the TUNGSTEN
    # ELECTRON DEFICIT: 0.07-0.09 of Geant4 where aluminium matches, pinned here
    # with an #[ignore]d target. Now also covers the 3D adjoint leg for PE/Cu
    # (Al is reference_adjoint_dose, Fe/W are reference_fe_w_dose_depth), so every
    # material has both SRTC legs against Geant4. ~9 min; SRTC_REF_HIST and
    # SRTC_REF_ADJ_HIST override. Geant4 physics statement: geant4/GEANT4_PHYSICS.md.
    dose_depth_materials
    # The 1D transmitted electron field behind a thick shield. Beyond the primary
    # CSDA range that field is entirely secondary (brems -> Compton/pair), and the
    # spherical_4pi exit correction was deleting it by charging secondaries for the
    # full shield thickness — 8500x below Geant4 at 10 g/cm2 while the photon field
    # that creates it agreed. ~35 s. docs/JENDL5_USAGE_AUDIT.md is unrelated; see the
    # test's own header.
    electron_secondary_deep_shield
    # Heavy-ion deterministic transport vs OLTARIS BON2020 at 7 Al depths. The
    # thin-shield case pins the BON2020 ingestion chain (MeV/amu conversion,
    # differential division by A, integral estimator) to ~1%; the depth trends
    # pin the two known one-sided errors — Fe over-predicts (Tripathi thin) and
    # protons under-predict (no fragment source).
    heavy_ion_oltaris
    # Helium in the multigroup 3D stack (schema-2 helium blocks): alpha / ³He
    # Bragg peak against ASTAR CSDA and the 1D MC, nuclear removal at 400 MeV,
    # alpha forward/adjoint reciprocity, merged-environment routing. ~1 min.
    helium_3d
    neutron_light_ion_measurements
    # Light ions in the 3D ADJOINT go by the 1D dose-depth curve (the adjoint no
    # longer transports them): the adjoint source carries no light-ion groups,
    # the curve dose sits in the adjoint normalization, and `srtc mc3d` reports
    # it for an alpha environment (docs/ADJOINT_LIGHT_IONS_1D.md). ~1 min.
    light_ion_curve_adjoint
    # Photon -> electron production in the multigroup 3D stack: forward γ→e
    # banked weight = Σ cross·TL (W 0.1 / 1 / 6 MeV, Al 1 MeV), the photon energy
    # budget (local + electrons born + escaped = E0, nothing scored twice), and the
    # adjoint forced conversion at the transposed rate. ~1 min.
    photon_electron_production_3d
    # Photon dose through a thin high-Z wall vs Geant4 (photon lines, 0.2 mm W
    # and Cu shells, 0.1 mm Si ball): the photo-electron's energy, photon energy
    # less the subshell binding energy (issue #101). W 150 keV pinned high.
    # ~3 min on 4 cores; SRTC_PHOTON_WALL_HIST / SRTC_PHOTON_WALL_SEED override.
    photon_wall_electrons_3d
    # Trapped-electron dose behind Al, PE, Fe and W through `srtc mc3d` against
    # Geant4, for 100 um of silicon and for a silicon ball: photons and the
    # electrons they make are each counted once (issue #114). ~2 min.
    adjoint_electron_deep_dose
    # Neutrons on in the proton adjoint behind 200 and 500 mm of polyethylene,
    # against Geant4 and against the same run without them: they can only add
    # dose. Needs a full library. ~30 s.
    adjoint_neutron_polyethylene
    # The protons and neutrons protons make in a shield: 3D adjoint against 3D
    # forward, which read one operator and so must agree. Full library. ~1 min.
    adjoint_secondary_hadrons
    # Displacement damage against depth (1D curve) and behind deep shields (3D
    # adjoint), against Geant4. The adjoint half needs a full library. ~2 min.
    reference_damage_curve
    # The transport operator exported as an HDF5 response kernel: folding a
    # spectrum against it must reproduce transporting that spectrum. A kernel
    # that silently disagrees with the engine it was exported from is the one
    # failure mode that cannot be caught downstream.
    response_kernel
    # Mono-energetic Geant4 spheres: dose-depth and per-species spectra (flux
    # and shape) for 1/2/5 MeV electrons, 0.1/1 MeV photons and 30 MeV
    # protons, absolute per unit incident fluence. ~2 min.
    reference_mono_spectra
    # Per-species flux and spectral shape behind the Geant4 slabs: 5 MeV e⁻
    # through Al / Fe / W, 100 MeV p through Al (n, γ secondaries). ~1 min.
    reference_slab_species_shape
    # Cross sections and stopping across Z (H–W, water, polyethylene), no
    # transport: photon partials and the multigroup photon block vs XCOM,
    # electron / proton / alpha stopping and ranges vs ESTAR / PSTAR / ASTAR
    # (~10 s); every species block's tracker rates equal the operator, exactly
    # (~5 s); thermal neutron absorption vs the 2200 m/s values and the
    # neutron group totals vs the collapsed pointwise evaluation (~10 s).
    xs_reference_nist
    tracker_rates_all_species
    neutron_thermal_absorption
    hadron_xs_collapse
    # Photon-only transport in infinite Fe / water / W reproduces the photon
    # block's own P0 balance, annihilation included (~20 s).
    photon_transport_consistency
    # Secondary emission angle vs PHITS: 1 GeV protons and 50 MeV electrons on
    # Al and W, 6 angles; known gaps pinned (#44, #45, #46) (~60 s).
    reference_phits_angular
    # Displacement-damage and ionising dose at a thin point detector (3D
    # adjoint, one run refolded) vs a direct Geant4 damage tally: Si cell behind
    # 1-500 um Al, AP9 protons and AE9 electrons (~2 min; GaAs and Ge run where
    # the library carries them).
    reference_thin_cell_ddd
    # Ionising dose in silicon behind 1 um - 1 mm of aluminium, 1D forward and
    # 3D adjoint vs Geant4: AP9 protons and AE9 electrons at 1, 10, 100 and
    # 1000 um. The electron bands pin a known over-read (~2 min).
    dose_depth_thin_shield
    # Point detectors inside a 5 cm x 5 cm x 1 um aluminium sheet, through the
    # CLI as the viewer runs them: `srtc raytrace` against the closed-form path
    # distribution of a box (0.2%), and the 3D point adjoint against that
    # raytrace. Plasma and trapped spectra; centre, near a face, near an edge.
    # The gate on geometry artefacts in very thin parts (~3 min).
    thin_slab_point_detector
    # Same seed twice is bit-identical, and the parallel path's answer does not
    # depend on the job count. A schedule-dependent RNG stream passes every
    # physics band in this list while making results unreproducible, so nothing
    # else here can catch it. The open sequential-vs-parallel seeding difference
    # is an #[ignore]d target inside.
    reproducibility
    # Structural tier (tests/validation/suites.toml): library loads and builds,
    # weight / particle / energy conservation and the rustino closed forms,
    # forward/adjoint consistency, raytrace path integration against closed
    # forms, committed inputs. Seconds each.
    multigroup_on_demand
    estar_stopping_check
    adjoint_surface_coupling
    rustino_forward_1d_3d
    rustino_power_law_spectrum
    mono_forward_1d_3d
    annihilation_photons_3d
    neutron_adjoint
    raytrace_cube_analytic
    raytrace_chord_distributions
    raytrace_cube_3d_parity
    raytrace_mcnp_geometry
    raytrace_multi_material
    raytrace_sphere_parity
    raytrace_sphere_1d_parity
    raytrace_spectrum_parity
    raytrace_curve_deck
    # Gated suites no CI job ran until 2026-12-06. The two adjoint transpose
    # toys need no data (discrete_brems_toy ~5 s, adjoint_csd_toy ~2 min); the
    # viewer's `srtc mc3d` point adjoint must match the validated spherical
    # adjoint (~15 s); raytrace spectrum mode must slow protons through each
    # material's own table (~5 s); the spherical adjoint's volume σ and pinned
    # Al attenuation (~15 s).
    discrete_brems_toy
    adjoint_csd_toy
    adjoint_point_reconciliation
    raytrace_spectrum_per_material
    spherical_adjoint_debug
    # Three targets no tier named until 2026-12-12, so they ran nowhere: every
    # material is transported at its own cell density; `srtc mc3d` refuses a
    # config whose xs_path holds no library (issue #34); and the streaming
    # writer the library build uses. A second each.
    mc3d_cell_density
    mc3d_missing_library
    cell_materials_cli
    library_coverage_cli
    multigroup_streaming_writer
    # Input mistakes and display options that used to change a dose silently
    # (#148 #152 #153 #168 #171), a few seconds each.
    silent_wrong_dose
  )
  # Heavier gates that were also unnamed: absolute forward <-> adjoint
  # consistency of 3D electron transport, and the curve-mode raytrace against
  # the 3D point adjoint on cubes and spheres. 143 s and 96 s on 96 cores, so
  # tens of minutes on a 4-core hosted runner: the nightly job and a release
  # run set SRTC_CI_SLOW=1; a pull request does not pay for them.
  if [[ "${SRTC_CI_SLOW:-0}" == "1" ]]; then
    # photon_reciprocity_3d (issue #25): the same absolute check for a photon
    # line behind Fe / Al / W. ~3 min on 96 cores.
    tests+=(reciprocity_absolute_3d raytrace_vs_adjoint_shapes photon_reciprocity_3d)
  else
    echo "==> [physics] reciprocity_absolute_3d, raytrace_vs_adjoint_shapes, photon_reciprocity_3d: not run (set SRTC_CI_SLOW=1)"
  fi

  # Keep only this shard's targets (all of them when the tier runs whole).
  if [[ "$SHARD" != 0 ]]; then
    local all=("${tests[@]}") t
    tests=()
    for t in "${all[@]}"; do
      [[ "$(shard_of "$t")" == "$SHARD" ]] && tests+=("$t")
    done
    if [[ ${#tests[@]} -eq 0 ]]; then
      echo "error: shard ${SHARD} holds no test target; fix shard_of" >&2
      exit 1
    fi
  fi

  # Build every binary first in one cargo call, so cargo compiles and links
  # them in parallel; the loop below then only runs them.
  echo "==> [physics] building ${#tests[@]} integration test binaries"
  $CARGO test "${RELEASE[@]}" "${FEATURES[@]}" --no-run "${tests[@]/#/--test=}"

  local skips r raw
  for t in "${tests[@]}"; do
    raw=0
    for r in "${RAW_TARGETS[@]}"; do [[ "$r" == "$t" ]] && raw=1; done
    if [[ "$raw" == 1 && "$RAW_STORE" == 0 ]]; then
      echo "==> [physics] integration test ${t}: skipped (reads the raw evaluations; none on disk)"
      SKIPPED+=("$t (no raw evaluations)")
      continue
    fi
    skips=()   # a read loop, not mapfile: macOS ships bash 3.2
    while IFS= read -r r; do skips+=("$r"); done < <(skip_args "$t")
    if [[ ${#skips[@]} -gt 0 ]]; then
      echo "==> [physics] integration test ${t} (charged-particle library; skipping:$(printf ' %s' "${skips[@]}" | sed 's/ --skip//g'))"
      SKIPPED+=("$t:$(printf ' %s' "${skips[@]}" | sed 's/ --skip//g')")
      run_what_is_left "$t" "${skips[@]}"
    else
      echo "==> [physics] integration test ${t}"
      keep_going "$t" checked "$t" \
        $CARGO test "${RELEASE[@]}" "${FEATURES[@]}" --test "$t" -- --show-output
    fi
  done

  if in_unit_test_shard; then
    echo "==> [physics] library unit tests, on ${MG_OUT}"
    keep_going "unit tests with a library" run_unit_tests_with_library
  fi

  # The production-config electron backscatter guard (would have caught the
  # matrix_csd=true diagnostic artifact). Run ONLY the asserting test — the rest of
  # this target is slow, non-asserting --nocapture diagnostics.
  if in_last_shard; then
    echo "==> [physics] production electron backscatter is physical"
    keep_going electron_backscatter checked electron_backscatter \
      $CARGO test "${RELEASE[@]}" "${FEATURES[@]}" --test electron_backscatter \
      production_electron_backscatter_is_physical -- --show-output
  fi

  if [[ ${#SKIPPED[@]} -gt 0 ]]; then
    echo "==> [physics] NOT RUN on this library (run them on a full library with the raw"
    echo "    evaluations before merging a data change; docs/DEVELOPING.md):"
    printf '      %s\n' "${SKIPPED[@]}"
  fi

  if [[ ${#FAILED[@]} -gt 0 ]]; then
    report_not_run
    echo "==> [physics] ${#FAILED[@]} target(s) FAILED: ${FAILED[*]}" >&2
    return 1
  fi
}

case "$MODE" in
  # Shell-eval'able material lists, so the CI job that establishes a library on a
  # cold cache uses the SAME sets this script expects rather than a second copy
  # that drifts. See .github/workflows/ci.yml.
  # The targets shard $2 runs, one per line, for checking the split by hand.
  print-shard)
    SRTC_CI_SHARD="${2:?usage: $0 print-shard K}/${PHYSICS_SHARDS}"
    sed -n '/^  local tests=(/,/^  )/p' "$0" | grep -E '^    [a-z0-9_]+$' | tr -d ' ' \
      | while IFS= read -r t; do [[ "$(shard_of "$t")" == "$2" ]] && echo "$t"; done
    exit 0
    ;;
  print-materials)
    printf 'POINTWISE_MATERIALS=%q\n' "$POINTWISE_MATERIALS"
    printf 'MG_MATERIALS=%q\n' "$MG_MATERIALS"
    exit 0
    ;;
  fast) run_fast ;;
  cad) run_cad_tests ;;
  gaps) run_known_gaps ;;
  physics) run_physics ;;
  all)
    run_fast
    run_physics
    ;;
  *)
    echo "Usage: $0 {fast|cad|physics|all|gaps|print-materials|print-shard K}" >&2
    exit 1
    ;;
esac

report_not_run
echo "==> ci_run_tests.sh ${MODE}: OK"
