#!/usr/bin/env bash
# Source before running PHITS (especially MPI builds).
#
# PHITS 3.33 linux MPI binaries link against Intel oneAPI MPI:
#   libmpi.so.12, libmpifort.so.12
# Without oneAPI on PATH/LD_LIBRARY_PATH you get:
#   "error while loading shared libraries: libmpifort.so.12"
#
# Usage:
#   source scripts/phits_env.sh
#   "$PHITS_SH" deck.inp
#
# Optional overrides:
#   PHITS_ROOT   — PHITS install root (contains bin/, data/)
#   ONEAPI_ROOT  — Intel oneAPI root (default /opt/intel/oneapi)

: "${ONEAPI_ROOT:=/opt/intel/oneapi}"
: "${PHITS_ROOT:=${PHITS_ROOT:-${PHITS_DIR:-}}}"

# Last resort: a PHITS install under $HOME, which is where the NEA tarball
# unpacks by default. PHITS is licensed per user and is not bundled with SRTC, so
# there is no path that is right for everyone -- set PHITS_ROOT if yours differs.
if [[ -z "${PHITS_ROOT}" ]]; then
  for cand in "$HOME"/phits/*/phits "$HOME"/phits; do
    if [[ -d "$cand/bin" ]]; then
      PHITS_ROOT="$cand"
      break
    fi
  done
fi

if [[ -n "${PHITS_ROOT}" ]]; then
  export PHITS_DIR="${PHITS_DIR:-$PHITS_ROOT}"
  export PHITS_SH="${PHITS_SH:-$PHITS_ROOT/bin/phits.sh}"
fi

# Intel MPI runtime + mpiexec (phits.sh calls mpiexec when input has $MPI).
if ! command -v mpiexec >/dev/null 2>&1; then
  if [[ -f "$ONEAPI_ROOT/setvars.sh" ]]; then
    # shellcheck disable=SC1091
    # setvars is idempotent; --force re-applies when switching shells.
    source "$ONEAPI_ROOT/setvars.sh" --force >/dev/null 2>&1 || true
  fi
fi

if [[ -n "${PHITS_SH:-}" && -x "${PHITS_SH}" ]]; then
  export PATH
  case ":$PATH:" in
    *":$(dirname "$PHITS_SH"):"*) ;;
    *) PATH="$(dirname "$PHITS_SH"):$PATH" ;;
  esac
fi

if command -v mpiexec >/dev/null 2>&1; then
  export PHITS_MPI_READY=1
else
  unset PHITS_MPI_READY
  echo "phits_env: warning: mpiexec not found; PHITS \$MPI runs will fail" >&2
  echo "  Install Intel oneAPI MPI or: source $ONEAPI_ROOT/setvars.sh" >&2
fi
