#!/usr/bin/env bash
# Runs one srtc-cad test binary on macOS (cargo's `runner`).
#
# A process that used OpenCASCADE crashes there while it exits, in OpenCASCADE's own
# static destructors (#149). `srtc-cad` leaves without running them; a test binary
# cannot, as its harness owns the exit. So signal 11 counts as success, but only after
# the harness has reported that every test passed.
set -uo pipefail
log="$(mktemp)"
trap 'rm -f "$log"' EXIT
"$@" 2>&1 | tee "$log"
status=${PIPESTATUS[0]}
if [[ $status == 139 ]] && tail -n 3 "$log" | grep -q '^test result: ok\. .* 0 failed;'; then
  echo "note: all tests passed, then the process crashed while exiting (OpenCASCADE on macOS, #149)"
  exit 0
fi
exit "$status"
