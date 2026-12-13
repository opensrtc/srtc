#!/usr/bin/env bash
# Decide whether a change needs the Physics validation job. See docs/CI.md.
#
# Reads changed file paths on stdin, one per line, and prints "true" or "false".
#
# The list below is the files that CANNOT change a physics result: the physics
# job neither compiles nor reads them. Everything else needs the job, so a path
# nobody thought about runs physics rather than skipping it. Add to the list
# only after checking that scripts/ci_run_tests.sh physics does not touch the
# path -- python/ and examples/ are absent on purpose, because that tier runs
# the scripting package and the example decks against the real engine.
set -euo pipefail

needs=false
reason=""
seen=0
while IFS= read -r path; do
  [ -n "$path" ] || continue
  seen=$((seen + 1))
  case "$path" in
    # This workflow and its setup action define the physics jobs, so a change
    # to either is tested by them.
    .github/workflows/ci.yml | .github/actions/physics-setup/*) ;;
    web/* | docs/* | packaging/* | .github/* | crates/viewer-server/*) continue ;;
    .cargo/audit.toml) continue ;;
    */*) ;;
    *.md | LICENSE | CITATION.cff | .gitignore | .dockerignore) continue ;;
    Dockerfile | Dockerfile.* | docker-compose.yml | docker-compose.*.yml) continue ;;
  esac
  needs=true
  reason="$path"
  break
done

# An empty list is far more likely a failed diff than a change with no files.
if [ "$seen" -eq 0 ]; then
  needs=true
  reason="(no changed files were listed)"
fi

if [ "$needs" = true ]; then
  echo "physics needed: $reason" >&2
else
  echo "physics not needed: every changed file is outside the physics job's inputs" >&2
fi
echo "$needs"
