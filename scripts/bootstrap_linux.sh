#!/usr/bin/env bash
# Renamed: scripts/bootstrap.sh now covers Linux and macOS. Kept so old docs and
# muscle memory still work.
exec "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/bootstrap.sh" "$@"
