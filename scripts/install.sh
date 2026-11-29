#!/usr/bin/env bash
# Convenience entry point; see bootstrap.sh for details.
exec "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/bootstrap.sh" "$@"
