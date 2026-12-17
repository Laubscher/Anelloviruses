#!/usr/bin/env bash
set -euo pipefail
repo="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
export PYTHONPATH="$repo${PYTHONPATH:+:$PYTHONPATH}"
if (( $# == 0 )); then
  exec "${PYTHON:-python3}" -m scanellome_db --help
fi
command_name="$1"
shift
exec "${PYTHON:-python3}" -m scanellome_db "$command_name" --repo "$repo" "$@"
