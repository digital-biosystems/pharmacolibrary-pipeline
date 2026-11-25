#!/usr/bin/env bash
# runcellml <model.cellml> [options] — simulate a CellML model, write CSV + PNG + JSON.
# Needs libcellml: pip install libcellml   (scipy/matplotlib already required by this repo)
set -euo pipefail
REPO_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)"
[[ -f "$HOME/venv/bin/activate" ]] && source "$HOME/venv/bin/activate"
exec python "$REPO_ROOT/scripts/cellml/runcellml.py" "$@"
