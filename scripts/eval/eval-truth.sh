#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT="$(git -C "$(dirname -- "${BASH_SOURCE[0]}")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"

export PUBLISHER_DIRECT=1
python -m pharmacolib.evaluation.score_pk --by-paper
