#!/usr/bin/env bash
set -euo pipefail

# Rebuild the regression test KB (<knowledgebase>/_eval/regression) for one or more drugs.
# Usage: scripts/eval/buildkb.sh <drug> [more drugs...]
REPO_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)"

source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"

if [[ $# -lt 1 ]]; then
  echo "usage: $0 <drug> [more drugs...]" >&2
  exit 1
fi

python -m pharmacolib.evaluation.build_test_kb "$@"