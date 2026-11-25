#!/usr/bin/env bash
set -euo pipefail

# Run the deterministic regression then report scores with eval_truth.
# Usage: scripts/eval/regtest.sh [drug] [--by-paper]
REPO_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)"

source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
export PK_SCHOLAR_XCHECK=0

drug=""
if [[ $# -gt 0 && "$1" != -* ]]; then
  drug="$1"
  shift
fi

regression_args=(--deterministic)
eval_args=()
if [[ -n "$drug" ]]; then
  regression_args+=(--drug "$drug")
  eval_args+=(--drug "$drug")
fi

# Regenerate interpret/validate in the test KB before reporting the evaluation.
#
# run_regression.py also compares against baseline_scores.yaml and exits 1 when accuracy drops.
# That gate belongs to `pytest test/test_regression.py`, not here — this script REPORTS scores. It used
# to discard the output and let `set -e` kill the script on that exit, so a stale baseline made
# regtest.sh print nothing at all and return 1, hiding the very line that explained why. Keep
# going, and surface the captured output so a non-zero exit explains itself.
regression_log="$(mktemp)"
trap 'rm -f "$regression_log"' EXIT
if ! python -m pharmacolib.evaluation.regression "${regression_args[@]}" >"$regression_log" 2>&1; then
  {
    echo "[regtest] run_regression.py exited non-zero (baseline gate or a run error) —"
    echo "[regtest] reporting current scores anyway; \`pytest test/test_regression.py\` is the gate."
    tail -n 15 "$regression_log"
    echo
  } >&2
fi
python -m pharmacolib.evaluation.score_pk "${eval_args[@]}" "$@"