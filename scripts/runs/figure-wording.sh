#!/usr/bin/env bash
# Short rewrites of figure titles and notes on papers without a redistribution licence, for the
# public graph exports . Calls e-INFRA CZ one figure at a time. Resumes: a
# figure with a row in data/graph_export/figure_wording.jsonl is not asked again.
#
#   scripts/runs/figure-wording.sh                  # every drug and toxin
#   scripts/runs/figure-wording.sh --source ddd,dbs,dph
#
# Log: logs/figure-wording.log; Ctrl-C detaches, the job keeps running.
set -uo pipefail
SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"   # absolute: detach_self re-execs this file
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "figure-wording.log" "$@"
python -m pharmacolib.export.figure_wording "$@"
