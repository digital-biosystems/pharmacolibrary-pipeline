#!/usr/bin/env bash
# The public open export of the evidence graph (tier 3): every drug and toxin,
# full text only of papers under a Creative Commons or public-domain licence, every other
# paper as values with its citation. Built in a scratch Neo4j (127.0.0.1:7689); the live graph
# is only read. 3 to 7 hours for the whole KB. Run scripts/runs/figure-wording.sh first. Chunks
# with no vector to copy are embedded for the export on e-INFRA CZ.
#
#   scripts/runs/graph-export-open.sh --out "<mounted-drive>/Pharmacolibrary/exports"
#   scripts/runs/graph-export-open.sh --out DIR --resume     # continue a build that stopped
#
# Log: logs/graph-export-open.log; Ctrl-C detaches, the job keeps running.
set -uo pipefail
SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"   # absolute: detach_self re-execs this file
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "graph-export-open.log" "$@"
python -m pharmacolib.export.graph_export --tier open --embed-missing "$@"
