#!/usr/bin/env bash
# The public demo of the evidence graph (tier 2): the ddd, dbs and dph drugs, every
# paper's values with its citation, text of open-access papers only where a parameter cites it.
# Built in a scratch Neo4j (127.0.0.1:7689); the live graph is only read. Chunks the live graph
# has no vector for are embedded for the export on e-INFRA CZ. Run scripts/runs/figure-wording.sh first.
#
#   scripts/runs/graph-export-demo.sh                        # into ~/knowledgebase/exports
#   scripts/runs/graph-export-demo.sh --out DIR --source ddd
#
# Log: logs/graph-export-demo.log; Ctrl-C detaches, the job keeps running.
set -uo pipefail
SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"   # absolute: detach_self re-execs this file
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "graph-export-demo.log" "$@"
python -m pharmacolib.export.graph_export --tier demo --embed-missing \
  --out "$HOME/knowledgebase/exports" "$@"
