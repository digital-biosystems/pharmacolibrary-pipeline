#!/usr/bin/env bash
# The evidence graph for the whole knowledge base (export.graph_sync): the curated panels first,
# then every drug, the toxins, --gc, and the passage vectors of the evidence scope (abstract,
# results, tables, passages a parameter's value was found in) on e-INFRA CZ.
#
#   scripts/runs/graph-sync-all.sh                 # sync + gc + embed
#   GRAPH_EMBED=0 scripts/runs/graph-sync-all.sh   # sync + gc only
#
# Resumable: a sync skips drugs whose inputs are unchanged, --embed sends only passages without
# a vector from its model. The graph comes from PK_GRAPH_URI or pharmacolibrary.local.json; the
# e-INFRA key from EINFRACZ_API_KEY or ~/.config/pharmacolibrary/einfracz_api_key. NOTE: the
# embedding sends paper text (closed licences included) to llm.ai.e-infra.cz.
set -uo pipefail
SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"   # absolute: detach_self re-execs this file
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "graph-sync-all.log" "$@"
export SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt REQUESTS_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt
sync() { python -m pharmacolib.export.graph_sync "$@" || echo "[graph-sync-all] $* had failures"; }
for source in dbs dph dse dn1 all; do
  echo "[graph-sync-all] === --source $source ==="
  sync --source "$source"
done
echo "[graph-sync-all] === toxins ==="
PHARMACOLIB_TOXIN_MODE=1 sync --source toxins
sync --gc
if [[ "${GRAPH_EMBED:-1}" != 0 ]]; then
  echo "[graph-sync-all] === embed (evidence scope) ==="
  python -m pharmacolib.export.graph_sync --embed --backend einfracz --scope evidence --batch 32
fi
echo "[graph-sync-all] done"
