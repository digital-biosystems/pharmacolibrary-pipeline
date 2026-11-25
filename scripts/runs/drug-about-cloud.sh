#!/usr/bin/env bash
set -euo pipefail
# Drug summaries (pharmacolib.drug_about): Wikidata facts, then one short LLM call per
# drug on ollama.com, then the summary into every engineer model's Documentation.
# Sends only public facts (Wikidata, WHO ATC names, EMA status counts, DrugBank status groups).
#   OLLAMA_API_KEY=… scripts/runs/drug-about-cloud.sh [--source all|dbs|…] [--force]
SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
MODEL="${ABOUT_MODEL:-glm-5.3-flash}"
WORKERS="${WORKERS:-4}"
source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "drug-about-cloud.log" "$@"
export REQUESTS_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt PK_AGENT_INSECURE_SSL=1
export PK_OLLAMA_SCHEMA_IN_PROMPT=1 PK_OLLAMA_THINK_LEVEL=low
ARGS=("$@"); [ ${#ARGS[@]} -eq 0 ] && ARGS=(--source all)
python -m pharmacolib.drug_about "${ARGS[@]}" --fetch --write --apply-models \
  --model "$MODEL" --ollama-url https://ollama.com --workers "$WORKERS"
