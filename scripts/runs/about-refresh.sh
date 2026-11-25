#!/usr/bin/env bash
set -euo pipefail
# Refresh every drug's About summary (pharmacolib.drug_about, prompt v2) on e-INFRA CZ:
#   1. Wikidata items for drugs not matched yet         (drug_about --fetch)
#   2. the English Wikipedia lead of each matched item  (about_facts --fetch-wikipedia)
#   3. the TDM list: curated drugs + candidates         (tdm_list --scan)
#   4. one LLM call per drug whose facts or prompt changed, then the summary into every
#      engineer model's Documentation                   (drug_about --write --apply-models)
# Sends only public facts (Wikidata, Wikipedia lead, WHO ATC names, EMA status counts, DrugBank
# status groups and structured routes) to llm.ai.e-infra.cz. One call a drug, about 1.5k tokens in.
#   scripts/runs/about-refresh.sh [--source all|ddd|dku|…] [--force]
# WORKERS (default 2) are parallel calls: one e-INFRA slot's worth; the queues share 4 slots.
# Afterwards rebuild the docs site and, before a dataset release, repack the research dataset.
SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
MODEL="${ABOUT_MODEL:-qwen3.8-27b}"
WORKERS="${WORKERS:-2}"
source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "about-refresh.log" "$@"
export REQUESTS_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt
SRC=(--source all); FORCE=()
while [ $# -gt 0 ]; do
  case "$1" in
    --source) SRC=(--source "$2"); shift 2 ;;
    --force)  FORCE=(--force); shift ;;
    *) echo "about-refresh.sh: unknown option $1" >&2; exit 2 ;;
  esac
done
python -m pharmacolib.drug_about "${SRC[@]}" --fetch
python -m pharmacolib.about_facts "${SRC[@]}" --fetch-wikipedia
python -m pharmacolib.tdm_list "${SRC[@]}" --scan
python -m pharmacolib.drug_about "${SRC[@]}" --write --apply-models "${FORCE[@]}" \
  --backend einfracz --model "$MODEL" --workers "$WORKERS"
