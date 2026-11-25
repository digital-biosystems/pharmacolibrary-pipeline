#!/usr/bin/env bash
# LLM reading of DrugBank's ADME prose (pharmacolib.adme_text_llm) on ollama.com:
# the body sites each Absorption / Metabolism / Route-of-elimination paragraph STATES, cached in
# data/adme/text_sites_llm.json for the Sites page. Sends the DrugBank paragraphs to ollama.com.
#
#   OLLAMA_API_KEY=… scripts/runs/adme-text-llm-cloud.sh            # every KB drug (--all)
#   scripts/runs/adme-text-llm-cloud.sh --drug semaglutide --force
# Env: OLLAMA_API_KEY or OLLAMA_API_KEY_FILE, CLOUD_MODEL (glm-5.3-flash), WORKERS (4).
set -euo pipefail

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"

if [ -z "${OLLAMA_API_KEY:-}" ] && [ -n "${OLLAMA_API_KEY_FILE:-}" ]; then
  OLLAMA_API_KEY="$(tr -d '[:space:]' < "$OLLAMA_API_KEY_FILE")"
  export OLLAMA_API_KEY
fi
: "${OLLAMA_API_KEY:?set OLLAMA_API_KEY or OLLAMA_API_KEY_FILE (an ollama.com API key)}"
MODEL="${CLOUD_MODEL:-glm-5.3-flash}"
HOST="${CLOUD_HOST:-https://ollama.com}"
code=$(curl -sk -o /dev/null -w '%{http_code}' -m 30 -H "Authorization: Bearer $OLLAMA_API_KEY" \
       "$HOST/api/me" -d '{}' || true)
[ "$code" = 200 ] || { echo "ollama.com rejected the key (HTTP $code) — not starting" >&2; exit 2; }

ARGS=("$@")
[ ${#ARGS[@]} -gt 0 ] || ARGS=(--all)

source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "adme-text-llm-${MODEL//[:\/]/_}.log" "$@"

export PK_AGENT_INSECURE_SSL=1
export PK_OLLAMA_SCHEMA_IN_PROMPT=1                 # the hosted API ignores format=<schema>
export PK_OLLAMA_THINK_LEVEL="${CLOUD_THINK:-low}"  # think=False leaks reasoning into the answer
echo "[adme-text] $(date -Is) model=$MODEL host=$HOST workers=${WORKERS:-4} args=${ARGS[*]}"
python -m pharmacolib.adme_text_llm "${ARGS[@]}" \
  --backend ollama --model "$MODEL" --ollama-url "$HOST" --workers "${WORKERS:-4}"
echo "[adme-text] $(date -Is) done"
