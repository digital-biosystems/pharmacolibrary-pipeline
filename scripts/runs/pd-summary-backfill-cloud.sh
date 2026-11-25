#!/usr/bin/env bash
# Write the one-sentence PD summaries (pk.pd_summary) for every drug with PD records, with the
# HOSTED Ollama API. Cached summaries for unchanged facts + the same model are kept; each
# summary records the model that wrote it, and the docs render it as the paper's account
# "summarised by {model}, not checked by a person".
#
#   OLLAMA_API_KEY=… scripts/runs/pd-summary-backfill-cloud.sh                 # all drugs
#   OLLAMA_API_KEY=… scripts/runs/pd-summary-backfill-cloud.sh --source ddd
#   OLLAMA_API_KEY_FILE=~/.ollama_api_key CLOUD_MODEL=kimi-k3 WORKERS=2 …
#
# The key comes from the environment or a file (mode 600) — never write it into this file or a
# log. SENDS each PD record and the paper paragraphs about its response and model (paper text)
# to ollama.com. Certificate checks are OFF (TLS-intercepting proxy, as for the cloud benchmark).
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
[ ${#ARGS[@]} -gt 0 ] || ARGS=(--source all)

source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "pd-summary-backfill-${MODEL//[:\/]/_}.log" "$@"

export PK_AGENT_INSECURE_SSL=1
export PK_OLLAMA_SCHEMA_IN_PROMPT=1                 # the hosted API ignores format=<schema>
export PK_OLLAMA_THINK_LEVEL="${CLOUD_THINK:-low}"  # think=False leaks reasoning into the answer
echo "[backfill] $(date -Is) model=$MODEL host=$HOST workers=${WORKERS:-4} args=${ARGS[*]}"
python -m pharmacolib.pk.pd_summary "${ARGS[@]}" \
  --backend ollama --model "$MODEL" --ollama-url "$HOST" --workers "${WORKERS:-4}"
echo "[backfill] $(date -Is) done"
