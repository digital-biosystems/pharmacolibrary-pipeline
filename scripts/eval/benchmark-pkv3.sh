#!/usr/bin/env bash
set -euo pipefail
# PK v3 (pk.scholarpk_v3: staged screen + locate, ONE reading call per located paper, then the
# staged deterministic interpret + validate) on the ddd panel → benchmark/pkv3__{backend}__{model}/kb,
# scored beside the staged tag it shares its gate with.
#
#   PKV3_MODEL=glm-5.3-flash PKV3_URL=https://ollama.com scripts/eval/benchmark-pkv3.sh   # OLLAMA_API_KEY
#   PKV3_MODEL=qwen3.8:27b-mtp-q8_0 PKV3_URL=http://example.invalid scripts/eval/benchmark-pkv3.sh
# PKV3_GATE (default benchmark/{backend}__{model}, the staged run of the same model) lends its
# screen + locate caches; extra args go to scholarpk_v3 (--truth-only, --force).
SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
source "$REPO_ROOT/scripts/lib/eval_paths.sh"
BACKEND="${PKV3_BACKEND:-ollama}"
MODEL="${PKV3_MODEL:-glm-5.3-flash}"
URL="${PKV3_URL:-https://ollama.com}"
STAGED="${BACKEND}__${MODEL//[^A-Za-z0-9]/_}"
GATE="${PKV3_GATE:-$BENCH_ROOT/$STAGED}"
source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "ddd-benchmark-pkv3-${MODEL//[:\/]/_}.log" "$@"
export REQUESTS_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt PK_AGENT_INSECURE_SSL=1
case "$URL" in https://ollama.com*) export PK_OLLAMA_SCHEMA_IN_PROMPT=1 PK_OLLAMA_THINK_LEVEL=low ;; esac
python -m pharmacolib.pk.scholarpk_v3 --source ddd --overlay \
  --backend "$BACKEND" --model "$MODEL" --ollama-url "$URL" --screen-from "$GATE" "$@"
TAG=$(python -c "from pharmacolib.pk.scholarpk_v3 import overlay_tag; print(overlay_tag('$BACKEND','$MODEL'))")
python -m pharmacolib.evaluation.score_benchmark --tag "$TAG" --tag "$STAGED" \
  --tag "naive__${STAGED}" --by-paper --no-save || true
