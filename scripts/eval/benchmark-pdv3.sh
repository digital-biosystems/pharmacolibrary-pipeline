#!/usr/bin/env bash
set -euo pipefail
# PD v3 (pk.scholarpd_v3, one reading call per paper) on the ddd truth papers → its own overlay
# benchmark/pdv3__{backend}__{model}/kb, then scored with the same PD scorer as v2 and naive.
#
#   PDV3_MODEL=qwen3.8:27b-mtp-q8_0 PDV3_URL=http://example.invalid scripts/eval/benchmark-pdv3.sh
#   PDV3_MODEL=glm-5.3-flash PDV3_URL=https://ollama.com scripts/eval/benchmark-pdv3.sh   # OLLAMA_API_KEY
#   PDV3_BACKEND=openai PDV3_MODEL=gpt-6-luna OPENAI_REASONING_EFFORT=high scripts/eval/benchmark-pdv3.sh
# Compare: ollama__{model} (v2 staged), naive__ollama__{model} (one call, all domains).
SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
source "$REPO_ROOT/scripts/lib/eval_paths.sh"
BACKEND="${PDV3_BACKEND:-ollama}"
MODEL="${PDV3_MODEL:-qwen3.8:27b-mtp-q8_0}"
URL="${PDV3_URL:-${OLLAMA_HOST:-http://127.0.0.1:11434}}"
source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "ddd-benchmark-pdv3-${MODEL//[:\/]/_}.log" "$@"
export PK_AGENT_INSECURE_SSL=1
case "$URL" in https://ollama.com*) export PK_OLLAMA_SCHEMA_IN_PROMPT=1 PK_OLLAMA_THINK_LEVEL=low ;; esac
python -m pharmacolib.pk.scholarpd_v3 --source ddd --truth-only --overlay \
  --backend "$BACKEND" --model "$MODEL" --ollama-url "$URL" "$@"
TAG=$(python -c "from pharmacolib.pk.scholarpd_v3 import overlay_tag; print(overlay_tag('$BACKEND','$MODEL'))")
python -m pharmacolib.evaluation.score_pd --kb-root "$BENCH_ROOT/$TAG/kb" \
  --truth-root data/truth --source ddd --by-paper
