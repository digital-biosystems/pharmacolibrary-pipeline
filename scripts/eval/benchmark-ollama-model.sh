#!/usr/bin/env bash
set -euo pipefail
# ddd benchmark for ONE local Ollama model → tag ollama__<model>, scored against the curated truth.
#
#   BENCH_MODEL=muse-glimmer:30b scripts/eval/benchmark-ollama-model.sh --ollama-url http://host:56456
#
# Vision follows the model: its table page re-reads are its own (a text-only model such as
# gpt-oss falls back to the vision default, logged as '[vision] … has no vision capability').
# --force re-runs the modelling stages so the score reflects the current code.
MODEL="${BENCH_MODEL:?set BENCH_MODEL (an Ollama model tag)}"
SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"

source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "ddd-benchmark-${MODEL//[:\/]/_}.log" "$@"

export PUBLISHER_DIRECT=1
export PK_AGENT_INSECURE_SSL=1
export PK_SCHOLAR_XCHECK=0
python -m pharmacolib.pk.scholar_agent_set --source ddd --benchmark --backend ollama \
  --force --model "$MODEL" --no-fallback "$@"
"$REPO_ROOT/scripts/eval/benchmark-regtest.sh" --backend ollama --model "$MODEL"
