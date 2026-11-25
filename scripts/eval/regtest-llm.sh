#!/usr/bin/env bash
set -euo pipefail

# LIVE (LLM) regression: the same question and the same report as regtest.sh, but exercising
# the stages the deterministic gate skips.
#
#   regtest.sh      replays the frozen _screenv2/_locatev2/_transcribev2 fixtures and re-runs
#                   ONLY the non-LLM stages (interpret with no backend → validate). It cannot
#                   see a regression in the stages that PRODUCE those fixtures.
#   regtest-llm.sh  re-derives screen → locate → transcribe → interpret with the LLM, then
#                   scores the result against the same curated _truth_pk.yaml.
#
# The run goes to a THROWAWAY copy of the regression KB (<knowledgebase>/_eval/scratch/live_run/):
# a live run must never overwrite the tracked fixtures the deterministic gate depends on. Scoring
# reuses evaluation.score_pk with the two roots split — extraction from the scratch KB, truth from
# data/truth — exactly as the benchmark scorer does.
#
# Usage:
#   scripts/eval/regtest-llm.sh                      # every curated drug, qwen3.6:27b-q8_0
#   scripts/eval/regtest-llm.sh metformin            # one drug
#   scripts/eval/regtest-llm.sh metformin --by-paper # list every FP/FN parameter
#   MODEL=gpt-oss:120b scripts/eval/regtest-llm.sh   # another model
#   OLLAMA_URL=http://host:port scripts/eval/regtest-llm.sh
#
# Env: MODEL, BACKEND, OLLAMA_URL. Extra args after the drug go to eval_truth.
#
# This REPORTS; it does not gate. Scores differ from the deterministic ones by design (the LLM
# tiers both add and lose parameters), so they are not comparable with baseline_scores.yaml.

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(cd -- "$(dirname -- "$SCRIPT")/../.." && pwd)"

source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
export PK_SCHOLAR_XCHECK=0

BACKEND="${BACKEND:-ollama}"
MODEL="${MODEL:-qwen3.6:27b-q8_0}"
OLLAMA_URL="${OLLAMA_URL:-${OLLAMA_HOST:-http://127.0.0.1:11434}}"
LIVE_KB="$(python -c 'from pharmacolib import paths; print(paths.eval_root())')/scratch/live_run/kb"
TRUTH_KB="data/truth"

drug=""
if [[ $# -gt 0 && "$1" != -* ]]; then
  drug="$1"
  shift
fi

live_args=(--live-scratch --backend "$BACKEND" --model "$MODEL" --ollama-url "$OLLAMA_URL")
eval_args=(--kb-root "$LIVE_KB" --truth-root "$TRUTH_KB")
if [[ -n "$drug" ]]; then
  live_args+=(--drug "$drug")
  eval_args+=(--drug "$drug")
fi
# --no-fallback: a dropped host must never be papered over by silently switching to the local
# Ollama and a DIFFERENT model — that would make the reported score describe no model at all.
live_args+=(--no-fallback)

echo "[regtest-llm] $BACKEND / $MODEL  →  $LIVE_KB (throwaway; fixtures untouched)"
live_log="$(mktemp)"
trap 'rm -f "$live_log"' EXIT
if ! python -m pharmacolib.evaluation.regression "${live_args[@]}" >"$live_log" 2>&1; then
  {
    echo "[regtest-llm] the live run exited non-zero — reporting whatever it produced:"
    tail -n 15 "$live_log"
    echo
  } >&2
fi

python -m pharmacolib.evaluation.score_pk "${eval_args[@]}" "$@"
