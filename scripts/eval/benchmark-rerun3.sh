#!/usr/bin/env bash
set -euo pipefail
# Repeat a ddd benchmark on a few drugs into separate overlay roots, to tell LLM variance
# from a real regression without overwriting the model's full-panel tag under benchmark/.
#
#   BENCH_HOST=http://example.invalid scripts/eval/benchmark-rerun3.sh r1 [r3 ...]
#
# Env: BENCH_MODEL (default qwen3.8:27b-mtp-q8_0), BENCH_DRUGS (default allopurinol,metformin,
# tolvaptan), BENCH_OUT (default benchmark-rerun3). Each run label → $BENCH_OUT/<label>/{tag}/.
SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
HOST="${BENCH_HOST:?set BENCH_HOST}"
MODEL="${BENCH_MODEL:-qwen3.8:27b-mtp-q8_0}"
DRUGS="${BENCH_DRUGS:-allopurinol,metformin,tolvaptan}"
OUT="${BENCH_OUT:-benchmark-rerun3}"
[ "$#" -ge 1 ] || { echo "usage: $0 <run-label> [...]" >&2; exit 1; }

source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "ddd-benchmark-rerun3-${1}.log" "$@"

export PUBLISHER_DIRECT=1
export PK_AGENT_INSECURE_SSL=1
export PK_SCHOLAR_XCHECK=0
for RUN in "$@"; do
  echo "######## $(date '+%F %T')  $RUN  ·  $MODEL  on  $HOST  ·  $DRUGS"
  PHARMACOLIB_DRUGS_DDD="$DRUGS" python -m pharmacolib.pk.scholar_agent_set \
    --source ddd --benchmark --backend ollama --force --model "$MODEL" --no-fallback \
    --ollama-url "$HOST" --out "$OUT/$RUN" || echo "[$RUN] extraction FAILED"
  PHARMACOLIB_DRUGS_DDD="$DRUGS" python -m pharmacolib.evaluation.score_benchmark \
    --out "$OUT/$RUN" --backend ollama --model "$MODEL" || echo "[$RUN] scoring exit $?"
done
