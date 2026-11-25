#!/usr/bin/env bash
set -euo pipefail

# The NAIVE one-call scholar on the curated ddd panel — the baseline every staged benchmark is
# compared with. One LLM call per truth paper (--truth-only: ~17 papers), the paper's full text
# in, popPK + PD + PGx out; no screen/locate/transcribe/validate. Writes the overlay
# benchmark/naive__{backend}__{model}/kb/ and scores it in all three domains.
#
#   scripts/eval/benchmark-naive.sh                                   # qwen q8 on node03
#   NAIVE_BACKEND=openai NAIVE_MODEL=gpt-5.6-luna NAIVE_EFFORT=high scripts/eval/benchmark-naive.sh
#   NAIVE_URL=http://example.invalid scripts/eval/benchmark-naive.sh --llm-links
#   scripts/eval/benchmark-naive.sh --force            # re-answer papers already answered

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"   # absolute: detach_self re-execs this file
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"

source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self ddd-benchmark-naive.log "$@"   # live output here, Ctrl-C detaches (job keeps running)

export PK_AGENT_INSECURE_SSL=1
# A benchmark measures ONE model: the two-model cross-check is off (scholar_agent_set
# also forces it off for --benchmark; the export keeps it explicit in the log).
export PK_SCHOLAR_XCHECK=0
BACKEND="${NAIVE_BACKEND:-ollama}"
MODEL="${NAIVE_MODEL:-qwen3.8:27b-mtp-q8_0}"
URL="${NAIVE_URL:-${OLLAMA_HOST:-http://127.0.0.1:11434}}"
# NAIVE_EFFORT=high (OpenAI reasoning models): exported so bench_tag folds it into the tag
# (naive__openai__gpt_5_6_luna__high), exactly as --effort does for the staged scholar.
EFFORT_ARGS=()
if [ -n "${NAIVE_EFFORT:-}" ]; then
  export OPENAI_REASONING_EFFORT="$NAIVE_EFFORT"
  EFFORT_ARGS=(--effort "$NAIVE_EFFORT")
fi

# --no-fallback: a benchmark must never silently swap models (see benchmark-einfracz.sh).
python -m pharmacolib.evaluation.naive --source ddd --truth-only \
  --backend "$BACKEND" --model "$MODEL" --ollama-url "$URL" --no-fallback "${EFFORT_ARGS[@]}" "$@"

TAG="naive__$(python -c "from pharmacolib.pk.scholar_agent import bench_tag; print(bench_tag('$BACKEND','$MODEL'))")"
case " $* " in *" --llm-links "*) TAG="${TAG}__links" ;; esac
for dom in pk pd pgx; do
  python -m pharmacolib.evaluation.score_benchmark --tag "$TAG" --domain "$dom" || true
done
