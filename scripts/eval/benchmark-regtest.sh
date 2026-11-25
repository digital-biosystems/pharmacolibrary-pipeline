#!/usr/bin/env bash
set -euo pipefail

# Report the regression scores of a BENCHMARK run against the curated ground truth.
#
# Unlike scripts/eval/regtest.sh, this runs NO pipeline and scores NO current results: it
# reads the extraction a benchmark sweep already wrote to benchmark/{tag}/kb/ and compares it
# with the curated truth in data/truth. Read-only — the canonical knowledgebase and the
# regression KB are both left untouched.
#
# Usage:
#   scripts/eval/benchmark-regtest.sh                                  # every tag with an overlay
#   scripts/eval/benchmark-regtest.sh --backend ollama --model qwen3.6:27b-q8_0
#   scripts/eval/benchmark-regtest.sh --tag openai__gpt_5_6_luna__high --by-paper
#   scripts/eval/benchmark-regtest.sh --tag ollama__gpt_oss_120b --update-baseline
#
# Exit code: 0 pass, 1 accuracy regressed vs the tag's accepted baseline, 2 nothing to score.

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(cd -- "$(dirname -- "$SCRIPT")/../.." && pwd)"

source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
export PK_SCHOLAR_XCHECK=0

exec python -m pharmacolib.evaluation.score_benchmark "$@"
