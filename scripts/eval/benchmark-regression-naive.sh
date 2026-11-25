#!/usr/bin/env bash
set -euo pipefail

# Regression scores of the NAIVE one-call scholar's benchmark overlay(s) — every
# benchmark/naive__*/kb — against the curated ground truth, in all three domains (pk, pd, pgx;
# the naive scholar extracts all three in its one call). Reports only: no pipeline, no LLM.
#
#   scripts/eval/benchmark-regression-naive.sh                 # every naive__* tag, 3 domains
#   scripts/eval/benchmark-regression-naive.sh --by-paper      # list every FP/FN
#   NAIVE_TAG=naive__openai__gpt_5_4 scripts/eval/benchmark-regression-naive.sh
#   scripts/eval/benchmark-regression-naive.sh --update-baseline
#   scripts/eval/benchmark-regression-naive.sh --domain-only pd
#
# Exit code: the worst of the three domains (0 pass, 1 regressed, 2 nothing to score).

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
cd "$REPO_ROOT"
source "$REPO_ROOT/scripts/lib/eval_paths.sh"

# --domain-only <pk|pd|pgx> scores one domain (benchmark-regression-all.sh uses it: popPK is
# already in its cross-tag table, so it asks only for pd and pgx). Everything else passes through.
DOMAINS=(pk pd pgx); PASS=()
while [ $# -gt 0 ]; do
  case "$1" in
    --domain-only) DOMAINS=("$2"); shift 2 ;;
    *) PASS+=("$1"); shift ;;
  esac
done
set -- "${PASS[@]}"

if [ -n "${NAIVE_TAG:-}" ]; then
  TAGS=("$NAIVE_TAG")
else
  mapfile -t TAGS < <(for d in "$BENCH_ROOT"/naive__*/kb; do [ -d "$d" ] && basename "$(dirname "$d")"; done)
fi
if [ "${#TAGS[@]}" -eq 0 ]; then
  echo "[naive-regression] no benchmark/naive__*/kb overlay — run scripts/eval/benchmark-naive.sh first"
  exit 2
fi
TAG_ARGS=(); for t in "${TAGS[@]}"; do TAG_ARGS+=(--tag "$t"); done

rc=0
for dom in "${DOMAINS[@]}"; do
  echo; echo "##### naive one-call scholar — domain: $dom #####"
  "$REPO_ROOT/scripts/eval/benchmark-regtest.sh" "${TAG_ARGS[@]}" --domain "$dom" "$@" || r=$?
  r="${r:-0}"; [ "$r" -gt "$rc" ] && rc="$r"; unset r
done
exit "$rc"
