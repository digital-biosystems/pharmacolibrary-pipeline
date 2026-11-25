#!/usr/bin/env bash
set -euo pipefail

# Regression scores for EVERY benchmark tag, with a side-by-side comparison table.
#
# Reports only — runs no pipeline and no LLM. It scores the extraction the matching
# benchmark-*.sh already wrote to benchmark/{tag}/kb/ against the curated ground truth in
# data/truth, so the numbers describe THAT benchmark run, not the current state of
# the canonical knowledgebase. Takes about a second; extra args are passed through
# (e.g. --by-paper to list every FP/FN, --update-baseline to accept these scores).

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
cd "$REPO_ROOT"
source "$REPO_ROOT/scripts/lib/eval_paths.sh"

# popPK: every tag with an overlay, staged and naive alike, in one comparison table.
"$REPO_ROOT/scripts/eval/benchmark-regtest.sh" "$@" || rc=$?
rc="${rc:-0}"

# The naive one-call scholar (scripts/eval/benchmark-naive.sh) extracts PD and PGx in the
# same call, so its overlays are scored in those domains too; a naive tag sets the floor the
# staged pipeline is compared with. Skipped when no naive overlay exists yet.
if compgen -G "$BENCH_ROOT/naive__*/kb" > /dev/null; then
  for dom in pd pgx; do
    "$REPO_ROOT/scripts/eval/benchmark-regression-naive.sh" --domain-only "$dom" "$@" || r=$?
    r="${r:-0}"; [ "$r" -gt "$rc" ] && rc="$r"; unset r
  done
fi
exit "$rc"
