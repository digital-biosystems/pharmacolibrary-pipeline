#!/usr/bin/env bash
# The ddd benchmark for every e-INFRA CZ model benchmarked so far, at most EINFRACZ_SLOTS
# (default 4) at a time — each one benchmark-einfracz.sh, with its own log
# logs/ddd-benchmark-einfracz-<model>.log and overlay benchmark/einfracz__<model>/.
#
#   scripts/eval/benchmark-einfracz-all.sh
#   EINFRACZ_SLOTS=2 scripts/eval/benchmark-einfracz-all.sh
#   EINFRACZ_BENCH_MODELS="kimi-k3:kimi-k3 glm-5.3-flash:qwen3.8-27b" scripts/eval/benchmark-einfracz-all.sh
#
# A slot is any live e-INFRA ddd benchmark, also one started by hand before this queue (its
# logs/ddd-benchmark-einfracz-*.log.pid names a live process), so the API never sees more than
# EINFRACZ_SLOTS of them. A model whose own benchmark is still running waits for it: a second
# start against a live log is refused by run_logged.sh.
#
# Each entry is model:vision-model; a model without vision reads table images with the
# file's vision_fallback (qwen3.8-27b). Each model's scores are recorded in the benchmark history
# (benchmark-record.sh) and the docs ledger's benchmark pages are rewritten when the queue ends.
# For the naive baseline and the cleaned-up overlays use benchmark-periodic.sh instead.
# NOTE: sends the ddd papers' text and table images to llm.ai.e-infra.cz.
set -uo pipefail
SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"   # absolute: detach_self re-execs this file
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
cd "$REPO_ROOT"
source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "ddd-benchmark-einfracz-all.log" "$@"

SLOTS="${EINFRACZ_SLOTS:-4}"
# default: einfraczmodels in data/inputs/einfracz_models.yaml (model:vision-model pairs)
MODELS="${EINFRACZ_BENCH_MODELS:-$("$HOME/venv/bin/python" -m pharmacolib.evaluation.periodic models --format pairs)}"
BENCH="$REPO_ROOT/scripts/eval/benchmark-einfracz.sh"
# the models of this queue are one run in the benchmark history; each records itself, the docs
# are rewritten once at the end (BENCH_RECORD=0 skips both)
RUN_ID="${BENCH_RUN_ID:-$(date +%Y%m%dT%H%M)}"

log() { echo "[$(date '+%F %T')] $*"; }
alive() { [ -f "$1" ] && kill -0 "$(cat "$1" 2>/dev/null)" 2>/dev/null; }
running() {   # live e-INFRA ddd benchmarks (this queue's own log excluded)
  local n=0 p
  for p in logs/ddd-benchmark-einfracz-*.log.pid; do
    [ "$p" = "logs/ddd-benchmark-einfracz-all.log.pid" ] && continue
    alive "$p" && n=$((n + 1))
  done
  echo "$n"
}

pids=()
for entry in $MODELS; do
  model="${entry%%:*}" vision="${entry#*:}"
  own="logs/ddd-benchmark-einfracz-${model//[:\/]/_}.log.pid"
  while alive "$own" || [ "$(running)" -ge "$SLOTS" ]; do sleep 30; done
  log "start $model (vision $vision); $(running) running"
  # without RUN_LOGGED_CHILD (exported by this queue's own detach_self): each benchmark
  # detaches itself, with its own log and pid file — the slots are counted from those
  env -u RUN_LOGGED_CHILD EINFRACZ_BENCH_MODEL="$model" EINFRACZ_BENCH_VISION_MODEL="$vision" \
    BENCH_RUN_ID="$RUN_ID" BENCH_DOCS=0 RUN_LOGGED_FOLLOW=0 "$BENCH" >/dev/null 2>&1 &
  pids+=("$!:$model")
  sleep 20                       # let its pid file appear before the next slot count
done
for e in "${pids[@]}"; do
  wait "${e%%:*}"; rc=$?
  m="${e#*:}"
  log "done $m exit=$rc — $(grep -a 'accuracy=' "logs/ddd-benchmark-einfracz-${m//[:\/]/_}.log" | tail -1)"
done
if [ "${BENCH_RECORD:-1}" != "0" ] && [ "${BENCH_DOCS:-1}" != "0" ]; then
  "$REPO_ROOT/scripts/eval/benchmark-record.sh" --docs-only || log "docs update failed"
fi
log "all done"
