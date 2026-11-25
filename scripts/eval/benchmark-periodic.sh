#!/usr/bin/env bash
# The periodic ddd benchmark of every e-INFRA CZ model in data/inputs/einfracz_models.yaml
# (einfraczmodels). Started by hand; nothing schedules it.
#
# For each model, in this order:
#   1. the naive one-call scholar (evaluation.naive --truth-only, 17 calls),
#   2. the staged scholar (scholar_agent_set --benchmark --force), table images read by the
#      model itself or, for a model without vision, by the file's vision_fallback,
#   3. both scored in popPK, PD and PGx (evaluation.score_benchmark),
#   4. the scores, time and tokens appended to data/benchmarks/history.jsonl (+ per drug to
#      history_drugs.jsonl) — the first run of a model is its baseline,
#   5. the overlays deleted (the copied extracted/ evidence and stage caches; the PDFs are
#      symlinks into the knowledgebase). The regression*.json files stay.
#
#   scripts/eval/benchmark-periodic.sh                       # all models, one at a time
#   scripts/eval/benchmark-periodic.sh --slots 2             # two models in parallel
#   scripts/eval/benchmark-periodic.sh --models gemma4,qwen3.8-27b
#   scripts/eval/benchmark-periodic.sh --keep regressed      # keep a regressed overlay
#   python -m pharmacolib.evaluation.periodic report      # the latest scores
#
# Slots: --slots N (default 1) models run at once. Each one also claims one e-INFRA slot
# under data/runs/.hosts/ (the locks run-group.sh uses), from the top down, and waits while
# EINFRACZ_CAPACITY (default 4) are taken, so with the toxin queues the API never sees more
# than 4 runs. BENCH_MIN_FREE_GB (default 5): a model does not start below that free disk.
# Logs: logs/ddd-benchmark-periodic.log (summary), logs/bench-periodic/<run>/<model>.log.gz.
# NOTE: sends the ddd papers' text and table images to llm.ai.e-infra.cz.
set -uo pipefail
SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"   # absolute: detach_self re-execs this file
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
cd "$REPO_ROOT"
source "$HOME/venv/bin/activate"
source "$REPO_ROOT/scripts/lib/eval_paths.sh"
export SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt REQUESTS_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt
export PK_SCHOLAR_XCHECK=0          # a benchmark measures ONE model
# BENCH_HISTORY: another history file (a test run must not become a model's baseline)
BP="python -m pharmacolib.evaluation.periodic --history ${BENCH_HISTORY:-$REPO_ROOT/data/benchmarks/history.jsonl}"
log() { echo "[$(date '+%F %T')] [bench-periodic] $*"; }

free_gb() { df -P --block-size=1G "$BENCH_ROOT" 2>/dev/null | awk 'NR==2{print $4}'; }

# ── one model: naive, staged, score, record, clean (runs as its own process) ──────────────
if [ "${1:-}" = "--model-chain" ]; then
  MODEL="$2" VISION="$3" STAGED_TAG="$4" NAIVE_TAG="$5"
  : "${RUN_ID:?}" "${OUT:?}" "${KEEP:=none}"
  source "$REPO_ROOT/scripts/lib/job_lock.sh"
  JOB_LOCK_ROOT="$REPO_ROOT/data/runs/.hosts"
  KEY="${EINFRACZ_BASE_URL:-https://llm.ai.e-infra.cz/v1/}"; KEY="${KEY%/}"
  CAP="${EINFRACZ_CAPACITY:-4}"
  trap release_job_lock EXIT
  trap 'release_job_lock; exit 143' INT TERM

  # top-down, so the dg/tg queues (which claim from slot 1 up) keep their low slots
  claim_top_down() {
    local s k
    [ "$(resource_slot_count "$JOB_LOCK_ROOT" "$KEY")" -lt "$CAP" ] || return 1
    for ((s = CAP; s >= 1; s--)); do
      k="$KEY"; [ "$s" -eq 1 ] || k="$KEY#$s"
      _claim_job_lock_once "$k" "benchmark-periodic $RUN_ID $MODEL / resource einfracz (slot $s/$CAP)" 2>/dev/null \
        && return 0
    done
    return 1
  }
  until claim_top_down; do
    log "$MODEL: all $CAP e-INFRA slots taken — waiting"; sleep "${DG_RESOURCE_POLL_SECONDS:-60}"
  done
  log "$MODEL: e-INFRA slot claimed"

  min="${BENCH_MIN_FREE_GB:-5}"
  if [ "$(free_gb)" -lt "$min" ]; then
    log "$MODEL: ERROR only $(free_gb) GB free (< BENCH_MIN_FREE_GB=$min) — not started"
    exit 3
  fi

  score() {   # <tag>
    local d
    for d in pk pd pgx; do
      python -m pharmacolib.evaluation.score_benchmark --out "$OUT" --tag "$1" --domain "$d" || true
    done
  }

  log "$MODEL: naive ($NAIVE_TAG)"
  python -m pharmacolib.evaluation.naive --source ddd --truth-only --backend einfracz \
    --model "$MODEL" --no-fallback --force --out "$OUT"
  rc_n=$?
  score "$NAIVE_TAG"
  $BP record --run-id "$RUN_ID" --out "$OUT" --model "$MODEL" --vision "$VISION" \
    --variant naive --tag "$NAIVE_TAG" --exit "$rc_n"

  log "$MODEL: staged ($STAGED_TAG, vision $VISION)"
  python -m pharmacolib.pk.scholar_agent_set --source ddd --benchmark --backend einfracz \
    --model "$MODEL" --vision-backend einfracz --vision-model "$VISION" --force --no-fallback \
    --out "$OUT"
  rc_s=$?
  score "$STAGED_TAG"
  $BP record --run-id "$RUN_ID" --out "$OUT" --model "$MODEL" --vision "$VISION" \
    --variant staged --tag "$STAGED_TAG" --exit "$rc_s"

  for t in "$NAIVE_TAG" "$STAGED_TAG"; do
    $BP cleanup --out "$OUT" --tag "$t" --run-id "$RUN_ID" --keep "$KEEP"
  done
  log "$MODEL: done (naive exit $rc_n, staged exit $rc_s)"
  [ "$rc_n" -eq 0 ] && [ "$rc_s" -eq 0 ]
  exit $?
fi

# ── the run: every model, at most --slots at a time ─────────────────────────────────────
SLOTS="${BENCH_SLOTS:-1}" MODELS="" KEEP="none"
while [ $# -gt 0 ]; do
  case "$1" in
    --slots)  SLOTS="$2"; shift 2 ;;
    --models) MODELS="$2"; shift 2 ;;
    --keep)   KEEP="$2"; shift 2 ;;
    -h|--help) sed -n '2,29p' "$SCRIPT"; exit 0 ;;
    *) echo "benchmark-periodic.sh: unknown option $1" >&2; exit 2 ;;
  esac
done
case "$SLOTS" in ''|*[!0-9]*|0) echo "benchmark-periodic.sh: --slots must be a positive number" >&2; exit 2 ;; esac
case "$KEEP" in none|regressed|all) ;; *) echo "benchmark-periodic.sh: --keep none|regressed|all" >&2; exit 2 ;; esac
# validate the model names before detaching, so a typo fails here and not in the log
LIST="$($BP models ${MODELS:+--models "$MODELS"})" || exit 2

source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self ddd-benchmark-periodic.log --slots "$SLOTS" ${MODELS:+--models "$MODELS"} --keep "$KEEP"

export RUN_ID="${RUN_ID:-$(date +%Y%m%dT%H%M)}"
export OUT="$BENCH_ROOT/periodic/$RUN_ID" KEEP
LOGDIR="logs/bench-periodic/$RUN_ID"
mkdir -p "$OUT" "$LOGDIR"
log "run $RUN_ID: $(echo "$LIST" | wc -l) model(s), $SLOTS at a time, keep=$KEEP, $(free_gb) GB free"

pids=() names=()
while read -r model vision stag ntag; do
  [ -n "$model" ] || continue
  while [ "$(jobs -rp | wc -l)" -ge "$SLOTS" ]; do wait -n; done
  mlog="$LOGDIR/${model//[:\/]/_}.log"
  log "start $model (vision $vision) → $mlog"
  bash "$SCRIPT" --model-chain "$model" "$vision" "$stag" "$ntag" >"$mlog" 2>&1 &
  pids+=("$!") names+=("$model")
  sleep 5
done <<< "$LIST"

rc=0
for i in "${!pids[@]}"; do
  wait "${pids[$i]}"; r=$?
  m="${names[$i]}" mlog="$LOGDIR/${names[$i]//[:\/]/_}.log"
  grep -a "^\[bench-periodic\] \|\[bench-periodic\] .*ERROR" "$mlog" | sed 's/^/  /'
  log "done ${names[$i]} exit=$r"
  [ "$r" -eq 0 ] || rc=1
  gzip -f "$mlog" 2>/dev/null || true
done

$BP report --run-id "$RUN_ID"
rp=$?
$BP prune --keep-runs "${BENCH_KEEP_RUNS:-26}"
log "run $RUN_ID finished: exit $rc, $( [ "$rp" -eq 1 ] && echo 'a model REGRESSED vs its baseline' || echo 'no regression' ), $(free_gb) GB free"
exit "$rc"
