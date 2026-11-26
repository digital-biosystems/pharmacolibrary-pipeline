#!/usr/bin/env bash
# Records finished ddd benchmark overlays in the benchmark history and rewrites the docs'
# benchmark pages, so the dashboard's Benchmarks page and the docs ledger show the result.
#
#   scripts/eval/benchmark-record.sh --model qwen3.8-27b          # one model's overlay
#   scripts/eval/benchmark-record.sh --all                        # every model with an overlay
#   scripts/eval/benchmark-record.sh --docs-only                  # only rewrite the docs pages
#   options: --run-id ID (default $BENCH_RUN_ID, else now: YYYYmmddTHHMM; the models of one
#            queue share it) · --exit RC (the benchmark's exit code, default 0) · --no-docs
#
# For each model it scores the overlay in PD and PGx (popPK is scored by the benchmark script
# itself), appends one row per domain to data/benchmarks/history.jsonl (+ per drug to
# history_drugs.jsonl; variant `staged`; a run/model already recorded is not appended twice), then
# runs `pk.docs.ledger --benchmarks <docs dir>`, which writes only ledger/benchmarks.md and the
# benchmark section of ledger/README.md (seconds, no KB statistics). The dashboard reads the
# history file on every request, so it needs no restart. Nothing is committed or pushed: review
# `git status` in this repository (history files) and in ../pharmacolibrary-docs (PHARMACOLIB_DOCS_DIR).
# BENCH_DOCS=0 or --no-docs: do not touch the docs. BENCH_HISTORY: another history file.
# BENCH_OUT: another overlay root (default: the benchmark root, `paths.benchmark_root()`).
set -uo pipefail
SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
export SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt REQUESTS_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt
export PK_SCHOLAR_XCHECK=0
BP="python -m pharmacolib.evaluation.periodic --history ${BENCH_HISTORY:-$REPO_ROOT/data/benchmarks/history.jsonl}"
# the overlays live in the benchmark root (PHARMACOLIB_BENCHMARK_ROOT, else <KB>/_eval/benchmark), not in ./benchmark
OUT="${BENCH_OUT:-$(python -c 'from pharmacolib import paths; print(paths.benchmark_root())')}"
log() { echo "[$(date '+%F %T')] [bench-record] $*"; }

MODEL="" ALL=0 DOCS_ONLY=0 RC=0 DOCS="${BENCH_DOCS:-1}" RUN_ID="${BENCH_RUN_ID:-}"
while [ $# -gt 0 ]; do
  case "$1" in
    --model) MODEL="$2"; shift 2 ;;
    --all) ALL=1; shift ;;
    --docs-only) DOCS_ONLY=1; shift ;;
    --run-id) RUN_ID="$2"; shift 2 ;;
    --exit) RC="$2"; shift 2 ;;
    --no-docs) DOCS=0; shift ;;
    -h|--help) sed -n '2,19p' "$SCRIPT"; exit 0 ;;
    *) echo "benchmark-record.sh: unknown option $1" >&2; exit 2 ;;
  esac
done
[ -n "$RUN_ID" ] || RUN_ID="$(date +%Y%m%dT%H%M)"

record_one() {   # <model> <vision> <tag>
  local m="$1" v="$2" tag="$3" d
  if [ ! -f "$OUT/$tag/regression.json" ]; then
    log "$m: no scored overlay $OUT/$tag (regression.json missing) - skipped"; return 1
  fi
  for d in pd pgx; do
    python -m pharmacolib.evaluation.score_benchmark --out "$OUT" --tag "$tag" --domain "$d" >/dev/null 2>&1 \
      || log "$m: $d scoring failed - recorded without it"
  done
  $BP record --run-id "$RUN_ID" --out "$OUT" --model "$m" --vision "$v" --variant staged \
    --tag "$tag" --exit "$RC"
}

rc=0
if [ "$DOCS_ONLY" -eq 0 ]; then
  if [ "$ALL" -eq 1 ]; then LIST="$($BP models)"
  elif [ -n "$MODEL" ]; then LIST="$($BP models --models "$MODEL")"
  else echo "benchmark-record.sh: give --model M, --all or --docs-only" >&2; exit 2
  fi || exit 2
  while read -r m v stag _ntag; do
    [ -n "$m" ] || continue
    record_one "$m" "$v" "$stag" || { [ "$ALL" -eq 1 ] || rc=1; }
  done <<< "$LIST"
fi

if [ "$DOCS" != "0" ]; then
  D="${PHARMACOLIB_DOCS_DIR:-$REPO_ROOT/../pharmacolibrary-docs}"
  if [ -d "$D" ]; then
    python -m pharmacolib.docs.ledger --benchmarks "$D" || { log "docs update failed"; rc=1; }
    log "docs pages written under $D/ledger (not committed)"
  else
    log "docs directory $D not found - docs not updated (set PHARMACOLIB_DOCS_DIR)"
  fi
fi
exit "$rc"
