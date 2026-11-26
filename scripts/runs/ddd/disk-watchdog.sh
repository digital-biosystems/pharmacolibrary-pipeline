#!/usr/bin/env bash
#
# scripts/runs/ddd/disk-watchdog.sh — sample free disk while a benchmark runs, and stop the
# lanes before the disk fills rather than after.
#
# A benchmark writes a per-tag KB overlay (extracted text, TEI, tables, figures) for every
# drug in the panel. Ten tags x seven drugs is a lot of new files on a volume that has been
# sitting at 91% all week, and a write that fails on ENOSPC does not fail cleanly: it leaves
# a half-written YAML that later stages read as truncated data. Stopping the lanes with a
# TERM is recoverable — each model is scored as it completes, so the models already through
# keep their results and the rest can be re-run.
#
#   scripts/runs/ddd/disk-watchdog.sh              # 5-minute samples, stop under 3 GB
#   MIN_GB=5 INTERVAL=120 scripts/runs/ddd/disk-watchdog.sh
#
# Stop it with:  kill $(cat disk-watchdog.pid)
set -euo pipefail
cd "$(git -C "$(dirname -- "$(readlink -f -- "${BASH_SOURCE[0]}")")" rev-parse --show-toplevel)"

MIN_GB="${MIN_GB:-3}"
INTERVAL="${INTERVAL:-300}"
LOG=logs/disk-watchdog.log
LANES="${LANES:-panelA panelB}"

echo $$ > disk-watchdog.pid
echo "[watchdog] $(date '+%F %T') started — sampling every ${INTERVAL}s, floor ${MIN_GB} GB" >> "$LOG"

while :; do
  avail_kb=$(df --output=avail / | tail -1)
  avail_gb=$(awk -v k="$avail_kb" 'BEGIN{printf "%.1f", k/1048576}')
  bench=$(du -sh "${PHARMACOLIB_BENCHMARK_ROOT:-$(python -c 'from pharmacolib import paths; print(paths.benchmark_root())')}" 2>/dev/null | cut -f1)
  echo "[watchdog] $(date '+%F %T')  free=${avail_gb}G  benchmark/=${bench}" >> "$LOG"

  if awk -v a="$avail_gb" -v m="$MIN_GB" 'BEGIN{exit !(a < m)}'; then
    echo "[watchdog] $(date '+%F %T')  CRITICAL: ${avail_gb}G < ${MIN_GB}G — stopping lanes" >> "$LOG"
    for l in $LANES; do
      f="logs/benchmark-panel-$l.log.pid"
      [ -f "$f" ] || continue
      p=$(cat "$f" 2>/dev/null) || continue
      if [ -n "$p" ] && kill -0 "-$p" 2>/dev/null; then
        kill -TERM "-$p" 2>/dev/null || true
        echo "[watchdog]   stopped $l (pgid $p)" >> "$LOG"
      fi
    done
    echo "[watchdog] lanes stopped; models already scored keep their results" >> "$LOG"
    exit 0
  fi
  sleep "$INTERVAL"
done
