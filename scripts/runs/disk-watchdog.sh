#!/usr/bin/env bash
#
# scripts/runs/disk-watchdog.sh — watch free disk for ALL long runs, act before the disk fills.
#
#   scripts/runs/disk-watchdog.sh                      # 5-min samples, warn < 15 GB, stop < 5 GB
#   WARN_GB=20 MIN_GB=8 INTERVAL=120 scripts/runs/disk-watchdog.sh
#   kill $(cat disk-watchdog.pid)                     # stop the watchdog
#
# A write that fails on ENOSPC leaves a half-written YAML that later stages read as truncated
# data, so the jobs are stopped while there is still room:
#   free < WARN_GB  → data/runs/.runtime/dg-queue-stop is touched (the queue starts no new group) and a
#                     WARNING is logged on every sample;
#   free < MIN_GB   → every live detached job (scholar-*, panels-first, the dg queue, benchmarks,
#                     PD runs) gets SIGTERM — they close their run records as interrupted and
#                     resume with --start-from. The watchdog then exits.
# Log: disk-watchdog.log (one line per sample).
cd "$(git -C "$(dirname -- "$(readlink -f -- "${BASH_SOURCE[0]}")")" rev-parse --show-toplevel)"
WARN_GB="${WARN_GB:-15}"
MIN_GB="${MIN_GB:-5}"
INTERVAL="${INTERVAL:-300}"
LOG=logs/disk-watchdog.log
mkdir -p data/runs/.runtime
echo $$ > disk-watchdog.pid
echo "[watchdog] $(date '+%F %T') started — every ${INTERVAL}s, warn < ${WARN_GB} GB, stop < ${MIN_GB} GB" >> "$LOG"
lt() { awk -v a="$1" -v m="$2" 'BEGIN{exit !(a < m)}'; }
while :; do
  avail_gb=$(df --output=avail / | tail -1 | awk '{printf "%.1f", $1/1048576}')
  if lt "$avail_gb" "$MIN_GB"; then
    echo "[watchdog] $(date '+%F %T')  CRITICAL free=${avail_gb}G < ${MIN_GB}G — stopping all jobs" >> "$LOG"
    touch data/runs/.runtime/dg-queue-stop
    for f in logs/panels-first.log.pid logs/dg-queue.log.pid logs/scholar-*.log.pid logs/ddd-bench*.log.pid \
             logs/ddd-benchmark*.log.pid logs/pd-*.log.pid; do
      [ -f "$f" ] || continue
      p=$(cat "$f" 2>/dev/null) || continue
      if [ -n "$p" ] && kill -0 "-$p" 2>/dev/null; then
        kill -TERM "-$p" 2>/dev/null && echo "[watchdog]   stopped ${f%.pid} (pgid $p)" >> "$LOG"
      fi
    done
    echo "[watchdog] all jobs stopped; free space, then resume them" >> "$LOG"
    exit 0
  elif lt "$avail_gb" "$WARN_GB"; then
    touch data/runs/.runtime/dg-queue-stop
    echo "[watchdog] $(date '+%F %T')  WARNING free=${avail_gb}G < ${WARN_GB}G — dg queue told to start nothing new" >> "$LOG"
  else
    echo "[watchdog] $(date '+%F %T')  free=${avail_gb}G" >> "$LOG"
  fi
  sleep "$INTERVAL"
done
