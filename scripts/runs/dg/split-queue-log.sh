#!/usr/bin/env bash
#
# scripts/runs/dg/split-queue-log.sh — recover per-group logs from a merged queue log.
#
#   scripts/runs/dg/split-queue-log.sh                       # split dg-queue.log, report only
#   scripts/runs/dg/split-queue-log.sh --write               # actually write scholar-<label>.log
#   scripts/runs/dg/split-queue-log.sh --write --follow      # ... and keep the live group's log fed
#
# WHY THIS EXISTS
#   run-queue.sh runs under detach_self, which exports RUN_LOGGED_CHILD=1 to mean "already
#   detached". run-group.sh inherited it, so ITS detach_self was a no-op: the group ran as a
#   plain child of the queue and its stdout went to the queue's log instead of its own
#   scholar-<label>.log. run-queue.sh now clears the variable, so groups started from here on
#   adopt their own log. This recovers the ones that already ran merged.
#
# It never overwrites an existing log. A label whose scholar-<label>.log is already present
# (a manual re-run, say) is written to scholar-<label>.<stamp>.log instead, so a live writer's
# file is left alone — rewriting a file a running job holds open sends its output to an
# orphaned inode and loses the rest of the run.
set -euo pipefail

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
cd "$REPO_ROOT"

QUEUE_LOG=logs/dg-queue.log
WRITE=0
FOLLOW=0
while [ $# -gt 0 ]; do
  case "$1" in
    --write)  WRITE=1; shift ;;
    --follow) FOLLOW=1; shift ;;
    --log)    QUEUE_LOG="$2"; shift 2 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done
[ -f "$QUEUE_LOG" ] || { echo "no such log: $QUEUE_LOG" >&2; exit 1; }

# Each group's output runs from its "starting <label>" line to the next one. The queue is the
# only other writer, and it is serial, so nothing else is interleaved in between.
mapfile -t MARKS < <(grep -n '^\[queue\] .* starting dg-' "$QUEUE_LOG" \
                     | sed -E 's/^([0-9]+):\[queue\] ([0-9-]+ [0-9:]+) +starting (dg-[A-Za-z0-9-]+).*/\1 \2 \3/')
[ "${#MARKS[@]}" -gt 0 ] || { echo "no group starts found in $QUEUE_LOG"; exit 0; }

total_lines=$(wc -l < "$QUEUE_LOG")

for i in "${!MARKS[@]}"; do
  read -r line date time label <<<"${MARKS[$i]}"
  start=$((line + 1))
  if [ $((i + 1)) -lt "${#MARKS[@]}" ]; then
    read -r nextline _ <<<"${MARKS[$((i + 1))]}"
    end=$((nextline - 1))
    live=0
  else
    end="$total_lines"
    live=1     # the last segment is the group the queue is on now
  fi

  # A recovered duplicate goes under logs/recovered/, NOT beside the live logs. run_state's
  # known_labels() treats every logs/scholar-*.log as a label — that is what makes
  # a brand new ATC group appear in the ledger with no registry edit — so a file named
  # scholar-dg-B01A-4.<stamp>.log would invent the panel "dg-B01A-4.<stamp>" and every ledger
  # build would then die with `unknown panel`.
  target="logs/scholar-${label}.log"
  note=""
  if [ -e "$target" ]; then
    mkdir -p logs/recovered
    target="logs/recovered/scholar-${label}.$(date -d "$date $time" '+%Y-%m-%d_%H%M' 2>/dev/null || echo recovered).log"
    note="  (logs/scholar-${label}.log exists — not touched)"
  fi

  n=$((end - start + 1))
  if [ "$WRITE" -eq 0 ]; then
    printf '%-14s lines %6d-%-6d (%5d)  -> %s%s\n' "$label" "$start" "$end" "$n" "$target" "$note"
    continue
  fi

  [ -e "$target" ] && { echo "$label: $target already exists, skipping"; continue; }

  # Same banner run_logged writes, so the recovered file reads like a natively started run.
  printf '\n===== %s %s  pwd=%s =====\n%s\n\n' \
    "$date" "$time" "$REPO_ROOT" \
    "bash $REPO_ROOT/scripts/runs/dg/run-group.sh $label" > "$target"
  sed -n "${start},${end}p" "$QUEUE_LOG" >> "$target"
  printf '%-14s %6d line(s) -> %s%s\n' "$label" "$n" "$target" "$note"

  # The live group is still appending to the queue log. Keep feeding its recovered log until
  # the group's own process exits, so it ends up complete rather than truncated at recovery.
  if [ "$live" -eq 1 ] && [ "$FOLLOW" -eq 1 ]; then
    gpid="$(pgrep -f "scholar_agent_set --source $label" | head -1 || true)"
    if [ -n "$gpid" ]; then
      setsid tail -n +$((end + 1)) -f --pid="$gpid" "$QUEUE_LOG" >> "$target" 2>/dev/null &
      echo "               following live output (group pid $gpid) into $target"
    else
      echo "               $label not running — nothing to follow"
    fi
  fi
done
