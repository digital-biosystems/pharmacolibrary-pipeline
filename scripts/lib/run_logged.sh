#!/usr/bin/env bash
#
# scripts/lib/run_logged.sh — run a long job detached from the terminal, log it to a
# file, and follow that file in the foreground.
#
# The problem this solves: the run scripts under scripts/runs/ redirect everything to a
# log (`python -m ... >ddd-benchmark-qwen.log 2>&1`), so an interactive session sees nothing
# until the run finishes. Naively switching to `tee` fixes visibility but re-couples the
# job to the terminal: Ctrl-C then kills the multi-hour benchmark, and closing the
# terminal SIGHUPs it.
#
# run_logged does both:
#   * the job is started under `setsid`, i.e. in its own session and process group, so
#     it never receives the terminal's SIGINT (Ctrl-C) or SIGHUP (terminal closed);
#   * the log is followed with `tail -f --pid=<job>` in the foreground, so the session
#     shows live output and returns to the prompt on its own when the job exits.
#
# Logs: a bare log name such as ddd-benchmark-qwen.log is written to logs/ (override with
# RUN_LOGGED_DIR); its pid file sits beside it. Pass a path with a slash to put it elsewhere.
#
# Ctrl-C therefore kills only the `tail`. The job keeps running, and the hint printed on
# detach shows how to re-attach or stop it.
#
# Usage (whole run script — preferred; survives multi-command and looping scripts):
#
#   source "$REPO_ROOT/scripts/lib/run_logged.sh"
#   detach_self ddd-benchmark-qwen.log "$@"
#
# Usage (single command):
#
#   source "$REPO_ROOT/scripts/lib/run_logged.sh"
#   run_logged ddd-benchmark-qwen.log python -m pharmacolib.pk.scholar_agent_set ...
#
# Usage (as a wrapper command):
#
#   scripts/lib/run_logged.sh ddd-benchmark-qwen.log python -m pharmacolib...
#
# Re-attach to a job started earlier (from this or another shell):
#
#   scripts/lib/run_logged.sh --attach ddd-benchmark-qwen.log
#
# Environment:
#   RUN_LOGGED_FOLLOW=0   do not tail; block in the foreground until the job exits and
#                         propagate its exit code (use in cron/CI). Implied when stdout
#                         is not a TTY.
#   RUN_LOGGED_TRUNCATE=1 truncate the log instead of appending a new run banner.
#   RUN_LOGGED_LINES=N    lines of existing log to replay before following (default 0).
#   RUN_LOGGED_INHIBIT=0  do not hold a systemd-inhibit lock. By default the job runs under
#                         `systemd-inhibit --what=sleep:idle:handle-lid-switch` where that
#                         works: a sleep lock alone does not stop a lid-close suspend, which
#                         paused a whole-KB embedding for 4.5 h and once dropped the KB's USB
#                         drive mid-run.
#
# Exit code: the job's exit code when we waited for it; 0 when the user detached with
# Ctrl-C while the job was still running (the job is still alive — nothing failed yet).

# --- internals ---------------------------------------------------------------

# _run_logged_path <logfile> -> where that log lives. A bare name (no slash) goes into
# $RUN_LOGGED_DIR (default logs/, relative to the cwd = repo root) so the repo root stays
# free of *.log / *.log.pid files; a name with a directory part is used as given.
_run_logged_path() {
  case "$1" in
    */*) printf '%s' "$1" ;;
    *)   printf '%s/%s' "${RUN_LOGGED_DIR:-logs}" "$1" ;;
  esac
}

# _run_logged_pidfile <logfile> -> path of the sidecar pid file
_run_logged_pidfile() { printf '%s.pid' "$1"; }

# _run_logged_alive <pid> -> 0 if that pid is a live process
_run_logged_alive() { [ -n "${1:-}" ] && kill -0 "$1" 2>/dev/null; }

# _run_logged_running_pid <logfile> -> echoes the pid of a still-running job, if any
_run_logged_running_pid() {
  local pidfile pid
  pidfile="$(_run_logged_pidfile "$1")"
  [ -f "$pidfile" ] || return 1
  read -r pid <"$pidfile" 2>/dev/null || return 1
  _run_logged_alive "$pid" || return 1
  printf '%s' "$pid"
}

# _run_logged_hint <logfile> <pid> — what to print when the user detaches
_run_logged_hint() {
  local log="$1" pid="$2"
  printf '\n'
  printf -- '--- detached (job still running, pid %s) ---\n' "$pid"
  printf '  re-attach : %s --attach %s\n' "${RUN_LOGGED_SELF:-scripts/lib/run_logged.sh}" "$log"
  printf '  stop job  : kill -TERM -%s        # whole process group\n' "$pid"
  printf '  log file  : %s\n' "$log"
}

# _run_logged_follow <logfile> <pid> — tail the log until the job dies or Ctrl-C
# Returns 0 if the job exited (caller should reap it), 1 if the user detached.
_run_logged_follow() {
  local log="$1" pid="$2" detached=0
  # The trap only records the interrupt: Ctrl-C already went to the whole foreground
  # process group, which is this shell and `tail` but NOT the setsid'd job.
  trap 'detached=1' INT
  tail -n "${RUN_LOGGED_LINES:-0}" -f --pid="$pid" -- "$log" || true
  trap - INT
  # `tail --pid` also exits when interrupted, so re-check whether the job is really gone.
  if [ "$detached" = 1 ] && _run_logged_alive "$pid"; then
    return 1
  fi
  return 0
}

# --- public API --------------------------------------------------------------

# run_logged <logfile> <command> [args...]
run_logged() {
  local log; log="$(_run_logged_path "$1")"; shift
  if [ "$#" -eq 0 ]; then
    printf 'run_logged: no command given\n' >&2
    return 2
  fi

  local logdir
  logdir="$(dirname -- "$log")"
  [ -d "$logdir" ] || mkdir -p "$logdir"

  # Refuse to start a second copy of a job that is still running — these runs write into
  # the shared knowledgebase, so two of them at once corrupt each other's output.
  local existing
  if existing="$(_run_logged_running_pid "$log")"; then
    printf 'run_logged: a job for %s is already running (pid %s).\n' "$log" "$existing" >&2
    printf '            attach with: %s --attach %s\n' \
      "${RUN_LOGGED_SELF:-scripts/lib/run_logged.sh}" "$log" >&2
    return 3
  fi

  if [ "${RUN_LOGGED_TRUNCATE:-0}" = 1 ]; then
    : >"$log"
  fi
  printf '\n===== %s  pwd=%s =====\n%s\n\n' \
    "$(date '+%F %T')" "$PWD" "$*" >>"$log"

  # setsid: new session + process group, so the terminal's SIGINT/SIGHUP never reach it.
  # --wait keeps one process alive for the job's lifetime and propagates its exit code,
  # which gives us both a pid for `tail --pid` and a status to `wait` on.
  local inhibit=()
  if [ "${RUN_LOGGED_INHIBIT:-1}" != 0 ] && command -v systemd-inhibit >/dev/null 2>&1 &&
     systemd-inhibit --what=sleep:idle:handle-lid-switch --who=run_logged --why=probe true \
       >/dev/null 2>&1; then
    inhibit=(systemd-inhibit --what=sleep:idle:handle-lid-switch --who=run_logged
             "--why=$(basename -- "$log")")
  fi
  setsid --wait "${inhibit[@]}" "$@" >>"$log" 2>&1 &
  local pid=$!
  printf '%s\n' "$pid" >"$(_run_logged_pidfile "$log")"

  printf 'started: %s\n' "$*"
  printf 'log    : %s   (pid %s; Ctrl-C detaches, job keeps running)\n\n' "$log" "$pid"

  local rc=0
  if [ "${RUN_LOGGED_FOLLOW:-1}" != 0 ] && [ -t 1 ]; then
    if _run_logged_follow "$log" "$pid"; then
      wait "$pid" || rc=$?
    else
      _run_logged_hint "$log" "$pid"
      return 0
    fi
  else
    wait "$pid" || rc=$?
  fi

  rm -f -- "$(_run_logged_pidfile "$log")"
  printf '\n=== %s  exit=%s  (%s)\n' "$(date '+%F %T')" "$rc" "$log"
  return "$rc"
}

# detach_self <logfile> [args...] — one-line adoption for a whole run script.
#
# Put this right after the `cd "$REPO_ROOT"` in a run script:
#
#   source "$REPO_ROOT/scripts/lib/run_logged.sh"
#   detach_self ddd-benchmark-qwen.log "$@"
#
# On the first call it re-executes the calling script itself, detached, under run_logged
# and tails the log. Inside that detached copy RUN_LOGGED_CHILD=1, so the same call is a
# no-op and the rest of the script simply runs, writing to stdout/stderr — which is the
# log. This works for scripts that run several commands or loop over drugs, where
# wrapping each command separately would let a Ctrl-C after step 1 skip step 2.
detach_self() {
  [ "${RUN_LOGGED_CHILD:-0}" = 1 ] && return 0

  local log; log="$(_run_logged_path "$1")"; shift

  # Which file to re-execute. Callers that cd (all of scripts/runs/* cd to the repo root)
  # should set SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")" before cd'ing, because a
  # relative $0 stops resolving once the cwd changes; BASH_SOURCE[1] covers the rest.
  local self="${SCRIPT:-${BASH_SOURCE[1]}}"
  [ -n "$self" ] && [ ! -f "$self" ] && [ -f "$PWD/$self" ] && self="$PWD/$self"
  if [ -z "$self" ] || [ ! -f "$self" ]; then
    # Can't re-execute ourselves, so we can't detach — but still keep the log the caller
    # asked for, and keep the output visible, by teeing the rest of this script into it.
    printf 'detach_self: cannot locate the calling script; running inline (not detached).\n' >&2
    mkdir -p -- "$(dirname -- "$log")"
    printf '\n===== %s  pwd=%s  (inline) =====\n' "$(date '+%F %T')" "$PWD" >>"$log"
    exec > >(tee -a "$log") 2>&1
    return 0
  fi

  export RUN_LOGGED_CHILD=1
  export RUN_LOGGED_SELF="${RUN_LOGGED_SELF:-scripts/lib/run_logged.sh}"
  run_logged "$log" bash "$self" "$@"
  exit $?
}

# run_logged_attach <logfile> — follow a job started earlier
run_logged_attach() {
  local log pid
  log="$(_run_logged_path "$1")"
  if [ ! -f "$log" ]; then
    printf 'run_logged: no such log: %s\n' "$log" >&2
    return 1
  fi
  if ! pid="$(_run_logged_running_pid "$log")"; then
    # Nothing to follow: the job finished after whoever started it had already detached,
    # so drop the now-stale pid file and just show how the run ended.
    rm -f -- "$(_run_logged_pidfile "$log")"
    printf 'run_logged: no running job for %s — showing the tail of the log.\n\n' "$log" >&2
    tail -n "${RUN_LOGGED_LINES:-50}" -- "$log"
    return 0
  fi
  printf 'attached to pid %s (Ctrl-C detaches, job keeps running)\n\n' "$pid"
  RUN_LOGGED_LINES="${RUN_LOGGED_LINES:-20}"
  if _run_logged_follow "$log" "$pid"; then
    printf '\n=== job %s finished (%s)\n' "$pid" "$log"
  else
    _run_logged_hint "$log" "$pid"
  fi
  return 0
}

# --- wrapper mode ------------------------------------------------------------
# Only when executed directly, not when sourced.
if [ "${BASH_SOURCE[0]}" = "${0}" ]; then
  set -uo pipefail
  RUN_LOGGED_SELF="$0"
  case "${1:-}" in
    --attach|-a) shift; run_logged_attach "$@" ;;
    ''|--help|-h)
      sed -n '2,45p' "$0" | sed 's/^#\( \|$\)//'
      ;;
    *) run_logged "$@" ;;
  esac
fi
