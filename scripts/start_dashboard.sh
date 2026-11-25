#!/usr/bin/env bash
# scripts/start_dashboard.sh — start, attach to, inspect, or stop the local pipeline dashboard.
#
#   scripts/start_dashboard.sh             # start and follow the log; Ctrl-C detaches
#   scripts/start_dashboard.sh status
#   scripts/start_dashboard.sh attach
#   scripts/start_dashboard.sh stop
#
# The server is run via run_logged.sh in its own session/process group. Defaults are localhost
# only; set PHARMACOLIB_DASHBOARD_HOST/PORT to override (a non-local host requires a dashboard
# token). It never runs Flask debug mode.
set -euo pipefail

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")/.." rev-parse --show-toplevel)"
cd "$REPO_ROOT"

VENV_ACTIVATE="${PHARMACOLIB_VENV_ACTIVATE:-$HOME/venv/bin/activate}"
if [ -z "${VIRTUAL_ENV:-}" ]; then
  if [ -f "$VENV_ACTIVATE" ]; then
    # shellcheck disable=SC1090
    source "$VENV_ACTIVATE"
  else
    echo "No active Python venv; activate one or set PHARMACOLIB_VENV_ACTIVATE" >&2
    exit 1
  fi
fi

export RUN_LOGGED_DIR="${RUN_LOGGED_DIR:-logs}"
LOG_BASENAME="pharmacolibrary-dashboard.log"
case "$RUN_LOGGED_DIR" in
  /*) LOG_PATH="$RUN_LOGGED_DIR/$LOG_BASENAME" ;;
  *)  LOG_PATH="$REPO_ROOT/$RUN_LOGGED_DIR/$LOG_BASENAME" ;;
esac
PID_PATH="$LOG_PATH.pid"
HOST="${PHARMACOLIB_DASHBOARD_HOST:-127.0.0.1}"
PORT="${PHARMACOLIB_DASHBOARD_PORT:-8765}"

pid_is_live() {
  local pid="$1"
  [[ "$pid" =~ ^[0-9]+$ ]] && kill -0 -- "-$pid" 2>/dev/null
}

dashboard_endpoint_responds() {
  python - "$HOST" "$PORT" <<'PY'
import sys
from urllib.error import HTTPError, URLError
from urllib.request import urlopen

host, port = sys.argv[1], sys.argv[2]
if host in {"0.0.0.0", "::"}:
    host = "127.0.0.1"
try:
    with urlopen(f"http://{host}:{port}/", timeout=2) as response:
        body = response.read(8192).decode("utf-8", errors="replace")
        raise SystemExit(0 if "LOCAL PIPELINE DASHBOARD" in body else 1)
except HTTPError as exc:
    # A protected dashboard can answer 401 before returning the resources payload.
    raise SystemExit(0 if exc.code == 401 else 1)
except (URLError, TimeoutError, OSError):
    raise SystemExit(1)
PY
}

usage() {
  sed -n '2,11p' "$SCRIPT" | sed 's/^#\s\{0,1\}//'
  echo "Usage: scripts/start_dashboard.sh [start|status|attach|stop]" >&2
}

case "${1:-start}" in
  start)
    mkdir -p "$(dirname -- "$LOG_PATH")"
    if [ ! -f "$PID_PATH" ] && dashboard_endpoint_responds; then
      echo "A dashboard endpoint already responds at http://$HOST:$PORT/ but has no pid sidecar."
      echo "It may have been started manually; refusing to start a duplicate."
      exit 1
    fi
    exec "$REPO_ROOT/scripts/lib/run_logged.sh" "$LOG_BASENAME" \
      python -m pharmacolib.dashboard --host "$HOST" --port "$PORT"
    ;;
  status)
    if [ -f "$PID_PATH" ]; then
      read -r PID <"$PID_PATH" || PID=""
      if pid_is_live "$PID"; then
        echo "dashboard running (pid $PID) at http://${PHARMACOLIB_DASHBOARD_HOST:-127.0.0.1}:${PHARMACOLIB_DASHBOARD_PORT:-8765}/"
        exit 0
      fi
    fi
    if dashboard_endpoint_responds; then
      echo "dashboard endpoint responds at http://$HOST:$PORT/ (not managed by this launcher; no live pid sidecar)"
      exit 0
    fi
    echo "dashboard not running"
    exit 1
    ;;
  attach)
    exec "$REPO_ROOT/scripts/lib/run_logged.sh" --attach "$LOG_BASENAME"
    ;;
  stop)
    if [ ! -f "$PID_PATH" ]; then
      if dashboard_endpoint_responds; then
        echo "dashboard endpoint responds, but it was not started by this launcher; stop it using its original process manager"
        exit 1
      fi
      echo "dashboard not running (no pid file)"
      exit 1
    fi
    read -r PID <"$PID_PATH" || PID=""
    if ! pid_is_live "$PID"; then
      echo "dashboard process group $PID is not alive; the pid sidecar is stale"
      exit 1
    fi
    kill -TERM -- "-$PID"
    echo "sent SIGTERM to dashboard process group $PID; log: $LOG_PATH"
    ;;
  -h|--help|help)
    usage
    ;;
  *)
    usage
    exit 2
    ;;
esac
