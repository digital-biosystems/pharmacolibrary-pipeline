#!/usr/bin/env bash
set -euo pipefail

# Run the scholar pipeline for one drug and one paper only (no fetch, no other papers).
# Usage: scripts/eval/paperdrug.sh <drug> <paper_stem> [extra scholar_agent args...]
REPO_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)"

source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
export PUBLISHER_DIRECT=1
export PK_AGENT_INSECURE_SSL=1
export PK_SCHOLAR_XCHECK=0

if [[ $# -lt 2 ]]; then
  echo "usage: $0 <drug> <paper_stem> [extra scholar_agent args...]" >&2
  exit 1
fi
drug="$1"
paper="$2"
shift 2

# Prevent concurrent runs from interleaving output and corrupting shared per-paper caches.
lock_key="${drug}_${paper}"
lock_key="${lock_key//[^A-Za-z0-9_.-]/_}"
exec 9>"/tmp/pharmacolibrary-paperdrug-${lock_key}.lock"
if ! flock -n 9; then
  echo "[paperdrug] another ${drug}/${paper} run is already active" >&2
  exit 2
fi

mkdir -p logs
python -m pharmacolib.pk.scholar_agent "$drug" --paper "$paper" "$@" \
  >"logs/scholar_${drug}_${paper}.log" 2>&1