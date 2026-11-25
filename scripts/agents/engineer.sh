#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT="$(git -C "$(dirname -- "${BASH_SOURCE[0]}")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"

if [[ $# -lt 1 ]]; then
	echo "usage: $0 <drug> [engineer_agent args...]" >&2
	exit 1
fi

python -m pharmacolib.pk.engineer_agent "$@" --force
