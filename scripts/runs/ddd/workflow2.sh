#!/usr/bin/env bash
set -euo pipefail

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"   # absolute: detach_self re-execs this file
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"

source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self ddd-workflow2.log "$@"   # live output here, Ctrl-C detaches (job keeps running)

export PUBLISHER_DIRECT=1
#python -m pharmacolib.pk.scholar_agent_set --source ddd --no-fallback --force --no-xcheck --model qwen3.8:27b-mtp-q8_0 --vision-model qwen3.8:27b-mtp-q8_0 --ollama-url http://example.invalid
python -m pharmacolib.pk.scholar_agent_set --source dbs --no-fallback --force --no-xcheck --model qwen3.8:27b-mtp-q8_0 --vision-model qwen3.8:27b-mtp-q8_0 --ollama-url "${OLLAMA_HOST:-http://127.0.0.1:11434}"
#python -m pharmacolib.pk.scholar_agent_set --source dbs --no-fallback --cached-only --force --no-xcheck
#python -m pharmacolib.pk.scholar_agent_set --source dph --no-fallback --cached-only --force --no-xcheck
