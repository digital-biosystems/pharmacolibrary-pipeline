#!/usr/bin/env bash
set -euo pipefail

# One-shot curation: register a paper, process it into the regression KB if needed, add scalar
# ground-truth records, and run the regression test.
#   scripts/eval/addcurate.sh <drug> <paper> [--population "LABEL"] "name=value(unit)" [more...]
REPO_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)"
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"

source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
OLLAMA_URL="${OLLAMA_URL:-${OLLAMA_HOST:-http://127.0.0.1:11434}}"

if [[ $# -lt 3 ]]; then
  echo "usage: $0 <drug> <paper> [--population \"LABEL\"] \"name=value(unit)\" [more...]" >&2
  exit 1
fi
drug="$1"
paper="$2"
shift 2

# 1. Register in the curated set.
python -m pharmacolib.evaluation.curate_registry register "$drug" "$paper"

# 2. Process + build only if the paper is not already extracted in the test KB.
if python -m pharmacolib.evaluation.curate_registry has-extraction "$drug" "$paper"; then
  echo "[addcurate] $paper already extracted in the test KB - skipping processing"
else
  echo "[addcurate] $paper not in the test KB yet - processing (ollama=$OLLAMA_URL) ..."
  "$SCRIPT_DIR/paperdrug.sh" "$drug" "$paper" --ollama-url "$OLLAMA_URL" || {
    echo "[addcurate] processing failed - see logs/scholar_${drug}_${paper}.log" >&2
    exit 1
  }
  "$SCRIPT_DIR/buildkb.sh" "$drug"
fi

# 3. Write the ground-truth records (add_curate.py takes drug, paper, then population/specs).
python -m pharmacolib.evaluation.add_curate "$drug" "$paper" "$@"

# 4. Run the regression test.
echo
echo "=== regression test ($drug) ==="
"$SCRIPT_DIR/regtest.sh" "$drug" --by-paper

# 5. Display the population split keys produced by the pipeline.
python -m pharmacolib.evaluation.curate_registry show-keys "$drug" "$paper"