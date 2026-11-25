#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "Usage: $0 {drug}" >&2
  exit 1
fi
DRUG="$1"
cd "$(dirname "$0")/.."          # run from repo root for `python -m pharmacolib`

python3 -m pharmacolib.extract.pdf    --drug "$DRUG"
python3 -m pharmacolib.extract.tables --backend ollama --drug "$DRUG"
python3 -m pharmacolib.extract.charts --backend ollama --drug "$DRUG"

echo "Completed extraction pipeline for drug: $DRUG"
