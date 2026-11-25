#!/usr/bin/env bash
SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"   # absolute: survives the cd below
source ~/venv/bin/activate
cd "$(dirname -- "$SCRIPT")/.."  # run from repo root so `python -m pharmacolib` resolves

# Detach from this terminal and follow bootstrap.log here: Ctrl-C stops only the tail, so
# the (many-hour) fetch/download sweep keeps going. Re-attach with
#   scripts/lib/run_logged.sh --attach bootstrap.log
# shellcheck disable=SC1091
source "$(dirname -- "$SCRIPT")/lib/run_logged.sh"
detach_self bootstrap.log "$@"
echo "Fetching and downloading papers from ATC..."
python -m pharmacolib.literature.fetch_pubmed --source atc
python -m pharmacolib.literature.download     --source atc
echo "Fetching and downloading papers from PGX..."
python -m pharmacolib.literature.fetch_pubmed --source pgx
python -m pharmacolib.literature.download     --source pgx
echo "Fetching and downloading all papers..."
python -m pharmacolib.literature.fetch_pubmed
python -m pharmacolib.literature.download
echo "Done fetching and downloading papers."
