#!/usr/bin/env bash
# scripts/runs/dg/dg.sh — start ONE group by name: the single launcher for drug (dg-*) and toxin (tg-*) groups.
#
#   scripts/runs/dg/dg.sh dg-C09A                  # one ATC drug group (detached; Ctrl-C detaches, the job lives)
#   scripts/runs/dg/dg.sh C09A                     # the same: a bare ATC label gets the dg- prefix
#   scripts/runs/dg/dg.sh tg-PEST-1                # one toxin group (toxin store, PHARMACOLIB_TOXIN_MODE=1)
#   scripts/runs/dg/dg.sh dg-C09A --force          # further arguments go to run-group.sh / scholar_agent_set
#   scripts/runs/dg/dg.sh --list                   # every group in the two registries
#   scripts/runs/dg/dg.sh --dry-run dg-C09A        # print the command, start nothing
#
# The groups come from data/inputs/drug_groups.yaml and toxin_groups.yaml
# (`python -m pharmacolib.drug_groups --build`, `python -m pharmacolib.toxin_groups --build`).
# run-group.sh holds all the logic; this script only names the group.
set -euo pipefail
HERE="$(dirname -- "$(readlink -f -- "${BASH_SOURCE[0]}")")"
REPO_ROOT="$(cd "$HERE/../../.." && pwd)"

DRY=0
case "${1:-}" in
  ""|-h|--help) sed -n '2,12p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; exit 0 ;;
  --list)
    cd "$REPO_ROOT"
    PYTHONPATH=. python3 -m pharmacolib.drug_groups --list
    PYTHONPATH=. python3 -m pharmacolib.toxin_groups --list
    exit 0 ;;
  --dry-run) DRY=1; shift ;;
esac
[ $# -ge 1 ] || { echo "dg.sh: give a group label (dg-C09A, tg-PEST-1) or --list" >&2; exit 2; }

label="$1"; shift
case "$label" in dg-*|tg-*) ;; *) label="dg-$label" ;; esac

if [ "$DRY" = 1 ]; then
  echo "bash $HERE/run-group.sh $label $*"
  exit 0
fi
exec "$HERE/run-group.sh" "$label" "$@"
