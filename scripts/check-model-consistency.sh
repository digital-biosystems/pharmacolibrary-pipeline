#!/usr/bin/env bash
# scripts/check-model-consistency.sh — do all formats of the generated models simulate the same model?
#
# Runs pharmacolib.export.format_consistency: every model's .mo in OpenModelica (canonical),
# compared with the FMU in FMPy, the browser's WebAssembly build, and the shipped SBML, CellML
# and MATLAB (Octave) run scripts — Cmax and AUC, 2 % tolerance.
#
#   scripts/check-model-consistency.sh                         # every drug model (no toxins)
#   scripts/check-model-consistency.sh --toxins                # every drug and toxin model
#   scripts/check-model-consistency.sh --drug tolvaptan        # one drug (repeatable)
#   scripts/check-model-consistency.sh --group dg-C09A         # one ATC run group (C09A works too)
#   scripts/check-model-consistency.sh --group tg-PEST-1       # one toxin run group
#   scripts/check-model-consistency.sh --group dbs --group dse # panels: dbs dph ddd dse deu dn1 do1 dku pgx atc toxins …
#   scripts/check-model-consistency.sh --group dbs --formats omc,fmpy,wasm --template PK_1C
#   scripts/check-model-consistency.sh --list                  # the run groups (dg-*, tg-*) and panels
#
# Options of this script:
#   --drug NAME      a drug or toxin (repeatable)
#   --toxins         with no --drug/--group: include every toxin (default: drugs only;
#                    --group toxins or --group tg-* selects toxins on their own)
#   --group LABEL    a run group or panel (repeatable); a bare ATC label gets the dg- prefix
#   --python PY      interpreter with fmpy, libroadrunner, libcellml, scipy, numpy, pyyaml
#                    (default: $PYTHON, else python3)
#   --out DIR        tables (report.md, summary.tsv) and run.log
#                    (default: <kb>/_eval/format_consistency/reports/<selection>-<timestamp>)
#   --list           list the groups and panels, run nothing
#   --dry-run        print the command, run nothing
# Every other argument goes to the module (--formats, --template, --model, --limit, --jobs,
# --tol, --dose native, --bolus-duration, --force [FMTS], --report-only, --omc-docker,
# --octave-docker, --site, --timeout; see `python -m pharmacolib.export.format_consistency -h`).
#
# Curves are cached in <kb>/_eval/format_consistency/series and reused by later runs (a group
# run after a full run only re-tabulates); --force re-runs them. Needs docker (OpenModelica,
# GNU Octave images, pulled on first use) and node with ../pharmacolibrary-docs/assets/fmu.
# Exit status: the module's (0 when it ran; the verdicts are in the tables).
set -uo pipefail
HERE="$(dirname -- "$(readlink -f -- "${BASH_SOURCE[0]}")")"
REPO_ROOT="$(cd "$HERE/.." && pwd)"
cd "$REPO_ROOT"
export PYTHONPATH="$REPO_ROOT${PYTHONPATH:+:$PYTHONPATH}"

PANELS="all toxins dbs dph ddd ttd dse deu dn1 do1 dku tn1 pgx pgx_only atc combinations"
PY="${PYTHON:-python3}"
OUT=""
DRY=0
drugs=()
groups=()
pass=()

usage() { sed -n '2,35p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; }

while [ $# -gt 0 ]; do
  case "$1" in
    -h|--help) usage; exit 0 ;;
    --list)
      "$PY" -m pharmacolib.drug_groups --list
      "$PY" -m pharmacolib.toxin_groups --list
      echo "panels: $PANELS"
      exit 0 ;;
    --drug)    [ $# -ge 2 ] || { echo "--drug needs a name" >&2; exit 2; }; drugs+=("$2"); shift 2 ;;
    --drug=*)  drugs+=("${1#*=}"); shift ;;
    --group|--source)
      [ $# -ge 2 ] || { echo "$1 needs a label" >&2; exit 2; }; groups+=("$2"); shift 2 ;;
    --group=*|--source=*) groups+=("${1#*=}"); shift ;;
    --python)  PY="$2"; shift 2 ;;
    --out)     OUT="$2"; shift 2 ;;
    --dry-run) DRY=1; shift ;;
    *)         pass+=("$1"); shift ;;
  esac
done

# Group labels: dg-*/tg-* and the panels as given; a bare ATC label is a dg- group (as dg.sh).
sel=()
for g in "${groups[@]}"; do
  case " $PANELS " in *" $g "*) [ "$g" = all ] || sel+=(--source "$g"); continue ;; esac
  case "$g" in dg-*|tg-*) ;; *) g="dg-$g" ;; esac
  sel+=(--source "$g")
done
for d in "${drugs[@]}"; do sel+=(--drug "$d"); done

# Name of the selection, for the report directory.
label="all"
if [ ${#drugs[@]} -gt 0 ] || [ ${#groups[@]} -gt 0 ]; then
  label="$(printf '%s+' "${groups[@]}" "${drugs[@]}" | sed 's/+$//; s/+\{2,\}/+/g; s/^+//' | tr -c 'A-Za-z0-9_+.-' '_' | cut -c1-80)"
fi
if [ -z "$OUT" ]; then
  KB="$("$PY" -c 'from pharmacolib import paths; print(paths.KB)' 2>/dev/null)" \
    || { echo "check-model-consistency: $PY cannot import pharmacolib (is pyyaml installed?)" >&2; exit 2; }
  OUT="$KB/_eval/format_consistency/reports/${label}-$(date +%Y%m%dT%H%M%S)"
fi

cmd=("$PY" -m pharmacolib.export.format_consistency "${sel[@]}" --out "$OUT" "${pass[@]}")
if [ "$DRY" = 1 ]; then
  printf '%q ' "${cmd[@]}"; echo
  exit 0
fi

# Simulators the interpreter lacks are skipped by the module, not failed: say so up front.
missing="$("$PY" - <<'EOF'
import importlib.util
need = {"fmpy": "fmpy", "roadrunner": "libroadrunner", "libcellml": "libcellml", "scipy": "scipy", "yaml": "pyyaml"}
print(" ".join(p for m, p in need.items() if importlib.util.find_spec(m) is None))
EOF
)"
if [ -n "$missing" ]; then
  echo "check-model-consistency: $PY lacks: $missing — those formats are skipped" >&2
  echo "  pip install $missing" >&2
fi
# CellML runners written before the libCellML 0.7 port call the 0.6 API (Generator.setProfile);
# with 0.7+ they fail until their drug's exports are regenerated.
if "$PY" -c 'import libcellml, sys; sys.exit(0 if hasattr(libcellml.Generator(), "setProfile") else 1)' 2>/dev/null; then :; else
  [ -n "$missing" ] || echo "check-model-consistency: libcellml >= 0.7 — CellML runners older than the 0.7 port fail until regenerated" >&2
fi
command -v docker >/dev/null || echo "check-model-consistency: no docker — pass --omc-docker none / --octave-docker none to use omc / octave-cli on PATH" >&2
command -v node >/dev/null || echo "check-model-consistency: no node — the wasm format is skipped" >&2

mkdir -p "$OUT"
echo "check-model-consistency: ${label} → $OUT" >&2
"${cmd[@]}" 2>&1 | grep --line-buffered -v '^LOG_SOLVER' | tee "$OUT/run.log"
rc=${PIPESTATUS[0]}
if [ "$rc" -eq 0 ]; then
  echo "check-model-consistency: tables in $OUT (report.md, summary.tsv)" >&2
else
  echo "check-model-consistency: FAILED (exit $rc) — see $OUT/run.log" >&2
fi
exit "$rc"
