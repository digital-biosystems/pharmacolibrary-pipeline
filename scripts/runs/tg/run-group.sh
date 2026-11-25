#!/usr/bin/env bash
#
# scripts/runs/tg/run-group.sh — run ONE T3DB toxin group end to end.
#
# Groups come from data/inputs/toxin_groups.yaml (built by `python -m
# pharmacolib.toxin_groups --build`): 15-30 toxins each, independent of every other
# group, covering the whole toxin store.
#
# This is a thin alias for scripts/runs/dg/run-group.sh, which handles tg-* labels: it exports
# PHARMACOLIB_TOXIN_MODE=1 (every name resolves into knowledgebase/toxins/, never the drug copy
# of a toxin), resolves members through toxin_groups, and runs the same three stages as a dg
# group — scholar -> engineer -> reviewer — on the same backends (default e-INFRA CZ). One
# runner means one set of pre-flight checks, locks, run-record traps and stage order; the
# toxin runner used to be a scholar-only Ollama copy that had drifted from it.
#
#   scripts/runs/tg/run-group.sh tg-PEST-1
#   DG_RESOURCE_SLOTS=4 DG_WAIT_FOR_RESOURCE=1 scripts/runs/tg/run-group.sh tg-PCB-1
#   DG_STAGES=scholar scripts/runs/tg/run-group.sh tg-FUNG-2   # extraction only
#
# Many groups, N at a time: scripts/runs/dg/run-queue.sh --groups "$(python -m
#   pharmacolib.toxin_groups | awk '{print $1}' | paste -sd,)" --max 4
#
# Log: logs/scholar-<label>.log; Ctrl-C detaches, the job keeps running.
exec "$(dirname -- "$(readlink -f -- "${BASH_SOURCE[0]}")")/../dg/run-group.sh" "$@"
