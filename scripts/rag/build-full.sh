#!/usr/bin/env bash
#
# scripts/rag/build-full.sh — rebuild the RAG index over the WHOLE knowledge base and export
# it to the demo repository. Four steps, chained, detached:
#
#   1. chunk    knowledgebase → data/rag/chunks.sqlite        (~1,100 drugs, ~380k chunks, 1.4 GB)
#   2. embed    chunks        → data/rag/vectors.f32.npy      (1024-d f32, 1.5 GB; resumable)
#   3. export   knowledgebase → data/rag/kb.sqlite            (the extracted records)
#   4. demo     data/rag      → $DEMO_DIR                     (scripts/rag/export-demo.py)
#
# The embedder host is pinned: a silently rerouted batch would be embedded by a different
# model and every vector it wrote would be wrong in a way no output shows (rag/embed.py).
# Pick a host that is not running a benchmark — loading the embedder evicts its model.
#
# RESUMABLE. Stop it with kill -TERM and start it again: the embed picks up at the chunk
# the manifest says it reached (rag/embed.py), and the chunk step is skipped when a chunk
# table already exists, so a restart goes straight back to embedding instead of spending
# four minutes re-deriving a byte-identical table first. The chunk step re-runs only when
# STEP=1 is forced (after a knowledgebase change); its fingerprint then decides whether the
# embed resumes or starts over.
#
#   scripts/rag/build-full.sh                                 # detached; log rag-build-full.log
#   EMBED_HOST=http://example.invalid scripts/rag/build-full.sh
#   kill -TERM -$(cat rag-build-full.log.pid)                 # stop; rerun resumes
#   STEP=1 scripts/rag/build-full.sh                          # force re-chunk (KB changed)
#   STEP=3 scripts/rag/build-full.sh                          # embed done; just export
#
# The demo export LOCKS the verbatim text of papers without a redistributable licence
# (scripts/rag/export-demo.py), so it needs PHARMA_DEMO_KEY — checked before anything runs,
# not four hours in. Licences come from `literature.license`, which is slow (one API call
# per paper) and resumable; LICENSE_LOOKUP=1 runs it here as step 0 for the whole source,
# otherwise run it separately for the drugs you export. A paper never looked up is locked.
set -euo pipefail

SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"

source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self rag-build-full.log "$@"

EMBED_HOST="${EMBED_HOST:-${OLLAMA_HOST:-http://127.0.0.1:11434}}"
DEMO_DIR="${DEMO_DIR:-$HOME/pharma-rag-demo}"
SOURCE="${SOURCE:-all}"
CHUNKS=data/rag/chunks.sqlite
MANIFEST=data/rag/manifest.json

say() { echo "[build-full] $(date '+%F %T')  $*"; }

if [ -z "${PHARMA_DEMO_KEY:-}" ] && [ "${DEMO_NO_LOCK:-0}" != 1 ]; then
  echo "[build-full] PHARMA_DEMO_KEY is not set: the demo export would refuse at step 4." >&2
  echo "[build-full] export PHARMA_DEMO_KEY=... (or DEMO_NO_LOCK=1 for a private all-clear copy)" >&2
  exit 2
fi

# First step to run. Unset: 1 if there is no chunk table yet, else 2 (resume the embed).
if [ -z "${STEP:-}" ]; then
  if [ -s "$CHUNKS" ]; then STEP=2; else STEP=1; fi
fi

if [ "${LICENSE_LOOKUP:-0}" = 1 ]; then
  say "0/4 licence lookup --source $SOURCE (resumable; skips papers already checked)"
  python -m pharmacolib.literature.license --source "$SOURCE"
fi

if [ "$STEP" -le 1 ]; then
  say "1/4 chunk --source $SOURCE"
  python -m pharmacolib.rag.chunk --source "$SOURCE" --stats
else
  say "1/4 chunk — skipped, $CHUNKS exists (STEP=1 forces a rebuild)"
fi

if [ "$STEP" -le 2 ]; then
  if [ -s "$MANIFEST" ]; then
    say "2/4 embed on $EMBED_HOST — manifest says $(python -c \
      "import json;m=json.load(open('$MANIFEST'));print(f\"{m['done']:,}/{m['total']:,} done\")")"
  else
    say "2/4 embed on $EMBED_HOST"
  fi
  python -m pharmacolib.rag.embed --host "$EMBED_HOST"
else
  say "2/4 embed — skipped (STEP=$STEP)"
fi

say "3/4 export sqlite --source $SOURCE"
python -m pharmacolib.export.sqlite --source "$SOURCE" --out data/rag/kb.sqlite

say "4/4 export demo → $DEMO_DIR"
if [ "${DEMO_NO_LOCK:-0}" = 1 ]; then
  python scripts/rag/export-demo.py "$DEMO_DIR" --no-lock
else
  python scripts/rag/export-demo.py "$DEMO_DIR"
fi

say "done"
df -h "$REPO_ROOT" | tail -1
