#!/usr/bin/env bash
#
# scripts/docs/generate-docs.sh — render the docsify site from the knowledge base.
#
#   scripts/docs/generate-docs.sh                # drugs, then toxins
#   scripts/docs/generate-docs.sh --source ddd   # one set, drugs only
#   TOXINS=0 scripts/docs/generate-docs.sh       # skip the toxin pass
#   scripts/docs/generate-docs.sh --profile local  # the unpublished local site
#
# PROFILE (pharmacolib.publish_profile)
#   public (default): ../pharmacolibrary-docs, the published repository. Leaves out what may
#   not be redistributed (DrugBank's full database, abstracts without an open licence) and
#   fails at the end if the written site still holds any of it (docs.public_check).
#   local: ../pharmacolibrary-docs-local, everything, never published. Make the folder once
#   with: python -m pharmacolib.docs.init_site ../pharmacolibrary-docs-local \
#           --source ../pharmacolibrary-docs --ref HEAD --profile local
#   Set it with --profile local or PHARMACOLIB_PROFILE=local.
#
# WHERE IT WRITES
#   ../pharmacolibrary-docs by default (../pharmacolibrary-docs-local for --profile local) — the site is published from its own repository, so it
#   is not built inside this one. Override with PHARMACOLIB_DOCS_DIR=/path (or pass --docs-dir,
#   which reaches both passes through "$@"). Frontend files are maintained in that site
#   repository. Use pharmacolib.docs.init_site to initialize a pinned checkout;
#   normal builds only generate content and scientific model artifacts.
#
# The toxin pass is a SECOND invocation, not a wider --source, because a toxin run needs
# PHARMACOLIB_TOXIN_MODE=1: the builders resolve an entity through paths.find_drug_dir, which
# reaches knowledgebase/toxins/ only under that flag, and 781 toxins are also drug_*
# directories, so a single pass would silently render the drug copy for those.
#
# --clean only on the FIRST pass: it clears the generated drug pages, so running it again for
# toxins would delete everything the drug pass just wrote.
#
# The site-wide pages (ledger, ATC class pages, intro, sidebar, data page) are built ONCE, after
# both passes: each pass used to rebuild them, and the drug pass's copy (~40 min) was overwritten
# by the toxin pass's minutes later. The drug pass publishes the SQLite databases
# (--no-aggregates); the toxin pass writes pages only (--pages-only).
set -euo pipefail

REPO_ROOT="$(git -C "$(dirname -- "${BASH_SOURCE[0]}")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"

# --profile in "$@" reaches every pass; exporting it too makes the output folder below agree
prev=""
for arg in "$@"; do
  case "$arg" in
    --profile=*) export PHARMACOLIB_PROFILE="${arg#--profile=}" ;;
  esac
  if [ "$prev" = "--profile" ]; then export PHARMACOLIB_PROFILE="$arg"; fi
  prev="$arg"
done
echo "[generate-docs] profile: ${PHARMACOLIB_PROFILE:-public}"
OUT="$(python -c 'from pharmacolib import paths; print(paths.docs_dir())')"
echo "[generate-docs] output: $OUT"
if [ -d "$OUT/.git" ]; then
  echo "[generate-docs] (a git repo — review and commit there once the build finishes)"
fi

python -m pharmacolib.docs.build_set --clean --no-aggregates "$@"

# Toxins the pipeline has actually processed. build_set skips an entity with no modelled
# record in any domain, so this renders nothing until a tg-*/ttd run produces results — and
# the sidebar's "toxins" section stays absent rather than empty.
if [ "${TOXINS:-1}" != "0" ]; then
  echo
  echo "[generate-docs] toxin pass (PHARMACOLIB_TOXIN_MODE=1)"
  PHARMACOLIB_TOXIN_MODE=1 python -m pharmacolib.docs.build_set --source toxins \
    --pages-only "$@"
fi

# In toxin mode when the toxins were rendered, as the toxin pass's own aggregates used to be:
# the ledger tiles count the toxin store too.
echo
echo "[generate-docs] site-wide pages"
if [ "${TOXINS:-1}" != "0" ]; then
  PHARMACOLIB_TOXIN_MODE=1 python -m pharmacolib.docs.build_set --aggregates-only "$@"
else
  python -m pharmacolib.docs.build_set --aggregates-only "$@"
fi
