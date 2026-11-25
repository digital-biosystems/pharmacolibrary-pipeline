#!/usr/bin/env bash
# Build the local PubChem subset the molar-mass resolver uses (knowledgebase/inputs/pubchem/):
#   1. download the NCBI FTP compound extras it is cut from (~2.4 GB, resumable):
#        CID-Synonym-filtered.gz  every compound's names      (976 MB)
#        CID-Mass.gz              formula + monoisotopic mass (1.39 GB)
#        CID-MeSH                 compounds with a MeSH entry (3 MB)
#   2. cut the subset: KB drugs' CIDs, MeSH compounds, compounds named after a distinctive
#      KB drug, and compounds named like a metabolite the KB or DrugBank already knows
#        -> compounds.tsv.gz (cid, formula, molar mass, name)  +  synonyms.tsv.gz  (~35 MB)
#   3. index it -> pubchem.sqlite (gitignored, ~0.3 GB)
#   4. delete the full downloads (--keep-full keeps them for a later re-cut)
# PubChem data is public domain (NCBI). Re-run after adding drugs to the KB.
set -euo pipefail
KEEP=0; [ "${1:-}" = "--keep-full" ] && KEEP=1
ROOT="$(git -C "$(dirname "$0")" rev-parse --show-toplevel)"
cd "$ROOT"
source "$HOME/venv/bin/activate"
PUBCHEM_DIR="$(python -c 'from pharmacolib.paths import raw_inputs_root; print((raw_inputs_root() / "pubchem").resolve())')"
mkdir -p "$PUBCHEM_DIR"
cd "$PUBCHEM_DIR"
BASE=https://ftp.ncbi.nlm.nih.gov/pubchem/Compound/Extras
for f in CID-Synonym-filtered.gz CID-Mass.gz CID-MeSH; do
  want=$(curl -skI "$BASE/$f" | awk 'tolower($1)=="content-length:"{print $2+0}')
  have=$(stat -c %s "$f" 2>/dev/null || echo 0)
  if [ -n "$want" ] && [ "$have" = "$want" ]; then echo "[pubchem] $f complete"; continue; fi
  echo "[pubchem] $(date '+%F %T') fetching $f ($want bytes)"
  curl -sk --retry 5 --retry-delay 10 -C - -o "$f" "$BASE/$f"
done
cd "$ROOT"
python -m pharmacolib.pubchem_local --subset --build
if [ "$KEEP" -eq 0 ]; then
  rm -f "$PUBCHEM_DIR/CID-Synonym-filtered.gz" "$PUBCHEM_DIR/CID-Mass.gz"
  echo "[pubchem] full downloads removed (the subset is what the pipeline reads)"
fi
echo "[pubchem] $(date '+%F %T') done"
