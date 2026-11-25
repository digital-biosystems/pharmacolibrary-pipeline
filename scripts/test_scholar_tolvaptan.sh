#!/usr/bin/env bash
#
# test_scholar_tolvaptan.sh — end-to-end smoke test of the whole scholar workflow
# (retrieve → PK → PD → PGx) on a single reference drug (default: tolvaptan).
#
# It runs the integrated scholar_agent, which:
#   1. fetches PubMed papers for all three query types (population_pk, pkpd_modeling,
#      pharmacogenomics) and downloads full text,
#   2. extracts population-PK parameters   (scholarv2  → papers/_interpretv2.yaml),
#   3. extracts population-PD parameters   (scholarpd  → papers/_interpretpd.yaml),
#   4. extracts pharmacogenomic effects    (scholarpgx → papers/_interpretpgx.yaml),
# then prints a per-domain summary (paper set sizes + extracted counts + validation status).
#
# Usage:
#   scripts/test_scholar_tolvaptan.sh [drug]
#
# Environment overrides:
#   BACKEND     LLM backend            (default: ollama)
#   MODEL       model id               (default: backend default, i.e. qwen3.6:27b-q8_0)
#   OLLAMA_URL  ollama host            (default: $OLLAMA_HOST or the project default)
#   GROBID_URL  GROBID server          (default: http://localhost:8070)
#   FORCE       "1" → re-run the modelling yaml stages (screen→…→validate)
#   NO_XCHECK   "1" → skip the 2-model cross-check (sets PK_SCHOLAR_XCHECK=0; faster)
#   REFRESH     "1" → first re-send the PubMed query for ALL THREE sets (population_pk,
#                     pkpd_modeling, pharmacogenomics) and re-download PDFs, then extract.
#                     Combine with REDOWNLOAD=1 to force-retry every PDF (not just new ones).
#   REDOWNLOAD  "1" → with REFRESH, force re-download of every PK/PD/PGx PDF.

set -uo pipefail

DRUG="${1:-tolvaptan}"
cd "$(dirname "$0")/.."                       # repo root, for `python -m pharmacolib`

# venv + external-API TLS bundle (best-effort; ignore if already active / not present)
# shellcheck disable=SC1090
[[ -f "$HOME/venv/bin/activate" ]] && source "$HOME/venv/bin/activate"
export REQUESTS_CA_BUNDLE="${REQUESTS_CA_BUNDLE:-/etc/ssl/certs/ca-certificates.crt}"

BACKEND="${BACKEND:-ollama}"
GROBID_URL="${GROBID_URL:-http://localhost:8070}"
OLLAMA_URL="${OLLAMA_URL:-${OLLAMA_HOST:-http://127.0.0.1:11434}}"
[[ "${NO_XCHECK:-0}" == "1" ]] && export PK_SCHOLAR_XCHECK=0

mkdir -p logs
LOG="logs/test_scholar_${DRUG}.log"

ARGS=(--backend "$BACKEND" --ollama-url "$OLLAMA_URL" --grobid-url "$GROBID_URL"
      --vision-backend "$BACKEND")
[[ -n "${MODEL:-}" ]] && ARGS+=(--model "$MODEL")
[[ "${FORCE:-0}" == "1" ]] && ARGS+=(--force)

echo "=================================================================="
echo " scholar workflow test — drug=$DRUG  backend=$BACKEND"
echo " ollama=$OLLAMA_URL  grobid=$GROBID_URL  xcheck=${PK_SCHOLAR_XCHECK:-on}"
echo " refresh=${REFRESH:-0} redownload=${REDOWNLOAD:-0}  log → $LOG"
echo "=================================================================="

# Optional: re-send the PubMed query for all three sets and re-download PDFs before extracting.
if [[ "${REFRESH:-0}" == "1" ]]; then
  echo ">>> REFRESH: re-fetching PubMed (population_pk + pkpd_modeling + pharmacogenomics)"
  REFRESH_ARGS=(--refresh-papers --backend "$BACKEND" --ollama-url "$OLLAMA_URL")
  [[ "${REDOWNLOAD:-0}" == "1" ]] && REFRESH_ARGS+=(--redownload)
  python -m pharmacolib.pk.scholar_agent "$DRUG" "${REFRESH_ARGS[@]}" 2>&1 | tee -a "$LOG"
fi

# The integrated agent runs retrieve+download, then PK → PD → PGx in order (PD/PGx depend on
# the PK interpret output). Output is tee'd to the log so you can watch it live.
python -m pharmacolib.pk.scholar_agent "$DRUG" "${ARGS[@]}" 2>&1 | tee "$LOG"
RC="${PIPESTATUS[0]}"

echo
echo "=================================================================="
echo " SUMMARY — $DRUG"
echo "=================================================================="

python - "$DRUG" <<'PY'
import sys, yaml
from pathlib import Path
from pharmacolib import paths
from pharmacolib.pk.agent import slugify
from pharmacolib.pk import scholar_agent as sa

drug = sys.argv[1]
pdir = paths.find_drug_dir(slugify(drug)) / "papers"

def load(name):
    p = pdir / name
    if not p.is_file():
        return None
    try:
        return yaml.safe_load(p.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        return {}

# --- retrieved paper sets (per PubMed query type) ---
res = load("pubmed_results.yaml") or {}
print("\n[retrieve]  pubmed_results.yaml queries:")
for q in res.get("queries", []):
    print(f"    {q.get('type','?'):18} articles={len(q.get('articles') or [])}")
pdfs = len(list(pdir.glob('*.pdf'))) if pdir.is_dir() else 0
print(f"    downloaded PDFs on disk : {pdfs}")
print(f"    PK  paper set (population_pk)  : {len(sa._population_pk_stems(drug))}")
print(f"    PD  paper set (pkpd_modeling)  : {len(sa._population_pd_stems(drug))}")
print(f"    PGx paper set (pharmacogenomics): {len(sa._pgx_stems(drug))}")

def status_counts(valfile, statuskey):
    v = load(valfile) or {}
    out = {}
    for rec in v.values():
        st = ((rec or {}).get(statuskey) or {}).get("provisional_status", "?")
        out[st] = out.get(st, 0) + 1
    return out

# --- PK ---
pk = load("_interpretv2.yaml") or {}
print(f"\n[PK ] _interpretv2.yaml  models={len(pk)}   "
      f"validate={status_counts('_validatev2.yaml','scholar_validation')}")

# --- PD ---
pdd = load("_interpretpd.yaml") or {}
print(f"[PD ] _interpretpd.yaml  models={len(pdd)} (keys stem::biomarker)   "
      f"validate={status_counts('_validatepd.yaml','pd_validation')}")
for k in list(pdd)[:6]:
    m = pdd[k] or {}
    print(f"       {k}  family={m.get('model_family')} driver={(m.get('driver') or {}).get('kind')}")

# --- PGx ---
pgx = load("_interpretpgx.yaml") or {}
n_safety = sum(1 for m in pgx.values() if (m or {}).get("mechanism") == "safety_allele")
print(f"[PGx] _interpretpgx.yaml effects={len(pgx)} ({n_safety} safety-flag)   "
      f"validate={status_counts('_validatepgx.yaml','pgx_validation')}")
for k in list(pgx)[:8]:
    m = pgx[k] or {}
    if m.get("mechanism") == "safety_allele":
        print(f"       {k}  SAFETY {m.get('safety_flags')}")
    else:
        print(f"       {k}  mech={m.get('mechanism')} applies={m.get('applies_to')} "
              f"theta={m.get('theta')}")
PY

echo
echo "scholar_agent exit code: $RC"
echo "full log: $LOG"
exit "$RC"
