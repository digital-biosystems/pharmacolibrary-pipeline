#!/usr/bin/env bash
# Re-extract ONE curated panel lane into the CANONICAL KB on e-INFRA CZ, as
# scripts/runs/ddd/reextract-einfracz.sh does for ddd: scholar (screens stay cached) →
# engineer (omc in Docker) → reviewer. Four lanes cover dbs, dph, dse and dn1 without ddd
# and without a drug in two lanes, balanced by PDF count (2026-10-22: 887/653/607/282 PDFs
# as panels; four dbs drugs move to the dn1 lane, giving ~593/653/607/576):
#
#   for l in dbs dph dse dn1; do RUN_LOGGED_FOLLOW=0 scripts/runs/reextract-panel-einfracz.sh $l; done
#
# One lane per e-INFRA slot. NOTE: this sends the papers' text and table images to
# llm.ai.e-infra.cz. Key: EINFRACZ_API_KEY or ~/.config/pharmacolibrary/einfracz_api_key.
set -euo pipefail
LANE="${1:?usage: reextract-panel-einfracz.sh <dbs|dph|dse|dn1> [extra scholar_agent_set args]}"
shift
SCRIPT="$(readlink -f -- "${BASH_SOURCE[0]}")"   # absolute: detach_self re-execs this file
REPO_ROOT="$(git -C "$(dirname -- "$SCRIPT")" rev-parse --show-toplevel)"
source "$HOME/venv/bin/activate"
cd "$REPO_ROOT"
MODEL="${EINFRACZ_REEXTRACT_MODEL:-qwen3.8-27b}"
source "$REPO_ROOT/scripts/lib/run_logged.sh"
detach_self "reextract-panel-einfracz-${LANE}.log" "$LANE" "$@"
export SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt REQUESTS_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt
export PK_OMC_DOCKER="${PK_OMC_DOCKER:-openmodelica/openmodelica:v1.26.3-gui}"

# Lane membership: the panel minus ddd and minus drugs an earlier lane already runs.
MOVED="fluorouracil,midazolam,doxorubicin,palivizumab"
case "$LANE" in
  dbs) export PHARMACOLIB_DRUGS_OF_INTEREST="paracetamol,doxazosin,cilazapril,telmisartan,hydrochlorothiazide,simvastatin,bleomycin,vinblastine,dacarbazine,remdesivir,fentanyl,brexpiprazole" ;;
  dph) export PHARMACOLIB_DRUGS_DPH="warfarin,codeine,azathioprine,abacavir,tamoxifen,omeprazole,amlodipine,atorvastatin,levothyroxine,ciprofloxacin,methotrexate,diclofenac,diazepam,salbutamol,montelukast" ;;
  dse) export PHARMACOLIB_DRUGS_DSE="liraglutide,dulaglutide,exenatide,glibenclamide,empagliflozin,rosuvastatin,amiodarone,carbamazepine,tramadol,acenocoumarol,metamizole_sodium,venlafaxine,propranolol,paroxetine,acetylsalicylic_acid,kanamycin,disopyramide,glimepiride" ;;
  dn1) export PHARMACOLIB_DRUGS_DN1="endoxifen,dimethyltryptamine,midomafetamine,psilocybin,arketamine,bufuralol,methylene_blue,sutezolid,contezolid,islatravir,temsavir,taniborbactam,durlobactam,zidebactam,artefenomel,$MOVED" ;;
  *) echo "unknown lane $LANE" >&2; exit 2 ;;
esac

python -m pharmacolib.pk.scholar_agent_set --source "$LANE" --backend einfracz \
  --model "$MODEL" --vision-backend einfracz --vision-model "$MODEL" --force --no-xcheck \
  --no-fallback "$@"
python -m pharmacolib.pk.engineer_agent_set --source "$LANE" --force
python -m pharmacolib.pk.reviewer_agent_set --source "$LANE" --force --backend einfracz \
  --model "$MODEL" --text-backend einfracz --text-model "$MODEL"
