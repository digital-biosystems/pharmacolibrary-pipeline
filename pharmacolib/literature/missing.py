#!/usr/bin/env python3
"""
update_pubmed_missing_pk_pd.py — Rebuild knowledgebase/pubmed_missing_pk_pd.yaml
from the per-drug knowledgebase/drugs/drug_{name}/papers/pubmed_results.yaml
files written by fetch_pubmed_papers.py.

For every drug that has a pubmed_results.yaml, the two primary queries
"population_pk" (popPK / compartmental) and "pkpd_modeling"
(exposure-response / PK-PD modeling) results (total_in_pubmed) are inspected:

  - both 0       → listed under "missing_both"
  - pk == 0 only → listed under "missing_pk_only"  (popPK missing; pd_articles_have noted)
  - pd == 0 only → listed under "missing_pd_only"  (pkpd_modeling missing; pk_articles_have noted)
  - both > 0     → fully covered, not listed

Each entry includes the drug's type, ATC codes, synonyms, and a suggested
PubMed query (suggested_pk_query / suggested_pd_query) that can be used to
manually search for the missing literature.

Output: knowledgebase/pubmed_missing_pk_pd.yaml

Usage:
  python update_pubmed_missing_pk_pd.py
"""

import re
from pathlib import Path

import yaml

from pharmacolib import paths
REPO_ROOT = paths.REPO_ROOT
KB_DRUGS  = REPO_ROOT / "knowledgebase" / "drugs"
OUT_PATH  = REPO_ROOT / "knowledgebase" / "pubmed_missing_pk_pd.yaml"

# Suggested-query topics — mirror fetch_pubmed's two primary queries.
_PK_TOPIC = ('"population pharmacokinetics"[tiab] OR "popPK"[tiab] OR "NONMEM"[tiab] '
             'OR "nonlinear mixed effects"[tiab] OR "compartmental model*"[tiab] '
             'OR "pharmacokinetic model*"[tiab]')
_PD_TOPIC = ('"exposure-response"[ti] OR "PK/PD"[ti] OR "pharmacodynamic model*"[ti] '
             'OR "Emax"[tiab] OR "Hill coefficient"[tiab] OR "EC50"[tiab] '
             'OR "effect compartment"[tiab]')

# Synonyms that look like chemical formulas / registry codes / are too long
# are skipped when building the suggested query (mirrors fetch_pubmed_papers.py).
_CHEM_RE = re.compile(r"[\(\)\[\],\d]{3,}|^[A-Z]{5,}$")


def build_suggested_query(generic: str, synonyms: list[str], topic: str, max_extra: int = 3) -> str:
    terms = [f'"{generic}"[tiab]']
    added = 0
    for syn in synonyms:
        if added >= max_extra:
            break
        syn = syn.strip()
        if not syn or len(syn) > 60 or _CHEM_RE.search(syn):
            continue
        terms.append(f'"{syn}"[tiab]')
        added += 1
    name_term = "(" + " OR ".join(terms) + ")"
    return f"{name_term} AND ({topic})"


def load_synonyms(manifest: dict) -> list[str]:
    generic = (manifest.get("generic_name") or "").strip().lower()
    result = []
    for syn in manifest.get("synonyms") or []:
        syn = (syn or "").strip()
        if syn and syn.lower() != generic:
            result.append(syn)
    return result


def primary_total(queries: list[dict], qtype: str) -> int | None:
    for q in queries:
        if q.get("type") == qtype:
            return int(q.get("total_in_pubmed", 0))
    return None


def main() -> None:
    missing_both: list[dict] = []
    missing_pk_only: list[dict] = []
    missing_pd_only: list[dict] = []

    from pharmacolib import paths as kb_paths
    drug_dirs = kb_paths.iter_drug_dirs()   # spans drugs/ + drugs_non_atc/

    for drug_dir in drug_dirs:
        results_path = drug_dir / "papers" / "pubmed_results.yaml"
        manifest_path = drug_dir / "manifest.yaml"
        if not results_path.is_file() or not manifest_path.is_file():
            continue

        with open(results_path, encoding="utf-8") as f:
            results = yaml.safe_load(f) or {}
        with open(manifest_path, encoding="utf-8") as f:
            manifest = yaml.safe_load(f) or {}

        queries = results.get("queries") or []
        pk_total = primary_total(queries, "population_pk")
        pd_total = primary_total(queries, "pkpd_modeling")
        if pk_total is None or pd_total is None:
            continue

        if pk_total > 0 and pd_total > 0:
            continue

        generic   = manifest.get("generic_name") or results.get("drug") or paths.entity_name(drug_dir)
        drug_type = results.get("drug_type", "other")
        synonyms  = load_synonyms(manifest)
        atc_codes = manifest.get("atc_codes") or []

        if pk_total == 0 and pd_total == 0:
            missing_both.append({
                "drug":             generic,
                "drug_type":        drug_type,
                "synonyms":         synonyms,
                "atc_codes":        atc_codes,
                "suggested_pk_query": build_suggested_query(generic, synonyms, _PK_TOPIC),
            })
        elif pk_total == 0:
            missing_pk_only.append({
                "drug":             generic,
                "drug_type":        drug_type,
                "synonyms":         synonyms,
                "atc_codes":        atc_codes,
                "pd_articles_have": pd_total,
                "suggested_pk_query": build_suggested_query(generic, synonyms, _PK_TOPIC),
            })
        else:
            missing_pd_only.append({
                "drug":             generic,
                "drug_type":        drug_type,
                "synonyms":         synonyms,
                "atc_codes":        atc_codes,
                "pk_articles_have": pk_total,
                "suggested_pd_query": build_suggested_query(generic, synonyms, _PD_TOPIC),
            })

    actionable = sum(
        1 for e in missing_both
        if e["drug_type"] == "small_molecule" and e["synonyms"]
    )

    summary = {
        "missing_both_pk_pd": len(missing_both),
        "missing_pk_only": len(missing_pk_only),
        "missing_pd_only": len(missing_pd_only),
        "actionable_small_molecules_with_synonyms": actionable,
    }

    out = {
        "summary": summary,
        "missing_both": missing_both,
        "missing_pk_only": missing_pk_only,
        "missing_pd_only": missing_pd_only,
    }

    with open(OUT_PATH, "w", encoding="utf-8") as f:
        yaml.dump(out, f, allow_unicode=True, sort_keys=False, default_flow_style=False)

    print(f"Wrote {OUT_PATH}")
    print(summary)


if __name__ == "__main__":
    main()
