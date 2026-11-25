"""One PGx record per paper and gene on the site.

Scholar PGx writes one record per parameter a gene moves. Jung_2024 gives CYP2C19's effect on
fm1 and on fm2, so its records are ``Jung_2024::CYP2C19::Q45`` and ``…::Q45::fm2``. Both feed
the same phenotype simulator (``{model}_PGx_CYP2C19``), and the curated truth holds them as one
record with two effects (``Jung_2024::CYP2C19``). The site therefore shows one page per paper
and gene, listing every effect, under the id of the group's first key.

Only quantitative paper records merge (a θ per phenotype, not guideline-derived): association
and guideline records keep a page each. The docs builder and the ADME export share this rule,
so a link written by either lands on a page that exists.
"""
from __future__ import annotations


def _quantitative(rec: dict) -> bool:
    if not isinstance(rec, dict):
        return False
    if rec.get("source") == "guideline_derived" or rec.get("status") == "guideline_estimate":
        return False
    theta = rec.get("theta")
    return isinstance(theta, dict) and bool(theta)


def _group(key: str, rec: dict) -> tuple[str, str]:
    seg = str(key).split("::")
    stem = str(rec.get("stem") or seg[0])
    gene = str(rec.get("gene") or (seg[1] if len(seg) > 1 else "")).upper()
    return stem, gene


def page_keys(recs: dict) -> dict[str, str]:
    """{key: the key whose page shows it}. A merged effect maps to its group's first key in
    sorted order; every other key maps to itself."""
    first: dict[tuple[str, str], str] = {}
    out: dict[str, str] = {}
    for key in sorted(recs or {}):
        rec = recs[key]
        if _quantitative(rec):
            g = _group(key, rec)
            if g[1]:
                out[key] = first.setdefault(g, key)
                continue
        out[key] = key
    return out
