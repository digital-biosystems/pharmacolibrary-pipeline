"""Measured inhibition of an ADME enzyme or transporter, from ChEMBL's activity endpoint.

    https://www.ebi.ac.uk/chembl/api/data/activity — IC50, Ki and Kd values, CC BY-SA 3.0.

Why: the public build has substrate rows from the FDA's tables, its labels and ClinPGx, but
almost no INHIBITOR rows for transporters. DrugBank listed ibuprofen as an inhibitor of OAT1,
OAT3 and OAT4 and telmisartan as an inhibitor of P-gp, BCRP and MRP2; without those rows the
site can pair no perpetrator with a victim on a transporter at all. ChEMBL holds the
measurements those lists were built from, under a licence the public build may carry.

A row is written when a KB drug has at least MIN_MEASUREMENTS measured IC50, Ki or Kd values
against one of the ADME genes (ddi_actors) at pChEMBL >= THRESHOLD (10 uM, the usual screening
cut). The strongest of them is the one kept, and its value and the count go into the source
text, so a reader can see how firm it is. Nothing here is a substrate statement: an affinity
says the drug binds, not that the protein clears it.

How good it is, and why the rule is a count and not a potency. Scored against DrugBank's own
inhibitor lists over the drugs DrugBank carries (--evaluate), asking for a second measurement
beats asking for a stronger one, on both counts at once:

    rule                      rows  agree  precision
    pChEMBL >= 6 (1 uM)        399    186      0.466
    pChEMBL >= 5, 2 values     368    200      0.543
    pChEMBL >= 5, 3 values     175    117      0.669

One screening point at a round concentration is the commonest thing in the activity table and
the least reliable; a pair two laboratories measured is a real affinity even at 10 uM. Part of
the remaining disagreement is DrugBank's own silence rather than a wrong row: a measurement is
a fact whether or not a curator wrote it down. Precision splits sharply by actor, which is why
this lane exists at all:

    ABCB1 0.89   SLC22A6 0.88   SLC22A8 1.00   ABCG2 0.70   CYP2B6 0.83   CYP3A4 0.62
    CYP2D6 0.41  CYP2C9 0.35    CYP1A2 0.25    SLCO1B1 0.33

The transporters, which no other open source here covers, are where it is strongest; the CYPs,
where the labels and the FDA tables already speak, are where it is weakest.

What it does NOT do: it does not trust ChEMBL's target synonyms. 'NAT1' resolves to CHEMBL222,
the norepinephrine transporter, so every target is confirmed against the gene symbol its own
components carry (chembl._gene_and_uniprot) and dropped when it does not match.

    python -m pharmacolib.inputs.chembl_activity            # fetch and write a snapshot
    python -m pharmacolib.inputs.chembl_activity --evaluate # score it against DrugBank
"""
from __future__ import annotations

import argparse
import json
from datetime import date
from pathlib import Path

from pharmacolib import paths
from pharmacolib.inputs import chembl as _chembl

SOURCE = "ChEMBL activity"
LICENCE = "CC BY-SA 3.0 (https://www.ebi.ac.uk/chembl/, EMBL-EBI terms of use)"
STANDARD_TYPES = ("IC50", "Ki", "Kd")
# pChEMBL 5 is 10 uM: the usual in-vitro screening cut, and what the snapshot keeps.
THRESHOLD = 5.0
# how many measurements a pair needs. Chosen from the scoring above, not by taste.
MIN_MEASUREMENTS = 2
PAGE = 1000

# The ADME genes of adme_sites.ACTOR_SITES minus the ones whose ChEMBL activity is a
# pharmacological campaign rather than a DDI measurement: a drug that binds the serotonin
# transporter or the androgen receptor is acting on its target, and inputs.chembl's mechanism
# lane already says so. Keeping them would pair a perpetrator with a victim on a gene no drug
# here is cleared by.
# here. CYP1A1 and CYP1B1 go too: they are extrahepatic and their activity is a chemoprevention
# literature, which shows as the worst precision of any actor (0.12 and 0.47).
NOT_DDI_ACTORS = frozenset({"ACHE", "ALB", "AR", "BCHE", "CYP11B1", "CYP17A1", "CYP19A1",
                            "CYP1A1", "CYP1B1", "MAOA", "MAOB", "SLC5A2", "SLC6A4",
                            "SRD5A1", "SRD5A2"})


def ddi_actors() -> list[str]:
    """The ADME genes an inhibition measurement is read for."""
    from pharmacolib import adme_sites as adme
    return sorted(set(adme.ACTOR_SITES) - NOT_DDI_ACTORS)


def resolve_targets(session, genes, *, timeout: float = 90, delay: float = 0.2) -> dict:
    """{gene: [target_chembl_id, ...]} for the human single-protein targets whose OWN gene
    symbol is *gene*. A synonym match that the components do not confirm is dropped."""
    out: dict = {}
    for gene in genes:
        data = _chembl._get(session, "target",
                           {"target_synonym__iexact": gene, "organism": "Homo sapiens",
                            "target_type": "SINGLE PROTEIN", "limit": 20},
                           timeout=timeout, delay=delay)
        ids = []
        for t in data.get("targets") or ():
            symbols = {g.upper() for c in t.get("target_components") or ()
                       for g, _ in [_chembl._gene_and_uniprot(c)] if g}
            if gene.upper() in symbols:
                ids.append(t["target_chembl_id"])
        if ids:
            out[gene] = ids
        else:
            print(f"[chembl-activity] {gene}: no confirmed target", flush=True)
    return out


def fetch_activities(session, target_ids, *, timeout: float = 120, delay: float = 0.2) -> list[dict]:
    """Every IC50 / Ki / Kd at pChEMBL >= THRESHOLD against *target_ids*, as thin records."""
    out: list[dict] = []
    for tid in target_ids:
        offset, total = 0, None
        while True:
            data = _chembl._get(session, "activity",
                               {"target_chembl_id": tid, "pchembl_value__gte": THRESHOLD,
                                "standard_type__in": ",".join(STANDARD_TYPES),
                                "limit": PAGE, "offset": offset},
                               timeout=timeout, delay=delay)
            total = data["page_meta"]["total_count"] if total is None else total
            page = data.get("activities") or []
            if not page:
                break
            for a in page:
                out.append({"molecule": a.get("parent_molecule_chembl_id") or a.get("molecule_chembl_id"),
                            "target": tid, "type": a.get("standard_type"),
                            "pchembl": a.get("pchembl_value"),
                            "assay": a.get("assay_chembl_id"),
                            "document": a.get("document_chembl_id")})
            offset += PAGE
            if offset >= total:
                break
        print(f"[chembl-activity] {tid}: {total} activities", flush=True)
    return out


def download(out_dir: Path | None = None, *, timeout: float = 120, delay: float = 0.2) -> Path:
    """Write activity-<date>.json: the measurements, the gene of each target, and the release."""
    import requests
    out_dir = out_dir or (paths.RAW_INPUTS / "chembl")
    out_dir.mkdir(parents=True, exist_ok=True)
    session = requests.Session()
    genes = ddi_actors()
    targets = resolve_targets(session, genes, timeout=timeout, delay=delay)
    gene_of = {tid: gene for gene, ids in targets.items() for tid in ids}
    rows = fetch_activities(session, sorted(gene_of), timeout=timeout, delay=delay)
    payload = {"source": SOURCE, "licence": LICENCE,
               "chembl_db_version": _chembl.release(session, timeout=timeout),
               "retrieved": date.today().isoformat(), "threshold": THRESHOLD,
               "standard_types": list(STANDARD_TYPES), "gene_of_target": gene_of,
               "genes_without_target": sorted(set(genes) - set(targets)), "rows": rows}
    out = out_dir / f"activity-{date.today().isoformat()}.json"
    out.write_text(json.dumps(payload, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"[chembl-activity] -> {out} ({len(rows)} rows, {len(gene_of)} targets)")
    return out


def latest(out_dir: Path | None = None) -> dict:
    """The newest activity snapshot, or {}."""
    out_dir = out_dir or (paths.RAW_INPUTS / "chembl")
    files = sorted(out_dir.glob("activity-*.json")) if out_dir.is_dir() else []
    if not files:
        return {}
    return json.loads(files[-1].read_text(encoding="utf-8"))


def best_per_pair(payload: dict, chembl_ids: dict, *, threshold: float | None = None,
                  min_n: int | None = None) -> dict:
    """{(slug, gene): {"pchembl": float, "type": str, "n": int}} — the strongest measurement of
    each drug-gene pair and how many measurements back it, over the KB drugs only, for the
    pairs with at least *min_n* of them. *chembl_ids*: {chembl molecule id: slug}, from
    open_actors.kb_index()."""
    cut = THRESHOLD if threshold is None else float(threshold)
    need = MIN_MEASUREMENTS if min_n is None else int(min_n)
    gene_of = payload.get("gene_of_target") or {}
    skip = NOT_DDI_ACTORS
    out: dict = {}
    for r in payload.get("rows") or ():
        slug = chembl_ids.get(str(r.get("molecule") or "").strip())
        gene = gene_of.get(str(r.get("target") or ""))
        try:
            p = float(r.get("pchembl"))
        except (TypeError, ValueError):
            continue
        if not slug or not gene or p < cut or gene.upper() in skip:
            continue
        e = out.setdefault((slug, gene.upper()), {"pchembl": p, "type": r.get("type"), "n": 0})
        e["n"] += 1
        if p > e["pchembl"]:
            e["pchembl"], e["type"] = p, r.get("type")
    return {k: e for k, e in out.items() if e["n"] >= need}


RULES = ((5.0, 1), (6.0, 1), (7.0, 1), (5.0, 2), (5.5, 2), (6.0, 2), (5.0, 3))


def evaluate(payload: dict, adme_sqlite: Path, *, rules=RULES) -> dict:
    """Score the inhibitor rows against DrugBank's own inhibitor lists in a LOCAL database, for
    each (pChEMBL cut, measurements needed) rule. 'agree' is a pair DrugBank also calls an
    inhibitor, 'other_role' a pair it carries with another role, 'absent' one it does not carry
    at all."""
    import sqlite3
    from pharmacolib.open_actors import kb_index
    _, chembl_ids = kb_index()
    db = sqlite3.connect(adme_sqlite)
    q = ("SELECT drug_slug, gene, role FROM adme_actor WHERE evidence = 'drugbank_actor' "
         "AND gene IS NOT NULL AND gene <> ''")
    inhib, any_role, drugs = set(), set(), set()
    for slug, gene, role in db.execute(q):
        any_role.add((slug, gene.upper()))
        drugs.add(slug)
        if role == "inhibitor":
            inhib.add((slug, gene.upper()))
    out = {}
    for t, n in rules:
        pairs = {k for k in best_per_pair(payload, chembl_ids, threshold=t, min_n=n)
                 if k[0] in drugs}
        agree = len(pairs & inhib)
        out[(t, n)] = {"rows": len(pairs), "agree": agree,
                       "other_role": len((pairs & any_role) - inhib),
                       "absent": len(pairs - any_role),
                       "precision": round(agree / len(pairs), 3) if pairs else None}
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", type=Path, help="snapshot directory (default: inputs/chembl)")
    ap.add_argument("--delay", type=float, default=0.2)
    ap.add_argument("--evaluate", type=Path, metavar="ADME_SQLITE",
                    help="score the newest snapshot against DrugBank's rows in this database")
    a = ap.parse_args(argv)
    if a.evaluate:
        for (t, n), st in sorted(evaluate(latest(a.out), a.evaluate).items()):
            print(f"[chembl-activity] pChEMBL>={t}, {n} measurement(s): {st}")
        return 0
    download(a.out, delay=a.delay)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
