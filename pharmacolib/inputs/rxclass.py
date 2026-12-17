"""Which drugs inhibit or induce an ADME enzyme or transporter, from NLM's RxClass.

    https://rxnav.nlm.nih.gov/REST/rxclass/ — the MOA (mechanism of action) classes of
    MED-RT and FDASPL, both public domain. No licence is needed for this API; only its
    SNOMED CT content (the DISPOS class type) carries one, and nothing here reads it.

Why: the public build lost DrugBank's perpetrator side. Labels and the FDA's tables state a
role only where a sentence happens to say it, and chembl_activity infers one from measured
affinity at 0.543 precision. RxClass states it outright: "Cytochrome P450 2C9 Inhibitors",
"P-Glycoprotein Inducers" are curated classes with a drug list, assigned from the FDA's own
Established Pharmacologic Class and from MED-RT's mechanism tree.

Scored against DrugBank's own lists over the drugs DrugBank carries (--evaluate):

    role        rows  scorable  agree  precision
    inhibitor    445       430    338      0.786
    inducer      142       136     95      0.699

That is the best open agreement of any actor source here, and the inducer rows matter out of
proportion to their count: nothing else in the public build states an inducer except label
prose, and an inducer is half of every interaction where exposure falls.

There are no substrate classes in RxClass, so this lane is a perpetrator source only.

What it does NOT read:

  * the family-level classes. "Cytochrome P450 Inhibitors" (111 drugs), "UGT1A Inhibitors",
    "UGT2B Inhibitors" name no gene a site can be found for, and a row whose gene is a family
    word reaches no tissue and pairs with nothing.
  * the classes that are a drug's own target rather than a DDI actor: SGLT1/2, VMAT2,
    GPIIb/IIIa, the steroidogenic cytochromes (CYP17A1, CYP11A1, CYP11B1, CYP11B2) and the
    ileal bile acid transporter. chembl_activity drops the same genes, for the same reason.
  * URAT1 (SLC22A12), which no tissue in adme_sites carries, and which has one member.
  * ATC and SNOMED CT classes, which are licensed.

    python -m pharmacolib.inputs.rxclass              # fetch and write a snapshot
    python -m pharmacolib.inputs.rxclass --evaluate ../pharmacolibrary-docs-local/data
"""
from __future__ import annotations

import argparse
import json
import re
import time
from datetime import date
from pathlib import Path

from pharmacolib import paths

SOURCE = "RxClass"
LICENCE = ("public domain (U.S. National Library of Medicine, MED-RT and FDASPL; "
           "https://lhncbc.nlm.nih.gov/RxNav/TermsofService.html)")
NOTICE = ("This product uses publicly available data from the U.S. National Library of "
          "Medicine (NLM), National Institutes of Health, Department of Health and Human "
          "Services; NLM is not responsible for the product and does not endorse or "
          "recommend this or any other product.")
API = "https://rxnav.nlm.nih.gov/REST/rxclass/"
# the two drug sources that map a drug to a MOA class. FDASPL is the FDA's own class on the
# product label and carries most of the members; MED-RT's own tree carries the rest.
RELA_SOURCES = ("FDASPL", "MEDRT")
URL = "https://mor.nlm.nih.gov/RxClass/"

# A class name's stem -> the genes it is about. Only what a site can be found for, and only
# what is a DDI actor rather than a drug's own target; see the module docstring.
GENE_OF = {
    "Cytochrome P450 1A2": ("CYP1A2",),
    "Cytochrome P450 2A6": ("CYP2A6",),
    "Cytochrome P450 2B6": ("CYP2B6",),
    "Cytochrome P450 2C8": ("CYP2C8",),
    "Cytochrome P450 2C9": ("CYP2C9",),
    "Cytochrome P450 2C19": ("CYP2C19",),
    "Cytochrome P450 2D6": ("CYP2D6",),
    "Cytochrome P450 2E1": ("CYP2E1",),
    "Cytochrome P450 3A4": ("CYP3A4",),
    "Cytochrome P450 3A5": ("CYP3A5",),
    # the FDA writes CYP3A for the pair, and a site exists for each member of it
    "Cytochrome P450 3A": ("CYP3A4", "CYP3A5"),
    # CYP1A without a number is CYP1A2 in practice: CYP1A1 is extrahepatic and not a DDI actor
    "Cytochrome P450 1A": ("CYP1A2",),
    "P-Glycoprotein": ("ABCB1",),
    "Organic Anion Transporter 1": ("SLC22A6",),
    "Organic Anion Transporter 3": ("SLC22A8",),
    "Organic Cation Transporter 1": ("SLC22A1",),
    "Organic Cation Transporter 2": ("SLC22A2",),
    "Multidrug and Toxin Extrusion Transporter 1": ("SLC47A1",),
    "Multidrug and Toxin Extrusion Transporter 2 K": ("SLC47A2",),
    "UGT1A1": ("UGT1A1",),
    "UGT1A3": ("UGT1A3",),
    "UGT1A4": ("UGT1A4",),
    "UGT1A6": ("UGT1A6",),
    "UGT1A9": ("UGT1A9",),
    "UGT2B7": ("UGT2B7",),
    "UGT2B15": ("UGT2B15",),
}
_ROLE_CLASS = re.compile(r"^(?P<stem>.+?)\s+(?P<role>Inhibitors|Inducers)$")

# (class name, member) pairs that are wrong upstream and are not written. MED-RT files
# abciximab, a Fab fragment against platelet glycoprotein IIb/IIIa, under P-Glycoprotein
# Inhibitors: the two senses of "glycoprotein" conflated. An antibody fragment does not inhibit
# ABCB1, and the drug has its own GPIIb/IIIa class as well. Kept as named pairs rather than a
# rule about biologic-sounding names: trofinetide reads like a peptide and is a real CYP3A4
# inhibitor, so such a rule would drop a right row to catch a wrong one.
WRONG_MEMBERS = frozenset({("P-Glycoprotein Inhibitors", "abciximab")})


def _get(session, path: str, params: dict, *, timeout: float = 60, delay: float = 0.1) -> dict:
    """One RxClass call. The API asks callers to stay under 20 requests a second."""
    time.sleep(delay)
    r = session.get(API + path, params=params, timeout=timeout)
    r.raise_for_status()
    return r.json()


def role_classes(session, *, timeout: float = 60, delay: float = 0.1) -> list[dict]:
    """[{class_id, class_name, gene(s), role}] for the MOA classes GENE_OF names."""
    data = _get(session, "allClasses.json", {"classTypes": "MOA"}, timeout=timeout, delay=delay)
    out = []
    for c in (data.get("rxclassMinConceptList") or {}).get("rxclassMinConcept") or ():
        m = _ROLE_CLASS.match(str(c.get("className") or ""))
        if not m or m.group("stem") not in GENE_OF:
            continue
        out.append({"class_id": c["classId"], "class_name": c["className"],
                    "genes": list(GENE_OF[m.group("stem")]),
                    "role": "inhibitor" if m.group("role") == "Inhibitors" else "inducer"})
    return out


def fetch_members(session, class_id: str, *, timeout: float = 60, delay: float = 0.1) -> list[dict]:
    """[{name, rxcui, rela_source}] of one class, over both drug sources."""
    out, seen = [], set()
    for source in RELA_SOURCES:
        data = _get(session, "classMembers.json",
                    {"classId": class_id, "relaSource": source, "rela": "has_MoA"},
                    timeout=timeout, delay=delay)
        for m in (data.get("drugMemberGroup") or {}).get("drugMember") or ():
            mc = m.get("minConcept") or {}
            name = str(mc.get("name") or "").strip()
            if not name or (name.lower(), source) in seen:
                continue
            seen.add((name.lower(), source))
            out.append({"name": name, "rxcui": str(mc.get("rxcui") or ""),
                        "rela_source": source})
    return out


def download(out_dir: Path | None = None, *, timeout: float = 60, delay: float = 0.1) -> Path:
    """Write rxclass-<date>.json: every role class and the drugs RxClass puts in it."""
    import requests
    out_dir = Path(out_dir) if out_dir else (paths.RAW_INPUTS / "rxclass")
    out_dir.mkdir(parents=True, exist_ok=True)
    session = requests.Session()
    classes = role_classes(session, timeout=timeout, delay=delay)
    rows = []
    for c in classes:
        members = fetch_members(session, c["class_id"], timeout=timeout, delay=delay)
        for m in members:
            rows.append({"class_id": c["class_id"], "class_name": c["class_name"],
                         "genes": c["genes"], "role": c["role"], "name": m["name"],
                         "rxcui": m["rxcui"], "rela_source": m["rela_source"]})
        print(f"[rxclass] {c['class_name']}: {len(members)} members", flush=True)
    payload = {"source": SOURCE, "licence": LICENCE, "notice": NOTICE, "url": URL,
               "retrieved": date.today().isoformat(), "classes": classes, "rows": rows}
    out = out_dir / f"rxclass-{payload['retrieved']}.json"
    out.write_text(json.dumps(payload, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"[rxclass] {len(rows)} members over {len(classes)} classes -> {out}", flush=True)
    return out


def latest(out_dir: Path | None = None) -> dict:
    """The newest RxClass snapshot, or {}."""
    out_dir = Path(out_dir) if out_dir else (paths.RAW_INPUTS / "rxclass")
    files = sorted(out_dir.glob("rxclass-*.json")) if out_dir.is_dir() else []
    return json.loads(files[-1].read_text(encoding="utf-8")) if files else {}


def by_pair(payload: dict, names: dict) -> dict:
    """{(slug, gene, role): {"classes": [...], "sources": [...]}} over the KB drugs only.

    *names*: {lower-cased drug name: slug}, from open_actors.kb_index(). A class lists a salt
    and its base ('oritavancin', 'oritavancin diphosphate') as separate members; both resolve
    to the one slug, which is why the value keeps sets and not a count of members."""
    out: dict = {}
    for r in payload.get("rows") or ():
        name = str(r.get("name") or "").strip()
        if (r.get("class_name"), name.lower()) in WRONG_MEMBERS:
            continue
        slug = names.get(name.lower())
        if not slug:
            continue
        for gene in r.get("genes") or ():
            e = out.setdefault((slug, gene, r["role"]), {"classes": set(), "sources": set()})
            e["classes"].add(r["class_name"])
            e["sources"].add(r["rela_source"])
    return {k: {"classes": sorted(v["classes"]), "sources": sorted(v["sources"])}
            for k, v in out.items()}


def evaluate(payload: dict, adme_sqlite: Path) -> dict:
    """Score the rows against DrugBank's own rows in a LOCAL database, per role. 'agree' is a
    pair DrugBank gives the same role, 'other_role' one it carries with another, 'absent' one
    it does not carry at all. Only drugs DrugBank covers are scored."""
    import sqlite3
    from pharmacolib.open_actors import kb_index
    names, _ = kb_index()
    db = Path(adme_sqlite)
    if db.is_dir():
        db = sorted(db.glob("adme-*.sqlite"))[-1]
    c = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    gold: dict = {}
    for d, g, role in c.execute(
            "SELECT drug_slug, gene, role FROM adme_actor WHERE evidence = 'drugbank_actor' "
            "AND gene IS NOT NULL AND gene <> ''"):
        gold.setdefault((d, g), set()).add(role)
    covered = {d for d, _ in gold}
    stats: dict = {}
    for (slug, gene, role) in by_pair(payload, names):
        st = stats.setdefault(role, {"rows": 0, "scorable": 0, "agree": 0,
                                     "other_role": 0, "absent": 0})
        st["rows"] += 1
        if slug not in covered:
            continue
        st["scorable"] += 1
        roles = gold.get((slug, gene))
        if roles is None:
            st["absent"] += 1
        elif role in roles:
            st["agree"] += 1
        else:
            st["other_role"] += 1
    for st in stats.values():
        st["precision"] = round(st["agree"] / st["scorable"], 3) if st["scorable"] else None
    return stats


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", type=Path, help="snapshot directory (default: inputs/rxclass)")
    ap.add_argument("--delay", type=float, default=0.1)
    ap.add_argument("--evaluate", type=Path, metavar="ADME_SQLITE",
                    help="score the newest snapshot against DrugBank's rows in this database")
    a = ap.parse_args(argv)
    if a.evaluate:
        for role, st in sorted(evaluate(latest(a.out), a.evaluate).items()):
            print(f"[rxclass] {role}: {st}")
        return 0
    download(a.out, delay=a.delay)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
