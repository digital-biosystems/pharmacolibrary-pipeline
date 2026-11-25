"""The metabolites DrugBank names for each drug, from its metabolism reactions.

    python -m pharmacolib.drugbank_metabolites --build     # ~3 min, once per DrugBank
    python -m pharmacolib.drugbank_metabolites DB00758

DrugBank's full XML carries, per drug, <reactions> such as

    Clopidogrel      -> DBMET00098 2-Oxoclopidogrel
    Clopidogrel      -> DBMET01210 Clopidogrel carboxylic acid derivative
    2-Oxoclopidogrel -> DBMET01163 Active Metabolite of Clopidogrel

— names and ids only (the metabolite structures and masses are a separate DrugBank file). They
are what a paper's bare label ('H4', 'M1') most likely means, so pk.molar_mass hands them to
the LLM that names the paper's metabolites. Cached as data/derived/drugbank_metabolites.json
(gitignored, like the other DrugBank derivatives).
"""
from __future__ import annotations

import argparse
import json
import sys

from pharmacolib import paths

XML = paths.RAW_INPUTS / "drugbank" / "full database.xml"
CACHE = paths.REPO_ROOT / "data" / "derived" / "drugbank_metabolites.json"
_NS = "{http://www.drugbank.ca}"
_data: dict | None = None


def _xml():
    """DrugBank's full XML: 'full database.xml', else the newest release-named copy
    ('drugbank_full_database_2603.xml'), as it lies in inputs/drugbank/ on some machines."""
    if XML.is_file():
        return XML
    named = sorted(XML.parent.glob("*full*database*.xml"), key=lambda p: p.stat().st_mtime)
    return named[-1] if named else XML


def build() -> dict:
    import xml.etree.ElementTree as ET
    xml = _xml()
    if not xml.is_file():
        sys.exit(f"missing {XML}")
    out: dict[str, list] = {}
    depth = 0
    for ev, el in ET.iterparse(xml, events=("start", "end")):
        if el.tag != _NS + "drug":
            continue
        if ev == "start":
            depth += 1
            continue
        depth -= 1
        if depth:                     # a <drug> nested in another drug's block: not an entry
            continue
        ids = [e.text for e in el.findall(_NS + "drugbank-id")
               if e.get("primary") == "true"] or [e.text for e in el.findall(_NS + "drugbank-id")]
        rx = el.find(_NS + "reactions")
        mets = []
        for r in (rx if rx is not None else []):
            right = r.find(_NS + "right-element")
            left = r.find(_NS + "left-element")
            if right is None:
                continue
            mets.append({"id": right.findtext(_NS + "drugbank-id") or "",
                         "name": right.findtext(_NS + "name") or "",
                         "from": (left.findtext(_NS + "name") if left is not None else "") or ""})
        if ids and mets:
            out[ids[0]] = mets
        el.clear()
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    CACHE.write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"[drugbank_metabolites] {len(out):,} drugs, "
          f"{sum(len(v) for v in out.values()):,} reactions → {CACHE}")
    return out


def metabolites(drugbank_id: str | None) -> list[dict]:
    """[{id, name, from}] for a DrugBank id; [] when unknown or the cache is not built."""
    global _data
    if not drugbank_id:
        return []
    if _data is None:
        try:
            _data = json.loads(CACHE.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            _data = {}
    return list(_data.get(str(drugbank_id)) or [])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("drugbank_id", nargs="?")
    ap.add_argument("--build", action="store_true")
    args = ap.parse_args()
    if args.build:
        build()
    if args.drugbank_id:
        for m in metabolites(args.drugbank_id):
            print(f"{m['from']} -> {m['id']} {m['name']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
