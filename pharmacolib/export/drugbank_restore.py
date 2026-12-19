#!/usr/bin/env python3
"""drugbank_restore.py — fill in the DrugBank fields that the Pharmacolibrary datasets ship empty.

The `manifest.yaml` of each drug in the Pharmacolibrary research dataset keeps what DrugBank
releases as CC0 open data (the DrugBank id and name, synonyms, structures, identifiers). The
fields below exist only in DrugBank's full database, whose terms do not allow redistribution,
so they are shipped empty:

  brands           DrugBank product names (the EMA medicine names are kept)
  categories       MeSH therapeutic/pharmacological classes
  classification   the ClassyFire chemical taxonomy (kingdom … direct parent)
  molecule_type    'small molecule' | 'biotech'
  drugbank_groups  approved, withdrawn, investigational, …

With your own licensed copy of the DrugBank full database (https://go.drugbank.com/releases/latest,
"full database.xml" or the zip it comes in), this script puts them back, in place, matching each
drug folder by its `drugbank_id`:

    python drugbank_restore.py --xml "full database.xml" --kb knowledgebase
    python drugbank_restore.py --xml drugbank_all_full_database.xml.zip --kb knowledgebase --dry-run

Inside a checkout of the Pharmacolibrary pipeline run it as `python -m pharmacolib.export.drugbank_restore`;
`--kb` then defaults to the configured knowledge base and `--xml` to its DrugBank input, and
`--sources` also writes `sources/drugbank.yaml` and `sources/drugbank.xml` exactly as `build_kb`
does. A full `build_kb` run does all of this too; this script is for a knowledge base unpacked
from the datasets.

Needs Python 3.9+ and PyYAML. It reads only drug folders under `drugs/` and `drugs_non_atc/`
(toxins carry T3DB data, not these fields) and changes only the five fields above, and only
where the manifest holds the field's key: the datasets keep the key, emptied, exactly where
the original had a value.
"""
from __future__ import annotations

import argparse
import re
import sys
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

import yaml

DB_NS = "http://www.drugbank.ca"
ROOTS = ("drugs", "drugs_non_atc")
FIELDS = ("brands", "categories", "classification", "molecule_type", "drugbank_groups")
EMPTY = {"brands": [], "categories": [], "classification": {}, "molecule_type": None,
         "drugbank_groups": []}
MAX_BRANDS, MAX_CATEGORIES = 50, 30            # build_kb's caps


def _tag(local: str) -> str:
    return f"{{{DB_NS}}}{local}"


def _text(elem, local: str) -> str:
    child = elem.find(_tag(local))
    return (child.text or "").strip() if child is not None else ""


def normalize(name: str) -> str:
    """build_kb.normalize: the key two names are compared by."""
    return re.sub(r"\s+", " ", name.lower().strip())


def parse_drug(elem) -> dict | None:
    """The five fields of one top-level <drug> element, as build_kb derives them."""
    db_id = next(((e.text or "").strip() for e in elem.findall(_tag("drugbank-id"))
                  if e.get("primary") == "true"), None)
    if not db_id:
        return None
    brands, seen = [], set()
    products = elem.find(_tag("products"))
    for p in products.findall(_tag("product")) if products is not None else []:
        b = _text(p, "name")
        if b and b.lower() not in seen:
            seen.add(b.lower())
            brands.append(b)
    cats, seen = [], set()
    cats_el = elem.find(_tag("categories"))
    for c in cats_el.findall(_tag("category")) if cats_el is not None else []:
        t = _text(c, "category")
        if t and t.lower() not in seen:
            seen.add(t.lower())
            cats.append(t)
    cls = {}
    cls_el = elem.find(_tag("classification"))
    if cls_el is not None:
        for xml_tag, key in (("kingdom", "kingdom"), ("superclass", "superclass"),
                             ("class", "class"), ("subclass", "subclass"),
                             ("direct-parent", "direct_parent")):
            v = _text(cls_el, xml_tag)
            if v:
                cls[key] = v
    groups_el = elem.find(_tag("groups"))
    groups = [g.text.strip().lower() for g in (groups_el if groups_el is not None else [])
              if g.text and g.text.strip()]
    return {"drugbank_id": db_id, "brands": brands[:MAX_BRANDS],
            "categories": cats[:MAX_CATEGORIES], "classification": cls,
            "molecule_type": (elem.get("type") or "").strip() or None,
            "drugbank_groups": groups}


def _open_xml(path: Path):
    if zipfile.is_zipfile(path):
        z = zipfile.ZipFile(path)
        names = [n for n in z.namelist() if n.lower().endswith(".xml")]
        if not names:
            raise SystemExit(f"{path}: no .xml file in the zip")
        return z.open(names[0])
    return open(path, "rb")


def iter_drugs(path: Path, want: set[str], keep_elem: bool = False):
    """(fields, element or None) of every top-level drug whose id is in `want`.

    Only the children of the root are drugs: <drug> also occurs nested (pathways), and those
    carry no primary id. The root is cleared after each drug, so memory stays flat."""
    with _open_xml(path) as fh:
        depth, root = 0, None
        for event, elem in ET.iterparse(fh, events=("start", "end")):
            if event == "start":
                if root is None:
                    root = elem
                depth += 1
                continue
            depth -= 1
            if depth != 1 or elem.tag != _tag("drug"):
                continue
            d = parse_drug(elem)
            if d and d["drugbank_id"] in want:
                yield d, (elem if keep_elem else None)
            root.clear()


def merge(manifest: dict, d: dict) -> dict:
    """The manifest with the five fields filled from `d`, in place, key order kept.

    Only a field whose key the manifest holds is filled: the datasets keep the key (emptied)
    exactly where the original manifest had a value, so a drug that had none (a combination
    entity carrying a component's DrugBank id has no brands) stays without. Brands keep the
    names the manifest holds (EMA's) first, then DrugBank's, as build_kb orders them (EMA is
    loaded before DrugBank); duplicates compare by normalize()."""
    out = dict(manifest)
    if "brands" in manifest:
        brands = list(manifest.get("brands") or [])
        seen = {normalize(b) for b in brands}
        for b in d["brands"]:
            if normalize(b) not in seen:
                brands.append(b)
                seen.add(normalize(b))
        out["brands"] = brands
    for f in ("categories", "classification", "molecule_type", "drugbank_groups"):
        if f in manifest and d[f]:
            out[f] = d[f]
    return out


def dump(obj) -> str:
    return yaml.dump(obj, allow_unicode=True, sort_keys=False, default_flow_style=False)


def drug_dirs(kb: Path):
    for r in ROOTS:
        if (kb / r).is_dir():
            for d in sorted((kb / r).iterdir()):
                if (d / "manifest.yaml").is_file():
                    yield d


def _write_sources(d: Path, elem) -> None:
    """sources/drugbank.yaml and .xml as build_kb writes them (needs the pipeline checkout)."""
    from pharmacolib import build_kb as bk
    drug = bk._parse_db_drug(elem)
    raw = bk._drugbank_raw_xml(elem)
    for k in ("_inn", "_synonyms", "_brands", "_atc_codes"):
        drug.pop(k, None)
    (d / "sources").mkdir(exist_ok=True)
    bk.write_yaml(d / "sources" / "drugbank.yaml", bk.drop_empty(drug))
    (d / "sources" / "drugbank.xml").write_text(raw, encoding="utf-8")


def _defaults():
    try:
        from pharmacolib import paths
        return paths.kb_root(), paths.RAW_INPUTS / "drugbank" / "full database.xml"
    except Exception:
        return None, None


def main(argv=None) -> int:
    kb_def, xml_def = _defaults()
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--xml", type=Path, default=xml_def, required=xml_def is None,
                    help="DrugBank 'full database.xml', or the zip it comes in")
    ap.add_argument("--kb", type=Path, default=kb_def, required=kb_def is None,
                    help="the knowledge base folder (holds drugs/ and drugs_non_atc/)")
    ap.add_argument("--drug", action="append", default=[],
                    help="only this drug folder (drug_x or x); repeatable")
    ap.add_argument("--sources", action="store_true",
                    help="also write sources/drugbank.yaml and .xml (in a pipeline checkout only)")
    ap.add_argument("--dry-run", action="store_true", help="report, write nothing")
    a = ap.parse_args(argv)
    if not a.xml.is_file():
        ap.error(f"--xml {a.xml}: not a file")
    if a.sources:
        try:
            import pharmacolib.build_kb  # noqa: F401
        except ImportError:
            ap.error("--sources needs a checkout of the Pharmacolibrary pipeline")

    only = {x if x.startswith("drug_") else "drug_" + x for x in a.drug}
    by_id: dict[str, list[Path]] = {}
    for d in drug_dirs(a.kb):
        if only and d.name not in only:
            continue
        m = yaml.safe_load((d / "manifest.yaml").read_text(encoding="utf-8")) or {}
        if m.get("drugbank_id"):
            by_id.setdefault(str(m["drugbank_id"]), []).append(d)
    if not by_id:
        print(f"no drug folder with a drugbank_id under {a.kb}", file=sys.stderr)
        return 1
    print(f"{sum(map(len, by_id.values()))} drug folders with a DrugBank id; reading {a.xml} …",
          flush=True)

    found = changed = 0
    for rec, elem in iter_drugs(a.xml, set(by_id), keep_elem=a.sources):
        found += 1
        for d in by_id[rec["drugbank_id"]]:
            p = d / "manifest.yaml"
            old = p.read_text(encoding="utf-8")
            new = dump(merge(yaml.safe_load(old) or {}, rec))
            if new != old:
                changed += 1
                if not a.dry_run:
                    p.write_text(new, encoding="utf-8")
            if a.sources and not a.dry_run:
                _write_sources(d, elem)
        if found % 2000 == 0:
            print(f"  {found} …", flush=True)
    missing = len(by_id) - found
    print(f"{found} DrugBank ids found, {missing} not in this DrugBank release; "
          f"{changed} manifest(s) {'would change' if a.dry_run else 'updated'}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
