#!/usr/bin/env python3
"""
classify_drugs.py — backfill the drug CLASS into each drug's manifest.yaml.

build_kb writes these fields for every drug it (re)builds, but doing that for the existing
store means re-parsing DrugBank's ~1.8 GB full database.xml. Every drug already keeps its own
trimmed `sources/drugbank.xml`, which carries the same three classifications, so this reads
those instead — seconds instead of an hour, and it touches nothing but manifest.yaml.

Written into manifest.yaml:

    molecule_type: small molecule      # DrugBank <drug type=…>: 'small molecule' | 'biotech'
    classification:                    # ClassyFire chemical taxonomy
      kingdom: Organic compounds
      superclass: Organic nitrogen compounds
      class: Organonitrogen compounds
      subclass: Guanidines
      direct_parent: Biguanides
    categories:                        # MeSH therapeutic / pharmacological classes
    - Biguanides
    - Blood Glucose Lowering Agents

Coverage measured over the whole store (20,213 drugs that have a DrugBank record):
molecule_type 100% (15,792 small molecule / 4,421 biotech), categories ~100%, ClassyFire
classification 57% — 62% of small molecules and 38% of biotech entries. Biologics DO get a
taxonomy sometimes, so molecule_type is kept as its own field: it is the only classification
present for every drug.

NOTE — DrugBank spells the ClassyFire kingdom differently per molecule type, and the split is
exact: all 9,605 small-molecule records say 'Organic compounds' while all 1,670 biotech ones
say 'Organic Compounds'. Values are stored VERBATIM, so grouping by kingdom must fold case
(or group by molecule_type, which carries the same distinction explicitly).

Idempotent: a drug is rewritten only when a value actually changes, so a second run is a
no-op and reports 0 updated. Drugs without sources/drugbank.xml (~2,300 of 23,688, sourced
from ATC/EMA/ClinPGx alone) are simply skipped.

EXTERNAL IDENTIFIERS (--external-ids) is a second, separate backfill. Unlike the class fields,
the cross-database identifiers are NOT in the stored per-drug XML: <external-identifiers> and
<calculated-properties> are both in build_kb's _DB_XML_SKIP, so they were stripped before the
file was written. Recovering them means one streaming pass over the full ~1.8 GB
knowledgebase/inputs/drugbank/full database.xml, matched to drugs by drugbank_id. It writes the same
flat, toxin-compatible fields build_kb now writes — inchikey, chebi_id, pubchem_compound_id,
chembl_id, chemspider_id, kegg_*_id, rxcui, uniprot_id, unii, smiles, inchi, molecular_formula
— so a drug↔toxin↔FooDB/HMDB join becomes a field comparison instead of name matching.

Usage:
  python -m pharmacolib.classify_drugs                 # every drug in both roots
  python -m pharmacolib.classify_drugs --external-ids  # cross-db ids (needs the full XML)
  python -m pharmacolib.classify_drugs --drug metformin
  python -m pharmacolib.classify_drugs --dry-run       # report, write nothing
  python -m pharmacolib.classify_drugs --stats         # class distribution only
"""
from __future__ import annotations

import argparse
import collections
import xml.etree.ElementTree as ET
from pathlib import Path

import yaml

from pharmacolib import paths

DB_NS = "http://www.drugbank.ca"
MAX_CATEGORIES = 30
# ClassyFire ranks, coarse → fine. 'class' collides with nothing in YAML, so the DrugBank
# names are kept verbatim; only 'direct-parent' is renamed to a valid identifier.
CLASS_RANKS = (("kingdom", "kingdom"), ("superclass", "superclass"), ("class", "class"),
               ("subclass", "subclass"), ("direct-parent", "direct_parent"))


def _tag(name: str) -> str:
    return f"{{{DB_NS}}}{name}"


def _text(elem, name: str) -> str | None:
    if elem is None:
        return None
    child = elem.find(_tag(name))
    return (child.text or "").strip() or None if child is not None else None


def classify_from_xml(xml_path: Path) -> dict:
    """{molecule_type, classification, categories} parsed from a drug's sources/drugbank.xml.

    Returns {} when the file is missing or unparseable — a malformed source must not abort a
    23k-drug sweep, and leaving the manifest untouched is the safe outcome.
    """
    if not xml_path.is_file():
        return {}
    try:
        root = ET.parse(str(xml_path)).getroot()
    except (ET.ParseError, OSError):
        return {}

    out: dict = {}
    mtype = (root.get("type") or "").strip()
    if mtype:
        out["molecule_type"] = mtype

    cls_el = root.find(_tag("classification"))
    classification = {}
    for xml_tag, key in CLASS_RANKS:
        val = _text(cls_el, xml_tag)
        if val:
            classification[key] = val
    if classification:
        out["classification"] = classification

    cats_el = root.find(_tag("categories"))
    categories, seen = [], set()
    for c in (cats_el.findall(_tag("category")) if cats_el is not None else []):
        t = _text(c, "category")
        if t and t.lower() not in seen:
            seen.add(t.lower())
            categories.append(t)
    if categories:
        out["categories"] = categories[:MAX_CATEGORIES]
    return out


def apply_to_manifest(drug_dir: Path, *, dry_run: bool = False) -> tuple[bool, dict]:
    """Merge the class fields into drug_dir/manifest.yaml. Returns (changed, fields)."""
    fields = classify_from_xml(drug_dir / "sources" / "drugbank.xml")
    if not fields:
        return False, {}
    mp = drug_dir / "manifest.yaml"
    try:
        manifest = yaml.safe_load(mp.read_text(encoding="utf-8")) or {} if mp.is_file() else {}
    except Exception:
        return False, {}
    if all(manifest.get(k) == v for k, v in fields.items()):
        return False, fields                      # already current — leave the file alone
    manifest.update(fields)
    if not dry_run:
        mp.write_text(
            yaml.safe_dump(manifest, sort_keys=False, allow_unicode=True,
                           default_flow_style=False),
            encoding="utf-8")
    return True, fields


def backfill_external_ids(full_xml: Path, *, dry_run: bool = False) -> tuple[int, int, int]:
    """Stream the full DrugBank XML and write each drug's cross-database identifiers into its
    manifest. Returns (updated, unchanged, no_match)."""
    import xml.etree.ElementTree as ET
    from pharmacolib.build_kb import _db_external_ids

    by_id: dict[str, Path] = {}
    for d in paths.iter_drug_dirs():
        try:
            m = yaml.safe_load((d / "manifest.yaml").read_text(encoding="utf-8")) or {}
        except Exception:
            continue
        if m.get("drugbank_id"):
            by_id[m["drugbank_id"]] = d
    print(f"[ext-ids] {len(by_id)} drugs carry a drugbank_id; streaming {full_xml} ...")

    updated = unchanged = seen = 0
    ctx = ET.iterparse(str(full_xml), events=("start", "end"))
    _, root = next(ctx)                    # keep the root so it can be emptied as we go
    for event, el in ctx:
        if event != "end" or el.tag != _tag("drug"):
            continue
        # Nested <drug> stubs (inside pathways/interactions) carry no primary id. Skipping them
        # matters: they outnumber the real records, and counting them makes every total wrong.
        prim = next(((e.text or "").strip() for e in el.findall(_tag("drugbank-id"))
                     if e.get("primary") == "true"), None)
        if not prim:
            el.clear()
            continue
        seen += 1
        drug_dir = by_id.get(prim)
        if drug_dir is not None:
            ids = _db_external_ids(el)
            if ids:
                mp = drug_dir / "manifest.yaml"
                try:
                    m = yaml.safe_load(mp.read_text(encoding="utf-8")) or {}
                except Exception:
                    m = {}
                if all(m.get(k) == v for k, v in ids.items()):
                    unchanged += 1
                else:
                    m.update(ids)
                    if not dry_run:
                        mp.write_text(yaml.safe_dump(m, sort_keys=False, allow_unicode=True,
                                                     default_flow_style=False), encoding="utf-8")
                    updated += 1
        el.clear()
        root.clear()                       # ~1.8 GB stream: without this the tree is retained
        if seen % 5000 == 0:
            print(f"         {seen} DrugBank records, {updated} manifests updated ...", flush=True)
    return updated, unchanged, len(by_id) - updated - unchanged


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--drug", help="one drug (default: every drug in both roots)")
    ap.add_argument("--dry-run", action="store_true", help="report without writing")
    ap.add_argument("--external-ids", action="store_true",
                    help="backfill cross-database identifiers instead (one streaming pass over "
                         "the full DrugBank XML — they are not in the stored per-drug XML)")
    ap.add_argument("--drugbank-xml", default=str(paths.RAW_INPUTS / "drugbank" / "full database.xml"),
                    help="path to the full DrugBank XML for --external-ids")
    ap.add_argument("--stats", action="store_true",
                    help="also print the class distribution over the processed drugs")
    args = ap.parse_args()

    if args.external_ids:
        full = Path(args.drugbank_xml)
        if not full.is_file():
            print(f"[ext-ids] not found: {full} — it is gitignored and regenerated locally")
            return 2
        up, un, miss = backfill_external_ids(full, dry_run=args.dry_run)
        verb = "would update" if args.dry_run else "updated"
        print(f"[ext-ids] {verb}={up}  already-current={un}  no DrugBank match={miss}")
        return 0

    dirs = [paths.find_drug_dir(args.drug)] if args.drug else paths.iter_drug_dirs()
    updated = skipped = unchanged = 0
    mtypes, kingdoms, cats = collections.Counter(), collections.Counter(), collections.Counter()

    for d in dirs:
        changed, fields = apply_to_manifest(d, dry_run=args.dry_run)
        if not fields:
            skipped += 1
            continue
        updated += changed
        unchanged += (not changed)
        mtypes[fields.get("molecule_type") or "(none)"] += 1
        kingdoms[(fields.get("classification") or {}).get("kingdom") or "(none)"] += 1
        for c in fields.get("categories") or []:
            cats[c] += 1

    verb = "would update" if args.dry_run else "updated"
    print(f"[classify] {verb}={updated}  already-current={unchanged}  "
          f"no drugbank.xml={skipped}  total={updated + unchanged + skipped}")
    if args.stats:
        print("\n  molecule_type:")
        for k, n in mtypes.most_common():
            print(f"    {k:24} {n:>6}")
        print("  ClassyFire kingdom:")
        for k, n in kingdoms.most_common(6):
            print(f"    {k:24} {n:>6}")
        print("  most common MeSH categories:")
        for k, n in cats.most_common(12):
            print(f"    {k[:44]:46} {n:>6}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
