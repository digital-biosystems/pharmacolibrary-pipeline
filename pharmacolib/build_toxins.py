#!/usr/bin/env python3
"""
build_toxins.py — Populate knowledgebase/toxins/ from the T3DB toxins.xml dump.

The T3DB dump (knowledgebase/inputs/t3db/toxins.xml, produced by inputs.download --source t3db)
is a concatenation of independent XML documents, one <compound> per toxin.  For each
toxin this script creates a drug-like directory:

  knowledgebase/toxins/toxin_{common_name}/
    manifest.yaml            - common name, type, synonyms and cross-reference IDs
    sources/
      t3db.yaml / t3db.xml   - parsed + raw T3DB compound record

When a toxin is also a drug already present in the KB (matched by DrugBank ID first,
then by name/synonym slug), the drug's sources/ files are copied into the toxin's
sources/ directory so the toxin entry carries the existing drug provenance.

Usage:
  python -m pharmacolib.build_toxins [--dry-run] [--limit N]

Or from a notebook / other Python code:
  from pharmacolib.build_toxins import build_toxins
  build_toxins(limit=10)        # or build_toxins() for the full dump
"""

import argparse
import re
import shutil
from xml.etree import ElementTree as ET

from pharmacolib import paths
from pharmacolib.build_kb import to_slug, write_yaml

T3DB_TOXINS_XML = paths.RAW_INPUTS / "t3db" / "toxins.xml"
KB_TOXINS = paths.TOXINS

# Top-level <compound> fields kept (as-is) in the toxin manifest's identifier block.
_ID_FIELDS = [
    "accession", "cas_registry_number", "chemical_formula",
    "average_molecular_weight", "monisotopic_moleculate_weight",
    "iupac_name", "smiles", "inchi", "inchikey",
    "drugbank_id", "hmdb_id", "pubchem_compound_id", "chembl_id",
    "chemspider_id", "kegg_id", "uniprot_id", "omim_id", "chebi_id",
    "biocyc_id", "ctd_id", "stitch_id", "actor_id", "pdb_id", "wikipidia",
]


# ── XML helpers ───────────────────────────────────────────────────────────────

def iter_compounds(xml_path):
    """Yield (raw_xml, Element) for every <compound> document in the T3DB dump."""
    text = xml_path.read_text(encoding="utf-8")
    for block in re.split(r"<\?xml[^>]*\?>\s*", text):
        block = block.strip()
        if not block:
            continue
        try:
            yield block, ET.fromstring(block)
        except ET.ParseError:
            continue


def _elem_to_obj(elem):
    """Recursively convert an XML element into nested dict/list/str for YAML."""
    children = list(elem)
    if not children:
        return (elem.text or "").strip() or None
    if len({c.tag for c in children}) == 1:          # homogeneous → list
        return [_elem_to_obj(c) for c in children]
    out = {}
    for c in children:
        val = _elem_to_obj(c)
        if c.tag in out:                              # repeated tag → list
            if not isinstance(out[c.tag], list):
                out[c.tag] = [out[c.tag]]
            out[c.tag].append(val)
        else:
            out[c.tag] = val
    return out


def _texts(elem, parent_tag):
    """Return the list of non-empty descendant texts under <parent_tag>."""
    node = elem.find(parent_tag)
    if node is None:
        return []
    return [(c.text or "").strip() for c in node if (c.text or "").strip()]


def _text(elem, tag):
    return (elem.findtext(tag) or "").strip()


# ── Drug matching ─────────────────────────────────────────────────────────────

def build_drug_indexes():
    """Return (by_drugbank_id, by_slug) maps over every drug_* dir in the KB."""
    by_db, by_slug = {}, {}
    for d in paths.iter_drug_dirs():
        by_slug[d.name] = d
        mf = d / "manifest.yaml"
        if not mf.exists():
            continue
        m = re.search(r"^drugbank_id:\s*(\S+)", mf.read_text(encoding="utf-8"), re.M)
        if m and m.group(1) not in ("", "null", "~"):
            by_db.setdefault(m.group(1), d)
    return by_db, by_slug


def match_drug(common_name, synonyms, drugbank_id, by_db, by_slug):
    """Find the drug_* dir for a toxin, or None. DrugBank ID first, then slug."""
    if drugbank_id and drugbank_id in by_db:
        return by_db[drugbank_id]
    for name in [common_name, *synonyms]:
        slug = to_slug(name)
        if slug and f"drug_{slug}" in by_slug:
            return by_slug[f"drug_{slug}"]
    return None


# ── Build ─────────────────────────────────────────────────────────────────────

def build_toxin(raw_xml, elem, by_db, by_slug, dry_run=False):
    """Create one toxin_{name}/ directory; copy drug sources if matched. Returns status."""
    common_name = _text(elem, "common_name")
    accession = _text(elem, "accession")
    if not common_name and not accession:
        return "skip"

    slug = to_slug(common_name) or to_slug(accession)
    synonyms = _texts(elem, "synonyms")
    drugbank_id = _text(elem, "drugbank_id")
    drug_dir = match_drug(common_name, synonyms, drugbank_id, by_db, by_slug)

    manifest = {
        "common_name": common_name or accession,
        "t3db_id": accession,
        "type": _text(elem, "class") or None,
        "synonyms": synonyms,
        "categories": _texts(elem, "categories"),
        "toxin_types": _texts(elem, "types"),
        "is_drug": drug_dir is not None,
        "drug_slug": drug_dir.name if drug_dir else None,
    }
    for f in _ID_FIELDS:
        val = _text(elem, f)
        if val:
            manifest[f] = val

    # T3DB carries no acronym, and toxicology papers use almost nothing else — without this a
    # TCDD paper is dropped as "models other drug(s)". Offline and deterministic; see
    # toxin_synonyms for what is derived, what is curated and what is too ambiguous to add.
    from pharmacolib.toxin_synonyms import enrich as _enrich_synonyms
    _enrich_synonyms(manifest, slug)

    if dry_run:
        tag = f" (drug: {drug_dir.name})" if drug_dir else ""
        return f"would write toxin_{slug}{tag}"

    toxin_dir = KB_TOXINS / f"toxin_{slug}"
    sources = toxin_dir / "sources"
    sources.mkdir(parents=True, exist_ok=True)

    write_yaml(toxin_dir / "manifest.yaml", manifest)
    write_yaml(sources / "t3db.yaml", _elem_to_obj(elem))
    (sources / "t3db.xml").write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n' + raw_xml + "\n", encoding="utf-8"
    )

    if drug_dir:
        drug_sources = drug_dir / "sources"
        if drug_sources.is_dir():
            for src in drug_sources.iterdir():
                if src.is_file():
                    shutil.copyfile(src, sources / src.name)
        return f"toxin_{slug} (+drug sources from {drug_dir.name})"
    return f"toxin_{slug}"


def build_toxins(dry_run=False, limit=None, verbose=True):
    """Build knowledgebase/toxins/ from the T3DB dump.

    Importable entry point — call directly from a notebook or other code:

        from pharmacolib.build_toxins import build_toxins
        result = build_toxins(limit=10)        # or build_toxins() for the full dump

    Args:
        dry_run: if True, preview without writing any files.
        limit:   only process the first N toxins (None = all).
        verbose: print per-toxin progress (set False for quiet notebook runs).

    Returns:
        dict with 'built' (toxins processed) and 'matched' (matched to existing drugs).
    """
    if not T3DB_TOXINS_XML.exists():
        raise FileNotFoundError(
            f"T3DB dump not found: {T3DB_TOXINS_XML}\n"
            "Provide toxins.xml (see inputs.download --source t3db)."
        )

    by_db, by_slug = build_drug_indexes()
    if verbose:
        print(f"Indexed {len(by_slug)} drugs ({len(by_db)} with a DrugBank ID).")

    n = matched = 0
    for raw_xml, elem in iter_compounds(T3DB_TOXINS_XML):
        if limit is not None and n >= limit:
            break
        status = build_toxin(raw_xml, elem, by_db, by_slug, dry_run=dry_run)
        if status == "skip":
            continue
        n += 1
        if "drug" in status:
            matched += 1
        if verbose:
            print(f"  [{n}] {status}")

    if verbose:
        verb = "would build" if dry_run else "built"
        print(f"\nDone — {verb} {n} toxins ({matched} matched to existing drugs).")
    return {"built": n, "matched": matched}


def main():
    parser = argparse.ArgumentParser(description="Build knowledgebase/toxins/ from T3DB.")
    parser.add_argument("--dry-run", action="store_true", help="Preview without writing.")
    parser.add_argument("--limit", type=int, default=None, help="Only process N toxins.")
    args = parser.parse_args()
    build_toxins(dry_run=args.dry_run, limit=args.limit)


if __name__ == "__main__":
    main()
