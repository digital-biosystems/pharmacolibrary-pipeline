#!/usr/bin/env python3
"""
create_combinations_view.py — Build a flat symlink directory of ATC combination drugs
                               and enrich each entry with DrugBank combination metadata.

Creates / updates:
  knowledgebase/drugs_view_combinations/
    drug_{name}  →  (relative symlink → ../drugs/drug_{name})

Also writes for each combination drug (in its actual knowledgebase/drugs/ directory):
  sources/combination_metadata.yaml

with the structure:
  generic_name: artemether and lumefantrine
  atc_codes: [P01BF01]
  components:
    - name: artemether
      drugbank_id: DB06697
      atc_codes: [P01BE02, P01BF01]
      drug_dir: drug_artemether
    - name: lumefantrine
      drugbank_id: null
      atc_codes: []
      drug_dir: null
  products:
    - brand: Coartem
      ingredients: [Artemether, Lumefantrine]
      markets: [US]

A drug is classified as a combination when its manifest.yaml ``generic_name``
matches one of the ATC-standard naming patterns:

  • "X, combinations [with/excl/incl …]"   — single drug in combination products
  • "X and Y"                               — two named substances
  • "combinations of X and Y"               — explicit combinations-of form

Biological/genetic agents whose names incidentally contain "and" (viral vectors,
oligonucleotides, emulsions, etc.) are excluded via a keyword blocklist.

The source of truth for which drugs belong to the knowledgebase is
knowledgebase/drugs_view_atc/ — only drugs referenced from that hierarchy
(i.e. those that carry an approved ATC code) are included.

Usage:
  python create_combinations_view.py [--clean] [--dry-run] [--skip-metadata]

Options:
  --clean             Remove drugs_view_combinations/ before rebuilding.
  --dry-run           Print what would be created without touching the filesystem.
  --skip-metadata     Create symlinks only; do not write combination_metadata.yaml.
  --force-metadata    Overwrite existing combination_metadata.yaml files.
"""

import argparse
import os
import re
import shutil
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Optional

import yaml

from pharmacolib import paths
REPO_ROOT = paths.REPO_ROOT
KB        = REPO_ROOT / "knowledgebase"
KB_DRUGS  = KB / "drugs"
KB_COMBOS = KB / "drugs_view_combinations"
KB_ATC    = KB / "drugs_view_atc"

DB_NS = "http://www.drugbank.ca"  # DrugBank XML namespace

# Mixtures with more ingredients than this are skipped (first-aid-kit type products).
_MAX_MIXTURE_INGREDIENTS = 5

# Keywords that disqualify an "and"-containing name from being a combination drug.
_BIOLOGICAL_KEYWORDS = {
    "vector", "encoding", "expressing", "containing", "pseudotyped",
    "serotype", "crispr", "mrna", "oligonucleotide", "emulsion",
    "consisting", "derived", "receptor", "nanoparticle", "liposomal",
    "transduced", "plasmid", "lentiviral", "adeno", "retroviral",
    "fragment", "domain", "subunit", "antigen derived",
}


# ── Combination detection ─────────────────────────────────────────────────────

def is_combination(generic_name: str) -> bool:
    """Return True if the generic_name indicates an ATC combination product."""
    low = generic_name.lower()
    if re.search(r",\s*combinations?\b", low):
        return True
    if re.search(r"\bcombinations?\s+(of|with|excl|incl)\b", low):
        return True
    if low.startswith("combination of ") or low.startswith("combinations of "):
        return True
    if re.search(r"\band\b", low):
        if not any(kw in low for kw in _BIOLOGICAL_KEYWORDS):
            return True
    return False


# Words that appear in an ATC combination name as a DOSING QUALIFIER, never as an ingredient.
_NON_COMPONENT = {"sequential", "sequential preparations", "combinations", "combination"}


def parse_component_names(generic_name: str) -> list[str]:
    """
    Extract named drug components from an ATC combination generic_name.

    "artemether and lumefantrine"                  → ["artemether", "lumefantrine"]
    "naproxen and esomeprazole"                    → ["naproxen", "esomeprazole"]
    "ibuprofen, combinations"                      → ["ibuprofen"]
    "acetylsalicylic acid, combinations excl. …"  → ["acetylsalicylic acid"]
    "combinations of levothyroxine and liothyronine" → ["levothyroxine", "liothyronine"]
    """
    low = generic_name.strip()

    # "combinations of X and Y"
    m = re.match(r"combinations?\s+of\s+(.+)", low, re.IGNORECASE)
    if m:
        rest = m.group(1)
        return [s.strip() for s in re.split(r"\band\b", rest, flags=re.IGNORECASE) if s.strip()]

    # "X, combinations [...]"
    m = re.match(r"^(.+?),\s*combinations?\b", low, re.IGNORECASE)
    if m:
        return [m.group(1).strip()]

    # "X and Y [and Z]" — and the three-part ATC form "X, Y and Z", which splitting on 'and'
    # alone fused into one unresolvable name: "aliskiren, amlodipine and hydrochlorothiazide"
    # yielded ['aliskiren, amlodipine', 'hydrochlorothiazide'], so two of the three components
    # were lost and the product could never be linked to them. The "X, combinations" form is
    # matched above, so a comma reaching here separates components.
    if re.search(r"\band\b", low, re.IGNORECASE):
        parts = []
        for chunk in re.split(r"\band\b", low, flags=re.IGNORECASE):
            parts += [c.strip() for c in chunk.split(",")]
        # Strip trailing qualifiers from the last part ("… and diuretics" is fine,
        # but "… and other minerals incl combinations" should keep "other minerals incl combinations")
        # _NON_COMPONENT drops pure dosing qualifiers ("… and alfacalcidol, sequential"); ATC
        # CLASS names (diuretics, psycholeptics, thiazides) are deliberately kept — they are real
        # parts of the product and simply fail to resolve, which is what 'partial' records.
        return [p for p in parts if p and p.lower() not in _NON_COMPONENT]

    return [low.strip()]


# ── DrugBank XML helpers ──────────────────────────────────────────────────────

def _dbtag(local: str) -> str:
    return f"{{{DB_NS}}}{local}"


def _load_drugbank_xml(drug_path: Path) -> Optional[ET.Element]:
    xml_path = drug_path / "sources" / "drugbank.xml"
    if not xml_path.is_file():
        return None
    try:
        return ET.parse(xml_path).getroot()
    except ET.ParseError:
        return None


def _text(el: ET.Element, local: str) -> str:
    child = el.find(_dbtag(local))
    return (child.text or "").strip() if child is not None else ""


def _ingredients_match(ingredients_str: str, component_names: list[str]) -> bool:
    """
    Return True if the DrugBank ingredients string covers all named components
    and has a reasonable number of ingredients (≤ _MAX_MIXTURE_INGREDIENTS).

    For single-component "X, combinations" entries every qualifying
    multi-ingredient mixture counts.
    """
    parts = [p.strip() for p in ingredients_str.split("+") if p.strip()]
    if len(parts) < 2 or len(parts) > _MAX_MIXTURE_INGREDIENTS:
        return False
    if len(component_names) == 1:
        return True
    parts_low = [p.lower() for p in parts]
    return all(
        any(comp.lower() in part or part in comp.lower() for part in parts_low)
        for comp in component_names
    )


def gather_drugbank_products(
    component_drug_paths: list[Path],
    component_names: list[str],
) -> list[dict]:
    """
    Walk each component drug's DrugBank XML and collect combination product entries.

    Returns a deduplicated list of:
      { brand, ingredients: [str], markets: [str] }
    """
    # Pass 1: collect brands → countries from <products>
    brand_countries: dict[str, set[str]] = {}
    for drug_path in component_drug_paths:
        root = _load_drugbank_xml(drug_path)
        if root is None:
            continue
        products_el = root.find(_dbtag("products"))
        if products_el is None:
            continue
        for prod in products_el:
            name    = _text(prod, "name")
            country = _text(prod, "country")
            if name and country:
                brand_countries.setdefault(name, set()).add(country)

    # Pass 2: collect brands → ingredients from <mixtures>
    brand_ingredients: dict[str, list[str]] = {}
    for drug_path in component_drug_paths:
        root = _load_drugbank_xml(drug_path)
        if root is None:
            continue
        mixtures_el = root.find(_dbtag("mixtures"))
        if mixtures_el is None:
            continue
        for mix in mixtures_el:
            name    = _text(mix, "name")
            ingr_str = _text(mix, "ingredients")
            if not name or not ingr_str:
                continue
            if not _ingredients_match(ingr_str, component_names):
                continue
            if name not in brand_ingredients:
                ingredients = [i.strip() for i in ingr_str.split("+") if i.strip()]
                brand_ingredients[name] = ingredients

    # Merge into output records
    results = []
    for brand, ingredients in sorted(brand_ingredients.items()):
        markets = sorted(brand_countries.get(brand, []))
        results.append({
            "brand":       brand,
            "ingredients": ingredients,
            "markets":     markets if markets else None,
        })
    # Remove None markets for cleaner YAML
    for r in results:
        if r["markets"] is None:
            del r["markets"]
    return results


# ── Drug name index ───────────────────────────────────────────────────────────

def build_name_index() -> tuple[dict[str, str], dict[str, str]]:
    """
    Return two look-up dictionaries for resolving component names to drug dirs:

      generic_index  — {lowercase_generic_name: drug_dir_name}
      synonym_index  — {lowercase_synonym: drug_dir_name}

    Keeping them separate lets callers prefer exact generic-name matches over
    synonym matches, reducing false positives from shared synonym strings
    (e.g. "Lumefantrine" appearing in drug_artemether's synonym list).
    """
    from pharmacolib import paths as kb_paths
    generic_index: dict[str, str] = {}
    synonym_index: dict[str, str] = {}
    for d in kb_paths.iter_drug_dirs():          # spans drugs/ + drugs_non_atc/
        drug_dir_name = d.name
        mf = d / "manifest.yaml"
        if not mf.is_file():
            continue
        with open(mf) as f:
            data = yaml.safe_load(f)
        gname = (data.get("generic_name") or "").lower()
        if gname:
            generic_index[gname] = drug_dir_name
        for syn in data.get("synonyms") or []:
            synonym_index[syn.lower()] = drug_dir_name
    return generic_index, synonym_index


def lookup_component(name: str,
                     generic_index: dict[str, str],
                     synonym_index: dict[str, str]) -> Optional[str]:
    """
    Resolve a component drug name to a KB drug directory name.

    Priority:
      1. Exact generic_name match (case-insensitive)
      2. Synonym match — only accepted when the synonym's host drug has a
         generic_name that contains the component name as a word, preventing
         spurious hits from unrelated drugs that happen to list it as a synonym.
    """
    low = name.lower()

    # 1. Exact generic_name
    if low in generic_index:
        return generic_index[low]

    # 2. Synonym — validate against the host drug's generic_name
    if low in synonym_index:
        from pharmacolib import paths as kb_paths
        candidate = synonym_index[low]
        host_mf   = kb_paths.find_drug_dir(candidate) / "manifest.yaml"
        if host_mf.is_file():
            with open(host_mf) as f:
                host_data = yaml.safe_load(f)
            host_gname = (host_data.get("generic_name") or "").lower()
            # Accept only if the host's generic_name contains the component name
            if re.search(r"\b" + re.escape(low) + r"\b", host_gname):
                return candidate

    return None


def combination_status(drug_dir: Path) -> dict:
    """{is_combination, resolution, components, resolved} for a drug directory, read from its
    sources/combination_metadata.yaml. `resolution` is 'resolved' | 'partial' | 'unresolved',
    recomputed here so a metadata file written before that field existed still answers.

    A caller that wants to know whether a run has anything to do for this drug asks this:
    'unresolved' means the product's components are ATC CLASS names ('diuretics',
    'psycholeptics'), not drugs, so there is nothing to extract and nothing to compose from.
    """
    drug_dir = Path(drug_dir)
    meta = drug_dir / "sources" / "combination_metadata.yaml"
    if not meta.is_file():
        return {"is_combination": False, "resolution": None, "components": [], "resolved": []}

    # The metadata file's presence is NOT the test. drug_amoxicillin carries one describing
    # "rabeprazole, amoxicillin and clarithromycin" — a product amoxicillin is a COMPONENT of,
    # not a product amoxicillin IS. Treating that as a combination would divert amoxicillin (a
    # ddd panel drug with curated ground truth) and salbutamol away from the popPK pipeline.
    # A drug is a combination only when its OWN generic_name is one.
    try:
        mf = yaml.safe_load((drug_dir / "manifest.yaml").read_text(encoding="utf-8")) or {}
    except Exception:
        mf = {}
    own = str(mf.get("generic_name") or "").strip()
    if own and not is_combination(own):
        return {"is_combination": False, "resolution": None, "components": [], "resolved": []}
    try:
        y = yaml.safe_load(meta.read_text(encoding="utf-8")) or {}
    except Exception:
        return {"is_combination": True, "resolution": "unresolved", "components": [], "resolved": []}
    comps = y.get("components") or []
    resolved = [c.get("drug_dir") for c in comps if c.get("drug_dir")]
    status = y.get("component_resolution")
    if not status:
        status = ("resolved" if resolved and len(resolved) == len(comps)
                  else "partial" if resolved else "unresolved")
    return {"is_combination": True, "resolution": status,
            "components": [c.get("name") for c in comps], "resolved": resolved}


# ── Metadata writer ───────────────────────────────────────────────────────────

def write_combination_metadata(
    drug_path: Path,
    generic_name: str,
    atc_codes: list[str],
    generic_index: dict[str, str],
    synonym_index: dict[str, str],
) -> None:
    """Write sources/combination_metadata.yaml for one combination drug directory."""

    component_names = parse_component_names(generic_name)

    # Resolve each component to its KB drug directory
    components = []
    component_paths: list[Path] = []
    for comp_name in component_names:
        comp_dir_name = lookup_component(comp_name, generic_index, synonym_index)
        if comp_dir_name:
            from pharmacolib import paths as kb_paths
            comp_path = kb_paths.find_drug_dir(comp_dir_name)
            comp_mf   = comp_path / "manifest.yaml"
            comp_data = {}
            if comp_mf.is_file():
                with open(comp_mf) as f:
                    comp_data = yaml.safe_load(f) or {}
            components.append({
                "name":        comp_name,
                "drugbank_id": comp_data.get("drugbank_id") or None,
                "atc_codes":   comp_data.get("atc_codes") or [],
                "drug_dir":    comp_dir_name,
            })
            component_paths.append(comp_path)
        else:
            components.append({
                "name":        comp_name,
                "drugbank_id": None,
                "atc_codes":   [],
                "drug_dir":    None,
            })

    products = gather_drugbank_products(component_paths, component_names)

    # Resolution status, recorded once here so consumers do not each re-derive it:
    #   resolved     every component maps to a KB drug — the product's PK is its components';
    #   partial      some do;
    #   unresolved   none do, usually because the "component" is a CLASS, not a drug
    #                ("corticosteroids", "other minerals", "psycholeptics").
    # A run has nothing to extract for an unresolved product and nothing to compose from
    # either, which is what scholar_agent_set's combination skip keys on.
    n_res = sum(1 for c in components if c.get("drug_dir"))
    status = ("resolved" if n_res and n_res == len(components)
              else "partial" if n_res else "unresolved")

    metadata = {
        "generic_name": generic_name,
        "atc_codes":    atc_codes,
        "component_resolution": status,
        "components":   components,
        "products":     products,
    }

    sources_dir = drug_path / "sources"
    sources_dir.mkdir(exist_ok=True)
    out_path = sources_dir / "combination_metadata.yaml"
    with open(out_path, "w") as f:
        yaml.dump(metadata, f, allow_unicode=True, sort_keys=False, default_flow_style=False)


# ── ATC drug collector ────────────────────────────────────────────────────────

def collect_atc_drugs() -> set[str]:
    """Return the set of drug directory names that have an ATC symlink."""
    atc_drugs: set[str] = set()
    for root, dirs, _ in os.walk(KB_ATC):
        for d in dirs:
            full = Path(root) / d
            if full.is_symlink():
                target = full.resolve()
                atc_drugs.add(target.name)
    return atc_drugs


# ── Main builder ──────────────────────────────────────────────────────────────

def build_combinations(dry_run: bool, skip_metadata: bool, force_metadata: bool) -> None:
    if not KB_DRUGS.exists():
        raise SystemExit(f"Drug directory not found: {KB_DRUGS}")
    if not KB_ATC.exists():
        raise SystemExit(f"ATC view not found: {KB_ATC} — run create_atc_views.py first")

    print("Scanning ATC symlinks …")
    atc_drugs = collect_atc_drugs()
    print(f"  {len(atc_drugs)} drugs referenced from drugs_view_atc/\n")

    if not dry_run:
        KB_COMBOS.mkdir(parents=True, exist_ok=True)

    generic_index: dict[str, str] = {}
    synonym_index: dict[str, str] = {}
    if not skip_metadata and not dry_run:
        print("Building drug name index …")
        generic_index, synonym_index = build_name_index()
        print(f"  {len(generic_index)} generic names, {len(synonym_index)} synonyms indexed\n")

    sym_created = sym_skipped = missing = meta_written = meta_skipped = 0

    for drug_dir_name in sorted(atc_drugs):
        drug_path = KB_DRUGS / drug_dir_name
        manifest  = drug_path / "manifest.yaml"
        if not manifest.is_file():
            missing += 1
            continue

        with open(manifest) as f:
            data = yaml.safe_load(f)
        generic_name = data.get("generic_name", "")

        if not is_combination(generic_name):
            continue

        # ── Symlink ──
        link_path  = KB_COMBOS / drug_dir_name
        rel_target = Path("..") / "drugs" / drug_dir_name

        if dry_run:
            print(f"  [dry-run] {drug_dir_name}  →  {rel_target}")
            sym_created += 1
        elif link_path.exists() or link_path.is_symlink():
            sym_skipped += 1
        else:
            link_path.symlink_to(rel_target)
            sym_created += 1

        # ── Combination metadata ──
        if not skip_metadata and not dry_run:
            meta_path = drug_path / "sources" / "combination_metadata.yaml"
            if meta_path.is_file() and not force_metadata:
                meta_skipped += 1
            else:
                atc_codes = data.get("atc_codes") or []
                write_combination_metadata(
                    drug_path, generic_name, atc_codes,
                    generic_index, synonym_index,
                )
                meta_written += 1

    # Summary
    total = sym_created + sym_skipped
    print(f"Combination drugs identified : {total}")
    if dry_run:
        print("(dry-run — nothing written)")
        return

    print(f"Symlinks created            : {sym_created}")
    if sym_skipped:
        print(f"Symlinks already existed    : {sym_skipped}")
    if missing:
        print(f"Missing manifest (skipped)  : {missing}")
    if not skip_metadata:
        print(f"Metadata files written      : {meta_written}")
        if meta_skipped:
            print(f"Metadata already existed    : {meta_skipped}")
    print(f"\nDirectory: {KB_COMBOS}")


def clean_output() -> None:
    if KB_COMBOS.exists():
        print(f"Removing {KB_COMBOS} …")
        shutil.rmtree(KB_COMBOS)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--clean",         action="store_true",
                        help="Remove drugs_view_combinations/ before rebuilding.")
    parser.add_argument("--dry-run",       action="store_true",
                        help="Show what would be created without writing anything.")
    parser.add_argument("--skip-metadata",  action="store_true",
                        help="Create symlinks only; skip combination_metadata.yaml.")
    parser.add_argument("--force-metadata", action="store_true",
                        help="Overwrite existing combination_metadata.yaml files.")
    args = parser.parse_args()

    if args.clean and not args.dry_run:
        clean_output()

    build_combinations(
        dry_run=args.dry_run,
        skip_metadata=args.skip_metadata,
        force_metadata=args.force_metadata,
    )


if __name__ == "__main__":
    main()
